// src/rendering/slice_plot.rs
//
// A cut through a density, a potential or ELF as a `rendering::plot::Plot`:
// a smooth map with contour lines, the atoms in the plane and the cell's
// outline, to scale, in the user's matplotlib style. The same plot is drawn
// in the Charge Density window, saved, and written as a matplotlib script.
//
// The values are the file's, interpolated (`physics::analysis::slice`);
// nothing is smoothed. The colour scale's automatic range comes from the
// whole cell, not from the plane shown, so moving the plane changes the
// picture and not its colours, and leaves out the extremes at the nuclei,
// which would otherwise use up the whole scale; the colour bar ends in a
// point where values lie beyond it.

use crate::io::chgcar::{ChgcarAtom, Quantity};
use crate::physics::analysis::charge_density::{DensityChannel, SlicePlane};
use crate::physics::analysis::slice::{atoms_near, contour, direction, sample, Field, Frame, Plane, Samples};
use crate::rendering::mpl_style as mpl;
use crate::rendering::plot::{AtomMark, ContourLevel, Contours, Heatmap, Norm, Plot};
use std::rc::Rc;

/// How much of the plane is shown.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Area {
    /// The cut through one cell, and nothing beyond it.
    Cell,
    /// A rectangle this many times the cut's own, periodic images included.
    Rectangle(f64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scale {
    Linear,
    Log,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AtomNames {
    None,
    Element,
    /// Element and number in the file ("O7").
    Numbered,
}

/// The colour of the contour lines.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LineColor {
    /// Black or white, whichever shows on the map at that level; without a
    /// map the style's text colour.
    Auto,
    Black,
    White,
}

#[derive(Clone, Debug)]
pub struct SliceView {
    pub plane: Plane,
    pub area: Area,
    /// Show the colours (else contour lines only).
    pub map: bool,
    pub scale: Scale,
    /// Ends of the colour scale; None: automatic.
    pub range: (Option<f64>, Option<f64>),
    /// A matplotlib colour map; empty: the style's, or `signed_cmap`.
    pub cmap: String,
    /// The map of data with two signs when `cmap` is empty.
    pub signed_cmap: String,
    /// About how many contour levels, at round values; 0: none.
    pub levels: usize,
    pub level_scale: Scale,
    /// These levels instead, when any are given.
    pub custom: Vec<f64>,
    /// Contour width, pt; None: the style's (`contour.linewidth`, else
    /// half of `lines.linewidth`).
    pub line_width: Option<f64>,
    pub line_color: LineColor,
    pub level_labels: bool,
    pub atoms: bool,
    pub names: AtomNames,
    /// Bonds between the atoms shown (VESTA's default distances).
    pub bonds: bool,
    /// How far from the plane an atom still shows, Å.
    pub tolerance: f64,
}

impl Default for SliceView {
    fn default() -> SliceView {
        SliceView {
            plane: Plane::Axis { plane: SlicePlane::XY, position: 0.5 },
            area: Area::Cell,
            map: true,
            scale: Scale::Linear,
            range: (None, None),
            cmap: String::new(),
            signed_cmap: "RdBu_r".into(),
            levels: 8,
            level_scale: Scale::Linear,
            custom: Vec::new(),
            line_width: None,
            line_color: LineColor::Auto,
            level_labels: false,
            atoms: true,
            names: AtomNames::Element,
            bonds: false,
            tolerance: 0.3,
        }
    }
}

/// What is being cut, besides its values.
#[derive(Clone, Debug)]
pub struct Subject {
    pub quantity: Quantity,
    pub channel: DensityChannel,
    /// Per volume (a density).
    pub normalized: bool,
    pub difference: bool,
    pub spin_polarized: bool,
    pub source: String,
}

impl Subject {
    /// Data whose sign matters: zero in the middle of the colours.
    fn signed(&self, field: &Field) -> bool {
        let (lo, hi) = (field.quantile(0.0), field.quantile(1.0));
        self.difference
            || self.channel == DensityChannel::Magnetization
            // A spin density or orbital from a cube or XSF file.
            || (self.quantity == Quantity::Density && lo < 0.0 && -lo > 0.2 * hi)
    }

    /// For the colour bar.
    pub fn label(&self) -> String {
        let l = self.channel.value_label(self.quantity, self.normalized);
        if self.difference { format!("\u{394}{l}") } else { l }
    }
}

/// Atoms this near the plane are in it, Å.
const IN_PLANE: f64 = 0.05;
/// Samples along the longer side.
const SAMPLES: usize = 420;
/// Decades below the top of an automatic logarithmic scale.
const DECADES: f64 = 3.0;

/// A slice ready to draw, and what the window needs to know about it.
#[derive(Debug)]
pub struct Slice {
    pub plot: Plot,
    pub frame: Frame,
    /// The values drawn, before a logarithmic scale cuts them off.
    pub samples: Samples,
    pub range: (f64, f64),
    /// Smallest and largest value in what is shown.
    pub extremes: (f64, f64),
}

/// The colour scale's ends: typed ones, else from the whole cell.
fn colour_range(field: &Field, about: &Subject, v: &SliceView) -> Result<(f64, f64), String> {
    let signed = about.signed(field);
    let auto = if signed {
        let a = field.abs_quantile(0.985).max(1e-12);
        (-a, a)
    } else {
        match about.quantity {
            Quantity::Density => (0.0, field.quantile(0.97)),
            // Deep wells at the nuclei, flat and high elsewhere.
            Quantity::Potential => (field.quantile(0.04), field.quantile(1.0)),
            Quantity::Elf => (0.0, field.quantile(1.0)),
        }
    };
    let (mut lo, mut hi) = match v.range {
        // One end typed for signed data: the other mirrors it.
        (Some(a), None) if signed => (a, -a),
        (None, Some(b)) if signed => (-b, b),
        (a, b) => (a.unwrap_or(auto.0), b.unwrap_or(auto.1)),
    };
    if v.scale == Scale::Log {
        if signed || hi <= 0.0 {
            return Err("a logarithmic colour scale needs positive values: these have both signs".into());
        }
        if lo <= 0.0 {
            lo = hi * 10f64.powf(-DECADES);
        }
    }
    if hi <= lo {
        if v.range != (None, None) {
            return Err(format!("the colour scale's top ({hi}) is not above its bottom ({lo})"));
        }
        // A constant field.
        (lo, hi) = (lo - 0.5, lo + 0.5);
    }
    Ok((lo, hi))
}

/// About `n` round values inside (lo, hi); in both directions from zero for
/// a signed logarithmic series.
pub fn round_levels(lo: f64, hi: f64, n: usize, scale: Scale) -> Vec<f64> {
    if n == 0 || hi <= lo {
        return Vec::new();
    }
    match scale {
        Scale::Linear => {
            let (t, step) = mpl::auto_ticks(lo, hi, n + 1);
            let edge = 1e-6 * step;
            let inside: Vec<f64> = t.into_iter().filter(|v| *v > lo + edge && *v < hi - edge).collect();
            // Zero between two signs is where nothing is: a tangle of noise.
            inside.into_iter().filter(|v| lo >= 0.0 || hi <= 0.0 || v.abs() > edge).collect()
        }
        Scale::Log => {
            let top = lo.abs().max(hi.abs());
            let bottom = if lo > 0.0 { lo } else { top * 10f64.powf(-DECADES) };
            let sides = if lo < 0.0 && hi > 0.0 { 2 } else { 1 };
            let series = |steps: &[f64]| -> Vec<f64> {
                let (a, b) = (bottom.log10().floor() as i32, top.log10().ceil() as i32);
                (a..=b).flat_map(|d| steps.iter().map(move |s| s * 10f64.powi(d))).filter(|v| *v >= bottom * (1.0 - 1e-9) && *v < top).collect()
            };
            let sets: [&[f64]; 5] = [&[1.0], &[1.0, 3.0], &[1.0, 2.0, 5.0], &[1.0, 1.5, 2.0, 3.0, 5.0, 7.0], &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]];
            let best = sets.iter().map(|s| series(s)).min_by_key(|v| (v.len() * sides).abs_diff(n)).unwrap_or_default();
            let mut out: Vec<f64> = Vec::new();
            if lo < 0.0 {
                out.extend(best.iter().rev().map(|v| -v).filter(|v| *v > lo));
            }
            if hi > 0.0 {
                out.extend(best.iter().copied().filter(|v| *v < hi));
            }
            out
        }
    }
}

/// A level as it is written: no more digits than it has.
fn level_text(v: f64) -> String {
    let a = v.abs();
    let s = if a != 0.0 && !(1e-3..1e5).contains(&a) {
        let e = a.log10().floor() as i32;
        let m = format!("{:.2}", v / 10f64.powi(e));
        let m = m.trim_end_matches('0').trim_end_matches('.');
        return format!("{}\u{d7}10<sup>{}</sup>", m.replace('-', "\u{2212}"), e.to_string().replace('-', "\u{2212}"));
    } else {
        format!("{v:.6}")
    };
    let s = s.trim_end_matches('0').trim_end_matches('.');
    s.replace('-', "\u{2212}")
}

/// Relative luminance (sRGB) of a colour.
fn luminance(c: (f64, f64, f64)) -> f64 {
    let l = |v: f64| if v <= 0.04045 { v / 12.92 } else { ((v + 0.055) / 1.055).powf(2.4) };
    0.2126 * l(c.0) + 0.7152 * l(c.1) + 0.0722 * l(c.2)
}

/// Build the slice. `colour_of`: an element's colour. `style` gives what the
/// view leaves open: the colour map, the contours' width and colour.
pub fn build(
    field: &Field,
    atoms: &[ChgcarAtom],
    about: &Subject,
    v: &SliceView,
    colour_of: &dyn Fn(&str) -> (f64, f64, f64),
    style: &mpl::Style,
) -> Result<Slice, String> {
    let frame = Frame::new(field, v.plane, atoms)?;
    let (rect, cell) = match v.area {
        // A plane that only touches the cell, or one through atoms, has no
        // outline to stay in.
        Area::Cell => (frame.rect, !frame.outline.is_empty()),
        Area::Rectangle(k) => (frame.rect.scaled(k), false),
    };
    let samples = sample(field, &frame, &rect, SAMPLES);
    let extremes = samples.min_max();
    let (lo, hi) = colour_range(field, about, v)?;
    let signed = about.signed(field);
    let norm = match v.scale {
        Scale::Linear => Norm::Linear { vmin: lo, vmax: hi },
        Scale::Log => Norm::Log { vmin: lo, vmax: hi },
    };
    let cmap = match (v.cmap.is_empty(), signed) {
        (true, true) => v.signed_cmap.clone(),
        (true, false) => style.cmap.clone(),
        _ => v.cmap.clone(),
    };
    let table = crate::rendering::mpl_cmaps::table(&cmap).unwrap_or_default();

    let mut levels = if v.custom.is_empty() { round_levels(lo, hi, v.levels, v.level_scale) } else { v.custom.clone() };
    levels.sort_by(f64::total_cmp);
    levels.dedup();
    let nx = samples.x.len();
    let (dx, dy) = (samples.x[1] - samples.x[0], samples.y[1] - samples.y[0]);
    let levels: Vec<ContourLevel> = levels
        .into_iter()
        .map(|value| {
            let paths = contour(&samples.z, nx, value)
                .into_iter()
                .map(|p| p.into_iter().map(|(i, j)| (samples.x[0] + i * dx, samples.y[0] + j * dy)).collect())
                .collect();
            let under = norm.t(value).filter(|_| v.map).and_then(|t| table.get(((t.clamp(0.0, 1.0) * table.len() as f64) as usize).min(table.len().saturating_sub(1))));
            let color = match (v.line_color, under) {
                (LineColor::White, _) => (1.0, 1.0, 1.0),
                (LineColor::Auto, None) => (style.text_color.0, style.text_color.1, style.text_color.2),
                (LineColor::Auto, Some(c)) if luminance(*c) < 0.18 => (1.0, 1.0, 1.0),
                _ => (0.0, 0.0, 0.0),
            };
            // Of data with two signs the negative ones are dashed.
            ContourLevel { value, label: level_text(value), color, dashed: signed && value < 0.0, paths }
        })
        .collect();

    let drawn = if v.scale == Scale::Log { samples.z.iter().map(|z| z.max(lo)).collect() } else { samples.z.clone() };
    let slack = 5e-3 * (hi - lo);
    let near = if v.atoms { atoms_near(field, &frame, &rect, cell, atoms, v.tolerance) } else { Vec::new() };
    let mut bonds = Vec::new();
    if v.bonds {
        use crate::model::bonds::{default_rules, BondTable};
        let elements: Vec<String> = atoms.iter().map(|a| a.element.clone()).collect();
        let table = BondTable::from_rules(&default_rules(&elements, 1.15));
        for (i, a) in near.iter().enumerate() {
            for b in &near[..i] {
                let d = ((a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.height - b.height).powi(2)).sqrt();
                if table.bonded(&atoms[a.index].element, &atoms[b.index].element, d) {
                    bonds.push(((b.x, b.y), (a.x, a.y)));
                }
            }
        }
    }
    let marks: Vec<AtomMark> = near
        .into_iter()
        .map(|a| {
            let element = &atoms[a.index].element;
            let label = match v.names {
                AtomNames::None => String::new(),
                AtomNames::Element => element.clone(),
                AtomNames::Numbered => format!("{element}{}", a.index + 1),
            };
            AtomMark { x: a.x, y: a.y, color: colour_of(element), label, open: a.height.abs() > IN_PLANE }
        })
        .collect();

    let mut provenance = vec![format!("{} from {}", about.channel.title(about.quantity, about.spin_polarized), about.source)];
    provenance.push(match v.plane {
        Plane::Axis { plane, position } => {
            let (name, axis) = match plane {
                SlicePlane::XY => ("(0 0 1)", "c"),
                SlicePlane::XZ => ("(0 1 0)", "b"),
                SlicePlane::YZ => ("(1 0 0)", "a"),
            };
            format!("Plane {name} at {position:.4} along {axis}")
        }
        Plane::Hkl { hkl, offset } => format!("Plane {}, {offset:.4} of the way across the cell", direction(hkl).replace('[', "(").replace(']', ")")),
        Plane::Atoms(ids) => {
            let n = ids.map(|i| format!("{}{}", atoms[i].element, i + 1));
            format!("Plane through {}, {} and {}", n[0], n[1], n[2])
        }
    });
    provenance.push("Values between the file's grid points by cubic (Catmull-Rom) interpolation".into());
    if extremes.0 < lo - slack || extremes.1 > hi + slack {
        provenance.push(format!("Values run from {:.6} to {:.6}; those beyond the colour scale have its end colours", extremes.0, extremes.1));
    }
    if marks.iter().any(|a: &AtomMark| a.open) {
        provenance.push(format!("Open circles: atoms {IN_PLANE} to {} \u{c5} from the plane", v.tolerance));
    }

    let plot = Plot {
        xlabel: format!("{} (\u{c5})", mpl::escape(&frame.names.0)),
        ylabel: format!("{} (\u{c5})", mpl::escape(&frame.names.1)),
        xlim: rect.x,
        ylim: Some(rect.y),
        heatmap: Some(Heatmap {
            x: samples.x.clone(),
            y: samples.y.clone(),
            z: Rc::new(drawn),
            norm,
            cmap,
            smooth: true,
            extend: (extremes.0 < lo - slack, extremes.1 > hi + slack),
            hidden: !v.map,
        }),
        colorbar: v.map.then(|| about.label()),
        contours: (!levels.is_empty()).then_some(Contours { levels, width: v.line_width.unwrap_or(style.contour_width), labels: v.level_labels }),
        outline: frame.outline.clone(),
        clip_to_outline: cell,
        atoms: marks,
        bonds,
        aspect_equal: true,
        tight: true,
        provenance,
        ..Default::default()
    };
    Ok(Slice { plot, frame, samples, range: (lo, hi), extremes })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::geometry::NearestImage;
    use nalgebra::Vector3;

    const HEX: [[f64; 3]; 3] = [[4.0, 0.0, 0.0], [-2.0, 3.4641016151, 0.0], [0.0, 0.0, 6.0]];

    /// A narrow peak of height 10 on each atom, `low` elsewhere.
    fn peaks(atoms: &[ChgcarAtom], low: f64) -> Field {
        let n = [40, 40, 60];
        let m = crate::utils::linalg::lattice_to_matrix3(HEX).transpose();
        let near = NearestImage::new(&m).unwrap();
        let mut data = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let f = Vector3::new(i as f64 / 40.0, j as f64 / 40.0, k as f64 / 60.0);
                    let at = |a: &ChgcarAtom| near.shortest(m * (f - Vector3::from(a.frac_coords))).norm_squared();
                    data.push(low + atoms.iter().map(|a| 10.0 * (-at(a) / 0.08).exp()).sum::<f64>());
                }
            }
        }
        Field::new(data, n, &HEX).unwrap()
    }

    fn atoms() -> Vec<ChgcarAtom> {
        [("Ti", [0.0, 0.0, 0.0]), ("O", [0.35, 0.2, 0.5]), ("O", [0.7, 0.6, 0.52]), ("O", [0.2, 0.65, 0.4])]
            .map(|(e, f)| ChgcarAtom { element: e.into(), frac_coords: f })
            .to_vec()
    }

    fn subject() -> Subject {
        Subject {
            quantity: Quantity::Density,
            channel: DensityChannel::Total,
            normalized: true,
            difference: false,
            spin_polarized: false,
            source: "CHGCAR".into(),
        }
    }

    fn make(v: &SliceView, about: &Subject, low: f64) -> Result<Slice, String> {
        let a = atoms();
        build(&peaks(&a, low), &a, about, v, &|_| (0.5, 0.5, 0.5), &mpl::Style::default())
    }

    /// The density peaks under every atom drawn in the plane, whatever plane.
    #[test]
    fn atoms_sit_on_their_density() {
        for plane in [
            Plane::Axis { plane: SlicePlane::XY, position: 0.5 },
            Plane::Hkl { hkl: [0, 0, 1], offset: 0.0 },
            Plane::Hkl { hkl: [1, 1, 0], offset: 0.5 },
            Plane::Atoms([1, 2, 3]),
        ] {
            for area in [Area::Cell, Area::Rectangle(2.0)] {
                let s = make(&SliceView { plane, area, ..Default::default() }, &subject(), 0.1).unwrap();
                let nx = s.samples.x.len();
                let place = |v: f64, axis: &[f64]| ((v - axis[0]) / (axis[1] - axis[0])).round() as usize;
                let filled: Vec<&AtomMark> = s.plot.atoms.iter().filter(|a| !a.open).collect();
                assert!(!filled.is_empty(), "{plane:?} {area:?}");
                for a in filled {
                    let z = s.samples.z[place(a.y, &s.samples.y) * nx + place(a.x, &s.samples.x)];
                    assert!(z > 9.4, "{plane:?} {area:?}: {z} at the atom at ({}, {})", a.x, a.y);
                }
            }
        }
    }

    #[test]
    fn colours_leave_out_the_peaks_and_say_so() {
        let v = SliceView::default();
        let s = make(&v, &subject(), 0.1).unwrap();
        assert!(s.range.0 == 0.0 && s.range.1 < 5.0 && s.extremes.1 > 9.0, "{:?} of {:?}", s.range, s.extremes);
        assert_eq!(s.plot.heatmap.as_ref().unwrap().extend, (false, true));
        assert!(s.plot.provenance.iter().any(|p| p.contains("end colours")));
        // Typed limits win; a logarithmic scale keeps to positive values.
        let s = make(&SliceView { range: (Some(0.05), Some(20.0)), scale: Scale::Log, ..v.clone() }, &subject(), -0.01).unwrap();
        assert_eq!(s.range, (0.05, 20.0));
        assert!(s.plot.heatmap.as_ref().unwrap().z.iter().all(|z| *z >= 0.05));
        assert!(make(&SliceView { range: (Some(3.0), Some(1.0)), ..v.clone() }, &subject(), 0.1).is_err());
        // Two signs: white in the middle, negative contours dashed.
        let about = Subject { difference: true, ..subject() };
        let s = make(&SliceView { custom: vec![-0.2, 0.2], ..v.clone() }, &about, -0.4).unwrap();
        assert_eq!(s.range.0, -s.range.1);
        let c = s.plot.contours.unwrap();
        assert!(c.levels[0].dashed && !c.levels[1].dashed);
        assert_eq!((s.plot.colorbar.unwrap().as_str(), s.plot.heatmap.unwrap().cmap.as_str()), ("\u{394}<i>\u{3c1}</i> (e/\u{c5}\u{b3})", "RdBu_r"));
        assert!(make(&SliceView { scale: Scale::Log, ..v }, &about, -0.4).unwrap_err().contains("both signs"));
    }

    #[test]
    fn the_style_decides_what_the_view_leaves_open() {
        let a = atoms();
        let field = peaks(&a, 0.1);
        let mut style = mpl::Style { contour_width: 2.5, cmap: "magma".into(), text_color: (1.0, 0.9, 0.8, 1.0), ..Default::default() };
        let make = |v: &SliceView, st: &mpl::Style| build(&field, &a, &subject(), v, &|_| (0.0, 0.0, 0.0), st).unwrap().plot;
        let p = make(&SliceView { map: false, ..Default::default() }, &style);
        let c = p.contours.unwrap();
        assert_eq!((c.width, c.levels[0].color, p.heatmap.unwrap().cmap.as_str()), (2.5, (1.0, 0.9, 0.8), "magma"));
        style.contour_width = 9.0;
        assert_eq!(make(&SliceView { line_width: Some(0.5), ..Default::default() }, &style).contours.unwrap().width, 0.5);
    }

    #[test]
    fn levels_are_round() {
        let text = |v: Vec<f64>| v.into_iter().map(level_text).collect::<Vec<_>>();
        assert_eq!(text(round_levels(0.0, 1.37, 6, Scale::Linear)), ["0.2", "0.4", "0.6", "0.8", "1", "1.2"]);
        let log = round_levels(0.002, 2.03, 10, Scale::Log);
        assert_eq!(log.iter().map(|v| level_text(*v)).collect::<Vec<_>>(), ["0.002", "0.005", "0.01", "0.02", "0.05", "0.1", "0.2", "0.5", "1", "2"]);
        let both = round_levels(-1.5, 1.5, 6, Scale::Log);
        assert!(both.iter().all(|v| *v != 0.0) && both.windows(2).all(|w| w[0] < w[1]) && both.iter().any(|v| *v < 0.0));
        assert!(!round_levels(-1.0, 1.0, 8, Scale::Linear).iter().any(|v| v.abs() < 1e-9), "no zero level");
        assert_eq!((level_text(-2.5), level_text(2e-5)), ("\u{2212}2.5".into(), "2\u{d7}10<sup>\u{2212}5</sup>".into()));
        assert!(round_levels(0.0, 1.0, 0, Scale::Linear).is_empty() && round_levels(1.0, 1.0, 5, Scale::Log).is_empty());
    }

    #[test]
    fn a_constant_field_is_drawn() {
        let a = atoms();
        let f = Field::new(vec![0.0; 8], [2; 3], &HEX).unwrap();
        let s = build(&f, &a, &subject(), &SliceView::default(), &|_| (0.0, 0.0, 0.0), &mpl::Style::default()).unwrap();
        assert!(s.range.0 < s.range.1);
    }
}
