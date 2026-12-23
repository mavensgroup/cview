// src/rendering/band_plot.rs
//
// Band-structure plot: the bands a view shows, as a `rendering::plot::Plot`
// (drawn, saved and scripted in the user's matplotlib style), and the data
// export (CSV).
//
// Bands are lines against the distance along the k-path, broken where the
// path jumps; the path's corners are named x ticks with a line down the
// axes, E_F a dashed line across. Without fat bands spin up takes the
// style's first cycle colour and spin down the second (dashed when both
// are shown); with fat bands the lines are thin, in the text colour, over
// ribbons as wide as the band's weight on each chosen atom type and
// orbital, in a cycle colour it keeps while it is chosen (so choosing
// another repaints nothing). For a non-collinear run the ribbons can
// instead show the spin of each state along x, y or z as their colour.

use crate::model::bands::Bands;
use crate::model::orbital::{column_name, l_name, Orbital};
use crate::rendering::plot::{Ink, Line, Norm, Plot, PointValues, RefLine, Ribbon, RIBBON_MIN};
use std::rc::Rc;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SpinShow {
    /// Two panels sharing the energy axis: spin up, spin down.
    SideBySide,
    /// Both in one panel: spin up solid, spin down dashed.
    Overlaid,
    Up,
    Down,
}

/// A fat-band series: a component's orbital and its cycle colour.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FatSeries {
    pub comp: usize,
    pub orbital: Orbital,
    pub colour: usize,
}

#[derive(Clone, Debug)]
pub struct BandView {
    pub spin: SpinShow,
    /// The energy zero, eV absolute (`Bands::reference` unless typed).
    pub efermi: f64,
    pub e_min: f64,
    pub e_max: f64,
    /// Fat bands chosen.
    pub fat: Vec<FatSeries>,
    /// Offer orbitals one by one instead of s, p, d, f.
    pub single_orbitals: bool,
    /// Non-collinear run: colour every state by its spin along x, y or z
    /// (0, 1, 2) instead of showing `fat`.
    pub spin_axis: Option<usize>,
    /// Width (pt) of the ribbon of a weight of 1.
    pub ribbon: f64,
}

/// Default `BandView::ribbon`, pt.
pub const RIBBON: f64 = 8.0;
/// Width of ribbons coloured by spin, of `BandView::ribbon`: all alike, so a
/// full weight's would run together.
const SPIN: f64 = 0.5;
/// Width of the band lines over ribbons, of the style's.
const THIN: f64 = 0.4;

impl BandView {
    pub fn for_bands(b: &Bands) -> BandView {
        let spin = if b.spins == 2 { SpinShow::SideBySide } else { SpinShow::Up };
        BandView { spin, efermi: b.reference(), e_min: -3.0, e_max: 3.0, fat: Vec::new(), single_orbitals: false, spin_axis: None, ribbon: RIBBON }
    }

    pub fn chosen(&self, comp: usize, orbital: Orbital) -> Option<&FatSeries> {
        self.fat.iter().find(|f| f.comp == comp && f.orbital == orbital)
    }

    /// Show or hide a series; it takes the first cycle colour no other has.
    pub fn choose(&mut self, comp: usize, orbital: Orbital, on: bool) {
        self.fat.retain(|f| f.comp != comp || f.orbital != orbital);
        if on {
            let colour = (0..).find(|c| self.fat.iter().all(|f| f.colour != *c)).unwrap_or(0);
            self.fat.push(FatSeries { comp, orbital, colour });
        }
    }
}

/// Every fat-band choice the data allow, in a fixed order: component,
/// orbital, label (with `<sub>` markup).
pub fn fat_choices(b: &Bands, single_orbitals: bool) -> Vec<(usize, Orbital, String)> {
    let n = b.weights.as_ref().map_or(0, |w| w.ls.len());
    let mut v = Vec::new();
    for (c, comp) in b.components.iter().enumerate() {
        let orbitals: Vec<(Orbital, String)> = if single_orbitals {
            comp.columns.iter().map(|&m| (Orbital::M(m), column_name(n, m))).collect()
        } else {
            comp.ls.iter().map(|&l| (Orbital::L(l), l_name(l))).collect()
        };
        v.extend(orbitals.into_iter().map(|(o, name)| (c, o, format!("{} {name}", comp.label))));
    }
    v
}

/// The spin of a state along `axis`, summed over all atoms and orbitals.
fn spin_of(b: &Bands, axis: usize, at: (usize, usize, usize)) -> f64 {
    let Some(w) = &b.weights else { return f64::NAN };
    let types = b.components.iter().enumerate().filter(|(_, c)| !c.picked);
    types.map(|(c, _)| (0..w.ls.len()).map(|m| w.get(c, Orbital::M(m), 1 + axis, at)).sum::<f64>()).sum()
}

pub const Y_LABEL: &str = crate::rendering::dos_plot::X_LABEL;

/// The panels: the spins each one shows.
fn panels(b: &Bands, v: &BandView) -> Vec<Vec<usize>> {
    match (b.spins, v.spin) {
        (2, SpinShow::SideBySide) => vec![vec![0], vec![1]],
        (2, SpinShow::Overlaid) => vec![vec![0, 1]],
        (2, SpinShow::Down) => vec![vec![1]],
        _ => vec![vec![0]],
    }
}

/// The figure the view shows: one panel, or spin up and spin down side by
/// side sharing the energy axis. Returns the panels and their titles
/// (empty for a single panel).
pub fn figure(b: &Bands, v: &BandView, source: &str) -> (Vec<Plot>, Vec<String>) {
    let sets = panels(b, v);
    if sets.len() == 1 {
        return (vec![panel(b, v, &sets[0], true, source)], Vec::new());
    }
    let plots = sets.iter().enumerate().map(|(i, spins)| panel(b, v, spins, i == 0, source)).collect();
    (plots, vec!["Spin up".into(), "Spin down".into()])
}

/// A single-panel plot of the view (side by side gives the spin-up panel).
pub fn plot(b: &Bands, v: &BandView, source: &str) -> Plot {
    figure(b, v, source).0.into_iter().next().expect("one panel at least")
}

/// Bands with any energy inside the window (others are clipped away).
fn visible_bands(b: &Bands, v: &BandView, s: usize) -> Vec<usize> {
    (0..b.bands())
        .filter(|&n| b.energy[s][n].iter().any(|e| {
            let e = e - v.efermi;
            e >= v.e_min && e <= v.e_max
        }))
        .collect()
}

/// One panel showing `spins`; `legend`: name the fat-band series here (the
/// first panel of a row carries the legend).
fn panel(b: &Bands, v: &BandView, spins: &[usize], legend: bool, source: &str) -> Plot {
    // x with a NaN row before each jump, so lines break there.
    let mut x = Vec::with_capacity(b.distance.len() + 8);
    let mut at: Vec<Option<usize>> = Vec::with_capacity(x.capacity());
    for (k, d) in b.distance.iter().enumerate() {
        if b.jump.get(k).copied().unwrap_or(false) {
            x.push(*d);
            at.push(None);
        }
        x.push(*d);
        at.push(Some(k));
    }
    let x = Rc::new(x);
    let spins = spins.to_vec();
    let axis = v.spin_axis.filter(|_| b.weights.as_ref().is_some_and(|w| w.channels == 4));
    let fat = axis.is_none() && !v.fat.is_empty() && b.weights.is_some();
    let both = spins.len() == 2;
    let mut lines = Vec::new();
    for &s in &spins {
        let ink = if fat || axis.is_some() { Ink::Text } else { Ink::Cycle(s) };
        let name = if s == 0 { "Spin up" } else { "Spin down" };
        for (i, &n) in visible_bands(b, v, s).iter().enumerate() {
            let y: Vec<f64> = at.iter().map(|k| k.map_or(f64::NAN, |k| b.energy[s][n][k] - v.efermi)).collect();
            let mut l = Line::plain(x.clone(), y, ink);
            l.dashed = both && s == 1;
            l.width = if fat || axis.is_some() { THIN } else { 1.0 };
            if both && i == 0 {
                l.label = Some(name.into());
            }
            lines.push(l);
        }
    }
    // One ribbon series: the bands of `spins` one after another, broken
    // between bands and at jumps. `each` gives a state's width and value.
    let ribbon = |each: &dyn Fn(usize, usize, usize) -> (f64, f64)| -> (Ribbon, Vec<f64>) {
        let (mut r, mut values) = (Ribbon::default(), Vec::new());
        for &s in &spins {
            for n in visible_bands(b, v, s) {
                for k in at.iter().copied().chain([None]) {
                    let (w, value) = k.map_or((f64::NAN, f64::NAN), |k| each(s, n, k));
                    r.x.push(k.map_or(f64::NAN, |k| b.distance[k]));
                    r.y.push(k.map_or(f64::NAN, |k| b.energy[s][n][k] - v.efermi));
                    r.width.push(w);
                    values.push(value);
                }
            }
        }
        (r, values)
    };
    let mut ribbons = Vec::new();
    if let (true, Some(w)) = (fat, b.weights.as_ref()) {
        for f in &v.fat {
            let name = [false, true]
                .iter()
                .find_map(|&single| fat_choices(b, single).into_iter().find(|ch| ch.0 == f.comp && ch.1 == f.orbital));
            let Some((_, _, name)) = name else { continue };
            let (r, _) = ribbon(&|s, n, k| (w.get(f.comp, f.orbital, 0, (s, n, k)) * v.ribbon, 0.0));
            ribbons.push(Ribbon { ink: Ink::Cycle(f.colour), label: legend.then_some(name), ..r });
        }
    }
    let mut colorbar = None;
    if let Some(axis) = axis {
        let (r, values) = ribbon(&|s, n, k| (SPIN * v.ribbon, spin_of(b, axis, (s, n, k))));
        let shown = |e: f64| e >= v.e_min && e <= v.e_max;
        let top = r.y.iter().zip(&values).filter(|(e, s)| shown(**e) && s.is_finite()).fold(0.0f64, |m, (_, s)| m.max(s.abs()));
        // Symmetric about zero, so white is no spin along the axis. A state
        // has at most 1; only a ghost state (weight far above 1) has more.
        let top = if top > 1e-3 { top.min(1.0) } else { 1.0 };
        let values = PointValues { v: values, norm: Norm::Linear { vmin: -top, vmax: top }, cmap: "RdBu_r".into() };
        ribbons.push(Ribbon { values: Some(values), ..r });
        colorbar = Some(format!("<i>\u{3c3}</i><sub>{}</sub>", ["x", "y", "z"][axis.min(2)]));
    }
    let last = b.distance.last().copied().unwrap_or(1.0);
    let ticks: Vec<(f64, String)> = b.corners.iter().map(|(k, l)| (b.distance[*k], l.clone())).collect();
    let mut provenance = vec![format!("Bands from {source} ({}), E_F = {} eV", b.format, v.efermi)];
    if b.efermi.is_some_and(|f| (f - v.efermi).abs() > 1e-9) {
        provenance.push(format!("(the file's own E_F is {} eV)", b.efermi.unwrap_or(0.0)));
    }
    if let Some((ef, from)) = b.scf_efermi.as_ref().filter(|s| (s.0 - v.efermi).abs() < 1e-4) {
        provenance.push(format!("E_F = {ef} eV is the self-consistent run's, from {}", from.display()));
    }
    if fat {
        provenance.push(format!("Fat bands: ribbon width = weight \u{d7} {} pt; under {RIBBON_MIN} pt left out", v.ribbon));
    }
    if axis.is_some() {
        provenance.push("Ribbon colour: the state's spin along the axis (of SAXIS), summed over VASP's projections on all atoms".into());
    }
    Plot {
        xlabel: String::new(),
        ylabel: Y_LABEL.into(),
        xlim: (0.0, if last > 0.0 { last } else { 1.0 }),
        ylim: Some((v.e_min, v.e_max)),
        lines,
        ribbons,
        colorbar,
        // Bands fill the axes.
        legend_above: true,
        hlines: vec![RefLine { at: 0.0, dashed: true }],
        vlines: ticks.iter().filter(|t| t.0 > 1e-9 && t.0 < last - 1e-9).map(|t| RefLine { at: t.0, dashed: false }).collect(),
        xticks: Some(ticks),
        notes: Vec::new(),
        provenance,
        ..Default::default()
    }
}

/// All bands as CSV: distance and k-point, then E − E_F of every band, per
/// spin (the whole file, whatever the window shows).
pub fn csv(b: &Bands, v: &BandView, source: &str) -> String {
    let mut out = format!("# Bands from {source} ({}); energies E - E_F with E_F = {} eV\n", b.format, v.efermi);
    let corners: Vec<String> = b.corners.iter().map(|(k, l)| format!("{} at k-point {}", if l.is_empty() { "?" } else { l }, k + 1)).collect();
    out.push_str(&format!("# path corners: {}\n", corners.join(", ")));
    let mut head = vec!["distance (1/A)".to_string(), "k1".into(), "k2".into(), "k3".into()];
    for s in 0..b.spins {
        for n in 0..b.bands() {
            head.push(match b.spins {
                2 => format!("{} band {}", if s == 0 { "up" } else { "down" }, n + 1),
                _ => format!("band {}", n + 1),
            });
        }
    }
    out.push_str(&head.join(","));
    out.push('\n');
    for k in 0..b.distance.len() {
        let kp = b.kpoints[k];
        let mut row = vec![format!("{:.6}", b.distance[k]), format!("{:.6}", kp[0]), format!("{:.6}", kp[1]), format!("{:.6}", kp[2])];
        for spin in &b.energy {
            for band in spin {
                row.push(format!("{:.5}", band[k] - v.efermi));
            }
        }
        out.push_str(&row.join(","));
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::bands::{BandComponent, Weights};

    fn sample() -> Bands {
        // 2 spins, 3 bands, 4 k-points with a jump before k-point 2.
        let mut w = Weights::new(1, vec![0, 1, 2], 1, 3, 4);
        w.add_spin();
        w.add_spin();
        for k in 0..4 {
            w.add_row(0, 0, (0, 1, k), &[0.0, 0.0, 0.5]);
        }
        Bands {
            format: "test",
            system: "x".into(),
            efermi: Some(1.0),
            scf_efermi: None,
            spins: 2,
            kpoints: vec![[0.0; 3], [0.5, 0.0, 0.0], [0.5, 0.5, 0.5], [0.0; 3]],
            distance: vec![0.0, 1.0, 1.0, 2.0],
            jump: vec![false, false, true, false],
            corners: vec![(0, "\u{0393}".into()), (1, "X|R".into()), (3, "\u{0393}".into())],
            energy: vec![
                vec![vec![-9.0; 4], vec![0.5, 1.0, 1.5, 0.5], vec![2.0; 4]],
                vec![vec![-9.0; 4], vec![0.7, 1.2, 1.7, 0.7], vec![2.2; 4]],
            ],
            weights: Some(w),
            components: vec![BandComponent { label: "Ti".into(), atoms: 1, ls: vec![0, 1, 2], columns: vec![0, 1, 2], picked: false }],
            elements: vec!["Ti".into()],
            notes: Vec::new(),
        }
    }

    #[test]
    fn plain_bands_break_at_jumps_and_skip_far_bands() {
        let b = sample();
        let mut v = BandView::for_bands(&b);
        v.spin = SpinShow::Overlaid;
        let p = plot(&b, &v, "t");
        // Band 1 (−10 eV from E_F) is outside −3…3: two bands per spin.
        assert_eq!(p.lines.len(), 4);
        assert_eq!(p.lines[0].label.as_deref(), Some("Spin up"));
        assert!(p.lines[2].dashed && p.lines[2].ink == Ink::Cycle(1));
        // x has a NaN row before the jump.
        assert_eq!(p.lines[0].x.len(), 5);
        assert!(p.lines[0].y[2].is_nan() && (p.lines[0].y[3] - 0.5).abs() < 1e-12);
        assert_eq!(p.xticks.as_ref().unwrap()[1].1, "X|R");
        assert_eq!(p.vlines, vec![RefLine { at: 1.0, dashed: false }]);
    }

    #[test]
    fn energies_are_measured_from_the_self_consistent_fermi_level() {
        let mut b = sample();
        b.scf_efermi = Some((0.6, "scf/vasprun.xml".into()));
        let v = BandView::for_bands(&b);
        assert_eq!(v.efermi, 0.6);
        let p = plot(&b, &v, "t");
        assert!((p.lines[0].y[0] - (0.5 - 0.6)).abs() < 1e-12);
        assert!(p.provenance.iter().any(|l| l.contains("scf/vasprun.xml")));
    }

    #[test]
    fn fat_bands_are_ribbons_as_wide_as_the_weight() {
        let b = sample();
        let mut v = BandView::for_bands(&b);
        v.choose(0, Orbital::L(2), true);
        v.spin = SpinShow::Up;
        let p = plot(&b, &v, "t");
        assert!(p.lines.iter().all(|l| l.ink == Ink::Text && l.label.is_none() && l.width < 1.0));
        assert_eq!((p.ribbons.len(), p.ribbons[0].ink), (1, Ink::Cycle(0)));
        // Two bands in the window, each 4 k-points, a break at the jump and
        // one at its end; the first has weight 0.5, the second none.
        let r = &p.ribbons[0];
        assert_eq!(r.width.len(), 2 * 6);
        assert!((r.width[0] - 0.5 * RIBBON).abs() < 1e-9 && r.x[2].is_nan() && r.width[5].is_nan() && r.width[6] == 0.0);
        let text = csv(&b, &v, "t");
        assert!(text.lines().nth(2).unwrap().starts_with("distance (1/A),k1,k2,k3,up band 1"));
    }

    #[test]
    fn a_chosen_series_keeps_its_colour() {
        let mut v = BandView::for_bands(&sample());
        v.choose(0, Orbital::M(1), true);
        v.choose(1, Orbital::M(1), true);
        let colour = |v: &BandView, c| v.chosen(c, Orbital::M(1)).map(|f| f.colour);
        assert_eq!((colour(&v, 0), colour(&v, 1)), (Some(0), Some(1)));
        v.choose(0, Orbital::M(1), false);
        assert_eq!((colour(&v, 0), colour(&v, 1)), (None, Some(1)));
        v.choose(2, Orbital::M(1), true);
        assert_eq!(colour(&v, 2), Some(0), "the first free one");
    }

    #[test]
    fn states_coloured_by_their_spin() {
        let mut b = sample();
        b.spins = 1;
        b.energy.truncate(1);
        let mut w = Weights::new(2, vec![0, 1, 2], 4, 3, 4);
        w.add_spin();
        for k in 0..4 {
            w.add_row(0, 3, (0, 1, k), &[0.1, 0.2, 0.3]);
            w.add_row(0, 3, (0, 2, k), &[0.0, 0.0, -0.8]);
            // The same atom chosen on its own does not count twice.
            w.add_row(1, 3, (0, 1, k), &[0.1, 0.2, 0.3]);
        }
        b.weights = Some(w);
        b.components.push(BandComponent { label: "Ti1".into(), atoms: 1, ls: vec![], columns: vec![], picked: true });
        let mut v = BandView::for_bands(&b);
        v.spin_axis = Some(2);
        let p = plot(&b, &v, "t");
        let spins = p.ribbons[0].values.as_ref().unwrap();
        assert!((spins.v[0] - 0.6).abs() < 1e-6 && spins.v[2].is_nan() && (spins.v[6] + 0.8).abs() < 1e-6);
        assert!(matches!(spins.norm, Norm::Linear { vmin, vmax } if (vmin + 0.8).abs() < 1e-6 && vmin == -vmax));
        assert_eq!(p.colorbar.as_deref(), Some("<i>\u{3c3}</i><sub>z</sub>"));
        // Without spin parts the axis is ignored.
        let p = plot(&sample(), &v, "t");
        assert!(p.ribbons.is_empty() && p.colorbar.is_none());
    }

    #[test]
    fn spin_polarised_bands_default_to_two_panels() {
        let b = sample();
        let mut v = BandView::for_bands(&b);
        assert_eq!(v.spin, SpinShow::SideBySide);
        v.choose(0, Orbital::L(2), true);
        let (plots, titles) = figure(&b, &v, "t");
        assert_eq!(plots.len(), 2);
        assert_eq!(titles, vec!["Spin up", "Spin down"]);
        // Each panel draws its own spin, solid, unnamed (the titles say which).
        assert!(plots.iter().all(|p| p.lines.len() == 2 && p.lines.iter().all(|l| !l.dashed && l.label.is_none())));
        assert!((plots[1].lines[0].y[0] - (0.7 - 1.0)).abs() < 1e-12);
        // The fat-band legend is on the first panel only.
        assert!(plots[0].ribbons[0].label.is_some() && plots[1].ribbons[0].label.is_none());
        let s = crate::rendering::plot::script_row(&plots, &titles, &crate::rendering::mpl_style::Style::default(), "default");
        assert!(s.py.contains("fig, axs = plt.subplots(1, 2, sharey=True, layout=\"constrained\")"));
        assert!(s.py.contains("ax = axs[1]") && s.py.contains("ax.set_title(\"Spin down\")"));
        assert_eq!(s.py.matches("ax.set_ylabel").count(), 1);
        assert!(!s.py.contains("figsize"));
    }
}
