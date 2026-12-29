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

use crate::model::bands::{BandComponent, Bands};
use crate::model::dos::Dos;
use crate::model::orbital::{column_name, l_name, Orbital};
use crate::physics::analysis::band_gap;
use crate::rendering::plot::{GapMark, Ink, Line, Norm, Plot, PointValues, RefLine, Ribbon, RIBBON_MIN};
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
    /// Mark the band edges and write the gap's size.
    pub mark_gap: bool,
    /// Upper limit of the DOS panel; None: the highest curve in the window.
    pub dos_max: Option<f64>,
    /// `efermi` holds the valence band's top instead of E_F (for the label).
    pub from_vbm: bool,
}

/// Default `BandView::ribbon`, pt: of one panel, and of two.
pub const RIBBON: [f64; 2] = [8.0, 5.0];
/// Width of ribbons coloured by spin, of `BandView::ribbon`: all alike, so a
/// full weight's would run together.
const SPIN: f64 = 0.5;
/// Width of the band lines over ribbons, of the style's.
const THIN: f64 = 0.4;

impl BandView {
    pub fn for_bands(b: &Bands) -> BandView {
        let spin = if b.spins == 2 { SpinShow::SideBySide } else { SpinShow::Up };
        BandView { spin, efermi: b.reference(), e_min: -3.0, e_max: 3.0, fat: Vec::new(), single_orbitals: false, spin_axis: None, ribbon: RIBBON[usize::from(b.spins == 2)], mark_gap: false, dos_max: None, from_vbm: false }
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
    let types = b.components.iter().enumerate().filter(|(_, c)| c.picked.is_empty());
    types.map(|(c, _)| (0..w.ls.len()).map(|m| w.get(c, Orbital::M(m), 1 + axis, at)).sum::<f64>()).sum()
}

pub const Y_LABEL: &str = crate::rendering::dos_plot::X_LABEL;

/// Energies measured from the valence band's top.
const Y_LABEL_VBM: &str = "<i>E</i> \u{2212} <i>E</i><sub>VBM</sub> (eV)";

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

/// Width of the DOS panel, of a band panel's: beside one, and beside two.
const DOS_SHARE: [f64; 2] = [0.45, 0.75];

/// A component's DOS (of the whole cell) in an orbital: what its ribbon's
/// width is of the bands. None when the DOS file does not resolve it.
fn dos_part(d: &Dos, b: &Bands, c: &BandComponent, orbital: Orbital, spin: usize) -> Option<Vec<f64>> {
    let scaled = |v: Vec<f64>, n: f64| v.into_iter().map(|x| x * n).collect::<Vec<f64>>();
    // Single orbitals only when both files list the same ones.
    let sites = d.sites.as_ref().filter(|s| match orbital {
        Orbital::L(_) => true,
        Orbital::M(_) => b.weights.as_ref().is_some_and(|w| w.ls == s.ls),
    });
    if !c.picked.is_empty() {
        let s = sites.filter(|s| c.picked.iter().all(|a| *a < s.elements.len()))?;
        return Some(scaled(s.average(&c.picked, Some(orbital), spin), c.picked.len() as f64));
    }
    let (i, dc) = d.components.iter().enumerate().find(|(_, x)| x.label == c.label && x.sites == c.atoms)?;
    match orbital {
        Orbital::L(l) => {
            let at = dc.orbitals.iter().position(|n| *n == l_name(l))?;
            Some(scaled(dc.pdos.get(at)?.get(spin)?.clone(), dc.multiplicity()))
        }
        Orbital::M(_) => Some(scaled(sites?.average(&sites?.atoms_of(i), Some(orbital), spin), dc.multiplicity())),
    }
}

/// `figure` with the density of states `d` in a panel beside the bands, on
/// the same energy axis. A colour means the same on both sides: the orbitals
/// chosen as fat bands; else the spins, or without spin the atom types (the
/// bands then take the text colour).
pub fn figure_with_dos(b: &Bands, v: &BandView, source: &str, d: &Dos, dos_source: &str) -> (Vec<Plot>, Vec<String>) {
    let (mut plots, mut titles) = figure(b, v, source);
    // On the bands' energy scale; without an absolute one, E_F on E_F.
    let shift = d.efermi.map_or(0.0, |ef| ef - v.efermi);
    let energy = Rc::new(d.energy.iter().map(|e| e + shift).collect::<Vec<f64>>());
    // The spin channels of the DOS to show, and whether they face each other.
    let shown: Vec<usize> = match (d.spins, b.spins, v.spin) {
        (2, 2, SpinShow::Up) => vec![0],
        (2, 2, SpinShow::Down) => vec![1],
        (2, 2, _) => vec![0, 1],
        _ => vec![0],
    };
    let split = shown.len() == 2;
    let summed = d.spins == 2 && b.spins == 1;
    let channel = |f: &dyn Fn(usize) -> Option<Vec<f64>>, s: usize| -> Option<Vec<f64>> {
        if summed {
            let (x, y) = (f(0)?, f(1)?);
            return Some(x.iter().zip(&y).map(|(x, y)| x + y).collect());
        }
        f(s)
    };
    let axis = v.spin_axis.filter(|_| b.weights.as_ref().is_some_and(|w| w.channels == 4));
    let fat = axis.is_none() && !v.fat.is_empty() && b.weights.is_some();
    let by_type = axis.is_none() && !fat && b.spins == 1 && !d.components.is_empty();
    let mut lines: Vec<Line> = Vec::new();
    let mut missing = Vec::new();
    let mut add = |ink: Ink, name: &str, label: Option<String>, width: f64, f: &dyn Fn(usize) -> Option<Vec<f64>>| {
        for (i, &s) in shown.iter().enumerate() {
            let Some(y) = channel(f, s) else {
                missing.push(name.to_string());
                return;
            };
            let mirrored = split && s == 1;
            let y = if mirrored { y.iter().map(|x| -x).collect() } else { y };
            let arrow = if split { [" \u{2191}", " \u{2193}"][s] } else { "" };
            let label = label.clone().filter(|_| i == 0);
            lines.push(Line { fill: true, width, mirrored, label, readout: Some(format!("DOS {name}{arrow}")), ..Line::plain(energy.clone(), y, ink) });
        }
    };
    if fat || by_type || axis.is_some() || b.spins == 1 {
        add(Ink::Text, "total", Some("Total DOS".into()), 0.7, &|s| Some(d.total(s)));
    }
    if fat {
        for f in &v.fat {
            let c = &b.components[f.comp];
            let name = fat_name(b, f).unwrap_or_default();
            // Named by its ribbon already.
            add(Ink::Cycle(f.colour), &name, None, 1.0, &|s| dos_part(d, b, c, f.orbital, s));
        }
    } else if by_type {
        for (i, c) in d.components.iter().enumerate() {
            let n = c.multiplicity();
            add(Ink::Cycle(i), &c.display_name(), Some(c.display_name()), 1.0, &|s| Some(c.sum(s).iter().map(|x| x * n).collect()));
        }
    }
    if lines.is_empty() {
        // Each spin in its bands' colour.
        for (i, &s) in shown.iter().enumerate() {
            let y = d.total(s).iter().map(|x| if split && i == 1 { -x } else { *x }).collect();
            let readout = Some(format!("DOS total {}", ["\u{2191}", "\u{2193}"][s]));
            lines.push(Line { fill: true, mirrored: split && i == 1, readout, ..Line::plain(energy.clone(), y, Ink::Cycle(s)) });
        }
    }
    let inside = |l: &Line| l.x.iter().zip(&l.y).filter(|(e, _)| (v.e_min..=v.e_max).contains(*e)).fold(0.0f64, |m, (_, y)| m.max(y.abs()));
    let top = lines.iter().map(inside).fold(0.0, f64::max).max(1e-6) * 1.05;
    let top = v.dos_max.filter(|m| *m > 0.0).unwrap_or(top);
    if by_type {
        plots.iter_mut().flat_map(|p| &mut p.lines).for_each(|l| l.ink = Ink::Text);
    }
    let mut provenance = vec![format!("DOS (per cell) from {dos_source} ({}), E_F = {}", d.format, d.fermi_note)];
    if split {
        provenance.push("Spin down DOS is drawn to the left; the data file keeps it positive".into());
    }
    if !missing.is_empty() {
        provenance.push(format!("The DOS file does not resolve {}", missing.join(", ")));
    }
    if titles.is_empty() && split {
        titles = vec![String::new(); plots.len()];
    }
    if !titles.is_empty() {
        titles.push(if split { "\u{2193}   \u{2191}".into() } else { String::new() });
    }
    plots.push(Plot {
        xlabel: "DOS (eV<sup>\u{2212}1</sup>)".into(),
        xlim: (if split { -top } else { 0.0 }, top),
        ylim: Some((v.e_min, v.e_max)),
        lines,
        hlines: vec![RefLine { at: 0.0, dashed: true }],
        vlines: if split { vec![RefLine { at: 0.0, dashed: false }] } else { Vec::new() },
        provenance,
        legend_above: true,
        share: DOS_SHARE[usize::from(plots.len() > 1)],
        sideways: true,
        ..Default::default()
    });
    (plots, titles)
}

/// What of the DOS cannot be trusted beside these bands, for the log.
pub fn dos_mismatch(b: &Bands, d: &Dos) -> Vec<String> {
    let mut out = Vec::new();
    if d.on_path {
        out.push("this DOS is the band path's own, not the crystal's: take it from a run with a k-mesh".into());
    }
    let elements = d.sites.as_ref().map(|s| s.elements.clone()).unwrap_or_default();
    if !elements.is_empty() && !b.elements.is_empty() && elements != b.elements {
        out.push(format!("the DOS is of {} atoms, the bands of {}, or of other elements: not the same crystal", elements.len(), b.elements.len()));
    }
    let gap = band_gap::analyze(b).whole;
    match (d.efermi, b.scf_efermi.as_ref().map(|s| s.0).or(b.efermi)) {
        // Anywhere in the gap is right for an insulator's.
        (Some(x), Some(_)) if gap.is_some_and(|g| (g.vbm.energy - 0.1..=g.cbm.energy + 0.1).contains(&x)) => {}
        (Some(x), Some(y)) if (x - y).abs() > 0.1 => out.push(format!(
            "E_F of the DOS ({x:.3} eV) and of the bands ({y:.3} eV) differ by {:.2} eV: the two runs may not have the same \
             potential. Both are drawn at the energies in their files",
            (x - y).abs()
        )),
        (None, _) => out.push("the DOS file has no absolute energies: its E_F is put on the bands' zero".into()),
        _ => {}
    }
    out
}

/// The name of a fat-band series.
fn fat_name(b: &Bands, f: &FatSeries) -> Option<String> {
    let of = |single| fat_choices(b, single).into_iter().find(|ch| ch.0 == f.comp && ch.1 == f.orbital);
    of(false).or_else(|| of(true)).map(|ch| ch.2)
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
            let Some(name) = fat_name(b, f) else { continue };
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
    let (mut dots, mut gaps) = (Vec::new(), Vec::new());
    if v.mark_gap {
        let found = band_gap::analyze(b);
        // The whole gap; without one, that of a half-metal's one channel.
        if let Some(g) = found.whole.or_else(|| spins.iter().find_map(|s| *found.spins.get(*s)?)) {
            let (kv, kc) = band_gap::nearest_edges(b, &g);
            let edges = [(b.distance[kv], g.vbm.energy - v.efermi), (b.distance[kc], g.cbm.energy - v.efermi)];
            let here = [g.vbm.spin, g.cbm.spin].map(|s| spins.contains(&s));
            dots = edges.into_iter().zip(here).filter(|e| e.1).map(|e| e.0).collect();
            gaps.extend(here[0].then(|| GapMark {
                from: edges[0],
                to: if here[1] { edges[1] } else { (edges[0].0, edges[1].1) },
                text: format!("{:.2} eV", g.size()),
                arrow: here[1],
            }));
        }
    }
    Plot {
        dots,
        gaps,
        xlabel: String::new(),
        ylabel: if v.from_vbm { Y_LABEL_VBM } else { Y_LABEL }.into(),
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
            scf_ranges: None,
            electrons: None,
            noncollinear: false,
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
            components: vec![BandComponent { label: "Ti".into(), atoms: 1, ls: vec![0, 1, 2], columns: vec![0, 1, 2], picked: vec![] }],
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
        assert!((r.width[0] - 0.5 * v.ribbon).abs() < 1e-9 && r.x[2].is_nan() && r.width[5].is_nan() && r.width[6] == 0.0);
        let text = csv(&b, &v, "t");
        assert!(text.lines().nth(2).unwrap().starts_with("distance (1/A),k1,k2,k3,up band 1"));
    }

    /// A DOS of the sample's Ti (E_F at 1.2 eV), spin down half of spin up.
    fn sample_dos(spins: usize) -> Dos {
        use crate::model::dos::DosComponent;
        let energy: Vec<f64> = (-5..=5).map(f64::from).collect();
        let pdos = (0..3).map(|l| (0..spins).map(|s| energy.iter().map(|_| (l + 1) as f64 / (s + 1) as f64).collect()).collect()).collect();
        Dos {
            format: "test",
            system: "x".into(),
            energy,
            fermi_note: "1.2 eV".into(),
            efermi: Some(1.2),
            on_path: false,
            spins,
            per: "cell",
            file_total: None,
            integrated: None,
            counts_reliable: true,
            rescaled: None,
            notes: Vec::new(),
            components: vec![DosComponent { label: "Ti".into(), element: "Ti".into(), concentration: 1.0, sites: 1, orbitals: vec!["s".into(), "p".into(), "d".into()], pdos }],
            sites: None,
        }
    }

    #[test]
    fn the_dos_beside_the_bands_shares_their_energies_and_colours() {
        let (b, d) = (sample(), sample_dos(2));
        let mut v = BandView::for_bands(&b);
        v.choose(0, Orbital::L(1), true);
        v.choose(0, Orbital::L(2), true);
        let (plots, titles) = figure_with_dos(&b, &v, "t", &d, "t.dos");
        assert_eq!((plots.len(), titles.len()), (3, 3));
        let p = &plots[2];
        // Bands are measured from 1.0, the DOS has its E_F at 1.2.
        assert!((p.lines[0].x[5] - 0.2).abs() < 1e-12 && p.sideways && p.ylim == plots[0].ylim);
        let d_up = p.lines.iter().find(|l| l.readout.as_deref() == Some("DOS Ti d \u{2191}")).unwrap();
        let d_down = p.lines.iter().find(|l| l.readout.as_deref() == Some("DOS Ti d \u{2193}")).unwrap();
        assert_eq!((d_up.ink, d_up.y[0], d_down.y[0]), (Ink::Cycle(1), 3.0, -1.5));
        assert!(d_up.label.is_none(), "named by its ribbon");
        assert!((p.xlim.0 + 6.3).abs() < 1e-9 && (p.xlim.1 - 6.3).abs() < 1e-9, "the total, 1 + 2 + 3, and 5 %");
        // One spin of the bands: that channel, drawn to the right.
        v.spin = SpinShow::Down;
        let p = figure_with_dos(&b, &v, "t", &d, "t.dos").0.pop().unwrap();
        assert!(p.xlim.0 == 0.0 && p.lines.iter().all(|l| l.y[0] > 0.0) && p.lines[0].y[0] == 3.0);
        // No fat bands: each spin in its bands' colour.
        v.fat.clear();
        v.spin = SpinShow::Overlaid;
        let p = figure_with_dos(&b, &v, "t", &d, "t.dos").0.pop().unwrap();
        assert_eq!(p.lines.iter().map(|l| l.ink).collect::<Vec<_>>(), [Ink::Cycle(0), Ink::Cycle(1)]);
        let s = crate::rendering::plot::script_row(&plots, &titles, &crate::rendering::mpl_style::Style::default(), "default").py;
        assert!(s.contains("width_ratios=[1.0, 1.0, 0.75]") && s.contains("ax.fill_betweenx(") && !s.contains("figsize"), "{s}");
    }

    #[test]
    fn a_dos_of_another_run_is_told() {
        let b = sample();
        assert!(dos_mismatch(&b, &Dos { efermi: Some(1.05), ..sample_dos(2) }).is_empty());
        assert_eq!(dos_mismatch(&b, &sample_dos(2)).len(), 1, "0.2 eV off in a metal");
        assert_eq!(dos_mismatch(&b, &Dos { on_path: true, efermi: None, ..sample_dos(2) }).len(), 2);
    }

    #[test]
    fn the_gap_is_marked_where_the_edges_are() {
        let mut b = sample();
        b.electrons = Some(4.0);
        let mut v = BandView::for_bands(&b);
        v.mark_gap = true;
        // Spin up 0.5 … 1.5, spin down 0.7 … 1.7, empty from 2.0 (up).
        let (plots, _) = figure(&b, &v, "t");
        assert_eq!((plots[0].dots.len(), plots[1].dots.len()), (1, 1), "the edges are of different spins");
        assert!(plots[0].gaps.is_empty() && plots[1].gaps.first().is_some_and(|g| !g.arrow && g.text == "0.30 eV"));
        v.spin = SpinShow::Overlaid;
        let p = plot(&b, &v, "t");
        assert!(p.dots.len() == 2 && p.gaps.first().is_some_and(|g| g.arrow));
        let py = crate::rendering::plot::script(&p, &crate::rendering::mpl_style::Style::default(), "default").py;
        assert!(py.contains("arrowstyle=\"<->\"") && py.contains("\"0.30 eV\""), "{py}");
        v.from_vbm = true;
        assert!(plot(&b, &v, "t").ylabel.contains("VBM"));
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
        b.components.push(BandComponent { label: "Ti1".into(), atoms: 1, ls: vec![], columns: vec![], picked: vec![0] });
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
