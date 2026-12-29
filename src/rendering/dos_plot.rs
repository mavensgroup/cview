// src/rendering/dos_plot.rs
//
// Density-of-states plot: which curves a view shows (`curves`), the plot
// they make (`plot`, drawn, saved and scripted by `rendering::plot` in the
// user's matplotlib style) and the data export (CSV).
//
// The plot draws the file's data as written. Energy runs along x
// (E − E_F, eV); with two spin channels the first (spin up) is drawn upward
// and the second mirrored downward. The total is a line with a light fill;
// components, orbitals or atoms take the style's cycle colours by their
// index, so hiding a curve repaints nothing. A non-collinear run's spin along
// x, y or z is one signed curve per entity.

use crate::model::dos::Dos;
use crate::model::orbital::{self, Orbital};
use crate::rendering::plot::{Corner, Ink, Line, Plot, RefLine};
use std::rc::Rc;

/// The atoms whose orbitals are shown, averaged per atom.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Group {
    /// A component (atom type).
    Type(usize),
    /// `DosView::picked`.
    Picked,
}

/// What the curves are.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Resolve {
    /// The total and every component (atom type).
    Types,
    /// The total of a group of atoms and its orbitals.
    Orbitals(Group),
    /// Each picked atom.
    Atoms,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SpinView {
    /// Spin up drawn up, spin down mirrored below.
    Split,
    /// Both channels added; the total DOS of a non-collinear run.
    Sum,
    /// Non-collinear run: the DOS of the spin along x, y or z (0, 1, 2).
    Along(usize),
}

#[derive(Clone, Debug)]
pub struct DosView {
    pub resolve: Resolve,
    /// Orbitals one by one (d<sub>xy</sub> …) instead of s, p, d, f.
    pub single_orbitals: bool,
    /// Atoms chosen by number (from 0, the file's order).
    pub picked: Vec<usize>,
    pub show_total: bool,
    /// Hidden components, orbitals or atoms, by their place in `series`.
    pub hidden: Vec<bool>,
    pub spin: SpinView,
    /// Types: per atom of each type instead of per formula unit (the total,
    /// per formula unit, is then left out: one plot, one unit).
    pub per_atom: bool,
    pub e_min: f64,
    pub e_max: f64,
    /// Fixed DOS limit; None = fit the visible curves.
    pub y_max: Option<f64>,
}

/// `lo`…`hi` (eV) less the empty stretches at its ends (under 1 % of the
/// highest total there), to whole eV with half an eV to spare; E_F and 2 eV
/// each side stay.
fn occupied_range(d: &Dos, lo: f64, hi: f64) -> (f64, f64) {
    let total: Vec<Vec<f64>> = (0..d.spins).map(|s| d.total(s)).collect();
    let at = |k: usize| total.iter().map(|t| t.get(k).copied().unwrap_or(0.0)).sum::<f64>();
    let inside: Vec<(f64, f64)> = d.energy.iter().enumerate().filter(|(_, e)| (lo..=hi).contains(*e)).map(|(k, e)| (*e, at(k))).collect();
    let top = inside.iter().fold(0.0f64, |m, p| m.max(p.1));
    let full = |p: &&(f64, f64)| p.1 > 0.01 * top;
    match (inside.iter().find(full), inside.iter().rev().find(full)) {
        (Some(a), Some(b)) => (lo.max((a.0 - 0.5).floor().min(-2.0)), hi.min((b.0 + 0.5).ceil().max(2.0))),
        _ => (lo, hi),
    }
}

impl DosView {
    pub fn for_dos(d: &Dos) -> DosView {
        let lo = d.energy.first().copied().unwrap_or(-10.0);
        let hi = d.energy.last().copied().unwrap_or(5.0);
        let (e_min, e_max) = occupied_range(d, lo.max(-8.0), hi.min(4.0));
        DosView {
            resolve: Resolve::Types,
            single_orbitals: false,
            picked: Vec::new(),
            show_total: true,
            hidden: vec![false; d.components.len()],
            spin: if d.spins == 2 { SpinView::Split } else { SpinView::Sum },
            per_atom: false,
            e_min,
            e_max,
            y_max: None,
        }
    }

    /// Switch what is resolved; visibility starts afresh.
    pub fn set_resolve(&mut self, d: &Dos, r: Resolve) {
        self.resolve = r;
        self.hidden = vec![false; series(d, self).len()];
    }
}

/// One plotted quantity: `up` is the spin-up channel (or the spin sum),
/// `down` the spin-down channel as positive values (drawn below zero).
#[derive(Clone, Debug)]
pub struct Curve {
    pub label: String,
    /// Index into the style's colour cycle (the place in `series`);
    /// None for the total.
    pub series: Option<usize>,
    pub up: Vec<f64>,
    pub down: Option<Vec<f64>>,
    /// The filled total.
    pub is_total: bool,
}

/// The orbitals the view lists for `g`, with their names.
fn orbitals(d: &Dos, v: &DosView, g: Group) -> Vec<(Orbital, String)> {
    let atoms = match (g, &d.sites) {
        (Group::Type(c), Some(s)) => s.atoms_of(c),
        (Group::Type(_), None) => Vec::new(),
        (Group::Picked, _) => v.picked.clone(),
    };
    if let (true, Some(s)) = (v.single_orbitals, &d.sites) {
        return s.columns_of(&atoms).into_iter().map(|m| (Orbital::M(m), orbital::column_name(s.ls.len(), m))).collect();
    }
    match (g, &d.sites) {
        (Group::Type(c), _) => {
            let names = d.components.get(c).map(|c| c.orbitals.as_slice()).unwrap_or(&[]);
            names.iter().enumerate().map(|(l, n)| (Orbital::L(l), n.clone())).collect()
        }
        (Group::Picked, Some(s)) => {
            let mut ls: Vec<usize> = s.columns_of(&atoms).into_iter().map(|m| s.ls[m]).collect();
            ls.dedup();
            ls.into_iter().map(|l| (Orbital::L(l), orbital::l_name(l))).collect()
        }
        (Group::Picked, None) => Vec::new(),
    }
}

/// The name of a group in labels: "Ti", "Ti3", "atoms 3, 5–7".
fn group_name(d: &Dos, v: &DosView, g: Group) -> String {
    match (g, &d.sites) {
        (Group::Type(c), _) => d.components.get(c).map(|c| c.display_name()).unwrap_or_default(),
        (Group::Picked, Some(s)) if v.picked.len() == 1 => s.name(v.picked[0]),
        (Group::Picked, _) => format!("atoms {}", orbital::atoms_text(&v.picked)),
    }
}

/// Names of the series the view can toggle (components, orbitals or
/// atoms), in cycle order, whatever is hidden. With `<sub>` markup.
pub fn series(d: &Dos, v: &DosView) -> Vec<String> {
    match v.resolve {
        Resolve::Types => d.components.iter().map(|c| c.display_name()).collect(),
        Resolve::Orbitals(g) => orbitals(d, v, g).into_iter().map(|o| o.1).collect(),
        Resolve::Atoms => v.picked.iter().map(|&a| d.sites.as_ref().map_or(String::new(), |s| s.name(a))).collect(),
    }
}

/// The curves to draw, total first.
pub fn curves(d: &Dos, v: &DosView) -> Vec<Curve> {
    // The spin parts exist only in `sites` of a non-collinear run.
    let along = match (v.spin, &d.sites) {
        (SpinView::Along(x), Some(s)) if s.has_spin_parts() => Some(1 + x.min(2)),
        _ => None,
    };
    let split = v.spin == SpinView::Split && d.spins == 2;
    let channels = |f: &dyn Fn(usize) -> Vec<f64>| -> (Vec<f64>, Option<Vec<f64>>) {
        if let Some(c) = along {
            (f(c), None)
        } else if split {
            (f(0), Some(f(1)))
        } else if d.spins == 2 {
            let (a, b) = (f(0), f(1));
            (a.iter().zip(&b).map(|(x, y)| x + y).collect(), None)
        } else {
            (f(0), None)
        }
    };
    // Per atom of a group: the component's own numbers where they do,
    // else the atoms' (`ch` ≥ `spins`, single orbitals, picked atoms).
    let part = |g: Group, orb: Option<Orbital>, ch: usize| -> Vec<f64> {
        if let (Group::Type(c), true) = (g, along.is_none()) {
            let Some(c) = d.components.get(c) else { return Vec::new() };
            match orb {
                None => return c.sum(ch),
                Some(Orbital::L(l)) => return c.pdos.get(l).and_then(|o| o.get(ch)).cloned().unwrap_or_default(),
                Some(Orbital::M(_)) => {}
            }
        }
        let Some(s) = &d.sites else { return vec![0.0; d.energy.len()] };
        match g {
            Group::Type(c) => s.average(&s.atoms_of(c), orb, ch),
            Group::Picked => s.average(&v.picked, orb, ch),
        }
    };
    let shown = |i: usize| !v.hidden.get(i).copied().unwrap_or(false);
    let scaled = |x: Vec<f64>, w: f64| x.into_iter().map(|y| y * w).collect::<Vec<f64>>();
    let mut out = Vec::new();
    match v.resolve {
        Resolve::Types => {
            if v.show_total && !v.per_atom {
                // VASP writes no total of the spin parts: the atoms' sum.
                let (label, (up, down)) = match (along, &d.sites) {
                    (Some(c), Some(s)) => {
                        let all: Vec<usize> = (0..s.component.len()).collect();
                        ("Sum of atoms", (scaled(s.average(&all, None, c), all.len() as f64), None))
                    }
                    _ => ("Total", channels(&|s| d.total(s))),
                };
                out.push(Curve { label: label.into(), series: None, up, down, is_total: true });
            }
            for (i, c) in d.components.iter().enumerate().filter(|(i, _)| shown(*i)) {
                let w = if v.per_atom { 1.0 } else { c.multiplicity() };
                let (up, down) = channels(&|s| scaled(part(Group::Type(i), None, s), w));
                out.push(Curve { label: c.display_name(), series: Some(i), up, down, is_total: false });
            }
        }
        Resolve::Orbitals(g) => {
            let name = group_name(d, v, g);
            let list = orbitals(d, v, g);
            if list.is_empty() {
                return out;
            }
            if v.show_total {
                let (up, down) = channels(&|s| part(g, None, s));
                out.push(Curve { label: format!("{name} total"), series: None, up, down, is_total: true });
            }
            for (i, (orb, o)) in list.into_iter().enumerate().filter(|(i, _)| shown(*i)) {
                let (up, down) = channels(&|s| part(g, Some(orb), s));
                out.push(Curve { label: format!("{name} {o}"), series: Some(i), up, down, is_total: false });
            }
        }
        Resolve::Atoms => {
            let Some(s) = &d.sites else { return out };
            for (i, &a) in v.picked.iter().enumerate().filter(|(i, _)| shown(*i)) {
                let (up, down) = channels(&|c| s.average(&[a], None, c));
                out.push(Curve { label: s.name(a), series: Some(i), up, down, is_total: false });
            }
        }
    }
    out
}

/// The DOS axis title, with its unit.
pub fn y_label(d: &Dos, v: &DosView) -> String {
    // States up minus states down along the axis, per eV.
    let what = match v.spin {
        SpinView::Along(x) => format!("<i>\u{3c3}</i><sub>{}</sub> DOS", ["x", "y", "z"][x.min(2)]),
        _ => "DOS".into(),
    };
    match v.resolve {
        Resolve::Types if v.per_atom => format!("{what} (states/eV/atom)"),
        Resolve::Types => format!("{what} (states/eV/{})", if d.per == "formula unit" { "f.u." } else { d.per }),
        Resolve::Orbitals(Group::Type(ci)) => {
            let name = d.components.get(ci).map(|c| c.label.clone()).unwrap_or_default();
            format!("{what} (states/eV/{name} atom)")
        }
        Resolve::Orbitals(Group::Picked) | Resolve::Atoms => format!("{what} (states/eV/atom)"),
    }
}

/// The energy axis title (mathtext-free markup, see `mpl_style::layout`).
pub const X_LABEL: &str = "<i>E</i> \u{2212} <i>E</i><sub>F</sub> (eV)";

/// A curve's colour: the style's cycle colour for its component or
/// orbital, the text colour for a total.
pub fn curve_ink(c: &Curve) -> Ink {
    c.series.map_or(Ink::Text, Ink::Cycle)
}

/// The plot the view shows. `source` names the file, for the script's
/// header.
pub fn plot(d: &Dos, v: &DosView, source: &str) -> Plot {
    let curves = curves(d, v);
    let split = curves.iter().any(|c| c.down.is_some());
    let signed = split || matches!(v.spin, SpinView::Along(_));
    let x = Rc::new(d.energy.clone());
    let mut lines = Vec::new();
    for c in &curves {
        let ink = curve_ink(c);
        let up_name = if split { format!("{} \u{2191}", c.label) } else { c.label.clone() };
        // The total stands behind its parts.
        let width = if c.is_total { 0.7 } else { 1.0 };
        let line = |y: Vec<f64>| Line { fill: true, width, ..Line::plain(x.clone(), y, ink) };
        lines.push(Line { label: Some(c.label.clone()), readout: Some(up_name), ..line(c.up.clone()) });
        if let Some(dn) = &c.down {
            lines.push(Line { readout: Some(format!("{} \u{2193}", c.label)), mirrored: true, ..line(dn.iter().map(|v| -v).collect()) });
        }
    }
    let xlim = if v.e_max > v.e_min { (v.e_min, v.e_max) } else { (-8.0, 4.0) };
    let ylim = v.y_max.filter(|m| *m > 0.0).map(|m| {
        if signed {
            (-m, m)
        } else {
            let lo = lines
                .iter()
                .flat_map(|l| l.x.iter().zip(&l.y))
                .filter(|(e, _)| **e >= xlim.0 && **e <= xlim.1)
                .map(|(_, y)| *y)
                .fold(0.0, f64::min);
            (lo, m)
        }
    });
    let mut provenance = vec![format!("DOS from {source} ({}), E_F = {}", d.format, d.fermi_note)];
    provenance.extend(rescaled_note(d));
    if split {
        provenance.push("Spin down is drawn mirrored below zero; the data file keeps it positive, in file order.".into());
    }
    Plot {
        xlabel: X_LABEL.into(),
        ylabel: y_label(d, v),
        xlim,
        ylim,
        lines,
        from_zero: !signed,
        hlines: if signed { vec![RefLine { at: 0.0, dashed: false }] } else { Vec::new() },
        vlines: vec![RefLine { at: 0.0, dashed: true }],
        xticks: None,
        notes: if split {
            vec![("Spin \u{2191}".into(), Corner::UpperLeft), ("Spin \u{2193}".into(), Corner::LowerLeft)]
        } else {
            Vec::new()
        },
        provenance,
        ..Default::default()
    }
}

/// For the exported files: the total is not the file's number as written.
fn rescaled_note(d: &Dos) -> Option<String> {
    d.rescaled.map(|n| format!("The total is the file's times {n}: VASP divides a relaxation's DOSCAR total by NSW"))
}

/// The plotted curves as CSV: energy, then each curve (both spin channels
/// when split), over the whole energy range of the file.
pub fn csv(d: &Dos, v: &DosView, source: &str) -> String {
    let curves = curves(d, v);
    let scaled = rescaled_note(d).map_or(String::new(), |n| format!("# {n}\n"));
    let mut out = format!("# DOS from {source} ({}), E_F = {}; {}\n{scaled}", d.format, d.fermi_note, orbital::plain(&y_label(d, v)));
    if d.spins == 2 && v.spin == SpinView::Split {
        out.push_str("# spin up and spin down channels as positive numbers, in file order\n");
    }
    let mut head = vec!["E-E_F (eV)".to_string()];
    for c in &curves {
        // "atoms 3, 5–7 d" must stay one column.
        let label = orbital::plain(&c.label).replace(',', ";");
        match c.down {
            Some(_) => {
                head.push(format!("{label} up"));
                head.push(format!("{label} down"));
            }
            None => head.push(label),
        }
    }
    out.push_str(&head.join(","));
    out.push('\n');
    for (k, e) in d.energy.iter().enumerate() {
        let mut row = vec![format!("{e:.6}")];
        for c in &curves {
            row.push(format!("{:.6e}", c.up[k]));
            if let Some(dn) = &c.down {
                row.push(format!("{:.6e}", dn[k]));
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
    use crate::model::dos::{Dos, DosComponent};

    fn sample() -> Dos {
        let e: Vec<f64> = (0..50).map(|k| -5.0 + 0.2 * k as f64).collect();
        let bump = |c: f64| e.iter().map(|x| (-(x - c) * (x - c)).exp()).collect::<Vec<f64>>();
        Dos {
            format: "test",
            system: "MnNi2".into(),
            energy: e.clone(),
            fermi_note: "0 eV".into(),
            efermi: Some(0.0),
            on_path: false,
            spins: 2,
            per: "formula unit",
            file_total: None,
            integrated: None,
            counts_reliable: true,
            rescaled: None,
            notes: Vec::new(),
            components: vec![
                DosComponent {
                    label: "Mn".into(),
                    element: "Mn".into(),
                    concentration: 1.0,
                    sites: 1,
                    orbitals: vec!["s".into(), "d".into()],
                    pdos: vec![vec![bump(-1.0), bump(1.0)], vec![bump(-2.0), bump(2.0)]],
                },
                DosComponent {
                    label: "Ni".into(),
                    element: "Ni".into(),
                    concentration: 1.0,
                    sites: 2,
                    orbitals: vec!["s".into(), "d".into()],
                    pdos: vec![vec![bump(-3.0), bump(-3.0)], vec![bump(-1.5), bump(-1.2)]],
                },
            ],
            sites: None,
        }
    }

    #[test]
    fn a_dos_opens_on_its_states_and_stands_on_zero() {
        // States from −3 to 1 eV on a file from −10 to 10: whole eV round them.
        let mut d = sample();
        d.energy = (0..201).map(|k| -10.0 + 0.1 * k as f64).collect();
        let states: Vec<f64> = d.energy.iter().map(|e| if (-3.0..=1.0).contains(e) { 1.0 } else { 0.0 }).collect();
        for c in &mut d.components {
            c.pdos = vec![vec![states.clone(); 2]; 2];
        }
        let mut v = DosView::for_dos(&d);
        assert_eq!((v.e_min, v.e_max), (-4.0, 2.0));
        let st = crate::rendering::mpl_style::Style::default();
        assert!(crate::rendering::plot::y_limits(&plot(&d, &v, "t"), &st).0 < 0.0, "spin down below zero");
        v.spin = SpinView::Sum;
        assert_eq!(crate::rendering::plot::y_limits(&plot(&d, &v, "t"), &st).0, 0.0);
        // Data that do go below zero are shown.
        let mut p = plot(&d, &v, "t");
        p.lines[1].y[100] = -1.0;
        assert!(crate::rendering::plot::y_limits(&p, &st).0 < -1.0);
        assert_eq!(y_label(&d, &v), "DOS (states/eV/f.u.)");
    }

    /// The same two types as three atoms with s p d columns, non-collinear:
    /// total, then σx = 0, σy = 0, σz = half the total, reversed on Ni.
    fn with_sites(mut d: Dos, channels: usize) -> Dos {
        use crate::model::dos::SiteDos;
        let n = d.energy.len();
        let mut data = Vec::new();
        for atom in 0..3usize {
            for column in 0..9usize {
                for ch in 0..channels {
                    let v = (atom + 1) as f32 * if (4..9).contains(&column) { 1.0 } else { 0.0 };
                    let sign = if atom == 0 { 0.5 } else { -0.5 };
                    let f = match (channels, ch) {
                        (4, 1 | 2) => 0.0,
                        (4, 3) => sign,
                        _ => 1.0,
                    };
                    data.extend(std::iter::repeat_n(v * f, n));
                }
            }
        }
        d.sites = Some(SiteDos {
            elements: vec!["Mn".into(), "Ni".into(), "Ni".into()],
            component: vec![0, 1, 1],
            ls: orbital::column_ls(9).unwrap(),
            channels,
            n_energy: n,
            data,
        });
        d
    }

    #[test]
    fn single_atoms_and_single_orbitals() {
        let d = with_sites(sample(), 2);
        let mut v = DosView::for_dos(&d);
        v.picked = vec![0, 2];
        v.set_resolve(&d, Resolve::Atoms);
        let c = curves(&d, &v);
        assert_eq!(c.iter().map(|c| c.label.as_str()).collect::<Vec<_>>(), vec!["Mn1", "Ni3"]);
        assert!((c[0].up[0] - 5.0).abs() < 1e-9 && (c[1].down.as_ref().unwrap()[0] - 15.0).abs() < 1e-9);
        // Their orbitals: the average of the two, only d has weight.
        v.set_resolve(&d, Resolve::Orbitals(Group::Picked));
        let c = curves(&d, &v);
        assert_eq!(c.iter().map(|c| c.label.as_str()).collect::<Vec<_>>(), vec!["atoms 1, 3 total", "atoms 1, 3 d"]);
        assert!((c[1].up[0] - 10.0).abs() < 1e-9);
        v.single_orbitals = true;
        v.set_resolve(&d, Resolve::Orbitals(Group::Type(1)));
        let c = curves(&d, &v);
        assert_eq!(c.len(), 6);
        assert_eq!((c[1].label.as_str(), c[1].series), ("Ni d<sub>xy</sub>", Some(0)));
        assert!((c[1].up[0] - 2.5).abs() < 1e-9, "the mean of 2 and 3");
        assert!(csv(&d, &v, "t").lines().nth(2).unwrap().contains(",Ni d_xy up,"));
    }

    #[test]
    fn spin_along_an_axis() {
        let mut d = with_sites(sample(), 4);
        d.spins = 1;
        let mut v = DosView::for_dos(&d);
        v.spin = SpinView::Along(2);
        let c = curves(&d, &v);
        assert!(c.iter().all(|c| c.down.is_none()));
        // Mn 2.5; two Ni −5 and −7.5: −10 in all.
        assert!((c[1].up[0] - 2.5).abs() < 1e-9 && (c[2].up[0] + 12.5).abs() < 1e-9);
        assert_eq!(c[0].label, "Sum of atoms");
        assert!((c[0].up[0] + 10.0).abs() < 1e-9);
        assert!(y_label(&d, &v).starts_with("<i>\u{3c3}</i><sub>z</sub> DOS"));
        assert_eq!(plot(&d, &v, "t").hlines.len(), 1);
        v.spin = SpinView::Along(0);
        assert!(curves(&d, &v).iter().all(|c| c.up[0] == 0.0));
    }

    #[test]
    fn total_is_the_weighted_sum_and_per_atom_drops_it() {
        let d = sample();
        let mut v = DosView::for_dos(&d);
        let c = curves(&d, &v);
        assert_eq!(c.len(), 3);
        assert!(c[0].is_total && c[0].down.is_some());
        let k = 20;
        let sum = c[1].up[k] + c[2].up[k];
        assert!((c[0].up[k] - sum).abs() < 1e-12);
        v.per_atom = true;
        assert!(curves(&d, &v).iter().all(|c| !c.is_total));
        v.spin = SpinView::Sum;
        assert!(curves(&d, &v).iter().all(|c| c.down.is_none()));
    }

    #[test]
    fn colours_follow_the_entity() {
        let d = sample();
        let mut v = DosView::for_dos(&d);
        v.hidden[0] = true;
        let c = curves(&d, &v);
        assert_eq!(curve_ink(c.last().unwrap()), Ink::Cycle(1), "Ni keeps its colour when Mn is hidden");
        v.set_resolve(&d, Resolve::Orbitals(Group::Type(1)));
        let labels: Vec<String> = curves(&d, &v).into_iter().map(|c| c.label).collect();
        assert_eq!(labels, vec!["Ni total", "Ni s", "Ni d"]);
    }

    #[test]
    fn the_plot_mirrors_spin_down_and_exports() {
        use crate::rendering::mpl_style::Style;
        use crate::rendering::plot;
        let d = sample();
        let mut v = DosView::for_dos(&d);
        let p = plot(&d, &v, "test");
        // Total, Mn, Ni, each with a spin-down half drawn below zero.
        assert_eq!(p.lines.len(), 6);
        assert_eq!(p.lines.iter().filter(|l| l.label.is_some()).count(), 3);
        assert!(p.lines[1].mirrored && p.lines[1].y[20] <= 0.0 && p.lines[1].fill);
        assert_eq!(p.hlines, vec![RefLine { at: 0.0, dashed: false }]);
        assert_eq!(p.notes.len(), 2);
        v.y_max = Some(3.0);
        assert_eq!(plot(&d, &v, "test").ylim, Some((-3.0, 3.0)));
        v.spin = SpinView::Sum;
        let summed = plot(&d, &v, "test");
        assert!(summed.hlines.is_empty() && summed.notes.is_empty() && summed.lines.len() == 3);
        assert_eq!(summed.ylim.map(|l| l.1), Some(3.0));

        let surface = gtk4::cairo::ImageSurface::create(gtk4::cairo::Format::ARgb32, 600, 400).unwrap();
        let cr = gtk4::cairo::Context::new(&surface).unwrap();
        let f = plot::draw(&cr, &p, &Style::default(), Some(200.0));
        assert!(f.x_at((f.left + f.right) / 2.0).is_some());
        let text = csv(&d, &DosView::for_dos(&d), "test");
        assert!(text.lines().nth(2).unwrap().starts_with("E-E_F (eV),Total up,Total down,Mn up"));
        assert_eq!(text.lines().count(), 3 + 50);
    }
}
