// src/rendering/profile_plot.rs
//
// A field's profile as a `plot::Plot`: its planar average along a lattice
// direction with the macroscopic average, or its values along the line
// between two atoms. For the potential of a slab also the work function, as
// an arrow from E_F to the vacuum level on each side, and what the numbers
// are worth, in words.

use crate::io::chgcar::{ChgcarAtom, Quantity};
use crate::io::run_levels::RunLevels;
use crate::physics::analysis::profile::{self, Profile, Vacuum, FLAT};
use crate::physics::analysis::slice::Field;
use crate::rendering::plot::{GapMark, Ink, Line, Plot, RefLine};
use crate::rendering::slice_plot::Subject;
use nalgebra::Vector3;
use std::rc::Rc;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Along {
    /// The planar average along a (0), b (1) or c (2).
    Axis(usize),
    /// The values on the line between two atoms (from 0), by the shortest way.
    Atoms([usize; 2]),
}

#[derive(Clone, Debug)]
pub struct ProfileView {
    pub along: Along,
    /// Length of the macroscopic average, Å; 0: none.
    pub smooth: f64,
    /// Energies of a potential from this (E_F); None: as in the file.
    pub efermi: Option<f64>,
    /// Lines at the heights of the atoms.
    pub planes: bool,
}

/// A profile ready to draw.
#[derive(Debug)]
pub struct Made {
    pub plot: Plot,
    /// One line about it, or more.
    pub report: String,
}

/// The direction a slab's vacuum is along: the axis with the widest gap
/// between atoms, if any gap counts as a vacuum; else c.
pub fn natural_axis(field: &Field, atoms: &[ChgcarAtom]) -> usize {
    (0..3)
        .filter_map(|a| {
            let v = vacuum_of(field, atoms, a, &profile::planar_average(field, a))?;
            Some((a, v.to - v.from))
        })
        .max_by(|x, y| x.1.total_cmp(&y.1))
        .map_or(2, |x| x.0)
}

fn vacuum_of(field: &Field, atoms: &[ChgcarAtom], axis: usize, p: &Profile) -> Option<Vacuum> {
    let period = profile::height(field, axis);
    let heights: Vec<f64> = atoms.iter().map(|a| a.frac_coords[axis] * period).collect();
    profile::vacuum(p, period, &heights)
}

pub fn build(field: &Field, atoms: &[ChgcarAtom], about: &Subject, levels: &RunLevels, v: &ProfileView) -> Result<Made, String> {
    let label = about.label();
    let potential = about.quantity == Quantity::Potential && !about.difference;
    let zero = v.efermi.filter(|_| potential).unwrap_or(0.0);
    let ylabel = if potential && v.efermi.is_some() { "<i>V</i> \u{2212} <i>E</i><sub>F</sub> (eV)".to_string() } else { label.clone() };
    let what = about.channel.title(about.quantity, about.spin_polarized);
    let mut provenance = vec![format!("{what}{} from {}", if about.difference { ", difference," } else { "" }, about.source)];
    let line = |x: Rc<Vec<f64>>, y: Vec<f64>, ink: usize, name: &str, named: bool| Line {
        label: named.then(|| name.to_string()),
        readout: Some(name.to_string()),
        ..Line::plain(x, y, Ink::Cycle(ink))
    };
    let axis = match v.along {
        Along::Axis(a) => a.min(2),
        Along::Atoms([i, j]) => {
            let (Some(a), Some(b)) = (atoms.get(i), atoms.get(j)) else { return Err("there are no such atoms".into()) };
            let from = Vector3::from(a.frac_coords);
            let nearest = crate::utils::geometry::NearestImage::new(&field.to_cart).ok_or("the cell is singular")?;
            let d = nearest.shortest(field.to_cart * (Vector3::from(b.frac_coords) - from));
            if d.norm() < 1e-6 {
                return Err("Type two different atoms, e.g. 1, 4.".into());
            }
            let p = profile::along(field, from, from + field.to_frac * d, 401);
            let names = [format!("{}{}", a.element, i + 1), format!("{}{}", b.element, j + 1)];
            provenance.push(format!("On the straight line from {} to {}, {:.4} \u{c5}", names[0], names[1], d.norm()));
            let ends = p.y.iter().copied().fold((f64::MAX, f64::MIN), |a, y| (a.0.min(y), a.1.max(y)));
            let least = (0..p.y.len()).min_by(|a, b| p.y[*a].total_cmp(&p.y[*b])).unwrap_or(0);
            let unit = label.rsplit_once('(').map_or("", |u| u.1.trim_end_matches(')'));
            let report = format!(
                "{} to {}: {:.4} \u{c5}; {:.4} \u{2026} {:.4} {}, lowest {:.3} \u{c5} from {}",
                names[0],
                names[1],
                d.norm(),
                ends.0 - zero,
                ends.1 - zero,
                crate::model::orbital::plain(unit).replace('_', ""),
                p.x[least],
                names[0]
            );
            let y = p.y.iter().map(|y| y - zero).collect();
            let plot = Plot {
                xlabel: format!("Distance from {} to {} (\u{c5})", names[0], names[1]),
                ylabel,
                xlim: (0.0, d.norm()),
                lines: vec![line(Rc::new(p.x), y, 0, &what, false)],
                provenance,
                ..Default::default()
            };
            return Ok(Made { plot, report });
        }
    };

    let p = profile::planar_average(field, axis);
    let (n, period) = (p.y.len(), profile::height(field, axis));
    let vacuum = vacuum_of(field, atoms, axis, &p);
    // A slab stands in the middle: the figure starts in the vacuum's.
    let first = vacuum.map_or(0, |c| (0.5 * (c.from + c.to) / period * n as f64).round() as usize % n);
    let start = first as f64 * period / n as f64;
    let x = Rc::new((0..=n).map(|i| i as f64 * period / n as f64).collect::<Vec<f64>>());
    let rolled = |y: &[f64]| (0..=n).map(|i| y[(i + first) % n] - zero).collect::<Vec<f64>>();
    let mut lines = vec![line(x.clone(), rolled(&p.y), 0, "Planar average", v.smooth > 0.0)];
    if v.smooth > 0.0 {
        let m = profile::macroscopic(&p, period, v.smooth);
        lines.push(line(x.clone(), rolled(&m), 1, &format!("Macroscopic average ({} \u{c5})", (v.smooth * 100.0).round() / 100.0), true));
        lines[0].width = 0.7;
    }
    let letter = ["a", "b", "c"][axis];
    provenance.push(format!("Averaged over the planes across {letter}; distances along their normal, {period:.4} \u{c5} per period"));
    if start > 0.0 {
        provenance.push(format!("The figure starts {start:.4} \u{c5} from the cell's origin, in the middle of the vacuum"));
    }
    let mean = p.y.iter().sum::<f64>() / n as f64;
    let mut report = vec![format!("Average along {letter} (planes {period:.3} \u{c5} apart): mean {:.4}, {:.4} \u{2026} {:.4}", mean - zero, low(&p.y) - zero, high(&p.y) - zero)];
    let mut plot = Plot {
        xlabel: format!("Distance along <i>{letter}</i> (\u{c5})"),
        ylabel,
        xlim: (0.0, period),
        lines,
        ..Default::default()
    };
    if v.planes {
        let mut at: Vec<f64> = atoms.iter().map(|a| (a.frac_coords[axis] * period - start).rem_euclid(period)).collect();
        at.sort_by(f64::total_cmp);
        at.dedup_by(|a, b| (*a - *b).abs() < 0.05);
        plot.vlines = at.into_iter().map(|at| RefLine { at, dashed: false }).collect();
    }
    if potential {
        if v.efermi.is_some() {
            plot.hlines.push(RefLine { at: 0.0, dashed: true });
        }
        report.extend(slab_report(vacuum.as_ref(), levels, v.efermi, axis));
        if let (Some(c), Some(ef)) = (vacuum, v.efermi) {
            let two = (c.levels[0] - c.levels[1]).abs() > 0.01;
            // The vacuum above the slab is at the figure's right.
            let off = 0.12 * (c.to - c.from);
            for (side, x) in [(0, period - off), (1, off)] {
                if side == 0 || two {
                    let phi = c.levels[side] - ef;
                    let about = if c.drift[side] > FLAT { "\u{2248} " } else { "" };
                    plot.gaps.push(GapMark { from: (x, 0.0), to: (x, phi), text: format!("{about}{phi:.2} eV"), arrow: true });
                }
            }
        }
    }
    plot.provenance = provenance;
    // Minus signs, as in the figure.
    Ok(Made { plot, report: report.join("\n").replace(" -", " \u{2212}") })
}

fn low(y: &[f64]) -> f64 {
    y.iter().copied().fold(f64::INFINITY, f64::min)
}

fn high(y: &[f64]) -> f64 {
    y.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

/// The vacuum level, the work function and what may be wrong with them.
fn slab_report(vacuum: Option<&Vacuum>, levels: &RunLevels, efermi: Option<f64>, axis: usize) -> Vec<String> {
    let Some(c) = vacuum else {
        return vec!["No vacuum along this direction (no gap of 8 \u{c5} between atoms), so no work function".into()];
    };
    let mut out = Vec::new();
    let two = (c.levels[0] - c.levels[1]).abs() > 0.01;
    let sides: &[(usize, &str)] = if two { &[(0, "above the slab: "), (1, "below it: ")] } else { &[(0, "")] };
    for (side, name) in sides {
        let level = c.levels[*side];
        let mut s = match efermi {
            Some(ef) => format!("Work function {name}{:.3} eV (vacuum level {level:.3} eV, E_F {ef:.3} eV)", level - ef),
            None => format!("Vacuum level {name}{level:.3} eV; no E_F was found beside the file, type it for the work function"),
        };
        if let (Some((v, l)), Some(_)) = (levels.edges, efermi) {
            // E_F is anywhere in a gap.
            s.push_str(&format!("; with a band gap: ionisation energy {:.3} eV, electron affinity {:.3} eV", level - v, level - l));
        }
        out.push(s);
    }
    let drift = c.drift[0].max(if two { c.drift[1] } else { 0.0 });
    if drift > FLAT {
        out.push(if levels.xc == Some(true) {
            format!(
                "The vacuum is not flat: the potential still varies by {drift:.2} eV in it, and so uncertain is the level. The file holds the \
                 exchange-correlation potential too, which dies away slowly: write the electrostatic one (VASP: LVHAR = .TRUE. instead of \
                 LVTOT; pp.x: plot_num = 11)"
            )
        } else {
            format!(
                "The vacuum is not flat: the potential still varies by {drift:.2} eV in it, and so uncertain is the level. The vacuum may be too \
                 thin, or a dipole of the slab puts a field in it (VASP: LDIPOL = .TRUE., IDIPOL = {})",
                axis + 1
            )
        });
    } else if two {
        out.push(format!("The two sides differ by {:.3} eV: the slab has a dipole", (c.levels[0] - c.levels[1]).abs()));
    }
    out
}

/// The curves as CSV.
pub fn csv(m: &Made) -> String {
    let mut out: String = m.plot.provenance.iter().map(|l| format!("# {l}\n")).collect();
    let plain = |s: &str| crate::model::orbital::plain(s).replace(',', ";");
    out.push_str(&plain(&m.plot.xlabel));
    for l in &m.plot.lines {
        out.push_str(&format!(",{}", plain(&format!("{}: {}", l.readout.as_deref().unwrap_or(""), m.plot.ylabel))));
    }
    out.push('\n');
    let x = m.plot.lines.first().map(|l| l.x.clone()).unwrap_or_default();
    for (i, x) in x.iter().enumerate() {
        out.push_str(&format!("{x:.6}"));
        for l in &m.plot.lines {
            out.push_str(&format!(",{:.8e}", l.y[i]));
        }
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::analysis::charge_density::DensityChannel;

    /// A slab at z = 10 of a 20 Å cell: −8 eV in it, `up` and `down` beside.
    fn slab(up: f64, down: f64) -> (Field, Vec<ChgcarAtom>) {
        let n = [2, 2, 200];
        let mut data = Vec::new();
        for k in 0..n[2] {
            let z = 0.1 * k as f64;
            let v = if (8.0..=12.0).contains(&z) { -8.0 } else if z > 12.0 { up } else { down };
            data.extend([v; 4]);
        }
        let field = Field::new(data, n, &[[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 20.0]]).unwrap();
        let atom = |z: f64| ChgcarAtom { element: "Hf".into(), frac_coords: [0.0, 0.0, z / 20.0] };
        (field, vec![atom(9.0), atom(11.0)])
    }

    fn about(quantity: Quantity) -> Subject {
        Subject { quantity, channel: DensityChannel::Total, normalized: true, difference: false, spin_polarized: false, source: "LOCPOT".into() }
    }

    const VIEW: ProfileView = ProfileView { along: Along::Axis(2), smooth: 0.0, efermi: Some(-3.0), planes: true };

    #[test]
    fn a_slab_with_its_work_function() {
        let (f, atoms) = slab(3.0, 3.0);
        assert_eq!(natural_axis(&f, &atoms), 2);
        let levels = RunLevels { efermi: Some((-3.0, "DOSCAR".into())), edges: Some((-3.5, -2.0)), xc: Some(false) };
        let m = build(&f, &atoms, &about(Quantity::Potential), &levels, &VIEW).unwrap();
        assert!(m.report.contains("Work function 6.000 eV (vacuum level 3.000 eV, E_F \u{2212}3.000 eV)"), "{}", m.report);
        assert!(m.report.contains("ionisation energy 6.500 eV, electron affinity 5.000 eV") && !m.report.contains("not flat"));
        assert_eq!((m.plot.gaps.len(), m.plot.gaps[0].text.as_str()), (1, "6.00 eV"));
        // The slab is in the middle, energies are from E_F.
        assert_eq!(m.plot.vlines.iter().map(|l| (10.0 * l.at).round() / 10.0).collect::<Vec<_>>(), [9.0, 11.0]);
        assert!((m.plot.lines[0].y[100] + 5.0).abs() < 1e-9 && (m.plot.lines[0].y[0] - 6.0).abs() < 1e-9);
        assert_eq!(csv(&m).lines().filter(|l| !l.starts_with('#')).count(), 202);
        // Without E_F: the file's numbers, and no arrow.
        let m = build(&f, &atoms, &about(Quantity::Potential), &RunLevels::default(), &ProfileView { efermi: None, ..VIEW }).unwrap();
        assert!(m.plot.gaps.is_empty() && m.report.contains("no E_F was found") && m.plot.ylabel == "<i>V</i> (eV)");
    }

    #[test]
    fn a_dipole_and_a_wavy_vacuum_are_told() {
        let (f, atoms) = slab(3.0, 4.0);
        let m = build(&f, &atoms, &about(Quantity::Potential), &RunLevels::default(), &VIEW).unwrap();
        assert_eq!(m.plot.gaps.len(), 2);
        assert!(m.report.contains("differ by 1.000 eV: the slab has a dipole"), "{}", m.report);
        // The atoms' vacuum is measured where the slab still is.
        let near = vec![ChgcarAtom { element: "Hf".into(), frac_coords: [0.0, 0.0, 0.2] }];
        let xc = RunLevels { xc: Some(true), ..Default::default() };
        let m = build(&f, &near, &about(Quantity::Potential), &xc, &VIEW).unwrap();
        assert!(m.report.contains("LVHAR") && m.plot.gaps[0].text.starts_with('\u{2248}'), "{}", m.report);
    }

    #[test]
    fn between_two_atoms_by_the_shortest_way() {
        let (f, mut atoms) = slab(3.0, 3.0);
        atoms.push(ChgcarAtom { element: "S".into(), frac_coords: [0.0, 0.0, 0.95] });
        atoms.push(ChgcarAtom { element: "S".into(), frac_coords: [0.0, 0.0, 0.05] });
        let view = ProfileView { along: Along::Atoms([2, 3]), ..VIEW };
        let m = build(&f, &atoms, &about(Quantity::Density), &RunLevels::default(), &view).unwrap();
        assert!((m.plot.xlim.1 - 2.0).abs() < 1e-9, "across the cell's edge");
        assert_eq!(m.plot.xlabel, "Distance from S3 to S4 (\u{c5})");
        assert!(m.report.starts_with("S3 to S4: 2.0000 \u{c5}") && m.plot.gaps.is_empty(), "{}", m.report);
        assert!(build(&f, &atoms, &about(Quantity::Density), &RunLevels::default(), &ProfileView { along: Along::Atoms([1, 1]), ..VIEW }).is_err());
    }
}
