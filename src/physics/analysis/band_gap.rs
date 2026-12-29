// src/physics/analysis/band_gap.rs
//
// The band gap of a band structure: the band edges, where on the path they
// are, and whether the gap is direct.
//
// Which bands are filled comes from the number of electrons when the file
// gives it: N filled bands, all of them below all the others, make a gap; if
// no such N exists the crystal is a metal (or the gap closes on this path).
// That does not depend on E_F, which a run places anywhere in the gap or, for
// a non-self-consistent run, a little wrong. Without the count the bands are
// split at E_F.
//
// A path is not the whole zone: an edge can lie off it. When the
// self-consistent run is known its k-mesh is a second look at the same bands
// (`BandGap::mesh`).

use crate::model::bands::Bands;

/// Energies closer than this are the same, eV.
const SAME: f64 = 1e-3;
/// How far a filled band may reach past E_F, when only E_F is known, eV.
const PAST_EF: f64 = 0.01;

/// A band edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edge {
    pub spin: usize,
    pub band: usize,
    /// K-point of the file (the first with this energy).
    pub k: usize,
    /// eV, absolute.
    pub energy: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gap {
    pub vbm: Edge,
    pub cbm: Edge,
    /// The smallest gap at one k-point: its k-point and size, eV.
    pub direct: (usize, f64),
}

impl Gap {
    pub fn size(&self) -> f64 {
        self.cbm.energy - self.vbm.energy
    }

    pub fn is_direct(&self) -> bool {
        self.direct.1 <= self.size() + SAME
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct BandGap {
    /// Between the filled and the empty bands of all spins; None: a metal.
    pub whole: Option<Gap>,
    /// Of each spin channel, with two of them.
    pub spins: Vec<Option<Gap>>,
    /// The gap on the self-consistent run's mesh, eV (negative: the bands
    /// overlap), when that run is known.
    pub mesh: Option<f64>,
}

/// Lowest and highest energy of each band: `[spin][band]`.
pub fn ranges(energy: &[Vec<Vec<f64>>]) -> Vec<Vec<(f64, f64)>> {
    let range = |b: &Vec<f64>| b.iter().filter(|e| e.is_finite()).fold((f64::INFINITY, f64::NEG_INFINITY), |a, e| (a.0.min(*e), a.1.max(*e)));
    energy.iter().map(|s| s.iter().map(range).collect()).collect()
}

/// Filled bands per spin when `n` bands lie below all the others.
fn split_by_count(r: &[Vec<(f64, f64)>], n: usize) -> Option<Vec<usize>> {
    let mut all: Vec<(f64, f64, usize)> = r.iter().enumerate().flat_map(|(s, b)| b.iter().map(move |(lo, hi)| (*lo, *hi, s))).collect();
    if n == 0 || n >= all.len() {
        return None;
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let top = all[..n].iter().fold(f64::NEG_INFINITY, |m, b| m.max(b.1));
    (all[n].0 > top + SAME).then(|| (0..r.len()).map(|s| all[..n].iter().filter(|b| b.2 == s).count()).collect())
}

/// Top of the filled and bottom of the empty bands from each band's range
/// (`[spin][band]`), when `electrons` fill whole bands with a gap above.
pub fn edges(r: &[Vec<(f64, f64)>], electrons: f64, two_per_band: bool) -> Option<(f64, f64)> {
    let n = if two_per_band { 0.5 * electrons } else { electrons };
    let filled = ((n - n.round()).abs() < 0.02).then(|| split_by_count(r, n.round() as usize)).flatten()?;
    let top = r.iter().zip(&filled).flat_map(|(b, n)| &b[..*n]).fold(f64::NEG_INFINITY, |m, b| m.max(b.1));
    let bottom = r.iter().zip(&filled).flat_map(|(b, n)| &b[*n..]).fold(f64::INFINITY, |m, b| m.min(b.0));
    Some((top, bottom))
}

/// Filled bands of one spin when no band crosses `ef`.
fn split_at(r: &[(f64, f64)], ef: f64) -> Option<usize> {
    let n = r.iter().filter(|b| 0.5 * (b.0 + b.1) < ef).count();
    let clear = r.iter().enumerate().all(|(i, b)| if i < n { b.1 <= ef + PAST_EF } else { b.0 >= ef - PAST_EF });
    let open = n > 0 && n < r.len() && r[n].0 > r[..n].iter().fold(f64::NEG_INFINITY, |m, b| m.max(b.1)) + SAME;
    (clear && open).then_some(n)
}

/// The gap of `spins` above `filled` bands each.
fn gap_of(b: &Bands, spins: &[usize], filled: &[usize]) -> Option<Gap> {
    let nk = b.kpoints.len();
    // The highest filled (`up`: lowest empty) state at each k-point.
    let edge = |k: usize, empty: bool| -> Option<Edge> {
        spins
            .iter()
            .filter_map(|&s| {
                let n = *filled.get(s)?;
                let bands = b.energy.get(s)?.iter().enumerate();
                let own = bands.filter(|(i, _)| (*i >= n) == empty).filter_map(|(i, e)| Some((i, *e.get(k)?))).filter(|e| e.1.is_finite());
                let own: Vec<(usize, f64)> = own.collect();
                let best = own.iter().copied().reduce(|a, c| if (c.1 < a.1) == empty && c.1 != a.1 { c } else { a })?;
                // Of bands that touch there the one next to the gap: beside
                // the k-point it is the edge.
                let touching = own.iter().filter(|b| (b.1 - best.1).abs() < SAME).map(|b| b.0);
                let band = if empty { touching.min() } else { touching.max() };
                Some(Edge { spin: s, band: band.unwrap_or(best.0), k, energy: best.1 })
            })
            .reduce(|a, c| if (c.energy < a.energy) == empty && c.energy != a.energy { c } else { a })
    };
    let (mut vbm, mut cbm, mut direct): (Option<Edge>, Option<Edge>, Option<(usize, f64)>) = (None, None, None);
    for k in 0..nk {
        let (Some(v), Some(c)) = (edge(k, false), edge(k, true)) else { continue };
        if vbm.is_none_or(|e| v.energy > e.energy + 1e-6) {
            vbm = Some(v);
        }
        if cbm.is_none_or(|e| c.energy < e.energy - 1e-6) {
            cbm = Some(c);
        }
        if direct.is_none_or(|d| c.energy - v.energy < d.1 - 1e-6) {
            direct = Some((k, c.energy - v.energy));
        }
    }
    Some(Gap { vbm: vbm?, cbm: cbm?, direct: direct? }).filter(|g| g.size() > SAME)
}

/// The k-points of the two edges, of those with the same energy the pair
/// nearest each other on the path.
pub fn nearest_edges(b: &Bands, g: &Gap) -> (usize, usize) {
    let all = |e: &Edge| -> Vec<usize> {
        let band = &b.energy[e.spin][e.band];
        (0..band.len()).filter(|&k| (band[k] - e.energy).abs() < SAME).collect()
    };
    let (v, c) = (all(&g.vbm), all(&g.cbm));
    let apart = |p: &(usize, usize)| (b.distance[p.0] - b.distance[p.1]).abs();
    let pairs = v.iter().flat_map(|v| c.iter().map(move |c| (*v, *c)));
    pairs.reduce(|a, p| if apart(&p) < apart(&a) - 1e-9 { p } else { a }).unwrap_or((g.vbm.k, g.cbm.k))
}

pub fn analyze(b: &Bands) -> BandGap {
    let r = ranges(&b.energy);
    let per_band = if b.energy.len() == 1 && !b.noncollinear { 2.0 } else { 1.0 };
    let filled = match b.electrons {
        Some(n) => {
            let n = n / per_band;
            // Half-filled bands are a metal whatever they look like here.
            ((n - n.round()).abs() < 0.02).then(|| split_by_count(&r, n.round() as usize)).flatten()
        }
        None => r.iter().map(|s| split_at(s, b.reference())).collect(),
    };
    let all: Vec<usize> = (0..r.len()).collect();
    let whole = filled.as_ref().and_then(|f| gap_of(b, &all, f));
    let spins = if r.len() < 2 {
        Vec::new()
    } else {
        all.iter()
            .map(|&s| {
                // In a metal one channel can still have a gap: a half-metal.
                let n = filled.as_ref().filter(|_| whole.is_some()).map(|f| f[s]).or_else(|| split_at(&r[s], b.reference()))?;
                let mut f = vec![0; r.len()];
                f[s] = n;
                gap_of(b, &[s], &f)
            })
            .collect()
    };
    let mesh = match (&b.scf_ranges, &filled, whole) {
        (Some(m), Some(f), Some(_)) if m.len() == r.len() && m.iter().zip(&r).all(|(a, b)| a.len() == b.len()) => {
            let (mut v, mut c) = (f64::NEG_INFINITY, f64::INFINITY);
            for (bands, n) in m.iter().zip(f) {
                bands[..*n].iter().for_each(|x| v = v.max(x.1));
                bands[*n..].iter().for_each(|x| c = c.min(x.0));
            }
            Some(c - v).filter(|g| g.is_finite())
        }
        _ => None,
    };
    BandGap { whole, spins, mesh }
}

/// The name of k-point `k` when it is a corner of the path.
fn corner_name(b: &Bands, k: usize) -> Option<String> {
    let same = |a: &[f64; 3], c: &[f64; 3]| a.iter().zip(c).all(|(x, y)| (x - y).abs() < 1e-6);
    b.corners.iter().find_map(|(at, label)| {
        let (here, next) = label.split_once('|').unwrap_or((label, ""));
        if same(&b.kpoints[*at], &b.kpoints[k]) {
            Some(here)
        } else if !next.is_empty() && b.kpoints.get(at + 1).is_some_and(|q| same(q, &b.kpoints[k])) {
            Some(next)
        } else {
            None
        }
        .filter(|l| !l.is_empty())
        .map(String::from)
    })
}

/// Where k-point `k` is: "M", or "Γ–M (0.312, 0, 0)" between two corners.
pub fn place(b: &Bands, k: usize) -> String {
    if let Some(name) = corner_name(b, k) {
        return name;
    }
    let number = |v: f64| {
        let s = format!("{v:.3}").trim_end_matches('0').trim_end_matches('.').replace('-', "\u{2212}");
        if s == "\u{2212}0" { "0".to_string() } else { s }
    };
    let at = b.kpoints[k].map(number).join(", ");
    let before = b.corners.iter().rev().find(|c| c.0 <= k).map(|c| c.1.rsplit('|').next().unwrap_or("").to_string());
    let after = b.corners.iter().find(|c| c.0 >= k).map(|c| c.1.split('|').next().unwrap_or("").to_string());
    match (before, after) {
        (Some(a), Some(c)) if !a.is_empty() && !c.is_empty() => format!("{a}\u{2013}{c} ({at})"),
        _ => format!("({at})"),
    }
}

/// Every place an edge is reached, by name; the first alone when it is not
/// at corners.
fn places(b: &Bands, e: &Edge) -> String {
    let band = &b.energy[e.spin][e.band];
    let mut names: Vec<String> = Vec::new();
    for k in (0..band.len()).filter(|&k| (band[k] - e.energy).abs() < SAME) {
        if let Some(n) = corner_name(b, k).filter(|n| !names.contains(n)) {
            names.push(n);
        }
    }
    if corner_name(b, e.k).is_none() || names.is_empty() { place(b, e.k) } else { names.join(", ") }
}

/// ħ²/m_e, eV Å².
const HBAR2_ME: f64 = 7.619_964_231;
/// A parabola is laid through the band to this far (eV) from the edge, or a
/// k-point farther: with fewer the last digit of the file decides the mass.
const REACH: f64 = 0.03;

/// The effective masses at a band edge, in electron masses, along the path
/// each way from it: (the corner it runs towards, mass). A valence band's
/// (a hole's) are given positive. From a least-squares parabola through the
/// first 30 meV of the band (three k-points at least), so only as good as the
/// path is fine; nothing for a direction where the band is flat or the path
/// too short.
pub fn masses(b: &Bands, e: &Edge, hole: bool) -> Vec<(String, f64)> {
    let band = &b.energy[e.spin][e.band];
    let same = |k: usize| b.kpoints[k].iter().zip(&b.kpoints[e.k]).all(|(x, y)| (x - y).abs() < 1e-6);
    let mut out: Vec<(String, f64)> = Vec::new();
    for from in (0..band.len()).filter(|&k| same(k)) {
        for step in [-1isize, 1] {
            // Along one straight piece of the path: to its corner, or a jump.
            let mut at = vec![from];
            while let Some(k) = usize::try_from(at[at.len() - 1] as isize + step).ok().filter(|k| *k < band.len()) {
                let last = at[at.len() - 1];
                let ended = (b.distance[k] - b.distance[last]).abs() < 1e-6 || b.jump[k.max(last)] || (last != from && b.corners.iter().any(|c| c.0 == last));
                if ended || at.len() >= 3 && (band[last] - e.energy).abs() > REACH {
                    break;
                }
                at.push(k);
            }
            if at.len() < 3 {
                continue;
            }
            let x: Vec<f64> = at.iter().map(|k| (b.distance[*k] - b.distance[from]).abs()).collect();
            let y: Vec<f64> = at.iter().map(|k| band[*k] - e.energy).collect();
            let Some(a) = curvature(&x, &y) else { continue };
            let mass = HBAR2_ME / (2.0 * a) * if hole { -1.0 } else { 1.0 };
            let towards = if step > 0 { b.corners.iter().find(|c| c.0 > from) } else { b.corners.iter().rev().find(|c| c.0 < from) };
            let name = towards.map(|c| if step > 0 { c.1.split('|').next() } else { c.1.rsplit('|').next() }.unwrap_or("").to_string()).unwrap_or_default();
            if mass.is_finite() && mass.abs() < 100.0 && !out.iter().any(|o| o.0 == name) {
                out.push((name, mass));
            }
        }
    }
    out
}

/// a of the least-squares y = c + b x + a x².
fn curvature(x: &[f64], y: &[f64]) -> Option<f64> {
    // In units of the range, which keeps the sums alike.
    let r = x.iter().copied().fold(0.0, f64::max);
    let m = nalgebra::DMatrix::from_fn(x.len(), 3, |i, j| (x[i] / r).powi(j as i32));
    let c = m.svd(true, true).solve(&nalgebra::DVector::from_column_slice(y), 1e-12).ok()?;
    Some(c[2] / (r * r))
}

/// The band edges and effective masses, for the Structure Info tab.
pub fn report(b: &Bands, g: &BandGap) -> String {
    let mut out = describe(b, g);
    let Some(w) = g.whole else { return out };
    out.push_str(&format!("\nValence band top {:.4} eV, conduction band bottom {:.4} eV (absolute)", w.vbm.energy, w.cbm.energy));
    for (e, hole) in [(w.vbm, true), (w.cbm, false)] {
        let m: Vec<String> = masses(b, &e, hole).iter().map(|(to, m)| format!("{m:.2} m_e towards {}", if to.is_empty() { "?" } else { to })).collect();
        if !m.is_empty() {
            let what = if hole { "Hole" } else { "Electron" };
            out.push_str(&format!("\n{what} mass at {} (parabola through the first {:.0} meV): {}", place(b, e.k), 1000.0 * REACH, m.join(", ")));
        }
    }
    out
}

fn describe_one(b: &Bands, g: &Gap) -> String {
    let kind = if g.is_direct() { "direct" } else { "indirect" };
    let mut s = format!("{:.3} eV, {kind}: valence band top at {}, conduction band bottom at {}", g.size(), places(b, &g.vbm), places(b, &g.cbm));
    if !g.is_direct() {
        s.push_str(&format!("; smallest direct gap {:.3} eV at {}", g.direct.1, place(b, g.direct.0)));
    }
    s
}

/// The gap in words, one line, for the window and the Structure Info tab.
pub fn describe(b: &Bands, g: &BandGap) -> String {
    let names = ["spin up", "spin down"];
    let mut out = match &g.whole {
        Some(w) => format!("Band gap {}", describe_one(b, w)),
        None => match g.spins.as_slice() {
            [Some(x), None] | [None, Some(x)] => {
                let s = x.vbm.spin;
                format!("Half-metal on this path: {} has a gap of {}", names[s.min(1)], describe_one(b, x))
            }
            _ => "Metal: no gap between filled and empty bands on this path".into(),
        },
    };
    if let (Some(w), [Some(u), Some(d)]) = (&g.whole, g.spins.as_slice()) {
        if (u.size() - d.size()).abs() > SAME || w.vbm.spin != w.cbm.spin {
            out.push_str(&format!(". Spin up {}. Spin down {}", describe_one(b, u), describe_one(b, d)));
        }
    }
    if let (Some(w), Some(m)) = (&g.whole, g.mesh) {
        if m < w.size() - 5e-3 {
            out.push_str(&if m > 0.0 {
                format!(". On the self-consistent run's k-mesh it is only {m:.3} eV: a band edge lies off this path")
            } else {
                ". On the self-consistent run's k-mesh the bands overlap: a band edge lies off this path".to_string()
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Γ–X–M with 5 k-points, bands given as energies per k-point.
    fn bands(energy: Vec<Vec<Vec<f64>>>, electrons: Option<f64>, ef: f64) -> Bands {
        Bands {
            format: "test",
            system: String::new(),
            efermi: Some(ef),
            scf_efermi: None,
            scf_ranges: None,
            electrons,
            noncollinear: false,
            spins: energy.len(),
            kpoints: vec![[0.0; 3], [0.25, 0.0, 0.0], [0.5, 0.0, 0.0], [0.5, 0.25, 0.0], [0.5, 0.5, 0.0]],
            distance: vec![0.0, 1.0, 2.0, 3.0, 4.0],
            jump: vec![false; 5],
            corners: vec![(0, "\u{0393}".into()), (2, "X".into()), (4, "M".into())],
            energy,
            weights: None,
            components: Vec::new(),
            elements: Vec::new(),
            notes: Vec::new(),
        }
    }

    #[test]
    fn an_indirect_gap_and_where_it_is() {
        // E_F is wrong (inside the valence band): the count decides.
        let b = bands(vec![vec![vec![-1.0, 0.2, 0.0, -0.5, -1.0], vec![3.0, 2.5, 2.0, 1.5, 1.2]]], Some(2.0), 0.1);
        let g = analyze(&b);
        let w = g.whole.unwrap();
        assert_eq!((w.vbm.k, w.cbm.k, w.is_direct()), (1, 4, false));
        assert!((w.size() - 1.0).abs() < 1e-12 && (w.direct.1 - 2.0).abs() < 1e-12);
        let text = describe(&b, &g);
        assert!(text.contains("1.000 eV, indirect: valence band top at \u{0393}\u{2013}X (0.25, 0, 0), conduction band bottom at M"), "{text}");
    }

    #[test]
    fn of_touching_bands_the_edge_is_the_outer_one() {
        // Light and heavy holes meet at Γ.
        let light = vec![0.0, -0.8, -1.5, -2.0, -2.5];
        let heavy = vec![0.0, -0.1, -0.4, -0.6, -0.9];
        let b = bands(vec![vec![light, heavy, vec![1.0, 1.5, 2.0, 2.0, 2.0]]], Some(4.0), 0.0);
        assert_eq!(analyze(&b).whole.unwrap().vbm.band, 1);
        assert_eq!(nearest_edges(&b, &analyze(&b).whole.unwrap()), (0, 0));
    }

    #[test]
    fn a_direct_gap_at_two_equal_corners() {
        let b = bands(vec![vec![vec![0.0, -0.5, -0.2, -0.5, 0.0], vec![1.0, 2.0, 1.4, 2.0, 1.0]]], Some(2.0), 0.0);
        let g = analyze(&b);
        assert!(g.whole.unwrap().is_direct());
        assert!(describe(&b, &g).contains("direct: valence band top at \u{0393}, M"), "{}", describe(&b, &g));
        // The same by E_F alone, which sits on the valence band's top.
        assert_eq!(analyze(&bands(b.energy.clone(), None, 0.0)).whole, g.whole);
    }

    #[test]
    fn metals_are_metals() {
        // One electron: a half-filled band under an empty one.
        let e = vec![vec![vec![-1.0, 0.0, 1.0, 0.0, -1.0], vec![3.0; 5]]];
        assert_eq!(analyze(&bands(e.clone(), Some(1.0), 0.0)), BandGap::default());
        assert_eq!(analyze(&bands(e, None, 0.0)).whole, None);
        // Two electrons in overlapping bands: a semimetal.
        let e = vec![vec![vec![-1.0, 0.0, 1.0, 0.0, -1.0], vec![0.5, 0.6, 1.2, 0.6, 0.7]]];
        let b = bands(e, Some(2.0), 0.6);
        assert!(describe(&b, &analyze(&b)).starts_with("Metal"));
    }

    #[test]
    fn spins_have_their_own_gaps() {
        let up = vec![vec![-1.0; 5], vec![-0.2, -0.3, -0.4, -0.3, -0.2], vec![3.0; 5]];
        let down = vec![vec![-0.8; 5], vec![1.0, 1.2, 1.4, 1.2, 1.1], vec![4.0; 5]];
        // Three electrons, two of them up.
        let b = bands(vec![up.clone(), down], Some(3.0), 0.0);
        let g = analyze(&b);
        let w = g.whole.unwrap();
        assert_eq!((w.vbm.spin, w.cbm.spin), (0, 1));
        assert!((w.size() - 1.2).abs() < 1e-12 && (g.spins[0].unwrap().size() - 3.2).abs() < 1e-12);
        // Spin down crosses E_F: a half-metal.
        let b = bands(vec![up, vec![vec![-0.8; 5], vec![-1.0, 0.0, 1.0, 0.0, -1.0], vec![4.0; 5]]], Some(3.4), 0.0);
        let g = analyze(&b);
        assert!(g.whole.is_none() && g.spins[0].is_some() && g.spins[1].is_none());
        assert!(describe(&b, &g).starts_with("Half-metal on this path: spin up has a gap of 3.2"), "{}", describe(&b, &g));
    }

    #[test]
    fn effective_masses_of_parabolas() {
        // m = 0.5 up from X towards M, 2 for the holes.
        let x = [2.0, 1.0, 0.0, 1.0, 2.0f64];
        let parabola = |m: f64| x.iter().map(|d| HBAR2_ME / (2.0 * m) * d * d).collect::<Vec<f64>>();
        let b = bands(vec![vec![parabola(-2.0), parabola(0.5).iter().map(|e| e + 1.0).collect()]], Some(2.0), 0.0);
        let g = analyze(&b).whole.unwrap();
        let m = masses(&b, &g.cbm, false);
        assert_eq!(m.iter().map(|m| m.0.as_str()).collect::<Vec<_>>(), ["\u{0393}", "M"]);
        assert!(m.iter().all(|m| (m.1 - 0.5).abs() < 1e-9) && masses(&b, &g.vbm, true).iter().all(|m| (m.1 - 2.0).abs() < 1e-9));
        assert!(report(&b, &analyze(&b)).contains("Electron mass at X (parabola through the first 30 meV): 0.50 m_e towards \u{0393}"));
    }

    #[test]
    fn the_mesh_can_show_an_edge_off_the_path() {
        let mut b = bands(vec![vec![vec![0.0, -0.5, -0.2, -0.5, 0.0], vec![1.0, 2.0, 1.4, 2.0, 1.0]]], Some(2.0), 0.0);
        b.scf_ranges = Some(vec![vec![(-1.0, 0.1), (0.7, 2.5)]]);
        let g = analyze(&b);
        assert!((g.mesh.unwrap() - 0.6).abs() < 1e-12);
        assert!(describe(&b, &g).contains("only 0.600 eV: a band edge lies off this path"));
        b.scf_ranges = Some(vec![vec![(-1.0, 0.0), (1.0, 2.5)]]);
        assert!(!describe(&b, &analyze(&b)).contains("mesh"));
    }
}
