// src/model/bands.rs
//
// An electronic band structure along a k-path, as a DFT code wrote it:
// energies per spin, band and k-point (eV, absolute), the k-points in the
// run's reciprocal basis, and optionally the fat-band weights (each band's
// projection on an atom type's orbitals, summed over the type's atoms, and
// for a non-collinear run its spin along x, y, z). Readers fill it;
// `rendering::band_plot` draws it.
//
// The path geometry follows the k-points: distances accumulate |Δk| in the
// run's reciprocal lattice (Å⁻¹, 2π included); where one segment ends and the next
// starts elsewhere (a jump, "A|L"), no distance is added and the band lines
// are broken there.

use crate::model::orbital::Orbital;

#[derive(Clone, Debug)]
pub struct Bands {
    pub format: &'static str,
    pub system: String,
    /// E_F written by the run, eV (absolute).
    pub efermi: Option<f64>,
    /// For a non-self-consistent run: E_F (eV absolute) of the
    /// self-consistent run it started from and that run's file, when one
    /// was found. The run's own `efermi` comes from the path's k-points.
    pub scf_efermi: Option<(f64, std::path::PathBuf)>,
    /// Lowest and highest energy of each band on that run's k-mesh, eV
    /// absolute: `[spin][band]`.
    pub scf_ranges: Option<Vec<Vec<(f64, f64)>>>,
    /// Electrons in the cell, when the file says.
    pub electrons: Option<f64>,
    /// Spinor bands, of one electron each.
    pub noncollinear: bool,
    pub spins: usize,
    /// K-points, fractional in the run's reciprocal basis.
    pub kpoints: Vec<[f64; 3]>,
    /// Distance along the path, Å⁻¹ (2π included).
    pub distance: Vec<f64>,
    /// `jump[k]`: k-point k starts a segment away from where the last
    /// one ended (the line is broken before it).
    pub jump: Vec<bool>,
    /// Path corners: (k-point index, label; "" when unnamed). A jump gives
    /// one corner labelled "A|L" at the end of the first segment.
    pub corners: Vec<(usize, String)>,
    /// Energies, eV absolute: `energy[spin][band][k]`.
    pub energy: Vec<Vec<Vec<f64>>>,
    /// Fat-band weights, when read.
    pub weights: Option<Weights>,
    /// What the weights are split into: the atom types, then the atoms
    /// chosen when the projections were read, if any.
    pub components: Vec<BandComponent>,
    /// Element of each atom, in the file's order.
    pub elements: Vec<String>,
    /// Things the user should know about the data (System Log).
    pub notes: Vec<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct BandComponent {
    pub label: String,
    pub atoms: usize,
    /// The l, and the orbital columns, with any weight.
    pub ls: Vec<usize>,
    pub columns: Vec<usize>,
    /// Atoms chosen by the user, from 0 (they are in their types as well);
    /// empty for an atom type.
    pub picked: Vec<usize>,
}

/// Fat-band weights per spin, component, orbital column, channel, band and
/// k-point, stored flat (f32: they are 3- or 4-digit numbers in the file).
/// NaN where the file has none.
#[derive(Clone, Debug)]
pub struct Weights {
    pub n_comp: usize,
    /// l of each orbital column (see `model::orbital`).
    pub ls: Vec<usize>,
    /// 1, or 4 for a non-collinear run: the weight, then spin x, y, z.
    pub channels: usize,
    pub bands: usize,
    pub nk: usize,
    /// Values the file gives as NaN.
    pub broken: usize,
    pub data: Vec<f32>,
}

impl Bands {
    /// The energy zero to start from: the self-consistent run's E_F when
    /// known, else the file's.
    pub fn reference(&self) -> f64 {
        self.scf_efermi.as_ref().map(|s| s.0).or(self.efermi).unwrap_or(0.0)
    }
}

impl Weights {
    /// All zero, without a spin: `add_spin` makes room for each.
    pub fn new(n_comp: usize, ls: Vec<usize>, channels: usize, bands: usize, nk: usize) -> Weights {
        Weights { n_comp, ls, channels, bands, nk, broken: 0, data: Vec::new() }
    }

    fn per_spin(&self) -> usize {
        self.n_comp * self.ls.len() * self.channels * self.bands * self.nk
    }

    pub fn add_spin(&mut self) {
        self.data.resize(self.data.len() + self.per_spin(), 0.0);
    }

    pub fn spins(&self) -> usize {
        self.data.len().checked_div(self.per_spin()).unwrap_or(0)
    }

    /// Place of component `c`, column `m`, channel `ch` at spin `s`, band
    /// `b`, k-point `k`.
    pub fn index(&self, (c, m, ch): (usize, usize, usize), (s, b, k): (usize, usize, usize)) -> usize {
        ((((s * self.n_comp + c) * self.ls.len() + m) * self.channels + ch) * self.bands + b) * self.nk + k
    }

    /// Add one atom's row of the file to component `c`.
    pub fn add_row(&mut self, c: usize, ch: usize, at: (usize, usize, usize), row: &[f64]) {
        if c >= self.n_comp || ch >= self.channels || at.0 >= self.spins() || at.1 >= self.bands || at.2 >= self.nk {
            return;
        }
        // A short row (numbers run together) cannot be told apart.
        let whole = row.len() >= self.ls.len();
        let row = row.iter().copied().chain(std::iter::repeat(f64::NAN)).take(self.ls.len());
        for (m, x) in row.enumerate() {
            let x = if whole { x } else { f64::NAN };
            self.broken += x.is_nan() as usize;
            let i = self.index((c, m, ch), at);
            self.data[i] += x as f32;
        }
    }

    /// The weight of a band state on an orbital of a component; channel
    /// 1–3: its spin there.
    pub fn get(&self, c: usize, o: Orbital, ch: usize, at: (usize, usize, usize)) -> f64 {
        match o {
            Orbital::M(m) => self.data[self.index((c, m, ch), at)] as f64,
            Orbital::L(l) => {
                (0..self.ls.len()).filter(|&m| self.ls[m] == l).map(|m| self.data[self.index((c, m, ch), at)] as f64).sum()
            }
        }
    }

    /// The orbital columns of component `c` with any weight above 0.001.
    pub fn columns_of(&self, c: usize) -> Vec<usize> {
        let n = self.bands * self.nk;
        (0..self.ls.len())
            .filter(|&m| {
                (0..self.spins()).any(|s| {
                    let i = self.index((c, m, 0), (s, 0, 0));
                    self.data[i..i + n].iter().any(|x| *x > 1e-3)
                })
            })
            .collect()
    }

    /// Only the k-points `keep`, in that order.
    pub fn take_k(&self, keep: &[usize]) -> Weights {
        let mut w = Weights { nk: keep.len(), data: Vec::new(), ls: self.ls.clone(), ..*self };
        w.data = self.data.chunks(self.nk.max(1)).flat_map(|row| keep.iter().map(|&k| row[k])).collect();
        w
    }

    /// Room for the spin parts, once the file turns out to have them.
    pub fn with_channels(&self, channels: usize) -> Weights {
        let mut w = Weights::new(self.n_comp, self.ls.clone(), channels, self.bands, self.nk);
        w.broken = self.broken;
        let block = self.channels * self.bands * self.nk;
        let extra = (channels - self.channels) * self.bands * self.nk;
        for old in self.data.chunks(block.max(1)) {
            w.data.extend_from_slice(old);
            w.data.resize(w.data.len() + extra, 0.0);
        }
        w
    }
}

impl Bands {
    pub fn bands(&self) -> usize {
        self.energy.first().map_or(0, |s| s.len())
    }
}

/// Path geometry from the k-points: distances (Å⁻¹, 2π included; `rec` rows = b_i
/// without 2π, as VASP writes `rec_basis`), jumps and corner indices.
/// `segment`: points per segment in line mode (VASP's divisions), each
/// segment holding both of its ends; None splits segments where a k-point
/// repeats, and at a step over twice as long as those beside it (a jump
/// between two segments that share no end).
pub fn path_geometry(kpoints: &[[f64; 3]], rec: &[[f64; 3]; 3], segment: Option<usize>) -> (Vec<f64>, Vec<bool>, Vec<usize>) {
    let two_pi = 2.0 * std::f64::consts::PI;
    let cart = |f: &[f64; 3]| -> [f64; 3] {
        let mut c = [0.0; 3];
        for (i, ci) in c.iter_mut().enumerate() {
            *ci = two_pi * (f[0] * rec[0][i] + f[1] * rec[1][i] + f[2] * rec[2][i]);
        }
        c
    };
    let n = kpoints.len();
    let pts: Vec<[f64; 3]> = kpoints.iter().map(cart).collect();
    let dist = |a: &[f64; 3], b: &[f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    // Segment starts.
    let starts: Vec<usize> = match segment {
        Some(m) if m >= 2 && n.is_multiple_of(m) => (0..n).step_by(m).collect(),
        _ => {
            let mut s = vec![0];
            let step = |k: usize| dist(&pts[k], &pts[k - 1]);
            for k in 1..n {
                let far = k >= 2 && k + 1 < n && step(k) > 2.0 * step(k - 1).max(step(k + 1)) && step(k - 1).min(step(k + 1)) > 1e-6;
                if step(k) < 1e-6 || far {
                    s.push(k);
                }
            }
            s
        }
    };
    // A path listed point by point may pass each corner once: there the
    // step changes. A mesh changes it nearly everywhere.
    let turns = if segment.is_none() && !is_scattered(kpoints) { turns(kpoints) } else { Vec::new() };
    let mut d = vec![0.0; n];
    let mut jump = vec![false; n];
    let mut corners = vec![0];
    for k in 1..n {
        if starts.contains(&k) {
            d[k] = d[k - 1];
            if corners.last() != Some(&(k - 1)) {
                corners.push(k - 1);
            }
            jump[k] = dist(&pts[k], &pts[k - 1]) > 1e-6;
        } else {
            d[k] = d[k - 1] + dist(&pts[k], &pts[k - 1]);
            if turns.contains(&k) && !starts.contains(&(k + 1)) {
                corners.push(k);
            }
        }
    }
    if n > 1 && corners.last() != Some(&(n - 1)) {
        corners.push(n - 1);
    }
    (d, jump, corners)
}

/// The k-points where the step from one to the next changes (in direction or
/// by more than 2 % in length).
fn turns(kpoints: &[[f64; 3]]) -> Vec<usize> {
    let step = |k: usize| [0, 1, 2].map(|i| kpoints[k][i] - kpoints[k - 1][i]);
    let size = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    (1..kpoints.len().saturating_sub(1))
        .filter(|&k| {
            let (a, b) = (step(k), step(k + 1));
            size([0, 1, 2].map(|i| a[i] - b[i])) > 0.02 * size(a).max(size(b)) + 1e-6
        })
        .collect()
}

/// Whether the k-points do not run along lines: those of a mesh.
pub fn is_scattered(kpoints: &[[f64; 3]]) -> bool {
    // Each corner written twice counts as two turns.
    kpoints.len() < 3 || turns(kpoints).len() * 2 >= kpoints.len()
}

/// Name a corner label as it is drawn: "GAMMA", "G", "\Gamma" → "Γ".
pub fn pretty_label(l: &str) -> String {
    let t = l.trim().trim_start_matches('\\').trim_start_matches('$').trim_end_matches('$').trim_start_matches('\\');
    match t.to_ascii_uppercase().as_str() {
        "G" | "GAMMA" | "GM" | "Γ" => "\u{0393}".into(),
        _ => match t {
            "Sigma" | "SIGMA" => "\u{03a3}".into(),
            "Delta" | "DELTA" => "\u{0394}".into(),
            "Lambda" | "LAMBDA" => "\u{039b}".into(),
            _ => t.replace("_1", "\u{2081}").replace("_2", "\u{2082}").replace("_3", "\u{2083}").replace("_0", "\u{2080}"),
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_path_without_repeated_points_has_corners_and_a_mesh_has_none() {
        let rec = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        // Γ–X–M–Γ, each corner listed once.
        let ends = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.0, 0.0]];
        let mut k = vec![ends[0]];
        for w in ends.windows(2) {
            k.extend((1..=10).map(|i| [0, 1, 2].map(|a| w[0][a] + (w[1][a] - w[0][a]) * i as f64 / 10.0)));
        }
        let (_, jump, corners) = path_geometry(&k, &rec, None);
        assert_eq!(corners, [0, 10, 20, 30]);
        assert!(!is_scattered(&k) && !jump.contains(&true));
        let mesh: Vec<[f64; 3]> = (0..27).map(|i| [i % 3, i / 3 % 3, i / 9].map(|x| x as f64 / 3.0)).collect();
        assert!(is_scattered(&mesh));
    }

    #[test]
    fn line_mode_path_with_a_jump() {
        // Γ→X (3 points), X→M (3), then a jump: R→Γ (3). Cubic, a = 1/(2π) Å so b = 1.
        let rec = [[1.0 / (2.0 * std::f64::consts::PI), 0.0, 0.0], [0.0, 1.0 / (2.0 * std::f64::consts::PI), 0.0], [0.0, 0.0, 1.0 / (2.0 * std::f64::consts::PI)]];
        let k = vec![
            [0.0, 0.0, 0.0], [0.25, 0.0, 0.0], [0.5, 0.0, 0.0],
            [0.5, 0.0, 0.0], [0.5, 0.25, 0.0], [0.5, 0.5, 0.0],
            [0.5, 0.5, 0.5], [0.25, 0.25, 0.25], [0.0, 0.0, 0.0],
        ];
        let (d, jump, corners) = path_geometry(&k, &rec, Some(3));
        assert!((d[2] - 0.5).abs() < 1e-12 && (d[3] - 0.5).abs() < 1e-12);
        assert!((d[5] - 1.0).abs() < 1e-12 && (d[6] - 1.0).abs() < 1e-12, "no distance across the jump");
        assert!(jump[6] && !jump[3]);
        assert_eq!(corners, vec![0, 2, 5, 8]);
        // Without the divisions: repeated points, and both ends of the jump
        // (too coarse here to tell from a step of the path).
        let (_, _, c2) = path_geometry(&k, &rec, None);
        assert_eq!(c2, vec![0, 2, 5, 6, 8]);
        // Finer, the jump's step stands out: found without the divisions.
        let line = |a: [f64; 3], b: [f64; 3]| (0..6).map(move |i| [0, 1, 2].map(|x| a[x] + (b[x] - a[x]) * i as f64 / 5.0));
        let k: Vec<[f64; 3]> = line([0.0; 3], [0.5, 0.0, 0.0]).chain(line([0.5, 0.5, 0.0], [0.5, 0.5, 0.5])).collect();
        let (d, jump, c) = path_geometry(&k, &rec, None);
        assert!(jump[6] && jump.iter().filter(|j| **j).count() == 1 && (d[11] - 1.0).abs() < 1e-9);
        assert_eq!(c, vec![0, 5, 11]);
    }

    #[test]
    fn weights_layout() {
        let mut w = Weights::new(2, vec![0, 1, 1, 1], 1, 2, 3);
        w.add_spin();
        w.add_row(1, 0, (0, 1, 2), &[0.1, 0.2, 0.3, 0.4]);
        w.add_row(1, 0, (0, 1, 2), &[0.1, 0.0, 0.0, f64::NAN]);
        // The file turns out to have spin parts, then a k-point is dropped.
        let mut w = w.with_channels(4);
        w.add_row(1, 3, (0, 1, 2), &[-0.5, 0.0, 0.0, 0.0]);
        w.add_row(1, 4, (0, 1, 2), &[9.0; 4]);
        let w = w.take_k(&[2, 0]);
        assert_eq!((w.spins(), w.nk, w.broken), (1, 2, 1));
        assert!((w.get(1, Orbital::M(0), 0, (0, 1, 0)) - 0.2).abs() < 1e-6);
        assert!((w.get(1, Orbital::M(2), 0, (0, 1, 0)) - 0.3).abs() < 1e-6);
        assert!((w.get(1, Orbital::L(0), 3, (0, 1, 0)) + 0.5).abs() < 1e-6);
        assert!(w.get(1, Orbital::L(1), 0, (0, 1, 0)).is_nan(), "a sum with a missing part is unknown");
        assert_eq!(w.get(1, Orbital::M(0), 0, (0, 1, 1)), 0.0);
        assert_eq!((w.columns_of(1), w.columns_of(0)), (vec![0, 1, 2], vec![]));
    }

    #[test]
    fn labels() {
        assert_eq!(pretty_label("GAMMA"), "\u{0393}");
        assert_eq!(pretty_label("\\Gamma"), "\u{0393}");
        assert_eq!(pretty_label("S_0"), "S\u{2080}");
        assert_eq!(pretty_label("M"), "M");
    }
}
