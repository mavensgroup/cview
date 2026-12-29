// src/model/dos.rs
//
// Density of states from a DFT run, in one form whatever code wrote it:
// energies in eV relative to the Fermi level, states/eV per atom, resolved
// by component (an atom type, or one species of a disordered site) and by
// orbital (s, p, d, f), with one or two spin channels.
//
// Readers convert into this; the plot (`rendering::dos_plot`) and the
// Post-process window read only this.

use crate::model::orbital::Orbital;

/// One rydberg in eV (CODATA 2018).
pub const RY_EV: f64 = 13.605_693_122_994;

#[derive(Clone, Debug)]
pub struct Dos {
    /// Source format, e.g. "SPR-KKR".
    pub format: &'static str,
    /// System name from the file, when it has one.
    pub system: String,
    /// Energies, eV, relative to the Fermi level, ascending.
    pub energy: Vec<f64>,
    /// The Fermi energy as the file gives it, with its unit, e.g. "0.74818 Ry".
    pub fermi_note: String,
    /// E_F in eV on the file's own scale (its energies are `energy` + this),
    /// to put the DOS beside bands of the same potential.
    pub efermi: Option<f64>,
    /// The k-points are a band path: not the crystal's DOS.
    pub on_path: bool,
    /// 1, or 2 for a spin-polarized run: channel 0 is the file's first
    /// (spin up), channel 1 its second, as written. Readers never swap or
    /// merge them: the plot shows the file.
    pub spins: usize,
    /// What the total is per: "formula unit" (SPR-KKR) or "cell" (VASP).
    pub per: &'static str,
    /// The file's own total DOS, `[spin][energy]`, states/eV per `per`.
    /// VASP writes one; it includes the interstitial, so it is larger than
    /// the sum of the projected DOS. None: the total is that sum.
    pub file_total: Option<Vec<Vec<f64>>>,
    /// The file's own running electron count, `[spin][energy]` (VASP's
    /// integrated-DOS columns). Exact where the DOS itself has spikes too
    /// narrow for its grid (tetrahedron method), so totals use it.
    pub integrated: Option<Vec<Vec<f64>>>,
    /// False when integrating the DOS does not reproduce `integrated`: the
    /// per-component counts (from the projected DOS, which has no running
    /// count) are then not to be trusted.
    pub counts_reliable: bool,
    /// The factor a reader multiplied the file's total DOS and running
    /// count by, when the program had divided them by it: VASP's DOSCAR of
    /// a relaxation holds the last step's total over NSW.
    pub rescaled: Option<u32>,
    /// Warnings found while reading, for the log.
    pub notes: Vec<String>,
    pub components: Vec<DosComponent>,
    /// Every atom's projected DOS, when the file has it (VASP).
    pub sites: Option<SiteDos>,
}

/// The projected DOS of every atom, as the file resolves it: single
/// orbitals (LORBIT = 11) or s, p, d, f, and for a non-collinear run the
/// three spin parts. Values are f32: the files give at most five digits.
#[derive(Clone, Debug)]
pub struct SiteDos {
    /// Element of each atom, in the file's order.
    pub elements: Vec<String>,
    /// Each atom's place in `Dos::components`.
    pub component: Vec<usize>,
    /// l of each orbital column (see `model::orbital`).
    pub ls: Vec<usize>,
    /// 1; 2 for spin up, down; 4 for the total and the spin parts x, y, z.
    pub channels: usize,
    pub n_energy: usize,
    /// `[atom][column][channel][energy]`.
    pub data: Vec<f32>,
}

impl SiteDos {
    pub fn row(&self, atom: usize, column: usize, channel: usize) -> &[f32] {
        let k = ((atom * self.ls.len() + column) * self.channels + channel) * self.n_energy;
        self.data.get(k..k + self.n_energy).unwrap_or(&[])
    }

    pub fn has_spin_parts(&self) -> bool {
        self.channels == 4
    }

    /// The average over `atoms` (states/eV per atom) of one orbital, or of
    /// all of them.
    pub fn average(&self, atoms: &[usize], orbital: Option<Orbital>, channel: usize) -> Vec<f64> {
        let mut out = vec![0.0; self.n_energy];
        for &a in atoms {
            for (m, &l) in self.ls.iter().enumerate() {
                let wanted = match orbital {
                    None => true,
                    Some(Orbital::L(x)) => x == l,
                    Some(Orbital::M(x)) => x == m,
                };
                if wanted {
                    for (o, x) in out.iter_mut().zip(self.row(a, m, channel)) {
                        *o += *x as f64;
                    }
                }
            }
        }
        let n = atoms.len().max(1) as f64;
        out.iter_mut().for_each(|x| *x /= n);
        out
    }

    /// The atoms of component `c`.
    pub fn atoms_of(&self, c: usize) -> Vec<usize> {
        (0..self.component.len()).filter(|&a| self.component[a] == c).collect()
    }

    /// The orbital columns with any weight on `atoms`.
    pub fn columns_of(&self, atoms: &[usize]) -> Vec<usize> {
        (0..self.ls.len())
            .filter(|&m| atoms.iter().any(|&a| (0..self.channels).any(|c| self.row(a, m, c).iter().any(|x| *x != 0.0))))
            .collect()
    }

    /// "Ti3": the element and the atom's number in the file.
    pub fn name(&self, atom: usize) -> String {
        format!("{}{}", self.elements.get(atom).map_or("?", String::as_str), atom + 1)
    }
}

#[derive(Clone, Debug)]
pub struct DosComponent {
    /// Label as in the file (an atom type name).
    pub label: String,
    /// Element symbol, for colours and reports.
    pub element: String,
    /// Concentration on its site(s): 1 except for disordered (CPA) sites.
    pub concentration: f64,
    /// Number of sites of this component per formula unit.
    pub sites: usize,
    /// Orbital names: "s", "p", "d", "f".
    pub orbitals: Vec<String>,
    /// `pdos[orbital][spin][energy]`, states/eV per atom of this component.
    pub pdos: Vec<Vec<Vec<f64>>>,
}

impl DosComponent {
    /// Atoms of this component per formula unit: concentration × sites.
    pub fn multiplicity(&self) -> f64 {
        self.concentration * self.sites as f64
    }

    /// Sum over orbitals for one spin channel, per atom.
    pub fn sum(&self, spin: usize) -> Vec<f64> {
        let n = self.pdos.first().and_then(|o| o.get(spin)).map_or(0, Vec::len);
        let mut out = vec![0.0; n];
        for orb in &self.pdos {
            if let Some(v) = orb.get(spin) {
                for (o, x) in out.iter_mut().zip(v) {
                    *o += x;
                }
            }
        }
        out
    }

    /// Display name: the label, with the concentration on a disordered site.
    pub fn display_name(&self) -> String {
        if (self.concentration - 1.0).abs() > 1e-6 {
            format!("{} ({:.0}%)", self.label, self.concentration * 100.0)
        } else {
            self.label.clone()
        }
    }
}

impl Dos {
    /// Total DOS per `per` for one spin channel: the file's own total, or
    /// every component weighted by its multiplicity.
    pub fn total(&self, spin: usize) -> Vec<f64> {
        if let Some(t) = &self.file_total {
            return t.get(spin).cloned().unwrap_or_default();
        }
        let mut out = vec![0.0; self.energy.len()];
        for c in &self.components {
            let w = c.multiplicity();
            for (o, x) in out.iter_mut().zip(c.sum(spin)) {
                *o += w * x;
            }
        }
        out
    }

    /// ∫ values dE from the lowest energy in the file to E_F (trapezoids,
    /// the last interval cut at E_F).
    pub fn integrate_to_fermi(&self, values: &[f64]) -> f64 {
        let e = &self.energy;
        let mut sum = 0.0;
        for k in 1..e.len().min(values.len()) {
            let (e0, e1) = (e[k - 1], e[k]);
            if e0 >= 0.0 {
                break;
            }
            let (v0, v1) = (values[k - 1], values[k]);
            if e1 <= 0.0 {
                sum += 0.5 * (v0 + v1) * (e1 - e0);
            } else {
                let t = -e0 / (e1 - e0);
                let vf = v0 + t * (v1 - v0);
                sum += 0.5 * (v0 + vf) * (0.0 - e0);
            }
        }
        sum
    }

    /// Electrons below E_F per spin channel, per `per`: the file's running
    /// count at E_F when it has one, else the integral of the total.
    pub fn electrons(&self) -> Vec<f64> {
        (0..self.spins)
            .map(|s| match self.integrated.as_ref().and_then(|i| i.get(s)) {
                Some(n) => value_at_fermi(&self.energy, n),
                None => self.integrate_to_fermi(&self.total(s)),
            })
            .collect()
    }

    /// Per component: electrons per atom up to E_F, and spin moment
    /// (up − down, μB per atom; None without spin).
    pub fn occupations(&self) -> Vec<(f64, Option<f64>)> {
        self.components
            .iter()
            .map(|c| {
                let n: Vec<f64> = (0..self.spins).map(|s| self.integrate_to_fermi(&c.sum(s))).collect();
                let total = n.iter().sum();
                let moment = (self.spins == 2).then(|| n[0] - n[1]);
                (total, moment)
            })
            .collect()
    }
}

/// `values` linearly interpolated at E = E_F (0).
fn value_at_fermi(energy: &[f64], values: &[f64]) -> f64 {
    let k = energy.partition_point(|&e| e < 0.0);
    match (k, values.len()) {
        (_, 0) => 0.0,
        (0, _) => values[0],
        (k, n) if k >= n || k >= energy.len() => values[n - 1],
        (k, _) => {
            let t = (0.0 - energy[k - 1]) / (energy[k] - energy[k - 1]);
            values[k - 1] + t * (values[k] - values[k - 1])
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dos(up: Vec<f64>, dn: Vec<f64>) -> Dos {
        Dos {
            format: "test",
            system: String::new(),
            energy: vec![-2.0, -1.0, 0.0, 1.0],
            fermi_note: String::new(),
            efermi: None,
            on_path: false,
            spins: 2,
            per: "formula unit",
            file_total: None,
            integrated: None,
            counts_reliable: true,
            rescaled: None,
            notes: Vec::new(),
            components: vec![DosComponent {
                label: "Fe".into(),
                element: "Fe".into(),
                concentration: 0.5,
                sites: 2,
                orbitals: vec!["d".into()],
                pdos: vec![vec![up, dn]],
            }],
            sites: None,
        }
    }

    #[test]
    fn integrates_to_the_fermi_level_and_weights_the_total() {
        let d = dos(vec![1.0; 4], vec![0.5; 4]);
        assert!((d.integrate_to_fermi(&[1.0; 4]) - 2.0).abs() < 1e-12);
        assert_eq!(d.total(0), vec![1.0; 4]); // 0.5 × 2 sites
        let occ = d.occupations();
        assert!((occ[0].0 - 3.0).abs() < 1e-12);
        assert!((occ[0].1.unwrap() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn electrons_prefer_the_running_count() {
        // The DOS integrates to 2 and 4; the file's running count says 3, 2.
        let mut d = dos(vec![0.5; 4], vec![1.0; 4]);
        assert_eq!(d.electrons(), vec![1.0, 2.0]);
        d.integrated = Some(vec![vec![0.0, 1.0, 3.0, 4.0], vec![0.0, 1.0, 2.0, 2.0]]);
        assert_eq!(d.electrons(), vec![3.0, 2.0]);
    }
}
