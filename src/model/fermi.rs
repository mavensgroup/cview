// src/model/fermi.rs
//
// Band energies on a periodic grid over the reciprocal cell, for Fermi
// surfaces. Readers fill it (`io::bxsf`); `physics::analysis::fermi_surface`
// makes the surfaces and `ui::fermi_window` shows them.

#[derive(Clone, Debug)]
pub struct FermiData {
    /// eV, on the scale of the energies.
    pub efermi: f64,
    /// Reciprocal lattice vectors (rows) as the file gives them: a BXSF does
    /// not say its unit (Å⁻¹, 2π/a, 1/a …).
    pub rec: [[f64; 3]; 3],
    /// Grid points along each vector, the last one not repeating the first.
    pub dims: [usize; 3],
    pub bands: Vec<FermiBand>,
    pub notes: Vec<String>,
}

#[derive(Clone, Debug)]
pub struct FermiBand {
    /// The band's number in the file.
    pub number: usize,
    /// 0 up, 1 down, when the file is one of a pair.
    pub spin: Option<usize>,
    /// Energies, eV, first index fastest: `[i + n0 (j + n1 k)]`.
    pub energy: Vec<f32>,
}

impl FermiBand {
    pub fn name(&self) -> String {
        let arrow = match self.spin {
            Some(0) => " \u{2191}",
            Some(_) => " \u{2193}",
            None => "",
        };
        format!("Band {}{arrow}", self.number)
    }

    /// Lowest and highest energy.
    pub fn range(&self) -> (f64, f64) {
        let r = self.energy.iter().fold((f32::INFINITY, f32::NEG_INFINITY), |a, e| (a.0.min(*e), a.1.max(*e)));
        (r.0 as f64, r.1 as f64)
    }
}
