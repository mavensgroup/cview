// src/io/run_levels.rs
//
// The energies of a run that belong to its potential file: E_F, the band
// edges on its k-mesh, and whether the potential holds the exchange and
// correlation part. For the work function of a slab.

use std::io::BufRead;
use std::path::Path;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct RunLevels {
    /// eV, and the file it is from.
    pub efermi: Option<(f64, String)>,
    /// Top of the valence and bottom of the conduction band on the run's
    /// k-mesh, eV, when there is a gap.
    pub edges: Option<(f64, f64)>,
    /// The potential includes exchange and correlation, which die away
    /// slowly and unevenly in a vacuum.
    pub xc: Option<bool>,
}

/// What the files beside `potential` say.
pub fn beside(potential: &Path) -> RunLevels {
    let Some(dir) = potential.parent() else { return RunLevels::default() };
    let name = potential.to_string_lossy();
    if super::volumetric::is_volumetric_file(&name) {
        // Quantum ESPRESSO: a filplot, or a cube made from one.
        let dirs = [Some(dir), dir.parent()].into_iter().flatten().map(Path::to_path_buf).collect::<Vec<_>>();
        let efermi = super::qe_bands::find_sidecar_fermi(&dirs[..1]).or_else(|| super::qe_bands::find_sidecar_fermi(&dirs));
        let xc = super::volumetric::qe_filplot_plot_num(potential).and_then(|n| match n {
            1 => Some(true),
            2 | 11 => Some(false),
            _ => None,
        });
        return RunLevels { efermi: efermi.map(|e| (e.0, if e.2 { format!("{} (highest occupied level)", e.1) } else { e.1 })), edges: None, xc };
    }
    let efermi = super::eigenval::run_efermi(dir).map(|(e, f)| (e, f.to_string()));
    let bands = super::eigenval::read_eigenval(&dir.join("EIGENVAL")).ok();
    let edges = bands.and_then(|raw| {
        use crate::physics::analysis::band_gap;
        let n = raw.main.eigen.first()?.first()?.len();
        let by_band: Vec<Vec<Vec<f64>>> =
            raw.main.eigen.iter().map(|s| (0..n).map(|b| s.iter().filter_map(|k| k.get(b).copied()).collect()).collect()).collect();
        band_gap::edges(&band_gap::ranges(&by_band), raw.nelect?, by_band.len() == 1 && !raw.noncollinear)
    });
    RunLevels { efermi, edges, xc: holds_xc(dir) }
}

/// From the OUTCAR's (else the INCAR's) LVHAR and LVTOT.
fn holds_xc(dir: &Path) -> Option<bool> {
    let (mut hartree, mut total) = (None, None);
    for file in ["OUTCAR", "INCAR"] {
        let Ok(f) = std::fs::File::open(dir.join(file)) else { continue };
        for l in std::io::BufReader::new(f).lines().take(50_000).map_while(Result::ok) {
            let t = l.trim_start();
            let truth = |key: &str| {
                let v = t.strip_prefix(key)?.trim_start().strip_prefix('=')?.trim_start().trim_start_matches('.').to_uppercase();
                Some(v.starts_with('T'))
            };
            hartree = hartree.or_else(|| truth("LVHAR"));
            total = total.or_else(|| truth("LVTOT"));
            if hartree.is_some() && total.is_some() {
                break;
            }
        }
        if hartree.is_some() || total.is_some() {
            break;
        }
    }
    match (hartree, total) {
        (Some(true), _) => Some(false),
        (_, Some(true)) => Some(true),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_vasp_run_gives_its_levels() {
        let dir = std::env::temp_dir().join(format!("cview-levels-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("DOSCAR"), "1 1 1 0\n 1 1 1 1\n 0\n CAR\n x\n 10.0 -10.0 5 1.25 1.0\n").unwrap();
        std::fs::write(dir.join("EIGENVAL"), "1 1 1 1\n 1 1 1 1\n 0\n CAR\n x\n 2 2 2\n\n 0 0 0 0.5\n 1 0.5 1.0\n 2 3.0 0.0\n\n 0.5 0 0 0.5\n 1 0.7 1.0\n 2 2.5 0.0\n").unwrap();
        std::fs::write(dir.join("INCAR"), " LVTOT = .TRUE.\n").unwrap();
        let l = beside(&dir.join("LOCPOT"));
        assert_eq!(l, RunLevels { efermi: Some((1.25, "DOSCAR".into())), edges: Some((0.7, 2.5)), xc: Some(true) });
        std::fs::write(dir.join("INCAR"), "LVTOT = .FALSE.\nLVHAR=.TRUE.\n").unwrap();
        assert_eq!(beside(&dir.join("LOCPOT")).xc, Some(false));
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(beside(&dir.join("LOCPOT")), RunLevels::default());
    }
}
