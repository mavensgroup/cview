// src/io/bands_dos.rs
//
// The density of states that belongs to a band run. The run's own is no
// use: it sums the path's k-points. The right one is in the self-consistent
// run the bands started from, or in a run made for the DOS on a finer mesh,
// by custom in a folder named after it ("DOS", "dos_dense"). Quantum
// ESPRESSO keeps all of a run's files in one folder.

use crate::model::bands::Bands;
use crate::model::dos::Dos;
use crate::rendering::band_plot::dos_mismatch;
use std::path::{Path, PathBuf};

/// Folders to look in, the likeliest first.
fn folders(bands: &Path, scf: Option<&Path>) -> Vec<PathBuf> {
    let sub = |d: &Path| -> Vec<PathBuf> {
        let all = std::fs::read_dir(d).into_iter().flatten().flatten().map(|e| e.path()).filter(|p| p.is_dir());
        let named = all.filter(|p| p.file_name().is_some_and(|n| n.to_string_lossy().to_lowercase().contains("dos")));
        let mut v: Vec<PathBuf> = named.take(20).collect();
        v.sort();
        v
    };
    let mut out: Vec<PathBuf> = Vec::new();
    let mut add = |d: PathBuf| {
        if !out.contains(&d) {
            out.push(d);
        }
    };
    let own = bands.parent();
    for d in [scf.and_then(Path::parent), own].into_iter().flatten() {
        // Made for the DOS: below the run, and beside it.
        sub(d).into_iter().for_each(&mut add);
        if let Some(up) = d.parent() {
            sub(up).into_iter().for_each(&mut add);
        }
    }
    if let Some(d) = scf.and_then(Path::parent) {
        add(d.to_path_buf());
    }
    if let Some(d) = own {
        add(d.to_path_buf());
        if let Some(up) = d.parent() {
            add(up.to_path_buf());
        }
    }
    out
}

/// The DOS for the bands `b` read from `path`, and its file. None when none
/// fits: of the same atoms, at the same E_F, from a k-mesh.
pub fn find(path: &Path, b: &Bands, cancelled: &dyn Fn() -> bool) -> Option<(PathBuf, Dos)> {
    let path = path.canonicalize().ok()?;
    let own = path.parent()?;
    let vasp = b.format.starts_with("VASP");
    let scf = b.scf_efermi.as_ref().map(|s| s.1.as_path());
    for dir in folders(&path, scf) {
        for file in super::find_dos_in(&dir) {
            if cancelled() {
                return None;
            }
            let name = file.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
            // Beside a VASP band run its DOSCAR is the path's.
            if vasp && dir == own && (file == path || name.starts_with("DOSCAR")) {
                continue;
            }
            let Ok(Some(d)) = super::load_dos_cancellable(&file.to_string_lossy(), cancelled) else { continue };
            if d.efermi.is_some() && dos_mismatch(b, &d).is_empty() {
                return Some((file, d));
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn folders_made_for_the_dos_come_first() {
        let top = std::env::temp_dir().join(format!("cview-bands-dos-{}", std::process::id()));
        for d in ["scf/DOS", "bands", "dos_dense", "other"] {
            std::fs::create_dir_all(top.join(d)).unwrap();
        }
        let f = folders(&top.join("bands/vasprun.xml"), Some(&top.join("scf/vasprun.xml")));
        let names: Vec<String> = f.iter().map(|p| p.strip_prefix(&top).unwrap_or(Path::new("?")).to_string_lossy().replace('\\', "/")).collect();
        std::fs::remove_dir_all(&top).unwrap();
        assert_eq!(names, ["scf/DOS", "dos_dense", "scf", "bands", ""]);
    }
}
