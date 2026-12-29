// src/io.rs
pub mod bands_dos;
pub mod bxsf;
pub mod chgcar;
pub mod sprkkr_bsf;
pub mod sprkkr_dos;
#[cfg(test)]
mod damage;
pub mod doscar;
pub mod eigenval;
pub mod cif;
pub mod lammps_data;
pub mod lammps_dump;
pub mod ldau;
pub mod magmom;
pub mod ovf;
pub mod pdb;
pub mod poscar;
pub mod qe;
pub mod qe_bands;
pub mod qe_dos;
pub mod run_levels;
pub mod sprkkr;
pub mod vasprun;
pub mod vasprun_bands;
pub mod vasprun_dos;
pub mod volumetric;
pub mod xrd_exp;
pub mod xyz;

use crate::model::trajectory::{FrameChoice, Trajectory};
use crate::model::Structure;
use std::io;
use std::path::Path;

/// How much to reserve for `n` items when `n` was read from the file. A
/// damaged count must not become one huge allocation: that aborts the whole
/// app, and no error handling can catch it. The vector still grows to
/// whatever the file really holds.
pub(crate) fn reserve_for(n: usize) -> usize {
    n.min(1 << 16)
}

/// The largest atom number accepted where arrays are sized by it before the
/// atoms are read (QE projections name their atom by number).
pub(crate) const MAX_ATOM_INDEX: usize = 1_000_000;

/// A count (atoms, values...) as a file writes it. `None` for anything else,
/// and for a number so large that it can only be damage: sums of counts
/// would overflow.
pub(crate) fn count(text: &str) -> Option<usize> {
    text.parse().ok().filter(|n| *n <= 1_000_000_000_000)
}

/// Make room for item `index` of a list that the file numbers in order.
/// Items may repeat or be skipped by a few; a jump is damage, and filling it
/// with empty items would take all the memory there is.
pub(crate) fn make_room<T: Default>(list: &mut Vec<T>, index: usize) -> io::Result<()> {
    if index > list.len() + 16 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("the file is damaged: number {} follows number {}", index + 1, list.len()),
        ));
    }
    while list.len() <= index {
        list.push(T::default());
    }
    Ok(())
}

/// Product of sizes read from a file, as an error when it cannot be a size.
pub(crate) fn checked_size(dims: &[usize]) -> io::Result<usize> {
    dims.iter()
        .try_fold(1usize, |n, &d| n.checked_mul(d))
        .filter(|&n| n <= isize::MAX as usize / 8)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("impossible size in the file: {dims:?}")))
}

/// SPR-KKR potentials: `.pot`, and the `.pot_new` (or `.pot_old`...) an SCF run
/// writes. VASP's POTCAR has no extension, so it is not caught here.
fn is_sprkkr_potential(lower_path: &str) -> bool {
    Path::new(lower_path)
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e == "pot" || e.starts_with("pot_"))
}

/// What opening a file gives the main view: one structure, plus all frames
/// when the file holds a relaxation or MD run.
pub struct Document {
    pub structure: Structure,
    /// Present only when the file has more than one frame.
    pub trajectory: Option<Trajectory>,
    /// Index of the frame `structure` was taken from.
    pub frame: usize,
    /// Molecules and bonds of a classical MD system (LAMMPS), for the
    /// structure and every frame.
    pub topology: Option<crate::model::topology::Topology>,
}

impl Document {
    pub fn single(structure: Structure) -> Document {
        Document { structure, trajectory: None, frame: 0, topology: None }
    }
}

/// Load `path` for display. Multi-frame files (vasprun.xml, QE relax/MD
/// output, LAMMPS dump) are read in full, and `choice` picks the frame shown.
/// An OVF file brings the rest of its numbered series (`ovf::load_document`).
pub fn load_document(path: &str, choice: FrameChoice) -> io::Result<Document> {
    if is_ovf_path(&path.to_lowercase()) {
        return ovf::load_document(path, choice);
    }
    if lammps_dump::sniff(path) {
        return load_lammps_dump(path, choice);
    }
    if lammps_data::sniff(path) {
        let (structure, topology) = lammps_data::parse(path)?.structure();
        return Ok(Document { topology, ..Document::single(structure) });
    }
    let traj = if vasprun::sniff(path) {
        Some(vasprun::parse_trajectory(path)?)
    } else if is_qe_path(&path.to_lowercase()) {
        qe::parse_trajectory(path)?
    } else {
        None
    };
    match traj {
        Some(t) => {
            let frame = t.index_of(choice);
            let structure = t
                .structure_at(frame)
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "file has no frames"))?;
            let trajectory = (t.len() > 1).then_some(t);
            Ok(Document { structure, trajectory, frame, topology: None })
        }
        None => load_structure(path).map(Document::single),
    }
}

/// A LAMMPS dump, named and bonded by the data file beside it when there is
/// one (`lammps_data::find_beside`), with molecules made whole.
fn load_lammps_dump(path: &str, choice: FrameChoice) -> io::Result<Document> {
    use crate::utils::console;
    let (mut t, info) = lammps_dump::parse_with_info(path)?;
    let data = lammps_data::find_beside(path, t.species.len()).and_then(|p| match lammps_data::parse(&p.to_string_lossy()) {
        Ok(d) => Some((p, d)),
        Err(e) => {
            console::log_warn(&format!("Not using {} as topology: {}", p.display(), e));
            None
        }
    });
    let topology = match lammps_data::attach(&mut t, &info, data.as_ref().map(|(_, d)| d)) {
        Ok(topo) => {
            if let Some((p, _)) = &data {
                console::log_info(&format!(
                    "Elements, molecules and bonds from the data file {} beside the dump",
                    p.file_name().unwrap_or_default().to_string_lossy()
                ));
            }
            topo
        }
        Err(e) => {
            let name = data.as_ref().map(|(p, _)| p.display().to_string()).unwrap_or_default();
            console::log_warn(&format!("Not using {name} as topology: {e}"));
            lammps_data::attach(&mut t, &info, None).unwrap_or(None)
        }
    };
    let frame = t.index_of(choice);
    let structure = t
        .structure_at(frame)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "file has no frames"))?;
    let trajectory = (t.len() > 1).then_some(t);
    Ok(Document { structure, trajectory, frame, topology })
}

fn is_ovf_path(lower: &str) -> bool {
    [".ovf", ".omf", ".ohf"].iter().any(|e| lower.ends_with(e))
}

fn is_qe_path(lower: &str) -> bool {
    [".in", ".pwi", ".qe", ".out", ".log", ".pwo"].iter().any(|e| lower.ends_with(e))
}

pub fn load_structure(path: &str) -> io::Result<Structure> {
    let p = path.to_lowercase();

    // LAMMPS dumps go by content: `.dat`, `.dump`, `.lammpstrj` or no extension.
    if lammps_dump::sniff(path) {
        return lammps_dump::parse(path);
    }

    if vasprun::sniff(path) {
        return vasprun::parse(path);
    }

    if lammps_data::sniff(path) {
        return lammps_data::parse(path).map(|d| d.structure().0);
    }

    // Check extension-based formats first
    if p.ends_with(".cif") || p.ends_with(".mcif") {
        return cif::parse(path);
    }
    // OOMMF vector fields (mumax3, OOMMF, Spirit): a magnetization texture.
    if is_ovf_path(&p) {
        return ovf::parse(path);
    }
    if p.ends_with(".xyz") {
        return xyz::parse(path);
    }
    if p.ends_with(".vasp") {
        return poscar_with_moments(path);
    }
    if p.ends_with(".pdb") || p.ends_with(".ent") {
        return pdb::parse(path);
    }
    if p.ends_with(".in")
        || p.ends_with(".pwi")
        || p.ends_with(".qe")
        || p.ends_with(".out")
        || p.ends_with(".log")
    {
        return qe::parse(path);
    }
    if p.ends_with(".inp") || is_sprkkr_potential(&p) || p.ends_with(".sys") {
        return sprkkr::parse(path);
    }

    // For extensionless files, check the filename itself (case-insensitive).
    // This handles POSCAR, CONTCAR, POSCAR_relaxed, CONTCAR.1, etc.
    let filename = Path::new(path)
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_lowercase();

    if filename.starts_with("poscar") || filename.starts_with("contcar") {
        return poscar_with_moments(path);
    }
    if filename.starts_with("chgcar") {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "CHGCAR files contain volumetric data, not structures. \
             Use Post-process → Charge Density to visualize them.",
        ));
    }

    // Fallback: try POSCAR parser (most permissive for VASP-family files)
    poscar_with_moments(path)
}

/// A POSCAR/CONTCAR, with magnetic moments from the INCAR or OUTCAR in the
/// same directory when they match its atom count.
fn poscar_with_moments(path: &str) -> io::Result<Structure> {
    let mut s = poscar::parse(path)?;
    if let Some((moments, source)) = magmom::vasp_sidecar_moments(path, s.atoms.len()) {
        for (a, m) in s.atoms.iter_mut().zip(moments) {
            a.magmom = Some(m);
        }
        crate::utils::console::log_info(&format!("Magnetic moments from the {} beside the file", source));
    }
    Ok(s)
}

pub fn save_structure(path: &str, structure: &Structure) -> io::Result<()> {
    let p = path.to_lowercase();

    if p.ends_with(".cif") {
        cif::write(path, structure)
    } else if p.ends_with(".xyz") {
        xyz::write(path, structure)
    } else if p.ends_with(".pdb") || p.ends_with(".ent") {
        pdb::write(path, structure)
    } else if p.ends_with(".in") || p.ends_with(".qe") {
        qe::write(path, structure)
    } else if p.ends_with(".inp") || is_sprkkr_potential(&p) || p.ends_with(".sys") {
        sprkkr::write(path, structure)
    } else {
        // POSCAR (named, .vasp, or the fallback for anything else).
        poscar::write(path, structure)?;
        write_magmom_beside(path, structure);
        Ok(())
    }
}

/// After a POSCAR with moments is saved: put the magnetic INCAR tags in an
/// INCAR beside it when there is none, so VASP gets the same order. An
/// existing INCAR is never changed; the tags go to Structure Info instead.
fn write_magmom_beside(path: &str, structure: &Structure) {
    use crate::utils::console;
    let Some(tags) = magmom::vasp_incar_tags(structure) else { return };
    let dir = Path::new(path).parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let incar = dir.join("INCAR");
    if incar.exists() {
        console::log_info(&format!(
            "Not changing the existing {}; the magnetic tags for this POSCAR are in Structure Info",
            incar.display()
        ));
        console::info_report(&format!("INCAR magnetic tags for {}:\n{}", path, tags));
        return;
    }
    let text = format!(
        "# Magnetic tags written by CView to go with {}\n# (atom order as in that POSCAR). Add the rest of your settings.\n{}",
        Path::new(path).file_name().unwrap_or_default().to_string_lossy(),
        tags
    );
    match std::fs::write(&incar, text) {
        Ok(()) => console::log_info(&format!("Wrote the magnetic moments to {}", incar.display())),
        Err(e) => console::log_warn(&format!("Could not write {}: {}", incar.display(), e)),
    }
}

/// True if `path` is a density-of-states file CView reads (SPR-KKR `.dos`,
/// VASP DOSCAR, Quantum ESPRESSO `dos.x` / `projwfc.x`), recognised by content.
pub fn is_dos_file(path: &str) -> bool {
    sprkkr_dos::sniff(path) || doscar::sniff(path) || qe_dos::sniff(path)
}

/// Plain band files (VASP EIGENVAL / PROCAR, QE bands.x filband or bands XML).
/// (A vasprun.xml is a structure first; the Band Structure window reads its bands.)
pub fn is_bands_file(path: &str) -> bool {
    eigenval::is_eigenval(path) || eigenval::is_procar(path) || qe_bands::is_bands_file(path)
}

/// The bands of a VASP (vasprun.xml, EIGENVAL, PROCAR) or Quantum ESPRESSO
/// (XML, bands.x filband) run; with `fat` also the fat-band weights.
/// None once `cancelled`.
pub fn load_bands_cancellable(
    path: &str,
    fat: Option<&vasprun_bands::Fat>,
    cancelled: &dyn Fn() -> bool,
) -> std::io::Result<Option<crate::model::bands::Bands>> {
    if eigenval::is_eigenval(path) || eigenval::is_procar(path) {
        eigenval::parse_cancellable(path, fat, cancelled)
    } else if vasprun::sniff(path) {
        vasprun_bands::parse_cancellable(path, fat, cancelled)
    } else if qe_bands::sniff(path) {
        qe_bands::parse_cancellable(path, fat, cancelled)
    } else {
        Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "not a band-structure file CView reads (VASP vasprun.xml, EIGENVAL, PROCAR; Quantum ESPRESSO XML or bands.x output)",
        ))
    }
}

/// The band file to open for the run in `dir`: the newest VASP vasprun.xml,
/// else EIGENVAL/PROCAR, else a Quantum ESPRESSO bands XML or `bands.x` file.
pub fn find_bands_in(dir: &std::path::Path) -> Option<std::path::PathBuf> {
    let mut xml: Vec<(std::time::SystemTime, std::path::PathBuf)> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|e| {
            let name = e.file_name().to_string_lossy().to_string();
            name.contains("vasprun") && name.ends_with(".xml") && vasprun::sniff(&e.path().to_string_lossy())
        })
        .map(|e| (e.metadata().and_then(|m| m.modified()).unwrap_or(std::time::UNIX_EPOCH), e.path()))
        .collect();
    xml.sort_by_key(|f| std::cmp::Reverse(f.0));
    let plain = ["EIGENVAL", "PROCAR"]
        .map(|n| dir.join(n))
        .into_iter()
        .find(|p| eigenval::is_eigenval(&p.to_string_lossy()) || eigenval::is_procar(&p.to_string_lossy()));
    xml.into_iter().next().map(|f| f.1).or(plain).or_else(|| qe_bands::find_bands_in(dir))
}

/// Read a density of states, whichever code wrote it.
pub fn load_dos(path: &str) -> std::io::Result<crate::model::dos::Dos> {
    load_dos_cancellable(path, &|| false).map(|d| d.expect("not cancelled"))
}

/// `load_dos`, giving None once `cancelled` says so (a vasprun.xml is read
/// by streaming and can be large).
pub fn load_dos_cancellable(path: &str, cancelled: &dyn Fn() -> bool) -> std::io::Result<Option<crate::model::dos::Dos>> {
    if std::fs::metadata(path)?.len() == 0 {
        return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "the file is empty (0 bytes)"));
    }
    if doscar::sniff(path) {
        doscar::parse(path).map(Some)
    } else if sprkkr_dos::sniff(path) {
        sprkkr_dos::parse(path).map(Some)
    } else if qe_dos::sniff(path) {
        qe_dos::parse(path).map(Some)
    } else if vasprun::sniff(path) {
        vasprun_dos::parse_cancellable(path, cancelled)
    } else {
        Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "not a density-of-states file CView reads (VASP DOSCAR or vasprun.xml, SPR-KKR .dos, Quantum ESPRESSO .dos / .pdos_tot)",
        ))
    }
}

/// DOS files in `dir`: `DOSCAR*`, SPR-KKR `*.dos` (except `*_SCFSTART.dos`,
/// written at the start of an SCF run, not by TASK DOS), and Quantum ESPRESSO
/// `dos.x` (`*.dos` / `*.dat`) newest first; then QE `*.pdos_tot`, bare QE
/// `*.pdos_atm#*`, and `*vasprun*.xml` (it may hold a DOS; reading it tells).
pub fn find_dos_in(dir: &std::path::Path) -> Vec<std::path::PathBuf> {
    let mut found: Vec<(u8, std::time::SystemTime, std::path::PathBuf)> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter_map(|e| {
            let p = e.path();
            if !p.is_file() {
                return None;
            }
            let name = p.file_name()?.to_string_lossy().to_string();
            let path = p.to_string_lossy();
            // "DOSCAR_OPT": the DOS of a KPOINTS_OPT path, not the crystal's.
            if name.contains("_OPT") {
                return None;
            }
            let rank = if (name.starts_with("DOSCAR") && doscar::sniff(&path))
                || (name.ends_with(".dos")
                    && !name.ends_with("_SCFSTART.dos")
                    && (sprkkr_dos::sniff(&path) || qe_dos::sniff_dos(&path)))
                || (name.ends_with(".dat") && qe_dos::sniff_dos(&path))
            {
                0u8
            } else if name.ends_with(".pdos_tot") && qe_dos::sniff_pdos_tot(&path) {
                1u8
            } else if name.contains(".pdos_atm#") && qe_dos::sniff_pdos_atm(&path) {
                2u8
            } else if name.contains("vasprun") && name.ends_with(".xml") && vasprun::sniff(&path) {
                3u8
            } else {
                return None;
            };
            let mtime = e.metadata().and_then(|m| m.modified()).unwrap_or(std::time::UNIX_EPOCH);
            Some((rank, mtime, p))
        })
        .collect();
    found.sort_by_key(|f| (f.0, std::cmp::Reverse(f.1)));
    found.into_iter().map(|(_, _, p)| p).collect()
}

#[cfg(test)]
mod dispatch_tests {
    use super::is_sprkkr_potential;

    #[test]
    fn sprkkr_potentials_are_recognised_by_extension() {
        for ok in ["fealfe2.pot", "fealfe2.pot_new", "a/b/x_scf.pot_old", "x.pot_0"] {
            assert!(is_sprkkr_potential(ok), "{ok}");
        }
        for no in ["potcar", "POTCAR".to_lowercase().as_str(), "x.potato", "x.pdb", "pot", "x.pot.bak"] {
            assert!(!is_sprkkr_potential(no), "{no}");
        }
    }
}
