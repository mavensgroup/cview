// src/io/lammps_data.rs
//
// LAMMPS data files (`read_data` input: `.data`, `.lmp`, `data.*`, often
// `.dat`): the box, atoms with their types and molecule IDs, masses and the
// bond list. Coefficients, angles, dihedrals and impropers are skipped.
//
//   <title line>
//   17862 atoms
//   17823 bonds
//   8 atom types
//   -31.79 31.79 xlo xhi   (and ylo yhi, zlo zhi, optional xy xz yz)
//
//   Masses
//   1 1.008  # HGA2
//
//   Atoms # full
//   1 1 2 0.090 -8.93 64.27 47.18 [ix iy iz]
//
//   Bonds
//   1 8 1 6
//
// Atom styles atomic, charge, bond, angle, molecular and full are read;
// without a `# style` hint the column count decides. Elements come from the
// masses (as for a dump with a `mass` column); unknown masses give `Type n`.
//
// A data file is also the topology for a dump of the same system: opening a
// dump looks for one beside it (`find_beside`) and `attach` takes elements,
// molecules and bonds from it.

use crate::io::lammps_dump::{element_from_mass, AtomInfo};
use crate::model::topology::Topology;
use crate::model::trajectory::{Frame, Trajectory};
use crate::model::{Atom, Structure};
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// A parsed data file, atoms sorted by ID.
#[derive(Clone, Debug)]
pub struct DataFile {
    /// Cell vectors as rows.
    pub lattice: [[f64; 3]; 3],
    pub ids: Vec<i64>,
    /// Atom type per atom, as written (a number or a type label).
    pub types: Vec<String>,
    /// Molecule ID per atom, for styles that have one.
    pub mol: Option<Vec<i64>>,
    /// Cartesian positions relative to the box origin, with image flags
    /// applied when present.
    pub positions: Vec<[f64; 3]>,
    /// Mass per atom type.
    pub masses: HashMap<String, f64>,
    /// Bonds as atom index pairs.
    pub bonds: Vec<[usize; 2]>,
}

impl DataFile {
    /// Element of an atom type, from its mass.
    pub fn element_of_type(&self, t: &str) -> Option<&'static str> {
        self.masses.get(t).and_then(|&m| element_from_mass(m))
    }

    /// Element (or `Type n`) per atom.
    pub fn species(&self) -> Vec<String> {
        self.types
            .iter()
            .map(|t| self.element_of_type(t).map_or_else(|| format!("Type {t}"), str::to_string))
            .collect()
    }

    pub fn topology(&self) -> Option<Topology> {
        if self.mol.is_none() && self.bonds.is_empty() {
            return None;
        }
        Some(Topology::new(self.ids.len(), self.mol.clone(), self.bonds.clone()))
    }

    /// The system as a structure with whole molecules, and its topology.
    pub fn structure(&self) -> (Structure, Option<Topology>) {
        let topo = self.topology();
        let mut pos = self.positions.clone();
        if let Some(t) = &topo {
            t.make_whole(&mut pos, &self.lattice);
        }
        let atoms = self
            .species()
            .into_iter()
            .zip(pos)
            .enumerate()
            .map(|(i, (element, position))| Atom {
                element,
                position,
                original_index: i,
                oxidation: None,
                occupancy: 1.0,
                magmom: None,
            })
            .collect();
        let s = Structure { lattice: self.lattice, atoms, formula: "LAMMPS data".into(), is_periodic: true };
        (s, topo)
    }
}

/// The number of atoms a data file's header declares, if `path` looks like
/// one: a title line, then `N atoms` and `xlo xhi` among the header lines.
pub fn header_atoms(path: &Path) -> Option<usize> {
    let f = File::open(path).ok()?;
    let mut atoms = None;
    let mut has_box = false;
    for (k, line) in BufReader::new(f).lines().take(80).enumerate() {
        let line = line.ok()?;
        if k == 0 {
            if line.trim_start().starts_with("ITEM:") {
                return None;
            }
            continue; // title
        }
        let body = line.split('#').next().unwrap_or("").trim();
        let t: Vec<&str> = body.split_whitespace().collect();
        match t.as_slice() {
            [n, "atoms"] => atoms = n.parse().ok(),
            [_, _, "xlo", "xhi"] => has_box = true,
            [first, ..] if first.parse::<f64>().is_err() => break, // first section
            _ => {}
        }
    }
    atoms.filter(|_| has_box)
}

pub fn sniff(path: &str) -> bool {
    header_atoms(Path::new(path)).is_some()
}

/// Section names that open a block of numeric lines.
fn is_header(first_token: &str) -> bool {
    first_token.chars().next().is_some_and(|c| c.is_ascii_alphabetic())
}

pub fn parse(path: &str) -> io::Result<DataFile> {
    let f = File::open(path)?;
    let mut lines = BufReader::with_capacity(1 << 20, f).lines();
    lines.next().transpose()?; // title

    let mut n_atoms = None;
    let mut lo_hi = [[0.0f64; 2]; 3];
    let mut tilt = [0.0f64; 3];
    let mut section = String::new();
    let mut style_hint = String::new();
    let mut masses = HashMap::new();
    let mut labels: HashMap<String, String> = HashMap::new();
    let mut atom_rows: Vec<AtomRow> = Vec::new();
    let mut bond_rows: Vec<[i64; 2]> = Vec::new();
    let mut in_header = true;
    let mut n_bonds = 0usize;

    for line in lines {
        let line = line?;
        let (body, comment) = match line.split_once('#') {
            Some((b, c)) => (b.trim(), c.trim()),
            None => (line.trim(), ""),
        };
        if body.is_empty() {
            continue;
        }
        let t: Vec<&str> = body.split_whitespace().collect();
        if is_header(t[0]) {
            in_header = false;
            section = body.to_string();
            style_hint = comment.split_whitespace().next().unwrap_or("").to_string();
            continue;
        }
        if in_header {
            match t.as_slice() {
                [n, "atoms"] => n_atoms = n.parse::<usize>().ok(),
                [n, "bonds"] => n_bonds = n.parse().unwrap_or(0),
                [a, b, "xlo", "xhi"] => lo_hi[0] = [num(a)?, num(b)?],
                [a, b, "ylo", "yhi"] => lo_hi[1] = [num(a)?, num(b)?],
                [a, b, "zlo", "zhi"] => lo_hi[2] = [num(a)?, num(b)?],
                [a, b, c, "xy", "xz", "yz"] => tilt = [num(a)?, num(b)?, num(c)?],
                _ => {}
            }
            continue;
        }
        match section.as_str() {
            "Masses" if t.len() >= 2 => {
                masses.insert(t[0].to_string(), num(t[1])?);
            }
            "Atom Type Labels" if t.len() >= 2 => {
                labels.insert(t[1].to_string(), t[0].to_string());
            }
            "Atoms" => atom_rows.push(atom_row(&t, &style_hint, n_bonds > 0)?),
            "Bonds" if t.len() >= 4 => bond_rows.push([int(t[2])?, int(t[3])?]),
            _ => {}
        }
    }

    let n = n_atoms.ok_or_else(|| bad("no 'atoms' count in the data file header"))?;
    if atom_rows.len() != n {
        return Err(bad(format!("header says {n} atoms, the Atoms section has {}", atom_rows.len())));
    }
    // Types written as labels: back to the numbers the Masses use.
    for row in atom_rows.iter_mut() {
        if let Some(num) = labels.get(&row.2) {
            row.2 = num.clone();
        }
    }
    atom_rows.sort_by_key(|r| r.0);

    let [xy, xz, yz] = tilt;
    let lattice = [
        [lo_hi[0][1] - lo_hi[0][0], 0.0, 0.0],
        [xy, lo_hi[1][1] - lo_hi[1][0], 0.0],
        [xz, yz, lo_hi[2][1] - lo_hi[2][0]],
    ];
    let origin = [lo_hi[0][0], lo_hi[1][0], lo_hi[2][0]];
    let positions = atom_rows
        .iter()
        .map(|(_, _, _, p, img)| {
            let mut q = [p[0] - origin[0], p[1] - origin[1], p[2] - origin[2]];
            for (a, &i) in img.iter().enumerate() {
                for d in 0..3 {
                    q[d] += i as f64 * lattice[a][d];
                }
            }
            q
        })
        .collect();
    let ids: Vec<i64> = atom_rows.iter().map(|r| r.0).collect();
    let index: HashMap<i64, usize> = ids.iter().enumerate().map(|(k, &id)| (id, k)).collect();
    let mut bonds = Vec::with_capacity(bond_rows.len());
    let mut missing = 0;
    for [a, b] in bond_rows {
        match (index.get(&a), index.get(&b)) {
            (Some(&i), Some(&j)) => bonds.push([i, j]),
            _ => missing += 1,
        }
    }
    if missing > 0 {
        crate::utils::console::log_warn(&format!("{path}: {missing} bond(s) name atoms that are not in the file; skipped"));
    }
    let mol = atom_rows.iter().map(|r| r.1).collect::<Option<Vec<i64>>>();
    Ok(DataFile {
        lattice,
        types: atom_rows.iter().map(|r| r.2.clone()).collect(),
        ids,
        mol,
        positions,
        masses,
        bonds,
    })
}

fn num(t: &str) -> io::Result<f64> {
    t.parse().map_err(|_| bad(format!("bad number '{t}'")))
}

fn int(t: &str) -> io::Result<i64> {
    t.parse().map_err(|_| bad(format!("bad integer '{t}'")))
}

/// One line of the Atoms section: (id, molecule, type, position, image).
type AtomRow = (i64, Option<i64>, String, [f64; 3], [i64; 3]);

fn atom_row(t: &[&str], style: &str, has_bonds: bool) -> io::Result<AtomRow> {
    // Columns before x y z, and whether the second is the molecule ID.
    let (pre, with_mol) = match style {
        "atomic" => (2, false),
        "charge" => (3, false),
        "bond" | "angle" | "molecular" => (3, true),
        "full" => (4, true),
        // No hint: the column count, with or without image flags.
        _ => match t.len() {
            5 | 8 => (2, false),
            6 | 9 => (3, has_bonds),
            _ => (4, true),
        },
    };
    if t.len() < pre + 3 {
        return Err(bad(format!("short Atoms line: '{}'", t.join(" "))));
    }
    let id = int(t[0])?;
    let (mol, ty) = if with_mol { (Some(int(t[1])?), t[2]) } else { (None, t[1]) };
    let p = [num(t[pre])?, num(t[pre + 1])?, num(t[pre + 2])?];
    let img = if t.len() >= pre + 6 {
        [int(t[pre + 3]).unwrap_or(0), int(t[pre + 4]).unwrap_or(0), int(t[pre + 5]).unwrap_or(0)]
    } else {
        [0; 3]
    };
    Ok((id, mol, ty.to_string(), p, img))
}

/// A data file in the same folder as `dump` declaring `n_atoms` atoms:
/// `*.data`, `*.lmp`, `*.lammps`, `*.dat` or `data.*`. One sharing the
/// dump's name stem wins, then the most recently modified.
pub fn find_beside(dump: &str, n_atoms: usize) -> Option<PathBuf> {
    let dump = Path::new(dump);
    let dir = dump.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let stem = dump.file_stem().map(|s| s.to_string_lossy().to_lowercase());
    let mut found: Vec<(bool, std::time::SystemTime, PathBuf)> = Vec::new();
    for entry in std::fs::read_dir(dir).ok()?.flatten() {
        let p = entry.path();
        if p == dump || !p.is_file() {
            continue;
        }
        let name = p.file_name().map(|s| s.to_string_lossy().to_lowercase()).unwrap_or_default();
        let ext_ok = [".data", ".lmp", ".lammps", ".dat"].iter().any(|e| name.ends_with(e)) || name.starts_with("data.");
        if !ext_ok || header_atoms(&p) != Some(n_atoms) {
            continue;
        }
        let same_stem = p.file_stem().map(|s| s.to_string_lossy().to_lowercase()) == stem;
        let time = entry.metadata().and_then(|m| m.modified()).unwrap_or(std::time::UNIX_EPOCH);
        found.push((same_stem, time, p));
    }
    found.sort_by(|a, b| b.0.cmp(&a.0).then(b.1.cmp(&a.1)));
    found.into_iter().next().map(|(_, _, p)| p)
}

/// Give `traj` the elements, molecules and bonds of `data` (when given) and
/// the molecule IDs of `info`, then make molecules whole in every frame.
/// Returns the topology, or None when there is nothing molecular to add.
/// Fails when `data` does not describe the same atoms.
pub fn attach(traj: &mut Trajectory, info: &AtomInfo, data: Option<&DataFile>) -> Result<Option<Topology>, String> {
    let n = traj.species.len();
    if let Some(d) = data {
        if d.ids.len() != n {
            return Err(format!("the data file has {} atoms, the trajectory {}", d.ids.len(), n));
        }
        if info.ids.as_ref().is_some_and(|ids| *ids != d.ids) {
            return Err("the data file numbers its atoms differently from the trajectory".into());
        }
        // Atoms named only by type get the element of that type's mass.
        for sp in traj.species.iter_mut() {
            if let Some(el) = sp.strip_prefix("Type ").and_then(|t| d.element_of_type(t)) {
                *sp = el.to_string();
            }
        }
    }
    let mol = info.mol.clone().or_else(|| data.and_then(|d| d.mol.clone()));
    let bonds = data.map(|d| d.bonds.clone()).unwrap_or_default();
    if mol.is_none() && bonds.is_empty() {
        return Ok(None);
    }
    let topo = Topology::new(n, mol, bonds);
    if traj.is_periodic {
        for f in traj.frames.iter_mut() {
            let mut p: Vec<[f64; 3]> = (*f.positions).clone();
            topo.make_whole(&mut p, &f.lattice);
            f.positions = Arc::new(p);
        }
    }
    Ok(Some(topo))
}

/// A one-frame trajectory of `s`, so a single structure can go through
/// `attach`.
pub fn single_frame(s: &Structure) -> Trajectory {
    Trajectory {
        species: s.atoms.iter().map(|a| a.element.clone()).collect(),
        frames: vec![Frame {
            lattice: s.lattice,
            positions: Arc::new(s.atoms.iter().map(|a| a.position).collect()),
            energy: None,
            max_force: None,
            step: None,
            time: None,
            magmoms: None,
        }],
        is_periodic: s.is_periodic,
        format: "LAMMPS",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn write_tmp(name: &str, body: &str) -> String {
        let dir = std::env::temp_dir().join(format!("cview-lmpdata-{}-{}", std::process::id(), name));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join(name);
        std::fs::File::create(&p).unwrap().write_all(body.as_bytes()).unwrap();
        p.to_string_lossy().to_string()
    }

    // Methane-like C–H plus a C–C pair split across the x faces.
    const DATA: &str = "\
test system

5 atoms
3 bonds
2 atom types

0.0 10.0 xlo xhi
0.0 10.0 ylo yhi
0.0 10.0 zlo zhi

Masses

1 12.011 # C
2 1.008 # H

Atoms # full

3 2 1 0.0 0.5 5.0 5.0
1 1 1 0.0 5.0 5.0 5.0
2 1 2 0.0 6.0 5.0 5.0
4 2 1 0.0 9.0 5.0 5.0
5 3 2 0.0 2.0 2.0 2.0

Bonds

1 1 1 2
2 1 3 4
3 1 1 99
";

    #[test]
    fn reads_atoms_masses_molecules_and_bonds() {
        let p = write_tmp("a.data", DATA);
        assert!(sniff(&p));
        let d = parse(&p).unwrap();
        assert_eq!(d.ids, vec![1, 2, 3, 4, 5]);
        assert_eq!(d.species(), vec!["C", "H", "C", "C", "H"]);
        assert_eq!(d.mol, Some(vec![1, 1, 2, 2, 3]));
        assert_eq!(d.bonds, vec![[0, 1], [2, 3]]); // the bond to atom 99 is dropped
        let (s, topo) = d.structure();
        let topo = topo.unwrap();
        // Two bonded pairs and a lone H.
        assert_eq!(topo.n_molecules, 3);
        // The C–C pair across the face is whole: 1.5 Å apart.
        let (a, b) = (s.atoms[2].position, s.atoms[3].position);
        assert!(((a[0] - b[0]).abs() - 1.5).abs() < 1e-9, "{a:?} {b:?}");
    }

    #[test]
    fn style_from_column_count_and_image_flags() {
        let body = "t\n\n2 atoms\n1 atom types\n0 4 xlo xhi\n0 4 ylo yhi\n0 4 zlo zhi\n\nMasses\n\n1 15.999\n\nAtoms\n\n1 1 1.0 1.0 1.0 1 0 0\n2 1 2.0 1.0 1.0\n";
        let p = write_tmp("b.data", body);
        let d = parse(&p).unwrap();
        assert!(d.mol.is_none());
        assert_eq!(d.positions[0], [5.0, 1.0, 1.0]);
        assert_eq!(d.species(), vec!["O", "O"]);
        assert!(d.topology().is_none());
    }

    #[test]
    fn a_dump_is_not_a_data_file() {
        let p = write_tmp("c.dump", "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n");
        assert!(!sniff(&p));
    }

    #[test]
    fn attach_names_types_and_finds_the_file_beside_the_dump() {
        let data = write_tmp("system.data", DATA);
        let dump = Path::new(&data).with_file_name("run.lammpstrj");
        std::fs::write(&dump, "ITEM: TIMESTEP\n0\n").unwrap();
        assert_eq!(find_beside(&dump.to_string_lossy(), 5), Some(PathBuf::from(&data)));
        assert_eq!(find_beside(&dump.to_string_lossy(), 6), None);

        let d = parse(&data).unwrap();
        let mut traj = Trajectory {
            species: vec!["Type 1".into(), "Type 2".into(), "Type 1".into(), "Type 1".into(), "Type 2".into()],
            frames: vec![Frame {
                lattice: d.lattice,
                positions: Arc::new(d.positions.clone()),
                energy: None,
                max_force: None,
                step: Some(0),
                time: None,
                magmoms: None,
            }],
            is_periodic: true,
            format: "LAMMPS dump",
        };
        let info = AtomInfo { ids: Some(vec![1, 2, 3, 4, 5]), mol: None };
        let topo = attach(&mut traj, &info, Some(&d)).unwrap().unwrap();
        assert_eq!(traj.species, vec!["C", "H", "C", "C", "H"]);
        assert_eq!(topo.bonds.len(), 2);
        let p = &traj.frames[0].positions;
        assert!(((p[2][0] - p[3][0]).abs() - 1.5).abs() < 1e-9);

        let other = AtomInfo { ids: Some(vec![1, 2, 3, 4, 6]), mol: None };
        assert!(attach(&mut traj.clone(), &other, Some(&d)).is_err());
    }

    #[test]
    fn damaged_files_do_not_panic() {
        crate::io::damage::check("a.data", DATA.as_bytes());
    }
}
