// src/io/poscar.rs

use crate::model::structure::{Atom, Structure};
use crate::utils::linalg::{cart_to_frac, frac_to_cart};
use std::fs::File;
use std::io::{self, BufRead, Write};

pub fn parse(path: &str) -> io::Result<Structure> {
    let file = File::open(path)?;
    let reader = io::BufReader::new(file);
    let mut lines = reader.lines();

    // 1. Comment Line
    let _comment = lines
        .next()
        .ok_or(io::Error::new(io::ErrorKind::InvalidData, "Empty file"))??;

    // 2. Scaling Factor
    let scale_line = lines.next().ok_or(io::Error::new(
        io::ErrorKind::InvalidData,
        "Missing scaling factor",
    ))??;

    // 3. Lattice Vectors
    let mut lattice = [[0.0; 3]; 3];
    for i in 0..3 {
        let line = lines.next().ok_or(io::Error::new(
            io::ErrorKind::InvalidData,
            "Missing lattice vector",
        ))??;
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 3 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Invalid lattice vector",
            ));
        }
        for j in 0..3 {
            let val: f64 = parts[j].parse().map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, "Invalid float in lattice")
            })?;
            lattice[i][j] = val;
        }
    }
    let scale = scale_lattice(&scale_line, &mut lattice)?;

    // 4. Elements & Counts
    let line_a = lines.next().ok_or(io::Error::new(
        io::ErrorKind::InvalidData,
        "Missing atoms info",
    ))??;
    let parts_a: Vec<&str> = line_a.split_whitespace().collect();

    let mut elements = Vec::new();
    let mut counts = Vec::new();

    // Check if line A contains letters (Elements) or numbers (Counts)
    let first_char = parts_a.first().unwrap_or(&"").chars().next().unwrap_or(' ');

    if first_char.is_alphabetic() {
        // Line A is Symbols
        for s in parts_a {
            elements.push(species_symbol(s));
        }
        // Read next line for counts
        let line_b = lines.next().ok_or(io::Error::new(
            io::ErrorKind::InvalidData,
            "Missing atom counts",
        ))??;
        let parts_b: Vec<&str> = line_b.split_whitespace().collect();
        for s in parts_b {
            counts.push(
                super::count(s).ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "Invalid atom count"))?,
            );
        }
    } else {
        // Line A is Counts (VASP 4 style)
        for s in parts_a {
            counts.push(
                super::count(s).ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "Invalid atom count"))?,
            );
        }
        // Generate placeholder elements
        for i in 0..counts.len() {
            elements.push(format!("El{}", i + 1));
        }
    }

    if elements.len() != counts.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{} species names but {} atom counts", elements.len(), counts.len()),
        ));
    }

    // 5. Check for "Selective dynamics"
    let mut line_mode = lines.next().ok_or(io::Error::new(
        io::ErrorKind::InvalidData,
        "Unexpected end of file",
    ))??;

    if line_mode.trim().to_lowercase().starts_with("s") {
        // Skip this line and read the next one
        line_mode = lines.next().ok_or(io::Error::new(
            io::ErrorKind::InvalidData,
            "Missing mode after Selective dynamics",
        ))??;
    }

    // 6. Coordinate Mode
    let is_fractional = match line_mode.trim().to_lowercase().chars().next() {
        Some('d') => true,              // Direct
        Some('c') | Some('k') => false, // Cartesian
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Unknown coordinate mode",
            ))
        }
    };

    // 7. Read Atoms
    let mut atoms = Vec::new();
    let mut atom_id = 0;

    for (elem_idx, &count) in counts.iter().enumerate() {
        let element = &elements[elem_idx];

        for _ in 0..count {
            let line = lines.next().ok_or(io::Error::new(
                io::ErrorKind::InvalidData,
                "Not enough atom lines",
            ))??;
            let parts: Vec<&str> = line.split_whitespace().collect();

            // Only take first 3 parts (ignores "T T T" selective dynamics flags)
            if parts.len() < 3 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "Invalid atom line",
                ));
            }

            let c1: f64 = parts[0]
                .parse()
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "Invalid coordinate"))?;
            let c2: f64 = parts[1]
                .parse()
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "Invalid coordinate"))?;
            let c3: f64 = parts[2]
                .parse()
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "Invalid coordinate"))?;

            let position = if is_fractional {
                // Convert fractional to Cartesian using nalgebra
                frac_to_cart([c1, c2, c3], lattice)
            } else {
                // Scale Cartesian coordinates
                [c1 * scale[0], c2 * scale[1], c3 * scale[2]]
            };

            atoms.push(Atom {
                element: element.clone(),
                position,
                original_index: atom_id,
                oxidation: None,
                occupancy: 1.0,
                magmom: None,
            });
            atom_id += 1;
        }
    }

    // Generate Formula String
    let formula = elements
        .iter()
        .zip(counts.iter())
        .map(|(e, c)| format!("{}{}", e, c))
        .collect::<Vec<String>>()
        .join("");

    Ok(Structure {
        lattice,
        atoms,
        formula,
        is_periodic: true,
    })
}

/// Apply a POSCAR's scaling line to its lattice vectors (rows) and return the
/// factors for x, y and z, which Cartesian positions take too. As in VASP, one
/// positive number multiplies, a negative one is the cell volume in Å³, and
/// three positive numbers scale x, y and z separately. Text after the numbers
/// is a comment.
pub(crate) fn scale_lattice(line: &str, lattice: &mut [[f64; 3]; 3]) -> io::Result<[f64; 3]> {
    let bad = |m: String| io::Error::new(io::ErrorKind::InvalidData, m);
    let v: Vec<f64> = line.split_whitespace().map_while(|t| t.parse().ok()).collect();
    let factors = match v[..] {
        [x, y, z, ..] => [x, y, z],
        [s, ..] if s < 0.0 => {
            let volume = crate::utils::linalg::mat3_det(*lattice).abs();
            if volume < 1e-12 {
                return Err(bad("the lattice vectors span no volume to scale".into()));
            }
            [(-s / volume).cbrt(); 3]
        }
        [s, ..] => [s; 3],
        [] => return Err(bad(format!("Invalid scaling factor '{}'", line.trim()))),
    };
    if !factors.iter().all(|f| f.is_finite() && *f > 0.0) {
        return Err(bad(format!("Invalid scaling factor '{}'", line.trim())));
    }
    for row in lattice.iter_mut() {
        for (x, f) in row.iter_mut().zip(factors) {
            *x *= f;
        }
    }
    Ok(factors)
}

/// The element of a species name that also names its potential: "Si_sv",
/// "Fe_pv/1a2b3c" and "O/d4e5f6" are Si, Fe and O.
pub(crate) fn species_symbol(name: &str) -> String {
    match name.split(['_', '/']).next() {
        Some(s) if !s.is_empty() => s.to_string(),
        _ => name.to_string(),
    }
}

/// The order a written POSCAR lists the atoms in: grouped by element
/// (stable, so atoms of one element keep their order). Anything written to
/// go with the POSCAR, such as MAGMOM, must follow it.
pub fn write_order(structure: &Structure) -> Vec<usize> {
    let mut order: Vec<usize> = (0..structure.atoms.len()).collect();
    order.sort_by(|&a, &b| structure.atoms[a].element.cmp(&structure.atoms[b].element));
    order
}

pub fn write(path: &str, structure: &Structure) -> io::Result<()> {
    if structure.atoms.iter().any(|a| a.occupancy < 0.99) {
        crate::utils::console::log_warn(
            "POSCAR format has no occupancy field — partial occupancies are discarded on export",
        );
    }
    let mut file = std::fs::File::create(path)?;

    // 1. Comment
    writeln!(file, "Exported by CView")?;

    // 2. Scale
    writeln!(file, "1.0")?;

    // 3. Lattice
    for vec in &structure.lattice {
        writeln!(file, "  {:15.9} {:15.9} {:15.9}", vec[0], vec[1], vec[2])?;
    }

    // 4. Species logic (VASP 5 format)
    let mut groups: Vec<(String, usize)> = Vec::new();
    if !structure.atoms.is_empty() {
        // Group consecutive atoms of same type
        // VASP expects grouped atoms - sort by element first
        let temp_atoms: Vec<Atom> =
            write_order(structure).into_iter().map(|i| structure.atoms[i].clone()).collect();

        let mut current_el = temp_atoms[0].element.clone();
        let mut count = 0;

        // Count groups
        for atom in &temp_atoms {
            if atom.element == current_el {
                count += 1;
            } else {
                groups.push((current_el.clone(), count));
                current_el = atom.element.clone();
                count = 1;
            }
        }
        groups.push((current_el, count));

        // Write Element Symbols
        for (el, _) in &groups {
            write!(file, " {:>4} ", el)?;
        }
        writeln!(file)?;

        // Write Counts
        for (_, c) in &groups {
            write!(file, " {:>4} ", c)?;
        }
        writeln!(file)?;

        // 5. Mode (Direct = fractional coordinates)
        writeln!(file, "Direct")?;

        // 6. Coordinates in fractional (must match sorted order!)
        for atom in &temp_atoms {
            let frac = cart_to_frac(atom.position, structure.lattice).unwrap_or([0.0, 0.0, 0.0]);
            writeln!(file, "  {:15.9} {:15.9} {:15.9}", frac[0], frac[1], frac[2])?;
        }
    } else {
        // Empty case
        writeln!(file, "Direct")?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static COUNTER: AtomicU64 = AtomicU64::new(0);

    /// Temp file that cleans itself up on drop. Keeps parser tests hermetic
    /// (no reliance on repo sample files) and parallel-safe (unique names).
    struct TmpFile(std::path::PathBuf);
    impl TmpFile {
        fn new(ext: &str, contents: &str) -> Self {
            let mut p = std::env::temp_dir();
            let n = COUNTER.fetch_add(1, Ordering::Relaxed);
            p.push(format!("cview_poscar_{}_{}{}", std::process::id(), n, ext));
            std::fs::write(&p, contents).unwrap();
            TmpFile(p)
        }
        fn path(&self) -> &str {
            self.0.to_str().unwrap()
        }
    }
    impl Drop for TmpFile {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    fn approx(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-6, "{a} != {b}");
    }

    #[test]
    fn parses_vasp5_direct_coords() {
        // Element symbols + counts, fractional (Direct) coordinates.
        let f = TmpFile::new(
            ".vasp",
            "Cubic test\n1.0\n\
             4.0 0.0 0.0\n0.0 4.0 0.0\n0.0 0.0 4.0\n\
             Si O\n1 2\nDirect\n\
             0.5 0.5 0.5\n0.0 0.0 0.0\n0.25 0.25 0.25\n",
        );
        let s = parse(f.path()).unwrap();
        assert!(s.is_periodic);
        assert_eq!(s.atoms.len(), 3);
        assert_eq!(s.atoms[0].element, "Si");
        assert_eq!(s.atoms[1].element, "O");
        assert_eq!(s.atoms[2].element, "O");
        // frac (0.5,0.5,0.5) in a 4 Å cube → cart (2,2,2).
        approx(s.atoms[0].position[0], 2.0);
        approx(s.atoms[0].position[1], 2.0);
        approx(s.atoms[0].position[2], 2.0);
    }

    #[test]
    fn parses_cartesian_with_scale() {
        // Scale factor 2.0 multiplies both lattice and Cartesian coords.
        let f = TmpFile::new(
            ".vasp",
            "Cart test\n2.0\n\
             1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n\
             H\n1\nCartesian\n1.0 2.0 3.0\n",
        );
        let s = parse(f.path()).unwrap();
        approx(s.lattice[0][0], 2.0);
        approx(s.atoms[0].position[0], 2.0);
        approx(s.atoms[0].position[1], 4.0);
        approx(s.atoms[0].position[2], 6.0);
    }

    #[test]
    fn scaling_line_one_number_three_numbers_or_a_volume() {
        let cube = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]];
        let run = |line: &str| {
            let mut l = cube;
            scale_lattice(line, &mut l).map(|f| (f, l))
        };
        let (f, l) = run(" 1.5 ! a comment").unwrap();
        assert_eq!((f, l[2][2]), ([1.5; 3], 3.0));
        let (f, l) = run("1.0 2.0 3.0").unwrap();
        assert_eq!((f, l[0][0], l[1][1], l[2][2]), ([1.0, 2.0, 3.0], 2.0, 4.0, 6.0));
        let (f, l) = run("-64").unwrap();
        approx(f[0], 2.0);
        approx(l[0][0], 4.0);
        for line in ["0", "0.0", "", "x", "nan", "1 -1 1", "1 0 1"] {
            assert!(run(line).is_err(), "{line:?}");
        }
        let mut flat = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        assert!(scale_lattice("-10", &mut flat).is_err());
    }

    #[test]
    fn species_names_of_potentials_are_elements() {
        for (name, el) in [("Si", "Si"), ("Si_sv", "Si"), ("Si_sv/1a2b3c", "Si"), ("O/1a2b3c", "O"), ("/x", "/x")] {
            assert_eq!(species_symbol(name), el);
        }
    }

    #[test]
    fn parses_vasp4_counts_only_gives_placeholder_elements() {
        // VASP 4 style: no symbol line, so elements become El1, El2, ...
        let f = TmpFile::new(
            "",
            "V4\n1.0\n\
             3 0 0\n0 3 0\n0 0 3\n\
             2\nDirect\n0.0 0.0 0.0\n0.5 0.5 0.5\n",
        );
        let s = parse(f.path()).unwrap();
        assert_eq!(s.atoms.len(), 2);
        assert_eq!(s.atoms[0].element, "El1");
        assert_eq!(s.atoms[1].element, "El1");
    }

    #[test]
    fn skips_selective_dynamics_line() {
        let f = TmpFile::new(
            ".vasp",
            "SD test\n1.0\n\
             4.0 0.0 0.0\n0.0 4.0 0.0\n0.0 0.0 4.0\n\
             H\n1\nSelective dynamics\nDirect\n0.0 0.0 0.0 T T T\n",
        );
        let s = parse(f.path()).unwrap();
        assert_eq!(s.atoms.len(), 1);
        approx(s.atoms[0].position[0], 0.0);
    }

    #[test]
    fn write_then_parse_roundtrips_positions() {
        let original = Structure {
            lattice: [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
            atoms: vec![
                Atom {
                    element: "Na".into(),
                    position: [0.0, 0.0, 0.0],
                    original_index: 0,
                    oxidation: None,
                    occupancy: 1.0,
                    magmom: None,
                },
                Atom {
                    element: "Cl".into(),
                    position: [2.5, 2.5, 2.5],
                    original_index: 1,
                    oxidation: None,
                    occupancy: 1.0,
                    magmom: None,
                },
            ],
            formula: String::new(),
            is_periodic: true,
        };
        let f = TmpFile::new(".vasp", "");
        write(f.path(), &original).unwrap();
        let s = parse(f.path()).unwrap();
        assert_eq!(s.atoms.len(), 2);
        // Writer sorts by element (Cl before Na); match by element to compare.
        let cl = s.atoms.iter().find(|a| a.element == "Cl").unwrap();
        approx(cl.position[0], 2.5);
        approx(cl.position[1], 2.5);
        approx(cl.position[2], 2.5);
    }

    #[test]
    fn damaged_files_do_not_panic() {
        crate::io::damage::check("POSCAR", "x\n-64.0\n4 0 0\n0 4 0\n0 0 4\nFe_pv O\n1 2\nSelective dynamics\nDirect\n0 0 0 T T F\n0.5 0.5 0 T T T\n0.5 0 0.5 T T T\n".as_bytes());
        crate::io::damage::check("a.vasp", "Si O\n1 2 3\n4 0 0\n0 4 0\n0 0 4\n1 2\nCartesian\n0 0 0\n0.5 0.5 0\n0.5 0 0.5\n".as_bytes());
    }
}
