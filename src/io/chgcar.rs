// src/io/chgcar.rs
// VASP CHGCAR file parser, and LOCPOT and ELFCAR, which share its layout
// Supports: non-spin-polarized, spin-polarized (two grids), charge density difference
//
// The three differ in what the numbers are. CHGCAR holds the density times
// the cell volume, as total and magnetization. LOCPOT (eV) and ELFCAR (0 to
// 1) hold the values themselves, as spin up and spin down (checked on VASP
// 5.4.4 runs of bcc Fe: the mean of a LOCPOT's two grids is the OUTCAR's
// XC(G=0)). Nothing in the file says which it is, so the name decides.
// Parses atom positions and species for overlay on density slices

use std::fs::File;
use std::io::{self, BufRead, BufReader};

/// A single atom parsed from the CHGCAR header
#[derive(Clone, Debug)]
pub struct ChgcarAtom {
    /// Element symbol (e.g. "Ba", "Ti", "O")
    pub element: String,
    /// Fractional coordinates [0, 1)
    pub frac_coords: [f64; 3],
}

/// What the values on a grid are.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Quantity {
    /// Electrons (or μB) per volume, stored times the cell volume.
    #[default]
    Density,
    /// Local potential, eV (LOCPOT).
    Potential,
    /// Electron localization function, 0 to 1 (ELFCAR).
    Elf,
}

impl Quantity {
    /// From the name of a file in CHGCAR's layout.
    pub fn of_file(path: &str) -> Quantity {
        let name = std::path::Path::new(path).file_name().unwrap_or_default().to_string_lossy().to_uppercase();
        if name.contains("LOCPOT") {
            Quantity::Potential
        } else if name.contains("ELFCAR") {
            Quantity::Elf
        } else {
            Quantity::Density
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Quantity::Density => "density",
            Quantity::Potential => "local potential",
            Quantity::Elf => "electron localization function",
        }
    }

    /// Symbol of the values.
    pub fn symbol(self) -> &'static str {
        match self {
            Quantity::Density => "ρ",
            Quantity::Potential => "V",
            Quantity::Elf => "ELF",
        }
    }

    /// Unit of the values as shown; empty for a pure number.
    pub fn unit(self) -> &'static str {
        match self {
            Quantity::Density => "e/Å³",
            Quantity::Potential => "eV",
            Quantity::Elf => "",
        }
    }
}

/// Volumetric charge density data parsed from a CHGCAR file.
#[derive(Clone, Debug)]
pub struct ChgcarData {
    /// Lattice vectors [a, b, c] each as [x, y, z]
    pub lattice: [[f64; 3]; 3],
    /// Grid dimensions [nx, ny, nz]
    pub grid: [usize; 3],
    pub quantity: Quantity,
    /// Total charge density (ρ_up + ρ_down), flat array in Fortran order (x fastest)
    /// Raw VASP values (electrons, NOT divided by volume).
    /// Of a potential or ELF: the values, averaged over the two spins.
    pub charge_total: Vec<f64>,
    /// Magnetization density (ρ_up - ρ_down), present only for spin-polarized calculations.
    /// Of a non-collinear run: its component along the spin axis (SAXIS).
    /// Of a potential or ELF: spin up − spin down.
    pub charge_mag: Option<Vec<f64>>,
    /// Whether this is a spin-polarized calculation
    pub spin_polarized: bool,
    /// Atoms parsed from the CHGCAR header
    pub atoms: Vec<ChgcarAtom>,
    /// Species names in order (e.g. ["Ba", "Ti", "O"])
    pub species: Vec<String>,
}

impl ChgcarData {
    /// Returns the total number of grid points
    pub fn n_points(&self) -> usize {
        self.grid[0] * self.grid[1] * self.grid[2]
    }

    /// Half of the total belongs to each spin; an average is each spin's.
    fn spin_share(&self) -> f64 {
        if self.quantity == Quantity::Density { 0.5 } else { 1.0 }
    }

    /// Get spin-up density: (total + mag) / 2
    pub fn charge_up(&self) -> Option<Vec<f64>> {
        let mag = self.charge_mag.as_ref()?;
        let share = self.spin_share();
        Some(
            self.charge_total
                .iter()
                .zip(mag.iter())
                .map(|(t, m)| t * share + m * 0.5)
                .collect(),
        )
    }

    /// Get spin-down density: (total - mag) / 2
    pub fn charge_down(&self) -> Option<Vec<f64>> {
        let mag = self.charge_mag.as_ref()?;
        let share = self.spin_share();
        Some(
            self.charge_total
                .iter()
                .zip(mag.iter())
                .map(|(t, m)| t * share - m * 0.5)
                .collect(),
        )
    }

    /// Flat index from (ix, iy, iz) — Fortran column-major order (x fastest)
    pub fn index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        ix + self.grid[0] * (iy + self.grid[1] * iz)
    }

    /// Volume of the unit cell in Å³
    pub fn cell_volume(&self) -> f64 {
        let a = self.lattice[0];
        let b = self.lattice[1];
        let c = self.lattice[2];
        // Triple product  a · (b × c)
        (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))
            .abs()
    }

    /// What stored values are divided by to be physical: the cell volume for
    /// a density (VASP stores charge × volume), 1 for anything else.
    pub fn value_scale(&self) -> f64 {
        let vol = self.cell_volume();
        if self.quantity == Quantity::Density && vol.abs() > 1e-30 { vol } else { 1.0 }
    }

    /// Return density values normalized to e/Å³ for the total channel.
    pub fn normalized_total(&self) -> Vec<f64> {
        let scale = self.value_scale();
        self.charge_total.iter().map(|&v| v / scale).collect()
    }

    /// Return density values normalized to e/Å³ for the magnetization channel.
    pub fn normalized_mag(&self) -> Option<Vec<f64>> {
        let scale = self.value_scale();
        self.charge_mag.as_ref().map(|m| m.iter().map(|&v| v / scale).collect())
    }
}

pub fn parse(path: &str) -> io::Result<ChgcarData> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut lines = reader.lines();

    // ---- Line 1: comment ----
    let _comment = lines
        .next()
        .ok_or_else(|| io_err("Unexpected EOF: comment line"))??;

    // ---- Line 2: scale factor ----
    let scale_line = lines
        .next()
        .ok_or_else(|| io_err("Unexpected EOF: scale factor"))??;

    // ---- Lines 3-5: lattice vectors ----
    let mut lattice = [[0.0f64; 3]; 3];
    for row in &mut lattice {
        let line = lines
            .next()
            .ok_or_else(|| io_err("Unexpected EOF: lattice"))??;
        let vals = parse_floats(&line, 3)?;
        row.copy_from_slice(&vals[..3]);
    }
    let scale = super::poscar::scale_lattice(&scale_line, &mut lattice)?;

    // ---- Line 6: species names (optional in older VASP format) ----
    let species_or_counts = lines
        .next()
        .ok_or_else(|| io_err("Unexpected EOF: species/counts"))??;

    // Detect whether this line is species names or atom counts
    let (species_names, counts_line) = if species_or_counts
        .trim()
        .chars()
        .next()
        .map(|c| c.is_alphabetic())
        .unwrap_or(false)
    {
        let names: Vec<String> = species_or_counts
            .split_whitespace()
            .map(super::poscar::species_symbol)
            .collect();
        let cl = lines
            .next()
            .ok_or_else(|| io_err("Unexpected EOF: atom counts"))??;
        (names, cl)
    } else {
        // Old VASP format without species line — generate placeholder names
        let n_species = species_or_counts.split_whitespace().count();
        let names: Vec<String> = (0..n_species).map(|i| format!("X{}", i + 1)).collect();
        (names, species_or_counts.clone())
    };

    // Parse atom counts
    let atom_counts: Vec<usize> = counts_line
        .split_whitespace()
        .map(|s| super::count(s).ok_or_else(|| io_err("Invalid atom count")))
        .collect::<io::Result<_>>()?;
    let total_atoms: usize = atom_counts.iter().sum();

    // ---- Selective dynamics / Coordinate type ----
    let coord_or_selective = lines
        .next()
        .ok_or_else(|| io_err("Unexpected EOF: coord type"))??;

    let is_cartesian = if coord_or_selective.trim().to_lowercase().starts_with('s') {
        // Selective dynamics: skip this line, next is the actual coord type
        let actual_coord = lines
            .next()
            .ok_or_else(|| io_err("Unexpected EOF: coord type after selective"))??;
        let low = actual_coord.trim().to_lowercase();
        low.starts_with('c') || low.starts_with('k')
    } else {
        let low = coord_or_selective.trim().to_lowercase();
        low.starts_with('c') || low.starts_with('k')
    };

    // ---- Atom positions — parse them for overlay ----
    let mut atoms = Vec::with_capacity(super::reserve_for(total_atoms));
    let mut species_idx = 0;
    let mut count_in_species = 0;

    for _ in 0..total_atoms {
        let line = lines
            .next()
            .ok_or_else(|| io_err("Unexpected EOF: atom positions"))??;
        let vals = parse_floats(&line, 3)?;

        // Determine which species this atom belongs to
        while species_idx < atom_counts.len() && count_in_species >= atom_counts[species_idx] {
            species_idx += 1;
            count_in_species = 0;
        }
        let element = if species_idx < species_names.len() {
            species_names[species_idx].clone()
        } else {
            format!("X{}", species_idx + 1)
        };
        count_in_species += 1;

        let frac_coords = if is_cartesian {
            cart_to_frac_inline(&[vals[0] * scale[0], vals[1] * scale[1], vals[2] * scale[2]], &lattice)
        } else {
            [vals[0], vals[1], vals[2]]
        };

        atoms.push(ChgcarAtom {
            element,
            frac_coords,
        });
    }

    // ---- Blank line before grid ----
    let grid_line = skip_blanks_get_line(&mut lines)?;

    // ---- Grid dimensions ----
    let grid_vals = parse_ints(&grid_line, 3)?;
    let grid = [grid_vals[0], grid_vals[1], grid_vals[2]];
    let n_points = super::checked_size(&grid)?;

    // ---- Read charge density values ----
    let mut charge_total = read_density_values(&mut lines, n_points)?;
    let quantity = Quantity::of_file(path);

    // ---- Check for magnetization grids ----
    let mut more = Vec::new();
    while more.len() < 3 {
        let Some(g) = try_read_next_grid(&mut lines, grid, n_points) else { break };
        more.push(g);
    }
    // A density: ρ↑ − ρ↓; non-collinear m_x, m_y, m_z in the frame of SAXIS,
    // of which m_z is the one that ρ↑ − ρ↓ stands for. A potential: spin
    // down; non-collinear the matrix ↑↑, ↑↓, ↓↑, ↓↓ in that frame. Either
    // way it is the last grid that pairs with the first.
    let noncollinear = more.len() == 3;
    let mut charge_mag = match more.len() {
        1 => more.pop(),
        3 if quantity != Quantity::Elf => more.pop(),
        2 | 3 => {
            crate::utils::console::log_warn(&format!(
                "{path}: {} grids, which are not those of one or two spins (did the run stop while writing it?); only the first is shown",
                more.len() + 1
            ));
            None
        }
        _ => None,
    };
    if noncollinear && charge_mag.is_some() {
        crate::utils::console::log_info(&format!("{path}: non-collinear run; the spin channels are along the spin axis (z in the frame of SAXIS)"));
    }
    if let (Some(second), true) = (charge_mag.as_mut(), quantity != Quantity::Density) {
        for (t, m) in charge_total.iter_mut().zip(second.iter_mut()) {
            let (up, down) = (*t, *m);
            (*t, *m) = (0.5 * (up + down), up - down);
        }
    }
    let spin_polarized = charge_mag.is_some();

    Ok(ChgcarData {
        lattice,
        grid,
        quantity,
        charge_total,
        charge_mag,
        spin_polarized,
        atoms,
        species: species_names,
    })
}

/// Why `a` − `b` makes no sense, if it does not.
pub fn difference_refused(a: &ChgcarData, b: &ChgcarData) -> Option<String> {
    if a.quantity != b.quantity {
        Some(format!("the first file holds a {}, the second a {}", a.quantity.name(), b.quantity.name()))
    } else if a.grid != b.grid {
        Some(format!("their grids differ, {:?} and {:?}", a.grid, b.grid))
    } else {
        None
    }
}

/// Compute charge density difference between two CHGCAR files.
/// Both grids must have identical dimensions.
pub fn compute_difference(a: &ChgcarData, b: &ChgcarData) -> io::Result<ChgcarData> {
    if let Some(why) = difference_refused(a, b) {
        return Err(io_err(&why));
    }
    let charge_total: Vec<f64> = a
        .charge_total
        .iter()
        .zip(b.charge_total.iter())
        .map(|(x, y)| x - y)
        .collect();

    let charge_mag = match (&a.charge_mag, &b.charge_mag) {
        (Some(ma), Some(mb)) => Some(
            ma.iter()
                .zip(mb.iter())
                .map(|(x, y)| x - y)
                .collect::<Vec<f64>>(),
        ),
        _ => None,
    };

    Ok(ChgcarData {
        lattice: a.lattice,
        grid: a.grid,
        quantity: a.quantity,
        charge_total,
        charge_mag,
        spin_polarized: a.spin_polarized && b.spin_polarized,
        atoms: a.atoms.clone(),
        species: a.species.clone(),
    })
}

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

fn io_err(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

fn parse_floats(line: &str, expected: usize) -> io::Result<Vec<f64>> {
    let vals: Vec<f64> = line
        .split_whitespace()
        .take(expected)
        .map(|s| {
            s.parse::<f64>()
                .map_err(|_| io_err(&format!("Cannot parse float: {}", s)))
        })
        .collect::<io::Result<_>>()?;
    if vals.len() < expected {
        return Err(io_err(&format!(
            "Expected {} floats, got {}",
            expected,
            vals.len()
        )));
    }
    Ok(vals)
}

fn parse_ints(line: &str, expected: usize) -> io::Result<Vec<usize>> {
    let vals: Vec<usize> = line
        .split_whitespace()
        .take(expected)
        .map(|s| {
            s.parse::<usize>()
                .map_err(|_| io_err(&format!("Cannot parse int: {}", s)))
        })
        .collect::<io::Result<_>>()?;
    if vals.len() < expected {
        return Err(io_err("Not enough integers in grid line"));
    }
    Ok(vals)
}

/// Skip blank lines and return the first non-blank line.
fn skip_blanks_get_line<I>(lines: &mut I) -> io::Result<String>
where
    I: Iterator<Item = io::Result<String>>,
{
    loop {
        let line = lines
            .next()
            .ok_or_else(|| io_err("Unexpected EOF while skipping blanks"))??;
        if !line.trim().is_empty() {
            return Ok(line);
        }
    }
}

fn read_density_values<I>(lines: &mut I, n_points: usize) -> io::Result<Vec<f64>>
where
    I: Iterator<Item = io::Result<String>>,
{
    let mut data = Vec::with_capacity(super::reserve_for(n_points));
    while data.len() < n_points {
        let line = lines
            .next()
            .ok_or_else(|| io_err("Unexpected EOF reading charge density"))??;
        for token in line.split_whitespace() {
            if data.len() >= n_points {
                break;
            }
            let v: f64 = token
                .parse()
                .map_err(|_| io_err(&format!("Cannot parse density value: {}", token)))?;
            data.push(v);
        }
    }
    Ok(data)
}

/// After each grid VASP appends augmentation data, then an optional next
/// grid (one more for spin-polarized data, three for non-collinear). We scan
/// forward until we find a line of exactly three integers matching our grid
/// dimensions.
fn try_read_next_grid<I>(lines: &mut I, grid: [usize; 3], n_points: usize) -> Option<Vec<f64>>
where
    I: Iterator<Item = io::Result<String>>,
{
    for line_result in lines.by_ref() {
        let line = match line_result {
            Ok(l) => l,
            Err(_) => return None,
        };

        let tokens: Vec<&str> = line.split_whitespace().collect();
        if tokens.len() == 3 {
            let parsed: Option<Vec<usize>> =
                tokens.iter().map(|s| s.parse::<usize>().ok()).collect();
            if let Some(dims) = parsed {
                if dims[0] == grid[0] && dims[1] == grid[1] && dims[2] == grid[2] {
                    match read_density_values(lines, n_points) {
                        Ok(data) => return Some(data),
                        Err(_) => return None,
                    }
                }
            }
        }
    }
    None
}

/// Inline Cartesian → fractional conversion.
fn cart_to_frac_inline(cart: &[f64; 3], lattice: &[[f64; 3]; 3]) -> [f64; 3] {
    use nalgebra::{Matrix3, Vector3};
    let lat = Matrix3::new(
        lattice[0][0],
        lattice[0][1],
        lattice[0][2],
        lattice[1][0],
        lattice[1][1],
        lattice[1][2],
        lattice[2][0],
        lattice[2][1],
        lattice[2][2],
    );
    match lat.transpose().try_inverse() {
        Some(inv) => {
            let c = Vector3::new(cart[0], cart[1], cart[2]);
            let f = inv * c;
            [f.x, f.y, f.z]
        }
        None => [cart[0], cart[1], cart[2]],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A CHGCAR of `grids` on 2×2×2 points, grid g filled with the value g.
    fn read(name: &str, grids: &[f64]) -> ChgcarData {
        let mut s = String::from("Fe\n1.0\n2 0 0\n0 2 0\n0 0 2\nFe\n1\nDirect\n0 0 0\n\n");
        for g in grids {
            s += "2 2 2\n";
            s += &format!("{g} {g} {g} {g} {g}\n{g} {g} {g}\naugmentation occupancies 1 4\n0.1 0.2 0.3 0.4\n1.0\n");
        }
        let p = std::env::temp_dir().join(format!("cview_chgcar_{name}_{}", std::process::id()));
        std::fs::write(&p, s).unwrap();
        let c = parse(p.to_str().unwrap());
        std::fs::remove_file(&p).unwrap();
        c.unwrap()
    }

    #[test]
    fn magnetization_is_the_component_along_the_spin_axis() {
        assert!(read("nm", &[8.0]).charge_mag.is_none());
        assert_eq!(read("fm", &[8.0, 2.0]).charge_mag.unwrap(), vec![2.0; 8]);
        // Non-collinear: total, m_x, m_y, m_z.
        let c = read("ncl", &[8.0, 0.25, 0.5, 2.0]);
        assert_eq!(c.charge_mag.clone().unwrap(), vec![2.0; 8]);
        assert_eq!(c.charge_up().unwrap(), vec![5.0; 8]);
        // Cut short after m_y.
        assert!(!read("cut", &[8.0, 0.25, 0.5]).spin_polarized);
    }

    #[test]
    fn potentials_and_elf_keep_their_values_and_hold_spin_up_and_down() {
        // The cell is 8 Å³: a density is divided by it, these are not.
        assert_eq!(read("CHG", &[8.0]).normalized_total(), vec![1.0; 8]);
        let v = read("LOCPOT", &[-13.0]);
        assert_eq!((v.quantity, v.normalized_total()), (Quantity::Potential, vec![-13.0; 8]));
        for (name, grids) in [("LOCPOT_up_down", vec![-14.0, -12.0]), ("LOCPOT_ncl", vec![-14.0, 0.5, 0.25, -12.0]), ("ELFCAR", vec![-14.0, -12.0])] {
            let v = read(name, &grids);
            assert_eq!(v.normalized_total(), vec![-13.0; 8], "{name}: the average");
            assert_eq!(v.normalized_mag().unwrap(), vec![-2.0; 8], "{name}: up - down");
            assert_eq!((v.charge_up().unwrap(), v.charge_down().unwrap()), (vec![-14.0; 8], vec![-12.0; 8]), "{name}");
        }
        // One thing minus another is refused.
        let e = compute_difference(&read("LOCPOT", &[1.0]), &read("CHG", &[1.0])).unwrap_err();
        assert!(e.to_string().contains("local potential"), "{e}");
    }
}
