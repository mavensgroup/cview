// src/io/volumetric.rs
//
// Volumetric 3D scalar fields for Post-process → Charge Density (both the 2D
// slice and 3D isosurface pages):
//
//   - VASP `CHGCAR` / `CHG`, and `LOCPOT` / `ELFCAR` in their own units
//     (`io::chgcar`, `Quantity`)
//   - XCrySDen Structure Format `*.xsf` (`BEGIN_DATAGRID_3D`: QE `pp.x`
//     output_format = 5, Wannier90, XCrySDen)
//   - Gaussian Cube `*.cube` / `*.cub` (QE `pp.x` output_format = 6, CP2K,
//     GPAW, ORCA, Gaussian, FHI-aims)
//   - Quantum ESPRESSO `pp.x` intermediate `filplot` (all `ibrav` values):
//     its `plot_num` tells a potential (in Ry) or ELF from a density
//
// A Cube or XSF does not say what it holds: a density, unless its name says
// potential or ELF (`named_quantity`).
//
// Densities are converted into `ChgcarData` (lattice in Å, Fortran x-fastest
// grid order, values stored as `density_e_per_ang3 * cell_volume_ang3` so
// `ChgcarData::normalized_total()` gives physical e/Å³ and the cell mean
// equals the exact integrated electron count / spin moment).

use crate::io::chgcar::{self, ChgcarAtom, ChgcarData, Quantity};
use crate::io::qe_dos::element_of_label;
use crate::io::sprkkr_dos::fortran_float;
use std::io::{self, BufRead};

const BOHR_TO_ANG: f64 = 0.529_177_210_9;
const BOHR3_TO_ANG3: f64 = BOHR_TO_ANG * BOHR_TO_ANG * BOHR_TO_ANG;

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// IUPAC element symbols by atomic number `Z = 1..=118`.
const SYMBOLS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
    "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn",
    "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
    "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
];

fn element_from_z(z: usize) -> String {
    z.checked_sub(1)
        .and_then(|i| SYMBOLS.get(i))
        .map_or_else(|| "X".to_string(), |s| (*s).to_string())
}

/// Parse an atom species token that may be either an atomic number (`"26"`)
/// or a symbol/label (`"Fe"`, `"Fe1"`).
fn element_from_token(tok: &str) -> String {
    if let Ok(z) = tok.parse::<usize>() {
        element_from_z(z)
    } else {
        element_of_label(tok)
    }
}

/// Volume of a 3×3 row-vector lattice in Å³.
fn cell_volume(lat: &[[f64; 3]; 3]) -> f64 {
    let [a, b, c] = *lat;
    (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])).abs()
}

/// Convert Cartesian coordinates `cart` (Å, relative to grid origin) to
/// fractional coordinates in `[0, 1)` for row-vector lattice `lat`.
fn cart_to_frac(cart: [f64; 3], lat: &[[f64; 3]; 3]) -> [f64; 3] {
    let [a, b, c] = *lat;
    let cross = |u: [f64; 3], v: [f64; 3]| [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let bc = cross(b, c);
    let det = dot(a, bc);
    if det.abs() < 1e-12 {
        return [0.0; 3];
    }
    let ca = cross(c, a);
    let ab = cross(a, b);
    [dot(cart, bc) / det, dot(cart, ca) / det, dot(cart, ab) / det].map(|f| {
        let w = f.rem_euclid(1.0);
        if (1.0 - w) < 1e-9 { 0.0 } else { w }
    })
}

fn unique_species(atoms: &[ChgcarAtom]) -> Vec<String> {
    let mut out = Vec::new();
    for a in atoms {
        if !out.contains(&a.element) {
            out.push(a.element.clone());
        }
    }
    out
}

/// Quantum ESPRESSO `latgen.f90` Bravais lattice generator for `ibrav != 0`.
/// `celldm` = `[celldm(1)..=celldm(6)]` with `celldm(1)` = `a` in Bohr.
/// Returns row vectors `[a1, a2, a3]` in **Å**.
pub(crate) fn qe_ibrav_lattice(ibrav: i32, celldm: [f64; 6]) -> io::Result<[[f64; 3]; 3]> {
    let a = celldm[0] * BOHR_TO_ANG;
    if a <= 1e-9 {
        return Err(bad(format!("QE filplot: invalid celldm(1) = {} for ibrav = {ibrav}", celldm[0])));
    }
    let b = a * celldm[1];
    let c = a * celldm[2];
    let (c4, c5, c6) = (celldm[3], celldm[4], celldm[5]);
    let s3 = 3.0f64.sqrt();

    let lat = match ibrav {
        1 => [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]],
        2 => {
            let h = 0.5 * a;
            [[-h, 0.0, h], [0.0, h, h], [-h, h, 0.0]]
        }
        3 => {
            let h = 0.5 * a;
            [[h, h, h], [-h, h, h], [-h, -h, h]]
        }
        -3 => {
            let h = 0.5 * a;
            [[-h, h, h], [h, -h, h], [h, h, -h]]
        }
        4 => [[a, 0.0, 0.0], [-0.5 * a, 0.5 * s3 * a, 0.0], [0.0, 0.0, c]],
        5 => {
            let tx = ((1.0 - c4) / 2.0).max(0.0).sqrt();
            let ty = ((1.0 - c4) / 6.0).max(0.0).sqrt();
            let tz = ((1.0 + 2.0 * c4) / 3.0).max(0.0).sqrt();
            [[a * tx, -a * ty, a * tz], [0.0, 2.0 * a * ty, a * tz], [-a * tx, -a * ty, a * tz]]
        }
        -5 => {
            let ty = ((1.0 - c4) / 6.0).max(0.0).sqrt();
            let tz = ((1.0 + 2.0 * c4) / 3.0).max(0.0).sqrt();
            let ap = a / s3;
            let u = tz - 2.0 * 2.0f64.sqrt() * ty;
            let v = tz + 2.0f64.sqrt() * ty;
            [[ap * u, ap * v, ap * v], [ap * v, ap * u, ap * v], [ap * v, ap * v, ap * u]]
        }
        6 => [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, c]],
        7 => {
            let (ha, hc) = (0.5 * a, 0.5 * c);
            [[ha, -ha, hc], [ha, ha, hc], [-ha, -ha, hc]]
        }
        8 => [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]],
        9 => [[0.5 * a, 0.5 * b, 0.0], [-0.5 * a, 0.5 * b, 0.0], [0.0, 0.0, c]],
        -9 => [[0.5 * a, -0.5 * b, 0.0], [0.5 * a, 0.5 * b, 0.0], [0.0, 0.0, c]],
        91 => [[a, 0.0, 0.0], [0.0, 0.5 * b, -0.5 * c], [0.0, 0.5 * b, 0.5 * c]],
        10 => [[0.5 * a, 0.0, 0.5 * c], [0.5 * a, 0.5 * b, 0.0], [0.0, 0.5 * b, 0.5 * c]],
        11 => [[0.5 * a, 0.5 * b, 0.5 * c], [-0.5 * a, 0.5 * b, 0.5 * c], [-0.5 * a, -0.5 * b, 0.5 * c]],
        12 => {
            let sin_g = (1.0 - c4 * c4).max(0.0).sqrt();
            [[a, 0.0, 0.0], [b * c4, b * sin_g, 0.0], [0.0, 0.0, c]]
        }
        -12 => {
            let sin_b = (1.0 - c5 * c5).max(0.0).sqrt();
            [[a, 0.0, 0.0], [0.0, b, 0.0], [c * c5, 0.0, c * sin_b]]
        }
        13 => {
            let sin_g = (1.0 - c4 * c4).max(0.0).sqrt();
            [[0.5 * a, 0.0, -0.5 * c], [b * c4, b * sin_g, 0.0], [0.5 * a, 0.0, 0.5 * c]]
        }
        -13 => {
            let sin_b = (1.0 - c5 * c5).max(0.0).sqrt();
            [[0.5 * a, 0.5 * b, 0.0], [-0.5 * a, 0.5 * b, 0.0], [c * c5, 0.0, c * sin_b]]
        }
        14 => {
            // celldm(4) = cos(alpha), celldm(5) = cos(beta), celldm(6) = cos(gamma)
            let sin_g = (1.0 - c6 * c6).max(0.0).sqrt();
            let cx = c * c5;
            let cy = if sin_g > 1e-12 { c * (c4 - c5 * c6) / sin_g } else { 0.0 };
            let cz = (c * c - cx * cx - cy * cy).max(0.0).sqrt();
            [[a, 0.0, 0.0], [b * c6, b * sin_g, 0.0], [cx, cy, cz]]
        }
        _ => return Err(bad(format!("QE filplot: unsupported ibrav = {ibrav}"))),
    };
    Ok(lat)
}

// =========================================================================
//   SNIFFERS (content-based, no reliance on filename extension)
// =========================================================================

/// True if `path` is an XSF file containing a 3D volumetric datagrid.
pub fn is_xsf_volumetric(path: &str) -> bool {
    let Ok(f) = std::fs::File::open(path) else { return false };
    let mut seen_nonempty = 0usize;
    let mut has_xsf_kw = false;
    for line in io::BufReader::new(f).lines().take(20_000).map_while(Result::ok) {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        seen_nonempty += 1;
        if t.starts_with("BEGIN_DATAGRID_3D") || t.starts_with("BEGIN_BLOCK_DATAGRID_3D") {
            return true;
        }
        if matches!(t, "CRYSTAL" | "SLAB" | "POLYMER" | "MOLECULE" | "ATOMS" | "PRIMVEC" | "CONVVEC" | "PRIMCOORD" | "CONVCOORD")
            || t.starts_with("ANIMSTEPS")
            || t.starts_with("DIM-GROUP")
        {
            has_xsf_kw = true;
        } else if !has_xsf_kw && seen_nonempty >= 3 {
            return false;
        }
    }
    false
}

/// True if `path` is a Gaussian Cube volumetric file.
pub fn is_cube(path: &str) -> bool {
    let Ok(f) = std::fs::File::open(path) else { return false };
    let lines: Vec<String> = io::BufReader::new(f).lines().take(24).map_while(Result::ok).collect();
    if lines.len() < 7 {
        return false;
    }
    // Line 3 (idx 2): nat ox oy oz [nval]
    let l3: Vec<&str> = lines[2].split_whitespace().collect();
    if l3.len() < 4 || l3.len() > 5 {
        return false;
    }
    let Ok(nat_signed) = l3[0].parse::<i64>() else { return false };
    if nat_signed == 0 || nat_signed.abs() > 1_000_000 {
        return false;
    }
    if l3[1..4].iter().any(|t| fortran_float(t).is_none()) {
        return false;
    }
    // Lines 4..=6 (idx 3..=5): n_i vx vy vz
    for row in &lines[3..6] {
        let toks: Vec<&str> = row.split_whitespace().collect();
        if toks.len() != 4 {
            return false;
        }
        let Ok(n) = toks[0].parse::<i64>() else { return false };
        if n == 0 || n.abs() > 10_000 {
            return false;
        }
        if toks[1..4].iter().any(|t| fortran_float(t).is_none()) {
            return false;
        }
    }
    // First atom line (idx 6): Z charge x y z
    let a0: Vec<&str> = lines[6].split_whitespace().collect();
    if a0.len() != 5 {
        return false;
    }
    let Ok(z) = a0[0].parse::<usize>() else { return false };
    z <= 118 && a0[1..5].iter().all(|t| fortran_float(t).is_some())
}

/// True if `path` is a Quantum ESPRESSO `pp.x` `filplot` volumetric file
/// (distinguished from `projwfc.x` `filproj`, which has `natomwfc nkstot nbnd`
/// followed by `T/F T/F` after the atoms).
pub fn is_qe_filplot(path: &str) -> bool {
    let Ok(f) = std::fs::File::open(path) else { return false };
    let mut lines = io::BufReader::new(f).lines();
    // Line 1: title (may be blank)
    if lines.next().and_then(Result::ok).is_none() {
        return false;
    }
    // Line 2: nr1x nr2x nr3x nr1 nr2 nr3 nat ntyp (8 positive ints)
    let Some(l2) = lines.next().and_then(Result::ok) else { return false };
    let h2: Option<Vec<usize>> = l2.split_whitespace().map(|t| t.parse().ok()).collect();
    let Some(h2) = h2.filter(|v| v.len() == 8 && v.iter().all(|&x| x > 0)) else {
        return false;
    };
    let (nat, ntyp) = (h2[6], h2[7]);
    if nat > 100_000 || ntyp > 1000 {
        return false;
    }
    // Line 3: ibrav celldm(1..6)
    let Some(l3) = lines.next().and_then(Result::ok) else { return false };
    let t3: Vec<&str> = l3.split_whitespace().collect();
    if t3.len() < 7 {
        return false;
    }
    let Ok(ibrav) = t3[0].parse::<i32>() else { return false };
    if t3[1..7].iter().any(|t| fortran_float(t).is_none()) {
        return false;
    }
    if ibrav == 0 {
        for _ in 0..3 {
            let Some(v) = lines.next().and_then(Result::ok) else { return false };
            if v.split_whitespace().filter_map(fortran_float).count() != 3 {
                return false;
            }
        }
    }
    // gcutm dual ecut plot_num (3 floats + 1 int)
    let Some(lg) = lines.next().and_then(Result::ok) else { return false };
    let tg: Vec<&str> = lg.split_whitespace().collect();
    if tg.len() != 4 || tg[0..3].iter().any(|t| fortran_float(t).is_none()) || tg[3].parse::<i32>().is_err() {
        return false;
    }
    // Skip ntyp species + nat atoms
    for _ in 0..(ntyp + nat) {
        if lines.next().and_then(Result::ok).is_none() {
            return false;
        }
    }
    // First two lines after atoms: filplot has grid floats (typically 5 per line);
    // filproj has 3 integers (`natomwfc nkstot nbnd`) then 2 booleans (`F F`).
    let Some(d1) = lines.next().and_then(Result::ok) else { return false };
    let t1: Vec<&str> = d1.split_whitespace().collect();
    if let Some(d2) = lines.next().and_then(Result::ok) {
        let t2: Vec<&str> = d2.split_whitespace().collect();
        if t1.len() == 3 && t2.len() == 2 && t2.iter().all(|s| matches!(*s, "T" | "F" | ".true." | ".false.")) {
            return false; // projwfc.x filproj, not pp.x filplot
        }
    }
    !t1.is_empty() && t1.iter().all(|t| fortran_float(t).is_some())
}

/// True if `path` is a non-CHGCAR volumetric file (XSF with 3D datagrid,
/// Gaussian Cube, or QE `pp.x` `filplot`) that `open_path` should route to the
/// Charge Density window.
pub fn is_volumetric_file(path: &str) -> bool {
    is_xsf_volumetric(path) || is_cube(path) || is_qe_filplot(path)
}

/// Result of loading a volumetric file, including any auto-paired companion
/// spin/total file (e.g. QE `pp.x` `plot_num = 0` + `plot_num = 6`,
/// `*_rho` + `*_spin`, or `*_up` + `*_dn`).
pub struct LoadedVolumetric {
    pub data: ChgcarData,
    /// Companion file that supplied the paired channel, if any.
    pub paired_path: Option<std::path::PathBuf>,
    /// True when the opened file itself is the spin polarization (`ρ↑ − ρ↓`)
    /// and a total-charge companion was paired beside it, so the UI can start
    /// on the Magnetization channel while unlocking all four channels.
    pub prefer_magnetization: bool,
}

/// True if two volumetric grids share the same FFT grid dimensions, unit cell
/// (within 10⁻³ Å), and atom count/composition — required before pairing a
/// spin channel with a total charge density (CView never interpolates grids).
pub fn compatible_grid(a: &ChgcarData, b: &ChgcarData) -> bool {
    if a.grid != b.grid || a.atoms.len() != b.atoms.len() {
        return false;
    }
    for i in 0..3 {
        for j in 0..3 {
            if (a.lattice[i][j] - b.lattice[i][j]).abs() > 1e-3 {
                return false;
            }
        }
    }
    let mut ea: Vec<&str> = a.atoms.iter().map(|x| x.element.as_str()).collect();
    let mut eb: Vec<&str> = b.atoms.iter().map(|x| x.element.as_str()).collect();
    ea.sort_unstable();
    eb.sort_unstable();
    ea == eb
}

/// Parse a single volumetric file without auto-pairing companion spin files.
pub fn parse_single(path: &str) -> io::Result<ChgcarData> {
    if is_xsf_volumetric(path) {
        parse_xsf(path).map(|d| as_named(d, path))
    } else if is_qe_filplot(path) {
        parse_qe_filplot(path)
    } else if is_cube(path) {
        parse_cube(path).map(|d| as_named(d, path))
    } else {
        chgcar::parse(path)
    }
}

/// Parse any volumetric file CView supports: XSF (3D datagrid), Gaussian Cube,
/// QE `pp.x` `filplot`, or VASP `CHGCAR`, automatically pairing a matching
/// companion spin/total file in the same directory when present.
pub fn parse(path: &str) -> io::Result<ChgcarData> {
    parse_with_meta(path).map(|r| r.data)
}

/// Like [`parse`], returning metadata about any auto-paired companion file.
pub fn parse_with_meta(path: &str) -> io::Result<LoadedVolumetric> {
    if is_qe_filplot(path) {
        let text = std::fs::read_to_string(path)?;
        let (data, plot_num) = parse_qe_filplot_with_plotnum(&text)?;
        return Ok(pair_qe_filplot(std::path::Path::new(path), data, plot_num));
    }
    if is_xsf_volumetric(path) {
        let data = as_named(parse_xsf(path)?, path);
        if data.quantity != Quantity::Density {
            return Ok(LoadedVolumetric { data, paired_path: None, prefer_magnetization: false });
        }
        return Ok(pair_named_sibling(std::path::Path::new(path), data, parse_xsf));
    }
    if is_cube(path) {
        let data = as_named(parse_cube(path)?, path);
        if data.quantity != Quantity::Density {
            return Ok(LoadedVolumetric { data, paired_path: None, prefer_magnetization: false });
        }
        return Ok(pair_named_sibling(std::path::Path::new(path), data, parse_cube));
    }
    let data = chgcar::parse(path)?;
    Ok(LoadedVolumetric { data, paired_path: None, prefer_magnetization: false })
}

/// Fast header-only read of `plot_num` from a QE `pp.x` `filplot` file.
pub(crate) fn qe_filplot_plot_num(path: &std::path::Path) -> Option<i32> {
    let f = std::fs::File::open(path).ok()?;
    let mut lines = io::BufReader::new(f).lines();
    let _title = lines.next()?.ok()?;
    let l2 = lines.next()?.ok()?;
    let h2: Vec<usize> = l2.split_whitespace().map(|s| s.parse().ok()).collect::<Option<_>>()?;
    if h2.len() != 8 || h2[0] == 0 || h2[3] == 0 || h2[3] > h2[0] {
        return None;
    }
    let l3 = lines.next()?.ok()?;
    let t3: Vec<&str> = l3.split_whitespace().collect();
    let ibrav: i32 = t3.first()?.parse().ok()?;
    if t3.len() < 7 {
        return None;
    }
    if ibrav == 0 {
        for _ in 0..3 {
            lines.next()?.ok()?;
        }
    }
    let lg = lines.next()?.ok()?;
    let tg: Vec<&str> = lg.split_whitespace().collect();
    if tg.len() != 4 || tg[0..3].iter().any(|t| fortran_float(t).is_none()) {
        return None;
    }
    tg[3].parse::<i32>().ok()
}

/// What `pp.x` wrote under `plot_num`, and what its values are multiplied by
/// to be eV (potentials are in Ry) or a pure number; None for a density.
fn qe_quantity(plot_num: Option<i32>) -> Option<(Quantity, f64)> {
    match plot_num? {
        // V_bare + V_H + V_xc, the bare ionic one, V_bare + V_H, the sawtooth.
        1 | 2 | 11 | 12 => Some((Quantity::Potential, crate::model::dos::RY_EV)),
        8 => Some((Quantity::Elf, 1.0)),
        _ => None,
    }
}

/// What a Cube or XSF holds by its name, and the factor to eV of a
/// potential, when the program that wrote it is known from its first lines.
fn named_quantity(path: &str, head: &str) -> Option<(Quantity, f64)> {
    let name = std::path::Path::new(path).file_name()?.to_string_lossy().to_lowercase();
    if name.contains("elf") {
        return Some((Quantity::Elf, 1.0));
    }
    let potential = ["vtot", "vhart", "v_hart", "potential", "locpot", ".pot", "_pot"].iter().any(|w| name.contains(w));
    let head = head.to_lowercase();
    let factor = if head.contains("pwscf") {
        crate::model::dos::RY_EV
    } else if head.contains("quickstep") || head.contains("cp2k") {
        2.0 * crate::model::dos::RY_EV
    } else {
        return None;
    };
    potential.then_some((Quantity::Potential, factor))
}

/// `data`, read as a density, turned into what its file's name says.
fn as_named(mut data: ChgcarData, path: &str) -> ChgcarData {
    use std::io::Read;
    let mut head = Vec::new();
    if let Ok(f) = std::fs::File::open(path) {
        f.take(300).read_to_end(&mut head).ok();
    }
    let Some((quantity, factor)) = named_quantity(path, &String::from_utf8_lossy(&head)) else { return data };
    // Undo electrons per bohr³ × volume.
    let factor = factor * BOHR3_TO_ANG3 / data.cell_volume();
    data.charge_total.iter_mut().for_each(|v| *v *= factor);
    data.quantity = quantity;
    crate::utils::console::log_info(&format!(
        "{path}: read as {} by its name{}",
        quantity.name(),
        if quantity == Quantity::Potential { ", converted to eV" } else { "" }
    ));
    data
}

fn common_prefix_len(a: &str, b: &str) -> usize {
    a.chars().zip(b.chars()).take_while(|(x, y)| x.eq_ignore_ascii_case(y)).count()
}

/// Auto-pair a QE `pp.x` `filplot` with its matching `plot_num = 0` (total)
/// or `plot_num = 6` (spin polarization) sibling in the same directory.
fn pair_qe_filplot(path: &std::path::Path, data: ChgcarData, plot_num: Option<i32>) -> LoadedVolumetric {
    let want = match plot_num {
        Some(0) => 6,
        Some(6) => 0,
        _ => return LoadedVolumetric { data, paired_path: None, prefer_magnetization: false },
    };
    let Some(dir) = path.parent() else {
        return LoadedVolumetric { data, paired_path: None, prefer_magnetization: false };
    };
    let self_name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
    let mut cands: Vec<(usize, std::path::PathBuf)> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter_map(|e| {
            let p = e.path();
            if p == path || !p.is_file() {
                return None;
            }
            if qe_filplot_plot_num(&p) != Some(want) {
                return None;
            }
            let name = p.file_name()?.to_string_lossy().to_string();
            Some((common_prefix_len(&self_name, &name), p))
        })
        .collect();
    cands.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    for (_, sib_path) in cands {
        let Ok(sib) = parse_qe_filplot(&sib_path.to_string_lossy()) else { continue };
        if !compatible_grid(&data, &sib) {
            continue;
        }
        return if plot_num == Some(0) {
            let mut total = data;
            total.charge_mag = Some(sib.charge_total);
            total.spin_polarized = true;
            LoadedVolumetric { data: total, paired_path: Some(sib_path), prefer_magnetization: false }
        } else {
            let mut total = sib;
            total.charge_mag = Some(data.charge_total);
            total.spin_polarized = true;
            LoadedVolumetric { data: total, paired_path: Some(sib_path), prefer_magnetization: true }
        };
    }
    LoadedVolumetric { data, paired_path: None, prefer_magnetization: false }
}

const TOTAL_TAGS: &[&str] = &["rho", "charge", "chg", "tot", "total", "dens", "density", "chgden"];
const SPIN_TAGS: &[&str] = &["spin", "mag", "spol", "spinpol", "sden", "spin_density", "magnetization", "m"];
const UP_TAGS: &[&str] = &["up", "alpha", "spin1", "spin_up", "s1"];
const DN_TAGS: &[&str] = &["dn", "down", "beta", "spin2", "spin_down", "spin_dn", "s2"];

/// Split `stem` into `(prefix, sep, tag)` if it ends with `<sep><tag>` (with
/// `sep` in `_`, `-`, `.`) or equals `<tag>` (prefix `""`, sep `""`).
fn split_tag<'a>(stem: &'a str, tags: &[&str]) -> Option<(&'a str, &'a str, &'a str)> {
    let low = stem.to_ascii_lowercase();
    for &tag in tags {
        if low == tag {
            return Some(("", "", stem));
        }
        for sep in ["_", "-", "."] {
            let suffix = format!("{sep}{tag}");
            if low.ends_with(&suffix) && stem.len() > suffix.len() {
                let cut = stem.len() - suffix.len();
                return Some((&stem[..cut], sep, &stem[cut + sep.len()..]));
            }
        }
    }
    None
}

/// True if `d` looks like a non-negative total charge density (rather than a
/// signed difference/spin field).
fn looks_like_total(d: &ChgcarData) -> bool {
    let mut min_v = f64::INFINITY;
    let mut max_v = f64::NEG_INFINITY;
    for &v in &d.charge_total {
        if v < min_v {
            min_v = v;
        }
        if v > max_v {
            max_v = v;
        }
    }
    max_v > 0.0 && min_v >= -0.2 * max_v
}

/// Find a sibling file in `dir` matching one of `candidate_stems` (case-insensitive)
/// with the same extension as `ext`.
fn find_sibling_by_stem(dir: &std::path::Path, ext: &str, self_path: &std::path::Path, candidate_stems: &[String]) -> Option<std::path::PathBuf> {
    let entries: Vec<(String, std::path::PathBuf)> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter_map(|e| {
            let p = e.path();
            if p == self_path || !p.is_file() {
                return None;
            }
            let e_ext = p.extension()?.to_string_lossy();
            if !e_ext.eq_ignore_ascii_case(ext) {
                return None;
            }
            let e_stem = p.file_stem()?.to_string_lossy().to_ascii_lowercase();
            Some((e_stem, p))
        })
        .collect();
    for cand in candidate_stems {
        let want = cand.to_ascii_lowercase();
        if let Some((_, p)) = entries.iter().find(|(s, _)| *s == want) {
            return Some(p.clone());
        }
    }
    None
}

fn build_candidates(prefix: &str, preferred_sep: &str, tags: &[&str], include_bare_prefix: bool) -> Vec<String> {
    let mut out = Vec::new();
    let seps: Vec<&str> = if preferred_sep.is_empty() {
        vec!["_", "-", "."]
    } else {
        let mut v = vec![preferred_sep];
        for s in ["_", "-", "."] {
            if s != preferred_sep {
                v.push(s);
            }
        }
        v
    };
    if prefix.is_empty() {
        for &t in tags {
            out.push(t.to_string());
        }
    } else {
        for sep in &seps {
            for &t in tags {
                out.push(format!("{prefix}{sep}{t}"));
            }
        }
        if include_bare_prefix {
            out.push(prefix.to_string());
        }
    }
    out
}

/// Auto-pair a Gaussian Cube or XSF file with its sibling spin/total or
/// spin-up/spin-down file in the same directory when grid, lattice, and atoms match.
fn pair_named_sibling(
    path: &std::path::Path,
    data: ChgcarData,
    parser: fn(&str) -> io::Result<ChgcarData>,
) -> LoadedVolumetric {
    let (Some(dir), Some(stem), Some(ext)) = (
        path.parent(),
        path.file_stem().and_then(|s| s.to_str()),
        path.extension().and_then(|s| s.to_str()),
    ) else {
        return LoadedVolumetric { data, paired_path: None, prefer_magnetization: false };
    };

    // 1. Opened a spin-up file (`*_up`, `*_alpha`, `*_spin1`, ...)?
    if let Some((prefix, sep, _)) = split_tag(stem, UP_TAGS) {
        let cands = build_candidates(prefix, sep, DN_TAGS, false);
        if let Some(sib_path) = find_sibling_by_stem(dir, ext, path, &cands) {
            if let Ok(dn) = parser(&sib_path.to_string_lossy()) {
                if compatible_grid(&data, &dn) {
                    let mut combined = data;
                    let mag: Vec<f64> = combined.charge_total.iter().zip(&dn.charge_total).map(|(u, d)| u - d).collect();
                    for (u, d) in combined.charge_total.iter_mut().zip(&dn.charge_total) {
                        *u += *d;
                    }
                    combined.charge_mag = Some(mag);
                    combined.spin_polarized = true;
                    return LoadedVolumetric { data: combined, paired_path: Some(sib_path), prefer_magnetization: false };
                }
            }
        }
    }

    // 2. Opened a spin-down file (`*_dn`, `*_down`, `*_beta`, `*_spin2`, ...)?
    if let Some((prefix, sep, _)) = split_tag(stem, DN_TAGS) {
        let cands = build_candidates(prefix, sep, UP_TAGS, false);
        if let Some(sib_path) = find_sibling_by_stem(dir, ext, path, &cands) {
            if let Ok(up) = parser(&sib_path.to_string_lossy()) {
                if compatible_grid(&data, &up) {
                    let mut combined = up;
                    let mag: Vec<f64> = combined.charge_total.iter().zip(&data.charge_total).map(|(u, d)| u - d).collect();
                    for (u, d) in combined.charge_total.iter_mut().zip(&data.charge_total) {
                        *u += *d;
                    }
                    combined.charge_mag = Some(mag);
                    combined.spin_polarized = true;
                    return LoadedVolumetric { data: combined, paired_path: Some(sib_path), prefer_magnetization: false };
                }
            }
        }
    }

    // 3. Opened a total-charge file (`*_rho`, `*_charge`, `*_tot`, ...)?
    if let Some((prefix, sep, _)) = split_tag(stem, TOTAL_TAGS) {
        let cands = build_candidates(prefix, sep, SPIN_TAGS, false);
        if let Some(sib_path) = find_sibling_by_stem(dir, ext, path, &cands) {
            if let Ok(spin) = parser(&sib_path.to_string_lossy()) {
                if compatible_grid(&data, &spin) && looks_like_total(&data) {
                    let mut total = data;
                    total.charge_mag = Some(spin.charge_total);
                    total.spin_polarized = true;
                    return LoadedVolumetric { data: total, paired_path: Some(sib_path), prefer_magnetization: false };
                }
            }
        }
        return LoadedVolumetric { data, paired_path: None, prefer_magnetization: false };
    }

    // 4. Opened a spin-polarization file (`*_spin`, `*_mag`, `*_spol`, ...)?
    if let Some((prefix, sep, _)) = split_tag(stem, SPIN_TAGS) {
        let cands = build_candidates(prefix, sep, TOTAL_TAGS, true);
        if let Some(sib_path) = find_sibling_by_stem(dir, ext, path, &cands) {
            if let Ok(mut total) = parser(&sib_path.to_string_lossy()) {
                if compatible_grid(&total, &data) && looks_like_total(&total) {
                    total.charge_mag = Some(data.charge_total);
                    total.spin_polarized = true;
                    return LoadedVolumetric { data: total, paired_path: Some(sib_path), prefer_magnetization: true };
                }
            }
        }
        return LoadedVolumetric { data, paired_path: None, prefer_magnetization: false };
    }

    // 5. Bare stem (e.g. `feco.cube` with sibling `feco_spin.cube`):
    let cands = build_candidates(stem, "_", SPIN_TAGS, false);
    if let Some(sib_path) = find_sibling_by_stem(dir, ext, path, &cands) {
        if let Ok(spin) = parser(&sib_path.to_string_lossy()) {
            if compatible_grid(&data, &spin) && looks_like_total(&data) {
                let mut total = data;
                total.charge_mag = Some(spin.charge_total);
                total.spin_polarized = true;
                return LoadedVolumetric { data: total, paired_path: Some(sib_path), prefer_magnetization: false };
            }
        }
    }

    LoadedVolumetric { data, paired_path: None, prefer_magnetization: false }
}

// =========================================================================
//   XSF 3D DATAGRID PARSER
// =========================================================================

fn parse_vec3_line(line: &str, what: &str) -> io::Result<[f64; 3]> {
    let v: Option<Vec<f64>> = line.split_whitespace().map(fortran_float).collect();
    let v = v.filter(|x| x.len() >= 3).ok_or_else(|| bad(format!("{what}: expected 3 numbers in '{line}'")))?;
    Ok([v[0], v[1], v[2]])
}

/// True when an XSF `(nx, ny, nz)` Fortran-ordered grid duplicates its periodic
/// opposite faces (`ix = nx - 1` matches `ix = 0`, etc.), as QE `pp.x` and
/// XCrySDen general grids do.
fn xsf_is_periodic_closed(vals: &[f64], nx: usize, ny: usize, nz: usize) -> bool {
    if nx < 2 || ny < 2 || nz < 2 {
        return false;
    }
    let at = |x: usize, y: usize, z: usize| vals[x + nx * (y + ny * z)];
    let max_abs = vals.iter().fold(0.0f64, |m, &v| m.max(v.abs()));
    let tol = 1e-3 * max_abs + 1e-5;
    let step_x = (nx / 8).max(1);
    let step_y = (ny / 8).max(1);
    let step_z = (nz / 8).max(1);
    for z in (0..nz).step_by(step_z) {
        for y in (0..ny).step_by(step_y) {
            if (at(nx - 1, y, z) - at(0, y, z)).abs() > tol {
                return false;
            }
        }
    }
    for z in (0..nz).step_by(step_z) {
        for x in (0..nx).step_by(step_x) {
            if (at(x, ny - 1, z) - at(x, 0, z)).abs() > tol {
                return false;
            }
        }
    }
    for y in (0..ny).step_by(step_y) {
        for x in (0..nx).step_by(step_x) {
            if (at(x, y, nz - 1) - at(x, y, 0)).abs() > tol {
                return false;
            }
        }
    }
    true
}

pub fn parse_xsf(path: &str) -> io::Result<ChgcarData> {
    let text = std::fs::read_to_string(path)?;
    parse_xsf_str(&text)
}

pub fn parse_xsf_str(text: &str) -> io::Result<ChgcarData> {
    let lines: Vec<&str> = text.lines().collect();
    let mut i = 0;
    let mut primvec: Option<[[f64; 3]; 3]> = None;
    let mut convvec: Option<[[f64; 3]; 3]> = None;
    let mut raw_atoms: Vec<(String, [f64; 3])> = Vec::new();
    let mut grid_dims: Option<[usize; 3]> = None;
    let mut grid_origin = [0.0f64; 3];
    let mut grid_vecs: Option<[[f64; 3]; 3]> = None;
    let mut values: Vec<f64> = Vec::new();

    let next_nonempty = |idx: &mut usize| -> Option<&str> {
        while *idx < lines.len() {
            let t = lines[*idx].trim();
            *idx += 1;
            if !t.is_empty() && !t.starts_with('#') {
                return Some(t);
            }
        }
        None
    };

    while i < lines.len() {
        let t = lines[i].trim();
        i += 1;
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let kw = t.split_whitespace().next().unwrap_or("");
        if kw == "PRIMVEC" && primvec.is_none() {
            let mut m = [[0.0; 3]; 3];
            for r in &mut m {
                let l = next_nonempty(&mut i).ok_or_else(|| bad("XSF: unexpected EOF in PRIMVEC"))?;
                *r = parse_vec3_line(l, "XSF PRIMVEC")?;
            }
            primvec = Some(m);
        } else if kw == "CONVVEC" && convvec.is_none() {
            let mut m = [[0.0; 3]; 3];
            for r in &mut m {
                let l = next_nonempty(&mut i).ok_or_else(|| bad("XSF: unexpected EOF in CONVVEC"))?;
                *r = parse_vec3_line(l, "XSF CONVVEC")?;
            }
            convvec = Some(m);
        } else if (kw == "PRIMCOORD" || kw == "CONVCOORD") && raw_atoms.is_empty() {
            let hdr = next_nonempty(&mut i).ok_or_else(|| bad("XSF: unexpected EOF in PRIMCOORD"))?;
            let nat: usize = hdr
                .split_whitespace()
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| bad(format!("XSF: bad atom count '{hdr}'")))?;
            for _ in 0..nat {
                let l = next_nonempty(&mut i).ok_or_else(|| bad("XSF: unexpected EOF in coordinates"))?;
                let toks: Vec<&str> = l.split_whitespace().collect();
                if toks.len() < 4 {
                    return Err(bad(format!("XSF: bad atom line '{l}'")));
                }
                let el = element_from_token(toks[0]);
                let pos = [
                    fortran_float(toks[1]).ok_or_else(|| bad(format!("XSF: bad x in '{l}'")))?,
                    fortran_float(toks[2]).ok_or_else(|| bad(format!("XSF: bad y in '{l}'")))?,
                    fortran_float(toks[3]).ok_or_else(|| bad(format!("XSF: bad z in '{l}'")))?,
                ];
                raw_atoms.push((el, pos));
            }
        } else if kw == "ATOMS" && raw_atoms.is_empty() {
            while i < lines.len() {
                let l = lines[i].trim();
                if l.is_empty() || l.starts_with('#') {
                    i += 1;
                    continue;
                }
                let toks: Vec<&str> = l.split_whitespace().collect();
                if toks.len() < 4 || toks[1..4].iter().any(|s| fortran_float(s).is_none()) {
                    break;
                }
                let el = element_from_token(toks[0]);
                let pos = [
                    fortran_float(toks[1]).unwrap(),
                    fortran_float(toks[2]).unwrap(),
                    fortran_float(toks[3]).unwrap(),
                ];
                raw_atoms.push((el, pos));
                i += 1;
            }
        } else if kw.starts_with("BEGIN_DATAGRID_3D") && grid_dims.is_none() {
            let dl = next_nonempty(&mut i).ok_or_else(|| bad("XSF: unexpected EOF after BEGIN_DATAGRID_3D"))?;
            let dims: Vec<usize> = dl
                .split_whitespace()
                .map(|s| s.parse().map_err(|_| bad(format!("XSF: bad grid dims '{dl}'"))))
                .collect::<io::Result<_>>()?;
            if dims.len() < 3 || dims[0] == 0 || dims[1] == 0 || dims[2] == 0 {
                return Err(bad(format!("XSF: invalid grid dimensions '{dl}'")));
            }
            let (nx, ny, nz) = (dims[0], dims[1], dims[2]);
            let ol = next_nonempty(&mut i).ok_or_else(|| bad("XSF: missing datagrid origin"))?;
            grid_origin = parse_vec3_line(ol, "XSF datagrid origin")?;
            let mut gv = [[0.0; 3]; 3];
            for r in &mut gv {
                let l = next_nonempty(&mut i).ok_or_else(|| bad("XSF: missing datagrid spanning vector"))?;
                *r = parse_vec3_line(l, "XSF spanning vector")?;
            }
            grid_dims = Some([nx, ny, nz]);
            grid_vecs = Some(gv);
            let npts = super::checked_size(&[nx, ny, nz])?;
            values.reserve(super::reserve_for(npts));
            while i < lines.len() && values.len() < npts {
                let l = lines[i].trim();
                i += 1;
                if l.is_empty() || l.starts_with('#') {
                    continue;
                }
                if l.starts_with("END_DATAGRID_3D") {
                    break;
                }
                for tok in l.split_whitespace() {
                    let v = fortran_float(tok).ok_or_else(|| bad(format!("XSF: bad grid value '{tok}'")))?;
                    values.push(v);
                }
            }
            if values.len() != npts {
                return Err(bad(format!("XSF: expected {npts} grid values, found {}", values.len())));
            }
            break;
        }
    }

    let [nx, ny, nz] = grid_dims.ok_or_else(|| bad("XSF: no BEGIN_DATAGRID_3D block found"))?;
    let lattice = grid_vecs.or(primvec).or(convvec).ok_or_else(|| bad("XSF: no lattice vectors found"))?;
    let vol_ang3 = cell_volume(&lattice);
    if vol_ang3 < 1e-12 {
        return Err(bad("XSF: singular lattice vectors"));
    }

    // Strip the redundant closing periodic plane (nx-1, ny-1, nz-1) when present.
    let (grid, raw_grid) = if xsf_is_periodic_closed(&values, nx, ny, nz) {
        let (px, py, pz) = (nx - 1, ny - 1, nz - 1);
        let mut out = Vec::with_capacity(px * py * pz);
        for iz in 0..pz {
            for iy in 0..py {
                let base = (iz * ny + iy) * nx;
                out.extend_from_slice(&values[base..base + px]);
            }
        }
        ([px, py, pz], out)
    } else {
        ([nx, ny, nz], values)
    };

    // Convert e/bohr³ → VASP-convention `e/Å³ * V_ang3 = val_bohr3 * V_bohr3`.
    let vol_bohr3 = vol_ang3 / BOHR3_TO_ANG3;
    let charge_total: Vec<f64> = raw_grid.into_iter().map(|v| v * vol_bohr3).collect();

    let atoms: Vec<ChgcarAtom> = raw_atoms
        .into_iter()
        .map(|(element, pos)| {
            let rel = [pos[0] - grid_origin[0], pos[1] - grid_origin[1], pos[2] - grid_origin[2]];
            ChgcarAtom { element, frac_coords: cart_to_frac(rel, &lattice) }
        })
        .collect();
    let species = unique_species(&atoms);

    Ok(ChgcarData {
        lattice,
        grid,
        quantity: Quantity::Density,
        charge_total,
        charge_mag: None,
        spin_polarized: false,
        atoms,
        species,
    })
}

// =========================================================================
//   GAUSSIAN CUBE PARSER
// =========================================================================

pub fn parse_cube(path: &str) -> io::Result<ChgcarData> {
    let text = std::fs::read_to_string(path)?;
    parse_cube_str(&text)
}

pub fn parse_cube_str(text: &str) -> io::Result<ChgcarData> {
    let mut lines = text.lines();
    let _c1 = lines.next().ok_or_else(|| bad("Cube: unexpected EOF on comment line 1"))?;
    let _c2 = lines.next().ok_or_else(|| bad("Cube: unexpected EOF on comment line 2"))?;

    let l3 = lines.next().ok_or_else(|| bad("Cube: missing atom/origin line"))?;
    let t3: Vec<&str> = l3.split_whitespace().collect();
    if t3.len() < 4 {
        return Err(bad(format!("Cube: bad line 3 '{l3}'")));
    }
    let nat_signed: i64 = t3[0].parse().map_err(|_| bad(format!("Cube: bad nat '{}'", t3[0])))?;
    let nat = nat_signed.unsigned_abs() as usize;
    let origin_raw = [
        fortran_float(t3[1]).ok_or_else(|| bad("Cube: bad origin x"))?,
        fortran_float(t3[2]).ok_or_else(|| bad("Cube: bad origin y"))?,
        fortran_float(t3[3]).ok_or_else(|| bad("Cube: bad origin z"))?,
    ];

    let mut grid = [0usize; 3];
    let mut lattice = [[0.0f64; 3]; 3];
    let mut in_angstrom = false;
    for axis in 0..3 {
        let l = lines.next().ok_or_else(|| bad("Cube: missing grid axis line"))?;
        let toks: Vec<&str> = l.split_whitespace().collect();
        if toks.len() < 4 {
            return Err(bad(format!("Cube: bad axis line '{l}'")));
        }
        let n_signed: i64 = toks[0].parse().map_err(|_| bad(format!("Cube: bad axis count '{}'", toks[0])))?;
        if n_signed == 0 {
            return Err(bad("Cube: zero grid points along an axis"));
        }
        let scale = if n_signed < 0 {
            in_angstrom = true;
            1.0
        } else {
            BOHR_TO_ANG
        };
        let n = n_signed.unsigned_abs() as usize;
        grid[axis] = n;
        for j in 0..3 {
            let v = fortran_float(toks[1 + j]).ok_or_else(|| bad(format!("Cube: bad vector component in '{l}'")))?;
            lattice[axis][j] = v * n as f64 * scale;
        }
    }

    let coord_scale = if in_angstrom { 1.0 } else { BOHR_TO_ANG };
    let origin = origin_raw.map(|x| x * coord_scale);

    let mut atoms = Vec::with_capacity(super::reserve_for(nat));
    for idx in 0..nat {
        let l = lines.next().ok_or_else(|| bad(format!("Cube: EOF at atom {} of {nat}", idx + 1)))?;
        let toks: Vec<&str> = l.split_whitespace().collect();
        if toks.len() < 5 {
            return Err(bad(format!("Cube: bad atom line '{l}'")));
        }
        let z: usize = toks[0].parse().map_err(|_| bad(format!("Cube: bad atomic number '{}'", toks[0])))?;
        let pos = [
            fortran_float(toks[2]).ok_or_else(|| bad("Cube: bad atom x"))? * coord_scale - origin[0],
            fortran_float(toks[3]).ok_or_else(|| bad("Cube: bad atom y"))? * coord_scale - origin[1],
            fortran_float(toks[4]).ok_or_else(|| bad("Cube: bad atom z"))? * coord_scale - origin[2],
        ];
        atoms.push(ChgcarAtom { element: element_from_z(z), frac_coords: cart_to_frac(pos, &lattice) });
    }

    // Negative nat in Gaussian Cube indicates an extra DSET_IDS line (nval id1 ...).
    let mut nval = 1usize;
    if nat_signed < 0 {
        let dset = lines.next().ok_or_else(|| bad("Cube: missing DSET_IDS line for negative nat"))?;
        let toks: Vec<&str> = dset.split_whitespace().collect();
        nval = toks.first().and_then(|s| s.parse().ok()).unwrap_or(1).max(1);
    }

    let [nx, ny, nz] = grid;
    let npts = super::checked_size(&[nx, ny, nz])?;
    let total_floats = super::checked_size(&[nx, ny, nz, nval])?;
    let mut raw = Vec::with_capacity(super::reserve_for(total_floats));
    for l in lines {
        for tok in l.split_whitespace() {
            let v = fortran_float(tok).ok_or_else(|| bad(format!("Cube: bad grid value '{tok}'")))?;
            raw.push(v);
        }
    }
    if raw.len() < total_floats {
        return Err(bad(format!("Cube: expected {total_floats} values, found {}", raw.len())));
    }

    let vol_ang3 = cell_volume(&lattice);
    if vol_ang3 < 1e-12 {
        return Err(bad("Cube: singular grid vectors"));
    }
    // Cube values are in e/bohr³ (when Bohr units) or e/Å³ (when Å units).
    let factor = if in_angstrom { vol_ang3 } else { vol_ang3 / BOHR3_TO_ANG3 };

    // Transpose C order (z fastest, then y, then x) → Fortran order (x fastest).
    let mut charge_total = vec![0.0f64; npts];
    for ix in 0..nx {
        for iy in 0..ny {
            for iz in 0..nz {
                let c_idx = ((ix * ny + iy) * nz + iz) * nval;
                let f_idx = ix + nx * (iy + ny * iz);
                charge_total[f_idx] = raw[c_idx] * factor;
            }
        }
    }
    let species = unique_species(&atoms);

    Ok(ChgcarData {
        lattice,
        grid,
        quantity: Quantity::Density,
        charge_total,
        charge_mag: None,
        spin_polarized: false,
        atoms,
        species,
    })
}

// =========================================================================
//   QUANTUM ESPRESSO `pp.x` `filplot` PARSER
// =========================================================================

pub fn parse_qe_filplot(path: &str) -> io::Result<ChgcarData> {
    let text = std::fs::read_to_string(path)?;
    parse_qe_filplot_str(&text)
}

pub fn parse_qe_filplot_str(text: &str) -> io::Result<ChgcarData> {
    parse_qe_filplot_with_plotnum(text).map(|(d, _)| d)
}

fn parse_qe_filplot_with_plotnum(text: &str) -> io::Result<(ChgcarData, Option<i32>)> {
    let mut lines = text.lines();
    let _title = lines.next().ok_or_else(|| bad("QE filplot: empty file"))?;

    let l2 = lines.next().ok_or_else(|| bad("QE filplot: missing FFT dimensions line"))?;
    let h2: Vec<usize> = l2
        .split_whitespace()
        .map(|s| s.parse().map_err(|_| bad(format!("QE filplot: bad int '{s}' on line 2"))))
        .collect::<io::Result<_>>()?;
    if h2.len() != 8 {
        return Err(bad(format!("QE filplot: expected 8 ints on line 2, got {}", h2.len())));
    }
    let (nr1x, nr2x, nr3x, nr1, nr2, nr3, nat, ntyp) = (h2[0], h2[1], h2[2], h2[3], h2[4], h2[5], h2[6], h2[7]);
    if nr1 == 0 || nr2 == 0 || nr3 == 0 || nr1 > nr1x || nr2 > nr2x || nr3 > nr3x {
        return Err(bad("QE filplot: invalid FFT grid dimensions"));
    }

    let l3 = lines.next().ok_or_else(|| bad("QE filplot: missing ibrav/celldm line"))?;
    let t3: Vec<&str> = l3.split_whitespace().collect();
    if t3.len() < 7 {
        return Err(bad(format!("QE filplot: bad ibrav line '{l3}'")));
    }
    let ibrav: i32 = t3[0].parse().map_err(|_| bad("QE filplot: bad ibrav"))?;
    let mut celldm = [0.0f64; 6];
    for j in 0..6 {
        celldm[j] = fortran_float(t3[1 + j]).ok_or_else(|| bad("QE filplot: bad celldm"))?;
    }
    let alat_ang = celldm[0] * BOHR_TO_ANG;

    let lattice = if ibrav == 0 {
        let mut lat = [[0.0f64; 3]; 3];
        for r in &mut lat {
            let l = lines.next().ok_or_else(|| bad("QE filplot: missing cell vector"))?;
            let v = parse_vec3_line(l, "QE filplot cell")?;
            *r = v.map(|x| x * alat_ang);
        }
        lat
    } else {
        qe_ibrav_lattice(ibrav, celldm)?
    };

    // gcutm dual ecut plot_num
    let lg = lines.next().ok_or_else(|| bad("QE filplot: missing gcutm/plot_num line"))?;
    let plot_num = lg.split_whitespace().nth(3).and_then(|s| s.parse::<i32>().ok());

    // ntyp species: ityp symbol zv
    let mut species_map: Vec<(usize, String)> = Vec::with_capacity(super::reserve_for(ntyp));
    for _ in 0..ntyp {
        let l = lines.next().ok_or_else(|| bad("QE filplot: EOF in species table"))?;
        let toks: Vec<&str> = l.split_whitespace().collect();
        if toks.len() < 2 {
            return Err(bad(format!("QE filplot: bad species line '{l}'")));
        }
        let ityp: usize = toks[0].parse().map_err(|_| bad("QE filplot: bad species index"))?;
        species_map.push((ityp, element_of_label(toks[1])));
    }

    // nat atoms: iat tau_x tau_y tau_z ityp (Cartesian in alat units)
    let mut atoms = Vec::with_capacity(super::reserve_for(nat));
    for _ in 0..nat {
        let l = lines.next().ok_or_else(|| bad("QE filplot: EOF in atoms table"))?;
        let toks: Vec<&str> = l.split_whitespace().collect();
        if toks.len() < 5 {
            return Err(bad(format!("QE filplot: bad atom line '{l}'")));
        }
        let pos = [
            fortran_float(toks[1]).ok_or_else(|| bad("QE filplot: bad tau_x"))? * alat_ang,
            fortran_float(toks[2]).ok_or_else(|| bad("QE filplot: bad tau_y"))? * alat_ang,
            fortran_float(toks[3]).ok_or_else(|| bad("QE filplot: bad tau_z"))? * alat_ang,
        ];
        let ityp: usize = toks[4].parse().map_err(|_| bad("QE filplot: bad atom species index"))?;
        let element = species_map
            .iter()
            .find(|(id, _)| *id == ityp)
            .map_or_else(|| "X".to_string(), |(_, el)| el.clone());
        atoms.push(ChgcarAtom { element, frac_coords: cart_to_frac(pos, &lattice) });
    }

    let npts_raw = super::checked_size(&[nr1x, nr2x, nr3x])?;
    let mut raw = Vec::with_capacity(super::reserve_for(npts_raw));
    for l in lines {
        for tok in l.split_whitespace() {
            let v = fortran_float(tok).ok_or_else(|| bad(format!("QE filplot: bad grid value '{tok}'")))?;
            raw.push(v);
        }
    }
    if raw.len() < npts_raw {
        return Err(bad(format!("QE filplot: expected {npts_raw} values, found {}", raw.len())));
    }

    let vol_ang3 = cell_volume(&lattice);
    if vol_ang3 < 1e-12 {
        return Err(bad("QE filplot: singular unit cell"));
    }
    // A density is stored times the cell's volume, anything else as it is.
    let (quantity, factor) = qe_quantity(plot_num).unwrap_or((Quantity::Density, vol_ang3 / BOHR3_TO_ANG3));

    let charge_total = if (nr1x, nr2x, nr3x) == (nr1, nr2, nr3) {
        raw.into_iter().take(npts_raw).map(|v| v * factor).collect()
    } else {
        let mut out = Vec::with_capacity(nr1 * nr2 * nr3);
        for iz in 0..nr3 {
            for iy in 0..nr2 {
                let base = (iz * nr2x + iy) * nr1x;
                out.extend(raw[base..base + nr1].iter().map(|&v| v * factor));
            }
        }
        out
    };
    let species = unique_species(&atoms);

    Ok((
        ChgcarData {
            lattice,
            grid: [nr1, nr2, nr3],
            quantity,
            charge_total,
            charge_mag: None,
            spin_polarized: false,
            atoms,
            species,
        },
        plot_num,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_potential_and_elf_are_not_densities() {
        let filplot = |plot_num: i32| {
            format!(
                " \n 2 1 1 2 1 1 1 1\n 1 {} 0 0 0 0 0\n 100.0 4.0 25.0 {plot_num}\n 1 Si 4.00\n 1 0.0 0.0 0.0 1\n 0.5 -1.0\n",
                1.0 / BOHR_TO_ANG
            )
        };
        let read = |n| parse_qe_filplot_str(&filplot(n)).unwrap();
        let ry = crate::model::dos::RY_EV;
        for n in [1, 11] {
            let v = read(n);
            assert_eq!((v.quantity, v.value_scale()), (Quantity::Potential, 1.0));
            assert!((v.charge_total[0] - 0.5 * ry).abs() < 1e-12 && (v.charge_total[1] + ry).abs() < 1e-12);
        }
        assert_eq!((read(8).quantity, read(8).charge_total[0]), (Quantity::Elf, 0.5));
        let rho = read(0);
        assert_eq!(rho.quantity, Quantity::Density);
        assert!((rho.normalized_total()[0] - 0.5 / BOHR3_TO_ANG3).abs() < 1e-9);
        // Cubes: by name, and only from a program whose unit is known.
        let named = |name: &str, head: &str| named_quantity(name, head).map(|q| (q.0, (q.1 / ry).round()));
        assert_eq!(named("si.vtot.cube", "Cubefile created from PWScf calculation"), Some((Quantity::Potential, 1.0)));
        assert_eq!(named("x-v_hartree-1_0.cube", "-Quickstep-"), Some((Quantity::Potential, 2.0)));
        assert_eq!(named("x.elf.cube", "anything").map(|q| q.0), Some(Quantity::Elf));
        assert_eq!((named("vtot.cube", "unknown program"), named("rho.cube", "PWSCF")), (None, None));
    }

    #[test]
    fn xsf_strips_periodic_closing_plane_and_converts_units() {
        // Non-orthogonal hexagonal cell (a=3 Å, c=5 Å) with 3×3×3 closed periodic XSF grid
        // → 2×2×2 periodic ChgcarData, uniform density = 1.0 e/bohr³.
        let s3 = 3.0f64.sqrt();
        let xsf = format!(
            "\
CRYSTAL
PRIMVEC
  3.0  0.0  0.0
 -1.5  {:.6}  0.0
  0.0  0.0  5.0
PRIMCOORD
2 1
26  0.0  0.0  0.0
8   1.5  {:.6}  2.5
BEGIN_BLOCK_DATAGRID_3D
test
BEGIN_DATAGRID_3D_UNKNOWN
  3 3 3
  0.0 0.0 0.0
  3.0  0.0  0.0
 -1.5  {:.6}  0.0
  0.0  0.0  5.0
  {}
END_DATAGRID_3D
END_BLOCK_DATAGRID_3D
",
            1.5 * s3,
            0.5 * s3,
            1.5 * s3,
            vec!["1.0"; 27].join(" ")
        );
        let d = parse_xsf_str(&xsf).unwrap();
        assert_eq!(d.grid, [2, 2, 2]);
        assert_eq!(d.atoms.len(), 2);
        assert_eq!(d.atoms[0].element, "Fe");
        assert_eq!(d.atoms[1].element, "O");
        // Normalized density in e/Å³ = 1.0 / BOHR³.
        let norm = d.normalized_total();
        assert!((norm[0] - 1.0 / BOHR3_TO_ANG3).abs() < 1e-6);
        // Fractional coordinate of O in hexagonal cell: (2/3, 1/3, 0.5).
        assert!((d.atoms[1].frac_coords[0] - 2.0 / 3.0).abs() < 1e-4);
        assert!((d.atoms[1].frac_coords[1] - 1.0 / 3.0).abs() < 1e-4);
        assert!((d.atoms[1].frac_coords[2] - 0.5).abs() < 1e-4);
    }

    #[test]
    fn cube_transposes_c_order_to_fortran_order_and_handles_bohr() {
        // 2×3×4 grid in Bohr (voxel 1.0 Bohr along x, y, z) with distinct values
        // val(ix, iy, iz) = ix*100 + iy*10 + iz to verify exact transposition!
        let mut vals = Vec::new();
        for ix in 0..2 {
            for iy in 0..3 {
                for iz in 0..4 {
                    vals.push(format!("{:.1}", (ix * 100 + iy * 10 + iz) as f64));
                }
            }
        }
        let cube = format!(
            "\
Comment 1
Comment 2
  1  0.0  0.0  0.0
  2  1.0  0.0  0.0
  3  0.0  1.0  0.0
  4  0.0  0.0  1.0
 14 14.0  1.0  1.5  2.0
{}\n",
            vals.join(" ")
        );
        let d = parse_cube_str(&cube).unwrap();
        assert_eq!(d.grid, [2, 3, 4]);
        assert_eq!(d.atoms[0].element, "Si");
        assert!((d.atoms[0].frac_coords[0] - 0.5).abs() < 1e-9);
        assert!((d.atoms[0].frac_coords[1] - 0.5).abs() < 1e-9);
        assert!((d.atoms[0].frac_coords[2] - 0.5).abs() < 1e-9);
        let norm = d.normalized_total();
        for ix in 0..2 {
            for iy in 0..3 {
                for iz in 0..4 {
                    let got = norm[d.index(ix, iy, iz)] * BOHR3_TO_ANG3;
                    let want = (ix * 100 + iy * 10 + iz) as f64;
                    assert!((got - want).abs() < 1e-9, "at ({ix},{iy},{iz}): {got} vs {want}");
                }
            }
        }
    }

    #[test]
    fn qe_filplot_supports_ibrav_and_fft_padding() {
        // ibrav = 4 (hexagonal), celldm(1)=6.0 Bohr, celldm(3)=1.5 (c=9.0 Bohr),
        // nr1x=3 > nr1=2 padding, uniform 2.0 e/bohr³ on active points and 99.0 on padding.
        let mut vals = Vec::new();
        for _iz in 0..2 {
            for _iy in 0..2 {
                vals.push("2.0");
                vals.push("2.0");
                vals.push("99.0"); // padded ix = 2
            }
        }
        let pp = format!(
            "\
title
  3 2 2 2 2 2 1 1
  4  6.0  0.0  1.5  0.0  0.0  0.0
  100.0  4.0  25.0  0
  1  Fe1  16.0
  1  0.0  0.0  0.0  1
{}\n",
            vals.join(" ")
        );
        let d = parse_qe_filplot_str(&pp).unwrap();
        assert_eq!(d.grid, [2, 2, 2]);
        assert_eq!(d.atoms[0].element, "Fe");
        assert!((d.lattice[0][0] - 6.0 * BOHR_TO_ANG).abs() < 1e-9);
        assert!((d.lattice[2][2] - 9.0 * BOHR_TO_ANG).abs() < 1e-9);
        let norm = d.normalized_total();
        assert!(norm.iter().all(|&v| (v * BOHR3_TO_ANG3 - 2.0).abs() < 1e-9));
    }

    #[test]
    fn qe_ibrav_volumes_match_crystallography() {
        // FCC (ibrav=2): V = a³/4; BCC (ibrav=3,-3): V = a³/2; hex (ibrav=4): V = √3/2 a²c.
        let a_bohr = 10.0;
        let a = a_bohr * BOHR_TO_ANG;
        let v_fcc = cell_volume(&qe_ibrav_lattice(2, [a_bohr, 0.0, 0.0, 0.0, 0.0, 0.0]).unwrap());
        assert!((v_fcc - a.powi(3) / 4.0).abs() < 1e-6);
        let v_bcc = cell_volume(&qe_ibrav_lattice(3, [a_bohr, 0.0, 0.0, 0.0, 0.0, 0.0]).unwrap());
        assert!((v_bcc - a.powi(3) / 2.0).abs() < 1e-6);
        let v_hex = cell_volume(&qe_ibrav_lattice(4, [a_bohr, 0.0, 1.6, 0.0, 0.0, 0.0]).unwrap());
        assert!((v_hex - 0.5 * 3.0f64.sqrt() * a * a * (1.6 * a)).abs() < 1e-6);
    }

    fn mk_cube(nx: usize, val: f64) -> String {
        let vals = vec![format!("{val:.6}"); nx * nx * nx].join(" ");
        format!(
            "c1\nc2\n  1 0.0 0.0 0.0\n  {nx} 1.0 0.0 0.0\n  {nx} 0.0 1.0 0.0\n  {nx} 0.0 0.0 1.0\n 26 26.0 0.0 0.0 0.0\n{vals}\n"
        )
    }

    fn mk_pp(nr: usize, plot_num: i32, val: f64) -> String {
        let vals = vec![format!("{val:.6}"); nr * nr * nr].join(" ");
        format!(
            "title\n  {nr} {nr} {nr} {nr} {nr} {nr} 1 1\n  1 4.0 0.0 0.0 0.0 0.0 0.0\n  100.0 4.0 25.0 {plot_num}\n  1 Fe 16.0\n  1 0.0 0.0 0.0 1\n{vals}\n"
        )
    }

    #[test]
    fn qe_filplot_pairs_plot_num_0_and_6_regardless_of_filename() {
        let dir = std::env::temp_dir().join(format!("cview_vol_pp_pair_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p_tot = dir.join("calc_alpha.pp");
        let p_spin = dir.join("calc_beta.pp");
        std::fs::write(&p_tot, mk_pp(2, 0, 3.0)).unwrap();
        std::fs::write(&p_spin, mk_pp(2, 6, 1.0)).unwrap();

        let from_tot = parse_with_meta(&p_tot.to_string_lossy()).unwrap();
        assert!(from_tot.data.spin_polarized);
        assert!(!from_tot.prefer_magnetization);
        assert_eq!(from_tot.paired_path.as_deref(), Some(p_spin.as_path()));
        let up = from_tot.data.charge_up().unwrap();
        let dn = from_tot.data.charge_down().unwrap();
        // (3 + 1)/2 = 2, (3 - 1)/2 = 1 in e/bohr³ → ratio 2:1.
        assert!((up[0] / dn[0] - 2.0).abs() < 1e-9);

        let from_spin = parse_with_meta(&p_spin.to_string_lossy()).unwrap();
        assert!(from_spin.data.spin_polarized);
        assert!(from_spin.prefer_magnetization);
        assert_eq!(from_spin.paired_path.as_deref(), Some(p_tot.as_path()));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn cube_pairs_rho_spin_and_up_down_and_rejects_mismatched_grid() {
        let dir = std::env::temp_dir().join(format!("cview_vol_cube_pair_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();

        // 1. *_rho.cube + *_spin.cube
        let rho = dir.join("feco_rho.cube");
        let spin = dir.join("feco_spin.cube");
        std::fs::write(&rho, mk_cube(2, 5.0)).unwrap();
        std::fs::write(&spin, mk_cube(2, 1.0)).unwrap();
        let r = parse_with_meta(&rho.to_string_lossy()).unwrap();
        assert!(r.data.spin_polarized);
        assert!(!r.prefer_magnetization);
        assert_eq!(r.paired_path.as_deref(), Some(spin.as_path()));
        let up = r.data.charge_up().unwrap();
        let dn = r.data.charge_down().unwrap();
        assert!((up[0] / dn[0] - 1.5).abs() < 1e-9); // (5+1)/2 = 3, (5-1)/2 = 2

        let s = parse_with_meta(&spin.to_string_lossy()).unwrap();
        assert!(s.data.spin_polarized);
        assert!(s.prefer_magnetization);
        assert_eq!(s.paired_path.as_deref(), Some(rho.as_path()));

        // 2. *_up.cube + *_dn.cube
        let p_up = dir.join("ni_up.cube");
        let p_dn = dir.join("ni_dn.cube");
        std::fs::write(&p_up, mk_cube(2, 4.0)).unwrap();
        std::fs::write(&p_dn, mk_cube(2, 2.0)).unwrap();
        let u = parse_with_meta(&p_up.to_string_lossy()).unwrap();
        assert!(u.data.spin_polarized);
        assert_eq!(u.paired_path.as_deref(), Some(p_dn.as_path()));
        let mag = u.data.charge_mag.as_ref().unwrap();
        assert!((u.data.charge_total[0] / mag[0] - 3.0).abs() < 1e-9); // (4+2)/(4-2) = 3

        // 3. Mismatched grid is never paired.
        let bad_rho = dir.join("bad_rho.cube");
        let bad_spin = dir.join("bad_spin.cube");
        std::fs::write(&bad_rho, mk_cube(2, 5.0)).unwrap();
        std::fs::write(&bad_spin, mk_cube(3, 1.0)).unwrap();
        let m = parse_with_meta(&bad_rho.to_string_lossy()).unwrap();
        assert!(!m.data.spin_polarized);
        assert!(m.paired_path.is_none());

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn damaged_files_do_not_panic() {
        crate::io::damage::check("CHGCAR", format!("x\n1.0\n4 0 0\n0 4 0\n0 0 4\nFe\n1\nDirect\n0 0 0\n\n 2 2 2\n{0} {0}\naugmentation occupancies 1 2\n 0.1 0.2\n 2 2 2\n{0} {0}\n", "1.0 2.0 3.0 4.0").as_bytes());
        crate::io::damage::check("a.cube", mk_cube(2, 0.5).as_bytes());
        crate::io::damage::check("filplot", mk_pp(2, 0, 0.5).as_bytes());
        crate::io::damage::check("a.xsf", format!("CRYSTAL\nPRIMVEC\n3 0 0\n0 3 0\n0 0 5\nPRIMCOORD\n1 1\n26 0 0 0\nBEGIN_BLOCK_DATAGRID_3D\nt\nBEGIN_DATAGRID_3D_U\n3 3 3\n0 0 0\n3 0 0\n0 3 0\n0 0 5\n{}\nEND_DATAGRID_3D\nEND_BLOCK_DATAGRID_3D\n", ["1.0"; 27].join(" ")).as_bytes());
    }
}
