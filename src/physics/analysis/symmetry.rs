// src/physics/analysis/symmetry.rs
//
// Space group detection via the Moyo symmetry library.
// Read-only analysis — does NOT modify the Structure.
//
// Cell conversion (Primitive ↔ Conventional) lives in
// physics::operations::conversion to avoid duplication.

use crate::model::elements::get_atomic_number;
use crate::model::Structure;
use crate::utils::linalg::{cart_to_frac, frac_to_cart, lattice_to_matrix3, mat3_det, matrix3_to_arr};
use crate::utils::task::CancelToken;
use moyo::base::{AngleTolerance, Cell, Lattice};
use moyo::data::Setting;
use moyo::MoyoDataset;
use std::collections::HashMap;

/// How far (Å) atoms may be from their symmetric places and still count as
/// symmetric, unless the user says otherwise (`Config::symmetry_tolerance`,
/// set in the Symmetry tab). Every panel is given the same value: with
/// different ones they can report DIFFERENT space groups for the same file.
pub const DEFAULT_TOLERANCE: f64 = 1e-2;

/// For a lattice that must be taken as written, to the last digit a file
/// carries: the group another program will find in what CView writes.
pub const STRICT_TOLERANCE: f64 = 1e-4;

/// Atoms up to which the Analysis window searches as soon as it opens. moyo's
/// time grows about as the fourth power of the atom count on a supercell
/// (rock salt at 0.01 Å: 512 atoms 2 s, 1,000 atoms 28 s), and a search
/// cannot be stopped once started, so a larger cell waits for the user to ask.
pub const QUICK_SEARCH_ATOMS: usize = 500;

#[derive(Clone, Debug)]
pub struct SymmetryInfo {
    pub number: i32,
    pub symbol: String,
    pub system: String,
    /// Operations in the cell as given, centring included: more of them is
    /// more symmetry.
    pub operations: usize,
}

// =========================================================================
// THE SEARCH: the one place that calls moyo
// =========================================================================

/// A structure as moyo takes it, with the element each species id stands for.
pub(crate) struct SearchCell {
    pub cell: Cell,
    pub elements: HashMap<i32, String>,
}

impl SearchCell {
    /// Species are told apart by name: an element by its atomic number,
    /// anything else ("Type 2") by an id of its own.
    pub fn new(structure: &Structure) -> Result<SearchCell, String> {
        if structure.atoms.is_empty() {
            return Err("The structure has no atoms".into());
        }
        if !structure.lattice.iter().flatten().all(|x| x.is_finite()) || mat3_det(structure.lattice).abs() < 1e-6 {
            return Err("The lattice is singular (its volume is zero)".into());
        }
        let mut ids: HashMap<&str, i32> = HashMap::new();
        let mut elements = HashMap::new();
        let (mut positions, mut numbers) = (Vec::new(), Vec::new());
        for atom in &structure.atoms {
            let f = cart_to_frac(atom.position, structure.lattice)
                .filter(|f| f.iter().all(|x| x.is_finite()))
                .ok_or("An atom has no valid position")?;
            positions.push(nalgebra::Vector3::from(f));
            let next = -(ids.len() as i32 + 1);
            let id = *ids.entry(&atom.element).or_insert_with(|| match get_atomic_number(&atom.element) {
                0 => next,
                z => z,
            });
            elements.entry(id).or_insert_with(|| atom.element.clone());
            numbers.push(id);
        }
        // `Lattice::new` takes rows = lattice vectors (and stores columns).
        let cell = Cell::new(Lattice::new(lattice_to_matrix3(structure.lattice)), positions, numbers);
        Ok(SearchCell { cell, elements })
    }

    pub fn search(&self, tolerance: f64, setting: Setting) -> Result<MoyoDataset, String> {
        search(&self.cell, tolerance, setting)
    }
}

/// moyo's symmetry search. It panics on input it did not expect (no atoms,
/// for one), and a panic in a GTK callback ends the whole program: here it
/// becomes an error like any other.
pub(crate) fn search(cell: &Cell, tolerance: f64, setting: Setting) -> Result<MoyoDataset, String> {
    if cell.positions.is_empty() {
        return Err("The structure has no atoms".into());
    }
    let run = || MoyoDataset::new(cell, tolerance, AngleTolerance::Default, setting, true);
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(run)) {
        Ok(result) => result.map_err(|e| format!("Symmetry search failed: {e:?}")),
        Err(p) => Err(format!("Symmetry search failed ({})", crate::utils::task::panic_message(p.as_ref()))),
    }
}

/// The largest distance (Å) any atom is moved to reach the symmetric place
/// the search gave it. The rigid shift of the origin is not counted.
pub(crate) fn largest_shift(input: &SearchCell, found: &MoyoDataset) -> f64 {
    let Some(inverse) = found.prim_std_linear.try_inverse() else { return 0.0 };
    let std = &found.prim_std_cell;
    let lattice = matrix3_to_arr(std.lattice.basis.transpose());
    let mut largest = 0.0f64;
    for (x, &j) in input.cell.positions.iter().zip(&found.mapping_std_prim) {
        let d = (inverse * (x - found.prim_std_origin_shift) - std.positions[j]).map(|v| v - v.round());
        let c = frac_to_cart([d.x, d.y, d.z], lattice);
        largest = largest.max(c.iter().map(|v| v * v).sum::<f64>().sqrt());
    }
    largest
}

// =========================================================================
// ANALYSIS: Read-only check of the Space Group (Used by UI)
// =========================================================================

/// The space group of `structure`, with atoms and lattice symmetric to
/// within `tolerance` (Å).
pub fn analyze(structure: &Structure, tolerance: f64) -> Result<SymmetryInfo, String> {
    let dataset = SearchCell::new(structure)?.search(tolerance, Setting::Spglib)?;
    let sys_name = match dataset.number {
        1..=2 => "Triclinic",
        3..=15 => "Monoclinic",
        16..=74 => "Orthorhombic",
        75..=142 => "Tetragonal",
        143..=167 => "Trigonal",
        168..=194 => "Hexagonal",
        195..=230 => "Cubic",
        _ => "Unknown",
    };
    Ok(SymmetryInfo {
        number: dataset.number,
        symbol: spacegroup_symbol(dataset.number).to_string(),
        system: sys_name.to_string(),
        operations: dataset.operations.len(),
    })
}

/// The smallest of a few looser tolerances at which `structure` has more
/// symmetry than it has at `tolerance` (`found`, `None` when the search
/// failed there, which displacements close to the tolerance can cause), and
/// what it has: a sign that small displacements hide the symmetry.
pub fn looser_group(structure: &Structure, tolerance: f64, found: Option<&SymmetryInfo>) -> Option<(f64, SymmetryInfo)> {
    looser_group_cancellable(structure, tolerance, found, &CancelToken::never()).flatten()
}

/// [`looser_group`] that gives up (`None`) between searches once `cancel` is
/// tripped; `Some(None)` is a finished search that found nothing.
pub fn looser_group_cancellable(
    structure: &Structure,
    tolerance: f64,
    found: Option<&SymmetryInfo>,
    cancel: &CancelToken,
) -> Option<Option<(f64, SymmetryInfo)>> {
    let operations = found.map_or(0, |s| s.operations);
    for t in [1e-3, 1e-2, 5e-2, 1e-1].into_iter().filter(|t| *t > tolerance * 1.5) {
        if cancel.is_cancelled() {
            return None;
        }
        if let Ok(s) = analyze(structure, t) {
            if s.operations > operations {
                return Some(Some((t, s)));
            }
        }
    }
    Some(None)
}

/// Hermann-Mauguin symbol for a space-group number (1-230).
/// Shared by the symmetry tab and the k-path panel so both always show
/// the same name for the same group.
pub fn spacegroup_symbol(number: i32) -> &'static str {
    if (1..=230).contains(&number) {
        SG_SYMBOLS[number as usize]
    } else {
        "Unknown"
    }
}

// =========================================================================
// DATA: Space Group Symbols
// =========================================================================
const SG_SYMBOLS: [&str; 231] = [
    "",
    "P1",
    "P-1",
    "P121",
    "P12_11",
    "C121",
    "P1m1",
    "P1c1",
    "C1m1",
    "C1c1",
    "P12/m1",
    "P12_1/m1",
    "C12/m1",
    "P12/c1",
    "P12_1/c1",
    "C12/c1",
    "P222",
    "P222_1",
    "P2_12_12",
    "P2_12_12_1",
    "C222_1",
    "C222",
    "F222",
    "I222",
    "I2_12_12_1",
    "Pmm2",
    "Pmc2_1",
    "Pcc2",
    "Pma2",
    "Pca2_1",
    "Pnc2",
    "Pmn2_1",
    "Pba2",
    "Pna2_1",
    "Pnn2",
    "Cmm2",
    "Cmc2_1",
    "Ccc2",
    "Amm2",
    "Aem2",
    "Ama2",
    "Aea2",
    "Fmm2",
    "Fdd2",
    "Imm2",
    "Iba2",
    "Ima2",
    "Pmmm",
    "Pnnn",
    "Pccm",
    "Pban",
    "Pmma",
    "Pnna",
    "Pmna",
    "Pcca",
    "Pbam",
    "Pccn",
    "Pbcm",
    "Pnnm",
    "Pmmn",
    "Pbcn",
    "Pbca",
    "Pnma",
    "Cmcm",
    "Cmce",
    "Cmmm",
    "Cccm",
    "Cmme",
    "Ccce",
    "Fmmm",
    "Fddd",
    "Immm",
    "Ibam",
    "Ibca",
    "Imma",
    "P4",
    "P4_1",
    "P4_2",
    "P4_3",
    "I4",
    "I4_1",
    "P-4",
    "I-4",
    "P4/m",
    "P4_2/m",
    "P4/n",
    "P4_2/n",
    "I4/m",
    "I4_1/a",
    "P422",
    "P42_12",
    "P4_122",
    "P4_12_12",
    "P4_222",
    "P4_22_12",
    "P4_322",
    "P4_32_12",
    "I422",
    "I4_122",
    "P4mm",
    "P4bm",
    "P4_2cm",
    "P4_2nm",
    "P4cc",
    "P4nc",
    "P4_2mc",
    "P4_2bc",
    "I4mm",
    "I4cm",
    "I4_1md",
    "I4_1cd",
    "P-42m",
    "P-42c",
    "P-42_1m",
    "P-42_1c",
    "P-4m2",
    "P-4c2",
    "P-4b2",
    "P-4n2",
    "I-4m2",
    "I-4c2",
    "I-42m",
    "I-42d",
    "P4/mmm",
    "P4/mcc",
    "P4/nbm",
    "P4/nnc",
    "P4/mbm",
    "P4/mnc",
    "P4/nmm",
    "P4/ncc",
    "P4_2/mmc",
    "P4_2/mcm",
    "P4_2/nbc",
    "P4_2/nnm",
    "P4_2/mbc",
    "P4_2/mnm",
    "P4_2/nmc",
    "P4_2/ncm",
    "I4/mmm",
    "I4/mcm",
    "I4_1/amd",
    "I4_1/acd",
    "P3",
    "P3_1",
    "P3_2",
    "R3",
    "P-3",
    "R-3",
    "P312",
    "P321",
    "P3_112",
    "P3_121",
    "P3_212",
    "P3_221",
    "R32",
    "P3m1",
    "P31m",
    "P3c1",
    "P31c",
    "R3m",
    "R3c",
    "P-31m",
    "P-31c",
    "P-3m1",
    "P-3c1",
    "R-3m",
    "R-3c",
    "P6",
    "P6_1",
    "P6_5",
    "P6_2",
    "P6_4",
    "P6_3",
    "P-6",
    "P6/m",
    "P6_3/m",
    "P622",
    "P6_122",
    "P6_522",
    "P6_222",
    "P6_422",
    "P6_322",
    "P6mm",
    "P6cc",
    "P6_3cm",
    "P6_3mc",
    "P-6m2",
    "P-6c2",
    "P-62m",
    "P-62c",
    "P6/mmm",
    "P6/mcc",
    "P6_3/mcm",
    "P6_3/mmc",
    "P23",
    "F23",
    "I23",
    "P2_13",
    "I2_13",
    "Pm-3",
    "Pn-3",
    "Fm-3",
    "Fd-3",
    "Im-3",
    "Pa-3",
    "Ia-3",
    "P432",
    "P4_232",
    "F432",
    "F4_132",
    "I432",
    "P4_332",
    "P4_132",
    "I4_132",
    "P-43m",
    "F-43m",
    "I-43m",
    "P-43n",
    "F-43c",
    "I-43d",
    "Pm-3m",
    "Pn-3n",
    "Pm-3n",
    "Pn-3m",
    "Fm-3m",
    "Fm-3c",
    "Fd-3m",
    "Fd-3c",
    "Im-3m",
    "Ia-3d",
];

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::structure::Atom;

    fn make_structure(lat: [[f64; 3]; 3], atoms: Vec<(&str, [f64; 3])>) -> Structure {
        // Inputs are FRACTIONAL coords; convert to Cartesian for the Structure.
        let a = nalgebra::Vector3::from(lat[0]);
        let b = nalgebra::Vector3::from(lat[1]);
        let c = nalgebra::Vector3::from(lat[2]);
        Structure {
            lattice: lat,
            atoms: atoms
                .into_iter()
                .enumerate()
                .map(|(i, (e, f))| {
                    let r = a * f[0] + b * f[1] + c * f[2];
                    Atom {
                        element: e.to_string(),
                        position: [r.x, r.y, r.z],
                        original_index: i,
                        oxidation: None,
                        occupancy: 1.0,
                        magmom: None,
                    }
                })
                .collect(),
            formula: String::new(),
            is_periodic: true,
        }
    }

    /// NaCl, Fm-3m → space group 225.
    #[test]
    fn test_spacegroup_nacl() {
        let a = 5.6402;
        let lat = [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]];
        let s = make_structure(
            lat,
            vec![
                ("Na", [0.0, 0.0, 0.0]),
                ("Na", [0.5, 0.5, 0.0]),
                ("Na", [0.5, 0.0, 0.5]),
                ("Na", [0.0, 0.5, 0.5]),
                ("Cl", [0.5, 0.5, 0.5]),
                ("Cl", [0.0, 0.0, 0.5]),
                ("Cl", [0.0, 0.5, 0.0]),
                ("Cl", [0.5, 0.0, 0.0]),
            ],
        );
        let info = analyze(&s, 1e-4).expect("symmetry analysis failed");
        assert_eq!(
            info.number, 225,
            "NaCl should be Fm-3m (225), got {}",
            info.number
        );
        assert_eq!(info.system, "Cubic");
    }

    /// The Analysis window's check for a looser group stops between searches
    /// once cancelled, and says so apart from finding nothing.
    #[test]
    fn a_cancelled_looser_search_stops() {
        let a = 5.64;
        let lat = [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]];
        // Na off its place by 0.02 Å: P1-like at 1e-3 Å, Fm-3m at 0.05 Å.
        let s = make_structure(
            lat,
            vec![
                ("Na", [0.004, 0.0, 0.0]),
                ("Na", [0.5, 0.5, 0.0]),
                ("Na", [0.5, 0.0, 0.5]),
                ("Na", [0.0, 0.5, 0.5]),
                ("Cl", [0.5, 0.5, 0.5]),
                ("Cl", [0.0, 0.0, 0.5]),
                ("Cl", [0.0, 0.5, 0.0]),
                ("Cl", [0.5, 0.0, 0.0]),
            ],
        );
        let found = analyze(&s, 1e-3).ok();
        assert!(found.as_ref().is_some_and(|f| f.number != 225));
        let live = looser_group_cancellable(&s, 1e-3, found.as_ref(), &CancelToken::new());
        assert_eq!(live.flatten().map(|(_, g)| g.number), Some(225));
        let cancelled = CancelToken::new();
        cancelled.cancel();
        assert!(looser_group_cancellable(&s, 1e-3, found.as_ref(), &cancelled).is_none());
        // Past the loosest tolerance tried: finished, nothing found.
        assert_eq!(looser_group_cancellable(&s, 0.2, found.as_ref(), &CancelToken::new()).map(|m| m.is_none()), Some(true));
    }

    /// Cubic BaTiO₃ (high-T phase), Pm-3m → space group 221.
    #[test]
    fn test_spacegroup_batio3_cubic() {
        let a = 4.0;
        let lat = [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]];
        let s = make_structure(
            lat,
            vec![
                ("Ba", [0.0, 0.0, 0.0]),
                ("Ti", [0.5, 0.5, 0.5]),
                ("O", [0.5, 0.5, 0.0]),
                ("O", [0.5, 0.0, 0.5]),
                ("O", [0.0, 0.5, 0.5]),
            ],
        );
        let info = analyze(&s, 1e-4).expect("symmetry analysis failed");
        assert_eq!(
            info.number, 221,
            "Cubic BaTiO3 should be Pm-3m (221), got {}",
            info.number
        );
        assert_eq!(info.system, "Cubic");
    }

    /// α-quartz, P3₁21 → space group 152 (or its enantiomorph 154 = P3₂21
    /// depending on handedness of the input coordinates).
    #[test]
    fn test_spacegroup_quartz() {
        let a = 4.9133;
        let c = 5.4053;
        let lat = [
            [a, 0.0, 0.0],
            [-a / 2.0, a * (3.0_f64).sqrt() / 2.0, 0.0],
            [0.0, 0.0, c],
        ];
        // Si on 3a Wyckoff (u, 0, 1/3) and equivalents; O on 6c (x, y, z).
        let u = 0.4697;
        let (ox, oy, oz) = (0.4133, 0.2672, 0.2144);
        let s = make_structure(
            lat,
            vec![
                ("Si", [u, 0.0, 1.0 / 3.0]),
                ("Si", [0.0, u, 2.0 / 3.0]),
                ("Si", [-u, -u, 0.0]),
                ("O", [ox, oy, oz]),
                ("O", [-oy, ox - oy, oz + 1.0 / 3.0]),
                ("O", [oy - ox, -ox, oz + 2.0 / 3.0]),
                ("O", [oy, ox, -oz]),
                ("O", [-ox, oy - ox, 1.0 / 3.0 - oz]),
                ("O", [ox - oy, -oy, 2.0 / 3.0 - oz]),
            ],
        );
        let info = analyze(&s, 1e-4).expect("symmetry analysis failed");
        assert!(
            info.number == 152 || info.number == 154,
            "Quartz should be P3_121 (152) or P3_221 (154), got {}",
            info.number
        );
        assert_eq!(info.system, "Trigonal");
    }
}
