// src/physics/operations/conversion.rs
//
// Converts a Structure between Primitive and Conventional standard cells
// using the Moyo symmetry library (IUCr/Spglib conventions).

use crate::model::structure::{Atom, Structure};
use crate::physics::analysis::symmetry::{largest_shift, SearchCell};
use crate::utils::linalg::{frac_to_cart, matrix3_to_arr};
use moyo::data::Setting;
use std::collections::HashMap;

#[derive(Clone, Copy, PartialEq)]
pub enum CellType {
    Primitive,
    Conventional,
}

/// A structure in its standard cell.
pub struct Converted {
    pub structure: Structure,
    /// The standard cell is exactly symmetric: the farthest any atom was
    /// moved to make it so, Å (at most about the tolerance).
    pub largest_shift: f64,
}

/// `structure` in its standard primitive or conventional cell, with the
/// symmetry it has to within `tolerance` (Å).
pub fn convert_structure(structure: &Structure, cell_type: CellType, tolerance: f64) -> Result<Converted, String> {
    // Standardization keys atoms by element and treats coincident atoms as an
    // error or merges them, so a mixed site cannot go through it.
    if structure.atoms.iter().any(|a| a.occupancy < 0.999) {
        return Err("Primitive/conventional conversion does not support partially \
                    occupied sites. Convert the cell first, then set the mixed occupancies."
            .to_string());
    }
    let input = SearchCell::new(structure)?;
    let dataset = input.search(tolerance, Setting::Spglib)?;

    // Select the output cell
    let result_cell = match cell_type {
        CellType::Primitive => &dataset.prim_std_cell,
        CellType::Conventional => &dataset.std_cell,
    };

    // Convert Moyo result back to Structure.
    //    moyo stores lattice vectors as COLUMNS of `basis` (Lattice::new
    //    transposes its row-vector input), while Structure.lattice holds
    //    rows = vectors — transpose back.
    let new_lattice = matrix3_to_arr(result_cell.lattice.basis.transpose());

    let mut new_atoms = Vec::with_capacity(result_cell.positions.len());
    for (i, pos_frac) in result_cell.positions.iter().enumerate() {
        // Wrap fractional coordinates to [0, 1) — Moyo can return values
        // slightly outside this range due to floating-point standardization
        let frac = [
            pos_frac.x.rem_euclid(1.0),
            pos_frac.y.rem_euclid(1.0),
            pos_frac.z.rem_euclid(1.0),
        ];
        let position = frac_to_cart(frac, new_lattice);

        let type_id = result_cell.numbers[i];
        let element = input
            .elements
            .get(&type_id)
            .cloned()
            .unwrap_or_else(|| "X".to_string());

        new_atoms.push(Atom {
            element,
            position,
            original_index: i,
            // Moyo's primitive/conventional standardization keys atoms by Z;
            // mixed-valence species at distinct sites are merged. Drop the
            // oxidation hint here — downstream BVS will re-infer.
            oxidation: None,
            occupancy: 1.0,
            magmom: None,
        });
    }

    // Build formula string
    let formula = build_formula(&new_atoms);

    Ok(Converted {
        structure: Structure {
            lattice: new_lattice,
            atoms: new_atoms,
            formula,
            is_periodic: structure.is_periodic,
        },
        largest_shift: largest_shift(&input, &dataset),
    })
}

/// Build a chemical formula string sorted alphabetically (e.g. "Cl6Cs2Mo").
/// Counts are summed occupancies, so a mixed site contributes its fractions
/// (e.g. "BaN0.33O2.67Ti"); a fully ordered structure reads as before.
pub(crate) fn build_formula(atoms: &[Atom]) -> String {
    let mut counts: HashMap<&str, f64> = HashMap::new();
    for atom in atoms {
        *counts.entry(&atom.element).or_insert(0.0) += atom.occupancy.clamp(0.0, 1.0);
    }
    let mut parts: Vec<_> = counts.into_iter().collect();
    parts.sort_by(|a, b| a.0.cmp(b.0));

    parts
        .iter()
        .filter(|(_, n)| *n >= 0.005)
        .map(|(el, n)| {
            if (n - n.round()).abs() < 0.005 {
                match n.round() as usize {
                    1 => (*el).to_string(),
                    c => format!("{}{}", el, c),
                }
            } else {
                let frac = format!("{:.2}", n);
                format!("{}{}", el, frac.trim_end_matches('0').trim_end_matches('.'))
            }
        })
        .collect::<Vec<_>>()
        .join("")
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::Vector3;

    /// Regression for the moyo basis row/column mix-up: converting a
    /// hexagonal structure must return a lattice with the hexagonal metric
    /// (a, a, c, γ = 120°), not its transpose (which has lengths
    /// 1.118a / 0.866a and broken angles).
    #[test]
    fn test_conventional_hexagonal_metric() {
        let (a, c) = (3.2094, 5.2108);
        let lat = [
            [a, 0.0, 0.0],
            [-a / 2.0, a * 3.0_f64.sqrt() / 2.0, 0.0],
            [0.0, 0.0, c],
        ];
        let frac_sites = [[1.0 / 3.0, 2.0 / 3.0, 0.25], [2.0 / 3.0, 1.0 / 3.0, 0.75]];
        let atoms = frac_sites
            .iter()
            .enumerate()
            .map(|(i, f)| Atom {
                element: "Mg".to_string(),
                position: frac_to_cart(*f, lat),
                original_index: i,
                oxidation: None,
                occupancy: 1.0,
                magmom: None,
            })
            .collect();
        let s = Structure {
            lattice: lat,
            atoms,
            formula: String::new(),
            is_periodic: true,
        };

        let conv = convert_structure(&s, CellType::Conventional, 1e-4).expect("conversion failed");
        assert!(conv.largest_shift < 1e-9, "nothing to move in a perfect cell: {}", conv.largest_shift);
        let conv = conv.structure;
        let va = Vector3::from(conv.lattice[0]);
        let vb = Vector3::from(conv.lattice[1]);
        let vc = Vector3::from(conv.lattice[2]);

        assert!((va.norm() - a).abs() < 1e-4, "|a| = {}", va.norm());
        assert!((vb.norm() - a).abs() < 1e-4, "|b| = {}", vb.norm());
        assert!((vc.norm() - c).abs() < 1e-4, "|c| = {}", vc.norm());
        let gamma = (va.dot(&vb) / (va.norm() * vb.norm())).acos().to_degrees();
        assert!((gamma - 120.0).abs() < 1e-3, "γ = {gamma}");

        // Interatomic distances must be preserved: nearest Mg-Mg in hcp
        // is sqrt(a²/3 + c²/4) = 3.196 Å.
        let d_expect = (a * a / 3.0 + c * c / 4.0).sqrt();
        let p0 = Vector3::from(conv.atoms[0].position);
        let mut d_min = f64::MAX;
        for other in &conv.atoms[1..] {
            let d = (Vector3::from(other.position) - p0).norm();
            if d < d_min {
                d_min = d;
            }
        }
        assert!(
            (d_min - d_expect).abs() < 1e-3,
            "nearest-neighbour distance {d_min} != {d_expect}"
        );
    }
}
