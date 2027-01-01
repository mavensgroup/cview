// src/physics/operations/atom_edit.rs
//
// Adding and moving single atoms: the edits behind the Structure window's
// Atoms tab. Positions are Cartesian (Å) throughout; the tab converts from
// fractional input. Nothing is wrapped into the cell — the atoms land where
// they are put, as typed (Basis → Standardize positions wraps on request).

use crate::model::structure::{Atom, Structure};
use crate::physics::operations::conversion::build_formula;
use crate::utils::geometry::NearestImage;
use crate::utils::linalg::{cart_to_frac, frac_to_cart, lattice_to_matrix3};
use nalgebra::Vector3;
use std::collections::HashSet;

/// `structure` with one more atom of `element` at `cart`, appended at the
/// end so every existing atom keeps its index.
pub fn add_atom(structure: &Structure, element: &str, cart: [f64; 3]) -> Structure {
    let mut atoms = structure.atoms.clone();
    atoms.push(Atom {
        element: element.to_string(),
        position: cart,
        original_index: atoms.len(),
        oxidation: None,
        occupancy: 1.0,
        magmom: None,
    });
    rebuilt(structure, atoms)
}

/// `structure` with the atoms at `indices` shifted by the Cartesian `delta`.
/// Indices out of range are ignored.
pub fn translate_atoms(structure: &Structure, indices: &[usize], delta: [f64; 3]) -> Structure {
    let mut atoms = structure.atoms.clone();
    for &i in indices {
        if let Some(a) = atoms.get_mut(i) {
            for (p, d) in a.position.iter_mut().zip(delta) {
                *p += d;
            }
        }
    }
    rebuilt(structure, atoms)
}

/// `structure` with atom `index` placed at `cart`.
pub fn place_atom(structure: &Structure, index: usize, cart: [f64; 3]) -> Structure {
    let mut atoms = structure.atoms.clone();
    if let Some(a) = atoms.get_mut(index) {
        a.position = cart;
    }
    rebuilt(structure, atoms)
}

/// Bring the atoms at `indices` that lie more than `margin` (fractional)
/// outside the cell back into it by lattice vectors. Returns how many.
pub fn wrap_far_atoms(structure: &mut Structure, indices: &[usize], margin: f64) -> usize {
    let lattice = structure.lattice;
    let mut count = 0;
    for &i in indices {
        let Some(a) = structure.atoms.get_mut(i) else { continue };
        let Some(f) = cart_to_frac(a.position, lattice) else { return count };
        if f.iter().any(|x| *x < -margin || *x > 1.0 + margin) {
            let shift = frac_to_cart(f.map(|x| x.floor()), lattice);
            a.position.iter_mut().zip(shift).for_each(|(p, s)| *p -= s);
            count += 1;
        }
    }
    count
}

/// The atom nearest to `cart` (its index and distance in Å), passing over
/// those `skip` is true for. Distances are to the nearest periodic image for
/// a periodic structure. `None` when no atom is left to compare with.
pub fn nearest_atom(structure: &Structure, cart: [f64; 3], skip: impl Fn(usize) -> bool) -> Option<(usize, f64)> {
    nearest(structure, images(structure).as_ref(), cart, &skip)
}

/// The shortest distance (Å) between an atom in `moved` and one that is not:
/// (moved atom, other atom, distance).
pub fn closest_contact(structure: &Structure, moved: &[usize]) -> Option<(usize, usize, f64)> {
    let set: HashSet<usize> = moved.iter().copied().collect();
    let images = images(structure);
    moved
        .iter()
        .filter_map(|&i| {
            let (j, d) = nearest(structure, images.as_ref(), structure.atoms.get(i)?.position, &|j| set.contains(&j))?;
            Some((i, j, d))
        })
        .min_by(|a, b| a.2.total_cmp(&b.2))
}

/// Whether atoms `i` and `j`, `distance` apart, are far closer than a bond.
pub fn overlapping(structure: &Structure, i: usize, j: usize, distance: f64) -> bool {
    use crate::model::elements::get_covalent_radius;
    let r = |k: usize| get_covalent_radius(&structure.atoms[k].element);
    distance < 0.5 * (r(i) + r(j))
}

fn images(structure: &Structure) -> Option<NearestImage> {
    structure.is_periodic.then(|| NearestImage::new(&lattice_to_matrix3(structure.lattice).transpose())).flatten()
}

fn nearest(
    structure: &Structure,
    images: Option<&NearestImage>,
    cart: [f64; 3],
    skip: &dyn Fn(usize) -> bool,
) -> Option<(usize, f64)> {
    let from = Vector3::from(cart);
    structure
        .atoms
        .iter()
        .enumerate()
        .filter(|(i, _)| !skip(*i))
        .map(|(i, a)| {
            let d = Vector3::from(a.position) - from;
            (i, images.map_or(d, |im| im.shortest(d)).norm())
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
}

fn rebuilt(structure: &Structure, atoms: Vec<Atom>) -> Structure {
    Structure {
        formula: build_formula(&atoms),
        atoms,
        lattice: structure.lattice,
        is_periodic: structure.is_periodic,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cubic(atoms: &[(&str, [f64; 3])]) -> Structure {
        let atoms: Vec<Atom> = atoms
            .iter()
            .enumerate()
            .map(|(i, (el, p))| Atom {
                element: el.to_string(),
                position: *p,
                original_index: i,
                oxidation: None,
                occupancy: 1.0,
                magmom: None,
            })
            .collect();
        Structure {
            lattice: [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]],
            formula: build_formula(&atoms),
            atoms,
            is_periodic: true,
        }
    }

    #[test]
    fn add_appends_and_updates_the_formula() {
        let s = cubic(&[("Na", [0.0; 3])]);
        let t = add_atom(&s, "Cl", [2.0, 2.0, 2.0]);
        assert_eq!(t.atoms.len(), 2);
        assert_eq!(t.atoms[0].element, "Na");
        assert_eq!(t.atoms[1].element, "Cl");
        assert_eq!(t.atoms[1].position, [2.0, 2.0, 2.0]);
        assert_eq!(t.formula, build_formula(&t.atoms));
        assert_ne!(t.formula, s.formula);
    }

    #[test]
    fn translate_moves_only_the_chosen_atoms() {
        let s = cubic(&[("Fe", [0.0; 3]), ("O", [1.0, 0.0, 0.0]), ("O", [2.0, 0.0, 0.0])]);
        let t = translate_atoms(&s, &[1, 2, 99], [0.5, -0.5, 0.0]);
        assert_eq!(t.atoms[0].position, [0.0; 3]);
        assert_eq!(t.atoms[1].position, [1.5, -0.5, 0.0]);
        assert_eq!(t.atoms[2].position, [2.5, -0.5, 0.0]);
    }

    #[test]
    fn place_sets_one_position() {
        let s = cubic(&[("Fe", [0.0; 3]), ("O", [1.0, 0.0, 0.0])]);
        let t = place_atom(&s, 1, [3.0, 3.0, 3.0]);
        assert_eq!(t.atoms[1].position, [3.0, 3.0, 3.0]);
        assert_eq!(t.atoms[0].position, [0.0; 3]);
    }

    #[test]
    fn nearest_uses_the_periodic_image() {
        // 3.8 Å apart directly, 0.2 Å through the cell boundary.
        let s = cubic(&[("Fe", [0.1, 0.0, 0.0]), ("O", [2.0, 3.5, 3.5])]);
        let (i, d) = nearest_atom(&s, [3.9, 0.0, 0.0], |_| false).unwrap();
        assert_eq!(i, 0);
        assert!((d - 0.2).abs() < 1e-9);

        let mut m = s.clone();
        m.is_periodic = false;
        let (_, d) = nearest_atom(&m, [3.9, 0.0, 0.0], |_| false).unwrap();
        assert!((d - 3.8).abs() < 1e-9);
    }

    #[test]
    fn nearest_skips_excluded_atoms() {
        let s = cubic(&[("Fe", [0.0; 3]), ("O", [2.0, 0.0, 0.0])]);
        let (i, _) = nearest_atom(&s, [0.1, 0.0, 0.0], |i| i == 0).unwrap();
        assert_eq!(i, 1);
        assert!(nearest_atom(&s, [0.0; 3], |_| true).is_none());
    }

    #[test]
    fn closest_contact_is_between_a_moved_atom_and_a_still_one() {
        // O and H moved together stay 1 Å apart; Fe is 1.5 Å from O through
        // the cell boundary.
        let s = cubic(&[("Fe", [3.9, 0.0, 0.0]), ("O", [1.4, 0.0, 0.0]), ("H", [1.4, 1.0, 0.0])]);
        let (i, j, d) = closest_contact(&s, &[1, 2]).unwrap();
        assert_eq!((i, j), (1, 0));
        assert!((d - 1.5).abs() < 1e-9);
        assert!(!overlapping(&s, i, j, d) && overlapping(&s, i, j, 0.5));
        assert!(closest_contact(&s, &[0, 1, 2]).is_none());
    }

    #[test]
    fn only_atoms_far_outside_come_back_into_the_cell() {
        let mut s = cubic(&[("Fe", [9.0, -3.0, 1.0]), ("O", [5.0, 0.0, 0.0]), ("O", [9.0, 0.0, 0.0])]);
        assert_eq!(wrap_far_atoms(&mut s, &[0, 1], 0.55), 1);
        for (got, want) in s.atoms[0].position.iter().zip([1.0, 1.0, 1.0]) {
            assert!((got - want).abs() < 1e-9);
        }
        // 0.25 cells outside is still drawn; the last atom was not moved.
        assert_eq!(s.atoms[1].position, [5.0, 0.0, 0.0]);
        assert_eq!(s.atoms[2].position, [9.0, 0.0, 0.0]);
    }
}
