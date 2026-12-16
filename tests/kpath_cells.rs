//! The band path must be right for any cell, not only for textbook ones:
//! random cells of every lattice family, one atom each.

use cview::model::{Atom, Structure};
use cview::physics::analysis::kpath::{calculate_kpath, special_points_of_cell, KPathResult};
use cview::physics::operations::conversion::{convert_structure, CellType};
use nalgebra::{Matrix3, Vector3};

/// Å.
const TOL: f64 = 1e-4;
const TWO_PI: f64 = 2.0 * std::f64::consts::PI;

/// A small fixed generator, so a failure repeats.
struct Rng(u64);
impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn in_range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
}

/// One H atom on each lattice point given (fractional, conventional cell).
fn lattice(l: [[f64; 3]; 3], points: &[[f64; 3]]) -> Structure {
    Structure {
        lattice: l,
        atoms: points
            .iter()
            .enumerate()
            .map(|(i, f)| Atom {
                element: "H".into(),
                position: [0, 1, 2].map(|x| (0..3).map(|k| f[k] * l[k][x]).sum()),
                original_index: i,
                oxidation: None,
                occupancy: 1.0,
                magmom: None,
            })
            .collect(),
        formula: String::new(),
        is_periodic: true,
    }
}

const P: &[[f64; 3]] = &[[0.0; 3]];
const C: &[[f64; 3]] = &[[0.0; 3], [0.5, 0.5, 0.0]];
const A: &[[f64; 3]] = &[[0.0; 3], [0.0, 0.5, 0.5]];
const I: &[[f64; 3]] = &[[0.0; 3], [0.5, 0.5, 0.5]];
const F: &[[f64; 3]] = &[[0.0; 3], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]];
const R: &[[f64; 3]] = &[[0.0; 3], [2.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0]];

fn box_cell(a: f64, b: f64, c: f64) -> [[f64; 3]; 3] {
    [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]]
}

/// The fourteen lattices, with names and a random cell of each.
fn random_cell(family: &str, g: &mut Rng) -> Structure {
    let (a, b, c) = (g.in_range(3.0, 9.0), g.in_range(3.0, 9.0), g.in_range(3.0, 9.0));
    let hex = [[a, 0.0, 0.0], [-a / 2.0, a * 0.75f64.sqrt(), 0.0], [0.0, 0.0, 1.5 * c]];
    let be = g.in_range(92.0, 125.0).to_radians();
    let mono = [[a, 0.0, 0.0], [0.0, b, 0.0], [c * be.cos(), 0.0, c * be.sin()]];
    match family {
        "cP" => lattice(box_cell(a, a, a), P),
        "cF" => lattice(box_cell(a, a, a), F),
        "cI" => lattice(box_cell(a, a, a), I),
        "tP" => lattice(box_cell(a, a, c), P),
        "tI" => lattice(box_cell(a, a, c), I),
        "oP" => lattice(box_cell(a, b, c), P),
        "oC" => lattice(box_cell(a, b, c), C),
        "oA" => lattice(box_cell(a, b, c), A),
        "oF" => lattice(box_cell(a, b, c), F),
        "oI" => lattice(box_cell(a, b, c), I),
        "hP" => lattice(hex, P),
        "hR" => lattice(hex, R),
        "mP" => lattice(mono, P),
        "mC" => lattice(mono, C),
        "aP" => {
            let (p, q, r) = (g.in_range(-1.5, 1.5), g.in_range(-1.5, 1.5), g.in_range(-1.5, 1.5));
            lattice([[a, 0.0, 0.0], [p, b, 0.0], [q, r, c]], P)
        }
        _ => unreachable!(),
    }
}

/// Special points nearer to another reciprocal lattice point than to Γ.
fn outside_zone(r: &KPathResult) -> Vec<String> {
    let mut out = Vec::new();
    for k in &r.kpoints {
        let v = Vector3::from(k.coords_cart);
        for i in -4..=4 {
            for j in -4..=4 {
                for l in -4..=4 {
                    let g = r.rec_lattice * Vector3::new(i as f64, j as f64, l as f64);
                    if (v - g).norm() < v.norm() - 1e-6 && !out.contains(&k.label) {
                        out.push(k.label.clone());
                    }
                }
            }
        }
    }
    out
}

/// Columns: reciprocal vectors of the cell the user runs: the structure's own
/// when the result says so, else the one CView's toggle gives.
fn run_reciprocal(s: &Structure, r: &KPathResult) -> Matrix3<f64> {
    let l = if r.own_cell { s.lattice } else { convert_structure(s, CellType::Primitive, TOL).unwrap().structure.lattice };
    let rows = Matrix3::from_fn(|i, j| l[i][j]);
    rows.try_inverse().unwrap() * TWO_PI
}

#[test]
fn no_special_point_lies_outside_the_zone() {
    let mut bad = Vec::new();
    for family in ["cP", "cF", "cI", "tP", "tI", "oP", "oC", "oA", "oF", "oI", "hP", "hR", "mP", "mC"] {
        let mut g = Rng(0x9E37_79B9_7F4A_7C15);
        for n in 0..150 {
            let s = random_cell(family, &mut g);
            let r = calculate_kpath(&s, TOL).unwrap();
            let out = outside_zone(&r);
            if !out.is_empty() {
                bad.push(format!("{family} #{n} {} {out:?}", r.lattice_type));
            }
        }
    }
    assert!(bad.is_empty(), "{} cells, e.g. {:?}", bad.len(), &bad[..bad.len().min(8)]);
}

#[test]
fn kpoints_belong_to_the_primitive_cell_cview_gives() {
    let mut bad = std::collections::BTreeMap::<String, usize>::new();
    for family in ["cP", "cF", "cI", "tP", "tI", "oP", "oC", "oA", "oF", "oI", "hP", "hR", "mP", "mC", "aP"] {
        let mut g = Rng(0xD1B5_4A32_D192_ED03);
        for _ in 0..150 {
            let s = random_cell(family, &mut g);
            let r = calculate_kpath(&s, TOL).unwrap();
            let b = run_reciprocal(&s, &r);
            let same_metric = (b.transpose() * b - r.rec_lattice.transpose() * r.rec_lattice).amax() < 1e-6;
            let same_points = r.kpoints.iter().all(|k| {
                let got = (b * Vector3::from(k.coords_frac)).norm();
                (got - Vector3::from(k.coords_cart).norm()).abs() < 1e-6
            });
            if !(same_metric && same_points) {
                *bad.entry(format!("{family} {}", r.lattice_type)).or_default() += 1;
            }
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
}

/// Conventional → primitive → conventional → primitive can end in another
/// choice of primitive vectors. Whatever cell is shown, its KPOINTS must be
/// for it, and the points must be the same ones.
#[test]
fn kpoints_belong_to_the_cell_shown_after_any_number_of_toggles() {
    for family in ["cF", "cI", "tI", "oP", "oC", "oA", "oF", "oI", "hR", "mP", "mC", "aP"] {
        let mut g = Rng(0x0BAD_5EED_0BAD_5EED);
        for n in 0..40 {
            let s = random_cell(family, &mut g);
            let to = |s: &Structure, cell| convert_structure(s, cell, TOL).unwrap().structure;
            let first = calculate_kpath(&s, TOL).unwrap();
            assert_eq!(first.own_cell, matches!(family, "oP" | "mP" | "aP"), "{family} #{n}");
            let once = to(&s, CellType::Primitive);
            let again = to(&to(&once, CellType::Conventional), CellType::Primitive);
            for p in [&once, &again] {
                let r = calculate_kpath(p, TOL).unwrap();
                assert!(r.own_cell, "{family} #{n}");
                let b = run_reciprocal(p, &r);
                for (k, f) in r.kpoints.iter().zip(&first.kpoints) {
                    let got = (b * Vector3::from(k.coords_frac)).norm();
                    let want = Vector3::from(f.coords_cart).norm();
                    assert!(k.label == f.label && (got - want).abs() < 1e-6, "{family} #{n} {}: {got} against {want}", k.label);
                }
            }
        }
    }
}

/// The corner names of a band run: whatever primitive vectors it used, a
/// special point is found at its own place in that run's basis.
#[test]
fn special_points_are_carried_to_the_basis_of_a_run() {
    let unimodular = [
        Matrix3::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0),
        Matrix3::new(0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0),
        Matrix3::new(1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0),
        Matrix3::new(1.0, 0.0, -1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0),
    ];
    for family in ["cP", "cF", "cI", "tI", "oC", "oF", "oI", "hP", "hR", "mP", "mC"] {
        let mut g = Rng(0xFACE_FEED_FACE_FEED);
        for _ in 0..10 {
            let s = random_cell(family, &mut g);
            let want = lengths(&calculate_kpath(&s, TOL).unwrap());
            let p = convert_structure(&s, CellType::Primitive, TOL).unwrap().structure;
            for u in &unimodular {
                let rows = u * Matrix3::from_fn(|i, j| p.lattice[i][j]);
                let run = lattice([0, 1, 2].map(|i| [0, 1, 2].map(|j| rows[(i, j)])), P);
                let points = special_points_of_cell(&run, TOL);
                let b = rows.try_inverse().unwrap() * TWO_PI;
                assert!(want.keys().all(|k| points.iter().any(|(_, l)| l == k)), "{family}");
                for (f, label) in &points {
                    let got = (b * Vector3::from(*f)).norm();
                    assert!((got - want[label]).abs() < 1e-6, "{family} {label}: {got} against {}", want[label]);
                }
            }
            if !matches!(family, "cP" | "hP" | "mP") {
                assert!(special_points_of_cell(&s, TOL).is_empty(), "{family}: the conventional cell has another zone");
            }
        }
    }
}

fn lengths(r: &KPathResult) -> std::collections::BTreeMap<String, f64> {
    r.kpoints.iter().map(|k| (k.label.clone(), Vector3::from(k.coords_cart).norm())).collect()
}

#[test]
fn the_order_of_the_axes_does_not_matter() {
    for (name, points, d) in [("oF", F, [4.0, 5.0, 6.0]), ("oF", F, [3.0, 5.5, 6.0]), ("oI", I, [4.0, 5.0, 6.0]), ("oP", P, [4.0, 5.0, 6.0])] {
        let mut first: Option<(String, _)> = None;
        for o in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            let r = calculate_kpath(&lattice(box_cell(d[o[0]], d[o[1]], d[o[2]]), points), TOL).unwrap();
            let l = lengths(&r);
            match &first {
                None => first = Some((r.lattice_type.clone(), l)),
                Some((t, f)) => {
                    assert_eq!(*t, r.lattice_type, "{name} {o:?}");
                    for (k, v) in f {
                        assert!((l[k] - v).abs() < 1e-6, "{name} {o:?} {k}: {} against {v}", l[k]);
                    }
                }
            }
        }
    }
    // ASE's value for X of the body-centred cell 4, 5, 6.
    let r = calculate_kpath(&lattice(box_cell(4.0, 5.0, 6.0), I), TOL).unwrap();
    assert!((lengths(&r)["X"] - 1.1345).abs() < 1e-4, "|X| = {}", lengths(&r)["X"]);
}

#[test]
fn another_choice_of_c_in_a_centred_monoclinic_cell_changes_nothing() {
    let (a, b, c, be) = (9.0, 4.0, 5.0, 105f64.to_radians());
    let l = [[a, 0.0, 0.0], [0.0, b, 0.0], [c * be.cos(), 0.0, c * be.sin()]];
    let mut other = l;
    for x in 0..3 {
        other[2][x] += l[0][x]; // c + a (a lies in the oblique plane here)
    }
    let (p, q) = (calculate_kpath(&lattice(l, C), TOL).unwrap(), calculate_kpath(&lattice(other, C), TOL).unwrap());
    assert_eq!(p.lattice_type, q.lattice_type);
    let (p, q) = (lengths(&p), lengths(&q));
    for (k, v) in &p {
        assert!((q[k] - v).abs() < 1e-6, "{k}");
    }
}

#[test]
fn an_empty_structure_is_an_error_not_a_panic() {
    let s = lattice(box_cell(4.0, 4.0, 4.0), &[]);
    let quiet = |f: &dyn Fn() -> bool| std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).unwrap_or(false);
    assert!(quiet(&|| cview::physics::analysis::symmetry::analyze(&s, 1e-4).is_err()), "analyze");
    assert!(quiet(&|| calculate_kpath(&s, TOL).is_err()), "k-path");
    assert!(quiet(&|| convert_structure(&s, CellType::Primitive, TOL).is_err()), "conversion");
    assert!(quiet(&|| cview::physics::operations::spacegroup_build::describe(&s, 1e-4).sites.is_empty()), "describe");
    let flat = lattice([[4.0, 0.0, 0.0], [8.0, 0.0, 0.0], [0.0, 0.0, 4.0]], P);
    assert!(quiet(&|| calculate_kpath(&flat, TOL).is_err()), "singular lattice");
}

/// What 2.1 of the plan is about: coordinates off by what a relaxation or
/// five decimals leave. At the old fixed 1e-4 Å the group was lost.
#[test]
fn small_displacements_do_not_hide_the_group_at_the_default_tolerance() {
    use cview::physics::analysis::symmetry::{analyze, looser_group, DEFAULT_TOLERANCE};
    let mut g = Rng(0x2545_F491_4F6C_DD1D);
    // With the second sublattice's place in the cell.
    for (family, number, at) in [
        ("cF", 225, [0.5; 3]),
        ("cP", 221, [0.5; 3]),
        ("tI", 139, [0.0, 0.0, 0.5]),
        ("oI", 71, [0.0, 0.0, 0.5]),
        ("hR", 166, [0.0, 0.0, 0.5]),
    ] {
        let mut s = random_cell(family, &mut g);
        // Two species, so that the second sublattice can move against the first.
        let l = s.lattice;
        let second: Vec<Atom> = s
            .atoms
            .iter()
            .map(|a| Atom { element: "Cl".into(), position: [0, 1, 2].map(|x| a.position[x] + (0..3).map(|k| at[k] * l[k][x]).sum::<f64>()), ..a.clone() })
            .collect();
        s.atoms.extend(second);
        assert_eq!(analyze(&s, 1e-4).unwrap().number, number, "{family} exact");
        for a in &mut s.atoms {
            for x in &mut a.position {
                *x += g.in_range(-1e-3, 1e-3);
            }
        }
        assert_eq!(analyze(&s, DEFAULT_TOLERANCE).unwrap().number, number, "{family} displaced");
        // Lost or not found at all, depending on how the displacements fall.
        let strict = analyze(&s, 1e-4).ok();
        assert!(strict.as_ref().is_none_or(|i| i.number < number), "{family}: 0.001 Å is more than 0.0001 Å");
        let (_, hint) = looser_group(&s, 1e-4, strict.as_ref()).expect("a hint");
        assert_eq!(hint.number, number, "{family} hint");
        // The converted cell is symmetric exactly, and says how far atoms went.
        let c = convert_structure(&s, CellType::Primitive, DEFAULT_TOLERANCE).unwrap();
        assert!(c.largest_shift > 1e-4 && c.largest_shift < 4e-3, "{family}: {}", c.largest_shift);
    }
}
