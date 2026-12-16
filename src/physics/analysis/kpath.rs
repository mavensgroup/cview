// src/physics/analysis/kpath.rs
//
// The band path of a structure:
//   1. Symmetry search (analysis::symmetry) → space group, standard cells
//   2. The Setyawan–Curtarolo cell of that lattice, its Bravais type and
//      special points (bravais submodule)
//   3. The points carried to the primitive cell the user will run
//   4. Brillouin zone wireframe (voronoi submodule)
//
// The formulas of Setyawan & Curtarolo (2010) hold for their own choice of
// primitive vectors. The run uses another: the structure's own cell when that
// is primitive, else the one Structure → Toggle Primitive/Conventional gives.
// Two primitive cells differ by an integer matrix Q with P_sc = P · Q, and
// coordinates change as f = Q⁻ᵀ · f_sc.

use super::bravais;
use super::symmetry::SearchCell;
use super::voronoi;
use crate::model::structure::Structure;
use moyo::data::Setting;
use moyo::MoyoDataset;
use nalgebra::{Matrix3, Vector3};

const TWO_PI: f64 = 2.0 * std::f64::consts::PI;

#[derive(Debug, Clone)]
pub struct KPoint {
    pub label: String,
    /// In the basis `KPathResult::rec_lattice`: what a KPOINTS file holds.
    pub coords_frac: [f64; 3],
    /// Å⁻¹, with 2π.
    pub coords_cart: [f64; 3],
}

#[derive(Debug, Clone)]
pub struct KPathResult {
    pub spacegroup_str: String,
    pub number: i32,
    pub lattice_type: String,
    pub kpoints: Vec<KPoint>,
    pub path_segments: Vec<Vec<KPoint>>,
    pub bz_lines: Vec<([f64; 3], [f64; 3])>,
    /// Reciprocal vectors (columns, with 2π) of the cell the fractional
    /// coordinates are for (see `own_cell`).
    pub rec_lattice: Matrix3<f64>,
    /// That cell is the structure's own, which is primitive. When false it is
    /// the standard primitive cell (`convert_structure(.., Primitive)`).
    pub own_cell: bool,
}

/// The band path of `structure`, with the symmetry it has to within
/// `tolerance` (Å).
pub fn calculate_kpath(structure: &Structure, tolerance: f64) -> Result<KPathResult, String> {
    let input = SearchCell::new(structure)?;
    let dataset = input.search(tolerance, Setting::Spglib)?;
    path_of(&input, &dataset)
}

/// The special points in the reciprocal basis of the cell given, which may be
/// any primitive cell of its lattice: first the points themselves, then their
/// images under the symmetry of the crystal. Empty when the cell is not primitive:
/// its zone is another one.
pub fn special_points_of_cell(structure: &Structure, tolerance: f64) -> Vec<([f64; 3], String)> {
    let Ok(input) = SearchCell::new(structure) else { return Vec::new() };
    let Ok(dataset) = input.search(tolerance, Setting::Spglib) else { return Vec::new() };
    let path = match path_of(&input, &dataset) {
        Ok(p) if p.own_cell => p,
        _ => return Vec::new(),
    };
    let mut points: Vec<([f64; 3], String)> = Vec::new();
    for k in &path.kpoints {
        if !points.iter().any(|(_, label)| *label == k.label) {
            points.push((k.coords_frac, k.label.clone()));
        }
    }
    let images: Vec<([f64; 3], String)> = points
        .iter()
        .flat_map(|(f, label)| {
            dataset.operations.iter().map(move |o| {
                // k·x is unchanged when both are rotated: k' = W⁻ᵀ k. All the
                // rotations of a group are its inverses too.
                let w = o.rotation.map(|x| x as f64);
                ((w.transpose() * Vector3::from(*f)).into(), label.clone())
            })
        })
        .collect();
    points.extend(images);
    points
}

fn path_of(input: &SearchCell, dataset: &MoyoDataset) -> Result<KPathResult, String> {
    let number = dataset.number;

    // moyo's `basis` has COLUMNS = lattice vectors.
    let cell = bravais::sc_conventional_cell(number, &dataset.std_cell.lattice.basis);
    let params = bravais::extract_lattice_params(&cell);
    let bravais_type = bravais::classify(number, &params);
    let kdata = bravais::compute_kdata(bravais_type, &params);
    crate::utils::console::log_debug(&format!(
        "[KPATH] space group {number}, {bravais_type:?} ({}): a={:.4}, b={:.4}, c={:.4}, α={:.2}°, β={:.2}°, γ={:.2}°",
        kdata.label,
        params.a,
        params.b,
        params.c,
        params.alpha.to_degrees(),
        params.beta.to_degrees(),
        params.gamma.to_degrees()
    ));

    let singular = || "The standard cell is singular".to_string();
    let standard = dataset.prim_std_cell.lattice.basis;
    // moyo: standard = rotation · input · linear. With |det| = 1 the input
    // cell holds as much as the primitive one: it is primitive itself.
    let linear = dataset.prim_std_linear;
    let own_cell = (linear.determinant().abs() - 1.0).abs() < 1e-3;
    let mut q = standard.try_inverse().ok_or_else(singular)? * cell * bravais::sc_centring(bravais_type);
    let mut primitive = standard;
    if own_cell {
        q = linear * q;
        primitive = input.cell.lattice.basis;
    }
    // Both span the same lattice, so Q is made of integers. If it isn't, the
    // two cells are not of one lattice and any coordinates would be wrong.
    let rounded = q.map(f64::round);
    if (q - rounded).amax() > 0.05 || (rounded.determinant().abs() - 1.0).abs() > 1e-6 {
        return Err(format!("The band path of space group {number} could not be expressed in the primitive cell"));
    }
    let to_primitive = rounded.transpose().try_inverse().ok_or_else(singular)?;
    let rec_lattice = primitive.try_inverse().ok_or_else(singular)?.transpose() * TWO_PI;
    // The zone of the shortest vectors: the same zone, found more surely.
    let rec_sc = (primitive * rounded).try_inverse().ok_or_else(singular)?.transpose() * TWO_PI;

    let point = |label: &String| -> Option<KPoint> {
        let f = to_primitive * Vector3::from(*kdata.special_points.get(label)?);
        Some(KPoint { label: label.clone(), coords_frac: f.into(), coords_cart: (rec_lattice * f).into() })
    };
    let path_segments: Vec<Vec<KPoint>> = kdata.path.iter().map(|s| s.iter().filter_map(point).collect()).collect();

    Ok(KPathResult {
        spacegroup_str: format!("{number} ({})", super::symmetry::spacegroup_symbol(number)),
        number,
        lattice_type: kdata.label,
        kpoints: path_segments.iter().flatten().cloned().collect(),
        path_segments,
        bz_lines: voronoi::compute_bz_wireframe(&rec_sc),
        rec_lattice,
        own_cell,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::structure::{Atom, Structure};

    /// Build a Structure from lattice vectors (rows) and fractional coords.
    fn structure_from_frac(lat: [[f64; 3]; 3], sites: &[(&str, [f64; 3])]) -> Structure {
        let a = Vector3::from(lat[0]);
        let b = Vector3::from(lat[1]);
        let c = Vector3::from(lat[2]);
        Structure {
            lattice: lat,
            atoms: sites
                .iter()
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

    /// Baddeleyite ZrO2, P2_1/c (#14), unique axis b, beta = 99.23 deg.
    /// Sites from Smith & Newkirk (1965); 4e orbit expanded by hand.
    fn zro2_baddeleyite() -> Structure {
        let (a, b, c) = (5.1505, 5.2116, 5.3173);
        let beta = 99.23_f64.to_radians();
        let lat = [
            [a, 0.0, 0.0],
            [0.0, b, 0.0],
            [c * beta.cos(), 0.0, c * beta.sin()],
        ];
        let base: [(&str, [f64; 3]); 3] = [
            ("Zr", [0.2758, 0.0411, 0.2082]),
            ("O", [0.0703, 0.3359, 0.3406]),
            ("O", [0.4423, 0.7549, 0.4789]),
        ];
        let mut sites: Vec<(&str, [f64; 3])> = Vec::new();
        for (e, p) in base {
            let [x, y, z] = p;
            for q in [
                [x, y, z],
                [-x, y + 0.5, -z + 0.5],
                [-x, -y, -z],
                [x, -y + 0.5, z + 0.5],
            ] {
                sites.push((e, [q[0].rem_euclid(1.0), q[1].rem_euclid(1.0), q[2].rem_euclid(1.0)]));
            }
        }
        structure_from_frac(lat, &sites)
    }

    /// Bi2Se3, R-3m (#166), hexagonal axes a = 4.143, c = 28.636.
    /// 3a (Se) + two 6c orbits (Bi z = 0.4008, Se z = 0.2117), R-centred.
    fn bi2se3() -> Structure {
        let (a, c) = (4.143, 28.636);
        let lat = [
            [a, 0.0, 0.0],
            [-a / 2.0, a * 3.0_f64.sqrt() / 2.0, 0.0],
            [0.0, 0.0, c],
        ];
        let r_shifts: [[f64; 3]; 3] = [
            [0.0, 0.0, 0.0],
            [2.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
            [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
        ];
        let mut sites: Vec<(&str, [f64; 3])> = Vec::new();
        let mut push = |e: &'static str, z: f64, pm: bool| {
            for s in &r_shifts {
                for zz in if pm { vec![z, -z] } else { vec![z] } {
                    sites.push((
                        e,
                        [
                            s[0].rem_euclid(1.0),
                            s[1].rem_euclid(1.0),
                            (zz + s[2]).rem_euclid(1.0),
                        ],
                    ));
                }
            }
        };
        push("Se", 0.0, false);
        push("Bi", 0.4008, true);
        push("Se", 0.2117, true);
        structure_from_frac(lat, &sites)
    }

    fn find_kp<'a>(r: &'a KPathResult, label: &str) -> &'a KPoint {
        r.kpoints
            .iter()
            .find(|k| k.label == label)
            .unwrap_or_else(|| panic!("k-point {label} not on path"))
    }

    fn assert_frac(kp: &KPoint, expect: [f64; 3], tol: f64) {
        for i in 0..3 {
            assert!(
                (kp.coords_frac[i] - expect[i]).abs() < tol,
                "{}: frac {:?} != expected {:?}",
                kp.label,
                kp.coords_frac,
                expect
            );
        }
    }

    /// Bi2Se3 (R-3m) must classify as RHL1 with the rhombohedral α ≈ 24.3°,
    /// not RHL2 from the hexagonal cell's 90° angles (KP-1).
    #[test]
    fn test_bi2se3_rhl1() {
        let r = calculate_kpath(&bi2se3(), 1e-4).expect("kpath failed");
        assert_eq!(r.number, 166);
        assert_eq!(r.lattice_type, "RHL1", "Bi2Se3 must be RHL1");

        // α_r = 24.30° → η = (1+4cosα)/(2+4cosα) = 0.8229, ν = 0.75-η/2 = 0.3386
        assert_frac(find_kp(&r, "L"), [0.5, 0.0, 0.0], 1e-6);
        assert_frac(find_kp(&r, "F"), [0.5, 0.5, 0.0], 1e-6);
        assert_frac(find_kp(&r, "Z"), [0.5, 0.5, 0.5], 1e-6);
        assert_frac(find_kp(&r, "P"), [0.8229, 0.3386, 0.3386], 1e-3);
    }

    /// Baddeleyite ZrO2 (P2_1/c) must classify as MCL with non-degenerate
    /// η, ν computed from the oblique angle (KP-3). With the old code
    /// (α = 90° read from the ITA cell) η = ν = 1/2 and H collapses onto C.
    #[test]
    fn test_zro2_baddeleyite_mcl() {
        let r = calculate_kpath(&zro2_baddeleyite(), 1e-4).expect("kpath failed");
        assert_eq!(r.number, 14);
        assert_eq!(r.lattice_type, "MCL", "ZrO2 must be MCL");

        // SC params (b,a,c,180°-β) = (5.2116, 5.1505, 5.3173, 80.77°)
        // → η = (1 - b cosα/c)/(2 sin²α) = 0.4335, ν = 0.5 - η c cosα/b = 0.4282
        let h = find_kp(&r, "H");
        // In SC axes H = (0, η, 1-ν). The primitive cell CView gives is
        // (a, b, c) = (ITA a, b, c) with β = 99.23° obtuse, so SC's b is -a.
        assert_frac(h, [-0.4335, 0.0, 0.5718], 2e-3);
        let c = find_kp(&r, "C");
        let dist: f64 = (0..3)
            .map(|i| (h.coords_frac[i] - c.coords_frac[i]).powi(2))
            .sum::<f64>()
            .sqrt();
        assert!(dist > 0.05, "H must not collapse onto C (got dist {dist:.4})");
    }

    /// Si diamond (Fd-3m): FCC, X at 2π/a — locks the primitive/reciprocal
    /// basis construction (KP-7).
    #[test]
    fn test_si_fcc_kpath() {
        let a = 5.4309;
        let lat = [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]];
        let frac: [[f64; 3]; 8] = [
            [0.0, 0.0, 0.0],
            [0.5, 0.5, 0.0],
            [0.5, 0.0, 0.5],
            [0.0, 0.5, 0.5],
            [0.25, 0.25, 0.25],
            [0.75, 0.75, 0.25],
            [0.75, 0.25, 0.75],
            [0.25, 0.75, 0.75],
        ];
        let sites: Vec<(&str, [f64; 3])> = frac.iter().map(|f| ("Si", *f)).collect();
        let r = calculate_kpath(&structure_from_frac(lat, &sites), 1e-4).expect("kpath failed");
        assert_eq!(r.number, 227);
        assert_eq!(r.lattice_type, "FCC");

        let x = find_kp(&r, "X");
        assert_frac(x, [0.5, 0.0, 0.5], 1e-6);
        let k_norm = Vector3::from(x.coords_cart).norm();
        let expect = 2.0 * std::f64::consts::PI / a;
        assert!(
            (k_norm - expect).abs() < 1e-4,
            "|X| should be 2π/a = {expect:.5}, got {k_norm:.5}"
        );
    }

    /// Mg (P6_3/mmc): HEX, |K| = 4π/(3a) — checks the hexagonal Cartesian
    /// geometry that the old transposed reciprocal basis distorted.
    #[test]
    fn test_mg_hex_kpath() {
        let (a, c) = (3.2094, 5.2108);
        let lat = [
            [a, 0.0, 0.0],
            [-a / 2.0, a * 3.0_f64.sqrt() / 2.0, 0.0],
            [0.0, 0.0, c],
        ];
        let sites: Vec<(&str, [f64; 3])> = vec![
            ("Mg", [1.0 / 3.0, 2.0 / 3.0, 0.25]),
            ("Mg", [2.0 / 3.0, 1.0 / 3.0, 0.75]),
        ];
        let r = calculate_kpath(&structure_from_frac(lat, &sites), 1e-4).expect("kpath failed");
        assert_eq!(r.number, 194);
        assert_eq!(r.lattice_type, "HEX");

        let k = find_kp(&r, "K");
        let k_norm = Vector3::from(k.coords_cart).norm();
        let expect = 4.0 * std::f64::consts::PI / (3.0 * a);
        assert!(
            (k_norm - expect).abs() < 1e-4,
            "|K| should be 4π/3a = {expect:.5}, got {k_norm:.5}"
        );
    }

    /// α-U (Cmcm): ORCC with ζ from a < b (KP-5's C-centred ordering).
    #[test]
    fn test_alpha_u_orcc() {
        let (a, b, c) = (2.854, 5.869, 4.955);
        let lat = [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]];
        let y = 0.1025;
        let sites: Vec<(&str, [f64; 3])> = vec![
            ("U", [0.0, y, 0.25]),
            ("U", [0.0, 1.0 - y, 0.75]),
            ("U", [0.5, y + 0.5, 0.25]),
            ("U", [0.5, 0.5 - y, 0.75]),
        ];
        let r = calculate_kpath(&structure_from_frac(lat, &sites), 1e-4).expect("kpath failed");
        assert_eq!(r.number, 63);
        assert_eq!(r.lattice_type, "ORCC");

        // ζ = (1 + a²/b²)/4 = 0.30911
        assert_frac(find_kp(&r, "X"), [0.30911, 0.30911, 0.0], 2e-3);
    }
}
