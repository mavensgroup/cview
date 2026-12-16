//! Structure files that were once read wrongly. Every file here is written
//! out in the test: what a correct reader must make of it is known exactly.

use cview::io::load_structure;
use cview::model::Structure;
use cview::physics::analysis::symmetry::analyze;
use std::sync::atomic::{AtomicUsize, Ordering};

static N: AtomicUsize = AtomicUsize::new(0);

fn load(name: &str, text: &str) -> std::io::Result<Structure> {
    let dir = std::env::temp_dir().join(format!("cview_si_{}_{}", std::process::id(), N.fetch_add(1, Ordering::Relaxed)));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    let s = load_structure(p.to_str().unwrap());
    let _ = std::fs::remove_dir_all(&dir);
    s
}

fn cif(text: &str) -> Structure {
    load("t.cif", text).expect("the CIF opens")
}

fn group(s: &Structure, tol: f64) -> i32 {
    analyze(s, tol).expect("a space group").number
}

fn volume(s: &Structure) -> f64 {
    let l = s.lattice;
    (l[0][0] * (l[1][1] * l[2][2] - l[1][2] * l[2][1]) - l[0][1] * (l[1][0] * l[2][2] - l[1][2] * l[2][0])
        + l[0][2] * (l[1][0] * l[2][1] - l[1][1] * l[2][0]))
        .abs()
}

fn cell(p: [f64; 6]) -> String {
    format!(
        "_cell_length_a {}\n_cell_length_b {}\n_cell_length_c {}\n_cell_angle_alpha {}\n_cell_angle_beta {}\n_cell_angle_gamma {}\n",
        p[0], p[1], p[2], p[3], p[4], p[5]
    )
}

fn ops(list: &[&str]) -> String {
    let mut s = String::from("loop_\n_symmetry_equiv_pos_as_xyz\n");
    for o in list {
        s.push_str(&format!("'{o}'\n"));
    }
    s
}

const SITES: &str =
    "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n";

const CUBE: [f64; 6] = [4.0, 4.0, 4.0, 90.0, 90.0, 90.0];

// --- POSCAR and CHGCAR ---------------------------------------------------

#[test]
fn poscar_negative_scale_is_the_volume() {
    let head = "Si\n-40.0\n0 2.7 2.7\n2.7 0 2.7\n2.7 2.7 0\nSi\n2\n";
    let s = load("a.vasp", &format!("{head}Direct\n0 0 0\n0.25 0.25 0.25\n")).unwrap();
    assert!((volume(&s) - 40.0).abs() < 1e-9, "volume {}", volume(&s));
    // Cartesian positions take the same (positive) factor as the lattice.
    let f = (40.0f64 / (2.0 * 2.7f64.powi(3))).cbrt();
    let c = load("b.vasp", &format!("{head}Cartesian\n0 0 0\n1.35 1.35 1.35\n")).unwrap();
    for x in c.atoms[1].position {
        assert!((x - 1.35 * f).abs() < 1e-9, "{x}");
    }
}

#[test]
fn chgcar_negative_scale_is_the_volume() {
    let p = std::env::temp_dir().join(format!("cview_si_{}_CHGCAR", std::process::id()));
    std::fs::write(
        &p,
        "Si\n-40.0\n0 2.7 2.7\n2.7 0 2.7\n2.7 2.7 0\nSi\n1\nDirect\n0 0 0\n\n 2 2 2\n 1 1 1 1 1\n 1 1 1\n",
    )
    .unwrap();
    let c = cview::io::chgcar::parse(p.to_str().unwrap()).unwrap();
    let _ = std::fs::remove_file(&p);
    let l = c.lattice;
    let v = l[0][0] * (l[1][1] * l[2][2] - l[1][2] * l[2][1]) - l[0][1] * (l[1][0] * l[2][2] - l[1][2] * l[2][0])
        + l[0][2] * (l[1][0] * l[2][1] - l[1][1] * l[2][0]);
    assert!((v.abs() - 40.0).abs() < 1e-9, "volume {v}");
}

#[test]
fn chgcar_cartesian_positions_are_scaled() {
    let p = std::env::temp_dir().join(format!("cview_si_{}_CHGCAR_cart", std::process::id()));
    std::fs::write(&p, "H\n2.0\n2 0 0\n0 2 0\n0 0 2\nH_h/1a2b\n1\nCartesian\n1 0.5 0\n\n 1 1 1\n 1\n").unwrap();
    let c = cview::io::chgcar::parse(p.to_str().unwrap()).unwrap();
    let _ = std::fs::remove_file(&p);
    assert_eq!(c.atoms[0].element, "H");
    let f = c.atoms[0].frac_coords;
    assert!((f[0] - 0.5).abs() < 1e-12 && (f[1] - 0.25).abs() < 1e-12, "{f:?}");
}

#[test]
fn poscar_with_more_counts_than_species_is_an_error() {
    let text = "x\n1.0\n4 0 0\n0 4 0\n0 0 4\nSi\n1 1\nDirect\n0 0 0\n0.5 0.5 0.5\n";
    let r = std::panic::catch_unwind(|| load("c.vasp", text).map(|s| s.atoms.len()));
    assert!(matches!(r, Ok(Err(_))), "{r:?}");
}

// --- CIF: symmetry expansion ----------------------------------------------

const P63MC: [&str; 12] = [
    "x,y,z", "-y,x-y,z", "-x+y,-x,z", "-x,-y,z+1/2", "y,-x+y,z+1/2", "x-y,x,z+1/2",
    "-y,-x,z", "-x+y,y,z", "x,x-y,z", "y,x,z+1/2", "x-y,-y,z+1/2", "-x,-x+y,z+1/2",
];

fn zno(third: &str, two: &str) -> Structure {
    cif(&format!(
        "data_ZnO\n{}{}{SITES}Zn1 Zn {third} {two} 0\nO1 O {third} {two} 0.3821\n",
        cell([3.2495, 3.2495, 5.2069, 90.0, 90.0, 120.0]),
        ops(&P63MC)
    ))
}

#[test]
fn rounded_thirds_give_one_atom_each() {
    for (a, b) in [("0.333", "0.667"), ("0.3333", "0.6667"), ("0.33333", "0.66667")] {
        let s = zno(a, b);
        assert_eq!(s.atoms.len(), 4, "{a}/{b}");
        assert_eq!(group(&s, 1e-4), 186, "{a}/{b}");
    }
}

#[test]
fn split_sites_of_two_elements_are_both_kept() {
    let s = cif(&format!(
        "data_x\n{}{SITES}Fe1 Fe 0 0 0\nCr1 Cr 0 0 0\nO1 O 0.5 0.5 0.5\n",
        cell(CUBE)
    ));
    assert_eq!(s.atoms.len(), 3);
}

// --- CIF: several blocks ----------------------------------------------------

#[test]
fn the_first_block_with_a_structure_is_the_one_opened() {
    let cscl = format!("data_CsCl\n{}{SITES}Cs1 Cs 0 0 0\nCl1 Cl 0.5 0.5 0.5\n", cell([4.12, 4.12, 4.12, 90.0, 90.0, 90.0]));
    let nacl = format!("data_NaCl\n{}{SITES}Na1 Na 0 0 0\nCl1 Cl 0.5 0.5 0.5\n", cell([5.64, 5.64, 5.64, 90.0, 90.0, 90.0]));
    let text = "data_global\n_publ_section_title\n;\nTwo salts\n_cell_length_a 1\n;\n";
    for t in [format!("{cscl}{nacl}"), format!("{text}{cscl}{nacl}")] {
        let s = cif(&t);
        let els: Vec<_> = s.atoms.iter().map(|a| a.element.as_str()).collect();
        assert_eq!(els, ["Cs", "Cl"]);
        assert!((s.lattice[0][0] - 4.12).abs() < 1e-9);
    }
}

// --- CIF: a symbol and no operations ----------------------------------------

#[test]
fn operations_come_from_the_symbol_when_the_file_has_none() {
    let c = cell([5.43, 5.43, 5.43, 90.0, 90.0, 90.0]);
    let s = cif(&format!("data_Si\n{c}_symmetry_space_group_name_H-M 'F d -3 m :1'\n{SITES}Si1 Si 0 0 0\n"));
    assert_eq!((s.atoms.len(), group(&s, 1e-4)), (8, 227));
    let s = cif(&format!(
        "data_NaCl\n{c}_symmetry_space_group_name_H-M 'F m -3 m'\n{SITES}Na1 Na 0 0 0\nCl1 Cl 0.5 0.5 0.5\n"
    ));
    assert_eq!((s.atoms.len(), group(&s, 1e-4)), (8, 225));
}

#[test]
fn a_symbol_that_does_not_fit_the_cell_adds_no_atoms() {
    // An I-centred cubic group named over a rhombohedral cell with every
    // atom listed, as a supercell generator writes it.
    let s = cif(&format!(
        "data_x\n{}_symmetry_space_group_name_H-M 'I -4 3 m'\n{SITES}Cu1 Cu 0 0 0\nZn1 Zn 0.4 0.4 0.4\nZn2 Zn 0.1 0.2 0.3\n",
        cell([7.6, 7.6, 7.6, 109.4712, 109.4712, 109.4712])
    ));
    assert_eq!(s.atoms.len(), 3);
}

#[test]
fn p1_file_is_unchanged() {
    let s = cif(&format!(
        "data_x\n{}_symmetry_space_group_name_H-M 'P 1'\n{SITES}Cu1 Cu 0 0 0\nZn1 Zn 0.4 0.4 0.4\n",
        cell(CUBE)
    ));
    assert_eq!(s.atoms.len(), 2);
}

// --- CIF: R centring ----------------------------------------------------------

const R3M_R: [&str; 12] = [
    "x,y,z", "z,x,y", "y,z,x", "-y,-x,-z", "-x,-z,-y", "-z,-y,-x",
    "-x,-y,-z", "-z,-x,-y", "-y,-z,-x", "y,x,z", "x,z,y", "z,y,x",
];

const R3M_H: [&str; 12] = [
    "x,y,z", "-y,x-y,z", "-x+y,-x,z", "y,x,-z", "x-y,-y,-z", "-x,-x+y,-z",
    "-x,-y,-z", "y,-x+y,-z", "x-y,x,-z", "-y,-x,z", "-x+y,y,z", "x,x-y,z",
];

#[test]
fn rhombohedral_axes_are_not_centred_again() {
    let r = [4.131, 4.131, 4.131, 54.10, 54.10, 54.10];
    for hm in ["R -3 m :R", "R -3 m"] {
        let s = cif(&format!(
            "data_As\n{}_symmetry_space_group_name_H-M '{hm}'\n{}{SITES}As1 As 0.2276 0.2276 0.2276\n",
            cell(r),
            ops(&R3M_R)
        ));
        assert_eq!((s.atoms.len(), group(&s, 1e-4)), (2, 166), "{hm}");
    }
    // Hexagonal axes, with the centring left to the symbol.
    let al = 54.10f64.to_radians();
    let a = 2.0 * 4.131 * (al / 2.0).sin();
    let c = 4.131 * (3.0 * (1.0 + 2.0 * al.cos())).sqrt();
    let s = cif(&format!(
        "data_As\n{}_symmetry_space_group_name_H-M 'R -3 m'\n{}{SITES}As1 As 0 0 0.2276\n",
        cell([a, a, c, 90.0, 90.0, 120.0]),
        ops(&R3M_H)
    ));
    assert_eq!((s.atoms.len(), group(&s, 1e-4)), (6, 166));
}

// --- CIF: how the text is laid out -----------------------------------------

fn two_atoms(body: &str) {
    let s = cif(&format!("data_x\n{}{body}", cell(CUBE)));
    let got: Vec<_> = s.atoms.iter().map(|a| (a.element.as_str(), a.position)).collect();
    assert_eq!(got.len(), 2, "{got:?}");
    assert_eq!(got[0].0, "Cs");
    assert_eq!(got[1].0, "Cl");
    for (g, w) in got[1].1.iter().zip([2.0, 2.0, 1.0]) {
        assert!((g - w).abs() < 1e-9, "{got:?}");
    }
}

#[test]
fn a_row_wrapped_over_two_lines() {
    two_atoms(&format!("{SITES}Cs1 Cs 0\n 0 0\nCl1 Cl\n0.5 0.5 0.25\n"));
}

#[test]
fn a_quoted_label_with_a_space() {
    two_atoms(&format!("{SITES}'Cs 1' Cs 0 0 0\n\"Cl 1\" Cl 0.5 0.5 0.25\n"));
}

#[test]
fn a_tag_after_the_loop_with_its_value_on_the_next_line() {
    two_atoms(&format!("{SITES}Cs1 Cs 0 0 0\nCl1 Cl 0.5 0.5 0.25\n_refine_special_details\n'a b c d e'\n"));
}

#[test]
fn a_site_without_coordinates_is_left_out() {
    two_atoms(&format!("{SITES}Cs1 Cs 0 0 0\nCl1 Cl 0.5 0.5 0.25\nH1 H ? ? ?\nH2 H . . .\n"));
}

#[test]
fn tags_are_not_case_sensitive() {
    let body = format!("data_x\n{}{SITES}Cs1 Cs 0 0 0\nCl1 Cl 0.5 0.5 0.25\n", cell(CUBE));
    let s = cif(&body.replace("_cell_length", "_Cell_Length").replace("_atom_site", "_Atom_Site").replace("loop_", "LOOP_"));
    assert_eq!(s.atoms.len(), 2);
}

#[test]
fn comments_and_hashes_inside_values() {
    two_atoms(&format!("{SITES}Cs#1 Cs 0 0 0 # the corner\n# a line\nCl1 Cl 0.5 0.5 0.25\n"));
}

#[test]
fn a_file_without_atoms_is_an_error() {
    assert!(load("e.cif", &format!("data_x\n{}", cell(CUBE))).is_err());
    assert!(load("f.cif", "").is_err());
}

#[test]
fn a_long_text_block_is_skipped_quickly() {
    let mut t = format!("data_x\n{}_shelx_hkl_file\n;\n", cell(CUBE));
    for i in 0..300_000 {
        t.push_str(&format!("   {}   1   2  123.45    1.23   1\n", i % 50));
    }
    t.push_str(&format!(";\n{SITES}Cs1 Cs 0 0 0\nCl1 Cl 0.5 0.5 0.25\n"));
    let start = std::time::Instant::now();
    assert_eq!(cif(&t).atoms.len(), 2);
    assert!(start.elapsed().as_secs_f64() < 2.0, "{:?}", start.elapsed());
}

// --- Counts that cannot be true ----------------------------------------------

/// A count in a damaged file must give an error. It used to be allocated at
/// once, which ends the program: then this test binary dies too.
#[test]
fn an_impossible_count_is_an_error() {
    let n = 99_999_999_999u64;
    let dump = format!("ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp pp\n0 5\n0 5\n0 5\nITEM: ATOMS id type x y z\n1 1 0 0 0\n");
    assert!(load("a.lammpstrj", &dump).is_err());
    let poscar = format!("x\n1.0\n4 0 0\n0 4 0\n0 0 4\nSi\n{n}\nDirect\n0 0 0\n");
    assert!(load("a.vasp", &poscar).is_err());
    // An XYZ is read as far as it goes.
    let _ = load("a.xyz", &format!("{n}\nx\nH 0 0 0\n"));
    let path = |name: &str, text: &str| {
        let p = std::env::temp_dir().join(format!("cview_si_{}_{name}", std::process::id()));
        std::fs::write(&p, text).unwrap();
        p
    };
    let head = "x\n1.0\n4 0 0\n0 4 0\n0 0 4\nSi\n";
    for (name, text) in [
        ("CHGCAR_n", format!("{head}{n}\nDirect\n0 0 0\n")),
        ("CHGCAR_g", format!("{head}1\nDirect\n0 0 0\n\n 99999 99999 99999\n 1 1\n")),
        ("CHGCAR_o", format!("{head}1\nDirect\n0 0 0\n\n 9999999999 9999999999 9999999999\n 1 1\n")),
    ] {
        let p = path(name, &text);
        assert!(cview::io::chgcar::parse(p.to_str().unwrap()).is_err(), "{name}");
        let _ = std::fs::remove_file(&p);
    }
    for (name, text) in [
        ("a.cube", format!("a\nb\n{n} 0 0 0\n10 1 0 0\n10 0 1 0\n10 0 0 1\n1 0 0 0 0\n")),
        ("b.cube", "a\nb\n1 0 0 0\n99999 1 0 0\n99999 0 1 0\n99999 0 0 1\n1 0 0 0 0\n1 1\n".to_string()),
        ("c.cube", "a\nb\n1 0 0 0\n9999999999 1 0 0\n9999999999 0 1 0\n9999999999 0 0 1\n1 0 0 0 0\n1 1\n".to_string()),
        (
            "d.xsf",
            "CRYSTAL\nPRIMVEC\n4 0 0\n0 4 0\n0 0 4\nBEGIN_BLOCK_DATAGRID_3D\nx\nBEGIN_DATAGRID_3D_x\n99999 99999 99999\n0 0 0\n4 0 0\n0 4 0\n0 0 4\n1 1\nEND_DATAGRID_3D\n"
                .to_string(),
        ),
    ] {
        let p = path(name, &text);
        let r = if name.ends_with("xsf") { cview::io::volumetric::parse_xsf(p.to_str().unwrap()) } else { cview::io::volumetric::parse_cube(p.to_str().unwrap()) };
        assert!(r.is_err(), "{name}");
        let _ = std::fs::remove_file(&p);
    }
    let doscar = "1 1 1 0\n1 1 1 1 1\n1\nCAR\nx\n 10 -10 99999999999 0 1\n 1 1 1\n";
    assert!(cview::io::doscar::parse_str(doscar, None, false).is_err());
    let never = || false;
    for (name, text) in [
        ("EIGENVAL", format!("1 1 1 1\n1 1 1 1 1\n1\nCAR\nx\n 4 {n} {n}\n\n 0 0 0 1\n 1 1.0 1.0\n")),
        ("PROCAR", format!("PROCAR lm decomposed\n# of k-points: {n}  # of bands: {n}  # of ions: {n}\n\n k-point 1 : 0 0 0 weight = 1\n")),
    ] {
        let p = path(name, &text);
        assert!(cview::io::eigenval::parse_cancellable(p.to_str().unwrap(), None, &never).is_err(), "{name}");
        let _ = std::fs::remove_file(&p);
    }
    let p = path("si.bands", &format!(" &plot nbnd={n}, nks={n} /\n 0 0 0\n 1.0 2.0\n"));
    assert!(cview::io::qe_bands::parse_cancellable(p.to_str().unwrap(), None, &never).is_err());
    let _ = std::fs::remove_file(&p);
}
