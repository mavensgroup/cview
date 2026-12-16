//! Deleting every atom must leave the app running: a panic inside a GTK
//! callback ends it, with every open tab. Everything that can be run on the
//! structure is run on what is left.

use cview::config::Config;
use cview::model::{Atom, Structure};
use cview::physics::analysis::{kpath, symmetry, voids, xrd};
use cview::physics::operations::{basis, conversion, slab, spacegroup_build, supercell};
use cview::rendering::export;
use cview::state::{AppState, Edit, TabState};
use std::cell::RefCell;
use std::rc::Rc;

#[test]
fn every_tool_runs_after_deleting_all_atoms() {
    let atom = |i: usize, el: &str, p: f64| Atom {
        element: el.into(),
        position: [p; 3],
        original_index: i,
        oxidation: None,
        occupancy: 1.0,
        magmom: None,
    };
    let full = Structure {
        lattice: [[4.1, 0.0, 0.0], [0.0, 4.1, 0.0], [0.0, 0.0, 4.1]],
        atoms: vec![atom(0, "Cs", 0.0), atom(1, "Cl", 2.05)],
        formula: "CsCl".into(),
        is_periodic: true,
    };
    let empty = basis::remove_selection(&full, &[0, 1]);
    assert!(empty.atoms.is_empty());

    let tol = symmetry::DEFAULT_TOLERANCE;
    assert!(symmetry::analyze(&empty, tol).is_err());
    assert!(symmetry::looser_group(&empty, tol, None).is_none());
    assert!(kpath::calculate_kpath(&empty, tol).is_err());
    for cell in [conversion::CellType::Primitive, conversion::CellType::Conventional] {
        assert!(conversion::convert_structure(&empty, cell, tol).is_err());
    }
    spacegroup_build::describe(&empty, tol);
    let _ = voids::calculate_voids(&empty, voids::VoidConfig::default());
    xrd::calculate_pattern(&empty, &xrd::XRDSettings::default());
    let _ = slab::generate_slab(&empty, 1, 1, 0, 2, 10.0);
    assert!(supercell::transform(&empty, [[2, 0, 0], [0, 2, 0], [0, 0, 2]]).atoms.is_empty());

    // The main view (same drawing code as the export), and bond valences.
    let config = Config::default();
    let mut tab = TabState::new(&config);
    tab.commit("load", full, Edit::Reindexed);
    tab.commit("delete", empty, Edit::Reindexed);
    assert!(tab.get_bvs_values().is_empty());
    let state = Rc::new(RefCell::new(AppState { load_jobs: vec![], tabs: vec![tab], active_tab_index: 0, config }));
    let png = std::env::temp_dir().join(format!("cview_no_atoms_{}.png", std::process::id()));
    export::export_png(state.clone(), 300.0, 300.0, png.to_str().unwrap());
    assert!(png.exists());
    let _ = std::fs::remove_file(&png);
    state.borrow_mut().select_atoms(&[0]);
}
