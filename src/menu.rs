// src/menu.rs

use crate::panels::sidebar::SidebarHandles;
use crate::state::AppState;
use gtk4::prelude::*;
use gtk4::{Application, ApplicationWindow, DrawingArea, Notebook};

use std::cell::RefCell;
use std::rc::Rc;

pub mod actions_analysis;
pub mod actions_file;
pub mod actions_help;
pub mod actions_tools;
pub mod actions_trajectory;
pub mod actions_view;

pub fn build_menu_and_actions(
    app: &Application,
    window: &ApplicationWindow,
    state: Rc<RefCell<AppState>>,
    notebook: &Notebook,
    drawing_area: &DrawingArea,
    atom_list_box: &gtk4::Box,
    sidebar_handles: Rc<SidebarHandles>,
) -> gtk4::Box {
    // --- 1. REGISTER ACTIONS ---
    actions_file::setup(
        app,
        window,
        state.clone(),
        notebook,
        drawing_area,
        atom_list_box,
        sidebar_handles.clone(),
    );
    actions_view::setup(
        app,
        window,
        state.clone(),
        notebook,
        drawing_area,
        atom_list_box,
        sidebar_handles,
    );
    actions_tools::setup(app, window, state.clone(), notebook, drawing_area);
    actions_analysis::setup(app, window, state.clone(), notebook);
    actions_help::setup(app, window);
    actions_trajectory::setup(app, window, state.clone(), notebook);

    // --- 2. KEYBOARD SHORTCUTS ---
    app.set_accels_for_action("app.open", &["<Primary>o"]);
    app.set_accels_for_action("app.new_spacegroup", &["<Primary>n"]);
    app.set_accels_for_action("app.save_as", &["<Primary><Shift>s"]);
    app.set_accels_for_action("app.export", &["<Primary>e"]);
    app.set_accels_for_action("app.preferences", &["<Primary>comma"]);
    app.set_accels_for_action("app.undo", &["<Primary>z"]);
    app.set_accels_for_action("app.redo", &["<Primary><Shift>z", "<Primary>y"]);
    app.set_accels_for_action("app.quit", &["<Primary>q"]);
    app.set_accels_for_action("app.view_reset", &["<Primary>r"]);
    app.set_accels_for_action("app.toggle_bonds", &["<Primary>b"]);
    app.set_accels_for_action("app.toggle_boundaries", &["<Primary><Shift>b"]);
    app.set_accels_for_action("app.toggle_interstitial_sites", &["<Primary>i"]);
    app.set_accels_for_action("app.supercell", &["<Primary><Shift>c"]);
    app.set_accels_for_action("app.miller_planes", &["<Primary>m"]);
    app.set_accels_for_action("app.trajectory_player", &["<Primary><Shift>p"]);

    // --- 3. BUILD VISUAL MENU BAR ---
    let menu_bar = gtk4::Box::new(gtk4::Orientation::Horizontal, 0);
    let root_model = gtk4::gio::Menu::new();

    // --- FILE MENU ---
    let file_menu = gtk4::gio::Menu::new();
    file_menu.append(Some("Open..."), Some("app.open"));
    file_menu.append(Some("Load LAMMPS Topology..."), Some("app.load_topology"));
    file_menu.append(Some("New from Space Group..."), Some("app.new_spacegroup"));
    file_menu.append(Some("Save Structure As..."), Some("app.save_as"));
    file_menu.append(Some("Export Image/PDF..."), Some("app.export"));
    file_menu.append(Some("Preferences..."), Some("app.preferences"));
    file_menu.append(Some("Quit"), Some("app.quit"));
    root_model.append_submenu(Some("File"), &file_menu);

    // --- EDIT MENU ---
    let edit_menu = gtk4::gio::Menu::new();
    let edit_history = gtk4::gio::Menu::new();
    edit_history.append(Some("Undo"), Some("app.undo"));
    edit_history.append(Some("Redo"), Some("app.redo"));
    edit_menu.append_section(None, &edit_history);
    // These keys live on the canvas key controller, not app accelerators (so
    // text fields keep Delete and Ctrl+A); "accel" only displays them.
    let edit_select = gtk4::gio::Menu::new();
    for (label, action, accel) in [
        ("Select All", "app.select_all", "<Primary>a"),
        ("Clear Selection", "app.clear_selection", "Escape"),
        ("Delete Selected", "app.delete_selected", "Delete"),
    ] {
        let item = gtk4::gio::MenuItem::new(Some(label), Some(action));
        item.set_attribute_value("accel", Some(&accel.to_variant()));
        edit_select.append_item(&item);
    }
    edit_menu.append_section(None, &edit_select);
    let edit_atoms = gtk4::gio::Menu::new();
    edit_atoms.append(Some("Add, Move or Replace Atoms..."), Some("app.atoms"));
    edit_menu.append_section(None, &edit_atoms);
    root_model.append_submenu(Some("Edit"), &edit_menu);

    // --- VIEW MENU ---
    let view_menu = gtk4::gio::Menu::new();
    view_menu.append(Some("Restore View"), Some("app.view_reset"));

    let view_along_submenu = gtk4::gio::Menu::new();
    view_along_submenu.append(Some("Along a-axis (X)"), Some("app.view_along_a"));
    view_along_submenu.append(Some("Along b-axis (Y)"), Some("app.view_along_b"));
    view_along_submenu.append(Some("Along c-axis (Z)"), Some("app.view_along_c"));
    view_menu.append_submenu(Some("View Along"), &view_along_submenu);

    view_menu.append(Some("Show Bonds"), Some("app.toggle_bonds"));
    view_menu.append(Some("Bond Rules..."), Some("app.bond_rules"));
    view_menu.append(
        Some("Show Interstitial Sites"),
        Some("app.toggle_interstitial_sites"),
    );
    view_menu.append(Some("Hide Symmetric Basis"), Some("app.toggle_boundaries"));
    view_menu.append(Some("Miller Indices..."), Some("app.miller_planes"));
    root_model.append_submenu(Some("View"), &view_menu);

    // --- STRUCTURE MENU (operations that change the structure) ---
    let structure_menu = gtk4::gio::Menu::new();
    structure_menu.append(Some("Space Group & Sites..."), Some("app.edit_spacegroup"));
    structure_menu.append(Some("Supercell..."), Some("app.supercell"));
    structure_menu.append(Some("Basis..."), Some("app.basis"));
    structure_menu.append(Some("Atoms..."), Some("app.atoms"));
    structure_menu.append(Some("Atom Instances..."), Some("app.atom_instances"));
    structure_menu.append(Some("Magnetic Moments..."), Some("app.magnetic_order"));
    structure_menu.append(Some("Slab..."), Some("app.slab"));
    let structure_cell = gtk4::gio::Menu::new();
    structure_cell.append(
        Some("Toggle Primitive/Conventional"),
        Some("app.toggle_cell_view"),
    );
    structure_menu.append_section(None, &structure_cell);
    // Relaxation and MD files: every frame, played on the GPU.
    let structure_traj = gtk4::gio::Menu::new();
    structure_traj.append(Some("Trajectory Player..."), Some("app.trajectory_player"));
    structure_menu.append_section(None, &structure_traj);
    root_model.append_submenu(Some("Structure"), &structure_menu);

    // --- ANALYSIS MENU (read-only; each entry opens its own tab) ---
    let analysis_menu = gtk4::gio::Menu::new();
    analysis_menu.append(Some("Symmetry..."), Some("app.analysis_symmetry"));
    analysis_menu.append(Some("Diffraction (XRD)..."), Some("app.analysis_xrd"));
    analysis_menu.append(Some("Band Path..."), Some("app.analysis_kpath"));
    analysis_menu.append(Some("Void Analysis..."), Some("app.analysis_voids"));
    root_model.append_submenu(Some("Analysis"), &analysis_menu);

    // --- POST-PROCESS MENU ---
    // Analysis works from the structure alone; Post-process reads what a
    // DFT run wrote (volumetric data, and later DOS, bands, spectral
    // functions). Labelled sections, not submenus: each group is short, and
    // GTK shows a section's label as a header.
    let post_menu = gtk4::gio::Menu::new();
    let post_volumetric = gtk4::gio::Menu::new();
    post_volumetric.append(Some("Charge Density..."), Some("app.open_chgcar"));
    post_menu.append_section(Some("Volumetric"), &post_volumetric);
    let post_electronic = gtk4::gio::Menu::new();
    post_electronic.append(Some("Density of States..."), Some("app.open_dos"));
    post_electronic.append(Some("Band Structure..."), Some("app.open_bands"));
    post_electronic.append(Some("Bloch Spectral Function..."), Some("app.open_bsf"));
    post_electronic.append(Some("Fermi Surface..."), Some("app.open_fermi"));
    post_menu.append_section(Some("Electronic"), &post_electronic);
    root_model.append_submenu(Some("Post-process"), &post_menu);

    // --- HELP MENU ---
    let help_menu = gtk4::gio::Menu::new();
    help_menu.append(Some("Controls & Shortcuts"), Some("app.help_controls"));
    help_menu.append(Some("Manual"), Some("app.help_manual"));
    help_menu.append(Some("About"), Some("app.help_about"));
    root_model.append_submenu(Some("Help"), &help_menu);

    let popover_bar = gtk4::PopoverMenuBar::from_model(Some(&root_model));
    menu_bar.append(&popover_bar);

    menu_bar
}
