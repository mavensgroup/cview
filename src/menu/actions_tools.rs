// src/menu/actions_tools.rs

use crate::physics::operations::conversion::{convert_structure, CellType};
use crate::state::AppState;
use crate::ui::dialogs::miller_dlg;
use crate::ui::structure::window::{show_structure_window, StructureTab};
use crate::utils::console;
use gtk4::prelude::*;
use gtk4::{Application, ApplicationWindow, DrawingArea, Notebook};
use std::cell::RefCell;
use std::rc::Rc;

pub fn setup(
    app: &Application,
    window: &ApplicationWindow,
    state: Rc<RefCell<AppState>>,
    notebook: &Notebook,
    _drawing_area: &DrawingArea,
) {
    // --- STRUCTURE WINDOW: Supercell, Basis, Atoms, Atom Instances, Slab ---
    // One window with a tab per tool; each action opens it on its own tab.
    for (name, tab) in [
        ("supercell", StructureTab::Supercell),
        ("basis", StructureTab::Basis),
        ("atoms", StructureTab::Atoms),
        ("atom_instances", StructureTab::Instances),
        ("magnetic_order", StructureTab::Magnetic),
        ("slab", StructureTab::Slab),
    ] {
        let action = gtk4::gio::SimpleAction::new(name, None);
        let win_weak = window.downgrade();
        let state_weak = Rc::downgrade(&state);
        let nb_weak = notebook.downgrade();

        action.connect_activate(move |_, _| {
            if let (Some(win), Some(st), Some(nb)) =
                (win_weak.upgrade(), state_weak.upgrade(), nb_weak.upgrade())
            {
                show_structure_window(&win, st, &nb, tab);
            }
        });
        app.add_action(&action);
    }

    // --- MILLER PLANES ---
    let mil_action = gtk4::gio::SimpleAction::new("miller_planes", None);
    let win_weak_m = window.downgrade();
    let state_weak_m = Rc::downgrade(&state);
    let nb_weak_m = notebook.downgrade();

    mil_action.connect_activate(move |_, _| {
        if let Some(win) = win_weak_m.upgrade() {
            if let Some(st) = state_weak_m.upgrade() {
                if let Some(nb) = nb_weak_m.upgrade() {
                    miller_dlg::show(&win, st, &nb);
                }
            }
        }
    });
    app.add_action(&mil_action);

    // --- TOGGLE CELL VIEW (T on canvas) ---
    let toggle_action = gtk4::gio::SimpleAction::new("toggle_cell_view", None);
    let st_weak_t = Rc::downgrade(&state);
    let nb_weak_t = notebook.downgrade();

    toggle_action.connect_activate(move |_, _| {
        if let Some(st) = st_weak_t.upgrade() {
            if let Some(nb) = nb_weak_t.upgrade() {
                if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                    if let Some(why) = st.borrow().active_tab().not_a_crystal() {
                        console::log_warn(&format!("Primitive/Conventional cell: {why} There is no crystal cell to convert."));
                        return;
                    }
                    let target_type = {
                        let mut state_mut = st.borrow_mut();
                        state_mut.config.load_conventional = !state_mut.config.load_conventional;

                        if state_mut.config.load_conventional {
                            CellType::Conventional
                        } else {
                            CellType::Primitive
                        }
                    };

                    convert_and_update(&st, &da, target_type);
                }
            }
        }
    });

    app.add_action(&toggle_action);
}

// --- HELPER FUNCTION ---
fn convert_and_update(state: &Rc<RefCell<AppState>>, da: &DrawingArea, cell_type: CellType) {
    // Convert the structure as it stands now, so edits made since load
    // (deletions, element swaps, a supercell) survive the toggle. Falls back to
    // the as-loaded cell only if the tab somehow holds no structure.
    // Use shared borrow — we only need to read here.
    let (source, tolerance) = {
        let st = state.borrow();
        let tab = st.active_tab();
        (tab.structure.as_ref().or(tab.original_structure.as_ref()).cloned(), st.config.symmetry_tolerance)
    };

    if let Some(structure) = source {
        match convert_structure(&structure, cell_type, tolerance) {
            Ok(converted) => {
                let view_name = match cell_type {
                    CellType::Primitive => "Primitive",
                    CellType::Conventional => "Conventional",
                };
                let mut st = state.borrow_mut();
                let tab = st.active_tab_mut();
                tab.commit(
                    &format!("Switched to {} cell", view_name),
                    converted.structure,
                    crate::state::Edit::Reindexed,
                );
                if converted.largest_shift > 1e-4 {
                    console::log_info(&format!(
                        "The standard cell is exactly symmetric: atoms moved by up to {:.4} Å (symmetry tolerance {tolerance} Å, set in Analysis > Symmetry)",
                        converted.largest_shift
                    ));
                }

                da.queue_draw();
            }
            Err(e) => {
                console::log_error(&format!("Cell conversion failed: {}", e));
            }
        }
    }
}
