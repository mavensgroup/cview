// src/menu/actions_tools.rs

use crate::model::Structure;
use crate::physics::analysis::symmetry::QUICK_SEARCH_ATOMS;
use crate::physics::operations::conversion::{convert_structure, CellType};
use crate::state::AppState;
use crate::ui::dialogs::miller_dlg;
use crate::ui::structure::window::{show_structure_window, StructureTab};
use crate::utils::console;
use crate::utils::task::{self, JobHandle};
use gtk4::prelude::*;
use gtk4::{Application, ApplicationWindow, DrawingArea, Notebook};
use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;
use std::sync::Arc;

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

    let running: Conversions = Rc::default();
    toggle_action.connect_activate(move |_, _| {
        let (Some(st), Some(nb)) = (st_weak_t.upgrade(), nb_weak_t.upgrade()) else { return };
        let Some(da) = crate::ui::get_active_drawing_area(&nb) else { return };
        if let Some(why) = st.borrow().active_tab().not_a_crystal() {
            console::log_warn(&format!("Primitive/Conventional cell: {why} There is no crystal cell to convert."));
            return;
        }
        toggle_cell(&st, &da, &running);
    });

    app.add_action(&toggle_action);
}

/// A conversion being worked out: the structure it is for, and its job.
type Conversions = Rc<RefCell<HashMap<u64, (Arc<Structure>, JobHandle)>>>;

/// Switch the active tab to its other standard cell. The symmetry search
/// behind it grows steeply with the atom count (minutes on a large supercell)
/// and cannot be stopped, so it runs on a worker and the result is used only
/// if the tab still holds the structure it was made from.
fn toggle_cell(state: &Rc<RefCell<AppState>>, da: &DrawingArea, running: &Conversions) {
    // Convert the structure as it stands now, so edits made since load
    // (deletions, element swaps, a supercell) survive the toggle.
    let (id, source, tolerance, conventional) = {
        let st = state.borrow();
        let tab = st.active_tab();
        let Some(s) = tab.structure.clone() else { return };
        (tab.id, Arc::new(s), st.config.symmetry_tolerance, !st.config.load_conventional)
    };
    if running.borrow().get(&id).is_some_and(|(s, _)| *s == source) {
        console::log_info("Primitive/Conventional cell: still looking for the symmetry of this structure.");
        return;
    }
    let n = source.atoms.len();
    if n > QUICK_SEARCH_ATOMS {
        console::log_info(&format!(
            "Primitive/Conventional cell: looking for the symmetry of {n} atoms. This can take minutes; you can keep working."
        ));
    }
    let (cell_type, view_name) =
        if conventional { (CellType::Conventional, "Conventional") } else { (CellType::Primitive, "Primitive") };

    let (weak_state, weak_da, done) = (Rc::downgrade(state), da.downgrade(), running.clone());
    let (input, expected) = (source.clone(), source.clone());
    let job = task::spawn(
        move |_| {
            // An unexpected panic must still arrive: until the result does,
            // this tab counts as busy.
            let run = || convert_structure(&input, cell_type, tolerance);
            Some(
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(run))
                    .unwrap_or_else(|p| Err(format!("internal error ({})", task::panic_message(p.as_ref())))),
            )
        },
        move |result| {
            done.borrow_mut().remove(&id);
            let Some(state) = weak_state.upgrade() else { return };
            let converted = match result {
                Ok(c) => c,
                Err(e) => return console::log_error(&format!("Cell conversion failed: {e}")),
            };
            let mut st = state.borrow_mut();
            let Some(tab) = st.tab_unchanged(id, &expected) else {
                return console::log_info(&format!(
                    "{view_name} cell not applied: the structure was changed or closed while its symmetry was being found."
                ));
            };
            tab.commit(
                &format!("Switched to {view_name} cell"),
                converted.structure,
                crate::state::Edit::Reindexed,
            );
            st.config.load_conventional = conventional;
            if converted.largest_shift > 1e-4 {
                console::log_info(&format!(
                    "The standard cell is exactly symmetric: atoms moved by up to {:.4} Å (symmetry tolerance {tolerance} Å, set in Analysis > Symmetry)",
                    converted.largest_shift
                ));
            }
            drop(st);
            if let Some(da) = weak_da.upgrade() {
                da.queue_draw();
            }
        },
    );
    running.borrow_mut().insert(id, (source, job));
}
