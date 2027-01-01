// src/ui/interactions.rs

use crate::panels::sidebar::SidebarHandles;
use crate::rendering::occupancy::PartialSites;
use crate::rendering::scene;
use crate::state::{AppState, SelectedAtom};
use crate::utils::{console, report};
use gtk4::gdk;
use gtk4::glib;
use gtk4::{self as gtk, prelude::*};
use gtk4::{
    ApplicationWindow, EventControllerKey, EventControllerScroll, EventControllerScrollFlags,
    GestureClick, GestureDrag, PropagationPhase,
};
use std::cell::RefCell;
use std::rc::Rc;

/// Mouse-drag rotation sensitivity in degrees per pixel. Tuned to feel close to
/// VESTA — a swipe across the canvas gives a meaningful spin without overshooting.
const DRAG_ROTATE_DEG_PER_PX: f64 = 0.4;

/// A Ctrl+press on an atom is a click until the pointer has gone this far
/// (px): a shaky hand must not move atoms.
const DRAG_THRESHOLD_PX: f64 = 4.0;

pub fn setup_interactions(
    window: &ApplicationWindow,
    state: Rc<RefCell<AppState>>,
    drawing_area: &gtk::DrawingArea,
    sidebar_handles: Rc<SidebarHandles>,
) {
    // 1. KEYBOARD CONTROLLER
    let key_controller = EventControllerKey::new();
    let s = state.clone();
    let da = drawing_area.clone();

    key_controller.connect_key_pressed(move |_, keyval, _keycode, state_flags| {
        let mut st = s.borrow_mut();

        // A. Shift Key
        if keyval == gdk::Key::Shift_L || keyval == gdk::Key::Shift_R {
            st.active_tab_mut().interaction.is_shift_pressed = true;
            return glib::Propagation::Proceed;
        }

        // B. Selection keys, shared with the Edit menu entries. Handled here,
        // after any focused text field, rather than as app accelerators.
        if keyval == gdk::Key::Escape {
            // First of all Esc calls off a move in progress.
            if let Some(d) = st.active_tab_mut().interaction.atom_drag.as_mut().filter(|d| !d.cancelled) {
                d.cancelled = true;
                drop(st);
                da.queue_draw();
                return glib::Propagation::Stop;
            }
        }
        let edit_action = match keyval {
            gdk::Key::Delete => Some("app.delete_selected"),
            gdk::Key::Escape => Some("app.clear_selection"),
            gdk::Key::a | gdk::Key::A
                if state_flags.contains(gdk::ModifierType::CONTROL_MASK)
                    && !state_flags.contains(gdk::ModifierType::SHIFT_MASK) =>
            {
                Some("app.select_all")
            }
            _ => None,
        };
        if let Some(action) = edit_action {
            // The action borrows state itself.
            drop(st);
            let _ = da.activate_action(action, None);
            return glib::Propagation::Stop;
        }

        // C. Toggle Primitive/Conventional cell (plain T, no modifiers)
        let mods = gdk::ModifierType::CONTROL_MASK
            | gdk::ModifierType::ALT_MASK
            | gdk::ModifierType::SUPER_MASK
            | gdk::ModifierType::SHIFT_MASK;
        if (keyval == gdk::Key::t || keyval == gdk::Key::T) && !state_flags.intersects(mods) {
            // Release our borrow first: the action borrows state itself.
            drop(st);
            let _ = da.activate_action("app.toggle_cell_view", None);
            return glib::Propagation::Stop;
        }

        glib::Propagation::Proceed
    });

    let s = state.clone();
    key_controller.connect_key_released(move |_, keyval, _, _| {
        if keyval == gdk::Key::Shift_L || keyval == gdk::Key::Shift_R {
            s.borrow_mut().active_tab_mut().interaction.is_shift_pressed = false;
        }
    });
    window.add_controller(key_controller);

    // 2. MOUSE DRAG
    let drag = GestureDrag::new();
    let s = state.clone();
    drag.connect_drag_begin(move |gesture, x, y| {
        let mut st = s.borrow_mut();
        let tab = st.active_tab_mut();
        tab.interaction.drag_prev_offset = (0.0, 0.0);
        if tab.interaction.is_shift_pressed {
            tab.interaction.selection_box = Some(((x, y), (x, y)));
        } else if ctrl_held(gesture) {
            let widget = gesture.widget();
            let (_, bounds, hit) = pick(&st, x, y, widget.width() as f64, widget.height() as f64);
            if let Some(atom) = hit {
                st.begin_atom_drag(atom, bounds);
            }
        }
    });

    let s = state.clone();
    let da = drawing_area.clone();
    let handles_drag = sidebar_handles.clone();
    drag.connect_drag_update(move |_, x, y| {
        let mut st = s.borrow_mut();
        let tab = st.active_tab_mut();

        if let Some(d) = &tab.interaction.atom_drag {
            let started = d.delta != [0.0; 3] || x.hypot(y) > DRAG_THRESHOLD_PX;
            if started && !d.cancelled {
                // Cells of a magnetization mesh are a grid, not atoms.
                if tab.structure.as_ref().is_some_and(|s| s.is_ovf_mesh()) {
                    if let Some(d) = &mut tab.interaction.atom_drag {
                        d.cancelled = true;
                    }
                    console::log_warn("The cells of a magnetization mesh cannot be moved.");
                    return;
                }
                st.drag_atoms_to(x, y);
                drop(st);
                da.set_cursor_from_name(Some("grabbing"));
                da.queue_draw();
            }
        } else if tab.interaction.is_shift_pressed {
            if let Some((start, _)) = tab.interaction.selection_box {
                let current_x = start.0 + x;
                let current_y = start.1 + y;
                tab.interaction.selection_box = Some((start, (current_x, current_y)));
                da.queue_draw();
            }
        } else {
            // GestureDrag delivers cumulative offset since drag-begin, so we
            // diff against the previous frame to get a per-frame delta and feed
            // that into the trackball. Without diffing, each frame would re-add
            // the entire offset and rotation would explode.
            let (prev_dx, prev_dy) = tab.interaction.drag_prev_offset;
            let dx = x - prev_dx;
            let dy = y - prev_dy;
            tab.interaction.drag_prev_offset = (x, y);

            tab.view
                .apply_screen_rotation_deg(dx * DRAG_ROTATE_DEG_PER_PX, dy * DRAG_ROTATE_DEG_PER_PX);
            handles_drag.sync_from_view(&st.active_tab().view);
            da.queue_draw();
        }
    });

    let s = state.clone();
    let da = drawing_area.clone();

    drag.connect_drag_end(move |_, x, y| {
        let mut st = s.borrow_mut();

        if let Some(d) = &st.active_tab().interaction.atom_drag {
            let click = (!d.cancelled && d.delta == [0.0; 3]).then(|| d.grabbed.clone());
            st.end_atom_drag();
            if let Some(atom) = click {
                // Ctrl+click selects, as a plain click does.
                let (atoms, _, _) =
                    scene::calculate_scene(st.active_tab(), &st.config, da.width() as f64, da.height() as f64, false, None, None);
                toggle_pick(&mut st, atom, &atoms);
            }
            drop(st);
            da.set_cursor_from_name(None);
            da.queue_draw();
            return;
        }

        let is_shift = st.active_tab().interaction.is_shift_pressed;

        if is_shift {
            let selection_box = st.active_tab().interaction.selection_box;
            if let Some((start, _)) = selection_box {
                let end_x = start.0 + x;
                let end_y = start.1 + y;
                let min_x = start.0.min(end_x);
                let max_x = start.0.max(end_x);
                let min_y = start.1.min(end_y);
                let max_y = start.1.max(end_y);

                let w = da.width() as f64;
                let h = da.height() as f64;

                let show_ghosts = st.active_tab().view.show_full_unit_cell;
                let (atoms, _, _) =
                    scene::calculate_scene(st.active_tab(), &st.config, w, h, false, None, None);
                let sites = partial_sites(&st);

                let tab_mut = st.active_tab_mut();
                let mut count = 0;
                for atom in atoms {
                    // Ghost shells used only for coordination math are never
                    // drawn, so they must not be selectable.
                    if atom.is_coord_only {
                        continue;
                    }
                    if atom.is_ghost && !show_ghosts {
                        continue;
                    }
                    // Drawn as part of another atom's partial-occupancy pie.
                    if sites.is_hidden(atom.original_index) {
                        continue;
                    }
                    let ax = atom.screen_pos[0];
                    let ay = atom.screen_pos[1];

                    let inside = ax >= min_x && ax <= max_x && ay >= min_y && ay <= max_y;
                    if inside
                        && tab_mut.interaction.select(SelectedAtom {
                            unique_id: atom.unique_id,
                            original_index: atom.original_index,
                            cart_pos: atom.cart_pos,
                            element: atom.element.clone(),
                            seq: 0,
                        })
                    {
                        count += 1;
                    }
                }

                if count > 0 {
                    console::log_debug(&format!("Box selected {} atoms", count));
                }
            }
            st.active_tab_mut().interaction.selection_box = None;
            da.queue_draw();
        }
    });

    drawing_area.add_controller(drag);

    // 3. SCROLL (ZOOM). The sidebar slider covers 0.1 to 5; the wheel goes further.
    const MIN_ZOOM: f64 = 0.02;
    const MAX_ZOOM: f64 = 200.0;
    let scroll = EventControllerScroll::new(EventControllerScrollFlags::VERTICAL);
    let s = state.clone();
    let da = drawing_area.clone();
    let handles_scroll = sidebar_handles.clone();
    scroll.connect_scroll(move |_, _, dy| {
        let mut st = s.borrow_mut();
        let tab = st.active_tab_mut();
        if tab.interaction.atom_drag.is_some() {
            // The view holds still while an atom is being placed in it.
            return glib::Propagation::Stop;
        }
        // Bounded: past this nothing more can be seen, and coming back
        // from 10^-19 took hundreds of steps.
        let factor = if dy > 0.0 { 0.9 } else { 1.1 };
        tab.view.zoom = (tab.view.zoom * factor).clamp(MIN_ZOOM, MAX_ZOOM);
        handles_scroll.sync_from_view(&st.active_tab().view);
        da.queue_draw();
        glib::Propagation::Stop
    });
    drawing_area.add_controller(scroll);

    // 4. CLICK (SELECTION)
    let click = GestureClick::new();
    click.set_button(0);
    click.set_propagation_phase(PropagationPhase::Capture);

    let s = state.clone();
    let da = drawing_area.clone();

    click.connect_pressed(move |gesture, _n_press, x, y| {
        let mut st = s.borrow_mut();

        if st.active_tab().interaction.is_shift_pressed {
            return;
        }

        let widget = gesture.widget();
        let (atoms, _, hit) = pick(&st, x, y, widget.width() as f64, widget.height() as f64);
        let Some(atom) = hit else { return };
        // Ctrl+press takes hold of the atom; the drag decides on release
        // whether it was a click.
        if gesture.current_button() == gdk::BUTTON_PRIMARY && ctrl_held(gesture) {
            return;
        }
        toggle_pick(&mut st, atom, &atoms);
        da.queue_draw();
    });

    drawing_area.add_controller(click);
}

fn ctrl_held(gesture: &impl IsA<gtk::EventController>) -> bool {
    gesture.current_event_state().contains(gdk::ModifierType::CONTROL_MASK)
}

/// The scene as it is drawn in a `w` × `h` canvas, and the atom at (x, y).
fn pick(
    st: &AppState,
    x: f64,
    y: f64,
    w: f64,
    h: f64,
) -> (Vec<scene::RenderAtom>, scene::SceneBounds, Option<SelectedAtom>) {
    let show_ghosts = st.active_tab().view.show_full_unit_cell;
    let (atoms, _, bounds) = scene::calculate_scene(st.active_tab(), &st.config, w, h, false, None, None);
    let sites = partial_sites(st);
    let hit = atoms
        .iter()
        // Coordination-only ghosts are never drawn, and visible ghosts only
        // with "Show Full Unit Cell" on; neither can be clicked when unseen.
        .filter(|a| !a.is_coord_only && (!a.is_ghost || show_ghosts) && !sites.is_hidden(a.original_index))
        .filter(|a| (a.screen_pos[0] - x).hypot(a.screen_pos[1] - y) <= a.screen_radius + 4.0)
        // The one in front: larger z is farther from the viewer.
        .min_by(|a, b| a.screen_pos[2].total_cmp(&b.screen_pos[2]))
        .map(|a| SelectedAtom {
            unique_id: a.unique_id,
            original_index: a.original_index,
            cart_pos: a.cart_pos,
            element: a.element.clone(),
            seq: 0,
        });
    (atoms, bounds, hit)
}

/// Add `atom` to the selection or take it out, and report what the selected
/// atoms measure.
fn toggle_pick(st: &mut AppState, atom: SelectedAtom, atoms: &[scene::RenderAtom]) {
    let clicked_id = atom.unique_id;
    st.toggle_selection(atom);

    let tab = st.active_tab();
    // Measured in pick order, from the cart_pos captured at selection
    // time — ghost copies sit away from structure.atoms[original_index].
    let picked = tab.interaction.selected_in_order();
    console::info(&report::measurement_report(&picked, tab.structure.as_ref()));

    // Picking the centre atom of a polyhedron also reports its
    // coordination geometry.
    if tab.interaction.selected.contains_key(&clicked_id) {
        if let Some(polys) = crate::rendering::polyhedra::build_for_tab(atoms, tab) {
            if let Some(p) = polys.iter().find(|p| atoms[p.center_idx].unique_id == clicked_id) {
                console::info(&report::polyhedron_report(p, atoms));
            }
        }
    }
}

/// Select every atom instance that is drawn and pickable on the active tab
/// (the same instances a box selection over the whole canvas would take).
pub fn select_all(st: &mut AppState) {
    if st.active_tab().structure.is_none() {
        return;
    }
    let show_ghosts = st.active_tab().view.show_full_unit_cell;
    let (atoms, _, _) = scene::calculate_scene(st.active_tab(), &st.config, 1.0, 1.0, false, None, None);
    let sites = partial_sites(st);
    let interaction = &mut st.active_tab_mut().interaction;
    for atom in atoms {
        if atom.is_coord_only || (atom.is_ghost && !show_ghosts) || sites.is_hidden(atom.original_index) {
            continue;
        }
        interaction.select(SelectedAtom {
            unique_id: atom.unique_id,
            original_index: atom.original_index,
            cart_pos: atom.cart_pos,
            element: atom.element.clone(),
            seq: 0,
        });
    }
}

/// Partial-occupancy grouping for the active tab, so picking skips the
/// atoms the painter folds into another atom's pie.
fn partial_sites(st: &AppState) -> PartialSites {
    st.active_tab()
        .structure
        .as_ref()
        .map(PartialSites::build)
        .unwrap_or_default()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Atom, Structure};

    #[test]
    fn a_click_takes_the_atom_in_front() {
        // Seen along z, with the atom at small z nearer to the viewer (the
        // painter draws from large z to small).
        let atoms = [("Na", 2.4), ("Cl", 5.6)]
            .iter()
            .enumerate()
            .map(|(i, &(el, z))| Atom {
                element: el.into(),
                position: [4.0, 4.0, z],
                original_index: i,
                oxidation: None,
                occupancy: 1.0,
                magmom: None,
            })
            .collect();
        let mut st = AppState {
            load_jobs: vec![],
            tabs: vec![],
            active_tab_index: 0,
            config: crate::config::Config::default(),
        };
        st.add_tab(
            Structure {
                lattice: [[8.0, 0.0, 0.0], [0.0, 8.0, 0.0], [0.0, 0.0, 8.0]],
                atoms,
                formula: String::new(),
                is_periodic: true,
            },
            "two".into(),
        );
        let hit = |st: &AppState, x: f64, y: f64| pick(st, x, y, 400.0, 400.0).2.map(|a| a.element);
        assert_eq!(hit(&st, 200.0, 200.0).as_deref(), Some("Na"));
        st.active_tab_mut().view.set_euler_xyz_deg(180.0, 0.0, 0.0);
        assert_eq!(hit(&st, 200.0, 200.0).as_deref(), Some("Cl"));
        assert_eq!(hit(&st, 5.0, 5.0), None);
    }
}
