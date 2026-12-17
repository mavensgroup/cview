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
    drag.connect_drag_begin(move |_, x, y| {
        let mut st = s.borrow_mut();
        let tab = st.active_tab_mut();
        tab.interaction.drag_prev_offset = (0.0, 0.0);
        if tab.interaction.is_shift_pressed {
            tab.interaction.selection_box = Some(((x, y), (x, y)));
        }
    });

    let s = state.clone();
    let da = drawing_area.clone();
    let handles_drag = sidebar_handles.clone();
    drag.connect_drag_update(move |_, x, y| {
        let mut st = s.borrow_mut();
        let tab = st.active_tab_mut();

        if tab.interaction.is_shift_pressed {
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
        let w = widget.width() as f64;
        let h = widget.height() as f64;

        let show_ghosts = st.active_tab().view.show_full_unit_cell;

        let (atoms, _, _) =
            scene::calculate_scene(st.active_tab(), &st.config, w, h, false, None, None);
        let sites = partial_sites(&st);

        let mut sorted_atoms: Vec<_> = atoms.iter().collect();
        sorted_atoms.sort_by(|a, b| {
            b.screen_pos[2]
                .partial_cmp(&a.screen_pos[2])
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        let mut clicked: Option<SelectedAtom> = None;
        for atom in &sorted_atoms {
            // Coordination-only ghosts are never drawn; never select them.
            if atom.is_coord_only {
                continue;
            }
            // Visible ghosts are only present on screen if "Show Full Unit Cell"
            // is on. When it's off, don't allow clicking through to a hidden one.
            if atom.is_ghost && !show_ghosts {
                continue;
            }
            if sites.is_hidden(atom.original_index) {
                continue;
            }
            let dx = atom.screen_pos[0] - x;
            let dy = atom.screen_pos[1] - y;
            let dist = (dx * dx + dy * dy).sqrt();
            if dist <= atom.screen_radius + 4.0 {
                clicked = Some(SelectedAtom {
                    unique_id: atom.unique_id,
                    original_index: atom.original_index,
                    cart_pos: atom.cart_pos,
                    element: atom.element.clone(),
                    seq: 0,
                });
                break;
            }
        }

        if let Some(sel) = clicked {
            let clicked_id = sel.unique_id;
            st.toggle_selection(sel);

            let tab = st.active_tab();
            // Measured in pick order, from the cart_pos captured at selection
            // time — ghost copies sit away from structure.atoms[original_index].
            let picked = tab.interaction.selected_in_order();
            let text = report::measurement_report(&picked, tab.structure.as_ref());
            console::info(&text);

            // Picking the centre atom of a polyhedron also reports its
            // coordination geometry.
            if tab.interaction.selected.contains_key(&clicked_id) {
                if let Some(polys) = crate::rendering::polyhedra::build_for_tab(&atoms, tab) {
                    if let Some(p) = polys
                        .iter()
                        .find(|p| atoms[p.center_idx].unique_id == clicked_id)
                    {
                        console::info(&report::polyhedron_report(p, &atoms));
                    }
                }
            }

            da.queue_draw();
        }
    });

    drawing_area.add_controller(click);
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
