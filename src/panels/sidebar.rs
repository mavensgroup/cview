// src/panels/sidebar.rs
// All features preserved — logging via centralized utils::console

use gtk4::gdk;
use gtk4::glib::SignalHandlerId;
use gtk4::prelude::*;
use gtk4::{
    Adjustment, Align, Box as GtkBox, Button, CheckButton, ColorButton, DropDown,
    Expander, Label, Notebook, Orientation, PolicyType, Scale, ScrolledWindow, Separator,
};

use crate::config::{ColorMode, MomentColorMode};
use crate::model::elements::get_element_color;
use crate::state::{AppState, ViewState};
use crate::ui::style::group;
use crate::utils::console;
use std::cell::RefCell;
use std::rc::Rc;

/// Handles to the View Controls sliders so external events (mouse drag, scroll,
/// tab switch) can push the current ViewState back into the widgets. Signal
/// handlers are blocked during programmatic updates to break the feedback loop.
pub struct SidebarHandles {
    zoom_scale: Scale,
    rot_x_scale: Scale,
    rot_y_scale: Scale,
    rot_z_scale: Scale,
    zoom_handler: SignalHandlerId,
    rot_x_handler: SignalHandlerId,
    rot_y_handler: SignalHandlerId,
    rot_z_handler: SignalHandlerId,
}

impl SidebarHandles {
    /// Push current view state into the slider widgets without re-firing their
    /// value-changed callbacks (which would write back into state and could
    /// re-quantize through the snapping logic).
    pub fn sync_from_view(&self, view: &ViewState) {
        let (rx, ry, rz) = view.euler_xyz_deg();
        Self::set_blocked(&self.zoom_scale, &self.zoom_handler, view.zoom);
        Self::set_blocked(&self.rot_x_scale, &self.rot_x_handler, rx);
        Self::set_blocked(&self.rot_y_scale, &self.rot_y_handler, ry);
        Self::set_blocked(&self.rot_z_scale, &self.rot_z_handler, rz);
    }

    fn set_blocked(scale: &Scale, handler: &SignalHandlerId, value: f64) {
        scale.block_signal(handler);
        scale.set_value(value);
        scale.unblock_signal(handler);
    }
}

/// Same as the build()-local `create_slider` helper, but returns the underlying
/// Scale and the value-changed handler ID so callers that need to drive the
/// slider programmatically can block the handler during writes.
fn create_tracked_slider(
    label: &str,
    min: f64,
    max: f64,
    step: f64,
    val: f64,
    callback: Box<dyn Fn(f64)>,
) -> (GtkBox, Scale, SignalHandlerId) {
    let b = GtkBox::new(Orientation::Vertical, 2);
    b.append(&Label::builder().label(label).halign(Align::Start).build());

    let adj = Adjustment::new(val, min, max, step, step, 0.0);
    let scale = Scale::new(Orientation::Horizontal, Some(&adj));

    scale.add_css_class("thin-slider");
    scale.set_digits(2);
    scale.set_draw_value(true);
    scale.set_value_pos(gtk4::PositionType::Right);

    let id = scale.connect_value_changed(move |sc| {
        let raw = sc.value();
        let snapped = (raw / step).round() * step;

        if (raw - snapped).abs() > 0.0001 {
            sc.set_value(snapped);
            return;
        }
        callback(snapped);
    });
    b.append(&scale);
    (b, scale, id)
}

/// Keep a slider at the active tab's value, which changes without it when
/// the tab is switched or Preferences sets the default.
fn follow_active_tab(
    state: &Rc<RefCell<AppState>>,
    scale: &Scale,
    handler: SignalHandlerId,
    value: fn(&crate::state::TabState) -> f64,
) {
    let (state, scale) = (Rc::downgrade(state), scale.downgrade());
    gtk4::glib::timeout_add_local(std::time::Duration::from_millis(400), move || {
        let (Some(state), Some(scale)) = (state.upgrade(), scale.upgrade()) else {
            return gtk4::glib::ControlFlow::Break;
        };
        let now = state.try_borrow().ok().and_then(|st| st.tabs.get(st.active_tab_index).map(value));
        if let Some(v) = now.filter(|v| (v - scale.value()).abs() > 1e-6) {
            SidebarHandles::set_blocked(&scale, &handler, v);
        }
        gtk4::glib::ControlFlow::Continue
    });
}

/// Builds the sidebar and returns (ScrolledWindow, atom list container, handles
/// for the View Controls sliders so mouse drag/scroll can sync them).
pub fn build(
    state: Rc<RefCell<AppState>>,
    notebook: &Notebook,
) -> (ScrolledWindow, GtkBox, SidebarHandles) {
    // 1. Root Container (Scrollable) - FIXED WIDTH
    let scroll = ScrolledWindow::builder()
        .hscrollbar_policy(PolicyType::Never)
        .vscrollbar_policy(PolicyType::Automatic)
        .min_content_width(200)
        .max_content_width(400)
        .build();

    let root_vbox = GtkBox::new(Orientation::Vertical, 10);
    root_vbox.set_margin_start(10);
    root_vbox.set_margin_end(10);
    root_vbox.set_margin_top(10);
    root_vbox.set_margin_bottom(10);
    root_vbox.set_width_request(300);
    root_vbox.set_hexpand(false);
    scroll.add_css_class("cview-sidebar");
    scroll.set_child(Some(&root_vbox));

    // --- Helper for Sliders (Fixed Snapping & Styling) ---
    let create_slider =
        |label: &str, min: f64, max: f64, step: f64, val: f64, callback: Box<dyn Fn(f64)>| {
            let (b, _scale, _id) = create_tracked_slider(label, min, max, step, val, callback);
            b
        };

    // ============================================================
    // Create atom list container EARLY
    // ============================================================
    let atoms_list_container = GtkBox::new(Orientation::Vertical, 5);
    atoms_list_container.set_margin_start(5);
    atoms_list_container.set_margin_end(5);
    atoms_list_container.set_margin_top(5);
    atoms_list_container.set_margin_bottom(5);

    // ============================================================
    // SECTION 1: VIEW CONTROLS
    // ============================================================
    let controls_expander = Expander::new(Some("View Controls"));
    controls_expander.set_expanded(false);

    let controls_box = GtkBox::new(Orientation::Vertical, 15);
    controls_box.add_css_class("cview-card");
    controls_box.set_margin_top(8);
    controls_box.set_margin_bottom(8);

    let nb_weak = notebook.downgrade();

    let queue_active_draw = move |nb_weak: &gtk4::glib::WeakRef<Notebook>| {
        if let Some(nb) = nb_weak.upgrade() {
            if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                da.queue_draw();
            }
        }
    };

    // Zoom
    let s_z = state.clone();
    let nb_z = nb_weak.clone();
    let cb_z = queue_active_draw;
    let (zoom_box, zoom_scale, zoom_handler) = create_tracked_slider(
        "Zoom",
        0.1,
        5.0,
        0.1,
        state.borrow().active_tab().view.zoom,
        Box::new(move |v| {
            s_z.borrow_mut().active_tab_mut().view.zoom = v;
            cb_z(&nb_z);
        }),
    );
    controls_box.append(&zoom_box);

    // Rotation sliders set absolute Euler angles (XYZ-intrinsic). Each callback
    // decomposes the current quaternion, replaces one component, and recomposes.
    let (init_rx, init_ry, init_rz) = state.borrow().active_tab().view.euler_xyz_deg();

    let s_rx = state.clone();
    let nb_rx = nb_weak.clone();
    let cb_rx = queue_active_draw;
    let (rx_box, rot_x_scale, rot_x_handler) = create_tracked_slider(
        "Rotation X",
        -180.0,
        180.0,
        1.0,
        init_rx,
        Box::new(move |v| {
            let mut st = s_rx.borrow_mut();
            let view = &mut st.active_tab_mut().view;
            let (_, ry, rz) = view.euler_xyz_deg();
            view.set_euler_xyz_deg(v, ry, rz);
            drop(st);
            cb_rx(&nb_rx);
        }),
    );
    controls_box.append(&rx_box);

    let s_ry = state.clone();
    let nb_ry = nb_weak.clone();
    let cb_ry = queue_active_draw;
    let (ry_box, rot_y_scale, rot_y_handler) = create_tracked_slider(
        "Rotation Y",
        -180.0,
        180.0,
        1.0,
        init_ry,
        Box::new(move |v| {
            let mut st = s_ry.borrow_mut();
            let view = &mut st.active_tab_mut().view;
            let (rx, _, rz) = view.euler_xyz_deg();
            view.set_euler_xyz_deg(rx, v, rz);
            drop(st);
            cb_ry(&nb_ry);
        }),
    );
    controls_box.append(&ry_box);

    let s_rz = state.clone();
    let nb_rz = nb_weak.clone();
    let cb_rz = queue_active_draw;
    let (rz_box, rot_z_scale, rot_z_handler) = create_tracked_slider(
        "Rotation Z",
        -180.0,
        180.0,
        1.0,
        init_rz,
        Box::new(move |v| {
            let mut st = s_rz.borrow_mut();
            let view = &mut st.active_tab_mut().view;
            let (rx, ry, _) = view.euler_xyz_deg();
            view.set_euler_xyz_deg(rx, ry, v);
            drop(st);
            cb_rz(&nb_rz);
        }),
    );
    controls_box.append(&rz_box);

    let handles = SidebarHandles {
        zoom_scale,
        rot_x_scale,
        rot_y_scale,
        rot_z_scale,
        zoom_handler,
        rot_x_handler,
        rot_y_handler,
        rot_z_handler,
    };

    controls_expander.set_child(Some(&controls_box));
    // The View Controls panel is appended below (after Appearance) so the
    // sidebar reads Appearance → View Controls → Bond Valence top-down.

    // ============================================================
    // SECTION 2: APPEARANCE
    // ============================================================
    let style_expander = Expander::new(Some("Appearance"));
    style_expander.set_expanded(true);

    let style_box = GtkBox::new(Orientation::Vertical, 15);
    style_box.set_margin_top(10);
    style_box.set_margin_bottom(10);
    style_box.set_margin_start(5);

    // --- MATERIAL ---
    let vbox_mat = GtkBox::new(Orientation::Vertical, 10);
    vbox_mat.set_margin_top(8);
    vbox_mat.set_margin_bottom(12);
    vbox_mat.set_margin_start(12);
    vbox_mat.set_margin_end(12);

    // Metallic
    let s_met = state.clone();
    let nb_met = nb_weak.clone();
    let cb_met = queue_active_draw;
    vbox_mat.append(&create_slider(
        "Metallic",
        0.0,
        1.0,
        0.05,
        state.borrow().active_tab().style.metallic,
        Box::new(move |v| {
            let mut st = s_met.borrow_mut();
            let tab = st.active_tab_mut();
            tab.style.metallic = v;
            tab.style.atom_cache.borrow_mut().clear();
            cb_met(&nb_met);
        }),
    ));

    // Roughness
    let s_rgh = state.clone();
    let nb_rgh = nb_weak.clone();
    let cb_rgh = queue_active_draw;
    vbox_mat.append(&create_slider(
        "Roughness",
        0.0,
        1.0,
        0.05,
        state.borrow().active_tab().style.roughness,
        Box::new(move |v| {
            let mut st = s_rgh.borrow_mut();
            let tab = st.active_tab_mut();
            tab.style.roughness = v;
            tab.style.atom_cache.borrow_mut().clear();
            cb_rgh(&nb_rgh);
        }),
    ));

    // Transmission
    let s_tr = state.clone();
    let nb_tr = nb_weak.clone();
    let cb_tr = queue_active_draw;
    vbox_mat.append(&create_slider(
        "Transmission",
        0.0,
        1.0,
        0.05,
        state.borrow().active_tab().style.transmission,
        Box::new(move |v| {
            let mut st = s_tr.borrow_mut();
            let tab = st.active_tab_mut();
            tab.style.transmission = v;
            tab.style.atom_cache.borrow_mut().clear();
            cb_tr(&nb_tr);
        }),
    ));

    style_box.append(&group("Material", &vbox_mat));

    // --- ATOM SIZE ---
    let vbox_atom = GtkBox::new(Orientation::Vertical, 10);
    vbox_atom.set_margin_top(8);
    vbox_atom.set_margin_bottom(12);
    vbox_atom.set_margin_start(12);
    vbox_atom.set_margin_end(12);

    let s_as = state.clone();
    let nb_as = nb_weak.clone();
    let cb_as = queue_active_draw;
    let (scale_box, atom_scale, atom_scale_id) = create_tracked_slider(
        "Scale",
        0.1,
        1.5,
        0.05,
        state.borrow().active_tab().style.atom_scale,
        Box::new(move |v| {
            s_as.borrow_mut().active_tab_mut().style.atom_scale = v;
            cb_as(&nb_as);
        }),
    );
    vbox_atom.append(&scale_box);
    follow_active_tab(&state, &atom_scale, atom_scale_id, |tab| tab.style.atom_scale);

    // --- Show Labels Toggle ---
    let check_labels = CheckButton::with_label("Show Atomic Symbols");
    // Set initial state
    check_labels.set_active(state.borrow().active_tab().style.show_labels);

    let s_lbl = state.clone();
    let nb_lbl = nb_weak.clone();
    let cb_lbl = queue_active_draw;

    check_labels.connect_toggled(move |btn| {
        let mut st = s_lbl.borrow_mut();
        st.active_tab_mut().style.show_labels = btn.is_active();
        drop(st);
        cb_lbl(&nb_lbl);
    });
    vbox_atom.append(&check_labels);
    style_box.append(&group("Atom Size", &vbox_atom));

    // --- MAGNETIC MOMENTS ---
    let vbox_mag = GtkBox::new(Orientation::Vertical, 10);
    vbox_mag.set_margin_top(8);
    vbox_mag.set_margin_bottom(12);
    vbox_mag.set_margin_start(12);
    vbox_mag.set_margin_end(12);
    vbox_mag.set_tooltip_text(Some(
        "Arrows for the moments read from the file: INCAR MAGMOM or OUTCAR beside a \
         POSCAR/CONTCAR, vasprun.xml, pw.x output, extended XYZ magmoms",
    ));

    let check_mag = CheckButton::with_label("Show Moment Arrows");
    check_mag.set_active(state.borrow().active_tab().style.show_moments);
    let s_mag = state.clone();
    let nb_mag = nb_weak.clone();
    let cb_mag = queue_active_draw;
    let id_mag = check_mag.connect_toggled(move |btn| {
        s_mag.borrow_mut().active_tab_mut().style.show_moments = btn.is_active();
        cb_mag(&nb_mag);
    });
    vbox_mag.append(&check_mag);

    let check_only = CheckButton::with_label("Arrows only");
    check_only.set_tooltip_text(Some(
        "Hide the spheres of atoms that carry a moment, so a spin texture shows \
         as its arrows (each at its full length)",
    ));
    check_only.set_active(state.borrow().active_tab().style.moment_arrows_only);
    let s_mo = state.clone();
    let nb_mo = nb_weak.clone();
    let cb_mo = queue_active_draw;
    let id_only = check_only.connect_toggled(move |btn| {
        s_mo.borrow_mut().active_tab_mut().style.moment_arrows_only = btn.is_active();
        cb_mo(&nb_mo);
    });
    vbox_mag.append(&check_only);

    let check_cmap = CheckButton::with_label("Mesh colour map");
    check_cmap.set_tooltip_text(Some(
        "For OVF magnetization meshes: draw a faded cell colour-map underlay beneath the arrows",
    ));
    check_cmap.set_active(state.borrow().active_tab().style.moment_color_map);
    let s_mcmap = state.clone();
    let nb_mcmap = nb_weak.clone();
    let cb_mcmap = queue_active_draw;
    let id_cmap = check_cmap.connect_toggled(move |btn| {
        s_mcmap.borrow_mut().active_tab_mut().style.moment_color_map = btn.is_active();
        cb_mcmap(&nb_mcmap);
    });
    vbox_mag.append(&check_cmap);

    let stride_row = GtkBox::new(Orientation::Horizontal, 10);
    stride_row.append(&Label::new(Some("Arrow every n-th cell:")));
    let spin_stride = gtk4::SpinButton::with_range(1.0, 64.0, 1.0);
    spin_stride.set_value(state.borrow().active_tab().style.moment_stride.max(1) as f64);
    spin_stride.set_tooltip_text(Some(
        "For OVF magnetization meshes: draw an arrow on every n-th cell in the plane, scaled up to match",
    ));
    let s_mstr = state.clone();
    let nb_mstr = nb_weak.clone();
    let cb_mstr = queue_active_draw;
    let id_stride = spin_stride.connect_value_changed(move |sb| {
        s_mstr.borrow_mut().active_tab_mut().style.moment_stride = (sb.value() as usize).max(1);
        cb_mstr(&nb_mstr);
    });
    stride_row.append(&spin_stride);
    vbox_mag.append(&stride_row);

    let s_ml = state.clone();
    let nb_ml = nb_weak.clone();
    let cb_ml = queue_active_draw;
    // Å per μB for DFT moments; Å per unit m for an OVF mesh, whose tab
    // starts at about one cell spacing, so the range follows the tab.
    let (len_box, len_scale, id_len) = create_tracked_slider(
        "Length (Å/μB)",
        0.1,
        2.0,
        0.1,
        state.borrow().active_tab().style.moment_scale.min(2.0),
        Box::new(move |v| {
            s_ml.borrow_mut().active_tab_mut().style.moment_scale = v;
            cb_ml(&nb_ml);
        }),
    );
    vbox_mag.append(&len_box);

    // Colour mode, then the up/down colours (Single uses the first).
    let mode_mrow = GtkBox::new(Orientation::Horizontal, 10);
    mode_mrow.append(&Label::new(Some("Color by:")));
    let dd_mcol = DropDown::from_strings(&[
        "Auto",
        "Up / Down",
        "Direction",
        "m_z (rainbow)",
        "m_z (blue–white–red)",
        "Single",
    ]);
    dd_mcol.set_hexpand(true);
    dd_mcol.set_tooltip_text(Some(
        "Auto: Up / Down for collinear moments, Direction otherwise. \
         Up / Down: along the direction of the largest moment (sublattices of \
         antiferro- and ferrimagnets). Direction: hue from the in-plane angle, \
         white at +z, charcoal at −z. m_z (rainbow): Blue (−z) → Cyan → Green → \
         Yellow → Orange → Red (+z) as in Nature skyrmion figures. \
         m_z (blue–white–red): CHGCAR diverging Blue–White–Red scale. Single: one colour.",
    ));
    dd_mcol.set_selected(match state.borrow().active_tab().style.moment_color_mode {
        MomentColorMode::Auto => 0,
        MomentColorMode::UpDown => 1,
        MomentColorMode::Direction => 2,
        MomentColorMode::MzRainbow => 3,
        MomentColorMode::Mz => 4,
        MomentColorMode::Single => 5,
    });
    mode_mrow.append(&dd_mcol);
    vbox_mag.append(&mode_mrow);

    // These follow the active tab: an OVF mesh sets its own, and switching
    // tabs or opening a file into the empty first tab must show them.
    let dd_mcol_sync = dd_mcol.downgrade();
    {
        let state = Rc::downgrade(&state);
        let (check_mag, check_only, check_cmap, spin_stride, stride_row, len_scale) = (
            check_mag.downgrade(),
            check_only.downgrade(),
            check_cmap.downgrade(),
            spin_stride.downgrade(),
            stride_row.downgrade(),
            len_scale.downgrade(),
        );
        gtk4::glib::timeout_add_local(std::time::Duration::from_millis(400), move || {
            let (Some(st), Some(cm), Some(co), Some(cc), Some(ss), Some(sr), Some(ls), Some(dd)) = (
                state.upgrade(),
                check_mag.upgrade(),
                check_only.upgrade(),
                check_cmap.upgrade(),
                spin_stride.upgrade(),
                stride_row.upgrade(),
                len_scale.upgrade(),
                dd_mcol_sync.upgrade(),
            ) else {
                return gtk4::glib::ControlFlow::Break;
            };
            let snap = {
                let Ok(st) = st.try_borrow() else { return gtk4::glib::ControlFlow::Continue };
                if st.tabs.is_empty() {
                    return gtk4::glib::ControlFlow::Continue;
                }
                let tab = st.active_tab();
                let is_ovf = tab.structure.as_ref().is_some_and(|s| s.is_ovf_mesh());
                let style = &tab.style;
                (
                    is_ovf,
                    style.moment_color_mode,
                    style.show_moments,
                    style.moment_arrows_only,
                    style.moment_color_map,
                    style.moment_stride.max(1) as f64,
                    style.moment_scale,
                )
            };
            let (is_ovf, color_mode, show_moments, arrows_only, color_map, st_v, v) = snap;
            cc.set_visible(is_ovf);
            sr.set_visible(is_ovf);
            let want_dd = match color_mode {
                MomentColorMode::Auto => 0,
                MomentColorMode::UpDown => 1,
                MomentColorMode::Direction => 2,
                MomentColorMode::MzRainbow => 3,
                MomentColorMode::Mz => 4,
                MomentColorMode::Single => 5,
            };
            if dd.selected() != want_dd {
                dd.set_selected(want_dd);
            }
            if cm.is_active() != show_moments {
                cm.block_signal(&id_mag);
                cm.set_active(show_moments);
                cm.unblock_signal(&id_mag);
            }
            if co.is_active() != arrows_only {
                co.block_signal(&id_only);
                co.set_active(arrows_only);
                co.unblock_signal(&id_only);
            }
            if cc.is_active() != color_map {
                cc.block_signal(&id_cmap);
                cc.set_active(color_map);
                cc.unblock_signal(&id_cmap);
            }
            if (ss.value() - st_v).abs() > 1e-6 {
                ss.block_signal(&id_stride);
                ss.set_value(st_v);
                ss.unblock_signal(&id_stride);
            }
            if (ls.value() - v).abs() > 1e-6 {
                let adj = ls.adjustment();
                adj.set_upper((2.0f64).max((2.0 * v).ceil()));
                ls.block_signal(&id_len);
                ls.set_value(v);
                ls.unblock_signal(&id_len);
            }
            gtk4::glib::ControlFlow::Continue
        });
    }

    let box_mcol = GtkBox::new(Orientation::Horizontal, 10);
    let color_button = |c: (f64, f64, f64), down: bool| {
        let btn = ColorButton::new();
        btn.set_rgba(&gdk::RGBA::new(c.0 as f32, c.1 as f32, c.2 as f32, 1.0));
        let s_mc = state.clone();
        let nb_mc = nb_weak.clone();
        let cb_mc = queue_active_draw;
        btn.connect_color_set(move |b| {
            let c = b.rgba();
            let c = (c.red() as f64, c.green() as f64, c.blue() as f64);
            {
                let mut st = s_mc.borrow_mut();
                let style = &mut st.active_tab_mut().style;
                if down {
                    style.moment_color_down = c;
                } else {
                    style.moment_color = c;
                }
            }
            cb_mc(&nb_mc);
        });
        btn
    };
    let (c_up, c_down) = {
        let st = state.borrow();
        let style = &st.active_tab().style;
        (style.moment_color, style.moment_color_down)
    };
    let lbl_up = Label::new(Some("Up:"));
    let btn_up = color_button(c_up, false);
    let lbl_down = Label::new(Some("Down:"));
    let btn_down = color_button(c_down, true);
    box_mcol.append(&lbl_up);
    box_mcol.append(&btn_up);
    box_mcol.append(&lbl_down);
    box_mcol.append(&btn_down);
    vbox_mag.append(&box_mcol);

    // Show only the colour buttons the mode uses.
    let show_buttons = {
        let (lbl_up, btn_up, lbl_down, btn_down, row) =
            (lbl_up.clone(), btn_up.clone(), lbl_down.clone(), btn_down.clone(), box_mcol.clone());
        move |mode: MomentColorMode| {
            row.set_visible(!matches!(
                mode,
                MomentColorMode::Direction | MomentColorMode::MzRainbow | MomentColorMode::Mz
            ));
            lbl_up.set_label(if mode == MomentColorMode::Single { "Color:" } else { "Up:" });
            let two = matches!(mode, MomentColorMode::UpDown | MomentColorMode::Auto);
            lbl_down.set_visible(two);
            btn_down.set_visible(two);
            btn_up.set_visible(true);
        }
    };
    show_buttons(state.borrow().active_tab().style.moment_color_mode);
    let s_mm = state.clone();
    let nb_mm = nb_weak.clone();
    let cb_mm = queue_active_draw;
    dd_mcol.connect_selected_notify(move |dd| {
        let mode = match dd.selected() {
            1 => MomentColorMode::UpDown,
            2 => MomentColorMode::Direction,
            3 => MomentColorMode::MzRainbow,
            4 => MomentColorMode::Mz,
            5 => MomentColorMode::Single,
            _ => MomentColorMode::Auto,
        };
        s_mm.borrow_mut().active_tab_mut().style.moment_color_mode = mode;
        show_buttons(mode);
        cb_mm(&nb_mm);
    });
    style_box.append(&group("Magnetic Moments", &vbox_mag));

    // --- ELEMENT COLORS ---
    style_box.append(&group("Element Colors", &atoms_list_container));

    // --- BONDS ---
    let vbox_bonds = GtkBox::new(Orientation::Vertical, 10);
    vbox_bonds.set_margin_top(8);
    vbox_bonds.set_margin_bottom(12);
    vbox_bonds.set_margin_start(12);
    vbox_bonds.set_margin_end(12);

    // Bond Radius
    let s_br = state.clone();
    let nb_br = nb_weak.clone();
    let cb_br = queue_active_draw;
    let (radius_box, bond_radius, bond_radius_id) = create_tracked_slider(
        "Radius",
        0.01,
        0.5,
        0.01,
        state.borrow().active_tab().style.bond_radius,
        Box::new(move |v| {
            s_br.borrow_mut().active_tab_mut().style.bond_radius = v;
            cb_br(&nb_br);
        }),
    );
    vbox_bonds.append(&radius_box);
    follow_active_tab(&state, &bond_radius, bond_radius_id, |tab| tab.style.bond_radius);

    // Which pairs bond: per element pair, in the Bond Rules window.
    let btn_rules = Button::with_label("Bond Rules…");
    btn_rules.set_tooltip_text(Some(
        "Bond lengths per element pair (VESTA's defaults; edit, switch pairs on or off)",
    ));
    btn_rules.set_action_name(Some("app.bond_rules"));
    vbox_bonds.append(&btn_rules);

    // Bond Color
    let box_bcol = GtkBox::new(Orientation::Horizontal, 10);
    box_bcol.append(&Label::new(Some("Color:")));

    let current_bc = {
        let st = state.borrow();
        let c = st.active_tab().style.bond_color;
        gdk::RGBA::new(c.0 as f32, c.1 as f32, c.2 as f32, 1.0)
    };
    let btn_bcol = ColorButton::new();
    btn_bcol.set_rgba(&current_bc);

    let s_bc = state.clone();
    let nb_bc = nb_weak.clone();
    let cb_bc = queue_active_draw;
    btn_bcol.connect_color_set(move |b| {
        let c = b.rgba();
        s_bc.borrow_mut().active_tab_mut().style.bond_color =
            (c.red() as f64, c.green() as f64, c.blue() as f64);
        cb_bc(&nb_bc);
    });
    box_bcol.append(&btn_bcol);
    vbox_bonds.append(&box_bcol);

    style_box.append(&group("Bonds", &vbox_bonds));

    style_expander.set_child(Some(&style_box));
    root_vbox.append(&style_expander);
    root_vbox.append(&controls_expander);

    // ============================================================
    // SECTION 3: BOND VALENCE
    // ============================================================
    let bvs_expander = Expander::new(Some("Bond Valence"));
    bvs_expander.set_expanded(false);

    let bvs_box = GtkBox::new(Orientation::Vertical, 10);
    bvs_box.add_css_class("cview-card");
    bvs_box.set_margin_top(8);
    bvs_box.set_margin_bottom(8);

    // Color Mode Selector
    let mode_row = GtkBox::new(Orientation::Horizontal, 10);
    mode_row.append(&Label::new(Some("Color Mode:")));

    let mode_dropdown = DropDown::from_strings(&["Element Colors", "Bond Valence"]);

    // Set initial selection based on current mode
    mode_dropdown.set_selected(match state.borrow().active_tab().style.color_mode {
        ColorMode::Element => 0,
        ColorMode::BondValence => 1,
        _ => 0,
    });

    mode_dropdown.set_hexpand(true);

    let state_mode = state.clone();
    let nb_mode = nb_weak.clone();

    mode_dropdown.connect_selected_notify(move |dd| {
        let mode = match dd.selected() {
            0 => ColorMode::Element,
            1 => ColorMode::BondValence,
            _ => ColorMode::Element,
        };

        let mut st = state_mode.borrow_mut();
        let tab = st.active_tab_mut();
        tab.style.color_mode = mode;

        // Recalculate BVS if switching to BVS mode
        if matches!(mode, ColorMode::BondValence) {
            tab.invalidate_derived();
            let _ = tab.get_bvs_values();

            // Show BVS report in Structure Info tab
            if let Some(ref structure) = tab.structure {
                use crate::utils::report;
                let report_text = report::bvs_analysis(structure);
                console::info_report(&report_text);
            }
        }

        // Redraw
        if let Some(nb) = nb_mode.upgrade() {
            if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                da.queue_draw();
            }
        }
    });

    mode_row.append(&mode_dropdown);
    bvs_box.append(&mode_row);

    bvs_box.append(&Separator::new(Orientation::Horizontal));

    // The two BVS-coloring thresholds must satisfy `warn ≥ good + MIN_GAP` —
    // otherwise the gradient zone (good→warn) inverts and the painter shows
    // contradictory colors. We enforce this by linking the two scales: each
    // callback nudges the other when the user crosses the boundary.
    const STEP: f64 = 0.01;
    const MIN_GAP: f64 = 0.05;

    let mk_threshold_row =
        |label: &str, min: f64, max: f64, val: f64| -> (GtkBox, Scale) {
            let b = GtkBox::new(Orientation::Vertical, 2);
            b.append(&Label::builder().label(label).halign(Align::Start).build());
            let adj = Adjustment::new(val, min, max, STEP, STEP, 0.0);
            let scale = Scale::new(Orientation::Horizontal, Some(&adj));
            scale.add_css_class("thin-slider");
            scale.set_digits(2);
            scale.set_draw_value(true);
            scale.set_value_pos(gtk4::PositionType::Right);
            b.append(&scale);
            (b, scale)
        };

    let (good_row, good_scale) = mk_threshold_row(
        "Good Threshold",
        0.05,
        0.30,
        state.borrow().active_tab().style.bvs_threshold_good,
    );
    let (warn_row, warn_scale) = mk_threshold_row(
        "Warning Threshold",
        0.20,
        0.60,
        state.borrow().active_tab().style.bvs_threshold_warn,
    );

    let s_good = state.clone();
    let nb_good = nb_weak.clone();
    let warn_scale_w = warn_scale.downgrade();
    good_scale.connect_value_changed(move |sc| {
        let raw = sc.value();
        let snapped = (raw / STEP).round() * STEP;
        if (raw - snapped).abs() > 0.0001 {
            sc.set_value(snapped);
            return;
        }
        // Enforce warn ≥ good + MIN_GAP by lifting warn if needed.
        if let Some(warn_sc) = warn_scale_w.upgrade() {
            if warn_sc.value() < snapped + MIN_GAP {
                warn_sc.set_value(snapped + MIN_GAP);
                // The warn callback will fire and persist its own state.
            }
        }
        let mut st = s_good.borrow_mut();
        st.active_tab_mut().style.bvs_threshold_good = snapped;
        drop(st);
        queue_active_draw(&nb_good);
    });

    let s_warn = state.clone();
    let nb_warn = nb_weak.clone();
    let good_scale_w = good_scale.downgrade();
    warn_scale.connect_value_changed(move |sc| {
        let raw = sc.value();
        let snapped = (raw / STEP).round() * STEP;
        if (raw - snapped).abs() > 0.0001 {
            sc.set_value(snapped);
            return;
        }
        // Enforce warn ≥ good + MIN_GAP by lowering good if needed.
        if let Some(good_sc) = good_scale_w.upgrade() {
            if good_sc.value() > snapped - MIN_GAP {
                good_sc.set_value(snapped - MIN_GAP);
            }
        }
        let mut st = s_warn.borrow_mut();
        st.active_tab_mut().style.bvs_threshold_warn = snapped;
        drop(st);
        queue_active_draw(&nb_warn);
    });

    bvs_box.append(&good_row);
    bvs_box.append(&warn_row);

    // Help Text
    // let help_text = Label::new(Some(
    // "💡 Load a structure (e.g., Li₂O, NaCl)\n\n\
    // 🟢 Green = Good match\n\
    // 🟡 Yellow = Warning\n\
    // 🔴 Red = Poor match\n\n\
    // Tip: Adjust thresholds to change\n\
    // color sensitivity.",
    // ));
    // help_text.set_wrap(true);
    // help_text.set_justify(gtk4::Justification::Left);
    // help_text.set_opacity(0.7);
    // help_text.set_margin_top(10);
    // bvs_box.append(&help_text);

    // Show BVS Report Button
    // bvs_box.append(&Separator::new(Orientation::Horizontal));

    // let btn_bvs_report = Button::with_label("📊 Show BVS Report");
    // btn_bvs_report.set_margin_top(10);
    // btn_bvs_report.set_tooltip_text(Some("Show detailed BVS analysis in Interactions tab"));

    // let state_btn = state.clone();
    // BVS report button (disabled; reports are shown automatically on mode switch)
    // btn_bvs_report.connect_clicked(move |_| {
    //     use crate::utils::report;
    //     let st = state_btn.borrow();
    //     let tab = st.active_tab();
    //     if let Some(ref structure) = tab.structure {
    //         let report_text = report::bvs_analysis(structure);
    //         console::info_report(&report_text);
    //     }
    // });

    // bvs_box.append(&btn_bvs_report);

    bvs_expander.set_child(Some(&bvs_box));
    root_vbox.append(&bvs_expander);

    // Rebuild the element list when the active structure gains or loses an
    // element or atoms, or another tab becomes active. Edits come from many
    // places (Structure window, undo, the space group editor); polling one
    // cheap key here covers them all. The formula changes with the elements.
    {
        let container = atoms_list_container.downgrade();
        let nb = notebook.downgrade();
        let state = Rc::downgrade(&state);
        let mut last: Option<(usize, usize, String)> = None;
        gtk4::glib::timeout_add_local(std::time::Duration::from_millis(500), move || {
            let (Some(c), Some(nb), Some(st)) = (container.upgrade(), nb.upgrade(), state.upgrade())
            else {
                return gtk4::glib::ControlFlow::Break;
            };
            let key = {
                let s = st.borrow();
                let Some(tab) = s.tabs.get(s.active_tab_index) else {
                    return gtk4::glib::ControlFlow::Continue;
                };
                let (n, formula) = tab
                    .structure
                    .as_ref()
                    .map_or((0, String::new()), |x| (x.atoms.len(), x.formula.clone()));
                (s.active_tab_index, n, formula)
            };
            // The first sighting only records the key: the list was built
            // by whoever loaded the structure.
            if last.as_ref().is_some_and(|l| *l != key) {
                refresh_atom_list(&c, st.clone(), &nb);
            }
            last = Some(key);
            gtk4::glib::ControlFlow::Continue
        });
    }

    (scroll, atoms_list_container, handles)
}

/// Public helper to rebuild the list of atom colors dynamically.
/// SOTA: adds CN label on poly checkbox, transparency slider per element,
/// and an "Auto-detect Polyhedra" button at the top.
pub fn refresh_atom_list(container: &GtkBox, state: Rc<RefCell<AppState>>, notebook: &Notebook) {
    while let Some(child) = container.first_child() {
        container.remove(&child);
    }

    // Gather scene atoms for CN computation (need rendered atoms, not just structure)
    // We use a dummy scene call here — same pattern as the old basis_dlg before our fix,
    // but here it's fine because it's called once on refresh, not on every click.
    let (scene_atoms, bond_table, poly_max_bond_dist) = {
        let st = state.borrow();
        let tab = st.active_tab();
        let bonds = tab.bond_table();
        let max_dist = tab
            .style
            .polyhedra_settings
            .as_ref()
            .map(|ps| ps.max_bond_dist)
            .unwrap_or(3.5);
        let (atoms, _, _) = crate::rendering::scene::calculate_scene(
            tab, &st.config, 800.0, 600.0, false, None, None,
        );
        (atoms, bonds, max_dist)
    };

    let elements = if let Some(structure) = &state.borrow().active_tab().structure {
        let mut unique: Vec<String> = structure.atoms.iter().map(|a| a.element.clone()).collect();
        unique.sort();
        unique.dedup();
        unique
    } else {
        vec![]
    };

    if elements.is_empty() {
        let lbl = Label::new(Some("(Load file to see elements)"));
        lbl.set_opacity(0.6);
        container.append(&lbl);
        return;
    }

    let nb_weak = notebook.downgrade();

    // ── Molecules (LAMMPS systems with a topology) ───────────────────────────
    if let Some(g) = molecules_group(&state, notebook) {
        container.append(&g);
    }

    // ── Auto-detect button ───────────────────────────────────────────────────
    let btn_auto = Button::with_label("Auto-detect Polyhedra");
    btn_auto.set_tooltip_text(Some(
        "Automatically enable polyhedra for elements with average CN 4–8",
    ));
    btn_auto.set_margin_bottom(6);

    let s_auto = state.clone();
    let nb_auto = nb_weak.clone();
    let scene_atoms_auto = scene_atoms.clone();
    let max_dist_auto = poly_max_bond_dist;

    btn_auto.connect_clicked(move |_| {
        use crate::rendering::polyhedra::auto_detect_polyhedra_elements;
        // The rules as they are now, not as they were when the list was built.
        let bonds = s_auto.borrow().active_tab().bond_table();
        let detected = auto_detect_polyhedra_elements(&scene_atoms_auto, &bonds, max_dist_auto);

        let mut st = s_auto.borrow_mut();
        let tab = st.active_tab_mut();

        if tab.style.polyhedra_settings.is_none() {
            tab.style.polyhedra_settings = Some(crate::config::PolyhedraSettings::default());
        }
        let settings = tab.style.polyhedra_settings.as_mut().unwrap();
        settings.enabled_elements = detected;
        settings.show_polyhedra = !settings.enabled_elements.is_empty();

        drop(st);
        if let Some(nb) = nb_auto.upgrade() {
            if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                da.queue_draw();
            }
        }
    });
    container.append(&btn_auto);

    // ── Polyhedra report ─────────────────────────────────────────────────────
    // Per-polyhedron metrics and linkage, written to Structure Info.
    {
        let btn_report = Button::with_label("Polyhedra report");
        btn_report.set_tooltip_text(Some(
            "Write polyhedron metrics (distortion, volume) and corner/edge/face \
             linkage to Structure Info",
        ));
        btn_report.set_margin_bottom(6);
        let s_rep = state.clone();
        btn_report.connect_clicked(move |_| {
            let st = s_rep.borrow();
            let tab = st.active_tab();
            let (atoms, _, _) =
                crate::rendering::scene::calculate_scene(tab, &st.config, 800.0, 600.0, false, None, None);
            match crate::utils::report::polyhedra_summary(tab, &atoms) {
                Some(text) => console::info_report(&text),
                None => console::log_info(
                    "Polyhedra report: enable polyhedra first (Auto-detect, or pick elements below)",
                ),
            }
        });
        container.append(&btn_report);
    }

    // ── Opacity slider ───────────────────────────────────────────────────────
    // Edits the active tab's copy of the saved polyhedra style; Preferences
    // holds the default for new tabs. Higher = more opaque.
    {
        let trans_row = GtkBox::new(Orientation::Horizontal, 8);
        trans_row.append(
            &Label::builder()
                .label("Poly Opacity:")
                .halign(Align::Start)
                .build(),
        );

        let current = state.borrow().active_tab().style.polyhedra_style.opacity;

        let adj = gtk4::Adjustment::new(current, 0.05, 0.95, 0.05, 0.05, 0.0);
        let trans_scale = gtk4::Scale::new(Orientation::Horizontal, Some(&adj));
        trans_scale.set_digits(2);
        trans_scale.set_draw_value(true);
        trans_scale.set_value_pos(gtk4::PositionType::Right);
        trans_scale.set_hexpand(true);
        trans_scale.add_css_class("thin-slider");

        let s_tr = state.clone();
        let nb_tr = nb_weak.clone();
        trans_scale.connect_value_changed(move |sc| {
            s_tr.borrow_mut().active_tab_mut().style.polyhedra_style.opacity = sc.value();
            if let Some(nb) = nb_tr.upgrade() {
                if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                    da.queue_draw();
                }
            }
        });
        trans_row.append(&trans_scale);
        container.append(&trans_row);
    }

    // ── Colour by ────────────────────────────────────────────────────────────
    // What colours the polyhedra: the element, one chosen colour, or a computed
    // property (distortion, bond length, ...) with a colour scale on the canvas.
    {
        use crate::config::{PolyProperty, PolyhedraColorMode as Mode};

        let color_row = GtkBox::new(Orientation::Horizontal, 8);
        color_row.append(
            &Label::builder()
                .label("Color by:")
                .halign(Align::Start)
                .build(),
        );

        // Index 0 = element, 1 = custom colour, 2.. = PolyProperty::ALL.
        let mut names: Vec<&str> = vec!["Element", "Custom color"];
        names.extend(PolyProperty::ALL.iter().map(|p| p.label()));
        let dd_color = gtk4::DropDown::from_strings(&names);
        dd_color.set_hexpand(true);

        let current_mode = state
            .borrow()
            .active_tab()
            .style
            .polyhedra_settings
            .as_ref()
            .map(|ps| ps.color_mode.clone())
            .unwrap_or(Mode::Element);
        dd_color.set_selected(match &current_mode {
            Mode::Element => 0,
            Mode::Custom(..) => 1,
            Mode::Property(p) => {
                2 + PolyProperty::ALL.iter().position(|q| q == p).unwrap_or(0) as u32
            }
        });

        let btn_poly_color = ColorButton::new();
        let default_poly = match current_mode {
            Mode::Custom(r, g, b) => (r, g, b),
            _ => (0.3, 0.6, 0.9),
        };
        btn_poly_color.set_rgba(&gdk::RGBA::new(
            default_poly.0 as f32,
            default_poly.1 as f32,
            default_poly.2 as f32,
            1.0,
        ));
        btn_poly_color.set_sensitive(dd_color.selected() == 1);

        // One place that turns the two widgets into the tab's colour mode.
        let apply: Rc<dyn Fn()> = {
            let state = state.clone();
            let nb = nb_weak.clone();
            let dd = dd_color.clone();
            let btn = btn_poly_color.clone();
            Rc::new(move || {
                let mode = match dd.selected() {
                    0 => Mode::Element,
                    1 => {
                        let c = btn.rgba();
                        Mode::Custom(c.red() as f64, c.green() as f64, c.blue() as f64)
                    }
                    n => Mode::Property(PolyProperty::ALL[(n as usize - 2).min(5)]),
                };
                {
                    let mut st = state.borrow_mut();
                    let tab = st.active_tab_mut();
                    tab.style
                        .polyhedra_settings
                        .get_or_insert_with(crate::config::PolyhedraSettings::default)
                        .color_mode = mode;
                }
                if let Some(nb) = nb.upgrade() {
                    if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                        da.queue_draw();
                    }
                }
            })
        };
        {
            let apply = apply.clone();
            let btn = btn_poly_color.clone();
            dd_color.connect_selected_notify(move |dd| {
                btn.set_sensitive(dd.selected() == 1);
                apply();
            });
        }
        {
            let apply = apply.clone();
            btn_poly_color.connect_color_set(move |_| apply());
        }

        color_row.append(&dd_color);
        color_row.append(&btn_poly_color);
        container.append(&color_row);
    }

    // ── Max bond distance slider ──────────────────────────────────────────────
    {
        let dist_row = GtkBox::new(Orientation::Horizontal, 8);
        dist_row.append(
            &Label::builder()
                .label("Bond Range (Å):")
                .halign(Align::Start)
                .build(),
        );

        let current_dist = state
            .borrow()
            .active_tab()
            .style
            .polyhedra_settings
            .as_ref()
            .map(|ps| ps.max_bond_dist)
            .unwrap_or(3.5);

        let adj = gtk4::Adjustment::new(current_dist, 1.5, 6.0, 0.1, 0.1, 0.0);
        let dist_scale = gtk4::Scale::new(Orientation::Horizontal, Some(&adj));
        dist_scale.set_digits(1);
        dist_scale.set_draw_value(true);
        dist_scale.set_value_pos(gtk4::PositionType::Right);
        dist_scale.set_hexpand(true);
        dist_scale.add_css_class("thin-slider");

        let s_dist = state.clone();
        let nb_dist = nb_weak.clone();
        dist_scale.connect_value_changed(move |sc| {
            let v = sc.value();
            let mut st = s_dist.borrow_mut();
            let tab = st.active_tab_mut();
            if tab.style.polyhedra_settings.is_none() {
                tab.style.polyhedra_settings = Some(crate::config::PolyhedraSettings::default());
            }
            tab.style.polyhedra_settings.as_mut().unwrap().max_bond_dist = v;
            drop(st);
            if let Some(nb) = nb_dist.upgrade() {
                if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                    da.queue_draw();
                }
            }
        });
        dist_row.append(&dist_scale);
        container.append(&dist_row);
        container.append(&Separator::new(Orientation::Horizontal));
    }

    // ── Per-element rows ─────────────────────────────────────────────────────
    for elem in elements {
        // Outer column: color row + poly row stacked vertically
        let col = GtkBox::new(Orientation::Vertical, 2);
        col.set_margin_bottom(4);

        // --- Color row ---
        let row = GtkBox::new(Orientation::Horizontal, 10);

        let lbl = Label::new(Some(&elem));
        lbl.set_width_chars(3);
        lbl.set_xalign(0.0);
        row.append(&lbl);

        let current_color = {
            let st = state.borrow();
            let tab = st.active_tab();
            if let Some(c) = tab.style.element_colors.get(&elem) {
                *c
            } else {
                get_element_color(&elem, st.config.color_scheme)
            }
        };

        let btn = gtk4::ColorButton::new();
        btn.set_rgba(&gdk::RGBA::new(
            current_color.0 as f32,
            current_color.1 as f32,
            current_color.2 as f32,
            1.0,
        ));

        let s = state.clone();
        let nb_inner = nb_weak.clone();
        let elem_key = elem.clone();
        btn.connect_color_set(move |b| {
            let c = b.rgba();
            let mut st = s.borrow_mut();
            let tab = st.active_tab_mut();
            tab.style.element_colors.insert(
                elem_key.clone(),
                (c.red() as f64, c.green() as f64, c.blue() as f64),
            );
            let e = elem_key.clone();
            tab.style
                .atom_cache
                .borrow_mut()
                .clear_matching(|key| key.starts_with(&format!("{}_", e)));
            if let Some(nb) = nb_inner.upgrade() {
                if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                    da.queue_draw();
                }
            }
        });
        row.append(&btn);

        let btn_reset = Button::with_label("↺");
        let s_r = state.clone();
        let nb_r = nb_weak.clone();
        let elem_key_r = elem.clone();
        let btn_ref = btn.clone();
        btn_reset.connect_clicked(move |_| {
            let mut st = s_r.borrow_mut();
            let scheme = st.config.color_scheme;
            let tab = st.active_tab_mut();
            tab.style.element_colors.remove(&elem_key_r);
            let e = elem_key_r.clone();
            tab.style
                .atom_cache
                .borrow_mut()
                .clear_matching(|key| key.starts_with(&format!("{}_", e)));
            let def = get_element_color(&elem_key_r, scheme);
            btn_ref.set_rgba(&gdk::RGBA::new(
                def.0 as f32,
                def.1 as f32,
                def.2 as f32,
                1.0,
            ));
            if let Some(nb) = nb_r.upgrade() {
                if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                    da.queue_draw();
                }
            }
        });
        row.append(&btn_reset);
        col.append(&row);

        // --- Polyhedra row ---
        let poly_row = GtkBox::new(Orientation::Horizontal, 6);
        poly_row.set_margin_start(3);

        // CN label
        let cn_label = {
            use crate::rendering::polyhedra::average_cn_for_element;
            match average_cn_for_element(&scene_atoms, &elem, &bond_table, poly_max_bond_dist) {
                Some(avg) => Label::new(Some(&format!("CN≈{:.0}", avg))),
                None => Label::new(Some("CN=?")),
            }
        };
        cn_label.set_opacity(0.6);
        cn_label.set_width_chars(6);

        // Polyhedra checkbox
        let is_poly_active = state
            .borrow()
            .active_tab()
            .style
            .polyhedra_settings
            .as_ref()
            .map(|ps| ps.enabled_elements.contains(&elem))
            .unwrap_or(false);

        let check_poly = gtk4::CheckButton::with_label("Polyhedra");
        check_poly.set_active(is_poly_active);

        let s_poly = state.clone();
        let elem_poly = elem.clone();
        let nb_poly = nb_weak.clone();
        check_poly.connect_toggled(move |c| {
            let mut st = s_poly.borrow_mut();
            let tab = st.active_tab_mut();
            if tab.style.polyhedra_settings.is_none() {
                tab.style.polyhedra_settings = Some(crate::config::PolyhedraSettings::default());
            }
            let settings = tab.style.polyhedra_settings.as_mut().unwrap();
            if c.is_active() {
                if !settings.enabled_elements.contains(&elem_poly) {
                    settings.enabled_elements.push(elem_poly.clone());
                }
                settings.show_polyhedra = true;
            } else {
                settings.enabled_elements.retain(|e| e != &elem_poly);
                if settings.enabled_elements.is_empty() {
                    settings.show_polyhedra = false;
                }
            }
            drop(st);
            if let Some(nb) = nb_poly.upgrade() {
                if let Some(da) = crate::ui::get_active_drawing_area(&nb) {
                    da.queue_draw();
                }
            }
        });

        poly_row.append(&cn_label);
        poly_row.append(&check_poly);
        col.append(&poly_row);

        container.append(&col);
    }
}

/// Representation, colouring and hydrogen controls for a tab whose file
/// gave molecules and bonds (LAMMPS). None for any other tab.
fn molecules_group(state: &Rc<RefCell<AppState>>, notebook: &Notebook) -> Option<GtkBox> {
    use crate::state::MolRepr;
    let (repr, by_mol, hide_h, summary) = {
        let st = state.borrow();
        let tab = st.active_tab();
        let t = tab.topology()?;
        let chains = tab.backbones().len();
        let summary = format!(
            "{} molecule(s), {} bonds from the file{}",
            t.n_molecules,
            t.bonds.len(),
            if chains > 0 { format!(", {chains} chain(s)") } else { String::new() }
        );
        (tab.molecular.repr, tab.molecular.color_by_molecule, tab.molecular.hide_hydrogen, summary)
    };

    let vbox = GtkBox::new(Orientation::Vertical, 6);
    vbox.set_margin_start(12);
    vbox.set_margin_end(12);
    vbox.set_margin_bottom(10);
    let info = Label::builder().label(summary.as_str()).halign(Align::Start).wrap(true).build();
    info.add_css_class("dim-label");
    vbox.append(&info);

    let row = GtkBox::new(Orientation::Horizontal, 8);
    row.append(&Label::new(Some("Show:")));
    let dd = DropDown::from_strings(&["Atoms", "Lines", "Backbone tube"]);
    dd.set_hexpand(true);
    dd.set_tooltip_text(Some(
        "Atoms: ball and stick. Lines: bonds only, coloured by atom. \
         Backbone tube: a tube along each chain; small molecules as lines.",
    ));
    dd.set_selected(match repr {
        MolRepr::Atoms => 0,
        MolRepr::Lines => 1,
        MolRepr::Backbone => 2,
    });
    row.append(&dd);
    vbox.append(&row);

    let color = CheckButton::with_label("Colour by molecule");
    color.set_active(by_mol);
    vbox.append(&color);
    let hide = CheckButton::with_label("Hide hydrogens");
    hide.set_active(hide_h);
    vbox.append(&hide);

    let redraw = {
        let nb = notebook.downgrade();
        move || {
            if let Some(da) = nb.upgrade().and_then(|nb| crate::ui::get_active_drawing_area(&nb)) {
                da.queue_draw();
            }
        }
    };
    {
        let (state, redraw) = (Rc::downgrade(state), redraw.clone());
        dd.connect_selected_notify(move |dd| {
            let Some(st) = state.upgrade() else { return };
            st.borrow_mut().active_tab_mut().molecular.repr = match dd.selected() {
                1 => MolRepr::Lines,
                2 => MolRepr::Backbone,
                _ => MolRepr::Atoms,
            };
            redraw();
        });
    }
    {
        let (state, redraw) = (Rc::downgrade(state), redraw.clone());
        color.connect_toggled(move |b| {
            let Some(st) = state.upgrade() else { return };
            st.borrow_mut().active_tab_mut().molecular.color_by_molecule = b.is_active();
            redraw();
        });
    }
    {
        let state = Rc::downgrade(state);
        hide.connect_toggled(move |b| {
            let Some(st) = state.upgrade() else { return };
            st.borrow_mut().active_tab_mut().molecular.hide_hydrogen = b.is_active();
            redraw();
        });
    }

    let g = group("Molecules", &vbox);
    g.set_margin_bottom(8);
    Some(g)
}
