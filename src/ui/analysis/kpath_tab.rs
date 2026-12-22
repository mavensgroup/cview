// src/ui/analysis/kpath_tab.rs

use crate::physics::analysis::{kpath, symmetry};
use crate::state::AppState;
use crate::ui::style::{card_body, group, surface};
use crate::utils::task::{self, JobHandle};
use gtk4::prelude::*;
use gtk4::{
    Align, Box, Button, DrawingArea, EventControllerScroll, EventControllerScrollFlags, Frame, Grid,
    GestureDrag, Label, Orientation, ScrolledWindow, TextView,
};
use std::cell::RefCell;
use std::rc::Rc;

/// Line-mode subdivisions per segment in the exported KPOINTS file.
const KPOINTS_INTERSECTIONS: u32 = 20;

struct ViewerState {
    rot_x: f64,
    rot_y: f64,
    zoom: f64,
}

/// The Band Path page. The path needs a symmetry search, which takes
/// minutes on a large cell, so it is found on a worker and the page filled in
/// when it arrives; above `QUICK_SEARCH_ATOMS` atoms only when asked.
pub fn build(state: Rc<RefCell<AppState>>) -> Box {
    let holder = Box::new(Orientation::Vertical, 0);
    holder.set_hexpand(true);
    holder.set_vexpand(true);
    let (structure, tolerance) = {
        let st = state.borrow();
        (st.active_tab().structure.clone(), st.config.symmetry_tolerance)
    };
    let Some(structure) = structure else {
        holder.append(&page(Err("No structure loaded.".into())));
        return holder;
    };
    let n = structure.atoms.len();

    // The job lives as long as the page: dropping it cancels the delivery.
    let job: Rc<RefCell<Option<JobHandle>>> = Rc::default();
    let start = {
        let (holder, job) = (holder.downgrade(), job.clone());
        move || {
            let Some(page_box) = holder.upgrade() else { return };
            clear(&page_box);
            page_box.append(&message("Finding the band path…"));
            let s = structure.clone();
            let holder = holder.clone();
            *job.borrow_mut() = Some(task::spawn(
                move |_| Some(kpath::calculate_kpath(&s, tolerance)),
                move |result| {
                    if let Some(page_box) = holder.upgrade() {
                        clear(&page_box);
                        page_box.append(&page(result));
                    }
                },
            ));
        }
    };
    holder.connect_destroy(move |_| drop(job.borrow_mut().take()));

    if n > symmetry::QUICK_SEARCH_ATOMS {
        let ask = Box::new(Orientation::Vertical, 12);
        ask.set_valign(Align::Center);
        ask.set_vexpand(true);
        ask.append(&message(&format!(
            "{n} atoms: on a cell this large the symmetry search behind the band path can take minutes, \
             and once started it runs to the end."
        )));
        let button = Button::builder().label("Find Band Path").halign(Align::Center).build();
        button.connect_clicked(move |_| start());
        ask.append(&button);
        holder.append(&ask);
    } else {
        start();
    }
    holder
}

fn clear(b: &Box) {
    while let Some(child) = b.first_child() {
        b.remove(&child);
    }
}

fn message(text: &str) -> Label {
    let label = Label::builder()
        .label(text)
        .wrap(true)
        .justify(gtk4::Justification::Center)
        .hexpand(true)
        .vexpand(true)
        .margin_start(40)
        .margin_end(40)
        .build();
    label.add_css_class("dim-label");
    label
}

/// The page for a path found, or for why there is none.
fn page(result: Result<kpath::KPathResult, String>) -> Box {
    let root = Box::new(Orientation::Horizontal, 15);
    root.set_margin_top(15);
    root.set_margin_bottom(15);
    root.set_margin_start(15);
    root.set_margin_end(15);

    let res = match result {
        Err(e) => {
            let label = Label::builder().label(&e).wrap(true).hexpand(true).build();
            root.append(&label);
            return root;
        }
        Ok(res) => res,
    };
    {
        // ================= LEFT PANE: 3D Visualization =================
        let left_pane = Box::new(Orientation::Vertical, 5);
        left_pane.set_hexpand(true);
        let frame_vis = Frame::new(Some("Brillouin Zone & K-Path"));

        let da = DrawingArea::new();
        da.set_content_height(400);
        da.set_content_width(400);
        da.set_vexpand(true);

        let view_state = Rc::new(RefCell::new(ViewerState {
            rot_x: 0.2,
            rot_y: 0.2,
            zoom: 1.0,
        }));

        // Mouse Drag (rotation)
        let gesture = GestureDrag::new();
        let vs_clone = view_state.clone();
        let da_clone = da.clone();
        gesture.connect_drag_update(move |_, x, y| {
            let mut vs = vs_clone.borrow_mut();
            vs.rot_y += x * 0.01;
            vs.rot_x += y * 0.01;
            da_clone.queue_draw();
        });
        da.add_controller(gesture);

        // Scroll Wheel (zoom)
        let scroll_ctl = EventControllerScroll::new(EventControllerScrollFlags::VERTICAL);
        let vs_scroll = view_state.clone();
        let da_scroll = da.clone();
        scroll_ctl.connect_scroll(move |_, _, dy| {
            let mut vs = vs_scroll.borrow_mut();
            let factor = if dy < 0.0 { 1.1 } else { 1.0 / 1.1 };
            vs.zoom = (vs.zoom * factor).clamp(0.1, 20.0);
            da_scroll.queue_draw();
            gtk4::glib::Propagation::Stop
        });
        da.add_controller(scroll_ctl);

        // Pre-compute the bounding radius of all geometry for auto-scaling
        let mut max_extent: f64 = 0.0;
        for (start, end) in &res.bz_lines {
            for p in [start, end] {
                let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                if r > max_extent {
                    max_extent = r;
                }
            }
        }
        for kp in &res.kpoints {
            let p = kp.coords_cart;
            let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
            if r > max_extent {
                max_extent = r;
            }
        }
        // Ensure we don't divide by zero
        if max_extent < 1e-12 {
            max_extent = 1.0;
        }

        // Drawing
        let res_rc = Rc::new(res.clone());
        let res_draw = res_rc.clone();

        da.set_draw_func(move |_, cr, w, h| {
            // 1. White Background
            cr.set_source_rgb(1.0, 1.0, 1.0);
            cr.paint().unwrap();

            let vs = view_state.borrow();
            let center_x = w as f64 / 2.0;
            let center_y = h as f64 / 2.0;

            // 2. Auto-scale: fit the bounding sphere into ~35% of the widget,
            //    then apply user zoom on top.
            let base_scale = (w as f64).min(h as f64) * 0.35 / max_extent;
            let scale = base_scale * vs.zoom;

            // Simple 3D projection
            let project = |p: [f64; 3]| -> (f64, f64) {
                let x = p[0];
                let y = p[1];
                let z = p[2];
                // Rotate around X
                let y_rot = y * vs.rot_x.cos() - z * vs.rot_x.sin();
                let z_rot = y * vs.rot_x.sin() + z * vs.rot_x.cos();
                // Rotate around Y
                let x_final = x * vs.rot_y.cos() + z_rot * vs.rot_y.sin();
                let y_final = y_rot;
                (center_x + x_final * scale, center_y - y_final * scale)
            };

            // 3. Draw Wireframe (BZ)
            cr.set_source_rgba(0.2, 0.2, 0.2, 1.0);
            cr.set_line_width(1.5);
            for (start, end) in &res_draw.bz_lines {
                let (x1, y1) = project(*start);
                let (x2, y2) = project(*end);
                cr.move_to(x1, y1);
                cr.line_to(x2, y2);
            }
            cr.stroke().unwrap();

            // 4. Draw Path Segments
            cr.set_source_rgba(0.84, 0.0, 0.0, 1.0);
            cr.set_line_width(2.5);

            for segment in &res_draw.path_segments {
                if segment.is_empty() {
                    continue;
                }
                let (sx, sy) = project(segment[0].coords_cart);
                cr.move_to(sx, sy);

                for pt in segment.iter().skip(1) {
                    let (px, py) = project(pt.coords_cart);
                    cr.line_to(px, py);
                }
            }
            cr.stroke().unwrap();

            // 5. Draw Labels
            cr.set_source_rgba(0.0, 0.84, 0.84, 1.0);
            for pt in &res_draw.kpoints {
                let (px, py) = project(pt.coords_cart);
                cr.arc(px, py, 4.0, 0.0, 2.0 * std::f64::consts::PI);
                cr.fill().unwrap();

                cr.move_to(px + 6.0, py - 6.0);
                cr.set_font_size(16.0);
                cr.show_text(&pt.label).unwrap();
            }
        });

        frame_vis.set_child(Some(&da));
        left_pane.append(&frame_vis);
        root.append(&left_pane);

        // ================= RIGHT PANE: VASP KPOINTS =================
        let right_pane = Box::new(Orientation::Vertical, 10);
        right_pane.set_width_request(super::CONTROL_PANE_WIDTH);

        // Generate Path String manually for display
        let mut path_display = String::new();
        for (i, segment) in res.path_segments.iter().enumerate() {
            if i > 0 {
                path_display.push_str(" | ");
            }
            let seg_str: Vec<String> = segment.iter().map(|p| p.label.clone()).collect();
            path_display.push_str(&seg_str.join("-"));
        }

        // Read-only facts as key/value rows in one card: dim key, plain value.
        let info = Grid::new();
        info.set_column_spacing(12);
        info.set_row_spacing(6);
        for (row, (key, value)) in [
            ("Space group", res.spacegroup_str.as_str()),
            ("Lattice", res.lattice_type.as_str()),
            ("Path", path_display.as_str()),
        ]
        .into_iter()
        .enumerate()
        {
            let k = Label::builder()
                .label(key)
                .halign(Align::Start)
                .valign(Align::Start)
                .build();
            k.add_css_class("cview-caption");
            // max_width_chars: a long path must wrap, not widen the column.
            let v = Label::builder()
                .label(value)
                .halign(Align::Start)
                .wrap(true)
                .max_width_chars(24)
                .selectable(true)
                .build();
            info.attach(&k, 0, row as i32, 1, 1);
            info.attach(&v, 1, row as i32, 1, 1);
        }
        let info_body = card_body(8);
        info_body.set_margin_top(12);
        info_body.append(&info);
        right_pane.append(&surface(&info_body));

        // Coordinates in another cell's basis give wrong bands, silently.
        if !res.own_cell {
            let note = Label::builder()
                .label(
                    "The cell in this tab is not primitive. These coordinates are for the primitive one: switch with \
                     Structure > Toggle Primitive/Conventional before saving the structure for the band run.",
                )
                .wrap(true)
                .xalign(0.0)
                .max_width_chars(34)
                .build();
            note.add_css_class("cview-caption");
            right_pane.append(&note);
        }

        let tv = TextView::builder()
            .monospace(true)
            .editable(false)
            .vexpand(true)
            .build();

        // The comment line names the cell the coordinates are for (KP-10):
        // with another one the band structure is silently wrong.
        let mut vasp_str = String::new();
        vasp_str.push_str(if res.own_cell {
            "k-path (Setyawan-Curtarolo) - valid ONLY for the cell it was made from, saved from CView\n"
        } else {
            "k-path (Setyawan-Curtarolo) - valid ONLY for the primitive cell CView gives (Structure > Toggle Primitive/Conventional)\n"
        });
        vasp_str.push_str(&format!("{KPOINTS_INTERSECTIONS} ! intersections\n"));
        vasp_str.push_str("Line_mode\n");
        vasp_str.push_str("Reciprocal\n");

        for segment in &res.path_segments {
            for i in 0..segment.len().saturating_sub(1) {
                let p1 = &segment[i];
                let p2 = &segment[i + 1];
                vasp_str.push_str(&format!(
                    "{:.6} {:.6} {:.6} ! {}\n",
                    p1.coords_frac[0], p1.coords_frac[1], p1.coords_frac[2], p1.label
                ));
                vasp_str.push_str(&format!(
                    "{:.6} {:.6} {:.6} ! {}\n\n",
                    p2.coords_frac[0], p2.coords_frac[1], p2.coords_frac[2], p2.label
                ));
            }
        }
        tv.buffer().set_text(&vasp_str);

        let scroll = ScrolledWindow::builder().child(&tv).vexpand(true).build();
        scroll.add_css_class("cview-text");
        scroll.set_overflow(gtk4::Overflow::Hidden); // clip to the rounded corners
        let txt_body = card_body(8);
        txt_body.set_vexpand(true);
        txt_body.append(&scroll);
        let card_txt = group("VASP KPOINTS", &txt_body);
        card_txt.set_vexpand(true);

        right_pane.append(&card_txt);
        root.append(&right_pane);
    }

    root
}
