// src/ui/analysis/charge_density_tab.rs
//
// The Charge Density window's page for 2D slices, and the controls it shares
// with the 3D and Profile pages (files, channel, difference). The figure is a
// `rendering::slice_plot` in the user's matplotlib style: the canvas shows it
// as Save Figure writes it, scaled to fit. Every control applies at once:
// the hidden Update button reads them all.

use crate::io::chgcar::{self, ChgcarData, Quantity};
use crate::io::volumetric;
use crate::model::elements::{ColorScheme, get_element_color};
use crate::physics::analysis::charge_density::{get_channel_data, DensityChannel, SlicePlane};
use crate::physics::analysis::slice::{Field, Plane};
use crate::rendering::mpl_style::Style;
use crate::rendering::plot;
use crate::rendering::slice_plot::{self, Area, AtomNames, LineColor, Scale as ValueScale, Slice, SliceView, Subject};
use crate::ui::dos_window::{canvas_message, load_style, style_items};
use crate::utils::console;

use gtk4::prelude::*;
use gtk4::{
    Align, Box, Button, CheckButton, DrawingArea, FileChooserAction,
    FileChooserNative, FileFilter, Frame, Label, Orientation, ResponseType, Scale, Separator,
    SpinButton,
};
use std::cell::{Cell, RefCell};
use std::rc::Rc;

// ---------------------------------------------------------------------------
// State — public so window.rs / menu actions can inject loaded data
// ---------------------------------------------------------------------------

/// Which values a `Field` was made from.
type FieldKey = (usize, usize, usize, bool, DensityChannel, bool);

pub struct ChargeDensityState {
    pub chgcar_a: Option<ChgcarData>,
    pub chgcar_b: Option<ChgcarData>,
    pub difference_mode: bool,
    /// Where the primary CHGCAR was read from (to find the OUTCAR beside it).
    pub path_a: Option<std::path::PathBuf>,
    pub channel: DensityChannel,
    pub normalize: bool,
    pub view: SliceView,
    /// The slice shown, or why there is none.
    slice: Option<Result<Slice, String>>,
    /// The values being cut, kept while only the view changes.
    field: Option<(FieldKey, Rc<Field>)>,
    pub scheme: ColorScheme,
    style: Style,
    style_spec: String,
    // 3D crystal preview
    pub show_3d_atoms: bool,
    pub show_3d_cell: bool,
    pub rot_3d_x: f64,
    pub rot_3d_y: f64,
}

impl Default for ChargeDensityState {
    fn default() -> Self {
        Self {
            chgcar_a: None,
            chgcar_b: None,
            difference_mode: false,
            path_a: None,
            channel: DensityChannel::Total,
            normalize: true,
            view: SliceView::default(),
            slice: None,
            field: None,
            scheme: ColorScheme::default(),
            style: Style::default(),
            style_spec: String::new(),
            show_3d_atoms: false,
            show_3d_cell: false,
            rot_3d_x: 0.45, // ~25° tilt for good initial view
            rot_3d_y: -0.60,
        }
    }
}

impl ChargeDensityState {
    /// Cut the slice again from the current data and view.
    pub fn recompute(&mut self) {
        self.slice = self.cut();
    }

    /// The values of the channel chosen (or their difference) and what they
    /// are; None without a file.
    pub fn source(&mut self) -> Option<Result<(Rc<Field>, Subject), String>> {
        let a = self.chgcar_a.as_ref()?;
        let place = |v: Option<&Vec<f64>>| v.map_or(0, |v| v.as_ptr() as usize);
        let b = self.chgcar_b.as_ref().filter(|_| self.difference_mode);
        if self.difference_mode && b.is_none() {
            return Some(Err("Load the secondary file to show the difference A \u{2212} B.".into()));
        }
        let key: FieldKey =
            (place(Some(&a.charge_total)), place(a.charge_mag.as_ref()), place(b.map(|b| &b.charge_total)), self.difference_mode, self.channel, self.normalize);
        let field = match &self.field {
            Some((k, f)) if *k == key => f.clone(),
            _ => {
                let difference = match b.map(|b| chgcar::compute_difference(a, b)).transpose() {
                    Ok(d) => d,
                    Err(e) => return Some(Err(format!("No difference: {e}."))),
                };
                let source = difference.as_ref().unwrap_or(a);
                let made = get_channel_data(source, self.channel, self.normalize)
                    .ok_or("these data have no spin channels")
                    .and_then(|v| Field::new(v.into_owned(), source.grid, &source.lattice).ok_or("the cell is singular, or the file holds no numbers"));
                match made {
                    Ok(f) => Rc::new(f),
                    Err(e) => return Some(Err(e.into())),
                }
            }
        };
        let about = Subject {
            quantity: a.quantity,
            channel: self.channel,
            normalized: self.normalize,
            difference: self.difference_mode,
            spin_polarized: a.spin_polarized,
            source: self.path_a.as_ref().map(|p| p.display().to_string()).unwrap_or_default(),
        };
        self.field = Some((key, field.clone()));
        Some(Ok((field, about)))
    }

    fn cut(&mut self) -> Option<Result<Slice, String>> {
        let (field, about) = match self.source()? {
            Ok(x) => x,
            Err(e) => return Some(Err(e)),
        };
        let a = self.chgcar_a.as_ref()?;
        let scheme = self.scheme;
        Some(slice_plot::build(&field, &a.atoms, &about, &self.view, &|e| get_element_color(e, scheme), &self.style))
    }

    /// The plot style and its name.
    pub fn plot_style(&self) -> (&Style, &str) {
        (&self.style, &self.style_spec)
    }

    fn shown(&self) -> Option<&Slice> {
        self.slice.as_ref()?.as_ref().ok()
    }

    pub fn active_chgcar(&self) -> Option<ChgcarData> {
        if self.difference_mode {
            let a = self.chgcar_a.as_ref()?;
            let b = self.chgcar_b.as_ref()?;
            chgcar::compute_difference(a, b).ok()
        } else {
            self.chgcar_a.clone()
        }
    }
}

/// How the figure lies on the canvas: pixels per pt and its corner.
#[derive(Clone, Copy, Default)]
struct Placed {
    scale: f64,
    corner: (f64, f64),
    axes: plot::Frame,
}

impl Placed {
    /// The point of the plane (Å) under a canvas position, inside the axes.
    fn plane_point(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let f = &self.axes;
        let (x, y) = ((x - self.corner.0) / self.scale, (y - self.corner.1) / self.scale);
        let inside = self.scale > 0.0 && x >= f.left && x <= f.right && y >= f.top && y <= f.bottom;
        inside.then(|| {
            (
                f.x_min + (x - f.left) / (f.right - f.left) * (f.x_max - f.x_min),
                f.y_min + (f.bottom - y) / (f.bottom - f.top) * (f.y_max - f.y_min),
            )
        })
    }
}

/// Draw the slice's figure into a `w` × `h` canvas right of `left`, as large
/// as it fits.
fn draw_slice(cr: &gtk4::cairo::Context, left: f64, w: f64, h: f64, slice: &Slice, style: &Style) -> Placed {
    cr.set_source_rgb(0.82, 0.82, 0.82);
    cr.paint().ok();
    let panels = std::slice::from_ref(&slice.plot);
    let (fw, fh) = plot::page_size(panels, &[], style);
    let margin = 12.0;
    let scale = ((w - left - 2.0 * margin) / fw).min((h - 2.0 * margin) / fh).max(0.01);
    let corner = (left + (w - left - scale * fw) / 2.0, (h - scale * fh) / 2.0);
    cr.save().ok();
    cr.translate(corner.0, corner.1);
    cr.scale(scale, scale);
    let axes = plot::draw_row(cr, panels, &[], style, None).into_iter().next().unwrap_or_default();
    cr.restore().ok();
    Placed { scale, corner, axes }
}

/// Write the slice's values as a NumPy array (float64, row-major), the top row
/// of the picture first.
fn write_npy(path: &std::path::Path, s: &Slice) -> std::io::Result<()> {
    use std::io::Write;
    let (nx, ny) = (s.samples.x.len(), s.samples.y.len());
    let mut header = format!("{{'descr': '<f8', 'fortran_order': False, 'shape': ({ny}, {nx}), }}");
    // The header and what precedes it fill a multiple of 64 bytes.
    while (10 + header.len() + 1) % 64 != 0 {
        header.push(' ');
    }
    header.push('\n');
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    f.write_all(b"\x93NUMPY\x01\x00")?;
    f.write_all(&(header.len() as u16).to_le_bytes())?;
    f.write_all(header.as_bytes())?;
    for row in s.samples.z.chunks(nx).rev() {
        for v in row {
            f.write_all(&v.to_le_bytes())?;
        }
    }
    f.flush()
}

/// What the numbers of `write_npy` are, and where in the crystal they lie.
fn slice_metadata(s: &Slice, what: &str, unit: &str) -> serde_json::Value {
    let (x, y) = (&s.samples.x, &s.samples.y);
    let span = |v: &[f64]| [v[0], v[v.len() - 1]];
    let xyz = |v: nalgebra::Vector3<f64>| [v.x, v.y, v.z];
    serde_json::json!({
        "quantity": what,
        "unit": unit,
        "shape": [y.len(), x.len()],
        "x_label": s.frame.names.0.clone() + " (Å)",
        "y_label": s.frame.names.1.clone() + " (Å)",
        "x_extent_ang": x[x.len() - 1] - x[0],
        "y_extent_ang": y[y.len() - 1] - y[0],
        "x_range_ang": span(x),
        "y_range_ang": span(y),
        "origin_cartesian_ang": xyz(s.frame.origin),
        "x_direction": xyz(s.frame.u),
        "y_direction": xyz(s.frame.v),
        "cell_outline_ang": s.frame.outline,
        "data_min": s.extremes.0,
        "data_max": s.extremes.1,
        "about": s.plot.provenance,
        "note": "row 0 is the top of the picture (largest y): imshow(data, extent=x_range_ang + y_range_ang). The point (x, y) is at origin + x * x_direction + y * y_direction.",
    })
}

// ---------------------------------------------------------------------------
// 3D crystal preview renderer (orthographic projection via Cairo)
// Drawn as an inset overlay inside the main 2D plot area.
// ---------------------------------------------------------------------------

/// Inset rectangle position and size: bottom-left of the plot area.
fn inset_rect(plot_w: f64, plot_h: f64) -> (f64, f64, f64, f64) {
    let iw = (plot_w * 0.32).clamp(160.0, 260.0);
    let ih = (plot_h * 0.35).clamp(130.0, 220.0);
    let margin = 8.0;
    let ix = margin;
    let iy = plot_h - ih - margin;
    (ix, iy, iw, ih)
}

fn draw_3d_preview(
    cr: &cairo::Context,
    width: f64,
    height: f64,
    state: &ChargeDensityState,
    color_scheme: ColorScheme,
) {
    // Background is drawn by the caller (rounded rect); we just draw content.
    let chgcar = match &state.chgcar_a {
        Some(c) => c,
        None => return,
    };

    let lat = &chgcar.lattice;

    // Rotation matrix from Euler angles (Y then X)
    let (sx, cx) = state.rot_3d_x.sin_cos();
    let (sy, cy) = state.rot_3d_y.sin_cos();

    let frac_to_cart = |f: [f64; 3]| -> [f64; 3] {
        [
            f[0] * lat[0][0] + f[1] * lat[1][0] + f[2] * lat[2][0],
            f[0] * lat[0][1] + f[1] * lat[1][1] + f[2] * lat[2][1],
            f[0] * lat[0][2] + f[1] * lat[1][2] + f[2] * lat[2][2],
        ]
    };

    let center = frac_to_cart([0.5, 0.5, 0.5]);

    let rotate_project = |cart: [f64; 3]| -> (f64, f64, f64) {
        let c = [
            cart[0] - center[0],
            cart[1] - center[1],
            cart[2] - center[2],
        ];
        // Rotate around Y then X
        let x1 = c[0] * cy + c[2] * sy;
        let y1 = c[1];
        let z1 = -c[0] * sy + c[2] * cy;
        let x2 = x1;
        let y2 = y1 * cx - z1 * sx;
        let z2 = y1 * sx + z1 * cx;
        (x2, y2, z2)
    };

    // Bounding box from all 8 cell corners
    let corners_frac: [[f64; 3]; 8] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 1.0, 0.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
        [1.0, 1.0, 1.0],
    ];
    let corners_cart: Vec<[f64; 3]> = corners_frac.iter().map(|f| frac_to_cart(*f)).collect();

    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for c in &corners_cart {
        let (rx, ry, _) = rotate_project(*c);
        min_x = min_x.min(rx);
        max_x = max_x.max(rx);
        min_y = min_y.min(ry);
        max_y = max_y.max(ry);
    }

    let margin = 24.0;
    let range_x = (max_x - min_x).max(1e-6);
    let range_y = (max_y - min_y).max(1e-6);
    let scale = ((width - 2.0 * margin) / range_x).min((height - 2.0 * margin) / range_y);

    let project = |cart: [f64; 3]| -> (f64, f64) {
        let (rx, ry, _) = rotate_project(cart);
        (width / 2.0 + rx * scale, height / 2.0 + ry * scale)
    };

    // ── Draw cell wireframe ──
    if state.show_3d_cell {
        let edges: [(usize, usize); 12] = [
            (0, 1),
            (0, 2),
            (0, 3),
            (1, 4),
            (1, 5),
            (2, 4),
            (2, 6),
            (3, 5),
            (3, 6),
            (4, 7),
            (5, 7),
            (6, 7),
        ];
        cr.set_source_rgba(0.55, 0.65, 0.75, 0.6);
        cr.set_line_width(1.2);
        for &(i, j) in &edges {
            let (x1, y1) = project(corners_cart[i]);
            let (x2, y2) = project(corners_cart[j]);
            cr.move_to(x1, y1);
            cr.line_to(x2, y2);
            let _ = cr.stroke();
        }

        // Axis labels at the ends of a, b, c
        cr.set_font_size(11.0);
        for (idx, label) in [(1, "a"), (2, "b"), (3, "c")] {
            let (px, py) = project(corners_cart[idx]);
            let (ox, oy) = project(corners_cart[0]);
            let dx = px - ox;
            let dy = py - oy;
            let len = (dx * dx + dy * dy).sqrt().max(1.0);
            cr.set_source_rgba(0.9, 0.9, 0.4, 0.9);
            cr.move_to(px + dx / len * 10.0, py + dy / len * 10.0);
            let _ = cr.show_text(label);
        }
    }

    // ── Draw slice plane ──
    let plane_poly = slice_polygon(state);
    if plane_poly.len() >= 3 {
        let projected: Vec<(f64, f64)> = plane_poly
            .iter()
            .map(|f| project(frac_to_cart(*f)))
            .collect();
        cr.move_to(projected[0].0, projected[0].1);
        for p in &projected[1..] {
            cr.line_to(p.0, p.1);
        }
        cr.close_path();
        cr.set_source_rgba(0.3, 0.7, 1.0, 0.22);
        let _ = cr.fill_preserve();
        cr.set_source_rgba(0.4, 0.8, 1.0, 0.65);
        cr.set_line_width(1.5);
        let _ = cr.stroke();
    }

    // ── Draw atoms (painter's algorithm — sort by depth, far first) ──
    if state.show_3d_atoms {
        let mut atom_draw_list: Vec<(f64, f64, f64, String)> = chgcar
            .atoms
            .iter()
            .map(|a| {
                let cart = frac_to_cart(a.frac_coords);
                let (px, py, pz) = rotate_project(cart);
                let sx = width / 2.0 + px * scale;
                let sy = height / 2.0 + py * scale;
                (sx, sy, pz, a.element.clone())
            })
            .collect();
        // Sort far-to-near (larger z = farther in our convention)
        atom_draw_list.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal));

        let atom_r = 5.0;
        for (ax, ay, _, elem) in &atom_draw_list {
            let (r, g, b) = get_element_color(elem, color_scheme);
            cr.new_path();
            cr.arc(*ax, *ay, atom_r, 0.0, 2.0 * std::f64::consts::PI);
            cr.set_source_rgb(r, g, b);
            let _ = cr.fill_preserve();
            cr.set_source_rgba(0.0, 0.0, 0.0, 0.6);
            cr.set_line_width(0.8);
            let _ = cr.stroke();
        }
    }
}

/// The outline of the current slice in the cell (fractional coordinates): the
/// plane's cut through it, or for a plane through atoms the part shown.
fn slice_polygon(state: &ChargeDensityState) -> Vec<[f64; 3]> {
    let (Some(s), Some((_, field))) = (state.shown(), &state.field) else { return Vec::new() };
    let r = &s.frame.rect;
    let corners = [(r.x.0, r.y.0), (r.x.1, r.y.0), (r.x.1, r.y.1), (r.x.0, r.y.1)];
    let points: &[(f64, f64)] = if s.frame.outline.is_empty() { &corners } else { &s.frame.outline };
    points.iter().map(|p| (field.to_frac * s.frame.point(p.0, p.1)).into()).collect()
}

// ---------------------------------------------------------------------------
// GTK error dialog helper
// ---------------------------------------------------------------------------

fn show_error_dialog(parent: Option<&gtk4::Window>, title: &str, message: &str) {
    let dialog = gtk4::MessageDialog::new(
        parent,
        gtk4::DialogFlags::MODAL | gtk4::DialogFlags::DESTROY_WITH_PARENT,
        gtk4::MessageType::Error,
        gtk4::ButtonsType::Close,
        message,
    );
    dialog.set_title(Some(title));
    dialog.connect_response(|d, _| d.close());
    dialog.present();
}

// ---------------------------------------------------------------------------
// Public builder
// ---------------------------------------------------------------------------

pub fn build(app_state: Option<Rc<RefCell<crate::state::AppState>>>) -> Box {
    build_with(app_state, None)
}

/// As `build`, with `initial` (a CHGCAR path) loaded as the primary file.
pub fn build_with(app_state: Option<Rc<RefCell<crate::state::AppState>>>, initial: Option<&std::path::Path>) -> Box {
    let state = Rc::new(RefCell::new(ChargeDensityState::default()));

    let (spec, first_cmap) = app_state
        .as_ref()
        .map(|s| {
            let c = &s.borrow().config;
            (c.plot_style.clone(), c.export_plot.default_colormap)
        })
        .unwrap_or_default();
    {
        let mut s = state.borrow_mut();
        s.style = load_style(&spec);
        s.style_spec = spec.clone();
        s.scheme = app_state.as_ref().map(|s| s.borrow().config.color_scheme).unwrap_or_default();
    }
    let placed = Rc::new(Cell::new(Placed::default()));

    let root = Box::new(Orientation::Horizontal, 10);
    root.set_margin_top(10);
    root.set_margin_bottom(10);
    root.set_margin_start(10);
    root.set_margin_end(10);

    // ---- LEFT: drawing area ----
    let left_pane = Box::new(Orientation::Vertical, 5);
    left_pane.set_hexpand(true);
    left_pane.set_vexpand(true);

    let frame_plot = Frame::new(Some(" Charge Density Slice "));
    let drawing_area = DrawingArea::new();
    drawing_area.set_hexpand(true);
    drawing_area.set_vexpand(true);
    drawing_area.set_content_width(600);
    drawing_area.set_content_height(500);
    frame_plot.set_child(Some(&drawing_area));
    frame_plot.set_vexpand(true);

    // Style and output in a row above the figure, as in the DOS and band
    // windows.
    let (style_specs, style_labels) = style_items(&spec);
    let style_dd = gtk4::DropDown::from_strings(&style_labels.iter().map(String::as_str).collect::<Vec<_>>());
    style_dd.set_tooltip_text(Some(
        "Matplotlib style (Preferences \u{2192} Export / Plot), shared with the DOS and band plots. Your styles in the matplotlib stylelib are listed too.",
    ));
    let btn_export = Button::with_label("Save Figure\u{2026}");
    btn_export.set_tooltip_text(Some("PDF, SVG or PNG, as shown"));
    let btn_export_data = Button::with_label("Export Data\u{2026}");
    btn_export_data.set_tooltip_text(Some("The slice's values as a NumPy array (.npy), and a .json that says what they are and where they lie in the crystal"));
    let btn_script = Button::with_label("Matplotlib Script\u{2026}");
    btn_script.set_tooltip_text(Some("A Python script that draws this figure with matplotlib in the same style, plus its data beside it"));
    let toolbar = Box::new(Orientation::Horizontal, 8);
    toolbar.append(&Label::new(Some("Style")));
    style_dd.set_hexpand(true);
    toolbar.append(&style_dd);
    for b in [&btn_export, &btn_export_data, &btn_script] {
        toolbar.append(b);
    }
    let slice_page = Box::new(Orientation::Vertical, 6);
    slice_page.append(&toolbar);
    slice_page.append(&frame_plot);

    // 2D slice and 3D isosurface views of the same data, chosen by a switcher.
    let scheme = app_state
        .as_ref()
        .map(|s| s.borrow().config.color_scheme)
        .unwrap_or_default();
    let stack = gtk4::Stack::new();
    stack.set_vexpand(true);
    stack.set_transition_type(gtk4::StackTransitionType::Crossfade);
    stack.add_titled(&slice_page, Some("slice"), "Slice (2D)");
    let parts3d = super::charge_density_3d::build(state.clone(), scheme);
    stack.add_titled(&parts3d.page, Some("iso3d"), "3D Isosurface");
    let profile = super::charge_density_profile::build(state.clone());
    stack.add_titled(&profile.page, Some("profile"), "Profile (1D)");
    let switcher = gtk4::StackSwitcher::new();
    switcher.set_stack(Some(&stack));
    switcher.set_halign(Align::Center);
    left_pane.append(&switcher);
    left_pane.append(&stack);

    // Bottom bar: the sliders that shape the picture, for whichever page is
    // shown (homogeneous, so both bars have the same height). The settings
    // chosen once stay in the right pane.
    let bottom_stack = gtk4::Stack::new();
    bottom_stack.set_transition_type(gtk4::StackTransitionType::Crossfade);
    bottom_stack.add_named(&parts3d.bottom, Some("iso3d"));
    bottom_stack.add_named(&profile.bottom, Some("profile"));
    left_pane.append(&bottom_stack);

    let status_label = Label::new(Some("No volumetric file loaded."));
    status_label.set_halign(Align::Start);
    status_label.add_css_class("dim-label");
    left_pane.append(&status_label);
    let pointer_label = Label::new(Some(" "));
    pointer_label.set_halign(Align::Start);
    pointer_label.add_css_class("dim-label");
    pointer_label.add_css_class("numeric");
    left_pane.append(&pointer_label);

    root.append(&left_pane);

    // ---- RIGHT: controls (scrollable) ----
    let scroll = gtk4::ScrolledWindow::new();
    scroll.set_width_request(290);
    scroll.set_vexpand(true);
    scroll.set_policy(gtk4::PolicyType::Never, gtk4::PolicyType::Automatic);

    let right_pane = Box::new(Orientation::Vertical, 8);
    right_pane.set_margin_start(4);
    right_pane.set_margin_end(4);

    // ── Data Files section ──
    let lbl_files = Label::new(Some("Data Files"));
    lbl_files.add_css_class("title-4");
    lbl_files.set_halign(Align::Start);
    right_pane.append(&lbl_files);

    let btn_load_a = Button::with_label("Load Density (primary)");
    right_pane.append(&btn_load_a);

    let label_file_a = Label::new(Some("—"));
    label_file_a.set_halign(Align::Start);
    label_file_a.add_css_class("dim-label");
    right_pane.append(&label_file_a);

    let btn_load_spin = Button::with_label("Load Spin Density (ρ↑ − ρ↓)");
    btn_load_spin.set_sensitive(false);
    btn_load_spin.set_tooltip_text(Some(
        "Attach a spin-polarization file (e.g. QE pp.x plot_num = 6) on the same grid to unlock Spin-up, Spin-down, and Magnetization channels",
    ));
    right_pane.append(&btn_load_spin);

    let label_file_spin = Label::new(Some("—"));
    label_file_spin.set_halign(Align::Start);
    label_file_spin.add_css_class("dim-label");
    right_pane.append(&label_file_spin);

    let check_diff = CheckButton::with_label("Difference mode  (ρ_A − ρ_B)");
    right_pane.append(&check_diff);

    let btn_load_b = Button::with_label("Load Density (secondary)");
    btn_load_b.set_sensitive(false);
    right_pane.append(&btn_load_b);

    let label_file_b = Label::new(Some("—"));
    label_file_b.set_halign(Align::Start);
    label_file_b.add_css_class("dim-label");
    right_pane.append(&label_file_b);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Slice section ──
    let heading = |text: &str| {
        let l = Label::new(Some(text));
        l.add_css_class("title-4");
        l.set_halign(Align::Start);
        l
    };
    let named = |text: &str, w: &gtk4::Widget| {
        let row = Box::new(Orientation::Horizontal, 6);
        let l = Label::new(Some(text));
        l.set_width_chars(9);
        l.set_xalign(0.0);
        w.set_hexpand(true);
        row.append(&l);
        row.append(w);
        row
    };
    right_pane.append(&heading("Slice"));
    let plane_dd = gtk4::DropDown::from_strings(&["XY face", "XZ face", "YZ face", "(h k l) plane", "Through three atoms"]);
    plane_dd.set_tooltip_text(Some("A face of the cell, any lattice plane, or the plane of a bond angle"));
    right_pane.append(&named("Plane", plane_dd.upcast_ref()));

    let hkl_row = Box::new(Orientation::Horizontal, 4);
    let index_spin = |v: f64| {
        let s = SpinButton::with_range(-10.0, 10.0, 1.0);
        s.set_value(v);
        s.set_width_chars(3);
        s.set_hexpand(true);
        s
    };
    let (spin_h, spin_k, spin_l) = (index_spin(1.0), index_spin(1.0), index_spin(0.0));
    for w in [&spin_h, &spin_k, &spin_l] {
        hkl_row.append(w);
    }
    let hkl_box = named("h  k  l", hkl_row.upcast_ref());
    hkl_box.set_visible(false);
    right_pane.append(&hkl_box);

    let atoms_entry = gtk4::Entry::new();
    atoms_entry.set_placeholder_text(Some("e.g. 1, 4, 5"));
    atoms_entry.set_tooltip_text(Some(PLANE_ATOMS_HELP));
    let atoms_box = named("Atoms", atoms_entry.upcast_ref());
    atoms_box.set_visible(false);
    right_pane.append(&atoms_box);

    let area_dd = gtk4::DropDown::from_strings(&["One cell", "Full rectangle", "2 \u{d7} larger", "3 \u{d7} larger"]);
    area_dd.set_tooltip_text(Some("One cell: the plane's cut through it. Otherwise a rectangle filled with the periodic images"));
    right_pane.append(&named("Show", area_dd.upcast_ref()));

    // The position slider sits under the plot.
    let pos_label = Label::new(Some("Position: 0.500"));
    let pos_adj = gtk4::Adjustment::new(0.5, 0.0, 1.0, 0.005, 0.1, 0.0);
    let pos_scale = Scale::new(Orientation::Horizontal, Some(&pos_adj));
    pos_scale.set_draw_value(false);
    pos_scale.set_hexpand(true);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Density Channel ──
    let lbl_ch = Label::new(Some("Density Channel"));
    lbl_ch.add_css_class("title-4");
    lbl_ch.set_halign(Align::Start);
    right_pane.append(&lbl_ch);

    let ch_box = Box::new(Orientation::Vertical, 4);
    let radio_total = CheckButton::with_label("Total  (ρ↑ + ρ↓)");
    radio_total.set_active(true);
    let radio_up = CheckButton::with_label("Spin-up  (ρ↑)");
    let radio_down = CheckButton::with_label("Spin-down  (ρ↓)");
    let radio_mag = CheckButton::with_label("Magnetization  (ρ↑ − ρ↓)");
    radio_up.set_group(Some(&radio_total));
    radio_down.set_group(Some(&radio_total));
    radio_mag.set_group(Some(&radio_total));
    radio_up.set_sensitive(false);
    radio_down.set_sensitive(false);
    radio_mag.set_sensitive(false);
    ch_box.append(&radio_total);
    ch_box.append(&radio_up);
    ch_box.append(&radio_down);
    ch_box.append(&radio_mag);
    right_pane.append(&ch_box);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Colours ──
    right_pane.append(&heading("Colours"));
    let check_map = CheckButton::with_label("Colour map");
    check_map.set_active(true);
    check_map.set_tooltip_text(Some("Off: contour lines only"));
    right_pane.append(&check_map);
    let cmap_names: Vec<&'static str> = crate::rendering::mpl_cmaps::NAMES.to_vec();
    let mut items = vec!["Automatic".to_string()];
    // Diverging maps with blue for the negative side, as matplotlib users write them.
    let cmap_specs: Vec<String> = std::iter::once(String::new())
        .chain(cmap_names.iter().map(|n| if matches!(*n, "RdBu" | "RdYlBu") { format!("{n}_r") } else { n.to_string() }))
        .collect();
    items.extend(cmap_specs[1..].iter().cloned());
    let cmap_dd = gtk4::DropDown::from_strings(&items.iter().map(String::as_str).collect::<Vec<_>>());
    cmap_dd.set_tooltip_text(Some("Automatic: the plot style's map (viridis unless it says otherwise), and red\u{2013}white\u{2013}blue for data with two signs"));
    // Preferences' default: Viridis (automatic), Plasma, Blue\u{2013}White\u{2013}Red, Grayscale.
    // White belongs at zero, so the diverging one is for data with two signs.
    let wanted = ["", "plasma", "", "gray"].get(first_cmap).copied().unwrap_or("");
    let signed_cmap = if first_cmap == 2 { "bwr" } else { "RdBu_r" };
    cmap_dd.set_selected(cmap_specs.iter().position(|n| n == wanted).unwrap_or(0) as u32);
    right_pane.append(&named("Map", cmap_dd.upcast_ref()));
    let scale_dd = gtk4::DropDown::from_strings(&["Linear", "Logarithmic"]);
    right_pane.append(&named("Scale", scale_dd.upcast_ref()));
    let range_row = Box::new(Orientation::Horizontal, 4);
    let limit = |tip: &str| {
        let e = gtk4::Entry::new();
        e.set_placeholder_text(Some("auto"));
        e.set_width_chars(6);
        e.set_max_width_chars(8);
        e.set_hexpand(true);
        e.set_tooltip_text(Some(tip));
        e
    };
    let (min_entry, max_entry) = (
        limit("Lowest value of the colour scale. Empty: from the whole cell, so it stays the same when the plane moves"),
        limit("Highest value of the colour scale. Empty: from the whole cell, leaving out the peaks at the nuclei; the colour bar ends in a point where values lie beyond it"),
    );
    range_row.append(&min_entry);
    range_row.append(&Label::new(Some("to")));
    range_row.append(&max_entry);
    right_pane.append(&named("Range", range_row.upcast_ref()));
    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Contours ──
    right_pane.append(&heading("Contours"));
    let iso_count_label = Label::new(Some("Contours: 8"));
    let adj_iso = gtk4::Adjustment::new(8.0, 0.0, 30.0, 1.0, 5.0, 0.0);
    let iso_scale = Scale::new(Orientation::Horizontal, Some(&adj_iso));
    iso_scale.set_draw_value(false);
    iso_scale.set_hexpand(true);
    iso_scale.set_tooltip_text(Some("About how many levels; they are placed at round values"));
    {
        let bar = Box::new(Orientation::Vertical, 4);
        bar.set_valign(Align::Center);
        for (l, w) in [(&pos_label, &pos_scale), (&iso_count_label, &iso_scale)] {
            l.set_width_chars(16);
            l.set_xalign(0.0);
            let row = Box::new(Orientation::Horizontal, 8);
            row.set_margin_start(6);
            row.set_margin_end(6);
            row.append(l);
            row.append(w);
            bar.append(&row);
        }
        bottom_stack.add_named(&bar, Some("slice"));
        bottom_stack.set_visible_child_name("slice");
    }
    let spacing_dd = gtk4::DropDown::from_strings(&["Linear", "Logarithmic (1, 2, 5, 10 \u{2026})"]);
    right_pane.append(&named("Spacing", spacing_dd.upcast_ref()));
    let iso_entry = gtk4::Entry::new();
    iso_entry.set_placeholder_text(Some("e.g. 0.05, 0.1, 0.5"));
    iso_entry.set_tooltip_text(Some("These levels instead of the automatic ones"));
    right_pane.append(&named("Levels", iso_entry.upcast_ref()));
    let line_row = Box::new(Orientation::Horizontal, 4);
    let line_dd = gtk4::DropDown::from_strings(&["Auto", "Black", "White"]);
    line_dd.set_tooltip_text(Some("Auto: black or white, whichever shows on the colour below"));
    line_dd.set_hexpand(true);
    let width_spin = SpinButton::with_range(0.2, 4.0, 0.1);
    width_spin.set_digits(1);
    width_spin.set_value(state.borrow().style.contour_width);
    width_spin.set_tooltip_text(Some("Line width, pt. A plot style sets its own when you choose it"));
    line_row.append(&line_dd);
    line_row.append(&width_spin);
    right_pane.append(&named("Lines", line_row.upcast_ref()));
    let check_values = CheckButton::with_label("Write values on the lines");
    right_pane.append(&check_values);
    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Atom Overlay ──
    right_pane.append(&heading("Atoms"));
    let check_atoms = CheckButton::with_label("Show atoms near the plane");
    check_atoms.set_active(true);
    check_atoms.set_tooltip_text(Some("Filled: in the plane. Open: within the distance below"));
    right_pane.append(&check_atoms);
    let names_dd = gtk4::DropDown::from_strings(&["None", "Element", "Element and number"]);
    names_dd.set_selected(1);
    right_pane.append(&named("Names", names_dd.upcast_ref()));
    let check_bonds = CheckButton::with_label("Bonds between them");
    check_bonds.set_tooltip_text(Some("Between atoms shown, at VESTA's default bond lengths"));
    right_pane.append(&check_bonds);
    let tol_spin = SpinButton::with_range(0.01, 5.0, 0.05);
    tol_spin.set_digits(2);
    tol_spin.set_value(SliceView::default().tolerance);
    tol_spin.set_tooltip_text(Some("Largest distance from the plane, \u{c5}"));
    right_pane.append(&named("Within (\u{c5})", tol_spin.upcast_ref()));
    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── 3D Preview controls ──
    let lbl_3d = Label::new(Some("Where it cuts"));
    lbl_3d.add_css_class("title-4");
    lbl_3d.set_halign(Align::Start);
    right_pane.append(&lbl_3d);

    let check_3d_atoms = CheckButton::with_label("Atoms in 3D");
    right_pane.append(&check_3d_atoms);

    let check_3d_cell = CheckButton::with_label("Cell and plane in 3D");
    right_pane.append(&check_3d_cell);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Normalization ──
    let check_normalize = CheckButton::with_label("Normalize to e/Å³");
    check_normalize.set_active(true);
    right_pane.append(&check_normalize);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Action buttons ──
    let btn_update = Button::with_label("Update Plot");
    btn_update.add_css_class("suggested-action");
    right_pane.append(&btn_update);

    scroll.set_child(Some(&right_pane));
    root.append(&scroll);

    // ========================================================================
    // Signal connections
    // ========================================================================

    // Draw function
    {
        let st = state.clone();
        let placed_draw = placed.clone();
        drawing_area.set_draw_func(move |_, cr, w, h| {
            let wf = w as f64;
            let hf = h as f64;
            let st = st.borrow();
            let scheme = st.scheme;
            if let Some(slice) = st.shown() {
                // The inset has a column of its own, left of the figure.
                let inset = st.show_3d_atoms || st.show_3d_cell;
                let left = if inset { inset_rect(wf, hf).2 + 8.0 } else { 0.0 };
                placed_draw.set(draw_slice(cr, left, wf, hf, slice, &st.style));
                // ── 3D inset overlay (bottom-left corner) ──
                if st.show_3d_atoms || st.show_3d_cell {
                    let (ix, iy, iw, ih) = inset_rect(wf, hf);
                    // Rounded-rect background
                    let r = 6.0;
                    cr.new_sub_path();
                    cr.arc(ix + iw - r, iy + r, r, -std::f64::consts::FRAC_PI_2, 0.0);
                    cr.arc(
                        ix + iw - r,
                        iy + ih - r,
                        r,
                        0.0,
                        std::f64::consts::FRAC_PI_2,
                    );
                    cr.arc(
                        ix + r,
                        iy + ih - r,
                        r,
                        std::f64::consts::FRAC_PI_2,
                        std::f64::consts::PI,
                    );
                    cr.arc(
                        ix + r,
                        iy + r,
                        r,
                        std::f64::consts::PI,
                        3.0 * std::f64::consts::FRAC_PI_2,
                    );
                    cr.close_path();
                    cr.set_source_rgba(0.08, 0.08, 0.11, 0.88);
                    let _ = cr.fill_preserve();
                    cr.set_source_rgba(0.4, 0.5, 0.6, 0.5);
                    cr.set_line_width(1.0);
                    let _ = cr.stroke();
                    // Clip + translate for the 3D draw
                    cr.save().ok();
                    cr.rectangle(ix, iy, iw, ih);
                    cr.clip();
                    cr.translate(ix, iy);
                    draw_3d_preview(cr, iw, ih, &st, scheme);
                    cr.restore().ok();
                }
            } else {
                placed_draw.set(Placed::default());
                let why = match &st.slice {
                    Some(Err(e)) => e.as_str(),
                    _ => "Load a volumetric file (CHGCAR, LOCPOT, ELFCAR, XSF, Cube, QE pp.x)",
                };
                canvas_message(cr, wf, hf, why);
            }
        });
    }

    // Inject primary volumetric data (with any auto-paired spin file)
    let inject_primary = {
        let st = state.clone();
        let lbl = label_file_a.clone();
        let lbl_spin = label_file_spin.clone();
        let btn_spin = btn_load_spin.clone();
        let status = status_label.clone();
        let rt = radio_total.clone();
        let ru = radio_up.clone();
        let rd = radio_down.clone();
        let rm = radio_mag.clone();
        let da = drawing_area.clone();
        let (norm, title, update) = (check_normalize.clone(), lbl_ch.clone(), btn_update.clone());
        Rc::new(move |loaded: volumetric::LoadedVolumetric, path: std::path::PathBuf| {
            let volumetric::LoadedVolumetric { data, paired_path, prefer_magnetization } = loaded;
            let density = data.quantity == Quantity::Density;
            title.set_text(if density { "Density Channel" } else { "Channel" });
            for (radio, name) in [&rt, &ru, &rd, &rm].into_iter().zip(channel_names(data.quantity, data.spin_polarized)) {
                radio.set_label(Some(&name));
            }
            norm.set_sensitive(density);
            let filename = path.file_name().unwrap_or_default().to_string_lossy().to_string();
            let spin = data.spin_polarized;
            let n_atoms = data.atoms.len();
            status.set_text(&format!(
                "Grid {}×{}×{} | {} atoms | {}",
                data.grid[0],
                data.grid[1],
                data.grid[2],
                n_atoms,
                if spin {
                    "Spin-polarized"
                } else {
                    "Non-spin-polarized"
                }
            ));
            lbl.set_text(&filename);
            // A spin density has nothing to add to a potential or ELF.
            btn_spin.set_sensitive(density);
            if let Some(ref sp) = paired_path {
                let sp_name = sp.file_name().unwrap_or_default().to_string_lossy().to_string();
                lbl_spin.set_text(&format!("Paired: {sp_name}"));
                crate::utils::console::log_info(&format!("Charge Density: paired spin channel from {sp_name}"));
            } else if spin {
                lbl_spin.set_text("Built-in (spin-polarized)");
            } else {
                lbl_spin.set_text("—");
            }
            ru.set_sensitive(spin);
            rd.set_sensitive(spin);
            rm.set_sensitive(spin);
            let initial_channel = if spin && prefer_magnetization {
                DensityChannel::Magnetization
            } else {
                DensityChannel::Total
            };
            {
                let mut s = st.borrow_mut();
                s.channel = initial_channel;
                s.chgcar_a = Some(data);
                s.path_a = Some(path);
            }
            // Either switch may already be on: read the controls anyway.
            if initial_channel == DensityChannel::Magnetization { &rm } else { &rt }.set_active(true);
            update.emit_clicked();
            da.queue_draw();
        })
    };

    // Load primary volumetric button
    {
        let inject = inject_primary.clone();
        let st = state.clone();
        btn_load_a.connect_clicked(move |btn| {
            let native = chgcar_chooser(
                btn.root()
                    .and_then(|r| r.downcast::<gtk4::Window>().ok())
                    .as_ref(),
            );
            let start = st.borrow().path_a.as_ref().and_then(|p| p.parent().map(std::path::Path::to_path_buf));
            let inject2 = inject.clone();
            let btn_weak = btn.downgrade();
            native.connect_response(move |d, resp| {
                if resp == ResponseType::Accept {
                    if let Some(path) = d.file().and_then(|f| f.path()) {
                        match volumetric::parse_with_meta(path.to_str().unwrap_or("")) {
                            Ok(loaded) => inject2(loaded, path.clone()),
                            Err(e) => {
                                let parent_win = btn_weak
                                    .upgrade()
                                    .and_then(|b| b.root())
                                    .and_then(|r| r.downcast::<gtk4::Window>().ok());
                                show_error_dialog(
                                    parent_win.as_ref(),
                                    "Volumetric Load Error",
                                    &format!("Failed to parse volumetric file:\n{}", e),
                                );
                            }
                        }
                    }
                }
            });
            crate::utils::file_chooser::show_in(&native, start.as_deref());
        });
    }

    // Load separate spin-polarization density (ρ↑ − ρ↓, e.g. QE pp.x plot_num = 6)
    {
        let st = state.clone();
        let lbl_spin = label_file_spin.clone();
        let status = status_label.clone();
        let ru = radio_up.clone();
        let rd = radio_down.clone();
        let rm = radio_mag.clone();
        let da = drawing_area.clone();
        btn_load_spin.connect_clicked(move |btn| {
            let native = chgcar_chooser(
                btn.root()
                    .and_then(|r| r.downcast::<gtk4::Window>().ok())
                    .as_ref(),
            );
            native.set_title("Open Spin Density (ρ↑ − ρ↓)");
            let start = st.borrow().path_a.as_ref().and_then(|p| p.parent().map(std::path::Path::to_path_buf));
            let (st2, lbl_spin2, status2, ru2, rd2, rm2, da2) = (
                st.clone(),
                lbl_spin.clone(),
                status.clone(),
                ru.clone(),
                rd.clone(),
                rm.clone(),
                da.clone(),
            );
            let btn_weak = btn.downgrade();
            native.connect_response(move |d, resp| {
                if resp != ResponseType::Accept {
                    return;
                }
                let Some(path) = d.file().and_then(|f| f.path()) else { return };
                let parent_win = || {
                    btn_weak
                        .upgrade()
                        .and_then(|b| b.root())
                        .and_then(|r| r.downcast::<gtk4::Window>().ok())
                };
                match volumetric::parse_single(path.to_str().unwrap_or("")) {
                    Ok(spin_data) => {
                        let mut s = st2.borrow_mut();
                        let Some(ref mut primary) = s.chgcar_a else { return };
                        if spin_data.quantity != Quantity::Density {
                            show_error_dialog(
                                parent_win().as_ref(),
                                "Not a Spin Density",
                                &format!("This file holds a {}, not a spin density.", spin_data.quantity.name()),
                            );
                            return;
                        }
                        if !volumetric::compatible_grid(primary, &spin_data) {
                            show_error_dialog(
                                parent_win().as_ref(),
                                "Incompatible Spin Grid",
                                &format!(
                                    "Spin density grid ({}×{}×{}, {} atoms) does not match primary density ({}×{}×{}, {} atoms) or cell.",
                                    spin_data.grid[0],
                                    spin_data.grid[1],
                                    spin_data.grid[2],
                                    spin_data.atoms.len(),
                                    primary.grid[0],
                                    primary.grid[1],
                                    primary.grid[2],
                                    primary.atoms.len(),
                                ),
                            );
                            return;
                        }
                        primary.charge_mag = Some(spin_data.charge_total);
                        primary.spin_polarized = true;
                        let grid = primary.grid;
                        let n_atoms = primary.atoms.len();
                        s.recompute();
                        drop(s);
                        let sp_name = path.file_name().unwrap_or_default().to_string_lossy().to_string();
                        lbl_spin2.set_text(&sp_name);
                        status2.set_text(&format!(
                            "Grid {}×{}×{} | {} atoms | Spin-polarized",
                            grid[0], grid[1], grid[2], n_atoms
                        ));
                        ru2.set_sensitive(true);
                        rd2.set_sensitive(true);
                        rm2.set_sensitive(true);
                        crate::utils::console::log_info(&format!("Charge Density: attached spin density from {sp_name}"));
                        da2.queue_draw();
                    }
                    Err(e) => {
                        show_error_dialog(
                            parent_win().as_ref(),
                            "Spin Density Load Error",
                            &format!("Failed to parse spin density file:\n{}", e),
                        );
                    }
                }
            });
            crate::utils::file_chooser::show_in(&native, start.as_deref());
        });
    }

    // Difference mode toggle
    {
        let btn_b = btn_load_b.clone();
        check_diff.connect_toggled(move |cb| btn_b.set_sensitive(cb.is_active()));
    }

    // Load secondary CHGCAR
    {
        let st = state.clone();
        let lbl = label_file_b.clone();
        let status = status_label.clone();
        let da = drawing_area.clone();
        let (update, diff) = (btn_update.clone(), check_diff.clone());

        btn_load_b.connect_clicked(move |btn| {
            let native = chgcar_chooser(
                btn.root()
                    .and_then(|r| r.downcast::<gtk4::Window>().ok())
                    .as_ref(),
            );
            let st2 = st.clone();
            let lbl2 = lbl.clone();
            let status2 = status.clone();
            let da2 = da.clone();
            let (update2, diff2) = (update.clone(), diff.clone());
            let btn_weak = btn.downgrade();

            native.connect_response(move |d, resp| {
                if resp == ResponseType::Accept {
                    if let Some(path) = d.file().and_then(|f| f.path()) {
                        match volumetric::parse(path.to_str().unwrap_or("")) {
                            Ok(data) => {
                                // Grids or quantities that do not match have
                                // no difference: say so now, not by a blank plot.
                                let refused = st2.borrow().chgcar_a.as_ref().and_then(|a| chgcar::difference_refused(a, &data));
                                if let Some(why) = refused {
                                    let parent_win =
                                        btn_weak.upgrade().and_then(|b| b.root()).and_then(|r| r.downcast::<gtk4::Window>().ok());
                                    show_error_dialog(parent_win.as_ref(), "No Difference", &format!("These two files cannot be subtracted: {why}."));
                                    return;
                                }
                                lbl2.set_text(
                                    &path.file_name().unwrap_or_default().to_string_lossy(),
                                );
                                status2.set_text("Secondary volumetric file loaded.");
                                st2.borrow_mut().chgcar_b = Some(data);
                                // Show the difference straight away.
                                if diff2.is_active() {
                                    update2.emit_clicked();
                                }
                            }
                            Err(e) => {
                                let parent_win = btn_weak
                                    .upgrade()
                                    .and_then(|b| b.root())
                                    .and_then(|r| r.downcast::<gtk4::Window>().ok());
                                show_error_dialog(
                                    parent_win.as_ref(),
                                    "Volumetric Load Error",
                                    &format!("Failed to parse secondary volumetric file:\n{}", e),
                                );
                            }
                        }
                        da2.queue_draw();
                    }
                }
            });
            crate::utils::file_chooser::show(&native);
        });
    }

    // ── 3D inset: mouse drag to rotate (on the main drawing area) ──
    {
        let st = state.clone();
        let da = drawing_area.clone();
        let drag = gtk4::GestureDrag::new();
        let drag_start_rot = Rc::new(RefCell::new((0.0f64, 0.0f64)));
        let drag_in_inset = Rc::new(RefCell::new(false));

        let ds = drag_start_rot.clone();
        let di = drag_in_inset.clone();
        let st2 = st.clone();
        let da2 = da.clone();
        drag.connect_drag_begin(move |_, x, y| {
            let wf = da2.width() as f64;
            let hf = da2.height() as f64;
            let (ix, iy, iw, ih) = inset_rect(wf, hf);
            let s = st2.borrow();
            let in_inset = (s.show_3d_atoms || s.show_3d_cell)
                && s.chgcar_a.is_some()
                && x >= ix
                && x <= ix + iw
                && y >= iy
                && y <= iy + ih;
            *di.borrow_mut() = in_inset;
            if in_inset {
                *ds.borrow_mut() = (s.rot_3d_y, s.rot_3d_x);
            }
        });

        let ds2 = drag_start_rot.clone();
        let di2 = drag_in_inset.clone();
        drag.connect_drag_update(move |_, dx, dy| {
            if !*di2.borrow() {
                return;
            }
            let start = *ds2.borrow();
            let mut s = st.borrow_mut();
            s.rot_3d_y = start.0 + dx * 0.008;
            s.rot_3d_x = start.1 + dy * 0.008;
            drop(s);
            da.queue_draw();
        });

        drawing_area.add_controller(drag);
    }

    // ── 3D preview: checkbox toggles ──
    {
        let st = state.clone();
        let da = drawing_area.clone();
        check_3d_atoms.connect_toggled(move |cb| {
            st.borrow_mut().show_3d_atoms = cb.is_active();
            da.queue_draw();
        });
    }
    {
        let st = state.clone();
        let da = drawing_area.clone();
        check_3d_cell.connect_toggled(move |cb| {
            st.borrow_mut().show_3d_cell = cb.is_active();
            da.queue_draw();
        });
    }

    // What the pointer is on.
    {
        let (st, placed, label) = (state.clone(), placed.clone(), pointer_label.clone());
        let motion = gtk4::EventControllerMotion::new();
        let show = move |at: Option<(f64, f64)>| {
            let st = st.borrow();
            let text = at.and_then(|(x, y)| placed.get().plane_point(x, y)).zip(st.shown()).zip(st.field.as_ref()).map(|(((x, y), s), (_, field))| {
                let f = field.to_frac * s.frame.point(x, y);
                let unit = st.chgcar_a.as_ref().map_or("", |a| channel_unit(a.quantity, st.channel, st.normalize));
                format!("({x:.2}, {y:.2}) \u{c5}   fractional ({:.3}, {:.3}, {:.3})   {:.5} {unit}", f.x, f.y, f.z, field.at(f))
            });
            label.set_text(text.as_deref().unwrap_or(" "));
        };
        let show = Rc::new(show);
        let on = show.clone();
        motion.connect_motion(move |_, x, y| on(Some((x, y))));
        motion.connect_leave(move |_| show(None));
        drawing_area.add_controller(motion);
    }

    // Update: read all controls.
    {
        let st = state.clone();
        let da = drawing_area.clone();
        let status = status_label.clone();
        let (plane_dd, area_dd, pos_adj, pos_label, pos_scale) =
            (plane_dd.clone(), area_dd.clone(), pos_adj.clone(), pos_label.clone(), pos_scale.clone());
        let (spin_h, spin_k, spin_l, atoms_entry) = (spin_h.clone(), spin_k.clone(), spin_l.clone(), atoms_entry.clone());
        let (hkl_box, atoms_box) = (hkl_box.clone(), atoms_box.clone());
        let (radio_up, radio_down, radio_mag) = (radio_up.clone(), radio_down.clone(), radio_mag.clone());
        let (check_diff, check_normalize, check_map, check_values, check_atoms, check_bonds) =
            (check_diff.clone(), check_normalize.clone(), check_map.clone(), check_values.clone(), check_atoms.clone(), check_bonds.clone());
        let (cmap_dd, scale_dd, min_entry, max_entry) = (cmap_dd.clone(), scale_dd.clone(), min_entry.clone(), max_entry.clone());
        let (adj_iso, iso_count_label, spacing_dd, iso_entry) = (adj_iso.clone(), iso_count_label.clone(), spacing_dd.clone(), iso_entry.clone());
        let (line_dd, width_spin, names_dd, tol_spin) = (line_dd.clone(), width_spin.clone(), names_dd.clone(), tol_spin.clone());

        btn_update.connect_clicked(move |_| {
            let mut s = st.borrow_mut();
            let kind = plane_dd.selected();
            hkl_box.set_visible(kind == 3);
            atoms_box.set_visible(kind == 4);
            pos_scale.set_sensitive(kind != 4);
            let position = pos_adj.value();
            pos_label.set_text(&if kind == 4 { "Position: \u{2014}".to_string() } else { format!("Position: {position:.3}") });
            iso_count_label.set_text(&format!("Contours: {}", adj_iso.value() as usize));
            let plane = match kind {
                3 => Ok(Plane::Hkl { hkl: [spin_h.value_as_int(), spin_k.value_as_int(), spin_l.value_as_int()], offset: position }),
                4 => plane_atoms(&atoms_entry.text(), s.chgcar_a.as_ref().map_or(0, |a| a.atoms.len())).map(Plane::Atoms),
                k => Ok(Plane::Axis { plane: [SlicePlane::XY, SlicePlane::XZ, SlicePlane::YZ][k.min(2) as usize], position }),
            };
            s.channel = if radio_up.is_active() {
                DensityChannel::SpinUp
            } else if radio_down.is_active() {
                DensityChannel::SpinDown
            } else if radio_mag.is_active() {
                DensityChannel::Magnetization
            } else {
                DensityChannel::Total
            };
            s.difference_mode = check_diff.is_active();
            s.normalize = check_normalize.is_active();
            let scale = |d: &gtk4::DropDown| if d.selected() == 1 { ValueScale::Log } else { ValueScale::Linear };
            s.view = SliceView {
                plane: plane.as_ref().copied().unwrap_or(s.view.plane),
                area: match area_dd.selected() {
                    0 => Area::Cell,
                    k => Area::Rectangle(k as f64),
                },
                map: check_map.is_active(),
                scale: scale(&scale_dd),
                range: (number(&min_entry), number(&max_entry)),
                signed_cmap: signed_cmap.into(),
                cmap: cmap_specs.get(cmap_dd.selected() as usize).cloned().unwrap_or_default(),
                levels: adj_iso.value() as usize,
                level_scale: scale(&spacing_dd),
                custom: parse_levels(&iso_entry.text()),
                line_width: Some(width_spin.value()),
                line_color: [LineColor::Auto, LineColor::Black, LineColor::White][line_dd.selected().min(2) as usize],
                level_labels: check_values.is_active(),
                atoms: check_atoms.is_active(),
                names: [AtomNames::None, AtomNames::Element, AtomNames::Numbered][names_dd.selected().min(2) as usize],
                bonds: check_bonds.is_active(),
                tolerance: tol_spin.value(),
            };
            s.recompute();
            if let (Err(e), true) = (&plane, s.chgcar_a.is_some()) {
                s.slice = Some(Err(e.clone()));
            }
            status.set_text(&slice_status(&s));
            da.queue_draw();
        });
    }

    // Every setting applies as soon as it changes: re-run the (now hidden)
    // Update Plot logic, which reads all controls. The 3D page follows the
    // same state by itself.
    btn_update.set_visible(false);
    {
        let apply = {
            let b = btn_update.clone();
            Rc::new(move || b.emit_clicked())
        };
        for c in [&radio_total, &radio_up, &radio_down, &radio_mag] {
            let apply = apply.clone();
            c.connect_toggled(move |c| {
                if c.is_active() {
                    apply();
                }
            });
        }
        for c in [&check_normalize, &check_atoms, &check_map, &check_values, &check_bonds] {
            let apply = apply.clone();
            c.connect_toggled(move |_| apply());
        }
        for s in [&spin_h, &spin_k, &spin_l, &width_spin, &tol_spin] {
            let apply = apply.clone();
            s.connect_value_changed(move |_| apply());
        }
        for d in [&plane_dd, &area_dd, &cmap_dd, &scale_dd, &spacing_dd, &line_dd, &names_dd] {
            let apply = apply.clone();
            d.connect_selected_notify(move |_| apply());
        }
        for a in [&pos_adj, &adj_iso] {
            let apply = apply.clone();
            a.connect_value_changed(move |_| apply());
        }
        for e in [&iso_entry, &min_entry, &max_entry, &atoms_entry] {
            let apply = apply.clone();
            e.connect_changed(move |_| apply());
        }
        {
            let (apply, st, app_st, width_spin) = (apply.clone(), state.clone(), app_state.clone(), width_spin.clone());
            style_dd.connect_selected_notify(move |d| {
                let Some(spec) = style_specs.get(d.selected() as usize) else { return };
                if let Some(app) = &app_st {
                    let mut app = app.borrow_mut();
                    if app.config.plot_style != *spec {
                        app.config.plot_style = spec.clone();
                        app.save_config();
                    }
                }
                {
                    let mut s = st.borrow_mut();
                    s.style = load_style(spec);
                    s.style_spec = spec.clone();
                }
                let width = st.borrow().style.contour_width;
                width_spin.set_value(width);
                apply();
            });
        }
        check_diff.connect_toggled(move |_| apply());
    }

    // The profile reads the same data, after the handler above has set them.
    {
        let (refresh, stack) = (profile.refresh.clone(), stack.downgrade());
        btn_update.connect_clicked(move |_| {
            if stack.upgrade().and_then(|s| s.visible_child_name()).is_some_and(|n| n == "profile") {
                refresh();
            }
        });
    }

    // Save the figure, its script or its data.
    for (button, title, ext) in [
        (&btn_export, "Save Figure", "pdf"),
        (&btn_script, "Save Matplotlib Script (its data are written beside it)", "py"),
        (&btn_export_data, "Export Data (NumPy .npy)", "npy"),
    ] {
        let st = state.clone();
        button.connect_clicked(move |btn| {
            let (stem, dir) = {
                let s = st.borrow();
                if s.shown().is_none() {
                    return;
                }
                let path = s.path_a.clone().unwrap_or_default();
                let stem = path.file_stem().map(|n| n.to_string_lossy().to_string()).unwrap_or_else(|| "density".into());
                (stem, path.parent().map(std::path::Path::to_path_buf))
            };
            let window = btn.root().and_then(|r| r.downcast::<gtk4::Window>().ok());
            let native = FileChooserNative::new(Some(title), window.as_ref(), FileChooserAction::Save, Some("Save"), Some("Cancel"));
            native.set_current_name(&format!("{stem}_slice.{ext}"));
            let st = st.clone();
            native.connect_response(move |d, resp| {
                if resp != ResponseType::Accept {
                    return;
                }
                let Some(path) = d.file().and_then(|f| f.path()) else { return };
                match save_slice(&st.borrow(), &path, ext) {
                    Ok(()) => console::log_info(&format!("Saved {}", path.display())),
                    Err(e) => console::log_error(&format!("Could not save {}: {e}", path.display())),
                }
            });
            crate::utils::file_chooser::show_in(&native, dir.as_deref());
        });
    }

    // Off the slice page the right pane keeps the shared sections (files,
    // channel, Update Plot) and swaps the slice controls for the page's.
    {
        let shared: Vec<gtk4::Widget> = vec![
            lbl_files.clone().upcast(),
            btn_load_a.clone().upcast(),
            label_file_a.clone().upcast(),
            btn_load_spin.clone().upcast(),
            label_file_spin.clone().upcast(),
            check_diff.clone().upcast(),
            btn_load_b.clone().upcast(),
            label_file_b.clone().upcast(),
            lbl_ch.clone().upcast(),
            ch_box.clone().upcast(),
            btn_update.clone().upcast(),
        ];
        let controls = parts3d.controls.clone();
        right_pane.insert_child_after(&controls, Some(&ch_box));
        controls.set_visible(false);
        let of_profile = profile.controls.clone();
        right_pane.insert_child_after(&of_profile, Some(&ch_box));
        of_profile.set_visible(false);
        let mut only_2d: Vec<gtk4::Widget> = Vec::new();
        let mut child = right_pane.first_child();
        while let Some(w) = child {
            if !shared.contains(&w) && w != controls.clone().upcast::<gtk4::Widget>() && w != of_profile.clone().upcast::<gtk4::Widget>() {
                only_2d.push(w.clone());
            }
            child = w.next_sibling();
        }
        let bottom_stack = bottom_stack.clone();
        let refresh = profile.refresh.clone();
        stack.connect_visible_child_name_notify(move |s| {
            let page = s.visible_child_name().map_or("slice".to_string(), |n| n.to_string());
            bottom_stack.set_visible_child_name(&page);
            for w in &only_2d {
                w.set_visible(page == "slice");
            }
            controls.set_visible(page == "iso3d");
            of_profile.set_visible(page == "profile");
            if page == "profile" {
                refresh();
            }
        });
    }

    if let Some(path) = initial {
        match volumetric::parse_with_meta(&path.to_string_lossy()) {
            Ok(loaded) => inject_primary(loaded, path.to_path_buf()),
            Err(e) => crate::utils::console::log_error(&format!("Could not read {}: {e}", path.display())),
        }
        if let Some(out) = std::env::var_os("CVIEW_CD_SNAPSHOT") {
            let view = std::env::var("CVIEW_CD_VIEW").unwrap_or_default();
            let option = |key: &str| view.split(';').find_map(|p| Some(p.strip_prefix(key)?.trim_start_matches('=').to_string()));
            if let Some(v) = option("hkl") {
                let h: Vec<f64> = v.split(',').filter_map(|t| t.parse().ok()).collect();
                for (w, v) in [&spin_h, &spin_k, &spin_l].into_iter().zip(h) {
                    w.set_value(v);
                }
                plane_dd.set_selected(3);
            }
            if let Some(v) = option("atoms") {
                atoms_entry.set_text(&v);
                plane_dd.set_selected(4);
            }
            for (key, d) in [("face", &plane_dd), ("area", &area_dd), ("scale", &scale_dd), ("spacing", &spacing_dd), ("names", &names_dd)] {
                if let Some(k) = option(key).and_then(|v| v.parse().ok()) {
                    d.set_selected(k);
                }
            }
            if let Some(v) = option("at").and_then(|v| v.parse().ok()) {
                pos_adj.set_value(v);
            }
            if let Some(v) = option("levels").and_then(|v| v.parse().ok()) {
                adj_iso.set_value(v);
            }
            check_values.set_active(option("values").is_some());
            check_map.set_active(option("nomap").is_none());
            check_3d_cell.set_active(option("inset").is_some());
            if option("mag").is_some() {
                radio_mag.set_active(true);
            }
            check_bonds.set_active(option("bonds").is_some());
            // "profile", "profile=1" (along b), "line=1,4", "smooth=3.1".
            let wanted = option("profile");
            let of_page = (wanted.is_some() || option("line").is_some()).then(|| profile.handle.clone());
            if let Some(h) = &of_page {
                stack.set_visible_child_name("profile");
                if let Some(a) = wanted.and_then(|v| v.parse().ok()) {
                    h.along.set_selected(a);
                }
                if let Some(v) = option("line") {
                    h.atoms.set_text(&v);
                    h.along.set_selected(3);
                }
                if let Some(v) = option("smooth").and_then(|v| v.parse().ok()) {
                    h.smooth.set_value(v);
                }
            }
            snapshot_when_drawn(&root, &state, of_page, out.into());
        }
        if let Some(out) = std::env::var_os("CVIEW_CD_FIGURE") {
            stack.set_visible_child_name("iso3d");
            super::charge_density_3d::run_figure_script(
                parts3d.handle.clone(),
                out.into(),
                std::env::var_os("CVIEW_CD_SCENE").map(Into::into),
            );
        }
    }

    root
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/// The channel switches' names: total, spin up, spin down, up − down.
fn channel_names(q: Quantity, spin_polarized: bool) -> [String; 4] {
    let s = q.symbol();
    let (whole, difference) = match q {
        Quantity::Density => (format!("Total  ({s}↑ + {s}↓)"), "Magnetization"),
        _ if spin_polarized => (format!("Average  (({s}↑ + {s}↓)/2)"), "Difference"),
        Quantity::Potential => ("Local potential  (V)".into(), "Difference"),
        Quantity::Elf => ("ELF".into(), "Difference"),
    };
    [whole, format!("Spin-up  ({s}↑)"), format!("Spin-down  ({s}↓)"), format!("{difference}  ({s}↑ − {s}↓)")]
}

pub fn chgcar_chooser(parent: Option<&gtk4::Window>) -> FileChooserNative {
    let native = FileChooserNative::new(
        Some("Open Volumetric Data"),
        parent,
        FileChooserAction::Open,
        Some("Open"),
        Some("Cancel"),
    );
    let filter = FileFilter::new();
    filter.set_name(Some("Volumetric data (CHGCAR, LOCPOT, ELFCAR, *.xsf, *.cube, QE pp.x)"));
    filter.add_pattern("CHGCAR");
    filter.add_pattern("CHGCAR*");
    filter.add_pattern("LOCPOT*");
    filter.add_pattern("ELFCAR*");
    filter.add_pattern("*.chgcar");
    filter.add_pattern("*.xsf");
    filter.add_pattern("*.XSF");
    filter.add_pattern("*.cube");
    filter.add_pattern("*.cub");
    filter.add_pattern("*.pp");
    native.add_filter(&filter);
    let all = FileFilter::new();
    all.set_name(Some("All files"));
    all.add_pattern("*");
    native.add_filter(&all);
    native
}

/// Debugging aid: `CVIEW_CD_SNAPSHOT=out.png [CVIEW_CD_VIEW="hkl=1,1,0;at=0.5;values"]
/// cview CHGCAR` opens this page on the file, saves the whole window, and the
/// slice as Save Figure (`out.fig.pdf`) and Matplotlib Script (`out.fig.py`)
/// write it, and quits. The view sets controls: face (0-4, entry of Plane),
/// hkl, atoms, at, area, scale, spacing, names (menu entries from 0), levels,
/// values, nomap, mag, inset, bonds; profile, line and smooth show the Profile
/// page and save that instead.
fn snapshot_when_drawn(
    root: &Box,
    state: &Rc<RefCell<ChargeDensityState>>,
    profile: Option<super::charge_density_profile::Handle>,
    out: std::path::PathBuf,
) {
    let (root, state) = (root.downgrade(), state.clone());
    let mut waited = 0;
    gtk4::glib::timeout_add_local(std::time::Duration::from_millis(250), move || {
        waited += 1;
        if waited < 5 {
            return gtk4::glib::ControlFlow::Continue;
        }
        if let Some(w) = root.upgrade().and_then(|r| r.root()).and_then(|r| r.downcast::<gtk4::Window>().ok()) {
            let window = crate::ui::trajectory_player::save_window_png(&w, &out);
            let s = state.borrow();
            let saved = match &profile {
                Some(h) => window.and_then(|_| {
                    ["pdf", "png", "py", "csv"].iter().try_for_each(|ext| h.save(&out.with_extension(format!("fig.{ext}")), ext))
                }),
                None => window
                .and_then(|_| save_slice(&s, &out.with_extension("fig.pdf"), "pdf"))
                .and_then(|_| save_slice(&s, &out.with_extension("fig.png"), "png"))
                .and_then(|_| save_slice(&s, &out.with_extension("fig.py"), "py"))
                .and_then(|_| save_slice(&s, &out.with_extension("fig.npy"), "npy")),
            };
            match saved {
                Ok(()) => console::log_info(&format!("Saved {}", out.display())),
                Err(e) => console::log_error(&format!("Could not save {}: {e}", out.display())),
            }
        }
        if let Some(app) = gtk4::gio::Application::default() {
            app.quit();
        }
        gtk4::glib::ControlFlow::Break
    });
}

const PLANE_ATOMS_HELP: &str = "Three atoms by number, from 1 in the file's order, e.g. a metal and two of its neighbours: the plane goes \
     through them, with the line from the first to the second level. Element and number under Names shows the numbers";

/// The three atoms typed for a plane through them (of `n` in the file).
fn plane_atoms(text: &str, n: usize) -> Result<[usize; 3], String> {
    let ids: Vec<usize> = text
        .split(|c: char| c == ',' || c == ';' || c.is_whitespace())
        .filter(|t| !t.is_empty())
        .map(|t| t.trim_start_matches(|c: char| c.is_alphabetic()).parse::<usize>().map_err(|_| format!("'{t}' is not an atom's number")))
        .collect::<Result<_, _>>()?;
    match ids.as_slice() {
        [a, b, c] => match ids.iter().find(|i| **i == 0 || **i > n) {
            Some(i) => Err(format!("there is no atom {i}: they are numbered 1 to {n}")),
            None => Ok([a - 1, b - 1, c - 1]),
        },
        _ => Err("Type the numbers of three atoms under Atoms, e.g. 1, 4, 5.".into()),
    }
}

/// The number typed, None when there is none (then the entry is marked,
/// unless it is empty).
fn number(e: &gtk4::Entry) -> Option<f64> {
    let text = e.text().trim().replace('\u{2212}', "-");
    let v = text.parse::<f64>().ok().filter(|v| v.is_finite());
    if v.is_none() && !text.is_empty() {
        e.add_css_class("error");
    } else {
        e.remove_css_class("error");
    }
    v
}

fn parse_levels(text: &str) -> Vec<f64> {
    text.split([',', ';']).filter_map(|t| t.trim().replace('\u{2212}', "-").parse::<f64>().ok()).filter(|v| v.is_finite()).collect()
}

/// The unit of the values shown.
fn channel_unit(q: Quantity, channel: DensityChannel, normalize: bool) -> &'static str {
    match (q, channel, normalize) {
        (Quantity::Density, DensityChannel::Magnetization, true) => "\u{3bc}B/\u{c5}\u{b3}",
        (Quantity::Density, DensityChannel::Magnetization, false) => "\u{3bc}B",
        (Quantity::Density, _, false) => "e",
        _ => q.unit(),
    }
}

/// One line about the slice shown.
fn slice_status(s: &ChargeDensityState) -> String {
    let Some(a) = &s.chgcar_a else { return "No volumetric file loaded.".into() };
    let file = format!("Grid {}\u{d7}{}\u{d7}{}, {} atoms", a.grid[0], a.grid[1], a.grid[2], a.atoms.len());
    match &s.slice {
        Some(Ok(slice)) => {
            let unit = channel_unit(a.quantity, s.channel, s.normalize);
            let n = slice.plot.contours.as_ref().map_or(0, |c| c.levels.len());
            format!("{file}  |  in view {:.4} \u{2026} {:.4} {unit}  |  {n} contours, {} atoms", slice.extremes.0, slice.extremes.1, slice.plot.atoms.len())
        }
        Some(Err(e)) => format!("{file}  |  {e}"),
        None => file,
    }
}

/// Write the slice as `ext`: "py" its matplotlib script, "npy" its data,
/// else the figure in the format of the path's own extension.
fn save_slice(s: &ChargeDensityState, path: &std::path::Path, ext: &str) -> Result<(), String> {
    let slice = s.shown().ok_or("there is no slice")?;
    let panels = std::slice::from_ref(&slice.plot);
    // A map needs more than matplotlib's default 100 dpi to print well.
    let mut style = s.style.clone();
    style.savefig_dpi = style.savefig_dpi.max(300.0);
    match ext {
        "py" => plot::script_row(panels, &[], &style, &s.style_spec).write(path).map(|_| ()).map_err(|e| e.to_string()),
        "npy" => {
            let path = path.with_extension("npy");
            write_npy(&path, slice).map_err(|e| e.to_string())?;
            let a = s.chgcar_a.as_ref().ok_or("there is no file")?;
            let about = slice_metadata(slice, &s.channel.title(a.quantity, a.spin_polarized), channel_unit(a.quantity, s.channel, s.normalize));
            let text = serde_json::to_string_pretty(&about).map_err(|e| e.to_string())?;
            std::fs::write(path.with_extension("json"), text + "\n").map_err(|e| e.to_string())
        }
        _ => plot::save_row(path, panels, &[], &style),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::chgcar::ChgcarAtom;

    fn state() -> ChargeDensityState {
        let n = [12, 10, 8];
        let atoms = vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.0, 0.5, 0.5]];
        let a = ChgcarData {
            lattice: [[4.0, 0.0, 0.0], [-2.0, 3.4641, 0.0], [0.0, 0.0, 6.0]],
            grid: n,
            quantity: Quantity::Density,
            charge_total: (0..n[0] * n[1] * n[2]).map(|k| 80.0 + (k % 12) as f64).collect(),
            charge_mag: None,
            spin_polarized: false,
            atoms: atoms.into_iter().map(|f| ChgcarAtom { element: "Ti".into(), frac_coords: f }).collect(),
            species: vec!["Ti".into()],
        };
        ChargeDensityState { chgcar_a: Some(a), ..Default::default() }
    }

    #[test]
    fn typed_atoms_and_levels() {
        assert_eq!(plane_atoms("1, 4 5", 9), Ok([0, 3, 4]));
        assert_eq!(plane_atoms("Ti1;O4;O5", 9), Ok([0, 3, 4]));
        assert!(plane_atoms("1, 2", 9).is_err() && plane_atoms("1,2,x", 9).is_err());
        assert!(plane_atoms("1, 2, 12", 9).unwrap_err().contains("no atom 12"));
        assert_eq!(parse_levels("0.1, \u{2212}2;3e-2, x"), vec![0.1, -2.0, 0.03]);
    }

    #[test]
    fn a_slice_follows_its_controls_and_says_what_is_wrong() {
        let mut s = state();
        s.recompute();
        let first = s.shown().unwrap().range;
        // The values are read once, and again when the channel changes.
        let field = s.field.as_ref().unwrap().1.clone();
        s.view.plane = Plane::Hkl { hkl: [1, 0, 1], offset: 0.3 };
        s.recompute();
        assert!(Rc::ptr_eq(&field, &s.field.as_ref().unwrap().1));
        assert_eq!(s.shown().unwrap().range, first, "the colours stay when the plane moves");
        s.normalize = false;
        s.recompute();
        assert!(!Rc::ptr_eq(&field, &s.field.as_ref().unwrap().1));
        s.channel = DensityChannel::SpinUp;
        s.recompute();
        assert!(s.shown().is_none() && slice_status(&s).contains("no spin channels"));
        s.channel = DensityChannel::Total;
        s.difference_mode = true;
        s.recompute();
        assert!(slice_status(&s).contains("secondary file"));
    }

    #[test]
    fn exported_data_say_where_they_are() {
        let mut s = state();
        s.view.plane = Plane::Axis { plane: SlicePlane::XY, position: 0.25 };
        s.recompute();
        let path = std::env::temp_dir().join(format!("cview_slice_{}.npy", std::process::id()));
        save_slice(&s, &path, "npy").unwrap();
        let bytes = std::fs::read(&path).unwrap();
        let about: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path.with_extension("json")).unwrap()).unwrap();
        for p in [path.clone(), path.with_extension("json")] {
            std::fs::remove_file(p).unwrap();
        }
        let header = u16::from_le_bytes([bytes[8], bytes[9]]) as usize + 10;
        assert_eq!(header % 64, 0);
        let (ny, nx) = (about["shape"][0].as_u64().unwrap() as usize, about["shape"][1].as_u64().unwrap() as usize);
        assert_eq!(bytes.len(), header + 8 * nx * ny);
        // The last row is y = 0; its middle is (a/2, 0) + the outline's overhang.
        let slice = s.shown().unwrap();
        let at = |r: usize, c: usize| f64::from_le_bytes(bytes[header + 8 * (r * nx + c)..][..8].try_into().unwrap());
        assert_eq!(at(ny - 1, nx / 2), slice.samples.z[nx / 2]);
        assert_eq!(about["origin_cartesian_ang"][2].as_f64(), Some(1.5));
        assert_eq!(about["unit"], "e/\u{c5}\u{b3}");
    }
}
