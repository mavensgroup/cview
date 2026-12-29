// src/ui/fermi_window.rs
//
// Post-process → Fermi Surface: reads a BXSF (both spins of a pair) and shows
// each band's surface inside the first Brillouin zone on the GPU
// (`rendering::gl`). The sheets take the plot style's cycle colours, or the
// Fermi velocity as a colour map. The energy can be moved off E_F.
//
// Save Figure writes PDF, SVG or PNG at the style's figure size: the picture
// rendered at `savefig.dpi`, with the legend, the colour bar and the names of
// the zone's special points as vectors (`plot::save_picture`).

use crate::model::fermi::FermiData;
use crate::physics::analysis::fermi_surface::{sheet, special_points, Sheet, Zone};
use crate::rendering::gl::{loader, Camera, ExportRequest, GlBackend, GpuBackend, Material, MeshData};
use crate::rendering::mpl_style::{self as mpl, Style};
use crate::rendering::plot::{self, Norm, Picture};
use crate::rendering::{figure, mpl_cmaps};
use crate::state::AppState;
use crate::ui::dos_window::{load_style, markup_check, style_items, switch_box};
use crate::utils::console;
use gtk4::prelude::*;
use gtk4::{
    glib, Align as GtkAlign, ApplicationWindow, Box as GtkBox, Button, CheckButton, DrawingArea, DropDown, FileChooserAction,
    FileChooserNative, FileFilter, FlowBox, GLArea, Label, Orientation, Overlay, ResponseType, Scale, Window,
};
use nalgebra::{UnitQuaternion, Vector3, Vector4};
use std::cell::{Cell, RefCell};
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::Arc;

/// The zone's radius on the GPU, whatever the file's unit.
const RADIUS: f64 = 5.0;
/// Bands that come this near E_F are offered, eV.
const NEAR: f64 = 1.0;
/// How far the energy can be moved from E_F, eV.
const REACH: f64 = 2.0;
/// Room for the names of points round the zone, of its size.
const MARGIN: f64 = 0.09;

struct Page {
    data: Option<Arc<FermiData>>,
    zone: Option<Arc<Zone>>,
    /// The zone's special points: names and all their places, in the file's
    /// unit.
    points: Vec<(String, Vec<Vector3<f64>>)>,
    path: Option<PathBuf>,
    /// The bands offered (places in `data.bands`), and whether each is on.
    listed: Vec<(usize, bool)>,
    /// The surface of every band of the file at the energy shown.
    sheets: Vec<Sheet>,
    /// eV from E_F.
    offset: f64,
    velocity: bool,
    opacity: f64,
    names: bool,
    camera: Camera,
    needs_fit: bool,
    backend: Option<GlBackend>,
    dirty: bool,
    /// Mesh slots filled on the GPU.
    slots: usize,
    job: Option<crate::utils::task::JobHandle>,
    style: Style,
}

#[derive(Clone)]
struct Widgets {
    window: glib::WeakRef<Window>,
    area: glib::WeakRef<GLArea>,
    hud: glib::WeakRef<DrawingArea>,
    message: Label,
    summary: Label,
    bands: FlowBox,
    energy: Scale,
    save: Button,
}

/// World units per unit of the file.
fn scale(p: &Page) -> f64 {
    p.zone.as_ref().map_or(1.0, |z| RADIUS / z.radius().max(1e-12))
}

/// A first look from slightly above, with k_z up.
fn first_rotation() -> UnitQuaternion<f64> {
    let mut c = Camera::new(Vector3::zeros(), RADIUS, axis_rotation(1));
    c.rotate_screen_deg(-28.0, 18.0);
    c.rotation
}

/// Looking along k_x, k_y or k_z, with k_z (then k_y) up. Rows: screen x
/// right, y down, z away.
fn axis_rotation(axis: usize) -> UnitQuaternion<f64> {
    let m = match axis {
        0 => nalgebra::Matrix3::new(0.0, 1.0, 0.0, 0.0, 0.0, -1.0, -1.0, 0.0, 0.0),
        1 => nalgebra::Matrix3::new(1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 1.0, 0.0),
        _ => nalgebra::Matrix3::new(1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0),
    };
    UnitQuaternion::from_matrix(&m)
}

/// The largest velocity on the sheets shown.
fn fastest(p: &Page) -> f32 {
    p.listed.iter().filter(|b| b.1).filter_map(|b| p.sheets.get(b.0)).flat_map(|s| s.velocity.iter().copied()).fold(0.0, f32::max).max(1e-9)
}

/// Bring the GPU up to date.
fn upload(p: &mut Page) {
    let k = scale(p) as f32;
    let top = fastest(p);
    let table = mpl_cmaps::table(&p.style.cmap).or_else(|| mpl_cmaps::table("viridis")).unwrap_or_default();
    let Some(mut b) = p.backend.take() else { return };
    let ink = p.style.text_color;
    let lines: Vec<[f32; 3]> = p.zone.iter().flat_map(|z| &z.edges).flat_map(|e| [e.0, e.1]).map(|c| c.map(|x| x as f32 * k)).collect();
    b.set_lines(&lines, [ink.0 as f32, ink.1 as f32, ink.2 as f32]);
    for slot in 0..p.listed.len().max(p.slots) {
        let shown = p.listed.get(slot).filter(|l| l.1).and_then(|l| p.sheets.get(l.0)).filter(|s| !s.mesh.is_empty());
        let Some(s) = shown else {
            b.set_mesh(slot, None);
            continue;
        };
        let positions: Vec<[f32; 3]> = s.mesh.positions.iter().map(|q| q.map(|x| x * k)).collect();
        let colors: Option<Vec<[f32; 3]>> = p.velocity.then(|| {
            let of = |v: &f32| table[(((v / top) * table.len() as f32) as usize).min(table.len() - 1)];
            s.velocity.iter().map(of).map(|c| [c.0 as f32, c.1 as f32, c.2 as f32]).collect()
        });
        b.set_mesh(slot, Some(MeshData { positions: &positions, normals: &s.mesh.normals, indices: &s.mesh.indices, ao: None, colors: colors.as_deref() }));
        let c = p.style.series(slot);
        let color = [c.0 as f32, c.1 as f32, c.2 as f32];
        // The filled side is pale: it tells electron from hole pockets.
        b.set_mesh_material(slot, Material { color, back: color.map(|x| 0.45 * x + 0.55), opacity: p.opacity as f32 });
    }
    p.slots = p.listed.len();
    p.backend = Some(b);
    p.dirty = false;
}

/// The zone's extent in the view: half width and half height with room for
/// names, world units.
fn extent(p: &Page) -> (f64, f64) {
    let (k, r) = (scale(p), p.camera.rotation);
    let (mut x, mut y) = (1e-3f64, 1e-3f64);
    for e in p.zone.iter().flat_map(|z| &z.edges) {
        for c in [e.0, e.1] {
            let v = r * (Vector3::from(c) * k);
            (x, y) = (x.max(v.x.abs()), y.max(v.y.abs()));
        }
    }
    let room = if p.names { MARGIN * 2.0 * RADIUS } else { 0.01 * RADIUS };
    (x + room, y + room)
}

/// The names of the special points, each at its place nearest the viewer,
/// with a dot. `at` maps the view (x right, y up, world units) to the page.
fn draw_names(cr: &gtk4::cairo::Context, p: &Page, at: &dyn Fn(f64, f64) -> (f64, f64)) {
    if !p.names {
        return;
    }
    let (st, k) = (&p.style, scale(p));
    let view = p.camera.view().cast::<f64>();
    let project = |v: &Vector3<f64>| {
        let q = view * Vector4::new(v.x * k, v.y * k, v.z * k, 1.0);
        (q.x, q.y, q.z)
    };
    let centre = project(&Vector3::zeros());
    // K and U of a face-centred lattice are one point: the first name.
    let mut drawn: Vec<(f64, f64)> = Vec::new();
    for (name, places) in &p.points {
        // Γ is inside.
        let nearest = places.iter().filter(|v| v.norm() * k > 1e-3).map(project).reduce(|a, b| if b.2 > a.2 + 1e-6 { b } else { a });
        let Some(q) = nearest.filter(|q| drawn.iter().all(|d| (d.0 - q.0).hypot(d.1 - q.1) > 0.02 * RADIUS)) else { continue };
        drawn.push((q.0, q.1));
        let (x, y) = at(q.0, q.1);
        cr.new_path();
        cr.arc(x, y, 1.6, 0.0, std::f64::consts::TAU);
        mpl::set_color(cr, st.text_color);
        cr.fill().ok();
        // Away from the middle, or up for one in front of it.
        let out = (q.0 - centre.0, centre.1 - q.1);
        let length = out.0.hypot(out.1);
        let d = if length < 0.05 * RADIUS { (0.0, -1.0) } else { (out.0 / length, out.1 / length) };
        let l = mpl::layout(cr, &mpl::escape(name), &st.font_family, st.label_size);
        let (w, h, _) = mpl::extents(&l);
        let (cx, cy) = (x + d.0 * (0.5 * w + 4.0), y + d.1 * (0.5 * h + 2.0));
        cr.move_to(cx - 0.5 * w, cy - 0.5 * h);
        pangocairo::functions::layout_path(cr, &l);
        cr.set_line_join(gtk4::cairo::LineJoin::Round);
        mpl::set_color(cr, st.figure_facecolor);
        cr.set_line_width(2.0);
        cr.stroke_preserve().ok();
        mpl::set_color(cr, st.text_color);
        cr.fill().ok();
    }
}

/// The figure's page: the legend of the bands, or the velocity's scale.
fn picture(p: &Page) -> Picture {
    let (hx, hy) = extent(p);
    let bands = p.data.as_ref().map(|d| &d.bands);
    let named: Vec<(usize, String)> = p
        .listed
        .iter()
        .enumerate()
        .filter(|(_, l)| l.1 && p.sheets.get(l.0).is_some_and(|s| !s.mesh.is_empty()))
        .filter_map(|(slot, l)| Some((slot, bands?.get(l.0)?.name())))
        .collect();
    Picture {
        aspect: hx / hy,
        legend: if p.velocity { Vec::new() } else { named },
        // In units of the largest: a BXSF does not say what its k is in.
        bar: p.velocity.then(|| (Norm::Linear { vmin: 0.0, vmax: 1.0 }, String::new(), "<i>v</i><sub>F</sub> / <i>v</i><sub>max</sub>".to_string())),
    }
}

/// Write the figure.
fn save_figure(page: &Rc<RefCell<Page>>, ui: &Widgets, path: &Path) -> Result<(), String> {
    let area = ui.area.upgrade().ok_or("the window is closed")?;
    area.make_current();
    if let Some(e) = area.error() {
        return Err(e.to_string());
    }
    let mut guard = page.borrow_mut();
    let p = &mut *guard;
    if p.data.is_none() || p.backend.is_none() {
        return Err("nothing to save yet".into());
    }
    upload(p);
    let pic = picture(p);
    let probe = gtk4::cairo::RecordingSurface::create(gtk4::cairo::Content::ColorAlpha, None).map_err(|e| e.to_string())?;
    let cr = gtk4::cairo::Context::new(&probe).map_err(|e| e.to_string())?;
    let size = plot::picture_page(&cr, &pic, &p.style).picture;
    let (hx, hy) = extent(p);
    let dpi = p.style.savefig_dpi;
    let pixels = |pt: f64| ((pt * dpi / 72.0).round() as u32).clamp(16, 12_000);
    let face = p.style.figure_facecolor;
    let req = ExportRequest {
        window: [-hx, hx, -hy, hy],
        width: pixels(size.2),
        height: pixels(size.3),
        supersample: 3,
        background: Some([face.0 as f32, face.1 as f32, face.2 as f32]),
        line_width_px: (p.style.axes_linewidth.max(0.5) * dpi / 72.0) as f32,
        max_layers: 16,
    };
    let camera = p.camera.clone();
    let img = p.backend.as_mut().expect("checked").render_image(&camera, &req, &mut |_| {})?;
    let surface = figure::image_surface(&img)?;
    let p = &*p;
    plot::save_picture(path, &pic, &p.style, &|cr, (x, y, w, h)| {
        cr.save().ok();
        cr.translate(x, y);
        cr.scale(w / img.width as f64, h / img.height as f64);
        if cr.set_source_surface(&surface, 0.0, 0.0).is_ok() {
            cr.source().set_filter(gtk4::cairo::Filter::Best);
            cr.paint().ok();
        }
        cr.restore().ok();
        draw_names(cr, p, &|u, v| (x + (u + hx) / (2.0 * hx) * w, y + (hy - v) / (2.0 * hy) * h));
    })
}

/// What the surfaces say in numbers.
fn report(p: &Page) -> String {
    let Some(d) = &p.data else { return String::new() };
    if p.sheets.len() != d.bands.len() {
        return String::new();
    }
    let number = |v: f64| format!("{v:.3}");
    let crossing: Vec<String> = d.bands.iter().zip(&p.sheets).filter(|(_, s)| !s.mesh.is_empty()).map(|(b, s)| format!("{} {}", b.name(), number(s.filled))).collect();
    let at = if p.offset == 0.0 { "at E_F".to_string() } else { format!("at E_F {} {:.2} eV", if p.offset < 0.0 { "\u{2212}" } else { "+" }, p.offset.abs()) };
    let mut out = if crossing.is_empty() {
        format!("No band of the file has a surface {at}")
    } else {
        format!("Filled part of the zone {at}: {}", crossing.join(", "))
    };
    let of = |spin: usize| d.bands.iter().zip(&p.sheets).filter(|(b, _)| b.spin == Some(spin)).map(|(_, s)| s.filled).sum::<f64>();
    let total: f64 = p.sheets.iter().map(|s| s.filled).sum();
    if d.bands.iter().any(|b| b.spin.is_some()) {
        let (up, down) = (of(0), of(1));
        out.push_str(&format!(
            ". The file's bands hold {} electrons; spin moment {} \u{3bc}B per cell",
            number(up + down),
            number(up - down).replace('-', "\u{2212}")
        ));
    } else {
        out.push_str(&format!(". The file's {} bands hold {} electrons, two per band", d.bands.len(), number(2.0 * total)));
    }
    out
}

fn redraw(ui: &Widgets) {
    if let Some(a) = ui.area.upgrade() {
        a.queue_render();
    }
    if let Some(h) = ui.hud.upgrade() {
        h.queue_draw();
    }
}

/// Make every band's surface at the energy set, on a worker.
fn compute(page: &Rc<RefCell<Page>>, ui: &Widgets, log: bool) {
    let (Some(d), Some(z), offset) = ({
        let p = page.borrow();
        (p.data.clone(), p.zone.clone(), p.offset)
    }) else {
        return;
    };
    let (page2, ui2) = (page.clone(), ui.clone());
    let job = crate::utils::task::spawn(
        move |cancel| d.bands.iter().map(|b| sheet(&d, &z, b, d.efermi + offset, &cancel)).collect::<Option<Vec<Sheet>>>(),
        move |sheets| {
            {
                let mut p = page2.borrow_mut();
                p.job = None;
                p.sheets = sheets;
                p.dirty = true;
            }
            let text = report(&page2.borrow());
            ui2.summary.set_text(&text);
            if log {
                console::info(&format!("Fermi surface of {}\n{text}", page2.borrow().path.as_ref().map(|p| p.display().to_string()).unwrap_or_default()));
            }
            redraw(&ui2);
        },
    );
    page.borrow_mut().job = Some(job);
}

fn load(page: &Rc<RefCell<Page>>, ui: &Widgets, path: PathBuf) {
    ui.message.set_text("Reading\u{2026}");
    ui.message.set_visible(page.borrow().data.is_none());
    let worker = path.clone();
    let (page2, ui2) = (page.clone(), ui.clone());
    let job = crate::utils::task::spawn(
        move |_| {
            Some(crate::io::bxsf::parse(&worker.to_string_lossy()).and_then(|d| {
                let zone = Zone::new(&d.rec).ok_or_else(|| std::io::Error::new(std::io::ErrorKind::InvalidData, "the reciprocal vectors do not span a cell"))?;
                let points = special_points(&d.rec);
                Ok((d, zone, points))
            }))
        },
        move |result| match result {
            Ok((d, zone, points)) => {
                for n in &d.notes {
                    console::log_warn(&format!("{}: {n}", path.display()));
                }
                let near = |b: &crate::model::fermi::FermiBand| {
                    let (lo, hi) = b.range();
                    lo <= d.efermi + NEAR && hi >= d.efermi - NEAR
                };
                let crosses = |b: &crate::model::fermi::FermiBand| b.range().0 < d.efermi && b.range().1 > d.efermi;
                {
                    let mut p = page2.borrow_mut();
                    p.listed = d.bands.iter().enumerate().filter(|(_, b)| near(b)).map(|(i, b)| (i, crosses(b))).collect();
                    // Those with a surface at E_F first: the first colours.
                    p.listed.sort_by_key(|l| !l.1);
                    p.sheets = Vec::new();
                    p.points = points;
                    p.zone = Some(Arc::new(zone));
                    p.data = Some(Arc::new(d));
                    p.path = Some(path.clone());
                    p.offset = 0.0;
                    p.camera = Camera::new(Vector3::zeros(), RADIUS, first_rotation());
                    (p.needs_fit, p.dirty) = (true, true);
                }
                ui2.energy.set_value(0.0);
                ui2.message.set_visible(false);
                ui2.save.set_sensitive(true);
                if let Some(w) = ui2.window.upgrade() {
                    w.set_title(Some(&format!("Fermi Surface \u{2014} {}", path.file_name().unwrap_or_default().to_string_lossy())));
                }
                rebuild_bands(&page2, &ui2);
                compute(&page2, &ui2, true);
            }
            Err(e) => {
                page2.borrow_mut().job = None;
                let text = format!("Could not read {}: {e}", path.display());
                console::log_error(&text);
                if page2.borrow().data.is_none() {
                    ui2.message.set_text(&text);
                    ui2.message.set_visible(true);
                } else {
                    ui2.summary.set_text(&text);
                }
            }
        },
    );
    page.borrow_mut().job = Some(job);
}

/// One switch per band near E_F, with its colour.
fn rebuild_bands(page: &Rc<RefCell<Page>>, ui: &Widgets) {
    while let Some(c) = ui.bands.first_child() {
        ui.bands.remove(&c);
    }
    let p = page.borrow();
    let Some(d) = &p.data else { return };
    for (slot, (band, on)) in p.listed.iter().enumerate() {
        let item = GtkBox::new(Orientation::Horizontal, 4);
        let swatch = DrawingArea::new();
        swatch.set_content_width(12);
        swatch.set_content_height(12);
        swatch.set_valign(GtkAlign::Center);
        let of = page.clone();
        swatch.set_draw_func(move |_, cr, w, h| {
            let c = of.borrow().style.series(slot);
            cr.set_source_rgb(c.0, c.1, c.2);
            cr.arc(w as f64 / 2.0, h as f64 / 2.0, w.min(h) as f64 / 2.0 - 1.0, 0.0, std::f64::consts::TAU);
            cr.fill().ok();
        });
        let check = markup_check(&d.bands[*band].name());
        check.set_active(*on);
        let (page, ui2) = (page.clone(), ui.clone());
        check.connect_toggled(move |c| {
            {
                let mut p = page.borrow_mut();
                if let Some(l) = p.listed.get_mut(slot) {
                    l.1 = c.is_active();
                }
                p.dirty = true;
            }
            redraw(&ui2);
        });
        item.append(&swatch);
        item.append(&check);
        ui.bands.insert(&item, -1);
    }
}

pub fn show(parent: &ApplicationWindow, state: Rc<RefCell<AppState>>, path: Option<PathBuf>) {
    let (path, search_dir) = match path {
        Some(p) => (Some(p), None),
        None => {
            let source = {
                let st = state.borrow();
                st.tabs.get(st.active_tab_index).and_then(|t| t.source_path.clone())
            };
            let dir = source.as_deref().and_then(|p| p.parent().map(Path::to_path_buf));
            (dir.as_deref().and_then(|d| crate::io::bxsf::find_in(d).into_iter().next()), dir)
        }
    };
    let spec = state.borrow().config.plot_style.clone();
    let window = Window::builder().title("Fermi Surface").transient_for(parent).default_width(860).default_height(800).build();
    let root = GtkBox::new(Orientation::Vertical, 6);
    for f in [WidgetExt::set_margin_top, WidgetExt::set_margin_bottom, WidgetExt::set_margin_start, WidgetExt::set_margin_end] {
        f(&root, 8);
    }

    // Row 1: file, style, figure. Row 2: colours, opacity, view. Row 3: energy.
    let row = || GtkBox::new(Orientation::Horizontal, 8);
    let spacer = || {
        let l = Label::new(None);
        l.set_hexpand(true);
        l
    };
    let row1 = row();
    let open = Button::with_label("Open\u{2026}");
    let (specs, labels) = style_items(&spec);
    let style_dd = DropDown::from_strings(&labels.iter().map(String::as_str).collect::<Vec<_>>());
    style_dd.set_tooltip_text(Some("Matplotlib style (Preferences \u{2192} Export / Plot), shared with the other plots: colours, fonts, figure size"));
    let save = Button::with_label("Save Figure\u{2026}");
    save.set_tooltip_text(Some("PDF, SVG or PNG at the style's figure size, seen from this side"));
    save.set_sensitive(false);
    row1.append(&open);
    row1.append(&spacer());
    row1.append(&Label::new(Some("Style")));
    row1.append(&style_dd);
    row1.append(&save);
    let row2 = row();
    let colour = DropDown::from_strings(&["Colour by band", "Fermi velocity"]);
    colour.set_tooltip_text(Some("One colour per band, or |\u{2207}E| on the surface, relative to the largest shown"));
    let opacity = Scale::with_range(Orientation::Horizontal, 0.15, 1.0, 0.05);
    opacity.set_value(1.0);
    opacity.set_size_request(120, -1);
    opacity.set_tooltip_text(Some("See through outer sheets to inner ones"));
    let names = CheckButton::with_label("Special points");
    names.set_active(true);
    row2.append(&colour);
    row2.append(&Label::new(Some("Opacity")));
    row2.append(&opacity);
    row2.append(&names);
    row2.append(&spacer());
    row2.append(&Label::new(Some("Look along")));
    let views: Vec<Button> = ["k\u{2093}", "k\u{1d67}", "k_z"].iter().map(|l| Button::with_label(l)).collect();
    views.iter().for_each(|b| row2.append(b));
    let row3 = row();
    let energy = Scale::with_range(Orientation::Horizontal, -REACH, REACH, 0.01);
    energy.set_hexpand(true);
    energy.set_draw_value(true);
    energy.set_value_pos(gtk4::PositionType::Left);
    energy.set_digits(2);
    energy.add_mark(0.0, gtk4::PositionType::Bottom, Some("E_F"));
    energy.set_tooltip_text(Some("The energy of the surface, eV from E_F: as if electrons were added or taken away in rigid bands"));
    row3.append(&Label::new(Some("E \u{2212} E_F (eV)")));
    row3.append(&energy);
    let (bands, bands_scroll) = switch_box();

    let area = GLArea::new();
    area.set_required_version(3, 3);
    area.set_has_depth_buffer(true);
    area.set_hexpand(true);
    area.set_vexpand(true);
    let hud = DrawingArea::new();
    hud.set_can_target(false);
    let message = Label::new(Some("Open a band grid (BXSF: Quantum ESPRESSO fs.x, vaspkit, Wannier90, \u{2026})"));
    message.set_wrap(true);
    message.set_halign(GtkAlign::Center);
    message.set_valign(GtkAlign::Center);
    let overlay = Overlay::new();
    overlay.set_child(Some(&area));
    overlay.add_overlay(&hud);
    overlay.add_overlay(&message);
    let summary = Label::new(None);
    summary.set_xalign(0.0);
    summary.set_wrap(true);
    summary.set_selectable(true);
    root.append(&row1);
    root.append(&row2);
    root.append(&row3);
    root.append(&bands_scroll);
    root.append(&overlay);
    root.append(&summary);
    window.set_child(Some(&root));

    let page = Rc::new(RefCell::new(Page {
        data: None,
        zone: None,
        points: Vec::new(),
        path: None,
        listed: Vec::new(),
        sheets: Vec::new(),
        offset: 0.0,
        velocity: false,
        opacity: 1.0,
        names: true,
        camera: Camera::new(Vector3::zeros(), RADIUS, first_rotation()),
        needs_fit: true,
        backend: None,
        dirty: true,
        slots: 0,
        job: None,
        style: load_style(&spec),
    }));
    let ui = Widgets {
        window: window.downgrade(),
        area: area.downgrade(),
        hud: hud.downgrade(),
        message: message.clone(),
        summary,
        bands,
        energy: energy.clone(),
        save: save.clone(),
    };

    // --- GL.
    {
        let (page, message) = (page.clone(), message.downgrade());
        area.connect_realize(move |a| {
            a.make_current();
            let made = match a.error() {
                Some(e) => Err(e.to_string()),
                None => loader::create_context().and_then(GlBackend::new),
            };
            match made {
                Ok(b) => {
                    let mut p = page.borrow_mut();
                    (p.backend, p.dirty) = (Some(b), true);
                }
                Err(e) => {
                    console::log_error(&format!("Fermi Surface: OpenGL 3.3 is not available ({e})"));
                    if let Some(m) = message.upgrade() {
                        m.set_text(&format!("OpenGL 3.3 is not available, so Fermi surfaces cannot be shown.\n\n{e}"));
                        m.set_visible(true);
                    }
                }
            }
        });
    }
    {
        let page = page.clone();
        area.connect_unrealize(move |a| {
            a.make_current();
            if let Some(mut b) = page.borrow_mut().backend.take() {
                b.destroy();
            }
        });
    }
    {
        let page = page.clone();
        area.connect_render(move |a, _| {
            let mut guard = page.borrow_mut();
            let p = &mut *guard;
            let sf = a.scale_factor();
            let (w, h) = (a.width() * sf, a.height() * sf);
            if p.dirty {
                upload(p);
            }
            if p.needs_fit && p.zone.is_some() && w > 0 && h > 0 {
                let k = scale(p);
                let corners: Vec<Vector3<f64>> = p.zone.iter().flat_map(|z| &z.edges).map(|e| Vector3::from(e.0) * k).collect();
                p.camera.fit(&corners, 0.0, w as f64 / h as f64);
                p.needs_fit = false;
            }
            let face = p.style.figure_facecolor;
            let Some(b) = p.backend.as_mut() else { return glib::Propagation::Proceed };
            b.set_line_width(1.5 * sf as f32);
            b.draw(&p.camera, w, h, [face.0 as f32, face.1 as f32, face.2 as f32]);
            glib::Propagation::Stop
        });
    }
    {
        let page = page.clone();
        hud.set_draw_func(move |_, cr, w, h| {
            let p = page.borrow();
            let (w, h) = (w as f64, h as f64);
            let (hw, hh) = p.camera.half_extents(w, h);
            // Names as large, against the zone, as in the figure.
            let pic = picture(&p);
            let size = plot::picture_page(cr, &pic, &p.style).picture;
            let k = (w / (2.0 * hw)) / (size.2 / (2.0 * extent(&p).0));
            cr.scale(k, k);
            draw_names(cr, &p, &|x, y| ((x + hw) / (2.0 * hw) * w / k, (hh - y) / (2.0 * hh) * h / k));
        });
    }
    {
        let drag = gtk4::GestureDrag::new();
        let last = Rc::new(Cell::new((0.0, 0.0)));
        let start = last.clone();
        drag.connect_drag_begin(move |_, _, _| start.set((0.0, 0.0)));
        let (page, ui) = (page.clone(), ui.clone());
        drag.connect_drag_update(move |_, x, y| {
            let (a, b) = last.replace((x, y));
            page.borrow_mut().camera.rotate_screen_deg((x - a) * 0.4, (y - b) * 0.4);
            redraw(&ui);
        });
        area.add_controller(drag);
    }
    {
        let scroll = gtk4::EventControllerScroll::new(gtk4::EventControllerScrollFlags::VERTICAL);
        let (page, ui) = (page.clone(), ui.clone());
        scroll.connect_scroll(move |_, _, dy| {
            page.borrow_mut().camera.zoom_by(1.1f64.powf(-dy));
            redraw(&ui);
            glib::Propagation::Stop
        });
        area.add_controller(scroll);
    }

    // --- Controls.
    {
        let (page, ui) = (page.clone(), ui.clone());
        energy.connect_value_changed(move |s| {
            if (page.borrow().offset - s.value()).abs() > 1e-9 {
                page.borrow_mut().offset = s.value();
                compute(&page, &ui, false);
            }
        });
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        colour.connect_selected_notify(move |d| {
            let mut p = page.borrow_mut();
            (p.velocity, p.dirty) = (d.selected() == 1, true);
            drop(p);
            redraw(&ui);
        });
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        opacity.connect_value_changed(move |s| {
            let mut p = page.borrow_mut();
            (p.opacity, p.dirty) = (s.value(), true);
            drop(p);
            redraw(&ui);
        });
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        names.connect_toggled(move |c| {
            page.borrow_mut().names = c.is_active();
            redraw(&ui);
        });
    }
    for (axis, b) in views.iter().enumerate() {
        let (page, ui) = (page.clone(), ui.clone());
        b.connect_clicked(move |_| {
            let mut p = page.borrow_mut();
            p.camera.rotation = axis_rotation(axis);
            p.needs_fit = true;
            drop(p);
            redraw(&ui);
        });
    }
    {
        let (page, ui, state) = (page.clone(), ui.clone(), state.clone());
        style_dd.connect_selected_notify(move |d| {
            let Some(spec) = specs.get(d.selected() as usize).cloned() else { return };
            {
                let mut st = state.borrow_mut();
                if st.config.plot_style != spec {
                    st.config.plot_style = spec.clone();
                    st.save_config();
                }
            }
            {
                let mut p = page.borrow_mut();
                p.style = load_style(&spec);
                p.dirty = true;
            }
            rebuild_bands(&page, &ui);
            redraw(&ui);
        });
    }
    {
        let (page, ui, win) = (page.clone(), ui.clone(), window.downgrade());
        open.connect_clicked(move |_| {
            let Some(win) = win.upgrade() else { return };
            let start = page.borrow().path.as_ref().and_then(|p| p.parent().map(Path::to_path_buf)).or(search_dir.clone());
            let (page, ui) = (page.clone(), ui.clone());
            choose(&win, start.as_deref(), None, move |p| load(&page, &ui, p));
        });
    }
    {
        let (page, ui, win) = (page.clone(), ui.clone(), window.downgrade());
        save.connect_clicked(move |_| {
            let Some(win) = win.upgrade() else { return };
            let from = page.borrow().path.clone().unwrap_or_default();
            let name = format!("{}_fermi.pdf", from.file_stem().unwrap_or_default().to_string_lossy());
            let (page, ui) = (page.clone(), ui.clone());
            choose(&win, from.parent(), Some(&name), move |p| match save_figure(&page, &ui, &p) {
                Ok(()) => console::log_info(&format!("Saved {}", p.display())),
                Err(e) => console::log_error(&format!("Could not save {}: {e}", p.display())),
            });
        });
    }

    window.present();
    if let Some(out) = std::env::var_os("CVIEW_FERMI_SNAPSHOT") {
        snapshot_when_drawn(&page, &ui, (colour, opacity), PathBuf::from(out));
    }
    if let Some(p) = path {
        load(&page, &ui, p);
    }
}

/// Open a band grid, or (with a name) save a figure.
fn choose(win: &Window, start: Option<&Path>, save_as: Option<&str>, on_file: impl Fn(PathBuf) + 'static) {
    let (title, action, accept) = match save_as {
        Some(_) => ("Save Fermi Surface Figure", FileChooserAction::Save, "Save"),
        None => ("Open Band Grid", FileChooserAction::Open, "Open"),
    };
    let native = FileChooserNative::new(Some(title), Some(win), action, Some(accept), Some("Cancel"));
    match save_as {
        Some(name) => native.set_current_name(name),
        None => {
            for (name, pattern) in [("Band grids (*.bxsf)", "*.bxsf"), ("All files", "*")] {
                let f = FileFilter::new();
                f.set_name(Some(name));
                f.add_pattern(pattern);
                native.add_filter(&f);
            }
        }
    }
    native.connect_response(move |d, r| {
        if r == ResponseType::Accept {
            if let Some(p) = d.file().and_then(|f| f.path()) {
                on_file(p);
            }
        }
    });
    crate::utils::file_chooser::show_in(&native, start);
}

/// Debugging aid: `CVIEW_FERMI_SNAPSHOT=out.png [CVIEW_FERMI_VIEW="velocity;
/// opacity=0.6;e=0.2;along=2"] cview file.bxsf` saves the window, and the
/// figure beside it (`out.fig.png` and `.pdf`), and quits.
fn snapshot_when_drawn(page: &Rc<RefCell<Page>>, ui: &Widgets, (colour, opacity): (DropDown, Scale), out: PathBuf) {
    let (page, ui) = (page.clone(), ui.clone());
    let view = std::env::var("CVIEW_FERMI_VIEW").unwrap_or_default();
    let mut settled = 0;
    glib::timeout_add_local(std::time::Duration::from_millis(250), move || {
        let ready = {
            let p = page.borrow();
            p.job.is_none() && !p.sheets.is_empty() && p.backend.is_some()
        };
        if !ready {
            return glib::ControlFlow::Continue;
        }
        if settled == 0 {
            for part in view.split(';').map(str::trim) {
                let (key, value) = part.split_once('=').unwrap_or((part, ""));
                match (key, value.parse::<f64>()) {
                    ("velocity", _) => colour.set_selected(1),
                    ("opacity", Ok(v)) => opacity.set_value(v),
                    ("e", Ok(v)) => ui.energy.set_value(v),
                    ("along", Ok(v)) => page.borrow_mut().camera.rotation = axis_rotation(v as usize),
                    _ => {}
                }
            }
        }
        settled += 1;
        if settled < 5 {
            return glib::ControlFlow::Continue;
        }
        let window = ui.window.upgrade();
        let saved = [
            window.map_or(Ok(()), |w| crate::ui::trajectory_player::save_window_png(w.upcast_ref(), &out)),
            save_figure(&page, &ui, &out.with_extension("fig.png")),
            save_figure(&page, &ui, &out.with_extension("fig.pdf")),
        ];
        for e in saved.into_iter().filter_map(Result::err) {
            console::log_error(&format!("Fermi surface snapshot: {e}"));
        }
        if let Some(app) = gtk4::gio::Application::default() {
            app.quit();
        }
        glib::ControlFlow::Break
    });
}
