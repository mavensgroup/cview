// src/ui/bsf_window.rs
//
// Post-process → Bloch Spectral Function: reads an SPR-KKR `*.bsf` (TASK
// BSF; with the `*_spol.bsf` beside it, if any) and plots A(k, E) along the
// k-path, or the constant-energy map, as a heatmap with `rendering::bsf_plot`
// in the shared matplotlib style. The canvas shows the figure at the style's
// size, scaled to fit, as Save Figure writes it.
//
// From the menu it reads the newest main `*.bsf` beside the current tab's
// file; opening a `.bsf` (File → Open, the command line) comes here too.

use crate::model::dos::RY_EV;
use crate::model::spectral::{Bsf, Channel, Grid, Observable};
use crate::rendering::bsf_plot::{self, BsfView, Scale, Show};
use crate::rendering::mpl_cmaps;
use crate::rendering::mpl_style::Style;
use crate::rendering::plot;
use crate::state::AppState;
use crate::ui::dos_window::{load_style, style_items};
use crate::utils::console;
use gtk4::prelude::*;
use gtk4::{
    ApplicationWindow, Box as GtkBox, Button, CheckButton, DrawingArea, DropDown, FileChooserAction, FileChooserNative,
    FileFilter, Label, Orientation, ResponseType, SpinButton, Window,
};
use std::cell::RefCell;
use std::path::{Path, PathBuf};
use std::rc::Rc;

struct Page {
    bsf: Option<Rc<Bsf>>,
    path: Option<PathBuf>,
    view: Option<BsfView>,
    /// What the Show menu lists, in order.
    shows: Vec<Show>,
    job: Option<crate::utils::task::JobHandle>,
    busy: Option<&'static str>,
    style: Style,
    style_spec: String,
}

#[derive(Clone)]
struct Widgets {
    window: gtk4::glib::WeakRef<Window>,
    area: gtk4::glib::WeakRef<DrawingArea>,
    show: DropDown,
    site: DropDown,
    efermi: SpinButton,
    efermi_reset: Button,
    scale: DropDown,
    decades: SpinButton,
    clip: SpinButton,
    cmap: DropDown,
    reverse: CheckButton,
    e_min: SpinButton,
    e_max: SpinButton,
    e_box: GtkBox,
    summary: Label,
    save_fig: Button,
    save_csv: Button,
    save_py: Button,
    style: DropDown,
    style_specs: Rc<RefCell<Vec<String>>>,
}

/// The colour maps offered: "Default" (the style's `image.cmap`, or RdBu_r
/// for a polarisation), then matplotlib's.
fn cmap_items() -> Vec<String> {
    std::iter::once("Default".to_string()).chain(mpl_cmaps::NAMES.iter().map(|s| s.to_string())).collect()
}

/// A main `.bsf` to read: `source` itself when it is one, else the newest
/// beside it.
fn find_bsf(source: &Path) -> Option<PathBuf> {
    if crate::io::sprkkr_bsf::sniff(&source.to_string_lossy()) {
        return Some(source.to_path_buf());
    }
    crate::io::sprkkr_bsf::find_in(source.parent()?).into_iter().next()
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
            (source.as_deref().and_then(find_bsf), dir)
        }
    };
    let spec = state.borrow().config.plot_style.clone();
    let style = load_style(&spec);

    let window = Window::builder().title("Bloch Spectral Function").transient_for(parent).default_width(960).default_height(780).build();
    let root = GtkBox::new(Orientation::Vertical, 6);
    root.set_margin_top(8);
    root.set_margin_bottom(8);
    root.set_margin_start(8);
    root.set_margin_end(8);

    // Row 1: file, what to show, E_F, style, output.
    let row1 = GtkBox::new(Orientation::Horizontal, 8);
    let open = Button::with_label("Open\u{2026}");
    let show_dd = DropDown::from_strings(&["Total"]);
    show_dd.set_tooltip_text(Some(
        "Total A(k, E); a spin channel; spin up and down side by side (one colour scale); or a component of the polarisation \
         (from the *_spol.bsf beside the file) on a diverging scale",
    ));
    let site_dd = DropDown::from_strings(&["All sites"]);
    site_dd.set_tooltip_text(Some("All sites summed, or one site (its types and concentrations)"));
    let efermi = SpinButton::with_range(-100.0, 100.0, 0.001);
    efermi.set_digits(5);
    efermi.set_tooltip_text(Some("The energy zero, Ry. The file's E_F by default."));
    let efermi_reset = Button::with_label("File E_F");
    efermi_reset.set_tooltip_text(Some("Measure energies from the E_F written in the file"));
    let (specs, labels) = style_items(&spec);
    let style_dd = DropDown::from_strings(&labels.iter().map(String::as_str).collect::<Vec<_>>());
    style_dd.set_selected(0);
    style_dd.set_tooltip_text(Some("Matplotlib style (Preferences \u{2192} Export / Plot), shared with the DOS and band windows"));
    let save_fig = Button::with_label("Save Figure\u{2026}");
    let save_csv = Button::with_label("Export Data\u{2026}");
    save_csv.set_tooltip_text(Some("Every channel at every grid point as CSV, summed over sites and per site"));
    let save_py = Button::with_label("Matplotlib Script\u{2026}");
    save_py.set_tooltip_text(Some(
        "A Python script that draws this figure with matplotlib (pcolormesh and a colour bar), in the same style and with no \
         figure size of its own, plus its data beside it",
    ));
    // Three short rows, so the window fits a small screen whatever the
    // dropdowns show: file and output; what to show; the colour scale.
    // Fixed widths: a dropdown sizes to the entry shown, and the window
    // must not resize when another is picked.
    show_dd.set_size_request(150, -1);
    site_dd.set_size_request(170, -1);
    row1.append(&open);
    let spacer = Label::new(None);
    spacer.set_hexpand(true);
    row1.append(&spacer);
    row1.append(&Label::new(Some("Style")));
    row1.append(&style_dd);
    row1.append(&save_fig);
    row1.append(&save_csv);
    row1.append(&save_py);
    let row_show = GtkBox::new(Orientation::Horizontal, 8);
    row_show.append(&show_dd);
    row_show.append(&site_dd);
    row_show.append(&Label::new(Some("E_F (Ry)")));
    row_show.append(&efermi);
    row_show.append(&efermi_reset);

    // Row 2: colour scale, colour map, energy window.
    let row2 = GtkBox::new(Orientation::Horizontal, 8);
    let num = |lo: f64, hi: f64, step: f64, val: f64, digits: u32| {
        let s = SpinButton::with_range(lo, hi, step);
        s.set_digits(digits);
        s.set_value(val);
        s
    };
    let scale_dd = DropDown::from_strings(&["Log scale", "Linear scale"]);
    scale_dd.set_tooltip_text(Some("Colour scale of A(k, E). A polarisation is always linear, centred on zero."));
    let decades = num(0.5, 10.0, 0.5, 3.0, 1);
    decades.set_tooltip_text(Some("Log scale: how many decades below the largest value the colours span"));
    let clip = num(1.0, 100.0, 5.0, 100.0, 0);
    clip.set_tooltip_text(Some(
        "Linear scale: the top colour at this % of the largest value (a polarisation: of the largest magnitude, both signs)",
    ));
    let cmap_dd = DropDown::from_strings(&cmap_items().iter().map(String::as_str).collect::<Vec<_>>());
    cmap_dd.set_tooltip_text(Some("Colour map. Default: the style's image.cmap for A(k, E), RdBu_r for a polarisation."));
    cmap_dd.set_size_request(120, -1);
    let reverse = CheckButton::with_label("Reversed");
    let e_min = num(-200.0, 200.0, 0.5, -5.0, 2);
    let e_max = num(-200.0, 200.0, 0.5, 3.0, 2);
    let e_box = GtkBox::new(Orientation::Horizontal, 8);
    for (text, w) in [("E \u{2212} E_F from", &e_min), ("to", &e_max)] {
        e_box.append(&Label::new(Some(text)));
        e_box.append(w);
    }
    e_box.append(&Label::new(Some("eV")));
    row2.append(&scale_dd);
    row2.append(&Label::new(Some("Decades")));
    row2.append(&decades);
    row2.append(&Label::new(Some("Top at %")));
    row2.append(&clip);
    row2.append(&Label::new(Some("Colours")));
    row2.append(&cmap_dd);
    row2.append(&reverse);
    let spacer2 = Label::new(None);
    spacer2.set_hexpand(true);
    row_show.append(&spacer2);
    row_show.append(&e_box);

    let area = DrawingArea::new();
    area.set_vexpand(true);
    area.set_hexpand(true);
    let summary = Label::new(None);
    summary.set_xalign(0.0);
    summary.set_selectable(true);
    summary.set_wrap(true);
    root.append(&row1);
    root.append(&row_show);
    root.append(&row2);
    root.append(&area);
    root.append(&summary);
    window.set_child(Some(&root));

    let page = Rc::new(RefCell::new(Page {
        bsf: None,
        path: None,
        view: None,
        shows: Vec::new(),
        job: None,
        busy: None,
        style,
        style_spec: spec.clone(),
    }));
    let ui = Widgets {
        window: window.downgrade(),
        area: area.downgrade(),
        show: show_dd,
        site: site_dd,
        efermi,
        efermi_reset,
        scale: scale_dd,
        decades,
        clip,
        cmap: cmap_dd,
        reverse,
        e_min,
        e_max,
        e_box,
        summary,
        save_fig,
        save_csv,
        save_py,
        style: style_dd,
        style_specs: Rc::new(RefCell::new(specs)),
    };
    set_enabled(&ui, false);

    {
        let page = page.clone();
        area.set_draw_func(move |_, cr, w, h| {
            let p = page.borrow();
            let (w, h) = (w as f64, h as f64);
            match (&p.bsf, &p.view) {
                (Some(b), Some(v)) => {
                    cr.set_source_rgb(0.82, 0.82, 0.82);
                    cr.paint().ok();
                    let (fw, fh) = p.style.size_pt();
                    let margin = 12.0;
                    let k = ((w - 2.0 * margin) / fw).min((h - 2.0 * margin) / fh).max(0.01);
                    cr.save().ok();
                    cr.translate((w - k * fw) / 2.0, (h - k * fh) / 2.0);
                    cr.scale(k, k);
                    let (panels, titles) = bsf_plot::figure(b, v, "");
                    plot::draw_row(cr, &panels, &titles, &p.style, None);
                    cr.restore().ok();
                }
                _ => {
                    cr.set_source_rgb(1.0, 1.0, 1.0);
                    cr.paint().ok();
                    cr.set_source_rgb(0.4, 0.4, 0.4);
                    cr.select_font_face("Sans", gtk4::cairo::FontSlant::Normal, gtk4::cairo::FontWeight::Normal);
                    cr.set_font_size(14.0);
                    let msg = p.busy.unwrap_or("Open an SPR-KKR Bloch spectral function (*.bsf, TASK BSF)");
                    let ext = cr.text_extents(msg).map(|e| e.width()).unwrap_or(0.0);
                    cr.move_to((w - ext) / 2.0, h / 2.0);
                    cr.show_text(msg).ok();
                }
            }
        });
    }

    let had_source = search_dir.is_some();
    {
        let (page, ui, win) = (page.clone(), ui.clone(), window.downgrade());
        open.connect_clicked(move |_| {
            let Some(win) = win.upgrade() else { return };
            let start = page.borrow().path.as_ref().and_then(|p| p.parent().map(Path::to_path_buf)).or(search_dir.clone());
            let (page, ui) = (page.clone(), ui.clone());
            choose_file(&win, start, move |p| load(&page, &ui, p));
        });
    }
    let changed = {
        let (page, ui) = (page.clone(), ui.clone());
        Rc::new(move || apply_controls(&page, &ui))
    };
    for dd in [&ui.site, &ui.scale, &ui.cmap] {
        let f = changed.clone();
        dd.connect_selected_notify(move |_| f());
    }
    {
        // A new channel may be signed: show its own colour map choice.
        let (page, ui, f) = (page.clone(), ui.clone(), changed.clone());
        ui.show.clone().connect_selected_notify(move |_| {
            f();
            sync_cmap(&page, &ui);
        });
    }
    {
        let f = changed.clone();
        ui.reverse.connect_toggled(move |_| f());
    }
    for s in [&ui.efermi, &ui.decades, &ui.clip, &ui.e_min, &ui.e_max] {
        let f = changed.clone();
        s.connect_value_changed(move |_| f());
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.efermi_reset.clone().connect_clicked(move |_| {
            let ef = page.borrow().bsf.as_ref().map(|b| b.efermi);
            if let Some(ef) = ef {
                ui.efermi.set_value(ef);
            }
        });
    }
    {
        let (page, ui, state) = (page.clone(), ui.clone(), state.clone());
        ui.style.clone().connect_selected_notify(move |dd| {
            let Some(spec) = ui.style_specs.borrow().get(dd.selected() as usize).cloned() else { return };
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
                p.style_spec = spec;
            }
            redraw(&ui);
        });
    }
    for (button, what) in [(&ui.save_fig, Output::Figure), (&ui.save_csv, Output::Data), (&ui.save_py, Output::Script)] {
        let (page, ui) = (page.clone(), ui.clone());
        button.clone().connect_clicked(move |_| save_dialog(&page, &ui, what));
    }

    window.present();
    if let Some(out) = std::env::var_os("CVIEW_BSF_SNAPSHOT") {
        let show = std::env::var("CVIEW_BSF_SHOW").ok().and_then(|s| s.parse::<u32>().ok());
        snapshot_when_drawn(&page, &ui, &window, PathBuf::from(out), show);
    }
    match path {
        Some(p) => load(&page, &ui, p),
        None => {
            if had_source {
                console::log_info("Bloch Spectral Function: no SPR-KKR *.bsf beside the current file; use Open\u{2026}");
            }
        }
    }
}

/// Debugging aid: `CVIEW_BSF_SNAPSHOT=out.png [CVIEW_BSF_SHOW=n] cview
/// run.bsf` opens this window on the file, picks entry `n` of the Show menu,
/// saves the whole window and quits.
fn snapshot_when_drawn(page: &Rc<RefCell<Page>>, ui: &Widgets, window: &Window, out: PathBuf, show: Option<u32>) {
    let (page, ui, win) = (page.clone(), ui.clone(), window.downgrade());
    let mut settled = 0;
    gtk4::glib::timeout_add_local(std::time::Duration::from_millis(250), move || {
        let (loaded, busy) = {
            let p = page.borrow();
            (p.bsf.is_some(), p.job.is_some())
        };
        if !loaded || busy {
            return gtk4::glib::ControlFlow::Continue;
        }
        if settled == 0 {
            if let Some(n) = show {
                ui.show.set_selected(n);
            }
        }
        settled += 1;
        if settled < 4 {
            return gtk4::glib::ControlFlow::Continue;
        }
        if let Some(w) = win.upgrade() {
            match crate::ui::trajectory_player::save_window_png(w.upcast_ref(), &out) {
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

fn redraw(ui: &Widgets) {
    if let Some(a) = ui.area.upgrade() {
        a.queue_draw();
    }
}

fn set_enabled(ui: &Widgets, on: bool) {
    for w in [
        ui.show.upcast_ref::<gtk4::Widget>(),
        ui.site.upcast_ref(),
        ui.efermi.upcast_ref(),
        ui.efermi_reset.upcast_ref(),
        ui.scale.upcast_ref(),
        ui.decades.upcast_ref(),
        ui.clip.upcast_ref(),
        ui.cmap.upcast_ref(),
        ui.reverse.upcast_ref(),
        ui.e_min.upcast_ref(),
        ui.e_max.upcast_ref(),
        ui.save_fig.upcast_ref(),
        ui.save_csv.upcast_ref(),
        ui.save_py.upcast_ref(),
    ] {
        w.set_sensitive(on);
    }
}

fn shown_is_signed(v: &BsfView) -> bool {
    matches!(&v.show, Show::One(c) if c.signed())
}

/// Read the controls into the view and redraw.
fn apply_controls(page: &Rc<RefCell<Page>>, ui: &Widgets) {
    {
        let mut p = page.borrow_mut();
        let shows = p.shows.clone();
        let Some(v) = p.view.as_mut() else { return };
        if let Some(s) = shows.get(ui.show.selected() as usize) {
            v.show = s.clone();
        }
        v.site = match ui.site.selected() {
            0 => None,
            n => Some(n as usize - 1),
        };
        v.efermi = ui.efermi.value();
        v.scale = if ui.scale.selected() == 1 { Scale::Linear } else { Scale::Log };
        v.decades = ui.decades.value();
        v.clip = ui.clip.value() / 100.0;
        let name = match ui.cmap.selected() {
            0 => String::new(),
            n => mpl_cmaps::NAMES.get(n as usize - 1).map(|s| s.to_string()).unwrap_or_default(),
        };
        let name = if ui.reverse.is_active() && !name.is_empty() { format!("{name}_r") } else { name };
        if shown_is_signed(v) {
            v.cmap_signed = name;
        } else {
            v.cmap = name;
        }
        let (lo, hi) = (ui.e_min.value(), ui.e_max.value());
        v.e_range = (hi > lo).then_some((lo, hi));
        let signed = shown_is_signed(v);
        ui.scale.set_sensitive(!signed);
        ui.decades.set_sensitive(!signed && v.scale == Scale::Log);
        ui.clip.set_sensitive(signed || v.scale == Scale::Linear);
    }
    redraw(ui);
}

/// Show the colour map of the channel now shown (unsigned and signed data
/// keep their own).
fn sync_cmap(page: &Rc<RefCell<Page>>, ui: &Widgets) {
    let name = {
        let p = page.borrow();
        let Some(v) = &p.view else { return };
        if shown_is_signed(v) {
            v.cmap_signed.clone()
        } else {
            v.cmap.clone()
        }
    };
    let (base, rev) = match name.strip_suffix("_r") {
        Some(b) => (b.to_string(), true),
        None => (name.clone(), false),
    };
    let idx = if base.is_empty() { 0 } else { mpl_cmaps::NAMES.iter().position(|n| *n == base).map_or(0, |i| i + 1) };
    // Setting both fires apply_controls, which reads them back unchanged.
    ui.cmap.set_selected(idx as u32);
    ui.reverse.set_active(rev);
}

fn choose_file(win: &Window, start: Option<PathBuf>, on_file: impl Fn(PathBuf) + 'static) {
    let native = FileChooserNative::new(Some("Open Bloch Spectral Function"), Some(win), FileChooserAction::Open, Some("Open"), Some("Cancel"));
    let f = FileFilter::new();
    f.set_name(Some("SPR-KKR BSF (*.bsf)"));
    f.add_pattern("*.bsf");
    native.add_filter(&f);
    let all = FileFilter::new();
    all.set_name(Some("All files"));
    all.add_pattern("*");
    native.add_filter(&all);
    if let Some(dir) = start {
        native.set_current_folder(Some(&gtk4::gio::File::for_path(dir))).ok();
    }
    native.connect_response(move |d, resp| {
        if resp == ResponseType::Accept {
            if let Some(p) = d.file().and_then(|f| f.path()) {
                on_file(p);
            }
        }
    });
    crate::utils::file_chooser::show(&native);
}

/// Read `path` on a worker.
fn load(page: &Rc<RefCell<Page>>, ui: &Widgets, path: PathBuf) {
    let worker_path = path.clone();
    let (page2, ui2) = (page.clone(), ui.clone());
    let started = std::time::Instant::now();
    let job = crate::utils::task::spawn(
        move |_cancel| Some(crate::io::sprkkr_bsf::parse(&worker_path.to_string_lossy())),
        move |result| {
            {
                let mut p = page2.borrow_mut();
                p.job = None;
                p.busy = None;
            }
            match result {
                Ok(b) => {
                    console::log_info(&format!("Read {} in {:.2} s", path.display(), started.elapsed().as_secs_f64()));
                    show_bsf(&page2, &ui2, path, b);
                }
                Err(e) => {
                    console::log_error(&format!("Error reading '{}': {}", path.display(), e));
                    redraw(&ui2);
                }
            }
        },
    );
    let mut p = page.borrow_mut();
    p.job = Some(job);
    p.busy = Some("Reading\u{2026}");
    drop(p);
    redraw(ui);
}

fn show_bsf(page: &Rc<RefCell<Page>>, ui: &Widgets, path: PathBuf, b: Bsf) {
    for n in &b.notes {
        console::log_warn(&format!("{}: {n}", path.display()));
    }
    // The Show menu: what the file has.
    let mut shows = vec![Show::One(Channel::Total)];
    let mut names = vec!["Total".to_string()];
    if b.channel(&Channel::Spin(1)).is_some() {
        shows.extend([Show::SpinsSideBySide, Show::One(Channel::Spin(2)), Show::One(Channel::Spin(1))]);
        names.extend(["Spin up | down".into(), "Spin up".into(), "Spin down".into()]);
    }
    for (c, _) in &b.channels {
        if let Channel::Observable(..) = c {
            shows.push(Show::One(c.clone()));
            let name = c.label().replace("<sub>", "").replace("</sub>", "");
            names.push(match c {
                Channel::Observable(o, _) if *o != Observable::Spin => format!("{name} ({})", o.name()),
                _ => name,
            });
        }
    }
    let sites: Vec<String> = std::iter::once("All sites".to_string())
        .chain(b.sites.iter().enumerate().map(|(q, s)| format!("Site {}: {s}", q + 1)))
        .collect();
    let view = BsfView::for_bsf(&b);
    let ef = view.efermi;
    let summary = summary(&b, &path);
    // Energy window: the whole grid to start with.
    let e_span = match &b.grid {
        Grid::Path { energy, .. } => {
            let e: Vec<f64> = energy.iter().map(|e| (e - ef) * RY_EV).collect();
            Some((e.iter().copied().fold(f64::INFINITY, f64::min), e.iter().copied().fold(f64::NEG_INFINITY, f64::max)))
        }
        Grid::Plane { .. } => None,
    };
    {
        let mut p = page.borrow_mut();
        p.bsf = Some(Rc::new(b));
        p.view = Some(view);
        p.shows = shows;
        p.path = Some(path.clone());
    }
    ui.show.set_model(Some(&gtk4::StringList::new(&names.iter().map(String::as_str).collect::<Vec<_>>())));
    ui.show.set_selected(0);
    ui.site.set_model(Some(&gtk4::StringList::new(&sites.iter().map(String::as_str).collect::<Vec<_>>())));
    ui.site.set_selected(0);
    if let Some(w) = ui.window.upgrade() {
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
        w.set_title(Some(&format!("Bloch Spectral Function \u{2014} {name}")));
    }
    ui.summary.set_text(&summary);
    console::info(&summary);
    set_enabled(ui, true);
    ui.e_box.set_visible(e_span.is_some());
    if let Some((lo, hi)) = e_span {
        ui.e_min.set_value((lo * 100.0).floor() / 100.0);
        ui.e_max.set_value((hi * 100.0).ceil() / 100.0);
    }
    ui.efermi.set_value(ef);
    apply_controls(page, ui);
    sync_cmap(page, ui);
}

fn summary(b: &Bsf, path: &Path) -> String {
    let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
    let what = match &b.grid {
        Grid::Path { energy, corners, x } => format!(
            "A(k, E) along {} at {} k-points \u{d7} {} energies ({:.3}\u{2013}{:.3} Ry)",
            corners.iter().map(|c| c.label.as_str()).collect::<Vec<_>>().join("\u{2013}"),
            x.len(),
            energy.len(),
            energy.first().copied().unwrap_or(0.0),
            energy.last().copied().unwrap_or(0.0)
        ),
        Grid::Plane { energy, x, y, .. } => format!("A(k) at E = {energy} Ry on {} \u{d7} {} k-points", x.len(), y.len()),
    };
    let extra: Vec<String> = b.channels.iter().filter(|(c, _)| c.signed()).map(|(c, _)| c.label().replace("<sub>", "").replace("</sub>", "")).collect();
    format!(
        "{} ({name}): {what}; sites {}; E_F in the file = {} Ry{}",
        b.system,
        b.sites.join(", "),
        b.efermi,
        if extra.is_empty() { String::new() } else { format!("; also {}", extra.join(", ")) }
    )
}

#[derive(Clone, Copy, PartialEq)]
enum Output {
    Figure,
    Data,
    Script,
}

fn save_dialog(page: &Rc<RefCell<Page>>, ui: &Widgets, what: Output) {
    let Some(win) = ui.window.upgrade() else { return };
    let (stem, dir) = {
        let p = page.borrow();
        let path = p.path.clone().unwrap_or_default();
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
        let stem = name.trim_end_matches(".bsf").to_string();
        (if stem.is_empty() { "bsf".into() } else { stem }, path.parent().map(Path::to_path_buf))
    };
    let (title, ext) = match what {
        Output::Figure => ("Save Spectral Function Figure", "pdf"),
        Output::Data => ("Export Spectral Function Data", "csv"),
        Output::Script => ("Save Matplotlib Script (its data are written beside it)", "py"),
    };
    let native = FileChooserNative::new(Some(title), Some(&win), FileChooserAction::Save, Some("Save"), Some("Cancel"));
    native.set_current_name(&format!("{stem}_plot.{ext}"));
    if let Some(dir) = dir {
        native.set_current_folder(Some(&gtk4::gio::File::for_path(dir))).ok();
    }
    let page = page.clone();
    native.connect_response(move |d, resp| {
        if resp != ResponseType::Accept {
            return;
        }
        let Some(path) = d.file().and_then(|f| f.path()) else { return };
        let p = page.borrow();
        let (Some(b), Some(v)) = (&p.bsf, &p.view) else { return };
        let src = p.path.as_ref().map(|s| s.display().to_string()).unwrap_or_default();
        let result = match what {
            Output::Data => std::fs::write(&path, bsf_plot::csv(b, v, &src)).map_err(|e| e.to_string()),
            Output::Figure => {
                let (panels, titles) = bsf_plot::figure(b, v, &src);
                plot::save_row(&path, &panels, &titles, &p.style)
            }
            Output::Script => {
                let (panels, titles) = bsf_plot::figure(b, v, &src);
                plot::script_row(&panels, &titles, &p.style, &p.style_spec).write(&path).map(|_| ()).map_err(|e| e.to_string())
            }
        };
        match result {
            Ok(()) => console::log_info(&format!("Saved {}", path.display())),
            Err(e) => console::log_error(&format!("Could not save {}: {}", path.display(), e)),
        }
    });
    crate::utils::file_chooser::show(&native);
}
