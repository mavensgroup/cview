// src/ui/bands_window.rs
//
// Post-process → Band Structure: reads the bands of a VASP (vasprun.xml,
// EIGENVAL, PROCAR) or Quantum ESPRESSO (XML, bands.x) run and plots them with `rendering::band_plot` in a matplotlib style (the same
// style setting as the DOS window). Opening a file reads only up to the
// projections, so plain bands show at once; Load Fat Bands then streams the
// projections on a worker (seconds for a few hundred MB) and offers one
// switch per atom type and orbital, and for a non-collinear run the spin of
// the states. The DOS switch puts the density of states of the same crystal
// beside the bands (`io::bands_dos` finds it, or the user picks a file).
// Atoms chosen by number are read as one more entry. The canvas shows the figure at the
// style's size, scaled to fit, as Save Figure writes it.
//
// From the menu it reads the current tab's vasprun.xml, else the band file
// `io::find_bands_in` picks beside the tab's file.

use crate::io::vasprun_bands::Fat;
use crate::model::bands::Bands;
use crate::model::dos::Dos;
use crate::model::orbital;
use crate::physics::analysis::band_gap::{self, BandGap};
use crate::rendering::band_plot::{self, BandView, SpinShow};
use crate::rendering::mpl_style::Style;
use crate::rendering::plot::{self, Plot};
use crate::state::AppState;
use crate::ui::dos_window::{canvas_message, load_style, markup_check, selected_atoms, show_failure, style_items, switch_box};
use crate::utils::console;
use gtk4::prelude::*;
use gtk4::{
    Align, ApplicationWindow, Box as GtkBox, Button, CheckButton, DrawingArea, DropDown, Entry, FileChooserAction,
    FileChooserNative, FileFilter, FlowBox, Label, Orientation, ResponseType, SpinButton, Window,
};
use std::cell::RefCell;
use std::path::{Path, PathBuf};
use std::rc::Rc;

struct Page {
    bands: Option<Rc<Bands>>,
    path: Option<PathBuf>,
    view: Option<BandView>,
    gap: BandGap,
    /// The density of states beside the bands, and its file.
    dos: Option<(PathBuf, Rc<Dos>)>,
    dos_job: Option<crate::utils::task::JobHandle>,
    job: Option<crate::utils::task::JobHandle>,
    /// What the worker is doing, for the empty canvas and the status.
    busy: Option<&'static str>,
    /// Why the last file could not be shown.
    failed: Option<String>,
    style: Style,
    style_spec: String,
}

impl Page {
    /// The figure as shown: the panels and their titles.
    fn figure(&self) -> Option<(Vec<Plot>, Vec<String>)> {
        let (b, v) = (self.bands.as_ref()?, self.view.as_ref()?);
        let source = self.path.as_ref().map(|s| s.display().to_string()).unwrap_or_default();
        Some(match &self.dos {
            Some((file, d)) => band_plot::figure_with_dos(b, v, &source, d, &file.display().to_string()),
            None => band_plot::figure(b, v, &source),
        })
    }
}

#[derive(Clone)]
struct Widgets {
    window: gtk4::glib::WeakRef<Window>,
    area: gtk4::glib::WeakRef<DrawingArea>,
    file_label: Label,
    spin: DropDown,
    efermi: SpinButton,
    efermi_reset: Button,
    efermi_scf: Button,
    efermi_vbm: Button,
    dos: CheckButton,
    dos_file: Button,
    dos_max: SpinButton,
    mark_gap: CheckButton,
    e_min: SpinButton,
    e_max: SpinButton,
    width: SpinButton,
    fat_btn: Button,
    fat_box: FlowBox,
    /// The switches in `fat_box`, in order.
    fat_checks: Rc<RefCell<Vec<CheckButton>>>,
    /// Shown once fat bands are loaded.
    fat_row: GtkBox,
    ribbons: DropDown,
    orbital: DropDown,
    atoms: Entry,
    from_selection: Button,
    summary: Label,
    save_fig: Button,
    save_csv: Button,
    save_py: Button,
    style: DropDown,
    style_specs: Rc<RefCell<Vec<String>>>,
}

/// The file to read for the tab's `source`: itself when it is a
/// vasprun.xml, else what its folder has.
fn find_bands(source: &Path) -> Option<PathBuf> {
    let name = source.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
    if name.contains("vasprun") && name.ends_with(".xml") && crate::io::vasprun::sniff(&source.to_string_lossy()) {
        return Some(source.to_path_buf());
    }
    crate::io::find_bands_in(source.parent()?)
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
            (source.as_deref().and_then(find_bands), dir)
        }
    };
    let spec = state.borrow().config.plot_style.clone();
    let style = load_style(&spec);

    let window = Window::builder().title("Band Structure").transient_for(parent).default_width(1000).default_height(720).build();
    let root = GtkBox::new(Orientation::Vertical, 6);
    root.set_margin_top(8);
    root.set_margin_bottom(8);
    root.set_margin_start(8);
    root.set_margin_end(8);

    // Row 1: file, style, output.
    let row1 = GtkBox::new(Orientation::Horizontal, 8);
    let open = Button::with_label("Open\u{2026}");
    let file_label = Label::new(Some("No file"));
    file_label.set_ellipsize(gtk4::pango::EllipsizeMode::Middle);
    file_label.set_hexpand(true);
    file_label.set_xalign(0.0);
    let spin = DropDown::from_strings(&["Side by side", "Overlaid", "Spin up", "Spin down"]);
    spin.set_tooltip_text(Some(
        "Side by side: spin up and spin down in two panels sharing the energy axis. Overlaid: one panel, spin down dashed.",
    ));
    let efermi = SpinButton::with_range(-1000.0, 1000.0, 0.01);
    efermi.set_digits(4);
    efermi.set_value(0.0);
    efermi.set_tooltip_text(Some(
        "The energy zero, eV: the self-consistent run's E_F when CView finds that run, else the file's. Type another to measure from it.",
    ));
    let efermi_reset = Button::with_label("File E_F");
    efermi_reset.set_tooltip_text(Some("Measure energies from the E_F written in the file"));
    let efermi_scf = Button::with_label("SCF E_F");
    efermi_scf.set_visible(false);
    let efermi_vbm = Button::with_label("VBM");
    efermi_vbm.set_visible(false);
    efermi_vbm.set_tooltip_text(Some("Measure energies from the top of the valence band"));
    let dos = CheckButton::with_label("Density of states");
    dos.set_tooltip_text(Some(
        "Beside the bands, on the same energy axis: the DOS of the self-consistent run, or of a run in a folder named after it. \
         Atom types and orbitals have the same colour in both.",
    ));
    let dos_file = Button::with_label("Choose DOS\u{2026}");
    dos_file.set_tooltip_text(Some("Take the density of states from another file (DOSCAR, vasprun.xml, QE .dos / .pdos_tot)"));
    let mark_gap = CheckButton::with_label("Mark band gap");
    mark_gap.set_tooltip_text(Some("Dots at the band edges, and the size of the gap"));
    let (specs, labels) = style_items(&spec);
    let style_dd = DropDown::from_strings(&labels.iter().map(String::as_str).collect::<Vec<_>>());
    style_dd.set_selected(0);
    style_dd.set_tooltip_text(Some("Matplotlib style (Preferences \u{2192} Export / Plot), shared with the DOS window"));
    let save_fig = Button::with_label("Save Figure\u{2026}");
    let save_csv = Button::with_label("Export Data\u{2026}");
    save_csv.set_tooltip_text(Some("Every band at every k-point as CSV (E \u{2212} E_F)"));
    let save_py = Button::with_label("Matplotlib Script\u{2026}");
    save_py.set_tooltip_text(Some(
        "A Python script that draws this figure with matplotlib, in the same style and with no figure size of its own, plus its data beside it",
    ));
    // The file's name is in the window title and the summary line.
    row1.append(&open);
    let spacer = Label::new(None);
    spacer.set_hexpand(true);
    row1.append(&spacer);
    row1.append(&Label::new(Some("Style")));
    row1.append(&style_dd);
    row1.append(&save_fig);
    row1.append(&save_csv);
    row1.append(&save_py);

    // Row 2: spins, E_F, energy window. Row 3: fat bands, ribbon width.
    let row2 = GtkBox::new(Orientation::Horizontal, 8);
    let row3 = GtkBox::new(Orientation::Horizontal, 8);
    let fat_btn = Button::with_label("Load Fat Bands");
    fat_btn.set_tooltip_text(Some(
        "Read the orbital projections (VASP LORBIT or QE projwfc.x) to show each band's weight on an atom type and orbital. \
         Streams the whole file: a few seconds for a few hundred MB.",
    ));
    let (fat_box, fat_scroll) = switch_box();
    let fat_row = GtkBox::new(Orientation::Horizontal, 8);
    let ribbons = DropDown::from_strings(&["Orbital weights", "Spin along x", "Spin along y", "Spin along z"]);
    ribbons.set_tooltip_text(Some(
        "What the ribbons show: the weight of a state on the chosen orbitals as the ribbon's width, or its spin along an axis (of SAXIS) as the colour",
    ));
    let orbital = DropDown::from_strings(&["s p d f", "Single orbitals"]);
    orbital.set_tooltip_text(Some("Orbitals summed over each l, or one by one (d_xy, d_yz \u{2026}; VASP LORBIT = 11 or non-SOC QE projwfc.x)"));
    let atoms = Entry::new();
    atoms.set_placeholder_text(Some("e.g. 3, 5-8"));
    atoms.set_width_chars(12);
    atoms.set_max_width_chars(16);
    atoms.set_tooltip_text(Some(ATOMS_HELP));
    let from_selection = Button::with_label("From Selection");
    from_selection.set_tooltip_text(Some("Use the atoms selected in the main view (its current tab must show the same structure)"));
    let num = |lo: f64, hi: f64, step: f64, val: f64, digits: u32| {
        let s = SpinButton::with_range(lo, hi, step);
        s.set_digits(digits);
        s.set_value(val);
        s
    };
    let width = num(0.5, 30.0, 0.5, band_plot::RIBBON[0], 1);
    width.set_tooltip_text(Some("Width (pt) of a band's ribbon where its weight is 1"));
    let dos_max = num(0.0, 100_000.0, 1.0, 0.0, 1);
    dos_max.set_tooltip_text(Some("Upper limit of the DOS axis, states/eV per cell; 0: the highest curve in the window"));
    let e_min = num(-100.0, 100.0, 0.5, -3.0, 1);
    let e_max = num(-100.0, 100.0, 0.5, 3.0, 1);
    row2.append(&spin);
    row2.append(&Label::new(Some("E_F")));
    row2.append(&efermi);
    row2.append(&efermi_scf);
    row2.append(&efermi_reset);
    row2.append(&efermi_vbm);
    let spacer = Label::new(None);
    spacer.set_hexpand(true);
    row2.append(&spacer);
    for (text, w) in [("E \u{2212} E_F from", &e_min), ("to", &e_max)] {
        row2.append(&Label::new(Some(text)));
        row2.append(w);
    }
    row2.append(&Label::new(Some("eV")));
    row3.append(&fat_btn);
    row3.append(&ribbons);
    row3.append(&orbital);
    row3.append(&Label::new(Some("Atoms")));
    row3.append(&atoms);
    row3.append(&from_selection);
    let spacer = Label::new(None);
    spacer.set_hexpand(true);
    row3.append(&spacer);
    row3.append(&Label::new(Some("Ribbon width")));
    row3.append(&width);
    // The DOS beside the bands, and the gap.
    let row_dos = GtkBox::new(Orientation::Horizontal, 8);
    row_dos.append(&dos);
    row_dos.append(&dos_file);
    row_dos.append(&Label::new(Some("DOS max")));
    row_dos.append(&dos_max);
    let spacer = Label::new(None);
    spacer.set_hexpand(true);
    row_dos.append(&spacer);
    row_dos.append(&mark_gap);
    // Row 4, once loaded: a switch per orbital.
    fat_row.append(&fat_scroll);
    fat_row.set_visible(false);

    let area = DrawingArea::new();
    area.set_vexpand(true);
    area.set_hexpand(true);
    let summary = Label::new(None);
    summary.set_xalign(0.0);
    summary.set_selectable(true);
    summary.set_wrap(true);
    root.append(&row1);
    root.append(&row2);
    root.append(&row_dos);
    root.append(&row3);
    root.append(&fat_row);
    root.append(&area);
    root.append(&summary);
    // Menus that only some files have a use for.
    ribbons.set_visible(false);
    orbital.set_visible(false);
    window.set_child(Some(&root));

    let page = Rc::new(RefCell::new(Page { bands: None, path: None, view: None, gap: BandGap::default(), dos: None, dos_job: None, job: None, busy: None, failed: None, style, style_spec: spec.clone() }));
    let ui = Widgets {
        window: window.downgrade(),
        area: area.downgrade(),
        file_label,
        spin,
        efermi,
        efermi_reset,
        efermi_scf,
        efermi_vbm,
        dos,
        dos_file,
        dos_max,
        mark_gap,
        e_min,
        e_max,
        width,
        fat_btn,
        fat_box,
        fat_checks: Rc::new(RefCell::new(Vec::new())),
        fat_row,
        ribbons,
        orbital,
        atoms,
        from_selection,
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
            match p.figure() {
                Some((panels, titles)) => {
                    cr.set_source_rgb(0.82, 0.82, 0.82);
                    cr.paint().ok();
                    let (fw, fh) = p.style.size_pt();
                    let margin = 12.0;
                    let k = ((w - 2.0 * margin) / fw).min((h - 2.0 * margin) / fh).max(0.01);
                    cr.save().ok();
                    cr.translate((w - k * fw) / 2.0, (h - k * fh) / 2.0);
                    cr.scale(k, k);
                    plot::draw_row(cr, &panels, &titles, &p.style, None);
                    cr.restore().ok();
                }
                None => {
                    let msg = p.busy.or(p.failed.as_deref()).unwrap_or("Open a band-structure file (VASP vasprun.xml / EIGENVAL / PROCAR, QE XML / bands.x)");
                    canvas_message(cr, w, h, msg);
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
            choose_file(&win, start, move |p| load(&page, &ui, p, None));
        });
    }
    let changed = {
        let (page, ui) = (page.clone(), ui.clone());
        Rc::new(move || apply_controls(&page, &ui))
    };
    for dd in [&ui.spin, &ui.ribbons] {
        let f = changed.clone();
        dd.connect_selected_notify(move |_| f());
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.orbital.clone().connect_selected_notify(move |dd| {
            if let Some(v) = page.borrow_mut().view.as_mut() {
                v.single_orbitals = dd.selected() == 1;
                v.fat.clear();
            }
            rebuild_fat(&page, &ui);
            redraw(&ui);
        });
    }
    {
        let ui = ui.clone();
        let page = page.clone();
        ui.atoms.clone().connect_changed(move |_| {
            check_atoms(&page, &ui);
        });
    }
    {
        // Enter in the Atoms field reads the projections (again) for them.
        let ui = ui.clone();
        ui.atoms.clone().connect_activate(move |_| ui.fat_btn.emit_clicked());
    }
    {
        let (page, ui, state) = (page.clone(), ui.clone(), state.clone());
        ui.from_selection.clone().connect_clicked(move |_| {
            let Some(elements) = page.borrow().bands.as_ref().map(|b| b.elements.clone()) else { return };
            match selected_atoms(&state.borrow(), &elements) {
                Ok(atoms) => {
                    ui.atoms.set_text(&orbital::atoms_text(&atoms));
                    ui.fat_btn.emit_clicked();
                }
                Err(e) => console::log_warn(&format!("Band Structure: {e}")),
            }
        });
    }
    for s in [&ui.efermi, &ui.e_min, &ui.e_max, &ui.width, &ui.dos_max] {
        let f = changed.clone();
        s.connect_value_changed(move |_| f());
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.efermi_reset.clone().connect_clicked(move |_| {
            let ef = page.borrow().bands.as_ref().and_then(|b| b.efermi);
            if let Some(ef) = ef {
                ui.efermi.set_value(ef);
            }
        });
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.efermi_scf.clone().connect_clicked(move |_| {
            let ef = page.borrow().bands.as_ref().and_then(|b| b.scf_efermi.as_ref().map(|s| s.0));
            if let Some(ef) = ef {
                ui.efermi.set_value(ef);
            }
        });
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.efermi_vbm.clone().connect_clicked(move |_| {
            let top = page.borrow().gap.whole.map(|g| g.vbm.energy);
            if let Some(top) = top {
                ui.efermi.set_value(top);
            }
        });
    }
    {
        let f = changed.clone();
        ui.mark_gap.connect_toggled(move |_| f());
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.dos.clone().connect_toggled(move |c| {
            if !c.is_active() {
                let mut p = page.borrow_mut();
                (p.dos, p.dos_job) = (None, None);
                drop(p);
                redraw(&ui);
            } else if page.borrow().dos.is_none() {
                load_dos(&page, &ui, None);
            }
        });
    }
    {
        let (page, ui, win) = (page.clone(), ui.clone(), window.downgrade());
        ui.dos_file.clone().connect_clicked(move |_| {
            let Some(win) = win.upgrade() else { return };
            let start = page.borrow().path.as_ref().and_then(|p| p.parent().map(Path::to_path_buf));
            let (page, ui) = (page.clone(), ui.clone());
            crate::ui::dos_window::choose_file(&win, start, move |p| load_dos(&page, &ui, Some(p)));
        });
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.fat_btn.clone().connect_clicked(move |_| {
            let Some(atoms) = check_atoms(&page, &ui) else { return };
            let path = page.borrow().path.clone();
            if let Some(p) = path {
                load(&page, &ui, p, Some(Fat { atoms }));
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
            rebuild_fat(&page, &ui);
            redraw(&ui);
        });
    }
    for (button, what) in [(&ui.save_fig, Output::Figure), (&ui.save_csv, Output::Data), (&ui.save_py, Output::Script)] {
        let (page, ui) = (page.clone(), ui.clone());
        button.clone().connect_clicked(move |_| save_dialog(&page, &ui, what));
    }

    window.present();
    if let Some(out) = std::env::var_os("CVIEW_BANDS_SNAPSHOT") {
        snapshot_when_drawn(&page, &ui, &window, PathBuf::from(out), std::env::var_os("CVIEW_BANDS_FAT").is_some());
    }
    match path {
        Some(p) => load(&page, &ui, p, None),
        None => {
            if had_source {
                console::log_info("Band Structure: no VASP or Quantum ESPRESSO band file beside the current file; use Open\u{2026}");
            }
        }
    }
}

/// Debugging aid: `CVIEW_BANDS_SNAPSHOT=out.png cview run.vasprun.xml` opens
/// this window on the file, (with `CVIEW_BANDS_FAT=1`) loads fat bands and
/// shows the first two choices, saves the whole window and quits.
/// `CVIEW_BANDS_VIEW="atoms=3;single;ribbons=3;on=4,9;window=-1,2"` sets the
/// Atoms field before loading, then the menus (entries from 0), the
/// switches to turn on and the energy window; "dos", "gap" and "vbm" put
/// the DOS beside the bands, mark the gap and measure from the valence band.
fn snapshot_when_drawn(page: &Rc<RefCell<Page>>, ui: &Widgets, window: &Window, out: PathBuf, fat: bool) {
    let (page, ui, win) = (page.clone(), ui.clone(), window.downgrade());
    let view = std::env::var("CVIEW_BANDS_VIEW").unwrap_or_default();
    let option = move |key: &str| view.split(';').find_map(|p| Some(p.strip_prefix(key)?.trim_start_matches('=').to_string()));
    let (mut asked_fat, mut asked_dos) = (false, false);
    let mut settled = 0;
    gtk4::glib::timeout_add_local(std::time::Duration::from_millis(250), move || {
        let (loaded, has_w, busy) = {
            let p = page.borrow();
            (p.bands.is_some() || p.failed.is_some(), p.bands.as_ref().is_some_and(|b| b.weights.is_some()), p.job.is_some())
        };
        if !loaded || busy {
            return gtk4::glib::ControlFlow::Continue;
        }
        // Fat bands that cannot be read leave the plain ones.
        let fat = fat && page.borrow().bands.is_some() && !(asked_fat && page.borrow().failed.is_some());
        if fat && !has_w {
            if !asked_fat {
                asked_fat = true;
                if let Some(a) = option("atoms") {
                    ui.atoms.set_text(&a);
                }
                ui.fat_btn.emit_clicked();
            }
            return gtk4::glib::ControlFlow::Continue;
        }
        if fat && settled == 0 {
            if option("single").is_some() {
                ui.orbital.set_selected(1);
            }
            if let Some(k) = option("ribbons").and_then(|v| v.parse().ok()) {
                ui.ribbons.set_selected(k);
            }
            let on: Vec<usize> = option("on").unwrap_or("0,1".into()).split(',').filter_map(|k| k.parse().ok()).collect();
            let checks = ui.fat_checks.borrow().clone();
            for check in on.iter().filter_map(|k| checks.get(*k)) {
                check.set_active(true);
            }
        }
        if settled == 0 {
            if option("dos").is_some() && !asked_dos {
                asked_dos = true;
                ui.dos.set_active(true);
                return gtk4::glib::ControlFlow::Continue;
            }
            if page.borrow().dos_job.is_some() {
                return gtk4::glib::ControlFlow::Continue;
            }
            ui.mark_gap.set_active(option("gap").is_some());
            if option("vbm").is_some() {
                ui.efermi_vbm.emit_clicked();
            }
            if let Some((a, b)) = option("window").and_then(|w| w.split_once(',').map(|(a, b)| (a.to_string(), b.to_string()))) {
                ui.e_min.set_value(a.parse().unwrap_or(-3.0));
                ui.e_max.set_value(b.parse().unwrap_or(3.0));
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
        ui.spin.upcast_ref::<gtk4::Widget>(),
        ui.efermi.upcast_ref(),
        ui.efermi_reset.upcast_ref(),
        ui.e_min.upcast_ref(),
        ui.e_max.upcast_ref(),
        ui.width.upcast_ref(),
        ui.dos.upcast_ref(),
        ui.dos_file.upcast_ref(),
        ui.dos_max.upcast_ref(),
        ui.fat_btn.upcast_ref(),
        ui.atoms.upcast_ref(),
        ui.from_selection.upcast_ref(),
        ui.save_fig.upcast_ref(),
        ui.save_csv.upcast_ref(),
        ui.save_py.upcast_ref(),
    ] {
        w.set_sensitive(on);
    }
}

fn apply_controls(page: &Rc<RefCell<Page>>, ui: &Widgets) {
    let top = page.borrow().gap.whole.map(|g| g.vbm.energy);
    if let Some(v) = page.borrow_mut().view.as_mut() {
        v.spin = match ui.spin.selected() {
            1 => SpinShow::Overlaid,
            2 => SpinShow::Up,
            3 => SpinShow::Down,
            _ => SpinShow::SideBySide,
        };
        v.efermi = ui.efermi.value();
        v.from_vbm = top.is_some_and(|t| (t - v.efermi).abs() < 6e-5);
        if let (true, Some(t)) = (v.from_vbm, top) {
            v.efermi = t;
        }
        v.mark_gap = ui.mark_gap.is_active();
        v.dos_max = Some(ui.dos_max.value()).filter(|m| *m > 0.0);
        v.e_min = ui.e_min.value();
        v.e_max = ui.e_max.value();
        v.ribbon = ui.width.value();
        v.spin_axis = (ui.ribbons.get_visible() && ui.ribbons.selected() > 0).then(|| ui.ribbons.selected() as usize - 1);
        // The orbital switches have no part in a plot of the spin.
        ui.fat_row.set_sensitive(v.spin_axis.is_none());
        ui.orbital.set_sensitive(v.spin_axis.is_none());
    }
    redraw(ui);
}

const ATOMS_HELP: &str = "Atoms by number, from 1 in the file's order (POSCAR / QE ATOMIC_POSITIONS): 3, 5-8. \
     Their fat bands, summed, are offered beside the atom types'. Press Enter to read them.";

/// The atoms typed, None (and the field marked) when it is not a list.
fn check_atoms(page: &Rc<RefCell<Page>>, ui: &Widgets) -> Option<Vec<usize>> {
    let n = page.borrow().bands.as_ref().map_or(0, |b| b.elements.len());
    match orbital::parse_atoms(&ui.atoms.text(), n) {
        Ok(v) => {
            ui.atoms.remove_css_class("error");
            ui.atoms.set_tooltip_text(Some(ATOMS_HELP));
            Some(v)
        }
        Err(e) => {
            ui.atoms.add_css_class("error");
            ui.atoms.set_tooltip_text(Some(&e));
            None
        }
    }
}

/// One switch per fat-band choice, with its colour as a dot.
fn rebuild_fat(page: &Rc<RefCell<Page>>, ui: &Widgets) {
    while let Some(c) = ui.fat_box.first_child() {
        ui.fat_box.remove(&c);
    }
    ui.fat_checks.borrow_mut().clear();
    let p = page.borrow();
    let (Some(b), Some(v)) = (&p.bands, &p.view) else { return };
    ui.fat_row.set_visible(b.weights.is_some());
    if b.weights.is_none() {
        return;
    }
    for (c, o, name) in band_plot::fat_choices(b, v.single_orbitals) {
        let item = GtkBox::new(Orientation::Horizontal, 4);
        let swatch = DrawingArea::new();
        swatch.set_content_width(12);
        swatch.set_content_height(12);
        swatch.set_valign(Align::Center);
        {
            // The series' colour; an empty ring while it is off, as it gets
            // one when it is switched on.
            let page = page.clone();
            swatch.set_draw_func(move |_, cr, w, h| {
                let p = page.borrow();
                let chosen = p.view.as_ref().and_then(|v| v.chosen(c, o)).map(|f| f.colour);
                let rgb = chosen.map_or((0.5, 0.5, 0.5, 1.0), |c| p.style.series(c));
                cr.set_source_rgba(rgb.0, rgb.1, rgb.2, rgb.3);
                cr.set_line_width(1.0);
                cr.arc(w as f64 / 2.0, h as f64 / 2.0, (w.min(h) as f64) / 2.0 - 1.0, 0.0, std::f64::consts::TAU);
                if chosen.is_some() { cr.fill() } else { cr.stroke() }.ok();
            });
        }
        let check = markup_check(&name);
        check.set_active(v.chosen(c, o).is_some());
        let (page, ui2, dot) = (page.clone(), ui.clone(), swatch.downgrade());
        check.connect_toggled(move |chk| {
            {
                let mut p = page.borrow_mut();
                if let Some(v) = p.view.as_mut() {
                    v.choose(c, o, chk.is_active());
                }
            }
            if let Some(d) = dot.upgrade() {
                d.queue_draw();
            }
            redraw(&ui2);
        });
        item.append(&swatch);
        item.append(&check);
        ui.fat_checks.borrow_mut().push(check);
        ui.fat_box.insert(&item, -1);
    }
}

fn choose_file(win: &Window, start: Option<PathBuf>, on_file: impl Fn(PathBuf) + 'static) {
    let native = FileChooserNative::new(Some("Open Band Structure"), Some(win), FileChooserAction::Open, Some("Open"), Some("Cancel"));
    let f = FileFilter::new();
    f.set_name(Some("Band files (vasprun.xml, EIGENVAL, PROCAR, QE *.xml / *.dat)"));
    f.add_pattern("*.xml");
    f.add_pattern("EIGENVAL*");
    f.add_pattern("PROCAR*");
    f.add_pattern("*.dat");
    f.add_pattern("*.bands*");
    native.add_filter(&f);
    let all = FileFilter::new();
    all.set_name(Some("All files"));
    all.add_pattern("*");
    native.add_filter(&all);
    native.connect_response(move |d, resp| {
        if resp == ResponseType::Accept {
            if let Some(p) = d.file().and_then(|f| f.path()) {
                on_file(p);
            }
        }
    });
    crate::utils::file_chooser::show_in(&native, start.as_deref());
}

/// Read `path` on a worker (with the projections for `fat`).
fn load(page: &Rc<RefCell<Page>>, ui: &Widgets, path: PathBuf, want: Option<Fat>) {
    let fat = want.is_some();
    let worker_path = path.clone();
    let (page2, ui2) = (page.clone(), ui.clone());
    let started = std::time::Instant::now();
    let job = crate::utils::task::spawn(
        move |cancel| {
            crate::io::load_bands_cancellable(&worker_path.to_string_lossy(), want.as_ref(), &|| cancel.is_cancelled()).transpose()
        },
        move |result| {
            {
                let mut p = page2.borrow_mut();
                p.job = None;
                p.busy = None;
                p.failed = None;
            }
            match result {
                Ok(b) => {
                    if fat {
                        console::log_info(&format!("Read the projections of {} in {:.1} s", path.display(), started.elapsed().as_secs_f64()));
                    }
                    show_bands(&page2, &ui2, path, b, fat);
                }
                Err(e) => {
                    let shown = page2.borrow().path.clone().filter(|_| page2.borrow().bands.is_some());
                    let msg = show_failure(&ui2.summary, shown.as_deref(), &path, &e);
                    page2.borrow_mut().failed = Some(msg);
                    if shown.is_none() {
                        ui2.file_label.set_text(&path.display().to_string());
                    }
                    ui2.fat_btn.set_label("Load Fat Bands");
                    ui2.fat_btn.set_sensitive(page2.borrow().bands.is_some() && !fat);
                    redraw(&ui2);
                }
            }
        },
    );
    let mut p = page.borrow_mut();
    p.job = Some(job);
    if fat {
        drop(p);
        ui.fat_btn.set_label("Reading projections\u{2026}");
        ui.fat_btn.set_sensitive(false);
    } else {
        p.busy = Some("Reading\u{2026}");
        drop(p);
        redraw(ui);
    }
}

/// Put a density of states beside the bands: `file`, or the one that belongs
/// to the band run.
fn load_dos(page: &Rc<RefCell<Page>>, ui: &Widgets, file: Option<PathBuf>) {
    let (Some(b), Some(path)) = (page.borrow().bands.clone(), page.borrow().path.clone()) else { return };
    // The worker needs no weights, which can be large.
    let run = Bands { weights: None, ..(*b).clone() };
    let chosen = file.clone();
    let (page2, ui2) = (page.clone(), ui.clone());
    let job = crate::utils::task::spawn(
        move |cancel| {
            let stop = || cancel.is_cancelled();
            let found = match &file {
                Some(f) => crate::io::load_dos_cancellable(&f.to_string_lossy(), &stop).map(|d| d.map(|d| (f.clone(), d))),
                None => Ok(crate::io::bands_dos::find(&path, &run, &stop)),
            };
            (!stop()).then_some(found)
        },
        move |found| {
            page2.borrow_mut().dos_job = None;
            match found {
                Ok(Some((file, d))) => {
                    for n in band_plot::dos_mismatch(&b, &d) {
                        console::log_warn(&format!("{}: {n}", file.display()));
                    }
                    console::log_info(&format!("Density of states beside the bands: {}", file.display()));
                    ui2.dos.set_tooltip_text(Some(&format!("The density of states of {}", file.display())));
                    page2.borrow_mut().dos = Some((file, Rc::new(d)));
                    ui2.dos.set_active(true);
                }
                Ok(None) => {
                    ui2.dos.set_active(false);
                    console::log_warn(
                        "Band Structure: found no density of states of this crystal from a k-mesh (looked in the self-consistent run's \
                         folder and in folders named DOS). Use Choose DOS\u{2026}",
                    );
                }
                Err(e) => {
                    let name = chosen.map(|p| p.display().to_string()).unwrap_or_default();
                    console::log_error(&format!("Could not read the density of states {name}: {e}"));
                    if page2.borrow().dos.is_none() {
                        ui2.dos.set_active(false);
                    }
                }
            }
            redraw(&ui2);
        },
    );
    page.borrow_mut().dos_job = Some(job);
}

fn show_bands(page: &Rc<RefCell<Page>>, ui: &Widgets, path: PathBuf, b: Bands, fat: bool) {
    for n in &b.notes {
        console::log_warn(&format!("{}: {n}", path.display()));
    }
    let same_file = page.borrow().path.as_ref() == Some(&path);
    // Keep the view (energy window, E_F typed) when fat bands are added.
    let mut view = match page.borrow().view.clone() {
        Some(v) if same_file => v,
        _ => BandView::for_bands(&b),
    };
    // The chosen atoms' entry may be gone.
    view.fat.retain(|f| f.comp < b.components.len());
    if !same_file {
        ui.atoms.set_text("");
        ui.orbital.set_selected(0);
        ui.ribbons.set_selected(0);
    }
    let spin_parts = b.weights.as_ref().is_some_and(|w| w.channels == 4);
    let single = b.weights.as_ref().is_some_and(|w| orbital::is_lm(w.ls.len()));
    let ef = view.efermi;
    let gap = band_gap::analyze(&b);
    let (facts, summary) = (summary(&b, &path), format!("{}\n{}", band_gap::describe(&b, &gap), summary(&b, &path)));
    let report = format!("{facts}\n{}", band_gap::report(&b, &gap));
    let insulator = gap.whole.is_some();
    let ribbon = view.ribbon;
    let has_weights = b.weights.is_some();
    let two_spins = b.spins == 2;
    let scf = b.scf_efermi.as_ref().map(|s| s.1.clone());
    {
        let mut p = page.borrow_mut();
        p.bands = Some(Rc::new(b));
        p.view = Some(view);
        p.path = Some(path.clone());
        p.gap = gap;
        if !same_file {
            (p.dos, p.dos_job) = (None, None);
        }
    }
    ui.file_label.set_text(&path.display().to_string());
    if let Some(w) = ui.window.upgrade() {
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
        w.set_title(Some(&format!("Band Structure \u{2014} {name}")));
    }
    ui.summary.remove_css_class("error");
    ui.summary.set_text(&summary);
    if !fat || !same_file {
        console::info(&report);
    }
    set_enabled(ui, true);
    ui.spin.set_sensitive(two_spins);
    ui.fat_btn.set_label(if has_weights { "Read Again" } else { "Load Fat Bands" });
    ui.fat_btn.set_tooltip_text(Some(if has_weights {
        "Read the projections again, for the atoms typed in Atoms"
    } else {
        "Read the orbital projections (VASP LORBIT or QE projwfc.x) to show each band's weight on an atom type and orbital. \
         Streams the whole file: a few seconds for a few hundred MB."
    }));
    ui.ribbons.set_visible(spin_parts);
    ui.orbital.set_visible(single);
    ui.efermi_scf.set_visible(scf.is_some());
    if let Some(file) = &scf {
        ui.efermi_scf.set_tooltip_text(Some(&format!("Measure energies from the E_F of the self-consistent run {}", file.display())));
    }
    ui.efermi_vbm.set_visible(insulator);
    ui.mark_gap.set_sensitive(insulator || page.borrow().gap.spins.iter().any(Option::is_some));
    ui.width.set_value(ribbon);
    ui.efermi.set_value(ef);
    apply_controls(page, ui);
    if !same_file && ui.dos.is_active() {
        load_dos(page, ui, None);
    }
    rebuild_fat(page, ui);
    redraw(ui);
}

fn summary(b: &Bands, path: &Path) -> String {
    let route: Vec<&str> = b.corners.iter().map(|c| if c.1.is_empty() { "?" } else { c.1.as_str() }).collect();
    format!(
        "{} ({}): {} bands at {} k-points, {}; path {}; {}E_F in the file {}",
        b.system,
        path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default(),
        b.bands(),
        b.kpoints.len(),
        match (b.spins, b.weights.as_ref().map(|w| w.channels)) {
            (2, _) => "spin-polarised",
            (_, Some(4)) => "non-collinear",
            _ => "one spin channel",
        },
        route.join("\u{2013}"),
        b.scf_efermi.as_ref().map_or(String::new(), |(ef, p)| {
            let short: Vec<_> = p.components().rev().take(2).map(|c| c.as_os_str().to_string_lossy().to_string()).collect();
            format!("E_F of the self-consistent run = {ef} eV ({}); ", short.into_iter().rev().collect::<Vec<_>>().join("/"))
        }),
        b.efermi.map_or("is missing".to_string(), |e| format!("= {e} eV")),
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
        // "1.vasprun.xml" → "1_bands", "vasprun.xml" → "vasprun_bands".
        let stem = name.trim_end_matches(".xml").trim_end_matches(".vasprun").to_string();
        (if stem.is_empty() { "bands".into() } else { stem }, path.parent().map(Path::to_path_buf))
    };
    let (title, ext) = match what {
        Output::Figure => ("Save Band Structure Figure", "pdf"),
        Output::Data => ("Export Band Data", "csv"),
        Output::Script => ("Save Matplotlib Script (its data are written beside it)", "py"),
    };
    let native = FileChooserNative::new(Some(title), Some(&win), FileChooserAction::Save, Some("Save"), Some("Cancel"));
    native.set_current_name(&format!("{stem}_bands.{ext}"));
    let page = page.clone();
    native.connect_response(move |d, resp| {
        if resp != ResponseType::Accept {
            return;
        }
        let Some(path) = d.file().and_then(|f| f.path()) else { return };
        let p = page.borrow();
        let (Some(b), Some(v)) = (&p.bands, &p.view) else { return };
        let src = p.path.as_ref().map(|s| s.display().to_string()).unwrap_or_default();
        let result = match what {
            Output::Data => std::fs::write(&path, band_plot::csv(b, v, &src)).map_err(|e| e.to_string()),
            Output::Figure => {
                let (panels, titles) = p.figure().unwrap_or_default();
                plot::save_row(&path, &panels, &titles, &p.style)
            }
            Output::Script => {
                let (panels, titles) = p.figure().unwrap_or_default();
                plot::script_row(&panels, &titles, &p.style, &p.style_spec).write(&path).map(|_| ()).map_err(|e| e.to_string())
            }
        };
        match result {
            Ok(()) => console::log_info(&format!("Saved {}", path.display())),
            Err(e) => console::log_error(&format!("Could not save {}: {}", path.display(), e)),
        }
    });
    crate::utils::file_chooser::show_in(&native, dir.as_deref());
}
