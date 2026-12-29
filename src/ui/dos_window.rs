// src/ui/dos_window.rs
//
// Post-process → Density of States: reads a DOS file (VASP DOSCAR or vasprun.xml,
// SPR-KKR *.dos, Quantum ESPRESSO dos.x / projwfc.x)
// and plots it with `rendering::dos_plot` in a matplotlib style
// (`rendering::mpl_style`, Preferences or the Style menu here). The canvas
// shows the figure at the style's figure size, scaled to fit, so what is on
// screen is what Save Figure writes. Controls sit in three rows above the
// plot: file, style and output; what to plot (types, a type's orbitals, or
// atoms chosen by number or picked in the main view; spins); the curves'
// on/off switches, with their colours, and the ranges.
// Opened from the menu it looks for a DOS file beside the structure of the
// current tab; File → Open on a `.dos` file opens it here directly.

use crate::model::dos::Dos;
use crate::model::orbital;
use crate::rendering::dos_plot::{self, DosView, Group, Resolve, SpinView};
use crate::rendering::plot;
use crate::rendering::mpl_style::{self, Style};
use crate::state::AppState;
use crate::utils::console;
use gtk4::prelude::*;
use gtk4::{
    Align, ApplicationWindow, Box as GtkBox, Button, CheckButton, DrawingArea, DropDown, Entry, FileChooserAction,
    FileChooserNative, FileFilter, FlowBox, Label, Orientation, PolicyType, ResponseType, ScrolledWindow,
    SelectionMode, SpinButton, Window,
};
use std::cell::RefCell;
use std::path::{Path, PathBuf};
use std::rc::Rc;

struct Page {
    dos: Option<Rc<Dos>>,
    path: Option<PathBuf>,
    view: Option<DosView>,
    hover: Option<f64>,
    /// The plot last built and the view it shows: moving the pointer
    /// redraws without averaging the atoms again.
    plot: Option<(String, Rc<plot::Plot>)>,
    job: Option<crate::utils::task::JobHandle>,
    /// Why the last file opened could not be read.
    failed: Option<String>,
    style: Style,
    /// The style as named (`Config::plot_style`), for the matplotlib script.
    style_spec: String,
    /// Figure → widget: offset and scale of the last preview drawn.
    preview: (f64, f64, f64),
}

#[derive(Clone)]
struct Widgets {
    window: gtk4::glib::WeakRef<Window>,
    area: gtk4::glib::WeakRef<DrawingArea>,
    file_label: Label,
    resolve: DropDown,
    orbital: DropDown,
    atoms: Entry,
    from_selection: Button,
    spin: DropDown,
    per_atom: CheckButton,
    total: CheckButton,
    e_min: SpinButton,
    e_max: SpinButton,
    y_max: SpinButton,
    series_box: FlowBox,
    summary: Label,
    save_fig: Button,
    save_csv: Button,
    save_py: Button,
    style: DropDown,
    /// Style specs behind the Style menu's items.
    style_specs: Rc<RefCell<Vec<String>>>,
}

/// Open the Density of States window: on `path` if given, else on the
/// newest DOS file beside the current tab's file, else empty with an Open
/// button.
pub fn show(parent: &ApplicationWindow, state: Rc<RefCell<AppState>>, path: Option<PathBuf>) {
    let (path, search_dir) = match path {
        Some(p) => (Some(p), None),
        None => {
            let source = {
                let st = state.borrow();
                st.tabs.get(st.active_tab_index).and_then(|t| t.source_path.clone())
            };
            let dir = source.as_deref().and_then(|p| p.parent().map(Path::to_path_buf));
            // The tab's own vasprun.xml first: it may hold the DOS itself.
            let own = source.filter(|p| {
                let name = p.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
                name.contains("vasprun") && name.ends_with(".xml") && crate::io::vasprun::sniff(&p.to_string_lossy())
            });
            let found = own.or_else(|| dir.as_deref().and_then(|d| crate::io::find_dos_in(d).into_iter().next()));
            (found, dir)
        }
    };
    let spec = state.borrow().config.plot_style.clone();
    let style = load_style(&spec);

    let window = Window::builder()
        .title("Density of States")
        .transient_for(parent)
        .default_width(1000)
        .default_height(680)
        .modal(false)
        .build();

    let root = GtkBox::new(Orientation::Vertical, 6);
    root.set_margin_top(8);
    root.set_margin_bottom(8);
    root.set_margin_start(8);
    root.set_margin_end(8);

    // Row 1: file and what to plot.
    let row1 = GtkBox::new(Orientation::Horizontal, 8);
    let open = Button::with_label("Open\u{2026}");
    let file_label = Label::new(Some("No file"));
    file_label.set_ellipsize(gtk4::pango::EllipsizeMode::Middle);
    file_label.set_hexpand(true);
    file_label.set_xalign(0.0);
    let resolve = DropDown::from_strings(&["Atom types"]);
    resolve.set_tooltip_text(Some("One curve per atom type, the orbitals of one type, or atoms you choose by number"));
    let orbital = DropDown::from_strings(&["s p d f", "Single orbitals"]);
    orbital.set_tooltip_text(Some("Orbitals summed over each l, or one by one (d_xy, d_yz \u{2026}; VASP LORBIT = 11 or QE projwfc.x)"));
    let atoms = Entry::new();
    atoms.set_placeholder_text(Some("e.g. 3, 5-8"));
    atoms.set_width_chars(12);
    atoms.set_max_width_chars(16);
    let from_selection = Button::with_label("From Selection");
    from_selection.set_tooltip_text(Some("Use the atoms selected in the main view (its current tab must show the same structure)"));
    let spin = DropDown::from_strings(&["Spin split", "Sum of spins"]);
    spin.set_tooltip_text(Some("Spin split: spin up drawn up, spin down mirrored below, as in the file"));
    let per_atom = CheckButton::with_label("Per atom");
    per_atom.set_tooltip_text(Some("Each type per atom instead of per formula unit or cell (hides the total)"));
    let total = CheckButton::with_label("Total");
    total.set_active(true);
    let save_fig = Button::with_label("Save Figure\u{2026}");
    let save_csv = Button::with_label("Export Data\u{2026}");
    save_csv.set_tooltip_text(Some("The plotted curves as CSV"));
    let save_py = Button::with_label("Matplotlib Script\u{2026}");
    save_py.set_tooltip_text(Some(
        "A Python script that draws this figure with matplotlib, in the same style and with no figure size of its own, \
         plus its data (.csv beside it). Run it to get matplotlib's own figure to edit.",
    ));
    let (specs, labels) = style_items(&spec);
    let style_dd = DropDown::from_strings(&labels.iter().map(String::as_str).collect::<Vec<_>>());
    style_dd.set_selected(0);
    style_dd.set_tooltip_text(Some(
        "Matplotlib style (Preferences \u{2192} Export / Plot). Your styles in the matplotlib stylelib are listed too.",
    ));
    for w in [open.upcast_ref::<gtk4::Widget>(), file_label.upcast_ref()] {
        row1.append(w);
    }
    row1.append(&Label::new(Some("Style")));
    row1.append(&style_dd);
    row1.append(&save_fig);
    row1.append(&save_csv);
    row1.append(&save_py);

    // Row 2: whose DOS, which orbitals, which spins.
    let row_what = GtkBox::new(Orientation::Horizontal, 8);
    row_what.append(&Label::new(Some("Show")));
    row_what.append(&resolve);
    row_what.append(&orbital);
    row_what.append(&Label::new(Some("Atoms")));
    row_what.append(&atoms);
    row_what.append(&from_selection);
    let spacer = Label::new(None);
    spacer.set_hexpand(true);
    row_what.append(&spacer);
    for w in [spin.upcast_ref::<gtk4::Widget>(), per_atom.upcast_ref(), total.upcast_ref()] {
        row_what.append(w);
    }

    // Row 3: curve switches, then the ranges.
    let row2 = GtkBox::new(Orientation::Horizontal, 8);
    let (series_box, series_scroll) = switch_box();
    let spin_entry = |lo: f64, hi: f64, step: f64, val: f64| {
        let s = SpinButton::with_range(lo, hi, step);
        s.set_digits(1);
        s.set_value(val);
        s.set_valign(Align::Center);
        s
    };
    let e_min = spin_entry(-100.0, 100.0, 0.5, -8.0);
    let e_max = spin_entry(-100.0, 100.0, 0.5, 4.0);
    let y_max = spin_entry(0.0, 1000.0, 0.5, 0.0);
    y_max.set_tooltip_text(Some("Largest DOS shown; 0 fits the curves"));
    row2.append(&series_scroll);
    for (text, w) in [("E \u{2212} E_F from", &e_min), ("to", &e_max), ("eV   DOS max", &y_max)] {
        row2.append(&Label::new(Some(text)));
        row2.append(w);
    }

    let area = DrawingArea::new();
    area.set_hexpand(true);
    area.set_vexpand(true);
    let summary = Label::new(None);
    summary.set_xalign(0.0);
    summary.set_selectable(true);
    summary.set_wrap(true);

    root.append(&row1);
    root.append(&row_what);
    root.append(&row2);
    root.append(&area);
    root.append(&summary);
    window.set_child(Some(&root));

    let page = Rc::new(RefCell::new(Page {
        dos: None,
        path: None,
        view: None,
        hover: None,
        plot: None,
        job: None,
        failed: None,
        style,
        style_spec: spec.clone(),
        preview: (0.0, 0.0, 1.0),
    }));
    let ui = Widgets {
        window: window.downgrade(),
        area: area.downgrade(),
        file_label,
        resolve,
        orbital,
        atoms,
        from_selection,
        spin,
        per_atom,
        total,
        e_min,
        e_max,
        y_max,
        series_box,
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
            let mut p = page.borrow_mut();
            let (w, h) = (w as f64, h as f64);
            match (p.dos.clone(), p.view.clone()) {
                (Some(d), Some(v)) => {
                    // The figure at its own size, scaled to fit the canvas.
                    cr.set_source_rgb(0.82, 0.82, 0.82);
                    cr.paint().ok();
                    let (fw, fh) = p.style.size_pt();
                    let margin = 12.0;
                    let k = ((w - 2.0 * margin) / fw).min((h - 2.0 * margin) / fh).max(0.01);
                    let (ox, oy) = ((w - k * fw) / 2.0, (h - k * fh) / 2.0);
                    p.preview = (ox, oy, k);
                    let hover = p.hover.map(|x| (x - ox) / k);
                    cr.save().ok();
                    cr.translate(ox, oy);
                    cr.scale(k, k);
                    let key = format!("{v:?}");
                    let drawn = match &p.plot {
                        Some((k, plot)) if *k == key => plot.clone(),
                        _ => {
                            let plot = Rc::new(dos_plot::plot(&d, &v, ""));
                            p.plot = Some((key, plot.clone()));
                            plot
                        }
                    };
                    plot::draw(cr, &drawn, &p.style, hover);
                    cr.restore().ok();
                }
                _ => {
                    let msg = if p.job.is_some() {
                        "Reading\u{2026}"
                    } else {
                        p.failed.as_deref().unwrap_or(
                            "Open a density-of-states file (VASP DOSCAR or vasprun.xml, SPR-KKR *.dos, QE *.dos / *.pdos_tot)",
                        )
                    };
                    canvas_message(cr, w, h, msg);
                }
            }
        });
    }
    let motion = gtk4::EventControllerMotion::new();
    {
        let (page, area_w) = (page.clone(), area.downgrade());
        motion.connect_motion(move |_, x, _| {
            page.borrow_mut().hover = Some(x);
            if let Some(a) = area_w.upgrade() {
                a.queue_draw();
            }
        });
    }
    {
        let (page, area_w) = (page.clone(), area.downgrade());
        motion.connect_leave(move |_| {
            page.borrow_mut().hover = None;
            if let Some(a) = area_w.upgrade() {
                a.queue_draw();
            }
        });
    }
    area.add_controller(motion);

    // Controls → view.
    let changed = {
        let (page, ui) = (page.clone(), ui.clone());
        Rc::new(move || apply_controls(&page, &ui))
    };
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.resolve.clone().connect_selected_notify(move |_| resolve_changed(&page, &ui));
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.orbital.clone().connect_selected_notify(move |_| resolve_changed(&page, &ui));
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.atoms.clone().connect_changed(move |_| atoms_typed(&page, &ui));
    }
    {
        let (page, ui, state) = (page.clone(), ui.clone(), state.clone());
        ui.from_selection.clone().connect_clicked(move |_| {
            let wanted = page.borrow().dos.as_ref().and_then(|d| d.sites.as_ref().map(|s| s.elements.clone()));
            let Some(elements) = wanted else { return };
            match selected_atoms(&state.borrow(), &elements) {
                Ok(atoms) => ui.atoms.set_text(&orbital::atoms_text(&atoms)),
                Err(e) => console::log_warn(&format!("Density of States: {e}")),
            }
        });
    }
    for c in [&ui.per_atom, &ui.total] {
        let f = changed.clone();
        c.connect_toggled(move |_| f());
    }
    {
        let f = changed.clone();
        ui.spin.connect_selected_notify(move |_| f());
    }
    for s in [&ui.e_min, &ui.e_max, &ui.y_max] {
        let f = changed.clone();
        s.connect_value_changed(move |_| f());
    }

    {
        let (page, ui) = (page.clone(), ui.clone());
        open.connect_clicked(move |_| {
            let Some(win) = ui.window.upgrade() else { return };
            let start = page.borrow().path.as_ref().and_then(|p| p.parent().map(Path::to_path_buf));
            choose_file(&win, start.or_else(|| search_dir.clone()), {
                let (page, ui) = (page.clone(), ui.clone());
                move |p| load(&page, &ui, p)
            });
        });
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.save_fig.clone().connect_clicked(move |_| save_dialog(&page, &ui, Output::Figure));
    }
    {
        let (page, ui, state) = (page.clone(), ui.clone(), state.clone());
        ui.style.clone().connect_selected_notify(move |dd| {
            let Some(spec) = ui.style_specs.borrow().get(dd.selected() as usize).cloned() else { return };
            {
                let mut st = state.borrow_mut();
                if st.config.plot_style == spec {
                    return;
                }
                st.config.plot_style = spec.clone();
                st.save_config();
            }
            {
                let mut p = page.borrow_mut();
                p.style = load_style(&spec);
                p.style_spec = spec;
            }
            rebuild_series(&page, &ui);
            redraw(&ui);
        });
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.save_csv.clone().connect_clicked(move |_| save_dialog(&page, &ui, Output::Data));
    }
    {
        let (page, ui) = (page.clone(), ui.clone());
        ui.save_py.clone().connect_clicked(move |_| save_dialog(&page, &ui, Output::Script));
    }

    window.present();
    if let Some(out) = std::env::var_os("CVIEW_DOS_SNAPSHOT") {
        snapshot_when_drawn(&page, &ui, &window, PathBuf::from(out));
    }
    if let Some(p) = path {
        load(&page, &ui, p);
    }
}

/// Debugging aid: `CVIEW_DOS_SNAPSHOT=out.png cview DOSCAR` opens this
/// window on the file, saves the whole window and quits.
/// `CVIEW_DOS_VIEW="atoms=1,3-5;show=4;single;spin=3"` first sets the Atoms
/// field, the entries (from 0) of the Show and spin menus, and single
/// orbitals.
fn snapshot_when_drawn(page: &Rc<RefCell<Page>>, ui: &Widgets, window: &Window, out: PathBuf) {
    let (page, ui, win) = (page.clone(), ui.clone(), window.downgrade());
    let mut settled = 0;
    gtk4::glib::timeout_add_local(std::time::Duration::from_millis(250), move || {
        let failed = page.borrow().failed.is_some();
        if failed || page.borrow().dos.is_some() {
            if settled == 0 && !failed {
                for part in std::env::var("CVIEW_DOS_VIEW").unwrap_or_default().split(';') {
                    match part.split_once('=') {
                        Some(("atoms", v)) => ui.atoms.set_text(v),
                        Some(("show", v)) => ui.resolve.set_selected(v.parse().unwrap_or(0)),
                        Some(("spin", v)) => ui.spin.set_selected(v.parse().unwrap_or(0)),
                        _ if part == "single" => ui.orbital.set_selected(1),
                        _ => {}
                    }
                }
            }
            settled += 1;
        }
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

/// What an empty canvas says: centred, wrapped to its width.
pub(crate) fn canvas_message(cr: &gtk4::cairo::Context, w: f64, h: f64, msg: &str) {
    use gtk4::pango;
    cr.set_source_rgb(1.0, 1.0, 1.0);
    cr.paint().ok();
    cr.set_source_rgb(0.4, 0.4, 0.4);
    let l = pangocairo::functions::create_layout(cr);
    l.set_font_description(Some(&pango::FontDescription::from_string("Sans 11")));
    l.set_text(msg);
    l.set_width(((w - 80.0).clamp(100.0, 700.0) * pango::SCALE as f64) as i32);
    l.set_wrap(pango::WrapMode::WordChar);
    l.set_alignment(pango::Alignment::Center);
    let (_, r) = l.pixel_extents();
    cr.move_to((w - r.width() as f64) / 2.0 - r.x() as f64, (h - r.height() as f64) / 2.0);
    pangocairo::functions::show_layout(cr, &l);
}

/// Say in the window that `path` could not be read: on the canvas, or under
/// the plot of `shown` when there is one. Returns the canvas's text.
pub(crate) fn show_failure(summary: &Label, shown: Option<&Path>, path: &Path, e: &std::io::Error) -> String {
    console::log_error(&format!("Error reading '{}': {}", path.display(), e));
    if let Some(old) = shown {
        let still = if old == path { String::new() } else { format!(" The plot is still {}.", old.display()) };
        summary.set_text(&format!("Could not read {}: {e}.{still}", path.display()));
        summary.add_css_class("error");
    }
    let e = e.to_string();
    let mut rest = e.chars();
    let first = rest.next().map(|c| c.to_uppercase().to_string()).unwrap_or_default();
    format!("Could not read {}\n\n{first}{}.", path.display(), rest.as_str())
}

fn redraw(ui: &Widgets) {
    if let Some(a) = ui.area.upgrade() {
        a.queue_draw();
    }
}

fn set_enabled(ui: &Widgets, on: bool) {
    for w in [
        ui.resolve.upcast_ref::<gtk4::Widget>(),
        ui.spin.upcast_ref(),
        ui.per_atom.upcast_ref(),
        ui.total.upcast_ref(),
        ui.e_min.upcast_ref(),
        ui.e_max.upcast_ref(),
        ui.y_max.upcast_ref(),
        ui.save_fig.upcast_ref(),
        ui.save_csv.upcast_ref(),
        ui.save_py.upcast_ref(),
    ] {
        w.set_sensitive(on);
    }
}

/// What the Show menu says. After the types and each type's orbitals come
/// the chosen atoms, then their orbitals.
fn resolve_of(d: &Dos, selected: u32) -> Resolve {
    let k = selected as usize;
    let n = d.components.len();
    match k {
        0 => Resolve::Types,
        k if k <= n => Resolve::Orbitals(Group::Type(k - 1)),
        k if k == n + 1 => Resolve::Atoms,
        _ => Resolve::Orbitals(Group::Picked),
    }
}

fn resolve_changed(page: &Rc<RefCell<Page>>, ui: &Widgets) {
    let r = {
        let mut p = page.borrow_mut();
        let Some(d) = p.dos.clone() else { return };
        let r = resolve_of(&d, ui.resolve.selected());
        if let Some(v) = p.view.as_mut() {
            v.single_orbitals = ui.orbital.selected() == 1;
            v.set_resolve(&d, r);
        }
        ui.orbital.set_sensitive(matches!(r, Resolve::Orbitals(_)) && d.sites.as_ref().is_some_and(|s| orbital::is_lm(s.ls.len())));
        r
    };
    ui.per_atom.set_sensitive(r == Resolve::Types);
    ui.total.set_sensitive(r != Resolve::Atoms);
    // Chosen atoms without a choice: say what to do.
    if matches!(r, Resolve::Atoms | Resolve::Orbitals(Group::Picked)) && ui.atoms.text().trim().is_empty() {
        ui.atoms.grab_focus();
    }
    rebuild_series(page, ui);
    redraw(ui);
}

/// The Atoms field changed: take the atoms when it reads as a list, and
/// show them when the plot shows something else.
fn atoms_typed(page: &Rc<RefCell<Page>>, ui: &Widgets) {
    let Some(d) = page.borrow().dos.clone() else { return };
    let n = d.sites.as_ref().map_or(0, |s| s.component.len());
    match orbital::parse_atoms(&ui.atoms.text(), n) {
        Ok(atoms) => {
            ui.atoms.remove_css_class("error");
            ui.atoms.set_tooltip_text(Some(ATOMS_HELP));
            let any = !atoms.is_empty();
            if let Some(v) = page.borrow_mut().view.as_mut() {
                v.picked = atoms;
            }
            let shows_atoms = matches!(resolve_of(&d, ui.resolve.selected()), Resolve::Atoms | Resolve::Orbitals(Group::Picked));
            if any && !shows_atoms {
                ui.resolve.set_selected(d.components.len() as u32 + 1);
            } else {
                resolve_changed(page, ui);
            }
        }
        Err(e) => {
            ui.atoms.add_css_class("error");
            ui.atoms.set_tooltip_text(Some(&e));
        }
    }
}

const ATOMS_HELP: &str = "Atoms by number, from 1 in the file's order (POSCAR / QE ATOMIC_POSITIONS): 3, 5-8";

/// The atoms selected in the main view's current tab, when it shows the
/// structure these `elements` belong to.
pub(crate) fn selected_atoms(st: &AppState, elements: &[String]) -> Result<Vec<usize>, String> {
    let tab = st.tabs.get(st.active_tab_index).ok_or("no structure is open")?;
    let atoms = tab.structure.as_ref().map(|s| s.atoms.as_slice()).unwrap_or(&[]);
    let same = atoms.len() == elements.len() && atoms.iter().zip(elements).all(|(a, e)| a.element == *e || e == "atom ");
    if !same {
        return Err("the current tab shows another structure than this run's, so its selection cannot be used".into());
    }
    let mut v: Vec<usize> = tab.interaction.selected.values().map(|s| s.original_index).filter(|i| *i < elements.len()).collect();
    v.sort_unstable();
    v.dedup();
    if v.is_empty() {
        return Err("no atoms are selected in the main view".into());
    }
    Ok(v)
}

/// A wrapping row of switches that scrolls when there are many.
pub(crate) fn switch_box() -> (FlowBox, ScrolledWindow) {
    let flow = FlowBox::new();
    flow.set_selection_mode(SelectionMode::None);
    flow.set_max_children_per_line(40);
    flow.set_column_spacing(6);
    flow.set_row_spacing(0);
    flow.set_valign(Align::Center);
    let scroll = ScrolledWindow::new();
    scroll.set_policy(PolicyType::Never, PolicyType::Automatic);
    scroll.set_propagate_natural_height(true);
    scroll.set_max_content_height(86);
    scroll.set_hexpand(true);
    scroll.set_child(Some(&flow));
    (flow, scroll)
}

/// A check button whose label may hold `<sub>` markup.
pub(crate) fn markup_check(name: &str) -> CheckButton {
    let check = CheckButton::with_label(&orbital::plain(name));
    // The label is the button's own child (no set_child before GTK 4.8).
    if let Some(l) = check.last_child().and_then(|c| c.downcast::<Label>().ok()) {
        l.set_markup(&mpl_style::escape_label(name));
    }
    check
}

fn apply_controls(page: &Rc<RefCell<Page>>, ui: &Widgets) {
    let axes = page.borrow().dos.as_ref().is_some_and(|d| has_axes(d));
    if let Some(v) = page.borrow_mut().view.as_mut() {
        v.per_atom = ui.per_atom.is_active();
        v.show_total = ui.total.is_active();
        v.spin = match (axes, ui.spin.selected()) {
            (true, k @ 1..=3) => SpinView::Along(k as usize - 1),
            (true, _) => SpinView::Sum,
            (false, 0) => SpinView::Split,
            _ => SpinView::Sum,
        };
        v.e_min = ui.e_min.value();
        v.e_max = ui.e_max.value();
        v.y_max = Some(ui.y_max.value()).filter(|m| *m > 0.0);
    }
    redraw(ui);
}

/// A non-collinear run with its spin parts.
fn has_axes(d: &Dos) -> bool {
    d.sites.as_ref().is_some_and(|s| s.has_spin_parts())
}

/// One switch per toggleable curve, with its colour as the swatch.
fn rebuild_series(page: &Rc<RefCell<Page>>, ui: &Widgets) {
    while let Some(c) = ui.series_box.first_child() {
        ui.series_box.remove(&c);
    }
    let p = page.borrow();
    let (Some(d), Some(v)) = (&p.dos, &p.view) else { return };
    for (i, name) in dos_plot::series(d, v).into_iter().enumerate() {
        let (rgb, again) = (p.style.series(i), i >= p.style.cycle.len());
        let item = GtkBox::new(Orientation::Horizontal, 4);
        let swatch = DrawingArea::new();
        swatch.set_content_width(16);
        swatch.set_content_height(12);
        swatch.set_valign(Align::Center);
        swatch.set_draw_func(move |_, cr, w, h| {
            cr.set_source_rgba(rgb.0, rgb.1, rgb.2, rgb.3);
            cr.set_line_width(2.0);
            if again {
                // As the plot draws a repeated colour.
                cr.set_dash(&[4.0, 2.0], 0.0);
            }
            cr.move_to(0.0, h as f64 / 2.0);
            cr.line_to(w as f64, h as f64 / 2.0);
            cr.stroke().ok();
        });
        let check = markup_check(&name);
        check.set_active(!v.hidden.get(i).copied().unwrap_or(false));
        let (page, ui2) = (page.clone(), ui.clone());
        check.connect_toggled(move |c| {
            if let Some(v) = page.borrow_mut().view.as_mut() {
                if let Some(h) = v.hidden.get_mut(i) {
                    *h = !c.is_active();
                }
            }
            redraw(&ui2);
        });
        item.append(&swatch);
        item.append(&check);
        ui.series_box.insert(&item, -1);
    }
}

pub(crate) fn choose_file(win: &Window, start: Option<PathBuf>, on_file: impl Fn(PathBuf) + 'static) {
    let native = FileChooserNative::new(
        Some("Open Density of States"),
        Some(win),
        FileChooserAction::Open,
        Some("Open"),
        Some("Cancel"),
    );
    let f = FileFilter::new();
    f.set_name(Some("DOS files (DOSCAR, vasprun.xml, *.dos, *.pdos_tot)"));
    f.add_pattern("DOSCAR*");
    f.add_pattern("*.dos");
    f.add_pattern("*.pdos_tot");
    f.add_pattern("*.pdos_atm*");
    f.add_pattern("*.xml");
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

/// Read `path` on a worker; on success show it and report the occupations.
fn load(page: &Rc<RefCell<Page>>, ui: &Widgets, path: PathBuf) {
    let worker_path = path.clone();
    let (page2, ui2) = (page.clone(), ui.clone());
    let job = crate::utils::task::spawn(
        move |cancel| crate::io::load_dos_cancellable(&worker_path.to_string_lossy(), &|| cancel.is_cancelled()).transpose(),
        move |result| {
            {
                let mut p = page2.borrow_mut();
                p.job = None;
                p.failed = None;
            }
            match result {
                Ok(d) => show_dos(&page2, &ui2, path, d),
                Err(e) => {
                    let shown = page2.borrow().path.clone().filter(|_| page2.borrow().dos.is_some());
                    let msg = show_failure(&ui2.summary, shown.as_deref(), &path, &e);
                    page2.borrow_mut().failed = Some(msg);
                    if shown.is_none() {
                        ui2.file_label.set_text(&path.display().to_string());
                    }
                    redraw(&ui2);
                }
            }
        },
    );
    page.borrow_mut().job = Some(job);
    redraw(ui);
}

fn show_dos(page: &Rc<RefCell<Page>>, ui: &Widgets, path: PathBuf, d: Dos) {
    let name = path.file_name().unwrap_or_default().to_string_lossy().to_string();
    console::log_info(&format!(
        "Loaded DOS: {} ({}, {} energies, {} spin channel{})",
        name,
        d.format,
        d.energy.len(),
        d.spins,
        if d.spins == 2 { "s" } else { "" }
    ));
    for note in &d.notes {
        console::log_warn(&format!("{name}: {note}"));
    }
    let report = occupation_report(&d, &name);
    console::info_report(&report);

    let mut view = DosView::for_dos(&d);
    // Keep the user's range if it still lies inside the new file's.
    let (lo, hi) = (d.energy.first().copied().unwrap_or(-8.0), d.energy.last().copied().unwrap_or(4.0));
    let (e0, e1) = (ui.e_min.value(), ui.e_max.value());
    if e0 < e1 && e0 >= lo - 1e-6 && e1 <= hi + 1e-6 && page.borrow().dos.is_some() {
        view.e_min = e0;
        view.e_max = e1;
    }
    let mut items = vec!["Atom types".to_string()];
    items.extend(d.components.iter().map(|c| format!("{} orbitals", c.display_name())));
    let has_sites = d.sites.is_some();
    if has_sites {
        items.extend(["Chosen atoms".to_string(), "Chosen atoms: orbitals".to_string()]);
    }
    let model = gtk4::StringList::new(&items.iter().map(String::as_str).collect::<Vec<_>>());
    let axes = has_axes(&d);
    let spin_items = gtk4::StringList::new(if axes { &["Total DOS", "Spin along x", "Spin along y", "Spin along z"][..] } else { &["Spin split", "Sum of spins"] });
    let summary = summary_line(&d);
    let two_spins = d.spins == 2;
    let has_components = !d.components.is_empty();
    let single = d.sites.as_ref().is_some_and(|s| orbital::is_lm(s.ls.len()));

    {
        let mut p = page.borrow_mut();
        p.dos = Some(Rc::new(d));
        p.path = Some(path.clone());
        p.view = Some(view.clone());
        p.plot = None;
    }
    // Widgets fire their handlers as they are set; the page already holds
    // the view they describe, so that only redraws.
    set_enabled(ui, true);
    ui.file_label.set_text(&path.display().to_string());
    ui.file_label.set_tooltip_text(Some(&path.display().to_string()));
    ui.resolve.set_model(Some(&model));
    ui.resolve.set_selected(0);
    ui.orbital.set_selected(0);
    ui.atoms.set_text("");
    for w in [ui.atoms.upcast_ref::<gtk4::Widget>(), ui.from_selection.upcast_ref()] {
        w.set_sensitive(has_sites);
    }
    ui.atoms.set_tooltip_text(Some(if has_sites {
        ATOMS_HELP
    } else {
        "This file has no DOS of single atoms (SPR-KKR writes atom types; VASP needs LORBIT; QE needs projwfc.x)"
    }));
    ui.spin.set_model(Some(&spin_items));
    ui.spin.set_selected(if two_spins || axes { 0 } else { 1 });
    ui.spin.set_sensitive(two_spins || axes);
    ui.spin.set_tooltip_text(Some(if axes {
        "Total DOS, or the DOS of the spin along x, y or z: states up minus states down along that axis (of SAXIS, as VASP writes it)"
    } else {
        "Spin split: spin up drawn up, spin down mirrored below, as in the file"
    }));
    ui.per_atom.set_active(false);
    ui.per_atom.set_sensitive(has_components);
    ui.resolve.set_sensitive(has_components);
    ui.e_min.set_range(lo.floor(), hi.ceil());
    ui.e_max.set_range(lo.floor(), hi.ceil());
    ui.e_min.set_value(view.e_min);
    ui.e_max.set_value(view.e_max);
    ui.summary.remove_css_class("error");
    ui.summary.set_text(&summary);
    if let Some(w) = ui.window.upgrade() {
        w.set_title(Some(&format!("Density of States \u{2014} {name}")));
    }
    apply_controls(page, ui);
    resolve_changed(page, ui);
    ui.orbital.set_tooltip_text(Some(if single {
        "Orbitals summed over each l, or one by one (d_xy, d_yz \u{2026})"
    } else {
        "This file has no single orbitals (VASP writes them with LORBIT = 11; QE with non-SOC projwfc.x)"
    }));
}

/// Electrons and spin moments per atom up to E_F, one line.
fn summary_line(d: &Dos) -> String {
    let n = d.electrons();
    let mut out = format!("Below E_F, per {}: {:.2} e", d.per, n.iter().sum::<f64>());
    if d.spins == 2 {
        out.push_str(&format!(", {:+.2} \u{03bc}B", n[0] - n[1]));
    }
    if let Some(n) = d.rescaled {
        out.push_str(&format!(" (DOSCAR total \u{d7} {n}: VASP divides it by NSW)"));
    }
    if d.components.is_empty() {
        return out;
    }
    let parts: Vec<String> = d
        .components
        .iter()
        .zip(d.occupations())
        .map(|(c, (n, m))| match m {
            Some(m) => format!("{} {:.2} e, {:+.2} \u{03bc}B", c.display_name(), n, m),
            None => format!("{} {:.2} e", c.display_name(), n),
        })
        .collect();
    out.push_str(&format!(".  Per atom: {}", parts.join("  \u{00b7}  ")));
    if !d.counts_reliable {
        out.push_str("  (in doubt: see System Log)");
    }
    out
}

fn occupation_report(d: &Dos, name: &str) -> String {
    let occ = d.occupations();
    let mut s = format!(
        "Density of states: {name} ({}{})\n  E_F = {}; energies {:.2} to {:.2} eV from E_F\n",
        d.format,
        if d.system.is_empty() { String::new() } else { format!(", {}", d.system) },
        d.fermi_note,
        d.energy.first().copied().unwrap_or(0.0),
        d.energy.last().copied().unwrap_or(0.0)
    );
    if !d.components.is_empty() {
        s.push_str(if d.file_total.is_some() {
            "  Projected DOS integrated to E_F, per atom (inside the projection spheres only):\n"
        } else {
            "  Integrated to E_F (valence states in the file's window), per atom:\n"
        });
    }
    if !d.components.is_empty() && !d.counts_reliable {
        s.push_str("    (in doubt: integrating this DOS does not reproduce the file's own count; see System Log)\n");
    }
    for (c, (n, m)) in d.components.iter().zip(&occ) {
        let w = c.multiplicity();
        s.push_str(&format!(
            "    {:<10} x{:<5} {:>7.3} e{}\n",
            c.display_name(),
            format!("{w:.3}").trim_end_matches('0').trim_end_matches('.'),
            n,
            m.map_or(String::new(), |m| format!("   m_spin {:+.3} \u{03bc}B", m))
        ));
    }
    let n = d.electrons();
    s.push_str(&format!(
        "  Electrons below E_F, per {}{}: {:.3} e{}",
        d.per,
        if d.integrated.is_some() { " (the file's running count)" } else { "" },
        n.iter().sum::<f64>(),
        if d.spins == 2 { format!(", m_spin {:+.3} \u{03bc}B", n[0] - n[1]) } else { String::new() }
    ));
    s
}

#[derive(Clone, Copy, PartialEq)]
enum Output {
    /// PDF/SVG/PNG.
    Figure,
    /// The plotted curves as CSV.
    Data,
    /// A matplotlib script and its CSV.
    Script,
}

fn save_dialog(page: &Rc<RefCell<Page>>, ui: &Widgets, what: Output) {
    let Some(win) = ui.window.upgrade() else { return };
    let (stem, dir) = {
        let p = page.borrow();
        let path = p.path.clone().unwrap_or_default();
        (
            path.file_stem().unwrap_or_default().to_string_lossy().to_string(),
            path.parent().map(Path::to_path_buf),
        )
    };
    let (title, ext) = match what {
        Output::Figure => ("Save DOS Figure", "pdf"),
        Output::Data => ("Export DOS Data", "csv"),
        Output::Script => ("Save Matplotlib Script (a .csv of the data is written beside it)", "py"),
    };
    let native = FileChooserNative::new(Some(title), Some(&win), FileChooserAction::Save, Some("Save"), Some("Cancel"));
    native.set_current_name(&format!("{stem}_dos.{ext}"));
    let page = page.clone();
    native.connect_response(move |d, resp| {
        if resp != ResponseType::Accept {
            return;
        }
        let Some(path) = d.file().and_then(|f| f.path()) else { return };
        let p = page.borrow();
        let (Some(dos), Some(view)) = (&p.dos, &p.view) else { return };
        let src = p.path.as_ref().map(|s| s.display().to_string()).unwrap_or_default();
        let result = match what {
            Output::Data => std::fs::write(&path, dos_plot::csv(dos, view, &src)).map_err(|e| e.to_string()),
            Output::Figure => plot::save(&path, &dos_plot::plot(dos, view, &src), &p.style),
            Output::Script => {
                plot::script(&dos_plot::plot(dos, view, &src), &p.style, &p.style_spec)
                    .write(&path)
                    .map_err(|e| e.to_string())
                    .map(|files| console::log_info(&format!("Wrote {} (run: python3 {})", files[1..].iter().map(|f| f.display().to_string()).collect::<Vec<_>>().join(", "), files[0].display())))
            }
        };
        match result {
            Ok(()) => console::log_info(&format!("Saved {}", path.display())),
            Err(e) => console::log_error(&format!("Could not save {}: {}", path.display(), e)),
        }
    });
    crate::utils::file_chooser::show_in(&native, dir.as_deref());
}

/// The style for `spec`, logging names that could not be found.
pub(crate) fn load_style(spec: &str) -> Style {
    if let Some(e) = crate::rendering::fonts::ensure() {
        console::log_warn(&format!("Plot style: {e}"));
    }
    let (style, problems) = Style::from_spec(spec);
    for p in problems {
        console::log_warn(&format!("Plot style: {p}; using matplotlib's defaults for it"));
    }
    if let Some((wanted, used)) = mpl_style::substituted_font(&style.font_family, &mpl_style::installed_families()) {
        console::log_warn(&format!(
            "Plot style: matplotlib would draw text in {wanted} (it ships its own copy), which is not installed here; \
             CView uses {used}, so text widths differ slightly from matplotlib's. Install {wanted} to match."
        ));
    }
    style
}

/// The Style menu: the current spec first when it is not a listed style
/// (a combination or a file path), then the built-ins and stylelib styles.
pub(crate) fn style_items(current: &str) -> (Vec<String>, Vec<String>) {
    let mut items = mpl_style::available();
    match items.iter().position(|(s, _)| s == current) {
        Some(k) => {
            let it = items.remove(k);
            items.insert(0, it);
        }
        None => items.insert(0, (current.to_string(), current.to_string())),
    }
    items.into_iter().unzip()
}
