// src/ui/analysis/window.rs
use super::charge_density_tab;
use super::kpath_tab;
use super::symmetry_tab;
use super::voids_tab;
use super::xrd_tab;
use crate::state::AppState;
use gtk4::prelude::*;
use gtk4::{ApplicationWindow, Label, Notebook, Window};
use std::cell::RefCell;
use std::rc::Rc;

/// Tabs of the Analysis window, in notebook order.
#[derive(Clone, Copy)]
pub enum AnalysisTab {
    Symmetry = 0,
    Xrd = 1,
    BandPath = 2,
    Voids = 3,
}

/// Opens the Analysis window (Symmetry, XRD, Band Path, Voids) on `start`.
/// These are read-only computations; tools that change the structure live in
/// the Structure menu as their own windows.
pub fn show_analysis_window(
    parent: &ApplicationWindow,
    state: Rc<RefCell<AppState>>,
    main_notebook: &Notebook,
    start: AnalysisTab,
) {
    let window = Window::builder()
        .title("Analysis")
        .transient_for(parent)
        .default_width(950)
        .default_height(650)
        .modal(false)
        .build();

    let notebook = Notebook::new();

    // Not a crystal (an OVF mesh, a LAMMPS molecular system): the crystal
    // tools say so instead of running. XRD stays for anything with atoms.
    let (not_crystal, is_ovf) = {
        let st = state.borrow();
        let tab = st.active_tab();
        (tab.not_a_crystal(), tab.structure.as_ref().is_some_and(|s| s.is_ovf_mesh()))
    };

    if let Some(why) = not_crystal {
        notebook.append_page(&not_for_this(why, "symmetry"), Some(&Label::new(Some("Symmetry"))));
        let xrd_page =
            if is_ovf { not_for_this(why, "a diffraction pattern") } else { xrd_tab::build(state.clone()).upcast() };
        notebook.append_page(&xrd_page, Some(&Label::new(Some("XRD"))));
        notebook.append_page(&not_for_this(why, "a band path"), Some(&Label::new(Some("Band Path"))));
        notebook.append_page(&not_for_this(why, "void analysis"), Some(&Label::new(Some("Void Analysis"))));
    } else {
        // The band path depends on the symmetry tolerance, set on the first page.
        let kpath_page = gtk4::Box::new(gtk4::Orientation::Vertical, 0);
        let fill_kpath = {
            let (page, state) = (kpath_page.downgrade(), state.clone());
            move || {
                let Some(page) = page.upgrade() else { return };
                while let Some(child) = page.first_child() {
                    page.remove(&child);
                }
                page.append(&kpath_tab::build(state.clone()));
            }
        };
        fill_kpath();

        let sym_page = symmetry_tab::build(state.clone(), fill_kpath);
        notebook.append_page(&sym_page, Some(&Label::new(Some("Symmetry"))));

        let xrd_page = xrd_tab::build(state.clone());
        notebook.append_page(&xrd_page, Some(&Label::new(Some("XRD"))));

        notebook.append_page(&kpath_page, Some(&Label::new(Some("Band Path"))));

        let voids_page = voids_tab::build(state.clone(), main_notebook);
        notebook.append_page(&voids_page, Some(&Label::new(Some("Void Analysis"))));
    }

    window.set_child(Some(&notebook));
    notebook.set_current_page(Some(start as u32));
    window.present();
    if let Some(out) = std::env::var_os("CVIEW_ANALYSIS_SNAPSHOT") {
        snapshot_when_drawn(&window, &notebook, out.into());
    }
}

/// A page that says why a crystal tool does not apply.
fn not_for_this(why: &str, what: &str) -> gtk4::Widget {
    let label = Label::builder()
        .label(format!("{why}\n\nCView does not compute {what} for it."))
        .wrap(true)
        .justify(gtk4::Justification::Center)
        .halign(gtk4::Align::Center)
        .valign(gtk4::Align::Center)
        .margin_start(40)
        .margin_end(40)
        .build();
    label.add_css_class("dim-label");
    label.upcast()
}

/// Debugging aid: `CVIEW_ANALYSIS_SNAPSHOT=out.png [CVIEW_ANALYSIS_TAB=2] cview
/// file` opens this window on the page given (from 0), saves it and quits.
fn snapshot_when_drawn(window: &Window, notebook: &Notebook, out: std::path::PathBuf) {
    let page = std::env::var("CVIEW_ANALYSIS_TAB").ok().and_then(|p| p.parse().ok()).unwrap_or(0);
    notebook.set_current_page(Some(page));
    let window = window.downgrade();
    gtk4::glib::timeout_add_local_once(std::time::Duration::from_millis(1500), move || {
        let Some(window) = window.upgrade() else { return };
        if let Err(e) = crate::ui::trajectory_player::save_window_png(&window, &out) {
            eprintln!("{}: {e}", out.display());
        }
        if let Some(app) = gtk4::gio::Application::default() {
            app.quit();
        }
    });
}

/// Opens a standalone Charge Density window (CHGCAR only, no notebook).
/// Accepts AppState so export settings (font sizes, colormap) are read from config.
pub fn show_charge_density_window(parent: &ApplicationWindow, state: Rc<RefCell<AppState>>) {
    show_charge_density_window_with(parent, state, None);
}

/// Charge Density window with `path` already loaded.
pub fn show_charge_density_window_with(
    parent: &ApplicationWindow,
    state: Rc<RefCell<AppState>>,
    path: Option<&std::path::Path>,
) {
    let window = Window::builder()
        .title("Charge Density Visualization")
        .transient_for(parent)
        .default_width(1000)
        .default_height(700)
        .modal(false)
        .build();

    let cd_page = charge_density_tab::build_with(Some(state), path);
    window.set_child(Some(&cd_page));
    window.present();
}
