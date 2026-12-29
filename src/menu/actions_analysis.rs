// src/menu/actions_analysis.rs

use crate::state::AppState;
use crate::ui::analysis::window::{
    show_analysis_window, show_charge_density_window, AnalysisTab,
};
use gtk4::prelude::*;
use gtk4::{Application, ApplicationWindow, Notebook};
use std::cell::RefCell;
use std::rc::Rc;

pub fn setup(
    app: &Application,
    window: &ApplicationWindow,
    state: Rc<RefCell<AppState>>,
    notebook: &Notebook,
) {
    // --- One entry per Analysis tab; each opens the window on that tab ---
    for (name, tab) in [
        ("analysis_symmetry", AnalysisTab::Symmetry),
        ("analysis_xrd", AnalysisTab::Xrd),
        ("analysis_kpath", AnalysisTab::BandPath),
        ("analysis_voids", AnalysisTab::Voids),
    ] {
        let action = gtk4::gio::SimpleAction::new(name, None);
        let win_weak = window.downgrade();
        let state_c = state.clone();
        let nb_weak = notebook.downgrade();

        action.connect_activate(move |_, _| {
            if let (Some(win), Some(nb)) = (win_weak.upgrade(), nb_weak.upgrade()) {
                show_analysis_window(&win, state_c.clone(), &nb, tab);
            }
        });
        app.add_action(&action);
    }

    // --- Charge Density — opens its own dedicated window ---
    let chgcar_action = gtk4::gio::SimpleAction::new("open_chgcar", None);
    let win_weak2 = window.downgrade();
    let state_c2 = state.clone();

    chgcar_action.connect_activate(move |_, _| {
        if let Some(win) = win_weak2.upgrade() {
            show_charge_density_window(&win, state_c2.clone());
        }
    });
    app.add_action(&chgcar_action);

    let dos_action = gtk4::gio::SimpleAction::new("open_dos", None);
    let win_weak3 = window.downgrade();
    let state_c3 = state.clone();
    dos_action.connect_activate(move |_, _| {
        if let Some(win) = win_weak3.upgrade() {
            crate::ui::dos_window::show(&win, state_c3.clone(), None);
        }
    });
    app.add_action(&dos_action);

    let bands_action = gtk4::gio::SimpleAction::new("open_bands", None);
    let win_weak4 = window.downgrade();
    let state_c4 = state.clone();
    bands_action.connect_activate(move |_, _| {
        if let Some(win) = win_weak4.upgrade() {
            crate::ui::bands_window::show(&win, state_c4.clone(), None);
        }
    });
    app.add_action(&bands_action);

    let bsf_action = gtk4::gio::SimpleAction::new("open_bsf", None);
    let win_weak5 = window.downgrade();
    let state_c5 = state.clone();
    bsf_action.connect_activate(move |_, _| {
        if let Some(win) = win_weak5.upgrade() {
            crate::ui::bsf_window::show(&win, state_c5.clone(), None);
        }
    });
    app.add_action(&bsf_action);

    let fermi_action = gtk4::gio::SimpleAction::new("open_fermi", None);
    let win_weak6 = window.downgrade();
    let state_c6 = state.clone();
    fermi_action.connect_activate(move |_, _| {
        if let Some(win) = win_weak6.upgrade() {
            crate::ui::fermi_window::show(&win, state_c6.clone(), None);
        }
    });
    app.add_action(&fermi_action);
}
