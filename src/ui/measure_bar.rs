// src/ui/measure_bar.rs
//
// The measurement buttons beside the tabs of the bottom panel: one
// measurement of the selected atoms each, written to Structure Info. Clicking
// atoms already reports what their number suggests; these ask for something
// else (the angle at another vertex, every pair, a plane).

use crate::state::AppState;
use crate::utils::console;
use crate::utils::report::{self, Measure};
use gtk4::glib;
use gtk4::prelude::*;
use gtk4::{Box as GtkBox, Button, Notebook, Orientation};
use std::cell::RefCell;
use std::rc::Rc;
use std::time::Duration;

/// Put the buttons in `notebook`'s tab row. `info_page` is the number of its
/// Structure Info page, shown when one is pressed.
pub fn attach(notebook: &Notebook, info_page: u32, state: &Rc<RefCell<AppState>>) {
    let bar = GtkBox::new(Orientation::Horizontal, 2);
    bar.set_margin_end(6);
    let mut buttons = Vec::new();
    for kind in Measure::ALL {
        let button = Button::builder().label(kind.label()).tooltip_text(kind.tooltip()).sensitive(false).build();
        button.add_css_class("flat");
        let (state, notebook) = (Rc::downgrade(state), notebook.downgrade());
        button.connect_clicked(move |_| {
            let (Some(state), Some(notebook)) = (state.upgrade(), notebook.upgrade()) else { return };
            let text = {
                let st = state.borrow();
                let tab = st.active_tab();
                report::measure(kind, &tab.interaction.selected_in_order(), tab.structure.as_ref())
            };
            notebook.set_current_page(Some(info_page));
            console::info(&text);
        });
        bar.append(&button);
        buttons.push((kind, button.downgrade()));
    }
    notebook.set_action_widget(&bar, gtk4::PackType::End);

    // The selection changes in many places (clicks, box, menus, edits, tab
    // switches): follow its size rather than hook into each.
    let state = Rc::downgrade(state);
    let mut last = 0;
    glib::timeout_add_local(Duration::from_millis(200), move || {
        let Some(state) = state.upgrade() else { return glib::ControlFlow::Break };
        let Some(n) = state
            .try_borrow()
            .ok()
            .map(|st| st.tabs.get(st.active_tab_index).map_or(0, |t| t.interaction.selected.len()))
        else {
            return glib::ControlFlow::Continue;
        };
        if n != last {
            last = n;
            for (kind, button) in &buttons {
                let Some(button) = button.upgrade() else { return glib::ControlFlow::Break };
                button.set_sensitive(kind.atoms().contains(&n));
            }
        }
        glib::ControlFlow::Continue
    });
}
