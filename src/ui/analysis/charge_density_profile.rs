// src/ui/analysis/charge_density_profile.rs
//
// The Charge Density window's third page: a profile of the values chosen on
// the shared controls (file, channel, difference), averaged over the planes
// along a lattice direction or along the line between two atoms
// (`rendering::profile_plot`). Of a slab's potential it gives the work
// function, with E_F from the files beside it.

use super::charge_density_tab::ChargeDensityState;
use crate::io::chgcar::Quantity;
use crate::io::run_levels::{self, RunLevels};
use crate::rendering::plot;
use crate::rendering::profile_plot::{self, Along, Made, ProfileView};
use crate::ui::dos_window::canvas_message;
use crate::utils::console;
use gtk4::prelude::*;
use gtk4::{Align, Box, Button, CheckButton, DrawingArea, DropDown, Entry, FileChooserAction, FileChooserNative, Frame, Label, Orientation, ResponseType, Scale, SpinButton, Window};
use std::cell::{Cell, RefCell};
use std::path::{Path, PathBuf};
use std::rc::Rc;

pub struct Parts {
    pub page: Box,
    /// The bar under the plot.
    pub bottom: Box,
    /// The page's own section of the right pane.
    pub controls: Box,
    /// Read the state and the controls again.
    pub refresh: Rc<dyn Fn()>,
    pub handle: Handle,
}

/// What a script (`CVIEW_CD_VIEW`) sets and saves.
#[derive(Clone)]
pub struct Handle {
    pub along: DropDown,
    pub atoms: Entry,
    pub smooth: Scale,
    made: Rc<RefCell<Option<Result<Made, String>>>>,
    state: Rc<RefCell<ChargeDensityState>>,
}

impl Handle {
    /// Write the profile: "py" its script, "csv" its data, else the figure.
    pub fn save(&self, path: &Path, ext: &str) -> Result<(), String> {
        let made = self.made.borrow();
        let Some(Ok(m)) = made.as_ref() else { return Err("there is no profile".into()) };
        let s = self.state.borrow();
        let (style, spec) = s.plot_style();
        match ext {
            "py" => plot::script(&m.plot, style, spec).write(path).map(|_| ()).map_err(|e| e.to_string()),
            "csv" => std::fs::write(path, profile_plot::csv(m)).map_err(|e| e.to_string()),
            _ => plot::save(path, &m.plot, style),
        }
    }
}

/// Two atoms by number, from 1 (of `n`).
fn two_atoms(text: &str, n: usize) -> Result<[usize; 2], String> {
    match crate::model::orbital::parse_atoms(text, n) {
        Ok(v) if v.len() == 2 => Ok([v[0], v[1]]),
        Ok(_) => Err("Type the numbers of two atoms, e.g. 1, 4.".into()),
        Err(e) => Err(e),
    }
}

pub fn build(state: Rc<RefCell<ChargeDensityState>>) -> Parts {
    let page = Box::new(Orientation::Vertical, 6);
    let toolbar = Box::new(Orientation::Horizontal, 8);
    let hint = Label::new(Some("Plot style: as on the Slice page"));
    hint.add_css_class("dim-label");
    hint.set_hexpand(true);
    hint.set_xalign(0.0);
    toolbar.append(&hint);
    let buttons = [("Save Figure\u{2026}", "PDF, SVG or PNG, as shown", "pdf"), ("Export Data\u{2026}", "The curves as CSV", "csv"), (
        "Matplotlib Script\u{2026}",
        "A Python script that draws this figure with matplotlib in the same style, plus its data beside it",
        "py",
    )]
    .map(|(name, tip, ext)| {
        let b = Button::with_label(name);
        b.set_tooltip_text(Some(tip));
        toolbar.append(&b);
        (b, ext)
    });
    page.append(&toolbar);
    let area = DrawingArea::new();
    area.set_hexpand(true);
    area.set_vexpand(true);
    let frame = Frame::new(Some(" Profile "));
    frame.set_child(Some(&area));
    frame.set_vexpand(true);
    page.append(&frame);
    let report = Label::new(None);
    report.set_xalign(0.0);
    report.set_wrap(true);
    report.set_selectable(true);
    page.append(&report);

    // Under the plot: the length of the macroscopic average.
    let bottom = Box::new(Orientation::Horizontal, 8);
    bottom.set_valign(Align::Center);
    let smooth_label = Label::new(Some("Macroscopic average: off"));
    smooth_label.set_width_chars(28);
    smooth_label.set_xalign(0.0);
    let smooth = Scale::with_range(Orientation::Horizontal, 0.0, 20.0, 0.01);
    smooth.set_draw_value(false);
    smooth.set_hexpand(true);
    smooth.set_tooltip_text(Some(
        "Running mean over this length. At the distance between two layers it takes out their oscillation and leaves the slow part",
    ));
    bottom.append(&smooth_label);
    bottom.append(&smooth);

    let controls = Box::new(Orientation::Vertical, 8);
    let title = Label::new(Some("Profile"));
    title.add_css_class("title-4");
    title.set_halign(Align::Start);
    controls.append(&title);
    let named = |text: &str, w: &gtk4::Widget| {
        let row = Box::new(Orientation::Horizontal, 6);
        let l = Label::new(Some(text));
        l.set_width_chars(9);
        l.set_xalign(0.0);
        w.set_hexpand(true);
        row.append(&l);
        row.append(w);
        controls.append(&row);
        row
    };
    let along = DropDown::from_strings(&["a (planar average)", "b (planar average)", "c (planar average)", "Between two atoms"]);
    along.set_selected(2);
    along.set_tooltip_text(Some("The mean over the lattice planes across a, b or c; or the values on the straight line between two atoms"));
    named("Along", along.upcast_ref());
    let atoms = Entry::new();
    atoms.set_placeholder_text(Some("e.g. 1, 4"));
    atoms.set_tooltip_text(Some("Two atoms by number, from 1 in the file's order; the line goes the shortest way between them"));
    let atoms_row = named("Atoms", atoms.upcast_ref());
    atoms_row.set_visible(false);
    let planes = CheckButton::with_label("Lines at the atoms");
    planes.set_active(true);
    controls.append(&planes);
    let from_ef = CheckButton::with_label("Measure from E_F");
    from_ef.set_tooltip_text(Some("Of a potential: energies from E_F, and the work function"));
    controls.append(&from_ef);
    let efermi = SpinButton::with_range(-1000.0, 1000.0, 0.01);
    efermi.set_digits(4);
    efermi.set_tooltip_text(Some("E_F of the run, eV: found in the DOSCAR, OUTCAR or pw.x output beside the file, or type it"));
    let ef_row = named("E_F (eV)", efermi.upcast_ref());

    let made: Rc<RefCell<Option<Result<Made, String>>>> = Rc::default();
    let levels: Rc<RefCell<RunLevels>> = Rc::default();
    let shown_file: Rc<RefCell<Option<PathBuf>>> = Rc::default();
    let busy = Rc::new(Cell::new(false));

    {
        let (made, state) = (made.clone(), state.clone());
        area.set_draw_func(move |_, cr, w, h| {
            let (w, h) = (w as f64, h as f64);
            match made.borrow().as_ref() {
                Some(Ok(m)) => {
                    let s = state.borrow();
                    let (style, _) = s.plot_style();
                    cr.set_source_rgb(0.82, 0.82, 0.82);
                    cr.paint().ok();
                    let (fw, fh) = style.size_pt();
                    let k = ((w - 24.0) / fw).min((h - 24.0) / fh).max(0.01);
                    cr.translate((w - k * fw) / 2.0, (h - k * fh) / 2.0);
                    cr.scale(k, k);
                    plot::draw(cr, &m.plot, style, None);
                }
                Some(Err(e)) => canvas_message(cr, w, h, e),
                None => canvas_message(cr, w, h, "Load a volumetric file (CHGCAR, LOCPOT, ELFCAR, XSF, Cube, QE pp.x)"),
            }
        });
    }

    let refresh: Rc<dyn Fn()> = {
        let (state, made, levels, shown_file, busy) = (state.clone(), made.clone(), levels.clone(), shown_file.clone(), busy.clone());
        let (along, atoms, atoms_row, planes, from_ef, efermi, ef_row) =
            (along.clone(), atoms.clone(), atoms_row.clone(), planes.clone(), from_ef.clone(), efermi.clone(), ef_row.clone());
        let (smooth, smooth_label, report, area) = (smooth.clone(), smooth_label.clone(), report.clone(), area.downgrade());
        Rc::new(move || {
            if busy.replace(true) {
                return;
            }
            let source = state.borrow_mut().source();
            let result = source.map(|r| {
                let (field, about) = r?;
                let s = state.borrow();
                let a = s.chgcar_a.as_ref().ok_or("there is no file")?;
                if *shown_file.borrow() != s.path_a {
                    // Another file: its direction, E_F and units.
                    *shown_file.borrow_mut() = s.path_a.clone();
                    let potential = a.quantity == Quantity::Potential;
                    let found = if potential { s.path_a.as_deref().map(run_levels::beside).unwrap_or_default() } else { RunLevels::default() };
                    if let Some((e, from)) = &found.efermi {
                        console::log_info(&format!("Profile: E_F = {e} eV from {from}, beside the potential"));
                        efermi.set_value(*e);
                    }
                    from_ef.set_active(found.efermi.is_some());
                    along.set_selected(profile_plot::natural_axis(&field, &a.atoms) as u32);
                    smooth.set_range(0.0, 20.0);
                    *levels.borrow_mut() = found;
                }
                let potential = about.quantity == Quantity::Potential && !about.difference;
                from_ef.set_visible(potential);
                ef_row.set_visible(potential);
                let line = along.selected() == 3;
                atoms_row.set_visible(line);
                planes.set_sensitive(!line);
                smooth.set_sensitive(!line);
                let view = ProfileView {
                    along: if line { Along::Atoms(two_atoms(&atoms.text(), a.atoms.len())?) } else { Along::Axis(along.selected() as usize) },
                    smooth: smooth.value(),
                    efermi: from_ef.is_active().then(|| efermi.value()),
                    planes: planes.is_active(),
                };
                profile_plot::build(&field, &a.atoms, &about, &levels.borrow(), &view)
            });
            smooth_label.set_text(&if smooth.value() > 0.0 { format!("Macroscopic average: {:.2} \u{c5}", smooth.value()) } else { "Macroscopic average: off".into() });
            report.set_text(match &result {
                Some(Ok(m)) => &m.report,
                _ => "",
            });
            *made.borrow_mut() = result;
            if let Some(a) = area.upgrade() {
                a.queue_draw();
            }
            busy.set(false);
        })
    };
    {
        let f = refresh.clone();
        along.connect_selected_notify(move |_| f());
        let f = refresh.clone();
        atoms.connect_changed(move |_| f());
        let f = refresh.clone();
        smooth.connect_value_changed(move |_| f());
        let f = refresh.clone();
        efermi.connect_value_changed(move |_| f());
        for c in [&planes, &from_ef] {
            let f = refresh.clone();
            c.connect_toggled(move |_| f());
        }
    }
    let handle = Handle { along, atoms, smooth, made, state };
    for (b, ext) in buttons {
        let handle = handle.clone();
        b.connect_clicked(move |b| {
            let path = handle.state.borrow().path_a.clone().unwrap_or_default();
            let stem = path.file_stem().map(|n| n.to_string_lossy().to_string()).unwrap_or_else(|| "profile".into());
            let window = b.root().and_then(|r| r.downcast::<Window>().ok());
            let native = FileChooserNative::new(Some("Save Profile"), window.as_ref(), FileChooserAction::Save, Some("Save"), Some("Cancel"));
            native.set_current_name(&format!("{stem}_profile.{ext}"));
            let handle = handle.clone();
            native.connect_response(move |d, r| {
                let Some(path) = d.file().and_then(|f| f.path()).filter(|_| r == ResponseType::Accept) else { return };
                match handle.save(&path, ext) {
                    Ok(()) => console::log_info(&format!("Saved {}", path.display())),
                    Err(e) => console::log_error(&format!("Could not save {}: {e}", path.display())),
                }
            });
            crate::utils::file_chooser::show_in(&native, path.parent());
        });
    }
    Parts { page, bottom, controls, refresh, handle }
}
