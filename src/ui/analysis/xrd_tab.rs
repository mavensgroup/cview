// src/ui/analysis/xrd_tab.rs

use crate::state::AppState;
use crate::ui::style::{captioned, card_body, group, prefixed_field};
use gtk4::glib;
use gtk4::prelude::*;
use gtk4::{
    Button, FileChooserAction, FileChooserNative, FileFilter, Frame,
    Orientation, ResponseType, SpinButton,
};
use std::cell::RefCell;
use std::rc::Rc;

use crate::io::xrd_exp::{self, ExperimentalData};
use crate::physics::analysis::xrd::{calculate_pattern, XRDPattern, XRDSettings};

use crate::rendering::mpl_style::Style;
use crate::rendering::{plot, xrd_plot};
use crate::utils::console;

// Calamine imports
use calamine::{open_workbook_auto, Data, Reader};

struct PlotState {
    peaks: Option<Vec<XRDPattern>>,
    exp_data: Option<ExperimentalData>,
    settings: XRDSettings,
    /// What is drawn, built from the three above.
    plot: Option<plot::Plot>,
    /// The style of Preferences → Export / Plot, under its name there.
    style: (String, Style),
}

impl PlotState {
    fn rebuild(&mut self) {
        let measured = self.exp_data.as_ref().map(|e| (e.name.as_str(), e.points.as_slice()));
        self.plot = self.peaks.as_ref().map(|p| xrd_plot::plot(p, measured, &self.settings));
    }

    /// The style as Preferences has it now.
    fn follow_style(&mut self, spec: &str) {
        if self.style.0 != spec {
            self.style = (spec.to_string(), crate::ui::dos_window::load_style(spec));
        }
    }
}

pub fn build(state: Rc<RefCell<AppState>>) -> gtk4::Box {
    let root = gtk4::Box::new(Orientation::Horizontal, 15);
    root.set_margin_top(15);
    root.set_margin_bottom(15);
    root.set_margin_start(15);
    root.set_margin_end(15);

    let plot_state = Rc::new(RefCell::new(PlotState {
        peaks: None,
        exp_data: None,
        settings: XRDSettings::default(),
        plot: None,
        style: Default::default(),
    }));

    // LEFT PANE (Plot)
    let left_pane = gtk4::Box::new(Orientation::Vertical, 5);
    left_pane.set_hexpand(true);

    let frame_plot = Frame::new(Some(" Diffractogram "));
    let drawing_area = gtk4::DrawingArea::new();
    // 400, matching every other analysis tab: this is a *minimum*, and a
    // 600 px one pushed the whole window past its 950 px default width,
    // which is what made the XRD split look different from the rest.
    drawing_area.set_content_width(400);
    drawing_area.set_content_height(400);
    drawing_area.set_hexpand(true);
    drawing_area.set_vexpand(true);

    frame_plot.set_child(Some(&drawing_area));
    left_pane.append(&frame_plot);
    root.append(&left_pane);

    // RIGHT PANE (Controls)
    let right_pane = gtk4::Box::new(Orientation::Vertical, 10);
    right_pane.set_width_request(super::CONTROL_PANE_WIDTH);

    let adj_min = gtk4::Adjustment::new(10.0, 0.0, 180.0, 1.0, 5.0, 0.0);
    let spin_min = SpinButton::new(Some(&adj_min), 1.0, 1);

    let adj_max = gtk4::Adjustment::new(90.0, 0.0, 180.0, 1.0, 5.0, 0.0);
    let spin_max = SpinButton::new(Some(&adj_max), 1.0, 1);

    let adj_smooth = gtk4::Adjustment::new(0.2, 0.01, 2.0, 0.05, 0.1, 0.0);
    let spin_smooth = SpinButton::new(Some(&adj_smooth), 0.05, 2);

    let adj_wave = gtk4::Adjustment::new(1.5406, 0.1, 5.0, 0.0001, 0.01, 0.0);
    let spin_wave = SpinButton::new(Some(&adj_wave), 0.0001, 4);

    // 2θ range as one row (min | max); FWHM and wavelength as a second.
    let row_range = gtk4::Box::new(Orientation::Horizontal, 8);
    row_range.set_homogeneous(true);
    row_range.append(&prefixed_field("min", &spin_min));
    row_range.append(&prefixed_field("max", &spin_max));

    spin_smooth.set_width_chars(4);
    spin_wave.set_width_chars(6);
    let row_peak = gtk4::Box::new(Orientation::Horizontal, 8);
    row_peak.set_homogeneous(true);
    row_peak.append(&captioned("FWHM (°)", &spin_smooth));
    row_peak.append(&captioned("Wavelength (Å)", &spin_wave));

    let body = card_body(8);
    body.append(&captioned("2θ range (°)", &row_range));
    body.append(&row_peak);
    right_pane.append(&group("Settings", &body));

    let btn_calc = Button::with_label("Recalculate");
    btn_calc.add_css_class("suggested-action");
    right_pane.append(&btn_calc);

    let btn_load_exp = Button::with_label("Load Experiment");
    right_pane.append(&btn_load_exp);

    let btn_export = Button::with_label("Save Figure\u{2026}");
    right_pane.append(&btn_export);

    root.append(&right_pane);

    // LOGIC
    let ps = plot_state.clone();

    let st_draw = state.clone();
    drawing_area.set_draw_func(move |_, cr, w, h| {
        let mut ps = ps.borrow_mut();
        if let Ok(st) = st_draw.try_borrow() {
            ps.follow_style(&st.config.plot_style);
        }
        let (w, h) = (w as f64, h as f64);
        if let Some(p) = &ps.plot {
            // The figure at its own proportions, scaled to fit.
            cr.set_source_rgb(0.82, 0.82, 0.82);
            cr.paint().ok();
            let (fw, fh) = ps.style.1.size_pt();
            let k = ((w - 24.0) / fw).min((h - 24.0) / fh).max(0.01);
            cr.translate((w - k * fw) / 2.0, (h - k * fh) / 2.0);
            cr.scale(k, k);
            plot::draw(cr, p, &ps.style.1, None);
        } else {
            cr.set_source_rgb(1.0, 1.0, 1.0);
            cr.paint().ok();
            cr.set_source_rgb(0.4, 0.4, 0.4);
            cr.set_font_size(14.0);
            let msg = "Click 'Recalculate' to simulate";
            let tw = cr.text_extents(msg).map(|e| e.width()).unwrap_or(0.0);
            cr.move_to((w - tw) / 2.0, h / 2.0);
            cr.show_text(msg).ok();
        }
    });

    // Recalculate Logic
    let ps_calc = plot_state.clone();
    let st_calc = state.clone();
    let da_calc = drawing_area.clone();

    let refresh_plot = Rc::new(move || {
        if spin_max.value() <= spin_min.value() {
            console::log_warn("XRD: the 2\u{3b8} range needs a max above its min");
            return;
        }
        let mut ps = ps_calc.borrow_mut();
        ps.settings.min_2theta = spin_min.value();
        ps.settings.max_2theta = spin_max.value();
        ps.settings.smoothing = spin_smooth.value();
        ps.settings.wavelength = spin_wave.value();

        let app_st = st_calc.borrow();
        // FIX: Access the active tab
        let tab = app_st.active_tab();
        if let Some(structure) = &tab.structure {
            let peaks = calculate_pattern(structure, &ps.settings);
            ps.peaks = Some(peaks);
            ps.rebuild();
            da_calc.queue_draw();
        }
    });

    let refresh = refresh_plot.clone();
    btn_calc.connect_clicked(move |_| refresh());

    // --- LOAD EXPERIMENT LOGIC (ASC/XY/EXCEL) ---
    let ps_exp = plot_state.clone();
    let da_exp = drawing_area.clone();
    let parent_window = root.root().and_then(|r| r.downcast::<gtk4::Window>().ok());

    btn_load_exp.connect_clicked(move |_| {
        let native = FileChooserNative::new(
            Some("Open Experimental Data"),
            parent_window.as_ref(),
            FileChooserAction::Open,
            Some("Open"),
            Some("Cancel"),
        );

        let filter = FileFilter::new();
        filter.set_name(Some("XRD Data"));
        filter.add_pattern("*.asc");
        filter.add_pattern("*.ASC");
        filter.add_pattern("*.xy");
        filter.add_pattern("*.XY");
        filter.add_pattern("*.xlsx");
        filter.add_pattern("*.xls");

        native.add_filter(&filter);

        native.connect_response(glib::clone!(@strong ps_exp, @strong da_exp => move |d, response| {
            if response == ResponseType::Accept {
                if let Some(file) = d.file() {
                    if let Some(path) = file.path() {
                        let path_str = path.to_str().unwrap_or_default();
                        let ext = path.extension().and_then(|s| s.to_str()).unwrap_or("").to_lowercase();

                        let result = if ext == "xlsx" || ext == "xls" {
                             parse_excel_local(&path)
                        } else {
                             xrd_exp::parse(path_str).map_err(|e| e.to_string())
                        };

                        match result {
                            Ok(data) => {
                                console::log_info(&format!(
                                    "Loaded: {} with {} points", data.name, data.points.len()
                                ));
                                let mut ps = ps_exp.borrow_mut();
                                ps.exp_data = Some(data);
                                ps.rebuild();
                                drop(ps);
                                da_exp.queue_draw();
                            },
                            Err(e) => console::log_error(
                                &format!("Error loading experiment: {}", e)
                            ),
                        }
                    }
                }
            }
        }));

        crate::utils::file_chooser::show(&native);
    });

    // Save Figure
    let ps_export = plot_state.clone();
    let page = root.downgrade();
    btn_export.connect_clicked(move |_| {
        if ps_export.borrow().plot.is_none() {
            return;
        }
        let win = page.upgrade().and_then(|p| p.root()).and_downcast::<gtk4::Window>();
        let native = FileChooserNative::new(
            Some("Save XRD Figure (.pdf, .svg or .png)"),
            win.as_ref(),
            FileChooserAction::Save,
            Some("Save"),
            Some("Cancel"),
        );
        native.set_current_name("xrd.pdf");
        let ps = ps_export.clone();
        native.connect_response(move |d, resp| {
            let Some(path) = d.file().and_then(|f| f.path()).filter(|_| resp == ResponseType::Accept) else { return };
            let ps = ps.borrow();
            let Some(p) = &ps.plot else { return };
            match plot::save(&path, p, &ps.style.1) {
                Ok(()) => console::log_info(&format!("Saved {}", path.display())),
                Err(e) => console::log_error(&format!("Could not save {}: {e}", path.display())),
            }
        });
        crate::utils::file_chooser::show(&native);
    });

    root
}

// --- HELPER: Parse Excel Files Locally ---
fn parse_excel_local(path: &std::path::Path) -> Result<ExperimentalData, String> {
    let mut workbook = open_workbook_auto(path).map_err(|e| e.to_string())?;

    let sheet_name = workbook
        .sheet_names()
        .first()
        .cloned()
        .ok_or("No sheets in Excel file")?;

    let range = workbook
        .worksheet_range(&sheet_name)
        .map_err(|e| e.to_string())?;

    let mut points = Vec::new();

    for row in range.rows() {
        if row.len() < 2 {
            continue;
        }

        let x_val = match row[0] {
            Data::Float(v) => Some(v),
            Data::Int(v) => Some(v as f64),
            _ => None,
        };

        let y_val = match row[1] {
            Data::Float(v) => Some(v),
            Data::Int(v) => Some(v as f64),
            _ => None,
        };

        if let (Some(x), Some(y)) = (x_val, y_val) {
            points.push((x, y));
        }
    }

    if points.is_empty() {
        return Err("No numeric data found in first two columns of the first sheet.".to_string());
    }

    let max_intensity = points.iter().map(|(_, y)| *y).fold(0.0f64, f64::max);

    if max_intensity > 1e-10 {
        for (_, y) in &mut points {
            *y = (*y / max_intensity) * 100.0;
        }
    }

    points.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

    Ok(ExperimentalData {
        name: path
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .to_string(),
        points,
    })
}
