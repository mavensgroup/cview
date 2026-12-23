// src/ui/analysis/charge_density_tab.rs
// 2D charge density visualization tab
// Self-contained: heatmap + isolines + atom overlay rendered via Cairo
// All rendering consolidated here — no separate rendering_charge_density module

use crate::io::chgcar::{self, ChgcarData, Quantity};
use crate::io::volumetric;
use crate::model::elements::{ColorScheme, get_element_color};
use crate::physics::analysis::charge_density::{
    auto_thresholds, extract_isolines, extract_slice, extract_slice_hkl, project_atoms_fractional,
    project_atoms_hkl, DensityChannel, DensitySlice, Isoline, ProjectedAtom, SlicePlane,
    ThresholdMode,
};

use gtk4::prelude::*;
use gtk4::{
    glib, Align, Box, Button, CheckButton, ComboBoxText, DrawingArea, FileChooserAction,
    FileChooserNative, FileFilter, Frame, Label, Orientation, ResponseType, Scale, Separator,
    SpinButton,
};
use std::cell::RefCell;
use std::rc::Rc;

// ---------------------------------------------------------------------------
// State — public so window.rs / menu actions can inject loaded data
// ---------------------------------------------------------------------------

pub struct ChargeDensityState {
    pub chgcar_a: Option<ChgcarData>,
    pub chgcar_b: Option<ChgcarData>,
    pub difference_mode: bool,
    /// Where the primary CHGCAR was read from (to find the OUTCAR beside it).
    pub path_a: Option<std::path::PathBuf>,
    pub channel: DensityChannel,
    pub plane: SlicePlane,
    pub slice_pos: f64,
    pub use_hkl: bool,
    pub hkl: [i32; 3],
    pub hkl_offset: f64,
    pub n_iso_levels: usize,
    pub custom_thresholds: Vec<f64>,
    pub colormap: ColormapChoice,
    pub threshold_mode: ThresholdMode,
    pub normalize: bool,
    pub show_atoms: bool,
    pub atom_tolerance: f64,
    pub cached_slice: Option<DensitySlice>,
    pub cached_isolines: Vec<Isoline>,
    pub cached_atoms: Vec<ProjectedAtom>,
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
            plane: SlicePlane::XY,
            slice_pos: 0.5,
            use_hkl: false,
            hkl: [0, 0, 1],
            hkl_offset: 0.5,
            n_iso_levels: 8,
            custom_thresholds: Vec::new(),
            colormap: ColormapChoice::Viridis,
            threshold_mode: ThresholdMode::Linear,
            normalize: true,
            show_atoms: true,
            atom_tolerance: 0.05,
            cached_slice: None,
            cached_isolines: Vec::new(),
            cached_atoms: Vec::new(),
            show_3d_atoms: false,
            show_3d_cell: false,
            rot_3d_x: 0.45, // ~25° tilt for good initial view
            rot_3d_y: -0.60,
        }
    }
}

impl ChargeDensityState {
    pub fn recompute(&mut self) {
        self.cached_slice = None;
        self.cached_isolines.clear();
        self.cached_atoms.clear();

        let chgcar = match self.active_chgcar() {
            Some(c) => c,
            None => return,
        };

        let slice = if self.use_hkl {
            match extract_slice_hkl(
                &chgcar,
                self.channel,
                self.hkl,
                self.hkl_offset,
                self.normalize,
            ) {
                Some(s) => s,
                None => return,
            }
        } else {
            match extract_slice(
                &chgcar,
                self.channel,
                self.plane,
                self.slice_pos,
                self.normalize,
            ) {
                Some(s) => s,
                None => return,
            }
        };

        let thresholds = if self.custom_thresholds.is_empty() {
            auto_thresholds(&slice, self.n_iso_levels, self.threshold_mode)
        } else {
            self.custom_thresholds.clone()
        };

        self.cached_isolines = extract_isolines(&slice, &thresholds);

        // Project atoms
        if self.show_atoms {
            if self.use_hkl {
                let lat = &chgcar.lattice;
                let avg_len = (vec_len(&lat[0]) + vec_len(&lat[1]) + vec_len(&lat[2])) / 3.0;
                let tol_ang = self.atom_tolerance * avg_len;
                self.cached_atoms = project_atoms_hkl(&chgcar, self.hkl, self.hkl_offset, tol_ang);
            } else {
                self.cached_atoms = project_atoms_fractional(
                    &chgcar,
                    self.plane,
                    self.slice_pos,
                    self.atom_tolerance,
                );
            }
        }

        self.cached_slice = Some(slice);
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

fn vec_len(v: &[f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

// ---------------------------------------------------------------------------
// Colormap
// ---------------------------------------------------------------------------

// Colormaps live in `rendering::colormap`, shared with the polyhedra property colouring.
pub use crate::rendering::colormap::{colormap_rgb, Colormap as ColormapChoice};

// ---------------------------------------------------------------------------
// Cairo drawing — consolidated single renderer
// Screen vs export modes: on-screen uses light text on dark bg;
// export uses dark text on white bg with larger fonts for publication quality.
// ---------------------------------------------------------------------------

/// Rendering parameters that differ between screen (dark bg) and export (white bg)
struct PlotStyle {
    font_axis_label: f64,
    font_tick_label: f64,
    font_colorbar: f64,
    font_atom_label: f64,
    isoline_width: f64,
    border_width: f64,
    tick_length: f64,
    /// Text/line color for axes, ticks, borders
    fg_color: (f64, f64, f64),
    /// Slightly lighter color for secondary text (tick values)
    fg_secondary: (f64, f64, f64),
}

impl PlotStyle {
    /// On-screen rendering: light text on dark background
    fn screen() -> Self {
        Self {
            font_axis_label: 10.0,
            font_tick_label: 8.0,
            font_colorbar: 9.0,
            font_atom_label: 9.0,
            isoline_width: 1.2,
            border_width: 1.0,
            tick_length: 4.0,
            fg_color: (0.85, 0.85, 0.85),
            fg_secondary: (0.7, 0.7, 0.7),
        }
    }

    /// Publication-quality export: dark text on white background,
    /// with user-customisable font sizes from ExportPlotSettings.
    fn export(cfg: &crate::config::ExportPlotSettings) -> Self {
        Self {
            font_axis_label: cfg.font_size_axis_label,
            font_tick_label: cfg.font_size_tick_label,
            font_colorbar: cfg.font_size_colorbar,
            font_atom_label: 10.0,
            isoline_width: cfg.isoline_line_width,
            border_width: 1.5,
            tick_length: 6.0,
            fg_color: (0.1, 0.1, 0.1),
            fg_secondary: (0.25, 0.25, 0.25),
        }
    }

    /// Hardcoded export defaults (used when no config is available)
    fn export_default() -> Self {
        Self::export(&crate::config::ExportPlotSettings::default())
    }
}

struct PlotLayout {
    plot_x: f64,
    plot_y: f64,
    plot_w: f64,
    plot_h: f64,
    cb_x: f64,
    cb_w: f64,
    /// Width of the colour bar's numbers.
    cb_numbers: f64,
    /// Pixels per Å, the same both ways, and the Å at the plot's corner.
    scale: f64,
    low: (f64, f64),
    edges: [(f64, f64); 2],
    /// Width and height not filled.
    spare: (f64, f64),
}

impl PlotLayout {
    /// `size` without the room that the slice's shape leaves empty.
    fn page(size: (f64, f64), ps: &PlotStyle, slice: &DensitySlice) -> (f64, f64) {
        let ly = Self::compute(size.0, size.1, ps, slice);
        (size.0 - ly.spare.0, size.1 - ly.spare.1)
    }

    /// Where the point at fractions (x, y) of the slice's edges is drawn.
    fn at(&self, x: f64, y: f64) -> (f64, f64) {
        let [a, b] = self.edges;
        (
            self.plot_x + (x * a.0 + y * b.0 - self.low.0) * self.scale,
            self.plot_y + (x * a.1 + y * b.1 - self.low.1) * self.scale,
        )
    }

    /// The fractions of the slice's edges at a pixel of the plot area.
    fn fractions(&self, px: f64, py: f64) -> (f64, f64) {
        let [a, b] = self.edges;
        let (u, v) = (px / self.scale + self.low.0, py / self.scale + self.low.1);
        let det = a.0 * b.1 - a.1 * b.0;
        ((u * b.1 - v * b.0) / det, (v * a.0 - u * a.1) / det)
    }

    fn compute(width: f64, height: f64, ps: &PlotStyle, slice: &DensitySlice) -> Self {
        // Scale margins proportionally to font sizes for publication quality.
        // Caps are generous so large (publication) fonts still get room and
        // labels are never clipped at the canvas edge.
        // Half a tick number reaches past the plot's corners.
        let margin = ps.font_tick_label * 0.7;
        let cb_w = ps.font_colorbar * 1.2;
        // Bottom/left axis space is the exact stack of: tick marks + tick-number
        // height + axis-label height + small gaps. Computing it (rather than a
        // loose proportional clamp) keeps the axis label clear of the tick
        // numbers without leaving a large empty band below it.
        let axis_margin_bottom = ps.tick_length + ps.font_tick_label + ps.font_axis_label * 1.3 + 8.0;
        // Left also needs room for the (up to ~4-char) y tick numbers.
        let axis_margin_left =
            ps.tick_length + ps.font_tick_label * 2.4 + ps.font_axis_label + 6.0;
        let plot_x = margin + axis_margin_left;
        let plot_y = margin;
        let plot_h = (height - margin * 2.0 - axis_margin_bottom).max(10.0);
        // The colour bar's numbers, as wide as they are, then its name.
        let numbers = round_ticks(slice.data_min, slice.data_max, plot_h / (ps.font_colorbar * 2.0));
        let longest = tick_texts(&numbers).iter().map(|t| t.chars().count()).max().unwrap_or(0);
        let cb_numbers = longest as f64 * 0.62 * ps.font_colorbar;
        let label_w = ps.tick_length * 0.6 + 3.0 + cb_numbers + ps.font_axis_label * 1.5;
        let plot_w = (width - cb_w - label_w - margin * 2.0 - axis_margin_left - 8.0).max(10.0);
        // One Å is as long down as across: the largest box of the slice's own
        // shape that fits, in the middle of the room there is.
        let [a, b] = slice.edges;
        let span = |i: [f64; 4]| (i.into_iter().fold(f64::MAX, f64::min), i.into_iter().fold(f64::MIN, f64::max));
        let ((x0, x1), (y0, y1)) = (span([0.0, a.0, b.0, a.0 + b.0]), span([0.0, a.1, b.1, a.1 + b.1]));
        let scale = (plot_w / (x1 - x0).max(1e-6)).min(plot_h / (y1 - y0).max(1e-6));
        let (w, h) = ((x1 - x0) * scale, (y1 - y0) * scale);
        let (plot_x, plot_y) = (plot_x + 0.5 * (plot_w - w), plot_y + 0.5 * (plot_h - h));
        let spare = (plot_w - w, plot_h - h);
        let (plot_w, plot_h) = (w, h);
        let cb_x = plot_x + plot_w + 8.0;
        PlotLayout {
            plot_x,
            plot_y,
            plot_w,
            plot_h,
            cb_x,
            cb_w,
            cb_numbers,
            scale,
            low: (x0, y0),
            edges: slice.edges,
            spare,
        }
    }
}

/// Whether the slice's edges meet at another angle than 90° (to 0.06°).
fn is_oblique(slice: &DensitySlice) -> bool {
    slice.edges[1].0.abs() > 1e-3 * slice.edges[1].1.abs()
}

/// `raster`: heatmap pixels per unit of the canvas (1 on screen).
fn draw_scene(
    cr: &cairo::Context,
    width: f64,
    height: f64,
    slice: &DensitySlice,
    isolines: &[Isoline],
    atoms: &[ProjectedAtom],
    colormap: ColormapChoice,
    is_export: bool,
    export_settings: Option<&crate::config::ExportPlotSettings>,
    clip_to_cell: bool,
    color_scheme: ColorScheme,
    raster: f64,
) {
    let ps = if is_export {
        match export_settings {
            Some(cfg) => PlotStyle::export(cfg),
            None => PlotStyle::export_default(),
        }
    } else {
        PlotStyle::screen()
    };
    let ly = PlotLayout::compute(width, height, &ps, slice);
    let n_rows = slice.n_rows;
    let n_cols = slice.n_cols;
    let range = slice.data_max - slice.data_min;

    // ── Cell boundary clipping for HKL slices ──
    // An axis slice is the cell's own face: at its angle, which may be oblique.
    let oblique = is_oblique(slice);
    let face = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let outline: &[(f64, f64)] = if oblique { &face } else { &slice.cell_boundary_uv };
    let use_clip = (clip_to_cell || oblique) && outline.len() >= 3;
    if use_clip {
        // Outside the cell: a shade of its own on screen, the page in a figure.
        if !is_export {
            cr.set_source_rgb(0.15, 0.15, 0.15);
            cr.rectangle(ly.plot_x, ly.plot_y, ly.plot_w, ly.plot_h);
            let _ = cr.fill();
        }

        // Now clip to the polygon for heatmap + isolines + atoms
        cr.save().ok();
        cr.new_path();
        for p in outline {
            let (px, py) = ly.at(p.0, p.1);
            cr.line_to(px, py);
        }
        cr.close_path();
        cr.clip();
    }

    // ── Heatmap via bilinear-interpolated ImageSurface ──
    let pw = (ly.plot_w * raster).ceil() as i32;
    let ph = (ly.plot_h * raster).ceil() as i32;

    if n_rows > 0 && n_cols > 0 && pw > 0 && ph > 0 {
        if let Ok(mut surf) = cairo::ImageSurface::create(cairo::Format::Rgb24, pw, ph) {
            {
                let stride = surf.stride() as usize;
                let mut data = surf.data().expect("ImageSurface data lock failed");

                for py in 0..ph as usize {
                    for px in 0..pw as usize {
                        // Outside an oblique face the clip hides the pixel.
                        let (x, y) = ly.fractions((px as f64 + 0.5) / raster, (py as f64 + 0.5) / raster);
                        let gx = x.clamp(0.0, 1.0) * (n_cols - 1) as f64;
                        let gy = y.clamp(0.0, 1.0) * (n_rows - 1) as f64;

                        let col0 = gx.floor() as usize;
                        let row0 = gy.floor() as usize;
                        let col1 = (col0 + 1).min(n_cols - 1);
                        let row1 = (row0 + 1).min(n_rows - 1);

                        let tx = gx - gx.floor();
                        let ty = gy - gy.floor();

                        // Bilinear interpolation
                        let v = (1.0 - tx) * (1.0 - ty) * slice.data[row0][col0]
                            + tx * (1.0 - ty) * slice.data[row0][col1]
                            + (1.0 - tx) * ty * slice.data[row1][col0]
                            + tx * ty * slice.data[row1][col1];

                        let t = if range.abs() < 1e-12 {
                            0.5
                        } else {
                            (v - slice.data_min) / range
                        };
                        let (r, g, b) = colormap_rgb(colormap, t);

                        // Cairo Rgb24: B G R X byte order
                        let off = py * stride + px * 4;
                        data[off] = (b * 255.0) as u8;
                        data[off + 1] = (g * 255.0) as u8;
                        data[off + 2] = (r * 255.0) as u8;
                        data[off + 3] = 0xff;
                    }
                }
            }

            // Only the plot's own area: the last pixels may reach past it.
            cr.save().ok();
            cr.rectangle(ly.plot_x, ly.plot_y, ly.plot_w, ly.plot_h);
            cr.clip();
            cr.translate(ly.plot_x, ly.plot_y);
            cr.scale(1.0 / raster, 1.0 / raster);
            let _ = cr.set_source_surface(&surf, 0.0, 0.0);
            let _ = cr.paint();
            cr.restore().ok();
        }
    }

    // ── Dashed isolines ──
    let palette: &[(f64, f64, f64)] = &[
        (1.0, 1.0, 1.0),
        (1.0, 1.0, 0.0),
        (1.0, 0.5, 0.0),
        (0.0, 1.0, 1.0),
        (1.0, 0.0, 1.0),
        (0.5, 1.0, 0.0),
        (1.0, 0.0, 0.0),
        (0.0, 0.5, 1.0),
    ];
    cr.set_line_width(ps.isoline_width);
    let dash_len = if is_export { 8.0 } else { 6.0 };
    let dash_gap = if is_export { 4.0 } else { 3.0 };
    for (i, iso) in isolines.iter().enumerate() {
        let (r, g, b) = palette[i % palette.len()];
        cr.set_source_rgba(r, g, b, 0.85);
        cr.set_dash(&[dash_len, dash_gap], (i as f64) * 2.0);
        for &((x1, y1), (x2, y2)) in &iso.segments {
            let ((x1, y1), (x2, y2)) = (ly.at(x1, y1), ly.at(x2, y2));
            cr.move_to(x1, y1);
            cr.line_to(x2, y2);
            let _ = cr.stroke();
        }
    }
    cr.set_dash(&[], 0.0);

    // ── Atom overlay ──
    if !atoms.is_empty() {
        cr.set_font_size(ps.font_atom_label);
        let atom_radius = if is_export { 8.0 } else { 6.0 };
        for atom in atoms {
            let (ax, ay) = ly.at(atom.x, atom.y);

            // Clamp to plot area
            if ax < ly.plot_x - 0.5
                || ax > ly.plot_x + ly.plot_w + 0.5
                || ay < ly.plot_y - 0.5
                || ay > ly.plot_y + ly.plot_h + 0.5
            {
                continue;
            }

            let alpha = (1.0 - atom.distance_ang * 2.0).clamp(0.3, 1.0);
            let (er, eg, eb) = get_element_color(&atom.element, color_scheme);

            // Filled circle with dark outline. The last atom's label leaves the
            // pen where it ends; without a new path a line joins it to this one.
            cr.new_path();
            cr.arc(ax, ay, atom_radius, 0.0, 2.0 * std::f64::consts::PI);
            cr.set_source_rgba(er, eg, eb, alpha);
            let _ = cr.fill_preserve();
            cr.set_source_rgba(0.0, 0.0, 0.0, alpha);
            cr.set_line_width(if is_export { 1.5 } else { 1.0 });
            let _ = cr.stroke();

            // Label — with contrast outline on export for readability
            if is_export {
                cr.set_source_rgba(0.0, 0.0, 0.0, alpha * 0.7);
                for &(dx, dy) in &[(-0.8, 0.0), (0.8, 0.0), (0.0, -0.8), (0.0, 0.8)] {
                    cr.move_to(ax + atom_radius + 2.0 + dx, ay + 3.0 + dy);
                    let _ = cr.show_text(&atom.element);
                }
            }
            cr.set_source_rgba(1.0, 1.0, 1.0, alpha);
            cr.move_to(ax + atom_radius + 2.0, ay + 3.0);
            let _ = cr.show_text(&atom.element);
        }
    }

    // ── Restore clip and draw cell boundary outline ──
    if use_clip {
        cr.restore().ok();
        // Polygon outline: dark for export (white bg), light for screen (dark bg)
        if is_export {
            cr.set_source_rgba(0.2, 0.2, 0.2, 0.9);
        } else {
            cr.set_source_rgba(1.0, 1.0, 1.0, 0.85);
        }
        cr.set_line_width(if is_export { 2.0 } else { 1.5 });
        cr.new_path();
        for p in outline {
            let (px, py) = ly.at(p.0, p.1);
            cr.line_to(px, py);
        }
        cr.close_path();
        let _ = cr.stroke();
    }

    // ── Plot border (skip when clipped — polygon boundary replaces it) ──
    if !use_clip {
        cr.set_source_rgb(ps.fg_color.0, ps.fg_color.1, ps.fg_color.2);
        cr.set_line_width(ps.border_width);
        cr.rectangle(ly.plot_x, ly.plot_y, ly.plot_w, ly.plot_h);
        let _ = cr.stroke();
    }

    // ── Axis labels and ticks ──
    draw_axis_labels(cr, &ly, slice, &ps);

    // ── Colourbar ──
    draw_colorbar(cr, &ly, slice, colormap, &ps);
}

/// Multiples of 1, 2 or 5 × 10ⁿ from `lo` to `hi`: at most `room` of them, and
/// never more than seven.
fn round_ticks(lo: f64, hi: f64, room: f64) -> Vec<f64> {
    let least = (hi - lo) / room.clamp(1.0, 6.0);
    if !(least.is_finite() && least > 0.0) {
        return Vec::new();
    }
    let ten = 10f64.powf(least.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].into_iter().map(|m| m * ten).find(|s| *s >= least * (1.0 - 1e-9)).unwrap_or(10.0 * ten);
    let slack = 1e-6 * step;
    let first = ((lo - slack) / step).ceil() as i64;
    let last = ((hi + slack) / step).floor() as i64;
    (first..=last).map(|k| k as f64 * step).collect()
}

/// The numbers of `round_ticks`, with the decimals their step needs.
fn tick_texts(ticks: &[f64]) -> Vec<String> {
    let step = if ticks.len() > 1 { ticks[1] - ticks[0] } else { ticks.first().copied().unwrap_or(1.0).abs() };
    let exponent = if step > 0.0 { (step.log10() + 1e-9).floor() as i32 } else { 0 };
    ticks
        .iter()
        .map(|v| {
            let plain = (-3..5).contains(&exponent);
            let t = match (plain, v.abs() < 1e-9 * step) {
                (true, zero) => format!("{:.*}", (-exponent).max(0) as usize, if zero { 0.0 } else { *v }),
                (false, true) => "0".into(),
                (false, false) => format!("{v:.0e}"),
            };
            t.replace('-', "\u{2212}")
        })
        .collect()
}

fn draw_axis_labels(cr: &cairo::Context, ly: &PlotLayout, slice: &DensitySlice, ps: &PlotStyle) {
    // The plot's vertical is perpendicular to its first axis; only in a
    // right-angled cell is that the second one.
    let y_label = if is_oblique(slice) {
        format!("normal to {}", slice.x_label)
    } else {
        slice.y_label.clone()
    };
    let (r, g, b) = ps.fg_color;
    cr.set_source_rgb(r, g, b);
    cr.set_font_size(ps.font_axis_label);

    // X-axis label — centered below ticks
    let x_label_w = cr
        .text_extents(&slice.x_label)
        .map(|te| te.width())
        .unwrap_or(0.0);
    let x_label_x = ly.plot_x + ly.plot_w * 0.5 - x_label_w * 0.5;
    // Below the tick numbers (whose baseline is at +tick_length+font_tick+2),
    // dropped by the axis-label height so the two never overlap.
    let x_label_y =
        ly.plot_y + ly.plot_h + ps.tick_length + ps.font_tick_label + ps.font_axis_label + 8.0;
    cr.move_to(x_label_x, x_label_y);
    let _ = cr.show_text(&slice.x_label);

    // Y-axis label (rotated) — centered alongside ticks
    cr.save().ok();
    let y_label_w = cr
        .text_extents(&y_label)
        .map(|te| te.width())
        .unwrap_or(0.0);
    let y_label_x = ly.plot_x - ps.tick_length - ps.font_tick_label * 2.4 - 6.0;
    let y_label_y = ly.plot_y + ly.plot_h * 0.5 + y_label_w * 0.5;
    cr.move_to(y_label_x, y_label_y);
    cr.rotate(-std::f64::consts::FRAC_PI_2);
    let _ = cr.show_text(&y_label);
    cr.restore().ok();

    // Tick marks — 5 ticks along each axis
    let (sr, sg, sb) = ps.fg_secondary;
    cr.set_font_size(ps.font_tick_label);
    cr.set_source_rgb(sr, sg, sb);
    // Round values, as many as there is room for.
    let (low_x, low_y) = ly.low;
    let xs = round_ticks(low_x, low_x + ly.plot_w / ly.scale, ly.plot_w / (ps.font_tick_label * 3.2));
    for (val_x, tick_str) in xs.iter().zip(tick_texts(&xs)) {
        let tx = ly.plot_x + (val_x - low_x) * ly.scale;
        cr.move_to(tx, ly.plot_y + ly.plot_h);
        cr.line_to(tx, ly.plot_y + ly.plot_h + ps.tick_length);
        let _ = cr.stroke();
        let tick_w = cr
            .text_extents(&tick_str)
            .map(|te| te.width())
            .unwrap_or(0.0);
        cr.move_to(
            tx - tick_w * 0.5,
            ly.plot_y + ly.plot_h + ps.tick_length + ps.font_tick_label + 2.0,
        );
        let _ = cr.show_text(&tick_str);
    }
    let ys = round_ticks(low_y, low_y + ly.plot_h / ly.scale, ly.plot_h / (ps.font_tick_label * 2.5));
    for (val_y, tick_str_y) in ys.iter().zip(tick_texts(&ys)) {
        let ty = ly.plot_y + (val_y - low_y) * ly.scale;
        cr.move_to(ly.plot_x - ps.tick_length, ty);
        cr.line_to(ly.plot_x, ty);
        let _ = cr.stroke();
        let (tw_y, th_y) = cr
            .text_extents(&tick_str_y)
            .map(|te| (te.width(), te.height()))
            .unwrap_or((0.0, 0.0));
        cr.move_to(ly.plot_x - ps.tick_length - tw_y - 3.0, ty + th_y * 0.4);
        let _ = cr.show_text(&tick_str_y);
    }
}

/// Save the slice as a figure: PDF for `*.pdf`, else PNG. `size` (pt) is the
/// matplotlib style's figure size; the page is cut down to what the slice's
/// shape leaves of it, so fonts are the points set in Preferences.
fn export_slice(
    path: &std::path::Path,
    size: (f64, f64),
    dpi: f64,
    slice: &DensitySlice,
    isolines: &[Isoline],
    atoms: &[ProjectedAtom],
    colormap: ColormapChoice,
    cfg: &crate::config::ExportPlotSettings,
    clip_to_cell: bool,
    color_scheme: ColorScheme,
) -> Result<(), String> {
    let (w, h) = PlotLayout::page(size, &PlotStyle::export(cfg), slice);
    let per_pt = dpi / 72.0;
    let draw = |cr: &cairo::Context| -> Result<(), String> {
        cr.set_source_rgb(1.0, 1.0, 1.0);
        cr.paint().map_err(|e| e.to_string())?;
        draw_scene(cr, w, h, slice, isolines, atoms, colormap, true, Some(cfg), clip_to_cell, color_scheme, per_pt);
        cr.status().map_err(|e| e.to_string())
    };
    if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("pdf")) {
        let surf = cairo::PdfSurface::new(w, h, path).map_err(|e| e.to_string())?;
        draw(&cairo::Context::new(&surf).map_err(|e| e.to_string())?)?;
        surf.finish();
        surf.status().map_err(|e| e.to_string())
    } else {
        let px = |x: f64| (x * per_pt).round() as i32;
        let surf = cairo::ImageSurface::create(cairo::Format::Rgb24, px(w), px(h)).map_err(|e| e.to_string())?;
        {
            let cr = cairo::Context::new(&surf).map_err(|e| e.to_string())?;
            cr.scale(per_pt, per_pt);
            draw(&cr)?;
        }
        let mut file = std::fs::File::create(path).map_err(|e| e.to_string())?;
        surf.write_to_png(&mut file).map_err(|e| e.to_string())
    }
}

fn draw_colorbar(
    cr: &cairo::Context,
    ly: &PlotLayout,
    slice: &DensitySlice,
    colormap: ColormapChoice,
    ps: &PlotStyle,
) {
    let steps = 256usize;
    let step_h = ly.plot_h / steps as f64;
    for i in 0..steps {
        let t = 1.0 - i as f64 / (steps - 1) as f64;
        let (r, g, b) = colormap_rgb(colormap, t);
        cr.set_source_rgb(r, g, b);
        cr.rectangle(
            ly.cb_x,
            ly.plot_y + i as f64 * step_h,
            ly.cb_w,
            // Overlap the next strip, so no seam shows; not past the end.
            (step_h + 1.0).min(ly.plot_h - i as f64 * step_h),
        );
        let _ = cr.fill();
    }
    let (br, bg, bb) = ps.fg_secondary;
    cr.set_source_rgb(br, bg, bb);
    cr.set_line_width(0.8);
    cr.rectangle(ly.cb_x, ly.plot_y, ly.cb_w, ly.plot_h);
    let _ = cr.stroke();

    let (fr, fg, fb) = ps.fg_color;
    cr.set_source_rgb(fr, fg, fb);
    cr.set_font_size(ps.font_colorbar);
    let range = slice.data_max - slice.data_min;
    let ticks = round_ticks(slice.data_min, slice.data_max, ly.plot_h / (ps.font_colorbar * 2.0));
    let (right, tick) = (ly.cb_x + ly.cb_w, ps.tick_length * 0.6);
    for (value, label) in ticks.iter().zip(tick_texts(&ticks)) {
        let y = ly.plot_y + ly.plot_h * (slice.data_max - value) / range;
        cr.move_to(right, y);
        cr.line_to(right + tick, y);
        let _ = cr.stroke();
        cr.move_to(right + tick + 3.0, y + ps.font_colorbar * 0.36);
        let _ = cr.show_text(&label);
    }
    // The name reads upwards beside the numbers.
    cr.set_font_size(ps.font_axis_label);
    let length = cr.text_extents(&slice.value_label).map_or(0.0, |e| e.width());
    cr.save().ok();
    cr.translate(right + tick + 3.0 + ly.cb_numbers + ps.font_axis_label * 1.1, ly.plot_y + 0.5 * (ly.plot_h + length));
    cr.rotate(-std::f64::consts::FRAC_PI_2);
    cr.move_to(0.0, 0.0);
    let _ = cr.show_text(&slice.value_label);
    cr.restore().ok();
}

/// Write a 2D row-major float64 grid as a NumPy `.npy` file (format v1.0).
/// Load it back with `numpy.load("file.npy")` → array of shape (n_rows, n_cols).
fn write_npy_2d(path: &std::path::Path, data: &[Vec<f64>], n_rows: usize, n_cols: usize) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    // Header dict; total of (10-byte preamble + header) must be 64-byte aligned.
    let dict = format!(
        "{{'descr': '<f8', 'fortran_order': False, 'shape': ({}, {}), }}",
        n_rows, n_cols
    );
    let preamble = 10usize; // 6 magic + 2 version + 2 header-len
    let mut header_len = dict.len() + 1; // +1 for trailing '\n'
    let pad = (64 - (preamble + header_len) % 64) % 64;
    header_len += pad;
    f.write_all(b"\x93NUMPY")?; // magic
    f.write_all(&[1u8, 0u8])?; // version 1.0
    f.write_all(&(header_len as u16).to_le_bytes())?;
    f.write_all(dict.as_bytes())?;
    f.write_all(&vec![b' '; pad])?;
    f.write_all(b"\n")?;
    for row in data.iter().take(n_rows) {
        for &v in row.iter().take(n_cols) {
            f.write_all(&v.to_le_bytes())?;
        }
    }
    f.flush()
}

/// Write a JSON sidecar describing the slice axes so the raw `.npy` can be
/// plotted with correct physical extents.
fn write_slice_metadata(path: &std::path::Path, slice: &DensitySlice, what: &str, unit: &str) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    // Hand-rolled JSON (no serde dep needed here); labels have no quotes/escapes.
    let json = format!(
        "{{\n  \"quantity\": \"{what}\",\n  \"unit\": \"{unit}\",\n  \"shape\": [{}, {}],\n  \"x_label\": \"{}\",\n  \"y_label\": \"{}\",\n  \
         \"x_extent_ang\": {},\n  \"y_extent_ang\": {},\n  \"edges_ang\": [[{}, {}], [{}, {}]],\n  \"data_min\": {},\n  \
         \"data_max\": {},\n  \"plane\": \"{}\",\n  \"position_frac\": {},\n  \
         \"note\": \"data is row-major (n_rows, n_cols); extent = [0, x_extent_ang, 0, y_extent_ang] for imshow(origin='upper')\"\n}}\n",
        slice.n_rows,
        slice.n_cols,
        slice.x_label.replace('"', "'"),
        slice.y_label.replace('"', "'"),
        slice.x_extent_ang,
        slice.y_extent_ang,
        slice.edges[0].0,
        slice.edges[0].1,
        slice.edges[1].0,
        slice.edges[1].1,
        slice.data_min,
        slice.data_max,
        slice.plane_annotation.replace('"', "'"),
        slice.position,
    );
    f.write_all(json.as_bytes())?;
    f.flush()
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
    let plane_poly = compute_slice_plane_polygon(state, lat);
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

/// Compute the intersection polygon of the current slice plane with the unit cell.
/// Returns fractional coordinates of the polygon vertices, angularly sorted.
fn compute_slice_plane_polygon(state: &ChargeDensityState, _lat: &[[f64; 3]; 3]) -> Vec<[f64; 3]> {
    if state.use_hkl {
        // Use the MillerPlane intersection logic for HKL planes
        use crate::model::miller::MillerPlane;
        let h = state.hkl[0];
        let k = state.hkl[1];
        let l = state.hkl[2];
        if h == 0 && k == 0 && l == 0 {
            return Vec::new();
        }
        // Map offset [0,1] to the MillerPlane shift convention: h*fx + k*fy + l*fz = d
        // Cell corners give d in range [d_min, d_max]
        let hf = h as f64;
        let kf = k as f64;
        let lf = l as f64;
        let corner_ds: [f64; 8] = [0.0, hf, kf, lf, hf + kf, hf + lf, kf + lf, hf + kf + lf];
        let d_min = corner_ds.iter().cloned().fold(f64::INFINITY, f64::min);
        let d_max = corner_ds.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let shift = d_min + state.hkl_offset.clamp(0.0, 1.0) * (d_max - d_min);
        let plane = MillerPlane::new(h, k, l, shift);
        plane.get_intersection_points()
    } else {
        // Fractional axis planes: XY/XZ/YZ — always a parallelogram
        let p = state.slice_pos.clamp(0.0, 1.0);
        match state.plane {
            SlicePlane::XY => {
                // z = p: corners (0,0,p) (1,0,p) (1,1,p) (0,1,p)
                vec![[0.0, 0.0, p], [1.0, 0.0, p], [1.0, 1.0, p], [0.0, 1.0, p]]
            }
            SlicePlane::XZ => {
                // y = p: corners (0,p,0) (1,p,0) (1,p,1) (0,p,1)
                vec![[0.0, p, 0.0], [1.0, p, 0.0], [1.0, p, 1.0], [0.0, p, 1.0]]
            }
            SlicePlane::YZ => {
                // x = p: corners (p,0,0) (p,1,0) (p,1,1) (p,0,1)
                vec![[p, 0.0, 0.0], [p, 1.0, 0.0], [p, 1.0, 1.0], [p, 0.0, 1.0]]
            }
        }
    }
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

    // Capture export_plot config for use in export closure
    let export_cfg = app_state
        .as_ref()
        .map(|s| s.borrow().config.export_plot.clone())
        .unwrap_or_default();

    // Apply default colormap from preferences
    {
        let mut s = state.borrow_mut();
        s.colormap = match export_cfg.default_colormap {
            0 => ColormapChoice::Viridis,
            1 => ColormapChoice::Plasma,
            2 => ColormapChoice::BlueWhiteRed,
            3 => ColormapChoice::Grayscale,
            _ => ColormapChoice::Viridis,
        };
    }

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

    // 2D slice and 3D isosurface views of the same data, chosen by a switcher.
    let scheme = app_state
        .as_ref()
        .map(|s| s.borrow().config.color_scheme)
        .unwrap_or_default();
    let stack = gtk4::Stack::new();
    stack.set_vexpand(true);
    stack.set_transition_type(gtk4::StackTransitionType::Crossfade);
    stack.add_titled(&frame_plot, Some("slice"), "Slice (2D)");
    let parts3d = super::charge_density_3d::build(state.clone(), scheme);
    stack.add_titled(&parts3d.page, Some("iso3d"), "3D Isosurface");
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
    left_pane.append(&bottom_stack);

    let status_label = Label::new(Some("No volumetric file loaded."));
    status_label.set_halign(Align::Start);
    status_label.add_css_class("dim-label");
    left_pane.append(&status_label);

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

    // ── 3D Preview controls ──
    let lbl_3d = Label::new(Some("Slice: 3D inset"));
    lbl_3d.add_css_class("title-4");
    lbl_3d.set_halign(Align::Start);
    right_pane.append(&lbl_3d);

    let check_3d_atoms = CheckButton::with_label("Show Atoms");
    right_pane.append(&check_3d_atoms);

    let check_3d_cell = CheckButton::with_label("Show Cell Box");
    right_pane.append(&check_3d_cell);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Normalization ──
    let check_normalize = CheckButton::with_label("Normalize to e/ų");
    check_normalize.set_active(true);
    right_pane.append(&check_normalize);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Slice section ──
    let lbl_slice = Label::new(Some("Slice"));
    lbl_slice.add_css_class("title-4");
    lbl_slice.set_halign(Align::Start);
    right_pane.append(&lbl_slice);

    let radio_frac = CheckButton::with_label("Fractional plane");
    radio_frac.set_active(true);
    let radio_hkl = CheckButton::with_label("HKL plane");
    radio_hkl.set_group(Some(&radio_frac));
    let mode_row = Box::new(Orientation::Horizontal, 12);
    mode_row.append(&radio_frac);
    mode_row.append(&radio_hkl);
    right_pane.append(&mode_row);

    // Fractional controls
    let frac_box = Box::new(Orientation::Vertical, 4);
    let plane_row = Box::new(Orientation::Horizontal, 6);
    plane_row.append(&Label::new(Some("Plane:")));
    let plane_combo = ComboBoxText::new();
    plane_combo.append_text("XY  (⊥ c-axis)");
    plane_combo.append_text("XZ  (⊥ b-axis)");
    plane_combo.append_text("YZ  (⊥ a-axis)");
    plane_combo.set_active(Some(0));
    plane_combo.set_hexpand(true);
    plane_row.append(&plane_combo);
    frac_box.append(&plane_row);

    let pos_label = Label::new(Some("Position: 0.50"));
    pos_label.set_halign(Align::Start);
    let pos_adj = gtk4::Adjustment::new(0.5, 0.0, 1.0, 0.005, 0.1, 0.0);
    let pos_scale = Scale::new(Orientation::Horizontal, Some(&pos_adj));
    pos_scale.set_draw_value(false);
    pos_scale.set_hexpand(true);
    right_pane.append(&frac_box);

    // HKL controls
    let hkl_box = Box::new(Orientation::Vertical, 4);
    hkl_box.set_sensitive(false);
    let hkl_row = Box::new(Orientation::Horizontal, 4);
    hkl_row.append(&Label::new(Some("h:")));
    let spin_h = SpinButton::with_range(-10.0, 10.0, 1.0);
    spin_h.set_value(0.0);
    spin_h.set_width_chars(3);
    hkl_row.append(&spin_h);
    hkl_row.append(&Label::new(Some("k:")));
    let spin_k = SpinButton::with_range(-10.0, 10.0, 1.0);
    spin_k.set_value(0.0);
    spin_k.set_width_chars(3);
    hkl_row.append(&spin_k);
    hkl_row.append(&Label::new(Some("l:")));
    let spin_l = SpinButton::with_range(-10.0, 10.0, 1.0);
    spin_l.set_value(1.0);
    spin_l.set_width_chars(3);
    hkl_row.append(&spin_l);
    hkl_box.append(&hkl_row);

    let off_label = Label::new(Some("Offset: 0.50"));
    off_label.set_halign(Align::Start);
    let off_adj = gtk4::Adjustment::new(0.5, 0.0, 1.0, 0.005, 0.1, 0.0);
    let off_scale = Scale::new(Orientation::Horizontal, Some(&off_adj));
    off_scale.set_draw_value(false);
    off_scale.set_hexpand(true);
    right_pane.append(&hkl_box);

    {
        let fb = frac_box.clone();
        let hb = hkl_box.clone();
        radio_hkl.connect_toggled(move |r| {
            let hkl = r.is_active();
            fb.set_sensitive(!hkl);
            hb.set_sensitive(hkl);
        });
    }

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

    // ── Isolines ──
    let lbl_iso = Label::new(Some("Isolines"));
    lbl_iso.add_css_class("title-4");
    lbl_iso.set_halign(Align::Start);
    right_pane.append(&lbl_iso);

    let iso_count_label = Label::new(Some("Levels: 8"));
    iso_count_label.set_halign(Align::Start);
    let adj_iso = gtk4::Adjustment::new(8.0, 0.0, 30.0, 1.0, 5.0, 0.0);
    let iso_scale = Scale::new(Orientation::Horizontal, Some(&adj_iso));
    iso_scale.set_draw_value(false);
    iso_scale.set_hexpand(true);

    // 2D bottom bar: slice position (hkl offset in hkl mode) and isoline count.
    {
        let bar = Box::new(Orientation::Vertical, 4);
        bar.set_valign(Align::Center);
        let row = || {
            let r = Box::new(Orientation::Horizontal, 8);
            r.set_margin_start(6);
            r.set_margin_end(6);
            r
        };
        for l in [&pos_label, &off_label, &iso_count_label] {
            l.set_width_chars(14);
            l.set_xalign(0.0);
        }
        let r1 = row();
        r1.append(&pos_label);
        r1.append(&pos_scale);
        r1.append(&off_label);
        r1.append(&off_scale);
        off_label.set_visible(false);
        off_scale.set_visible(false);
        let r2 = row();
        r2.append(&iso_count_label);
        r2.append(&iso_scale);
        bar.append(&r1);
        bar.append(&r2);
        bottom_stack.add_named(&bar, Some("slice"));
        bottom_stack.set_visible_child_name("slice");

        let widgets = (pos_label.clone(), pos_scale.clone(), off_label.clone(), off_scale.clone());
        radio_hkl.connect_toggled(move |r| {
            let hkl = r.is_active();
            widgets.0.set_visible(!hkl);
            widgets.1.set_visible(!hkl);
            widgets.2.set_visible(hkl);
            widgets.3.set_visible(hkl);
        });
    }

    let spin_iso = SpinButton::new(Some(&adj_iso), 1.0, 0);
    spin_iso.set_visible(false);

    // Threshold spacing mode
    let spacing_row = Box::new(Orientation::Horizontal, 8);
    let radio_linear = CheckButton::with_label("Linear");
    radio_linear.set_active(true);
    let radio_log = CheckButton::with_label("Logarithmic");
    radio_log.set_group(Some(&radio_linear));
    spacing_row.append(&Label::new(Some("Spacing:")));
    spacing_row.append(&radio_linear);
    spacing_row.append(&radio_log);
    right_pane.append(&spacing_row);

    let lbl_custom = Label::new(Some("Custom (comma-separated):"));
    lbl_custom.set_halign(Align::Start);
    lbl_custom.add_css_class("dim-label");
    right_pane.append(&lbl_custom);
    let iso_entry = gtk4::Entry::new();
    iso_entry.set_placeholder_text(Some("e.g. 0.1, 0.5, 1.0"));
    right_pane.append(&iso_entry);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Atom Overlay ──
    let lbl_atoms = Label::new(Some("Atom Overlay"));
    lbl_atoms.add_css_class("title-4");
    lbl_atoms.set_halign(Align::Start);
    right_pane.append(&lbl_atoms);

    let check_atoms = CheckButton::with_label("Show atoms on slice");
    check_atoms.set_active(true);
    right_pane.append(&check_atoms);

    let tol_label = Label::new(Some("Tolerance: 0.05 (frac)"));
    tol_label.set_halign(Align::Start);
    right_pane.append(&tol_label);
    let tol_adj = gtk4::Adjustment::new(0.05, 0.01, 0.50, 0.01, 0.05, 0.0);
    let tol_scale = Scale::new(Orientation::Horizontal, Some(&tol_adj));
    tol_scale.set_draw_value(false);
    tol_scale.set_hexpand(true);
    right_pane.append(&tol_scale);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Colourmap ──
    let lbl_cmap = Label::new(Some("Colourmap"));
    lbl_cmap.add_css_class("title-4");
    lbl_cmap.set_halign(Align::Start);
    right_pane.append(&lbl_cmap);

    let cmap_combo = ComboBoxText::new();
    cmap_combo.append_text("Viridis");
    cmap_combo.append_text("Plasma");
    cmap_combo.append_text("Blue–White–Red");
    cmap_combo.append_text("Grayscale");
    cmap_combo.set_active(Some(export_cfg.default_colormap as u32));
    right_pane.append(&cmap_combo);

    right_pane.append(&Separator::new(Orientation::Horizontal));

    // ── Action buttons ──
    let btn_update = Button::with_label("Update Plot");
    btn_update.add_css_class("suggested-action");
    right_pane.append(&btn_update);

    let btn_export = Button::with_label("Export PNG / PDF");
    right_pane.append(&btn_export);

    let btn_export_data = Button::with_label("Export Data (NumPy .npy)");
    btn_export_data.set_tooltip_text(Some(
        "Save the raw 2D slice as a float64 .npy array (row-major) plus a \
         .json sidecar with axis extents and labels, for custom plotting.",
    ));
    right_pane.append(&btn_export_data);

    scroll.set_child(Some(&right_pane));
    root.append(&scroll);

    // ========================================================================
    // Signal connections
    // ========================================================================

    // Draw function
    {
        let st = state.clone();
        let app_st_draw = app_state.clone();
        drawing_area.set_draw_func(move |_, cr, w, h| {
            let wf = w as f64;
            let hf = h as f64;
            cr.set_source_rgb(0.1, 0.1, 0.1);
            cr.rectangle(0.0, 0.0, wf, hf);
            let _ = cr.fill();
            let st = st.borrow();
            let scheme = app_st_draw
                .as_ref()
                .map(|s| s.borrow().config.color_scheme)
                .unwrap_or_default();
            if let Some(slice) = &st.cached_slice {
                draw_scene(
                    cr,
                    wf,
                    hf,
                    slice,
                    &st.cached_isolines,
                    &st.cached_atoms,
                    st.colormap,
                    false,
                    None,
                    st.show_3d_cell,
                    scheme,
                    1.0,
                );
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
                cr.set_source_rgb(0.55, 0.55, 0.55);
                cr.set_font_size(15.0);
                cr.move_to(wf / 2.0 - 120.0, hf / 2.0);
                let _ = cr.show_text("Load a volumetric file (CHGCAR, LOCPOT, ELFCAR, XSF, Cube, QE pp.x) to visualize");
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
        let (norm, title) = (check_normalize.clone(), lbl_ch.clone());
        Rc::new(move |loaded: volumetric::LoadedVolumetric, path: std::path::PathBuf| {
            let volumetric::LoadedVolumetric { data, paired_path, prefer_magnetization } = loaded;
            let density = data.quantity == Quantity::Density;
            title.set_text(if density { "Density Channel" } else { "Channel" });
            for (radio, name) in [&rt, &ru, &rd, &rm].into_iter().zip(channel_names(data.quantity, data.spin_polarized)) {
                radio.set_label(Some(&name));
            }
            norm.set_visible(density);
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
                s.recompute();
            }
            if initial_channel == DensityChannel::Magnetization {
                rm.set_active(true);
            } else {
                rt.set_active(true);
            }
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

    // Live update: position slider
    {
        let st = state.clone();
        let da = drawing_area.clone();
        let status = status_label.clone();
        let lbl = pos_label.clone();
        pos_adj.connect_value_changed(move |adj| {
            lbl.set_text(&format!("Position: {:.2}", adj.value()));
            let mut s = st.borrow_mut();
            if s.chgcar_a.is_some() {
                s.slice_pos = adj.value();
                s.use_hkl = false;
                s.recompute();
                if let Some(slice) = &s.cached_slice {
                    status.set_text(&format!(
                        "pos={:.3} | [{:.3e} … {:.3e}] | {} atoms",
                        adj.value(),
                        slice.data_min,
                        slice.data_max,
                        s.cached_atoms.len()
                    ));
                }
                da.queue_draw();
            }
        });
    }

    // Live update: HKL offset slider
    {
        let st = state.clone();
        let da = drawing_area.clone();
        let status = status_label.clone();
        let lbl = off_label.clone();
        off_adj.connect_value_changed(move |adj| {
            lbl.set_text(&format!("Offset: {:.2}", adj.value()));
            let mut s = st.borrow_mut();
            if s.chgcar_a.is_some() && s.use_hkl {
                s.hkl_offset = adj.value();
                s.recompute();
                if let Some(slice) = &s.cached_slice {
                    status.set_text(&format!(
                        "HKL offset={:.3} | [{:.3e} … {:.3e}] | {} atoms",
                        adj.value(),
                        slice.data_min,
                        slice.data_max,
                        s.cached_atoms.len()
                    ));
                }
                da.queue_draw();
            }
        });
    }

    // Live update: isoline count slider
    {
        let st = state.clone();
        let da = drawing_area.clone();
        let lbl = iso_count_label.clone();
        let iso_entry = iso_entry.clone();
        adj_iso.connect_value_changed(move |adj| {
            let n = adj.value() as usize;
            lbl.set_text(&format!("Levels: {}", n));
            let mut s = st.borrow_mut();
            if s.cached_slice.is_some() {
                s.n_iso_levels = n;
                s.custom_thresholds = parse_thresholds(&iso_entry.text());
                let thresholds = if s.custom_thresholds.is_empty() {
                    auto_thresholds(
                        s.cached_slice.as_ref().unwrap(),
                        s.n_iso_levels,
                        s.threshold_mode,
                    )
                } else {
                    s.custom_thresholds.clone()
                };
                s.cached_isolines = extract_isolines(s.cached_slice.as_ref().unwrap(), &thresholds);
                da.queue_draw();
            }
        });
    }

    // Live update: atom tolerance slider
    {
        let st = state.clone();
        let da = drawing_area.clone();
        let lbl = tol_label.clone();
        tol_adj.connect_value_changed(move |adj| {
            lbl.set_text(&format!("Tolerance: {:.2} (frac)", adj.value()));
            let mut s = st.borrow_mut();
            s.atom_tolerance = adj.value();
            if s.chgcar_a.is_some() && s.cached_slice.is_some() {
                // Recompute atom projection only (slice stays cached)
                s.cached_atoms.clear();
                if s.show_atoms {
                    if let Some(ref chgcar) = s.chgcar_a {
                        if s.use_hkl {
                            let lat = &chgcar.lattice;
                            let avg_len =
                                (vec_len(&lat[0]) + vec_len(&lat[1]) + vec_len(&lat[2])) / 3.0;
                            let tol_ang = s.atom_tolerance * avg_len;
                            s.cached_atoms =
                                project_atoms_hkl(chgcar, s.hkl, s.hkl_offset, tol_ang);
                        } else {
                            s.cached_atoms = project_atoms_fractional(
                                chgcar,
                                s.plane,
                                s.slice_pos,
                                s.atom_tolerance,
                            );
                        }
                    }
                }
                da.queue_draw();
            }
        });
    }

    // Update Plot button — reads all controls
    {
        let st = state.clone();
        let da = drawing_area.clone();
        let status = status_label.clone();
        let plane_combo = plane_combo.clone();
        let pos_adj = pos_adj.clone();
        let spin_iso = spin_iso.clone();
        let iso_entry = iso_entry.clone();
        let cmap_combo = cmap_combo.clone();
        let check_diff = check_diff.clone();
        let radio_up = radio_up.clone();
        let radio_down = radio_down.clone();
        let radio_mag = radio_mag.clone();
        let radio_hkl = radio_hkl.clone();
        let spin_h = spin_h.clone();
        let spin_k = spin_k.clone();
        let spin_l = spin_l.clone();
        let off_adj = off_adj.clone();
        let radio_log = radio_log.clone();
        let check_normalize = check_normalize.clone();
        let check_atoms = check_atoms.clone();
        let tol_adj = tol_adj.clone();

        btn_update.connect_clicked(move |_| {
            let mut s = st.borrow_mut();
            s.use_hkl = radio_hkl.is_active();
            if s.use_hkl {
                s.hkl = [
                    spin_h.value_as_int(),
                    spin_k.value_as_int(),
                    spin_l.value_as_int(),
                ];
                s.hkl_offset = off_adj.value();
            } else {
                s.plane = match plane_combo.active() {
                    Some(0) => SlicePlane::XY,
                    Some(1) => SlicePlane::XZ,
                    Some(2) => SlicePlane::YZ,
                    _ => SlicePlane::XY,
                };
                s.slice_pos = pos_adj.value();
            }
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
            s.colormap = match cmap_combo.active() {
                Some(0) => ColormapChoice::Viridis,
                Some(1) => ColormapChoice::Plasma,
                Some(2) => ColormapChoice::BlueWhiteRed,
                Some(3) => ColormapChoice::Grayscale,
                _ => ColormapChoice::Viridis,
            };
            s.n_iso_levels = spin_iso.value_as_int() as usize;
            s.custom_thresholds = parse_thresholds(&iso_entry.text());
            s.threshold_mode = if radio_log.is_active() {
                ThresholdMode::Logarithmic
            } else {
                ThresholdMode::Linear
            };
            s.normalize = check_normalize.is_active();
            s.show_atoms = check_atoms.is_active();
            s.atom_tolerance = tol_adj.value();
            s.recompute();

            if let Some(slice) = &s.cached_slice {
                let plane_str = if s.use_hkl {
                    format!("({} {} {})", s.hkl[0], s.hkl[1], s.hkl[2])
                } else {
                    match s.plane {
                        SlicePlane::XY => "XY".into(),
                        SlicePlane::XZ => "XZ".into(),
                        SlicePlane::YZ => "YZ".into(),
                    }
                };
                let unit_str = match s.chgcar_a.as_ref().map(|a| a.quantity).unwrap_or_default() {
                    Quantity::Density if !s.normalize => "e",
                    q => q.unit(),
                };
                status.set_text(&format!(
                    "{} | [{:.3e} … {:.3e}] {} | {} isolines | {} atoms",
                    plane_str,
                    slice.data_min,
                    slice.data_max,
                    unit_str,
                    s.cached_isolines.len(),
                    s.cached_atoms.len(),
                ));
            } else {
                let refused = match (&s.chgcar_a, &s.chgcar_b) {
                    (Some(a), Some(b)) if s.difference_mode => chgcar::difference_refused(a, b),
                    _ => None,
                };
                status.set_text(&refused.map_or("No data — load a CHGCAR first.".into(), |why| format!("No difference: {why}.")));
            }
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
        let on_active = |c: &CheckButton| {
            let apply = apply.clone();
            c.connect_toggled(move |c| {
                if c.is_active() {
                    apply();
                }
            });
        };
        for c in [&radio_frac, &radio_hkl, &radio_total, &radio_up, &radio_down, &radio_mag, &radio_linear, &radio_log] {
            on_active(c);
        }
        for c in [&check_normalize, &check_atoms] {
            let apply = apply.clone();
            c.connect_toggled(move |_| apply());
        }
        for s in [&spin_h, &spin_k, &spin_l] {
            let apply = apply.clone();
            s.connect_value_changed(move |_| apply());
        }
        for c in [&plane_combo, &cmap_combo] {
            let apply = apply.clone();
            c.connect_changed(move |_| apply());
        }
        {
            let apply = apply.clone();
            iso_entry.connect_changed(move |_| apply());
        }
        // Difference mode needs the second file: apply when it is there (or
        // when switching back), otherwise say what is missing.
        {
            let (apply, st, status) = (apply.clone(), state.clone(), status_label.clone());
            check_diff.connect_toggled(move |c| {
                if !c.is_active() || st.borrow().chgcar_b.is_some() {
                    apply();
                } else {
                    status.set_text("Load the secondary CHGCAR to show ρ_A − ρ_B.");
                }
            });
        }
    }

    // Export PNG / PDF
    {
        let st = state.clone();
        let app_st = app_state.clone();
        btn_export.connect_clicked(move |btn| {
            let s = st.borrow();
            if s.cached_slice.is_none() {
                return;
            }
            let slice = s.cached_slice.clone().unwrap();
            let isolines = s.cached_isolines.clone();
            let atoms = s.cached_atoms.clone();
            let colormap = s.colormap;
            let clip_cell = s.show_3d_cell;
            drop(s);

            // Read export settings live from app config (picks up preference changes)
            let export_cfg = app_st
                .as_ref()
                .map(|s| s.borrow().config.export_plot.clone())
                .unwrap_or_default();
            let export_scheme = app_st
                .as_ref()
                .map(|s| s.borrow().config.color_scheme)
                .unwrap_or_default();

            // The figure's size is the plot style's, as for every other plot.
            let spec = app_st.as_ref().map(|s| s.borrow().config.plot_style.clone()).unwrap_or_default();
            let style = crate::ui::dos_window::load_style(&spec);

            let native = FileChooserNative::new(
                Some("Export PNG / PDF"),
                btn.root()
                    .and_then(|r| r.downcast::<gtk4::Window>().ok())
                    .as_ref(),
                FileChooserAction::Save,
                Some("Save"),
                Some("Cancel"),
            );
            let f_png = gtk4::FileFilter::new();
            f_png.set_name(Some("PNG Image (*.png)"));
            f_png.add_pattern("*.png");
            native.add_filter(&f_png);
            let f_pdf = gtk4::FileFilter::new();
            f_pdf.set_name(Some("PDF Document (*.pdf)"));
            f_pdf.add_pattern("*.pdf");
            native.add_filter(&f_pdf);
            native.set_current_name("charge_density.png");

            native.connect_response(move |d, resp| {
                if resp == ResponseType::Accept {
                    if let Some(path) = d.file().and_then(|f| f.path()) {
                        let (size, dpi) = (style.size_pt(), style.savefig_dpi.max(300.0));
                        match export_slice(&path, size, dpi, &slice, &isolines, &atoms, colormap, &export_cfg, clip_cell, export_scheme) {
                            Ok(()) => crate::utils::console::log_info(&format!("Saved {}", path.display())),
                            Err(e) => crate::utils::console::log_error(&format!("Could not save {}: {e}", path.display())),
                        }
                    }
                }
            });
            crate::utils::file_chooser::show(&native);
        });
    }

    // ── Export raw slice data as NumPy .npy (+ .json sidecar) ──
    {
        let st = state.clone();
        btn_export_data.connect_clicked(move |btn| {
            let s = st.borrow();
            let slice = match &s.cached_slice {
                Some(sl) => sl.clone(),
                None => return,
            };
            let (quantity, spin) = s.chgcar_a.as_ref().map_or((Quantity::Density, false), |a| (a.quantity, a.spin_polarized));
            let what = s.channel.title(quantity, spin);
            let unit = match quantity {
                Quantity::Density if !s.normalize => "e",
                q => q.unit(),
            };
            drop(s);

            let native = FileChooserNative::new(
                Some("Export Data (NumPy .npy)"),
                btn.root()
                    .and_then(|r| r.downcast::<gtk4::Window>().ok())
                    .as_ref(),
                FileChooserAction::Save,
                Some("Save"),
                Some("Cancel"),
            );
            let f_npy = gtk4::FileFilter::new();
            f_npy.set_name(Some("NumPy Array (*.npy)"));
            f_npy.add_pattern("*.npy");
            native.add_filter(&f_npy);
            native.set_current_name("charge_density.npy");

            let what = what.clone();
            native.connect_response(move |d, resp| {
                if resp != ResponseType::Accept {
                    return;
                }
                let Some(mut path) = d.file().and_then(|f| f.path()) else {
                    return;
                };
                if path.extension().and_then(|e| e.to_str()) != Some("npy") {
                    path.set_extension("npy");
                }
                match write_npy_2d(&path, &slice.data, slice.n_rows, slice.n_cols) {
                    Ok(()) => {
                        let meta_path = path.with_extension("json");
                        let _ = write_slice_metadata(&meta_path, &slice, &what, unit);
                        crate::utils::console::log_info(&format!(
                            "Exported data: {} ({}×{}) + {}",
                            path.display(),
                            slice.n_rows,
                            slice.n_cols,
                            meta_path.display(),
                        ));
                    }
                    Err(e) => {
                        crate::utils::console::log_error(&format!(
                            "Failed to export .npy: {e}"
                        ));
                    }
                }
            });
            crate::utils::file_chooser::show(&native);
        });
    }

    // In 3D mode the right pane keeps the shared sections (files, channel,
    // Update Plot) and swaps the slice controls for the 3D ones.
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
        let mut only_2d: Vec<gtk4::Widget> = Vec::new();
        let mut child = right_pane.first_child();
        while let Some(w) = child {
            if !shared.contains(&w) && w != controls.clone().upcast::<gtk4::Widget>() {
                only_2d.push(w.clone());
            }
            child = w.next_sibling();
        }
        let bottom_stack = bottom_stack.clone();
        stack.connect_visible_child_name_notify(move |s| {
            let is_3d = s.visible_child_name().is_some_and(|n| n == "iso3d");
            bottom_stack.set_visible_child_name(if is_3d { "iso3d" } else { "slice" });
            for w in &only_2d {
                w.set_visible(!is_3d);
            }
            controls.set_visible(is_3d);
        });
    }

    if let Some(path) = initial {
        match volumetric::parse_with_meta(&path.to_string_lossy()) {
            Ok(loaded) => inject_primary(loaded, path.to_path_buf()),
            Err(e) => crate::utils::console::log_error(&format!("Could not read {}: {e}", path.display())),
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

fn parse_thresholds(text: &glib::GString) -> Vec<f64> {
    let s = text.as_str();
    if s.trim().is_empty() {
        return Vec::new();
    }
    s.split(',')
        .filter_map(|t| t.trim().parse::<f64>().ok())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ticks_are_round_and_named_to_their_step() {
        assert_eq!(tick_texts(&round_ticks(-2.8, 5.6, 6.0)), ["\u{2212}2", "0", "2", "4"]);
        assert_eq!(tick_texts(&round_ticks(0.0, 1.0, 5.0)), ["0.0", "0.2", "0.4", "0.6", "0.8", "1.0"]);
        assert_eq!(tick_texts(&round_ticks(0.0, 2.1e-5, 3.0)), ["0", "1e\u{2212}5", "2e\u{2212}5"]);
        assert!(round_ticks(1.0, 1.0, 5.0).is_empty() && round_ticks(f64::NAN, 1.0, 5.0).is_empty());
    }

    /// The page is cut to the slice: both ways the plot fills it but for the
    /// labels, and it stays within the style's size.
    #[test]
    fn a_figure_has_no_empty_bands() {
        let ps = PlotStyle::export_default();
        for edges in [[(5.0, 0.0), (0.0, 5.0)], [(3.0, 0.0), (0.0, 20.0)], [(20.0, 0.0), (-3.0, 5.0)]] {
            let slice = DensitySlice {
                data: vec![vec![0.0, 1.0]; 2],
                n_rows: 2,
                n_cols: 2,
                data_min: 0.0,
                data_max: 1.0,
                plane: SlicePlane::XY,
                position: 0.0,
                x_label: "a".into(),
                y_label: "b".into(),
                x_extent_ang: 1.0,
                y_extent_ang: 1.0,
                plane_annotation: String::new(),
                cell_boundary_uv: Vec::new(),
                edges,
                value_label: String::new(),
            };
            let (w, h) = PlotLayout::page((460.8, 345.6), &ps, &slice);
            assert!(w <= 460.8 && h <= 345.6);
            let ly = PlotLayout::compute(w, h, &ps, &slice);
            assert!(ly.spare.0 < 12.0 && ly.spare.1 < 12.0, "{edges:?}: {:?} left over", ly.spare);
        }
    }
}
