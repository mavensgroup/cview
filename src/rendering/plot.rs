// src/rendering/plot.rs
//
// CView's line plots, in a matplotlib style. A plot is described once as a
// `Plot` (lines, reference lines, notes, labels, limits) and that one
// description is drawn on screen, saved as a figure (PDF/SVG/PNG) and
// written as a matplotlib script — so CView's figure and the script's are
// the same figure. Every look decision comes from the `Style`
// (`rendering::mpl_style`, read from `.mplstyle` files); nothing here sets a
// figure size, a font or a colour of its own.
//
// DOS, band structures, spectral functions and XRD patterns each build a
// `Plot` (`dos_plot`, `band_plot`, `bsf_plot`, `xrd_plot`).

use crate::rendering::mpl_style::{self as mpl, Align, Rgba, Style, TickDir};
use gtk4::cairo;
use std::rc::Rc;

/// A line's colour: the style's cycle colour `i` (`C{i}` in matplotlib),
/// or the text colour (for totals and references).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Ink {
    Cycle(usize),
    Text,
}

#[derive(Clone, Debug)]
pub struct Line {
    pub x: Rc<Vec<f64>>,
    /// Values as drawn (a mirrored channel holds the negated data).
    pub y: Vec<f64>,
    pub ink: Ink,
    /// Name in the legend; None leaves it out (the second half of a pair).
    pub label: Option<String>,
    /// Name in the pointer readout; None leaves it out.
    pub readout: Option<String>,
    /// Filled down to zero (as `fill_between`), the total DOS.
    pub fill: bool,
    /// The data are drawn negated (a spin-down channel below the axis); the
    /// readout and the script's data file keep the data's own sign.
    pub mirrored: bool,
    /// Drawn with the style's dash pattern (`ls="--"`).
    pub dashed: bool,
}

impl Line {
    /// A plain solid line, unnamed.
    pub fn plain(x: Rc<Vec<f64>>, y: Vec<f64>, ink: Ink) -> Line {
        Line { x, y, ink, label: None, readout: None, fill: false, mirrored: false, dashed: false }
    }
}

/// Points of varying size (`ax.scatter`): fat bands. `size` is the marker
/// area in pt², as matplotlib's `s`.
#[derive(Clone, Debug)]
pub struct Scatter {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub size: Vec<f64>,
    pub ink: Ink,
    pub label: Option<String>,
    /// Colour each point by a value instead (`c=`, `cmap=`, `norm=`),
    /// opaque; the plot's `colorbar` then belongs to these.
    pub values: Option<PointValues>,
}

#[derive(Clone, Debug)]
pub struct PointValues {
    pub v: Vec<f64>,
    pub norm: Norm,
    /// As `Heatmap::cmap`.
    pub cmap: String,
}

/// Opacity of scatter points, so the lines under them stay visible.
pub const SCATTER_ALPHA: f64 = 0.5;

/// A line across (`axhline`) or down (`axvline`) the axes: solid in the
/// axes' edge colour, or dashed in the text colour.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RefLine {
    pub at: f64,
    pub dashed: bool,
}

/// Where a note sits inside the axes.
/// How a heatmap's values map onto its colour map (matplotlib's Normalize
/// and LogNorm).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Norm {
    Linear { vmin: f64, vmax: f64 },
    Log { vmin: f64, vmax: f64 },
}

impl Norm {
    pub fn range(&self) -> (f64, f64) {
        match *self {
            Norm::Linear { vmin, vmax } | Norm::Log { vmin, vmax } => (vmin, vmax),
        }
    }

    /// Where `v` falls on the colour scale (0..1 inside the range); None
    /// for a value the scale cannot show (NaN; ≤ 0 on a log scale), which
    /// matplotlib masks and leaves transparent.
    pub fn t(&self, v: f64) -> Option<f64> {
        if !v.is_finite() {
            return None;
        }
        match *self {
            Norm::Linear { vmin, vmax } => Some(if vmax > vmin { (v - vmin) / (vmax - vmin) } else { 0.0 }),
            Norm::Log { vmin, vmax } => {
                if v <= 0.0 || vmin <= 0.0 || vmax <= vmin {
                    return None;
                }
                Some((v.ln() - vmin.ln()) / (vmax.ln() - vmin.ln()))
            }
        }
    }
}

/// A map of values on a grid of cell centres, drawn as matplotlib's
/// `pcolormesh(x, y, z, shading="nearest")`: cell edges halfway between
/// centres, values beyond the range in the end colours.
#[derive(Clone, Debug)]
pub struct Heatmap {
    /// Column centres (non-decreasing; a repeated value gives a narrow
    /// cell, as a k-path corner written twice).
    pub x: Vec<f64>,
    /// Row centres.
    pub y: Vec<f64>,
    /// Values, rows × columns, row-major; NaN leaves a cell empty.
    pub z: Rc<Vec<f64>>,
    pub norm: Norm,
    /// A matplotlib colour map name (`_r` reverses); empty: the style's
    /// `image.cmap`.
    pub cmap: String,
}

/// Text written upwards from a data point, such as the (h k l) of a
/// diffraction peak.
#[derive(Clone, Debug)]
pub struct Tag {
    pub x: f64,
    pub y: f64,
    pub text: String,
}

/// Gap between a point and its tag, pt.
const TAG_GAP: f64 = 3.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Corner {
    UpperLeft,
    LowerLeft,
}

#[derive(Clone, Debug, Default)]
pub struct Plot {
    /// Axis labels; `<sub>…</sub>` marks subscripts (see `mpl_style::layout`).
    pub xlabel: String,
    pub ylabel: String,
    pub xlim: (f64, f64),
    /// Fixed y limits; None autoscales to the data inside `xlim`.
    pub ylim: Option<(f64, f64)>,
    /// Lines; a NaN in `y` breaks the line there.
    pub lines: Vec<Line>,
    pub scatters: Vec<Scatter>,
    /// Lines across the axes, e.g. zero between spins, E_F in a band plot.
    pub hlines: Vec<RefLine>,
    /// Lines down the axes, e.g. E_F in a DOS, the corners of a k-path.
    pub vlines: Vec<RefLine>,
    /// Named x ticks (a k-path's corners) instead of numbered ones; no
    /// minor x ticks then.
    pub xticks: Option<Vec<(f64, String)>>,
    pub notes: Vec<(String, Corner)>,
    /// Tags, the important ones first: one without its own width free of
    /// earlier ones is left out (a weak peak's would cross the strong
    /// peak beside it).
    pub tags: Vec<Tag>,
    /// One line per entry in the script's header comment.
    pub provenance: Vec<String>,
    /// A heatmap under the lines (matplotlib draws meshes at zorder 1).
    pub heatmap: Option<Heatmap>,
    /// With a heatmap: a colour bar with this label right of the axes (of
    /// the whole row in `draw_row`, taking its room as `fig.colorbar` does).
    pub colorbar: Option<String>,
    /// One unit in x as long as one in y (`ax.set_aspect("equal")`): the
    /// axes box shrinks about its centre to fit.
    pub aspect_equal: bool,
}

/// Fill opacity of filled lines (`fill_between(..., alpha=)`).
pub const FILL_ALPHA: f64 = 0.15;

/// Where the axes landed (figure coordinates, pt).
#[derive(Clone, Copy, Debug, Default)]
pub struct Frame {
    pub left: f64,
    pub right: f64,
    pub top: f64,
    pub bottom: f64,
    pub x_min: f64,
    pub x_max: f64,
    pub y_min: f64,
    pub y_max: f64,
    /// Where the legend went, as a matplotlib location name.
    pub legend: Option<&'static str>,
}

impl Frame {
    pub fn x(&self, v: f64) -> f64 {
        self.left + (v - self.x_min) / (self.x_max - self.x_min) * (self.right - self.left)
    }

    pub fn y(&self, v: f64) -> f64 {
        self.bottom - (v - self.y_min) / (self.y_max - self.y_min) * (self.bottom - self.top)
    }

    /// The data x under figure x, inside the axes.
    pub fn x_at(&self, px: f64) -> Option<f64> {
        (self.right > self.left && px >= self.left && px <= self.right)
            .then(|| self.x_min + (px - self.left) / (self.right - self.left) * (self.x_max - self.x_min))
    }
}

pub fn ink(st: &Style, i: Ink) -> Rgba {
    match i {
        Ink::Cycle(k) => st.series(k),
        Ink::Text => st.text_color,
    }
}

/// Whether a line is drawn dashed: as it asks, or because the colour cycle
/// has come round, where its colour alone would repeat another line's.
fn dashed(l: &Line, st: &Style) -> bool {
    l.dashed || matches!(l.ink, Ink::Cycle(i) if i >= st.cycle.len().max(1))
}

fn with_alpha(c: Rgba, a: f64) -> Rgba {
    (c.0, c.1, c.2, c.3 * a)
}

/// The y limits drawn: `ylim`, or matplotlib's autoscaling (data range plus
/// `axes.ymargin` each side; a filled line counts zero as data) over the
/// points inside `xlim`.
pub fn y_limits(p: &Plot, st: &Style) -> (f64, f64) {
    if let Some(l) = p.ylim {
        return l;
    }
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for l in &p.lines {
        for (x, y) in l.x.iter().zip(&l.y) {
            if *x >= p.xlim.0 && *x <= p.xlim.1 && y.is_finite() {
                lo = lo.min(*y);
                hi = hi.max(*y);
            }
        }
        if l.fill {
            lo = lo.min(0.0);
            hi = hi.max(0.0);
        }
    }
    if let Some(hm) = &p.heatmap {
        // A mesh sets sticky limits at its outer edges: no margin.
        let e = cell_edges(&hm.y);
        if let (Some(a), Some(b)) = (e.first(), e.last()) {
            if !lo.is_finite() {
                return (a.min(*b), a.max(*b));
            }
            lo = lo.min(a.min(*b));
            hi = hi.max(a.max(*b));
        }
    }
    if !lo.is_finite() {
        return (0.0, 1.0);
    }
    let span = (hi - lo).max(1e-6);
    (lo - st.ymargin * span, hi + st.ymargin * span)
}

fn tick_out(t: &mpl::Ticks) -> f64 {
    match t.direction {
        TickDir::Out => t.major_size,
        TickDir::InOut => t.major_size / 2.0,
        TickDir::In => 0.0,
    }
}

/// Nearest index of `x` in an ascending array.
fn nearest(xs: &[f64], x: f64) -> usize {
    let k = xs.partition_point(|&v| v < x);
    if k == 0 {
        0
    } else if k >= xs.len() {
        xs.len() - 1
    } else if (xs[k] - x).abs() < (x - xs[k - 1]).abs() {
        k
    } else {
        k - 1
    }
}

/// x, y, width, height, pt.
type Rect = (f64, f64, f64, f64);

/// The tags there is room for in `f`, each with its box.
fn placed_tags<'a>(cr: &cairo::Context, p: &'a Plot, st: &Style, f: &Frame) -> Vec<(&'a Tag, Rect)> {
    let mut placed: Vec<(&Tag, Rect)> = Vec::new();
    for t in p.tags.iter().filter(|t| (f.x_min..=f.x_max).contains(&t.x) && (f.y_min..=f.y_max).contains(&t.y)) {
        let (len, width, _) = mpl::extents(&mpl::layout(cr, &mpl::escape(&t.text), &st.font_family, st.xtick.label_size));
        let b = (f.x(t.x) - width / 2.0, f.y(t.y) - TAG_GAP - len, width, len);
        let clear = placed.iter().all(|(_, o)| b.0 >= o.0 + o.2 || o.0 >= b.0 + b.2);
        if clear && b.0 >= f.left && b.0 + b.2 <= f.right && b.1 >= f.top {
            placed.push((t, b));
        }
    }
    placed
}

/// Draw the figure (the style's `figure.figsize`, in pt, from the origin).
/// `hover` is the pointer's figure x, for the crosshair and readout (screen
/// only). Returns the axes frame.
pub fn draw(cr: &cairo::Context, p: &Plot, st: &Style, hover: Option<f64>) -> Frame {
    draw_row(cr, std::slice::from_ref(p), &[], st, hover).into_iter().next().unwrap_or_default()
}

/// What one panel's axes need from the row layout.
struct Axes {
    f: Frame,
    x_ticks: Vec<f64>,
    x_step: f64,
    x_labels: Vec<String>,
    y_ticks: Vec<f64>,
    y_step: f64,
    y_labels: Vec<String>,
    xtl_h: f64,
    ytl_w: f64,
    /// The first panel carries the y tick labels and the y label (sharey).
    first: bool,
    title: String,
}

/// Draw a row of panels sharing the y axis, as `plt.subplots(1, n,
/// sharey=True)`: one figure at the style's size, y tick labels and the y
/// label on the first panel only, each panel titled by `titles[i]` (may be
/// empty; markup as in axis labels). The y range is the union of the panels'. Returns each
/// panel's frame.
pub fn draw_row(cr: &cairo::Context, panels: &[Plot], titles: &[String], st: &Style, hover: Option<f64>) -> Vec<Frame> {
    let (w, h) = st.size_pt();
    let fam = st.font_family.as_str();
    mpl::set_color(cr, st.figure_facecolor);
    cr.rectangle(0.0, 0.0, w, h);
    cr.fill().ok();
    let n = panels.len().max(1);
    let Some(p0) = panels.first() else { return Vec::new() };

    // Shared y range: the union of the panels'.
    let (y_min, y_max) = panels.iter().map(|p| y_limits(p, st)).fold((f64::INFINITY, f64::NEG_INFINITY), |a, b| (a.0.min(b.0), a.1.max(b.1)));

    // --- Layout: tick labels, axis labels and titles decide the margins.
    let (xt, yt) = (&st.xtick, &st.ytick);
    let guess = |frac: f64, total: f64| (frac * total).max(20.0);
    // matplotlib's AutoLocator: at most 9 bins, fewer when labels crowd.
    let panel_w = guess(st.subplot.1 - st.subplot.0, w) / n as f64;
    let nb_x = ((panel_w / (xt.label_size * 3.0)).floor() as usize).clamp(1, 9);
    let nb_y = ((guess(st.subplot.3 - st.subplot.2, h) / (yt.label_size * 2.0)).floor() as usize).clamp(1, 9);
    let x_axis = |p: &Plot| -> (Vec<f64>, f64, Vec<String>) {
        let (x_min, x_max) = if p.xlim.1 > p.xlim.0 { p.xlim } else { (0.0, 1.0) };
        match &p.xticks {
            Some(named) => (named.iter().map(|t| t.0).collect(), 0.0, named.iter().map(|t| mpl::escape(&t.1)).collect()),
            None => {
                let (t, step) = mpl::auto_ticks(x_min, x_max, nb_x);
                let labels = t.iter().map(|v| mpl::tick_label(*v, step)).collect();
                (t, step, labels)
            }
        }
    };
    let xs: Vec<(Vec<f64>, f64, Vec<String>)> = panels.iter().map(x_axis).collect();
    let (y_ticks, y_step) = mpl::auto_ticks(y_min, y_max, nb_y);
    let y_labels: Vec<String> = y_ticks.iter().map(|t| mpl::tick_label(*t, y_step)).collect();
    let measure = |text: &str, size: f64| mpl::extents(&mpl::layout(cr, text, fam, size));
    let ytl_w = if yt.labels { y_labels.iter().map(|l| measure(l, yt.label_size).0).fold(0.0, f64::max) } else { 0.0 };
    let xtl_h = if xt.labels { measure("0", xt.label_size).1 } else { 0.0 };
    // No x label (a band plot): no room kept for it.
    let xlab_h = panels
        .iter()
        .map(|p| if p.xlabel.is_empty() { -st.label_pad } else { measure(&p.xlabel, st.label_size).1 })
        .fold(-st.label_pad, f64::max);
    let ylab_h = measure(&p0.ylabel, st.label_size).1;
    let title_h = titles.iter().filter(|t| !t.is_empty()).map(|t| measure(t, st.title_size).1 + st.title_pad).fold(0.0, f64::max);
    let need_left = ylab_h + st.label_pad + ytl_w + yt.pad + tick_out(yt);
    let need_bottom = xlab_h + st.label_pad + xtl_h + xt.pad + tick_out(xt);
    let last_xl_w = xs.last().and_then(|x| x.2.last()).map_or(0.0, |l| measure(l, xt.label_size).0);
    let (left, right, top, bottom) = if st.fit_layout {
        let pad = st.fit_pad;
        (pad + need_left, w - pad - last_xl_w / 2.0, pad + (yt.label_size / 2.0).max(title_h), h - pad - need_bottom)
    } else {
        (
            (st.subplot.0 * w).max(need_left + 2.0),
            st.subplot.1 * w,
            ((1.0 - st.subplot.3) * h).max(title_h + 2.0),
            h - (st.subplot.2 * h).max(need_bottom + 2.0),
        )
    };
    // A colour bar for the row (`fig.colorbar(mesh, ax=axs)`): the panels
    // give up `fraction` + `pad` of their joint width, the bar takes the
    // last `fraction`, `aspect` long × 1 wide at most, at its left.
    let bar = panels.iter().find_map(|p| {
        let label = p.colorbar.as_ref()?;
        let (norm, cmap) = mapped(p)?;
        Some((norm, cmap, label))
    });
    let mut bar_box = None;
    let right = match bar {
        Some((norm, cmap, label)) => {
            let height = bottom - top;
            let ticks = colorbar_ticks(norm, height, st);
            let mut u = right - left;
            if st.fit_layout {
                let decor = colorbar_decor(cr, st, &ticks, label);
                u = (w - st.fit_pad - decor - height / CB_ASPECT - left) / (1.0 - CB_FRACTION);
            }
            let x0 = left + u * (1.0 - CB_FRACTION);
            bar_box = Some((norm, cmap, label, ticks, x0, (CB_FRACTION * u).min(height / CB_ASPECT)));
            left + u * (1.0 - CB_FRACTION - CB_PAD)
        }
        None => right,
    };
    // Panel widths and the gaps between them.
    let (aw, gap) = if n == 1 {
        (right - left, 0.0)
    } else if st.constrained {
        let gap = st.cl_wspace * w + 2.0 * st.cl_wpad + tick_out(yt);
        (((right - left) - gap * (n - 1) as f64) / n as f64, gap)
    } else {
        let aw = (right - left) / (n as f64 + (n - 1) as f64 * st.subplot_wspace);
        (aw, st.subplot_wspace * aw)
    };
    let frames: Vec<Frame> = panels
        .iter()
        .zip(xs)
        .enumerate()
        .map(|(i, (p, (x_ticks, x_step, x_labels)))| {
            let (x_min, x_max) = if p.xlim.1 > p.xlim.0 { p.xlim } else { (0.0, 1.0) };
            let l = left + i as f64 * (aw + gap);
            let mut f = Frame { left: l, right: l + aw, top, bottom, x_min, x_max, y_min, y_max, legend: None };
            if p.aspect_equal && x_max > x_min && y_max > y_min {
                let ratio = (y_max - y_min) / (x_max - x_min);
                let (bw, bh) = (f.right - f.left, f.bottom - f.top);
                if bh / bw > ratio {
                    let nh = bw * ratio;
                    f.top += (bh - nh) / 2.0;
                    f.bottom = f.top + nh;
                } else {
                    let nw = bh / ratio;
                    f.left += (bw - nw) / 2.0;
                    f.right = f.left + nw;
                }
            }
            let axes = Axes {
                f,
                x_ticks,
                x_step,
                x_labels,
                y_ticks: y_ticks.clone(),
                y_step,
                y_labels: y_labels.clone(),
                xtl_h,
                ytl_w,
                first: i == 0,
                title: titles.get(i).cloned().unwrap_or_default(),
            };
            let hover = hover.filter(|x| *x >= f.left && *x <= f.right);
            draw_panel(cr, p, st, axes, hover)
        })
        .collect();
    if let Some((norm, cmap, label, ticks, x0, bw)) = &bar_box {
        draw_colorbar(cr, st, (*norm, cmap), label, ticks, (*x0, top, *bw, bottom - top));
    }
    frames
}

/// What a panel's colours stand for: its heatmap's scale, or that of the
/// points coloured by value.
fn mapped(p: &Plot) -> Option<(Norm, &str)> {
    match &p.heatmap {
        Some(hm) => Some((hm.norm, hm.cmap.as_str())),
        None => p.scatters.iter().find_map(|s| s.values.as_ref()).map(|v| (v.norm, v.cmap.as_str())),
    }
}

/// `fig.colorbar` defaults: the share of the parents' width the bar takes,
/// the gap before it, and its length / width.
const CB_FRACTION: f64 = 0.15;
const CB_PAD: f64 = 0.05;
const CB_ASPECT: f64 = 20.0;

/// A colour bar's ticks: (value, label) majors and minor values.
struct BarTicks {
    major: Vec<(f64, String)>,
    minor: Vec<f64>,
}

fn colorbar_ticks(norm: Norm, length: f64, st: &Style) -> BarTicks {
    let nb = ((length / (st.ytick.label_size * 2.0)).floor() as usize).clamp(1, 9);
    match norm {
        Norm::Linear { vmin, vmax } => {
            let (t, step) = mpl::auto_ticks(vmin.min(vmax), vmax.max(vmin), nb);
            let major = t.into_iter().filter(|v| *v >= vmin - 1e-9 * step && *v <= vmax + 1e-9 * step).map(|v| (v, mpl::tick_label(v, step))).collect();
            BarTicks { major, minor: Vec::new() }
        }
        Norm::Log { vmin, vmax } => {
            if vmin <= 0.0 || vmax <= vmin {
                return BarTicks { major: Vec::new(), minor: Vec::new() };
            }
            let (lo, hi) = (vmin.log10(), vmax.log10());
            let decades: Vec<i32> = ((lo - 1e-9).ceil() as i32..=(hi + 1e-9).floor() as i32).collect();
            // matplotlib's LogLocator: every decade, or every `stride`-th
            // when they crowd; minor ticks 2–9 × only at stride 1.
            let stride = decades.len().div_ceil(nb).max(1);
            let major = decades
                .iter()
                .filter(|d| d.rem_euclid(stride as i32) == 0)
                .map(|&d| (10f64.powi(d), format!("10<sup>{}</sup>", if d < 0 { format!("\u{2212}{}", -d) } else { d.to_string() })))
                .collect();
            let minor = if stride == 1 {
                ((lo.floor() as i32)..=(hi.ceil() as i32))
                    .flat_map(|d| (2..10).map(move |m| m as f64 * 10f64.powi(d)))
                    .filter(|v| *v >= vmin && *v <= vmax)
                    .collect()
            } else {
                Vec::new()
            };
            BarTicks { major, minor }
        }
    }
}

/// Room right of a colour bar: ticks, their labels, the bar's label.
fn colorbar_decor(cr: &cairo::Context, st: &Style, ticks: &BarTicks, label: &str) -> f64 {
    let fam = st.font_family.as_str();
    let yt = &st.ytick;
    let widest = ticks.major.iter().map(|t| mpl::extents(&mpl::layout(cr, &t.1, fam, yt.label_size)).0).fold(0.0, f64::max);
    let lab = if label.is_empty() { 0.0 } else { st.label_pad + mpl::extents(&mpl::layout(cr, label, fam, st.label_size)).1 };
    tick_out(yt) + if yt.labels { yt.pad + widest } else { 0.0 } + lab
}

fn draw_colorbar(cr: &cairo::Context, st: &Style, (norm, cmap): (Norm, &str), label: &str, ticks: &BarTicks, (x, y, w, h): (f64, f64, f64, f64)) {
    if w <= 0.0 || h <= 0.0 {
        return;
    }
    let fam = st.font_family.as_str();
    let yt = &st.ytick;
    // The colours, bottom (0) to top (1), one band per colour-map entry.
    let table = colormap(cmap, st);
    if let Ok(mut img) = cairo::ImageSurface::create(cairo::Format::ARgb32, 1, table.len() as i32) {
        let stride = img.stride() as usize;
        if let Ok(mut data) = img.data() {
            for (i, c) in table.iter().rev().enumerate() {
                data[i * stride..i * stride + 4].copy_from_slice(&argb(*c, 1.0).to_ne_bytes());
            }
        }
        cr.save().ok();
        cr.rectangle(x, y, w, h);
        cr.clip();
        cr.translate(x, y);
        cr.scale(w, h / table.len() as f64);
        if cr.set_source_surface(&img, 0.0, 0.0).is_ok() {
            cr.source().set_filter(cairo::Filter::Nearest);
            cr.paint().ok();
        }
        cr.restore().ok();
    }
    let at = |v: f64| norm.t(v).map(|t| y + h - t * h);
    // Ticks on the right, as the style's y ticks.
    let reach = |size: f64| match yt.direction {
        TickDir::Out => (0.0, size),
        TickDir::In => (0.0, -size),
        TickDir::InOut => (-size / 2.0, size / 2.0),
    };
    cr.set_line_cap(cairo::LineCap::Butt);
    for (values, size, width) in [
        (ticks.major.iter().map(|t| t.0).collect::<Vec<f64>>(), yt.major_size, yt.major_width),
        (ticks.minor.clone(), yt.minor_size, yt.minor_width),
    ] {
        if size <= 0.0 || width <= 0.0 {
            continue;
        }
        mpl::set_color(cr, yt.color);
        cr.set_line_width(width);
        for v in values {
            if let Some(py) = at(v) {
                let (a, b) = reach(size);
                cr.move_to(x + w + a, py);
                cr.line_to(x + w + b, py);
            }
        }
        cr.stroke().ok();
    }
    let mut widest: f64 = 0.0;
    if yt.labels {
        for (v, l) in &ticks.major {
            if let Some(py) = at(*v) {
                let (tw, _) = mpl::text(cr, l, fam, yt.label_size, yt.label_color, x + w + tick_out(yt) + yt.pad, py, Align::Start, Align::Center, false);
                widest = widest.max(tw);
            }
        }
    }
    if !label.is_empty() {
        let lx = x + w + tick_out(yt) + if yt.labels { yt.pad + widest } else { 0.0 } + st.label_pad;
        mpl::text(cr, label, fam, st.label_size, st.label_color, lx, y + h / 2.0, Align::Center, Align::Start, true);
    }
    // The outline.
    if st.axes_linewidth > 0.0 {
        mpl::set_color(cr, st.axes_edgecolor);
        cr.set_line_width(st.axes_linewidth);
        cr.rectangle(x, y, w, h);
        cr.stroke().ok();
    }
}

/// The colour map `cmap` (the style's `image.cmap` when empty;
/// viridis for a name CView does not have).
fn colormap(cmap: &str, st: &Style) -> Vec<(f64, f64, f64)> {
    let name = if cmap.is_empty() { st.cmap.as_str() } else { cmap };
    crate::rendering::mpl_cmaps::table(name).or_else(|| crate::rendering::mpl_cmaps::table("viridis")).unwrap_or_default()
}

/// Whether CView has the colour map `name` (`_r` included).
pub fn has_colormap(name: &str) -> bool {
    crate::rendering::mpl_cmaps::table(name).is_some()
}

/// A premultiplied Cairo ARGB32 pixel.
fn argb((r, g, b): (f64, f64, f64), a: f64) -> u32 {
    let q = |v: f64| ((v * a).clamp(0.0, 1.0) * 255.0).round() as u32;
    (((a.clamp(0.0, 1.0) * 255.0).round() as u32) << 24) | (q(r) << 16) | (q(g) << 8) | q(b)
}

/// Cell edges for centres `c`, as matplotlib's `shading="nearest"`:
/// halfway between neighbours, half a step beyond the ends.
fn cell_edges(c: &[f64]) -> Vec<f64> {
    match c.len() {
        0 => Vec::new(),
        1 => vec![c[0] - 0.5, c[0] + 0.5],
        n => {
            let mut e = Vec::with_capacity(n + 1);
            e.push(c[0] - (c[1] - c[0]) / 2.0);
            for k in 1..n {
                e.push((c[k - 1] + c[k]) / 2.0);
            }
            e.push(c[n - 1] + (c[n - 1] - c[n - 2]) / 2.0);
            e
        }
    }
}

/// The cell whose edges hold `v` (edges ascending), if any.
fn cell_of(edges: &[f64], v: f64) -> Option<usize> {
    if edges.len() < 2 || v < edges[0] || v > edges[edges.len() - 1] {
        return None;
    }
    let k = edges.partition_point(|e| *e <= v);
    Some(k.saturating_sub(1).min(edges.len() - 2))
}

/// Draw a heatmap into the axes frame as an image: one pixel per device
/// pixel on screen and PNG, at `savefig.dpi` in PDF and SVG (as matplotlib
/// rasterizes a mesh), each pixel the colour of the cell under its centre.
fn draw_heatmap(cr: &cairo::Context, f: &Frame, hm: &Heatmap, st: &Style) {
    let (nx, ny) = (hm.x.len(), hm.y.len());
    if nx == 0 || ny == 0 || hm.z.len() < nx * ny {
        return;
    }
    let table = colormap(&hm.cmap, st);
    if table.is_empty() {
        return;
    }
    let colors: Vec<u32> = hm
        .z
        .iter()
        .take(nx * ny)
        .map(|&v| match hm.norm.t(v) {
            Some(t) => {
                let i = ((t.clamp(0.0, 1.0) * table.len() as f64).floor() as usize).min(table.len() - 1);
                argb(table[i], 1.0)
            }
            None => 0,
        })
        .collect();
    let vector = matches!(cr.target().type_(), cairo::SurfaceType::Pdf | cairo::SurfaceType::Svg | cairo::SurfaceType::Ps | cairo::SurfaceType::Recording);
    let (dw, dh) = cr.user_to_device_distance(f.right - f.left, f.bottom - f.top).unwrap_or((f.right - f.left, f.bottom - f.top));
    let scale = if vector { st.savefig_dpi / 72.0 } else { 1.0 };
    let pw = ((dw.abs() * scale).ceil() as usize).clamp(1, 6000);
    let ph = ((dh.abs() * scale).ceil() as usize).clamp(1, 6000);
    let (ex, ey) = (cell_edges(&hm.x), cell_edges(&hm.y));
    // Edges ascending (a descending axis is read back to front).
    let lookup = |edges: &[f64], v: f64| -> Option<usize> {
        if edges.first() <= edges.last() {
            cell_of(edges, v)
        } else {
            let rev: Vec<f64> = edges.iter().rev().copied().collect();
            cell_of(&rev, v).map(|k| edges.len() - 2 - k)
        }
    };
    let cols: Vec<Option<usize>> = (0..pw).map(|i| lookup(&ex, f.x_min + (i as f64 + 0.5) / pw as f64 * (f.x_max - f.x_min))).collect();
    let rows: Vec<Option<usize>> = (0..ph).map(|j| lookup(&ey, f.y_max - (j as f64 + 0.5) / ph as f64 * (f.y_max - f.y_min))).collect();
    let Ok(mut img) = cairo::ImageSurface::create(cairo::Format::ARgb32, pw as i32, ph as i32) else { return };
    let stride = img.stride() as usize;
    if let Ok(mut data) = img.data() {
        for (j, r) in rows.iter().enumerate() {
            let Some(r) = r else { continue };
            let line = &mut data[j * stride..j * stride + 4 * pw];
            for (i, c) in cols.iter().enumerate() {
                if let Some(c) = c {
                    line[4 * i..4 * i + 4].copy_from_slice(&colors[r * nx + c].to_ne_bytes());
                }
            }
        }
    }
    cr.save().ok();
    cr.rectangle(f.left, f.top, f.right - f.left, f.bottom - f.top);
    cr.clip();
    cr.translate(f.left, f.top);
    cr.scale((f.right - f.left) / pw as f64, (f.bottom - f.top) / ph as f64);
    if cr.set_source_surface(&img, 0.0, 0.0).is_ok() {
        cr.source().set_filter(cairo::Filter::Nearest);
        cr.paint().ok();
    }
    cr.restore().ok();
}

fn draw_panel(cr: &cairo::Context, p: &Plot, st: &Style, a: Axes, hover: Option<f64>) -> Frame {
    let fam = st.font_family.as_str();
    let (xt, yt) = (&st.xtick, &st.ytick);
    let Axes { mut f, x_ticks, x_step, x_labels, y_ticks, y_step, y_labels, xtl_h, ytl_w, first, title } = a;
    let (x_min, x_max, y_min, y_max) = (f.x_min, f.x_max, f.y_min, f.y_max);
    if f.right - f.left < 10.0 || f.bottom - f.top < 10.0 {
        return f;
    }

    // --- Axes background and grid.
    mpl::set_color(cr, st.axes_facecolor);
    cr.rectangle(f.left, f.top, f.right - f.left, f.bottom - f.top);
    cr.fill().ok();
    let grid = |cr: &cairo::Context| {
        if !st.grid {
            return;
        }
        mpl::set_color(cr, st.grid_color);
        cr.set_line_width(st.grid_linewidth);
        cr.set_dash(&st.grid_dash, 0.0);
        for &t in &x_ticks {
            cr.move_to(f.x(t), f.top);
            cr.line_to(f.x(t), f.bottom);
        }
        for &t in &y_ticks {
            cr.move_to(f.left, f.y(t));
            cr.line_to(f.right, f.y(t));
        }
        cr.stroke().ok();
        cr.set_dash(&[], 0.0);
    };
    // The heatmap (zorder 1): over the grid only with `axes.axisbelow: True`.
    if st.grid_below && st.grid_under_images {
        grid(cr);
    }
    if let Some(hm) = &p.heatmap {
        draw_heatmap(cr, &f, hm, st);
    }
    if st.grid_below && !st.grid_under_images {
        grid(cr);
    }

    // --- Data, clipped to the axes.
    cr.save().ok();
    cr.rectangle(f.left, f.top, f.right - f.left, f.bottom - f.top);
    cr.clip();
    let margin = (x_max - x_min) * 0.02;
    let visible = |x: f64| x >= x_min - margin && x <= x_max + margin;
    let path = |cr: &cairo::Context, l: &Line| {
        let mut first = true;
        for (&x, &y) in l.x.iter().zip(&l.y) {
            if !y.is_finite() {
                first = true;
                continue;
            }
            if !visible(x) {
                continue;
            }
            if first {
                cr.move_to(f.x(x), f.y(y));
                first = false;
            } else {
                cr.line_to(f.x(x), f.y(y));
            }
        }
    };
    // Scatter points first: matplotlib draws collections (zorder 1) under
    // lines (zorder 2). `s` is the area in pt², no edges.
    for sc in &p.scatters {
        // Each dot composited on its own, as matplotlib draws markers, so
        // overlapping dots build up colour.
        mpl::set_color(cr, with_alpha(ink(st, sc.ink), SCATTER_ALPHA));
        let table = sc.values.as_ref().map(|v| colormap(&v.cmap, st)).unwrap_or_default();
        for (i, ((&x, &y), &s)) in sc.x.iter().zip(&sc.y).zip(&sc.size).enumerate() {
            if s <= 0.0 || !visible(x) || y < y_min || y > y_max {
                continue;
            }
            if let Some(v) = &sc.values {
                let Some(t) = v.v.get(i).and_then(|x| v.norm.t(*x)) else { continue };
                let k = ((t.clamp(0.0, 1.0) * table.len() as f64) as usize).min(table.len().saturating_sub(1));
                let Some(c) = table.get(k) else { continue };
                cr.set_source_rgb(c.0, c.1, c.2);
            }
            cr.arc(f.x(x), f.y(y), s.sqrt() / 2.0, 0.0, std::f64::consts::TAU);
            cr.fill().ok();
        }
    }
    cr.set_line_join(cairo::LineJoin::Round);
    cr.set_line_cap(if st.round_caps { cairo::LineCap::Round } else { cairo::LineCap::Square });
    for l in &p.lines {
        let color = ink(st, l.ink);
        if l.fill {
            path(cr, l);
            let xs: Vec<f64> = l.x.iter().copied().filter(|x| visible(*x)).collect();
            if let (Some(&x0), Some(&x1)) = (xs.first(), xs.last()) {
                cr.line_to(f.x(x1), f.y(0.0));
                cr.line_to(f.x(x0), f.y(0.0));
                cr.close_path();
            }
            mpl::set_color(cr, with_alpha(color, FILL_ALPHA));
            cr.fill().ok();
        }
        path(cr, l);
        mpl::set_color(cr, color);
        cr.set_line_width(st.line_width);
        if dashed(l, st) {
            cr.set_dash(&st.dashes(st.line_width), 0.0);
        }
        cr.stroke().ok();
        cr.set_dash(&[], 0.0);
    }
    let ref_lw = st.axes_linewidth.max(0.5);
    for (refs, vertical) in [(&p.hlines, false), (&p.vlines, true)] {
        for r in refs.iter() {
            if vertical && !(x_min..=x_max).contains(&r.at) || !vertical && !(y_min..=y_max).contains(&r.at) {
                continue;
            }
            cr.set_line_width(ref_lw);
            if r.dashed {
                mpl::set_color(cr, st.text_color);
                cr.set_dash(&st.dashes(ref_lw), 0.0);
            } else {
                mpl::set_color(cr, st.axes_edgecolor);
            }
            if vertical {
                cr.move_to(f.x(r.at), f.top);
                cr.line_to(f.x(r.at), f.bottom);
            } else {
                cr.move_to(f.left, f.y(r.at));
                cr.line_to(f.right, f.y(r.at));
            }
            cr.stroke().ok();
            cr.set_dash(&[], 0.0);
        }
    }
    cr.restore().ok();
    if !st.grid_below {
        grid(cr);
    }

    // --- Spines.
    if st.axes_linewidth > 0.0 {
        mpl::set_color(cr, st.axes_edgecolor);
        cr.set_line_width(st.axes_linewidth);
        cr.set_line_cap(cairo::LineCap::Square);
        let [l, b, t, r] = st.spines;
        for (on, a, z) in [
            (l, (f.left, f.top), (f.left, f.bottom)),
            (b, (f.left, f.bottom), (f.right, f.bottom)),
            (t, (f.left, f.top), (f.right, f.top)),
            (r, (f.right, f.top), (f.right, f.bottom)),
        ] {
            if on {
                cr.move_to(a.0, a.1);
                cr.line_to(z.0, z.1);
            }
        }
        cr.stroke().ok();
    }

    // --- Ticks and tick labels.
    cr.set_line_cap(cairo::LineCap::Butt);
    let span = |t: &mpl::Ticks, size: f64, outward: f64| -> (f64, f64) {
        match t.direction {
            TickDir::Out => (0.0, outward * size),
            TickDir::In => (0.0, -outward * size),
            TickDir::InOut => (-outward * size / 2.0, outward * size / 2.0),
        }
    };
    let minor = |ticks: &[f64], step: f64, lo: f64, hi: f64| -> Vec<f64> {
        let n = mpl::minor_divisions(step);
        let first = ticks.first().copied().unwrap_or(lo) - step;
        (0..((hi - first) / step * n as f64).ceil() as usize + 1)
            .map(|k| first + k as f64 * step / n as f64)
            .filter(|x| *x >= lo - 1e-9 && *x <= hi + 1e-9 && ticks.iter().all(|t| (t - x).abs() > step * 1e-6))
            .collect()
    };
    let x_minor = if xt.minor_visible && p.xticks.is_none() { minor(&x_ticks, x_step, x_min, x_max) } else { Vec::new() };
    let y_minor = if yt.minor_visible { minor(&y_ticks, y_step, y_min, y_max) } else { Vec::new() };
    for (ticks, size, width) in [(&x_ticks, xt.major_size, xt.major_width), (&x_minor, xt.minor_size, xt.minor_width)] {
        if size <= 0.0 || width <= 0.0 {
            continue;
        }
        mpl::set_color(cr, xt.color);
        cr.set_line_width(width);
        for &t in ticks.iter() {
            for (on, base, outward) in [(xt.main, f.bottom, 1.0), (xt.opposite, f.top, -1.0)] {
                if on {
                    let (a, b) = span(xt, size, outward);
                    cr.move_to(f.x(t), base + a);
                    cr.line_to(f.x(t), base + b);
                }
            }
        }
        cr.stroke().ok();
    }
    for (ticks, size, width) in [(&y_ticks, yt.major_size, yt.major_width), (&y_minor, yt.minor_size, yt.minor_width)] {
        if size <= 0.0 || width <= 0.0 {
            continue;
        }
        mpl::set_color(cr, yt.color);
        cr.set_line_width(width);
        for &t in ticks.iter() {
            for (on, base, outward) in [(yt.main, f.left, -1.0), (yt.opposite, f.right, 1.0)] {
                if on {
                    let (a, b) = span(yt, size, outward);
                    cr.move_to(base + a, f.y(t));
                    cr.line_to(base + b, f.y(t));
                }
            }
        }
        cr.stroke().ok();
    }
    if xt.labels {
        for (t, l) in x_ticks.iter().zip(&x_labels) {
            mpl::text(cr, l, fam, xt.label_size, xt.label_color, f.x(*t), f.bottom + tick_out(xt) + xt.pad, Align::Center, Align::Start, false);
        }
    }
    if yt.labels && first {
        for (t, l) in y_ticks.iter().zip(&y_labels) {
            mpl::text(cr, l, fam, yt.label_size, yt.label_color, f.left - tick_out(yt) - yt.pad, f.y(*t), Align::End, Align::Center, false);
        }
    }

    // --- Axis labels.
    let xl_y = f.bottom + tick_out(xt) + xt.pad + xtl_h + st.label_pad;
    mpl::text(cr, &p.xlabel, fam, st.label_size, st.label_color, (f.left + f.right) / 2.0, xl_y, Align::Center, Align::Start, false);
    if first {
        let yl_x = f.left - tick_out(yt) - yt.pad - ytl_w - st.label_pad;
        mpl::text(cr, &p.ylabel, fam, st.label_size, st.label_color, yl_x, (f.top + f.bottom) / 2.0, Align::Center, Align::End, true);
    }
    if !title.is_empty() {
        mpl::text(cr, &title, fam, st.title_size, st.title_color, (f.left + f.right) / 2.0, f.top - st.title_pad, Align::Center, Align::End, false);
    }

    // --- Notes, at `legend.borderaxespad` from the corner.
    let lg = &st.legend;
    let inset = lg.borderaxespad * lg.fontsize;
    let mut obstacles: Vec<(f64, f64, f64, f64)> = Vec::new();
    for (text, corner) in &p.notes {
        let t = mpl::escape(text);
        let (y, v) = match corner {
            Corner::UpperLeft => (f.top + inset, Align::Start),
            Corner::LowerLeft => (f.bottom - inset, Align::End),
        };
        let (tw, th) = mpl::text(cr, &t, fam, lg.fontsize, st.text_color, f.left + inset, y, Align::Start, v, false);
        let top = if *corner == Corner::UpperLeft { y } else { y - th };
        obstacles.push((f.left + inset, top, tw, th));
    }
    for (t, b) in placed_tags(cr, p, st, &f) {
        mpl::text(cr, &mpl::escape(&t.text), fam, st.xtick.label_size, st.text_color, f.x(t.x), f.y(t.y) - TAG_GAP, Align::Start, Align::Center, true);
        obstacles.push(b);
    }

    // --- Legend.
    let entries = legend_entries(p, st);
    if entries.len() >= 2 {
        f.legend = Some(draw_legend(cr, st, &f, p, &entries, &obstacles));
    }

    // --- Crosshair and readout.
    if let Some(x) = hover.and_then(|px| f.x_at(px)) {
        draw_readout(cr, st, &f, p, x);
    }
    f
}

/// True if segment a–b crosses the rectangle (x, y, w, h).
fn crosses(a: (f64, f64), b: (f64, f64), x: f64, y: f64, w: f64, h: f64) -> bool {
    if a.0.max(b.0) < x || a.0.min(b.0) > x + w || a.1.max(b.1) < y || a.1.min(b.1) > y + h {
        return false;
    }
    let side = |px: f64, py: f64| (b.0 - a.0) * (py - a.1) - (b.1 - a.1) * (px - a.0);
    let s = [side(x, y), side(x + w, y), side(x, y + h), side(x + w, y + h)];
    s.iter().any(|v| *v > 0.0) && s.iter().any(|v| *v < 0.0)
}

fn rounded_rect(cr: &cairo::Context, x: f64, y: f64, w: f64, h: f64, r: f64) {
    let r = r.min(w / 2.0).min(h / 2.0);
    if r <= 0.0 {
        cr.rectangle(x, y, w, h);
        return;
    }
    use std::f64::consts::{FRAC_PI_2, PI};
    cr.new_sub_path();
    cr.arc(x + w - r, y + r, r, -FRAC_PI_2, 0.0);
    cr.arc(x + w - r, y + h - r, r, 0.0, FRAC_PI_2);
    cr.arc(x + r, y + h - r, r, FRAC_PI_2, PI);
    cr.arc(x + r, y + r, r, PI, 1.5 * PI);
    cr.close_path();
}

/// A legend entry: label, colour, and its handle (a line, dashed or not,
/// or a dot for scatter points).
struct Entry {
    label: String,
    ink: Ink,
    handle: Handle,
}

#[derive(Clone, Copy, PartialEq)]
enum Handle {
    Line { dashed: bool },
    /// Marker area, pt²: matplotlib's legend shows a scatter series with
    /// one marker of the mean of its smallest and largest sizes.
    Dot { area: f64 },
}

/// Named lines, then named scatters: the order the script adds them, which
/// is matplotlib's legend order.
fn legend_entries(p: &Plot, st: &Style) -> Vec<Entry> {
    let lines = p.lines.iter().filter_map(|l| l.label.as_ref().map(|t| Entry { label: t.clone(), ink: l.ink, handle: Handle::Line { dashed: dashed(l, st) } }));
    let dots = p.scatters.iter().filter_map(|s| {
        let sizes = s.size.iter().copied().filter(|v| *v > 0.0);
        let (lo, hi) = sizes.fold((f64::INFINITY, 0.0f64), |(a, b), v| (a.min(v), b.max(v)));
        let area = if lo.is_finite() { 0.5 * (lo + hi) } else { 0.0 };
        s.label.as_ref().map(|t| Entry { label: t.clone(), ink: s.ink, handle: Handle::Dot { area } })
    });
    lines.chain(dots).collect()
}

fn draw_legend(cr: &cairo::Context, st: &Style, f: &Frame, p: &Plot, named: &[Entry], obstacles: &[(f64, f64, f64, f64)]) -> &'static str {
    let lg = &st.legend;
    let fam = st.font_family.as_str();
    let fs = lg.fontsize;
    let labels: Vec<String> = named.iter().map(|e| mpl::escape_label(&e.label)).collect();
    let text_w = labels.iter().map(|l| mpl::extents(&mpl::layout(cr, l, fam, fs)).0).fold(0.0, f64::max);
    // Rows as matplotlib lays them out: the ink height of the label and
    // "lp", at least `legend.handleheight`.
    let rows: Vec<(f64, f64)> = labels.iter().map(|l| mpl::ink_rows(&mpl::layout(cr, &format!("lp{l}"), fam, fs))).collect();
    let row_h = rows.iter().map(|r| r.1).fold(lg.handleheight * fs, f64::max);
    let pad = lg.borderpad * fs;
    let bw = 2.0 * pad + lg.handlelength * fs + lg.handletextpad * fs + text_w;
    let n = named.len() as f64;
    let bh = 2.0 * pad + n * row_h + (n - 1.0) * lg.labelspacing * fs;
    let gap = lg.borderaxespad * fs;
    let (l, r, t, b) = (f.left + gap, f.right - gap - bw, f.top + gap, f.bottom - gap - bh);
    let (cx, cy) = ((f.left + f.right - bw) / 2.0, (f.top + f.bottom - bh) / 2.0);
    // matplotlib's location codes 1–10, in its order for "best".
    let spots = [
        ("upper right", r, t),
        ("upper left", l, t),
        ("lower left", l, b),
        ("lower right", r, b),
        ("right", r, cy),
        ("center left", l, cy),
        ("center right", r, cy),
        ("lower center", cx, b),
        ("upper center", cx, t),
        ("center", cx, cy),
    ];
    let (name, bx, by) = match spots.iter().find(|s| s.0 == lg.loc) {
        Some(s) => *s,
        None => {
            // "best", as matplotlib scores it: data vertices inside the box,
            // plus one for each line that crosses it; fewest wins, ties go to
            // the first location.
            let mut lines: Vec<Vec<(f64, f64)>> = p
                .lines
                .iter()
                .map(|ln| {
                    ln.x.iter()
                        .zip(&ln.y)
                        .filter(|(x, _)| **x >= f.x_min && **x <= f.x_max)
                        .map(|(x, y)| (f.x(*x), f.y(*y)))
                        .collect()
                })
                .collect();
            lines.extend(p.hlines.iter().map(|r| vec![(f.left, f.y(r.at)), (f.right, f.y(r.at))]));
            lines.extend(p.vlines.iter().map(|r| vec![(f.x(r.at), f.top), (f.x(r.at), f.bottom)]));
            // Scatter points count as vertices (matplotlib counts offsets).
            let dots: Vec<(f64, f64)> = p
                .scatters
                .iter()
                .flat_map(|sc| sc.x.iter().zip(&sc.y).zip(&sc.size).filter(|(_, s)| **s > 0.0).map(|((x, y), _)| (f.x(*x), f.y(*y))))
                .collect();
            let score = |x: f64, y: f64| {
                let inside = |q: &(f64, f64)| q.0 >= x && q.0 <= x + bw && q.1 >= y && q.1 <= y + bh;
                let mut n = 0usize;
                for line in &lines {
                    let k = line.iter().filter(|q| inside(q)).count();
                    n += k;
                    if k > 0 || line.windows(2).any(|w| w[0].1.is_finite() && w[1].1.is_finite() && crosses(w[0], w[1], x, y, bw, bh)) {
                        n += 1;
                    }
                }
                n += dots.iter().filter(|q| inside(q)).count();
                let blocked = obstacles.iter().any(|o| x < o.0 + o.2 && x + bw > o.0 && y < o.1 + o.3 && y + bh > o.1);
                n + if blocked { 1_000_000 } else { 0 }
            };
            spots.iter().min_by_key(|s| score(s.1, s.2)).copied().unwrap_or(spots[0])
        }
    };
    if lg.frameon {
        rounded_rect(cr, bx, by, bw, bh, if lg.fancybox { 0.2 * fs } else { 0.0 });
        mpl::set_color(cr, with_alpha(lg.facecolor, lg.framealpha));
        cr.fill_preserve().ok();
        mpl::set_color(cr, with_alpha(lg.edgecolor, lg.framealpha));
        cr.set_line_width(lg.frame_linewidth);
        cr.stroke().ok();
    }
    let hx = bx + pad;
    let hl = lg.handlelength * fs;
    for (i, e) in named.iter().enumerate() {
        let y = by + pad + i as f64 * (row_h + lg.labelspacing * fs) + row_h / 2.0;
        match e.handle {
            Handle::Line { dashed } => {
                mpl::set_color(cr, ink(st, e.ink));
                cr.set_line_width(st.line_width);
                if dashed {
                    cr.set_dash(&st.dashes(st.line_width), 0.0);
                }
                cr.move_to(hx, y);
                cr.line_to(hx + hl, y);
                cr.stroke().ok();
                cr.set_dash(&[], 0.0);
            }
            Handle::Dot { area } => {
                let scale = st.legend.markerscale;
                mpl::set_color(cr, with_alpha(ink(st, e.ink), SCATTER_ALPHA));
                cr.new_sub_path();
                cr.arc(hx + hl / 2.0, y, area.sqrt() * scale / 2.0, 0.0, std::f64::consts::TAU);
                cr.fill().ok();
            }
        }
        // Ink box centred on the row, as matplotlib centres it on the handle.
        let (ink_top, ink_h) = rows[i];
        let top = y - ink_h / 2.0 - ink_top;
        mpl::text(cr, &labels[i], fam, fs, st.text_color, hx + hl + lg.handletextpad * fs, top, Align::Start, Align::Start, false);
    }
    name
}

fn draw_readout(cr: &cairo::Context, st: &Style, f: &Frame, p: &Plot, x: f64) {
    let fam = st.font_family.as_str();
    let fs = st.legend.fontsize;
    // Snap to the first line's nearest sample.
    let snap = p.lines.first().map_or(x, |l| l.x.get(nearest(&l.x, x)).copied().unwrap_or(x));
    let px = f.x(snap);
    mpl::set_color(cr, with_alpha(st.text_color, 0.5));
    cr.set_line_width(0.75);
    cr.move_to(px, f.top);
    cr.line_to(px, f.bottom);
    cr.stroke().ok();
    let x_text = format!("{snap:.3}").replacen('-', "\u{2212}", 1);
    // "E − E<sub>F</sub> (eV)" reads "E − E<sub>F</sub> = 0.125 eV".
    let (axis, unit) = match p.xlabel.rsplit_once(" (") {
        Some((a, u)) if u.ends_with(')') => (a, format!(" {}", &u[..u.len() - 1])),
        _ => (p.xlabel.as_str(), String::new()),
    };
    let mut rows: Vec<(String, Option<Rgba>)> = vec![(format!("{axis} = {x_text}{unit}"), None)];
    for l in &p.lines {
        let Some(name) = &l.readout else { continue };
        if l.x.is_empty() {
            continue;
        }
        let v = l.y[nearest(&l.x, snap)] * if l.mirrored { -1.0 } else { 1.0 };
        rows.push((format!("{}  {:.3}", mpl::escape_label(name), v), Some(ink(st, l.ink))));
    }
    let sizes: Vec<(f64, f64, f64)> = rows.iter().map(|r| mpl::extents(&mpl::layout(cr, &r.0, fam, fs))).collect();
    let row_h = sizes.iter().map(|s| s.1).fold(fs, f64::max);
    let pad = 0.4 * fs;
    let sw = 0.8 * fs;
    let bw = 2.0 * pad + sw + pad + sizes.iter().map(|s| s.0).fold(0.0, f64::max);
    let bh = 2.0 * pad + row_h * rows.len() as f64;
    let bx = if px + 8.0 + bw < f.right { px + 8.0 } else { (px - 8.0 - bw).max(f.left) };
    let by = f.top + 4.0;
    rounded_rect(cr, bx, by, bw, bh, 0.2 * fs);
    mpl::set_color(cr, with_alpha(st.axes_facecolor, 0.92));
    cr.fill_preserve().ok();
    mpl::set_color(cr, with_alpha(st.text_color, 0.3));
    cr.set_line_width(0.5);
    cr.stroke().ok();
    for (i, (text, color)) in rows.iter().enumerate() {
        let y = by + pad + row_h * (i as f64 + 0.5);
        if let Some(c) = color {
            mpl::set_color(cr, *c);
            cr.rectangle(bx + pad, y - sw / 2.0, sw, sw);
            cr.fill().ok();
        }
        mpl::text(cr, text, fam, fs, st.text_color, bx + pad + sw + pad, y, Align::Start, Align::Center, false);
    }
}

/// Write the figure as PDF, SVG or PNG (by extension), at the style's
/// `figure.figsize`; PNG at `savefig.dpi`, recorded in the file.
pub fn save(path: &std::path::Path, p: &Plot, st: &Style) -> Result<(), String> {
    save_row(path, std::slice::from_ref(p), &[], st)
}

/// `save` for a row of panels (`draw_row`).
pub fn save_row(path: &std::path::Path, panels: &[Plot], titles: &[String], st: &Style) -> Result<(), String> {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_lowercase();
    let (w, h) = st.size_pt();
    match ext.as_str() {
        "pdf" => {
            let s = cairo::PdfSurface::new(w, h, path).map_err(|e| e.to_string())?;
            let cr = cairo::Context::new(&s).map_err(|e| e.to_string())?;
            draw_row(&cr, panels, titles, st, None);
            s.finish();
        }
        "svg" => {
            let s = cairo::SvgSurface::new(w, h, Some(path)).map_err(|e| e.to_string())?;
            let cr = cairo::Context::new(&s).map_err(|e| e.to_string())?;
            draw_row(&cr, panels, titles, st, None);
            s.finish();
        }
        "png" => {
            let k = st.savefig_dpi / 72.0;
            let s = cairo::ImageSurface::create(cairo::Format::ARgb32, (k * w).round() as i32, (k * h).round() as i32)
                .map_err(|e| e.to_string())?;
            let cr = cairo::Context::new(&s).map_err(|e| e.to_string())?;
            cr.scale(k, k);
            draw_row(&cr, panels, titles, st, None);
            drop(cr);
            let mut png = Vec::new();
            s.write_to_png(&mut png).map_err(|e| e.to_string())?;
            let png = crate::rendering::figure::png_with_dpi(&png, st.savefig_dpi).unwrap_or(png);
            std::fs::write(path, png).map_err(|e| e.to_string())?;
        }
        other => return Err(format!("unknown figure type '.{other}' (use .pdf, .svg or .png)")),
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// matplotlib script export
// ---------------------------------------------------------------------------

/// A Python string literal.
fn py(s: &str) -> String {
    format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
}

/// A label for matplotlib: `<sub>X</sub>` becomes mathtext `$_\mathrm{X}$`,
/// and a literal `$` is escaped.
fn mathtext(rich: &str) -> String {
    let mut out = String::new();
    let mut rest = rich;
    let plain = |s: &str| s.replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&").replace('$', "\\$");
    loop {
        let next = ["<sub>", "<sup>"].iter().filter_map(|t| rest.find(t).map(|i| (i, *t))).min();
        let Some((a, tag)) = next else { break };
        out.push_str(&plain(&rest[..a]));
        let after = &rest[a + 5..];
        let (close, mark) = if tag == "<sub>" { ("</sub>", '_') } else { ("</sup>", '^') };
        let b = after.find(close).unwrap_or(after.len());
        out.push_str(&format!("${mark}\\mathrm{{{}}}$", plain(&after[..b])));
        rest = after.get(b + 6..).unwrap_or("");
    }
    out.push_str(&plain(rest));
    out
}

/// A float as Python source.
fn pyf(v: f64) -> String {
    let s = format!("{v}");
    if s.contains(['.', 'e', 'E', 'n', 'i']) {
        s
    } else {
        format!("{s}.0")
    }
}

/// A matplotlib script and the data files it reads.
pub struct Script {
    pub py: String,
    /// (suffix, content): written as `<stem><suffix>` beside the script.
    pub files: Vec<(String, String)>,
}

impl Script {
    /// Write the script at `path` (`.py`) and its data files beside it.
    pub fn write(&self, path: &std::path::Path) -> std::io::Result<Vec<std::path::PathBuf>> {
        let path = path.with_extension("py");
        std::fs::write(&path, &self.py)?;
        let mut written = vec![path.clone()];
        let stem = path.with_extension("");
        for (suffix, content) in &self.files {
            let p = std::path::PathBuf::from(format!("{}{}", stem.display(), suffix));
            std::fs::write(&p, content)?;
            written.push(p);
        }
        Ok(written)
    }
}

fn color_py(i: Ink) -> String {
    match i {
        Ink::Cycle(k) => py(&format!("C{k}")),
        Ink::Text => "plt.rcParams[\"text.color\"]".to_string(),
    }
}

/// The plot as a matplotlib script plus its data. The script reads
/// `<stem>.csv` (lines: x columns, then one column per line, NaN where a
/// line breaks) and `<stem>.scatter.csv` (points: series, x, y, s) beside
/// it, applies the same style with `plt.style.use` and draws the same
/// figure with CView's limits and legend place. It sets no figure size
/// (that is the style's) and saves `<stem>.pdf` beside itself.
pub fn script(p: &Plot, st: &Style, style_spec: &str) -> Script {
    script_row(std::slice::from_ref(p), &[], st, style_spec)
}

/// `script` for a row of panels (`draw_row`): `plt.subplots(1, n,
/// sharey=True)`, each panel's code under `ax = axs[i]`, all panels' data
/// in one pair of files.
pub fn script_row(panels: &[Plot], titles: &[String], st: &Style, style_spec: &str) -> Script {
    let lines: Vec<(usize, &Line)> = panels.iter().enumerate().flat_map(|(i, p)| p.lines.iter().map(move |l| (i, l))).collect();
    // Columns: one x column per distinct x array, then each line's data.
    let mut xs: Vec<Rc<Vec<f64>>> = Vec::new();
    let x_col: Vec<usize> = lines
        .iter()
        .map(|(_, l)| match xs.iter().position(|x| Rc::ptr_eq(x, &l.x) || **x == *l.x) {
            Some(k) => k,
            None => {
                xs.push(l.x.clone());
                xs.len() - 1
            }
        })
        .collect();
    let mut header: Vec<String> = (0..xs.len()).map(|k| format!("x{k}")).collect();
    header.extend(lines.iter().enumerate().map(|(i, (_, l))| {
        let name = l.readout.clone().or_else(|| l.label.clone()).unwrap_or_else(|| format!("line{i}"));
        crate::model::orbital::plain(&name).replace([',', '\n'], " ")
    }));
    let rows = xs.iter().map(|x| x.len()).chain(lines.iter().map(|(_, l)| l.y.len())).max().unwrap_or(0);
    let num = |v: f64| if v.is_finite() { format!("{v:.8e}") } else { "nan".into() };
    let mut csv = header.join(",");
    csv.push('\n');
    for r in 0..rows {
        let mut row: Vec<String> = xs.iter().map(|x| x.get(r).map_or("nan".into(), |v| num(*v))).collect();
        for (_, l) in &lines {
            let sign = if l.mirrored { -1.0 } else { 1.0 };
            row.push(l.y.get(r).map_or("nan".into(), |v| num(sign * v)));
        }
        csv.push_str(&row.join(","));
        csv.push('\n');
    }
    let mut files = if lines.is_empty() { Vec::new() } else { vec![(".csv".to_string(), csv)] };
    let scatters: Vec<(usize, &Scatter)> = panels.iter().enumerate().flat_map(|(i, p)| p.scatters.iter().map(move |sc| (i, sc))).collect();
    if !scatters.is_empty() {
        let valued = scatters.iter().any(|(_, s)| s.values.is_some());
        let mut sc = String::from(if valued { "series,x,y,s,value\n" } else { "series,x,y,s\n" });
        for (i, (_, set)) in scatters.iter().enumerate() {
            for (j, ((x, y), size)) in set.x.iter().zip(&set.y).zip(&set.size).enumerate() {
                if *size > 0.0 {
                    let value = set.values.as_ref().and_then(|v| v.v.get(j)).copied().unwrap_or(f64::NAN);
                    let value = if valued { format!(",{}", num(value)) } else { String::new() };
                    sc.push_str(&format!("{i},{:.6e},{:.6e},{:.4e}{value}\n", x, y, size));
                }
            }
        }
        files.push((".scatter.csv".to_string(), sc));
    }
    // Heatmaps: one file each, x centres in the first row, y in the first
    // column.
    let maps: Vec<(usize, &Heatmap)> = panels.iter().enumerate().filter_map(|(i, p)| Some((i, p.heatmap.as_ref()?))).collect();
    let map_suffix = |i: usize| if maps.len() == 1 { ".map.csv".to_string() } else { format!(".map{i}.csv") };
    for (i, hm) in &maps {
        let mut m = String::from("nan");
        for x in &hm.x {
            m.push_str(&format!(",{}", num(*x)));
        }
        m.push('\n');
        for (r, y) in hm.y.iter().enumerate() {
            m.push_str(&num(*y));
            for c in 0..hm.x.len() {
                m.push_str(&format!(",{}", hm.z.get(r * hm.x.len() + c).map_or("nan".into(), |v| num(*v))));
            }
            m.push('\n');
        }
        files.push((map_suffix(*i), m));
    }

    // Where CView put each legend (loc "best" resolved), so matplotlib,
    // whose own search ignores the notes, puts it in the same place.
    // Likewise the tags CView had room for.
    let (mut chosen, mut tags): (Vec<Option<&'static str>>, Vec<Vec<&Tag>>) = Default::default();
    if st.legend.loc == "best" || panels.iter().any(|p| !p.tags.is_empty()) {
        let surface = cairo::RecordingSurface::create(cairo::Content::ColorAlpha, None).ok();
        if let Some(cr) = surface.and_then(|s| cairo::Context::new(&s).ok()) {
            let frames = draw_row(&cr, panels, titles, st, None);
            tags = panels.iter().zip(&frames).map(|(p, f)| placed_tags(&cr, p, st, f).into_iter().map(|t| t.0).collect()).collect();
            if st.legend.loc == "best" {
                chosen = frames.iter().map(|f| f.legend).collect();
            }
        }
    }

    let styles = mpl::matplotlib_names(style_spec);
    let needs_scienceplots = styles.iter().any(|s| s == "science" || s == "nature");
    let n = panels.len();
    let mut s = String::from("# Written by CView. Draws the same figure as CView, with matplotlib.\n");
    for line in panels.iter().flat_map(|p| p.provenance.iter()).fold(Vec::<&String>::new(), |mut v, l| {
        if !v.contains(&l) {
            v.push(l);
        }
        v
    }) {
        s.push_str(&format!("# {line}\n"));
    }
    let valued = scatters.iter().any(|(_, s)| s.values.is_some());
    let mut data: Vec<&str> = Vec::new();
    if !lines.is_empty() {
        data.push(".csv: one column per line, the file's own values; NaN breaks a line");
    }
    if !scatters.is_empty() {
        data.push(if valued {
            ".scatter.csv: series, x, y, marker area s in pt\u{b2}, value shown as colour"
        } else {
            ".scatter.csv: series, x, y, marker area s in pt\u{b2}"
        });
    }
    if !maps.is_empty() {
        data.push(".map*.csv: x in the first row, y in the first column, the values on the grid");
    }
    s.push_str("# Data, beside this script:");
    for d in data {
        s.push_str(&format!("\n#   {d}"));
    }
    s.push_str("\n\n");
    s.push_str("from pathlib import Path\n\nimport matplotlib.pyplot as plt\nimport numpy as np\n");
    if panels.iter().any(|p| p.xticks.is_some()) {
        s.push_str("from matplotlib.ticker import NullLocator\n");
    }
    if !maps.is_empty() || valued {
        s.push_str("from matplotlib.colors import LogNorm, Normalize\n");
    }
    if needs_scienceplots {
        s.push_str("import scienceplots  # noqa: F401  (pip install SciencePlots; registers 'science', 'nature')\n");
    }
    s.push_str(&format!("\nplt.style.use([{}])\n", styles.iter().map(|x| py(x)).collect::<Vec<_>>().join(", ")));
    if needs_scienceplots {
        s.push_str("plt.rcParams[\"text.usetex\"] = False  # as CView draws it; remove to typeset with LaTeX\n");
    }
    s.push_str("\nhere = Path(__file__).resolve()\n");
    if !lines.is_empty() {
        s.push_str("data = np.genfromtxt(here.with_suffix(\".csv\"), delimiter=\",\", skip_header=1, ndmin=2)\n");
    }
    if !scatters.is_empty() {
        s.push_str("points = np.genfromtxt(here.with_name(here.stem + \".scatter.csv\"), delimiter=\",\", skip_header=1, ndmin=2)\n");
    }
    if n <= 1 {
        s.push_str("\nfig, ax = plt.subplots()\n");
    } else {
        s.push_str(&format!("\nfig, axs = plt.subplots(1, {n}, sharey=True)\n"));
    }
    let (y0, y1) = panels.iter().map(|p| y_limits(p, st)).fold((f64::INFINITY, f64::NEG_INFINITY), |a, b| (a.0.min(b.0), a.1.max(b.1)));
    for (pi, p) in panels.iter().enumerate() {
        if n > 1 {
            s.push_str(&format!("\nax = axs[{pi}]\n"));
        }
        if let Some((_, hm)) = maps.iter().find(|(i, _)| *i == pi) {
            let norm = match hm.norm {
                Norm::Linear { vmin, vmax } => format!("Normalize(vmin={}, vmax={})", pyf(vmin), pyf(vmax)),
                Norm::Log { vmin, vmax } => format!("LogNorm(vmin={}, vmax={})", pyf(vmin), pyf(vmax)),
            };
            let cmap = if hm.cmap.is_empty() { String::new() } else { format!(", cmap={}", py(&hm.cmap)) };
            s.push_str(&format!(
                "grid = np.genfromtxt(here.with_name(here.stem + {}), delimiter=\",\")\n\
                 mesh = ax.pcolormesh(grid[0, 1:], grid[1:, 0], grid[1:, 1:], shading=\"nearest\", norm={norm}{cmap}, rasterized=True)\n",
                py(&map_suffix(pi))
            ));
        }
        // Lines, consecutive unnamed ones of one look in one call
        // (`ax.plot(x, Y)` draws each column of Y).
        let idx: Vec<usize> = (0..lines.len()).filter(|&g| lines[g].0 == pi).collect();
        let same = |ga: usize, gb: usize| {
            let (a, b) = (lines[ga].1, lines[gb].1);
            x_col[ga] == x_col[gb] && a.ink == b.ink && a.dashed == b.dashed && !a.fill && !b.fill && a.mirrored == b.mirrored && b.label.is_none()
        };
        let mut i = 0;
        while i < idx.len() {
            let g = idx[i];
            let l = lines[g].1;
            let x = format!("data[:, {}]", x_col[g]);
            let col = xs.len() + g;
            let neg = if l.mirrored { "-" } else { "" };
            let color = color_py(l.ink);
            let ls = if dashed(l, st) { ", ls=\"--\"" } else { "" };
            if l.fill {
                s.push_str(&format!("ax.fill_between({x}, {neg}data[:, {col}], color={color}, alpha={}, lw=0)\n", pyf(FILL_ALPHA)));
            }
            let label = l.label.as_deref().map_or(String::new(), |t| format!(", label={}", py(&mathtext(&mpl::escape_label(t)))));
            s.push_str(&format!("ax.plot({x}, {neg}data[:, {col}], color={color}{ls}{label})\n"));
            let mut j = i + 1;
            while j < idx.len() && idx[j] == idx[j - 1] + 1 && same(g, idx[j]) {
                j += 1;
            }
            match j - (i + 1) {
                0 => {}
                1 => s.push_str(&format!("ax.plot({x}, {neg}data[:, {}], color={color}{ls})\n", col + 1)),
                k => s.push_str(&format!("ax.plot({x}, {neg}data[:, {}:{}], color={color}{ls})\n", col + 1, col + 1 + k)),
            }
            i = j;
        }
        for (si, (_, sc)) in scatters.iter().enumerate().filter(|(_, (pj, _))| *pj == pi) {
            if let Some(v) = &sc.values {
                let (class, (lo, hi)) = (if matches!(v.norm, Norm::Log { .. }) { "LogNorm" } else { "Normalize" }, v.norm.range());
                let cmap = if v.cmap.is_empty() { String::new() } else { format!(", cmap={}", py(&v.cmap)) };
                s.push_str(&format!(
                    "m = points[:, 0] == {si}\ndots = ax.scatter(points[m, 1], points[m, 2], s=points[m, 3], c=points[m, 4]{cmap}, \
                     norm={class}(vmin={}, vmax={}), lw=0)\n",
                    pyf(lo),
                    pyf(hi)
                ));
                continue;
            }
            let label = sc.label.as_deref().map_or(String::new(), |t| format!(", label={}", py(&mathtext(&mpl::escape_label(t)))));
            s.push_str(&format!(
                "m = points[:, 0] == {si}\nax.scatter(points[m, 1], points[m, 2], s=points[m, 3], color={}, alpha={}, lw=0{label})\n",
                color_py(sc.ink),
                pyf(SCATTER_ALPHA)
            ));
        }
        let ref_lw = "max(plt.rcParams[\"axes.linewidth\"], 0.5)";
        for (refs, f) in [(&p.hlines, "axhline"), (&p.vlines, "axvline")] {
            for r in refs.iter() {
                if r.dashed {
                    s.push_str(&format!("ax.{f}({}, color=plt.rcParams[\"text.color\"], ls=\"--\", lw={ref_lw})\n", pyf(r.at)));
                } else {
                    s.push_str(&format!("ax.{f}({}, color=plt.rcParams[\"axes.edgecolor\"], lw={ref_lw})\n", pyf(r.at)));
                }
            }
        }
        for (text, corner) in &p.notes {
            // At legend.borderaxespad from the corner, as CView places it
            // ("offset fontsize" needs matplotlib 3.8 or later).
            let (y, dy, va) = match corner {
                Corner::UpperLeft => ("1", "-pad", "top"),
                Corner::LowerLeft => ("0", "pad", "bottom"),
            };
            s.push_str(&format!(
                "pad = plt.rcParams[\"legend.borderaxespad\"]\n\
                 ax.annotate({}, (0, {y}), xycoords=\"axes fraction\", xytext=(pad, {dy}), textcoords=\"offset fontsize\",\n\
                 \x20           va=\"{va}\", fontsize=plt.rcParams[\"legend.fontsize\"])\n",
                py(&mathtext(&mpl::escape(text))),
            ));
        }
        for t in tags.get(pi).into_iter().flatten() {
            s.push_str(&format!(
                "ax.annotate({}, ({}, {}), xytext=(0, {TAG_GAP}), textcoords=\"offset points\", rotation=90,\n\
                 \x20           ha=\"center\", va=\"bottom\", fontsize=plt.rcParams[\"xtick.labelsize\"])\n",
                py(&mathtext(&mpl::escape(&t.text))),
                pyf(t.x),
                pyf(t.y)
            ));
        }
        s.push_str(&format!("ax.set_xlim({}, {})\n", pyf(p.xlim.0), pyf(p.xlim.1)));
        if pi == 0 {
            s.push_str(&format!("ax.set_ylim({}, {})\n", pyf(y0), pyf(y1)));
        }
        if let Some(ticks) = &p.xticks {
            s.push_str(&format!(
                "ax.set_xticks([{}], [{}])\nax.xaxis.set_minor_locator(NullLocator())\n",
                ticks.iter().map(|t| pyf(t.0)).collect::<Vec<_>>().join(", "),
                ticks.iter().map(|t| py(&mathtext(&mpl::escape(&t.1)))).collect::<Vec<_>>().join(", ")
            ));
        }
        if !p.xlabel.is_empty() {
            s.push_str(&format!("ax.set_xlabel({})\n", py(&mathtext(&p.xlabel))));
        }
        if p.aspect_equal {
            s.push_str("ax.set_aspect(\"equal\")\n");
        }
        if pi == 0 {
            s.push_str(&format!("ax.set_ylabel({})\n", py(&mathtext(&p.ylabel))));
        }
        if let Some(t) = titles.get(pi).filter(|t| !t.is_empty()) {
            s.push_str(&format!("ax.set_title({})\n", py(&mathtext(t))));
        }
        if legend_entries(p, st).len() >= 2 {
            match chosen.get(pi).copied().flatten() {
                Some(loc) => s.push_str(&format!("ax.legend(loc={})\n", py(loc))),
                None => s.push_str("ax.legend()\n"),
            }
        }
    }
    if let Some((p, label)) = panels.iter().find_map(|p| Some((p, p.colorbar.as_ref().filter(|_| mapped(p).is_some())?))) {
        let mesh = if p.heatmap.is_some() { "mesh" } else { "dots" };
        let parents = if n <= 1 { "ax" } else { "axs" };
        s.push_str(&format!("fig.colorbar({mesh}, ax={parents}, label={})\n", py(&mathtext(label))));
    }
    s.push_str("\nfig.savefig(here.with_suffix(\".pdf\"))\n");
    Script { py: s, files }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Plot {
        let x = Rc::new((0..50).map(|k| -5.0 + 0.2 * k as f64).collect::<Vec<f64>>());
        let bump = |c: f64| x.iter().map(|v| (-(v - c) * (v - c)).exp()).collect::<Vec<f64>>();
        Plot {
            xlabel: "E \u{2212} E<sub>F</sub> (eV)".into(),
            ylabel: "DOS (states/eV)".into(),
            xlim: (-4.0, 4.0),
            ylim: None,
            lines: vec![
                Line { x: x.clone(), y: bump(0.0), ink: Ink::Text, label: Some("Total".into()), readout: Some("Total \u{2191}".into()), fill: true, mirrored: false, dashed: false },
                Line {
                    x: x.clone(),
                    y: bump(1.0).iter().map(|v| -v).collect(),
                    ink: Ink::Text,
                    label: None,
                    readout: Some("Total \u{2193}".into()),
                    fill: true,
                    mirrored: true,
                    dashed: false,
                },
                Line { x: x.clone(), y: bump(-1.0), ink: Ink::Cycle(0), label: Some("Fe".into()), readout: Some("Fe".into()), fill: false, mirrored: false, dashed: false },
            ],
            scatters: Vec::new(),
            hlines: vec![RefLine { at: 0.0, dashed: false }],
            vlines: vec![RefLine { at: 0.0, dashed: true }],
            xticks: None,
            notes: vec![("Spin \u{2191}".into(), Corner::UpperLeft)],
            provenance: vec!["test".into()],
            ..Default::default()
        }
    }

    #[test]
    fn draws_in_every_builtin_style_and_saves() {
        let p = sample();
        let s = cairo::ImageSurface::create(cairo::Format::ARgb32, 600, 400).unwrap();
        let cr = cairo::Context::new(&s).unwrap();
        for spec in ["default", "seaborn-v0_8", "science", "science, nature"] {
            let (st, _) = Style::from_spec(spec);
            let f = draw(&cr, &p, &st, Some(150.0));
            assert!(f.x_at((f.left + f.right) / 2.0).is_some(), "{spec}");
            assert!(f.x_at(0.5).is_none(), "{spec}");
            assert!(f.left > 0.0 && f.right <= st.size_pt().0 && f.bottom <= st.size_pt().1, "{spec}");
        }
        let dir = std::env::temp_dir().join(format!("cview-plot-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for ext in ["pdf", "svg", "png"] {
            let path = dir.join(format!("p.{ext}"));
            save(&path, &p, &Style::default()).unwrap();
            assert!(std::fs::metadata(&path).unwrap().len() > 100);
        }
    }

    #[test]
    fn autoscale_counts_fills_and_the_visible_range() {
        let p = sample();
        let (lo, hi) = y_limits(&p, &Style::default());
        assert!(lo < -0.9 && hi > 0.99 && hi < 1.2);
    }

    #[test]
    fn script_uses_the_style_and_no_figsize() {
        let p = sample();
        let (st, _) = Style::from_spec("science, nature");
        let out = script(&p, &st, "science, nature");
        let (py_src, csv) = (out.py.clone(), out.files[0].1.clone());
        assert!(py_src.contains("plt.style.use([\"science\", \"nature\"])"));
        assert!(py_src.contains("import scienceplots"));
        assert!(!py_src.contains("figsize"));
        assert!(py_src.contains("-data[:, 2]"), "mirrored channel plotted negated");
        assert!(py_src.contains("color=\"C0\", label=\"Fe\""));
        assert!(py_src.contains("E \u{2212} E$_\\\\mathrm{F}$ (eV)"));
        assert!(py_src.contains("ax.legend(loc=\""), "best resolved to CView's choice");
        let first = csv.lines().nth(1).unwrap();
        assert_eq!(csv.lines().next().unwrap(), "x0,Total \u{2191},Total \u{2193},Fe");
        // The mirrored channel is stored with the data's own (positive) sign.
        assert!(!first.split(',').nth(2).unwrap().starts_with('-'));
        let plain = script(&p, &Style::default(), "default").py;
        assert!(!plain.contains("scienceplots"));
    }

    #[test]
    fn band_like_plot_breaks_groups_ticks_and_dots() {
        let x = Rc::new(vec![0.0, 1.0, 1.0, 2.0]);
        let band = |e: f64| vec![e, e + 0.5, f64::NAN, e];
        let mut lines = vec![Line { label: Some("Spin up".into()), ..Line::plain(x.clone(), band(-1.0), Ink::Cycle(0)) }];
        lines.extend((0..3).map(|b| Line::plain(x.clone(), band(b as f64), Ink::Cycle(0))));
        let p = Plot {
            xlabel: String::new(),
            ylabel: "E (eV)".into(),
            xlim: (0.0, 2.0),
            ylim: Some((-2.0, 3.0)),
            lines,
            scatters: vec![
                Scatter { x: vec![0.0, 1.0], y: vec![-1.0, -0.5], size: vec![10.0, 0.0], ink: Ink::Cycle(2), label: Some("Ti d<sub>xy</sub>".into()), values: None },
            ],
            hlines: vec![RefLine { at: 0.0, dashed: true }],
            vlines: vec![RefLine { at: 1.0, dashed: false }],
            xticks: Some(vec![(0.0, "\u{0393}".into()), (1.0, "M|K".into()), (2.0, "\u{0393}".into())]),
            notes: Vec::new(),
            provenance: Vec::new(),
            ..Default::default()
        };
        let surface = cairo::ImageSurface::create(cairo::Format::ARgb32, 500, 400).unwrap();
        let cr = cairo::Context::new(&surface).unwrap();
        let f = draw(&cr, &p, &Style::default(), None);
        assert!(f.legend.is_some(), "a line and a scatter series make a legend");
        let out = script(&p, &Style::default(), "default");
        // The three unnamed bands after the named one go in one call.
        assert!(out.py.contains("ax.plot(data[:, 0], data[:, 2:5], color=\"C0\")"), "{}", out.py);
        assert!(out.py.contains("ax.set_xticks([0.0, 1.0, 2.0], [\"\u{0393}\", \"M|K\", \"\u{0393}\"])"));
        assert!(out.py.contains("NullLocator()") && !out.py.contains("set_xlabel"));
        assert!(out.py.contains("ax.axhline(0.0, color=plt.rcParams[\"text.color\"], ls=\"--\""));
        assert!(out.py.contains("ax.scatter(points[m, 1], points[m, 2], s=points[m, 3], color=\"C2\""));
        assert!(out.py.contains("label=\"Ti d$_\\\\mathrm{xy}$\""), "{}", out.py);
        assert_eq!(out.files.len(), 2);
        assert_eq!(out.files[1].1.lines().count(), 2, "header and the one point with s > 0");
        assert!(out.files[0].1.lines().nth(3).unwrap().contains("nan"), "the break is a NaN row");
    }

    #[test]
    fn a_second_round_of_colours_is_dashed() {
        let x = Rc::new(vec![0.0, 1.0]);
        let line = |i: usize| Line { label: Some(format!("l{i}")), ..Line::plain(x.clone(), vec![i as f64; 2], Ink::Cycle(i)) };
        let p = Plot { xlim: (0.0, 1.0), lines: vec![line(0), line(9), line(10)], ..Default::default() };
        // matplotlib's default cycle has ten colours.
        let py = script(&p, &Style::default(), "default").py;
        assert!(py.contains("color=\"C10\", ls=\"--\"") && py.matches("ls=\"--\"").count() == 1, "{py}");
    }

    #[test]
    fn points_coloured_by_value_get_the_colour_bar() {
        let p = Plot {
            xlim: (0.0, 2.0),
            ylim: Some((-1.0, 1.0)),
            scatters: vec![Scatter {
                x: vec![0.5, 1.5],
                y: vec![0.0, 0.0],
                size: vec![400.0; 2],
                ink: Ink::Text,
                label: None,
                values: Some(PointValues { v: vec![-1.0, 1.0], norm: Norm::Linear { vmin: -1.0, vmax: 1.0 }, cmap: "RdBu_r".into() }),
            }],
            colorbar: Some("\u{3c3}<sub>z</sub>".into()),
            ..Default::default()
        };
        let mut surface = cairo::ImageSurface::create(cairo::Format::ARgb32, 460, 345).unwrap();
        let f = {
            let cr = cairo::Context::new(&surface).unwrap();
            draw(&cr, &p, &Style::default(), None)
        };
        assert!(f.right < 0.8 * 460.0, "the axes make room for the bar");
        let (x, y) = ((f.left + 0.25 * (f.right - f.left)) as usize, ((f.top + f.bottom) / 2.0) as usize);
        let x2 = (f.left + 0.75 * (f.right - f.left)) as usize;
        let stride = surface.stride() as usize;
        let d = surface.data().unwrap();
        let px = |x: usize| (d[y * stride + 4 * x + 2], d[y * stride + 4 * x]);
        // RdBu_r: −1 is its dark blue, +1 its dark red (red, blue bytes).
        assert!(px(x).1 > 80 && px(x).0 < 20, "{:?}", px(x));
        assert!(px(x2).0 > 90 && px(x2).1 < 40, "{:?}", px(x2));
        let out = script(&p, &Style::default(), "default");
        assert!(out.py.contains("c=points[m, 4], cmap=\"RdBu_r\", norm=Normalize(vmin=-1.0, vmax=1.0), lw=0)"), "{}", out.py);
        assert!(out.py.contains("fig.colorbar(dots, ax=ax, label="));
        assert!(out.files.iter().any(|f| f.1.starts_with("series,x,y,s,value\n")));
    }
}
