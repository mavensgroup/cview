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
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Ink {
    Cycle(usize),
    #[default]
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
    /// Width in units of the style's `lines.linewidth`: below 1 for a line
    /// that stands behind others (a total, the bands under fat bands).
    pub width: f64,
}

impl Line {
    /// A plain solid line, unnamed.
    pub fn plain(x: Rc<Vec<f64>>, y: Vec<f64>, ink: Ink) -> Line {
        Line { x, y, ink, label: None, readout: None, fill: false, mirrored: false, dashed: false, width: 1.0 }
    }
}

/// Bands drawn as ribbons of varying width (fat bands), under the lines:
/// one band after another, a NaN in `x` between them.
#[derive(Clone, Debug, Default)]
pub struct Ribbon {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Width at each point, pt.
    pub width: Vec<f64>,
    pub ink: Ink,
    pub label: Option<String>,
    /// Colour by a value instead; the plot's `colorbar` then belongs to it.
    pub values: Option<PointValues>,
}

#[derive(Clone, Debug)]
pub struct PointValues {
    pub v: Vec<f64>,
    pub norm: Norm,
    /// As `Heatmap::cmap`.
    pub cmap: String,
}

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

impl Default for Norm {
    fn default() -> Norm {
        Norm::Linear { vmin: 0.0, vmax: 1.0 }
    }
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
#[derive(Clone, Debug, Default)]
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
    /// Interpolated between the centres instead of in flat cells
    /// (`imshow(..., interpolation="bilinear")`; the centres must be evenly
    /// spaced).
    pub smooth: bool,
    /// Values lie below / above the scale's ends: the colour bar gets a
    /// pointed end there (`extend=`).
    pub extend: (bool, bool),
    /// Not drawn: only the values its contours are of.
    pub hidden: bool,
}

/// Contour lines of the heatmap's values (`ax.contour`).
#[derive(Clone, Debug, Default)]
pub struct Contours {
    pub levels: Vec<ContourLevel>,
    /// Line width, pt.
    pub width: f64,
    /// Write the levels' values on the lines (`ax.clabel`).
    pub labels: bool,
}

#[derive(Clone, Debug)]
pub struct ContourLevel {
    pub value: f64,
    pub label: String,
    pub color: (f64, f64, f64),
    pub dashed: bool,
    /// The lines, in data coordinates.
    pub paths: Vec<Vec<(f64, f64)>>,
}

/// An atom in a map: a dot with its name beside it.
#[derive(Clone, Debug)]
pub struct AtomMark {
    pub x: f64,
    pub y: f64,
    pub color: (f64, f64, f64),
    /// Empty: no name.
    pub label: String,
    /// Off the plane shown: an open ring.
    pub open: bool,
}

/// Diameter of an atom's dot, pt: in proportion to its name.
fn atom_size(st: &Style) -> f64 {
    0.7 * st.xtick.label_size
}

/// Gap between a dot and its name, pt.
const ATOM_GAP: f64 = 2.5;
/// The share of a name that may cover other names or dots.
const NAME_COVER: f64 = 0.1;
/// Its edge, and the rim around the edge and the name.
const ATOM_EDGE: f64 = 0.8;
const HALO: f64 = 2.0;
/// Width of a bond, pt.
const BOND: f64 = 1.2;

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
    /// Axis labels; `<sub>…</sub>` marks subscripts, `<i>…</i>` the symbols of
    /// quantities (see `mpl_style::layout`).
    pub xlabel: String,
    pub ylabel: String,
    pub xlim: (f64, f64),
    /// Fixed y limits; None autoscales to the data inside `xlim`.
    pub ylim: Option<(f64, f64)>,
    /// Lines; a NaN in `y` breaks the line there.
    pub lines: Vec<Line>,
    pub ribbons: Vec<Ribbon>,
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
    pub contours: Option<Contours>,
    /// A closed outline (the unit cell's cut), in data coordinates.
    pub outline: Vec<(f64, f64)>,
    /// Show the heatmap and contours only inside `outline`.
    pub clip_to_outline: bool,
    pub atoms: Vec<AtomMark>,
    /// Bonds between them, in data coordinates.
    pub bonds: Vec<((f64, f64), (f64, f64))>,
    /// A single map whose page is cut to its shape: the style's figure size
    /// is the most it takes, the colour bar is as high as the axes and
    /// beside them (matplotlib: a colour bar in `ax.inset_axes`, saved with
    /// `bbox_inches="tight"`).
    pub tight: bool,
    /// No negative values: the y axis starts at zero, without a margin.
    pub from_zero: bool,
    /// No y ticks above this (100 % with room for labels over it).
    pub y_ticks_to: Option<f64>,
    /// The legend goes above the axes, where the curves fill them.
    /// Otherwise only when every place inside would cover a curve.
    pub legend_above: bool,
    /// Width of the panel in a row, as a share of the others' (0: 1).
    pub share: f64,
    /// The lines run up the axes: their `x` is on the shared y axis (a DOS
    /// beside bands). Limits, ticks and reference lines are as drawn.
    pub sideways: bool,
    /// Points marked by a dot (band edges).
    pub dots: Vec<(f64, f64)>,
    pub gaps: Vec<GapMark>,
}

/// A step in energy and its size beside it: the band gap, from the valence
/// band's top to the conduction band's bottom, or a work function.
#[derive(Clone, Debug)]
pub struct GapMark {
    pub from: (f64, f64),
    pub to: (f64, f64),
    pub text: String,
    /// Draw the arrow (not when the edges are in different panels).
    pub arrow: bool,
}

/// Diameter of a band edge's dot, pt, and the length and half width of an
/// arrow's head.
const DOT: f64 = 4.0;
const HEAD: (f64, f64) = (3.2, 1.6);

fn share(p: &Plot) -> f64 {
    if p.share > 0.0 { p.share } else { 1.0 }
}

/// Fill opacity of filled lines (`fill_between(..., alpha=)`): of a curve in
/// a colour, and of the total behind it.
fn fill_alpha(i: Ink) -> f64 {
    if i == Ink::Text { 0.1 } else { 0.25 }
}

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
    // Unless the data do go below zero, beyond rounding.
    if p.from_zero && hi > 0.0 && lo > -0.01 * hi {
        return (0.0, hi * (1.0 + st.ymargin));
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
pub type Rect = (f64, f64, f64, f64);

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
    /// The y label's size (smaller than the style's when it would not fit
    /// the page) and where its middle is.
    ylabel: (f64, f64),
    /// The x label's size, smaller when it is wider than its panel, and its
    /// middle, moved to stay on the page.
    xlabel: (f64, f64),
}

/// The y label's size and the height of its middle: beside the axes'
/// middle, but on the page.
fn fit_ylabel(cr: &cairo::Context, label: &str, st: &Style, (top, bottom): (f64, f64), page: f64) -> (f64, f64) {
    let length = mpl::extents(&mpl::layout(cr, label, &st.font_family, st.label_size)).0;
    let room = page - 4.0;
    let scale = if length > room { room / length } else { 1.0 };
    let half = 0.5 * length * scale;
    (st.label_size * scale, (0.5 * (top + bottom)).clamp(half + 2.0, (page - half - 2.0).max(half + 2.0)))
}

/// Draw a row of panels sharing the y axis, as `plt.subplots(1, n,
/// sharey=True)`: one figure at the style's size, y tick labels and the y
/// label on the first panel only, each panel titled by `titles[i]` (may be
/// empty; markup as in axis labels). The y range is the union of the panels'. Returns each
/// panel's frame.
pub fn draw_row(cr: &cairo::Context, panels: &[Plot], titles: &[String], st: &Style, hover: Option<f64>) -> Vec<Frame> {
    let row = layout(cr, panels, titles, st);
    mpl::set_color(cr, st.figure_facecolor);
    cr.rectangle(0.0, 0.0, row.page.0, row.page.1);
    cr.fill().ok();
    let above = row.legend.is_some();
    let frames: Vec<Frame> = panels
        .iter()
        .zip(row.axes)
        .map(|(p, axes)| {
            let hover = hover.filter(|x| *x >= axes.f.left && *x <= axes.f.right);
            draw_panel(cr, p, st, axes, above, hover)
        })
        .collect();
    if let Some((at, columns)) = &row.legend {
        draw_legend_above(cr, st, &row_entries(panels, st), *columns, *at);
    }
    if let (Some(bar), Some((norm, cmap, label, extend))) = (&row.bar, row_bar(panels)) {
        draw_colorbar(cr, st, (norm, cmap), label, extend, bar);
    }
    frames
}

/// The colour bar of a row: its scale, colour map, label and pointed ends.
fn row_bar(panels: &[Plot]) -> Option<(Norm, &str, &str, (bool, bool))> {
    panels.iter().find_map(|p| {
        let label = p.colorbar.as_ref()?;
        let (norm, cmap) = mapped(p)?;
        Some((norm, cmap, label.as_str(), p.heatmap.as_ref().map_or((false, false), |h| h.extend)))
    })
}

/// The entries of a legend shared by the row.
fn row_entries(panels: &[Plot], st: &Style) -> Vec<Entry> {
    panels.iter().flat_map(|p| legend_entries(p, st)).collect()
}

/// A colour bar: its ticks, its place, and its label's size and middle
/// (`fit_ylabel`).
struct Bar {
    ticks: BarTicks,
    at: Rect,
    label: (f64, f64),
}

impl Bar {
    fn new(cr: &cairo::Context, st: &Style, label: &str, ticks: BarTicks, at: Rect, page: f64) -> Bar {
        Bar { ticks, at, label: fit_ylabel(cr, label, st, (at.1, at.1 + at.3), page) }
    }
}

/// Where everything in a row of panels goes.
#[derive(Default)]
struct Row {
    /// Width and height of the page.
    page: (f64, f64),
    axes: Vec<Axes>,
    bar: Option<Bar>,
    /// A legend above the panels: its place, and its number of columns.
    legend: Option<(Rect, usize)>,
}

/// Lay the row out with its legends inside the panels; if one would cover a
/// curve wherever it went (or the plot asks for it), above them.
fn layout(cr: &cairo::Context, panels: &[Plot], titles: &[String], st: &Style) -> Row {
    match panels {
        [] => return Row { page: st.size_pt(), ..Default::default() },
        [p] if p.tight => return layout_tight(cr, p, titles.first().map_or("", String::as_str), st),
        _ => {}
    }
    let row = place_row(cr, panels, titles, st, false);
    let named = row_entries(panels, st).len();
    let wanted = panels.iter().any(|p| p.legend_above);
    let covers = |(p, a): (&Plot, &Axes)| {
        let entries = legend_entries(p, st);
        entries.len() >= 2 && {
            let boxes = obstacles(cr, p, st, &a.f);
            LegendBox::new(cr, st, &entries).best(st, &a.f, p, &boxes).1 > 0
        }
    };
    let above = named >= if wanted { 1 } else { 2 } && (wanted || st.legend.loc == "best" && panels.iter().zip(&row.axes).any(covers));
    if above { place_row(cr, panels, titles, st, true) } else { row }
}

fn place_row(cr: &cairo::Context, panels: &[Plot], titles: &[String], st: &Style, legend_above: bool) -> Row {
    let (w, h) = st.size_pt();
    let fam = st.font_family.as_str();
    let n = panels.len().max(1);
    let p0 = &panels[0];
    let pad = st.fit_pad;

    // Shared y range: the union of the panels'.
    let (y_min, y_max) = panels.iter().map(|p| y_limits(p, st)).fold((f64::INFINITY, f64::NEG_INFINITY), |a, b| (a.0.min(b.0), a.1.max(b.1)));

    // Tick labels, axis labels, titles, the legend and the colour bar decide
    // the margins; the axes take the rest (as `layout="constrained"`).
    let (xt, yt) = (&st.xtick, &st.ytick);
    let measure = |text: &str, size: f64| mpl::extents(&mpl::layout(cr, text, fam, size));
    let xtl_h = if xt.labels { measure("0", xt.label_size).1 } else { 0.0 };
    // No x label (a band plot): no room kept for it.
    let xlab_h = panels
        .iter()
        .map(|p| if p.xlabel.is_empty() { -st.label_pad } else { measure(&p.xlabel, st.label_size).1 })
        .fold(-st.label_pad, f64::max);
    let ylab_h = if p0.ylabel.is_empty() { -st.label_pad } else { measure(&p0.ylabel, st.label_size).1 };
    let title_h = titles.iter().filter(|t| !t.is_empty()).map(|t| measure(t, st.title_size).1 + st.title_pad).fold(0.0, f64::max);
    let bottom = h - pad - (xlab_h + st.label_pad + xtl_h + xt.pad + tick_out(xt));
    let entries = if legend_above { row_entries(panels, st) } else { Vec::new() };
    let legend = (!entries.is_empty()).then(|| legend_above_size(cr, st, &entries, w - 2.0 * pad));
    let legend_h = legend.map_or(0.0, |(_, lh, _)| lh + LEGEND_GAP * st.legend.fontsize);
    let top = pad + legend_h + title_h.max(yt.label_size / 2.0);

    // Tags (h k l) need room over their points.
    let y_max = panels.iter().flat_map(|p| &p.tags).fold(y_max, |m, t| {
        let length = mpl::extents(&mpl::layout(cr, &mpl::escape(&t.text), fam, xt.label_size)).0 + 2.0 * TAG_GAP;
        let share = (length / (bottom - top).max(1.0)).min(0.6);
        m.max(y_min + (t.y - y_min) / (1.0 - share))
    });

    // matplotlib's AutoLocator: at most 9 bins, fewer when labels crowd.
    let bins = |length: f64, size: f64, each: f64| ((length / (size * each)).floor() as usize).clamp(1, 9);
    let (mut y_ticks, y_step) = mpl::auto_ticks(y_min, y_max, bins(bottom - top, yt.label_size, 2.0));
    if let Some(most) = p0.y_ticks_to {
        y_ticks.retain(|t| *t <= most + 1e-9 * y_step);
    }
    let y_labels: Vec<String> = y_ticks.iter().map(|t| mpl::tick_label(*t, y_step)).collect();
    let ytl_w = if yt.labels { y_labels.iter().map(|l| measure(l, yt.label_size).0).fold(0.0, f64::max) } else { 0.0 };
    let left = pad + ylab_h + st.label_pad + ytl_w + yt.pad + tick_out(yt);

    // The colour bar stands beside the last panel, as high as it is.
    let ticks = row_bar(panels).map(|(norm, _, label, _)| {
        let t = colorbar_ticks(norm, bottom - top, st);
        let decor = colorbar_decor(cr, st, &t, label);
        (t, decor)
    });
    let (bar_w, bar_gap) = bar_size(st);
    let edge = ticks.as_ref().map(|(_, decor)| w - pad - decor - bar_w - bar_gap);

    let gap = st.cl_wspace * w + 2.0 * st.cl_wpad + tick_out(yt);
    let x_axis = |p: &Plot, aw: f64| -> (Vec<f64>, f64, Vec<String>) {
        let (x_min, x_max) = if p.xlim.1 > p.xlim.0 { p.xlim } else { (0.0, 1.0) };
        match &p.xticks {
            Some(named) => (named.iter().map(|t| t.0).collect(), 0.0, named.iter().map(|t| mpl::escape(&t.1)).collect()),
            None => {
                let (t, step) = mpl::auto_ticks(x_min, x_max, bins(aw, xt.label_size, 3.0));
                let labels = t.iter().map(|v| mpl::tick_label(*v, step)).collect();
                (t, step, labels)
            }
        }
    };
    // The last x label may reach half its width past the axes.
    let shares: f64 = panels.iter().map(share).sum();
    let guess = (edge.unwrap_or(w - pad) - left - gap * (n - 1) as f64) * panels.last().map_or(1.0, share) / shares;
    let overhang = panels.last().map_or(0.0, |p| {
        let (t, _, l) = x_axis(p, guess);
        let (x0, x1) = p.xlim;
        match (t.last(), l.last()) {
            (Some(t), Some(l)) if x1 > x0 => (0.5 * measure(l, xt.label_size).0 - (x1 - t) / (x1 - x0) * guess).max(0.0),
            _ => 0.0,
        }
    });
    let right = edge.unwrap_or(w - pad - overhang);
    let unit = ((right - left) - gap * (n - 1) as f64) / shares;
    let mut next = left;
    let axes: Vec<Axes> = panels
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let aw = unit * share(p);
            let (x_ticks, x_step, x_labels) = x_axis(p, aw);
            let (x_min, x_max) = if p.xlim.1 > p.xlim.0 { p.xlim } else { (0.0, 1.0) };
            let l = next;
            next += aw + gap;
            let room = if n > 1 { aw + gap } else { w - 2.0 * pad };
            let long = measure(&p.xlabel, st.label_size).0.max(1e-9);
            let scale = (room / long).min(1.0);
            let half = 0.5 * long * scale + 2.0;
            let xlabel = (st.label_size * scale, (l + 0.5 * aw).clamp(half.min(0.5 * w), (w - half).max(0.5 * w)));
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
            Axes {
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
                ylabel: fit_ylabel(cr, &p.ylabel, st, (f.top, f.bottom), h),
                xlabel,
            }
        })
        .collect();
    let last = axes.last().map(|a| a.f).unwrap_or_default();
    Row {
        page: (w, h),
        bar: ticks.zip(row_bar(panels)).map(|((t, _), (_, _, label, _))| Bar::new(cr, st, label, t, (last.right + bar_gap, last.top, bar_w, last.bottom - last.top), h)),
        legend: legend.map(|(lw, lh, columns)| (((left + right - lw) / 2.0, pad, lw, lh), columns)),
        axes,
    }
}

/// A colour bar's width and its gap from the axes, pt: the same whatever the
/// figure's shape.
fn bar_size(st: &Style) -> (f64, f64) {
    let (w, h) = st.size_pt();
    let bar = 0.04 * w.min(h);
    (bar, 0.6 * bar)
}

/// What a panel's colours stand for: its heatmap's scale, or that of the
/// points coloured by value.
fn mapped(p: &Plot) -> Option<(Norm, &str)> {
    match &p.heatmap {
        Some(hm) => Some((hm.norm, hm.cmap.as_str())),
        None => p.ribbons.iter().find_map(|s| s.values.as_ref()).map(|v| (v.norm, v.cmap.as_str())),
    }
}

/// Length of a colour bar's pointed end, of the rest (`extendfrac`).
const CB_EXTEND: f64 = 0.05;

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

fn draw_colorbar(cr: &cairo::Context, st: &Style, (norm, cmap): (Norm, &str), label: &str, extend: (bool, bool), bar: &Bar) {
    let (Bar { ticks, .. }, (x, y, w, h)) = (bar, bar.at);
    if w <= 0.0 || h <= 0.0 {
        return;
    }
    // Pointed ends: each 5 % of the rest (`extendfrac`).
    let whole = (y, h);
    let ends = extend.0 as u8 as f64 + extend.1 as u8 as f64;
    let h = h / (1.0 + CB_EXTEND * ends);
    let tip = CB_EXTEND * h;
    let y = y + if extend.1 { tip } else { 0.0 };
    let outline = |cr: &cairo::Context| {
        cr.new_path();
        cr.move_to(x, y + h);
        cr.line_to(x, y);
        if extend.1 {
            cr.line_to(x + w / 2.0, whole.0);
        }
        cr.line_to(x + w, y);
        cr.line_to(x + w, y + h);
        if extend.0 {
            cr.line_to(x + w / 2.0, whole.0 + whole.1);
        }
        cr.close_path();
    };
    let fam = st.font_family.as_str();
    let yt = &st.ytick;
    // The colours, bottom (0) to top (1), one band per colour-map entry.
    let table = colormap(cmap, st);
    if let (true, Some(under), Some(over)) = (ends > 0.0, table.first(), table.last()) {
        cr.save().ok();
        outline(cr);
        cr.clip();
        for (c, top) in [(over, whole.0), (under, y + h / 2.0)] {
            cr.set_source_rgb(c.0, c.1, c.2);
            cr.rectangle(x, top, w, h / 2.0 + 2.0 * tip);
            cr.fill().ok();
        }
        cr.restore().ok();
    }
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
        mpl::text(cr, label, fam, bar.label.0, st.label_color, lx, bar.label.1, Align::Center, Align::Start, true);
    }
    // The outline.
    if st.axes_linewidth > 0.0 {
        mpl::set_color(cr, st.axes_edgecolor);
        cr.set_line_width(st.axes_linewidth);
        outline(cr);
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
    let norm = hm.norm;
    let paint = |v: f64| match norm.t(v) {
        Some(t) => {
            let i = ((t.clamp(0.0, 1.0) * table.len() as f64).floor() as usize).min(table.len() - 1);
            argb(table[i], 1.0)
        }
        None => 0,
    };
    let colors: Vec<u32> = hm
        .z
        .iter()
        .take(nx * ny)
        .map(|&v| if hm.smooth { 0 } else { paint(v) })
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
    if hm.smooth && nx > 1 && ny > 1 {
        // The sample below a position, and how far it is to the next.
        let split = |v: f64, c: &[f64]| {
            let u = ((v - c[0]) / (c[c.len() - 1] - c[0]) * (c.len() - 1) as f64).clamp(0.0, (c.len() - 1) as f64);
            let i = (u as usize).min(c.len() - 2);
            (i, u - i as f64)
        };
        let across: Vec<(usize, f64)> = (0..pw).map(|i| split(f.x_min + (i as f64 + 0.5) / pw as f64 * (f.x_max - f.x_min), &hm.x)).collect();
        let (z, centres): (&[f64], &[f64]) = (&hm.z, &hm.y);
        if let Ok(mut data) = img.data() {
            use rayon::prelude::*;
            data.par_chunks_mut(stride).take(ph).enumerate().for_each(|(j, line)| {
                let (r, t) = split(f.y_max - (j as f64 + 0.5) / ph as f64 * (f.y_max - f.y_min), centres);
                let (low, high) = (&z[r * nx..(r + 1) * nx], &z[(r + 1) * nx..(r + 2) * nx]);
                for (i, &(c, s)) in across.iter().enumerate() {
                    let v = (1.0 - t) * ((1.0 - s) * low[c] + s * low[c + 1]) + t * ((1.0 - s) * high[c] + s * high[c + 1]);
                    line[4 * i..4 * i + 4].copy_from_slice(&paint(v).to_ne_bytes());
                }
            });
        }
    } else if let Ok(mut data) = img.data() {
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

/// Where the notes go: `legend.borderaxespad` from their corner.
fn note_boxes(cr: &cairo::Context, p: &Plot, st: &Style, f: &Frame) -> Vec<Rect> {
    let inset = st.legend.borderaxespad * st.legend.fontsize;
    p.notes
        .iter()
        .map(|(text, corner)| {
            let (w, h, _) = mpl::extents(&mpl::layout(cr, &mpl::escape(text), &st.font_family, st.legend.fontsize));
            (f.left + inset, if *corner == Corner::UpperLeft { f.top + inset } else { f.bottom - inset - h }, w, h)
        })
        .collect()
}

/// What a legend must not cover, besides the curves.
fn obstacles(cr: &cairo::Context, p: &Plot, st: &Style, f: &Frame) -> Vec<Rect> {
    note_boxes(cr, p, st, f).into_iter().chain(placed_tags(cr, p, st, f).into_iter().map(|t| t.1)).collect()
}

/// The colour of the cell's outline: the frame's, unless a style draws that
/// in the page's own colour.
fn outline_color(st: &Style) -> Rgba {
    if st.axes_edgecolor == st.figure_facecolor { st.text_color } else { st.axes_edgecolor }
}

/// The colour of dashed reference lines (E_F): the text's, or white over a
/// map whose colours are mostly dark.
fn reference_color(p: &Plot, st: &Style) -> Rgba {
    let Some(hm) = p.heatmap.as_ref().filter(|h| !h.hidden) else { return st.text_color };
    let table = colormap(&hm.cmap, st);
    let mean = table.iter().map(|c| 0.299 * c.0 + 0.587 * c.1 + 0.114 * c.2).sum::<f64>() / table.len().max(1) as f64;
    if mean < 0.55 { (1.0, 1.0, 1.0, 1.0) } else { st.text_color }
}

/// One piece of a ribbon: its ends (data coordinates), width (pt) and colour.
type Piece = ((f64, f64), (f64, f64), f64, (f64, f64, f64));

/// The pieces of every ribbon of the plot in the order they are drawn: wide
/// ones first, so that of two weights on one band both show; for ribbons
/// coloured by a value the strongest last.
fn ribbon_pieces(p: &Plot, st: &Style, f: &Frame) -> Vec<Piece> {
    let mut out: Vec<(f64, Piece)> = Vec::new();
    for sc in &p.ribbons {
        let plain = ink(st, sc.ink);
        let table = sc.values.as_ref().map(|v| colormap(&v.cmap, st)).unwrap_or_default();
        for i in 1..sc.x.len().min(sc.y.len()).min(sc.width.len()) {
            let (a, b) = ((sc.x[i - 1], sc.y[i - 1]), (sc.x[i], sc.y[i]));
            let (wa, wb) = (sc.width[i - 1], sc.width[i]);
            if ![a.0, a.1, b.0, b.1, wa, wb].iter().all(|v| v.is_finite()) {
                continue;
            }
            if wa.max(wb) < RIBBON_MIN || a.1.max(b.1) < f.y_min || a.1.min(b.1) > f.y_max {
                continue;
            }
            let value = |k: usize| sc.values.as_ref().and_then(|v| v.v.get(k)).copied().unwrap_or(0.0);
            // In steps where the width or the colour changes much.
            let shade = |k: usize| sc.values.as_ref().and_then(|s| s.norm.t(value(k))).unwrap_or(0.0);
            let change = ((wb - wa).abs() / 0.4).max((shade(i) - shade(i - 1)).abs() / 0.05);
            let steps = (change.ceil() as usize).clamp(1, RIBBON_STEPS);
            for k in 0..steps {
                let at = |t: f64| (a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1));
                let (t0, t1) = (k as f64 / steps as f64, (k + 1) as f64 / steps as f64);
                let m = 0.5 * (t0 + t1);
                let width = wa + m * (wb - wa);
                let v = value(i - 1) + m * (value(i) - value(i - 1));
                let color = match &sc.values {
                    None => (plain.0, plain.1, plain.2),
                    Some(vals) => {
                        let Some(t) = vals.norm.t(v) else { continue };
                        let Some(c) = table.get(((t.clamp(0.0, 1.0) * table.len() as f64) as usize).min(table.len().saturating_sub(1))) else { continue };
                        *c
                    }
                };
                let order = if sc.values.is_some() { v.abs() } else { -width };
                out.push((order, (at(t0), at(t1), width, color)));
            }
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out.into_iter().map(|p| p.1).collect()
}

/// The most pieces a ribbon is drawn in between two k-points.
const RIBBON_STEPS: usize = 4;
/// Ribbons narrower than this are left out, pt.
pub const RIBBON_MIN: f64 = 0.3;

fn draw_ribbons(cr: &cairo::Context, f: &Frame, p: &Plot, st: &Style) {
    cr.save().ok();
    cr.set_line_cap(cairo::LineCap::Round);
    for (a, b, width, c) in ribbon_pieces(p, st, f) {
        cr.set_source_rgb(c.0, c.1, c.2);
        cr.set_line_width(width);
        cr.move_to(f.x(a.0), f.y(a.1));
        cr.line_to(f.x(b.0), f.y(b.1));
        cr.stroke().ok();
    }
    cr.restore().ok();
}

/// Size of the values written on contours, pt.
fn contour_label_size(st: &Style) -> f64 {
    0.85 * st.xtick.label_size
}

/// Where a contour's value is written: its level, the point (data
/// coordinates) and the angle of the line there (radians, screen sense).
struct ContourLabel {
    level: usize,
    x: f64,
    y: f64,
    angle: f64,
}

/// One value per level, on its longest line, where the line is straightest
/// and clear of the edges, the atoms and the other values.
fn contour_labels(cr: &cairo::Context, f: &Frame, p: &Plot, c: &Contours, st: &Style) -> Vec<ContourLabel> {
    let mut placed: Vec<(f64, f64, f64)> =
        p.atoms.iter().map(|a| (f.x(a.x), f.y(a.y), atom_size(st) / 2.0 + if a.label.is_empty() { 0.0 } else { st.xtick.label_size })).collect();
    let mut out = Vec::new();
    if !c.labels {
        return out;
    }
    let size = contour_label_size(st);
    let polygon: Vec<(f64, f64)> = p.outline.iter().map(|q| (f.x(q.0), f.y(q.1))).collect();
    // Distance to the nearest edge of what is shown, negative outside.
    let room = |x: f64, y: f64| -> f64 {
        let frame = (x - f.left).min(f.right - x).min(y - f.top).min(f.bottom - y);
        if !p.clip_to_outline || polygon.len() < 3 {
            return frame;
        }
        // The outline is convex; which way round it runs is not known.
        let side: Vec<f64> = (0..polygon.len())
            .map(|i| {
                let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
                let e = (b.0 - a.0, b.1 - a.1);
                (e.0 * (y - a.1) - e.1 * (x - a.0)) / e.0.hypot(e.1).max(1e-9)
            })
            .collect();
        let (lo, hi) = side.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v)));
        frame.min(if lo >= 0.0 { lo } else if hi <= 0.0 { -hi } else { -lo.abs().min(hi.abs()) })
    };
    // Where the lines are, in cells of a few pt, to keep a value off its
    // neighbours: each cell knows up to two levels that cross it.
    let cell = 0.35 * size;
    let key = |x: f64, y: f64| ((x / cell).floor() as i64, (y / cell).floor() as i64);
    let mut crossed: std::collections::HashMap<(i64, i64), [usize; 2]> = std::collections::HashMap::new();
    for (level, l) in c.levels.iter().enumerate() {
        for q in l.paths.iter().flatten() {
            let slot = crossed.entry(key(f.x(q.0), f.y(q.1))).or_insert([level; 2]);
            if slot[0] != level {
                slot[1] = level;
            }
        }
    }
    // Whether another level's line runs through the value's box.
    let crowded = |level: usize, (x, y): (f64, f64), angle: f64, width: f64| {
        let (s, co) = angle.sin_cos();
        let (n, m) = ((width / cell).ceil() as i64, (size / cell).ceil() as i64);
        (0..=n).any(|i| {
            (0..=m).any(|j| {
                let (a, b) = (width * (i as f64 / n as f64 - 0.5), size * (j as f64 / m as f64 - 0.5));
                crossed.get(&key(x + a * co - b * s, y + a * s + b * co)).is_some_and(|l| l.iter().any(|k| *k != level))
            })
        })
    };
    for (level, l) in c.levels.iter().enumerate() {
        let width = mpl::extents(&mpl::layout(cr, &l.label, &st.font_family, size)).0;
        let mut best: Option<(f64, ContourLabel)> = None;
        for path in &l.paths {
            let q: Vec<(f64, f64)> = path.iter().map(|a| (f.x(a.0), f.y(a.1))).collect();
            let mut along = vec![0.0; q.len()];
            for i in 1..q.len() {
                along[i] = along[i - 1] + (q[i].0 - q[i - 1].0).hypot(q[i].1 - q[i - 1].1);
            }
            let total = along.last().copied().unwrap_or(0.0);
            if total < 3.0 * width {
                continue;
            }
            let step = (q.len() / 200).max(1);
            for i in (0..q.len()).step_by(step) {
                let (from, to) = (along[i] - width / 2.0, along[i] + width / 2.0);
                if from < 0.0 || to > total {
                    continue;
                }
                let (a, b) = (q[along.partition_point(|s| *s < from)], q[along.partition_point(|s| *s < to).min(q.len() - 1)]);
                let chord = (b.0 - a.0).hypot(b.1 - a.1);
                let (x, y) = q[i];
                let clear = placed.iter().all(|o| (o.0 - x).hypot(o.1 - y) > o.2 + 0.6 * width);
                if chord < 0.9 * width || room(x, y) < 0.6 * width || !clear {
                    continue;
                }
                let mut angle = (b.1 - a.1).atan2(b.0 - a.0);
                if angle.abs() > std::f64::consts::FRAC_PI_2 {
                    angle -= std::f64::consts::PI * angle.signum();
                }
                // Straight and level reads best; a long line before a short.
                let score = chord / width - 0.15 * angle.abs() + 0.1 * (total / (total + 200.0));
                if best.as_ref().is_none_or(|b| score > b.0) && !crowded(level, (x, y), angle, width) {
                    best = Some((score, ContourLabel { level, x: path[i].0, y: path[i].1, angle }));
                }
            }
        }
        if let Some((_, b)) = best {
            placed.push((f.x(b.x), f.y(b.y), 0.6 * width));
            out.push(b);
        }
    }
    out
}

fn draw_contours(cr: &cairo::Context, f: &Frame, p: &Plot, c: &Contours, st: &Style) {
    let labels = contour_labels(cr, f, p, c, st);
    let size = contour_label_size(st);
    cr.save().ok();
    cr.set_line_join(cairo::LineJoin::Round);
    cr.set_line_cap(cairo::LineCap::Butt);
    cr.set_line_width(c.width);
    for (k, l) in c.levels.iter().enumerate() {
        let label = labels.iter().find(|b| b.level == k).map(|b| {
            let w = mpl::extents(&mpl::layout(cr, &l.label, &st.font_family, size)).0;
            (f.x(b.x), f.y(b.y), w / 2.0 + 1.5, b.angle)
        });
        cr.save().ok();
        // The line stops at its value (`clabel(inline=True)`).
        if let Some((x, y, half, angle)) = label {
            let (s, co) = angle.sin_cos();
            cr.set_fill_rule(cairo::FillRule::EvenOdd);
            cr.rectangle(f.left, f.top, f.right - f.left, f.bottom - f.top);
            for (i, (a, b)) in [(-half, -size / 2.0), (half, -size / 2.0), (half, size / 2.0), (-half, size / 2.0)].into_iter().enumerate() {
                let q = (x + a * co - b * s, y + a * s + b * co);
                if i == 0 { cr.move_to(q.0, q.1) } else { cr.line_to(q.0, q.1) }
            }
            cr.close_path();
            cr.clip();
        }
        cr.set_source_rgb(l.color.0, l.color.1, l.color.2);
        if l.dashed {
            cr.set_dash(&st.dashes(c.width), 0.0);
        }
        for path in &l.paths {
            for (i, q) in path.iter().enumerate() {
                let q = (f.x(q.0), f.y(q.1));
                if i == 0 { cr.move_to(q.0, q.1) } else { cr.line_to(q.0, q.1) }
            }
            if path.len() > 2 && path.first() == path.last() {
                cr.close_path();
            }
        }
        cr.stroke().ok();
        cr.restore().ok();
        if let Some((x, y, _, angle)) = label {
            cr.save().ok();
            cr.translate(x, y);
            cr.rotate(angle);
            mpl::text(cr, &l.label, &st.font_family, size, (l.color.0, l.color.1, l.color.2, 1.0), 0.0, 0.0, Align::Center, Align::Center, false);
            cr.restore().ok();
        }
    }
    cr.restore().ok();
}

/// Where each atom's name goes: (left of the dot, below its middle). Right
/// and above when that is free; else the side where it covers the least of
/// the other names and dots and stays off what is beside the axes (numbers,
/// colour bar). None: no name. Where they do not all fit, each name is
/// written once: atoms of one name share a colour.
fn atom_names(cr: &cairo::Context, f: &Frame, p: &Plot, st: &Style) -> Vec<Option<(bool, bool)>> {
    let r = atom_size(st) / 2.0;
    let dots: Vec<Rect> = p.atoms.iter().map(|a| (f.x(a.x) - r, f.y(a.y) - r, 2.0 * r, 2.0 * r)).collect();
    let overlap = |a: &Rect, b: &Rect| {
        let side = |p: f64, l: f64, q: f64, m: f64| ((p + l).min(q + m) - p.max(q)).max(0.0);
        side(a.0, a.2, b.0, b.2) * side(a.1, a.3, b.1, b.3)
    };
    let sizes: Vec<(f64, f64)> = p
        .atoms
        .iter()
        .map(|a| {
            let (w, h, _) = mpl::extents(&mpl::layout(cr, &mpl::escape(&a.label), &st.font_family, st.xtick.label_size));
            (w, h)
        })
        .collect();
    // The best side for atom `i`, and the share of its name that covers
    // something there.
    let best = |i: usize, names: &[Rect]| -> (f64, (bool, bool), Rect) {
        let ((w, h), (x, y)) = (sizes[i], (f.x(p.atoms[i].x), f.y(p.atoms[i].y)));
        let sides = [(false, false), (true, false), (false, true), (true, true)].map(|(left, below)| {
            let b = (if left { x - r - ATOM_GAP - w } else { x + r + ATOM_GAP }, if below { y } else { y - h }, w, h);
            let past = ((b.0 + b.2 - f.right).max(0.0) + (f.left - b.0).max(0.0)) * h + (b.1 + b.3 - f.bottom).max(0.0) * w;
            let cost = names.iter().chain(&dots).map(|o| overlap(&b, o)).sum::<f64>() + past;
            (cost / (w * h).max(1e-9), (left, below), b)
        });
        // The first of equals.
        sides.into_iter().reduce(|a, b| if b.0 < a.0 - 1e-6 { b } else { a }).expect("four sides")
    };
    let named: Vec<usize> = (0..p.atoms.len()).filter(|&i| !p.atoms[i].label.is_empty()).collect();
    let mut out = vec![None; p.atoms.len()];
    let mut names: Vec<Rect> = Vec::new();
    let mut crowded = false;
    for &i in &named {
        let (cost, side, b) = best(i, &names);
        crowded |= cost > NAME_COVER;
        names.push(b);
        out[i] = Some(side);
    }
    if crowded {
        out.fill(None);
        names.clear();
        let mut seen: Vec<&str> = Vec::new();
        for &i in &named {
            let label = p.atoms[i].label.as_str();
            if seen.contains(&label) {
                continue;
            }
            seen.push(label);
            let same = named.iter().copied().filter(|&k| p.atoms[k].label == label);
            let found = same.map(|k| (k, best(k, &names))).reduce(|a, b| if b.1 .0 < a.1 .0 - 1e-6 { b } else { a });
            if let Some((k, (_, side, b))) = found {
                names.push(b);
                out[k] = Some(side);
            }
        }
    }
    out
}

fn draw_atoms(cr: &cairo::Context, f: &Frame, p: &Plot, st: &Style) {
    cr.save().ok();
    // Bonds, with a rim that shows on any colour of the map.
    cr.set_line_cap(cairo::LineCap::Butt);
    for (color, width) in [(st.figure_facecolor, BOND + HALO), (st.text_color, BOND)] {
        mpl::set_color(cr, color);
        cr.set_line_width(width);
        for (a, b) in &p.bonds {
            cr.move_to(f.x(a.0), f.y(a.1));
            cr.line_to(f.x(b.0), f.y(b.1));
        }
        cr.stroke().ok();
    }
    let r = atom_size(st) / 2.0;
    for a in &p.atoms {
        let (x, y) = (f.x(a.x), f.y(a.y));
        // A rim in the page's colour, then an edge in the text's: seen on
        // any colour of the map.
        cr.new_path();
        cr.arc(x, y, r, 0.0, std::f64::consts::TAU);
        mpl::set_color(cr, st.figure_facecolor);
        cr.set_line_width(ATOM_EDGE + HALO);
        if a.open { cr.stroke_preserve() } else { cr.fill_preserve().and_then(|_| cr.stroke_preserve()) }.ok();
        if a.open {
            cr.set_source_rgb(a.color.0, a.color.1, a.color.2);
            cr.set_line_width(ATOM_EDGE * 2.0);
        } else {
            cr.set_source_rgb(a.color.0, a.color.1, a.color.2);
            cr.fill_preserve().ok();
            mpl::set_color(cr, st.text_color);
            cr.set_line_width(ATOM_EDGE);
        }
        cr.stroke().ok();
    }
    let sides = atom_names(cr, f, p, st);
    for (a, at) in p.atoms.iter().zip(sides) {
        let Some((left, below)) = at else { continue };
        let l = mpl::layout(cr, &mpl::escape(&a.label), &st.font_family, st.xtick.label_size);
        let (w, h, _) = mpl::extents(&l);
        let x = f.x(a.x) + if left { -(r + ATOM_GAP + w) } else { r + ATOM_GAP };
        cr.move_to(x, f.y(a.y) - if below { 0.0 } else { h });
        pangocairo::functions::layout_path(cr, &l);
        cr.set_line_join(cairo::LineJoin::Round);
        mpl::set_color(cr, st.figure_facecolor);
        cr.set_line_width(HALO);
        cr.stroke_preserve().ok();
        mpl::set_color(cr, st.text_color);
        cr.fill().ok();
    }
    cr.restore().ok();
}

/// Where the gap's size is written: from the arrow's middle, how far to the
/// right (negative: left) it starts; 0: centred on it, where the arrow is too
/// flat to have room beside it.
fn gap_text(cr: &cairo::Context, f: &Frame, g: &GapMark, st: &Style) -> f64 {
    let (w, h, _) = mpl::extents(&mpl::layout(cr, &g.text, &st.font_family, st.legend.fontsize));
    let (a, b) = ((f.x(g.from.0), f.y(g.from.1)), (f.x(g.to.0), f.y(g.to.1)));
    let off = 0.5 * h * ((a.0 - b.0) / (a.1 - b.1).abs().max(1e-6)).abs() + 4.0;
    let mid = 0.5 * (a.0 + b.0);
    if !g.arrow || off > 1.5 * h {
        0.0
    } else if mid + off + w <= f.right {
        off
    } else if mid - off - w >= f.left {
        -off
    } else {
        0.0
    }
}

/// Band edges and the gap between them.
fn draw_gap(cr: &cairo::Context, f: &Frame, p: &Plot, st: &Style) {
    cr.save().ok();
    cr.set_dash(&[], 0.0);
    cr.set_line_cap(cairo::LineCap::Butt);
    cr.set_line_join(cairo::LineJoin::Miter);
    let lw = st.axes_linewidth.max(0.5);
    for g in &p.gaps {
        let (a, b) = ((f.x(g.from.0), f.y(g.from.1)), (f.x(g.to.0), f.y(g.to.1)));
        let length = (b.0 - a.0).hypot(b.1 - a.1);
        let shrink = 0.5 * DOT + 1.5;
        if g.arrow && length > 2.0 * (shrink + HEAD.0) {
            let u = ((b.0 - a.0) / length, (b.1 - a.1) / length);
            let (a, b) = ((a.0 + shrink * u.0, a.1 + shrink * u.1), (b.0 - shrink * u.0, b.1 - shrink * u.1));
            mpl::set_color(cr, st.text_color);
            cr.set_line_width(lw);
            cr.move_to(a.0, a.1);
            cr.line_to(b.0, b.1);
            for (tip, s) in [(a, 1.0), (b, -1.0)] {
                let back = (tip.0 + s * HEAD.0 * u.0, tip.1 + s * HEAD.0 * u.1);
                cr.move_to(back.0 - HEAD.1 * u.1, back.1 + HEAD.1 * u.0);
                cr.line_to(tip.0, tip.1);
                cr.line_to(back.0 + HEAD.1 * u.1, back.1 - HEAD.1 * u.0);
            }
            cr.stroke().ok();
        }
        let off = gap_text(cr, f, g, st);
        let l = mpl::layout(cr, &g.text, &st.font_family, st.legend.fontsize);
        let (w, h, _) = mpl::extents(&l);
        let x = 0.5 * (a.0 + b.0) + if off > 0.0 { off } else if off < 0.0 { off - w } else { -0.5 * w };
        let y = 0.5 * (a.1 + b.1) - 0.5 * h;
        if off == 0.0 {
            // On the arrow: a gap in it.
            mpl::set_color(cr, st.axes_facecolor);
            cr.rectangle(x - 1.5, y, w + 3.0, h);
            cr.fill().ok();
        }
        cr.move_to(x, y);
        pangocairo::functions::layout_path(cr, &l);
        cr.set_line_join(cairo::LineJoin::Round);
        mpl::set_color(cr, st.axes_facecolor);
        cr.set_line_width(1.5 * HALO);
        cr.stroke_preserve().ok();
        mpl::set_color(cr, st.text_color);
        cr.fill().ok();
    }
    for d in &p.dots {
        cr.new_path();
        cr.arc(f.x(d.0), f.y(d.1), 0.5 * DOT, 0.0, std::f64::consts::TAU);
        mpl::set_color(cr, st.axes_facecolor);
        cr.set_line_width(2.0 * lw);
        cr.stroke_preserve().ok();
        mpl::set_color(cr, st.text_color);
        cr.fill().ok();
    }
    cr.restore().ok();
}

fn draw_panel(cr: &cairo::Context, p: &Plot, st: &Style, a: Axes, legend_above: bool, hover: Option<f64>) -> Frame {
    let fam = st.font_family.as_str();
    let (xt, yt) = (&st.xtick, &st.ytick);
    let Axes { mut f, x_ticks, x_step, x_labels, y_ticks, y_step, y_labels, xtl_h, ytl_w, first, title, ylabel, xlabel } = a;
    let (x_min, x_max, y_min, y_max) = (f.x_min, f.x_max, f.y_min, f.y_max);
    if f.right - f.left < 10.0 || f.bottom - f.top < 10.0 {
        return f;
    }

    // --- Axes background and grid.
    mpl::set_color(cr, st.axes_facecolor);
    cr.rectangle(f.left, f.top, f.right - f.left, f.bottom - f.top);
    cr.fill().ok();
    // A style's grid is for reading curves; over a map it is only in the way.
    let map = p.heatmap.as_ref().is_some_and(|h| h.smooth);
    let grid = |cr: &cairo::Context| {
        if !st.grid || map {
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
    let outline = |cr: &cairo::Context| {
        cr.new_path();
        for q in &p.outline {
            cr.line_to(f.x(q.0), f.y(q.1));
        }
        cr.close_path();
    };
    cr.save().ok();
    if p.clip_to_outline && p.outline.len() > 2 {
        outline(cr);
        cr.clip();
    }
    if let Some(hm) = p.heatmap.as_ref().filter(|h| !h.hidden) {
        draw_heatmap(cr, &f, hm, st);
    }
    if let Some(c) = &p.contours {
        cr.rectangle(f.left, f.top, f.right - f.left, f.bottom - f.top);
        cr.clip();
        draw_contours(cr, &f, p, c, st);
    }
    cr.restore().ok();
    if p.outline.len() > 2 {
        cr.save().ok();
        cr.set_line_join(cairo::LineJoin::Miter);
        mpl::set_color(cr, outline_color(st));
        cr.set_line_width(st.axes_linewidth.max(0.5));
        outline(cr);
        cr.stroke().ok();
        cr.restore().ok();
    }
    if st.grid_below && !st.grid_under_images {
        grid(cr);
    }

    // --- Data, clipped to the axes.
    cr.save().ok();
    cr.rectangle(f.left, f.top, f.right - f.left, f.bottom - f.top);
    cr.clip();
    // Along the lines' own x axis.
    let (from, to) = if p.sideways { (y_min, y_max) } else { (x_min, x_max) };
    let margin = (to - from) * 0.02;
    let visible = |x: f64| x >= from - margin && x <= to + margin;
    let at = |x: f64, y: f64| if p.sideways { (f.x(y), f.y(x)) } else { (f.x(x), f.y(y)) };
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
            let q = at(x, y);
            if first {
                cr.move_to(q.0, q.1);
                first = false;
            } else {
                cr.line_to(q.0, q.1);
            }
        }
    };
    // The corners of a k-path: guides, so in the grid's colour and width,
    // under the curves.
    mpl::set_color(cr, st.grid_color);
    cr.set_line_width(st.grid_linewidth);
    for r in p.vlines.iter().filter(|r| !r.dashed && (x_min..=x_max).contains(&r.at)) {
        cr.move_to(f.x(r.at), f.top);
        cr.line_to(f.x(r.at), f.bottom);
    }
    cr.stroke().ok();
    draw_ribbons(cr, &f, p, st);
    cr.set_line_join(cairo::LineJoin::Round);
    for l in p.lines.iter().filter(|l| l.fill) {
        path(cr, l);
        let xs: Vec<f64> = l.x.iter().copied().filter(|x| visible(*x)).collect();
        if let (Some(&x0), Some(&x1)) = (xs.first(), xs.last()) {
            for x in [x1, x0] {
                let q = at(x, 0.0);
                cr.line_to(q.0, q.1);
            }
            cr.close_path();
        }
        mpl::set_color(cr, with_alpha(ink(st, l.ink), fill_alpha(l.ink)));
        cr.fill().ok();
    }
    for l in &p.lines {
        path(cr, l);
        mpl::set_color(cr, ink(st, l.ink));
        cr.set_line_width(l.width * st.line_width);
        cr.set_line_cap(st.line_cap(dashed(l, st)));
        if dashed(l, st) {
            cr.set_dash(&st.dashes(l.width * st.line_width), 0.0);
        }
        cr.stroke().ok();
        cr.set_dash(&[], 0.0);
    }
    let ref_lw = st.axes_linewidth.max(0.5);
    let ref_color = reference_color(p, st);
    for (refs, vertical) in [(&p.hlines, false), (&p.vlines, true)] {
        for r in refs.iter().filter(|r| r.dashed || !vertical) {
            if vertical && !(x_min..=x_max).contains(&r.at) || !vertical && !(y_min..=y_max).contains(&r.at) {
                continue;
            }
            cr.set_line_width(ref_lw);
            if r.dashed {
                mpl::set_color(cr, ref_color);
                cr.set_dash(&st.dashes(ref_lw), 0.0);
                cr.set_line_cap(st.line_cap(true));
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
    mpl::text(cr, &p.xlabel, fam, xlabel.0, st.label_color, xlabel.1, xl_y, Align::Center, Align::Start, false);
    if first {
        let yl_x = f.left - tick_out(yt) - yt.pad - ytl_w - st.label_pad;
        mpl::text(cr, &p.ylabel, fam, ylabel.0, st.label_color, yl_x, ylabel.1, Align::Center, Align::End, true);
    }
    if !title.is_empty() {
        mpl::text(cr, &title, fam, st.title_size, st.title_color, (f.left + f.right) / 2.0, f.top - st.title_pad, Align::Center, Align::End, false);
    }

    draw_atoms(cr, &f, p, st);
    draw_gap(cr, &f, p, st);

    // --- Notes and tags.
    for ((text, corner), b) in p.notes.iter().zip(note_boxes(cr, p, st, &f)) {
        let (y, v) = if *corner == Corner::UpperLeft { (b.1, Align::Start) } else { (b.1 + b.3, Align::End) };
        mpl::text(cr, &mpl::escape(text), fam, st.legend.fontsize, st.text_color, b.0, y, Align::Start, v, false);
    }
    for (t, _) in placed_tags(cr, p, st, &f) {
        mpl::text(cr, &mpl::escape(&t.text), fam, st.xtick.label_size, st.text_color, f.x(t.x), f.y(t.y) - TAG_GAP, Align::Start, Align::Center, true);
    }

    // --- Legend.
    let entries = legend_entries(p, st);
    if entries.len() >= 2 && !legend_above {
        f.legend = Some(draw_legend(cr, st, &f, p, &entries));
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

/// A legend entry: label, colour, and its handle.
struct Entry {
    label: String,
    ink: Ink,
    handle: Handle,
}

#[derive(Clone, Copy, PartialEq)]
enum Handle {
    Line { dashed: bool, width: f64 },
    /// A ribbon's colour, as a dot of the text's size.
    Ribbon,
}

/// Named lines, then named ribbons: the order the script adds them, which
/// is matplotlib's legend order.
fn legend_entries(p: &Plot, st: &Style) -> Vec<Entry> {
    let lines = p.lines.iter().filter_map(|l| l.label.as_ref().map(|t| Entry { label: t.clone(), ink: l.ink, handle: Handle::Line { dashed: dashed(l, st), width: l.width } }));
    let ribbons = p.ribbons.iter().filter_map(|s| s.label.as_ref().map(|t| Entry { label: t.clone(), ink: s.ink, handle: Handle::Ribbon }));
    lines.chain(ribbons).collect()
}

/// A legend's text and measures.
struct LegendBox {
    labels: Vec<String>,
    /// The ink rows of each label (`mpl::ink_rows`).
    rows: Vec<(f64, f64)>,
    widths: Vec<f64>,
    row_h: f64,
    pad: f64,
    /// Handle and the gap to its text.
    handle: f64,
    size: (f64, f64),
}

impl LegendBox {
    fn new(cr: &cairo::Context, st: &Style, named: &[Entry]) -> LegendBox {
        let lg = &st.legend;
        let (fam, fs) = (st.font_family.as_str(), lg.fontsize);
        let labels: Vec<String> = named.iter().map(|e| mpl::escape_label(&e.label)).collect();
        let widths: Vec<f64> = labels.iter().map(|l| mpl::extents(&mpl::layout(cr, l, fam, fs)).0).collect();
        // Rows as matplotlib lays them out: the ink height of the label and
        // "lp", at least `legend.handleheight`.
        let rows: Vec<(f64, f64)> = labels.iter().map(|l| mpl::ink_rows(&mpl::layout(cr, &format!("lp{l}"), fam, fs))).collect();
        let row_h = rows.iter().map(|r| r.1).fold(lg.handleheight * fs, f64::max);
        let pad = lg.borderpad * fs;
        let handle = (lg.handlelength + lg.handletextpad) * fs;
        let n = named.len() as f64;
        let size = (2.0 * pad + handle + widths.iter().copied().fold(0.0, f64::max), 2.0 * pad + n * row_h + (n - 1.0) * lg.labelspacing * fs);
        LegendBox { labels, rows, widths, row_h, pad, handle, size }
    }

    /// matplotlib's location codes 1–10, in its order for "best".
    fn spots(&self, st: &Style, f: &Frame) -> [(&'static str, f64, f64); 10] {
        let (bw, bh) = self.size;
        let gap = st.legend.borderaxespad * st.legend.fontsize;
        let (l, r, t, b) = (f.left + gap, f.right - gap - bw, f.top + gap, f.bottom - gap - bh);
        let (cx, cy) = ((f.left + f.right - bw) / 2.0, (f.top + f.bottom - bh) / 2.0);
        [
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
        ]
    }

    /// "best", as matplotlib scores it: data vertices inside the box, plus
    /// one for each line that crosses it; fewest wins, ties go to the first
    /// location. Also the score: 0 covers nothing.
    fn best(&self, st: &Style, f: &Frame, p: &Plot, obstacles: &[Rect]) -> ((&'static str, f64, f64), usize) {
        let (bw, bh) = self.size;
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
            let blocked = obstacles.iter().any(|o| x < o.0 + o.2 && x + bw > o.0 && y < o.1 + o.3 && y + bh > o.1);
            n + if blocked { 1_000_000 } else { 0 }
        };
        let spots = self.spots(st, f).map(|s| (s, score(s.1, s.2)));
        spots.into_iter().min_by_key(|s| s.1).expect("ten places")
    }

    /// Entry `i` with its handle at `x` and its middle at `y`.
    fn draw_entry(&self, cr: &cairo::Context, st: &Style, i: usize, e: &Entry, x: f64, y: f64) {
        let lg = &st.legend;
        let hl = lg.handlelength * lg.fontsize;
        mpl::set_color(cr, ink(st, e.ink));
        match e.handle {
            Handle::Line { dashed, width } => {
                let lw = width * st.line_width;
                cr.set_line_width(lw);
                if dashed {
                    cr.set_dash(&st.dashes(lw), 0.0);
                }
                cr.set_line_cap(st.line_cap(dashed));
                cr.move_to(x, y);
                cr.line_to(x + hl, y);
                cr.stroke().ok();
                cr.set_dash(&[], 0.0);
            }
            Handle::Ribbon => {
                cr.new_sub_path();
                cr.arc(x + hl / 2.0, y, RIBBON_DOT * lg.fontsize / 2.0, 0.0, std::f64::consts::TAU);
                cr.fill().ok();
            }
        }
        // Ink box centred on the row, as matplotlib centres it on the handle.
        let (ink_top, ink_h) = self.rows[i];
        let top = y - ink_h / 2.0 - ink_top;
        mpl::text(cr, &self.labels[i], &st.font_family, lg.fontsize, st.text_color, x + self.handle, top, Align::Start, Align::Start, false);
    }
}

/// Diameter of a ribbon's dot in the legend, of the font size.
const RIBBON_DOT: f64 = 0.75;

fn legend_frame(cr: &cairo::Context, st: &Style, (x, y, w, h): Rect) {
    let lg = &st.legend;
    if !lg.frameon {
        return;
    }
    rounded_rect(cr, x, y, w, h, if lg.fancybox { 0.2 * lg.fontsize } else { 0.0 });
    mpl::set_color(cr, with_alpha(lg.facecolor, lg.framealpha));
    cr.fill_preserve().ok();
    mpl::set_color(cr, with_alpha(lg.edgecolor, lg.framealpha));
    cr.set_line_width(lg.frame_linewidth);
    cr.stroke().ok();
}

/// The legend inside the axes; returns where, as a matplotlib location.
fn draw_legend(cr: &cairo::Context, st: &Style, f: &Frame, p: &Plot, named: &[Entry]) -> &'static str {
    let l = LegendBox::new(cr, st, named);
    let fixed = l.spots(st, f).into_iter().find(|s| s.0 == st.legend.loc);
    let (name, x, y) = fixed.unwrap_or_else(|| l.best(st, f, p, &obstacles(cr, p, st, f)).0);
    legend_frame(cr, st, (x, y, l.size.0, l.size.1));
    for (i, e) in named.iter().enumerate() {
        let row = i as f64 * (l.row_h + st.legend.labelspacing * st.legend.fontsize);
        l.draw_entry(cr, st, i, e, x + l.pad, y + l.pad + row + l.row_h / 2.0);
    }
    name
}

/// Gap between a legend above the axes and what is under it, of its font size.
const LEGEND_GAP: f64 = 0.4;

/// A legend above the axes needs no room round its text when it has no frame.
fn above_pad(st: &Style) -> f64 {
    if st.legend.frameon { st.legend.borderpad } else { 0.0 }
}

/// Where the entries of a legend in columns go: column by column, the first
/// ones an entry longer (matplotlib's `ncols`). (first entry, count) each.
fn legend_columns(entries: usize, columns: usize) -> Vec<(usize, usize)> {
    let mut first = 0;
    (0..columns)
        .map(|c| {
            let n = entries / columns + usize::from(c < entries % columns);
            first += n;
            (first - n, n)
        })
        .collect()
}

/// Size of a legend above the axes and its columns: as few rows as fit.
fn legend_above_size(cr: &cairo::Context, st: &Style, named: &[Entry], room: f64) -> (f64, f64, usize) {
    let l = LegendBox::new(cr, st, named);
    let (lg, n) = (&st.legend, named.len());
    let pad = 2.0 * above_pad(st) * lg.fontsize;
    let size = |rows: usize| {
        let columns = n.div_ceil(rows);
        let text: f64 = legend_columns(n, columns).iter().map(|&(a, k)| l.handle + l.widths[a..a + k].iter().copied().fold(0.0, f64::max)).sum();
        let w = pad + text + (columns - 1) as f64 * lg.columnspacing * lg.fontsize;
        (w, pad + rows as f64 * l.row_h + (rows - 1) as f64 * lg.labelspacing * lg.fontsize, columns)
    };
    (1..=n).map(size).find(|s| s.0 <= room).unwrap_or_else(|| size(n))
}

fn draw_legend_above(cr: &cairo::Context, st: &Style, named: &[Entry], columns: usize, at: Rect) {
    let l = LegendBox::new(cr, st, named);
    let lg = &st.legend;
    let pad = above_pad(st) * lg.fontsize;
    legend_frame(cr, st, at);
    let mut x = at.0 + pad;
    for (first, count) in legend_columns(named.len(), columns) {
        for k in 0..count {
            let y = at.1 + pad + k as f64 * (l.row_h + lg.labelspacing * lg.fontsize) + l.row_h / 2.0;
            l.draw_entry(cr, st, first + k, &named[first + k], x, y);
        }
        x += l.handle + l.widths[first..first + count].iter().copied().fold(0.0, f64::max) + lg.columnspacing * lg.fontsize;
    }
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

/// The space round a `tight` figure (`savefig.pad_inches`), pt.
const TIGHT_PAD: f64 = 7.2;

/// The largest axes of the plot's own shape that fit the style's figure size
/// with their labels and colour bar; the page is what they take.
fn layout_tight(cr: &cairo::Context, p: &Plot, title: &str, st: &Style) -> Row {
    let (w, h) = st.size_pt();
    let (xt, yt) = (&st.xtick, &st.ytick);
    let fam = st.font_family.as_str();
    let measure = |text: &str, size: f64| mpl::extents(&mpl::layout(cr, text, fam, size));
    let (x_min, x_max) = if p.xlim.1 > p.xlim.0 { p.xlim } else { (0.0, 1.0) };
    let (y_min, y_max) = y_limits(p, st);
    let xtl_h = if xt.labels { measure("0", xt.label_size).1 } else { 0.0 };
    let xlab_h = if p.xlabel.is_empty() { -st.label_pad } else { measure(&p.xlabel, st.label_size).1 };
    let ylab_h = if p.ylabel.is_empty() { -st.label_pad } else { measure(&p.ylabel, st.label_size).1 };
    let need_bottom = xlab_h + st.label_pad + xtl_h + xt.pad + tick_out(xt);
    let top = TIGHT_PAD + if title.is_empty() { yt.label_size / 2.0 } else { measure(title, st.title_size).1 + st.title_pad };
    let mapped = p.colorbar.as_ref().and_then(|l| mapped(p).map(|m| (l, m)));
    let (bar_w, bar_gap) = bar_size(st);
    // Ticks depend on the axes' size and the size on the ticks' labels.
    let (mut aw, mut ah) = (0.6 * w, 0.75 * h);
    let mut row = Row::default();
    for _ in 0..3 {
        let bins = |length: f64, size: f64, each: f64| ((length / (size * each)).floor() as usize).clamp(1, 9);
        let (x_ticks, x_step) = mpl::auto_ticks(x_min, x_max, bins(aw, xt.label_size, 3.0));
        let (y_ticks, y_step) = mpl::auto_ticks(y_min, y_max, bins(ah, yt.label_size, 2.0));
        let x_labels: Vec<String> = x_ticks.iter().map(|v| mpl::tick_label(*v, x_step)).collect();
        let y_labels: Vec<String> = y_ticks.iter().map(|v| mpl::tick_label(*v, y_step)).collect();
        let ytl_w = if yt.labels { y_labels.iter().map(|l| measure(l, yt.label_size).0).fold(0.0, f64::max) } else { 0.0 };
        let left = TIGHT_PAD + ylab_h + st.label_pad + ytl_w + yt.pad + tick_out(yt);
        let ticks = mapped.as_ref().map(|(_, (norm, _))| colorbar_ticks(*norm, ah, st));
        let right = TIGHT_PAD
            + match (&mapped, &ticks) {
                (Some((label, _)), Some(t)) => bar_gap + bar_w + colorbar_decor(cr, st, t, label),
                _ => x_labels.last().map_or(0.0, |l| measure(l, xt.label_size).0 / 2.0),
            };
        let (room_w, room_h) = ((w - left - right).max(20.0), (h - top - need_bottom - TIGHT_PAD).max(20.0));
        let scale = (room_w / (x_max - x_min)).min(room_h / (y_max - y_min));
        (aw, ah) = if p.aspect_equal { (scale * (x_max - x_min), scale * (y_max - y_min)) } else { (room_w, room_h) };
        let f = Frame { left, right: left + aw, top, bottom: top + ah, x_min, x_max, y_min, y_max, legend: None };
        let page = (left + aw + right, top + ah + need_bottom + TIGHT_PAD);
        let bar = ticks.zip(mapped.as_ref()).map(|(t, (label, _))| Bar::new(cr, st, label, t, (left + aw + bar_gap, top, bar_w, ah), page.1));
        let axes = Axes { f, x_ticks, x_step, x_labels, y_ticks, y_step, y_labels, xtl_h, ytl_w, first: true, title: title.to_string(), ylabel: fit_ylabel(cr, &p.ylabel, st, (f.top, f.bottom), page.1), xlabel: (st.label_size, left + 0.5 * aw) };
        row = Row { axes: vec![axes], page, bar, legend: None };
    }
    row
}

/// A picture with a legend above it and a colour bar beside it, in the
/// style of the plots: a Fermi surface.
pub struct Picture {
    /// Width / height of the picture.
    pub aspect: f64,
    /// (cycle colour, name).
    pub legend: Vec<(usize, String)>,
    /// (scale, colour map, label).
    pub bar: Option<(Norm, String, String)>,
}

/// Where the picture goes on its page, pt: the page (the style's figure size
/// at most, cut to what is on it) and the picture's box.
pub struct PicturePage {
    pub page: (f64, f64),
    pub picture: Rect,
    legend: Option<(Rect, usize)>,
    bar: Option<Bar>,
}

fn picture_entries(p: &Picture) -> Vec<Entry> {
    p.legend.iter().map(|(c, l)| Entry { label: l.clone(), ink: Ink::Cycle(*c), handle: Handle::Ribbon }).collect()
}

pub fn picture_page(cr: &cairo::Context, p: &Picture, st: &Style) -> PicturePage {
    let (w, h) = st.size_pt();
    let entries = picture_entries(p);
    let room = w - 2.0 * TIGHT_PAD;
    let legend = (!entries.is_empty()).then(|| legend_above_size(cr, st, &entries, room));
    let top = TIGHT_PAD + legend.map_or(0.0, |l| l.1 + LEGEND_GAP * st.legend.fontsize);
    let (bar_w, bar_gap) = bar_size(st);
    let height = h - top - TIGHT_PAD;
    let ticks = p.bar.as_ref().map(|(norm, _, label)| {
        let t = colorbar_ticks(*norm, 0.8 * height, st);
        let decor = colorbar_decor(cr, st, &t, label);
        (t, decor)
    });
    let beside = ticks.as_ref().map_or(0.0, |t| 2.0 * bar_gap + bar_w + t.1);
    let pw = (room - beside).min(height * p.aspect).max(20.0);
    let ph = pw / p.aspect;
    // The legend may be wider than the picture.
    let content = (pw + beside).max(legend.map_or(0.0, |l| l.0));
    let left = TIGHT_PAD + 0.5 * (content - pw - beside);
    let page = (content + 2.0 * TIGHT_PAD, top + ph + TIGHT_PAD);
    let bar = ticks.zip(p.bar.as_ref()).map(|((t, _), (_, _, label))| {
        Bar::new(cr, st, label, t, (left + pw + 2.0 * bar_gap, top + 0.1 * ph, bar_w, 0.8 * ph), page.1)
    });
    let legend = legend.map(|(lw, lh, columns)| ((TIGHT_PAD + 0.5 * (content - lw), TIGHT_PAD, lw, lh), columns));
    PicturePage { page, picture: (left, top, pw, ph), legend, bar }
}

/// Draw the page: its colour, the legend and the colour bar; `paint` draws
/// the picture into its box.
pub fn draw_picture(cr: &cairo::Context, p: &Picture, st: &Style, paint: &dyn Fn(&cairo::Context, Rect)) {
    let l = picture_page(cr, p, st);
    mpl::set_color(cr, st.figure_facecolor);
    cr.rectangle(0.0, 0.0, l.page.0, l.page.1);
    cr.fill().ok();
    paint(cr, l.picture);
    if let Some((at, columns)) = l.legend {
        draw_legend_above(cr, st, &picture_entries(p), columns, at);
    }
    if let (Some(bar), Some((norm, cmap, label))) = (&l.bar, &p.bar) {
        draw_colorbar(cr, st, (*norm, cmap), label, (false, false), bar);
    }
}

/// `draw_picture` into a PDF, SVG or PNG (by extension), at the style's
/// `savefig.dpi`.
pub fn save_picture(path: &std::path::Path, p: &Picture, st: &Style, paint: &dyn Fn(&cairo::Context, Rect)) -> Result<(), String> {
    let page = measuring().map(|cr| picture_page(&cr, p, st).page).ok_or("cannot measure the page")?;
    write_page(path, page, st, &|cr| draw_picture(cr, p, st, paint))
}

/// The page a row of panels is drawn on, pt: the style's figure size, less
/// what a `tight` map leaves of it.
pub fn page_size(panels: &[Plot], titles: &[String], st: &Style) -> (f64, f64) {
    // Only a map's page depends on its text.
    let drawn = panels.iter().any(|p| p.tight).then(measuring).flatten();
    drawn.map_or(st.size_pt(), |cr| layout(&cr, panels, titles, st).page)
}

/// A context to measure on, for a layout that is not drawn.
fn measuring() -> Option<cairo::Context> {
    let surface = cairo::RecordingSurface::create(cairo::Content::ColorAlpha, None).ok()?;
    cairo::Context::new(&surface).ok()
}

/// Write the figure as PDF, SVG or PNG (by extension), at the style's
/// `figure.figsize`; PNG at `savefig.dpi`, recorded in the file.
pub fn save(path: &std::path::Path, p: &Plot, st: &Style) -> Result<(), String> {
    save_row(path, std::slice::from_ref(p), &[], st)
}

/// `save` for a row of panels (`draw_row`).
pub fn save_row(path: &std::path::Path, panels: &[Plot], titles: &[String], st: &Style) -> Result<(), String> {
    write_page(path, page_size(panels, titles, st), st, &|cr| {
        draw_row(cr, panels, titles, st, None);
    })
}

/// A page of the size given (pt) as PDF, SVG or PNG.
fn write_page(path: &std::path::Path, (w, h): (f64, f64), st: &Style, draw: &dyn Fn(&cairo::Context)) -> Result<(), String> {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_lowercase();
    match ext.as_str() {
        "pdf" => {
            let s = cairo::PdfSurface::new(w, h, path).map_err(|e| e.to_string())?;
            let cr = cairo::Context::new(&s).map_err(|e| e.to_string())?;
            draw(&cr);
            s.finish();
        }
        "svg" => {
            let s = cairo::SvgSurface::new(w, h, Some(path)).map_err(|e| e.to_string())?;
            let cr = cairo::Context::new(&s).map_err(|e| e.to_string())?;
            draw(&cr);
            s.finish();
        }
        "png" => {
            let k = st.savefig_dpi / 72.0;
            let s = cairo::ImageSurface::create(cairo::Format::ARgb32, (k * w).round() as i32, (k * h).round() as i32)
                .map_err(|e| e.to_string())?;
            let cr = cairo::Context::new(&s).map_err(|e| e.to_string())?;
            cr.scale(k, k);
            draw(&cr);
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

/// A label for matplotlib: `<i>X</i>` becomes mathtext `$X$`, `<sub>X</sub>`
/// `$_\mathrm{X}$`, and a literal `$` is escaped.
fn mathtext(rich: &str) -> String {
    let mut out = String::new();
    let mut rest = rich;
    let plain = |s: &str| s.replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&").replace('$', "\\$").replace('\u{22a5}', "$\\perp$");
    // Math right after math is one formula: E<sub>F</sub> is $E_\mathrm{F}$.
    let mut open = false;
    loop {
        let next = ["<sub>", "<sup>", "<i>"].iter().filter_map(|t| rest.find(t).map(|i| (i, *t))).min();
        let Some((a, tag)) = next else { break };
        let after = &rest[a + tag.len()..];
        let close = format!("</{}", &tag[1..]);
        let b = after.find(&close).unwrap_or(after.len());
        let inner = plain(&after[..b]);
        if a > 0 || !open {
            out.push_str(&plain(&rest[..a]));
            out.push('$');
        } else {
            out.pop();
        }
        out.push_str(&match tag {
            "<sub>" => format!("_\\mathrm{{{inner}}}$"),
            "<sup>" => format!("^\\mathrm{{{inner}}}$"),
            _ => format!("{inner}$"),
        });
        open = true;
        rest = after.get(b + close.len()..).unwrap_or("");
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

fn color_py(st: &Style, i: Ink) -> String {
    match i {
        Ink::Cycle(k) => py(&format!("C{}", st.cycle_places[k % st.cycle_places.len().max(1)])),
        Ink::Text => "plt.rcParams[\"text.color\"]".to_string(),
    }
}

/// The plot as a matplotlib script plus its data. The script reads
/// `<stem>.csv` (lines: x columns, then one column per line, NaN where a
/// line breaks) and `<stem>.ribbon.csv` (series, x, y, width) beside
/// it, applies the same style with `plt.style.use` and draws the same
/// figure with CView's limits and legend place. It sets no figure size
/// (that is the style's) and saves `<stem>.pdf` beside itself.
pub fn script(p: &Plot, st: &Style, style_spec: &str) -> Script {
    script_row(std::slice::from_ref(p), &[], st, style_spec)
}

/// The script's lines for a map's outline, contours and atoms.
fn script_map(s: &mut String, p: &Plot, st: &Style) {
    if p.contours.is_none() && p.atoms.is_empty() && p.outline.is_empty() {
        return;
    }
    // Laid out, to put the names and values where CView does.
    let drawn = measuring().and_then(|cr| {
        let f = layout(&cr, std::slice::from_ref(p), &[], st).axes.first()?.f;
        Some((cr, f))
    });
    if p.outline.len() > 2 {
        let points: Vec<String> = p.outline.iter().map(|q| format!("({:.5}, {:.5})", q.0, q.1)).collect();
        s.push_str(&format!(
            "cell = plt.Polygon([{}], closed=True, fill=False,\n\
             \x20                  ec=plt.rcParams[\"{}\"], lw=max(plt.rcParams[\"axes.linewidth\"], 0.5))\nax.add_patch(cell)\n",
            points.join(", "),
            if outline_color(st) == st.axes_edgecolor { "axes.edgecolor" } else { "text.color" }
        ));
        if p.clip_to_outline && p.heatmap.as_ref().is_some_and(|h| !h.hidden) {
            s.push_str("mesh.set_clip_path(cell)\n");
        }
    }
    if let Some(c) = p.contours.as_ref().filter(|c| c.levels.iter().any(|l| !l.paths.is_empty())) {
        let hex = |c: (f64, f64, f64)| {
            let q = |v: f64| (v.clamp(0.0, 1.0) * 255.0).round() as u8;
            format!("#{:02x}{:02x}{:02x}", q(c.0), q(c.1), q(c.2))
        };
        let list = |f: &dyn Fn(&ContourLevel) -> String| c.levels.iter().map(f).collect::<Vec<_>>().join(", ");
        s.push_str(&format!(
            "levels = [{}]\n\
             lines = ax.contour(x, y, z, levels=levels, linewidths={},\n\
             \x20                  colors=[{}],\n\
             \x20                  linestyles=[{}])\n",
            list(&|l| pyf(l.value)),
            pyf(c.width),
            list(&|l| py(&hex(l.color))),
            list(&|l| py(if l.dashed { "--" } else { "-" })),
        ));
        if p.clip_to_outline && p.outline.len() > 2 {
            s.push_str("lines.set_clip_path(cell)\n");
        }
        if let Some((cr, f)) = drawn.as_ref().filter(|_| c.labels) {
            let at = contour_labels(cr, f, p, c, st);
            if !at.is_empty() {
                let texts: Vec<String> = at.iter().map(|b| format!("levels[{}]: {}", b.level, py(&mathtext(&c.levels[b.level].label)))).collect();
                let points: Vec<String> = at.iter().map(|b| format!("({:.4}, {:.4})", b.x, b.y)).collect();
                s.push_str(&format!(
                    "ax.clabel(lines, levels=[{}], fmt={{{}}},\n\
                     \x20         manual=[{}], fontsize={:.3})\n",
                    at.iter().map(|b| format!("levels[{}]", b.level)).collect::<Vec<_>>().join(", "),
                    texts.join(", "),
                    points.join(", "),
                    contour_label_size(st)
                ));
            }
        }
    }
    if !p.bonds.is_empty() {
        let list: Vec<String> = p.bonds.iter().map(|(a, b)| format!("(({:.4}, {:.4}), ({:.4}, {:.4}))", a.0, a.1, b.0, b.1)).collect();
        s.push_str(&format!(
            "from matplotlib.patheffects import withStroke\n\nfor a, b in [{}]:\n\
             \x20   ax.plot((a[0], b[0]), (a[1], b[1]), \"-\", lw={}, color=plt.rcParams[\"text.color\"], solid_capstyle=\"butt\", zorder=3,\n\
             \x20           clip_on=False, path_effects=[withStroke(linewidth={}, foreground=plt.rcParams[\"figure.facecolor\"])])\n",
            list.join(", "),
            pyf(BOND),
            pyf(BOND + HALO)
        ));
    }
    if !p.atoms.is_empty() {
        s.push_str("from matplotlib.patheffects import withStroke\n\natoms = [  # x, y, colour, name, its place, atom in the plane\n");
        let sides = drawn.as_ref().map(|(cr, f)| atom_names(cr, f, p, st)).unwrap_or_default();
        for (i, a) in p.atoms.iter().enumerate() {
            let at = sides.get(i).copied().flatten();
            let q = |v: f64| (v.clamp(0.0, 1.0) * 255.0).round() as u8;
            s.push_str(&format!(
                "    ({:.4}, {:.4}, \"#{:02x}{:02x}{:02x}\", {}, {}, {}),\n",
                a.x,
                a.y,
                q(a.color.0),
                q(a.color.1),
                q(a.color.2),
                py(if at.is_some() { &a.label } else { "" }),
                match at.unwrap_or_default() {
                    (false, false) => "(1, \"left\", \"bottom\")",
                    (true, false) => "(-1, \"right\", \"bottom\")",
                    (false, true) => "(1, \"left\", \"top\")",
                    (true, true) => "(-1, \"right\", \"top\")",
                },
                if a.open { "False" } else { "True" }
            ));
        }
        s.push_str(&format!(
            "]\ntext, page = plt.rcParams[\"text.color\"], plt.rcParams[\"figure.facecolor\"]\nfor ax_x, ax_y, colour, name, (side, ha, va), on_plane in atoms:\n\
             \x20   ax.plot(ax_x, ax_y, \"o\", ms={ms}, mfc=colour if on_plane else \"none\", mec=text if on_plane else colour,\n\
             \x20           mew={edge} if on_plane else {wide}, clip_on=False, zorder=4,\n\
             \x20           path_effects=[withStroke(linewidth={rim}, foreground=page)])\n\
             \x20   ax.annotate(name, (ax_x, ax_y), xytext=(side * {off}, 0), textcoords=\"offset points\",\n\
             \x20               ha=ha, va=va, fontsize=plt.rcParams[\"xtick.labelsize\"], zorder=5,\n\
             \x20               color=text, path_effects=[withStroke(linewidth={halo}, foreground=page)])\n",
            ms = pyf(atom_size(st)),
            edge = pyf(ATOM_EDGE),
            wide = pyf(2.0 * ATOM_EDGE),
            rim = pyf(ATOM_EDGE + HALO),
            halo = pyf(HALO),
            off = pyf(atom_size(st) / 2.0 + ATOM_GAP),
        ));
    }
}

/// Arguments for a label that is smaller or off the middle of its axes,
/// which it is only where the page is too low for it (`fit_ylabel`).
fn fitted_label(st: &Style, (size, y): (f64, f64), (top, bottom): (f64, f64)) -> String {
    let at = (bottom - y) / (bottom - top).max(1.0);
    let size = if size < st.label_size - 1e-6 { format!(", fontsize={size:.3}") } else { String::new() };
    size + &if (at - 0.5).abs() > 0.005 { format!(", y={at:.4}") } else { String::new() }
}

/// The script's function for fat bands.
const RIBBONS_PY: &str = r#"points = np.genfromtxt(here.with_name(here.stem + ".ribbon.csv"), delimiter=",", skip_header=1, ndmin=2)


def ribbon(series):
    """The bands of a series in short pieces: their ends, width and value."""
    p = points[points[:, 0] == series, 1:]
    a, step = p[:-1], (p[1:] - p[:-1]) / 3
    t = np.arange(3)[:, None, None]
    ends = np.stack([(a + t * step)[..., :2], (a + (t + 1) * step)[..., :2]], axis=2).reshape(-1, 2, 2)
    middle = (a + (t + 0.5) * step).reshape(-1, p.shape[1])
    keep = np.isfinite(middle[:, 2])
    return ends[keep], middle[keep, 2], middle[keep, -1]

"#;

/// The script's lines for one panel's ribbons, by their number in the file.
fn script_ribbons(s: &mut String, sets: &[(usize, &Ribbon)], st: &Style) {
    let Some((first, b)) = sets.first() else { return };
    if let Some(v) = &b.values {
        let (class, (lo, hi)) = (if matches!(v.norm, Norm::Log { .. }) { "LogNorm" } else { "Normalize" }, v.norm.range());
        let cmap = if v.cmap.is_empty() { String::new() } else { format!(", cmap={}", py(&v.cmap)) };
        s.push_str(&format!(
            "ends, width, value = ribbon({first})\n\
             top = np.argsort(np.abs(value))  # the strongest last, over the others\n\
             ribbons = ax.add_collection(LineCollection(ends[top], linewidths=width[top], array=value[top]{cmap},\n\
             \x20                                         norm={class}(vmin={}, vmax={}), capstyle=\"round\", zorder=1))\n",
            pyf(lo),
            pyf(hi)
        ));
        return;
    }
    let list = |f: &dyn Fn(&(usize, &Ribbon)) -> String| sets.iter().map(f).collect::<Vec<_>>().join(", ");
    s.push_str(&format!(
        "sets = [ribbon(i) for i in ({},)]\n\
         ends, width = (np.concatenate([b[k] for b in sets]) for k in (0, 1))\n\
         colours = np.repeat([{}], [len(b[1]) for b in sets])\n\
         top = np.argsort(-width)  # the widest first, under the others\n\
         ax.add_collection(LineCollection(ends[top], linewidths=width[top], colors=colours[top], capstyle=\"round\", zorder=1))\n",
        list(&|b| b.0.to_string()),
        list(&|b| color_py(st, b.1.ink)),
    ));
    for (_, b) in sets {
        if let Some(name) = &b.label {
            s.push_str(&format!(
                "ax.plot([], [], \"o\", color={}, mew=0, ms={}, label={})\n",
                color_py(st, b.ink),
                pyf(RIBBON_DOT * st.legend.fontsize),
                py(&mathtext(&mpl::escape_label(name)))
            ));
        }
    }
}

/// The script's lines for the band edges and the gap.
fn script_gap(s: &mut String, cr: &cairo::Context, f: &Frame, p: &Plot, st: &Style) {
    if !p.dots.is_empty() || !p.gaps.is_empty() {
        s.push_str("from matplotlib.patheffects import withStroke\n\n");
    }
    if !p.dots.is_empty() {
        let list = |k: fn(&(f64, f64)) -> f64| p.dots.iter().map(|d| pyf(k(d))).collect::<Vec<_>>().join(", ");
        s.push_str(&format!(
            "ax.plot([{}], [{}], \"o\", ms={DOT}, color=plt.rcParams[\"text.color\"], mew=0, clip_on=False, zorder=5,\n\
             \x20       path_effects=[withStroke(linewidth=2 * max(plt.rcParams[\"axes.linewidth\"], 0.5), foreground=plt.rcParams[\"axes.facecolor\"])])\n",
            list(|d| d.0),
            list(|d| d.1)
        ));
    }
    for g in &p.gaps {
    if g.arrow {
        s.push_str(&format!(
            "ax.annotate(\"\", ({}, {}), xytext=({}, {}), zorder=4,\n\
             \x20           arrowprops=dict(arrowstyle=\"<->\", mutation_scale=8, shrinkA={shrink}, shrinkB={shrink},\n\
             \x20                           color=plt.rcParams[\"text.color\"], lw=max(plt.rcParams[\"axes.linewidth\"], 0.5)))\n",
            pyf(g.to.0),
            pyf(g.to.1),
            pyf(g.from.0),
            pyf(g.from.1),
            shrink = 0.5 * DOT + 1.5,
        ));
    }
    let off = gap_text(cr, f, g, st);
    s.push_str(&format!(
        "ax.annotate({}, ({:.6}, {:.6}), xytext=({off:.2}, 0), textcoords=\"offset points\", ha=\"{}\", va=\"center\", zorder=5,\n\
         \x20           fontsize=plt.rcParams[\"legend.fontsize\"],\n\
         \x20           path_effects=[withStroke(linewidth={}, foreground=plt.rcParams[\"axes.facecolor\"])]{})\n",
        py(&mathtext(&g.text)),
        0.5 * (g.from.0 + g.to.0),
        0.5 * (g.from.1 + g.to.1),
        if off > 0.0 { "left" } else if off < 0.0 { "right" } else { "center" },
        pyf(1.5 * HALO),
        if off == 0.0 { ",\n            bbox=dict(boxstyle=\"square,pad=0.1\", fc=plt.rcParams[\"axes.facecolor\"], ec=\"none\")" } else { "" },
    ));
    }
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
    let ribbons: Vec<(usize, &Ribbon)> = panels.iter().enumerate().flat_map(|(i, p)| p.ribbons.iter().map(move |b| (i, b))).collect();
    let valued = ribbons.iter().any(|(_, b)| b.values.is_some());
    if !ribbons.is_empty() {
        let mut out = String::from(if valued { "series,x,y,width,value\n" } else { "series,x,y,width\n" });
        let num = |v: f64| if v.is_finite() { format!("{v:.6e}") } else { "nan".into() };
        for (i, (_, b)) in ribbons.iter().enumerate() {
            for (j, ((x, y), w)) in b.x.iter().zip(&b.y).zip(&b.width).enumerate() {
                let value = b.values.as_ref().and_then(|v| v.v.get(j)).copied().unwrap_or(f64::NAN);
                let value = if valued { format!(",{}", num(value)) } else { String::new() };
                out.push_str(&format!("{i},{},{},{}{value}\n", num(*x), num(*y), num(*w)));
            }
        }
        files.push((".ribbon.csv".to_string(), out));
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

    // CView's layout: where it put each legend (loc "best" resolved: its own
    // search heeds the notes, matplotlib's does not), the tags it had room
    // for, and what it fitted.
    let measured = measuring();
    let row = measured.as_ref().map(|cr| layout(cr, panels, titles, st)).unwrap_or_default();
    let above = row.legend.map(|l| l.1);
    let place = |i: usize| -> Option<&'static str> {
        let (cr, p, f) = (measured.as_ref()?, panels.get(i)?, row.axes.get(i)?.f);
        let l = LegendBox::new(cr, st, &legend_entries(p, st));
        (st.legend.loc == "best").then(|| l.best(st, &f, p, &obstacles(cr, p, st, &f)).0 .0)
    };
    let tags = |i: usize| -> Vec<&Tag> {
        let (Some(cr), Some(p), Some(a)) = (measured.as_ref(), panels.get(i), row.axes.get(i)) else { return Vec::new() };
        placed_tags(cr, p, st, &a.f).into_iter().map(|t| t.0).collect()
    };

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
    let mut data: Vec<&str> = Vec::new();
    if !lines.is_empty() {
        data.push(".csv: one column per line, the file's own values; NaN breaks a line");
    }
    if !ribbons.is_empty() {
        data.push(if valued {
            ".ribbon.csv: series, x, y, width in pt, value shown as colour; NaN between bands"
        } else {
            ".ribbon.csv: series, x, y, width in pt; NaN between bands"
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
    if !ribbons.is_empty() {
        s.push_str("from matplotlib.collections import LineCollection\n");
    }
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
    if !ribbons.is_empty() {
        s.push_str(RIBBONS_PY);
    }
    // A map's axes are placed by numbers (below); otherwise matplotlib fits
    // them to the labels as CView does.
    let tight = n == 1 && panels[0].tight;
    let fit = if tight || st.constrained { "" } else { "layout=\"constrained\"" };
    if n <= 1 {
        s.push_str(&format!("\nfig, ax = plt.subplots({fit})\n"));
    } else {
        let fit = if fit.is_empty() { String::new() } else { format!(", {fit}") };
        let widths = if panels.iter().any(|p| share(p) != share(&panels[0])) {
            format!(", width_ratios=[{}]", panels.iter().map(|p| pyf(share(p))).collect::<Vec<_>>().join(", "))
        } else {
            String::new()
        };
        s.push_str(&format!("\nfig, axs = plt.subplots(1, {n}, sharey=True{widths}{fit})\n"));
    }
    let (y0, y1) = row.axes.first().map_or((0.0, 1.0), |a| (a.f.y_min, a.f.y_max));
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
            if hm.smooth {
                s.push_str(&format!(
                    "grid = np.genfromtxt(here.with_name(here.stem + {}), delimiter=\",\")\n\
                     x, y, z = grid[0, 1:], grid[1:, 0], grid[1:, 1:]\n\
",
                    py(&map_suffix(pi))
                ));
                if !hm.hidden {
                    s.push_str(&format!(
                        "dx, dy = (x[1] - x[0]) / 2, (y[1] - y[0]) / 2  # samples sit at pixel centres\n\
                         mesh = ax.imshow(z, origin=\"lower\", extent=(x[0] - dx, x[-1] + dx, y[0] - dy, y[-1] + dy),\n\
                         \x20                interpolation=\"bilinear\", norm={norm}{cmap})\n"
                    ));
                }
            } else {
            s.push_str(&format!(
                "grid = np.genfromtxt(here.with_name(here.stem + {}), delimiter=\",\")\n\
                 mesh = ax.pcolormesh(grid[0, 1:], grid[1:, 0], grid[1:, 1:], shading=\"nearest\", norm={norm}{cmap}, rasterized=True)\n",
                py(&map_suffix(pi))
            ));
            }
        }
        script_map(&mut s, p, st);
        // Lines, consecutive unnamed ones of one look in one call
        // (`ax.plot(x, Y)` draws each column of Y).
        let idx: Vec<usize> = (0..lines.len()).filter(|&g| lines[g].0 == pi).collect();
        let same = |ga: usize, gb: usize| {
            let (a, b) = (lines[ga].1, lines[gb].1);
            x_col[ga] == x_col[gb] && a.ink == b.ink && a.dashed == b.dashed && a.width == b.width && !a.fill && !b.fill && a.mirrored == b.mirrored && b.label.is_none()
        };
        let mut i = 0;
        while i < idx.len() {
            let g = idx[i];
            let l = lines[g].1;
            let x = format!("data[:, {}]", x_col[g]);
            let col = xs.len() + g;
            let neg = if l.mirrored { "-" } else { "" };
            let color = color_py(st, l.ink);
            let mut ls = String::from(if dashed(l, st) { ", ls=\"--\"" } else { "" });
            if l.width != 1.0 {
                ls.push_str(&format!(", lw={} * plt.rcParams[\"lines.linewidth\"]", pyf(l.width)));
            }
            // Sideways: the values run along x.
            let xy = |columns: String| if p.sideways { format!("{neg}data[:, {columns}], {x}") } else { format!("{x}, {neg}data[:, {columns}]") };
            if l.fill {
                let f = if p.sideways { "fill_betweenx" } else { "fill_between" };
                s.push_str(&format!("ax.{f}({x}, {neg}data[:, {col}], color={color}, alpha={}, lw=0)\n", pyf(fill_alpha(l.ink))));
            }
            let label = l.label.as_deref().map_or(String::new(), |t| format!(", label={}", py(&mathtext(&mpl::escape_label(t)))));
            s.push_str(&format!("ax.plot({}, color={color}{ls}{label})\n", xy(col.to_string())));
            let mut j = i + 1;
            while j < idx.len() && idx[j] == idx[j - 1] + 1 && same(g, idx[j]) {
                j += 1;
            }
            match j - (i + 1) {
                0 => {}
                1 => s.push_str(&format!("ax.plot({}, color={color}{ls})\n", xy((col + 1).to_string()))),
                k => s.push_str(&format!("ax.plot({}, color={color}{ls})\n", xy(format!("{}:{}", col + 1, col + 1 + k)))),
            }
            i = j;
        }
        script_ribbons(&mut s, &ribbons.iter().enumerate().filter(|(_, (j, _))| *j == pi).map(|(i, (_, b))| (i, *b)).collect::<Vec<_>>(), st);
        let ref_lw = "max(plt.rcParams[\"axes.linewidth\"], 0.5)";
        let dash_color = if reference_color(p, st) == st.text_color { "plt.rcParams[\"text.color\"]" } else { "\"white\"" };
        for (refs, f) in [(&p.hlines, "axhline"), (&p.vlines, "axvline")] {
            for r in refs.iter() {
                if r.dashed {
                    s.push_str(&format!("ax.{f}({}, color={dash_color}, ls=\"--\", lw={ref_lw})\n", pyf(r.at)));
                } else if f == "axvline" {
                    // Guides, over a map but under the curves.
                    s.push_str(&format!(
                        "ax.axvline({}, color=plt.rcParams[\"grid.color\"], lw=plt.rcParams[\"grid.linewidth\"], alpha=plt.rcParams[\"grid.alpha\"], zorder={})\n",
                        pyf(r.at),
                        if p.heatmap.is_some() { "1.1" } else { "0.9" }
                    ));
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
        for t in tags(pi) {
            s.push_str(&format!(
                "ax.annotate({}, ({}, {}), xytext=(0, {TAG_GAP}), textcoords=\"offset points\", rotation=90,\n\
                 \x20           ha=\"center\", va=\"bottom\", fontsize=plt.rcParams[\"xtick.labelsize\"])\n",
                py(&mathtext(&mpl::escape(&t.text))),
                pyf(t.x),
                pyf(t.y)
            ));
        }
        if let (Some(cr), Some(a)) = (measured.as_ref(), row.axes.get(pi)) {
            script_gap(&mut s, cr, &a.f, p, st);
        }
        if p.heatmap.as_ref().is_some_and(|h| h.smooth) && st.grid {
            s.push_str("ax.grid(False)\n");
        }
        s.push_str(&format!("ax.set_xlim({}, {})\n", pyf(p.xlim.0), pyf(p.xlim.1)));
        if pi == 0 {
            s.push_str(&format!("ax.set_ylim({}, {})\n", pyf(y0), pyf(y1)));
            if let (Some(most), Some(a)) = (p.y_ticks_to, row.axes.first()) {
                s.push_str(&format!("ax.set_yticks([{}])\n", a.y_ticks.iter().map(|t| pyf(*t)).collect::<Vec<_>>().join(", ")));
                if st.ytick.minor_visible {
                    s.push_str(&format!("ax.set_yticks([t for t in ax.get_yticks(minor=True) if t <= {}], minor=True)\n", pyf(most)));
                }
            }
        }
        if let Some(ticks) = &p.xticks {
            s.push_str(&format!(
                "ax.set_xticks([{}], [{}])\nax.xaxis.set_minor_locator(NullLocator())\n",
                ticks.iter().map(|t| pyf(t.0)).collect::<Vec<_>>().join(", "),
                ticks.iter().map(|t| py(&mathtext(&mpl::escape(&t.1)))).collect::<Vec<_>>().join(", ")
            ));
        }
        if !p.xlabel.is_empty() {
            let mut fitted = String::new();
            if let Some(a) = row.axes.get(pi) {
                let at = (a.xlabel.1 - a.f.left) / (a.f.right - a.f.left).max(1.0);
                if a.xlabel.0 < st.label_size - 1e-6 {
                    fitted.push_str(&format!(", fontsize={:.3}", a.xlabel.0));
                }
                if (at - 0.5).abs() > 0.005 {
                    fitted.push_str(&format!(", x={at:.4}"));
                }
            }
            s.push_str(&format!("ax.set_xlabel({}{fitted})\n", py(&mathtext(&p.xlabel))));
        }
        if p.aspect_equal {
            s.push_str("ax.set_aspect(\"equal\")\n");
        }
        if pi == 0 {
            let fitted = row.axes.first().map_or(String::new(), |a| fitted_label(st, a.ylabel, (a.f.top, a.f.bottom)));
            s.push_str(&format!("ax.set_ylabel({}{fitted})\n", py(&mathtext(&p.ylabel))));
        }
        if let Some(t) = titles.get(pi).filter(|t| !t.is_empty()) {
            s.push_str(&format!("ax.set_title({})\n", py(&mathtext(t))));
        }
        if above.is_none() && legend_entries(p, st).len() >= 2 {
            match place(pi) {
                Some(loc) => s.push_str(&format!("ax.legend(loc={})\n", py(loc))),
                None => s.push_str("ax.legend()\n"),
            }
        }
    }
    if let Some(columns) = above {
        let pad = if st.legend.frameon { "" } else { ", borderpad=0" };
        let titled = titles.iter().any(|t| !t.is_empty());
        s.push_str(&if n == 1 && !titled {
            format!("ax.legend(loc=\"lower center\", bbox_to_anchor=(0.5, 1), ncols={columns}, borderaxespad={LEGEND_GAP}{pad})\n")
        } else {
            format!("fig.legend(loc=\"outside upper center\", ncols={columns}{pad})\n")
        });
    }
    if let (Some((_, _, label, extend)), Some(bar), Some(a)) = (row_bar(panels), &row.bar, row.axes.last()) {
        // Beside the axes and as high as they are, at CView's proportions.
        let mesh = if panels.iter().any(|p| p.heatmap.is_some()) { "mesh" } else { "ribbons" };
        let extend = match extend {
            (false, false) => "",
            (true, false) => ", extend=\"min\"",
            (false, true) => ", extend=\"max\"",
            (true, true) => ", extend=\"both\"",
        };
        let aw = a.f.right - a.f.left;
        s.push_str(&format!(
            "cax = ax.inset_axes([{:.4}, 0, {:.4}, 1])\nfig.colorbar({mesh}, cax=cax, label={}{extend})\n",
            1.0 + (bar.at.0 - a.f.right) / aw,
            bar.at.2 / aw,
            py(&mathtext(label))
        ));
        let fitted = fitted_label(st, bar.label, (bar.at.1, bar.at.1 + bar.at.3));
        if !fitted.is_empty() {
            s.push_str(&format!("cax.yaxis.label.set({})\n", fitted.trim_start_matches(", ")));
        }
    }
    if let (true, Some(a)) = (tight, row.axes.first()) {
        let ((w, h), f) = (st.size_pt(), a.f);
        s.push_str(&format!(
            "ax.set_position([{:.5}, {:.5}, {:.5}, {:.5}])  # as large as the figure allows; the page is cut to it\n",
            f.left / w,
            1.0 - f.bottom / h,
            (f.right - f.left) / w,
            (f.bottom - f.top) / h
        ));
    }
    let tight = if tight { format!(", bbox_inches=\"tight\", dpi={}", st.savefig_dpi) } else { String::new() };
    s.push_str(&format!("\nfig.savefig(here.with_suffix(\".pdf\"){tight})\n"));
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
                Line { x: x.clone(), y: bump(0.0), ink: Ink::Text, label: Some("Total".into()), readout: Some("Total \u{2191}".into()), fill: true, mirrored: false, dashed: false, width: 1.0 },
                Line {
                    x: x.clone(),
                    y: bump(1.0).iter().map(|v| -v).collect(),
                    ink: Ink::Text,
                    label: None,
                    readout: Some("Total \u{2193}".into()),
                    fill: true,
                    mirrored: true,
                    dashed: false,
                    width: 1.0,
                },
                Line { x: x.clone(), y: bump(-1.0), ink: Ink::Cycle(0), label: Some("Fe".into()), readout: Some("Fe".into()), fill: false, mirrored: false, dashed: false, width: 1.0 },
            ],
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
            ribbons: vec![Ribbon {
                x: vec![0.0, 1.0, f64::NAN],
                y: vec![-1.0, -0.5, f64::NAN],
                width: vec![5.0, 0.0, f64::NAN],
                ink: Ink::Cycle(2),
                label: Some("Ti d<sub>xy</sub>".into()),
                values: None,
            }],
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
        assert!(f.legend.is_some(), "a line and a ribbon make a legend");
        let out = script(&p, &Style::default(), "default");
        // The three unnamed bands after the named one go in one call.
        assert!(out.py.contains("ax.plot(data[:, 0], data[:, 2:5], color=\"C0\")"), "{}", out.py);
        assert!(out.py.contains("ax.set_xticks([0.0, 1.0, 2.0], [\"\u{0393}\", \"M|K\", \"\u{0393}\"])"));
        assert!(out.py.contains("NullLocator()") && !out.py.contains("set_xlabel"));
        assert!(out.py.contains("ax.axhline(0.0, color=plt.rcParams[\"text.color\"], ls=\"--\""));
        assert!(out.py.contains("np.repeat([\"C2\"], ") && out.py.contains("LineCollection("), "{}", out.py);
        assert!(out.py.contains("ax.axvline(1.0, color=plt.rcParams[\"grid.color\"]"));
        assert!(out.py.contains("label=\"Ti d$_\\\\mathrm{xy}$\""), "{}", out.py);
        assert_eq!(out.files.len(), 2);
        assert_eq!(out.files[1].1, "series,x,y,width\n0,0.000000e0,-1.000000e0,5.000000e0\n0,1.000000e0,-5.000000e-1,0.000000e0\n0,nan,nan,nan\n");
        assert!(out.files[0].1.lines().nth(3).unwrap().contains("nan"), "the break is a NaN row");
    }

    fn context() -> cairo::Context {
        measuring().unwrap()
    }

    #[test]
    fn a_legend_that_would_cover_a_curve_goes_above() {
        let st = Style::default();
        let x = Rc::new((0..200).map(|k| k as f64 / 199.0).collect::<Vec<f64>>());
        // Curves all over the axes, and in their lower half only.
        let wave = |i: usize, top: f64| Line {
            label: Some(format!("l{i}")),
            ..Line::plain(x.clone(), x.iter().map(|v| top * (0.5 + 0.5 * (40.0 * v + i as f64).sin())).collect(), Ink::Cycle(i))
        };
        let plot = |top: f64| Plot { xlim: (0.0, 1.0), ylim: Some((0.0, 1.0)), lines: (0..3).map(|i| wave(i, top)).collect(), ..Default::default() };
        let (full, half) = (plot(1.0), plot(0.4));
        let cr = context();
        let (above, inside) = (layout(&cr, std::slice::from_ref(&full), &[], &st), layout(&cr, std::slice::from_ref(&half), &[], &st));
        let ((_, y, _, h), columns) = above.legend.expect("no free place inside");
        assert!(columns == 3 && y + h < above.axes[0].f.top, "one row, clear of the axes");
        assert!(inside.legend.is_none());
        assert!(inside.axes[0].f.top < above.axes[0].f.top);
        assert!(draw(&cr, &half, &st, None).legend.is_some());
        let py = script(&full, &st, "default").py;
        assert!(py.contains("bbox_to_anchor=(0.5, 1), ncols=3") && py.contains("plt.subplots(layout=\"constrained\")"), "{py}");
        assert!(script(&half, &st, "default").py.contains("ax.legend(loc=\"upper right\")"));
        // A style that names a place keeps it.
        let mut fixed = st.clone();
        fixed.legend.loc = "lower left".into();
        assert!(layout(&cr, std::slice::from_ref(&full), &[], &fixed).legend.is_none());
    }

    #[test]
    fn legend_columns_fill_like_matplotlibs() {
        assert_eq!(legend_columns(5, 3), vec![(0, 2), (2, 2), (4, 1)]);
        assert_eq!(legend_columns(3, 3), vec![(0, 1), (1, 1), (2, 1)]);
    }

    #[test]
    fn nothing_leaves_a_small_page() {
        let st = Style { figsize: (2.0, 1.5), ..Default::default() };
        let mut p = map();
        (p.tight, p.aspect_equal) = (false, false);
        p.ylabel = "A label much longer than the page is high (units)".into();
        p.colorbar = Some(p.ylabel.clone());
        let row = layout(&context(), std::slice::from_ref(&p), &[], &st);
        let (w, h) = st.size_pt();
        let bar = row.bar.unwrap();
        for (size, y) in [row.axes[0].ylabel, bar.label] {
            let long = mpl::extents(&mpl::layout(&context(), &p.ylabel, &st.font_family, size)).0;
            assert!(size < st.label_size && y - long / 2.0 >= 1.9 && y + long / 2.0 <= h - 1.9);
        }
        assert!(bar.at.0 + bar.at.2 < w && row.axes[0].f.right < bar.at.0);
        assert!(script(&p, &st, "default").py.contains("cax.yaxis.label.set(fontsize="));
    }

    #[test]
    fn wide_ribbons_lie_under_narrow_ones() {
        let band = |w: f64| Ribbon { x: vec![0.0, 1.0], y: vec![0.0, 0.0], width: vec![w, w], ..Default::default() };
        let p = Plot { xlim: (0.0, 1.0), ylim: Some((-1.0, 1.0)), ribbons: vec![band(2.0), band(5.0), band(0.5 * RIBBON_MIN)], ..Default::default() };
        let f = Frame { x_max: 1.0, y_min: -1.0, y_max: 1.0, ..Default::default() };
        let widths: Vec<f64> = ribbon_pieces(&p, &Style::default(), &f).iter().map(|p| p.2).collect();
        assert_eq!(widths, [5.0, 2.0], "the faintest is left out");
        // A width that changes does so in steps.
        let p = Plot { ribbons: vec![Ribbon { width: vec![1.0, 5.0], ..band(1.0) }], ..p };
        let widths: Vec<f64> = ribbon_pieces(&p, &Style::default(), &f).iter().map(|p| p.2).collect();
        assert_eq!(widths, [4.5, 3.5, 2.5, 1.5]);
    }

    #[test]
    fn panels_take_their_share_and_sideways_lines_run_up() {
        let line = Line { fill: true, ..Line::plain(Rc::new(vec![-1.0, 0.0, 1.0]), vec![0.0, 4.0, 0.0], Ink::Cycle(0)) };
        let base = || Plot { xlim: (0.0, 5.0), ylim: Some((-1.0, 1.0)), ..Default::default() };
        let row = [base(), Plot { share: 0.5, sideways: true, lines: vec![line], xlabel: "A label much too long for so narrow a panel as this".into(), ..base() }];
        let st = Style::default();
        let (w, h) = st.size_pt();
        let l = layout(&context(), &row, &[], &st);
        let width = |k: usize| l.axes[k].f.right - l.axes[k].f.left;
        assert!((width(1) / width(0) - 0.5).abs() < 1e-9);
        assert!(l.axes[1].xlabel.0 < st.label_size && l.axes[1].f.right < w);
        // The curve reaches to the right at the middle of the height.
        let mut surface = cairo::ImageSurface::create(cairo::Format::ARgb32, w as i32, h as i32).unwrap();
        let f = draw_row(&cairo::Context::new(&surface).unwrap(), &row, &[], &st, None)[1];
        let stride = surface.stride() as usize;
        let d = surface.data().unwrap();
        let white = |x: f64, y: f64| d[f.y(y) as usize * stride + 4 * f.x(x) as usize + 2] == 255;
        assert!(!white(3.0, 0.0) && white(3.0, 0.9) && white(4.8, 0.0));
    }

    #[test]
    fn labels_in_mathtext() {
        assert_eq!(mathtext("<i>E</i> \u{2212} <i>E</i><sub>F</sub> (eV)"), "$E$ \u{2212} $E_\\mathrm{F}$ (eV)");
        assert_eq!(mathtext("Ti d<sub>x<sup>2</sup></sub>").matches('$').count() % 2, 0);
        assert_eq!(mathtext("e/\u{c5}<sup>3</sup> for 5 $"), "e/\u{c5}$^\\mathrm{3}$ for 5 \\$");
    }

    #[test]
    fn a_second_round_of_colours_is_dashed() {
        let x = Rc::new(vec![0.0, 1.0]);
        let line = |i: usize| Line { label: Some(format!("l{i}")), ..Line::plain(x.clone(), vec![i as f64; 2], Ink::Cycle(i)) };
        let p = Plot { xlim: (0.0, 1.0), lines: vec![line(0), line(9), line(10)], ..Default::default() };
        // matplotlib's default cycle has ten colours.
        let py = script(&p, &Style::default(), "default").py;
        assert!(py.contains("color=\"C0\", ls=\"--\"") && py.matches("ls=\"--\"").count() == 1, "{py}");
    }

    /// A 2 × 1 map: z = x, contours at 0.5 and 1, cut to a triangle.
    fn map() -> Plot {
        let (nx, ny) = (21, 11);
        let x: Vec<f64> = (0..nx).map(|i| i as f64 * 0.1).collect();
        let y: Vec<f64> = (0..ny).map(|i| i as f64 * 0.1).collect();
        let level = |v: f64, dashed| ContourLevel { value: v, label: format!("{v}"), color: (0.0, 0.0, 0.0), dashed, paths: vec![(0..=20).map(|k| (v, k as f64 * 0.05)).collect()] };
        Plot {
            xlabel: "a".into(),
            ylabel: "b".into(),
            xlim: (0.0, 2.0),
            ylim: Some((0.0, 1.0)),
            heatmap: Some(Heatmap {
                z: Rc::new((0..nx * ny).map(|k| x[k % nx]).collect()),
                x,
                y,
                norm: Norm::Linear { vmin: 0.0, vmax: 1.0 },
                cmap: "gray".into(),
                smooth: true,
                extend: (false, true),
                hidden: false,
            }),
            colorbar: Some("z".into()),
            contours: Some(Contours { levels: vec![level(0.5, true), level(1.0, false)], width: 1.0, labels: true }),
            outline: vec![(0.0, 0.0), (2.0, 0.0), (0.0, 1.0)],
            clip_to_outline: true,
            atoms: vec![AtomMark { x: 0.2, y: 0.2, color: (1.0, 0.0, 0.0), label: "O".into(), open: false }],
            aspect_equal: true,
            tight: true,
            ..Default::default()
        }
    }

    #[test]
    fn a_map_is_to_scale_on_a_page_of_its_own_shape() {
        let (p, st) = (map(), Style::default());
        let (w, h) = page_size(std::slice::from_ref(&p), &[], &st);
        let (fw, fh) = st.size_pt();
        assert!(w <= fw + 1e-6 && h < 0.8 * fh, "a wide map leaves no empty bands: {w} x {h}");
        let mut surface = cairo::ImageSurface::create(cairo::Format::ARgb32, w.ceil() as i32, h.ceil() as i32).unwrap();
        let f = {
            let cr = cairo::Context::new(&surface).unwrap();
            draw(&cr, &p, &st, None)
        };
        assert!(((f.right - f.left) / (f.bottom - f.top) - 2.0).abs() < 1e-9);
        let stride = surface.stride() as usize;
        let d = surface.data().unwrap();
        let red = |x: f64, y: f64| d[f.y(y) as usize * stride + 4 * f.x(x) as usize + 2];
        // Interpolated between samples, black at 0 to white at 1.
        for x in [0.33, 0.62, 0.74] {
            assert!((red(x, 0.1) as f64 / 255.0 - x).abs() < 0.02, "{x}: {}", red(x, 0.1));
        }
        assert!(red(0.05, 0.9) < 30 && red(0.3, 0.95) == 255, "nothing beyond the outline");
    }

    #[test]
    fn atom_names_keep_clear() {
        let mut p = map();
        let at = |x: f64, y: f64| AtomMark { x, y, color: (0.0, 0.0, 0.0), label: "Ti12".into(), open: false };
        // Alone; with a dot where its name would go; at the right edge.
        p.atoms = vec![at(0.3, 0.5), at(1.0, 0.5), at(1.08, 0.52), at(2.0, 0.2)];
        let surface = cairo::RecordingSurface::create(cairo::Content::ColorAlpha, None).unwrap();
        let cr = cairo::Context::new(&surface).unwrap();
        let st = Style::default();
        let f = draw(&cr, &p, &st, None);
        let names = atom_names(&cr, &f, &p, &st);
        assert_eq!(names[0], Some((false, false)));
        assert!([1, 3].iter().all(|k| names[*k].is_some_and(|n| n.0)), "{names:?}");
        // Too many for all their names: each name once.
        p.atoms = (0..40).map(|k| AtomMark { label: ["Ti", "O"][k % 2].into(), ..at(0.05 * k as f64, 0.5 + 0.02 * (k % 3) as f64) }).collect();
        let names = atom_names(&cr, &f, &p, &st);
        let named: Vec<&str> = names.iter().zip(&p.atoms).filter(|(n, _)| n.is_some()).map(|(_, a)| a.label.as_str()).collect();
        assert!(named.len() == 2 && named[0] != named[1], "{named:?}");
    }

    #[test]
    fn a_map_script_says_all_of_it() {
        let out = script(&map(), &Style::default(), "default");
        for line in [
            "interpolation=\"bilinear\", norm=Normalize(vmin=0.0, vmax=1.0), cmap=\"gray\")",
            "mesh.set_clip_path(cell)",
            "levels = [0.5, 1.0]",
            "linestyles=[\"--\", \"-\"]",
            "ax.clabel(lines",
            "(0.2000, 0.2000, \"#ff0000\", \"O\", (1, \"left\", \"bottom\"), True)",
            "extend=\"max\")",
            "ax.set_position([",
            "bbox_inches=\"tight\"",
        ] {
            assert!(out.py.contains(line), "{line} is not in\n{}", out.py);
        }
        assert!(!out.py.contains("figsize"));
        // Lines only: the values are read, the picture is not drawn.
        let mut p = map();
        p.heatmap.as_mut().unwrap().hidden = true;
        p.colorbar = None;
        let py = script(&p, &Style::default(), "default").py;
        assert!(py.contains("ax.contour(x, y, z") && !py.contains("imshow") && !py.contains("colorbar") && !py.contains("mesh"), "{py}");
    }

    #[test]
    fn ribbons_coloured_by_value_get_the_colour_bar() {
        let p = Plot {
            xlim: (0.0, 2.0),
            ylim: Some((-1.0, 1.0)),
            ribbons: vec![Ribbon {
                x: vec![0.2, 0.8, f64::NAN, 1.2, 1.8],
                y: vec![0.0, 0.0, f64::NAN, 0.0, 0.0],
                width: vec![20.0; 5],
                values: Some(PointValues { v: vec![-1.0, -1.0, f64::NAN, 1.0, 1.0], norm: Norm::Linear { vmin: -1.0, vmax: 1.0 }, cmap: "RdBu_r".into() }),
                ..Default::default()
            }],
            colorbar: Some("\u{3c3}<sub>z</sub>".into()),
            ..Default::default()
        };
        let mut surface = cairo::ImageSurface::create(cairo::Format::ARgb32, 460, 345).unwrap();
        let f = {
            let cr = cairo::Context::new(&surface).unwrap();
            draw(&cr, &p, &Style::default(), None)
        };
        assert!(f.right < 0.88 * 460.0, "the axes make room for the bar");
        let (x, y) = ((f.left + 0.25 * (f.right - f.left)) as usize, ((f.top + f.bottom) / 2.0) as usize);
        let x2 = (f.left + 0.75 * (f.right - f.left)) as usize;
        let stride = surface.stride() as usize;
        let d = surface.data().unwrap();
        let px = |x: usize| (d[y * stride + 4 * x + 2], d[y * stride + 4 * x]);
        // RdBu_r: −1 is its dark blue, +1 its dark red (red, blue bytes).
        assert!(px(x).1 > 80 && px(x).0 < 20, "{:?}", px(x));
        assert!(px(x2).0 > 90 && px(x2).1 < 40, "{:?}", px(x2));
        let out = script(&p, &Style::default(), "default");
        assert!(out.py.contains("array=value[top], cmap=\"RdBu_r\"") && out.py.contains("norm=Normalize(vmin=-1.0, vmax=1.0), capstyle=\"round\""), "{}", out.py);
        assert!(out.py.contains("fig.colorbar(ribbons, cax=cax, label="));
        assert!(out.files.iter().any(|f| f.1.starts_with("series,x,y,width,value\n")));
    }
}
