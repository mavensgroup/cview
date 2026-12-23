// src/rendering/mpl_style.rs
//
// Matplotlib styles for CView's plots. CView does not invent a look: it
// reads `.mplstyle` files (matplotlib's own format) and draws with the
// rcParams they set, starting from matplotlib's defaults. A style is named
// the way `plt.style.use` names it: a comma-separated list of style names or
// file paths, applied in order ("science, nature", "mystyle, mystyle-1col").
//
// Names are looked up in the user's matplotlib stylelib
// (`$MPLCONFIGDIR/stylelib`, else `~/.config/matplotlib/stylelib`), then
// among the built-ins below: matplotlib's defaults (`default`), matplotlib's
// bundled `seaborn-v0_8`, and SciencePlots' `science` and `nature` (copied
// from SciencePlots 2.x, MIT licence, © John Garrett). Figure size comes
// from the style's `figure.figsize`; CView never sets its own.
//
// Only the rcParams a 2D line plot uses are read; others are ignored.
// LaTeX (`text.usetex`) is not run: text uses the style's font family.

use gtk4::cairo;
use gtk4::pango;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

pub type Rgba = (f64, f64, f64, f64);

/// matplotlib's defaults for the keys CView reads (matplotlibrc, 3.x).
const DEFAULTS: &str = "
figure.figsize: 6.4, 4.8
figure.dpi: 100
figure.facecolor: white
figure.constrained_layout.use: False
figure.constrained_layout.wspace: 0.02
figure.constrained_layout.w_pad: 0.04167
savefig.dpi: figure
savefig.bbox: standard
savefig.pad_inches: 0.1
font.family: sans-serif
font.size: 10.0
font.serif: DejaVu Serif, Bitstream Vera Serif, Computer Modern Roman, New Century Schoolbook, Century Schoolbook L, Utopia, ITC Bookman, Bookman, Nimbus Roman No9 L, Times New Roman, Times, Palatino, Charter, serif
font.sans-serif: DejaVu Sans, Bitstream Vera Sans, Computer Modern Sans Serif, Lucida Grande, Verdana, Geneva, Lucid, Arial, Helvetica, Avant Garde, sans-serif
font.monospace: DejaVu Sans Mono, Bitstream Vera Sans Mono, Computer Modern Typewriter, Andale Mono, Nimbus Mono L, Courier New, Courier, Fixed, Terminal, monospace
text.color: black
lines.linewidth: 1.5
lines.solid_capstyle: projecting
lines.dash_capstyle: butt
lines.dashed_pattern: 3.7, 1.6
lines.scale_dashes: True
axes.facecolor: white
axes.edgecolor: black
axes.linewidth: 0.8
axes.grid: False
axes.grid.axis: both
axes.labelsize: medium
axes.labelpad: 4.0
axes.titlesize: large
axes.titlepad: 6.0
axes.titlecolor: auto
image.cmap: viridis
axes.labelcolor: black
axes.axisbelow: line
axes.spines.left: True
axes.spines.bottom: True
axes.spines.top: True
axes.spines.right: True
axes.prop_cycle: cycler(color='tab10')
axes.xmargin: .05
axes.ymargin: .05
xtick.top: False
xtick.bottom: True
xtick.labelbottom: True
xtick.major.size: 3.5
xtick.minor.size: 2
xtick.major.width: 0.8
xtick.minor.width: 0.6
xtick.major.pad: 3.5
xtick.minor.pad: 3.4
xtick.color: black
xtick.labelcolor: inherit
xtick.labelsize: medium
xtick.direction: out
xtick.minor.visible: False
ytick.left: True
ytick.right: False
ytick.labelleft: True
ytick.major.size: 3.5
ytick.minor.size: 2
ytick.major.width: 0.8
ytick.minor.width: 0.6
ytick.major.pad: 3.5
ytick.minor.pad: 3.4
ytick.color: black
ytick.labelcolor: inherit
ytick.labelsize: medium
ytick.direction: out
ytick.minor.visible: False
grid.color: #b0b0b0
grid.linestyle: -
grid.linewidth: 0.8
grid.alpha: 1.0
legend.loc: best
legend.frameon: True
legend.framealpha: 0.8
legend.facecolor: inherit
legend.edgecolor: 0.8
legend.fancybox: True
legend.fontsize: medium
legend.borderpad: 0.4
legend.labelspacing: 0.5
legend.handlelength: 2.0
legend.handleheight: 0.7
legend.handletextpad: 0.8
legend.columnspacing: 2.0
legend.borderaxespad: 0.5
patch.linewidth: 1.0
";

/// matplotlib's bundled `seaborn-v0_8.mplstyle`.
const SEABORN: &str = "
axes.axisbelow: True
axes.edgecolor: white
axes.facecolor: EAEAF2
axes.grid: True
axes.labelcolor: .15
axes.labelsize: 11
axes.linewidth: 0
axes.prop_cycle: cycler('color', ['4C72B0', '55A868', 'C44E52', '8172B2', 'CCB974', '64B5CD'])
axes.titlesize: 12
figure.facecolor: white
figure.figsize: 8.0, 5.5
font.family: sans-serif
font.sans-serif: Arial, Liberation Sans, DejaVu Sans, Bitstream Vera Sans, sans-serif
grid.color: white
grid.linestyle: -
grid.linewidth: 1
image.cmap: Greys
legend.fontsize: 10
legend.frameon: False
legend.numpoints: 1
legend.scatterpoints: 1
lines.linewidth: 1.75
lines.markeredgewidth: 0
lines.markersize: 7
lines.solid_capstyle: round
patch.facecolor: 4C72B0
patch.linewidth: .3
text.color: .15
xtick.color: .15
xtick.direction: out
xtick.labelsize: 10
xtick.major.pad: 7
xtick.major.size: 0
xtick.major.width: 1
xtick.minor.size: 0
xtick.minor.width: .5
ytick.color: .15
ytick.direction: out
ytick.labelsize: 10
ytick.major.pad: 7
ytick.major.size: 0
ytick.major.width: 1
ytick.minor.size: 0
ytick.minor.width: .5
";

/// SciencePlots `science.mplstyle`.
const SCIENCE: &str = "
axes.prop_cycle : cycler('color', ['0C5DA5', '00B945', 'FF9500', 'FF2C00', '845B97', '474747', '9e9e9e'])
figure.figsize : 3.5, 2.625
xtick.direction : in
xtick.major.size : 3
xtick.major.width : 0.5
xtick.minor.size : 1.5
xtick.minor.width : 0.5
xtick.minor.visible : True
xtick.top : True
ytick.direction : in
ytick.major.size : 3
ytick.major.width : 0.5
ytick.minor.size : 1.5
ytick.minor.width : 0.5
ytick.minor.visible : True
ytick.right : True
axes.linewidth : 0.5
grid.linewidth : 0.5
lines.linewidth : 1.
legend.frameon : False
savefig.bbox : tight
savefig.pad_inches : 0.05
font.family : serif
mathtext.fontset : dejavuserif
text.usetex : True
";

/// SciencePlots `journals/nature.mplstyle` (a layer over `science`).
const NATURE: &str = "
figure.figsize : 3.3, 2.5
axes.labelsize: 7
xtick.labelsize: 7
ytick.labelsize: 7
legend.fontsize: 7
font.size: 7
font.family: sans-serif
font.sans-serif: DejaVu Sans, Arial, Helvetica, Lucida Grande, Verdana, Geneva, Lucid, Avant Garde, sans-serif
mathtext.fontset : dejavusans
axes.linewidth : 0.5
grid.linewidth : 0.5
lines.linewidth : 1.
lines.markersize: 3
";

fn builtin(name: &str) -> Option<&'static str> {
    match name {
        "default" | "matplotlib" => Some(""),
        "seaborn-v0_8" | "seaborn" => Some(SEABORN),
        "science" => Some(SCIENCE),
        "nature" => Some(NATURE),
        _ => None,
    }
}

/// A spec as `plt.style.use` takes it: its names in order, CView's aliases
/// ("matplotlib", "seaborn") written as matplotlib's own names.
pub fn matplotlib_names(spec: &str) -> Vec<String> {
    spec.split(',')
        .map(str::trim)
        .filter(|n| !n.is_empty())
        .map(|n| match n {
            "matplotlib" => "default".to_string(),
            "seaborn" if !user_stylelib().map(|d| d.join("seaborn.mplstyle").is_file()).unwrap_or(false) => "seaborn-v0_8".to_string(),
            other => other.to_string(),
        })
        .collect()
}

/// The style CView uses when none is chosen: matplotlib's defaults.
pub const DEFAULT_SPEC: &str = "default";

/// Styles offered in menus, as `(spec, label)`: the built-ins, then every
/// style in the user's stylelib.
pub fn available() -> Vec<(String, String)> {
    let mut v: Vec<(String, String)> = vec![
        ("default".into(), "default (matplotlib)".into()),
        ("seaborn-v0_8".into(), "seaborn-v0_8".into()),
        ("science".into(), "science (SciencePlots)".into()),
        ("science, nature".into(), "science, nature (SciencePlots)".into()),
    ];
    if let Some(dir) = user_stylelib() {
        let mut names: Vec<String> = std::fs::read_dir(dir)
            .into_iter()
            .flatten()
            .flatten()
            .filter_map(|e| {
                let p = e.path();
                if p.extension()? != "mplstyle" {
                    return None;
                }
                Some(p.file_stem()?.to_string_lossy().to_string())
            })
            .collect();
        names.sort();
        v.extend(names.into_iter().map(|n| (n.clone(), n)));
    }
    v
}

/// The user's matplotlib stylelib folder.
pub fn user_stylelib() -> Option<PathBuf> {
    let base = std::env::var_os("MPLCONFIGDIR")
        .map(PathBuf::from)
        .or_else(|| directories::BaseDirs::new().map(|b| b.config_dir().join("matplotlib")))?;
    let dir = base.join("stylelib");
    dir.is_dir().then_some(dir)
}

/// `key: value` pairs of an mplstyle text, in order; comments dropped.
pub fn parse(text: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for line in text.lines() {
        // '#' starts a comment unless it is inside quotes (a quoted colour).
        let mut body = String::new();
        let mut quote: Option<char> = None;
        for c in line.chars() {
            match (c, quote) {
                ('#', None) => break,
                ('\'' | '"', None) => {
                    quote = Some(c);
                    body.push(c);
                }
                (c, Some(q)) if c == q => {
                    quote = None;
                    body.push(c);
                }
                _ => body.push(c),
            }
        }
        if let Some((k, v)) = body.split_once(':') {
            let (k, v) = (k.trim(), v.trim());
            if !k.is_empty() {
                out.push((k.to_string(), v.to_string()));
            }
        }
    }
    out
}

/// Resolve a style spec into rcParams: defaults, then each named style in
/// order. Returns the params and a message per name that could not be found.
pub fn load(spec: &str) -> (HashMap<String, String>, Vec<String>) {
    let mut rc: HashMap<String, String> = parse(DEFAULTS).into_iter().collect();
    let mut problems = Vec::new();
    for name in spec.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        let text = if name.contains('/') || name.ends_with(".mplstyle") {
            let p = expand_home(name);
            std::fs::read_to_string(&p).map_err(|e| format!("{}: {e}", p.display()))
        } else if let Some(t) = user_stylelib().map(|d| d.join(format!("{name}.mplstyle"))).and_then(|p| std::fs::read_to_string(p).ok()) {
            Ok(t)
        } else if let Some(t) = builtin(name) {
            Ok(t.to_string())
        } else {
            Err(format!("no style named '{name}' (not built in, not in the matplotlib stylelib)"))
        };
        match text {
            Ok(t) => rc.extend(parse(&t)),
            Err(e) => problems.push(e),
        }
    }
    (rc, problems)
}

fn expand_home(p: &str) -> PathBuf {
    match (p.strip_prefix("~/"), directories::BaseDirs::new()) {
        (Some(rest), Some(b)) => b.home_dir().join(rest),
        _ => PathBuf::from(p),
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TickDir {
    In,
    Out,
    InOut,
}

#[derive(Clone, Debug)]
pub struct Ticks {
    pub direction: TickDir,
    pub major_size: f64,
    pub major_width: f64,
    pub minor_size: f64,
    pub minor_width: f64,
    pub pad: f64,
    pub color: Rgba,
    pub label_color: Rgba,
    pub label_size: f64,
    pub minor_visible: bool,
    /// Ticks on the main side (bottom / left) and the opposite side.
    pub main: bool,
    pub opposite: bool,
    pub labels: bool,
}

#[derive(Clone, Debug)]
pub struct Legend {
    pub loc: String,
    pub frameon: bool,
    pub framealpha: f64,
    pub facecolor: Rgba,
    pub edgecolor: Rgba,
    pub fancybox: bool,
    pub fontsize: f64,
    pub borderpad: f64,
    pub labelspacing: f64,
    pub handlelength: f64,
    pub handleheight: f64,
    pub handletextpad: f64,
    pub columnspacing: f64,
    pub borderaxespad: f64,
    /// `patch.linewidth`: the frame's line width.
    pub frame_linewidth: f64,
}

/// The rcParams a line plot needs, resolved: sizes in pt, colours RGBA.
#[derive(Clone, Debug)]
pub struct Style {
    /// Figure size, inches (`figure.figsize`).
    pub figsize: (f64, f64),
    pub dpi: f64,
    pub savefig_dpi: f64,
    pub figure_facecolor: Rgba,
    /// Space between the page's edge and what is on it, pt.
    pub fit_pad: f64,
    /// `figure.constrained_layout.use`. CView always fits the axes to their
    /// labels as that does; a script asks for it when the style does not.
    pub constrained: bool,
    /// Between panels in a row (constrained layout's `wspace`, a fraction of
    /// the figure width, and `w_pad`, pt, each side).
    pub cl_wspace: f64,
    pub cl_wpad: f64,
    /// Axes title (`axes.titlesize`, `axes.titlepad`, `axes.titlecolor`).
    pub title_size: f64,
    pub title_pad: f64,
    pub title_color: Rgba,
    pub font_family: String,
    pub font_size: f64,
    pub text_color: Rgba,
    pub line_width: f64,
    /// `contour.linewidth`, else half of `lines.linewidth`.
    pub contour_width: f64,
    /// `lines.solid_capstyle` and `lines.dash_capstyle`.
    pub caps: [cairo::LineCap; 2],
    /// `lines.dashed_pattern`, and whether it scales with the line width.
    pub dash_pattern: Vec<f64>,
    pub scale_dashes: bool,
    pub axes_facecolor: Rgba,
    pub axes_edgecolor: Rgba,
    pub axes_linewidth: f64,
    /// Spines: left, bottom, top, right.
    pub spines: [bool; 4],
    pub grid: bool,
    pub grid_below: bool,
    pub grid_color: Rgba,
    pub grid_linewidth: f64,
    pub grid_dash: Vec<f64>,
    pub label_size: f64,
    pub label_color: Rgba,
    pub label_pad: f64,
    pub xtick: Ticks,
    pub ytick: Ticks,
    /// `axes.prop_cycle`, less the colours that cannot be told from
    /// `text.color`, which totals and reference lines take.
    pub cycle: Vec<Rgba>,
    /// The place of each of `cycle` in the style's own (`C0`, `C1` …).
    pub cycle_places: Vec<usize>,
    pub legend: Legend,
    /// `image.cmap`: the colour map of heatmaps that name none.
    pub cmap: String,
    /// `axes.axisbelow: True`: the grid goes under images too (with
    /// `line`, matplotlib's default, it is drawn over them).
    pub grid_under_images: bool,
    pub xmargin: f64,
    pub ymargin: f64,
}

/// matplotlib's tab10.
const TAB10: [&str; 10] = [
    "1f77b4", "ff7f0e", "2ca02c", "d62728", "9467bd", "8c564b", "e377c2", "7f7f7f", "bcbd22", "17becf",
];

fn named_color(name: &str) -> Option<&'static str> {
    Some(match name {
        "black" | "k" => "000000",
        "white" | "w" => "ffffff",
        "red" | "r" => "ff0000",
        "green" => "008000",
        "g" => "008000",
        "blue" | "b" => "0000ff",
        "cyan" | "c" => "00bfbf",
        "magenta" | "m" => "bf00bf",
        "yellow" | "y" => "bfbf00",
        "gray" | "grey" => "808080",
        "lightgray" | "lightgrey" => "d3d3d3",
        "darkgray" | "darkgrey" => "a9a9a9",
        "dimgray" | "dimgrey" => "696969",
        "silver" => "c0c0c0",
        "orange" => "ffa500",
        "purple" => "800080",
        "brown" => "a52a2a",
        "navy" => "000080",
        "tab:blue" => TAB10[0],
        "tab:orange" => TAB10[1],
        "tab:green" => TAB10[2],
        "tab:red" => TAB10[3],
        "tab:purple" => TAB10[4],
        "tab:brown" => TAB10[5],
        "tab:pink" => TAB10[6],
        "tab:gray" | "tab:grey" => TAB10[7],
        "tab:olive" => TAB10[8],
        "tab:cyan" => TAB10[9],
        _ => return None,
    })
}

/// A matplotlib colour: hex with or without '#', a grey level ("0.15"),
/// a name, "C0"…"C9" (tab10), "none".
pub fn color(v: &str) -> Option<Rgba> {
    let v = v.trim().trim_matches(['\'', '"']).trim();
    let lower = v.to_lowercase();
    if lower == "none" {
        return Some((0.0, 0.0, 0.0, 0.0));
    }
    // Bare hex first, as matplotlib reads mplstyle colours: "333333" is a
    // colour, not a grey level.
    if matches!(lower.len(), 6 | 8) && lower.chars().all(|c| c.is_ascii_hexdigit()) {
        return hex(&lower);
    }
    if let Ok(g) = lower.parse::<f64>() {
        let g = g.clamp(0.0, 1.0);
        return Some((g, g, g, 1.0));
    }
    if let Some(k) = lower.strip_prefix('c').and_then(|d| d.parse::<usize>().ok()) {
        return hex(TAB10[k % 10]);
    }
    if let Some(h) = named_color(&lower) {
        return hex(h);
    }
    hex(lower.trim_start_matches('#'))
}

fn hex(h: &str) -> Option<Rgba> {
    let byte = |i: usize| u8::from_str_radix(h.get(i..i + 2)?, 16).ok().map(|b| b as f64 / 255.0);
    match h.len() {
        6 => Some((byte(0)?, byte(2)?, byte(4)?, 1.0)),
        8 => Some((byte(0)?, byte(2)?, byte(4)?, byte(6)?)),
        3 => {
            let d = |i: usize| u8::from_str_radix(&h[i..i + 1].repeat(2), 16).ok().map(|b| b as f64 / 255.0);
            Some((d(0)?, d(1)?, d(2)?, 1.0))
        }
        _ => None,
    }
}

/// `axes.prop_cycle` colours: `cycler('color', [...])`, `cycler(color=[...])`
/// or `cycler(color='tab10')`.
pub fn cycle(v: &str) -> Option<Vec<Rgba>> {
    let inner = v.trim().strip_prefix("cycler(")?.strip_suffix(')')?;
    if !inner.contains("color") {
        return None;
    }
    if let (Some(a), Some(b)) = (inner.find('['), inner.rfind(']')) {
        let list: Vec<Rgba> = inner[a + 1..b].split(',').filter_map(color).collect();
        return (!list.is_empty()).then_some(list);
    }
    let name = inner.rsplit(['=', ',']).next()?.trim().trim_matches(['\'', '"']);
    (name == "tab10").then(|| TAB10.iter().filter_map(|h| hex(h)).collect())
}

/// A font size: a number of points, or matplotlib's relative names.
fn font_size(v: &str, base: f64) -> f64 {
    let scale = match v.trim() {
        "xx-small" => 0.579,
        "x-small" => 0.694,
        "small" | "smaller" => 0.833,
        "medium" => 1.0,
        "large" | "larger" => 1.2,
        "x-large" => 1.44,
        "xx-large" => 1.728,
        n => return n.parse().unwrap_or(base),
    };
    base * scale
}

fn truthy(v: &str) -> bool {
    matches!(v.trim().to_lowercase().as_str(), "true" | "1" | "yes" | "on")
}

impl Style {
    /// Resolve a spec ("science, nature"); problems are names not found.
    pub fn from_spec(spec: &str) -> (Style, Vec<String>) {
        let (rc, problems) = load(spec);
        (Style::from_rc(&rc), problems)
    }

    pub fn from_rc(rc: &HashMap<String, String>) -> Style {
        let s = |k: &str| rc.get(k).map(String::as_str).unwrap_or("");
        let f = |k: &str, d: f64| s(k).trim().trim_matches(['\'', '"']).parse::<f64>().unwrap_or(d);
        let b = |k: &str| truthy(s(k));
        let c = |k: &str, d: Rgba| color(s(k)).unwrap_or(d);
        let black = (0.0, 0.0, 0.0, 1.0);

        let pair: Vec<f64> = s("figure.figsize").split(',').filter_map(|x| x.trim().parse().ok()).collect();
        let figsize = if pair.len() == 2 { (pair[0], pair[1]) } else { (6.4, 4.8) };
        let dpi = f("figure.dpi", 100.0);
        let savefig_dpi = if s("savefig.dpi").trim() == "figure" { dpi } else { f("savefig.dpi", dpi) };
        let font_size = f("font.size", 10.0);
        let family_key = match s("font.family").trim().trim_matches(['\'', '"']) {
            "serif" => "font.serif",
            "monospace" => "font.monospace",
            "sans-serif" | "sans" => "font.sans-serif",
            _ => "",
        };
        let font_family = if family_key.is_empty() {
            s("font.family").trim().to_string()
        } else {
            s(family_key).to_string()
        };
        let text_color = c("text.color", black);
        let ticks = |ax: &str| {
            let color = c(&format!("{ax}tick.color"), black);
            let label_color = match s(&format!("{ax}tick.labelcolor")).trim() {
                "inherit" | "" => color,
                v => color_or(v, color),
            };
            let (main, opposite, labels) = if ax == "x" {
                ("xtick.bottom", "xtick.top", "xtick.labelbottom")
            } else {
                ("ytick.left", "ytick.right", "ytick.labelleft")
            };
            Ticks {
                direction: match s(&format!("{ax}tick.direction")).trim() {
                    "in" => TickDir::In,
                    "inout" => TickDir::InOut,
                    _ => TickDir::Out,
                },
                major_size: f(&format!("{ax}tick.major.size"), 3.5),
                major_width: f(&format!("{ax}tick.major.width"), 0.8),
                minor_size: f(&format!("{ax}tick.minor.size"), 2.0),
                minor_width: f(&format!("{ax}tick.minor.width"), 0.6),
                pad: f(&format!("{ax}tick.major.pad"), 3.5),
                color,
                label_color,
                label_size: font_size_rc(s(&format!("{ax}tick.labelsize")), font_size),
                minor_visible: b(&format!("{ax}tick.minor.visible")),
                main: b(main),
                opposite: b(opposite),
                labels: b(labels),
            }
        };
        let axes_facecolor = c("axes.facecolor", (1.0, 1.0, 1.0, 1.0));
        let grid_style = s("grid.linestyle").trim().trim_matches(['\'', '"']).to_string();
        let grid_linewidth = f("grid.linewidth", 0.8);
        let mut grid_color = c("grid.color", (0.69, 0.69, 0.69, 1.0));
        grid_color.3 *= f("grid.alpha", 1.0);
        let dash: Vec<f64> = s("lines.dashed_pattern").split(',').filter_map(|x| x.trim().parse().ok()).collect();
        let line_width = f("lines.linewidth", 1.5);
        // Unset or "None": matplotlib takes the lines' width, meant for a few
        // curves; many contours side by side run together at that, so half.
        let contour_width = s("contour.linewidth").trim().parse().unwrap_or(0.5 * line_width);
        let scale_dashes = s("lines.scale_dashes").is_empty() || b("lines.scale_dashes");
        let line_dash = |pattern: &[f64], lw: f64| -> Vec<f64> {
            pattern.iter().map(|x| if scale_dashes { x * lw } else { *x }).collect()
        };
        let grid_dash = match grid_style.as_str() {
            "--" | "dashed" => line_dash(&[3.7, 1.6], grid_linewidth),
            ":" | "dotted" => line_dash(&[1.0, 1.65], grid_linewidth),
            "-." | "dashdot" => line_dash(&[6.4, 1.6, 1.0, 1.6], grid_linewidth),
            _ => Vec::new(),
        };
        let legend_face = match s("legend.facecolor").trim() {
            "inherit" | "" => axes_facecolor,
            v => color_or(v, axes_facecolor),
        };
        let legend_edge = match s("legend.edgecolor").trim() {
            "inherit" | "" => c("axes.edgecolor", black),
            v => color_or(v, (0.8, 0.8, 0.8, 1.0)),
        };
        let whole = cycle(s("axes.prop_cycle")).unwrap_or_else(|| TAB10.iter().filter_map(|h| hex(h)).collect());
        let apart = |c: &Rgba| (c.0 - text_color.0).hypot(c.1 - text_color.1).hypot(c.2 - text_color.2) > 0.2;
        let mut cycle_places: Vec<usize> = (0..whole.len()).filter(|&i| apart(&whole[i])).collect();
        if cycle_places.is_empty() {
            cycle_places = (0..whole.len()).collect();
        }
        let tight = s("savefig.bbox").trim() == "tight";
        let cl_wpad = f("figure.constrained_layout.w_pad", 0.04167) * 72.0;
        let cap = |k: &str| match s(k).trim() {
            "round" => cairo::LineCap::Round,
            "projecting" => cairo::LineCap::Square,
            _ => cairo::LineCap::Butt,
        };
        Style {
            figsize,
            dpi,
            savefig_dpi,
            figure_facecolor: c("figure.facecolor", (1.0, 1.0, 1.0, 1.0)),
            fit_pad: if tight { f("savefig.pad_inches", 0.1) * 72.0 } else { cl_wpad },
            constrained: b("figure.constrained_layout.use"),
            cl_wspace: f("figure.constrained_layout.wspace", 0.02),
            cl_wpad,
            title_size: font_size_rc(s("axes.titlesize"), font_size),
            title_pad: f("axes.titlepad", 6.0),
            title_color: match s("axes.titlecolor").trim() {
                "auto" | "" => text_color,
                v => color_or(v, text_color),
            },
            font_family,
            font_size,
            text_color,
            line_width,
            contour_width,
            caps: [cap("lines.solid_capstyle"), cap("lines.dash_capstyle")],
            dash_pattern: if dash.len() >= 2 { dash } else { vec![3.7, 1.6] },
            scale_dashes,
            axes_facecolor,
            axes_edgecolor: c("axes.edgecolor", black),
            axes_linewidth: f("axes.linewidth", 0.8),
            spines: [
                b("axes.spines.left"),
                b("axes.spines.bottom"),
                b("axes.spines.top"),
                b("axes.spines.right"),
            ],
            grid: b("axes.grid"),
            grid_below: s("axes.axisbelow").trim().to_lowercase() != "false",
            grid_color,
            grid_linewidth,
            grid_dash,
            label_size: font_size_rc(s("axes.labelsize"), font_size),
            label_color: c("axes.labelcolor", black),
            label_pad: f("axes.labelpad", 4.0),
            xtick: ticks("x"),
            ytick: ticks("y"),
            cycle: cycle_places.iter().map(|&i| whole[i]).collect(),
            cycle_places,
            cmap: match s("image.cmap").trim().trim_matches(['\'', '"']) {
                "" => "viridis".to_string(),
                c => c.to_string(),
            },
            grid_under_images: s("axes.axisbelow").trim().eq_ignore_ascii_case("true"),
            legend: Legend {
                loc: s("legend.loc").trim().trim_matches(['\'', '"']).to_string(),
                frameon: b("legend.frameon"),
                framealpha: f("legend.framealpha", 0.8),
                facecolor: legend_face,
                edgecolor: legend_edge,
                fancybox: b("legend.fancybox"),
                fontsize: font_size_rc(s("legend.fontsize"), font_size),
                borderpad: f("legend.borderpad", 0.4),
                labelspacing: f("legend.labelspacing", 0.5),
                handlelength: f("legend.handlelength", 2.0),
                handleheight: f("legend.handleheight", 0.7),
                handletextpad: f("legend.handletextpad", 0.8),
                columnspacing: f("legend.columnspacing", 2.0),
                borderaxespad: f("legend.borderaxespad", 0.5),
                frame_linewidth: f("patch.linewidth", 1.0),
            },
            xmargin: f("axes.xmargin", 0.05),
            ymargin: f("axes.ymargin", 0.05),
        }
    }

    /// The dashed pattern for a line `lw` pt wide.
    pub fn dashes(&self, lw: f64) -> Vec<f64> {
        self.dash_pattern.iter().map(|x| if self.scale_dashes { x * lw } else { *x }).collect()
    }

    /// How a line ends (each dash of a dashed one).
    pub fn line_cap(&self, dashed: bool) -> cairo::LineCap {
        self.caps[usize::from(dashed)]
    }

    /// Figure size in pt.
    pub fn size_pt(&self) -> (f64, f64) {
        (self.figsize.0 * 72.0, self.figsize.1 * 72.0)
    }

    /// Colour of series `i`: the prop cycle, repeating as matplotlib does.
    pub fn series(&self, i: usize) -> Rgba {
        self.cycle[i % self.cycle.len().max(1)]
    }
}

impl Default for Style {
    fn default() -> Self {
        Style::from_rc(&parse(DEFAULTS).into_iter().collect())
    }
}

fn color_or(v: &str, d: Rgba) -> Rgba {
    color(v).unwrap_or(d)
}

fn font_size_rc(v: &str, base: f64) -> f64 {
    if v.trim().is_empty() {
        base
    } else {
        font_size(v, base)
    }
}

pub fn set_color(cr: &cairo::Context, c: Rgba) {
    cr.set_source_rgba(c.0, c.1, c.2, c.3);
}

/// Text in the style's font, `size` pt (1 cairo unit = 1 pt). `text` is
/// plain text in which `<sub>…</sub>` marks a subscript and `<i>…</i>` an
/// italic symbol (not nested; `&lt;`, `&gt;`, `&amp;` stand for the
/// characters, see [`escape`]). Subscripts get an
/// absolute size and rise: Pango's own `<sub>` markup scales wrongly once
/// the cairo context is scaled (PNG export at a high dpi).
pub fn layout(cr: &cairo::Context, text: &str, family: &str, size: f64) -> pango::Layout {
    let l = pangocairo::functions::create_layout(cr);
    // Unhinted metrics and unrounded glyph positions: a text measures the
    // same on every surface and at every scale (screen, PDF, a PNG at any
    // dpi), so layout decisions (margins, legend place) agree everywhere.
    let ctx = l.context();
    let mut opts = cairo::FontOptions::new().expect("font options");
    opts.set_hint_metrics(cairo::HintMetrics::Off);
    opts.set_hint_style(cairo::HintStyle::None);
    pangocairo::functions::context_set_font_options(&ctx, Some(&opts));
    ctx.set_round_glyph_positions(false);
    l.context_changed();
    let mut fd = pango::FontDescription::new();
    fd.set_family(family);
    fd.set_absolute_size(size * pango::SCALE as f64);
    l.set_font_description(Some(&fd));
    let mut plain = String::new();
    // (start, end, rise as a fraction of the size): subscripts down,
    // superscripts up, both at 70 %.
    let mut subs: Vec<(u32, u32, f64)> = Vec::new();
    let mut italic: Vec<(u32, u32)> = Vec::new();
    let mut rest = text;
    loop {
        let next = ["<sub>", "<sup>", "<i>"].iter().filter_map(|t| rest.find(t).map(|i| (i, *t))).min();
        let Some((a, tag)) = next else { break };
        plain.push_str(&unescape(&rest[..a]));
        let after = &rest[a + tag.len()..];
        let close = format!("</{}", &tag[1..]);
        let b = after.find(&close).unwrap_or(after.len());
        let start = plain.len() as u32;
        plain.push_str(&unescape(&after[..b]));
        let end = plain.len() as u32;
        match tag {
            "<i>" => italic.push((start, end)),
            _ => subs.push((start, end, if tag == "<sub>" { -0.2 } else { 0.4 })),
        }
        rest = after.get(b + close.len()..).unwrap_or("");
    }
    plain.push_str(&unescape(rest));
    l.set_text(&plain);
    if !subs.is_empty() || !italic.is_empty() {
        let attrs = pango::AttrList::new();
        let k = pango::SCALE as f64;
        for (a, b, lift) in subs {
            let mut sz = pango::AttrSize::new_size_absolute((0.7 * size * k) as i32);
            sz.set_start_index(a);
            sz.set_end_index(b);
            attrs.insert(sz);
            let mut rise = pango::AttrInt::new_rise((lift * size * k) as i32);
            rise.set_start_index(a);
            rise.set_end_index(b);
            attrs.insert(rise);
        }
        for (a, b) in italic {
            let mut slant = pango::AttrInt::new_style(pango::Style::Italic);
            slant.set_start_index(a);
            slant.set_end_index(b);
            attrs.insert(slant);
        }
        l.set_attributes(Some(&attrs));
    }
    l
}

fn unescape(s: &str) -> String {
    s.replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&")
}

/// Plain text made safe for [`layout`] and [`text`].
pub fn escape(text: &str) -> String {
    text.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// A label that may hold `<sub>`/`<sup>` markup (orbital names), made safe
/// otherwise.
pub fn escape_label(text: &str) -> String {
    ["sub", "sup"].iter().fold(escape(text), |s, t| {
        s.replace(&format!("&lt;{t}&gt;"), &format!("<{t}>")).replace(&format!("&lt;/{t}&gt;"), &format!("</{t}>"))
    })
}

/// Logical width, height and baseline (from the top) of a layout, pt.
pub fn extents(l: &pango::Layout) -> (f64, f64, f64) {
    let (_, logical) = l.extents();
    let k = pango::SCALE as f64;
    (logical.width() as f64 / k, logical.height() as f64 / k, l.baseline() as f64 / k)
}

/// The ink box of a layout: offset of its top below the logical top, and
/// its height, pt. Of "lp" plus a label this is the box matplotlib lays
/// legend rows out by (the text's ascent and descent, at least those of
/// "lp").
pub fn ink_rows(l: &pango::Layout) -> (f64, f64) {
    let (ink, _) = l.extents();
    let k = pango::SCALE as f64;
    (ink.y() as f64 / k, ink.height() as f64 / k)
}

/// Fonts matplotlib ships in `mpl-data/fonts`, so it always finds them.
const MATPLOTLIB_BUNDLED: &[&str] = &["DejaVu Sans", "DejaVu Serif", "DejaVu Sans Mono", "DejaVu Sans Display", "DejaVu Serif Display"];

/// The font matplotlib would draw `family` (a comma-separated list) with,
/// when this system lacks it, and the font that is drawn instead:
/// matplotlib takes the first family that is installed or that it ships
/// itself (DejaVu), and CView can only use installed ones. None when they
/// agree. `installed` lists the system's font families.
pub fn substituted_font(family: &str, installed: &[String]) -> Option<(String, String)> {
    let has = |f: &str| installed.iter().any(|i| i.eq_ignore_ascii_case(f));
    let names: Vec<&str> = family.split(',').map(str::trim).filter(|f| !f.is_empty()).collect();
    let wanted = names.iter().find(|f| has(f) || MATPLOTLIB_BUNDLED.iter().any(|b| b.eq_ignore_ascii_case(f)))?;
    if has(wanted) {
        return None;
    }
    let used = names.iter().find(|f| has(f)).map_or_else(|| "the system's default font".to_string(), |f| f.to_string());
    Some((wanted.to_string(), used))
}

/// Font families installed on this system, as Pango sees them.
pub fn installed_families() -> Vec<String> {
    use pangocairo::prelude::{FontFamilyExt, FontMapExt};
    pangocairo::FontMap::default().list_families().iter().map(|f| f.name().to_string()).collect()
}

/// Where a text box sits relative to its anchor point.
#[derive(Clone, Copy)]
pub enum Align {
    Start,
    Center,
    End,
}

/// Draw `markup` with the anchor at (x, y), aligned by `h` and `v` (v by
/// the logical box), optionally rotated 90° anticlockwise. Returns the size.
#[allow(clippy::too_many_arguments)]
pub fn text(cr: &cairo::Context, markup: &str, family: &str, size: f64, color: Rgba, x: f64, y: f64, h: Align, v: Align, rotate: bool) -> (f64, f64) {
    let l = layout(cr, markup, family, size);
    let (w, ht, _) = extents(&l);
    let dx = match h {
        Align::Start => 0.0,
        Align::Center => -w / 2.0,
        Align::End => -w,
    };
    let dy = match v {
        Align::Start => 0.0,
        Align::Center => -ht / 2.0,
        Align::End => -ht,
    };
    cr.save().ok();
    cr.translate(x, y);
    if rotate {
        cr.rotate(-std::f64::consts::FRAC_PI_2);
    }
    cr.move_to(dx, dy);
    set_color(cr, color);
    pangocairo::functions::update_layout(cr, &l);
    pangocairo::functions::show_layout(cr, &l);
    cr.restore().ok();
    (w, ht)
}

/// Ticks as matplotlib's AutoLocator places them: steps 1, 2, 2.5, 5, 10
/// times a power of ten, at most `nbins` intervals over [lo, hi].
pub fn auto_ticks(lo: f64, hi: f64, nbins: usize) -> (Vec<f64>, f64) {
    let span = (hi - lo).abs().max(1e-12);
    let raw = span / nbins.max(1) as f64;
    let decade = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 2.5, 5.0, 10.0]
        .iter()
        .map(|m| m * decade)
        .find(|s| (span / s).floor() <= nbins as f64)
        .unwrap_or(10.0 * decade);
    let mut v = Vec::new();
    let mut k = (lo / step - 1e-9).ceil();
    while k * step <= hi + step * 1e-9 {
        let t = k * step;
        v.push(if t.abs() < step * 1e-9 { 0.0 } else { t });
        k += 1.0;
    }
    (v, step)
}

/// Minor subdivisions per major step (matplotlib's AutoMinorLocator).
pub fn minor_divisions(step: f64) -> usize {
    let m = step / 10f64.powf(step.log10().floor());
    if [1.0, 2.5, 5.0, 10.0].iter().any(|x| (m - x).abs() < 1e-6) {
        5
    } else {
        4
    }
}

/// A tick label as matplotlib's ScalarFormatter writes it: as many decimals
/// as the step needs, a true minus sign.
pub fn tick_label(v: f64, step: f64) -> String {
    let digits = if step >= 1.0 - 1e-9 && (step - step.round()).abs() < 1e-9 {
        0
    } else {
        let mut d = 0;
        while d < 6 && ((step * 10f64.powi(d)).round() - step * 10f64.powi(d)).abs() > 1e-6 {
            d += 1;
        }
        d as usize
    };
    let s = format!("{:.*}", digits, v);
    if s.starts_with('-') && s[1..].chars().all(|c| c == '0' || c == '.') {
        s[1..].to_string()
    } else {
        s.replacen('-', "\u{2212}", 1)
    }
}

/// Labels for a spec (for display): the label of a known entry, else the
/// spec itself.
pub fn label_for(spec: &str) -> String {
    available()
        .into_iter()
        .find(|(s, _)| s == spec)
        .map(|(_, l)| l)
        .unwrap_or_else(|| spec.to_string())
}

/// True if `p` looks like a style file path rather than a name.
pub fn is_path(p: &str) -> bool {
    p.contains('/') || Path::new(p).extension().is_some_and(|e| e == "mplstyle")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_are_matplotlibs() {
        let s = Style::default();
        assert_eq!(s.figsize, (6.4, 4.8));
        assert_eq!((s.font_size, s.line_width, s.axes_linewidth), (10.0, 1.5, 0.8));
        assert_eq!(s.cycle.len(), 10);
        assert!(s.legend.frameon && !s.grid && !s.xtick.opposite);
        assert!(s.font_family.starts_with("DejaVu Sans"));
    }

    #[test]
    fn contours_take_their_width_from_the_style() {
        assert_eq!(Style::default().contour_width, 0.75);
        let p = std::env::temp_dir().join(format!("cview-contour-{}.mplstyle", std::process::id()));
        std::fs::write(&p, "lines.linewidth: 3\ncontour.linewidth: 1.2\n").unwrap();
        let (s, problems) = Style::from_spec(p.to_str().unwrap());
        std::fs::remove_file(&p).unwrap();
        assert!(problems.is_empty(), "{problems:?}");
        assert_eq!((s.line_width, s.contour_width), (3.0, 1.2));
    }

    #[test]
    fn colours_like_the_text_are_passed_over() {
        let style = |cycle: &str| {
            let rc = parse(&format!("{DEFAULTS}\ntext.color: 1A1A1A\naxes.prop_cycle: cycler('color', [{cycle}])\n"));
            Style::from_rc(&rc.into_iter().collect())
        };
        let s = style("'000000', 'ff0000', '0000ff'");
        assert_eq!((s.cycle.len(), s.series(0), s.cycle_places.clone()), (2, hex("ff0000").unwrap(), vec![1, 2]));
        assert_eq!(style("'000000'").cycle.len(), 1, "nothing else to take");
        // None of the built-in styles loses a colour.
        for spec in ["default", "seaborn-v0_8", "science", "science, nature"] {
            let s = Style::from_spec(spec).0;
            assert!(s.cycle_places.iter().enumerate().all(|(i, k)| i == *k), "{spec}");
        }
    }

    #[test]
    fn italics_and_subscripts_are_not_printed_as_tags() {
        let surface = cairo::RecordingSurface::create(cairo::Content::ColorAlpha, None).unwrap();
        let cr = cairo::Context::new(&surface).unwrap();
        let l = layout(&cr, "<i>E</i> \u{2212} <i>E</i><sub>F</sub> (a &lt; b)", "DejaVu Sans", 10.0);
        assert_eq!(l.text(), "E \u{2212} EF (a < b)");
        assert_eq!(l.attributes().map(|a| a.attributes().len()), Some(4), "two italics; size and rise of F");
    }

    /// Only matplotlib's and SciencePlots' styles come with CView; anyone's
    /// own are found in their stylelib or by path.
    #[test]
    fn built_in_styles_are_public_ones() {
        let names: Vec<String> = available().into_iter().map(|(s, _)| s).collect();
        assert_eq!(names[..4], ["default", "seaborn-v0_8", "science", "science, nature"]);
        let own: Vec<String> = user_stylelib()
            .and_then(|d| std::fs::read_dir(d).ok())
            .into_iter()
            .flatten()
            .flatten()
            .filter_map(|e| Some(e.path().file_stem()?.to_string_lossy().to_string()))
            .collect();
        assert!(names[4..].iter().all(|n| own.contains(n)), "{names:?}");
    }

    #[test]
    fn science_nature_layers() {
        let (s, problems) = Style::from_spec("science, nature");
        assert!(problems.is_empty());
        assert_eq!(s.figsize, (3.3, 2.5));
        assert_eq!((s.font_size, s.label_size, s.xtick.label_size), (7.0, 7.0, 7.0));
        assert_eq!(s.xtick.direction, TickDir::In);
        assert!(s.xtick.minor_visible && s.ytick.opposite && !s.legend.frameon);
        assert!(s.font_family.starts_with("DejaVu Sans, Arial"));
        assert!((s.fit_pad - 3.6).abs() < 1e-9, "savefig.pad_inches");
        assert_eq!(s.cycle[0], hex("0C5DA5").unwrap());
        let (s, _) = Style::from_spec("science");
        assert!(s.font_family.starts_with("DejaVu Serif"));
        let (_, problems) = Style::from_spec("nosuchstyle");
        assert_eq!(problems.len(), 1);
    }

    #[test]
    fn mplstyle_syntax() {
        let p = parse("axes.prop_cycle : cycler('color', ['2F5FD0', \"#F0483E\"])  # comment\n# x: y\ngrid.color: '#E3E3E3'\n");
        assert_eq!(p.len(), 2);
        assert_eq!(cycle(&p[0].1).unwrap().len(), 2);
        assert_eq!(color(&p[1].1), hex("E3E3E3"));
        assert_eq!(color(".15"), Some((0.15, 0.15, 0.15, 1.0)));
        assert_eq!(color("333333"), hex("333333"));
        assert_eq!(color("0.8"), Some((0.8, 0.8, 0.8, 1.0)));
        assert_eq!(color("C1"), hex("ff7f0e"));
        assert_eq!(cycle("cycler(color='tab10')").unwrap().len(), 10);
        assert_eq!(font_size("small", 12.0), 12.0 * 0.833);
    }

    #[test]
    fn reports_a_font_matplotlib_ships_but_the_system_lacks() {
        let sys: Vec<String> = ["Noto Serif", "DejaVu Sans", "Liberation Sans"].iter().map(|s| s.to_string()).collect();
        let serif = "DejaVu Serif, Bitstream Vera Serif, Times, serif";
        assert_eq!(substituted_font(serif, &sys), Some(("DejaVu Serif".into(), "the system's default font".into())));
        assert_eq!(substituted_font("DejaVu Sans, Arial, sans-serif", &sys), None);
        // Arial is not shipped by matplotlib either: both fall to Liberation Sans.
        assert_eq!(substituted_font("Arial, Liberation Sans, DejaVu Sans", &sys), None);
    }

    #[test]
    fn ticks_like_matplotlib() {
        assert_eq!(auto_ticks(-8.0, 4.0, 9).0, vec![-8.0, -6.0, -4.0, -2.0, 0.0, 2.0, 4.0]);
        assert_eq!(auto_ticks(0.0, 1.0, 5).1, 0.2);
        assert_eq!(minor_divisions(2.0), 4);
        assert_eq!(minor_divisions(0.5), 5);
        assert_eq!(tick_label(-2.0, 2.0), "\u{2212}2");
        assert_eq!(tick_label(0.25, 0.25), "0.25");
        assert_eq!(tick_label(-0.0, 0.5), "0.0");
    }
}
