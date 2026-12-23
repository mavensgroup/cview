// src/rendering/bsf_plot.rs
//
// A Bloch spectral function as plots: A(k, E) along a k-path as a heatmap
// against E − E_F, or a constant-energy map over a plane of k. The data are
// drawn as written; the view picks the channel, the site, the colour scale
// and its range.

use crate::model::dos::RY_EV;
use crate::model::spectral::{plane_edges, plane_offset, Bsf, Channel, Grid};
use crate::rendering::plot::{Heatmap, Norm, Plot, RefLine};
use std::rc::Rc;

/// What the figure shows.
#[derive(Clone, Debug, PartialEq)]
pub enum Show {
    One(Channel),
    /// Spin up and spin down in two panels sharing E and one colour bar.
    SpinsSideBySide,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Scale {
    Log,
    Linear,
}

#[derive(Clone, Debug)]
pub struct BsfView {
    pub show: Show,
    /// One site, or all summed (None).
    pub site: Option<usize>,
    pub scale: Scale,
    /// Log scale: the range below the largest value shown, in decades.
    pub decades: f64,
    /// Linear scale: the top of the colour scale as a fraction of the
    /// largest value shown (signed data: ± this fraction of the largest
    /// magnitude).
    pub clip: f64,
    /// Colour map of unsigned data (empty: the style's `image.cmap`).
    pub cmap: String,
    /// Colour map of signed data (a polarisation), diverging (empty:
    /// RdBu_r).
    pub cmap_signed: String,
    /// The energy zero (Ry): the file's E_F unless typed.
    pub efermi: f64,
    /// Energy window (eV from `efermi`); None: the whole grid.
    pub e_range: Option<(f64, f64)>,
}

impl BsfView {
    pub fn for_bsf(b: &Bsf) -> BsfView {
        BsfView {
            show: Show::One(Channel::Total),
            site: None,
            scale: Scale::Log,
            decades: spread(b),
            clip: 1.0,
            cmap: String::new(),
            cmap_signed: String::new(),
            efermi: b.efermi,
            e_range: None,
        }
    }
}

/// Decades from the background (the lowest twentieth of the values) to the
/// highest peak, by halves from 1 to 3: the colours for the bands, not for
/// the broadening's floor.
fn spread(b: &Bsf) -> f64 {
    let mut v: Vec<f64> = b.map(&Channel::Total, None).unwrap_or_default().into_iter().filter(|v| v.is_finite() && *v > 0.0).collect();
    if v.is_empty() {
        return 3.0;
    }
    v.sort_by(f64::total_cmp);
    let decades = (v[v.len() - 1] / v[v.len() / 20]).log10();
    ((2.0 * decades).round() / 2.0).clamp(1.0, 3.0)
}

pub const Y_LABEL: &str = crate::rendering::dos_plot::X_LABEL;

const A_K_E: &str = "<i>A</i>(<i>k</i>, <i>E</i>)";

/// The colour-bar label of a channel.
fn quantity(c: &Channel) -> String {
    match c {
        Channel::Total => A_K_E.into(),
        Channel::Spin(2) => A_K_E.replace("</i>(", "</i><sub>\u{2191}</sub>("),
        Channel::Spin(_) => A_K_E.replace("</i>(", "</i><sub>\u{2193}</sub>("),
        Channel::Observable(..) => format!("<i>{}-resolved {A_K_E}", c.label().replacen("<sub>", "</i><sub>", 1)),
    }
}

/// A direction in reciprocal space, scaled so its largest component is ±1:
/// (2, 0, 0) and (0.5, 0, 0) both read "(1, 0, 0)".
fn direction(e: [f64; 3]) -> String {
    let m = e.iter().fold(0.0f64, |a, v| a.max(v.abs()));
    let e = if m > 0.0 { e.map(|v| v / m) } else { e };
    vector(e)
}

/// A k-vector to three decimals, trailing zeros dropped.
fn vector(e: [f64; 3]) -> String {
    let n = |v: f64| {
        let s = format!("{:.3}", if v.abs() < 5e-4 { 0.0 } else { v });
        let s = s.trim_end_matches('0').trim_end_matches('.').to_string();
        s.replace('-', "\u{2212}")
    };
    format!("({}, {}, {})", n(e[0]), n(e[1]), n(e[2]))
}

/// The channels a view draws, one per panel, with panel titles.
fn panels(b: &Bsf, v: &BsfView) -> Vec<(Channel, String)> {
    match &v.show {
        Show::SpinsSideBySide if b.channel(&Channel::Spin(1)).is_some() => {
            vec![(Channel::Spin(2), "Spin up".into()), (Channel::Spin(1), "Spin down".into())]
        }
        Show::One(c) if b.channel(c).is_some() => vec![(c.clone(), String::new())],
        _ => vec![(Channel::Total, String::new())],
    }
}

/// The figure: panels and their titles (a single panel's title, if any,
/// names the energy of a constant-energy map).
pub fn figure(b: &Bsf, v: &BsfView, source: &str) -> (Vec<Plot>, Vec<String>) {
    let chosen = panels(b, v);
    let signed = chosen.iter().any(|(c, _)| c.signed());
    let (rows, cols) = (b.rows(), b.columns());

    // Coordinates.
    let (x, y, xlabel, ylabel, ylim, path) = match &b.grid {
        Grid::Path { x, energy, .. } => {
            let y: Vec<f64> = energy.iter().map(|e| (e - v.efermi) * RY_EV).collect();
            (x.clone(), y, String::new(), Y_LABEL.to_string(), v.e_range, true)
        }
        Grid::Plane { x, y, k1, k2, ka, .. } => {
            let (e1, e2) = plane_edges(*k1, *k2, *ka);
            (x.clone(), y.clone(), format!("<i>k</i> along {} (2\u{3c0}/<i>a</i>)", direction(e1)), format!("<i>k</i> along {} (2\u{3c0}/<i>a</i>)", direction(e2)), None, false)
        }
    };
    let visible_row = |r: usize| match ylim {
        Some((lo, hi)) => y[r] >= lo.min(hi) && y[r] <= hi.max(lo),
        None => true,
    };

    // The maps and one colour scale for all panels.
    let maps: Vec<Vec<f64>> = chosen.iter().map(|(c, _)| b.map(c, v.site).unwrap_or_else(|| vec![f64::NAN; rows * cols])).collect();
    let shown = || maps.iter().flat_map(|m| m.chunks(cols).enumerate().filter(|(r, _)| visible_row(*r)).flat_map(|(_, row)| row.iter().copied()));
    let norm = if signed {
        let m = shown().filter(|v| v.is_finite()).fold(0.0f64, |a, v| a.max(v.abs())).max(1e-30) * v.clip.max(1e-6);
        Norm::Linear { vmin: -m, vmax: m }
    } else {
        let top = shown().filter(|v| v.is_finite()).fold(0.0f64, f64::max).max(1e-30);
        match v.scale {
            Scale::Log => Norm::Log { vmin: top / 10f64.powf(v.decades.max(0.1)), vmax: top },
            Scale::Linear => Norm::Linear { vmin: 0.0, vmax: top * v.clip.max(1e-6) },
        }
    };
    let cmap = match (signed, v.cmap_signed.is_empty()) {
        (true, true) => "RdBu_r".to_string(),
        (true, false) => v.cmap_signed.clone(),
        (false, _) => v.cmap.clone(),
    };

    let site = match v.site {
        Some(q) => format!("site {} ({})", q + 1, b.sites.get(q).cloned().unwrap_or_default()),
        None => "all sites".into(),
    };
    let mut provenance = vec![format!("Bloch spectral function from {source} ({}), {site}", b.format)];
    match &b.grid {
        Grid::Path { .. } => provenance.push(format!("E_F = {} Ry (the file's: {} Ry); 1 Ry = {RY_EV} eV", v.efermi, b.efermi)),
        Grid::Plane { energy, imag, .. } => provenance.push(format!("E = {energy} Ry + {imag} i Ry; E_F = {} Ry", b.efermi)),
    }
    provenance.push("Values as SPR-KKR writes them (arbitrary units); the colour scale is a view choice".into());

    let ticks = match &b.grid {
        Grid::Path { corners, .. } => Some(corners.iter().map(|c| (c.x, c.label.clone())).collect::<Vec<_>>()),
        _ => None,
    };
    let vlines = match &b.grid {
        Grid::Path { corners, .. } => corners.iter().skip(1).take(corners.len().saturating_sub(2)).map(|c| RefLine { at: c.x, dashed: false }).collect(),
        _ => Vec::new(),
    };
    let xlim = (x.first().copied().unwrap_or(0.0), x.last().copied().unwrap_or(1.0));
    let plots: Vec<Plot> = chosen
        .iter()
        .zip(maps)
        .enumerate()
        .map(|(i, ((c, _), z))| Plot {
            xlabel: xlabel.clone(),
            ylabel: ylabel.clone(),
            xlim,
            ylim,
            hlines: if path { vec![RefLine { at: 0.0, dashed: true }] } else { Vec::new() },
            vlines: vlines.clone(),
            xticks: ticks.clone(),
            provenance: provenance.clone(),
            heatmap: Some(Heatmap { x: x.clone(), y: y.clone(), z: Rc::new(z), norm, cmap: cmap.clone(), ..Default::default() }),
            colorbar: (i == 0).then(|| {
                let q = if matches!(v.show, Show::SpinsSideBySide) { quantity(&Channel::Total) } else { quantity(c) };
                format!("{q} (arb. units)")
            }),
            aspect_equal: !path,
            ..Default::default()
        })
        .collect();
    let mut titles: Vec<String> = chosen.into_iter().map(|(_, t)| t).collect();
    if let (Grid::Plane { energy, k1, k2, ka, .. }, [t]) = (&b.grid, titles.as_mut_slice()) {
        *t = format!("<i>E</i> \u{2212} <i>E</i><sub>F</sub> = {:.3} eV", (energy - v.efermi) * RY_EV);
        // A plane off Γ: where its (0, 0) lies.
        let off = plane_offset(*k1, *k2, *ka);
        if off.iter().any(|c| c.abs() >= 5e-4) {
            *t = format!("{t}, through {}", vector(off));
        }
    }
    if titles.iter().all(|t| t.is_empty()) {
        titles.clear();
    }
    (plots, titles)
}

/// All the data as CSV, one row per grid point: the coordinates, then every
/// channel summed over sites and per site, as written.
pub fn csv(b: &Bsf, v: &BsfView, source: &str) -> String {
    let (rows, cols) = (b.rows(), b.columns());
    let mut out = format!("# Bloch spectral function from {source} ({}), system {}\n", b.format, b.system);
    let (xn, yn) = match &b.grid {
        Grid::Path { corners, .. } => {
            out.push_str(&format!(
                "# k-path corners: {}\n# E_F = {} Ry; energies in eV from it\n",
                corners.iter().map(|c| format!("{} at {:.4}", c.label, c.x)).collect::<Vec<_>>().join(", "),
                v.efermi
            ));
            ("k (2pi/a)", "E - E_F (eV)")
        }
        Grid::Plane { energy, k1, k2, ka, ka_known, .. } => {
            let (e1, e2) = plane_edges(*k1, *k2, *ka);
            let origin = if *ka_known { "" } else { " (not in the file: taken as 0)" };
            out.push_str(&format!(
                "# E = {energy} Ry; plane k = KA + s1 (K1 - KA) + s2 (K2 - KA), K1 = {k1:?}, K2 = {k2:?}, KA = {ka:?}{origin}\n\
                 # k1, k2: coordinates of k along K1 - KA = {e1:?} and K2 - KA = {e2:?}\n"
            ));
            ("k1 (2pi/a)", "k2 (2pi/a)")
        }
    };
    let mut header = vec![xn.to_string(), yn.to_string()];
    let mut columns: Vec<Vec<f64>> = Vec::new();
    for (c, _) in &b.channels {
        let name = c.label().replace("<sub>", "").replace("</sub>", "");
        header.push(format!("{name} (all sites)"));
        columns.push(b.map(c, None).unwrap_or_default());
        for (q, s) in b.sites.iter().enumerate() {
            header.push(format!("{name} (site {} {s})", q + 1));
            columns.push(b.map(c, Some(q)).unwrap_or_default());
        }
    }
    out.push_str(&header.join(","));
    out.push('\n');
    let (x, y): (&[f64], Vec<f64>) = match &b.grid {
        Grid::Path { x, energy, .. } => (x, energy.iter().map(|e| (e - v.efermi) * RY_EV).collect()),
        Grid::Plane { x, y, .. } => (x, y.clone()),
    };
    for (r, yr) in y.iter().enumerate().take(rows) {
        for (c, xc) in x.iter().enumerate().take(cols) {
            let mut row = vec![format!("{xc:.6}"), format!("{yr:.6}")];
            for col in &columns {
                row.push(col.get(r * cols + c).map_or(String::new(), |v| format!("{v:.5e}")));
            }
            out.push_str(&row.join(","));
            out.push('\n');
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::spectral::{Corner, Observable};

    fn sample() -> Bsf {
        let (rows, cols) = (3, 4);
        let ramp = |k: f32| (0..2 * rows * cols).map(|i| k * (i + 1) as f32).collect::<Vec<f32>>();
        Bsf {
            format: "SPR-KKR",
            system: "t".into(),
            efermi: 0.5,
            irel: 3,
            sites: vec!["Fe".into(), "Co".into()],
            grid: Grid::Path {
                x: vec![0.0, 0.5, 0.5, 1.0],
                energy: vec![0.4, 0.5, 0.6],
                corners: vec![Corner { x: 0.0, label: "Γ".into() }, Corner { x: 0.5, label: "X".into() }, Corner { x: 1.0, label: "M".into() }],
            },
            channels: vec![
                (Channel::Total, ramp(3.0)),
                (Channel::Spin(1), ramp(1.0)),
                (Channel::Spin(2), ramp(2.0)),
                (Channel::Observable(Observable::Spin, 2), ramp(-1.0)),
            ],
            notes: Vec::new(),
        }
    }

    #[test]
    fn path_figure_scales_and_labels() {
        let b = sample();
        let mut v = BsfView::for_bsf(&b);
        let (plots, titles) = figure(&b, &v, "t");
        assert_eq!(plots.len(), 1);
        assert!(titles.is_empty());
        let hm = plots[0].heatmap.as_ref().unwrap();
        // Energies in eV from E_F; the log scale ends at the largest value
        // (all sites summed: 3·(12 + 24)) and starts near the background
        // (3·(2 + 14)), a decade below at least.
        assert!((hm.y[0] - (-0.1 * RY_EV)).abs() < 1e-9);
        assert_eq!(hm.norm, Norm::Log { vmin: 108.0 / 10.0, vmax: 108.0 });
        assert_eq!(plots[0].vlines.len(), 1);
        assert_eq!(plots[0].xticks.as_ref().unwrap()[1].1, "X");

        v.show = Show::SpinsSideBySide;
        let (plots, titles) = figure(&b, &v, "t");
        assert_eq!(titles, vec!["Spin up", "Spin down"]);
        assert!(plots[0].colorbar.is_some() && plots[1].colorbar.is_none());
        // One scale for both panels: the larger (spin up).
        assert_eq!(plots[1].heatmap.as_ref().unwrap().norm, plots[0].heatmap.as_ref().unwrap().norm);

        v.show = Show::One(Channel::Observable(Observable::Spin, 2));
        v.clip = 0.5;
        let (plots, _) = figure(&b, &v, "t");
        let hm = plots[0].heatmap.as_ref().unwrap();
        assert_eq!(hm.norm, Norm::Linear { vmin: -18.0, vmax: 18.0 });
        assert_eq!(hm.cmap, "RdBu_r");

        let s = crate::rendering::plot::script_row(&plots, &[], &crate::rendering::mpl_style::Style::default(), "default");
        assert!(s.py.contains("ax.pcolormesh(") && s.py.contains("fig.colorbar(mesh, cax=cax"));
        assert!(s.files.iter().any(|(suffix, _)| suffix == ".map.csv"));
        assert!(!s.py.contains("figsize"));
        let c = csv(&b, &v, "t");
        assert_eq!(c.lines().filter(|l| !l.starts_with('#')).count(), 1 + 12);
    }

    #[test]
    fn the_scale_starts_at_the_background() {
        // A floor of 1 with a few peaks of 100: two decades.
        let mut b = sample();
        let n = 2 * b.rows() * b.columns();
        b.channels[0].1 = (0..n).map(|i| if i % 6 == 0 { 100.0 } else { 1.0 }).collect();
        assert_eq!(BsfView::for_bsf(&b).decades, 2.0);
        b.channels[0].1 = vec![0.0; n];
        assert_eq!(BsfView::for_bsf(&b).decades, 3.0, "nothing to go by");
    }

    #[test]
    fn draws_a_heatmap_with_a_colour_bar() {
        let b = sample();
        let v = BsfView { show: Show::SpinsSideBySide, ..BsfView::for_bsf(&b) };
        let (plots, titles) = figure(&b, &v, "t");
        let st = crate::rendering::mpl_style::Style::default();
        let (w, h) = st.size_pt();
        let mut surface = cairo::ImageSurface::create(cairo::Format::ARgb32, w as i32, h as i32).unwrap();
        let cr = cairo::Context::new(&surface).unwrap();
        let frames = crate::rendering::plot::draw_row(&cr, &plots, &titles, &st, None);
        assert_eq!(frames.len(), 2);
        // The colour bar sits right of both panels.
        assert!(frames[1].right < 0.9 * w);
        drop(cr);
        let stride = surface.stride() as usize;
        let data = surface.data().unwrap();
        // A pixel inside the first panel is coloured (not the white axes).
        let (px, py) = (((frames[0].left + frames[0].right) / 2.0) as usize, ((frames[0].top + frames[0].bottom) / 2.0) as usize);
        let p = &data[py * stride + 4 * px..py * stride + 4 * px + 4];
        assert!(!(p[0] == 255 && p[1] == 255 && p[2] == 255));
    }
}
