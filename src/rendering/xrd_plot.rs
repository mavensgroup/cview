// src/rendering/xrd_plot.rs
//
// A powder pattern as a `plot::Plot`: the simulated profile, the measured
// one when loaded, and the (h k l) of the peaks.

use crate::physics::analysis::xrd::{XRDPattern, XRDSettings};
use crate::rendering::plot::{Ink, Line, Plot, Tag};
use std::rc::Rc;

/// Peaks weaker than this (% of the strongest) get no (h k l).
const TAG_MIN: f64 = 1.5;

/// The peaks broadened to Gaussians of the settings' FWHM, the highest
/// point at 100.
pub fn profile(peaks: &[XRDPattern], s: &XRDSettings) -> (Vec<f64>, Vec<f64>) {
    let sigma = s.smoothing / 2.355;
    // At least eight points across a peak.
    let step = (s.smoothing / 8.0).min(0.05);
    let n = ((s.max_2theta - s.min_2theta) / step).ceil().max(0.0) as usize + 1;
    let x: Vec<f64> = (0..n).map(|i| s.min_2theta + i as f64 * step).collect();
    let mut y = vec![0.0; n];
    for p in peaks {
        let first = x.partition_point(|t| *t < p.two_theta - 5.0 * sigma);
        for (t, v) in x[first..].iter().zip(&mut y[first..]).take_while(|(t, _)| **t <= p.two_theta + 5.0 * sigma) {
            *v += p.intensity * (-0.5 * ((t - p.two_theta) / sigma).powi(2)).exp();
        }
    }
    let top = y.iter().copied().fold(0.0, f64::max);
    if top > 0.0 {
        y.iter_mut().for_each(|v| *v *= 100.0 / top);
    }
    (x, y)
}

/// The figure. `measured` is (name, points), the points in 2θ order.
pub fn plot(peaks: &[XRDPattern], measured: Option<(&str, &[(f64, f64)])>, s: &XRDSettings) -> Plot {
    let (x, y) = profile(peaks, s);
    let mut strongest: Vec<&XRDPattern> =
        peaks.iter().filter(|p| p.intensity > TAG_MIN && p.two_theta >= s.min_2theta && p.two_theta <= s.max_2theta).collect();
    strongest.sort_by(|a, b| b.intensity.total_cmp(&a.intensity));
    let tags = strongest
        .iter()
        .filter_map(|p| {
            let (h, k, l) = p.hkl.first()?;
            // On the profile: peaks that overlap rise above their own height.
            let i = x.partition_point(|t| *t < p.two_theta).min(x.len() - 1);
            Some(Tag { x: p.two_theta, y: y[i], text: format!("({h} {k} {l})").replace('-', "\u{2212}") })
        })
        .collect();
    let mut lines = Vec::new();
    if let Some((name, points)) = measured {
        let (mx, my) = points.iter().copied().unzip();
        lines.push(Line { label: Some(name.into()), ..Line::plain(Rc::new(mx), my, Ink::Text) });
    }
    lines.push(Line { label: Some("Simulation".into()), ..Line::plain(Rc::new(x), y, Ink::Cycle(0)) });
    Plot {
        xlabel: "2<i>\u{3b8}</i> (\u{b0})".into(),
        ylabel: "Intensity (%)".into(),
        xlim: (s.min_2theta, s.max_2theta),
        ylim: Some((0.0, 103.0)),
        y_ticks_to: Some(100.0),
        lines,
        tags,
        ..Default::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rendering::{mpl_style::Style, plot};

    fn peak(two_theta: f64, intensity: f64, hkl: (i32, i32, i32)) -> XRDPattern {
        XRDPattern { two_theta, intensity, hkl: vec![hkl], d_spacing: 1.0, multiplicity: 1 }
    }

    #[test]
    fn a_narrow_peak_keeps_its_height_and_place() {
        let s = XRDSettings { smoothing: 0.01, ..Default::default() };
        let (x, y) = profile(&[peak(28.443, 100.0, (1, 1, 1)), peak(47.3, 50.0, (2, 2, 0))], &s);
        let top = (0..y.len()).max_by(|a, b| y[*a].total_cmp(&y[*b])).unwrap();
        assert!((x[top] - 28.443).abs() < 0.002 && (y[top] - 100.0).abs() < 1e-9);
        let second = y[x.partition_point(|t| *t < 40.0)..].iter().copied().fold(0.0, f64::max);
        assert!((second - 50.0).abs() < 1.5, "{second}");
    }

    #[test]
    fn crowded_peaks_keep_the_strongest_label_and_one_curve_has_no_legend() {
        let peaks = [peak(30.0, 40.0, (1, 0, 0)), peak(30.4, 100.0, (1, 0, -1)), peak(60.0, 20.0, (2, 0, 0)), peak(70.0, 1.0, (3, 0, 0))];
        let s = XRDSettings::default();
        let p = plot(&peaks, None, &s);
        let py = plot::script(&p, &Style::default(), "default").py;
        assert_eq!(py.matches("ax.annotate").count(), 2, "{py}");
        assert!(py.contains("(1 0 \u{2212}1)") && py.contains("(2 0 0)") && !py.contains("ax.legend"));
        let measured = [(20.0, 5.0), (30.4, 100.0)];
        let p = plot(&peaks, Some(("sample_A", &measured)), &s);
        let py = plot::script(&p, &Style::default(), "default").py;
        assert!(py.contains("ax.legend"), "{py}");
    }

    #[test]
    fn the_strongest_peak_keeps_its_label_in_a_small_figure() {
        let mut st = Style::default();
        for size in [(6.4, 4.8), (2.25, 1.9)] {
            st.figsize = size;
            let py = plot::script(&plot(&[peak(30.0, 100.0, (1, 1, 0)), peak(60.0, 50.0, (2, 0, 0))], None, &XRDSettings::default()), &st, "default").py;
            assert!(py.contains("(1 1 0)") && py.contains("(2 0 0)"), "{size:?}\n{py}");
            assert!(py.contains(", 100.0])\n") && !py.contains("120.0"), "ticks stop at 100 %\n{py}");
        }
    }
}
