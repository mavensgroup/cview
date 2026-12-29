// src/physics/analysis/profile.rs
//
// One-dimensional profiles of a field on a periodic grid:
//
// - the planar average along a lattice direction: the mean over each grid
//   plane, against the distance along the plane's normal (in a slab of a
//   monoclinic cell that is not the length along c);
// - its macroscopic average, a running mean over one period of the layers,
//   which takes out the oscillation of the atomic planes;
// - the values along the line between two points.
//
// Of a slab's potential also the vacuum: where it is, the level on each side
// of the slab (they differ when it has a dipole), and how flat it is.

use crate::physics::analysis::slice::Field;
use nalgebra::Vector3;

/// Values against a distance, Å.
#[derive(Clone, Debug, PartialEq)]
pub struct Profile {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

/// Distance between the planes at fractional 0 and 1 along `axis`, Å.
pub fn height(field: &Field, axis: usize) -> f64 {
    // The rows of the inverse are the planes' normals over their spacing.
    1.0 / field.to_frac.row(axis).norm()
}

/// The mean over every grid plane across `axis`, at 0, h, 2h … below one
/// period.
pub fn planar_average(field: &Field, axis: usize) -> Profile {
    let y = field.plane_means(axis);
    let h = height(field, axis) / y.len() as f64;
    Profile { x: (0..y.len()).map(|i| i as f64 * h).collect(), y }
}

/// The running mean of a periodic profile over `length` Å.
pub fn macroscopic(p: &Profile, period: f64, length: f64) -> Vec<f64> {
    let n = p.y.len();
    let h = period / n as f64;
    let half = 0.5 * length / h;
    if n < 2 || half.is_nan() || half <= 0.0 {
        return p.y.clone();
    }
    // The integral of the linear interpolant from sample 0 to position u, over
    // whole periods too.
    let mut sum = vec![0.0; n + 1];
    for i in 0..n {
        sum[i + 1] = sum[i] + 0.5 * (p.y[i] + p.y[(i + 1) % n]);
    }
    let integral = |u: f64| {
        let turns = (u / n as f64).floor();
        let v = u - turns * n as f64;
        let i = (v as usize).min(n - 1);
        let t = v - i as f64;
        let (a, b) = (p.y[i], p.y[(i + 1) % n]);
        turns * sum[n] + sum[i] + a * t + 0.5 * (b - a) * t * t
    };
    (0..n).map(|i| (integral(i as f64 + half) - integral(i as f64 - half)) / (2.0 * half)).collect()
}

/// `n` values along the straight line from `from` to `to` (fractional).
pub fn along(field: &Field, from: Vector3<f64>, to: Vector3<f64>, n: usize) -> Profile {
    let length = (field.to_cart * (to - from)).norm();
    let n = n.max(2);
    let t = |i: usize| i as f64 / (n - 1) as f64;
    Profile { x: (0..n).map(|i| t(i) * length).collect(), y: (0..n).map(|i| field.at(from + (to - from) * t(i))).collect() }
}

/// The vacuum of a slab along an axis. Distances in Å from fractional 0.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vacuum {
    /// From the slab's upper side to its lower one (beyond one period when it
    /// goes round).
    pub from: f64,
    pub to: f64,
    /// The level beside each of them: above the slab, and below it.
    pub levels: [f64; 2],
    /// How much the potential still varies round each: over the stretch from
    /// three tenths into the vacuum to near its middle. A vacuum level means
    /// something only when this is small.
    pub drift: [f64; 2],
}

/// Where a level is looked for: from this part of the vacuum's width, to
/// `STEP` Å from its middle, where a dipole correction puts its step.
const CLEAR: f64 = 0.3;
const STEP: f64 = 1.0;
/// A level that varies by more than this (eV) is not one.
pub const FLAT: f64 = 0.05;
/// A gap between atoms narrower than this is no vacuum, Å.
const LEAST: f64 = 8.0;

/// The vacuum of a potential `p` whose atoms lie at `heights` (Å, in one
/// period). None when no gap between them is wide enough.
pub fn vacuum(p: &Profile, period: f64, heights: &[f64]) -> Option<Vacuum> {
    let mut z: Vec<f64> = heights.iter().map(|h| h.rem_euclid(period)).collect();
    z.sort_by(f64::total_cmp);
    let after = |i: usize| z.get(i + 1).copied().unwrap_or(z[0] + period);
    let i = (0..z.len()).max_by(|a, b| (after(*a) - z[*a]).total_cmp(&(after(*b) - z[*b])))?;
    let (from, to) = (z[i], after(i));
    if to - from < LEAST {
        return None;
    }
    let n = p.y.len();
    let value = |x: f64| {
        let u = (x / period).rem_euclid(1.0) * n as f64;
        let (k, t) = (u as usize % n, u.fract());
        p.y[k] * (1.0 - t) + p.y[(k + 1) % n] * t
    };
    let mid = 0.5 * (from + to);
    let clear = CLEAR * (to - from);
    // The mean of the third nearest the middle, and the spread of all.
    let level = |outer: f64, inner: f64| -> (f64, f64) {
        let v: Vec<f64> = (0..=60).map(|k| value(outer + (inner - outer) * k as f64 / 60.0)).collect();
        let (lo, hi) = v.iter().fold((f64::MAX, f64::MIN), |a, x| (a.0.min(*x), a.1.max(*x)));
        (v[40..].iter().sum::<f64>() / 21.0, hi - lo)
    };
    let (above, below) = (level(from + clear, mid - STEP), level(to - clear, mid + STEP));
    Some(Vacuum { from, to, levels: [above.0, below.0], drift: [above.1, below.1] })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    fn field(n: [usize; 3], lattice: [[f64; 3]; 3], f: impl Fn([f64; 3]) -> f64) -> Field {
        let mut v = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    v.push(f([i as f64 / n[0] as f64, j as f64 / n[1] as f64, k as f64 / n[2] as f64]));
                }
            }
        }
        Field::new(v, n, &lattice).unwrap()
    }

    #[test]
    fn planes_are_averaged_along_their_normal() {
        // c leans over: its length is 10.4, the planes are 10 Å apart.
        let lattice = [[4.0, 0.0, 0.0], [0.0, 5.0, 0.0], [3.0, 0.0, 10.0]];
        let f = field([6, 8, 20], lattice, |r| (TAU * r[2]).cos() + 5.0 * (TAU * r[0]).sin() * (TAU * r[1]).cos());
        let p = planar_average(&f, 2);
        assert!((height(&f, 2) - 10.0).abs() < 1e-12 && p.y.len() == 20);
        assert!((p.x[1] - 0.5).abs() < 1e-12);
        assert!(p.y.iter().enumerate().all(|(k, y)| (y - (TAU * k as f64 / 20.0).cos()).abs() < 1e-12));
        let a = planar_average(&f, 0);
        assert!(a.y.len() == 6 && a.y.iter().all(|y| y.abs() < 1e-12));
    }

    #[test]
    fn the_macroscopic_average_takes_out_one_period() {
        let n = 240;
        let layers = Profile { x: vec![], y: (0..n).map(|i| 3.0 + (TAU * 6.0 * i as f64 / n as f64).sin()).collect() };
        // Six layers in 12 Å.
        assert!(macroscopic(&layers, 12.0, 2.0).iter().all(|y| (y - 3.0).abs() < 1e-9));
        assert!(macroscopic(&layers, 12.0, 12.0).iter().all(|y| (y - 3.0).abs() < 1e-9));
        assert_eq!(macroscopic(&layers, 12.0, 0.0), layers.y);
        // The mean stays.
        let m = macroscopic(&layers, 12.0, 0.7);
        assert!((m.iter().sum::<f64>() / n as f64 - 3.0).abs() < 1e-9);
    }

    #[test]
    fn a_line_between_two_points() {
        let f = field([20, 20, 20], [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]], |r| (TAU * r[0]).cos());
        let p = along(&f, Vector3::new(0.0, 0.2, 0.2), Vector3::new(1.0, 0.2, 0.2), 41);
        assert!((p.x[40] - 10.0).abs() < 1e-12);
        assert!(p.y.iter().enumerate().all(|(i, y)| (y - (TAU * i as f64 / 40.0).cos()).abs() < 5e-3));
    }

    /// A slab from 0 to 6 Å in a period of 30 Å with the level `up` above it
    /// and `down` below, a dipole correction's step in the middle.
    fn slab(up: f64, down: f64) -> Profile {
        let n = 300;
        let y = (0..n)
            .map(|i| {
                let x = 30.0 * i as f64 / n as f64;
                let far = |d: f64| 1.0 - (-d / 0.4).exp();
                if x < 6.0 {
                    -10.0
                } else if x < 18.0 {
                    -10.0 + (up + 10.0) * far(x - 6.0)
                } else {
                    -10.0 + (down + 10.0) * far(30.0 - x)
                }
            })
            .collect();
        Profile { x: vec![], y }
    }

    #[test]
    fn the_level_on_each_side_of_a_slab() {
        let v = vacuum(&slab(4.0, 5.5), 30.0, &[0.0, 2.0, 4.0, 6.0]).unwrap();
        assert_eq!((v.from, v.to), (6.0, 30.0));
        assert!((v.levels[0] - 4.0).abs() < 1e-3 && (v.levels[1] - 5.5).abs() < 1e-3, "{v:?}");
        assert!(v.drift.iter().all(|r| *r < FLAT));
        // A vacuum with a field in it has no level.
        let mut field = slab(4.0, 4.0);
        field.y.iter_mut().enumerate().filter(|(i, _)| *i > 60).for_each(|(i, y)| *y += 0.005 * i as f64);
        assert!(vacuum(&field, 30.0, &[0.0, 6.0]).unwrap().drift.iter().all(|d| *d > FLAT));
        // The slab across the cell's edge, and none at all.
        let v = vacuum(&slab(4.0, 4.0), 30.0, &[-1.0, 0.0, 6.0]).unwrap();
        assert!((v.to - 29.0).abs() < 1e-9);
        assert!(vacuum(&slab(4.0, 4.0), 30.0, &[0.0, 7.5, 15.0, 22.5]).is_none());
        assert!(vacuum(&slab(4.0, 4.0), 30.0, &[]).is_none());
    }
}
