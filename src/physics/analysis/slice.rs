// src/physics/analysis/slice.rs
//
// A planar cut through a field on a periodic grid (a density, a potential,
// ELF), for the 2D page of the Charge Density window:
//
// - `Field`: the values, with interpolation anywhere in space and quantiles
//   over the whole cell (so a colour scale stays put while the plane moves).
// - `Frame`: where the plane lies: a face of the cell, an (h k l) plane or the
//   plane through three atoms, with Cartesian axes in it.
// - `sample`: the field on a regular grid of the plane, in Å.
// - `atoms_near`: the atoms (all periodic images) close to it.
// - `contour`: a level's lines, joined into paths.
//
// Coordinates (x, y) in the plane are Cartesian, in Å: nothing is sheared or
// stretched whatever the cell.

use crate::io::chgcar::ChgcarAtom;
use crate::physics::analysis::charge_density::SlicePlane;
use crate::utils::geometry::NearestImage;
use nalgebra::{Matrix3, Vector3};
use rayon::prelude::*;
use std::collections::HashMap;

/// A scalar field on a periodic grid (x fastest).
pub struct Field {
    data: Vec<f64>,
    n: [usize; 3],
    /// Columns are the lattice vectors: fractional → Cartesian (Å).
    pub to_cart: Matrix3<f64>,
    pub to_frac: Matrix3<f64>,
    /// An ascending sample of the values, for `quantile`.
    sorted: Vec<f64>,
}

impl Field {
    /// None for a singular lattice or data that do not match the grid.
    pub fn new(data: Vec<f64>, n: [usize; 3], lattice: &[[f64; 3]; 3]) -> Option<Field> {
        let to_cart = Matrix3::from_columns(&[Vector3::from(lattice[0]), Vector3::from(lattice[1]), Vector3::from(lattice[2])]);
        let to_frac = to_cart.try_inverse()?;
        if data.is_empty() || data.len() != n[0].checked_mul(n[1])?.checked_mul(n[2])? {
            return None;
        }
        // A prime stride, so the sample does not follow the grid's rows.
        let stride = [1, 2, 3, 5, 11, 23, 47, 97, 199, 397].into_iter().find(|s| data.len() / s <= 400_000).unwrap_or(797);
        let mut sorted: Vec<f64> = data.iter().step_by(stride).copied().filter(|v| v.is_finite()).collect();
        // The true ends are always in it.
        let ends = data.iter().copied().filter(|v| v.is_finite()).fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v), b.max(v)));
        if sorted.is_empty() || ends.0 > ends.1 {
            return None;
        }
        sorted.extend([ends.0, ends.1]);
        sorted.sort_by(f64::total_cmp);
        Some(Field { data, n, to_cart, to_frac, sorted })
    }

    /// The mean over each grid plane across lattice direction `axis`.
    pub fn plane_means(&self, axis: usize) -> Vec<f64> {
        let stride = [1, self.n[0], self.n[0] * self.n[1]][axis];
        let mut sum = vec![0.0; self.n[axis]];
        for (i, v) in self.data.iter().enumerate() {
            sum[i / stride % self.n[axis]] += v;
        }
        let each = (self.data.len() / self.n[axis]) as f64;
        sum.iter_mut().for_each(|s| *s /= each);
        sum
    }

    /// The value below which the fraction `q` of the cell lies.
    pub fn quantile(&self, q: f64) -> f64 {
        self.sorted[((self.sorted.len() - 1) as f64 * q.clamp(0.0, 1.0)).round() as usize]
    }

    /// The |value| below which the fraction `q` of the cell lies.
    pub fn abs_quantile(&self, q: f64) -> f64 {
        let mut a: Vec<f64> = self.sorted.iter().map(|v| v.abs()).collect();
        a.sort_by(f64::total_cmp);
        a[((a.len() - 1) as f64 * q.clamp(0.0, 1.0)).round() as usize]
    }

    /// The field at fractional coordinates, by cubic (Catmull–Rom)
    /// interpolation along each axis: exact at the grid points, smooth
    /// between them, and local, so the spikes at nuclei leave no ripples
    /// elsewhere.
    pub fn at(&self, f: Vector3<f64>) -> f64 {
        let mut index = [[0usize; 4]; 3];
        let mut weight = [[0f64; 4]; 3];
        for a in 0..3 {
            let u = f[a] * self.n[a] as f64;
            // A position a rounding error off a grid point is on it.
            let u = if (u - u.round()).abs() < 1e-9 { u.round() } else { u };
            let base = u.floor();
            let t = u - base;
            let n = self.n[a] as i64;
            for (k, i) in index[a].iter_mut().enumerate() {
                *i = (base as i64 + k as i64 - 1).rem_euclid(n) as usize;
            }
            weight[a] = [
                0.5 * t * (-1.0 + t * (2.0 - t)),
                1.0 + 0.5 * t * t * (-5.0 + 3.0 * t),
                0.5 * t * (1.0 + t * (4.0 - 3.0 * t)),
                0.5 * t * t * (t - 1.0),
            ];
        }
        let mut sum = 0.0;
        for (k, wz) in index[2].iter().zip(weight[2]) {
            if wz == 0.0 {
                continue;
            }
            for (j, wy) in index[1].iter().zip(weight[1]) {
                if wy == 0.0 {
                    continue;
                }
                let row = self.n[0] * (j + self.n[1] * k);
                let line: f64 = index[0].iter().zip(weight[0]).map(|(i, w)| w * self.data[row + i]).sum();
                sum += wz * wy * line;
            }
        }
        sum
    }
}

/// Which plane to cut.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Plane {
    /// Parallel to a face of the cell, `position` (0 to 1) along the axis
    /// across it.
    Axis { plane: SlicePlane, position: f64 },
    /// (h k l), `offset` (0 to 1) of the way across the cell.
    Hkl { hkl: [i32; 3], offset: f64 },
    /// Through three atoms (indices in the file's order), each taken at its
    /// image nearest to the first.
    Atoms([usize; 3]),
}

/// A rectangle in the plane, Å.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rect {
    pub x: (f64, f64),
    pub y: (f64, f64),
}

impl Rect {
    fn around(points: &[(f64, f64)]) -> Rect {
        let span = |v: &dyn Fn(&(f64, f64)) -> f64| points.iter().map(v).fold((f64::MAX, f64::MIN), |(a, b), x| (a.min(x), b.max(x)));
        Rect { x: span(&|p| p.0), y: span(&|p| p.1) }
    }

    pub fn width(&self) -> f64 {
        self.x.1 - self.x.0
    }

    pub fn height(&self) -> f64 {
        self.y.1 - self.y.0
    }

    /// `k` times as wide and high about its centre.
    pub fn scaled(&self, k: f64) -> Rect {
        let s = |(a, b): (f64, f64)| (0.5 * (a + b) - 0.5 * k * (b - a), 0.5 * (a + b) + 0.5 * k * (b - a));
        Rect { x: s(self.x), y: s(self.y) }
    }
}

/// A plane with Cartesian axes in it. Seen from the side `normal` points to,
/// `u` runs right and `v` up.
#[derive(Clone, Debug)]
pub struct Frame {
    /// Cartesian position of (x, y) = (0, 0).
    pub origin: Vector3<f64>,
    pub u: Vector3<f64>,
    pub v: Vector3<f64>,
    pub normal: Vector3<f64>,
    /// Where the plane cuts the cell, in order around it; empty when it only
    /// touches the cell, and for a plane through atoms.
    pub outline: Vec<(f64, f64)>,
    /// What to show at first: the outline's box, or the three atoms and
    /// their surroundings.
    pub rect: Rect,
    /// What `u` runs along ("a", "[1 −1 0]", "Ti1–O4"), and `v`.
    pub names: (String, String),
}

/// The largest index searched for a lattice vector in a plane.
const REACH: i32 = 6;

impl Frame {
    pub fn new(field: &Field, plane: Plane, atoms: &[ChgcarAtom]) -> Result<Frame, String> {
        let m = &field.to_cart;
        match plane {
            Plane::Axis { plane, position } => {
                let (across, a, b) = match plane {
                    SlicePlane::XY => (2, 0, 1),
                    SlicePlane::XZ => (1, 0, 2),
                    SlicePlane::YZ => (0, 1, 2),
                };
                let (ea, eb) = (m.column(a).into_owned(), m.column(b).into_owned());
                let u = ea.normalize();
                let v = (eb - u * eb.dot(&u)).normalize();
                let origin = m.column(across) * position.clamp(0.0, 1.0);
                let axes = ["a", "b", "c"];
                let right_angle = eb.dot(&u).abs() < 1e-3 * eb.norm();
                let names = (axes[a].to_string(), if right_angle { axes[b].into() } else { format!("\u{22a5} {}", axes[a]) });
                // The cell's corner is (0, 0) even where the cut is a face.
                let (x, y) = (eb.dot(&u), eb.dot(&v));
                let outline = vec![(0.0, 0.0), (ea.norm(), 0.0), (ea.norm() + x, y), (x, y)];
                Ok(Frame { origin, u, v, normal: u.cross(&v), rect: Rect::around(&outline), outline, names })
            }
            Plane::Hkl { hkl, offset } => {
                if hkl == [0; 3] {
                    return Err("(0 0 0) is not a plane".into());
                }
                let normal = reciprocal(field, hkl).normalize();
                let (step, along) = shortest_in_plane(field, hkl);
                let u = (along - normal * along.dot(&normal)).normalize();
                let v = normal.cross(&u);
                let corners: Vec<Vector3<f64>> = (0..8).map(|i| m * corner(i)).collect();
                let (lo, hi) = corners.iter().map(|p| p.dot(&normal)).fold((f64::MAX, f64::MIN), |(a, b), x| (a.min(x), b.max(x)));
                let base = normal * (lo + offset.clamp(0.0, 1.0) * (hi - lo));
                let outline = cut_cell(&corners, base, normal, u, v);
                let seen: Vec<(f64, f64)> =
                    if outline.is_empty() { corners.iter().map(|p| (p.dot(&u), p.dot(&v))).collect() } else { outline.clone() };
                let r = Rect::around(&seen);
                let origin = base + u * r.x.0 + v * r.y.0;
                let outline = outline.iter().map(|p| (p.0 - r.x.0, p.1 - r.y.0)).collect();
                let name = direction(step);
                Ok(Frame {
                    origin,
                    u,
                    v,
                    normal,
                    outline,
                    rect: Rect { x: (0.0, r.width()), y: (0.0, r.height()) },
                    names: (name.clone(), format!("\u{22a5} {name}")),
                })
            }
            Plane::Atoms(ids) => {
                let near = NearestImage::new(m).ok_or("the cell is singular")?;
                let mut at = [Vector3::zeros(); 3];
                for (slot, &i) in at.iter_mut().zip(&ids) {
                    let atom = atoms.get(i).ok_or_else(|| format!("there is no atom {}: the file has {}", i + 1, atoms.len()))?;
                    *slot = m * Vector3::from(atom.frac_coords);
                }
                let first = at[0];
                let (ab, ac) = (near.shortest(at[1] - first), near.shortest(at[2] - first));
                let cross = ab.cross(&ac);
                if cross.norm() < 1e-2 * ab.norm() * ac.norm() || ab.norm() < 1e-3 {
                    return Err("these three atoms lie on one line (or are the same atom): pick others".into());
                }
                let u = ab.normalize();
                let v = (ac - u * ac.dot(&u)).normalize();
                let points = [(0.0, 0.0), (ab.norm(), 0.0), (ac.dot(&u), ac.dot(&v))];
                // The three and what they are bonded to.
                const AROUND: f64 = 2.0;
                let r = Rect::around(&points);
                let origin = first + u * (r.x.0 - AROUND) + v * (r.y.0 - AROUND);
                let name = |i: usize| format!("{}{}", atoms[i].element, i + 1);
                let along = format!("{}\u{2013}{}", name(ids[0]), name(ids[1]));
                Ok(Frame {
                    origin,
                    u,
                    v,
                    normal: u.cross(&v),
                    outline: Vec::new(),
                    rect: Rect { x: (0.0, r.width() + 2.0 * AROUND), y: (0.0, r.height() + 2.0 * AROUND) },
                    names: (along.clone(), format!("\u{22a5} {along}")),
                })
            }
        }
    }

    pub fn point(&self, x: f64, y: f64) -> Vector3<f64> {
        self.origin + self.u * x + self.v * y
    }
}

/// h a* + k b* + l c* (without 2π), normal to the plane.
fn reciprocal(field: &Field, hkl: [i32; 3]) -> Vector3<f64> {
    field.to_frac.transpose() * Vector3::new(hkl[0] as f64, hkl[1] as f64, hkl[2] as f64)
}

fn corner(i: usize) -> Vector3<f64> {
    Vector3::new((i & 1) as f64, (i >> 1 & 1) as f64, (i >> 2 & 1) as f64)
}

/// The shortest lattice vector in (h k l): its indices and itself. Of equal
/// ones (to 1 %, for relaxed cells) an axis before a diagonal, a before b.
fn shortest_in_plane(field: &Field, hkl: [i32; 3]) -> ([i32; 3], Vector3<f64>) {
    let [h, k, l] = hkl;
    let r = hkl.iter().map(|x| x.abs()).max().unwrap_or(1).min(REACH);
    // These three lie in the plane whatever its indices.
    let mut steps = vec![[k, -h, 0], [l, 0, -h], [0, l, -k]];
    for x in -r..=r {
        for y in -r..=r {
            steps.extend((-r..=r).map(|z| [x, y, z]).filter(|s| h * s[0] + k * s[1] + l * s[2] == 0));
        }
    }
    let rank = |s: &[i32; 3]| (s.iter().filter(|x| **x == 0).count(), s[0], s[1]);
    let mut best: Option<([i32; 3], Vector3<f64>)> = None;
    for s in steps.into_iter().filter(|s| *s != [0; 3]) {
        // Written with its first index positive.
        let sign = s.iter().find(|x| **x != 0).map_or(1, |x| x.signum());
        let s = s.map(|x| x * sign);
        let v = field.to_cart * Vector3::new(s[0] as f64, s[1] as f64, s[2] as f64);
        let better = best.as_ref().is_none_or(|(t, w)| {
            let (new, old) = (v.norm(), w.norm());
            new < 0.99 * old || (new < 1.01 * old && rank(&s) > rank(t))
        });
        if better {
            best = Some((s, v));
        }
    }
    best.unwrap_or(([1, 0, 0], field.to_cart.column(0).into_owned()))
}

/// "[1 −1 0]".
pub fn direction(s: [i32; 3]) -> String {
    format!("[{}]", s.map(|x| x.to_string().replace('-', "\u{2212}")).join(" "))
}

/// The polygon in which the plane through `base` cuts the cell, as in-plane
/// coordinates in order around it; empty when it only touches it.
fn cut_cell(corners: &[Vector3<f64>], base: Vector3<f64>, normal: Vector3<f64>, u: Vector3<f64>, v: Vector3<f64>) -> Vec<(f64, f64)> {
    let mut points: Vec<(f64, f64)> = Vec::new();
    // The cell's edges join corners that differ in one coordinate.
    for i in 0..8usize {
        for axis in [1usize, 2, 4].into_iter().filter(|a| i & a == 0) {
            let (p, q) = (corners[i], corners[i | axis]);
            let step = (q - p).dot(&normal);
            if step.abs() < 1e-9 * (q - p).norm() {
                continue;
            }
            let t = (base - p).dot(&normal) / step;
            if (-1e-6..=1.0 + 1e-6).contains(&t) {
                let c = p + (q - p) * t.clamp(0.0, 1.0);
                let c = (c.dot(&u), c.dot(&v));
                if points.iter().all(|o| (o.0 - c.0).hypot(o.1 - c.1) > 1e-4) {
                    points.push(c);
                }
            }
        }
    }
    if points.len() < 3 {
        return Vec::new();
    }
    let n = points.len() as f64;
    let (cx, cy) = points.iter().fold((0.0, 0.0), |(a, b), p| (a + p.0 / n, b + p.1 / n));
    points.sort_by(|a, b| (a.1 - cy).atan2(a.0 - cx).total_cmp(&(b.1 - cy).atan2(b.0 - cx)));
    points
}

/// Values on a regular grid of a rectangle, its edges included.
#[derive(Clone, Debug)]
pub struct Samples {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Rows of constant y, y ascending.
    pub z: Vec<f64>,
}

impl Samples {
    pub fn min_max(&self) -> (f64, f64) {
        self.z.iter().fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v)))
    }
}

/// The field over `rect` of the plane, `most` points along its longer side.
pub fn sample(field: &Field, frame: &Frame, rect: &Rect, most: usize) -> Samples {
    let step = rect.width().max(rect.height()) / (most.max(2) - 1) as f64;
    let axis = |(a, b): (f64, f64)| -> Vec<f64> {
        let n = (((b - a) / step).round() as usize).max(1);
        (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).collect()
    };
    let (x, y) = (axis(rect.x), axis(rect.y));
    let z = y
        .par_iter()
        .flat_map_iter(|&yy| x.iter().map(move |&xx| (xx, yy)))
        .map(|(xx, yy)| field.at(field.to_frac * frame.point(xx, yy)))
        .collect();
    Samples { x, y, z }
}

/// An atom (or a periodic image of it) near the plane.
#[derive(Clone, Debug, PartialEq)]
pub struct NearAtom {
    /// Its place in the file.
    pub index: usize,
    pub x: f64,
    pub y: f64,
    /// Its distance from the plane, Å; positive on the viewer's side.
    pub height: f64,
}

/// Whether (x, y) is in the convex polygon, to 1e-3 Å.
fn inside(p: (f64, f64), polygon: &[(f64, f64)]) -> bool {
    (0..polygon.len()).all(|i| {
        let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
        let edge = (b.0 - a.0, b.1 - a.1);
        let len = edge.0.hypot(edge.1).max(1e-12);
        (edge.0 * (p.1 - a.1) - edge.1 * (p.0 - a.0)) / len > -1e-3
    })
}

/// The atoms within `tolerance` Å of the plane, every periodic image inside
/// `rect` (or, with `cell`, inside the plane's cut through the cell).
/// Farthest from the viewer first.
pub fn atoms_near(field: &Field, frame: &Frame, rect: &Rect, cell: bool, atoms: &[ChgcarAtom], tolerance: f64) -> Vec<NearAtom> {
    // The lattice translations that can reach the slab over the rectangle.
    let mut lo = Vector3::repeat(f64::MAX);
    let mut hi = Vector3::repeat(f64::MIN);
    for x in [rect.x.0, rect.x.1] {
        for y in [rect.y.0, rect.y.1] {
            for h in [-tolerance, tolerance] {
                let f = field.to_frac * (frame.point(x, y) + frame.normal * h);
                lo = lo.inf(&f);
                hi = hi.sup(&f);
            }
        }
    }
    let mut out = Vec::new();
    for (index, atom) in atoms.iter().enumerate() {
        let f = Vector3::from(atom.frac_coords);
        let range = |a: usize| ((lo[a] - f[a] - 1e-3).ceil() as i64)..=((hi[a] - f[a] + 1e-3).floor() as i64);
        for i in range(0) {
            for j in range(1) {
                for k in range(2) {
                    let r = field.to_cart * (f + Vector3::new(i as f64, j as f64, k as f64)) - frame.origin;
                    let (x, y, height) = (r.dot(&frame.u), r.dot(&frame.v), r.dot(&frame.normal));
                    let on = |v: f64, (a, b): (f64, f64)| v > a - 1e-3 && v < b + 1e-3;
                    if height.abs() <= tolerance
                        && on(x, rect.x)
                        && on(y, rect.y)
                        && (!cell || frame.outline.is_empty() || inside((x, y), &frame.outline))
                    {
                        out.push(NearAtom { index, x, y, height });
                    }
                }
            }
        }
    }
    out.sort_by(|a, b| a.height.total_cmp(&b.height));
    out
}

/// The lines where `z` (rows of `nx`) crosses `level`, in index coordinates
/// (column, row), each joined into one path; a closed one ends where it
/// began. Linear between neighbouring samples, saddles settled by the mean of
/// the four corners, as matplotlib does.
pub fn contour(z: &[f64], nx: usize, level: f64) -> Vec<Vec<(f64, f64)>> {
    if nx < 2 || z.len() < 2 * nx {
        return Vec::new();
    }
    let ny = z.len() / nx;
    let above = |i: usize, j: usize| z[j * nx + i] >= level;
    // A crossing is named by its grid edge: (sample, 0) towards the next
    // column, (sample, 1) towards the next row.
    type Edge = (usize, u8);
    let mut next: HashMap<Edge, [Option<Edge>; 2]> = HashMap::new();
    let mut order: Vec<Edge> = Vec::new();
    let mut join = |a: Edge, b: Edge| {
        for (from, to) in [(a, b), (b, a)] {
            let slot = next.entry(from).or_insert_with(|| {
                order.push(from);
                [None, None]
            });
            let free = if slot[0].is_none() { 0 } else { 1 };
            slot[free] = Some(to);
        }
    };
    for j in 0..ny - 1 {
        for i in 0..nx - 1 {
            let corners = [above(i, j), above(i + 1, j), above(i + 1, j + 1), above(i, j + 1)];
            if corners.iter().all(|c| *c) || corners.iter().all(|c| !*c) {
                continue;
            }
            let s = j * nx + i;
            if [s, s + 1, s + nx, s + nx + 1].iter().any(|k| !z[*k].is_finite()) {
                continue;
            }
            let (bottom, right, top, left) = ((s, 0), (s + 1, 1), (s + nx, 0), (s, 1));
            let crossed: Vec<Edge> = [
                (corners[0] != corners[1], bottom),
                (corners[1] != corners[2], right),
                (corners[2] != corners[3], top),
                (corners[3] != corners[0], left),
            ]
            .into_iter()
            .filter_map(|(c, e)| c.then_some(e))
            .collect();
            match crossed.as_slice() {
                [a, b] => join(*a, *b),
                [_, _, _, _] => {
                    let middle = 0.25 * (z[s] + z[s + 1] + z[s + nx] + z[s + nx + 1]) >= level;
                    // The corner like the middle is joined to its opposite.
                    if middle == corners[0] {
                        join(bottom, right);
                        join(top, left);
                    } else {
                        join(bottom, left);
                        join(top, right);
                    }
                }
                _ => {}
            }
        }
    }
    let place = |(s, way): Edge| -> (f64, f64) {
        let t = if way == 0 { s + 1 } else { s + nx };
        let d = z[t] - z[s];
        let f = if d.abs() > 0.0 { ((level - z[s]) / d).clamp(0.0, 1.0) } else { 0.5 };
        let (i, j) = ((s % nx) as f64, (s / nx) as f64);
        if way == 0 { (i + f, j) } else { (i, j + f) }
    };
    let mut paths = Vec::new();
    let mut walk = |start: Edge, next: &mut HashMap<Edge, [Option<Edge>; 2]>| {
        let mut path = vec![place(start)];
        let mut at = start;
        while let Some(to) = next.get_mut(&at).and_then(|s| s[0].take().or_else(|| s[1].take())) {
            // Take the link back out as well.
            if let Some(s) = next.get_mut(&to) {
                if let Some(back) = s.iter_mut().find(|e| **e == Some(at)) {
                    *back = None;
                }
            }
            path.push(place(to));
            at = to;
        }
        if path.len() > 1 {
            paths.push(path);
        }
    };
    // Open lines from their ends first, then the closed ones.
    for e in &order {
        if next.get(e).is_some_and(|s| s.iter().flatten().count() == 1) {
            walk(*e, &mut next);
        }
    }
    for e in &order {
        if next.get(e).is_some_and(|s| s.iter().flatten().count() == 2) {
            walk(*e, &mut next);
        }
    }
    paths
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    const TRICLINIC: [[f64; 3]; 3] = [[4.0, 0.3, 0.1], [1.2, 4.5, 0.2], [0.7, 1.1, 5.5]];
    const HEXAGONAL: [[f64; 3]; 3] = [[4.0, 0.0, 0.0], [-2.0, 3.4641016151, 0.0], [0.0, 0.0, 6.0]];
    const CUBIC: [[f64; 3]; 3] = [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]];

    fn field(lattice: [[f64; 3]; 3], n: [usize; 3], f: impl Fn(Vector3<f64>) -> f64) -> Field {
        let mut data = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    data.push(f(Vector3::new(i as f64 / n[0] as f64, j as f64 / n[1] as f64, k as f64 / n[2] as f64)));
                }
            }
        }
        Field::new(data, n, &lattice).unwrap()
    }

    fn wave(f: Vector3<f64>) -> f64 {
        (TAU * (f.x + f.z)).cos() + 0.5 * (TAU * (2.0 * f.y - f.x)).sin()
    }

    fn atom(element: &str, f: [f64; 3]) -> ChgcarAtom {
        ChgcarAtom { element: element.into(), frac_coords: f }
    }

    #[test]
    fn interpolation_is_exact_on_the_grid_and_close_between() {
        let g = field(TRICLINIC, [24, 28, 32], wave);
        assert_eq!(g.at(Vector3::new(5.0 / 24.0, 27.0 / 28.0, 3.0 / 32.0)), wave(Vector3::new(5.0 / 24.0, 27.0 / 28.0, 3.0 / 32.0)));
        for k in 0..300 {
            let f = Vector3::new(0.137, 0.291, 0.419) * k as f64;
            assert!((g.at(f) - wave(f)).abs() < 6e-3, "{f:?}: {} for {}", g.at(f), wave(f));
        }
    }

    #[test]
    fn every_plane_is_sampled_where_it_is() {
        let atoms = [atom("A", [0.1, 0.2, 0.3]), atom("B", [0.4, 0.3, 0.9]), atom("C", [0.8, 0.7, 0.2])];
        for lattice in [CUBIC, HEXAGONAL, TRICLINIC] {
            let g = field(lattice, [30, 30, 30], wave);
            for plane in [
                Plane::Axis { plane: SlicePlane::XY, position: 0.37 },
                Plane::Axis { plane: SlicePlane::XZ, position: 0.0 },
                Plane::Axis { plane: SlicePlane::YZ, position: 1.0 },
                Plane::Hkl { hkl: [1, 1, 1], offset: 0.4 },
                Plane::Hkl { hkl: [2, -1, 3], offset: 0.8 },
                Plane::Atoms([0, 1, 2]),
            ] {
                let fr = Frame::new(&g, plane, &atoms).unwrap();
                // Unit axes at right angles, the normal towards the viewer.
                assert!((fr.u.norm() - 1.0).abs() < 1e-9 && fr.u.dot(&fr.v).abs() < 1e-9 && fr.u.dot(&fr.normal).abs() < 1e-9);
                let s = sample(&g, &fr, &fr.rect, 60);
                assert_eq!(s.z.len(), s.x.len() * s.y.len());
                for (j, y) in s.y.iter().enumerate().step_by(7) {
                    for (i, x) in s.x.iter().enumerate().step_by(7) {
                        let f = g.to_frac * fr.point(*x, *y);
                        assert!((s.z[j * s.x.len() + i] - wave(f)).abs() < 6e-3);
                        // And the point is on the plane asked for.
                        match plane {
                            Plane::Axis { plane: SlicePlane::XY, position } => assert!((f.z - position).abs() < 1e-9),
                            Plane::Axis { plane: SlicePlane::XZ, position } => assert!((f.y - position).abs() < 1e-9),
                            Plane::Axis { plane: SlicePlane::YZ, position } => assert!((f.x - position).abs() < 1e-9),
                            Plane::Hkl { hkl, .. } => {
                                let on = |f: Vector3<f64>| hkl[0] as f64 * f.x + hkl[1] as f64 * f.y + hkl[2] as f64 * f.z;
                                assert!((on(f) - on(g.to_frac * fr.origin)).abs() < 1e-9);
                            }
                            Plane::Atoms(_) => {}
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_face_and_its_miller_plane_are_one_picture() {
        for lattice in [CUBIC, HEXAGONAL, TRICLINIC] {
            let g = field(lattice, [12, 12, 12], wave);
            let xy = Frame::new(&g, Plane::Axis { plane: SlicePlane::XY, position: 0.5 }, &[]).unwrap();
            let hkl = Frame::new(&g, Plane::Hkl { hkl: [0, 0, 1], offset: 0.5 }, &[]).unwrap();
            assert!((xy.u - hkl.u).norm() < 1e-9 && (xy.v - hkl.v).norm() < 1e-9, "{lattice:?}");
            assert!((xy.rect.width() - hkl.rect.width()).abs() < 1e-6 && (xy.rect.height() - hkl.rect.height()).abs() < 1e-6);
            let a = xy.point(xy.rect.x.0, xy.rect.y.0);
            assert!((a - hkl.point(0.0, 0.0)).norm() < 1e-6);
        }
        let g = field(CUBIC, [4, 4, 4], wave);
        let f = Frame::new(&g, Plane::Hkl { hkl: [1, 1, 0], offset: 0.5 }, &[]).unwrap();
        assert_eq!(f.names.0, "[0 0 1]");
        assert!(Frame::new(&g, Plane::Hkl { hkl: [0; 3], offset: 0.5 }, &[]).is_err());
        // (1 1 1) through the middle of a cube: a hexagon; at a corner, nothing.
        assert_eq!(Frame::new(&g, Plane::Hkl { hkl: [1, 1, 1], offset: 0.5 }, &[]).unwrap().outline.len(), 6);
        assert!(Frame::new(&g, Plane::Hkl { hkl: [1, 1, 1], offset: 0.0 }, &[]).unwrap().outline.is_empty());
    }

    #[test]
    fn a_plane_through_atoms_holds_them_at_their_distances() {
        let g = field(TRICLINIC, [8, 8, 8], wave);
        // The second sits across the cell's face from the first.
        let atoms = [atom("Ti", [0.05, 0.1, 0.1]), atom("O", [0.9, 0.1, 0.2]), atom("O", [0.1, 0.45, 0.3]), atom("O", [0.1, 0.1, 0.1])];
        let fr = Frame::new(&g, Plane::Atoms([0, 1, 2]), &atoms).unwrap();
        let near = atoms_near(&g, &fr, &fr.rect, false, &atoms, 1e-6);
        let image = NearestImage::new(&g.to_cart).unwrap();
        let d = |a: usize, b: usize| image.shortest(g.to_cart * (Vector3::from(atoms[a].frac_coords) - Vector3::from(atoms[b].frac_coords))).norm();
        for (a, b) in [(0, 1), (0, 2)] {
            let found = near.iter().filter(|p| p.index == a).any(|p| {
                near.iter().filter(|q| q.index == b).any(|q| ((p.x - q.x).hypot(p.y - q.y) - d(a, b)).abs() < 1e-6)
            });
            assert!(found, "atoms {a} and {b} are not at {} in {near:?}", d(a, b));
        }
        assert_eq!(fr.names.0, "Ti1\u{2013}O2");
        assert!(Frame::new(&g, Plane::Atoms([0, 0, 1]), &atoms).is_err());
        assert!(Frame::new(&g, Plane::Atoms([0, 1, 9]), &atoms).unwrap_err().contains("no atom 10"));
    }

    #[test]
    fn atoms_show_at_all_their_images() {
        let g = field(HEXAGONAL, [4, 4, 4], wave);
        let atoms = [atom("X", [0.0; 3]), atom("Y", [1.0 / 3.0, 2.0 / 3.0, 0.02])];
        let fr = Frame::new(&g, Plane::Axis { plane: SlicePlane::XY, position: 0.0 }, &atoms).unwrap();
        let count = |rect: &Rect, cell: bool, i: usize, tol: f64| atoms_near(&g, &fr, rect, cell, &atoms, tol).iter().filter(|a| a.index == i).count();
        assert_eq!((count(&fr.rect, true, 0, 0.3), count(&fr.rect, true, 1, 0.3)), (4, 1));
        assert_eq!(count(&fr.rect, true, 1, 0.05), 0, "0.12 Å above the plane");
        assert!(count(&fr.rect.scaled(3.0), false, 0, 0.3) > 12);
        let y = atoms_near(&g, &fr, &fr.rect, true, &atoms, 0.3);
        assert!((y.last().unwrap().height - 0.12).abs() < 1e-9);
    }

    #[test]
    fn contours_are_whole_curves() {
        // A cone: circles around the middle, closed; cut by the edge, open.
        let n = 81;
        let z: Vec<f64> = (0..n * n).map(|k| ((k % n) as f64 - 40.0).hypot((k / n) as f64 - 40.0)).collect();
        let c = contour(&z, n, 25.0);
        assert_eq!(c.len(), 1);
        assert_eq!(c[0].first(), c[0].last(), "closed");
        assert!(c[0].iter().all(|p| ((p.0 - 40.0).hypot(p.1 - 40.0) - 25.0).abs() < 0.02));
        let c = contour(&z, n, 45.0);
        assert_eq!(c.len(), 4, "one arc in each corner");
        assert!(c.iter().all(|p| p.first() != p.last()));
        assert!(contour(&z, n, 500.0).is_empty() && contour(&[1.0], 1, 0.0).is_empty());
        // Each step of a path is within one cell, saddles included.
        let z: Vec<f64> = (0..n * n).map(|k| (0.4 * (k % n) as f64).sin() * (0.4 * (k / n) as f64).sin()).collect();
        for p in contour(&z, n, 0.0) {
            assert!(p.windows(2).all(|w| (w[0].0 - w[1].0).hypot(w[0].1 - w[1].1) < 1.5));
        }
    }

    #[test]
    fn quantiles_are_of_the_cell() {
        let g = field(CUBIC, [10, 10, 10], |f| f.x);
        assert_eq!((g.quantile(0.0), g.quantile(1.0)), (0.0, 0.9));
        assert!((g.quantile(0.5) - 0.45).abs() < 0.06);
        assert!(Field::new(vec![1.0; 7], [2, 2, 2], &CUBIC).is_none());
        assert!(Field::new(vec![f64::NAN; 8], [2, 2, 2], &CUBIC).is_none());
    }
}
