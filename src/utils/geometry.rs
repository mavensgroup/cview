// src/geometry.rs
use nalgebra::{Matrix3, Vector3};

type Point3 = [f64; 3];

/// Calculates distance between two points (Angstroms)
pub fn calculate_distance(p1: Point3, p2: Point3) -> f64 {
  let v1 = Vector3::from(p1);
  let v2 = Vector3::from(p2);
  // nalgebra's metric_distance is |v1 - v2|
  nalgebra::distance(&v1.into(), &v2.into())
}

/// Calculates angle P1-P2-P3 in degrees
pub fn calculate_angle(p1: Point3, center: Point3, p3: Point3) -> f64 {
  let c = Vector3::from(center);
  let v1 = Vector3::from(p1) - c;
  let v2 = Vector3::from(p3) - c;

  // angle() handles normalization and clamping safely internally
  v1.angle(&v2).to_degrees()
}

/// Calculates torsion (dihedral) angle P1-P2-P3-P4 in degrees
pub fn calculate_dihedral(p1: Point3, p2: Point3, p3: Point3, p4: Point3) -> f64 {
  let v1 = Vector3::from(p1);
  let v2 = Vector3::from(p2);
  let v3 = Vector3::from(p3);
  let v4 = Vector3::from(p4);

  let b1 = v2 - v1;
  let b2 = v3 - v2;
  let b3 = v4 - v3;

  // Normal to plane (p1, p2, p3)
  let n1 = b1.cross(&b2);
  // Normal to plane (p2, p3, p4)
  let n2 = b2.cross(&b3);

  // Calculate angle using atan2 for the correct sign
  // x = dot(n1, n2)
  // y = dot(normalize(b2), cross(n1, n2))

  // Safety: Handle the case where b2 is zero length to avoid NaN
  let b2_u = b2.try_normalize(1e-6).unwrap_or(Vector3::zeros());

  let x = n1.dot(&n2);
  let y = b2_u.dot(&n1.cross(&n2));

  y.atan2(x).to_degrees()
}

/// The plane through a set of points that leaves the least squared distance.
#[derive(Clone, Debug)]
pub struct PlaneFit {
  pub centroid: Point3,
  /// Unit normal; its largest component is positive.
  pub normal: Point3,
  /// Signed distance of each point from the plane, Å, along the normal.
  pub deviations: Vec<f64>,
  pub rmsd: f64,
}

pub fn centroid(points: &[Point3]) -> Option<Point3> {
  if points.is_empty() {
    return None;
  }
  let sum = points.iter().fold(Vector3::zeros(), |s, &p| s + Vector3::from(p));
  Some((sum / points.len() as f64).into())
}

/// Least-squares plane through three or more points. `None` when they do not
/// define one: fewer than three, or all on a line.
pub fn fit_plane(points: &[Point3]) -> Option<PlaneFit> {
  if points.len() < 3 {
    return None;
  }
  let centre = centroid(points)?;
  let c = Vector3::from(centre);
  let scatter = points.iter().fold(Matrix3::zeros(), |m, &p| {
    let d = Vector3::from(p) - c;
    m + d * d.transpose()
  });
  let eigen = scatter.symmetric_eigen();
  let mut order = [0, 1, 2];
  order.sort_by(|&a, &b| eigen.eigenvalues[a].total_cmp(&eigen.eigenvalues[b]));
  let (mid, largest) = (eigen.eigenvalues[order[1]], eigen.eigenvalues[order[2]]);
  // On a line the spread across it is zero, and any plane through it fits.
  if !largest.is_finite() || mid <= largest * 1e-10 {
    return None;
  }
  let mut n = eigen.eigenvectors.column(order[0]).normalize();
  if n[n.iamax()] < 0.0 {
    n = -n;
  }
  let deviations: Vec<f64> = points.iter().map(|&p| (Vector3::from(p) - c).dot(&n)).collect();
  let rmsd = (deviations.iter().map(|d| d * d).sum::<f64>() / points.len() as f64).sqrt();
  Some(PlaneFit { centroid: centre, normal: n.into(), deviations, rmsd })
}

/// The shortest basis (Minkowski-reduced) of the lattice whose vectors are
/// the columns of `m`; the same lattice, with vectors as short and as near to
/// perpendicular as they can be. Searches over periodic images are only
/// local in such a basis: in a sheared cell the nearest image can be many
/// of the cell's own translations away. A basis that is already as short is
/// returned as it is.
pub fn reduced_basis(m: &Matrix3<f64>) -> Matrix3<f64> {
  let mut v = [m.column(0).into_owned(), m.column(1).into_owned(), m.column(2).into_owned()];
  // Each pass shortens the longest vector; the bound is only a guard.
  for _ in 0..1000 {
    v.sort_by(|a, b| a.norm_squared().total_cmp(&b.norm_squared()));
    let [a, b, c] = v;
    let along = |x: &Vector3<f64>| if x.norm_squared() > 0.0 { x.norm_squared() } else { 1.0 };
    // b against a.
    let b2 = b - a * (b.dot(&a) / along(&a)).round();
    if b2.norm_squared() < b.norm_squared() * (1.0 - 1e-12) {
      v[1] = b2;
      continue;
    }
    // c against the net of a and b: the net's point nearest to c's foot.
    let (aa, bb, ab) = (a.norm_squared(), b.norm_squared(), a.dot(&b));
    let det = aa * bb - ab * ab;
    if det <= 0.0 {
      break;
    }
    let (ca, cb) = (c.dot(&a), c.dot(&b));
    let (x, y) = (((ca * bb - cb * ab) / det).round(), ((cb * aa - ca * ab) / det).round());
    let mut best = c;
    for i in -1..=1 {
      for j in -1..=1 {
        let t = c - a * (x + i as f64) - b * (y + j as f64);
        if t.norm_squared() < best.norm_squared() * (1.0 - 1e-12) {
          best = t;
        }
      }
    }
    if best == c {
      break;
    }
    v[2] = best;
  }
  let reduced = Matrix3::from_columns(&v);
  if reduced.norm_squared() < m.norm_squared() * (1.0 - 1e-9) { reduced } else { *m }
}

/// Finds shortest periodic images in one lattice, of any shape.
#[derive(Clone, Debug)]
pub struct NearestImage {
  /// Columns: the reduced lattice vectors.
  basis: Matrix3<f64>,
  inverse: Matrix3<f64>,
}

impl NearestImage {
  /// `m`: the lattice vectors as columns. None for a singular lattice.
  pub fn new(m: &Matrix3<f64>) -> Option<Self> {
    m.try_inverse()?;
    let basis = reduced_basis(m);
    Some(Self { basis, inverse: basis.try_inverse()? })
  }

  /// `d` shortened by a lattice vector as far as it goes. In a reduced
  /// basis the nearest lattice point is at most one step per axis from the
  /// rounded one.
  pub fn shortest(&self, d: Vector3<f64>) -> Vector3<f64> {
    let base = d - self.basis * (self.inverse * d).map(f64::round);
    let mut best = base;
    for i in -1..=1 {
      for j in -1..=1 {
        for k in -1..=1 {
          let v = base - self.basis * Vector3::new(i as f64, j as f64, k as f64);
          if v.norm_squared() < best.norm_squared() {
            best = v;
          }
        }
      }
    }
    best
  }
}

/// Shortest periodic image of the Cartesian separation `d` (Å) in a cell
/// whose rows are the lattice vectors a, b, c.
///
/// Returns the shortened vector and the integer translation `n` that was
/// subtracted from it (`d - n·[a, b, c]`). `None` for a singular lattice.
pub fn minimum_image(d: Point3, lattice: &[[f64; 3]; 3]) -> Option<(Point3, [i32; 3])> {
  let to_cart = Matrix3::from_columns(&[Vector3::from(lattice[0]), Vector3::from(lattice[1]), Vector3::from(lattice[2])]);
  let to_frac = to_cart.try_inverse()?;
  let dv = Vector3::from(d);
  let v = NearestImage::new(&to_cart)?.shortest(dv);
  let n = (to_frac * (dv - v)).map(f64::round);
  Some(([v.x, v.y, v.z], [n.x as i32, n.y as i32, n.z as i32]))
}

/// How many cells away along each lattice vector (columns of `m`) an image
/// within `cutoff` can be, once the fractional separation is wrapped to
/// ±1/2: the planes normal to axis i are `d_i = V/|a_j × a_k|` apart.
pub fn image_ranges(m: &Matrix3<f64>, cutoff: f64) -> [i32; 3] {
  let (a, b, c) = (m.column(0), m.column(1), m.column(2));
  let volume = m.determinant().abs().max(1e-12);
  [b.cross(&c), c.cross(&a), a.cross(&b)].map(|n| (cutoff * n.norm() / volume + 0.5).floor() as i32)
}

/// Position of the periodic image of `p2` nearest to `p1`, when that image is
/// measurably closer than `p2` itself; `None` when `p2` already is the
/// nearest copy. Also returns the cell translation applied to `p2`.
pub fn closer_periodic_image(
  p1: Point3,
  p2: Point3,
  lattice: &[[f64; 3]; 3],
) -> Option<(Point3, [i32; 3])> {
  let d = [p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]];
  let (v, n) = minimum_image(d, lattice)?;
  let direct = Vector3::from(d).norm();
  let shortest = Vector3::from(v).norm();
  if n == [0, 0, 0] || direct - shortest < 1e-4 {
    return None;
  }
  Some(([p1[0] + v[0], p1[1] + v[1], p1[2] + v[2]], [-n[0], -n[1], -n[2]]))
}

#[cfg(test)]
mod tests {
  use super::*;

  #[test]
  fn minimum_image_wraps_across_cubic_cell() {
    let lat = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]];
    let (v, n) = minimum_image([4.0, 0.0, 0.0], &lat).unwrap();
    assert!((v[0] + 1.0).abs() < 1e-12);
    assert_eq!(n, [1, 0, 0]);
  }

  #[test]
  fn minimum_image_leaves_short_vector_alone() {
    let lat = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]];
    let (v, n) = minimum_image([1.0, 2.0, -2.0], &lat).unwrap();
    assert_eq!(v, [1.0, 2.0, -2.0]);
    assert_eq!(n, [0, 0, 0]);
  }

  #[test]
  fn minimum_image_handles_skewed_cell() {
    // Strongly sheared cell: a naive rounding of the fractional separation
    // picks a longer image than the true shortest one.
    let lat = [[4.0, 0.0, 0.0], [3.6, 1.0, 0.0], [0.0, 0.0, 10.0]];
    let d = [0.4, 1.0, 0.0];
    let (v, _) = minimum_image(d, &lat).unwrap();
    let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    // Brute force over a wide range of translations.
    let mut brute = f64::MAX;
    for i in -4..=4 {
      for j in -4..=4 {
        let x = d[0] - i as f64 * 4.0 - j as f64 * 3.6;
        let y = d[1] - j as f64 * 1.0;
        brute = brute.min((x * x + y * y).sqrt());
      }
    }
    assert!((len - brute).abs() < 1e-12, "got {len}, brute force {brute}");
  }

  /// One lattice, described by ever more sheared cells: the nearest image
  /// is the same atom, however many translations away.
  #[test]
  fn minimum_image_does_not_depend_on_the_cell_chosen() {
    let base = Matrix3::new(4.0, 0.7, 0.3, 0.0, 4.5, 1.1, 0.2, 0.0, 5.5);
    let near = NearestImage::new(&base).unwrap();
    for shear in [
      Matrix3::new(1.0, 3.0, 2.0, 0.0, 1.0, 2.0, 0.0, 0.0, 1.0),
      Matrix3::new(1.0, 0.0, 0.0, -7.0, 1.0, 0.0, 4.0, 5.0, 1.0),
    ] {
      let m = base * shear;
      let rows = [0, 1, 2].map(|i| [m[(0, i)], m[(1, i)], m[(2, i)]]);
      for k in 0..200 {
        let f = Vector3::new(0.137, 0.291, 0.419) * k as f64;
        let d = m * f.map(|x| x - x.round());
        let (v, n) = minimum_image([d.x, d.y, d.z], &rows).unwrap();
        // Brute force in the plain cell.
        let w = near.shortest(d);
        let mut brute = f64::MAX;
        for i in -3..=3 {
          for j in -3..=3 {
            for l in -3..=3 {
              brute = brute.min((w + base * Vector3::new(i as f64, j as f64, l as f64)).norm());
            }
          }
        }
        assert!((Vector3::from(v).norm() - brute).abs() < 1e-9, "{v:?} is not the shortest ({brute})");
        let back = d - m * Vector3::new(n[0] as f64, n[1] as f64, n[2] as f64);
        assert!((back - Vector3::from(v)).norm() < 1e-9, "the translation does not lead to the image");
      }
    }
  }

  #[test]
  fn minimum_image_rejects_singular_lattice() {
    let lat = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    assert!(minimum_image([0.5, 0.0, 0.0], &lat).is_none());
  }
}
