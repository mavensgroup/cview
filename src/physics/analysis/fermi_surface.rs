// src/physics/analysis/fermi_surface.rs
//
// Fermi surfaces: the surface E(k) = E_F of each band inside the first
// Brillouin zone.
//
// - The energies are periodic in k, so the isosurface (`isosurface`, marching
//   tetrahedra) is made over the block of cells that holds the zone and then
//   cut at the zone's faces, triangle by triangle.
// - Grids for Fermi surfaces are coarse (16–60 points): they are refined by
//   cubic interpolation first, exact at the file's points.
// - Triangles wind and normals point towards higher energies: from the
//   filled to the empty side.
// - The filled part of each band is the volume below E_F of the linear
//   interpolant in every tetrahedron: exact for the refined grid, and a check
//   on the file, as twice the sum is the number of valence electrons.

use crate::model::fermi::{FermiBand, FermiData};
use crate::physics::analysis::isosurface::{isosurface, Grid, Inside, Mesh, Region};
use crate::physics::analysis::slice::Field;
use crate::utils::task::CancelToken;
use nalgebra::{Matrix3, Vector3};
use rayon::prelude::*;

/// Grids are refined to at least this many points along each axis, by a
/// factor of at most `MAX_REFINE`.
const FINE: usize = 64;
const MAX_REFINE: usize = 5;

/// The first Brillouin zone of a reciprocal lattice.
#[derive(Clone, Debug)]
pub struct Zone {
    /// Edges, in the lattice's unit.
    pub edges: Vec<([f64; 3], [f64; 3])>,
    /// Its faces: inside is n·k ≤ d.
    pub faces: Vec<(Vector3<f64>, f64)>,
}

impl Zone {
    /// `rec`: the reciprocal vectors as rows. None for a singular lattice.
    pub fn new(rec: &[[f64; 3]; 3]) -> Option<Zone> {
        let m = Matrix3::from_columns(&[Vector3::from(rec[0]), Vector3::from(rec[1]), Vector3::from(rec[2])]);
        let size = m.norm();
        if !size.is_finite() || m.determinant().abs() < 1e-9 * size.powi(3) {
            return None;
        }
        let edges = crate::physics::analysis::voronoi::compute_bz_wireframe(&m);
        let mut corners: Vec<Vector3<f64>> = Vec::new();
        for c in edges.iter().flat_map(|e| [Vector3::from(e.0), Vector3::from(e.1)]) {
            if corners.iter().all(|x| (x - c).norm() > 1e-6 * size) {
                corners.push(c);
            }
        }
        // A face is where a lattice vector's bisecting plane holds corners.
        let mut faces = Vec::new();
        for (h, k, l) in (0..343).map(|i| (i / 49 - 3, i / 7 % 7 - 3, i % 7 - 3)).filter(|g| *g != (0, 0, 0)) {
            let g = m * Vector3::new(h as f64, k as f64, l as f64);
            let (n, d) = (g.normalize(), 0.5 * g.norm());
            if corners.iter().filter(|c| (n.dot(c) - d).abs() < 1e-5 * size).count() >= 3 {
                faces.push((n, d));
            }
        }
        (faces.len() >= 4).then_some(Zone { edges, faces })
    }

    /// Distance of the farthest corner from Γ.
    pub fn radius(&self) -> f64 {
        self.edges.iter().map(|e| Vector3::from(e.0).norm()).fold(0.0, f64::max)
    }
}

/// One band's sheets.
#[derive(Clone, Debug, Default)]
pub struct Sheet {
    pub mesh: Mesh,
    /// |∇E| at each vertex, eV per unit of k: ħ times the Fermi velocity.
    pub velocity: Vec<f32>,
    /// Part of the zone below the energy of the surface.
    pub filled: f64,
}

/// A band's energies on the refined grid.
fn refine(band: &FermiBand, d: &FermiData, cancel: &CancelToken) -> Option<(Vec<f32>, [usize; 3], Field)> {
    let factor = d.dims.iter().map(|n| FINE.div_ceil(*n)).max().unwrap_or(1).clamp(1, MAX_REFINE);
    let n = d.dims.map(|x| x * factor);
    let field = Field::new(band.energy.iter().map(|e| *e as f64).collect(), d.dims, &d.rec)?;
    if factor == 1 {
        return Some((band.energy.clone(), n, field));
    }
    let fine: Option<Vec<Vec<f32>>> = (0..n[2])
        .into_par_iter()
        .map(|k| {
            if cancel.is_cancelled() {
                return None;
            }
            let mut layer = Vec::with_capacity(n[0] * n[1]);
            for j in 0..n[1] {
                layer.extend((0..n[0]).map(|i| {
                    field.at(Vector3::new(i as f64 / n[0] as f64, j as f64 / n[1] as f64, k as f64 / n[2] as f64)) as f32
                }));
            }
            Some(layer)
        })
        .collect();
    Some((fine?.concat(), n, field))
}

/// The part of a tetrahedron with corner energies `e` that is below `x`.
fn part_below(mut e: [f64; 4], x: f64) -> f64 {
    e.sort_by(f64::total_cmp);
    let [a, b, c, d] = e;
    if x <= a {
        0.0
    } else if x >= d {
        1.0
    } else if x < b {
        (x - a).powi(3) / ((b - a) * (c - a) * (d - a))
    } else if x < c {
        let (u, v) = (b - a, x - b);
        (u * u + 3.0 * u * v + 3.0 * v * v - ((c - a) + (d - b)) / ((c - b) * (d - b)) * v.powi(3)) / ((c - a) * (d - a))
    } else {
        1.0 - (d - x).powi(3) / ((d - a) * (d - b) * (d - c))
    }
}

/// The part of the cell where the grid is below `x`.
fn filled(data: &[f32], n: [usize; 3], x: f64) -> f64 {
    // Six tetrahedra round the cube's diagonal, as `isosurface` cuts it.
    const PATHS: [[usize; 2]; 6] = [[1, 3], [1, 5], [2, 3], [2, 6], [4, 5], [4, 6]];
    let sum: f64 = (0..n[2])
        .into_par_iter()
        .map(|k| {
            let mut s = 0.0;
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let e: [f64; 8] = std::array::from_fn(|c| {
                        let (i, j, k) = ((i + (c & 1)) % n[0], (j + (c >> 1 & 1)) % n[1], (k + (c >> 2)) % n[2]);
                        data[i + n[0] * (j + n[1] * k)] as f64
                    });
                    s += PATHS.iter().map(|p| part_below([e[0], e[p[0]], e[p[1]], e[7]], x)).sum::<f64>() / 6.0;
                }
            }
            s
        })
        .sum();
    sum / n.iter().product::<usize>() as f64
}

/// Cut a mesh at the zone's faces.
fn cut(mesh: &Mesh, zone: &Zone) -> Mesh {
    type Corner = (Vector3<f32>, Vector3<f32>);
    let faces: Vec<(Vector3<f32>, f32)> = zone.faces.iter().map(|(n, d)| (n.cast(), *d as f32)).collect();
    let eps = 1e-6 * zone.radius() as f32;
    let outside: Vec<bool> = mesh
        .positions
        .par_iter()
        .map(|p| {
            let p = Vector3::from(*p);
            faces.iter().any(|(n, d)| n.dot(&p) > d + eps)
        })
        .collect();
    let mut out = Mesh::default();
    // Whole triangles keep sharing their corners.
    let mut kept = vec![u32::MAX; mesh.positions.len()];
    for t in mesh.indices.chunks_exact(3) {
        if t.iter().all(|i| !outside[*i as usize]) {
            for i in t {
                let i = *i as usize;
                if kept[i] == u32::MAX {
                    kept[i] = out.positions.len() as u32;
                    out.positions.push(mesh.positions[i]);
                    out.normals.push(mesh.normals[i]);
                }
                out.indices.push(kept[i]);
            }
            continue;
        }
        let mut poly: Vec<Corner> = t.iter().map(|i| (mesh.positions[*i as usize].into(), mesh.normals[*i as usize].into())).collect();
        for (n, d) in &faces {
            // Beyond this face with all of it: gone.
            let dist: Vec<f32> = poly.iter().map(|p| n.dot(&p.0) - d).collect();
            if dist.iter().all(|x| *x <= 0.0) {
                continue;
            }
            let mut next = Vec::with_capacity(poly.len() + 1);
            for i in 0..poly.len() {
                let j = (i + 1) % poly.len();
                if dist[i] <= 0.0 {
                    next.push(poly[i]);
                }
                if (dist[i] <= 0.0) != (dist[j] <= 0.0) {
                    let t = dist[i] / (dist[i] - dist[j]);
                    next.push((poly[i].0.lerp(&poly[j].0, t), poly[i].1.lerp(&poly[j].1, t)));
                }
            }
            poly = next;
            if poly.len() < 3 {
                break;
            }
        }
        if poly.len() >= 3 {
            let base = out.positions.len() as u32;
            for (p, n) in &poly {
                out.positions.push((*p).into());
                out.normals.push(n.normalize().into());
            }
            for i in 1..poly.len() as u32 - 1 {
                out.indices.extend([base, base + i, base + i + 1]);
            }
        }
    }
    out
}

/// The surface where `band` is at `energy` (eV, on the file's scale). None
/// once cancelled; an empty mesh for a band that does not reach it.
pub fn sheet(d: &FermiData, zone: &Zone, band: &FermiBand, energy: f64, cancel: &CancelToken) -> Option<Sheet> {
    let (lo, hi) = band.range();
    if energy <= lo || energy >= hi {
        // Refining may reach a little past the file's values; nothing there
        // is known.
        return Some(Sheet { filled: if energy >= hi { 1.0 } else { 0.0 }, ..Default::default() });
    }
    let (data, n, field) = refine(band, d, cancel)?;
    let inverse = field.to_frac;
    let mut region = Region { lo: [i64::MAX; 3], hi: [i64::MIN; 3] };
    for e in &zone.edges {
        for c in [e.0, e.1] {
            let f = inverse * Vector3::from(c);
            for a in 0..3 {
                region.lo[a] = region.lo[a].min((f[a] * n[a] as f64).floor() as i64 - 1);
                region.hi[a] = region.hi[a].max((f[a] * n[a] as f64).ceil() as i64 + 1);
            }
        }
    }
    let grid = Grid { data: &data, dims: n, lattice: d.rec };
    // Outward from the filled side.
    let whole = isosurface(&grid, energy as f32, Inside::Below, region, cancel)?;
    let mesh = cut(&whole, zone);
    // ∇E by central differences of the smooth field, half a grid step wide.
    let steps: Vec<Vector3<f64>> = (0..3).map(|a| {
        let mut v = Vector3::zeros();
        v[a] = 0.25 / d.dims[a] as f64;
        v
    }).collect();
    let to_cart = inverse.transpose();
    let velocity = mesh
        .positions
        .par_iter()
        .map(|p| {
            let f = inverse * Vector3::from(p.map(|x| x as f64));
            let g = Vector3::from_iterator(steps.iter().enumerate().map(|(a, s)| (field.at(f + s) - field.at(f - s)) / (2.0 * s[a])));
            (to_cart * g).norm() as f32
        })
        .collect();
    let filled = filled(&data, n, energy);
    (!cancel.is_cancelled()).then_some(Sheet { mesh, velocity, filled })
}

/// The special points of the zone in the unit of `rec`: each name with every
/// place in the zone that has it (the eight L of a face-centred lattice).
pub fn special_points(rec: &[[f64; 3]; 3]) -> Vec<(String, Vec<Vector3<f64>>)> {
    let m = Matrix3::from_columns(&[Vector3::from(rec[0]), Vector3::from(rec[1]), Vector3::from(rec[2])]);
    // The direct cell, scaled to the size of a real one: symmetry is found
    // to a tolerance in Å.
    let Some(inverse) = m.try_inverse() else { return Vec::new() };
    let scale = 4.0 / inverse.determinant().abs().cbrt();
    let basis: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| inverse[(i, j)] * scale));
    let close = 1e-6 * m.norm();
    let mut out: Vec<(String, Vec<Vector3<f64>>)> = Vec::new();
    for (k, label) in crate::io::vasprun_bands::standard_labels(&basis) {
        // Its copies in the first zone: the shortest, of which there are
        // several on a face.
        let copies: Vec<Vector3<f64>> =
            (0..125).map(|i| m * (Vector3::from(k) + Vector3::new((i / 25 - 2) as f64, (i / 5 % 5 - 2) as f64, (i % 5 - 2) as f64))).collect();
        let shortest = copies.iter().map(|p| p.norm()).fold(f64::MAX, f64::min);
        let at = out.iter().position(|(l, _)| *l == label).unwrap_or_else(|| {
            out.push((label, Vec::new()));
            out.len() - 1
        });
        for p in copies.into_iter().filter(|p| p.norm() < shortest + close) {
            if out[at].1.iter().all(|q| (q - p).norm() > close) {
                out[at].1.push(p);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Free electrons, E = |k|² to the nearest lattice point, on a cubic
    /// lattice (b = 1), or a face-centred one's reciprocal.
    fn free(rec: [[f64; 3]; 3], n: usize) -> FermiData {
        let m = Matrix3::from_columns(&[Vector3::from(rec[0]), Vector3::from(rec[1]), Vector3::from(rec[2])]);
        let mut energy = Vec::new();
        for c in 0..n * n * n {
            let f = Vector3::new((c % n) as f64, (c / n % n) as f64, (c / n / n) as f64) / n as f64;
            let e = (0..27).map(|i| (m * (f - Vector3::new((i / 9) as f64, (i / 3 % 3) as f64, (i % 3) as f64))).norm_squared()).fold(f64::MAX, f64::min);
            energy.push(e as f32);
        }
        FermiData { efermi: 0.0, rec, dims: [n; 3], bands: vec![FermiBand { number: 1, spin: None, energy }], notes: Vec::new() }
    }

    const CUBIC: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    /// Reciprocal of fcc: the zone is a truncated octahedron.
    const FCC: [[f64; 3]; 3] = [[-1.0, 1.0, 1.0], [1.0, -1.0, 1.0], [1.0, 1.0, -1.0]];

    #[test]
    fn zones_have_their_faces() {
        let z = Zone::new(&CUBIC).unwrap();
        assert_eq!((z.faces.len(), z.edges.len()), (6, 12));
        let z = Zone::new(&FCC).unwrap();
        assert_eq!((z.faces.len(), z.edges.len()), (14, 36));
        assert!(Zone::new(&[[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]]).is_none());
    }

    #[test]
    fn a_free_electron_sphere() {
        for (rec, volume) in [(CUBIC, 1.0), (FCC, 4.0)] {
            let d = free(rec, 24);
            let z = Zone::new(&rec).unwrap();
            let s = sheet(&d, &z, &d.bands[0], 0.16, &CancelToken::new()).unwrap();
            // k_F = 0.4: area 4πk², v = 2k, filled 4/3 πk³ of the zone.
            assert!((s.mesh.area() / (4.0 * std::f64::consts::PI * 0.16) - 1.0).abs() < 0.01, "{}", s.mesh.area());
            assert!((s.filled * volume / (4.0 / 3.0 * std::f64::consts::PI * 0.064) - 1.0).abs() < 0.01, "{}", s.filled);
            assert!(s.velocity.iter().all(|v| (v - 0.8).abs() < 0.03));
            // Normals from the filled to the empty side.
            assert!(s.mesh.positions.iter().zip(&s.mesh.normals).all(|(p, n)| Vector3::from(*p).dot(&Vector3::from(*n)) > 0.0));
        }
    }

    #[test]
    fn a_surface_that_leaves_the_zone_is_cut_at_its_faces() {
        // k_F = 0.6 in a cube of half-width 0.5: six caps are missing.
        let d = free(CUBIC, 40);
        let z = Zone::new(&CUBIC).unwrap();
        let s = sheet(&d, &z, &d.bands[0], 0.36, &CancelToken::new()).unwrap();
        assert!(s.mesh.positions.iter().flatten().all(|x| x.abs() <= 0.5 + 1e-5));
        assert!(s.mesh.positions.iter().flatten().any(|x| x.abs() > 0.4999));
        let whole = 4.0 * std::f64::consts::PI * 0.36;
        let caps = 6.0 * 2.0 * std::f64::consts::PI * 0.6 * 0.1;
        assert!((s.mesh.area() / (whole - caps) - 1.0).abs() < 0.02, "{} {}", s.mesh.area(), whole - caps);
    }

    #[test]
    fn parts_of_a_tetrahedron() {
        let e = [0.3, 0.0, 1.0, 0.6];
        assert_eq!((part_below(e, -0.1), part_below(e, 1.1)), (0.0, 1.0));
        // Against counting points.
        for x in [0.1, 0.45, 0.8] {
            let n = 60;
            let (mut below, mut all) = (0, 0);
            for i in 0..n {
                for j in 0..n - i {
                    for k in 0..n - i - j {
                        let (a, b, c) = ((i as f64 + 0.25) / n as f64, (j as f64 + 0.25) / n as f64, (k as f64 + 0.25) / n as f64);
                        let v = e[0] * a + e[1] * b + e[2] * c + e[3] * (1.0 - a - b - c);
                        all += 1;
                        below += usize::from(v < x);
                    }
                }
            }
            assert!((part_below(e, x) - below as f64 / all as f64).abs() < 0.01, "{x}");
        }
        assert_eq!(part_below([0.0, 0.0, 1.0, 1.0], 0.5), 0.5);
    }

    #[test]
    fn special_points_lie_in_the_zone_whatever_the_unit() {
        for scale in [1.0, 0.37] {
            let rec = FCC.map(|r| r.map(|x| x * scale));
            let z = Zone::new(&rec).unwrap();
            let p = special_points(&rec);
            let of = |name: &str| p.iter().find(|x| x.0 == name).map_or(0, |x| x.1.len());
            // Eight hexagons, six squares, their 24 corners.
            assert_eq!((of("\u{0393}"), of("L"), of("X"), of("W")), (1, 8, 6, 24));
            assert!(p.iter().flat_map(|x| &x.1).all(|k| z.faces.iter().all(|(n, d)| n.dot(k) <= d + 1e-6)));
            let l = p.iter().find(|x| x.0 == "L").unwrap().1[0];
            assert!((l.norm() - scale * 0.75f64.sqrt()).abs() < 1e-9);
        }
    }
}
