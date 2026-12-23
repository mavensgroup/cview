// src/physics/analysis/charge_density.rs
// 2D slice extraction + marching squares isoline algorithm
// Zero-copy for Total channel via Cow; atom projection for overlays

use crate::io::chgcar::{ChgcarData, Quantity};
use nalgebra::{Matrix3, Vector3};
use std::borrow::Cow;

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// Which density channel to visualize
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum DensityChannel {
    Total,
    SpinUp,
    SpinDown,
    Magnetization,
}

impl DensityChannel {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Total => "Total",
            Self::SpinUp => "Spin-up",
            Self::SpinDown => "Spin-down",
            Self::Magnetization => "Magnetization",
        }
    }

    /// Symbol and unit of the values, for a colour bar.
    pub fn value_label(&self, quantity: Quantity, normalize: bool) -> String {
        let s = quantity.symbol();
        let density = quantity == Quantity::Density;
        let symbol = match self {
            Self::Total => s.to_string(),
            Self::SpinUp => format!("{s}↑"),
            Self::SpinDown => format!("{s}↓"),
            Self::Magnetization if density => "m".into(),
            Self::Magnetization => format!("{s}↑ − {s}↓"),
        };
        let unit = match (density, *self == Self::Magnetization, normalize) {
            (true, true, true) => "μB/Å³",
            (true, true, false) => "μB",
            (true, false, false) => "e",
            _ => quantity.unit(),
        };
        if unit.is_empty() { symbol } else { format!("{symbol} ({unit})") }
    }

    /// What the channel of a `quantity` holds, for titles.
    pub fn title(&self, quantity: Quantity, spin_polarized: bool) -> String {
        if quantity == Quantity::Density {
            return format!("{} density", self.label());
        }
        let mut name = quantity.name().to_string();
        name[..1].make_ascii_uppercase();
        match self {
            Self::Total if !spin_polarized => name,
            Self::Total => format!("{name}, average of the spins"),
            Self::SpinUp => format!("{name}, spin up"),
            Self::SpinDown => format!("{name}, spin down"),
            Self::Magnetization => format!("{name}, spin up − spin down"),
        }
    }

    pub fn is_diverging(&self) -> bool {
        *self == Self::Magnetization
    }
}

/// Which crystallographic plane to slice along
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SlicePlane {
    /// Slice perpendicular to c-axis (constant fractional z)
    XY,
    /// Slice perpendicular to b-axis (constant fractional y)
    XZ,
    /// Slice perpendicular to a-axis (constant fractional x)
    YZ,
}

/// A 2D slice of charge density ready for rendering
#[derive(Clone, Debug)]
pub struct DensitySlice {
    /// The 2D grid data in row-major order [row][col]
    pub data: Vec<Vec<f64>>,
    /// Number of rows (first axis of the slice)
    pub n_rows: usize,
    /// Number of columns (second axis of the slice)
    pub n_cols: usize,
    /// Minimum value in this slice
    pub data_min: f64,
    /// Maximum value in this slice
    pub data_max: f64,
    /// Which plane this slice came from
    pub plane: SlicePlane,
    /// Fractional position of the slice along the perpendicular axis
    pub position: f64,
    /// Label describing the axes (e.g. "a (Å)" / "b (Å)")
    pub x_label: String,
    /// Label for the vertical axis
    pub y_label: String,
    /// Physical extent in Å: (x_range, y_range) for axis ticks
    pub x_extent_ang: f64,
    pub y_extent_ang: f64,
    /// The slice's two edges as drawn, Å: from (0, 0) along its columns and
    /// along its rows. They meet at the cell's own angle, so that every
    /// direction is to scale.
    pub edges: [(f64, f64); 2],
    /// What the values are, with their unit, e.g. "ρ (e/Å³)".
    pub value_label: String,
    /// Plane description for annotation (e.g. "(001) z=0.50")
    pub plane_annotation: String,
    /// Cell boundary polygon in normalised [0,1] plot coordinates.
    /// Non-empty only for HKL slices — used to clip the heatmap to the
    /// actual plane–cell intersection shape (triangle, hexagon, etc.).
    pub cell_boundary_uv: Vec<(f64, f64)>,
}

/// A projected atom position for overlay on a 2D slice
#[derive(Clone, Debug)]
pub struct ProjectedAtom {
    /// Normalised position [0, 1] in the slice coordinate system
    pub x: f64,
    pub y: f64,
    /// Element symbol
    pub element: String,
    /// Distance from the slice plane in Å (for filtering/transparency)
    pub distance_ang: f64,
}

/// A single isoline (constant-density contour line)
#[derive(Clone, Debug)]
pub struct Isoline {
    /// Threshold value (charge density at this contour)
    pub threshold: f64,
    /// Line segments: pairs of (x1,y1) → (x2,y2) in normalised [0,1] coordinates
    pub segments: Vec<((f64, f64), (f64, f64))>,
}

/// Threshold spacing mode
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ThresholdMode {
    Linear,
    Logarithmic,
}

// ---------------------------------------------------------------------------
// Channel data selection — zero-copy for Total via Cow
// ---------------------------------------------------------------------------

/// Get the density data for a given channel. `normalize`: per volume (a
/// potential or ELF always is what it is).
/// Returns `Cow::Borrowed` for Total (zero-copy), `Cow::Owned` for derived channels.
pub fn get_channel_data<'a>(
    chgcar: &'a ChgcarData,
    channel: DensityChannel,
    normalize: bool,
) -> Option<Cow<'a, [f64]>> {
    let scale = if normalize { chgcar.value_scale() } else { 1.0 };
    let scaled = |v: Vec<f64>| -> Cow<'a, [f64]> { Cow::Owned(if scale == 1.0 { v } else { v.iter().map(|x| x / scale).collect() }) };
    match channel {
        DensityChannel::Total if scale == 1.0 => Some(Cow::Borrowed(&chgcar.charge_total)),
        DensityChannel::Magnetization if scale == 1.0 => chgcar.charge_mag.as_deref().map(Cow::Borrowed),
        DensityChannel::Total => Some(Cow::Owned(chgcar.normalized_total())),
        DensityChannel::Magnetization => chgcar.normalized_mag().map(Cow::Owned),
        DensityChannel::SpinUp => chgcar.charge_up().map(scaled),
        DensityChannel::SpinDown => chgcar.charge_down().map(scaled),
    }
}

// ---------------------------------------------------------------------------
// Lattice helpers — use nalgebra consistently
// ---------------------------------------------------------------------------

fn lattice_to_mat3(lat: &[[f64; 3]; 3]) -> Matrix3<f64> {
    Matrix3::new(
        lat[0][0], lat[0][1], lat[0][2], lat[1][0], lat[1][1], lat[1][2], lat[2][0], lat[2][1],
        lat[2][2],
    )
}

fn lattice_vec(lat: &[[f64; 3]; 3], i: usize) -> Vector3<f64> {
    Vector3::new(lat[i][0], lat[i][1], lat[i][2])
}

/// Compute physical length of a lattice vector
fn lattice_length(lat: &[[f64; 3]; 3], i: usize) -> f64 {
    lattice_vec(lat, i).norm()
}

/// Note on fractional-axis slices of oblique cells: rows and columns of the
/// data run along axes that are not perpendicular (e.g. hexagonal (001),
/// γ = 120°). The plot is drawn at that angle; exported data plotted on a
/// rectangle are sheared. Empty for orthogonal planes.
fn oblique_note(lat: &[[f64; 3]; 3], i: usize, j: usize) -> String {
    let a = lattice_vec(lat, i);
    let b = lattice_vec(lat, j);
    let angle = (a.dot(&b) / (a.norm() * b.norm()))
        .clamp(-1.0, 1.0)
        .acos()
        .to_degrees();
    if (angle - 90.0).abs() > 0.1 {
        format!(" — in-plane angle {angle:.1}°, the data's rows and columns are not perpendicular")
    } else {
        String::new()
    }
}

// ---------------------------------------------------------------------------
// Fractional axis slice extraction
// ---------------------------------------------------------------------------

/// Extract a 2D density slice from volumetric data, `position` (0 to 1)
/// along the axis across it. Between two grid planes the values are
/// interpolated, as on an (hkl) plane.
///
/// Grid point i of n lies at i/n, so the last one stops a step short of the
/// cell's far edge. The slice ends with a copy of the first row and column
/// (the periodic image), so its first and last samples lie on the edges and
/// positions, isolines and atoms share one scale.
pub fn extract_slice(
    chgcar: &ChgcarData,
    channel: DensityChannel,
    plane: SlicePlane,
    position: f64,
    normalize: bool,
) -> Option<DensitySlice> {
    let density = get_channel_data(chgcar, channel, normalize)?;
    let n = chgcar.grid;
    let lat = &chgcar.lattice;
    let position = position.clamp(0.0, 1.0);
    // The axis across the slice, and those along its columns and rows.
    let (across, cx, cy, index, name) = match plane {
        SlicePlane::XY => (2, 0, 1, "001", "z"),
        SlicePlane::XZ => (1, 0, 2, "010", "y"),
        SlicePlane::YZ => (0, 1, 2, "100", "x"),
    };
    let at = position * n[across] as f64;
    let below = at.floor();
    let t = at - below;
    let (k0, k1) = (below as usize % n[across], (below as usize + 1) % n[across]);
    let value = |ix: usize, iy: usize, k: usize| {
        let mut g = [0; 3];
        (g[cx], g[cy], g[across]) = (ix, iy, k);
        density[chgcar.index(g[0], g[1], g[2])]
    };
    let (n_cols, n_rows) = (n[cx] + 1, n[cy] + 1);
    let data: Vec<Vec<f64>> = (0..n_rows)
        .map(|row| {
            (0..n_cols)
                .map(|col| {
                    let (ix, iy) = (col % n[cx], row % n[cy]);
                    let v = value(ix, iy, k0);
                    // On a grid plane the file's own values, untouched.
                    if t < 1e-9 { v } else { v * (1.0 - t) + value(ix, iy, k1) * t }
                })
                .collect()
        })
        .collect();
    let (data_min, data_max) = compute_min_max(&data);
    const AXES: [&str; 3] = ["a (Å)", "b (Å)", "c (Å)"];

    Some(DensitySlice {
        data,
        n_rows,
        n_cols,
        data_min,
        data_max,
        plane,
        position,
        x_label: AXES[cx].to_string(),
        y_label: AXES[cy].to_string(),
        x_extent_ang: lattice_length(lat, cx),
        y_extent_ang: lattice_length(lat, cy),
        value_label: channel.value_label(chgcar.quantity, normalize),
        edges: {
            let (a, b) = (lattice_vec(lat, cx), lattice_vec(lat, cy));
            let along = a.dot(&b) / a.norm();
            [(a.norm(), 0.0), (along, (b.norm_squared() - along * along).max(0.0).sqrt())]
        },
        plane_annotation: format!("({index}) {name} = {position:.3}{}", oblique_note(lat, cx, cy)),
        cell_boundary_uv: Vec::new(),
    })
}

// ---------------------------------------------------------------------------
// Atom projection onto a fractional-axis slice
// ---------------------------------------------------------------------------

/// The values of a fractional coordinate inside the closed cell: both 0 and 1
/// for one on a face.
fn in_closed_cell(x: f64) -> Vec<f64> {
    const ON_FACE: f64 = 1e-4;
    let x = x.rem_euclid(1.0);
    if x < ON_FACE {
        vec![x, x + 1.0]
    } else if x > 1.0 - ON_FACE {
        vec![x - 1.0, x]
    } else {
        vec![x]
    }
}

/// Project atoms onto a fractional-axis slice, returning those within `tolerance`
/// (in fractional units along the perpendicular axis) of the slice position.
pub fn project_atoms_fractional(
    chgcar: &ChgcarData,
    plane: SlicePlane,
    position: f64,
    tolerance: f64,
) -> Vec<ProjectedAtom> {
    let lat = &chgcar.lattice;
    // From one lattice plane to the next: shorter than the axis across them
    // when that axis is oblique.
    let across = match plane {
        SlicePlane::XY => 2,
        SlicePlane::XZ => 1,
        SlicePlane::YZ => 0,
    };
    let area = lattice_vec(lat, (across + 1) % 3).cross(&lattice_vec(lat, (across + 2) % 3)).norm();
    let perp_length = chgcar.cell_volume() / area.max(1e-12);

    chgcar
        .atoms
        .iter()
        .flat_map(|atom| {
            let f = atom.frac_coords;
            let (perp_frac, x_frac, y_frac) = match plane {
                SlicePlane::XY => (f[2], f[0], f[1]),
                SlicePlane::XZ => (f[1], f[0], f[2]),
                SlicePlane::YZ => (f[0], f[1], f[2]),
            };

            // Minimum-image distance in fractional units along perpendicular
            let mut df = (perp_frac - position).rem_euclid(1.0);
            if df > 0.5 {
                df = 1.0 - df;
            }

            if df <= tolerance {
                let (xs, ys) = (in_closed_cell(x_frac), in_closed_cell(y_frac));
                let at = |x: f64, y: f64| ProjectedAtom { x, y, element: atom.element.clone(), distance_ang: df * perp_length };
                xs.iter().flat_map(|&x| ys.iter().map(move |&y| (x, y))).map(|(x, y)| at(x, y)).collect()
            } else {
                Vec::new()
            }
        })
        .collect()
}

// ---------------------------------------------------------------------------
// HKL plane slice — aspect-aware grid
// ---------------------------------------------------------------------------

/// An (h k l) plane through the cell: every point of it is
/// `normal·d + u·a + v·b` for in-plane coordinates (a, b) in Å.
struct HklPlane {
    normal: Vector3<f64>,
    u: Vector3<f64>,
    v: Vector3<f64>,
    d: f64,
    /// Where the plane cuts the cell's edges, as (a, b).
    outline: Vec<(f64, f64)>,
    /// The rectangle drawn: a from `min.0`, b from `min.1`, over `size`.
    min: (f64, f64),
    size: (f64, f64),
    /// Columns are the lattice vectors: fractional → Cartesian.
    to_cart: Matrix3<f64>,
    to_frac: Matrix3<f64>,
}

impl HklPlane {
    /// `offset` ∈ [0, 1] sweeps the plane along its normal across the cell.
    fn new(lat: &[[f64; 3]; 3], hkl: [i32; 3], offset: f64) -> Option<HklPlane> {
        if hkl == [0; 3] {
            return None;
        }
        let to_cart = lattice_to_mat3(lat).transpose();
        let to_frac = to_cart.try_inverse()?;
        // Reciprocal lattice vectors are the rows of `to_frac`.
        let normal = (to_frac.transpose() * Vector3::new(hkl[0] as f64, hkl[1] as f64, hkl[2] as f64)).normalize();
        // The plot's horizontal runs along the plane's shortest lattice
        // vector (of equal ones the first: a before b before c), so (001)
        // looks as the XY slice does.
        let [h, k, l] = hkl;
        let reach = hkl.iter().map(|x| x.abs()).max().unwrap_or(1).min(6);
        let mut steps = vec![[k, -h, 0], [l, 0, -h], [0, l, -k]];
        for x in (-reach..=reach).rev() {
            for y in (-reach..=reach).rev() {
                steps.extend((-reach..=reach).rev().map(|z| [x, y, z]).filter(|s| h * s[0] + k * s[1] + l * s[2] == 0));
            }
        }
        let mut u = Vector3::zeros();
        for s in steps.iter().filter(|s| **s != [0; 3]) {
            // Written with its first index positive.
            let sign = s.iter().find(|x| **x != 0).map_or(1, |x| x.signum()) as f64;
            let r = to_cart * Vector3::new(s[0] as f64, s[1] as f64, s[2] as f64) * sign;
            let (new, old) = (r.norm(), u.norm());
            // Equal lengths (to 1 %, for relaxed cells): an axis before a
            // diagonal, a before b.
            let rank = |r: &Vector3<f64>| {
                let f = (to_frac * r).map(|x| x.round() as i32);
                (f.iter().filter(|x| **x == 0).count(), f.x, f.y)
            };
            if old == 0.0 || new < 0.99 * old || (new < 1.01 * old && rank(&r) > rank(&u)) {
                u = r;
            }
        }
        // Exactly in the plane, whatever the rounding.
        let u = (u - normal * u.dot(&normal)).normalize();
        let v = normal.cross(&u);

        let corner = |i: usize| to_cart * Vector3::new((i & 1) as f64, (i >> 1 & 1) as f64, (i >> 2 & 1) as f64);
        let corners: Vec<Vector3<f64>> = (0..8).map(corner).collect();
        let (lo, hi) = corners.iter().map(|p| p.dot(&normal)).fold((f64::MAX, f64::MIN), |(a, b), x| (a.min(x), b.max(x)));
        let d = lo + offset.clamp(0.0, 1.0) * (hi - lo);

        // The cell's edges join corners that differ in one coordinate.
        let mut outline: Vec<(f64, f64)> = Vec::new();
        for i in 0..8usize {
            for axis in [1usize, 2, 4].into_iter().filter(|a| i & a == 0) {
                let (p0, p1) = (corners[i], corners[i | axis]);
                let step = (p1 - p0).dot(&normal);
                if step.abs() < 1e-12 {
                    continue;
                }
                let t = (d - p0.dot(&normal)) / step;
                if (-1e-6..=1.0 + 1e-6).contains(&t) {
                    let p = p0 + (p1 - p0) * t.clamp(0.0, 1.0);
                    outline.push((p.dot(&u), p.dot(&v)));
                }
            }
        }
        outline.sort_by(|a, b| a.0.total_cmp(&b.0));
        outline.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-4 && (a.1 - b.1).abs() < 1e-4);

        // The rectangle fits the outline (with a sliver of margin), or the
        // whole cell where the plane only touches it.
        let (points, margin) = if outline.len() >= 3 {
            (outline.clone(), 0.005)
        } else {
            (corners.iter().map(|p| (p.dot(&u), p.dot(&v))).collect(), 0.0)
        };
        let range = |x: Vec<f64>| {
            let (lo, hi) = x.iter().fold((f64::MAX, f64::MIN), |(a, b), x| (a.min(*x), b.max(*x)));
            (lo - margin * (hi - lo), (hi - lo) * (1.0 + 2.0 * margin))
        };
        let (min_a, size_a) = range(points.iter().map(|p| p.0).collect());
        let (min_b, size_b) = range(points.iter().map(|p| p.1).collect());
        Some(HklPlane { normal, u, v, d, outline, min: (min_a, min_b), size: (size_a, size_b), to_cart, to_frac })
    }

    /// In-plane coordinates as fractions of the rectangle drawn.
    fn normalised(&self, a: f64, b: f64) -> (f64, f64) {
        let part = |x: f64, min: f64, size: f64| if size.abs() > 1e-12 { (x - min) / size } else { 0.5 };
        (part(a, self.min.0, self.size.0), part(b, self.min.1, self.size.1))
    }

    /// The point of the plane at fractions (x, y) of the rectangle.
    fn point(&self, x: f64, y: f64) -> Vector3<f64> {
        self.normal * self.d + self.u * (self.min.0 + x * self.size.0) + self.v * (self.min.1 + y * self.size.1)
    }
}

/// Extract a 2D density slice through an arbitrary (h k l) Miller plane.
///
/// `offset` ∈ [0,1] sweeps the plane along its normal across the unit cell.
/// Uses aspect-aware grid dimensions proportional to the in-plane bounding box.
pub fn extract_slice_hkl(
    chgcar: &ChgcarData,
    channel: DensityChannel,
    hkl: [i32; 3],
    offset: f64,
    normalize: bool,
) -> Option<DensitySlice> {
    let density = get_channel_data(chgcar, channel, normalize)?;
    let [nx, ny, nz] = chgcar.grid;
    let plane = HklPlane::new(&chgcar.lattice, hkl, offset)?;

    // Aspect-aware grid: scale dimensions proportionally to physical extents
    let base_samples = nx.max(ny).max(nz).clamp(64, 512);
    let max_dim = plane.size.0.max(plane.size.1);
    let samples = |size: f64| {
        if max_dim.abs() < 1e-12 {
            base_samples
        } else {
            ((size / max_dim * base_samples as f64).round().max(32.0) as usize).min(512)
        }
    };
    let (n_cols, n_rows) = (samples(plane.size.0), samples(plane.size.1));

    let grid: Vec<Vec<f64>> = (0..n_rows)
        .map(|row| {
            let y = row as f64 / (n_rows - 1) as f64;
            (0..n_cols)
                .map(|col| {
                    let f = plane.to_frac * plane.point(col as f64 / (n_cols - 1) as f64, y);
                    let [fx, fy, fz] = [f.x, f.y, f.z].map(|x| x.rem_euclid(1.0));
                    trilinear(&density, nx, ny, nz, fx, fy, fz, chgcar)
                })
                .collect()
        })
        .collect();
    let (data_min, data_max) = compute_min_max(&grid);

    // The outline in the plot's coordinates, sorted around its centre.
    let mut cell_boundary_uv: Vec<(f64, f64)> = plane.outline.iter().map(|p| plane.normalised(p.0, p.1)).collect();
    if cell_boundary_uv.len() >= 3 {
        let n = cell_boundary_uv.len() as f64;
        let cx = cell_boundary_uv.iter().map(|p| p.0).sum::<f64>() / n;
        let cy = cell_boundary_uv.iter().map(|p| p.1).sum::<f64>() / n;
        cell_boundary_uv.sort_by(|a, b| (a.1 - cy).atan2(a.0 - cx).total_cmp(&(b.1 - cy).atan2(b.0 - cx)));
    }

    Some(DensitySlice {
        data: grid,
        n_rows,
        n_cols,
        data_min,
        data_max,
        plane: SlicePlane::XY, // placeholder for HKL
        position: offset,
        x_label: "u (Å)".to_string(),
        y_label: "v (Å)".to_string(),
        x_extent_ang: plane.size.0,
        y_extent_ang: plane.size.1,
        value_label: channel.value_label(chgcar.quantity, normalize),
        edges: [(plane.size.0, 0.0), (0.0, plane.size.1)],
        plane_annotation: format!("({}{}{}) offset = {:.3}", hkl[0], hkl[1], hkl[2], offset),
        cell_boundary_uv,
    })
}

/// Project atoms onto an arbitrary HKL plane.
/// Returns the atoms in the cell within `tolerance_ang` Å of the plane; one
/// on a face, edge or corner of the cell shows at each of its images there.
pub fn project_atoms_hkl(
    chgcar: &ChgcarData,
    hkl: [i32; 3],
    offset: f64,
    tolerance_ang: f64,
) -> Vec<ProjectedAtom> {
    let Some(plane) = HklPlane::new(&chgcar.lattice, hkl, offset) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for atom in &chgcar.atoms {
        let [fx, fy, fz] = atom.frac_coords.map(in_closed_cell);
        for &x in &fx {
            for &y in &fy {
                for &z in &fz {
                    let cart = plane.to_cart * Vector3::new(x, y, z);
                    let distance_ang = (cart.dot(&plane.normal) - plane.d).abs();
                    if distance_ang <= tolerance_ang {
                        let (x, y) = plane.normalised(cart.dot(&plane.u), cart.dot(&plane.v));
                        out.push(ProjectedAtom { x, y, element: atom.element.clone(), distance_ang });
                    }
                }
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Marching squares isoline extraction
// ---------------------------------------------------------------------------

/// Extract isolines at the given thresholds from a 2D density slice.
pub fn extract_isolines(slice: &DensitySlice, thresholds: &[f64]) -> Vec<Isoline> {
    thresholds
        .iter()
        .map(|&t| Isoline {
            threshold: t,
            segments: marching_squares(&slice.data, slice.n_rows, slice.n_cols, t),
        })
        .collect()
}

/// Generate a set of evenly-spaced threshold values across the data range.
pub fn auto_thresholds(slice: &DensitySlice, n_levels: usize, mode: ThresholdMode) -> Vec<f64> {
    if n_levels == 0 || slice.data_min >= slice.data_max {
        return Vec::new();
    }

    match mode {
        ThresholdMode::Linear => {
            let step = (slice.data_max - slice.data_min) / (n_levels + 1) as f64;
            (1..=n_levels)
                .map(|i| slice.data_min + step * i as f64)
                .collect()
        }
        ThresholdMode::Logarithmic => {
            // For log spacing, handle cases where data includes zero or negative values
            let lo = if slice.data_min > 0.0 {
                slice.data_min
            } else {
                // Find a small positive floor based on max value
                slice.data_max * 1e-6
            };
            let hi = slice.data_max;
            if lo >= hi || lo <= 0.0 {
                // Fall back to linear if log is not meaningful
                let step = (slice.data_max - slice.data_min) / (n_levels + 1) as f64;
                return (1..=n_levels)
                    .map(|i| slice.data_min + step * i as f64)
                    .collect();
            }
            let log_lo = lo.ln();
            let log_hi = hi.ln();
            let step = (log_hi - log_lo) / (n_levels + 1) as f64;
            (1..=n_levels)
                .map(|i| (log_lo + step * i as f64).exp())
                .collect()
        }
    }
}

// ---------------------------------------------------------------------------
// Marching squares implementation
// ---------------------------------------------------------------------------

fn marching_squares(
    data: &[Vec<f64>],
    n_rows: usize,
    n_cols: usize,
    threshold: f64,
) -> Vec<((f64, f64), (f64, f64))> {
    if n_rows < 2 || n_cols < 2 {
        return Vec::new();
    }

    let mut segments = Vec::new();

    let cell_w = 1.0 / (n_cols - 1) as f64;
    let cell_h = 1.0 / (n_rows - 1) as f64;

    for row in 0..(n_rows - 1) {
        for col in 0..(n_cols - 1) {
            let v00 = data[row][col];
            let v01 = data[row][col + 1];
            let v10 = data[row + 1][col];
            let v11 = data[row + 1][col + 1];

            let mut case = 0u8;
            if v00 > threshold {
                case |= 1;
            }
            if v01 > threshold {
                case |= 2;
            }
            if v11 > threshold {
                case |= 4;
            }
            if v10 > threshold {
                case |= 8;
            }

            if case == 0 || case == 15 {
                continue;
            }

            let x_left = col as f64 * cell_w;
            let x_right = (col + 1) as f64 * cell_w;
            let y_top = row as f64 * cell_h;
            let y_bottom = (row + 1) as f64 * cell_h;

            let lerp_x_top = lerp_x(x_left, x_right, v00, v01, threshold);
            let lerp_x_bottom = lerp_x(x_left, x_right, v10, v11, threshold);
            let lerp_y_left = lerp_y(y_top, y_bottom, v00, v10, threshold);
            let lerp_y_right = lerp_y(y_top, y_bottom, v01, v11, threshold);

            let top = (lerp_x_top, y_top);
            let bottom = (lerp_x_bottom, y_bottom);
            let left = (x_left, lerp_y_left);
            let right = (x_right, lerp_y_right);

            match case {
                1 | 14 => segments.push((top, left)),
                2 | 13 => segments.push((top, right)),
                3 | 12 => segments.push((left, right)),
                4 | 11 => segments.push((bottom, right)),
                6 | 9 => segments.push((top, bottom)),
                7 | 8 => segments.push((bottom, left)),
                // Saddle cases — disambiguate by average at cell centre
                5 => {
                    let avg = (v00 + v01 + v10 + v11) * 0.25;
                    if avg > threshold {
                        segments.push((top, right));
                        segments.push((bottom, left));
                    } else {
                        segments.push((top, left));
                        segments.push((bottom, right));
                    }
                }
                10 => {
                    let avg = (v00 + v01 + v10 + v11) * 0.25;
                    if avg > threshold {
                        segments.push((top, left));
                        segments.push((bottom, right));
                    } else {
                        segments.push((top, right));
                        segments.push((bottom, left));
                    }
                }
                _ => {}
            }
        }
    }

    segments
}

fn lerp_x(x0: f64, x1: f64, v0: f64, v1: f64, t: f64) -> f64 {
    let dv = v1 - v0;
    if dv.abs() < 1e-12 {
        return (x0 + x1) * 0.5;
    }
    x0 + (t - v0) / dv * (x1 - x0)
}

fn lerp_y(y0: f64, y1: f64, v0: f64, v1: f64, t: f64) -> f64 {
    let dv = v1 - v0;
    if dv.abs() < 1e-12 {
        return (y0 + y1) * 0.5;
    }
    y0 + (t - v0) / dv * (y1 - y0)
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn compute_min_max(data: &[Vec<f64>]) -> (f64, f64) {
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    for row in data {
        for &v in row {
            if v < min {
                min = v;
            }
            if v > max {
                max = v;
            }
        }
    }
    if !min.is_finite() {
        min = 0.0;
    }
    if !max.is_finite() {
        max = 1.0;
    }
    (min, max)
}

/// Trilinear interpolation of 3D volumetric data with PBC
fn trilinear(
    density: &[f64],
    nx: usize,
    ny: usize,
    nz: usize,
    fx: f64,
    fy: f64,
    fz: f64,
    chgcar: &ChgcarData,
) -> f64 {
    let x = fx * nx as f64;
    let y = fy * ny as f64;
    let z = fz * nz as f64;
    let ix0 = (x.floor() as usize) % nx;
    let iy0 = (y.floor() as usize) % ny;
    let iz0 = (z.floor() as usize) % nz;
    let ix1 = (ix0 + 1) % nx;
    let iy1 = (iy0 + 1) % ny;
    let iz1 = (iz0 + 1) % nz;
    let tx = x - x.floor();
    let ty = y - y.floor();
    let tz = z - z.floor();

    let c000 = density[chgcar.index(ix0, iy0, iz0)];
    let c100 = density[chgcar.index(ix1, iy0, iz0)];
    let c010 = density[chgcar.index(ix0, iy1, iz0)];
    let c110 = density[chgcar.index(ix1, iy1, iz0)];
    let c001 = density[chgcar.index(ix0, iy0, iz1)];
    let c101 = density[chgcar.index(ix1, iy0, iz1)];
    let c011 = density[chgcar.index(ix0, iy1, iz1)];
    let c111 = density[chgcar.index(ix1, iy1, iz1)];

    let c00 = c000 * (1.0 - tx) + c100 * tx;
    let c01 = c001 * (1.0 - tx) + c101 * tx;
    let c10 = c010 * (1.0 - tx) + c110 * tx;
    let c11 = c011 * (1.0 - tx) + c111 * tx;
    let c0 = c00 * (1.0 - ty) + c10 * ty;
    let c1 = c01 * (1.0 - ty) + c11 * ty;
    c0 * (1.0 - tz) + c1 * tz
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::chgcar::ChgcarAtom;

    const CELLS: [[[f64; 3]; 3]; 3] = [
        [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]],
        [[4.0, 0.0, 0.0], [-2.0, 3.4641016, 0.0], [0.0, 0.0, 6.0]],
        [[4.0, 0.3, 0.1], [1.2, 4.5, 0.2], [0.7, 1.1, 5.5]],
    ];

    /// A Gaussian of height 1 on an atom at `f`, periodic.
    fn peak(lattice: [[f64; 3]; 3], f: [f64; 3]) -> ChgcarData {
        let n = [40, 44, 48];
        let m = lattice_to_mat3(&lattice).transpose();
        let near = crate::utils::geometry::NearestImage::new(&m).unwrap();
        let mut charge_total = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let g = Vector3::new(i as f64 / n[0] as f64, j as f64 / n[1] as f64, k as f64 / n[2] as f64);
                    let r = near.shortest(m * (g - Vector3::from(f)));
                    charge_total.push((-r.norm_squared() / 0.25).exp());
                }
            }
        }
        ChgcarData {
            lattice,
            grid: n,
            quantity: Default::default(),
            charge_total,
            charge_mag: None,
            spin_polarized: false,
            atoms: vec![ChgcarAtom { element: "X".into(), frac_coords: f }],
            species: vec!["X".into()],
        }
    }

    /// The slice's value at plot coordinates (x, y), as the heatmap draws it.
    fn drawn(s: &DensitySlice, x: f64, y: f64) -> f64 {
        let (gx, gy) = (x * (s.n_cols - 1) as f64, y * (s.n_rows - 1) as f64);
        let (i, j) = ((gx as usize).min(s.n_cols - 2), (gy as usize).min(s.n_rows - 2));
        let (t, u) = (gx - i as f64, gy - j as f64);
        (1.0 - u) * ((1.0 - t) * s.data[j][i] + t * s.data[j][i + 1]) + u * ((1.0 - t) * s.data[j + 1][i] + t * s.data[j + 1][i + 1])
    }

    #[test]
    fn hkl_slices_draw_the_density_where_the_atoms_are() {
        for lattice in CELLS {
            // Planes through the cell's centre (offset 1/2), an atom on each.
            for (hkl, f) in [
                ([0, 0, 1], [0.3, 0.2, 0.5]),
                ([1, 0, 0], [0.5, 0.2, 0.35]),
                ([1, 1, 0], [0.3, 0.7, 0.35]),
                ([1, 1, 1], [0.35, 0.25, 0.9]),
                ([2, -1, 1], [0.3, 0.2, 0.6]),
            ] {
                let c = peak(lattice, f);
                let s = extract_slice_hkl(&c, DensityChannel::Total, hkl, 0.5, false).unwrap();
                let atoms = project_atoms_hkl(&c, hkl, 0.5, 0.01);
                assert_eq!(atoms.len(), 1, "{lattice:?} {hkl:?}: the atom lies on the plane");
                let v = drawn(&s, atoms[0].x, atoms[0].y);
                assert!(v > 0.93, "{lattice:?} {hkl:?}: density {v} at the atom, its peak is 1");
            }
        }
    }

    #[test]
    fn hkl_slices_keep_distances() {
        // The peak's half-height contour is a circle in the plane: its width
        // along the plot's two axes, in Å, is the same.
        let c = peak(CELLS[2], [0.35, 0.25, 0.9]);
        let s = extract_slice_hkl(&c, DensityChannel::Total, [1, 1, 1], 0.5, false).unwrap();
        let iso = &extract_isolines(&s, &[0.5])[0];
        let atom = &project_atoms_hkl(&c, [1, 1, 1], 0.5, 0.01)[0];
        let want = (0.25 * std::f64::consts::LN_2).sqrt();
        let r: Vec<f64> = iso
            .segments
            .iter()
            .map(|(p, _)| ((p.0 - atom.x) * s.x_extent_ang).hypot((p.1 - atom.y) * s.y_extent_ang))
            .filter(|r| *r < 1.0)
            .collect();
        assert!(r.len() > 20 && r.iter().all(|r| (r - want).abs() < 0.04), "radii {r:?}, expected {want}");
    }

    #[test]
    fn an_atom_on_a_corner_shows_at_every_corner() {
        let c = peak(CELLS[0], [0.0; 3]);
        assert_eq!(project_atoms_hkl(&c, [0, 0, 1], 0.0, 0.01).len(), 4);
        assert_eq!(project_atoms_hkl(&c, [0, 0, 1], 1.0, 0.01).len(), 4);
    }

    /// (001) is the XY slice, whatever the cell: the same edges, the cell's
    /// outline at its own angle, and atoms at the same distances.
    #[test]
    fn the_same_plane_has_the_same_shape_in_both_modes() {
        for lattice in CELLS {
            let c = peak(lattice, [0.3, 0.2, 0.5]);
            let xy = extract_slice(&c, DensityChannel::Total, SlicePlane::XY, 0.5, false).unwrap();
            let hkl = extract_slice_hkl(&c, DensityChannel::Total, [0, 0, 1], 0.5, false).unwrap();
            let [a, b] = xy.edges;
            assert!((a.0 - lattice_length(&lattice, 0)).abs() < 1e-9 && a.1 == 0.0);
            assert!((b.0.hypot(b.1) - lattice_length(&lattice, 1)).abs() < 1e-9);
            // The outline's corners, Å, from the one the origin is at.
            let at = |p: &(f64, f64)| (p.0 * hkl.x_extent_ang, p.1 * hkl.y_extent_ang);
            let corners: Vec<(f64, f64)> = hkl.cell_boundary_uv.iter().map(at).collect();
            assert_eq!(corners.len(), 4);
            // Not only the same shape: one side level, as in the XY slice.
            assert!(corners.iter().any(|p| corners.iter().any(|q| (p.0 - q.0 - a.0).abs() < 0.01 && (p.1 - q.1).abs() < 0.01)));
            let has = |p: (f64, f64)| corners.iter().any(|q| (p.0 - q.0).hypot(p.1 - q.1) < 0.01);
            let origin = corners.iter().find(|o| [a, b, (a.0 + b.0, b.1)].iter().all(|e| has((o.0 + e.0, o.1 + e.1))));
            assert!(origin.is_some(), "{lattice:?}: outline {corners:?}, edges {:?}", xy.edges);
        }
    }

    #[test]
    fn axis_slices_lie_at_their_position_and_span_the_cell() {
        // ρ = cos 2πx + cos 2πz on a coarse grid.
        let n = [10, 4, 10];
        let wave = |k: usize, n: usize| (std::f64::consts::TAU * k as f64 / n as f64).cos();
        let mut c = peak(CELLS[0], [0.5; 3]);
        c.grid = n;
        c.charge_total = (0..n[0] * n[1] * n[2]).map(|q| wave(q % 10, 10) + wave(q / 40, 10)).collect();
        let slice = |p: f64| extract_slice(&c, DensityChannel::Total, SlicePlane::XY, p, false).unwrap();
        // 0.7 × 10 is 6.999…: still grid plane 7, exactly.
        let s = slice(0.7);
        assert!((s.data[0][3] - (wave(3, 10) + wave(7, 10))).abs() < 1e-8);
        // Between planes, between their values.
        let s = slice(0.75);
        assert!((s.data[0][0] - (1.0 + 0.5 * (wave(7, 10) + wave(8, 10)))).abs() < 1e-12);
        // x = 1/2 is drawn halfway, and both edges are the same point.
        assert_eq!((s.n_cols, s.n_rows), (11, 5));
        assert_eq!(s.data[0][0], s.data[0][10]);
        let mid = drawn(&slice(0.0), 0.5, 0.0);
        assert!(mid.abs() < 1e-12, "cos π + cos 0 = 0, got {mid}");
        assert_eq!(slice(1.0).data, slice(0.0).data);
    }
}
