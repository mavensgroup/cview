// src/model/spectral.rs
//
// A Bloch spectral function A(k, E) as a KKR code writes it: on a grid of
// k along a path × energies, or on a plane of k at one energy, per site,
// for several channels (total, the two spin channels, components of an
// observable such as the spin polarisation). Values are kept as written.

/// One channel of the data.
#[derive(Clone, Debug, PartialEq)]
pub enum Channel {
    /// The whole spectral function.
    Total,
    /// A spin channel, as the file numbers it (SPR-KKR: 1 = down, 2 = up).
    Spin(usize),
    /// A component of an observable, x/y/z: (observable, component).
    Observable(Observable, usize),
}

/// The observable of a companion file (SPR-KKR `*_spol.bsf`, `*_ORB.bsf`…).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Observable {
    Spin,
    Orbital,
    Etd,
    Alpha,
}

impl Observable {
    /// The operator's symbol, for labels.
    pub fn symbol(self) -> &'static str {
        match self {
            Observable::Spin => "σ",
            Observable::Orbital => "l",
            Observable::Etd => "G",
            Observable::Alpha => "α",
        }
    }

    /// What the observable is, for menus.
    pub fn name(self) -> &'static str {
        match self {
            Observable::Spin => "spin",
            Observable::Orbital => "orbital",
            Observable::Etd => "toroidal",
            Observable::Alpha => "current",
        }
    }
}

impl Channel {
    pub fn label(&self) -> String {
        match self {
            Channel::Total => "Total".into(),
            Channel::Spin(1) => "Spin down".into(),
            Channel::Spin(2) => "Spin up".into(),
            Channel::Spin(n) => format!("Spin channel {n}"),
            Channel::Observable(o, c) => format!("{}<sub>{}</sub>", o.symbol(), ["x", "y", "z"][(*c).min(2)]),
        }
    }

    /// Signed data (a polarisation), drawn with a diverging map.
    pub fn signed(&self) -> bool {
        matches!(self, Channel::Observable(..))
    }
}

/// A corner of the k-path: where it is and its name ("Γ", "X|R" at a jump).
#[derive(Clone, Debug, PartialEq)]
pub struct Corner {
    pub x: f64,
    pub label: String,
}

#[derive(Clone, Debug)]
pub enum Grid {
    /// E–k along a path: `x` are distances along the path (2π/a), `energy`
    /// absolute (Ry). Rows are energies.
    Path { x: Vec<f64>, energy: Vec<f64>, corners: Vec<Corner> },
    /// One energy over a plane of k (2π/a). SPR-KKR takes the points
    /// k = KA + s₁(K1 − KA) + s₂(K2 − KA), s from 0 to 1; `k1`, `k2` are the
    /// corners K1, K2 as the file gives them and `ka` the origin KA (0 when
    /// `ka_known` is false: SPR-KKR before 9 does not write it). `x`, `y`
    /// are the coordinates of the points along the two edges,
    /// k·ê₁ and k·ê₂ (`plane_coords`). Rows are `y`.
    Plane { energy: f64, imag: f64, x: Vec<f64>, y: Vec<f64>, k1: [f64; 3], k2: [f64; 3], ka: [f64; 3], ka_known: bool },
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The plane's edges K1 − KA and K2 − KA.
pub fn plane_edges(k1: [f64; 3], k2: [f64; 3], ka: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    (sub(k1, ka), sub(k2, ka))
}

/// The coordinates of `n1` × `n2` evenly spaced points along the two edges,
/// measured from Γ: KA·ê + s|e|. With KA = 0 they run from 0 to |K|.
/// SPR-KKR makes the second edge perpendicular to the first, so the two
/// are Cartesian coordinates in the plane.
pub fn plane_coords(n1: usize, n2: usize, k1: [f64; 3], k2: [f64; 3], ka: [f64; 3]) -> (Vec<f64>, Vec<f64>) {
    let (e1, e2) = plane_edges(k1, k2, ka);
    let along = |n: usize, e: [f64; 3]| -> Vec<f64> {
        let len = dot(e, e).sqrt();
        let start = if len > 0.0 { dot(ka, e) / len } else { 0.0 };
        (0..n).map(|k| start + if n > 1 { len * k as f64 / (n - 1) as f64 } else { 0.0 }).collect()
    };
    (along(n1, e1), along(n2, e2))
}

/// The point of the plane at coordinates (0, 0): how far the plane lies
/// from Γ, zero for a plane through Γ.
pub fn plane_offset(k1: [f64; 3], k2: [f64; 3], ka: [f64; 3]) -> [f64; 3] {
    let (e1, e2) = plane_edges(k1, k2, ka);
    let mut p = ka;
    for e in [e1, e2] {
        let ee = dot(e, e);
        if ee > 0.0 {
            let t = dot(ka, e) / ee;
            p = sub(p, [t * e[0], t * e[1], t * e[2]]);
        }
    }
    p
}

#[derive(Clone, Debug)]
pub struct Bsf {
    pub format: &'static str,
    pub system: String,
    /// Fermi energy (Ry).
    pub efermi: f64,
    /// SPR-KKR's IREL: 1 non-relativistic, 2 scalar-relativistic, 3 fully.
    pub irel: u32,
    /// One name per site (the types on it: "Fe", "Fe0.5Rh0.5").
    pub sites: Vec<String>,
    pub grid: Grid,
    /// Per channel: values `[site][row][column]`, rows × columns =
    /// `rows() × columns()`.
    pub channels: Vec<(Channel, Vec<f32>)>,
    pub notes: Vec<String>,
}

impl Bsf {
    pub fn columns(&self) -> usize {
        match &self.grid {
            Grid::Path { x, .. } | Grid::Plane { x, .. } => x.len(),
        }
    }

    pub fn rows(&self) -> usize {
        match &self.grid {
            Grid::Path { energy, .. } => energy.len(),
            Grid::Plane { y, .. } => y.len(),
        }
    }

    pub fn channel(&self, c: &Channel) -> Option<&[f32]> {
        self.channels.iter().find(|(k, _)| k == c).map(|(_, v)| v.as_slice())
    }

    /// The map of channel `c`, rows × columns, for one site or summed over
    /// all (`site` None).
    pub fn map(&self, c: &Channel, site: Option<usize>) -> Option<Vec<f64>> {
        let data = self.channel(c)?;
        let n = self.rows() * self.columns();
        let mut out = vec![0.0; n];
        for (q, block) in data.chunks(n).enumerate() {
            if site.is_some_and(|s| s != q) {
                continue;
            }
            for (o, v) in out.iter_mut().zip(block) {
                *o += *v as f64;
            }
        }
        Some(out)
    }
}

/// SPR-KKR's names of k-points (`GG`, `GD`, …) as printed.
pub fn kpoint_name(code: &str) -> String {
    match code.trim() {
        "GG" | "G" => "Γ".into(),
        "GD" => "Δ".into(),
        "GL" => "Λ".into(),
        "GS" => "Σ".into(),
        s => s.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maps_sum_sites_and_name_points() {
        let b = Bsf {
            format: "t",
            system: "t".into(),
            efermi: 0.5,
            irel: 3,
            sites: vec!["A".into(), "B".into()],
            grid: Grid::Path { x: vec![0.0, 1.0], energy: vec![0.1, 0.2, 0.3], corners: Vec::new() },
            channels: vec![(Channel::Total, (0..12).map(|v| v as f32).collect())],
            notes: Vec::new(),
        };
        assert_eq!(b.map(&Channel::Total, None).unwrap()[0], 6.0);
        assert_eq!(b.map(&Channel::Total, Some(1)).unwrap()[5], 11.0);
        assert!(b.map(&Channel::Spin(1), None).is_none());
        assert_eq!(kpoint_name("GG"), "Γ");
        assert_eq!(Channel::Observable(Observable::Spin, 2).label(), "σ<sub>z</sub>");
    }
}
