// src/model/topology.rs
//
// Molecular topology of a classical MD system (LAMMPS): which molecule each
// atom belongs to and the bonds the force field defines. In such a system
// bonds are not judged by distance: the data file lists them, and they are
// the only ones that mean anything.
//
// A topology belongs to one atom list (same count, same order). The tab
// keeps it beside the structure and drops it when an edit reindexes the
// atoms (`TabState::topology`).
//
// Also here: making molecules whole across the periodic box (positions are
// usually wrapped atom by atom, which cuts chains at the box faces) and the
// backbone of each chain, drawn as a tube.

use std::collections::VecDeque;

#[derive(Clone, Debug, Default)]
pub struct Topology {
    /// Molecule of each atom, 1-based; 0 = none. The connected pieces of
    /// the bond graph when there are bonds, else the file's molecule IDs.
    /// Bonds win because files disagree on what a molecule ID means:
    /// CHARMM-GUI writes the residue number there, shared by every chain.
    pub molecule: Vec<u32>,
    /// Bonded atom pairs (indices into the atom list), `i < j`, each once.
    pub bonds: Vec<[u32; 2]>,
    /// Number of distinct molecules (largest id).
    pub n_molecules: u32,
}

impl Topology {
    /// Build from optional per-atom molecule IDs (as in the file) and bonds.
    /// Bonds out of range or onto the atom itself are dropped. Molecules are
    /// the bonded pieces; without bonds, the IDs renumbered 1..=n in order
    /// of first appearance.
    pub fn new(n_atoms: usize, mol: Option<Vec<i64>>, bonds: Vec<[usize; 2]>) -> Topology {
        let mut b: Vec<[u32; 2]> = bonds
            .into_iter()
            .filter(|[i, j]| i != j && *i < n_atoms && *j < n_atoms)
            .map(|[i, j]| [i.min(j) as u32, i.max(j) as u32])
            .collect();
        b.sort_unstable();
        b.dedup();

        let mol = mol.filter(|m| m.len() == n_atoms && b.is_empty());
        let (molecule, n_molecules) = match mol {
            Some(m) => {
                let mut ids: std::collections::HashMap<i64, u32> = Default::default();
                let molecule: Vec<u32> = m
                    .iter()
                    .map(|&id| {
                        let next = ids.len() as u32 + 1;
                        *ids.entry(id).or_insert(next)
                    })
                    .collect();
                (molecule, ids.len() as u32)
            }
            None if !b.is_empty() => components(n_atoms, &b),
            None => (vec![0; n_atoms], 0),
        };
        Topology { molecule, bonds: b, n_molecules }
    }

    pub fn n_atoms(&self) -> usize {
        self.molecule.len()
    }

    pub fn has_bonds(&self) -> bool {
        !self.bonds.is_empty()
    }

    /// Neighbours of each atom.
    pub fn adjacency(&self) -> Vec<Vec<u32>> {
        let mut adj = vec![Vec::new(); self.n_atoms()];
        for &[i, j] in &self.bonds {
            adj[i as usize].push(j);
            adj[j as usize].push(i);
        }
        adj
    }

    /// The edges used to make molecules whole: the bonds, or with none,
    /// neighbouring atoms (in file order) with the same molecule ID. Only
    /// runs: an ID that comes back later (a residue number repeated in
    /// every chain) does not join atoms from different places.
    fn links(&self) -> Vec<Vec<u32>> {
        if self.has_bonds() {
            return self.adjacency();
        }
        let mut adj = vec![Vec::new(); self.n_atoms()];
        for k in 1..self.n_atoms() {
            let m = self.molecule[k];
            if m != 0 && self.molecule[k - 1] == m {
                adj[k - 1].push(k as u32);
                adj[k].push(k as u32 - 1);
            }
        }
        adj
    }

    /// Move atoms by lattice vectors so that no molecule is cut by the box
    /// faces: each atom sits at the image nearest the atom it is linked to,
    /// then each molecule is shifted as a whole so its centre lies in the
    /// box. `lattice` rows are the cell vectors. Does nothing without links
    /// or with a singular cell.
    pub fn make_whole(&self, positions: &mut [[f64; 3]], lattice: &[[f64; 3]; 3]) {
        let n = self.n_atoms();
        if positions.len() != n || n == 0 {
            return;
        }
        let Some(cell) = Cell::new(lattice) else { return };
        let adj = self.links();
        if adj.iter().all(Vec::is_empty) {
            return;
        }
        let mut placed = vec![false; n];
        let mut queue = VecDeque::new();
        for start in 0..n {
            if placed[start] {
                continue;
            }
            placed[start] = true;
            queue.push_back(start);
            while let Some(i) = queue.pop_front() {
                for &j in &adj[i] {
                    let j = j as usize;
                    if placed[j] {
                        continue;
                    }
                    placed[j] = true;
                    positions[j] = cell.nearest_image(positions[i], positions[j]);
                    queue.push_back(j);
                }
            }
        }

        // Each linked piece back into the box by its centre.
        let (group, _) = linked_pieces(&adj);
        let n_groups = group.iter().copied().max().unwrap_or(0) as usize + 1;
        let mut sum = vec![[0.0f64; 3]; n_groups];
        let mut count = vec![0usize; n_groups];
        for (p, &g) in positions.iter().zip(&group) {
            for d in 0..3 {
                sum[g as usize][d] += p[d];
            }
            count[g as usize] += 1;
        }
        let shift: Vec<[f64; 3]> = sum
            .iter()
            .zip(&count)
            .map(|(s, &c)| {
                if c == 0 {
                    return [0.0; 3];
                }
                let centre = s.map(|x| x / c as f64);
                let f = cell.to_frac(centre);
                cell.to_cart(f.map(|x| -x.floor()))
            })
            .collect();
        for (p, &g) in positions.iter_mut().zip(&group) {
            let s = shift[g as usize];
            for d in 0..3 {
                p[d] += s[d];
            }
        }
    }

    /// The backbone of every chain: per molecule, the longest path through
    /// its non-hydrogen atoms (found by two breadth-first searches, exact
    /// for a branched chain, a good trace through rings). Only paths of at
    /// least `min_len` atoms are returned; small molecules have none.
    pub fn backbones(&self, is_hydrogen: impl Fn(usize) -> bool, min_len: usize) -> Vec<Vec<u32>> {
        let n = self.n_atoms();
        if !self.has_bonds() {
            return Vec::new();
        }
        let heavy: Vec<bool> = (0..n).map(|k| !is_hydrogen(k)).collect();
        let adj: Vec<Vec<u32>> = self
            .adjacency()
            .into_iter()
            .enumerate()
            .map(|(i, v)| if heavy[i] { v.into_iter().filter(|&j| heavy[j as usize]).collect() } else { Vec::new() })
            .collect();
        let mut dist = vec![u32::MAX; n];
        let mut parent = vec![u32::MAX; n];
        let mut seen = vec![false; n];
        let mut out = Vec::new();
        let mut members = Vec::new();
        for start in 0..n {
            if seen[start] || !heavy[start] || adj[start].is_empty() {
                continue;
            }
            // The heavy-atom piece containing `start`.
            members.clear();
            let far = bfs(&adj, start, &mut dist, &mut parent, &mut members);
            for &m in &members {
                seen[m as usize] = true;
            }
            if members.len() < min_len {
                continue;
            }
            let end = bfs(&adj, far, &mut dist, &mut parent, &mut members);
            let mut path = vec![end as u32];
            let mut k = end;
            while parent[k] != u32::MAX {
                k = parent[k] as usize;
                path.push(k as u32);
            }
            if path.len() >= min_len {
                out.push(path);
            }
        }
        out
    }
}

/// Breadth-first search from `start`; fills `members` with the atoms
/// reached and returns the farthest one. `dist`/`parent` are scratch,
/// reset for the atoms reached.
fn bfs(adj: &[Vec<u32>], start: usize, dist: &mut [u32], parent: &mut [u32], members: &mut Vec<u32>) -> usize {
    for &m in members.iter() {
        dist[m as usize] = u32::MAX;
        parent[m as usize] = u32::MAX;
    }
    members.clear();
    dist[start] = 0;
    parent[start] = u32::MAX;
    members.push(start as u32);
    let mut head = 0;
    let mut far = start;
    while head < members.len() {
        let i = members[head] as usize;
        head += 1;
        if dist[i] > dist[far] {
            far = i;
        }
        for &j in &adj[i] {
            let j = j as usize;
            if dist[j] == u32::MAX {
                dist[j] = dist[i] + 1;
                parent[j] = i as u32;
                members.push(j as u32);
            }
        }
    }
    far
}

/// Connected pieces of the bond graph, numbered 1.. (atoms with no bond
/// are pieces of their own).
fn components(n: usize, bonds: &[[u32; 2]]) -> (Vec<u32>, u32) {
    let mut adj = vec![Vec::new(); n];
    for &[i, j] in bonds {
        adj[i as usize].push(j);
        adj[j as usize].push(i);
    }
    linked_pieces(&adj)
}

fn linked_pieces(adj: &[Vec<u32>]) -> (Vec<u32>, u32) {
    let n = adj.len();
    let mut id = vec![0u32; n];
    let mut next = 0u32;
    let mut stack = Vec::new();
    for s in 0..n {
        if id[s] != 0 {
            continue;
        }
        next += 1;
        id[s] = next;
        stack.push(s);
        while let Some(i) = stack.pop() {
            for &j in &adj[i] {
                if id[j as usize] == 0 {
                    id[j as usize] = next;
                    stack.push(j as usize);
                }
            }
        }
    }
    (id, next)
}

/// A periodic cell, for nearest images.
struct Cell {
    /// Lattice vectors as columns.
    m: nalgebra::Matrix3<f64>,
    inv: nalgebra::Matrix3<f64>,
}

impl Cell {
    fn new(l: &[[f64; 3]; 3]) -> Option<Cell> {
        let m = nalgebra::Matrix3::new(l[0][0], l[1][0], l[2][0], l[0][1], l[1][1], l[2][1], l[0][2], l[1][2], l[2][2]);
        let inv = m.try_inverse()?;
        Some(Cell { m, inv })
    }

    fn to_frac(&self, p: [f64; 3]) -> [f64; 3] {
        let f = self.inv * nalgebra::Vector3::new(p[0], p[1], p[2]);
        [f.x, f.y, f.z]
    }

    fn to_cart(&self, f: [f64; 3]) -> [f64; 3] {
        let c = self.m * nalgebra::Vector3::new(f[0], f[1], f[2]);
        [c.x, c.y, c.z]
    }

    /// The image of `p` nearest `anchor`. Rounding in fractional
    /// coordinates is exact for the near-orthogonal boxes of MD.
    fn nearest_image(&self, anchor: [f64; 3], p: [f64; 3]) -> [f64; 3] {
        let d = self.to_frac([p[0] - anchor[0], p[1] - anchor[1], p[2] - anchor[2]]);
        let s = self.to_cart(d.map(|x| -x.round()));
        [p[0] + s[0], p[1] + s[1], p[2] + s[2]]
    }
}

/// Hydrogen or deuterium: left out of backbones and hidden on request.
pub fn is_hydrogen(element: &str) -> bool {
    element == "H" || element == "D"
}

/// A distinct colour for molecule `id` (golden-ratio hue steps, so
/// neighbouring IDs differ strongly). `None` for atoms in no molecule.
pub fn molecule_color(id: u32) -> Option<(f64, f64, f64)> {
    if id == 0 {
        return None;
    }
    // 64 colours, repeating: enough to tell neighbours apart, few enough to
    // keep one atom sprite per colour.
    let h = (((id - 1) % 64) as f64 * 0.618_033_988_75).fract();
    Some(hsv(h, 0.62, 0.88))
}

fn hsv(h: f64, s: f64, v: f64) -> (f64, f64, f64) {
    let i = (h * 6.0).floor();
    let f = h * 6.0 - i;
    let (p, q, t) = (v * (1.0 - s), v * (1.0 - f * s), v * (1.0 - (1.0 - f) * s));
    match i as i32 % 6 {
        0 => (v, t, p),
        1 => (q, v, p),
        2 => (p, v, t),
        3 => (p, q, v),
        4 => (t, p, v),
        _ => (v, p, q),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const BOX: [[f64; 3]; 3] = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]];

    #[test]
    fn molecules_from_ids_or_bond_pieces() {
        let t = Topology::new(4, Some(vec![7, 7, 3, 3]), vec![[0, 1], [2, 3]]);
        assert_eq!(t.molecule, vec![1, 1, 2, 2]);
        assert_eq!(t.n_molecules, 2);
        // With bonds, the bonded pieces, whatever the IDs say (CHARMM-GUI
        // writes residue numbers there: 1, 2 in each of two chains).
        let t = Topology::new(4, Some(vec![1, 2, 1, 2]), vec![[1, 0], [2, 3], [3, 2], [3, 3], [3, 9]]);
        assert_eq!(t.bonds, vec![[0, 1], [2, 3]]);
        assert_eq!(t.molecule, vec![1, 1, 2, 2]);
        assert_eq!(t.n_molecules, 2);
    }

    #[test]
    fn a_chain_cut_by_the_box_face_is_made_whole() {
        // A chain along x across the face at x = 10, wrapped atom by atom.
        let mut p = vec![[8.5, 5.0, 5.0], [9.5, 5.0, 5.0], [0.5, 5.0, 5.0], [1.5, 5.0, 5.0]];
        let t = Topology::new(4, None, vec![[0, 1], [1, 2], [2, 3]]);
        t.make_whole(&mut p, &BOX);
        for w in p.windows(2) {
            assert!((w[1][0] - w[0][0] - 1.0).abs() < 1e-9, "{p:?}");
        }
        // Centre (10.0) folded into the box: the chain starts at -1.5 or 8.5.
        let c = p.iter().map(|q| q[0]).sum::<f64>() / 4.0;
        assert!((0.0..10.0).contains(&c), "{c}");
    }

    #[test]
    fn molecule_ids_alone_link_consecutive_atoms() {
        let mut p = vec![[9.5, 5.0, 5.0], [0.5, 5.0, 5.0], [5.0, 5.0, 5.0], [3.0, 3.0, 3.0]];
        // Atom 3 has atom 0's ID again (a residue number): not linked to it.
        let t = Topology::new(4, Some(vec![1, 1, 2, 1]), vec![]);
        assert_eq!(t.molecule, vec![1, 1, 2, 1]);
        t.make_whole(&mut p, &BOX);
        assert!(((p[1][0] - p[0][0]).abs() - 1.0).abs() < 1e-9, "{p:?}");
        assert_eq!(p[2], [5.0, 5.0, 5.0]);
        assert_eq!(p[3], [3.0, 3.0, 3.0]);
    }

    #[test]
    fn backbone_is_the_longest_heavy_atom_path() {
        //   H0
        //   |
        //   C1 - C2 - C3 - C4
        //        |
        //        C5 - C6
        let bonds = vec![[0, 1], [1, 2], [2, 3], [3, 4], [2, 5], [5, 6]];
        let t = Topology::new(7, None, bonds);
        let bb = t.backbones(|k| k == 0, 3);
        assert_eq!(bb.len(), 1);
        let mut path = bb[0].clone();
        if path[0] > path[path.len() - 1] {
            path.reverse();
        }
        // Longest: C4-C3-C2-C5-C6 (5 atoms); never through H0.
        assert_eq!(path.len(), 5);
        assert!(path.contains(&2) && !path.contains(&0) && !path.contains(&1));
        // A molecule too short for a tube gives none.
        assert!(t.backbones(|k| k == 0, 6).is_empty());
    }

    #[test]
    fn molecule_colours_differ_and_none_for_zero() {
        assert!(molecule_color(0).is_none());
        assert_ne!(molecule_color(1), molecule_color(2));
    }
}
