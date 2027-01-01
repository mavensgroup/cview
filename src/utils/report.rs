// src/utils/report.rs

use crate::model::structure::Structure;
use crate::physics::bond_valence::{analyze_structure, BVSQuality};
use crate::rendering::polyhedra::{self, Polyhedron};
use crate::rendering::scene::RenderAtom;
use crate::state::{SelectedAtom, TabState};
use crate::utils::geometry;
use std::collections::HashMap;

// ─── Structure summary ───────────────────────────────────────────────────────

/// Summary shown when a file is loaded: `File: <name>`, formula, first atoms.
pub fn structure_summary(structure: &Structure, filename: &str) -> String {
  summary_with_header(structure, &format!("File: {}", filename))
}

/// Same summary after an operation replaced the structure (supercell, slab,
/// cell conversion...): the header names the operation instead of a file.
pub fn structure_summary_after(structure: &Structure, operation: &str) -> String {
  summary_with_header(structure, &format!("After: {}", operation))
}

fn summary_with_header(structure: &Structure, header: &str) -> String {
  // Summed occupancies, so a mixed site reads as its fractions (N0.33 O2.67)
  // rather than as two whole atoms.
  let mut counts: HashMap<String, f64> = HashMap::new();
  for atom in &structure.atoms {
    *counts.entry(atom.element.clone()).or_insert(0.0) += atom.occupancy.clamp(0.0, 1.0);
  }

  let mut parts: Vec<_> = counts.into_iter().collect();
  parts.sort_by(|a, b| a.0.cmp(&b.0));

  let formula_str: String = parts
    .iter()
    .map(|(el, n)| {
      if (n - n.round()).abs() < 0.005 {
        format!("{}{}", el, n.round() as usize)
      } else {
        let f = format!("{:.2}", n);
        format!("{}{}", el, f.trim_end_matches('0').trim_end_matches('.'))
      }
    })
    .collect::<Vec<_>>()
    .join(" ");

  // An occupancy column appears only when some site is partly occupied.
  let partial = structure.atoms.iter().any(|a| a.occupancy < 0.999);
  let rule = if partial {
    "-----------------------------------------------------------\n"
  } else {
    "--------------------------------------------------\n"
  };

  // A moment column appears only when the file gave moments: one number
  // (m_z) when every moment is collinear along z, the vector otherwise.
  let moments = MomentColumn::of(structure);
  // An OVF mesh carries m = M/Ms (unitless), not atomic moments in μB.
  let mesh = structure.is_ovf_mesh();
  let unit = if mesh { "" } else { " μB" };

  let mut out = String::new();
  out.push_str(&format!("{}\n", header));
  out.push_str(&format!("Formula: {}\n", formula_str));
  if let Some(total) = moments.map(|_| total_moment(structure)) {
    out.push_str(&format!(
      "{}: ({:.3}, {:.3}, {:.3}){unit}, |{}| = {:.3}{unit}\n",
      if mesh { "Sum of m over cells" } else { "Total moment" },
      total[0],
      total[1],
      total[2],
      if mesh { "Σm" } else { "M" },
      norm(total)
    ));
    if mesh {
      let n = structure.atoms.len().max(1) as f64;
      out.push_str(&format!(
        "Average m: ({:.4}, {:.4}, {:.4})\n",
        total[0] / n,
        total[1] / n,
        total[2] / n
      ));
    }
  }
  out.push_str(rule);
  out.push_str(&format!(
    "{:<8} {:<8} {:<10} {:<10} {:<10}",
    "Index", "Element", "X", "Y", "Z"
  ));
  if partial {
    out.push_str(" Occ ");
  }
  match moments {
    Some(MomentColumn::Collinear) => out.push_str(if mesh { " m_z" } else { " m_z (μB)" }),
    Some(MomentColumn::Vector) => out.push_str(if mesh { " m" } else { " m (μB)" }),
    None => {}
  }
  out.push('\n');
  out.push_str(rule);

  for (i, atom) in structure.atoms.iter().take(20).enumerate() {
    out.push_str(&format!(
      "{:<8} {:<8} {:<10.4} {:<10.4} {:<10.4}",
      i, atom.element, atom.position[0], atom.position[1], atom.position[2]
    ));
    if partial {
      out.push_str(&format!(" {:.2}", atom.occupancy));
    }
    match (moments, atom.magmom) {
      (Some(MomentColumn::Collinear), Some(m)) => out.push_str(&format!(" {:>8.3}", m[2])),
      (Some(MomentColumn::Vector), Some(m)) => {
        out.push_str(&format!(" ({:.3}, {:.3}, {:.3})", m[0], m[1], m[2]))
      }
      (Some(_), None) => out.push_str("        —"),
      _ => {}
    }
    out.push('\n');
  }
  if structure.atoms.len() > 20 {
    out.push_str(&format!(
      "... and {} more atoms.\n",
      structure.atoms.len() - 20
    ));
  }
  out
}

#[derive(Clone, Copy)]
enum MomentColumn {
  Collinear,
  Vector,
}

impl MomentColumn {
  fn of(structure: &Structure) -> Option<Self> {
    let mut any = false;
    let mut collinear = true;
    for m in structure.atoms.iter().filter_map(|a| a.magmom) {
      any = true;
      if m[0].abs() > 1e-6 || m[1].abs() > 1e-6 {
        collinear = false;
      }
    }
    any.then_some(if collinear { Self::Collinear } else { Self::Vector })
  }
}

/// Sum of the atomic moments, μB, weighted by occupancy.
fn total_moment(structure: &Structure) -> [f64; 3] {
  let mut t = [0.0; 3];
  for a in &structure.atoms {
    if let Some(m) = a.magmom {
      for k in 0..3 {
        t[k] += m[k] * a.occupancy;
      }
    }
  }
  t
}

fn norm(v: [f64; 3]) -> f64 {
  (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

// ─── BVS analysis ────────────────────────────────────────────────────────────

pub fn bvs_analysis(structure: &Structure) -> String {
  let r = analyze_structure(structure);
  // Quality banner is banded on the GII — that's what the literature bands
  // (Brown 2002: < 0.1 stable, > 0.2 strained) are defined on. Mean |Δ| is
  // still reported as a statistic below.
  let quality = BVSQuality::from_deviation(r.gii);
  let mut out = String::new();

  out.push_str("═══════════════════════════════════════════════════════════════\n");
  out.push_str("                  BOND VALENCE SUM ANALYSIS\n");
  out.push_str("═══════════════════════════════════════════════════════════════\n\n");

  out.push_str(&format!("Atoms:                {}\n", structure.atoms.len()));
  out.push_str(&format!("Validated:            {}\n", r.validated));
  out.push_str(&format!("Mean |Δ|:             {:.3} v.u.\n", r.mean_abs_dev));
  out.push_str(&format!("Max  |Δ|:             {:.3} v.u.\n", r.max_abs_dev));
  out.push_str(&format!(
    "GII (√⟨Δ²⟩):          {:.3} v.u.\n",
    r.gii
  ));
  out.push_str(&format!(
    "Overall quality:      {} {}\n\n",
    quality.symbol(),
    quality.as_str()
  ));

  // Tabulate atoms in worst-deviation-first order. Atoms with no expected
  // valence (V=0) sink to the bottom — they don't contribute to GII.
  let mut order: Vec<usize> = (0..r.atoms.len()).collect();
  order.sort_by(|&i, &j| {
    let ai = &r.atoms[i];
    let aj = &r.atoms[j];
    let key = |a: &crate::physics::bond_valence::AtomBVS| -> (u8, f64) {
      // Primary sort: known states first; secondary: |Δ| descending.
      let cls = if a.is_unknown() { 1 } else { 0 };
      (cls, -a.abs_deviation())
    };
    key(ai).partial_cmp(&key(aj)).unwrap_or(std::cmp::Ordering::Equal)
  });

  out.push_str("───────────────────────────────────────────────────────────────\n");
  out.push_str(&format!(
    "{:<5} {:<4} {:>4} {:>8} {:>8} {:>8} {:>4} {:<8} {:<6}\n",
    "Idx", "Elem", "Ox", "BVS", "Expect", "Δ", "CN", "Status", "Source"
  ));
  out.push_str("───────────────────────────────────────────────────────────────\n");

  // Cap at 50 worst entries — long tables are noise. The summary stats
  // above already capture the global picture.
  const MAX_ROWS: usize = 50;
  let shown = order.iter().copied().take(MAX_ROWS);

  for i in shown {
    let atom = &structure.atoms[i];
    let a = r.atoms[i];

    let ox_str = if a.is_unknown() {
      "?".to_string()
    } else {
      format!("{:+}", a.assumed_v)
    };

    let status = if a.is_unknown() {
      "–"
    } else {
      let d = a.abs_deviation();
      if d < 0.10 {
        "✓ Excel"
      } else if d < 0.20 {
        "✓ Good"
      } else if d < 0.40 {
        "⚠ Warn"
      } else {
        "✗ Poor"
      }
    };

    out.push_str(&format!(
      "{:<5} {:<4} {:>4} {:>8.3} {:>8.3} {:>+8.3} {:>4} {:<8} {:<6}\n",
      i,
      atom.element,
      ox_str,
      a.bvs,
      a.expected,
      a.deviation(),
      a.coordination,
      status,
      a.source.as_str()
    ));
  }

  if r.atoms.len() > MAX_ROWS {
    out.push_str(&format!(
      "… {} more atoms not shown (sorted by |Δ| descending).\n",
      r.atoms.len() - MAX_ROWS
    ));
  }

  out.push_str(
    "\nSource: IUCr = bvparm2020 exact   IUCr* = substituted valence   B&OK = O'Keeffe-Brese estimate\n",
  );
  out.push_str(
    "Δ      = signed deviation BVS − expected (positive = over-bonded)\n",
  );
  out.push_str(
    "CN     = coordination number (bonds with v_ij > 0.04 v.u.)\n",
  );
  out.push_str(
    "GII    = Global Instability Index √⟨Δ²⟩ over validated atoms\n",
  );

  // Factual notes about the calculation only — no interpretation of the
  // deviations. What a large Δ *means* is context-dependent (surface atoms
  // of a slab are legitimately under-bonded, ideal high-symmetry phases can
  // be genuinely strained, a bad refinement is simply wrong), and guessing
  // the cause helps one audience while misleading another. The numbers
  // speak; these notes only qualify how they were obtained.
  let mut notes: Vec<String> = Vec::new();
  {
    use crate::physics::bond_valence::ParamSource;
    let bok = r
      .atoms
      .iter()
      .filter(|a| matches!(a.source, ParamSource::BresOKeeffe))
      .count();
    if bok > 0 {
      notes.push(format!(
        "{bok} atom(s) use estimated (B&OK) parameters — R0 accurate to ~±0.05 Å (~15% in valence)"
      ));
    }
    let substituted = r
      .atoms
      .iter()
      .filter(|a| matches!(a.source, ParamSource::IucrSubstituted))
      .count();
    if substituted > 0 {
      notes.push(format!(
        "{substituted} atom(s) use IUCr parameters for a different valence of the same pair (IUCr*)"
      ));
    }
    let unknown = r.atoms.iter().filter(|a| a.is_unknown()).count();
    if unknown > 0 {
      notes.push(format!(
        "{unknown} atom(s) have no reference oxidation state and are excluded from GII"
      ));
    }
  }
  if !notes.is_empty() {
    out.push_str("\nNotes:\n");
    for n in &notes {
      out.push_str(&format!("• {n}\n"));
    }
  }

  out.push_str("\n═══════════════════════════════════════════════════════════════\n");
  out
}


// ─── Measurements ────────────────────────────────────────────────────────────

/// Name of the `i`-th atom picked: A to Z, then AA, AB and so on.
pub fn pick_label(i: usize) -> String {
  let letter = char::from(b'A' + (i % 26) as u8);
  if i < 26 { letter.to_string() } else { format!("{}{letter}", pick_label(i / 26 - 1)) }
}

/// Rows a list in a measurement report may take before it is cut short.
const MAX_ROWS: usize = 30;
/// Atoms for which every pair is listed.
const MAX_PAIR_ATOMS: usize = 50;

/// A measurement asked for by name, whatever the number of atoms would give.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Measure {
  Distance,
  Angle,
  Dihedral,
  Pairs,
  Centroid,
  Plane,
}

impl Measure {
  pub const ALL: [Measure; 6] =
    [Measure::Distance, Measure::Angle, Measure::Dihedral, Measure::Pairs, Measure::Centroid, Measure::Plane];

  pub fn label(self) -> &'static str {
    match self {
      Measure::Distance => "Distance",
      Measure::Angle => "Angle",
      Measure::Dihedral => "Dihedral",
      Measure::Pairs => "All Pairs",
      Measure::Centroid => "Centroid",
      Measure::Plane => "Plane",
    }
  }

  pub fn tooltip(self) -> &'static str {
    match self {
      Measure::Distance => "Distances along the selected atoms, in the order they were picked (2 or more)",
      Measure::Angle => "Angles of the selected atoms: all three of a triangle, or along the picking order (3 or more)",
      Measure::Dihedral => "Dihedral angles along the selected atoms, in the order they were picked (4 or more)",
      Measure::Pairs => "Distance of every pair of selected atoms, shortest first (2 to 50)",
      Measure::Centroid => "Centroid of the selected atoms and how far each is from it (2 or more)",
      Measure::Plane => "Least-squares plane through the selected atoms and how far each is from it (3 or more)",
    }
  }

  /// Fewest and most atoms it works for.
  pub fn atoms(self) -> std::ops::RangeInclusive<usize> {
    match self {
      Measure::Distance | Measure::Centroid => 2..=usize::MAX,
      Measure::Angle | Measure::Plane => 3..=usize::MAX,
      Measure::Dihedral => 4..=usize::MAX,
      Measure::Pairs => 2..=MAX_PAIR_ATOMS,
    }
  }
}

/// Report for atoms picked on the canvas, read in pick order.
///
/// - 2 atoms: the distance, plus the shortest periodic distance when another
///   image of B is closer to A than the copy that was clicked.
/// - 3 atoms: the angle at B and all three distances.
/// - 4 atoms: the dihedral A-B-C-D, the angles at B and C, and the three
///   distances along the chain.
/// - 5 or more: the centroid, the distances from A and the plane through them.
pub fn measurement_report(picked: &[&SelectedAtom], structure: Option<&Structure>) -> String {
  if picked.is_empty() {
    return "Selection cleared.".to_string();
  }

  let mut out = selection_list(picked, structure);
  let p: Vec<[f64; 3]> = picked.iter().map(|a| a.cart_pos).collect();
  let dist = |i: usize, j: usize| geometry::calculate_distance(p[i], p[j]);
  let angle = |i: usize, j: usize, k: usize| geometry::calculate_angle(p[i], p[j], p[k]);

  match p.len() {
    1 => out.push_str("Pick more atoms: 2 distance, 3 angle, 4 dihedral, 5 or more centroid and plane."),
    2 => {
      out.push_str(&format!("Distance A–B:     {:.4} Å", dist(0, 1)));
      if let Some(line) = shortest_periodic(p[0], p[1], "B", structure) {
        out.push_str(&format!("\nShortest periodic: {line}"));
      }
    }
    3 => {
      out.push_str(&format!("Angle A-B-C:  {:.2}°\n", angle(0, 1, 2)));
      out.push_str(&format!("Dist  A–B:    {:.4} Å\n", dist(0, 1)));
      out.push_str(&format!("Dist  B–C:    {:.4} Å\n", dist(1, 2)));
      out.push_str(&format!("Dist  A–C:    {:.4} Å", dist(0, 2)));
    }
    4 => {
      out.push_str(&format!(
        "Dihedral A-B-C-D: {:.2}°\n",
        geometry::calculate_dihedral(p[0], p[1], p[2], p[3])
      ));
      out.push_str(&format!("Angle A-B-C:      {:.2}°\n", angle(0, 1, 2)));
      out.push_str(&format!("Angle B-C-D:      {:.2}°\n", angle(1, 2, 3)));
      out.push_str(&format!("Dist  A–B:        {:.4} Å\n", dist(0, 1)));
      out.push_str(&format!("Dist  B–C:        {:.4} Å\n", dist(1, 2)));
      out.push_str(&format!("Dist  C–D:        {:.4} Å", dist(2, 3)));
    }
    n => {
      out.push_str(&centroid_lines(&p, structure, false));
      out.push_str("\nDistances from A:\n");
      out.push_str(&rows((1..n).map(|i| format!("A–{:<4} {:.4} Å", pick_label(i), dist(0, i)))));
      out.push_str(&plane_lines(&p, false));
    }
  }
  out
}

/// Report of one measurement the user asked for.
pub fn measure(kind: Measure, picked: &[&SelectedAtom], structure: Option<&Structure>) -> String {
  let allowed = kind.atoms();
  if !allowed.contains(&picked.len()) {
    let n = picked.len();
    return if n < *allowed.start() {
      format!("{}: select at least {} atoms ({n} selected).", kind.label(), allowed.start())
    } else {
      format!("{}: select at most {} atoms ({n} selected).", kind.label(), allowed.end())
    };
  }
  let p: Vec<[f64; 3]> = picked.iter().map(|a| a.cart_pos).collect();
  let n = p.len();
  let name = |ids: &[usize]| ids.iter().map(|&i| pick_label(i)).collect::<Vec<_>>().join("-");
  let mut out = selection_list(picked, structure);
  match kind {
    Measure::Distance => {
      out.push_str("Distances:\n");
      out.push_str(&rows((1..n).map(|i| {
        let mut line = format!("{:<8} {:.4} Å", name(&[i - 1, i]), geometry::calculate_distance(p[i - 1], p[i]));
        if let Some(s) = shortest_periodic(p[i - 1], p[i], &pick_label(i), structure) {
          line.push_str(&format!("   shortest periodic: {s}"));
        }
        line
      })));
    }
    Measure::Angle => {
      let angle = |i: usize, j: usize, k: usize| {
        format!("{:<10} {:.2}°", name(&[i, j, k]), geometry::calculate_angle(p[i], p[j], p[k]))
      };
      if n == 3 {
        // Each atom in turn at the vertex, whichever was picked second.
        out.push_str("Angles (the middle letter is the vertex):\n");
        out.push_str(&rows([angle(1, 0, 2), angle(0, 1, 2), angle(0, 2, 1)].into_iter()));
      } else {
        out.push_str("Angles along the picking order (the middle letter is the vertex):\n");
        out.push_str(&rows((2..n).map(|i| angle(i - 2, i - 1, i))));
      }
    }
    Measure::Dihedral => {
      out.push_str("Dihedral angles along the picking order:\n");
      out.push_str(&rows((3..n).map(|i| {
        let d = geometry::calculate_dihedral(p[i - 3], p[i - 2], p[i - 1], p[i]);
        format!("{:<12} {d:.2}°", name(&[i - 3, i - 2, i - 1, i]))
      })));
    }
    Measure::Pairs => {
      let mut pairs: Vec<(usize, usize, f64)> = (0..n)
        .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
        .map(|(i, j)| (i, j, geometry::calculate_distance(p[i], p[j])))
        .collect();
      pairs.sort_by(|a, b| a.2.total_cmp(&b.2));
      out.push_str(&format!("All {} pairs, shortest first:\n", pairs.len()));
      // All of them, however many: that is what was asked for.
      for (i, j, d) in pairs {
        out.push_str(&format!("  {:<8} {d:.4} Å\n", name(&[i, j])));
      }
    }
    Measure::Centroid => out.push_str(&centroid_lines(&p, structure, true)),
    Measure::Plane => out.push_str(&plane_lines(&p, true)),
  }
  out.trim_end().to_string()
}

/// The atoms picked, with their letters.
fn selection_list(picked: &[&SelectedAtom], structure: Option<&Structure>) -> String {
  let lines = picked.iter().enumerate().map(|(i, atom)| {
    // A ghost copy sits one lattice vector away from the stored atom.
    let is_image = structure
      .and_then(|s| s.atoms.get(atom.original_index))
      .is_some_and(|a| geometry::calculate_distance(a.position, atom.cart_pos) > 1e-6);
    format!(
      "{:<2} {:<3} #{}{}",
      pick_label(i),
      atom.element,
      atom.original_index,
      if is_image { "  (periodic image)" } else { "" }
    )
  });
  format!("Selection (in pick order):\n{}\n", rows(lines))
}

/// Indented lines, cut after `MAX_ROWS` with a count of the rest.
fn rows(lines: impl ExactSizeIterator<Item = String>) -> String {
  let n = lines.len();
  let mut out: String = lines.take(MAX_ROWS).map(|l| format!("  {l}\n")).collect();
  if n > MAX_ROWS {
    out.push_str(&format!("  … and {} more\n", n - MAX_ROWS));
  }
  out
}

/// The distance from `a` to the image of `b` nearest to it, when that is not
/// the copy at `b`.
fn shortest_periodic(a: [f64; 3], b: [f64; 3], label: &str, structure: Option<&Structure>) -> Option<String> {
  let lattice = &structure.filter(|s| s.is_periodic)?.lattice;
  let (image, shift) = geometry::closer_periodic_image(a, b, lattice)?;
  Some(format!(
    "{:.4} Å  ({label} translated by [{} {} {}] cells)",
    geometry::calculate_distance(a, image),
    shift[0],
    shift[1],
    shift[2]
  ))
}

fn centroid_lines(p: &[[f64; 3]], structure: Option<&Structure>, each: bool) -> String {
  let Some(c) = geometry::centroid(p) else { return String::new() };
  let mut out = format!("Centroid:  ({:.4}, {:.4}, {:.4}) Å\n", c[0], c[1], c[2]);
  let frac = structure
    .filter(|s| s.is_periodic)
    .and_then(|s| crate::utils::linalg::cart_to_frac(c, s.lattice));
  if let Some(f) = frac {
    out.push_str(&format!("           ({:.4}, {:.4}, {:.4}) fractional\n", f[0], f[1], f[2]));
  }
  if each {
    out.push_str("Distances from the centroid:\n");
    out.push_str(&rows(
      p.iter().enumerate().map(|(i, &x)| format!("{:<4} {:.4} Å", pick_label(i), geometry::calculate_distance(x, c))),
    ));
  }
  out
}

fn plane_lines(p: &[[f64; 3]], each: bool) -> String {
  let Some(fit) = geometry::fit_plane(p) else {
    return "Plane:     none, the atoms are on one line".to_string();
  };
  let n = fit.normal;
  let mut out = format!("Plane:     normal ({:.4}, {:.4}, {:.4}), RMSD {:.4} Å", n[0], n[1], n[2], fit.rmsd);
  if p.len() > 3 {
    let far = fit.deviations.iter().enumerate().max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
    if let Some((i, d)) = far {
      out.push_str(&format!("\n           farthest from it: {} at {d:+.4} Å", pick_label(i)));
    }
  }
  if each && p.len() > 3 {
    out.push_str("\nDistances from the plane (+ along the normal):\n");
    out.push_str(&rows(fit.deviations.iter().enumerate().map(|(i, d)| format!("{:<4} {d:+.4} Å", pick_label(i)))));
  }
  out
}


// ─── Polyhedra ───────────────────────────────────────────────────────────────

/// Composition of a polyhedron as a formula, e.g. "TiO6" (centre first).
fn polyhedron_formula(poly: &Polyhedron, atoms: &[RenderAtom]) -> String {
  let mut counts: Vec<(String, usize)> = Vec::new();
  for &i in &poly.neighbor_indices {
    let el = &atoms[i].element;
    match counts.iter_mut().find(|(e, _)| e == el) {
      Some((_, n)) => *n += 1,
      None => counts.push((el.clone(), 1)),
    }
  }
  counts.sort();
  let tail: String = counts
    .iter()
    .map(|(e, n)| if *n == 1 { e.clone() } else { format!("{e}{n}") })
    .collect();
  format!("{}{}", atoms[poly.center_idx].element, tail)
}

/// Metrics block for one polyhedron (shown when its centre atom is picked).
pub fn polyhedron_report(poly: &Polyhedron, atoms: &[RenderAtom]) -> String {
  let m = poly.metrics(atoms);
  let centre = &atoms[poly.center_idx];
  let ligand = {
    let mut els: Vec<&str> = poly
      .neighbor_indices
      .iter()
      .map(|&i| atoms[i].element.as_str())
      .collect();
    els.sort();
    els.dedup();
    if els.len() == 1 { els[0].to_string() } else { "X".to_string() }
  };

  let mut out = String::new();
  out.push_str(&format!(
    "Polyhedron {}  (centre {} #{})\n",
    polyhedron_formula(poly, atoms),
    centre.element,
    centre.original_index
  ));
  out.push_str(&format!("  Coordination number    {}\n", poly.coordination_number));
  out.push_str(&format!(
    "  Mean {}–{} distance    {:.3} Å  (range {:.3}–{:.3})\n",
    centre.element, ligand, m.mean_bond_length, m.bond_length_range.0, m.bond_length_range.1
  ));
  out.push_str(&format!("  Baur distortion Δ      {:.4}\n", m.baur_distortion));
  match m.quadratic_elongation {
    Some(l) => out.push_str(&format!("  Quadratic elongation   {:.4}\n", l)),
    None => out.push_str("  Quadratic elongation   n/a (no reference polyhedron for this CN)\n"),
  }
  match m.bond_angle_variance {
    Some(v) => out.push_str(&format!("  Bond-angle variance    {:.2} deg²\n", v)),
    None => out.push_str("  Bond-angle variance    n/a (no reference polyhedron for this CN)\n"),
  }
  out.push_str(&format!("  Volume                 {:.3} Å³", m.volume));
  out
}

/// Summary of every polyhedron in the cell: per formula, how many, their mean
/// metrics, and how they link to each other. None if polyhedra are not shown.
pub fn polyhedra_summary(tab: &TabState, atoms: &[RenderAtom]) -> Option<String> {
  let settings = tab.style.polyhedra_settings.as_ref().filter(|s| s.show_polyhedra)?;
  let polys = polyhedra::build_for_tab(atoms, tab)?;
  // One representative per physical polyhedron: the ones centred in the cell,
  // not their periodic images.
  let base: Vec<&Polyhedron> = polys
    .iter()
    .filter(|p| !atoms[p.center_idx].is_ghost && !atoms[p.center_idx].is_coord_only)
    .collect();
  if base.is_empty() {
    return Some("No polyhedra found with the current elements and bond range.".to_string());
  }

  // Group by formula.
  let mut groups: Vec<(String, Vec<&Polyhedron>)> = Vec::new();
  for p in &base {
    let f = polyhedron_formula(p, atoms);
    match groups.iter_mut().find(|(g, _)| *g == f) {
      Some((_, v)) => v.push(p),
      None => groups.push((f, vec![p])),
    }
  }
  groups.sort_by(|a, b| a.0.cmp(&b.0));

  let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len().max(1) as f64;
  let mut out = String::from("Polyhedra summary\n");
  out.push_str(&format!(
    "{:<10} {:>3} {:>4} {:>9} {:>8} {:>8} {:>9} {:>9}\n",
    "Polyhedron", "N", "CN", "⟨d⟩ (Å)", "Δ", "⟨λ⟩", "σ² (deg²)", "V (Å³)"
  ));
  let na = "—".to_string();
  for (f, ps) in &groups {
    let ms: Vec<_> = ps.iter().map(|p| p.metrics(atoms)).collect();
    let opt_mean = |sel: &dyn Fn(&polyhedra::PolyhedronMetrics) -> Option<f64>| {
      let v: Vec<f64> = ms.iter().filter_map(sel).collect();
      if v.is_empty() { na.clone() } else { format!("{:.3}", mean(&v)) }
    };
    out.push_str(&format!(
      "{:<10} {:>3} {:>4} {:>9.3} {:>8.4} {:>8} {:>9} {:>9.3}\n",
      f,
      ps.len(),
      ps[0].coordination_number,
      mean(&ms.iter().map(|m| m.mean_bond_length).collect::<Vec<_>>()),
      mean(&ms.iter().map(|m| m.baur_distortion).collect::<Vec<_>>()),
      opt_mean(&|m| m.quadratic_elongation),
      opt_mean(&|m| m.bond_angle_variance),
      mean(&ms.iter().map(|m| m.volume).collect::<Vec<_>>()),
    ));
  }

  out.push_str("\nLinkage (other polyhedra sharing 1 / 2 / 3+ vertices; mean per polyhedron)\n");
  // Asked of the structure's periodic images, not the scene: the scene only
  // holds images near the cell, so polyhedra on a cell face would miss neighbours.
  let images = tab
    .structure
    .as_ref()
    .map(polyhedra::periodic_atoms)
    .unwrap_or_default();
  let ctx = polyhedra::ConnectivityContext::new(
    &images,
    &tab.bond_table(),
    settings.min_coordination,
    settings.max_bond_dist,
  );
  for (f, ps) in &groups {
    let conns: Vec<polyhedra::Connectivity> = ps
      .iter()
      .map(|p| {
        let verts: Vec<[f64; 3]> = p.neighbor_indices.iter().map(|&i| atoms[i].cart_pos).collect();
        ctx.of(atoms[p.center_idx].cart_pos, &verts, &settings.enabled_elements)
      })
      .collect();
    let avg = |sel: &dyn Fn(&polyhedra::Connectivity) -> usize| {
      conns.iter().map(|c| sel(c) as f64).sum::<f64>() / conns.len().max(1) as f64
    };
    out.push_str(&format!(
      "  {:<10} corner {:.1}   edge {:.1}   face {:.1}\n",
      f,
      avg(&|c| c.corner),
      avg(&|c| c.edge),
      avg(&|c| c.face)
    ));
  }
  out.push_str(
    "\nΔ: Baur (1974).  ⟨λ⟩, σ²: Robinson et al. (1971); — where no reference polyhedron exists.",
  );
  Some(out)
}


#[cfg(test)]
mod measure_tests {
  use super::*;
  use crate::model::Atom;

  fn picks(points: &[[f64; 3]]) -> Vec<SelectedAtom> {
    points
      .iter()
      .enumerate()
      .map(|(i, &p)| SelectedAtom { unique_id: i, original_index: i, cart_pos: p, element: "O".into(), seq: i as u64 })
      .collect()
  }

  fn report(kind: Option<Measure>, points: &[[f64; 3]], structure: Option<&Structure>) -> String {
    let sel = picks(points);
    let refs: Vec<&SelectedAtom> = sel.iter().collect();
    match kind {
      Some(k) => measure(k, &refs, structure),
      None => measurement_report(&refs, structure),
    }
  }

  const SQUARE: [[f64; 3]; 5] =
    [[0.0, 0.0, 1.0], [2.0, 0.0, 1.0], [2.0, 2.0, 1.0], [0.0, 2.0, 1.0], [1.0, 1.0, 1.0]];

  #[test]
  fn letters_go_on_after_z() {
    let names: Vec<String> = [0, 25, 26, 27, 51, 52, 701, 702].map(pick_label).to_vec();
    assert_eq!(names, ["A", "Z", "AA", "AB", "AZ", "BA", "ZZ", "AAA"]);
  }

  #[test]
  fn five_atoms_give_centroid_distances_and_plane() {
    let r = report(None, &SQUARE, None);
    assert!(r.contains("Centroid:  (1.0000, 1.0000, 1.0000) Å"), "{r}");
    assert!(r.contains("A–C    2.8284 Å"), "{r}");
    assert!(r.contains("normal (0.0000, 0.0000, 1.0000), RMSD 0.0000 Å"), "{r}");
    assert!(!r.contains("fractional"), "a molecule has no fractional coordinates: {r}");
  }

  #[test]
  fn the_centroid_is_also_fractional_in_a_crystal() {
    let s = Structure {
      lattice: [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]],
      atoms: SQUARE
        .iter()
        .enumerate()
        .map(|(i, &p)| Atom { element: "O".into(), position: p, original_index: i, oxidation: None, occupancy: 1.0, magmom: None })
        .collect(),
      formula: String::new(),
      is_periodic: true,
    };
    assert!(report(None, &SQUARE, Some(&s)).contains("(0.2500, 0.2500, 0.2500) fractional"));
    // A to B is 2 Å either way round; a pair 3 Å apart is 1 Å through the boundary.
    let r = report(Some(Measure::Distance), &[[0.0; 3], [3.0, 0.0, 0.0], [3.0, 1.0, 0.0]], Some(&s));
    assert!(r.contains("A-B      3.0000 Å   shortest periodic: 1.0000 Å"), "{r}");
    assert!(r.contains("B-C      1.0000 Å\n") || r.ends_with("B-C      1.0000 Å"), "{r}");
  }

  #[test]
  fn the_angle_button_gives_every_vertex_of_a_triangle() {
    // Right angle at A, which the picking order would not report.
    let r = report(Some(Measure::Angle), &[[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], None);
    assert!(r.contains("B-A-C      90.00°") && r.contains("A-B-C      45.00°") && r.contains("A-C-B      45.00°"), "{r}");
  }

  #[test]
  fn the_plane_button_lists_deviations() {
    let mut p = SQUARE;
    p[4][2] = 1.5;
    let r = report(Some(Measure::Plane), &p, None);
    // The apex is 0.4 Å above the mean height, the corners 0.1 Å below.
    assert!(r.contains("farthest from it: E at +0.4000 Å") && r.contains("A    -0.1000 Å"), "{r}");
    assert!(r.contains("RMSD 0.2000 Å"), "{r}");
  }

  #[test]
  fn atoms_on_a_line_have_no_plane() {
    let line: Vec<[f64; 3]> = (0..6).map(|i| [i as f64, 2.0 * i as f64, 0.5]).collect();
    assert!(report(None, &line, None).contains("on one line"));
    assert!(report(Some(Measure::Plane), &[[1.0; 3]; 4], None).contains("on one line"));
  }

  #[test]
  fn too_few_or_too_many_atoms_are_told_so() {
    assert!(report(Some(Measure::Dihedral), &SQUARE[..3], None).contains("at least 4 atoms (3 selected)"));
    let many: Vec<[f64; 3]> = (0..MAX_PAIR_ATOMS + 1).map(|i| [i as f64, 0.0, 0.0]).collect();
    assert!(report(Some(Measure::Pairs), &many, None).contains("at most 50 atoms"));
    // A long selection is cut short, not printed line by line.
    let r = report(None, &(0..5000).map(|i| [i as f64, (i % 7) as f64, 0.0]).collect::<Vec<_>>(), None);
    assert!(r.lines().count() < 80 && r.contains("… and 4970 more"), "{}", r.lines().count());
  }

  #[test]
  fn the_plane_fit_recovers_a_tilted_plane() {
    // Points of x + 2y + 3z = 6, in no special order.
    let p: Vec<[f64; 3]> = [(0.0, 0.0), (1.0, 2.0), (-3.0, 1.0), (4.0, -1.0), (2.5, 2.5)]
      .map(|(x, y)| [x, y, (6.0 - x - 2.0 * y) / 3.0])
      .to_vec();
    let fit = geometry::fit_plane(&p).unwrap();
    let k = 14f64.sqrt();
    for (got, want) in fit.normal.iter().zip([1.0 / k, 2.0 / k, 3.0 / k]) {
      assert!((got - want).abs() < 1e-9, "{:?}", fit.normal);
    }
    assert!(fit.rmsd < 1e-12);
  }
}
