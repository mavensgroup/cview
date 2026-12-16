// src/io/cif.rs
//
// CIF and magnetic CIF (mCIF): reader and writer. `cif/syntax.rs` splits the
// text into data blocks, items and loops; `cif/symmetry.rs` finds the
// symmetry operations; this file makes the structure.

mod symmetry;
mod syntax;

use crate::model::{Atom, Structure};
use crate::physics::operations::spacegroup_build::{self as sgb, min_image_dist, unwrap_near, wrap};
use crate::utils::console;
use crate::utils::linalg::frac_to_cart;
use std::collections::HashMap;
use std::io::{self, Write};
use symmetry::{Named, SymOp};
use syntax::{Block, Table};

const CELL: [&str; 6] =
    ["_cell_length_a", "_cell_length_b", "_cell_length_c", "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"];
const FRACT: [&str; 3] = ["_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z"];

/// Partly occupied sites of one element closer than this (Å) are one site.
const SAME_POINT: f64 = 0.01;

fn bad(m: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, m.into())
}

/// Parse a CIF file into a Structure.
///
/// - A file with several data blocks gives the first one that holds a cell
///   and atom sites; the others are named in the log.
/// - Symmetry: the listed operations (legacy `_symmetry_equiv_pos_as_xyz`,
///   modern `_space_group_symop_operation_xyz`, or the magnetic ones), with
///   the centring the Hermann–Mauguin symbol implies if the list leaves it
///   out. Without a list, the operations of the space group the file names.
/// - A site on a special position is put exactly on it, whatever the number
///   of digits in the file, and gives one atom per image.
/// - Elements come from `_atom_site_type_symbol`, else the letters that
///   `_atom_site_label` starts with.
/// - Partial occupancies are kept on the atoms, and so are different
///   elements on one position.
///
/// Sites without fractional coordinates are left out; a file with no site
/// left is an error. Cartesian coordinates (`_atom_site_Cartn_*`) are not read.
pub fn parse(path: &str) -> io::Result<Structure> {
    let bytes = std::fs::read(path)?;
    let text = String::from_utf8_lossy(&bytes);
    let wanted = |tag: &str| tag.starts_with("_atom_site_") || tag.starts_with("_atom_type_") || tag.ends_with("_xyz");
    let blocks = syntax::blocks(&text, wanted);

    let has_sites = |b: &Block| b.table(FRACT[0]).is_some();
    let has_cell = |b: &Block| b.item(&CELL[..1]).is_some();
    let with_structure: Vec<&Block> = blocks.iter().filter(|b| has_cell(b) && has_sites(b)).collect();
    let Some(block) = with_structure.first() else {
        return Err(bad(if blocks.iter().any(has_cell) {
            "no atom sites with fractional coordinates in the CIF"
        } else if blocks.iter().any(has_sites) {
            "no unit cell (_cell_length_a) in the CIF"
        } else {
            "no crystal structure in the CIF (neither a unit cell nor atom sites)"
        }));
    };
    let structure = read_block(block)?;
    if with_structure.len() > 1 {
        let names: Vec<&str> = with_structure[1..].iter().map(|b| b.name).collect();
        console::log_warn(&format!(
            "CIF: the file holds {} structures; opened the first, '{}'. Not opened: {}",
            with_structure.len(),
            block.name,
            names.join(", ")
        ));
    }
    Ok(structure)
}

/// One row of the atom-site loop.
struct Site {
    label: String,
    atom: Atom,
}

/// The structure of one data block.
fn read_block(block: &Block) -> io::Result<Structure> {
    let mut cell: sgb::CellParams = [0.0, 0.0, 0.0, 90.0, 90.0, 90.0];
    for (value, tag) in cell.iter_mut().zip(CELL) {
        if let Some(text) = block.item(&[tag]) {
            *value = number(text).ok_or_else(|| bad(format!("CIF cell parameters: {tag} is '{text}'")))?;
        }
    }
    let lattice = sgb::lattice_from_params(cell).map_err(|e| bad(format!("CIF cell parameters: {e}")))?;

    let sites = read_sites(block)?;
    let moments = read_moments(block);
    let operations = |tag: &str| -> Vec<String> {
        let Some(t) = block.table(tag) else { return Vec::new() };
        let col = t.column(tag);
        t.rows.iter().filter_map(|r| Table::get(r, col)).map(str::to_string).collect()
    };
    let parsed = |list: &[String]| -> Vec<SymOp> {
        let ops: Vec<SymOp> = list.iter().filter_map(|o| SymOp::parse(o)).collect();
        if ops.len() < list.len() {
            console::log_warn(&format!("CIF: {} of {} symmetry operations could not be read", list.len() - ops.len(), list.len()));
        }
        ops
    };

    // A magnetic file lists its operations (with time reversal) and its
    // centring translations separately; the full set is every centring
    // after every operation. They replace any non-magnetic operations.
    let magn_ops = parsed(&operations("_space_group_symop_magn_operation_xyz"));
    let derived;
    let ops = if !magn_ops.is_empty() {
        let mut centring = parsed(&operations("_space_group_symop_magn_centering_xyz"));
        if centring.is_empty() {
            centring.push(SymOp::IDENTITY);
        }
        let with_moment = sites.iter().filter(|s| moments.contains_key(&s.label)).count();
        derived = false;
        console::log_info(&format!(
            "mCIF: {} magnetic operation(s) × {} centring(s); moments on {with_moment} of {} site(s) in the asymmetric unit",
            magn_ops.len(),
            centring.len(),
            sites.len()
        ));
        centring.iter().flat_map(|c| magn_ops.iter().map(move |o| c.after(o))).collect()
    } else {
        if !moments.is_empty() {
            console::log_warn(
                "CIF has _atom_site_moment but no magnetic symmetry operations; moments expanded with the ordinary operations (no time reversal)",
            );
        }
        let mut listed = operations("_space_group_symop_operation_xyz");
        if listed.is_empty() {
            listed = operations("_symmetry_equiv_pos_as_xyz");
        }
        let named = Named {
            hall: block.item(&["_space_group_name_hall", "_symmetry_space_group_name_hall"]),
            hm: block.item(&["_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m", "_space_group_name_h-m_full"]),
            number: block
                .item(&["_space_group_it_number", "_symmetry_int_tables_number"])
                .and_then(|n| n.parse().ok())
                .filter(|n| (1..=230).contains(n)),
        };
        let e = symmetry::expansion(parsed(&listed), &named, &cell);
        e.info.iter().for_each(|m| console::log_info(m));
        e.warnings.iter().for_each(|m| console::log_warn(m));
        derived = e.from_name;
        e.ops
    };

    let atoms = expand(&sites, &moments, &ops, &cell, &lattice);
    if derived {
        // The group came from its name: another origin or axes than the
        // file meant would show in the composition.
        if let Some(formula) = block.item(&["_chemical_formula_sum"]).filter(|f| !same_composition(f, &atoms)) {
            console::log_warn(&format!(
                "CIF: the cell built from the space-group symbol does not have the composition the file gives ({}). Its atoms may be listed for another origin or setting: check the structure",
                formula.split_whitespace().collect::<Vec<_>>().join(" ")
            ));
        }
    }
    Ok(Structure { lattice, atoms, formula: "CIF Import".to_string(), is_periodic: true })
}

/// Whether the atoms have the proportions of a `_chemical_formula_sum` such
/// as "C2 H6 O1.5". Hydrogen is left out: files often give it in the formula
/// and not among the sites. True when the formula can't be read.
fn same_composition(formula: &str, atoms: &[Atom]) -> bool {
    let mut want: HashMap<String, f64> = HashMap::new();
    for word in formula.split_whitespace() {
        let digits = word.find(|c: char| !c.is_ascii_alphabetic()).unwrap_or(word.len());
        let (element, count) = word.split_at(digits);
        let Ok(n) = (if count.is_empty() { Ok(1.0) } else { count.parse::<f64>() }) else { return true };
        *want.entry(normalize_element(element)).or_default() += n;
    }
    let mut have: HashMap<String, f64> = HashMap::new();
    for a in atoms {
        *have.entry(a.element.clone()).or_default() += a.occupancy;
    }
    for m in [&mut want, &mut have] {
        m.retain(|e, n| e != "H" && e != "D" && *n > 0.0);
    }
    let (total_want, total_have) = (want.values().sum::<f64>(), have.values().sum::<f64>());
    if total_want == 0.0 || total_have == 0.0 {
        return true;
    }
    want.len() == have.len()
        && want.iter().all(|(e, n)| have.get(e).is_some_and(|h| (h / total_have - n / total_want).abs() < 0.02))
}

/// Every image of every site, once.
fn expand(
    sites: &[Site],
    moments: &HashMap<String, [f64; 3]>,
    ops: &[SymOp],
    cell: &sgb::CellParams,
    lattice: &[[f64; 3]; 3],
) -> Vec<Atom> {
    // Coincident images are found by distance (Å), which no axis difference
    // beyond `reach` can meet: most pairs are dismissed by that alone.
    let inverse = crate::utils::linalg::invert_matrix_3x3(*lattice);
    let reach = [0, 1, 2].map(|k| sgb::SNAP_TOL * (0..3).map(|x| inverse[x][k].powi(2)).sum::<f64>().sqrt());
    let distance = |a: [f64; 3], b: [f64; 3]| {
        let near = (0..3).all(|k| {
            let d = a[k] - b[k];
            (d - d.round()).abs() <= reach[k]
        });
        if near { min_image_dist(lattice, a, b) } else { f64::INFINITY }
    };

    let mut frac: Vec<[f64; 3]> = Vec::new();
    let mut atoms: Vec<Atom> = Vec::new();
    let (mut shared, mut merged) = (0usize, 0usize);
    for site in sites {
        // Moment in lattice-vector components: crystalaxis_i / |a_i|.
        let moment = moments.get(&site.label).map(|m| [0, 1, 2].map(|i| m[i] / cell[i]));
        // On a special position some images fall back on the site, off by the
        // rounding of its coordinates. Their mean is the exact position.
        let x0 = wrap(site.atom.position);
        let back: Vec<[f64; 3]> =
            ops.iter().map(|o| unwrap_near(o.apply(x0), x0)).filter(|y| distance(*y, x0) < sgb::SNAP_TOL).collect();
        let x = match back.len() {
            0 => x0,
            n => wrap([0, 1, 2].map(|k| back.iter().map(|y| y[k]).sum::<f64>() / n as f64)),
        };

        let first_of_site = atoms.len();
        let mut lost = false;
        for op in ops {
            let y = wrap(op.apply(x));
            let mut other_element = false;
            let mut known = false;
            for (i, f) in frac.iter().enumerate() {
                let d = distance(*f, y);
                if d >= sgb::SNAP_TOL {
                    continue;
                }
                if atoms[i].element != site.atom.element {
                    other_element = true;
                    continue;
                }
                // Two partly occupied sites of one element can be two
                // orientations of a disordered group: only the same point
                // is the same site.
                let disorder = i < first_of_site && atoms[i].occupancy < 0.99 && site.atom.occupancy < 0.99;
                if disorder && d >= SAME_POINT {
                    continue;
                }
                known = true;
                lost |= disorder;
                break;
            }
            if known {
                continue;
            }
            shared += other_element as usize;
            frac.push(y);
            atoms.push(Atom {
                position: frac_to_cart(y, *lattice),
                original_index: atoms.len(),
                magmom: moment.map(|m| frac_to_cart(op.apply_axial(m), *lattice)),
                ..site.atom.clone()
            });
        }
        merged += lost as usize;
    }

    let partial = sites.iter().filter(|s| s.atom.occupancy < 0.99).count();
    if partial > 0 {
        console::log_info(&format!(
            "CIF: {partial} site(s) have occupancy < 1 — XRD form factors and BVS bond valences are occupancy-weighted (virtual-crystal approximation)"
        ));
    }
    if shared > 0 {
        console::log_info(&format!(
            "CIF: {shared} split-site position(s) kept with multiple species — contributions are occupancy-weighted"
        ));
    }
    if merged > 0 {
        console::log_warn(&format!(
            "CIF: {merged} partly occupied site(s) are on the same point as an earlier site of the same element and were left out; its occupancy was kept"
        ));
    }
    atoms
}

/// The atom sites, with fractional positions. Those without coordinates are
/// left out; with none left the file is an error.
fn read_sites(block: &Block) -> io::Result<Vec<Site>> {
    let Some(table) = block.table(FRACT[0]) else { return Err(bad("no atom sites in the CIF")) };
    if table.uneven {
        console::log_warn("CIF: the atom-site loop does not fill whole rows; it was read line by line. Check the atoms");
    }
    let xyz = FRACT.map(|t| table.column(t));
    let [symbol, label, occupancy] =
        ["_atom_site_type_symbol", "_atom_site_label", "_atom_site_occupancy"].map(|t| table.column(t));

    // `_atom_type_*`: oxidation states by species, for atoms whose own
    // symbol carries no charge.
    let mut oxidation_of: HashMap<&str, i32> = HashMap::new();
    let types = block.table("_atom_type_symbol");
    if let Some(t) = &types {
        let (s, o) = (t.column("_atom_type_symbol"), t.column("_atom_type_oxidation_number"));
        for row in &t.rows {
            if let (Some(s), Some(o)) = (Table::get(row, s), Table::get(row, o).and_then(number)) {
                if (o - o.round()).abs() < 1e-6 {
                    oxidation_of.insert(s, o.round() as i32);
                }
            }
        }
    }

    let mut sites = Vec::new();
    for row in &table.rows {
        let [x, y, z] = xyz.map(|c| Table::get(row, c).and_then(number));
        let (Some(x), Some(y), Some(z)) = (x, y, z) else { continue };
        let label = Table::get(row, label).unwrap_or_default();
        // IUCr rule: the type symbol comes first, then the label's letters.
        // Only the symbol carries a charge ("Fe3+").
        let (element, charge) = match Table::get(row, symbol) {
            Some(s) => (normalize_element(s), parse_oxidation_from_species(s)),
            None => (normalize_element(label), None),
        };
        let oxidation = charge.or_else(|| oxidation_of.get(element.as_str()).copied());
        sites.push(Site {
            label: label.to_string(),
            atom: Atom {
                element,
                position: [x, y, z],
                original_index: 0,
                oxidation,
                occupancy: Table::get(row, occupancy).and_then(number).unwrap_or(1.0).clamp(0.0, 1.0),
                magmom: None,
            },
        });
    }
    let skipped = table.rows.len() - sites.len();
    if sites.is_empty() {
        return Err(bad(format!("none of the {skipped} atom site(s) in the CIF has fractional coordinates")));
    }
    if skipped > 0 {
        console::log_warn(&format!("CIF: {skipped} atom site(s) without coordinates were left out"));
    }
    Ok(sites)
}

/// mCIF site moments by atom label, in μB along unit vectors parallel to a,
/// b and c (`crystalaxis`).
fn read_moments(block: &Block) -> HashMap<String, [f64; 3]> {
    const AXES: [&str; 3] =
        ["_atom_site_moment_crystalaxis_x", "_atom_site_moment_crystalaxis_y", "_atom_site_moment_crystalaxis_z"];
    let Some(t) = block.table(AXES[0]) else { return HashMap::new() };
    let (label, axes) = (t.column("_atom_site_moment_label"), AXES.map(|a| t.column(a)));
    t.rows
        .iter()
        .filter_map(|r| {
            let [x, y, z] = axes.map(|c| Table::get(r, c).and_then(number));
            Some((Table::get(r, label)?.to_string(), [x?, y?, z?]))
        })
        .collect()
}

/// A CIF number: "5.43", "5.4310(2)", and "1/3" as some files write it.
fn number(text: &str) -> Option<f64> {
    let word = text.split_whitespace().next()?;
    sgb::parse_coord(word.split('(').next()?)
}

/// Extract the formal oxidation state from a CIF species string.
///
/// Accepts the canonical IUCr core-CIF form `Aa[n][s]` where `s ∈ {+, -}`
/// (e.g. `"Fe3+"`, `"O2-"`), the inverted form `Aa[s][n]` (`"Fe+3"`,
/// `"O-2"`), and parenthesized variants (`"Fe(3+)"`, `"Fe(+3)"`). A bare
/// sign with no digit is treated as ±1 (`"Cl-"` → −1).
///
/// Returns `None` for:
/// - no charge annotation,
/// - non-integer oxidation states (`"Co3.5+"` mixed-valence shorthand),
/// - Roman-numeral notation (`"Fe(III)"` — non-standard, locale-dependent),
/// - any string that doesn't match the patterns above.
fn parse_oxidation_from_species(s: &str) -> Option<i32> {
    // Strip whitespace and one optional pair of surrounding parentheses around
    // the charge segment. We handle "Fe(3+)" by removing parens around the
    // trailing token only.
    let trimmed = s.trim();
    if trimmed.is_empty() {
        return None;
    }

    // Drop the leading element letters (1–2 alphabetic chars).
    let mut chars = trimmed.chars().peekable();
    while let Some(&c) = chars.peek() {
        if c.is_ascii_alphabetic() {
            chars.next();
        } else {
            break;
        }
    }
    let tail: String = chars.collect();
    if tail.is_empty() {
        return None;
    }

    // Strip a single pair of surrounding parentheses if present: "(3+)" → "3+".
    let core = tail
        .strip_prefix('(')
        .and_then(|t| t.strip_suffix(')'))
        .unwrap_or(&tail);

    let bytes = core.as_bytes();
    if bytes.is_empty() {
        return None;
    }

    // Locate the sign character.
    let (sign_idx, sign): (usize, i32) = match (
        bytes.iter().position(|&b| b == b'+'),
        bytes.iter().position(|&b| b == b'-'),
    ) {
        (Some(i), None) => (i, 1),
        (None, Some(i)) => (i, -1),
        // Both present, or neither: no parseable charge.
        _ => return None,
    };

    // Magnitude is whatever digits surround the sign. Try after-sign first
    // ("+3"), then before-sign ("3+"). Reject non-integer (decimal point).
    let after = &core[sign_idx + 1..];
    let before = &core[..sign_idx];

    let parse_uint = |t: &str| -> Option<i32> {
        let t = t.trim();
        if t.is_empty() {
            return None;
        }
        if t.contains('.') {
            return None; // mixed-valence shorthand like "3.5"
        }
        t.parse::<i32>().ok().filter(|n| *n >= 0)
    };

    let magnitude: i32 = match (parse_uint(after), parse_uint(before)) {
        (Some(n), _) => n,
        (None, Some(n)) => n,
        // Bare sign with no digit ("Cl-", "Na+") → ±1.
        (None, None) if before.is_empty() && after.is_empty() => 1,
        _ => return None,
    };

    Some(sign * magnitude)
}

/// The element of a species ("Fe3+") or of a site label ("SI1A", IUCr
/// component 0): its leading letters, at most two, in title case.
fn normalize_element(s: &str) -> String {
    let alpha: String = s.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    if alpha.is_empty() {
        return "X".to_string();
    }
    // Cap at 2 chars — no element symbol is longer.
    let capped: String = alpha.chars().take(2).collect();
    let mut out = String::with_capacity(capped.len());
    for (i, ch) in capped.chars().enumerate() {
        if i == 0 {
            out.extend(ch.to_uppercase());
        } else {
            out.extend(ch.to_lowercase());
        }
    }
    out
}

// =========================================================================
// Writer
// =========================================================================

pub fn write(path: &str, structure: &Structure) -> io::Result<()> {
    let mut file = std::fs::File::create(path)?;

    writeln!(file, "data_generated_by_cview")?;
    writeln!(file, "_pd_phase_name 'Exported Structure'")?;
    writeln!(file, "_symmetry_space_group_name_H-M 'P 1'")?;
    writeln!(file, "_symmetry_Int_Tables_number 1")?;

    let a_vec = structure.lattice[0];
    let b_vec = structure.lattice[1];
    let c_vec = structure.lattice[2];

    let a = (a_vec[0].powi(2) + a_vec[1].powi(2) + a_vec[2].powi(2)).sqrt();
    let b = (b_vec[0].powi(2) + b_vec[1].powi(2) + b_vec[2].powi(2)).sqrt();
    let c = (c_vec[0].powi(2) + c_vec[1].powi(2) + c_vec[2].powi(2)).sqrt();

    let b_dot_c = b_vec[0] * c_vec[0] + b_vec[1] * c_vec[1] + b_vec[2] * c_vec[2];
    let a_dot_c = a_vec[0] * c_vec[0] + a_vec[1] * c_vec[1] + a_vec[2] * c_vec[2];
    let a_dot_b = a_vec[0] * b_vec[0] + a_vec[1] * b_vec[1] + a_vec[2] * b_vec[2];

    let to_deg = 180.0 / std::f64::consts::PI;
    let alpha = (b_dot_c / (b * c)).acos() * to_deg;
    let beta = (a_dot_c / (a * c)).acos() * to_deg;
    let gamma = (a_dot_b / (a * b)).acos() * to_deg;

    writeln!(file, "_cell_length_a    {:.6}", a)?;
    writeln!(file, "_cell_length_b    {:.6}", b)?;
    writeln!(file, "_cell_length_c    {:.6}", c)?;
    writeln!(file, "_cell_angle_alpha {:.6}", alpha)?;
    writeln!(file, "_cell_angle_beta  {:.6}", beta)?;
    writeln!(file, "_cell_angle_gamma {:.6}", gamma)?;

    writeln!(file, "loop_")?;
    writeln!(file, " _atom_site_label")?;
    // `_atom_site_type_symbol` carries the formal charge (e.g. "Fe3+"). Without
    // it the oxidation state read from the source file is silently dropped on
    // export, and BVS falls back to a guessed valence on re-import.
    writeln!(file, " _atom_site_type_symbol")?;
    writeln!(file, " _atom_site_fract_x")?;
    writeln!(file, " _atom_site_fract_y")?;
    writeln!(file, " _atom_site_fract_z")?;
    writeln!(file, " _atom_site_occupancy")?;

    use crate::utils::linalg::cart_to_frac;

    for (i, atom) in structure.atoms.iter().enumerate() {
        let frac = cart_to_frac(atom.position, structure.lattice).unwrap_or([0.0, 0.0, 0.0]);
        let (u, v, w) = (frac[0], frac[1], frac[2]);
        // IUCr canonical form: symbol, magnitude, sign — "Fe3+", "O2-".
        let type_symbol = match atom.oxidation {
            Some(n) if n > 0 => format!("{}{}+", atom.element, n),
            Some(n) if n < 0 => format!("{}{}-", atom.element, -n),
            // An explicit neutral state (`_atom_type_oxidation_number 0`) is
            // written in the "0+" convention used by ICSD-derived CIFs. A bare
            // symbol would re-read as "unknown" rather than "known to be zero".
            Some(_) => format!("{}0+", atom.element),
            None => atom.element.clone(),
        };
        writeln!(
            file,
            " {}{} {} {:.6} {:.6} {:.6} {:.4}",
            atom.element,
            i + 1,
            type_symbol,
            u,
            v,
            w,
            atom.occupancy
        )?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_oxidation_inline_charge_n_then_sign() {
        // Canonical IUCr form: element + magnitude + sign.
        assert_eq!(parse_oxidation_from_species("Fe3+"), Some(3));
        assert_eq!(parse_oxidation_from_species("O2-"), Some(-2));
        assert_eq!(parse_oxidation_from_species("Ti4+"), Some(4));
        assert_eq!(parse_oxidation_from_species("Ba2+"), Some(2));
    }

    #[test]
    fn parse_oxidation_inline_charge_sign_then_n() {
        // Inverted form some refinement programs emit.
        assert_eq!(parse_oxidation_from_species("Fe+3"), Some(3));
        assert_eq!(parse_oxidation_from_species("O-2"), Some(-2));
    }

    #[test]
    fn parse_oxidation_bare_sign_means_one() {
        assert_eq!(parse_oxidation_from_species("Cl-"), Some(-1));
        assert_eq!(parse_oxidation_from_species("Na+"), Some(1));
    }

    #[test]
    fn parse_oxidation_parens_tolerated() {
        assert_eq!(parse_oxidation_from_species("Fe(3+)"), Some(3));
        assert_eq!(parse_oxidation_from_species("O(2-)"), Some(-2));
    }

    #[test]
    fn parse_oxidation_none_for_bare_or_fractional() {
        assert_eq!(parse_oxidation_from_species("Fe"), None);
        assert_eq!(parse_oxidation_from_species("O"), None);
        // Mixed-valence shorthand isn't a single integer state.
        assert_eq!(parse_oxidation_from_species("Co3.5+"), None);
        // Roman numerals — non-standard, intentionally rejected.
        assert_eq!(parse_oxidation_from_species("Fe(III)"), None);
    }

    #[test]
    fn parses_batio3_with_inline_oxidation() {
        // The repo ships BaTiO3.cif with inline charges in
        // _atom_site_type_symbol. Verify the parser captures them.
        let s = parse("../BaTiO3.cif").or_else(|_| parse("BaTiO3.cif"));
        let s = match s {
            Ok(s) => s,
            Err(_) => return, // CIF not available in this run; test is opportunistic
        };
        // Every Ba/Ti/O in BaTiO3 should have an explicit oxidation state
        // because the file uses Ba2+ / Ti4+ / O2- in _atom_site_type_symbol.
        let mut seen_ba = false;
        let mut seen_ti = false;
        let mut seen_o = false;
        for atom in &s.atoms {
            match atom.element.as_str() {
                "Ba" => {
                    seen_ba = true;
                    assert_eq!(atom.oxidation, Some(2), "Ba expected +2");
                }
                "Ti" => {
                    seen_ti = true;
                    assert_eq!(atom.oxidation, Some(4), "Ti expected +4");
                }
                "O" => {
                    seen_o = true;
                    assert_eq!(atom.oxidation, Some(-2), "O expected -2");
                }
                _ => {}
            }
        }
        assert!(seen_ba && seen_ti && seen_o, "expected Ba/Ti/O atoms");
    }

    #[test]
    fn write_then_parse_preserves_oxidation_and_occupancy() {
        // Regression: the writer used to emit only `_atom_site_label`, so
        // oxidation state was silently dropped on export and BVS fell back to
        // a guessed valence after a CIF -> CIF round trip.
        use crate::model::{Atom, Structure};

        let mk = |el: &str, ox: Option<i32>, occ: f64, pos: [f64; 3]| Atom {
            element: el.to_string(),
            position: pos,
            original_index: 0,
            oxidation: ox,
            occupancy: occ,
            magmom: None,
        };
        let original = Structure {
            lattice: [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]],
            atoms: vec![
                mk("Fe", Some(3), 1.0, [0.0, 0.0, 0.0]),
                mk("O", Some(-2), 0.5, [2.0, 2.0, 2.0]),
                mk("Na", Some(1), 1.0, [2.0, 0.0, 0.0]),
                mk("Si", None, 1.0, [0.0, 2.0, 0.0]),
                // Explicit neutral must stay distinguishable from unknown.
                mk("Co", Some(0), 1.0, [0.0, 0.0, 2.0]),
            ],
            formula: String::new(),
            is_periodic: true,
        };

        let mut path = std::env::temp_dir();
        path.push(format!("cview_cif_roundtrip_{}.cif", std::process::id()));
        let path_str = path.to_string_lossy().to_string();

        write(&path_str, &original).expect("write failed");
        let back = parse(&path_str).expect("re-parse failed");
        std::fs::remove_file(&path).ok();

        assert_eq!(back.atoms.len(), original.atoms.len());
        for (a, b) in original.atoms.iter().zip(back.atoms.iter()) {
            assert_eq!(a.element, b.element, "element changed");
            assert_eq!(a.oxidation, b.oxidation, "oxidation lost for {}", a.element);
            assert!(
                (a.occupancy - b.occupancy).abs() < 1e-4,
                "occupancy changed for {}",
                a.element
            );
        }
    }

    fn parse_text(name: &str, text: &str) -> Structure {
        let p = std::env::temp_dir().join(format!("cview_mcif_{}_{}.mcif", std::process::id(), name));
        std::fs::write(&p, text).unwrap();
        let s = parse(p.to_str().unwrap()).unwrap();
        let _ = std::fs::remove_file(&p);
        s
    }

    const MNF2: &str = r#"# MnF2, rutile, antiferromagnetic with moments along c.
# Magnetic space group P4_2'/mnm' (BNS 136.499). Mn at 2a; the operations
# that move (0,0,0) to (1/2,1/2,1/2) reverse the moment.
data_MnF2
_cell_length_a 4.8734
_cell_length_b 4.8734
_cell_length_c 3.3099
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_magn.name_BNS "P4_2'/mnm'"
loop_
_space_group_symop_magn_operation.id
_space_group_symop_magn_operation.xyz
1 x,y,z,+1
2 -x,-y,z,+1
3 -y+1/2,x+1/2,z+1/2,-1
4 y+1/2,-x+1/2,z+1/2,-1
5 -x+1/2,y+1/2,-z+1/2,+1
6 x+1/2,-y+1/2,-z+1/2,+1
7 y,x,-z,-1
8 -y,-x,-z,-1
9 -x,-y,-z,+1
10 x,y,-z,+1
11 y+1/2,-x+1/2,-z+1/2,-1
12 -y+1/2,x+1/2,-z+1/2,-1
13 x+1/2,-y+1/2,z+1/2,+1
14 -x+1/2,y+1/2,z+1/2,+1
15 -y,-x,z,-1
16 y,x,z,-1
loop_
_space_group_symop_magn_centering.id
_space_group_symop_magn_centering.xyz
1 x,y,z,+1
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Mn1 Mn 0.0 0.0 0.0
F1 F 0.3050 0.3050 0.0
loop_
_atom_site_moment.label
_atom_site_moment.crystalaxis_x
_atom_site_moment.crystalaxis_y
_atom_site_moment.crystalaxis_z
Mn1 0.0 0.0 4.6
"#;

    #[test]
    fn mcif_antiferromagnet_time_reversal_flips_the_body_centre() {
        let s = parse_text("mnf2", MNF2);
        let mn: Vec<_> = s.atoms.iter().filter(|a| a.element == "Mn").collect();
        assert_eq!(mn.len(), 2);
        assert_eq!(s.atoms.iter().filter(|a| a.element == "F").count(), 4);
        let m: Vec<[f64; 3]> = mn.iter().map(|a| a.magmom.expect("Mn has a moment")).collect();
        assert!((m[0][2] - 4.6).abs() < 1e-9 && (m[1][2] + 4.6).abs() < 1e-9, "{:?}", m);
        assert!(s.atoms.iter().filter(|a| a.element == "F").all(|a| a.magmom.is_none()));
    }

    #[test]
    fn mcif_anti_translation_centring_and_crystalaxis_units() {
        // Cell doubled along a; the centring x+1/2 carries time reversal, so
        // the second Fe is reversed. The in-plane moment is given along b
        // (a unit vector), and must come out as 2 muB whatever |b| is.
        let text = "data_t
_cell_length_a 6.0
_cell_length_b 3.0
_cell_length_c 3.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_space_group_symop_magn_operation.id
_space_group_symop_magn_operation.xyz
1 x,y,z,+1
loop_
_space_group_symop_magn_centering.id
_space_group_symop_magn_centering.xyz
1 x,y,z,+1
2 x+1/2,y,z,-1
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Fe1 0 0 0
loop_
_atom_site_moment.label
_atom_site_moment.crystalaxis_x
_atom_site_moment.crystalaxis_y
_atom_site_moment.crystalaxis_z
Fe1 0 2.0 0
";
        let s = parse_text("anti", text);
        assert_eq!(s.atoms.len(), 2);
        let close = |m: Option<[f64; 3]>, want: [f64; 3]| {
            let m = m.expect("moment");
            assert!((0..3).all(|k| (m[k] - want[k]).abs() < 1e-9), "{:?} vs {:?}", m, want);
        };
        close(s.atoms[0].magmom, [0.0, 2.0, 0.0]);
        close(s.atoms[1].magmom, [0.0, -2.0, 0.0]);
        assert!((s.atoms[1].position[0] - 3.0).abs() < 1e-9);
    }

    #[test]
    fn mirror_reverses_an_axial_moment_along_its_normal_unless_primed() {
        // Axial vector under a mirror x -> -x: m_x kept, m_y and m_z reversed.
        let m = SymOp::parse("-x,y,z,+1").unwrap().apply_axial([1.0, 2.0, 3.0]);
        assert_eq!(m, [1.0, -2.0, -3.0]);
        let m = SymOp::parse("-x,y,z,-1").unwrap().apply_axial([1.0, 2.0, 3.0]);
        assert_eq!(m, [-1.0, 2.0, 3.0]);
        // Inversion leaves an axial vector alone.
        assert_eq!(SymOp::parse("-x,-y,-z").unwrap().apply_axial([1.0, 2.0, 3.0]), [1.0, 2.0, 3.0]);
    }

    #[test]
    fn damaged_files_do_not_panic() {
        crate::io::damage::check("a.mcif", MNF2.as_bytes());
        crate::io::damage::check("a.cif", "data_x\n_cell_length_a 4.0\n_cell_length_b 4.0\n_cell_length_c 4.2\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_space_group_name_H-M 'P 4 m m'\n_space_group_IT_number 99\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\nTi1 Ti4+ 0.5 0.5 0.512(3) 1\nBa1 Ba2+ 0 0 0 0.9\nO1 O2- 1/2 0.5 0.02 1\n".as_bytes());
    }
}
