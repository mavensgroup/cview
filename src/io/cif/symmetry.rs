// src/io/cif/symmetry.rs
//
// Symmetry of a CIF: the operations it lists, or, when it lists none, those
// of the space group it names. The operations of every setting come from the
// table the symmetry analysis uses (`spacegroup_build::operations`).

use crate::physics::operations::spacegroup_build::{self as sgb, CellParams, Param, SettingChoice};
use moyo::data::hall_symbol_entry;

/// A symmetry operation x' = W·x + t on fractional coordinates, with a
/// time-reversal flag (+1 or −1; +1 for non-magnetic operations).
#[derive(Clone, Copy, Debug)]
pub(super) struct SymOp {
    w: [[f64; 3]; 3],
    t: [f64; 3],
    theta: f64,
}

const UNIT: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

impl SymOp {
    pub const IDENTITY: SymOp = SymOp { w: UNIT, t: [0.0; 3], theta: 1.0 };

    fn translation(t: [f64; 3]) -> SymOp {
        SymOp { t, ..Self::IDENTITY }
    }

    /// From "x,y,z" or the magnetic "x,y,z,+1" / "-x,y+1/2,z,-1".
    pub fn parse(op: &str) -> Option<Self> {
        let parts: Vec<&str> = op.split(',').map(str::trim).collect();
        let theta = match parts.len() {
            3 => 1.0,
            4 => match parts[3].trim_start_matches('+') {
                "1" => 1.0,
                "-1" => -1.0,
                _ => return None,
            },
            _ => return None,
        };
        let mut w = [[0.0; 3]; 3];
        let mut t = [0.0; 3];
        for i in 0..3 {
            (w[i], t[i]) = expression(parts[i])?;
        }
        Some(Self { w, t, theta })
    }

    fn rotate(&self, v: [f64; 3]) -> [f64; 3] {
        [0, 1, 2].map(|i| (0..3).map(|j| self.w[i][j] * v[j]).sum())
    }

    pub fn apply(&self, p: [f64; 3]) -> [f64; 3] {
        let r = self.rotate(p);
        [r[0] + self.t[0], r[1] + self.t[1], r[2] + self.t[2]]
    }

    /// An axial vector (magnetic moment) in lattice-vector components:
    /// m' = θ · det(W) · W · m. Translations do not act on it.
    pub fn apply_axial(&self, m: [f64; 3]) -> [f64; 3] {
        let det = crate::utils::linalg::mat3_det(self.w);
        self.rotate(m).map(|x| x * det * self.theta)
    }

    /// `self` applied after `first`.
    pub fn after(&self, first: &SymOp) -> SymOp {
        let w = crate::utils::linalg::mat3_mul(self.w, first.w);
        SymOp { w, t: self.apply(first.t), theta: self.theta * first.theta }
    }

    fn is_translation(&self, t: [f64; 3]) -> bool {
        self.w == UNIT
            && (0..3).all(|i| {
                let d = self.t[i] - t[i];
                (d - d.round()).abs() < 0.01
            })
    }
}

/// One coordinate of an operation, "-x+1/2" or "x-y": factors of x, y and z,
/// and the constant.
fn expression(text: &str) -> Option<([f64; 3], f64)> {
    let s: String = text.chars().filter(|c| !c.is_whitespace()).collect::<String>().to_lowercase();
    let (mut row, mut constant) = ([0.0; 3], 0.0);
    let mut rest = s.as_str();
    if rest.is_empty() {
        return None;
    }
    while !rest.is_empty() {
        let sign = if rest.starts_with('-') { -1.0 } else { 1.0 };
        rest = rest.trim_start_matches(['+', '-']);
        let end = rest.find(['+', '-']).unwrap_or(rest.len());
        let (term, tail) = rest.split_at(end);
        rest = tail;
        match term.find(['x', 'y', 'z']) {
            Some(i) => {
                let axis = (term.as_bytes()[i] - b'x') as usize;
                let factor = term[..i].trim_end_matches('*');
                let factor = if factor.is_empty() { 1.0 } else { sgb::parse_coord(factor)? };
                // "x/2"
                let divisor = match &term[i + 1..] {
                    "" => 1.0,
                    d => d.strip_prefix('/')?.parse::<f64>().ok().filter(|d| *d != 0.0)?,
                };
                row[axis] += sign * factor / divisor;
            }
            None => constant += sign * sgb::parse_coord(term)?,
        }
    }
    Some((row, constant))
}

/// How a CIF names its space group.
#[derive(Default, Debug)]
pub(super) struct Named<'a> {
    pub hall: Option<&'a str>,
    pub hm: Option<&'a str>,
    pub number: Option<i32>,
}

impl Named<'_> {
    fn text(&self) -> String {
        match (self.hm, self.hall, self.number) {
            (Some(s), _, _) | (None, Some(s), _) => s.to_string(),
            (None, None, Some(n)) => format!("No. {n}"),
            _ => "none".into(),
        }
    }
}

/// The operations to expand the sites with, and what to tell the user.
pub(super) struct Expansion {
    pub ops: Vec<SymOp>,
    /// The operations are those of the named group, not listed ones.
    pub from_name: bool,
    pub info: Vec<String>,
    pub warnings: Vec<String>,
}

/// The operations for a file that lists `listed` and names its group
/// `named`, over a cell with parameters `cell`.
pub(super) fn expansion(listed: Vec<SymOp>, named: &Named, cell: &CellParams) -> Expansion {
    let mut out = Expansion { ops: listed, from_name: false, info: Vec::new(), warnings: Vec::new() };
    let found = find_settings(named, cell);
    let fitting: Vec<&SettingChoice> = found.settings.iter().filter(|s| fits(s.hall_number, cell)).collect();
    let misfit = !found.settings.is_empty() && fitting.is_empty();

    if !out.ops.is_empty() {
        // The list may leave the centring to the symbol.
        let missing: Vec<SymOp> = centring(named.hm)
            .iter()
            .filter(|t| !out.ops.iter().any(|o| o.is_translation(**t)))
            .map(|t| SymOp::translation(*t))
            .collect();
        if missing.is_empty() {
            return out;
        }
        let hm = named.hm.unwrap_or("").trim();
        if is_r(hm) {
            // The rhombohedral cell is primitive: only hexagonal axes are centred.
            if !is_hexagonal(cell) {
                return out;
            }
        } else if misfit {
            out.warnings.push(format!(
                "CIF: the cell does not fit the space group {hm}, so its centring was not added to the operations listed in the file"
            ));
            return out;
        }
        let primitive = out.ops.clone();
        out.ops.extend(missing.iter().flat_map(|t| primitive.iter().map(move |o| t.after(o))));
        return out;
    }

    out.ops = vec![SymOp::IDENTITY];
    if named.hall.is_none() && named.hm.is_none() && named.number.is_none() {
        return out;
    }
    let name = named.text();
    let Some(best) = fitting.iter().find(|s| Some(s.hall_number) == sgb::standard_hall_number(s.number)).or(fitting.first()) else {
        out.warnings.push(if misfit {
            format!(
                "CIF: no symmetry operations in the file, and its cell does not fit the space group {name}: the atoms listed were taken as all there are (P1)"
            )
        } else {
            format!("CIF: no symmetry operations in the file, and the space group {name} is not known: the atoms listed were taken as all there are (P1)")
        });
        return out;
    };
    if best.number == 1 {
        return out;
    }
    match sgb::operations(best.hall_number) {
        Ok(ops) => {
            out.ops = ops
                .iter()
                .map(|o| SymOp {
                    w: [0, 1, 2].map(|i| [0, 1, 2].map(|j| o.rotation[(i, j)] as f64)),
                    t: [o.translation.x, o.translation.y, o.translation.z],
                    theta: 1.0,
                })
                .collect();
        }
        Err(e) => {
            out.warnings.push(format!("CIF: {e}"));
            return out;
        }
    }
    out.from_name = true;
    out.info.push(format!("CIF: no symmetry operations in the file; expanded from {name} as {}", best.label()));
    if found.by_number && named.hm.is_some() {
        out.warnings.push(format!(
            "CIF: the symbol {name} is not in CView's table; the standard setting of space group {} was used",
            best.number
        ));
    }
    let origins = |c: char| fitting.iter().any(|s| s.code.starts_with(c));
    if !found.origin_given && origins('1') && origins('2') {
        out.warnings.push(format!(
            "CIF: {name} has two choices of origin and the file does not say which: origin choice 2 was used. Check the number of atoms and the distances"
        ));
    }
    out
}

struct Found {
    settings: Vec<SettingChoice>,
    /// The file says which origin (or axes) it means.
    origin_given: bool,
    by_number: bool,
}

fn all_settings() -> impl Iterator<Item = SettingChoice> {
    (1..=530).filter_map(SettingChoice::from_hall)
}

/// Letters and digits that matter in a symbol: no spaces or underscores,
/// lower case.
fn squeeze(s: &str) -> String {
    s.chars().filter(|c| !c.is_whitespace() && *c != '_' && *c != '(' && *c != ')').collect::<String>().to_lowercase()
}

/// The settings a name can mean: by Hall symbol, else Hermann–Mauguin
/// symbol, else number.
fn find_settings(named: &Named, cell: &CellParams) -> Found {
    if let Some(hall) = named.hall {
        // Older files write the 3-fold-related axis as ", the table as =.
        let key = squeeze(hall).replace('"', "=");
        let settings: Vec<_> =
            all_settings().filter(|s| hall_symbol_entry(s.hall_number).is_some_and(|e| squeeze(e.hall_symbol) == key)).collect();
        if !settings.is_empty() {
            return Found { settings, origin_given: true, by_number: false };
        }
    }
    if let Some((symbol, code)) = named.hm.map(split_setting) {
        let mut settings: Vec<_> = all_settings().filter(|s| same_symbol(s, &symbol)).collect();
        if let Some(code) = &code {
            let exact: Vec<_> = settings.iter().filter(|s| s.code.to_lowercase().starts_with(code.as_str())).cloned().collect();
            // A file can say one kind of axes and give the cell of the other
            // ("R 3 c {rhombohedral axes}" over a hexagonal cell): the cell counts.
            if exact.iter().any(|s| fits(s.hall_number, cell)) {
                return Found { settings: exact, origin_given: true, by_number: false };
            }
        }
        // "C c c a" before and after the letter e: the number settles it.
        if settings.iter().any(|s| Some(s.number) == named.number) {
            settings.retain(|s| Some(s.number) == named.number);
        }
        if !settings.is_empty() {
            return Found { settings, origin_given: false, by_number: false };
        }
    }
    let standard = named.number.and_then(sgb::standard_hall_number).and_then(SettingChoice::from_hall);
    let settings = match standard {
        // A symbol of another lattice type means other axes than the standard's.
        Some(s) if named.hm.is_none_or(|h| first_letter(h) == s.hm_short.chars().next()) => {
            sgb::settings_for(s.number).into_iter().filter(|o| o.hm_full == s.hm_full).collect()
        }
        _ => Vec::new(),
    };
    Found { settings, origin_given: false, by_number: true }
}

/// "F d -3 m :1" → ("fd-3m", "1"). Also the ICSD's S and Z (origin 1 and 2)
/// and H and R after a space, and the PDB's "H 3 2" for R 3 2 :H.
fn split_setting(hm: &str) -> (String, Option<String>) {
    // "R 3 c {rhombohedral axes}"
    let hm = hm.split(['{', '[']).next().unwrap_or(hm).trim();
    if let Some((symbol, code)) = hm.split_once(':') {
        return (squeeze(symbol), Some(squeeze(code)).filter(|c| !c.is_empty()));
    }
    if let Some(rest) = hm.strip_prefix('H') {
        return (format!("r{}", squeeze(rest)), Some("h".into()));
    }
    let code = match hm.rsplit_once(char::is_whitespace) {
        Some((symbol, "S")) => Some((symbol, "1")),
        Some((symbol, "Z")) => Some((symbol, "2")),
        Some((symbol, "H" | "HR")) if is_r(hm) => Some((symbol, "h")),
        Some((symbol, "R" | "RS")) if is_r(hm) => Some((symbol, "r")),
        _ => None,
    };
    match code {
        Some((symbol, code)) => (squeeze(symbol), Some(code.into())),
        None => (squeeze(hm), None),
    }
}

/// Whether `symbol` (squeezed) is one of the ways to write this setting.
fn same_symbol(s: &SettingChoice, symbol: &str) -> bool {
    let full = squeeze(s.hm_full);
    if full == symbol {
        return true;
    }
    let short = if matches!(s.number, 3..=15) {
        // "P 1 2_1/n 1" is written P 2_1/n; the table's short symbol is that
        // of the standard setting for all of them.
        let axes: Vec<&str> = s.hm_full.split_whitespace().collect();
        squeeze(&axes.iter().enumerate().filter(|(i, a)| *i == 0 || **a != "1").map(|(_, a)| *a).collect::<String>())
    } else {
        squeeze(s.hm_short)
    };
    // The glide "e" was a, b or c before 1992 (C m c a is now C m c e).
    short.len() == symbol.len()
        && short.bytes().zip(symbol.bytes()).all(|(t, f)| t == f || (t == b'e' && matches!(f, b'a' | b'b' | b'c')))
}

fn first_letter(hm: &str) -> Option<char> {
    hm.trim().chars().next().map(|c| if c == 'H' { 'R' } else { c.to_ascii_uppercase() })
}

fn is_r(hm: &str) -> bool {
    first_letter(hm) == Some('R')
}

/// The centring translations (other than 0) the symbol's first letter names.
fn centring(hm: Option<&str>) -> &'static [[f64; 3]] {
    const A: [f64; 3] = [0.0, 0.5, 0.5];
    const B: [f64; 3] = [0.5, 0.0, 0.5];
    const C: [f64; 3] = [0.5, 0.5, 0.0];
    match hm.and_then(first_letter) {
        Some('A') => &[A],
        Some('B') => &[B],
        Some('C') => &[C],
        Some('I') => &[[0.5, 0.5, 0.5]],
        Some('F') => &[A, B, C],
        Some('R') => &[[2.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0]],
        _ => &[],
    }
}

/// Lengths equal to 1 % and angles to 0.5°: enough to tell a conventional
/// cell from a primitive or otherwise different one.
fn same_length(a: f64, b: f64) -> bool {
    (a - b).abs() < 0.01 * a.abs().max(b.abs())
}

fn same_angle(a: f64, b: f64) -> bool {
    (a - b).abs() < 0.5
}

fn is_hexagonal(c: &CellParams) -> bool {
    same_length(c[0], c[1]) && same_angle(c[3], 90.0) && same_angle(c[4], 90.0) && same_angle(c[5], 120.0)
}

/// Whether the cell obeys the metric the setting demands.
fn fits(hall_number: i32, cell: &CellParams) -> bool {
    sgb::param_rules(hall_number).iter().enumerate().all(|(i, rule)| match *rule {
        Param::Free => true,
        Param::SameAs(j) if i < 3 => same_length(cell[i], cell[j]),
        Param::SameAs(j) => same_angle(cell[i], cell[j]),
        Param::Fixed(v) => same_angle(cell[i], v),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const CUBE: CellParams = [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];
    const MONO: CellParams = [5.0, 6.0, 7.0, 90.0, 103.0, 90.0];
    const ORTHO: CellParams = [5.0, 6.0, 7.0, 90.0, 90.0, 90.0];
    const HEX: CellParams = [4.0, 4.0, 13.0, 90.0, 90.0, 120.0];
    const RHOMB: CellParams = [4.0, 4.0, 4.0, 54.0, 54.0, 54.0];

    fn setting(hm: &str, cell: CellParams) -> Option<(i32, &'static str)> {
        let found = find_settings(&Named { hm: Some(hm), ..Default::default() }, &cell);
        let s = found.settings.into_iter().find(|s| fits(s.hall_number, &cell))?;
        Some((s.number, s.code))
    }

    #[test]
    fn expressions() {
        assert_eq!(expression("-x+1/2"), Some(([-1.0, 0.0, 0.0], 0.5)));
        assert_eq!(expression("1/2 + X - y"), Some(([1.0, -1.0, 0.0], 0.5)));
        assert_eq!(expression(".5-z"), Some(([0.0, 0.0, -1.0], 0.5)));
        assert_eq!(expression("2x/3"), Some(([2.0 / 3.0, 0.0, 0.0], 0.0)));
        assert_eq!(expression("0"), Some(([0.0; 3], 0.0)));
        for bad in ["", "?", "x2", "1/0", "w"] {
            assert_eq!(expression(bad), None, "{bad}");
        }
    }

    #[test]
    fn symbols_as_files_write_them() {
        assert_eq!(setting("P 1 21/c 1", MONO), Some((14, "b1")));
        assert_eq!(setting("P21/c", MONO), Some((14, "b1")));
        assert_eq!(setting("P 21/n", MONO), Some((14, "b2")));
        assert_eq!(setting("P 21/a", MONO), Some((14, "b3")));
        assert_eq!(setting("I 2/a", MONO), Some((15, "b3")));
        assert_eq!(setting("C m c a", ORTHO), Some((64, "")));
        assert_eq!(setting("P b n m", ORTHO), Some((62, "cab")));
        assert_eq!(setting("F d -3 m :1", CUBE), Some((227, "1")));
        assert_eq!(setting("F d -3 m S", CUBE), Some((227, "1")));
        assert_eq!(setting("Fd-3m Z", CUBE), Some((227, "2")));
        assert_eq!(setting("R -3 m", HEX), Some((166, "H")));
        assert_eq!(setting("R -3 m", RHOMB), Some((166, "R")));
        assert_eq!(setting("R -3 m :H", RHOMB), Some((166, "R")), "the cell counts, not the word");
        assert_eq!(setting("R 3 c {rhombohedral axes}", HEX), Some((161, "H")));
        assert_eq!(setting("H 3 2", HEX), Some((155, "H")));
        assert_eq!(setting("I -4 3 m", RHOMB), None);
        assert_eq!(setting("Q 1", CUBE), None);
    }

    #[test]
    fn every_setting_is_found_by_its_own_symbols() {
        for s in all_settings() {
            let cell = sgb::constrain(s.hall_number, [5.0, 6.0, 7.0, 80.0, 95.0, 100.0]);
            let hall = hall_symbol_entry(s.hall_number).unwrap().hall_symbol;
            let by_hall = find_settings(&Named { hall: Some(hall), ..Default::default() }, &cell);
            assert!(by_hall.settings.iter().any(|f| f.hall_number == s.hall_number), "{hall}");
            let by_hm = find_settings(&Named { hm: Some(s.hm_full), ..Default::default() }, &cell);
            assert!(by_hm.settings.iter().any(|f| f.hall_number == s.hall_number), "{}", s.hm_full);
            assert!(by_hm.settings.iter().all(|f| f.number == s.number), "{}", s.hm_full);
        }
    }

    #[test]
    fn an_open_choice_of_origin_is_said() {
        let run = |hm| expansion(Vec::new(), &Named { hm: Some(hm), ..Default::default() }, &CUBE);
        let e = run("F d -3 m");
        assert_eq!((e.ops.len(), e.warnings.len(), e.info.len()), (192, 1, 1));
        assert!(e.warnings[0].contains("origin"), "{:?}", e.warnings);
        for hm in ["F d -3 m :1", "F d -3 m :2", "F m -3 m"] {
            let e = run(hm);
            assert_eq!((e.ops.len(), e.warnings.len()), (192, 0), "{hm}");
        }
    }

    #[test]
    fn the_number_alone_gives_the_standard_setting() {
        let e = expansion(Vec::new(), &Named { number: Some(225), ..Default::default() }, &CUBE);
        assert_eq!((e.ops.len(), e.warnings.len()), (192, 0));
        // A symbol nobody knows, with a number.
        let e = expansion(Vec::new(), &Named { hm: Some("F ?"), number: Some(225), hall: None }, &CUBE);
        assert_eq!((e.ops.len(), e.warnings.len()), (192, 1));
        // No symmetry named at all, or P 1: nothing to say.
        for named in [Named::default(), Named { hm: Some("P 1"), ..Default::default() }] {
            let e = expansion(Vec::new(), &named, &CUBE);
            assert_eq!((e.ops.len(), e.warnings.len(), e.info.len()), (1, 0, 0));
        }
    }

    #[test]
    fn centring_is_added_only_where_the_cell_is_centred() {
        let run = |hm, cell| expansion(vec![SymOp::IDENTITY], &Named { hm: Some(hm), ..Default::default() }, &cell).ops.len();
        assert_eq!(run("F m -3 m", CUBE), 4);
        assert_eq!(run("F m -3 m", [4.0, 4.0, 4.0, 60.0, 60.0, 60.0]), 1);
        assert_eq!(run("R -3 m", HEX), 3);
        assert_eq!(run("R -3 m", RHOMB), 1);
        assert_eq!(run("C 1 2/m 1", MONO), 2);
        assert_eq!(run("P m -3 m", CUBE), 1);
        let listed = vec![SymOp::IDENTITY, SymOp::parse("x+.5,y+1/2,z").unwrap()];
        let e = expansion(listed, &Named { hm: Some("C 1 2/m 1"), ..Default::default() }, &MONO);
        assert_eq!(e.ops.len(), 2);
    }
}
