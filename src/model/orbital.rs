// src/model/orbital.rs
//
// Orbitals and atoms as projected data (DOS, fat bands) are resolved by
// them: s, p, d, f, or the single orbitals VASP writes with LORBIT = 11,
// always in its order (m = −l … l).

/// Which orbital of an atom: all of one l, or one column of the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Orbital {
    L(usize),
    M(usize),
}

/// The single orbitals in VASP's column order: (l, name). Names carry
/// `<sub>`/`<sup>` markup for the plot layer.
const LM: [(usize, &str); 16] = [
    (0, "s"),
    (1, "p<sub>y</sub>"),
    (1, "p<sub>z</sub>"),
    (1, "p<sub>x</sub>"),
    (2, "d<sub>xy</sub>"),
    (2, "d<sub>yz</sub>"),
    (2, "d<sub>z\u{b2}</sub>"),
    (2, "d<sub>xz</sub>"),
    (2, "d<sub>x\u{b2}\u{2212}y\u{b2}</sub>"),
    (3, "f<sub>y(3x\u{b2}\u{2212}y\u{b2})</sub>"),
    (3, "f<sub>xyz</sub>"),
    (3, "f<sub>yz\u{b2}</sub>"),
    (3, "f<sub>z\u{b3}</sub>"),
    (3, "f<sub>xz\u{b2}</sub>"),
    (3, "f<sub>z(x\u{b2}\u{2212}y\u{b2})</sub>"),
    (3, "f<sub>x(x\u{b2}\u{2212}3y\u{b2})</sub>"),
];

/// The l of each of a file's `n` orbital columns: s p d f (up to 4), or
/// the single orbitals up to d (9) or f (16). None for another width.
pub fn column_ls(n: usize) -> Option<Vec<usize>> {
    match n {
        1..=4 => Some((0..n).collect()),
        9 | 16 => Some(LM[..n].iter().map(|o| o.0).collect()),
        _ => None,
    }
}

/// True when `n` columns are single orbitals, not sums over each l.
pub fn is_lm(n: usize) -> bool {
    n > 4
}

/// Name of column `m` of `n`, with markup.
pub fn column_name(n: usize, m: usize) -> String {
    if is_lm(n) {
        LM.get(m).map_or_else(|| format!("#{}", m + 1), |o| o.1.to_string())
    } else {
        l_name(m)
    }
}

/// Name of angular momentum `l`.
pub fn l_name(l: usize) -> String {
    ["s", "p", "d", "f", "g"].get(l).map_or_else(|| format!("l={l}"), |s| s.to_string())
}

/// A name without its markup, for CSV headers: "d<sub>xy</sub>" → "d_xy".
pub fn plain(name: &str) -> String {
    ["<sub>", "<sup>"].iter().fold(name.to_string(), |s, t| s.replace(t, "_")).replace("</sub>", "").replace("</sup>", "").replace("<i>", "").replace("</i>", "")
}

/// Atoms typed as numbers from 1, in the file's order: "3, 5-8 12".
/// Returns indices from 0, in the order typed, without repeats.
pub fn parse_atoms(text: &str, n_atoms: usize) -> Result<Vec<usize>, String> {
    let mut out = Vec::new();
    // "5 - 8" and "5–8" are ranges too.
    let mut t = text.replace(['\u{2013}', '\u{2212}'], "-");
    while t.contains(" -") || t.contains("- ") {
        t = t.replace(" -", "-").replace("- ", "-");
    }
    for part in t.split([',', ';', ' ', '\t']).filter(|p| !p.is_empty()) {
        let number = |s: &str| -> Result<usize, String> {
            let k: usize = s.parse().map_err(|_| format!("'{part}' is not an atom number or range"))?;
            if k == 0 || k > n_atoms {
                return Err(format!("there is no atom {k}: the file has {n_atoms}"));
            }
            Ok(k)
        };
        let (a, b) = match part.split_once('-') {
            Some((a, b)) => (number(a)?, number(b)?),
            None => (number(part)?, number(part)?),
        };
        if b < a {
            return Err(format!("the range '{part}' runs backwards"));
        }
        for k in a - 1..b {
            if !out.contains(&k) {
                out.push(k);
            }
        }
    }
    Ok(out)
}

/// The shortest way to write a list of atoms: [2, 4, 5, 6] → "3, 5–7".
pub fn atoms_text(atoms: &[usize]) -> String {
    let mut v = atoms.to_vec();
    v.sort_unstable();
    v.dedup();
    let mut parts = Vec::new();
    let mut i = 0;
    while i < v.len() {
        let mut j = i;
        while j + 1 < v.len() && v[j + 1] == v[j] + 1 {
            j += 1;
        }
        parts.push(match j - i {
            0 => format!("{}", v[i] + 1),
            1 => format!("{}, {}", v[i] + 1, v[j] + 1),
            _ => format!("{}\u{2013}{}", v[i] + 1, v[j] + 1),
        });
        i = j + 1;
    }
    parts.join(", ")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn columns() {
        assert_eq!(column_ls(3), Some(vec![0, 1, 2]));
        assert_eq!(column_ls(9), Some(vec![0, 1, 1, 1, 2, 2, 2, 2, 2]));
        assert_eq!(column_ls(16).unwrap().iter().filter(|l| **l == 3).count(), 7);
        assert_eq!(column_ls(7), None);
        assert_eq!(column_name(9, 4), "d<sub>xy</sub>");
        assert_eq!(column_name(4, 3), "f");
        assert_eq!(plain("d<sub>xy</sub>"), "d_xy");
    }

    #[test]
    fn atom_lists() {
        assert_eq!(parse_atoms("3, 5-7 9", 10), Ok(vec![2, 4, 5, 6, 8]));
        assert_eq!(parse_atoms(" 5 \u{2013} 6,5", 10), Ok(vec![4, 5]));
        assert_eq!(parse_atoms("", 10), Ok(vec![]));
        assert!(parse_atoms("11", 10).unwrap_err().contains("no atom 11"));
        assert!(parse_atoms("0", 10).is_err() && parse_atoms("4-2", 10).is_err() && parse_atoms("Ti", 10).is_err());
        assert_eq!(atoms_text(&[6, 2, 4, 5]), "3, 5\u{2013}7");
        assert_eq!(atoms_text(&[0, 1]), "1, 2");
    }
}
