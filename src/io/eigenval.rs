// src/io/eigenval.rs
//
// Band structures from VASP's plain files, for runs without a vasprun.xml.
//
//   EIGENVAL   NIONS NIONS … ISPIN / 4 lines / NELECT NKPTS NBANDS, then per
//              k-point: k1 k2 k3 weight, and per band
//                band E occ   (ISPIN 2: band E↑ E↓ occ↑ occ↓)
//              (VASP before 5.4 leaves out the occupations)
//   PROCAR     "# of k-points: … # of bands: … # of ions: …"  (once per spin)
//              " k-point 1 : k1 k2 k3 weight = w", "band 1 # energy E # occ. f"
//              "ion s py pz px dxy … tot", one row per ion, a "tot" row;
//              non-collinear: the rows four times, the weight and then the
//              spin along x, y, z. LORBIT = 12 adds phase factors under a
//              second "ion" line, which are passed over.
//
// Numbers of fixed width can touch ("0.5000-0.3333"). Neither file has the
// cell, the elements or E_F: `beside` takes them from the POSCAR/CONTCAR,
// DOSCAR, OUTCAR, KPOINTS and INCAR of the run. Both end as the `Raw` of
// `vasprun_bands`, so the path, labels, notes and the self-consistent E_F
// are found the same way whichever file is opened.

use crate::io::doscar;
use crate::io::sprkkr_dos::fortran_float;
use crate::io::vasprun_bands::{finish, ion_components, number, Fat, KSet, Raw};
use crate::model::bands::{Bands, Weights};
use crate::model::orbital::column_ls;
use std::io::{self, BufRead};
use std::path::{Path, PathBuf};

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn head(path: &str, n: usize) -> Vec<String> {
    // By bytes: the file may be anything, and its first line any length.
    use std::io::Read;
    let Ok(f) = std::fs::File::open(path) else { return Vec::new() };
    let mut buf = Vec::new();
    f.take(4096).read_to_end(&mut buf).ok();
    String::from_utf8_lossy(&buf).lines().take(n).map(str::to_string).collect()
}

/// An EIGENVAL: a DOSCAR's first five lines, then three whole numbers.
pub fn is_eigenval(path: &str) -> bool {
    let h = head(path, 6);
    let whole = |l: &str| l.split_whitespace().map(|t| t.parse::<u64>().ok()).collect::<Option<Vec<_>>>();
    h.len() == 6 && whole(&h[0]).is_some_and(|v| v.len() == 4) && h[3].trim() == "CAR" && whole(&h[5]).is_some_and(|v| v.len() == 3)
}

pub fn is_procar(path: &str) -> bool {
    let h = head(path, 2);
    h.len() == 2 && h[0].trim_start().starts_with("PROCAR") && h[1].contains("# of k-points:")
}

/// Numbers that may touch: a minus sign after a digit starts a new one.
fn numbers(s: &str) -> Option<Vec<f64>> {
    let mut t = String::with_capacity(s.len() + 8);
    let mut last = ' ';
    for c in s.chars() {
        if c == '-' && (last.is_ascii_digit() || last == '.') {
            t.push(' ');
        }
        t.push(c);
        last = c;
    }
    t.split_whitespace().map(number).collect()
}

/// True for the file of a KPOINTS_OPT path ("PROCAR_OPT").
fn is_opt(path: &Path) -> bool {
    path.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.contains("_OPT"))
}

/// What the run's other files say: cell, atoms, E_F, how it was run.
fn beside(path: &Path, n_ions: usize, raw: &mut Raw) {
    let Some(dir) = path.parent() else { return };
    for name in ["CONTCAR", "POSCAR"] {
        let p = dir.join(name);
        let Ok(s) = crate::io::poscar::parse(&p.to_string_lossy()) else { continue };
        if s.atoms.len() == n_ions {
            let b = s.lattice;
            raw.basis = Some(b);
            raw.last_basis = Some(b);
            raw.rec = reciprocal(&b);
            break;
        }
    }
    if let Some((g, _)) = doscar::species_beside(path, n_ions) {
        raw.atoms = g.iter().enumerate().flat_map(|(i, (el, n))| vec![(el.clone(), i + 1); *n]).collect();
    }
    // How the run was made: the OUTCAR repeats the settings near its top;
    // the INCAR may have been edited since.
    let mut spin_axes = None;
    if let Ok(f) = std::fs::File::open(dir.join("OUTCAR")) {
        for l in io::BufReader::new(f).lines().take(50_000).map_while(Result::ok) {
            let t = l.trim_start();
            let value = |key: &str| t.strip_prefix(key)?.trim_start().strip_prefix('=')?.split_whitespace().next();
            raw.icharg = raw.icharg.or_else(|| value("ICHARG")?.parse().ok());
            spin_axes = spin_axes.or_else(|| value("LNONCOLLINEAR").map(|v| v.trim_start_matches('.').starts_with('T')));
            raw.nelect = raw.nelect.or_else(|| value("NELECT").and_then(fortran_float));
            if raw.icharg.is_some() && spin_axes.is_some() && raw.nelect.is_some() {
                break;
            }
        }
    }
    if raw.icharg.is_none() {
        let incar = std::fs::read_to_string(dir.join("INCAR")).unwrap_or_default();
        raw.icharg = incar
            .lines()
            .flat_map(|l| l.split(['#', '!']).next().unwrap_or("").split(';'))
            .filter_map(|t| t.split_once('='))
            .find(|(k, _)| k.trim().eq_ignore_ascii_case("ICHARG"))
            .and_then(|(_, v)| v.split_whitespace().next()?.parse().ok());
    }
    raw.noncollinear = spin_axes.unwrap_or_else(|| doscar::incar_noncollinear(path));
    raw.efermi = run_efermi(dir).map(|e| e.0);
    // The k-points: a line, with its points per segment, or a mesh.
    let kpoints = std::fs::read_to_string(dir.join(if is_opt(path) { "KPOINTS_OPT" } else { "KPOINTS" })).unwrap_or_default();
    let k: Vec<&str> = kpoints.lines().map(str::trim).collect();
    if let (Some(n), Some(kind)) = (k.get(1).and_then(|l| l.split_whitespace().next()?.parse::<usize>().ok()), k.get(2)) {
        match kind.to_lowercase().chars().next() {
            Some('l') => (raw.main.line_mode, raw.main.divisions) = (true, Some(n)),
            Some('g') if n == 0 => raw.main.mesh = Some("Gamma".into()),
            Some('m') if n == 0 => raw.main.mesh = Some("Monkhorst-Pack".into()),
            Some('a') if n == 0 => raw.main.mesh = Some("Auto".into()),
            _ => {}
        }
    }
}

/// E_F of the VASP run in `dir`, and the file it is from: the DOSCAR's
/// sixth line, else the OUTCAR's last.
pub(crate) fn run_efermi(dir: &Path) -> Option<(f64, &'static str)> {
    let doscar = head(&dir.join("DOSCAR").to_string_lossy(), 6).get(5).and_then(|l| numbers(l)).filter(|v| v.len() >= 4).map(|v| (v[3], "DOSCAR"));
    doscar.or_else(|| {
        let f = std::fs::File::open(dir.join("OUTCAR")).ok()?;
        let last = io::BufReader::new(f).lines().map_while(Result::ok).filter(|l| l.trim_start().starts_with("E-fermi")).last()?;
        Some((fortran_float(last.split(':').nth(1)?.split_whitespace().next()?)?, "OUTCAR"))
    })
}

/// Reciprocal basis (rows, no 2π) of a cell.
fn reciprocal(b: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let c = cross(b[1], b[2]);
    let v: f64 = (0..3).map(|i| b[0][i] * c[i]).sum();
    (v.abs() > 1e-9).then(|| [c, cross(b[2], b[0]), cross(b[0], b[1])].map(|r| r.map(|x| x / v)))
}

/// The energies of an EIGENVAL, with what the files beside it add.
pub(crate) fn read_eigenval(path: &Path) -> io::Result<Raw> {
    let text = std::fs::read_to_string(path)?;
    let mut lines = text.lines();
    let h: Vec<&str> = lines.by_ref().take(6).collect();
    let ints = |l: &str| l.split_whitespace().map(|t| t.parse::<usize>().ok()).collect::<Option<Vec<_>>>();
    let (first, sizes) = (h.first().and_then(|l| ints(l)), h.get(5).and_then(|l| ints(l)));
    let (Some(first), Some(sizes)) = (first.filter(|v| v.len() == 4), sizes.filter(|v| v.len() == 3)) else {
        return Err(bad("not an EIGENVAL, or the run stopped before writing its bands"));
    };
    let (n_ions, spins, nk, bands) = (first[0], first[3].clamp(1, 2), sizes[1], sizes[2]);
    let mut set = KSet { eigen: vec![Vec::with_capacity(super::reserve_for(nk)); spins], ..Default::default() };
    let mut rows = lines.filter(|l| !l.trim().is_empty());
    for k in 0..nk {
        let stop = || bad(format!("the file ends at k-point {} of {nk} (did the run stop while writing it?)", k + 1));
        let v = rows.next().and_then(numbers).filter(|v| v.len() >= 4).ok_or_else(stop)?;
        set.kpoints.push([v[0], v[1], v[2]]);
        set.kweights.push(v[3]);
        let mut e = vec![Vec::with_capacity(super::reserve_for(bands)); spins];
        for _ in 0..bands {
            let v = rows.next().and_then(numbers).filter(|v| v.len() > spins).ok_or_else(stop)?;
            for (s, e) in e.iter_mut().enumerate() {
                e.push(v[1 + s]);
            }
        }
        for (set, e) in set.eigen.iter_mut().zip(e) {
            set.push(e);
        }
    }
    let nelect = Some(sizes[0] as f64);
    let mut raw = Raw { format: "VASP EIGENVAL", system: h[4].trim().to_string(), main: set, nelect, ..Default::default() };
    beside(path, n_ions, &mut raw);
    Ok(raw)
}

/// The bands an OUTCAR lists after its last E-fermi, on the run's k-mesh:
/// for a self-consistent run that left nothing else.
pub(crate) fn read_outcar(path: &Path) -> io::Result<Raw> {
    let f = io::BufReader::with_capacity(1 << 20, std::fs::File::open(path)?);
    let mut raw = Raw { format: "VASP OUTCAR", ..Default::default() };
    let (mut elements, mut counts): (Vec<String>, Vec<usize>) = Default::default();
    let (mut spins, mut spin, mut efermi) = (1usize, 0usize, None);
    let mut cell: Vec<[f64; 6]> = Vec::new();
    let mut in_cell = false;
    let mut set = KSet::default();
    let mut in_band = false;
    for l in f.lines() {
        let l = l?;
        let t = l.trim();
        let value = |key: &str| t.strip_prefix(key)?.trim_start().strip_prefix('=')?.split_whitespace().next();
        if in_cell {
            match numbers(t).and_then(|v| <[f64; 6]>::try_from(v).ok()) {
                Some(v) => cell.push(v),
                None => in_cell = false,
            }
            in_cell &= cell.len() < 3;
        } else if let Some(e) = t.strip_prefix("VRHFIN =") {
            elements.push(crate::io::poscar::species_symbol(e.split(':').next().unwrap_or("").trim()));
        } else if let Some(n) = t.strip_prefix("ions per type =") {
            counts = n.split_whitespace().map_while(super::count).collect();
        } else if t.starts_with("direct lattice vectors") {
            (in_cell, cell) = (true, Vec::new());
        } else if t.starts_with("E-fermi") {
            // Of a relaxation the last step counts.
            efermi = t.split(':').nth(1).and_then(|v| fortran_float(v.split_whitespace().next()?));
            (set, spin) = (KSet { eigen: vec![Vec::new()], ..Default::default() }, 0);
        } else if let Some(n) = t.strip_prefix("spin component").and_then(|v| v.trim().parse::<usize>().ok()) {
            if efermi.is_some() && (1..=2).contains(&n) {
                spin = n - 1;
                if set.eigen.len() < n {
                    set.eigen.resize_with(n, Vec::new);
                }
            }
        } else if let Some((_, k)) = t.strip_prefix("k-point").filter(|_| efermi.is_some()).and_then(|r| r.split_once(':')) {
            let Some(k) = numbers(k).filter(|v| v.len() == 3) else { continue };
            if spin == 0 {
                set.kpoints.push([k[0], k[1], k[2]]);
                set.kweights.push(1.0);
            }
            if let Some(s) = set.eigen.get_mut(spin) {
                s.push(Vec::new());
            }
            in_band = true;
        } else if in_band && !t.starts_with("band No.") {
            match numbers(t).filter(|v| v.len() == 3) {
                Some(v) => {
                    if let Some(k) = set.eigen.get_mut(spin).and_then(|s| s.last_mut()) {
                        k.push(v[1]);
                    }
                }
                None => in_band = false,
            }
        } else if let Some(v) = value("ISPIN") {
            spins = v.parse().unwrap_or(1);
        } else if let Some(v) = value("ICHARG") {
            raw.icharg = v.parse().ok();
        } else if let Some(v) = value("NELECT") {
            raw.nelect = fortran_float(v);
        } else if let Some(v) = value("LNONCOLLINEAR") {
            raw.noncollinear = v.trim_start_matches('.').starts_with('T');
        }
    }
    let nk = set.kpoints.len();
    let bands = set.eigen.first().and_then(|s| s.first()).map_or(0, Vec::len);
    if nk == 0 || bands == 0 || set.eigen.len() != spins || set.eigen.iter().any(|s| s.len() != nk || s.iter().any(|k| k.len() != bands)) {
        return Err(bad("the OUTCAR lists no complete set of bands"));
    }
    if elements.len() == counts.len() && cell.len() == 3 && counts.iter().sum::<usize>() <= super::MAX_ATOM_INDEX {
        raw.atoms = elements.iter().zip(&counts).enumerate().flat_map(|(i, (e, n))| vec![(e.clone(), i + 1); *n]).collect();
        let b = [0, 1, 2].map(|i| [cell[i][0], cell[i][1], cell[i][2]]);
        (raw.basis, raw.last_basis, raw.rec) = (Some(b), Some(b), reciprocal(&b));
    }
    raw.efermi = efermi;
    raw.main = set;
    Ok(raw)
}

/// Read a PROCAR: its k-points and energies, and with `fat` the
/// projections. None once `cancelled`.
fn read_procar(path: &Path, fat: Option<&Fat>, cancelled: &dyn Fn() -> bool) -> io::Result<Option<Raw>> {
    let file = std::fs::File::open(path)?;
    let size = file.metadata()?.len();
    let mut f = io::BufReader::with_capacity(1 << 20, file);
    let mut raw = Raw { format: "VASP PROCAR", picked: fat.map(|f| f.atoms.clone()).unwrap_or_default(), ..Default::default() };
    let mut set = KSet::default();
    let mut weights: Option<Weights> = None;
    let mut comps: Vec<Vec<usize>> = Vec::new();
    let (mut n_comp, mut nk, mut bands, mut n_ions) = (0usize, 0usize, 0usize, 0usize);
    let (mut k, mut band) = (0usize, 0usize);
    // Rows of the current band's table: None outside it.
    let mut row: Option<usize> = None;
    let mut line = String::new();
    let mut n_line = 0usize;
    loop {
        line.clear();
        if f.read_line(&mut line)? == 0 {
            break;
        }
        n_line += 1;
        if n_line.is_multiple_of(8192) && cancelled() {
            return Ok(None);
        }
        let t = line.trim_start();
        match t.as_bytes().first() {
            Some(b'#') if t.contains("k-points:") => {
                let v: Vec<usize> = t.split(':').skip(1).filter_map(|p| p.split_whitespace().next()?.parse().ok()).collect();
                let [a, b, c] = v[..] else { return Err(bad(format!("bad PROCAR header '{}'", t.trim()))) };
                if set.eigen.is_empty() {
                    (nk, bands, n_ions) = (a, b, c);
                    // The weights are laid out from these before any is read:
                    // a file that cannot hold that many states is damaged.
                    let held = usize::try_from(size).unwrap_or(usize::MAX);
                    if n_ions > held || super::checked_size(&[nk, bands])? > held {
                        return Err(bad(format!("PROCAR header '{}' promises more than the file holds", t.trim())));
                    }
                    beside(path, n_ions, &mut raw);
                    (comps, n_comp) = ion_components(&raw.atoms, n_ions, fat.unwrap_or(&Fat::default()));
                }
                set.eigen.push(Vec::with_capacity(super::reserve_for(nk)));
                if let Some(w) = weights.as_mut() {
                    w.add_spin();
                }
                row = None;
            }
            Some(b'k') if t.starts_with("k-point") => {
                let Some((_, rest)) = t.split_once(':') else { continue };
                let (coords, weight) = rest.split_once("weight").unwrap_or((rest, ""));
                let v = numbers(coords).filter(|v| v.len() >= 3).ok_or_else(|| bad(format!("bad k-point line '{}'", t.trim())))?;
                if set.eigen.len() == 1 {
                    set.kpoints.push([v[0], v[1], v[2]]);
                    set.kweights.push(weight.trim_start_matches([' ', '=']).split_whitespace().next().and_then(fortran_float).unwrap_or(1.0));
                }
                if let Some(s) = set.eigen.last_mut() {
                    s.push(Vec::with_capacity(super::reserve_for(bands)));
                    k = s.len() - 1;
                }
                row = None;
            }
            Some(b'b') if t.starts_with("band") => {
                let e = t.split_once("energy").and_then(|(_, r)| fortran_float(r.split('#').next()?));
                let e = e.ok_or_else(|| bad(format!("bad band line '{}'", t.trim())))?;
                if let Some(s) = set.eigen.last_mut().and_then(|s| s.last_mut()) {
                    s.push(e);
                    band = s.len() - 1;
                }
                row = None;
            }
            Some(b'i') if fat.is_some() && t.starts_with("ion") => {
                // The table of weights ends in "tot"; that of the phases
                // does not.
                let names: Vec<&str> = t.split_whitespace().collect();
                let table = names.last() == Some(&"tot");
                if table && weights.is_none() {
                    let n = names.len() - 2;
                    let ls = column_ls(n).ok_or_else(|| bad(format!("{n} projected orbitals, an unknown layout")))?;
                    let mut w = Weights::new(n_comp, ls, if raw.noncollinear { 4 } else { 1 }, bands, nk);
                    w.add_spin();
                    weights = Some(w);
                }
                row = match (table, row) {
                    (true, r) => r.or(Some(0)),
                    _ => None,
                };
            }
            Some(c) if c.is_ascii_digit() => {
                let (Some(r), Some(w)) = (row.as_mut(), weights.as_mut()) else { continue };
                let (ion, channel) = (*r % n_ions.max(1), *r / n_ions.max(1));
                *r += 1;
                if channel == 1 && w.channels == 1 {
                    // Nothing beside the file said non-collinear; its
                    // second table does.
                    *w = w.with_channels(4);
                    raw.noncollinear = true;
                }
                let v = numbers(t).ok_or_else(|| bad(format!("bad projections '{}'", t.trim())))?;
                let spin = set.eigen.len().saturating_sub(1);
                for &c in comps.get(ion).map(Vec::as_slice).unwrap_or(&[]) {
                    // The last one is the row's total.
                    w.add_row(c, channel, (spin, band, k), v.get(1..v.len() - 1).unwrap_or(&[]));
                }
            }
            _ => {}
        }
    }
    if set.eigen.is_empty() || set.eigen.iter().any(|s| s.len() != nk || s.iter().any(|k| k.len() != bands)) {
        return Err(bad("the PROCAR is incomplete (did the run stop while writing it?)"));
    }
    set.weights = weights;
    // `beside` filled the k-point kind before the k-points were read.
    set.line_mode = raw.main.line_mode;
    set.divisions = raw.main.divisions;
    set.mesh = raw.main.mesh.take();
    raw.main = set;
    Ok(Some(raw))
}

/// The bands of an EIGENVAL or PROCAR; with `fat` also the projections,
/// for an EIGENVAL from the PROCAR beside it. None once `cancelled`.
pub fn parse_cancellable(path: &str, fat: Option<&Fat>, cancelled: &dyn Fn() -> bool) -> io::Result<Option<Bands>> {
    let p = Path::new(path);
    let mut raw = if is_procar(path) {
        let Some(raw) = read_procar(p, fat, cancelled)? else { return Ok(None) };
        raw
    } else {
        let mut raw = read_eigenval(p)?;
        if let Some(fat) = fat {
            let procar = procar_of(p);
            if !procar.is_file() {
                return Err(bad("no PROCAR beside this EIGENVAL: fat bands need one (LORBIT = 10 or 11 in the run)"));
            }
            let Some(pro) = read_procar(&procar, Some(fat), cancelled)? else { return Ok(None) };
            let same = pro.main.eigen.len() == raw.main.eigen.len()
                && pro.main.eigen.iter().flatten().flatten().count() == raw.main.eigen.iter().flatten().flatten().count()
                && pro.main.eigen.iter().flatten().flatten().zip(raw.main.eigen.iter().flatten().flatten()).all(|(a, b)| (a - b).abs() < 1e-3);
            if !same {
                return Err(bad("the PROCAR beside this EIGENVAL has other band energies: it is from another run"));
            }
            raw.main.weights = pro.main.weights;
            raw.noncollinear = pro.noncollinear;
            raw.picked = pro.picked;
        }
        raw
    };
    if fat.is_some() && raw.main.weights.is_none() {
        return Err(bad("this PROCAR has no projections"));
    }
    if raw.rec.is_none() {
        raw.notes.push(
            "no POSCAR or CONTCAR with this run's atoms beside the file: the cell is unknown, so distances along the \
             path are in fractional coordinates, not \u{c5}\u{207b}\u{b9}, and segments can have the wrong relative length"
                .into(),
        );
        let unit = 1.0 / (2.0 * std::f64::consts::PI);
        raw.rec = Some([[unit, 0.0, 0.0], [0.0, unit, 0.0], [0.0, 0.0, unit]]);
    }
    if raw.efermi.is_none() {
        raw.notes.push("no DOSCAR or OUTCAR beside the file: E_F is unknown, and energies are as VASP wrote them; type E_F in the window".into());
    }
    finish(raw, p, cancelled)
}

/// The PROCAR that goes with an EIGENVAL ("EIGENVAL_OPT" → "PROCAR_OPT").
fn procar_of(eigenval: &Path) -> PathBuf {
    let name = eigenval.file_name().and_then(|n| n.to_str()).unwrap_or("EIGENVAL");
    eigenval.with_file_name(if name.contains("EIGENVAL") { name.replace("EIGENVAL", "PROCAR") } else { "PROCAR".into() })
}

#[cfg(test)]
mod tests {
    use super::*;

    const OUTCAR: &str = "\
   VRHFIN =Fe:  d7 s1
   ions per type =               1
   ICHARG =      2    charge: 1-file 2-atom 10-const
   ISPIN  =      2    spin polarized calculation?
   LNONCOLLINEAR =      F non collinear calculations
   NELECT =       8.0000    total number of electrons
      direct lattice vectors                 reciprocal lattice vectors
    -1.415000000  1.415000000  1.415000000     0.000000000  0.353356890  0.353356890
     1.415000000 -1.415000000  1.415000000     0.353356890  0.000000000  0.353356890
     1.415000000  1.415000000 -1.415000000     0.353356890  0.353356890  0.000000000

 E-fermi :   1.0000     XC(G=0): -13.1339     alpha+bet :-13.6778

 spin component 1

 k-point     1 :       0.0000    0.0000    0.0000
  band No.  band energies     occupation
      1      -9.0000      1.00000

 E-fermi :   5.8442     XC(G=0): -13.1339     alpha+bet :-13.6778

 spin component 1

 k-point     1 :       0.0000    0.0000    0.0000
  band No.  band energies     occupation
      1      -2.5962      1.00000
      2       3.5430      1.00000

 k-point     2 :       0.0500    0.0000   -0.5000
  band No.  band energies     occupation
      1      -2.5000      1.00000
      2       3.4000      1.00000

 spin component 2

 k-point     1 :       0.0000    0.0000    0.0000
  band No.  band energies     occupation
      1      -2.4000      1.00000
      2       5.5000      1.00000

 k-point     2 :       0.0500    0.0000   -0.5000
  band No.  band energies     occupation
      1      -2.3000      1.00000
      2       5.6000      1.00000


--------------------------------------------------------------------------------------------------------
 soft charge-density along one line, spin component           1
";

    #[test]
    fn an_outcar_gives_the_last_steps_bands() {
        let path = std::env::temp_dir().join(format!("cview-outcar-{}", std::process::id()));
        std::fs::write(&path, OUTCAR).unwrap();
        let r = read_outcar(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!((r.efermi, r.nelect, r.icharg, r.noncollinear), (Some(5.8442), Some(8.0), Some(2), false));
        assert_eq!(r.main.eigen, vec![vec![vec![-2.5962, 3.5430], vec![-2.5, 3.4]], vec![vec![-2.4, 5.5], vec![-2.3, 5.6]]]);
        assert_eq!((r.main.kpoints[1], r.atoms), ([0.05, 0.0, -0.5], vec![("Fe".to_string(), 1)]));
        assert!((r.basis.unwrap()[0][0] + 1.415).abs() < 1e-12);
        crate::io::damage::check_text(OUTCAR, |t| {
            let p = std::env::temp_dir().join(format!("cview-outcar-bad-{}", std::process::id()));
            std::fs::write(&p, t).unwrap();
            let _ = read_outcar(&p);
        });
        std::fs::remove_file(std::env::temp_dir().join(format!("cview-outcar-bad-{}", std::process::id()))).ok();
    }
    use crate::model::orbital::Orbital;

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("cview_eigenval_{name}_{}", std::process::id()));
        std::fs::remove_dir_all(&d).ok();
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    const KS: [&str; 4] = ["  0.00000000 0.00000000 0.00000000", "  0.00000000-0.50000000 0.00000000", "  0.00000000-0.50000000 0.00000000", "  0.50000000-0.50000000 0.00000000"];

    fn energy(spin: usize, k: usize, b: usize) -> f64 {
        -1.0 + 2.0 * b as f64 + 0.1 * k as f64 + 0.01 * spin as f64
    }

    /// Γ–X–M of a simple cubic cell, 2 bands, H and two O.
    fn eigenval(spins: usize) -> String {
        let mut s = format!("    3    3    1    {spins}\n  0.1E+01  0.1E-09  0.1E-09  0.1E-09  0.5E-15\n  1.0E-004\n  CAR \n cubic\n      8      4      2\n");
        for (k, c) in KS.iter().enumerate() {
            s += &format!(" \n{}  0.2500000E+00\n", c.replace("00000 ", "00000E+00 ").replace("00000-", "00000E+00-"));
            for b in 0..2 {
                s += &match spins {
                    2 => format!("    {}  {:.6}  {:.6}   1.000000   1.000000\n", b + 1, energy(0, k, b), energy(1, k, b)),
                    _ => format!("    {}  {:.6}   1.000000\n", b + 1, energy(0, k, b)),
                };
            }
        }
        s
    }

    /// `tables`: 1, or 4 for non-collinear. H: s = 0.5; O: p_y = 0.1·band,
    /// and d_xy = 0.2 on the second O. Spin z is minus the weight.
    fn procar(spins: usize, tables: usize, phases: bool) -> String {
        let mut s = String::from("PROCAR lm decomposed\n");
        for spin in 0..spins {
            s += "# of k-points:    4         # of bands:    2         # of ions:    3\n\n";
            for (k, c) in KS.iter().enumerate() {
                s += &format!(" k-point     {} :  {c}     weight = 0.25000000\n\n", k + 1);
                for b in 0..2 {
                    s += &format!("band     {} # energy {:.8} # occ.  1.00000000\n \n", b + 1, energy(spin, k, b));
                    s += "ion      s     py     pz     px    dxy    dyz    dz2    dxz  x2-y2    tot\n";
                    for t in 0..tables {
                        let f = [1.0, 0.0, 0.0, -1.0][t];
                        let p = 0.1 * (b + 1) as f64 * f;
                        s += &format!("    1 {:6.3}  0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.500\n", 0.5 * f);
                        s += &format!("    2  0.000 {p:6.3}  0.000  0.000  0.000  0.000  0.000  0.000  0.000  0.100\n");
                        s += &format!("    3  0.000 {p:6.3}  0.000  0.000 {:6.3}  0.000  0.000  0.000  0.000  0.300\n", 0.2 * f);
                        s += "tot    0.500  0.200  0.000  0.000  0.200  0.000  0.000  0.000  0.000  0.900\n";
                    }
                    if phases {
                        s += "ion          s             py             pz             px\n    1  9.0 9.0 9.0 9.0\n    2  9.0 9.0 9.0 9.0\n    3  9.0 9.0 9.0 9.0\n";
                    }
                    s += "\n";
                }
            }
        }
        s
    }

    fn run(dir: &Path) {
        std::fs::write(dir.join("POSCAR"), "cubic\n1.0\n1 0 0\n0 1 0\n0 0 1\nH O\n1 2\nDirect\n0 0 0\n0.5 0.5 0\n0.5 0 0.5\n").unwrap();
        std::fs::write(dir.join("KPOINTS"), "path\n2\nLine-mode\nreciprocal\n0 0 0 \\Gamma\n0 -0.5 0 X\n\n0 -0.5 0 X\n0.5 -0.5 0 M\n").unwrap();
        std::fs::write(dir.join("OUTCAR"), "   ICHARG =     11    charge\n LNONCOLLINEAR =      F non collinear\n E-fermi :   0.4000     XC(G=0)\n E-fermi :   0.5000     XC(G=0)\n").unwrap();
    }

    #[test]
    fn eigenval_with_its_procar() {
        let d = tmp("pair");
        run(&d);
        let e = d.join("EIGENVAL");
        std::fs::write(&e, eigenval(2)).unwrap();
        let path = e.to_str().unwrap();
        assert!(is_eigenval(path) && !is_procar(path) && !crate::io::doscar::sniff(path));
        let read = |fat: Option<&Fat>| parse_cancellable(path, fat, &|| false);
        let b = read(None).unwrap().unwrap();
        assert_eq!((b.format, b.spins, b.bands(), b.kpoints.len()), ("VASP EIGENVAL", 2, 2, 4));
        assert!((b.energy[1][1][2] - energy(1, 2, 1)).abs() < 1e-6);
        assert_eq!(b.kpoints[3], [0.5, -0.5, 0.0], "touching numbers");
        assert_eq!(b.efermi, Some(0.5), "the OUTCAR's last");
        assert!((b.distance[3] - 2.0 * std::f64::consts::PI).abs() < 1e-9);
        assert_eq!(b.corners.iter().map(|c| c.1.as_str()).collect::<Vec<_>>(), vec!["\u{0393}", "X", "M"]);
        assert!(read(Some(&Fat::default())).unwrap_err().to_string().contains("no PROCAR"));
        // Fat bands, with the third atom on its own.
        std::fs::write(d.join("PROCAR"), procar(2, 1, true)).unwrap();
        let b = read(Some(&Fat { atoms: vec![2] })).unwrap().unwrap();
        let w = b.weights.as_ref().unwrap();
        assert!((w.get(1, Orbital::L(1), 0, (1, 1, 3)) - 0.4).abs() < 1e-6, "two O, phases passed over");
        assert!((w.get(2, Orbital::M(4), 0, (0, 0, 1)) - 0.2).abs() < 1e-6);
        assert_eq!(b.components.iter().map(|c| c.label.as_str()).collect::<Vec<_>>(), vec!["H", "O", "O3"]);
        // A PROCAR of another run is refused.
        std::fs::write(d.join("PROCAR"), procar(2, 1, false).replace("energy -1.0", "energy -1.5")).unwrap();
        assert!(read(Some(&Fat::default())).unwrap_err().to_string().contains("another run"));
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn procar_alone_and_non_collinear() {
        let d = tmp("ncl");
        let p = d.join("PROCAR");
        std::fs::write(&p, procar(1, 4, false)).unwrap();
        let path = p.to_str().unwrap();
        assert!(is_procar(path) && !is_eigenval(path));
        // Nothing beside it: the four tables say non-collinear.
        let b = parse_cancellable(path, Some(&Fat::default()), &|| false).unwrap().unwrap();
        let w = b.weights.as_ref().unwrap();
        assert_eq!((b.spins, w.channels, b.components.len()), (1, 4, 1));
        assert!((w.get(0, Orbital::L(0), 0, (0, 1, 2)) - 0.5).abs() < 1e-6);
        assert!((w.get(0, Orbital::L(0), 3, (0, 1, 2)) + 0.5).abs() < 1e-6);
        assert!((w.get(0, Orbital::L(0), 1, (0, 1, 2))).abs() < 1e-6);
        assert!(b.efermi.is_none() && b.notes.iter().any(|n| n.contains("cell is unknown")));
        // Plain bands need no projections; a cut file is an error.
        assert!(parse_cancellable(path, None, &|| false).unwrap().unwrap().weights.is_none());
        let text = procar(1, 4, false);
        std::fs::write(&p, &text[..text.len() / 2]).unwrap();
        assert!(parse_cancellable(path, None, &|| false).unwrap_err().to_string().contains("incomplete"));
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_mesh_and_the_self_consistent_run() {
        let d = tmp("scf");
        for sub in ["scf", "bands"] {
            std::fs::create_dir_all(d.join(sub)).unwrap();
            run(&d.join(sub));
        }
        // Four different k-points, so each has one set of energies.
        let mut text = eigenval(1);
        let third = text.rfind("  0.00000000E+00-0.5").unwrap();
        text.replace_range(third..third + 16, "  0.10000000E+00");
        let scf = d.join("scf/EIGENVAL");
        std::fs::write(&scf, &text).unwrap();
        std::fs::write(d.join("scf/KPOINTS"), "mesh\n0\nGamma\n4 4 4\n").unwrap();
        std::fs::write(d.join("scf/OUTCAR"), "   ICHARG =      2    charge\n LNONCOLLINEAR =      F non collinear\n E-fermi :   0.3500     XC(G=0)\n").unwrap();
        let e = parse_cancellable(scf.to_str().unwrap(), None, &|| false).unwrap_err().to_string();
        assert!(e.contains("Gamma mesh"), "{e}");
        let bands = d.join("bands/EIGENVAL");
        std::fs::write(&bands, &text).unwrap();
        let b = parse_cancellable(bands.to_str().unwrap(), None, &|| false).unwrap().unwrap();
        assert_eq!((b.efermi, b.reference()), (Some(0.5), 0.35));
        assert!(b.scf_efermi.unwrap().1.ends_with("scf/EIGENVAL"));
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn damaged_files_do_not_panic() {
        let dir = tmp("damage");
        run(&dir);
        std::fs::write(dir.join("EIGENVAL"), eigenval(2)).unwrap();
        std::fs::write(dir.join("PROCAR"), procar(2, 1, false)).unwrap();
        for name in ["EIGENVAL", "PROCAR", "KPOINTS", "OUTCAR", "POSCAR"] {
            let opened = dir.join(if name == "PROCAR" { "PROCAR" } else { "EIGENVAL" });
            crate::io::damage::check_at(&dir.join(name), 40, &|_| crate::io::damage::open(opened.to_str().unwrap()));
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
