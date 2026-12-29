// src/io/vasprun_bands.rs
//
// The band structure in a VASP `vasprun.xml`:
//
//   <atominfo> <array name="atoms">            element and type per ion
//   <kpoints> <generation param="listgenerated"> <i name="divisions">
//             <varray name="kpointlist">  <varray name="weights">
//   <structure name="initialpos"> <varray name="basis"> <varray name="rec_basis">
//   <calculation> <eigenvalues> <set comment="spin s"> <set comment="kpoint k">
//                   <r> E occ </r> per band
//                 <dos> <i name="efermi">
//                 <projected> <eigenvalues> (a copy) </eigenvalues>
//                   <array> <field> s py pz px … <set comment="spin1">
//                     <set comment="kpoint k"> <set comment="band b">
//                       <r> one row per ion </r>
//
// Read line by line. Without fat bands reading stops at <projected>; with
// them the projections (most of the file: ~500 MB for 47 ions, 234 bands,
// 280 k-points) are streamed and summed per atom type (and over the atoms
// the user chose) as they are read, so memory stays at the size of the
// result.
//
// VASP 6 with a KPOINTS_OPT puts that path first in <calculation>, as
// <dos comment="kpoints_opt">, <eigenvalues_kpoints_opt> (with its own
// <kpoints>) and <projected_kpoints_opt>; it is then what is plotted, with
// E_F from the self-consistent mesh of the same file. VASP 6.4.1 writes
// many of those projections as NaN, "*******" or numbers far above 1: what
// is not a number stays unknown, and a file with both is refused (the
// plain bands are fine).
//
// EIGENVAL and PROCAR (`io::eigenval`) give the same `Raw`, and share all
// that follows the reading: `to_bands`, labels and `find_scf`.
//
// Corner labels: a line-mode KPOINTS beside the file names them ("! X");
// otherwise the lattice's Setyawan–Curtarolo points, when the run's cell
// is the standard primitive cell (same reciprocal metric, so fractional
// coordinates agree). The symmetry used is the lattice's, not the atoms':
// a defect supercell keeps its host's path.
//
// E_F: a non-self-consistent run (ICHARG ≥ 10) works E_F out again from the
// path's k-points, which is off by 0.1 eV and more for a metal. The right
// one is in the self-consistent run whose CHGCAR it started from;
// `find_scf` looks for that run beside it.

use crate::io::sprkkr_dos::fortran_float;
use crate::model::bands::{path_geometry, pretty_label, BandComponent, Bands, Weights};
use crate::model::orbital::{atoms_text, column_ls};
use std::io::{self, BufRead};
use std::path::{Path, PathBuf};

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn inner(line: &str) -> Option<&str> {
    let start = line.find('>')? + 1;
    let end = line.rfind("</")?;
    (end >= start).then(|| line[start..end].trim())
}

/// The number in `comment="spin 2"`, `comment="spin1"`, `comment="band 7"`.
fn set_index(line: &str, what: &str) -> Option<usize> {
    let key = format!("comment=\"{what}");
    let rest = &line[line.find(&key)? + key.len()..];
    rest[..rest.find('"')?].trim().parse().ok()
}

fn numbers(line: &str, open: &str, close: &str) -> Option<Vec<f64>> {
    let t = line.trim().strip_prefix(open)?.strip_suffix(close)?;
    t.split_whitespace().map(number).collect()
}

/// A number as Fortran writes it; NaN for "*******", one too large for its
/// column.
pub(crate) fn number(s: &str) -> Option<f64> {
    if s.contains('*') { Some(f64::NAN) } else { fortran_float(s) }
}

fn vec3(line: &str) -> Option<[f64; 3]> {
    let v = numbers(line, "<v>", "</v>")?;
    (v.len() >= 3).then(|| [v[0], v[1], v[2]])
}

/// The fat-band projections to read: every atom type's, and those of the
/// atoms (from 0) the user chose as one more component.
#[derive(Clone, Debug, Default)]
pub struct Fat {
    pub atoms: Vec<usize>,
}

/// One set of k-points with its eigenvalues.
#[derive(Default, Clone)]
pub(crate) struct KSet {
    pub divisions: Option<usize>,
    pub line_mode: bool,
    /// An automatic mesh ("Gamma", "Monkhorst-Pack"), not a list.
    pub mesh: Option<String>,
    pub kpoints: Vec<[f64; 3]>,
    pub kweights: Vec<f64>,
    /// eigen[spin][k][band]
    pub eigen: Vec<Vec<Vec<f64>>>,
    pub weights: Option<Weights>,
}

#[derive(Default)]
pub(crate) struct Raw {
    pub format: &'static str,
    pub system: String,
    pub noncollinear: bool,
    pub icharg: Option<i64>,
    pub main: KSet,
    /// The KPOINTS_OPT path (VASP 6).
    pub opt: Option<KSet>,
    pub basis: Option<[[f64; 3]; 3]>,
    /// The cell of the last ionic step, which the eigenvalues belong to.
    pub last_basis: Option<[[f64; 3]; 3]>,
    pub rec: Option<[[f64; 3]; 3]>,
    /// Element and type of each ion; empty when unknown.
    pub atoms: Vec<(String, usize)>,
    pub efermi: Option<f64>,
    pub nelect: Option<f64>,
    /// The atoms of the last component of the weights, when chosen.
    pub picked: Vec<usize>,
    pub notes: Vec<String>,
}

impl Raw {
    /// The k-points to plot.
    fn set(&self) -> &KSet {
        self.opt.as_ref().unwrap_or(&self.main)
    }
}

/// The components each ion's projection is added to: its type, and the
/// chosen atoms' when it is one of them. Also their number.
pub(crate) fn ion_components(atoms: &[(String, usize)], n_ions: usize, fat: &Fat) -> (Vec<Vec<usize>>, usize) {
    let (g, of) = groups(atoms);
    let types = g.len().max(1);
    let of = (0..n_ions)
        .map(|i| {
            let mut v = vec![of.get(i).copied().unwrap_or(0)];
            if fat.atoms.contains(&i) {
                v.push(types);
            }
            v
        })
        .collect();
    (of, types + !fat.atoms.is_empty() as usize)
}

/// Groups of consecutive ions of one type: (element, count), and the group
/// of each ion.
fn groups(atoms: &[(String, usize)]) -> (Vec<(String, usize)>, Vec<usize>) {
    let mut g: Vec<(String, usize, usize)> = Vec::new();
    let mut of = Vec::with_capacity(atoms.len());
    for (el, ty) in atoms {
        match g.last_mut() {
            Some(last) if last.2 == *ty && last.0 == *el => last.1 += 1,
            _ => g.push((el.clone(), 1, *ty)),
        }
        of.push(g.len() - 1);
    }
    let clean = |e: &str| e.split(['_', '/']).next().unwrap_or(e).to_string();
    (g.into_iter().map(|(e, n, _)| (clean(&e), n)).collect(), of)
}

fn read(r: impl BufRead, fat: Option<&Fat>, cancelled: &dyn Fn() -> bool) -> io::Result<Option<Raw>> {
    #[derive(PartialEq, Clone, Copy)]
    enum At {
        Head,
        Atoms,
        KList,
        KWeights,
        Basis,
        Rec,
        Eigen,
        Projected,
        /// Passing over everything up to a closing tag.
        Skip(&'static str),
    }
    let mut out = Raw { format: "VASP vasprun.xml", picked: fat.map(|f| f.atoms.clone()).unwrap_or_default(), ..Default::default() };
    let mut at = At::Head;
    let mut in_kpoints = false;
    let mut in_projected = false;
    // Inside the KPOINTS_OPT blocks: what is read belongs to `opt`.
    let mut in_opt = false;
    // Inside <projected>, the copy of the eigenvalues before the projections.
    let mut in_copy = false;
    let (mut spin, mut kpt, mut band, mut ion) = (0usize, 0usize, 0usize, 0usize);
    let mut rows3: Vec<[f64; 3]> = Vec::new();
    // Projections: the number of columns, and each ion's components.
    let mut fields = 0usize;
    let mut ion_comp: Vec<Vec<usize>> = Vec::new();
    for (n, line) in r.lines().enumerate() {
        if n % 8192 == 0 && cancelled() {
            return Ok(None);
        }
        let line = line?;
        let t = line.trim_start();
        let set = if in_opt { out.opt.get_or_insert_with(KSet::default) } else { &mut out.main };
        match at {
            At::Skip(end) => {
                if t.starts_with(end) {
                    at = At::Head;
                }
            }
            At::Head => {
                if in_copy {
                    in_copy = !t.starts_with("</eigenvalues>");
                    continue;
                }
                if t.starts_with("<i ") {
                    let Some(v) = inner(t) else { continue };
                    let truthy = v.trim_start_matches('.').starts_with(['T', 't']);
                    if t.contains("name=\"LNONCOLLINEAR\"") || t.contains("name=\"LSORBIT\"") {
                        out.noncollinear |= truthy;
                    } else if t.contains("name=\"ICHARG\"") {
                        out.icharg = v.parse().ok();
                    } else if t.contains("name=\"NELECT\"") {
                        out.nelect = fortran_float(v);
                    } else if t.contains("name=\"SYSTEM\"") && out.system.is_empty() {
                        out.system = v.to_string();
                    } else if t.contains("name=\"divisions\"") && in_kpoints {
                        set.divisions = v.split_whitespace().next().and_then(|x| x.parse().ok());
                    } else if t.contains("name=\"efermi\"") {
                        out.efermi = fortran_float(v);
                    }
                } else if t.starts_with("<kpoints>") {
                    in_kpoints = true;
                } else if t.starts_with("</kpoints>") {
                    in_kpoints = false;
                } else if t.starts_with("<generation") && in_kpoints {
                    set.line_mode = t.contains("listgenerated");
                    set.mesh = ["Gamma", "Monkhorst-Pack", "Auto"].iter().find(|m| t.contains(&format!("param=\"{m}\""))).map(|m| m.to_string());
                } else if t.starts_with("<varray name=\"kpointlist\"") && in_kpoints {
                    set.kpoints.clear();
                    at = At::KList;
                } else if t.starts_with("<varray name=\"weights\"") && in_kpoints {
                    set.kweights.clear();
                    at = At::KWeights;
                } else if t.starts_with("<varray name=\"basis\"") {
                    rows3.clear();
                    at = At::Basis;
                } else if t.starts_with("<varray name=\"rec_basis\"") && out.rec.is_none() {
                    rows3.clear();
                    at = At::Rec;
                } else if t.starts_with("<array name=\"atoms\"") {
                    at = At::Atoms;
                } else if t.starts_with("<dos comment=\"kpoints_opt\"") {
                    // Its E_F is the path's; the run's own follows.
                    at = At::Skip("</dos>");
                } else if t.starts_with("<eigenvalues_kpoints_opt") {
                    in_opt = true;
                } else if t.starts_with("</eigenvalues_kpoints_opt") {
                    in_opt = false;
                } else if t.starts_with("<projected_kpoints_opt") {
                    if fat.is_some() {
                        (in_opt, in_projected, fields) = (true, true, 0);
                    } else {
                        at = At::Skip("</projected_kpoints_opt");
                    }
                } else if t.starts_with("<eigenvalues>") && in_projected {
                    in_copy = true;
                } else if t.starts_with("<eigenvalues>") {
                    set.eigen.clear();
                    at = At::Eigen;
                } else if t.starts_with("<projected>") {
                    if fat.is_none() || out.opt.as_ref().is_some_and(|o| o.weights.is_some()) {
                        break;
                    }
                    (in_projected, fields) = (true, 0);
                } else if in_projected && t.starts_with("<field>") {
                    fields += 1;
                } else if let (true, true, Some(fat)) = (in_projected && fields > 0, t.starts_with("<set>"), fat) {
                    // The projection array starts.
                    let ls = column_ls(fields).ok_or_else(|| bad(format!("{fields} projected orbitals, an unknown layout")))?;
                    let (of, n) = ion_components(&out.atoms, out.atoms.len(), fat);
                    ion_comp = of;
                    let bands = set.eigen.first().and_then(|s| s.first()).map_or(0, |k| k.len());
                    let channels = if out.noncollinear { 4 } else { 1 };
                    let mut w = Weights::new(n, ls, channels, bands, set.kpoints.len());
                    for _ in 0..set.eigen.len().max(1) {
                        w.add_spin();
                    }
                    set.weights = Some(w);
                    at = At::Projected;
                }
            }
            At::Atoms => {
                if let Some(rc) = t.strip_prefix("<rc>") {
                    let cells: Vec<&str> = rc.split("<c>").skip(1).map(|c| c.split("</c>").next().unwrap_or("").trim()).collect();
                    if let [el, ty, ..] = cells.as_slice() {
                        out.atoms.push((el.to_string(), ty.parse().unwrap_or(0)));
                    }
                } else if t.starts_with("</array>") {
                    at = At::Head;
                }
            }
            At::KList | At::KWeights | At::Basis | At::Rec => {
                if t.starts_with("</varray>") {
                    match at {
                        At::Basis if rows3.len() == 3 => {
                            let b = [rows3[0], rows3[1], rows3[2]];
                            out.basis.get_or_insert(b);
                            out.last_basis = Some(b);
                        }
                        At::Rec if rows3.len() == 3 => out.rec = Some([rows3[0], rows3[1], rows3[2]]),
                        _ => {}
                    }
                    at = At::Head;
                } else if at == At::KWeights {
                    if let Some(v) = numbers(t, "<v>", "</v>") {
                        set.kweights.push(v.first().copied().unwrap_or(0.0));
                    }
                } else if let Some(v) = vec3(t) {
                    if at == At::KList {
                        set.kpoints.push(v);
                    } else {
                        rows3.push(v);
                    }
                }
            }
            At::Eigen => {
                if t.starts_with("</eigenvalues>") {
                    at = At::Head;
                } else if t.starts_with("<set comment=\"spin") {
                    spin = set_index(t, "spin").unwrap_or(1).max(1) - 1;
                    super::make_room(&mut set.eigen, spin)?;
                } else if t.starts_with("<set comment=\"kpoint") {
                    if let Some(s) = set.eigen.get_mut(spin) {
                        s.push(Vec::new());
                    }
                } else if let Some(v) = numbers(t, "<r>", "</r>") {
                    if let Some(k) = set.eigen.get_mut(spin).and_then(|s| s.last_mut()) {
                        k.push(v.first().copied().unwrap_or(f64::NAN));
                    }
                }
            }
            At::Projected => {
                if t.starts_with("</projected>") {
                    break;
                } else if t.starts_with("</projected_kpoints_opt") {
                    (at, in_opt, in_projected) = (At::Head, false, false);
                } else if t.starts_with("<set comment=\"spin") {
                    spin = set_index(t, "spin").unwrap_or(1).max(1) - 1;
                } else if t.starts_with("<set comment=\"kpoint") {
                    kpt = set_index(t, "kpoint").unwrap_or(1).max(1) - 1;
                } else if t.starts_with("<set comment=\"band") {
                    band = set_index(t, "band").unwrap_or(1).max(1) - 1;
                    ion = 0;
                } else if t.starts_with("<r>") {
                    // Non-collinear: the four sets are the weight and the
                    // spin along x, y, z.
                    let (s, ch) = if out.noncollinear { (0, spin) } else { (spin, 0) };
                    if let (Some(v), Some(w), Some(comps)) = (numbers(t, "<r>", "</r>"), set.weights.as_mut(), ion_comp.get(ion)) {
                        for &c in comps {
                            w.add_row(c, ch, (s, band, kpt), &v);
                        }
                    }
                    ion += 1;
                }
            }
        }
    }
    Ok(Some(out))
}

/// A line-mode KPOINTS file's corner points (fractional, when the file is
/// in reciprocal coordinates) with labels.
fn kpoints_file_labels(file: &Path) -> Vec<([f64; 3], String)> {
    let Ok(text) = std::fs::read_to_string(file) else { return Vec::new() };
    let lines: Vec<&str> = text.lines().collect();
    let line_mode = lines.get(2).is_some_and(|l| l.trim_start().to_lowercase().starts_with('l'));
    let reciprocal = lines.get(3).is_some_and(|l| l.trim_start().to_lowercase().starts_with('r'));
    if !line_mode || !reciprocal {
        return Vec::new();
    }
    lines
        .iter()
        .skip(4)
        .filter_map(|l| {
            // "0.5 0.0 0.0 ! X", or with the label as a fourth column.
            let v: Vec<f64> = l.split_whitespace().take(3).map_while(fortran_float).collect();
            let label = match l.split_once(['!', '#']) {
                Some((_, label)) => label.trim(),
                None => l.split_whitespace().nth(3).filter(|t| fortran_float(t).is_none()).unwrap_or(""),
            };
            (v.len() >= 3 && !label.is_empty()).then(|| ([v[0], v[1], v[2]], pretty_label(label)))
        })
        .collect()
}

/// The special points (Setyawan–Curtarolo) of the lattice with vectors
/// `basis` (Å, rows), in its own reciprocal basis, and their images under the
/// lattice's symmetry.
pub(crate) fn standard_labels(basis: &[[f64; 3]; 3]) -> Vec<([f64; 3], String)> {
    use crate::model::structure::{Atom, Structure};
    let lattice_only = Structure {
        lattice: *basis,
        atoms: vec![Atom { element: "H".into(), position: [0.0; 3], original_index: 0, oxidation: None, occupancy: 1.0, magmom: None }],
        formula: String::new(),
        is_periodic: true,
    };
    // Strict: a slightly distorted lattice has its own points, not those of
    // the more symmetric one nearby.
    crate::physics::analysis::kpath::special_points_of_cell(&lattice_only, crate::physics::analysis::symmetry::STRICT_TOLERANCE)
        .into_iter()
        .map(|(k, label)| (k, pretty_label(&label)))
        .collect()
}

/// The label of `k` among `known` (equal up to a reciprocal lattice vector).
pub(crate) fn label_of(k: &[f64; 3], known: &[([f64; 3], String)]) -> Option<String> {
    known
        .iter()
        .find(|(p, _)| (0..3).all(|i| {
            let d = k[i] - p[i];
            (d - d.round()).abs() < 2e-3
        }))
        .map(|(_, l)| l.clone())
}

/// How far (eV) the band energies below E_F of a band run and a
/// self-consistent run of the same crystal differ at most, at the k-points
/// both have. None for another cell, atoms or spins, or no common k-point:
/// then nothing can be said.
fn difference(bands: &Raw, scf: &Raw) -> Option<f64> {
    let (Some(a), Some(b)) = (bands.basis, scf.last_basis) else { return None };
    let close = a.iter().flatten().zip(b.iter().flatten()).all(|(x, y)| (x - y).abs() < 1e-3);
    if !close || bands.atoms != scf.atoms || bands.noncollinear != scf.noncollinear || bands.set().eigen.len() != scf.main.eigen.len() {
        return None;
    }
    let ef = scf.efermi?;
    let (bands, scf) = (bands.set(), &scf.main);
    let mut largest: Option<f64> = None;
    for (i, k) in bands.kpoints.iter().enumerate() {
        let Some(j) = scf.kpoints.iter().position(|q| {
            (0..3).all(|x| {
                let d = k[x] - q[x];
                // An OUTCAR has four decimals.
                (d - d.round()).abs() < 1e-4
            })
        }) else {
            continue;
        };
        for (s, t) in bands.eigen.iter().zip(&scf.eigen) {
            let (x, y) = (s.get(i)?, t.get(j)?);
            for (e, f) in x.iter().zip(y).filter(|(_, f)| **f < ef) {
                largest = Some(largest.unwrap_or(0.0).max((e - f).abs()));
            }
        }
    }
    largest
}

/// Two runs whose bands agree this well have the same potential, eV.
const SAME_POTENTIAL: f64 = 0.02;

/// The self-consistent run of a band run: E_F, file, and each band's range
/// on its k-mesh.
#[derive(Default)]
pub(crate) struct Scf {
    pub efermi: f64,
    pub file: PathBuf,
    pub ranges: Vec<Vec<(f64, f64)>>,
}

/// The self-consistent run a band run at `path` started from.
/// Looked for beside it, in the folder above and in that folder's other
/// subfolders: every vasprun.xml, or the EIGENVAL of a folder without one,
/// or its OUTCAR when it has neither.
/// Of several, the newest no later than the band run.
pub(crate) fn find_scf(path: &Path, bands: &Raw, notes: &mut Vec<String>, cancelled: &dyn Fn() -> bool) -> Option<Scf> {
    if bands.atoms.is_empty() {
        return None;
    }
    let path = path.canonicalize().ok()?;
    let own = path.parent()?;
    // A run of this crystal whose bands are others.
    let mut refused: Option<(f64, PathBuf)> = None;
    let mut dirs = vec![own.to_path_buf()];
    if let Some(up) = own.parent() {
        dirs.push(up.to_path_buf());
        let mut subs: Vec<PathBuf> =
            std::fs::read_dir(up).into_iter().flatten().flatten().map(|e| e.path()).filter(|p| p != own && p.is_dir()).take(200).collect();
        subs.sort();
        dirs.extend(subs);
    }
    let when = |p: &Path| std::fs::metadata(p).and_then(|m| m.modified()).ok();
    let t0 = when(&path)?;
    let mut best: Option<(std::time::SystemTime, Scf)> = None;
    for dir in dirs {
        let mut files: Vec<PathBuf> = std::fs::read_dir(&dir)
            .into_iter()
            .flatten()
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.contains("vasprun") && n.ends_with(".xml")))
            .collect();
        if files.is_empty() {
            files.extend(["EIGENVAL", "OUTCAR"].map(|n| dir.join(n)).into_iter().find(|p| p.is_file()));
        }
        for p in files {
            if cancelled() {
                return None;
            }
            let Some(t) = when(&p).filter(|t| p != path && *t <= t0) else { continue };
            if best.as_ref().is_some_and(|b| b.0 >= t) {
                continue;
            }
            let raw = if p.extension().is_some_and(|e| e == "xml") {
                if !self_consistent_with(&p, &bands.atoms) {
                    continue;
                }
                let Ok(f) = std::fs::File::open(&p) else { continue };
                read(io::BufReader::with_capacity(1 << 20, f), None, cancelled).ok().flatten()
            } else if p.ends_with("OUTCAR") {
                crate::io::eigenval::read_outcar(&p).ok().filter(|r| r.icharg.is_some_and(|c| c < 10) && r.atoms == bands.atoms)
            } else {
                crate::io::eigenval::read_eigenval(&p).ok().filter(|r| r.icharg.is_some_and(|c| c < 10) && r.atoms == bands.atoms)
            };
            let Some(raw) = raw else { continue };
            let Some(off) = difference(bands, &raw) else { continue };
            if off > SAME_POTENTIAL {
                if refused.as_ref().is_none_or(|r| off < r.0) {
                    refused = Some((off, p));
                }
                continue;
            }
            if let Some(ef) = raw.efermi {
                let bands = raw.main.eigen.first().and_then(|s| s.first()).map_or(0, Vec::len);
                let of = |s: &Vec<Vec<f64>>| (0..bands).map(|b| s.iter().filter_map(|k| k.get(b).copied()).collect()).collect::<Vec<Vec<f64>>>();
                let ranges = crate::physics::analysis::band_gap::ranges(&raw.main.eigen.iter().map(of).collect::<Vec<_>>());
                best = Some((t, Scf { efermi: ef, file: p, ranges }));
            }
        }
    }
    if let (None, Some((off, p))) = (&best, refused.filter(|r| r.0 < 1.0)) {
        notes.push(format!(
            "the self-consistent run {} is of this crystal, but its band energies differ from these by up to {off:.2} eV at \
             k-points both have, so its E_F was not taken. If this run started from its CHGCAR, the CHGCAR lacked part of the \
             PAW occupancies: with d or f electrons the self-consistent run needs LMAXMIX = 4 (d) or 6 (f)",
            p.display()
        ));
    }
    best.map(|b| b.1)
}

/// From the head of a vasprun.xml: a self-consistent run (ICHARG < 10) of
/// these atoms. Reads no eigenvalues, so a folder of other runs is cheap.
fn self_consistent_with(path: &Path, atoms: &[(String, usize)]) -> bool {
    use std::io::Read;
    let Ok(f) = std::fs::File::open(path) else { return false };
    let mut head = String::new();
    for l in io::BufReader::new(f.take(64 << 20)).lines().map_while(Result::ok) {
        if l.trim_start().starts_with("<calculation") {
            break;
        }
        head.push_str(&l);
        head.push('\n');
    }
    match read(head.as_bytes(), None, &|| false) {
        Ok(Some(raw)) => raw.icharg.is_some_and(|c| c < 10) && raw.atoms == atoms,
        _ => false,
    }
}

/// The band with the largest weight summed over the first `types`
/// components, and that weight (of what is a number).
fn heaviest(w: &Weights, types: usize) -> Option<(usize, f64)> {
    let mut best: Option<(usize, f64)> = None;
    let mut sum = vec![0.0f32; w.nk];
    for s in 0..w.spins() {
        for b in 0..w.bands {
            sum.fill(0.0);
            for c in 0..types.min(w.n_comp) {
                for m in 0..w.ls.len() {
                    let i = w.index((c, m, 0), (s, b, 0));
                    sum.iter_mut().zip(&w.data[i..i + w.nk]).filter(|(_, x)| x.is_finite()).for_each(|(a, x)| *a += x);
                }
            }
            let top = sum.iter().copied().fold(0.0, f32::max) as f64;
            if best.is_none_or(|x| top > x.1) {
                best = Some((b, top));
            }
        }
    }
    best
}

pub(crate) fn to_bands(raw: Raw, dir: Option<&Path>, scf: Option<Scf>) -> io::Result<Bands> {
    let Raw { format, system, noncollinear, icharg, main, opt, basis, rec, atoms, efermi, nelect, picked, mut notes, .. } = raw;
    let from_opt = opt.is_some();
    let KSet { divisions, line_mode, mesh, mut kpoints, kweights, mut eigen, mut weights } = opt.unwrap_or(main);
    if eigen.is_empty() || eigen[0].is_empty() {
        return Err(bad("this file has no eigenvalues (the run stopped before writing them?)"));
    }
    let nk = eigen[0].len();
    if kpoints.len() != nk {
        return Err(bad(format!("{} k-points listed but eigenvalues for {nk}", kpoints.len())));
    }
    let rec = rec.ok_or_else(|| bad("no reciprocal basis (rec_basis) in the file"))?;

    // A hybrid band run lists the SCF mesh (weighted) then the path (weight
    // 0): keep the path.
    let path: Vec<usize> = if kweights.len() == nk && kweights.contains(&0.0) && kweights.iter().any(|w| *w > 0.0) {
        notes.push("k-points with weight 0 (the band path of a hybrid-functional run) are plotted; the weighted SCF mesh is left out".into());
        (0..nk).filter(|&k| kweights[k] == 0.0).collect()
    } else {
        (0..nk).collect()
    };
    if let (Some(kind), true) = (&mesh, path.len() == nk) {
        return Err(bad(format!(
            "no band path in this file: its {nk} k-points are a {kind} mesh, not a line.\n\
             For bands, run VASP again from this run's CHGCAR with ICHARG = 11 and a line-mode KPOINTS"
        )));
    }
    if path.len() != nk {
        kpoints = path.iter().map(|&k| kpoints[k]).collect();
        for s in eigen.iter_mut() {
            *s = path.iter().map(|&k| s[k].clone()).collect();
        }
        weights = weights.map(|w| w.take_k(&path));
    }
    let nk = kpoints.len();
    let bands = eigen[0][0].len();
    if eigen.iter().any(|s| s.len() != nk || s.iter().any(|k| k.len() != bands)) {
        return Err(bad("the eigenvalues are incomplete (did the run stop while writing them?)"));
    }
    // [spin][k][band] → [spin][band][k]
    let energy: Vec<Vec<Vec<f64>>> = eigen.iter().map(|s| (0..bands).map(|b| s.iter().map(|k| k[b]).collect()).collect()).collect();

    // Points per segment: in the file, except for a KPOINTS_OPT path, whose
    // own file beside it has them.
    let kfile = if from_opt { "KPOINTS_OPT" } else { "KPOINTS" };
    let of_file = || -> Option<usize> {
        let text = std::fs::read_to_string(dir?.join(kfile)).ok()?;
        let l: Vec<&str> = text.lines().map(str::trim).collect();
        l.get(2)?.to_lowercase().starts_with('l').then(|| l[1].split_whitespace().next()?.parse().ok())?
    };
    let segment = if line_mode { divisions } else { None }.or_else(|| of_file().filter(|_| from_opt));
    let (distance, jump, corner_idx) = path_geometry(&kpoints, &rec, segment);

    // A mesh's points do not run along lines, or carry unequal weights.
    let repeats = kpoints.windows(2).any(|k| k[0] == k[1]);
    let uneven = path.iter().any(|&k| kweights.get(k) != kweights.get(path[0]));
    let scattered = !repeats && (uneven || crate::model::bands::is_scattered(&kpoints));

    // Corner labels.
    let mut known = dir.map(|d| kpoints_file_labels(&d.join(kfile))).unwrap_or_default();
    let from_file = !known.is_empty();
    if known.is_empty() {
        if let Some(b) = basis.as_ref() {
            known = standard_labels(b);
        }
    }
    let name = |k: usize| label_of(&kpoints[k], &known).unwrap_or_default();
    let corners: Vec<(usize, String)> = corner_idx
        .iter()
        .map(|&k| {
            let here = name(k);
            if jump.get(k + 1).copied().unwrap_or(false) {
                (k, format!("{}|{}", here, name(k + 1)))
            } else {
                (k, here)
            }
        })
        .collect();
    if corners.iter().all(|c| c.1.is_empty() || c.1 == "|") {
        notes.push(format!(
            "the path's corner points are not named: no line-mode {kfile} beside the file, and none of them is a \
             standard (Setyawan–Curtarolo) point of this lattice"
        ));
    } else if !from_file {
        notes.push("corner points named from the lattice's standard (Setyawan–Curtarolo) points".into());
    }
    if !line_mode && path.len() == nk && scattered {
        notes.push("the k-points look like a mesh, not a path: the plot runs through them in file order".into());
    }
    let broken = weights.as_ref().map_or(0, |w| w.broken);
    let heavy = weights.as_ref().and_then(|w| heaviest(w, groups(&atoms).0.len().max(1))).filter(|h| h.1 > 2.0);
    if let (true, Some((_, weight))) = (broken > 0, heavy) {
        return Err(bad(format!(
            "the projections in this file are broken, so it has no fat bands to show: {broken} are not numbers and others \
             add up to {weight:.1}, where a state has at most about 1 (VASP 6.4.1 writes this for KPOINTS_OPT; a run with \
             ICHARG = 11 and the path in KPOINTS gives sound ones). The bands themselves are not affected"
        )));
    }
    if broken > 0 {
        notes.push(format!("{broken} of the projections in the file are not numbers: fat-band ribbons that need them are left out"));
    }
    if icharg.is_some_and(|c| c >= 10) && scf.is_none() {
        notes.push(format!(
            "non-self-consistent run (ICHARG = {}): the file's E_F was found from these k-points and can differ \
             from the self-consistent run's, which was not found beside it; type that E_F in the window to measure from it",
            icharg.unwrap_or(11)
        ));
    }
    if let Some(Scf { efermi: ef, file: from, .. }) = &scf {
        notes.push(format!(
            "energies are measured from E_F = {ef} eV of the self-consistent run {}; this run's own E_F ({} eV) comes \
             from the path's k-points only",
            from.display(),
            efermi.map_or("none".to_string(), |e| e.to_string())
        ));
    }
    if let Some((band, weight)) = heavy {
        notes.push(format!(
            "band {} has a projected weight of {weight:.1}, where a normalised state has at most about 1: it is probably a \
             ghost state of a pseudopotential (POTCAR), not a real band",
            band + 1
        ));
    }
    let (mut g, _) = groups(&atoms);
    if g.is_empty() {
        g.push(("All atoms".into(), weights.as_ref().map_or(0, |_| 1)));
    }
    let mut components: Vec<BandComponent> = Vec::new();
    let mut add = |label: String, atoms: usize, picked: Vec<usize>| {
        let columns = weights.as_ref().map_or(Vec::new(), |w| w.columns_of(components.len()));
        let mut ls: Vec<usize> = weights.as_ref().map_or(Vec::new(), |w| columns.iter().map(|&m| w.ls[m]).collect());
        ls.dedup();
        components.push(BandComponent { label, atoms, ls, columns, picked });
    };
    for (i, (el, n)) in g.iter().enumerate() {
        let label = if g.iter().filter(|x| x.0 == *el).count() > 1 {
            format!("{el} #{}", g[..=i].iter().filter(|x| x.0 == *el).count())
        } else {
            el.clone()
        };
        add(label, *n, Vec::new());
    }
    let elements: Vec<String> = groups(&atoms).1.iter().map(|&i| g[i].0.clone()).collect();
    if !picked.is_empty() && weights.is_some() {
        let label = match picked.as_slice() {
            [a] => format!("{}{}", elements.get(*a).map_or("atom ", String::as_str), a + 1),
            many => format!("atoms {}", atoms_text(many)),
        };
        add(label, picked.len(), picked.clone());
    }
    debug_assert!(!noncollinear || weights.as_ref().is_none_or(|w| w.channels == 4));
    Ok(Bands {
        format,
        system: if system == "unknown system" { String::new() } else { system },
        efermi,
        scf_ranges: scf.as_ref().map(|s| s.ranges.clone()),
        scf_efermi: scf.map(|s| (s.efermi, s.file)),
        electrons: nelect,
        noncollinear,
        spins: energy.len(),
        kpoints,
        distance,
        jump,
        corners,
        energy,
        weights,
        components,
        elements,
        notes,
    })
}

/// Read the bands of a vasprun.xml; with `fat` also the fat-band weights
/// (streams the whole file). None once `cancelled`.
pub fn parse_cancellable(path: &str, fat: Option<&Fat>, cancelled: &dyn Fn() -> bool) -> io::Result<Option<Bands>> {
    let f = std::fs::File::open(path)?;
    let Some(raw) = read(io::BufReader::with_capacity(1 << 20, f), fat, cancelled)? else { return Ok(None) };
    if fat.is_some() && raw.set().weights.is_none() {
        return Err(bad("this vasprun.xml has no projections (fat bands need LORBIT = 10 or 11 in the run)"));
    }
    finish(raw, Path::new(path), cancelled)
}

/// From a read file to its bands: the self-consistent E_F, labels, names.
pub(crate) fn finish(raw: Raw, path: &Path, cancelled: &dyn Fn() -> bool) -> io::Result<Option<Bands>> {
    let mut found = Vec::new();
    let scf = if raw.icharg.is_some_and(|c| c >= 10) { find_scf(path, &raw, &mut found, cancelled) } else { None };
    if cancelled() {
        return Ok(None);
    }
    let mut b = to_bands(raw, path.parent(), scf)?;
    b.notes.append(&mut found);
    if b.system.is_empty() {
        b.system = path.parent().and_then(|d| d.file_name()).map(|d| d.to_string_lossy().to_string()).unwrap_or_default();
    }
    Ok(Some(b))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::orbital::Orbital;

    /// Simple cubic, a = 1 Å: Γ–X–M in line mode (2 divisions), 2 spins,
    /// 2 bands, one H and two O (two types), LORBIT 11 rows.
    fn sample() -> String {
        let mut s = String::from("<modeling>\n <incar>\n  <i type=\"int\" name=\"ICHARG\">    11</i>\n </incar>\n");
        s.push_str(" <kpoints>\n  <generation param=\"listgenerated\">\n   <i name=\"divisions\" type=\"int\">       2 </i>\n  </generation>\n");
        s.push_str("  <varray name=\"kpointlist\" >\n");
        for k in ["0 0 0", "0 0.5 0", "0 0.5 0", "0.5 0.5 0"] {
            s.push_str(&format!("   <v> {k} </v>\n"));
        }
        s.push_str("  </varray>\n  <varray name=\"weights\" >\n");
        for _ in 0..4 {
            s.push_str("   <v> 0.25 </v>\n");
        }
        s.push_str("  </varray>\n </kpoints>\n <atominfo>\n  <array name=\"atoms\" >\n   <set>\n");
        s.push_str("    <rc><c>H</c><c>   1</c></rc>\n    <rc><c>O</c><c>   2</c></rc>\n    <rc><c>O</c><c>   2</c></rc>\n   </set>\n  </array>\n </atominfo>\n");
        s.push_str(" <structure name=\"initialpos\" >\n  <crystal>\n   <varray name=\"basis\" >\n    <v> 1 0 0 </v>\n    <v> 0 1 0 </v>\n    <v> 0 0 1 </v>\n   </varray>\n");
        s.push_str("   <varray name=\"rec_basis\" >\n    <v> 1 0 0 </v>\n    <v> 0 1 0 </v>\n    <v> 0 0 1 </v>\n   </varray>\n  </crystal>\n </structure>\n");
        s.push_str(" <calculation>\n  <eigenvalues>\n   <array>\n    <set>\n");
        for sp in 1..=2 {
            s.push_str(&format!("     <set comment=\"spin {sp}\">\n"));
            for k in 1..=4 {
                s.push_str(&format!("      <set comment=\"kpoint {k}\">\n"));
                for b in 0..2 {
                    s.push_str(&format!("       <r> {:.4} 1.0000 </r>\n", -1.0 + 2.0 * b as f64 + 0.1 * k as f64 + 0.01 * sp as f64));
                }
                s.push_str("      </set>\n");
            }
            s.push_str("     </set>\n");
        }
        s.push_str("    </set>\n   </array>\n  </eigenvalues>\n  <dos>\n   <i name=\"efermi\">      0.5 </i>\n  </dos>\n  <projected>\n   <eigenvalues>\n    <array>\n     <field>eigene</field>\n     <field>occ</field>\n     <set>\n      <set comment=\"spin 1\">\n       <set comment=\"kpoint 1\">\n        <r> 9 9 </r>\n       </set>\n      </set>\n     </set>\n    </array>\n   </eigenvalues>\n   <array>\n");
        for f in ["s", "py", "pz", "px", "dxy", "dyz", "dz2", "dxz", "x2-y2"] {
            s.push_str(&format!("    <field>{f}</field>\n"));
        }
        s.push_str("    <set>\n");
        for sp in 1..=2 {
            s.push_str(&format!("     <set comment=\"spin{sp}\">\n"));
            for k in 1..=4 {
                s.push_str(&format!("      <set comment=\"kpoint {k}\">\n"));
                for b in 1..=2 {
                    s.push_str(&format!("       <set comment=\"band {b}\">\n"));
                    // H: s = 0.5; each O: px = py = pz = 0.1·band.
                    s.push_str("        <r> 0.5 0 0 0 0 0 0 0 0 </r>\n");
                    let p = 0.1 * b as f64;
                    for _ in 0..2 {
                        s.push_str(&format!("        <r> 0 {p} {p} {p} 0 0 0 0 0 </r>\n"));
                    }
                    s.push_str("       </set>\n");
                }
                s.push_str("      </set>\n");
            }
            s.push_str("     </set>\n");
        }
        s.push_str("    </set>\n   </array>\n  </projected>\n </calculation>\n</modeling>\n");
        s
    }

    #[test]
    fn bands_path_and_fat_weights() {
        let raw = read(io::Cursor::new(sample()), Some(&Fat::default()), &|| false).unwrap().unwrap();
        let b = to_bands(raw, None, None).unwrap();
        assert_eq!((b.spins, b.bands(), b.kpoints.len()), (2, 2, 4));
        assert_eq!(b.efermi, Some(0.5));
        assert!((b.energy[1][1][2] - (1.0 + 0.3 + 0.02)).abs() < 1e-9);
        // Γ–X–M: |ΓX| = π, |XM| = π (a = 1 Å).
        let pi = std::f64::consts::PI;
        assert!((b.distance[3] - 2.0 * pi).abs() < 1e-9 && (b.distance[2] - pi).abs() < 1e-9);
        assert_eq!(b.corners.iter().map(|c| c.0).collect::<Vec<_>>(), vec![0, 1, 3]);
        // Simple cubic is its own standard cell: Γ, X, M named.
        assert_eq!(b.corners.iter().map(|c| c.1.as_str()).collect::<Vec<_>>(), vec!["\u{0393}", "X", "M"]);
        let w = b.weights.as_ref().unwrap();
        assert_eq!((w.n_comp, w.ls.len(), w.channels, w.spins()), (2, 9, 1, 2));
        // O p, band 2: two O × three p × 0.2.
        assert!((w.get(1, Orbital::L(1), 0, (0, 1, 2)) - 1.2).abs() < 1e-6);
        assert!((w.get(0, Orbital::L(0), 0, (1, 0, 0)) - 0.5).abs() < 1e-6);
        assert_eq!((b.components[0].label.as_str(), &b.components[0].ls), ("H", &vec![0]));
        assert_eq!((&b.components[1].ls, &b.components[1].columns), (&vec![1], &vec![1, 2, 3]));
        assert_eq!(b.elements, vec!["H", "O", "O"]);
        assert!(b.notes.iter().any(|n| n.contains("ICHARG = 11")));
        let ghost = sample().replace("<r> 0.5 0 0 0", "<r> 7.5 0 0 0");
        let b = to_bands(read(io::Cursor::new(ghost), Some(&Fat::default()), &|| false).unwrap().unwrap(), None, None).unwrap();
        assert!(b.notes.iter().any(|n| n.contains("ghost state") && n.contains("band 2")), "{:?}", b.notes);
    }

    #[test]
    fn chosen_atoms_are_one_more_component() {
        let fat = Fat { atoms: vec![0, 2] };
        let b = to_bands(read(io::Cursor::new(sample()), Some(&fat), &|| false).unwrap().unwrap(), None, None).unwrap();
        let c = &b.components[2];
        assert_eq!((c.label.as_str(), c.atoms, &c.picked, &c.ls), ("atoms 1, 3", 2, &vec![0, 2], &vec![0, 1]));
        let w = b.weights.as_ref().unwrap();
        // H s, and one O's p_y at band 2; the types are unchanged.
        assert!((w.get(2, Orbital::L(0), 0, (0, 0, 0)) - 0.5).abs() < 1e-6);
        assert!((w.get(2, Orbital::M(1), 0, (1, 1, 3)) - 0.2).abs() < 1e-6);
        assert!((w.get(1, Orbital::L(1), 0, (0, 1, 2)) - 1.2).abs() < 1e-6);
    }

    /// The sample's path as a KPOINTS_OPT inside a run on a mesh.
    fn with_kpoints_opt() -> String {
        let s = sample().replace("    11</i>", "     2</i>");
        let cut = |a: &str, b: &str| {
            let i = s.find(a).unwrap();
            s[i..i + s[i..].find(b).unwrap() + b.len()].to_string()
        };
        let kpoints = cut("<kpoints>", "</kpoints>");
        let eigen = cut("<eigenvalues>", "</eigenvalues>");
        let projected = cut("<projected>", "</projected>").replace("<projected>", "<projected_kpoints_opt>").replace("</projected>", "</projected_kpoints_opt>");
        // One projection is NaN, as VASP 6.4.1 writes them.
        let projected = projected.replacen("<r> 0.5 0 0 0 0 0 0 0 0 </r>", "<r> NaN 0 0 0 0 0 0 0 0 </r>", 1);
        let opt = format!(
            "<dos comment=\"kpoints_opt\">\n <i name=\"efermi\"> 9.0 </i>\n</dos>\n<eigenvalues_kpoints_opt comment=\"kpoints_opt\">\n{kpoints}\n{eigen}\n</eigenvalues_kpoints_opt>\n{projected}\n"
        );
        s.replacen("listgenerated", "Gamma", 1).replace("<r> -0.8", "<r> -0.7").replace("<calculation>\n", &format!("<calculation>\n{opt}"))
    }

    #[test]
    fn kpoints_opt_is_the_band_path_of_a_mesh_run() {
        let text = with_kpoints_opt();
        for fat in [None, Some(Fat::default())] {
            let raw = read(io::Cursor::new(&text), fat.as_ref(), &|| false).unwrap().unwrap();
            let b = to_bands(raw, None, None).unwrap();
            assert_eq!((b.spins, b.bands(), b.kpoints.len()), (2, 2, 4));
            assert_eq!(b.efermi, Some(0.5), "the mesh's E_F, not the path's 9 eV");
            assert_eq!(b.corners.iter().map(|c| c.1.as_str()).collect::<Vec<_>>(), vec!["\u{0393}", "X", "M"]);
            assert_eq!(b.weights.is_some(), fat.is_some());
            if let Some(w) = &b.weights {
                assert!(w.get(0, Orbital::L(0), 0, (0, 0, 0)).is_nan() && w.broken == 1);
                assert!((w.get(0, Orbital::L(0), 0, (0, 1, 0)) - 0.5).abs() < 1e-6);
                assert!(b.notes.iter().any(|n| n.contains("not numbers")));
            }
        }
        // With impossible weights as well, none of them can be trusted.
        let text = text.replacen("<r> 0 0.1 0.1 0.1", "<r> 0 ******* 9.0 0.1", 1);
        let raw = read(io::Cursor::new(&text), Some(&Fat::default()), &|| false).unwrap().unwrap();
        assert!(to_bands(raw, None, None).unwrap_err().to_string().contains("broken"));
    }

    #[test]
    fn quick_read_stops_at_the_projections() {
        let raw = read(io::Cursor::new(sample()), None, &|| false).unwrap().unwrap();
        assert!(raw.main.weights.is_none() && raw.main.eigen.len() == 2);
        assert!(read(io::Cursor::new(sample()), Some(&Fat::default()), &|| true).unwrap().is_none());
    }

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("cview_bands_{name}_{}", std::process::id()));
        std::fs::remove_dir_all(&d).ok();
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn kpoints_labels_with_and_without_the_mark() {
        let d = tmp("kpoints");
        std::fs::write(d.join("KPOINTS"), "path\n 40\nLine-mode\nreciprocal\n0 0 0 \\Gamma\n0.5 0.0 0.0 M\n\n0.5 0 0 ! M\n0.333 0.333 0 1 ! K\n0 0 0.5 1\n0 0 0.5 # A\n").unwrap();
        let l: Vec<String> = kpoints_file_labels(&d.join("KPOINTS")).into_iter().map(|x| x.1).collect();
        assert_eq!(l, vec!["\u{0393}", "M", "M", "K", "A"]);
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_mesh_is_not_a_band_path() {
        let text = sample().replace("param=\"listgenerated\"", "param=\"Gamma\"");
        let raw = read(io::Cursor::new(text), None, &|| false).unwrap().unwrap();
        let e = to_bands(raw, None, None).unwrap_err().to_string();
        assert!(e.contains("Gamma mesh") && e.contains("ICHARG = 11"), "{e}");
    }

    #[test]
    fn the_self_consistent_run_gives_the_fermi_level() {
        let d = tmp("scf");
        for sub in ["bands", "scf", "other"] {
            std::fs::create_dir_all(d.join(sub)).unwrap();
        }
        // Four different k-points, so each has one set of energies.
        let bands = sample().replacen("<v> 0 0.5 0 </v>\n   <v> 0 0.5 0 </v>", "<v> 0 0.5 0 </v>\n   <v> 0.1 0.5 0 </v>", 1);
        let scf = bands.replace("    11</i>", "     2</i>").replace("listgenerated", "Gamma").replace("      0.5 </i>", "      0.35 </i>");
        let path = d.join("bands/vasprun.xml");
        let read_bands = || parse_cancellable(path.to_str().unwrap(), None, &|| false).unwrap().unwrap();
        // Same atoms and cell, but other energies: another potential.
        std::fs::write(d.join("other/vasprun.xml"), scf.replace("<r> -0.8", "<r> -0.7").replace("<r> -0.6", "<r> -0.5")).unwrap();
        std::fs::write(&path, &bands).unwrap();
        let b = read_bands();
        assert!(b.scf_efermi.is_none(), "a run with another potential was used");
        assert!(b.reference() == 0.5 && b.notes.iter().any(|n| n.contains("not found")));
        std::fs::write(d.join("scf/vasprun.xml"), &scf).unwrap();
        std::fs::write(&path, &bands).unwrap();
        let b = read_bands();
        let (ef, from) = b.scf_efermi.clone().expect("the scf run beside it");
        assert_eq!(ef, 0.35);
        assert!(from.ends_with("scf/vasprun.xml"));
        assert_eq!((b.efermi, b.reference()), (Some(0.5), 0.35));
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn damaged_files_do_not_panic() {
        crate::io::damage::check("vasprun.xml", sample().as_bytes());
        crate::io::damage::check("vasprun.xml", with_kpoints_opt().as_bytes());
    }
}
