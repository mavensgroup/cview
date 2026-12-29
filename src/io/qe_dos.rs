// src/io/qe_dos.rs
//
// Quantum ESPRESSO density of states: `dos.x` (`<prefix>.dos`) and
// `projwfc.x` (`<filpdos>.pdos_tot` + `<filpdos>.pdos_atm#<N>(<El>)_wfc#<M>(<orb>)`).
//
// `dos.x` layout:
//   #  E (eV)   dos(E)     Int dos(E) EFermi =   10.123 eV        (nspin = 1 / noncolin)
//   #  E (eV)   dosup(E)     dosdw(E)   Int dos(E) EFermi = ...   (nspin = 2)
//   rows of E, dos [up, dw], Int dos (always spin-summed total even for nspin = 2).
//
// `projwfc.x` layout:
//   `<stem>.pdos_tot`:
//     # E (eV)  dos(E)    pdos(E)                                 (nspin = 1 / noncolin)
//     # E (eV)  dosup(E)   dosdw(E)  pdosup(E)  pdosdw(E)         (nspin = 2)
//   `<stem>.pdos_atm#<N>(<El>)_wfc#<M>(<orb>)`:
//     # E (eV)  ldos(E)  pdos(E) ...                              (nspin = 1 / noncolin / SOC)
//     # E (eV)  ldosup(E)  ldosdw(E) pdosup(E)  pdosdw(E) ...     (nspin = 2)
//
// Multiple radial shells of the same l on one atom (semicore 3s + valence 4s)
// are summed per (atom, l, m), matching projwfc.x's own Lowdin charges and
// VASP's DOSCAR. QE's real spherical harmonic order (ylmr2: m = 0, cos φ,
// sin φ, cos 2φ, sin 2φ, ...) is mapped into `model::orbital`'s canonical
// column order so single-orbital views label every orbital accurately. For
// spin-orbit runs (`_j0.5`, `_j1.5`, ...) the individual columns are m_j
// eigenstates rather than real harmonics, so only l-resolved (s, p, d, f)
// sums are stored.
//
// Opening a `dos.x` file automatically attaches matching `<stem>.pdos_atm#*`
// files beside it when they share the same energy grid (allowing projwfc.x's
// one-point trailing difference without interpolating). Opening a `.pdos_tot`
// or `.pdos_atm#*` file reads the whole set and takes E_F (and NELECT for the
// count check) from the QE XML (`data-file-schema.xml` / `<stem>.xml`),
// companion `.dos`, or `pw.x` output beside it.

use crate::io::sprkkr_dos::fortran_float;
use crate::model::dos::{Dos, DosComponent, SiteDos, RY_EV};
use crate::model::orbital::{column_ls, l_name};
use std::collections::HashMap;
use std::io::{self, BufRead};
use std::path::{Path, PathBuf};

/// One Hartree in eV (QE XML energies are in Hartree atomic units).
const HA_EV: f64 = 2.0 * RY_EV;

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    /// `dos.x` output.
    Dos,
    /// `projwfc.x` `*.pdos_tot`.
    PdosTot,
    /// `projwfc.x` `*.pdos_atm#...`.
    PdosAtm,
}

/// Classify a QE DOS/PDOS header comment line.
fn classify_header(hdr: &str) -> Option<Kind> {
    let t = hdr.trim_start();
    if !t.starts_with('#') {
        return None;
    }
    let low = t.to_ascii_lowercase();
    let has_e = low.contains("e (ev)") || low.contains("e(ev)");
    if !has_e {
        return None;
    }
    if low.contains("ldos") {
        Some(Kind::PdosAtm)
    } else if low.contains("pdos") {
        Some(Kind::PdosTot)
    } else if low.contains("int dos") && (low.contains("dos(e)") || low.contains("dosup(e)")) {
        Some(Kind::Dos)
    } else {
        None
    }
}

/// Read the first comment line and the first data line of `path` to classify it.
fn sniff_kind(path: &str) -> Option<Kind> {
    let f = std::fs::File::open(path).ok()?;
    let mut reader = io::BufReader::new(f);
    let mut hdr = String::new();
    let mut data = String::new();
    for _ in 0..8 {
        let mut line = String::new();
        if reader.read_line(&mut line).ok()? == 0 {
            break;
        }
        let t = line.trim();
        if t.is_empty() {
            continue;
        }
        if hdr.is_empty() {
            if !t.starts_with('#') {
                return None;
            }
            hdr = line;
        } else if !t.starts_with('#') {
            data = line;
            break;
        }
    }
    let kind = classify_header(&hdr)?;
    let cols: Option<Vec<f64>> = data.split_whitespace().map(fortran_float).collect();
    let cols = cols?;
    let ok = match kind {
        Kind::Dos => matches!(cols.len(), 3 | 4),
        Kind::PdosTot => matches!(cols.len(), 3 | 5),
        Kind::PdosAtm => cols.len() >= 2 && parse_atm_filename(Path::new(path)).is_some(),
    };
    ok.then_some(kind)
}

/// True if `path` is any Quantum ESPRESSO DOS or PDOS file (`dos.x` or `projwfc.x`).
pub fn sniff(path: &str) -> bool {
    sniff_kind(path).is_some()
}

/// True if `path` is a QE `dos.x` output.
pub fn sniff_dos(path: &str) -> bool {
    sniff_kind(path) == Some(Kind::Dos)
}

/// True if `path` is a QE `projwfc.x` `*.pdos_tot` file.
pub fn sniff_pdos_tot(path: &str) -> bool {
    sniff_kind(path) == Some(Kind::PdosTot)
}

/// True if `path` is a QE `projwfc.x` `*.pdos_atm#*` file.
pub fn sniff_pdos_atm(path: &str) -> bool {
    sniff_kind(path) == Some(Kind::PdosAtm)
}

/// Metadata parsed from a `<prefix>.pdos_atm#<N>(<El>)_wfc#<M>(<orb>)` filename.
#[derive(Clone, Debug, PartialEq, Eq)]
struct AtmFile {
    path: PathBuf,
    prefix: String,
    /// 1-based atom index in the structure.
    atom: usize,
    /// Species label inside `(...)`, trimmed (e.g. `"Fe"`, `"Fe1"`).
    label: String,
    /// 1-based wavefunction index on this atom.
    wfc: usize,
    /// Angular momentum quantum number l (0=s, 1=p, 2=d, 3=f, 4=g).
    l: usize,
    /// Spin-orbit (`_j0.5`, `_j1.5`, ...): individual columns are m_j, not real harmonics.
    is_soc: bool,
}

fn parse_orbital_tag(tag: &str) -> Option<(usize, bool)> {
    let tag = tag.trim();
    let lower = tag.to_ascii_lowercase();
    let (base, is_soc) = match lower.split_once("_j") {
        Some((b, _)) => (b, true),
        None => (lower.as_str(), false),
    };
    // Allow optional principal quantum number like "3d" or "4s".
    let ch = base.trim_start_matches(|c: char| c.is_ascii_digit() || c.is_whitespace()).chars().next()?;
    let l = match ch {
        's' => 0,
        'p' => 1,
        'd' => 2,
        'f' => 3,
        'g' => 4,
        _ => return None,
    };
    Some((l, is_soc))
}

fn parse_atm_filename(path: &Path) -> Option<AtmFile> {
    let name = path.file_name()?.to_str()?;
    let idx = name.find(".pdos_atm#")?;
    let prefix = name[..idx].to_string();
    let rest = &name[idx + ".pdos_atm#".len()..];
    let (atom_s, rest) = rest.split_once('(')?;
    let atom: usize = atom_s.trim().parse().ok()?;
    if atom == 0 {
        return None;
    }
    let (label, rest) = rest.split_once(')')?;
    let label = label.trim().to_string();
    if label.is_empty() {
        return None;
    }
    let rest = rest.strip_prefix("_wfc#")?;
    let (wfc_s, rest) = rest.split_once('(')?;
    let wfc: usize = wfc_s.trim().parse().ok()?;
    if wfc == 0 {
        return None;
    }
    let (orb_s, tail) = rest.split_once(')')?;
    if !tail.is_empty() {
        return None;
    }
    let (l, is_soc) = parse_orbital_tag(orb_s)?;
    Some(AtmFile { path: path.to_path_buf(), prefix, atom, label, wfc, l, is_soc })
}

/// Element symbol at the start of a QE species label (`"Fe1"` → `"Fe"`, `"O_2"` → `"O"`).
pub(crate) fn element_of_label(label: &str) -> String {
    let letters: String = label.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    let mut chars = letters.chars();
    let Some(first) = chars.next() else { return label.to_string() };
    let mut el = first.to_ascii_uppercase().to_string();
    if let Some(second) = chars.next() {
        el.push(second.to_ascii_lowercase());
    }
    el
}

/// Map QE's `ylmr2` real spherical harmonic index (`0..2l+1`) for angular
/// momentum `l` to `model::orbital`'s canonical (VASP) `LM` column index.
///
/// QE order (`INPUT_PROJWFC`):
/// - l=0: s
/// - l=1: pz, px, py
/// - l=2: dz2, dxz, dyz, dx2-y2, dxy
/// - l=3: fz3, fxz2, fyz2, fz(x2-y2), fxyz, fx(x2-3y2), fy(3x2-y2)
pub(crate) fn qe_to_lm_col(l: usize, m: usize) -> Option<usize> {
    match (l, m) {
        (0, 0) => Some(0),
        (1, 0) => Some(2),  // p_z
        (1, 1) => Some(3),  // p_x
        (1, 2) => Some(1),  // p_y
        (2, 0) => Some(6),  // d_z2
        (2, 1) => Some(7),  // d_xz
        (2, 2) => Some(5),  // d_yz
        (2, 3) => Some(8),  // d_x2-y2
        (2, 4) => Some(4),  // d_xy
        (3, 0) => Some(12), // f_z3
        (3, 1) => Some(13), // f_xz2
        (3, 2) => Some(11), // f_yz2
        (3, 3) => Some(14), // f_z(x2-y2)
        (3, 4) => Some(10), // f_xyz
        (3, 5) => Some(15), // f_x(x2-3y2)
        (3, 6) => Some(9),  // f_y(3x2-y2)
        _ => None,
    }
}

/// Extract `EFermi = <val> eV` from a `dos.x` header line.
fn parse_header_efermi(hdr: &str) -> Option<f64> {
    let low = hdr.to_ascii_lowercase();
    let k = low.find("efermi")?;
    let rest = hdr[k + "efermi".len()..].trim_start().strip_prefix('=')?;
    fortran_float(rest.split_whitespace().next()?)
}

/// Read `# header` + numeric table from `text`.
fn read_table(text: &str, what: &str) -> io::Result<(String, Vec<Vec<f64>>)> {
    let mut hdr = String::new();
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let mut ncols = 0usize;
    for (lineno, line) in text.lines().enumerate() {
        let t = line.trim();
        if t.is_empty() {
            continue;
        }
        if t.starts_with('#') {
            if hdr.is_empty() {
                hdr = t.to_string();
            }
            continue;
        }
        let mut vals = Vec::with_capacity(ncols.max(4));
        for tok in t.split_whitespace() {
            let v = fortran_float(tok)
                .filter(|x| x.is_finite())
                .ok_or_else(|| bad(format!("{what}: bad number '{tok}' on line {}", lineno + 1)))?;
            vals.push(v);
        }
        if ncols == 0 {
            ncols = vals.len();
        } else if vals.len() != ncols {
            return Err(bad(format!(
                "{what}: line {} has {} columns (expected {ncols})",
                lineno + 1,
                vals.len()
            )));
        }
        rows.push(vals);
    }
    if rows.is_empty() {
        return Err(bad(format!("{what}: no DOS rows in the file")));
    }
    Ok((hdr, rows))
}

/// Find a contiguous slice of `source` that matches `target` on every point
/// (to 1 meV), allowing at most a few extra boundary points (e.g. `projwfc.x`
/// writing `n_e + 1` points where `dos.x` writes `n_e`). Never interpolates.
fn align_grid(target: &[f64], source: &[f64]) -> Option<usize> {
    if target.is_empty() || source.len() < target.len() || source.len() - target.len() > 4 {
        return None;
    }
    for offset in 0..=(source.len() - target.len()) {
        if target.iter().zip(&source[offset..offset + target.len()]).all(|(a, b)| (a - b).abs() <= 1e-3) {
            return Some(offset);
        }
    }
    None
}

/// Linearly interpolate `values` at `x = ef` on an ascending `energy` grid.
fn value_at(energy: &[f64], values: &[f64], ef: f64) -> f64 {
    let k = energy.partition_point(|&e| e < ef);
    match (k, values.len()) {
        (_, 0) => 0.0,
        (0, _) => values[0],
        (k, n) if k >= n || k >= energy.len() => values[n - 1],
        (k, _) => {
            let t = (ef - energy[k - 1]) / (energy[k] - energy[k - 1]);
            values[k - 1] + t * (values[k] - values[k - 1])
        }
    }
}

/// Metadata recovered from the QE run files beside the DOS/PDOS.
#[derive(Default, Debug)]
struct QeRunInfo {
    /// `(E_F in eV, short source label, is_vbm)`
    efermi: Option<(f64, String, bool)>,
    nelec: Option<f64>,
    prefix: Option<String>,
    /// Running integrated DOS at E_F from a companion `dos.x` file, when found.
    int_dos_ef: Option<f64>,
}

/// Extract text inside `<tag>...</tag>` on one line.
fn xml_inner<'a>(line: &'a str, tag: &str) -> Option<&'a str> {
    let open = format!("<{tag}");
    let close = format!("</{tag}>");
    let a = line.find(&open)?;
    let gt = line[a..].find('>')? + a + 1;
    let b = line[gt..].find(&close)? + gt;
    Some(line[gt..b].trim())
}

struct XmlMeta {
    fermi: Option<(f64, bool)>,
    nelec: Option<f64>,
    prefix: Option<String>,
}

/// Parse E_F (or highest occupied level), NELECT and prefix from a QE XML file
/// (`data-file-schema.xml` or `<prefix>.xml`).
fn read_qe_xml(path: &Path) -> Option<XmlMeta> {
    let f = std::fs::File::open(path).ok()?;
    let reader = io::BufReader::new(f);
    let mut is_qe = false;
    let mut in_output = false;
    let mut in_bands = false;
    let mut prefix = None;
    let mut nelec = None;
    let mut ef = None;
    let mut vbm = None;

    for (n, line) in reader.lines().enumerate() {
        let Ok(line) = line else { break };
        let t = line.trim();
        if n < 5 && (t.contains("qes:espresso") || t.contains("quantum-espresso.org")) {
            is_qe = true;
        }
        if n == 5 && !is_qe {
            return None;
        }
        if prefix.is_none() && t.contains("<prefix>") {
            prefix = xml_inner(t, "prefix").filter(|s| !s.is_empty()).map(str::to_string);
        }
        if t.contains("<output>") || t.contains("<output ") {
            in_output = true;
        }
        if in_output && (t.contains("<band_structure>") || t.contains("<band_structure ")) {
            in_bands = true;
        }
        if in_bands {
            if t.contains("<nelec>") {
                nelec = xml_inner(t, "nelec").and_then(fortran_float);
            }
            if t.contains("<fermi_energy>") {
                ef = xml_inner(t, "fermi_energy").and_then(fortran_float).map(|ha| ha * HA_EV);
            }
            if t.contains("<highestOccupiedLevel>") {
                vbm = xml_inner(t, "highestOccupiedLevel").and_then(fortran_float).map(|ha| ha * HA_EV);
            }
            if t.contains("</band_structure>") {
                break;
            }
        }
        if t.contains("</output>") {
            break;
        }
    }
    if !is_qe {
        return None;
    }
    let fermi = ef.map(|e| (e, false)).or_else(|| vbm.map(|e| (e, true)));
    Some(XmlMeta { fermi, nelec, prefix })
}

/// Find a QE XML file in `dir` (or its immediate subdirectories like `out/`).
fn find_qe_xml(dir: &Path, stem: &str) -> Option<PathBuf> {
    if !stem.is_empty() {
        let direct = dir.join(format!("{stem}.xml"));
        if direct.is_file() {
            return Some(direct);
        }
        let save = dir.join(format!("{stem}.save")).join("data-file-schema.xml");
        if save.is_file() {
            return Some(save);
        }
    }
    let mut subdirs: Vec<PathBuf> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.is_dir())
        .collect();
    subdirs.sort();

    // First look for an exact `<stem>` match inside immediate subdirectories (`out/<stem>.xml`).
    if !stem.is_empty() {
        for sub in &subdirs {
            let xml = sub.join(format!("{stem}.xml"));
            if xml.is_file() {
                return Some(xml);
            }
            let save = sub.join(format!("{stem}.save")).join("data-file-schema.xml");
            if save.is_file() {
                return Some(save);
            }
        }
    }
    // Otherwise, a unique `*.save/data-file-schema.xml` in `dir` or an immediate subdir.
    let mut candidates = Vec::new();
    for sub in &subdirs {
        if sub.extension().and_then(|e| e.to_str()) == Some("save") {
            let p = sub.join("data-file-schema.xml");
            if p.is_file() {
                candidates.push(p);
            }
        } else {
            for e in std::fs::read_dir(sub).into_iter().flatten().flatten() {
                let p = e.path();
                if p.is_dir() && p.extension().and_then(|x| x.to_str()) == Some("save") {
                    let xml = p.join("data-file-schema.xml");
                    if xml.is_file() {
                        candidates.push(xml);
                    }
                }
            }
        }
    }
    (candidates.len() == 1).then(|| candidates.remove(0))
}

struct PwMeta {
    fermi: Option<(f64, bool)>,
    nelec: Option<f64>,
    is_nscf: bool,
}

/// Extract E_F (or highest occupied level), NELECT, and whether the file looks
/// like an NSCF output from a `pw.x` text output.
fn read_pw_output(path: &Path) -> Option<PwMeta> {
    let f = std::fs::File::open(path).ok()?;
    let reader = io::BufReader::new(f);
    let mut is_pw = false;
    let mut is_nscf = path
        .file_name()
        .and_then(|n| n.to_str())
        .is_some_and(|n| n.to_ascii_lowercase().contains("nscf"));
    let mut nelec = None;
    let mut ef = None;
    let mut vbm = None;

    for (n, line) in reader.lines().enumerate() {
        let Ok(line) = line else { break };
        if n < 25 && line.contains("Program PWSCF") {
            is_pw = true;
        }
        if n == 25 && !is_pw {
            return None;
        }
        let t = line.trim();
        let low = t.to_ascii_lowercase();
        if low.starts_with("number of electrons") {
            if let Some(v) = t.split_once('=').and_then(|(_, r)| r.split_whitespace().next()).and_then(fortran_float) {
                nelec = Some(v);
            }
        } else if low.starts_with("the fermi energy is") {
            if let Some(v) = t.split_whitespace().nth(4).and_then(fortran_float) {
                ef = Some(v);
            }
        } else if low.starts_with("(compare with:") && low.contains("computed in scf") {
            is_nscf = true;
        } else if low.starts_with("highest occupied") && low.contains("level") {
            if let Some(v) = t.split_once(':').and_then(|(_, r)| r.split_whitespace().next()).and_then(fortran_float) {
                vbm = Some(v);
            }
        }
    }
    if !is_pw {
        return None;
    }
    let fermi = ef.map(|e| (e, false)).or_else(|| vbm.map(|e| (e, true)));
    Some(PwMeta { fermi, nelec, is_nscf })
}

/// Find a companion `dos.x` file in `dir` matching `stem` (or the unique one).
fn find_companion_dos(dir: &Path, stem: &str) -> Option<PathBuf> {
    if !stem.is_empty() {
        let exact = dir.join(format!("{stem}.dos"));
        if exact.is_file() && sniff_dos(&exact.to_string_lossy()) {
            return Some(exact);
        }
    }
    let mut found = Vec::new();
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_file() && sniff_dos(&p.to_string_lossy()) {
            found.push(p);
        }
    }
    (found.len() == 1).then(|| found.remove(0))
}

fn short_rel(dir: &Path, p: &Path) -> String {
    p.strip_prefix(dir).unwrap_or(p).display().to_string()
}

impl QeRunInfo {
    /// Gather E_F, NELECT, prefix and (when `check_dos_file` is true) any
    /// companion `dos.x` E_F / running count from files beside the DOS in `dir`.
    fn beside(dir: &Path, stem: &str, check_dos_file: bool) -> QeRunInfo {
        let mut info = QeRunInfo::default();

        // 1. QE XML (`out/<stem>.xml` or `out/<stem>.save/data-file-schema.xml`):
        //    full double precision E_F and exact NELECT of the run projwfc.x read.
        if let Some(xml) = find_qe_xml(dir, stem) {
            if let Some(m) = read_qe_xml(&xml) {
                if let Some((e, is_vbm)) = m.fermi {
                    info.efermi = Some((e, short_rel(dir, &xml), is_vbm));
                }
                info.nelec = m.nelec;
                info.prefix = m.prefix;
            }
        }

        // 2. Companion `dos.x` file: provides E_F if XML was deleted, and Int dos(E_F).
        if check_dos_file {
            if let Some(dos_path) = find_companion_dos(dir, stem) {
                if let Ok(text) = std::fs::read_to_string(&dos_path) {
                    if let Ok((hdr, rows)) = read_table(&text, &dos_path.display().to_string()) {
                        let ef = parse_header_efermi(&hdr);
                        if info.efermi.is_none() {
                            if let Some(e) = ef {
                                info.efermi = Some((e, short_rel(dir, &dos_path), false));
                            }
                        }
                        let ef_use = info.efermi.as_ref().map(|x| x.0).or(ef);
                        if let (Some(e), Some(ncols)) = (ef_use, rows.first().map(Vec::len)) {
                            if matches!(ncols, 3 | 4) {
                                let energy: Vec<f64> = rows.iter().map(|r| r[0]).collect();
                                let int_col: Vec<f64> = rows.iter().map(|r| r[ncols - 1]).collect();
                                info.int_dos_ef = Some(value_at(&energy, &int_col, e));
                            }
                        }
                    }
                }
            }
        }

        // 3. `pw.x` text output (`nscf.out`, `scf.out`, ...): fallback for E_F and NELECT.
        if info.efermi.is_none() || info.nelec.is_none() {
            let mut outs: Vec<(bool, std::time::SystemTime, PathBuf)> = std::fs::read_dir(dir)
                .into_iter()
                .flatten()
                .flatten()
                .filter_map(|e| {
                    let p = e.path();
                    if !p.is_file() {
                        return None;
                    }
                    let ext = p.extension().and_then(|x| x.to_str())?.to_ascii_lowercase();
                    if !matches!(ext.as_str(), "out" | "pwo" | "log") {
                        return None;
                    }
                    let mtime = e.metadata().and_then(|m| m.modified()).unwrap_or(std::time::UNIX_EPOCH);
                    let nscf_hint = p.file_name()?.to_string_lossy().to_ascii_lowercase().contains("nscf");
                    Some((nscf_hint, mtime, p))
                })
                .collect();
            outs.sort_by_key(|x| (std::cmp::Reverse(x.0), std::cmp::Reverse(x.1)));
            // Parse all candidates so an NSCF run with "(compare with: ... computed in scf)"
            // wins even if its filename did not contain "nscf".
            let mut parsed = Vec::new();
            for (_, mtime, p) in outs {
                if let Some(m) = read_pw_output(&p) {
                    parsed.push((m.is_nscf, mtime, p, m.fermi, m.nelec));
                }
            }
            parsed.sort_by_key(|x| (std::cmp::Reverse(x.0), std::cmp::Reverse(x.1)));
            for (_, _, p, fermi, nelec) in parsed {
                if info.efermi.is_none() {
                    if let Some((e, is_vbm)) = fermi {
                        info.efermi = Some((e, short_rel(dir, &p), is_vbm));
                    }
                }
                if info.nelec.is_none() {
                    info.nelec = nelec;
                }
                if info.efermi.is_some() && info.nelec.is_some() {
                    break;
                }
            }
        }
        info
    }
}

/// Find all `<prefix>.pdos_atm#*` files in `dir`. When `preferred_prefix` is
/// given, prefer that prefix; if none match and there is a single distinct
/// prefix in `dir`, return those instead.
fn find_atm_files(dir: &Path, preferred_prefix: &str, allow_other_prefix: bool) -> (String, Vec<AtmFile>) {
    let mut by_prefix: HashMap<String, Vec<AtmFile>> = HashMap::new();
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_file() {
            if let Some(af) = parse_atm_filename(&p) {
                by_prefix.entry(af.prefix.clone()).or_default().push(af);
            }
        }
    }
    if let Some(mut v) = by_prefix.remove(preferred_prefix) {
        v.sort_by_key(|a| (a.atom, a.wfc));
        return (preferred_prefix.to_string(), v);
    }
    if allow_other_prefix && by_prefix.len() == 1 {
        let (pref, mut v) = by_prefix.into_iter().next().unwrap();
        v.sort_by_key(|a| (a.atom, a.wfc));
        return (pref, v);
    }
    (String::new(), Vec::new())
}

/// Parsed projected DOS from a set of `projwfc.x` `*.pdos_atm#*` files.
struct Projected {
    energy: Vec<f64>,
    spins: usize,
    components: Vec<DosComponent>,
    sites: SiteDos,
}

/// Read all `files` of one `projwfc.x` run. If `target_energy` is Some, align
/// every file to that exact grid (allowing boundary trim, never interpolating);
/// returns `Ok(None)` if the grids do not match.
fn read_projected(files: &[AtmFile], target_energy: Option<&[f64]>) -> io::Result<Option<Projected>> {
    if files.is_empty() {
        return Ok(None);
    }
    struct Loaded {
        meta: AtmFile,
        spins: usize,
        rows: Vec<Vec<f64>>,
    }
    let mut loaded: Vec<Loaded> = Vec::with_capacity(files.len());
    let mut ref_energy: Vec<f64> = Vec::new();
    let mut spins = 0usize;

    for af in files {
        let text = std::fs::read_to_string(&af.path)?;
        let what = af.path.file_name().unwrap_or_default().to_string_lossy().to_string();
        let (hdr, rows) = read_table(&text, &what)?;
        let low = hdr.to_ascii_lowercase();
        let file_spins = if low.contains("ldosup") {
            2
        } else if low.contains("ldos") {
            1
        } else {
            return Err(bad(format!("{what}: unexpected projwfc header '{hdr}'")));
        };
        if spins == 0 {
            spins = file_spins;
            ref_energy = rows.iter().map(|r| r[0]).collect();
        } else {
            if file_spins != spins {
                return Err(bad(format!("{what}: has {file_spins} spin channel(s), expected {spins}")));
            }
            if rows.len() != ref_energy.len()
                || rows.iter().zip(&ref_energy).any(|(r, e)| (r[0] - e).abs() > 1e-3)
            {
                return Err(bad(format!("{what}: energy grid differs from the other pdos_atm files")));
            }
        }
        loaded.push(Loaded { meta: af.clone(), spins: file_spins, rows });
    }

    let (offset, n_e, energy) = match target_energy {
        Some(target) => match align_grid(target, &ref_energy) {
            Some(off) => (off, target.len(), target.to_vec()),
            None => return Ok(None),
        },
        None => (0, ref_energy.len(), ref_energy),
    };

    let n_atoms = loaded.iter().map(|l| l.meta.atom).max().unwrap_or(0);
    if n_atoms > super::MAX_ATOM_INDEX {
        return Err(bad(format!("atom number {n_atoms} in the file names is not possible")));
    }
    let max_l = loaded.iter().map(|l| l.meta.l).max().unwrap_or(0);
    let any_soc = loaded.iter().any(|l| l.meta.is_soc);

    // Real-harmonic m-resolved mode when non-SOC, l <= 3, and every file has
    // E + ldos(spins) + (2l+1) * spins columns.
    let has_lm = !any_soc
        && max_l <= 3
        && loaded.iter().all(|f| {
            let expected = 1 + (1 + (2 * f.meta.l + 1)) * f.spins;
            f.rows[0].len() == expected
        });

    let (site_ls, n_cols) = if has_lm {
        let n = if max_l >= 3 { 16 } else { 9 };
        (column_ls(n).unwrap(), n)
    } else {
        let n = (max_l + 1).clamp(1, 4);
        ((0..n).collect::<Vec<_>>(), n)
    };

    // Species labels per atom (1..=n_atoms), preserving first-seen species order.
    let mut atom_labels: Vec<Option<String>> = vec![None; n_atoms];
    for f in &loaded {
        let slot = &mut atom_labels[f.meta.atom - 1];
        if slot.is_none() {
            *slot = Some(f.meta.label.clone());
        }
    }
    let mut group_order: Vec<String> = Vec::new();
    let mut group_index: HashMap<String, usize> = HashMap::new();
    let mut atom_component = Vec::with_capacity(n_atoms);
    let mut atom_elements = Vec::with_capacity(n_atoms);
    for lbl in &atom_labels {
        let label = lbl.clone().unwrap_or_else(|| "atom".into());
        let gi = *group_index.entry(label.clone()).or_insert_with(|| {
            let i = group_order.len();
            group_order.push(label.clone());
            i
        });
        atom_component.push(gi);
        atom_elements.push(if lbl.is_some() { element_of_label(&label) } else { "atom ".into() });
    }

    // Accumulate site_data: `[atom][col][spin][energy]` (f64 during sum, then f32).
    let mut site_acc = vec![0.0f64; n_atoms * n_cols * spins * n_e];
    let nl_comp = (max_l + 1).min(4);
    let mut ion_l = vec![vec![vec![vec![0.0f64; n_e]; spins]; nl_comp]; n_atoms];

    for f in &loaded {
        let a = f.meta.atom - 1;
        let l = f.meta.l;
        let rows = &f.rows[offset..offset + n_e];
        if has_lm {
            let nm = 2 * l + 1;
            for m in 0..nm {
                let Some(dest_col) = qe_to_lm_col(l, m) else { continue };
                for s in 0..spins {
                    let src_col = 1 + spins + m * spins + s;
                    let base = ((a * n_cols + dest_col) * spins + s) * n_e;
                    let l_row = ion_l[a].get_mut(l).and_then(|o| o.get_mut(s));
                    for (k, r) in rows.iter().enumerate() {
                        let v = r[src_col];
                        site_acc[base + k] += v;
                    }
                    if let Some(dst) = l_row {
                        for (d, r) in dst.iter_mut().zip(rows) {
                            *d += r[src_col];
                        }
                    }
                }
            }
        } else if l < n_cols {
            for s in 0..spins {
                let src_col = 1 + s; // ldos(E) / ldosup / ldosdw
                let base = ((a * n_cols + l) * spins + s) * n_e;
                for (k, r) in rows.iter().enumerate() {
                    site_acc[base + k] += r[src_col];
                }
                if let Some(dst) = ion_l[a].get_mut(l).and_then(|o| o.get_mut(s)) {
                    for (d, r) in dst.iter_mut().zip(rows) {
                        *d += r[src_col];
                    }
                }
            }
        }
    }

    // Build DosComponent per species label (averaged over atoms of that label).
    let mut components = Vec::with_capacity(group_order.len());
    for (gi, label) in group_order.iter().enumerate() {
        let members: Vec<usize> = atom_component.iter().enumerate().filter(|(_, &c)| c == gi).map(|(a, _)| a).collect();
        let count = members.len();
        if count == 0 {
            continue;
        }
        let mut pdos = vec![vec![vec![0.0; n_e]; spins]; nl_comp];
        for &a in &members {
            for l in 0..nl_comp {
                for s in 0..spins {
                    for k in 0..n_e {
                        pdos[l][s][k] += ion_l[a][l][s][k] / count as f64;
                    }
                }
            }
        }
        while pdos.len() > 1 && pdos.last().is_some_and(|o| o.iter().flatten().all(|&x| x == 0.0)) {
            pdos.pop();
        }
        components.push(DosComponent {
            label: label.clone(),
            element: element_of_label(label),
            concentration: 1.0,
            sites: count,
            orbitals: (0..pdos.len()).map(l_name).collect(),
            pdos,
        });
    }

    let sites = SiteDos {
        elements: atom_elements,
        component: atom_component,
        ls: site_ls,
        channels: spins,
        n_energy: n_e,
        data: site_acc.into_iter().map(|x| x as f32).collect(),
    };

    Ok(Some(Projected { energy, spins, components, sites }))
}

/// Apply electron-count consistency checks against `int_dos_ef` (from `dos.x`)
/// and `nelec` (from XML or `pw.x` output), setting `counts_reliable` and
/// adding explanatory `notes`.
fn check_counts(dos: &mut Dos, int_dos_ef: Option<f64>, nelec: Option<f64>) {
    let integral: f64 = (0..dos.spins).map(|s| dos.integrate_to_fermi(&dos.total(s))).sum();
    let mut spiked = false;

    if let Some(int_ef) = int_dos_ef {
        if (int_ef - integral).abs() > 0.5f64.max(0.02 * int_ef.abs()) {
            dos.counts_reliable = false;
            spiked = true;
            let tail = if dos.spins == 1 && dos.integrated.is_some() {
                if dos.components.is_empty() {
                    "The cell total reported is Quantum ESPRESSO's running count."
                } else {
                    "The cell total reported is Quantum ESPRESSO's running count; the per-type counts come from \
                     integrating the projected DOS and can be off the same way."
                }
            } else {
                "The counts and spin moments reported come from integrating the DOS curves and can be off the same way."
            };
            dos.notes.push(format!(
                "the total DOS integrates to {integral:.1} electrons below E_F but Quantum ESPRESSO's own integrated \
                 DOS at E_F is {int_ef:.1}: the DOS has spikes too narrow for its energy grid (common with tetrahedra \
                 and semicore states). {tail}"
            ));
        }
    }

    if let Some(ne) = nelec {
        // When `dos.x` supplied `Int dos(E_F)`, compare `Int dos(E_F)` against
        // NELECT so a grid-spike issue isn't double-reported as a missing window.
        let reference = int_dos_ef.unwrap_or_else(|| dos.electrons().iter().sum());
        if (reference - ne).abs() > 0.5f64.max(0.02 * ne) {
            dos.counts_reliable = false;
            if !spiked {
                dos.notes.push(format!(
                    "the DOS holds {reference:.2} electrons below E_F but the run has {ne:.2} electrons: \
                     either the energy window leaves out semicore states below Emin, or narrow tetrahedron spikes \
                     were missed by the energy grid"
                ));
            }
        }
    }
}

/// Read a Quantum ESPRESSO DOS or PDOS file (`*.dos`, `*.pdos_tot`, or `*.pdos_atm#*`).
pub fn parse(path: &str) -> io::Result<Dos> {
    let p = Path::new(path);
    let kind = sniff_kind(path).ok_or_else(|| bad("not a Quantum ESPRESSO DOS or PDOS file"))?;
    match kind {
        Kind::Dos => parse_dos_file(p),
        Kind::PdosTot => parse_pdos_tot_file(p),
        Kind::PdosAtm => parse_pdos_atm_file(p),
    }
}

fn parse_dos_file(path: &Path) -> io::Result<Dos> {
    let dir = path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("").to_string();
    let text = std::fs::read_to_string(path)?;
    let (hdr, rows) = read_table(&text, &path.display().to_string())?;
    let ncols = rows[0].len();
    let spins = match ncols {
        3 => 1,
        4 => 2,
        n => return Err(bad(format!("QE dos.x file has {n} columns (expected 3 or 4)"))),
    };

    let run = QeRunInfo::beside(dir, &stem, false);
    let (ef, fermi_note, mut notes) = match parse_header_efermi(&hdr) {
        Some(e) => (e, format!("{e} eV"), Vec::new()),
        None => resolve_sidecar_fermi(&run),
    };

    let abs_energy: Vec<f64> = rows.iter().map(|r| r[0]).collect();
    let energy: Vec<f64> = abs_energy.iter().map(|&e| e - ef).collect();
    let file_total: Vec<Vec<f64>> = (0..spins).map(|s| rows.iter().map(|r| r[1 + s]).collect()).collect();
    let int_col: Vec<f64> = rows.iter().map(|r| r[ncols - 1]).collect();
    let int_dos_ef = value_at(&abs_energy, &int_col, ef);
    // `dos.x` writes only the spin-summed running count, even for nspin = 2.
    let integrated = (spins == 1).then(|| vec![int_col]);

    // Attach matching `projwfc.x` projected DOS beside the `.dos` if on the same grid.
    let mut components = Vec::new();
    let mut sites = None;
    let (atm_prefix, atm_files) = find_atm_files(dir, &stem, true);
    if !atm_files.is_empty() {
        match read_projected(&atm_files, Some(&abs_energy)) {
            Ok(Some(proj)) if proj.spins == spins => {
                components = proj.components;
                sites = Some(proj.sites);
            }
            Ok(Some(proj)) => {
                notes.push(format!(
                    "found projected DOS ({atm_prefix}.pdos_atm#...) beside this file with {} spin channel(s), \
                     while this file has {spins}; showing total DOS only",
                    proj.spins
                ));
            }
            Ok(None) => {
                notes.push(format!(
                    "found projected DOS ({atm_prefix}.pdos_atm#...) beside this file, but on a different energy \
                     grid; open {atm_prefix}.pdos_tot to view them"
                ));
            }
            Err(e) => {
                notes.push(format!("could not read projected DOS ({atm_prefix}.pdos_atm#...) beside this file: {e}"));
            }
        }
    }

    let system = pick_system(&stem, run.prefix.as_deref(), dir);
    let mut dos = Dos {
        format: "Quantum ESPRESSO",
        system,
        energy,
        fermi_note,
        efermi: Some(ef),
        on_path: false,
        spins,
        per: "cell",
        file_total: Some(file_total),
        integrated,
        counts_reliable: true,
        rescaled: None,
        notes,
        components,
        sites,
    };
    check_counts(&mut dos, Some(int_dos_ef), run.nelec);
    Ok(dos)
}

fn parse_pdos_tot_file(path: &Path) -> io::Result<Dos> {
    let dir = path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let name = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
    let stem = name.strip_suffix(".pdos_tot").unwrap_or(name).to_string();
    parse_projwfc_set(dir, &stem, Some(path))
}

fn parse_pdos_atm_file(path: &Path) -> io::Result<Dos> {
    let dir = path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let af = parse_atm_filename(path).ok_or_else(|| bad("bad projwfc pdos_atm filename"))?;
    let tot = dir.join(format!("{}.pdos_tot", af.prefix));
    let tot_path = (tot.is_file() && sniff_pdos_tot(&tot.to_string_lossy())).then_some(tot);
    parse_projwfc_set(dir, &af.prefix, tot_path.as_deref())
}

fn parse_projwfc_set(dir: &Path, stem: &str, tot_path: Option<&Path>) -> io::Result<Dos> {
    let run = QeRunInfo::beside(dir, stem, true);
    let (ef, fermi_note, mut notes) = resolve_sidecar_fermi(&run);

    let tot_data = match tot_path {
        Some(tp) => {
            let text = std::fs::read_to_string(tp)?;
            let (_, rows) = read_table(&text, &tp.display().to_string())?;
            let ncols = rows[0].len();
            let spins = match ncols {
                3 => 1,
                5 => 2,
                n => return Err(bad(format!("QE pdos_tot file has {n} columns (expected 3 or 5)"))),
            };
            let abs_e: Vec<f64> = rows.iter().map(|r| r[0]).collect();
            let tot: Vec<Vec<f64>> = (0..spins).map(|s| rows.iter().map(|r| r[1 + s]).collect()).collect();
            Some((abs_e, spins, tot))
        }
        None => None,
    };

    let (_, atm_files) = find_atm_files(dir, stem, false);
    let proj = if !atm_files.is_empty() {
        read_projected(&atm_files, tot_data.as_ref().map(|t| t.0.as_slice()))?
    } else {
        None
    };

    let (abs_energy, spins, file_total, components, sites) = match (tot_data, proj) {
        (Some((e, s, ft)), Some(p)) => {
            if p.spins != s {
                return Err(bad(format!(
                    "{stem}.pdos_tot has {s} spin channel(s), but {stem}.pdos_atm#... has {}",
                    p.spins
                )));
            }
            (e, s, Some(ft), p.components, Some(p.sites))
        }
        (Some((e, s, ft)), None) => {
            if !atm_files.is_empty() {
                notes.push(format!(
                    "the {stem}.pdos_atm#... files are on a different energy grid from {stem}.pdos_tot; \
                     showing total DOS only"
                ));
            }
            (e, s, Some(ft), Vec::new(), None)
        }
        (None, Some(p)) => (p.energy, p.spins, None, p.components, Some(p.sites)),
        (None, None) => return Err(bad("no Quantum ESPRESSO projected DOS files found")),
    };

    let energy: Vec<f64> = abs_energy.iter().map(|&e| e - ef).collect();
    let system = pick_system(stem, run.prefix.as_deref(), dir);
    let mut dos = Dos {
        format: "Quantum ESPRESSO",
        system,
        energy,
        fermi_note,
        efermi: Some(ef),
        on_path: false,
        spins,
        per: "cell",
        file_total,
        integrated: None,
        counts_reliable: true,
        rescaled: None,
        notes,
        components,
        sites,
    };
    check_counts(&mut dos, run.int_dos_ef, run.nelec);
    Ok(dos)
}

fn resolve_sidecar_fermi(run: &QeRunInfo) -> (f64, String, Vec<String>) {
    match &run.efermi {
        Some((e, src, is_vbm)) => {
            let note = if *is_vbm {
                format!("{e:.4} eV (highest occupied level, from {src})")
            } else {
                format!("{e:.4} eV (from {src})")
            };
            (e.to_owned(), note, Vec::new())
        }
        None => (
            0.0,
            "0 eV (not found; energies are absolute)".into(),
            vec![
                "E_F not found beside this file (projwfc.x files do not carry E_F): energies are unshifted. \
                 Keep the run's .dos, data-file-schema.xml or pw.x output beside them"
                    .into(),
            ],
        ),
    }
}

fn pick_system(stem: &str, xml_prefix: Option<&str>, dir: &Path) -> String {
    if !stem.is_empty() && stem != "pwscf" {
        return stem.to_string();
    }
    if let Some(p) = xml_prefix.filter(|p| !p.is_empty() && *p != "pwscf") {
        return p.to_string();
    }
    dir.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default()
}

/// Parse a standalone `dos.x` text (for tests or callers without sidecar files).
#[cfg(test)]
pub fn parse_dos_str(text: &str) -> io::Result<Dos> {
    let (hdr, rows) = read_table(text, "dos.x")?;
    let ncols = rows[0].len();
    let spins = match ncols {
        3 => 1,
        4 => 2,
        n => return Err(bad(format!("QE dos.x file has {n} columns (expected 3 or 4)"))),
    };
    let ef = parse_header_efermi(&hdr).unwrap_or(0.0);
    let abs_energy: Vec<f64> = rows.iter().map(|r| r[0]).collect();
    let energy: Vec<f64> = abs_energy.iter().map(|&e| e - ef).collect();
    let file_total: Vec<Vec<f64>> = (0..spins).map(|s| rows.iter().map(|r| r[1 + s]).collect()).collect();
    let int_col: Vec<f64> = rows.iter().map(|r| r[ncols - 1]).collect();
    let int_dos_ef = value_at(&abs_energy, &int_col, ef);
    let integrated = (spins == 1).then(|| vec![int_col]);
    let mut dos = Dos {
        format: "Quantum ESPRESSO",
        system: String::new(),
        energy,
        fermi_note: format!("{ef} eV"),
        efermi: Some(ef),
        on_path: false,
        spins,
        per: "cell",
        file_total: Some(file_total),
        integrated,
        counts_reliable: true,
        rescaled: None,
        notes: Vec::new(),
        components: Vec::new(),
        sites: None,
    };
    check_counts(&mut dos, Some(int_dos_ef), None);
    Ok(dos)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::orbital::{column_name, Orbital};
    use std::sync::atomic::{AtomicU64, Ordering};

    fn tmp_dir(tag: &str) -> PathBuf {
        static N: AtomicU64 = AtomicU64::new(0);
        let d = std::env::temp_dir().join(format!("cview_qe_dos_{tag}_{}_{}", std::process::id(), N.fetch_add(1, Ordering::Relaxed)));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn parses_atm_filenames_and_orbitals() {
        let a = parse_atm_filename(Path::new("/x/feco.pdos_atm#1(Fe)_wfc#5(d)")).unwrap();
        assert_eq!((a.prefix.as_str(), a.atom, a.label.as_str(), a.wfc, a.l, a.is_soc), ("feco", 1, "Fe", 5, 2, false));

        let b = parse_atm_filename(Path::new("ws2.pdos_atm#2(W1)_wfc#4(d_j2.5)")).unwrap();
        assert_eq!((b.prefix.as_str(), b.atom, b.label.as_str(), b.wfc, b.l, b.is_soc), ("ws2", 2, "W1", 4, 2, true));

        let c = parse_atm_filename(Path::new("x.pdos_atm#3(Ce)_wfc#2(4f)")).unwrap();
        assert_eq!((c.l, c.is_soc), (3, false));

        assert!(parse_atm_filename(Path::new("feco.pdos_tot")).is_none());
        assert!(parse_atm_filename(Path::new("feco.dos")).is_none());
    }

    #[test]
    fn maps_qe_orbitals_bijectively_into_lm_order() {
        // Every l=0..=3 has 2l+1 distinct LM indices matching its l.
        let ls = column_ls(16).unwrap();
        let mut seen = [false; 16];
        for l in 0..=3 {
            for m in 0..(2 * l + 1) {
                let col = qe_to_lm_col(l, m).unwrap();
                assert_eq!(ls[col], l);
                assert!(!seen[col]);
                seen[col] = true;
            }
        }
        assert!(seen.iter().all(|&x| x));
        // Spot check QE order: p = pz, px, py; d = dz2, dxz, dyz, dx2-y2, dxy.
        assert_eq!(column_name(9, qe_to_lm_col(1, 0).unwrap()), "p<sub>z</sub>");
        assert_eq!(column_name(9, qe_to_lm_col(1, 1).unwrap()), "p<sub>x</sub>");
        assert_eq!(column_name(9, qe_to_lm_col(1, 2).unwrap()), "p<sub>y</sub>");
        assert_eq!(column_name(9, qe_to_lm_col(2, 0).unwrap()), "d<sub>z\u{b2}</sub>");
        assert_eq!(column_name(9, qe_to_lm_col(2, 1).unwrap()), "d<sub>xz</sub>");
        assert_eq!(column_name(9, qe_to_lm_col(2, 2).unwrap()), "d<sub>yz</sub>");
        assert_eq!(column_name(9, qe_to_lm_col(2, 3).unwrap()), "d<sub>x\u{b2}\u{2212}y\u{b2}</sub>");
        assert_eq!(column_name(9, qe_to_lm_col(2, 4).unwrap()), "d<sub>xy</sub>");
    }

    #[test]
    fn reads_nspin1_and_nspin2_dos_x() {
        let s1 = "\
#  E (eV)   dos(E)     Int dos(E) EFermi =   10.000 eV
  8.000  1.0000E+00  0.0000E+00
  9.000  1.0000E+00  1.0000E+00
 10.000  1.0000E+00  2.0000E+00
 11.000  1.0000E+00  3.0000E+00
";
        let d1 = parse_dos_str(s1).unwrap();
        assert_eq!(d1.spins, 1);
        assert!(d1.integrated.is_some());
        assert!(d1.counts_reliable);
        assert!((d1.energy[0] - (-2.0)).abs() < 1e-12);
        assert!((d1.electrons()[0] - 2.0).abs() < 1e-12);

        // nspin=2 with a narrow spike missed by dos(E) but captured by Int dos(E):
        let s2 = "\
#  E (eV)   dosup(E)     dosdw(E)   Int dos(E) EFermi =   10.000 eV
  8.000  1.0000E+00  0.5000E+00  0.0000E+00
  9.000  1.0000E+00  0.5000E+00  5.0000E+00
 10.000  1.0000E+00  0.5000E+00  8.0000E+00
 11.000  1.0000E+00  0.5000E+00  9.5000E+00
";
        let d2 = parse_dos_str(s2).unwrap();
        assert_eq!(d2.spins, 2);
        assert!(d2.integrated.is_none()); // dos.x has only spin-summed Int dos
        assert!(!d2.counts_reliable);
        assert!(d2.notes.iter().any(|n| n.contains("8.0") && n.contains("3.0")));
    }

    #[test]
    fn combines_dos_and_projwfc_with_off_by_one_grid_and_semicore_shells() {
        let dir = tmp_dir("combo");
        // dos.x writes 3 energies; projwfc.x writes 4 (one extra trailing point).
        std::fs::write(
            dir.join("test.dos"),
            "\
#  E (eV)   dosup(E)     dosdw(E)   Int dos(E) EFermi =   10.000 eV
  9.000  2.0000E+00  1.0000E+00  0.0000E+00
 10.000  2.0000E+00  1.0000E+00  3.0000E+00
 11.000  2.0000E+00  1.0000E+00  6.0000E+00
",
        )
        .unwrap();
        std::fs::write(
            dir.join("test.pdos_tot"),
            "\
# E (eV)  dosup(E)   dosdw(E)  pdosup(E)  pdosdw(E)
  9.000  2.000E+00  1.000E+00  2.000E+00  1.000E+00
 10.000  2.000E+00  1.000E+00  2.000E+00  1.000E+00
 11.000  2.000E+00  1.000E+00  2.000E+00  1.000E+00
 12.000  0.000E+00  0.000E+00  0.000E+00  0.000E+00
",
        )
        .unwrap();
        // Atom 1 (Fe): two s shells (semicore + valence) and one p shell (pz, px, py).
        std::fs::write(
            dir.join("test.pdos_atm#1(Fe)_wfc#1(s)"),
            "\
# E (eV)  ldosup(E)  ldosdw(E) pdosup(E)  pdosdw(E)
  9.000  0.40  0.10  0.40  0.10
 10.000  0.40  0.10  0.40  0.10
 11.000  0.40  0.10  0.40  0.10
 12.000  0.00  0.00  0.00  0.00
",
        )
        .unwrap();
        std::fs::write(
            dir.join("test.pdos_atm#1(Fe)_wfc#2(s)"),
            "\
# E (eV)  ldosup(E)  ldosdw(E) pdosup(E)  pdosdw(E)
  9.000  0.60  0.20  0.60  0.20
 10.000  0.60  0.20  0.60  0.20
 11.000  0.60  0.20  0.60  0.20
 12.000  0.00  0.00  0.00  0.00
",
        )
        .unwrap();
        // p: pz=(0.5, 0.1), px=(0.3, 0.2), py=(0.2, 0.4)
        std::fs::write(
            dir.join("test.pdos_atm#1(Fe)_wfc#3(p)"),
            "\
# E (eV)  ldosup(E)  ldosdw(E) pdosup(E)  pdosdw(E)  pdosup(E)  pdosdw(E)  pdosup(E)  pdosdw(E)
  9.000  1.00  0.70  0.50  0.10  0.30  0.20  0.20  0.40
 10.000  1.00  0.70  0.50  0.10  0.30  0.20  0.20  0.40
 11.000  1.00  0.70  0.50  0.10  0.30  0.20  0.20  0.40
 12.000  0.00  0.00  0.00  0.00  0.00  0.00  0.00  0.00
",
        )
        .unwrap();

        let dos_path = dir.join("test.dos");
        assert!(sniff_dos(&dos_path.to_string_lossy()));
        let d = parse(&dos_path.to_string_lossy()).unwrap();
        assert_eq!(d.energy.len(), 3);
        assert_eq!(d.components.len(), 1);
        assert_eq!(d.components[0].label, "Fe");
        assert_eq!(d.components[0].orbitals, vec!["s", "p"]);
        // Both s shells summed: 0.4 + 0.6 = 1.0 up, 0.1 + 0.2 = 0.3 down.
        assert!((d.components[0].pdos[0][0][0] - 1.0).abs() < 1e-6);
        assert!((d.components[0].pdos[0][1][0] - 0.3).abs() < 1e-6);
        // Single orbitals mapped into VASP LM order: py=col 1 (0.2), pz=col 2 (0.5), px=col 3 (0.3).
        let sites = d.sites.as_ref().unwrap();
        assert!((sites.average(&[0], Some(Orbital::M(1)), 0)[0] - 0.2).abs() < 1e-5);
        assert!((sites.average(&[0], Some(Orbital::M(2)), 0)[0] - 0.5).abs() < 1e-5);
        assert!((sites.average(&[0], Some(Orbital::M(3)), 0)[0] - 0.3).abs() < 1e-5);

        // Opening pdos_tot directly picks up E_F from test.dos and keeps all 4 energies.
        let tot_path = dir.join("test.pdos_tot");
        assert!(sniff_pdos_tot(&tot_path.to_string_lossy()));
        let d_tot = parse(&tot_path.to_string_lossy()).unwrap();
        assert_eq!(d_tot.energy.len(), 4);
        assert!(d_tot.fermi_note.contains("10.0000 eV"));
        assert_eq!(d_tot.components.len(), 1);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn soc_projwfc_sums_j_shells_into_l_only() {
        let dir = tmp_dir("soc");
        std::fs::write(
            dir.join("out.xml"),
            "<qes:espresso>\n<output><band_structure><nelec>10.0</nelec><fermi_energy>0.5</fermi_energy></band_structure></output>\n</qes:espresso>\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("w.pdos_tot"),
            "# E (eV)  dos(E)    pdos(E)\n 12.0  2.0  1.8\n 14.0  2.0  1.8\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("w.pdos_atm#1(W)_wfc#1(d_j1.5)"),
            "# E (eV)  ldos(E)  pdos(E)  pdos(E)  pdos(E)  pdos(E)\n 12.0  0.6  0.15  0.15  0.15  0.15\n 14.0  0.6  0.15  0.15  0.15  0.15\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("w.pdos_atm#1(W)_wfc#2(d_j2.5)"),
            "# E (eV)  ldos(E)  pdos(E)  pdos(E)  pdos(E)  pdos(E)  pdos(E)  pdos(E)\n 12.0  1.2  0.2  0.2  0.2  0.2  0.2  0.2\n 14.0  1.2  0.2  0.2  0.2  0.2  0.2  0.2\n",
        )
        .unwrap();
        // Put XML under w.xml so stem matches.
        std::fs::rename(dir.join("out.xml"), dir.join("w.xml")).unwrap();

        let d = parse(&dir.join("w.pdos_tot").to_string_lossy()).unwrap();
        assert_eq!(d.spins, 1);
        assert!((d.energy[0] - (12.0 - 0.5 * HA_EV)).abs() < 1e-6);
        assert_eq!(d.components[0].orbitals, vec!["s", "p", "d"]);
        assert!((d.components[0].pdos[2][0][0] - 1.8).abs() < 1e-6);
        // SOC: SiteDos is l-only (not real-harmonic lm).
        assert!(!crate::model::orbital::is_lm(d.sites.as_ref().unwrap().ls.len()));

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn mismatched_grid_does_not_interpolate_and_warns() {
        let dir = tmp_dir("mismatch");
        std::fs::write(
            dir.join("m.dos"),
            "#  E (eV)   dos(E)     Int dos(E) EFermi =   0.0 eV\n -2.0 1.0 0.0\n  0.0 1.0 2.0\n  2.0 1.0 4.0\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("m.pdos_atm#1(Si)_wfc#1(s)"),
            "# E (eV)  ldos(E)  pdos(E)\n -5.0 1.0 1.0\n -4.0 1.0 1.0\n",
        )
        .unwrap();
        let d = parse(&dir.join("m.dos").to_string_lossy()).unwrap();
        assert!(d.components.is_empty());
        assert!(d.notes.iter().any(|n| n.contains("different energy grid")));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pw_output_fermi_prefers_nscf_over_scf_and_handles_insulator() {
        let dir = tmp_dir("pw_ef");
        std::fs::write(
            dir.join("a_scf.out"),
            "     Program PWSCF v.7.6\n     number of electrons       =        16.00\n     the Fermi energy is    10.0000 ev\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("b_run.out"),
            "     Program PWSCF v.7.6\n     number of electrons       =        16.00\n     the Fermi energy is    10.5000 ev\n     (compare with:    10.0000 eV, computed in scf)\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("x.pdos_tot"),
            "# E (eV)  dos(E)    pdos(E)\n  9.5  1.0  1.0\n 10.5  1.0  1.0\n",
        )
        .unwrap();
        let d = parse(&dir.join("x.pdos_tot").to_string_lossy()).unwrap();
        assert!((d.energy[1]).abs() < 1e-9);
        assert!(d.fermi_note.contains("10.5000 eV") && d.fermi_note.contains("b_run.out"));
        let _ = std::fs::remove_dir_all(&dir);

        // Insulator: highest occupied, lowest unoccupied level.
        let dir2 = tmp_dir("pw_ins");
        std::fs::write(
            dir2.join("scf.out"),
            "     Program PWSCF v.7.6\n     number of electrons       =         8.00\n     highest occupied, lowest unoccupied level (ev):     6.1234    7.5678\n",
        )
        .unwrap();
        std::fs::write(
            dir2.join("si.pdos_tot"),
            "# E (eV)  dos(E)    pdos(E)\n  5.1234  1.0  1.0\n  6.1234  1.0  1.0\n",
        )
        .unwrap();
        let d2 = parse(&dir2.join("si.pdos_tot").to_string_lossy()).unwrap();
        assert!((d2.energy[1]).abs() < 1e-9);
        assert!(d2.fermi_note.contains("highest occupied level"));
        let _ = std::fs::remove_dir_all(&dir2);
    }

    #[test]
    fn non_contiguous_species_and_split_magnetic_labels() {
        let dir = tmp_dir("split");
        std::fs::write(
            dir.join("afm.pdos_tot"),
            "# E (eV)  dos(E)    pdos(E)\n  0.0  4.0  4.0\n  1.0  4.0  4.0\n",
        )
        .unwrap();
        for (atm, lbl, val) in [(1, "Fe1", 1.0), (2, "O", 0.5), (3, "Fe2", 2.0), (4, "O", 0.5)] {
            std::fs::write(
                dir.join(format!("afm.pdos_atm#{atm}({lbl})_wfc#1(s)")),
                format!("# E (eV)  ldos(E)  pdos(E)\n  0.0  {val}  {val}\n  1.0  {val}  {val}\n"),
            )
            .unwrap();
        }
        let d = parse(&dir.join("afm.pdos_tot").to_string_lossy()).unwrap();
        let names: Vec<(&str, &str, usize)> = d.components.iter().map(|c| (c.label.as_str(), c.element.as_str(), c.sites)).collect();
        assert_eq!(names, vec![("Fe1", "Fe", 1), ("O", "O", 2), ("Fe2", "Fe", 1)]);
        let sites = d.sites.as_ref().unwrap();
        assert_eq!(sites.elements, vec!["Fe", "O", "Fe", "O"]);
        assert_eq!(sites.component, vec![0, 1, 2, 1]);
        // Missing E_F emits a warning note.
        assert!(d.notes.iter().any(|n| n.contains("E_F not found")));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn damaged_files_do_not_panic() {
        crate::io::damage::check("a.dos", "#  E (eV)   dosup(E)     dosdw(E)   Int dos(E) EFermi =   10.000 eV\n  9.000  2.0000E+00  1.0000E+00  0.0000E+00\n 10.000  2.0000E+00  1.0000E+00  3.0000E+00\n 11.000  2.0000E+00  1.0000E+00  6.0000E+00\n".as_bytes());
    }
}
