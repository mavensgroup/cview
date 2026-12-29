// src/io/qe_bands.rs
//
// Quantum ESPRESSO band structures and fat bands:
//
// Plain bands:
//   - QE XML (`<prefix>.xml` or `<outdir>/<prefix>.save/data-file-schema.xml`
//     from `pw.x` with `calculation = 'bands'`): holds cell, atoms, spin
//     channels, k-points (Cartesian 2π/alat → fractional), eigenvalues (Hartree
//     → eV) and the SCF/NSCF E_F in one file.
//   - `bands.x` `filband` (`&plot nbnd= ..., nks= ... /`, e.g. `bands.dat`):
//     k-points in 2π/alat and eigenvalues in eV. For spin-polarized runs, an
//     `_up`/`_dn` (or `_down`) sibling with the same k-points is paired
//     automatically. Cell, atoms and E_F come from QE XML or `pw.x` files
//     beside it.
//
// Corner names:
//   - From a `K_POINTS {crystal_b}` / `{tpiba_b}` block in a `*.in`/`*.pwi`/
//     `*.qe` file beside the run (`0.0 0.5 0.0 12 ! X`), else the lattice's
//     Setyawan–Curtarolo standard points (`vasprun_bands::standard_labels`).
//
// Fat bands (`Load Fat Bands`):
//   - `projwfc.x` `filproj` (`*.projwfc_up` + `*.projwfc_down` for nspin=2, or
//     a single `filproj` for nspin=1 / non-collinear): self-contained state
//     table and `|<phi|psi>|^2` per (k, band).
//   - Fallback: `<outdir>/<prefix>.save/atomic_proj.xml` (`|Re + i Im|^2`)
//     paired with the state table printed in `projwfc*.out`.
//   Multiple radial shells of the same (atom, l, m) are summed, and QE's
//   `ylmr2` real-harmonic order is mapped into `model::orbital`'s canonical
//   column order (for SOC runs, `_j`/lspinorb states are summed per l).

use crate::io::qe_dos::{element_of_label, qe_to_lm_col};
use crate::io::sprkkr_dos::fortran_float;
use crate::io::vasprun_bands::{label_of, standard_labels, Fat};
use crate::model::bands::{is_scattered, path_geometry, pretty_label, BandComponent, Bands, Weights};
use crate::model::dos::RY_EV;
use crate::model::orbital::{atoms_text, column_ls};
use std::collections::HashMap;
use std::io::{self, BufRead};
use std::path::{Path, PathBuf};

const BOHR_TO_ANG: f64 = 0.529_177_210_9;
const HA_EV: f64 = 2.0 * RY_EV;

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Split numbers that may touch at a minus sign (`0.0000-0.5000`).
fn split_numbers(s: &str) -> Option<Vec<f64>> {
    let mut t = String::with_capacity(s.len() + 8);
    let mut last = ' ';
    for c in s.chars() {
        if c == '-' && (last.is_ascii_digit() || last == '.') {
            t.push(' ');
        }
        t.push(c);
        last = c;
    }
    t.split_whitespace().map(fortran_float).collect()
}

/// Reciprocal basis (rows, no 2π) of a real-space lattice in Å.
fn reciprocal(b: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let c = cross(b[1], b[2]);
    let v: f64 = (0..3).map(|i| b[0][i] * c[i]).sum();
    (v.abs() > 1e-9).then(|| [c, cross(b[2], b[0]), cross(b[0], b[1])].map(|r| r.map(|x| x / v)))
}

/// Convert Cartesian k-point (units of `2π / alat`) to fractional coordinates
/// using the real-space cell vectors `a_bohr` (Bohr) and `alat` (Bohr).
fn cart_tpiba_to_frac(k: [f64; 3], a_bohr: &[[f64; 3]; 3], alat: f64) -> [f64; 3] {
    [0, 1, 2].map(|i| (a_bohr[i][0] * k[0] + a_bohr[i][1] * k[1] + a_bohr[i][2] * k[2]) / alat)
}

/// True if `path` is a Quantum ESPRESSO `qes:espresso` XML file.
pub fn is_qe_xml(path: &str) -> bool {
    let Ok(f) = std::fs::File::open(path) else { return false };
    let mut r = io::BufReader::new(f);
    for _ in 0..6 {
        let mut line = String::new();
        if r.read_line(&mut line).unwrap_or(0) == 0 {
            break;
        }
        if line.contains("qes:espresso") || line.contains("quantum-espresso.org") {
            return true;
        }
    }
    false
}

/// True if `path` is a QE XML file whose `<calculation>` is `bands` (or has
/// `<band_structure>` without `<monkhorst_pack>`), suitable for direct open.
pub fn is_qe_bands_xml(path: &str) -> bool {
    if !is_qe_xml(path) {
        return false;
    }
    let Ok(f) = std::fs::File::open(path) else { return false };
    let mut calc_bands = false;
    let mut has_mesh = false;
    let mut has_bs = false;
    for line in io::BufReader::new(f).lines().take(2500).map_while(Result::ok) {
        let t = line.trim();
        if t.contains("<calculation>") {
            if let Some(v) = tag_inner(t, "calculation") {
                if v.eq_ignore_ascii_case("bands") {
                    calc_bands = true;
                }
            }
        }
        if t.contains("<monkhorst_pack") {
            has_mesh = true;
        }
        if t.contains("<band_structure>") || t.contains("<band_structure ") {
            has_bs = true;
        }
        if t.contains("<ks_energies>") {
            break;
        }
    }
    calc_bands || (has_bs && !has_mesh)
}

/// Parse `&plot nbnd= ..., nks= ... /` header from a `bands.x` `filband` file.
fn parse_filband_header(line: &str) -> Option<(usize, usize)> {
    let low = line.to_ascii_lowercase();
    if !low.contains("&plot") {
        return None;
    }
    let extract = |key: &str| -> Option<usize> {
        let k = low.find(key)?;
        let rest = line[k + key.len()..].trim_start().strip_prefix('=')?;
        let tok = rest.trim_start().split(|c: char| c.is_whitespace() || c == ',' || c == '/').next()?;
        tok.parse().ok()
    };
    let nbnd = extract("nbnd")?;
    let nks = extract("nks")?;
    (nbnd > 0 && nks > 0).then_some((nbnd, nks))
}

/// True if `path` starts with QE `bands.x` `&plot nbnd=..., nks=... /`.
pub fn is_filband(path: &str) -> bool {
    let Ok(f) = std::fs::File::open(path) else { return false };
    let mut r = io::BufReader::new(f);
    for _ in 0..4 {
        let mut line = String::new();
        if r.read_line(&mut line).unwrap_or(0) == 0 {
            break;
        }
        if line.trim().is_empty() {
            continue;
        }
        return parse_filband_header(&line).is_some();
    }
    false
}

/// True if `path` is a QE band file CView opens straight in Band Structure
/// (`bands.x` `filband` or a `calculation = 'bands'` QE XML).
pub fn is_bands_file(path: &str) -> bool {
    is_filband(path) || is_qe_bands_xml(path)
}

/// True if `load_bands_cancellable` should route `path` to `qe_bands`
/// (includes SCF/NSCF QE XML so opening one in Band Structure explains why
/// a mesh has no band path).
pub fn sniff(path: &str) -> bool {
    is_filband(path) || is_qe_xml(path)
}

/// Find a QE band file in `dir`: prefers a `calculation = 'bands'` QE XML
/// (in `dir` or immediate subdirectories such as `out/<prefix>.xml` /
/// `out/<prefix>.save/data-file-schema.xml`), else a `bands.x` `filband` file.
pub fn find_bands_in(dir: &Path) -> Option<PathBuf> {
    let mut xmls: Vec<(std::time::SystemTime, PathBuf)> = Vec::new();
    let mut filbands: Vec<(std::time::SystemTime, PathBuf)> = Vec::new();
    let mtime = |p: &Path| std::fs::metadata(p).and_then(|m| m.modified()).unwrap_or(std::time::UNIX_EPOCH);

    let mut check_xml = |p: PathBuf| {
        if p.is_file() && is_qe_bands_xml(&p.to_string_lossy()) {
            xmls.push((mtime(&p), p));
        }
    };

    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if p.is_file() {
            let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
            if name.ends_with(".xml") && !name.contains("vasprun") {
                check_xml(p);
            } else if !name.ends_with(".gnu") && !name.ends_with(".rap") && is_filband(&p.to_string_lossy()) {
                filbands.push((mtime(&p), p));
            }
        } else if p.is_dir() {
            if p.extension().and_then(|x| x.to_str()) == Some("save") {
                check_xml(p.join("data-file-schema.xml"));
            } else {
                for sub in std::fs::read_dir(&p).into_iter().flatten().flatten() {
                    let sp = sub.path();
                    if sp.is_file() && sp.extension().and_then(|x| x.to_str()) == Some("xml") {
                        check_xml(sp);
                    } else if sp.is_dir() && sp.extension().and_then(|x| x.to_str()) == Some("save") {
                        check_xml(sp.join("data-file-schema.xml"));
                    }
                }
            }
        }
    }

    if !xmls.is_empty() {
        xmls.sort_by_key(|x| std::cmp::Reverse(x.0));
        return Some(xmls.remove(0).1);
    }
    if !filbands.is_empty() {
        // Prefer spin-up if both `_up` and `_dn` exist with equal timestamps.
        filbands.sort_by(|a, b| {
            let up = |p: &Path| p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.to_ascii_lowercase().contains("up"));
            up(&b.1).cmp(&up(&a.1)).then(b.0.cmp(&a.0)).then(a.1.cmp(&b.1))
        });
        return Some(filbands.remove(0).1);
    }
    None
}

/// Candidate run directories for sidecar files (`bands.in`, `scf.out`,
/// `*.projwfc_up`, `atomic_proj.xml`), starting from `path`'s folder and
/// stepping up out of `*.save/` and `outdir/` (e.g. `out/`).
fn run_dirs_for(path: &Path) -> Vec<PathBuf> {
    let mut dirs = Vec::new();
    let Some(p1) = path.parent().filter(|d| !d.as_os_str().is_empty()) else {
        return vec![PathBuf::from(".")];
    };
    dirs.push(p1.to_path_buf());
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
    let in_save = p1.extension().and_then(|e| e.to_str()) == Some("save");
    if in_save || name.ends_with(".xml") {
        if let Some(p2) = p1.parent().filter(|d| !d.as_os_str().is_empty()) {
            dirs.push(p2.to_path_buf());
            if in_save {
                if let Some(p3) = p2.parent().filter(|d| !d.as_os_str().is_empty()) {
                    dirs.push(p3.to_path_buf());
                }
            }
        }
    }
    dirs
}

fn tag_inner<'a>(line: &'a str, tag: &str) -> Option<&'a str> {
    let open = format!("<{tag}");
    let close = format!("</{tag}>");
    let a = line.find(&open)?;
    let gt = line[a..].find('>')? + a + 1;
    let b = line[gt..].find(&close)? + gt;
    Some(line[gt..b].trim())
}

fn attr_value<'a>(line: &'a str, attr: &str) -> Option<&'a str> {
    let key = format!("{attr}=\"");
    let a = line.find(&key)? + key.len();
    let b = line[a..].find('"')? + a;
    Some(line[a..b].trim())
}

/// Parsed QE XML band run.
struct XmlBands {
    prefix: String,
    calculation: String,
    alat: f64,
    a_bohr: [[f64; 3]; 3],
    /// Species labels per atom in ATOMIC_POSITIONS order (`"Fe"`, `"Fe1"`, ...).
    atom_labels: Vec<String>,
    noncolin: bool,
    is_mesh: bool,
    efermi: Option<f64>,
    vbm: Option<f64>,
    nelec: Option<f64>,
    /// Cartesian k-points in `2π / alat`.
    k_cart: Vec<[f64; 3]>,
    kweights: Vec<f64>,
    /// `eigen[spin][k][band]` in eV.
    eigen: Vec<Vec<Vec<f64>>>,
}

/// Stream-read a QE `qes:espresso` XML file (`data-file-schema.xml` or `<prefix>.xml`).
fn read_xml_bands(path: &Path, cancelled: &dyn Fn() -> bool) -> io::Result<Option<XmlBands>> {
    let f = std::fs::File::open(path)?;
    let reader = io::BufReader::with_capacity(256 << 10, f);

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Collect {
        None,
        A1,
        A2,
        A3,
        KPoint,
        Eigen,
    }

    let mut is_qe = false;
    let mut in_input = false;
    let mut in_output = false;
    let mut in_struct = false;
    let mut in_bands = false;
    let mut in_ks = false;
    let mut collect = Collect::None;
    let mut buf = String::new();

    let mut prefix = String::new();
    let mut calculation = String::new();
    let mut alat: Option<f64> = None;
    let mut a_bohr = [[0.0; 3]; 3];
    let mut a_seen = [false; 3];
    let mut atom_labels: Vec<String> = Vec::new();
    let mut lsda = false;
    let mut noncolin = false;
    let mut nbnd_up: Option<usize> = None;
    let mut nbnd_dw: Option<usize> = None;
    let mut is_mesh = false;
    let mut efermi: Option<f64> = None;
    let mut vbm: Option<f64> = None;
    let mut nelec: Option<f64> = None;
    let mut k_cart: Vec<[f64; 3]> = Vec::new();
    let mut kweights: Vec<f64> = Vec::new();
    let mut eigen_up: Vec<Vec<f64>> = Vec::new();
    let mut eigen_dn: Vec<Vec<f64>> = Vec::new();
    let mut cur_weight = 1.0f64;

    let flush = |which: Collect,
                 text: &str,
                 a_bohr: &mut [[f64; 3]; 3],
                 a_seen: &mut [bool; 3],
                 k_cart: &mut Vec<[f64; 3]>,
                 kweights: &mut Vec<f64>,
                 cur_weight: f64,
                 lsda: bool,
                 nbnd_up: Option<usize>,
                 nbnd_dw: Option<usize>,
                 eigen_up: &mut Vec<Vec<f64>>,
                 eigen_dn: &mut Vec<Vec<f64>>|
     -> io::Result<()> {
        let vals: Vec<f64> = text
            .split_whitespace()
            .map(|s| fortran_float(s).ok_or_else(|| bad(format!("QE XML: bad number '{s}'"))))
            .collect::<io::Result<_>>()?;
        match which {
            Collect::None => {}
            Collect::A1 | Collect::A2 | Collect::A3 => {
                if vals.len() < 3 {
                    return Err(bad("QE XML: incomplete cell vector"));
                }
                let idx = match which {
                    Collect::A1 => 0,
                    Collect::A2 => 1,
                    _ => 2,
                };
                a_bohr[idx] = [vals[0], vals[1], vals[2]];
                a_seen[idx] = true;
            }
            Collect::KPoint => {
                if vals.len() < 3 {
                    return Err(bad("QE XML: incomplete k_point"));
                }
                k_cart.push([vals[0], vals[1], vals[2]]);
                kweights.push(cur_weight);
            }
            Collect::Eigen => {
                let ev: Vec<f64> = vals.into_iter().map(|ha| ha * HA_EV).collect();
                if lsda {
                    let nu = nbnd_up.unwrap_or(ev.len() / 2);
                    let nd = nbnd_dw.unwrap_or(ev.len().saturating_sub(nu));
                    if ev.len() < nu + nd {
                        return Err(bad("QE XML: fewer eigenvalues than nbnd_up + nbnd_dw"));
                    }
                    eigen_up.push(ev[..nu].to_vec());
                    eigen_dn.push(ev[nu..nu + nd].to_vec());
                } else {
                    eigen_up.push(ev);
                }
            }
        }
        Ok(())
    };

    for (n, line) in reader.lines().enumerate() {
        if n % 4096 == 0 && cancelled() {
            return Ok(None);
        }
        let line = line?;
        let t = line.trim();
        if n < 6 && (t.contains("qes:espresso") || t.contains("quantum-espresso.org")) {
            is_qe = true;
        }
        if n == 6 && !is_qe {
            return Err(bad("not a Quantum ESPRESSO XML file"));
        }

        // If currently collecting multi-line tag body:
        if collect != Collect::None {
            let end_tag = match collect {
                Collect::A1 => "</a1>",
                Collect::A2 => "</a2>",
                Collect::A3 => "</a3>",
                Collect::KPoint => "</k_point>",
                Collect::Eigen => "</eigenvalues>",
                Collect::None => "",
            };
            if let Some(pos) = t.find(end_tag) {
                buf.push(' ');
                buf.push_str(&t[..pos]);
                flush(
                    collect,
                    &buf,
                    &mut a_bohr,
                    &mut a_seen,
                    &mut k_cart,
                    &mut kweights,
                    cur_weight,
                    lsda,
                    nbnd_up,
                    nbnd_dw,
                    &mut eigen_up,
                    &mut eigen_dn,
                )?;
                buf.clear();
                collect = Collect::None;
            } else {
                buf.push(' ');
                buf.push_str(t);
            }
            continue;
        }

        if t.starts_with("<input>") || t.starts_with("<input ") {
            in_input = true;
        } else if t.starts_with("</input>") {
            in_input = false;
        } else if t.starts_with("<output>") || t.starts_with("<output ") {
            in_output = true;
        } else if t.starts_with("</output>") {
            break;
        }

        if in_input {
            if prefix.is_empty() && t.contains("<prefix>") {
                if let Some(v) = tag_inner(t, "prefix") {
                    prefix = v.to_string();
                }
            }
            if calculation.is_empty() && t.contains("<calculation>") {
                if let Some(v) = tag_inner(t, "calculation") {
                    calculation = v.to_string();
                }
            }
        }

        if !in_output {
            continue;
        }

        if t.contains("<atomic_structure") {
            in_struct = true;
            alat = attr_value(t, "alat").and_then(fortran_float);
        }
        if in_struct {
            if t.contains("<atom ") {
                if let Some(name) = attr_value(t, "name") {
                    atom_labels.push(name.to_string());
                }
            }
            for (tag, end, kind) in [
                ("<a1", "</a1>", Collect::A1),
                ("<a2", "</a2>", Collect::A2),
                ("<a3", "</a3>", Collect::A3),
            ] {
                if let Some(pos) = t.find(tag) {
                    let sub = &t[pos..];
                    if let Some(gt) = sub.find('>') {
                        let after = &sub[gt + 1..];
                        if let Some(ep) = after.find(end) {
                            flush(
                                kind,
                                &after[..ep],
                                &mut a_bohr,
                                &mut a_seen,
                                &mut k_cart,
                                &mut kweights,
                                cur_weight,
                                lsda,
                                nbnd_up,
                                nbnd_dw,
                                &mut eigen_up,
                                &mut eigen_dn,
                            )?;
                        } else {
                            buf.clear();
                            buf.push_str(after);
                            collect = kind;
                        }
                    }
                }
            }
            if t.contains("</atomic_structure>") {
                in_struct = false;
            }
        }

        if t.starts_with("<band_structure>") || t.starts_with("<band_structure ") {
            in_bands = true;
        } else if t.starts_with("</band_structure>") {
            break;
        } else if in_bands {
            if t.starts_with("<ks_energies>") || t.starts_with("<ks_energies ") {
                in_ks = true;
            } else if t.starts_with("</ks_energies>") {
                in_ks = false;
            } else if !in_ks {
                if t.contains("<lsda>") {
                    lsda = tag_inner(t, "lsda").is_some_and(|v| v.eq_ignore_ascii_case("true"));
                } else if t.contains("<noncolin>") {
                    noncolin = tag_inner(t, "noncolin").is_some_and(|v| v.eq_ignore_ascii_case("true"));
                } else if t.contains("<nbnd_up>") {
                    nbnd_up = tag_inner(t, "nbnd_up").and_then(|v| v.parse().ok());
                } else if t.contains("<nbnd_dw>") {
                    nbnd_dw = tag_inner(t, "nbnd_dw").and_then(|v| v.parse().ok());
                } else if t.contains("<fermi_energy>") {
                    efermi = tag_inner(t, "fermi_energy").and_then(fortran_float).map(|ha| ha * HA_EV);
                } else if t.contains("<highestOccupiedLevel>") {
                    vbm = tag_inner(t, "highestOccupiedLevel").and_then(fortran_float).map(|ha| ha * HA_EV);
                } else if t.contains("<nelec>") {
                    nelec = tag_inner(t, "nelec").and_then(fortran_float);
                } else if t.contains("<monkhorst_pack") {
                    is_mesh = true;
                }
            } else {
                // Inside <ks_energies>
                if t.starts_with("<k_point") {
                    cur_weight = attr_value(t, "weight").and_then(fortran_float).unwrap_or(1.0);
                    if let Some(gt) = t.find('>') {
                        let after = &t[gt + 1..];
                        if let Some(ep) = after.find("</k_point>") {
                            flush(
                                Collect::KPoint,
                                &after[..ep],
                                &mut a_bohr,
                                &mut a_seen,
                                &mut k_cart,
                                &mut kweights,
                                cur_weight,
                                lsda,
                                nbnd_up,
                                nbnd_dw,
                                &mut eigen_up,
                                &mut eigen_dn,
                            )?;
                        } else {
                            buf.clear();
                            buf.push_str(after);
                            collect = Collect::KPoint;
                        }
                    }
                } else if t.starts_with("<eigenvalues") {
                    if let Some(gt) = t.find('>') {
                        let after = &t[gt + 1..];
                        if let Some(ep) = after.find("</eigenvalues>") {
                            flush(
                                Collect::Eigen,
                                &after[..ep],
                                &mut a_bohr,
                                &mut a_seen,
                                &mut k_cart,
                                &mut kweights,
                                cur_weight,
                                lsda,
                                nbnd_up,
                                nbnd_dw,
                                &mut eigen_up,
                                &mut eigen_dn,
                            )?;
                        } else {
                            buf.clear();
                            buf.push_str(after);
                            collect = Collect::Eigen;
                        }
                    }
                }
            }
        }
    }

    if !is_qe {
        return Err(bad("not a Quantum ESPRESSO XML file"));
    }
    if !a_seen.iter().all(|&x| x) {
        return Err(bad("QE XML: missing unit cell vectors"));
    }
    let alat = alat.filter(|&a| a > 1e-6).unwrap_or_else(|| {
        (a_bohr[0][0].powi(2) + a_bohr[0][1].powi(2) + a_bohr[0][2].powi(2)).sqrt().max(1.0)
    });
    let eigen = if lsda { vec![eigen_up, eigen_dn] } else { vec![eigen_up] };
    Ok(Some(XmlBands {
        prefix,
        calculation,
        alat,
        a_bohr,
        atom_labels,
        noncolin,
        is_mesh,
        efermi,
        vbm,
        nelec,
        k_cart,
        kweights,
        eigen,
    }))
}

type FilbandData = (Vec<[f64; 3]>, Vec<Vec<f64>>);

/// Read one `bands.x` `filband` file: returns `(k_cart in 2π/alat, eigen[k][band] in eV)`.
fn read_filband_single(path: &Path) -> io::Result<FilbandData> {
    let text = std::fs::read_to_string(path)?;
    let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
    let hdr = lines.next().ok_or_else(|| bad("empty bands.x file"))?;
    let (nbnd, nks) = parse_filband_header(hdr).ok_or_else(|| bad("not a QE bands.x filband file (&plot nbnd=..., nks=... /)"))?;
    let mut k_cart = Vec::with_capacity(super::reserve_for(nks));
    let mut eigen = Vec::with_capacity(super::reserve_for(nks));
    for ik in 0..nks {
        let kline = lines.next().ok_or_else(|| bad(format!("bands.x file ends at k-point {} of {nks}", ik + 1)))?;
        let kv = split_numbers(kline).filter(|v| v.len() >= 3).ok_or_else(|| bad(format!("bad k-point line '{kline}'")))?;
        k_cart.push([kv[0], kv[1], kv[2]]);
        let mut bands = Vec::with_capacity(super::reserve_for(nbnd));
        while bands.len() < nbnd {
            let bline = lines
                .next()
                .ok_or_else(|| bad(format!("bands.x file ends mid-eigenvalues at k-point {}", ik + 1)))?;
            let vals = split_numbers(bline).ok_or_else(|| bad(format!("bad eigenvalue line '{bline}'")))?;
            bands.extend(vals);
        }
        bands.truncate(nbnd);
        eigen.push(bands);
    }
    Ok((k_cart, eigen))
}

/// Look for the opposite spin sibling of a `bands.x` file (`_up`↔`_dn`/`_down`, `.up`↔`.dn`/`.down`).
/// Returns `(is_self_down, sibling_path)`.
fn find_spin_sibling(path: &Path) -> Option<(bool, PathBuf)> {
    let dir = path.parent()?;
    let name = path.file_name()?.to_str()?;
    let low = name.to_ascii_lowercase();
    for (up, downs) in [("_up", &["_dn", "_down"][..]), (".up", &[".dn", ".down"][..]), ("-up", &["-dn", "-down"][..])] {
        if let Some(pos) = low.rfind(up) {
            for &dn in downs {
                let cand = format!("{}{}{}", &name[..pos], dn, &name[pos + up.len()..]);
                let p = dir.join(cand);
                if p.is_file() && is_filband(&p.to_string_lossy()) {
                    return Some((false, p));
                }
            }
        }
        for &dn in downs {
            if let Some(pos) = low.rfind(dn) {
                let cand = format!("{}{}{}", &name[..pos], up, &name[pos + dn.len()..]);
                let p = dir.join(cand);
                if p.is_file() && is_filband(&p.to_string_lossy()) {
                    return Some((true, p));
                }
            }
        }
    }
    None
}

/// Find a QE XML file in `dirs` (or immediate subdirectories like `out/`).
fn find_xml_in(dirs: &[PathBuf]) -> Option<PathBuf> {
    let mut found = Vec::new();
    for dir in dirs {
        for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
            let p = e.path();
            if p.is_file() && p.extension().and_then(|x| x.to_str()) == Some("xml") && is_qe_xml(&p.to_string_lossy()) {
                found.push(p);
            } else if p.is_dir() {
                if p.extension().and_then(|x| x.to_str()) == Some("save") {
                    let xml = p.join("data-file-schema.xml");
                    if xml.is_file() && is_qe_xml(&xml.to_string_lossy()) {
                        found.push(xml);
                    }
                } else {
                    for sub in std::fs::read_dir(&p).into_iter().flatten().flatten() {
                        let sp = sub.path();
                        if sp.is_file() && sp.extension().and_then(|x| x.to_str()) == Some("xml") && is_qe_xml(&sp.to_string_lossy()) {
                            found.push(sp);
                        } else if sp.is_dir() && sp.extension().and_then(|x| x.to_str()) == Some("save") {
                            let xml = sp.join("data-file-schema.xml");
                            if xml.is_file() && is_qe_xml(&xml.to_string_lossy()) {
                                found.push(xml);
                            }
                        }
                    }
                }
            }
        }
        if !found.is_empty() {
            break;
        }
    }
    found.sort();
    found.into_iter().next()
}

/// Read E_F (or highest occupied level) from `*.dos` or `pw.x` outputs in `dirs`.
pub(crate) fn find_sidecar_fermi(dirs: &[PathBuf]) -> Option<(f64, String, bool)> {
    // 1. `pw.x` output (`nscf.out` preferred over `scf.out`, newest first).
    let mut outs: Vec<(bool, std::time::SystemTime, PathBuf, f64, bool)> = Vec::new();
    for dir in dirs {
        for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
            let p = e.path();
            if !p.is_file() {
                continue;
            }
            let ext = p.extension().and_then(|x| x.to_str()).unwrap_or("").to_ascii_lowercase();
            if !matches!(ext.as_str(), "out" | "pwo" | "log") {
                continue;
            }
            let Ok(f) = std::fs::File::open(&p) else { continue };
            let mut is_pw = false;
            let mut is_nscf = p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.to_ascii_lowercase().contains("nscf"));
            let mut ef = None;
            let mut vbm = None;
            for (n, l) in io::BufReader::new(f).lines().map_while(Result::ok).enumerate() {
                if n < 25 && l.contains("Program PWSCF") {
                    is_pw = true;
                }
                if n == 25 && !is_pw {
                    break;
                }
                let t = l.trim();
                let low = t.to_ascii_lowercase();
                if low.starts_with("the fermi energy is") {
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
            if is_pw {
                if let Some((e_val, is_vbm)) = ef.map(|x| (x, false)).or_else(|| vbm.map(|x| (x, true))) {
                    let mt = e.metadata().and_then(|m| m.modified()).unwrap_or(std::time::UNIX_EPOCH);
                    outs.push((is_nscf, mt, p, e_val, is_vbm));
                }
            }
        }
    }
    outs.sort_by_key(|x| (std::cmp::Reverse(x.0), std::cmp::Reverse(x.1)));
    if let Some((_, _, p, e, is_vbm)) = outs.into_iter().next() {
        let name = p.file_name().unwrap_or_default().to_string_lossy().to_string();
        return Some((e, name, is_vbm));
    }

    // 2. QE `dos.x` file (`# ... EFermi = X eV`).
    for dir in dirs {
        for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
            let p = e.path();
            if p.is_file() && crate::io::qe_dos::sniff_dos(&p.to_string_lossy()) {
                if let Ok(f) = std::fs::File::open(&p) {
                    let mut line = String::new();
                    if io::BufReader::new(f).read_line(&mut line).is_ok() {
                        let low = line.to_ascii_lowercase();
                        if let Some(k) = low.find("efermi") {
                            if let Some(v) = line[k + "efermi".len()..]
                                .trim_start()
                                .strip_prefix('=')
                                .and_then(|r| r.split_whitespace().next())
                                .and_then(fortran_float)
                            {
                                let name = p.file_name().unwrap_or_default().to_string_lossy().to_string();
                                return Some((v, name, false));
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

/// Extract labelled high-symmetry points from a QE input file's `K_POINTS` card
/// (`{crystal_b}`, `{tpiba_b}`, `{crystal}`, `{tpiba}`).
fn parse_qe_input_klabels(text: &str, a_bohr: Option<&[[f64; 3]; 3]>, alat: Option<f64>) -> Vec<([f64; 3], String)> {
    let lines: Vec<&str> = text.lines().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let t = lines[i].trim();
        let low = t.to_ascii_lowercase();
        if let Some(rest) = low.strip_prefix("k_points") {
            let mode = rest.trim().trim_matches(|c| matches!(c, '{' | '}' | '(' | ')')).trim();
            let is_crystal = matches!(mode, "crystal_b" | "crystal");
            let is_tpiba = matches!(mode, "tpiba_b" | "tpiba");
            if !is_crystal && !is_tpiba {
                i += 1;
                continue;
            }
            let Some(n_line) = lines.get(i + 1) else { break };
            let Ok(nk) = n_line.split_whitespace().next().unwrap_or("").parse::<usize>() else {
                i += 1;
                continue;
            };
            for row in lines.iter().skip(i + 2).take(nk) {
                let (body, comment) = match row.split_once('!').or_else(|| row.split_once('#')) {
                    Some((b, c)) => (b.trim(), Some(c.trim())),
                    None => (row.trim(), None),
                };
                let toks: Vec<&str> = body.split_whitespace().collect();
                if toks.len() < 3 {
                    continue;
                }
                let (Ok(x), Ok(y), Ok(z)) = (toks[0].parse::<f64>(), toks[1].parse::<f64>(), toks[2].parse::<f64>()) else {
                    continue;
                };
                let label_raw = comment
                    .and_then(|c| c.split_whitespace().next())
                    .or_else(|| toks.get(4).copied())
                    .filter(|s| !s.is_empty() && s.parse::<f64>().is_err());
                let Some(lbl) = label_raw else { continue };
                let k_frac = if is_crystal {
                    [x, y, z]
                } else if let (Some(a), Some(al)) = (a_bohr, alat) {
                    cart_tpiba_to_frac([x, y, z], a, al)
                } else {
                    [x, y, z]
                };
                out.push((k_frac, pretty_label(lbl)));
            }
            break;
        }
        i += 1;
    }
    out
}

/// Find corner labels from a `bands.in` (`*.in`/`*.pwi`/`*.qe`) in `dirs`
/// whose k-points actually match at least 2 corners of `kpoints`.
fn qe_input_labels(
    dirs: &[PathBuf],
    kpoints: &[[f64; 3]],
    corner_idx: &[usize],
    a_bohr: Option<&[[f64; 3]; 3]>,
    alat: Option<f64>,
) -> Vec<([f64; 3], String)> {
    let mut files: Vec<(bool, PathBuf)> = Vec::new();
    for dir in dirs {
        for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
            let p = e.path();
            if !p.is_file() {
                continue;
            }
            let ext = p.extension().and_then(|x| x.to_str()).unwrap_or("").to_ascii_lowercase();
            if matches!(ext.as_str(), "in" | "pwi" | "qe") {
                let hint = p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.to_ascii_lowercase().contains("band"));
                files.push((hint, p));
            }
        }
    }
    files.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
    for (_, p) in files {
        let Ok(text) = std::fs::read_to_string(&p) else { continue };
        let labels = parse_qe_input_klabels(&text, a_bohr, alat);
        if labels.is_empty() {
            continue;
        }
        let hits = corner_idx.iter().filter(|&&k| label_of(&kpoints[k], &labels).is_some()).count();
        if hits >= 2.min(corner_idx.len()) {
            return labels;
        }
    }
    Vec::new()
}

// =========================================================================
//   FAT BANDS: projwfc.x `filproj` and `atomic_proj.xml` + `projwfc*.out`
// =========================================================================

#[derive(Clone, Debug)]
struct StateDesc {
    /// 0-based atom index.
    atom: usize,
    /// Species label (`"Fe"`, `"Fe1"`, ...).
    label: String,
    /// Angular momentum quantum number l (0..=4).
    l: usize,
    /// 0-based QE `ylmr2` m index (only meaningful when `!is_soc`).
    m: usize,
    is_soc: bool,
}

/// Group atoms by distinct species label (preserving order of first appearance),
/// returning `(group_labels_and_counts, atom_group_index, atom_elements)`.
fn group_species(atom_labels: &[String]) -> (Vec<(String, usize)>, Vec<usize>, Vec<String>) {
    let mut order: Vec<(String, usize)> = Vec::new();
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut of = Vec::with_capacity(atom_labels.len());
    let mut elements = Vec::with_capacity(atom_labels.len());
    for lbl in atom_labels {
        let gi = *index.entry(lbl.clone()).or_insert_with(|| {
            let i = order.len();
            order.push((lbl.clone(), 0));
            i
        });
        order[gi].1 += 1;
        of.push(gi);
        elements.push(element_of_label(lbl));
    }
    (order, of, elements)
}

/// Parsed header of a `projwfc.x` `filproj` file.
struct FilprojHeader {
    n_states: usize,
    nk: usize,
    nbnd: usize,
    is_soc: bool,
    /// Number of header lines consumed before the first state block.
    skip_lines: usize,
}

fn inspect_filproj(path: &Path) -> Option<FilprojHeader> {
    let f = std::fs::File::open(path).ok()?;
    let mut lines = io::BufReader::new(f).lines();
    // Line 1: title (may be empty)
    let _title = lines.next()?.ok()?;
    // Line 2: nr1x nr2x nr3x nr1 nr2 nr3 nat ntyp (8 ints)
    let l2 = lines.next()?.ok()?;
    let h2: Vec<usize> = l2.split_whitespace().map(super::count).collect::<Option<_>>()?;
    if h2.len() != 8 {
        return None;
    }
    let (nat, ntyp) = (h2[6], h2[7]);
    if nat == 0 || ntyp == 0 {
        return None;
    }
    // Line 3: ibrav celldm(1..6)
    let l3 = lines.next()?.ok()?;
    let mut l3_it = l3.split_whitespace();
    let ibrav: i32 = l3_it.next()?.parse().ok()?;
    if l3_it.count() < 6 {
        return None;
    }
    let mut consumed = 3usize;
    if ibrav == 0 {
        for _ in 0..3 {
            lines.next()?.ok()?;
        }
        consumed += 3;
    }
    // gcutm dual ecut plot_num
    lines.next()?.ok()?;
    consumed += 1;
    // ntyp species + nat atoms
    for _ in 0..(ntyp + nat) {
        lines.next()?.ok()?;
    }
    consumed += ntyp + nat;
    // natomwfc nkstot nbnd
    let sz = lines.next()?.ok()?;
    consumed += 1;
    let dims: Vec<usize> = sz.split_whitespace().map(super::count).collect::<Option<_>>()?;
    if dims.len() != 3 || dims.contains(&0) {
        return None;
    }
    // noncolin lspinorb
    let fl = lines.next()?.ok()?;
    consumed += 1;
    let flags: Vec<&str> = fl.split_whitespace().collect();
    if flags.len() != 2 || !flags.iter().all(|s| matches!(*s, "T" | "F" | ".true." | ".false.")) {
        return None;
    }
    let is_soc = flags[1].starts_with('T') || flags[1].eq_ignore_ascii_case(".true.");
    // Verify the first state header looks right.
    let st1 = lines.next()?.ok()?;
    let st_toks: Vec<&str> = st1.split_whitespace().collect();
    if st_toks.len() < 7 || st_toks[0].parse::<usize>().ok() != Some(1) {
        return None;
    }
    Some(FilprojHeader { n_states: dims[0], nk: dims[1], nbnd: dims[2], is_soc, skip_lines: consumed })
}

/// Find matching `filproj` files in `dirs` for `(spins, nk, nbnd)`.
/// Returns one path per spin channel.
fn find_filproj_files(dirs: &[PathBuf], spins: usize, nk: usize, nbnd: usize) -> Option<Vec<PathBuf>> {
    let mut up_files = Vec::new();
    let mut single_files = Vec::new();
    for dir in dirs {
        for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
            let p = e.path();
            if !p.is_file() {
                continue;
            }
            let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
            // Skip clearly unrelated files before opening.
            if name.ends_with(".xml")
                || name.ends_with(".UPF")
                || name.ends_with(".dat")
                || name.ends_with(".gnu")
                || name.ends_with(".rap")
                || name.ends_with(".out")
                || name.ends_with(".in")
                || name.ends_with(".dos")
                || name.contains(".pdos_")
            {
                continue;
            }
            let Some(hdr) = inspect_filproj(&p) else { continue };
            if hdr.nk != nk || hdr.nbnd != nbnd {
                continue;
            }
            if spins == 2 {
                if let Some(stem) = name.strip_suffix(".projwfc_up") {
                    let dn = dir.join(format!("{stem}.projwfc_down"));
                    if dn.is_file() && inspect_filproj(&dn).is_some_and(|h| h.nk == nk && h.nbnd == nbnd) {
                        up_files.push((p, dn));
                    }
                }
            } else {
                single_files.push(p);
            }
        }
        if !up_files.is_empty() || !single_files.is_empty() {
            break;
        }
    }
    if spins == 2 {
        up_files.sort();
        up_files.into_iter().next().map(|(u, d)| vec![u, d])
    } else {
        single_files.sort();
        single_files.into_iter().next().map(|p| vec![p])
    }
}

/// No atomic state in a calculation has a larger l.
const MAX_L: usize = 10;

/// Parse one state header line of a `filproj` file.
fn parse_filproj_state(line: &str, is_soc: bool) -> io::Result<StateDesc> {
    let t: Vec<&str> = line.split_whitespace().collect();
    if t.len() < 7 {
        return Err(bad(format!("projwfc filproj: bad state header '{line}'")));
    }
    let atom = t[1]
        .parse::<usize>()
        .ok()
        .filter(|&a| (1..=super::MAX_ATOM_INDEX).contains(&a))
        .ok_or_else(|| bad(format!("projwfc filproj: bad atom index in '{line}'")))?
        - 1;
    let label = t[2].to_string();
    let l: usize = t[5].parse().ok().filter(|l| *l <= MAX_L).ok_or_else(|| bad(format!("projwfc filproj: bad l in '{line}'")))?;
    let m = if is_soc {
        0
    } else {
        t[6].parse::<usize>()
            .ok()
            .filter(|m| (1..=2 * MAX_L + 1).contains(m))
            .ok_or_else(|| bad(format!("projwfc filproj: bad m in '{line}'")))?
            - 1
    };
    Ok(StateDesc { atom, label, l, m, is_soc })
}

/// Read fat-band weights from `filproj` file(s) (one per spin), streaming line by line.
fn read_filproj_weights(
    paths: &[PathBuf],
    atom_labels: &mut Vec<String>,
    fat: &Fat,
    nk: usize,
    nbnd: usize,
    cancelled: &dyn Fn() -> bool,
) -> io::Result<Option<Weights>> {
    // First pass on spin 0: scan only the state header lines (jumping over nk*nbnd lines)
    // to learn max_l, is_soc, and atom labels (if missing, e.g. standalone filband).
    let hdr0 = inspect_filproj(&paths[0]).ok_or_else(|| bad("invalid projwfc filproj header"))?;
    let mut states = Vec::with_capacity(super::reserve_for(hdr0.n_states));
    {
        let f = std::fs::File::open(&paths[0])?;
        let mut lines = io::BufReader::with_capacity(256 << 10, f).lines();
        for _ in 0..hdr0.skip_lines {
            lines.next();
        }
        let block = super::checked_size(&[hdr0.nk, hdr0.nbnd])?;
        for _ in 0..hdr0.n_states {
            let line = lines.next().ok_or_else(|| bad("projwfc filproj ends early"))??;
            states.push(parse_filproj_state(&line, hdr0.is_soc)?);
            for _ in 0..block {
                if lines.next().is_none() {
                    return Err(bad("projwfc filproj ends mid-state"));
                }
            }
        }
    }
    if atom_labels.is_empty() {
        let n_atoms = states.iter().map(|s| s.atom + 1).max().unwrap_or(0);
        *atom_labels = vec!["atom".into(); n_atoms];
        for s in &states {
            atom_labels[s.atom] = s.label.clone();
        }
    }

    let (groups, atom_group, _) = group_species(atom_labels);
    let n_types = groups.len().max(1);
    let n_comp = n_types + !fat.atoms.is_empty() as usize;
    let max_l = states.iter().map(|s| s.l).max().unwrap_or(0);
    let has_lm = !hdr0.is_soc && max_l <= 3;
    let ls = if has_lm {
        column_ls(if max_l >= 3 { 16 } else { 9 }).unwrap()
    } else {
        (0..(max_l + 1).clamp(1, 4)).collect()
    };

    let mut w = Weights::new(n_comp, ls.clone(), 1, nbnd, nk);
    for (spin, path) in paths.iter().enumerate() {
        w.add_spin();
        let hdr = inspect_filproj(path).ok_or_else(|| bad("invalid projwfc filproj header"))?;
        let f = std::fs::File::open(path)?;
        let mut lines = io::BufReader::with_capacity(256 << 10, f).lines();
        for _ in 0..hdr.skip_lines {
            lines.next();
        }
        let block = hdr.nk * hdr.nbnd;
        for si in 0..hdr.n_states {
            if cancelled() {
                return Ok(None);
            }
            let sh = lines.next().ok_or_else(|| bad("projwfc filproj ends early"))??;
            let st = parse_filproj_state(&sh, hdr.is_soc)?;
            let col = if has_lm {
                qe_to_lm_col(st.l, st.m)
            } else {
                (st.l < ls.len()).then_some(st.l)
            };
            let comp = atom_group.get(st.atom).copied().unwrap_or(0);
            let is_picked = fat.atoms.contains(&st.atom);
            let _ = si;
            for _ in 0..block {
                let l = lines.next().ok_or_else(|| bad("projwfc filproj ends mid-state"))??;
                let Some(m_col) = col else { continue };
                let mut it = l.split_whitespace();
                let (Some(ks), Some(bs), Some(ws)) = (it.next(), it.next(), it.next()) else { continue };
                let (Ok(ik), Ok(ib), Some(val)) = (ks.parse::<usize>(), bs.parse::<usize>(), fortran_float(ws)) else {
                    continue;
                };
                let k_idx = if spin == 1 && ik > nk && ik <= 2 * nk {
                    ik - nk - 1
                } else if ik >= 1 && ik <= nk {
                    ik - 1
                } else {
                    continue;
                };
                if ib == 0 || ib > nbnd {
                    continue;
                }
                let at = (spin, ib - 1, k_idx);
                let idx = w.index((comp, m_col, 0), at);
                w.data[idx] += val as f32;
                if is_picked {
                    let pidx = w.index((n_types, m_col, 0), at);
                    w.data[pidx] += val as f32;
                }
            }
        }
    }
    Ok(Some(w))
}

/// Parse the `Atomic states used for projection` table from a `projwfc.x` output.
fn parse_projwfc_out_states(path: &Path) -> Option<Vec<StateDesc>> {
    let f = std::fs::File::open(path).ok()?;
    let mut is_proj = false;
    let mut states = Vec::new();
    for (n, l) in io::BufReader::new(f).lines().map_while(Result::ok).enumerate() {
        if n < 20 && l.contains("Program PROJWFC") {
            is_proj = true;
        }
        if n == 20 && !is_proj {
            return None;
        }
        let t = l.trim();
        if let Some(rest) = t.strip_prefix("state #") {
            // e.g. "   1: atom   1 (Fe ), wfc  1 (l=0 m= 1)"
            // or   "   1: atom   1 (Fe ), wfc  1 (l=2 j=2.5 m_j=-2.5)"
            let (_, after_colon) = rest.split_once(':')?;
            let (_, after_atom) = after_colon.split_once("atom")?;
            let (atom_s, rest) = after_atom.split_once('(')?;
            let atom = atom_s.trim().parse::<usize>().ok().filter(|a| *a <= super::MAX_ATOM_INDEX)?.checked_sub(1)?;
            let (label, rest) = rest.split_once(')')?;
            let label = label.trim().to_string();
            let (_, orb_part) = rest.split_once('(')?;
            let orb = orb_part.split(')').next()?;
            let l_pos = orb.find("l=")?;
            let l: usize = orb[l_pos + 2..].split_whitespace().next()?.parse().ok().filter(|l| *l <= MAX_L)?;
            let is_soc = orb.contains("m_j=") || orb.contains("j=");
            let m = if is_soc {
                0
            } else {
                let m_pos = orb.find("m=")?;
                orb[m_pos + 2..].split_whitespace().next()?.parse::<usize>().ok().filter(|m| *m <= 2 * MAX_L + 1)?.checked_sub(1)?
            };
            states.push(StateDesc { atom, label, l, m, is_soc });
        } else if !states.is_empty() && t.starts_with("k =") {
            break;
        }
    }
    (!states.is_empty()).then_some(states)
}

/// Find `atomic_proj.xml` and a matching `projwfc*.out` state table in `dirs`.
fn find_atomic_proj(path: &Path, dirs: &[PathBuf]) -> Option<(PathBuf, Vec<StateDesc>)> {
    // 1. Locate atomic_proj.xml (beside data-file-schema.xml, or inside *.save/).
    let mut xml_cand = None;
    if let Some(p) = path.parent() {
        let direct = p.join("atomic_proj.xml");
        if direct.is_file() {
            xml_cand = Some(direct);
        }
    }
    if xml_cand.is_none() {
        'outer: for dir in dirs {
            for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
                let p = e.path();
                if p.is_file() && p.file_name().and_then(|n| n.to_str()) == Some("atomic_proj.xml") {
                    xml_cand = Some(p);
                    break 'outer;
                }
                if p.is_dir() && p.extension().and_then(|x| x.to_str()) == Some("save") {
                    let cand = p.join("atomic_proj.xml");
                    if cand.is_file() {
                        xml_cand = Some(cand);
                        break 'outer;
                    }
                }
                if p.is_dir() {
                    for sub in std::fs::read_dir(&p).into_iter().flatten().flatten() {
                        let sp = sub.path();
                        if sp.is_dir() && sp.extension().and_then(|x| x.to_str()) == Some("save") {
                            let cand = sp.join("atomic_proj.xml");
                            if cand.is_file() {
                                xml_cand = Some(cand);
                                break 'outer;
                            }
                        }
                    }
                }
            }
        }
    }
    let xml = xml_cand?;

    // 2. Locate projwfc.x output with matching state table.
    let mut outs: Vec<(std::time::SystemTime, PathBuf)> = Vec::new();
    for dir in dirs {
        for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
            let p = e.path();
            if p.is_file() {
                let ext = p.extension().and_then(|x| x.to_str()).unwrap_or("").to_ascii_lowercase();
                if matches!(ext.as_str(), "out" | "log") {
                    let mt = e.metadata().and_then(|m| m.modified()).unwrap_or(std::time::UNIX_EPOCH);
                    outs.push((mt, p));
                }
            }
        }
    }
    outs.sort_by_key(|x| std::cmp::Reverse(x.0));
    for (_, p) in outs {
        if let Some(states) = parse_projwfc_out_states(&p) {
            return Some((xml, states));
        }
    }
    None
}

#[derive(Clone, Copy)]
struct BandDims {
    spins: usize,
    nk: usize,
    nbnd: usize,
}

/// Stream `atomic_proj.xml` (`|Re + i Im|^2`) using `states` from `projwfc.out`.
fn read_atomic_proj_weights(
    xml: &Path,
    states: &[StateDesc],
    atom_labels: &mut Vec<String>,
    fat: &Fat,
    dims: BandDims,
    cancelled: &dyn Fn() -> bool,
) -> io::Result<Option<Weights>> {
    let BandDims { spins, nk, nbnd } = dims;
    if atom_labels.is_empty() {
        let n_atoms = states.iter().map(|s| s.atom + 1).max().unwrap_or(0);
        *atom_labels = vec!["atom".into(); n_atoms];
        for s in states {
            atom_labels[s.atom] = s.label.clone();
        }
    }
    let (groups, atom_group, _) = group_species(atom_labels);
    let n_types = groups.len().max(1);
    let n_comp = n_types + !fat.atoms.is_empty() as usize;
    let any_soc = states.iter().any(|s| s.is_soc);
    let max_l = states.iter().map(|s| s.l).max().unwrap_or(0);
    let has_lm = !any_soc && max_l <= 3;
    let ls = if has_lm {
        column_ls(if max_l >= 3 { 16 } else { 9 }).unwrap()
    } else {
        (0..(max_l + 1).clamp(1, 4)).collect()
    };

    let f = std::fs::File::open(xml)?;
    let reader = io::BufReader::with_capacity(256 << 10, f);
    let mut w = Weights::new(n_comp, ls.clone(), 1, nbnd, nk);
    for _ in 0..spins {
        w.add_spin();
    }

    let mut header_checked = false;
    let mut k_of_spin = vec![0usize; spins.max(1)];
    let mut cur_spin = 0usize;
    let mut cur_state: Option<usize> = None;
    let mut cur_band = 0usize;
    let mut in_projs = false;
    let mut spin_in_k = None;

    for (lineno, line) in reader.lines().enumerate() {
        if lineno % 4096 == 0 && cancelled() {
            return Ok(None);
        }
        let line = line?;
        let t = line.trim();
        if !header_checked && t.starts_with("<HEADER") {
            let hb: usize = attr_value(t, "NUMBER_OF_BANDS").and_then(|v| v.parse().ok()).unwrap_or(0);
            let hk: usize = attr_value(t, "NUMBER_OF_K-POINTS").and_then(|v| v.parse().ok()).unwrap_or(0);
            let hs: usize = attr_value(t, "NUMBER_OF_SPIN_COMPONENTS").and_then(|v| v.parse().ok()).unwrap_or(1);
            let hw: usize = attr_value(t, "NUMBER_OF_ATOMIC_WFC").and_then(|v| v.parse().ok()).unwrap_or(0);
            if hb != nbnd || hk != nk || hs != spins {
                return Err(bad(format!(
                    "atomic_proj.xml has ({hs} spin, {hk} k, {hb} bands), this band run has ({spins}, {nk}, {nbnd})"
                )));
            }
            if hw != states.len() {
                return Err(bad(format!(
                    "atomic_proj.xml has {hw} atomic states, projwfc output lists {}",
                    states.len()
                )));
            }
            header_checked = true;
        } else if t.starts_with("<PROJS>") {
            in_projs = true;
            spin_in_k = None;
        } else if t.starts_with("</PROJS>") {
            in_projs = false;
            if let Some(s) = spin_in_k {
                if s < k_of_spin.len() {
                    k_of_spin[s] += 1;
                }
            }
        } else if in_projs && t.starts_with("<ATOMIC_WFC") {
            let idx = attr_value(t, "index").and_then(|v| v.parse::<usize>().ok()).and_then(|i| i.checked_sub(1));
            let sp = attr_value(t, "spin").and_then(|v| v.parse::<usize>().ok()).unwrap_or(1).saturating_sub(1);
            cur_state = idx;
            cur_spin = sp;
            spin_in_k = Some(sp);
            cur_band = 0;
        } else if t.starts_with("</ATOMIC_WFC>") {
            cur_state = None;
        } else if let Some(si) = cur_state {
            if cur_spin < spins && cur_band < nbnd {
                let ik = k_of_spin[cur_spin];
                if ik < nk {
                    let mut it = t.split_whitespace();
                    if let (Some(re), Some(im)) = (it.next().and_then(fortran_float), it.next().and_then(fortran_float)) {
                        let weight = re * re + im * im;
                        if let Some(st) = states.get(si) {
                            let col = if has_lm {
                                qe_to_lm_col(st.l, st.m)
                            } else {
                                (st.l < ls.len()).then_some(st.l)
                            };
                            if let Some(m_col) = col {
                                let comp = atom_group.get(st.atom).copied().unwrap_or(0);
                                let at = (cur_spin, cur_band, ik);
                                let i = w.index((comp, m_col, 0), at);
                                w.data[i] += weight as f32;
                                if fat.atoms.contains(&st.atom) {
                                    let pi = w.index((n_types, m_col, 0), at);
                                    w.data[pi] += weight as f32;
                                }
                            }
                        }
                    }
                }
            }
            cur_band += 1;
        }
    }
    if !header_checked {
        return Err(bad("atomic_proj.xml: missing <HEADER>"));
    }
    Ok(Some(w))
}

/// Load fat-band weights from `projwfc.x` outputs beside `path`.
fn load_qe_fat_weights(
    path: &Path,
    dirs: &[PathBuf],
    atom_labels: &mut Vec<String>,
    fat: &Fat,
    dims: BandDims,
    cancelled: &dyn Fn() -> bool,
) -> io::Result<Option<(Weights, String)>> {
    if let Some(files) = find_filproj_files(dirs, dims.spins, dims.nk, dims.nbnd) {
        let src = files[0].file_name().unwrap_or_default().to_string_lossy().to_string();
        return Ok(read_filproj_weights(&files, atom_labels, fat, dims.nk, dims.nbnd, cancelled)?.map(|w| (w, src)));
    }
    if let Some((xml, states)) = find_atomic_proj(path, dirs) {
        let src = xml.file_name().unwrap_or_default().to_string_lossy().to_string();
        return Ok(read_atomic_proj_weights(&xml, &states, atom_labels, fat, dims, cancelled)?.map(|w| (w, src)));
    }
    Err(bad(
        "no fat-band projections found beside this file: run projwfc.x on the band run \
         (with filproj, or keep projwfc.out beside out/<prefix>.save/atomic_proj.xml)",
    ))
}

/// Read a Quantum ESPRESSO band structure (`<prefix>.xml` / `data-file-schema.xml`
/// or `bands.x` `filband`), and with `fat` also the `projwfc.x` fat-band weights.
pub fn parse_cancellable(path: &str, fat: Option<&Fat>, cancelled: &dyn Fn() -> bool) -> io::Result<Option<Bands>> {
    let p = Path::new(path);
    let dirs = run_dirs_for(p);
    let mut notes: Vec<String> = Vec::new();
    let (mut electrons, mut noncollinear) = (None, false);

    let (format, system, basis, rec, a_bohr, alat, mut atom_labels, efermi, kpoints, kweights, eigen) = if is_filband(path) {
        let (k_cart, e_self) = read_filband_single(p)?;
        let (k_cart, eigen) = match find_spin_sibling(p) {
            Some((self_is_down, sib)) => match read_filband_single(&sib) {
                Ok((k_sib, e_sib))
                    if k_sib.len() == k_cart.len()
                        && e_sib.first().map(Vec::len) == e_self.first().map(Vec::len)
                        && k_sib
                            .iter()
                            .zip(&k_cart)
                            .all(|(a, b)| (0..3).all(|i| (a[i] - b[i]).abs() < 1e-4)) =>
                {
                    let sib_name = sib.file_name().unwrap_or_default().to_string_lossy().to_string();
                    notes.push(format!("paired with spin sibling {sib_name}"));
                    if self_is_down {
                        (k_cart, vec![e_sib, e_self])
                    } else {
                        (k_cart, vec![e_self, e_sib])
                    }
                }
                _ => (k_cart, vec![e_self]),
            },
            None => (k_cart, vec![e_self]),
        };

        // Recover cell, atoms, and E_F from QE XML beside the filband, else pw.x files.
        let xml_meta = find_xml_in(&dirs).and_then(|x| read_xml_bands(&x, cancelled).ok().flatten());
        let (system, basis, rec, a_bohr, alat, atom_labels, mut efermi) = if let Some(x) = xml_meta {
            let b = [0, 1, 2].map(|i| x.a_bohr[i].map(|v| v * BOHR_TO_ANG));
            let r = reciprocal(&b);
            let ef = x.efermi.or(x.vbm);
            (electrons, noncollinear) = (x.nelec, x.noncolin);
            (x.prefix, Some(b), r, Some(x.a_bohr), Some(x.alat), x.atom_labels, ef)
        } else {
            let stem = p.file_stem().and_then(|s| s.to_str()).unwrap_or("").to_string();
            (stem, None, None, None, None, Vec::new(), None)
        };
        if efermi.is_none() {
            if let Some((e, src, is_vbm)) = find_sidecar_fermi(&dirs) {
                efermi = Some(e);
                notes.push(format!(
                    "E_F = {e:.4} eV{} from {src}",
                    if is_vbm { " (highest occupied level)" } else { "" }
                ));
            } else {
                notes.push("no QE XML, dos.x or pw.x output beside the file: E_F is unknown; type E_F in the window".into());
            }
        }
        let (kpoints, rec) = match (rec, a_bohr, alat) {
            (Some(r), Some(ab), Some(al)) => {
                let kf: Vec<[f64; 3]> = k_cart.iter().map(|&k| cart_tpiba_to_frac(k, &ab, al)).collect();
                (kf, r)
            }
            _ => {
                notes.push("no QE XML beside the file: k-path distances are in units of 2\u{3c0}/alat, not \u{c5}\u{207b}\u{b9}".into());
                let inv_2pi = 1.0 / (2.0 * std::f64::consts::PI);
                (k_cart, [[inv_2pi, 0.0, 0.0], [0.0, inv_2pi, 0.0], [0.0, 0.0, inv_2pi]])
            }
        };
        let kw = vec![1.0; kpoints.len()];
        ("QE bands.x", system, basis, rec, a_bohr, alat, atom_labels, efermi, kpoints, kw, eigen)
    } else {
        let Some(x) = read_xml_bands(p, cancelled)? else {
            return Ok(None);
        };
        if x.is_mesh && !x.calculation.eq_ignore_ascii_case("bands") {
            return Err(bad(format!(
                "no band path in this file: its {} k-points are a Monkhorst-Pack mesh ({}), not a line.\n\
                 For bands, run pw.x with calculation = 'bands' and K_POINTS {{crystal_b}} (or {{tpiba_b}})",
                x.k_cart.len(),
                if x.calculation.is_empty() { "scf/nscf" } else { x.calculation.as_str() }
            )));
        }
        let basis = [0, 1, 2].map(|i| x.a_bohr[i].map(|v| v * BOHR_TO_ANG));
        let rec = reciprocal(&basis).ok_or_else(|| bad("QE XML: singular unit cell"))?;
        let kpoints: Vec<[f64; 3]> = x.k_cart.iter().map(|&k| cart_tpiba_to_frac(k, &x.a_bohr, x.alat)).collect();
        let mut efermi = x.efermi;
        if efermi.is_none() {
            if let Some(vbm) = x.vbm {
                efermi = Some(vbm);
                notes.push(format!("insulator: energy zero set to highest occupied level ({vbm:.4} eV)"));
            } else if let Some((e, src, is_vbm)) = find_sidecar_fermi(&dirs) {
                efermi = Some(e);
                notes.push(format!(
                    "E_F = {e:.4} eV{} from {src}",
                    if is_vbm { " (highest occupied level)" } else { "" }
                ));
            }
        }
        (electrons, noncollinear) = (x.nelec, x.noncolin);
        (
            "Quantum ESPRESSO",
            x.prefix,
            Some(basis),
            rec,
            Some(x.a_bohr),
            Some(x.alat),
            x.atom_labels,
            efermi,
            kpoints,
            x.kweights,
            x.eigen,
        )
    };

    if eigen.is_empty() || eigen[0].is_empty() {
        return Err(bad("this file has no eigenvalues (did the run stop before writing them?)"));
    }
    let spins = eigen.len();
    let nk = eigen[0].len();
    let nbnd = eigen[0][0].len();
    if kpoints.len() != nk {
        return Err(bad(format!("{} k-points listed but eigenvalues for {nk}", kpoints.len())));
    }
    if eigen.iter().any(|s| s.len() != nk || s.iter().any(|k| k.len() != nbnd)) {
        return Err(bad("the eigenvalues are incomplete"));
    }

    // [spin][k][band] -> [spin][band][k]
    let energy: Vec<Vec<Vec<f64>>> = eigen.iter().map(|s| (0..nbnd).map(|b| s.iter().map(|k| k[b]).collect()).collect()).collect();

    let (distance, jump, corner_idx) = path_geometry(&kpoints, &rec, None);

    // Warn if the points look like a mesh (e.g. explicit k-mesh list).
    let repeats = kpoints.windows(2).any(|k| k[0] == k[1]);
    let uneven = kweights.iter().any(|w| (w - kweights[0]).abs() > 1e-6);
    if !repeats && (uneven || is_scattered(&kpoints)) {
        notes.push("the k-points look like a mesh, not a path: the plot runs through them in file order".into());
    }

    // Corner labels: QE input `K_POINTS {crystal_b}` / `{tpiba_b}` first, else Setyawan–Curtarolo.
    let mut known = qe_input_labels(&dirs, &kpoints, &corner_idx, a_bohr.as_ref(), alat);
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
        notes.push(
            "the path's corner points are not named: no K_POINTS {crystal_b} input with labels beside the file, \
             and none of them is a standard (Setyawan–Curtarolo) point of this lattice"
                .into(),
        );
    } else if !from_file {
        notes.push("corner points named from the lattice's standard (Setyawan–Curtarolo) points".into());
    }

    // Fat-band projections when requested.
    let weights = match fat {
        Some(f) => {
            let dims = BandDims { spins, nk, nbnd };
            let Some((w, src)) = load_qe_fat_weights(p, &dirs, &mut atom_labels, f, dims, cancelled)? else {
                return Ok(None);
            };
            notes.push(format!("fat-band projections read from {src}"));
            Some(w)
        }
        None => None,
    };

    let (mut g, _, elements) = group_species(&atom_labels);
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
    for (label, count) in &g {
        add(label.clone(), *count, Vec::new());
    }
    let picked = fat.map(|f| f.atoms.clone()).unwrap_or_default();
    if !picked.is_empty() && weights.is_some() {
        let label = match picked.as_slice() {
            [a] => format!("{}{}", elements.get(*a).map_or("atom ", String::as_str), a + 1),
            many => format!("atoms {}", atoms_text(many)),
        };
        add(label, picked.len(), picked.clone());
    }

    let system = if !system.is_empty() && system != "pwscf" {
        system
    } else {
        dirs.last()
            .and_then(|d| d.file_name())
            .map(|n| n.to_string_lossy().to_string())
            .unwrap_or_default()
    };

    Ok(Some(Bands {
        format,
        system,
        efermi,
        scf_efermi: None,
        scf_ranges: None,
        electrons,
        noncollinear,
        spins,
        kpoints,
        distance,
        jump,
        corners,
        energy,
        weights,
        components,
        elements,
        notes,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::orbital::Orbital;
    use std::sync::atomic::{AtomicU64, Ordering};

    fn tmp_dir(tag: &str) -> PathBuf {
        static N: AtomicU64 = AtomicU64::new(0);
        let d = std::env::temp_dir().join(format!("cview_qe_bands_{tag}_{}_{}", std::process::id(), N.fetch_add(1, Ordering::Relaxed)));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn parses_crystal_b_and_tpiba_b_corner_labels() {
        let inp = "\
&CONTROL
  calculation = 'bands'
/
K_POINTS {crystal_b}
4
0.0 0.0 0.0 10 ! G
0.0 0.5 0.0 10 ! X
0.5 0.5 0.0 0  # M
0.5 0.5 0.5 1  R
";
        let labels = parse_qe_input_klabels(inp, None, None);
        assert_eq!(labels.len(), 4);
        assert_eq!(labels[0].1, "\u{0393}");
        assert_eq!(labels[1].1, "X");
        assert_eq!(labels[2].1, "M");
        assert_eq!(labels[3].1, "R");
    }

    #[test]
    fn refuses_monkhorst_pack_mesh_xml() {
        let dir = tmp_dir("mesh");
        let xml = dir.join("scf.xml");
        std::fs::write(
            &xml,
            "\
<?xml version=\"1.0\"?>
<qes:espresso>
  <input><control_variables><calculation>scf</calculation><prefix>si</prefix></control_variables></input>
  <output>
    <atomic_structure nat=\"1\" alat=\"5.0\">
      <atomic_positions><atom name=\"Si\" index=\"1\">0 0 0</atom></atomic_positions>
      <cell><a1>5 0 0</a1><a2>0 5 0</a2><a3>0 0 5</a3></cell>
    </atomic_structure>
    <band_structure>
      <lsda>false</lsda><noncolin>false</noncolin><fermi_energy>0.5</fermi_energy>
      <starting_k_points><monkhorst_pack nk1=\"4\" nk2=\"4\" nk3=\"4\" k1=\"0\" k2=\"0\" k3=\"0\"/></starting_k_points>
      <ks_energies>
        <k_point weight=\"1.0\">0 0 0</k_point>
        <eigenvalues size=\"2\">0.1 0.2</eigenvalues>
      </ks_energies>
    </band_structure>
  </output>
</qes:espresso>
",
        )
        .unwrap();
        assert!(is_qe_xml(&xml.to_string_lossy()));
        assert!(!is_qe_bands_xml(&xml.to_string_lossy()));
        let err = parse_cancellable(&xml.to_string_lossy(), None, &|| false).unwrap_err();
        assert!(err.to_string().contains("Monkhorst-Pack"), "{err}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn reads_xml_bands_with_jump_labels_and_filproj_fat_bands() {
        let dir = tmp_dir("xml_fat");
        let out = dir.join("out");
        std::fs::create_dir_all(&out).unwrap();
        // Path: G(0,0,0) -> X(0,0.5,0) (4 steps = 5 pts), jump -> M(0.5,0.5,0) -> R(0.5,0.5,0.5) (4 steps = 5 pts)
        let mut ks_xml = String::new();
        let seg1 = (0..=4).map(|i| [0.0, 0.5 * i as f64 / 4.0, 0.0]);
        let seg2 = (0..=4).map(|i| [0.5, 0.5, 0.5 * i as f64 / 4.0]);
        let pts: Vec<[f64; 3]> = seg1.chain(seg2).collect();
        for (i, k) in pts.iter().enumerate() {
            let e1 = 0.1 + 0.02 * i as f64;
            let e2 = 0.5 + 0.01 * i as f64;
            ks_xml.push_str(&format!(
                "<ks_energies>\n<k_point weight=\"1.0\">{:.6} {:.6} {:.6}</k_point>\n\
                 <eigenvalues size=\"4\">{e1:.6} {e2:.6} {:.6} {:.6}</eigenvalues>\n</ks_energies>\n",
                k[0],
                k[1],
                k[2],
                e1 + 0.05,
                e2 + 0.05
            ));
        }
        let xml = out.join("feco.xml");
        std::fs::write(
            &xml,
            format!(
                "\
<?xml version=\"1.0\"?>
<qes:espresso>
  <input><control_variables><calculation>bands</calculation><prefix>feco</prefix></control_variables></input>
  <output>
    <atomic_structure nat=\"2\" alat=\"5.0\">
      <atomic_positions>
        <atom name=\"Fe\" index=\"1\">0 0 0</atom>
        <atom name=\"Co\" index=\"2\">2.5 2.5 2.5</atom>
      </atomic_positions>
      <cell><a1>5 0 0</a1><a2>0 5 0</a2><a3>0 0 5</a3></cell>
    </atomic_structure>
    <band_structure>
      <lsda>true</lsda><noncolin>false</noncolin><nbnd_up>2</nbnd_up><nbnd_dw>2</nbnd_dw>
      <fermi_energy>0.3</fermi_energy>
      {ks_xml}
    </band_structure>
  </output>
</qes:espresso>
"
            ),
        )
        .unwrap();
        std::fs::write(
            dir.join("bands.in"),
            "K_POINTS {crystal_b}\n4\n0.0 0.0 0.0 4 ! G\n0.0 0.5 0.0 0 ! X\n0.5 0.5 0.0 4 ! M\n0.5 0.5 0.5 1 ! R\n",
        )
        .unwrap();

        // Write filproj for up and down (2 states: atom 1 Fe p_z (l=1,m=1) and atom 2 Co d_z2 (l=2,m=1)).
        // Real QE projwfc.x numbers spin-down k-points nk+1..=2*nk.
        for (fname, k_off, w_fe, w_co) in [("feco.proj.projwfc_up", 0usize, 0.7, 0.3), ("feco.proj.projwfc_down", 10usize, 0.4, 0.6)] {
            let mut txt = String::from(
                "\n 10 10 10 10 10 10 2 2\n 1 5.0 0 0 0 0 0\n 100 4 25 9\n 1 Fe 8.0\n 2 Co 9.0\n 1 0 0 0 1\n 2 0.5 0.5 0.5 2\n 2 10 2\n F F\n",
            );
            txt.push_str("  1  1 Fe 3P 1 1 1\n");
            for k in 1..=10 {
                let ik = k + k_off;
                txt.push_str(&format!("  {ik} 1 {w_fe}\n  {ik} 2 0.0\n"));
            }
            txt.push_str("  2  2 Co 3D 1 2 1\n");
            for k in 1..=10 {
                let ik = k + k_off;
                txt.push_str(&format!("  {ik} 1 0.0\n  {ik} 2 {w_co}\n"));
            }
            std::fs::write(dir.join(fname), txt).unwrap();
        }

        assert!(is_qe_bands_xml(&xml.to_string_lossy()));
        let b = parse_cancellable(&xml.to_string_lossy(), Some(&Fat { atoms: vec![0] }), &|| false)
            .unwrap()
            .unwrap();
        assert_eq!((b.spins, b.bands(), b.kpoints.len()), (2, 2, 10));
        assert!(b.jump[5], "jump between X and M");
        let labels: Vec<&str> = b.corners.iter().map(|c| c.1.as_str()).collect();
        assert_eq!(labels, vec!["\u{0393}", "X|M", "R"]);
        let w = b.weights.as_ref().unwrap();
        // Fe p_z maps to LM col 2; Co d_z2 maps to LM col 6.
        assert!((w.get(0, Orbital::M(2), 0, (0, 0, 0)) - 0.7).abs() < 1e-5);
        assert!((w.get(1, Orbital::M(6), 0, (1, 1, 0)) - 0.6).abs() < 1e-5);
        // Picked atom 1 (Fe1) is component 2.
        assert_eq!(b.components.len(), 3);
        assert_eq!(b.components[2].picked, [0]);
        assert!((w.get(2, Orbital::L(1), 0, (0, 0, 0)) - 0.7).abs() < 1e-5);

        // Each of the files damaged: errors, no panics.
        for file in [xml.clone(), dir.join("bands.in"), dir.join("feco.proj.projwfc_up")] {
            crate::io::damage::check_at(&file, 25, &|_| crate::io::damage::open(xml.to_str().unwrap()));
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn pairs_filband_up_and_dn_siblings() {
        let dir = tmp_dir("filband");
        let body = |shift: f64| {
            format!(
                " &plot nbnd= 2, nks= 3 /\n\
                 0.0 0.0 0.0\n {:.3} {:.3}\n\
                 0.0 0.25 0.0\n {:.3} {:.3}\n\
                 0.0 0.5 0.0\n {:.3} {:.3}\n",
                1.0 + shift,
                2.0 + shift,
                1.5 + shift,
                2.5 + shift,
                2.0 + shift,
                3.0 + shift
            )
        };
        let up = dir.join("feco_bands_up.dat");
        let dn = dir.join("feco_bands_dn.dat");
        std::fs::write(&up, body(0.0)).unwrap();
        std::fs::write(&dn, body(0.5)).unwrap();
        assert!(is_filband(&up.to_string_lossy()));
        let b = parse_cancellable(&dn.to_string_lossy(), None, &|| false).unwrap().unwrap();
        assert_eq!((b.spins, b.bands(), b.kpoints.len()), (2, 2, 3));
        // Always spin 0 = up, spin 1 = down even when opened from `_dn`.
        assert!((b.energy[0][0][0] - 1.0).abs() < 1e-6);
        assert!((b.energy[1][0][0] - 1.5).abs() < 1e-6);
        crate::io::damage::check_at(&dn, 60, &crate::io::damage::open);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn reads_atomic_proj_xml_fallback_for_both_spins() {
        let dir = tmp_dir("atomic_proj");
        let save = dir.join("out").join("feco.save");
        std::fs::create_dir_all(&save).unwrap();
        std::fs::write(
            dir.join("projwfc.out"),
            "     Program PROJWFC v.7.5\n\
                  state #   1: atom   1 (Fe ), wfc  1 (l=2 m= 1)\n\
                  state #   2: atom   2 (Co ), wfc  1 (l=1 m= 2)\n\
              k = 0.0 0.0 0.0\n",
        )
        .unwrap();
        // 2 spins × 2 k-points × 2 bands × 2 atomic states.
        // State 1 (Fe d_z2 -> LM 6): spin 1 band 0 = 0.6 + 0.8i (|c|^2 = 1.0), spin 2 band 1 = 0.5 + 0i (0.25).
        // State 2 (Co p_x -> LM 3): spin 2 band 0 = 0.0 + 0.6i (0.36).
        let xml = "\
<PROJECTIONS>
  <HEADER NUMBER_OF_BANDS=\"2\" NUMBER_OF_K-POINTS=\"2\" NUMBER_OF_SPIN_COMPONENTS=\"2\" NUMBER_OF_ATOMIC_WFC=\"2\"/>
  <EIGENSTATES>
    <K-POINT Weight=\"0.5\">0 0 0</K-POINT>
    <PROJS>
      <ATOMIC_WFC index=\"1\" spin=\"1\">
        0.6 0.8
        0.0 0.0
      </ATOMIC_WFC>
      <ATOMIC_WFC index=\"2\" spin=\"1\">
        0.0 0.0
        0.0 0.0
      </ATOMIC_WFC>
    </PROJS>
    <K-POINT Weight=\"0.5\">0 0.5 0</K-POINT>
    <PROJS>
      <ATOMIC_WFC index=\"1\" spin=\"1\">
        0.0 0.0
        0.0 0.0
      </ATOMIC_WFC>
      <ATOMIC_WFC index=\"2\" spin=\"1\">
        0.0 0.0
        0.0 0.0
      </ATOMIC_WFC>
    </PROJS>
    <K-POINT Weight=\"0.5\">0 0 0</K-POINT>
    <PROJS>
      <ATOMIC_WFC index=\"1\" spin=\"2\">
        0.0 0.0
        0.5 0.0
      </ATOMIC_WFC>
      <ATOMIC_WFC index=\"2\" spin=\"2\">
        0.0 0.6
        0.0 0.0
      </ATOMIC_WFC>
    </PROJS>
    <K-POINT Weight=\"0.5\">0 0.5 0</K-POINT>
    <PROJS>
      <ATOMIC_WFC index=\"1\" spin=\"2\">
        0.0 0.0
        0.0 0.0
      </ATOMIC_WFC>
      <ATOMIC_WFC index=\"2\" spin=\"2\">
        0.0 0.0
        0.0 0.0
      </ATOMIC_WFC>
    </PROJS>
  </EIGENSTATES>
</PROJECTIONS>
";
        let ap = save.join("atomic_proj.xml");
        std::fs::write(&ap, xml).unwrap();
        let states = parse_projwfc_out_states(&dir.join("projwfc.out")).unwrap();
        let mut labels = vec!["Fe".into(), "Co".into()];
        let w = read_atomic_proj_weights(&ap, &states, &mut labels, &Fat::default(), BandDims { spins: 2, nk: 2, nbnd: 2 }, &|| false)
            .unwrap()
            .unwrap();
        assert!((w.get(0, Orbital::M(6), 0, (0, 0, 0)) - 1.0).abs() < 1e-5);
        assert!((w.get(0, Orbital::M(6), 0, (1, 1, 0)) - 0.25).abs() < 1e-5);
        assert!((w.get(1, Orbital::M(3), 0, (1, 0, 0)) - 0.36).abs() < 1e-5);
        for file in [&ap, &dir.join("projwfc.out")] {
            crate::io::damage::check_at(file, 25, &|_| {
                let Some(states) = parse_projwfc_out_states(&dir.join("projwfc.out")) else { return };
                let mut labels = vec!["Fe".into(), "Co".into()];
                let dims = BandDims { spins: 2, nk: 2, nbnd: 2 };
                let _ = read_atomic_proj_weights(&ap, &states, &mut labels, &Fat::default(), dims, &|| false);
            });
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
