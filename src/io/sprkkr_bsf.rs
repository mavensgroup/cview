// src/io/sprkkr_bsf.rs
//
// SPR-KKR Bloch spectral function (TASK BSF, `<dataset>.bsf`), as written by
// `blochsf.f` (the same in 7.7, 8.6 and 9.7). After the header shared with
// the DOS file (SYSTEM, NQ_eff, EFERMI, IREL, the site and type tables):
//
//   #DATASET  FeCo_BSF
//   MODE      EK-REL               (E–k along a path)
//   NE / NK
//   EMIN EMAX     0.4000    1.0000  (Ry, F10.4)
//   NKDIR n, then n lines "GG-GD-X" (start, line, end of each direction)
//   INDKDIR × n (1-based index of each direction's last k-point)
//   NK, then NK distances along the path (2π/a), a corner written twice
//
//   MODE      CONST-E              (a plane of k at one energy)
//   NK1 / NK2 / ERYD  E  Im E
//   NK1 / VECK1 kx ky kz / NK2 / VECK2 kx ky kz [/ VECKA kx ky kz]
//     (VECK1, VECK2 are the corners K1, K2 and VECKA the origin KA, 0
//      unless set: k = KA + s1·(K1 − KA) + s2·(K2 − KA) for s in [0, 1],
//      K2 − KA made perpendicular to K1 − KA. Only SPR-KKR 9 writes
//      VECKA; before, the output echoes it after naming the .bsf file)
//
// then one E12.5 number per line:
//
//   for IE, for IK1: for IS = 1, 2: for IQ: for IK2   (the spin channels)
//   for IE, for IK1: for IQ: for IK2                  (IS = 3, the total)
//
// (EK-REL: NK1 = 1, IK2 runs along the path; CONST-E: NE = 1.) IS = 1, 2
// are the two halves of the diagonal in the spin-resolved (κ, μ → l, m_s)
// representation: 1 is spin down, 2 spin up (xband labels them so; checked
// on bcc-like FeCo, where channel 2 holds the filled majority d-bands). The
// total is the full trace, clamped at zero by SPR-KKR; the spin channels can
// be slightly negative. Values are Im Tr of the KKR Green's function terms,
// in SPR-KKR's own units (no 1/π).
//
// A relativistic run (IREL > 1) also writes `<dataset>_spol.bsf` (KEYWORD
// BSF-SPOL; 9.7: BSF-SPN, or with BSFORB, BSFETD or BSFALF in the TASK line
// `_ORB.bsf` BSF-ORB, `_ETD.bsf` BSF-ETD, `_ALF.bsf` BSF-ALF: the orbital
// moment l, the electric toroidal dipole l × σ, the current αc), with the same
// header and, per energy, operators 1..NOP (total, then x, y, z of the
// observable): for IE: for IOP: for IK1: for IQ: for IK2.

use crate::io::sprkkr_dos::fortran_float;
use crate::model::spectral::{kpoint_name, plane_coords, Bsf, Channel, Corner, Grid, Observable};
use std::collections::HashMap;
use std::io;
use std::path::{Path, PathBuf};

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// The KEYWORD of an SPR-KKR BSF file: "BSF", "BSF-SPOL", "BSF-SPN", …
fn keyword(path: &Path) -> Option<String> {
    use std::io::BufRead;
    let f = std::fs::File::open(path).ok()?;
    let mut line = String::new();
    std::io::BufReader::new(f).read_line(&mut line).ok()?;
    let t: Vec<&str> = line.split_whitespace().collect();
    (t.first() == Some(&"KEYWORD") && t.get(1).is_some_and(|k| k.starts_with("BSF"))).then(|| t[1].to_string())
}

/// True if `path` starts like an SPR-KKR Bloch spectral function file.
pub fn sniff(path: &str) -> bool {
    keyword(Path::new(path)).is_some()
}

/// Companion files and their observable, by the suffix SPR-KKR gives them.
const COMPANIONS: &[(&str, Observable)] =
    &[("_spol.bsf", Observable::Spin), ("_ORB.bsf", Observable::Orbital), ("_ETD.bsf", Observable::Etd), ("_ALF.bsf", Observable::Alpha)];

/// The main file for `path` and the companion files beside it.
fn family(path: &Path) -> (PathBuf, Vec<(PathBuf, Observable)>) {
    let s = path.to_string_lossy().to_string();
    let main = COMPANIONS
        .iter()
        .find_map(|(suffix, _)| s.strip_suffix(suffix).map(|stem| PathBuf::from(format!("{stem}.bsf"))))
        .unwrap_or_else(|| path.to_path_buf());
    let stem = main.to_string_lossy().strip_suffix(".bsf").map(str::to_string).unwrap_or_else(|| main.to_string_lossy().to_string());
    let companions = COMPANIONS
        .iter()
        .map(|(suffix, o)| (PathBuf::from(format!("{stem}{suffix}")), *o))
        .filter(|(p, _)| p.is_file())
        .collect();
    (main, companions)
}

/// The parsed header and the data numbers of one file.
struct Raw {
    kv: HashMap<String, String>,
    sites: Vec<String>,
    nq: usize,
    mode: String,
    ne: usize,
    nk1: usize,
    nk2: usize,
    grid: Grid,
    values: Vec<f64>,
}

fn element_of(label: &str) -> String {
    let letters: String = label.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    let mut c = letters.chars();
    match (c.next(), c.next()) {
        (Some(a), Some(b)) => format!("{}{}", a.to_ascii_uppercase(), b.to_ascii_lowercase()),
        (Some(a), None) => a.to_ascii_uppercase().to_string(),
        _ => label.to_string(),
    }
}

fn parse_raw(text: &str) -> io::Result<Raw> {
    // Every site, energy and k-point has numbers in the file, so a count beyond
    // its length is damage; the axes are built from these counts.
    let at_most = |n: usize| {
        if n > text.len() { Err(bad(format!("{n} sites, energies or k-points cannot be in a file of {} bytes", text.len()))) } else { Ok(()) }
    };
    let lines: Vec<&str> = text.lines().collect();
    let mut kv: HashMap<String, String> = HashMap::new();
    let mut nlq = 0usize;
    // (element, concentration, sites)
    let mut types: Vec<(String, f64, Vec<usize>)> = Vec::new();
    let mut table = "";
    let mut i = 0;
    while i < lines.len() {
        let line = lines[i];
        let t: Vec<&str> = line.split_whitespace().collect();
        i += 1;
        if t.first().is_some_and(|w| w.starts_with('#')) {
            if t.first() == Some(&"#DATASET") {
                break;
            }
            continue;
        }
        match t.as_slice() {
            [] => {}
            ["IQ", "NLQ", ..] => table = "sites",
            ["IT", "TXT_T", ..] => table = "types",
            [n, _, ..] if table == "sites" && n.parse::<usize>().is_ok() => nlq += 1,
            [it, label, conc, nat, rest @ ..] if table == "types" && it.parse::<usize>().is_ok() => {
                let conc: f64 = conc.parse().map_err(|_| bad(format!("bad CONC in '{}'", line.trim())))?;
                let nat: usize = nat.parse().map_err(|_| bad(format!("bad NAT in '{}'", line.trim())))?;
                let iq: Vec<usize> = rest.iter().take(nat).filter_map(|v| v.parse().ok()).collect();
                types.push((element_of(label), conc, iq));
            }
            [key, rest @ ..] => {
                table = "";
                kv.insert(key.to_string(), rest.join(" "));
            }
        }
    }
    let num = |k: &str, kv: &HashMap<String, String>| -> io::Result<usize> {
        kv.get(k).and_then(|v| v.split_whitespace().next()?.parse().ok()).ok_or_else(|| bad(format!("{k} missing from the header")))
    };
    let nq = num("NQ_eff", &kv).unwrap_or(nlq);
    if nq == 0 {
        return Err(bad("no sites in the header"));
    }
    at_most(nq)?;
    let sites: Vec<String> = (1..=nq)
        .map(|q| {
            let on: Vec<&(String, f64, Vec<usize>)> = types.iter().filter(|t| t.2.contains(&q)).collect();
            match on.as_slice() {
                [] => format!("site {q}"),
                [one] if (one.1 - 1.0).abs() < 1e-6 => one.0.clone(),
                many => many.iter().map(|t| format!("{}{}", t.0, t.1)).collect(),
            }
        })
        .collect();

    // The mode section: keyword lines up to the data.
    let mut sec: HashMap<String, Vec<String>> = HashMap::new();
    let mut labels: Vec<String> = Vec::new();
    let mut ind: Vec<usize> = Vec::new();
    let mut kdist: Vec<f64> = Vec::new();
    let mut want_labels = 0usize;
    let mut want_k = 0usize;
    let mut data_from = lines.len();
    while i < lines.len() {
        let line = lines[i];
        let t: Vec<&str> = line.split_whitespace().collect();
        i += 1;
        if want_labels > 0 {
            labels.push(line.get(10..).unwrap_or(line).trim().to_string());
            want_labels -= 1;
            continue;
        }
        if want_k > 0 {
            if let Some(v) = t.first().and_then(|v| fortran_float(v)) {
                kdist.push(v);
                want_k -= 1;
                continue;
            }
            want_k = 0;
        }
        match t.as_slice() {
            [] => {}
            [w, ..] if w.starts_with('#') => {}
            ["NKDIR", n] => want_labels = n.parse().unwrap_or(0),
            ["INDKDIR", n] => ind.push(n.parse().map_err(|_| bad("bad INDKDIR"))?),
            ["NK", n] if sec.contains_key("EMIN") => {
                want_k = n.parse().unwrap_or(0);
                sec.insert("NK".into(), vec![n.to_string()]);
            }
            ["EMIN", "EMAX", a, b] => {
                sec.insert("EMIN".into(), vec![a.to_string()]);
                sec.insert("EMAX".into(), vec![b.to_string()]);
            }
            [key, rest @ ..] if key.chars().all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '_') && fortran_float(key).is_none() => {
                sec.insert(key.to_string(), rest.iter().map(|s| s.to_string()).collect());
            }
            _ => {
                data_from = i - 1;
                break;
            }
        }
    }
    let mode = sec.get("MODE").and_then(|v| v.first().cloned()).ok_or_else(|| bad("no MODE line: not an SPR-KKR BSF file"))?;
    let first = |k: &str| -> io::Result<f64> {
        sec.get(k).and_then(|v| v.first()).and_then(|v| fortran_float(v)).ok_or_else(|| bad(format!("{k} missing from the {mode} section")))
    };
    let vec3 = |k: &str| -> io::Result<[f64; 3]> {
        let v: Vec<f64> = sec.get(k).map(|v| v.iter().filter_map(|s| fortran_float(s)).collect()).unwrap_or_default();
        if v.len() == 3 {
            Ok([v[0], v[1], v[2]])
        } else {
            Err(bad(format!("{k} needs three numbers")))
        }
    };
    let (ne, nk1, nk2, grid) = match mode.as_str() {
        "EK-REL" => {
            let ne = first("NE")? as usize;
            let nk = first("NK")? as usize;
            let (e0, e1) = (first("EMIN")?, first("EMAX")?);
            if kdist.len() != nk {
                return Err(bad(format!("NK = {nk} but {} k distances", kdist.len())));
            }
            at_most(ne)?;
            let energy: Vec<f64> = (0..ne).map(|k| if ne > 1 { e0 + (e1 - e0) * k as f64 / (ne - 1) as f64 } else { e0 }).collect();
            // Corners: the start of the path, then each direction's end
            // (named "end|start" where the next direction starts elsewhere).
            let ends: Vec<(String, String)> = labels
                .iter()
                .map(|l| {
                    let parts: Vec<&str> = l.split('-').map(str::trim).collect();
                    (kpoint_name(parts.first().unwrap_or(&"")), kpoint_name(parts.last().unwrap_or(&"")))
                })
                .collect();
            let mut corners = Vec::new();
            if let (Some(first), Some(x0)) = (ends.first(), kdist.first()) {
                corners.push(Corner { x: *x0, label: first.0.clone() });
            }
            for (d, &last) in ind.iter().enumerate() {
                let Some(&x) = kdist.get(last.saturating_sub(1)) else { continue };
                let end = ends.get(d).map(|e| e.1.clone()).unwrap_or_default();
                let label = match ends.get(d + 1) {
                    Some(next) if next.0 != end => format!("{end}|{}", next.0),
                    _ => end,
                };
                corners.push(Corner { x, label });
            }
            (ne, 1, nk, Grid::Path { x: kdist.clone(), energy, corners })
        }
        "CONST-E" => {
            let nk1 = first("NK1")? as usize;
            let nk2 = first("NK2")? as usize;
            at_most(nk1)?;
            at_most(nk2)?;
            let e = sec.get("ERYD").cloned().unwrap_or_default();
            let energy = e.first().and_then(|v| fortran_float(v)).ok_or_else(|| bad("ERYD missing from the CONST-E section"))?;
            let imag = e.get(1).and_then(|v| fortran_float(v)).unwrap_or(0.0);
            let (k1, k2) = (vec3("VECK1")?, vec3("VECK2")?);
            // SPR-KKR 9 writes the origin; earlier versions do not.
            let ka = if sec.contains_key("VECKA") { Some(vec3("VECKA")?) } else { None };
            let (x, y) = plane_coords(nk1, nk2, k1, k2, ka.unwrap_or([0.0; 3]));
            (1, nk1, nk2, Grid::Plane { energy, imag, x, y, k1, k2, ka: ka.unwrap_or([0.0; 3]), ka_known: ka.is_some() })
        }
        m => return Err(bad(format!("BSF MODE {m} is not supported (EK-REL and CONST-E are)"))),
    };

    let mut values = Vec::with_capacity(super::reserve_for(super::checked_size(&[ne, nk1, nk2, nq, 3])?));
    for line in &lines[data_from..] {
        for tok in line.split_whitespace() {
            match fortran_float(tok) {
                Some(v) => values.push(v),
                // Numbers run together: fixed 12-column fields.
                None => {
                    for chunk in tok.as_bytes().chunks(12) {
                        let s = std::str::from_utf8(chunk).map_err(|_| bad("non-ASCII data"))?;
                        values.push(fortran_float(s).ok_or_else(|| bad(format!("bad number '{s}'")))?);
                    }
                }
            }
        }
    }
    Ok(Raw { kv, sites, nq, mode, ne, nk1, nk2, grid, values })
}

impl Raw {
    /// Where a value of (energy, k1, site, k2) goes in a `[site][row][col]`
    /// map: rows are energies (path) or k2 (plane), columns k (path) or k1.
    fn dest(&self, ie: usize, ik1: usize, iq: usize, ik2: usize) -> usize {
        let (rows, cols) = if self.mode == "EK-REL" { (self.ne, self.nk2) } else { (self.nk2, self.nk1) };
        let (r, c) = if self.mode == "EK-REL" { (ie, ik2) } else { (ik2, ik1) };
        iq * rows * cols + r * cols + c
    }

    fn block(&self) -> usize {
        self.nq * self.nk2
    }

    fn cells(&self) -> usize {
        self.ne * self.nk1 * self.block()
    }
}

/// The origin KA of a k-plane, which SPR-KKR before 9 echoes in its output
/// but does not write in the `.bsf`: from an output beside `bsf` that names
/// it as its Bloch-SF file and whose K1 is the file's corner `k1`. Of
/// several, the one written nearest in time to the `.bsf`.
fn ka_from_output(bsf: &Path, k1: [f64; 3]) -> Option<([f64; 3], PathBuf)> {
    use std::io::Read;
    let name = bsf.file_name()?.to_str()?;
    let dir = bsf.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let when = |p: &Path| std::fs::metadata(p).and_then(|m| m.modified()).ok();
    let t0 = when(bsf)?;
    let mut best: Option<(std::time::Duration, [f64; 3], PathBuf)> = None;
    for entry in std::fs::read_dir(dir).ok()?.flatten() {
        let p = entry.path();
        let fname = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
        let skip = [".bsf", ".dos", ".pot", ".pot_new", ".inp", ".sys", ".gz", ".xz", ".png", ".pdf"];
        if !p.is_file() || skip.iter().any(|s| fname.ends_with(s)) {
            continue;
        }
        // The lines sit a few hundred lines into the output.
        let mut head = Vec::new();
        if std::fs::File::open(&p).and_then(|f| f.take(4 << 20).read_to_end(&mut head)).is_err() {
            continue;
        }
        let text = String::from_utf8_lossy(&head);
        let mut lines = text.lines();
        if !lines.by_ref().any(|l| l.contains("Bloch-SF") && l.split_whitespace().last() == Some(name)) {
            continue;
        }
        let nums = |s: &str| -> Vec<f64> { s.split(|c: char| c.is_whitespace() || c == '(' || c == ')').filter_map(fortran_float).collect() };
        let (mut corner, mut ka) = (None, None);
        for l in lines.take(400) {
            let t = l.trim_start();
            if t.starts_with("NK1") {
                corner = l.split("K1 =").last().map(|s| nums(s.split('|').next().unwrap_or("")));
            } else if let Some(rest) = t.strip_prefix("VECKA") {
                ka = Some(nums(rest));
                break;
            }
        }
        let (Some(c), Some(a)) = (corner, ka) else { continue };
        if c.len() != 3 || a.len() != 3 || (0..3).any(|i| (c[i] - k1[i]).abs() > 2e-3) {
            continue;
        }
        let gap = when(&p).map(|t| t.duration_since(t0).unwrap_or_else(|e| e.duration())).unwrap_or(std::time::Duration::MAX);
        if best.as_ref().is_none_or(|b| gap < b.0) {
            best = Some((gap, [a[0], a[1], a[2]], p));
        }
    }
    best.map(|(_, a, p)| (a, p))
}

/// Read a Bloch spectral function and the observable files beside it.
/// `path` may be the main file or a companion (`*_spol.bsf`).
pub fn parse(path: &str) -> io::Result<Bsf> {
    let (main, companions) = family(Path::new(path));
    let mut notes = Vec::new();
    let mut channels: Vec<(Channel, Vec<f32>)> = Vec::new();
    let mut base: Option<Raw> = None;

    if main.is_file() && keyword(&main).as_deref() == Some("BSF") {
        let raw = parse_raw(&std::fs::read_to_string(&main)?)?;
        let n = raw.cells();
        let (with_total, without) = (3 * n, 2 * n);
        if raw.values.len() != with_total && raw.values.len() != without {
            return Err(bad(format!(
                "expected {} numbers ({} energies × {} × {} k-points × {} sites × 3 channels), found {}",
                with_total,
                raw.ne,
                raw.nk1,
                raw.nk2,
                raw.nq,
                raw.values.len()
            )));
        }
        let mut spin = [vec![0f32; n], vec![0f32; n]];
        let mut total = vec![0f32; n];
        let mut k = 0;
        for ie in 0..raw.ne {
            for ik1 in 0..raw.nk1 {
                for s in &mut spin {
                    for iq in 0..raw.nq {
                        for ik2 in 0..raw.nk2 {
                            s[raw.dest(ie, ik1, iq, ik2)] = raw.values[k] as f32;
                            k += 1;
                        }
                    }
                }
            }
        }
        if raw.values.len() == with_total {
            for ie in 0..raw.ne {
                for ik1 in 0..raw.nk1 {
                    for iq in 0..raw.nq {
                        for ik2 in 0..raw.nk2 {
                            total[raw.dest(ie, ik1, iq, ik2)] = raw.values[k] as f32;
                            k += 1;
                        }
                    }
                }
            }
            channels.push((Channel::Total, total));
        } else {
            notes.push("the file has no total (an older SPR-KKR): Total is spin down + spin up".into());
            channels.push((Channel::Total, spin[0].iter().zip(&spin[1]).map(|(a, b)| a + b).collect()));
        }
        let irel: u32 = raw.kv.get("IREL").and_then(|v| v.parse().ok()).unwrap_or(3);
        if irel > 1 {
            let [down, up] = spin;
            channels.push((Channel::Spin(1), down));
            channels.push((Channel::Spin(2), up));
        } else {
            notes.push("non-relativistic run: the two spin channels are the same and are not offered".into());
        }
        base = Some(raw);
    } else if !companions.iter().any(|(p, _)| p == Path::new(path)) {
        return Err(bad("not an SPR-KKR BSF file (no KEYWORD BSF)"));
    } else {
        notes.push(format!("{} is missing: only the observable file is read", main.display()));
    }

    for (p, obs) in &companions {
        let raw = match parse_raw(&std::fs::read_to_string(p)?) {
            Ok(r) => r,
            Err(e) => {
                notes.push(format!("{} not read: {e}", p.display()));
                continue;
            }
        };
        if let Some(b) = &base {
            if (b.ne, b.nk1, b.nk2, b.nq) != (raw.ne, raw.nk1, raw.nk2, raw.nq) {
                notes.push(format!("{} has another grid than the main file: not read", p.display()));
                continue;
            }
        }
        let n = raw.cells();
        if n == 0 || raw.values.len() % n != 0 {
            notes.push(format!("{}: {} numbers is not a whole number of operators: not read", p.display(), raw.values.len()));
            continue;
        }
        let nop = raw.values.len() / n;
        let mut ops = vec![vec![0f32; n]; nop];
        let mut k = 0;
        for ie in 0..raw.ne {
            for op in ops.iter_mut() {
                for ik1 in 0..raw.nk1 {
                    for iq in 0..raw.nq {
                        for ik2 in 0..raw.nk2 {
                            op[raw.dest(ie, ik1, iq, ik2)] = raw.values[k] as f32;
                            k += 1;
                        }
                    }
                }
            }
        }
        let mut ops = ops.into_iter();
        let total = ops.next();
        if base.is_none() {
            if let Some(t) = total {
                channels.push((Channel::Total, t));
            }
        }
        for (c, op) in ops.enumerate().take(3) {
            channels.push((Channel::Observable(*obs, c), op));
        }
        if base.is_none() {
            base = Some(raw);
        }
    }

    let mut raw = base.ok_or_else(|| bad("nothing could be read"))?;
    let read_from = if main.is_file() { main.clone() } else { PathBuf::from(path) };
    if let Grid::Plane { x, y, k1, k2, ka, ka_known, .. } = &mut raw.grid {
        if !*ka_known {
            match ka_from_output(&read_from, *k1) {
                Some((v, out)) => {
                    *ka = v;
                    *ka_known = true;
                    (*x, *y) = plane_coords(x.len(), y.len(), *k1, *k2, v);
                    notes.push(format!("the plane's origin KA = ({}, {}, {}) is from {}", v[0], v[1], v[2], out.display()));
                }
                None => notes.push(
                    "the file does not give the plane's origin KA (SPR-KKR before 9) and no SPR-KKR output beside it does: \
                     taken as 0, which is wrong if the input set KA"
                        .into(),
                ),
            }
        }
    }
    if let Grid::Path { energy, .. } = &raw.grid {
        if energy.len() > 1 {
            notes.push("energies are spaced evenly from EMIN to EMAX as the file gives them (4 decimals, Ry)".into());
        }
    }
    Ok(Bsf {
        format: "SPR-KKR",
        system: raw.kv.get("SYSTEM").cloned().unwrap_or_default(),
        efermi: raw.kv.get("EFERMI").and_then(|v| fortran_float(v)).ok_or_else(|| bad("EFERMI missing from the header"))?,
        irel: raw.kv.get("IREL").and_then(|v| v.parse().ok()).unwrap_or(3),
        sites: raw.sites,
        grid: raw.grid,
        channels,
        notes,
    })
}

/// SPR-KKR BSF files in `dir` (main files only), newest first.
pub fn find_in(dir: &Path) -> Vec<PathBuf> {
    let mut found: Vec<(std::time::SystemTime, PathBuf)> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter_map(|e| {
            let p = e.path();
            let name = p.file_name()?.to_string_lossy().to_string();
            let main = name.ends_with(".bsf") && !COMPANIONS.iter().any(|(s, _)| name.ends_with(s));
            (main && keyword(&p).as_deref() == Some("BSF")).then(|| (e.metadata().and_then(|m| m.modified()).unwrap_or(std::time::UNIX_EPOCH), p))
        })
        .collect();
    found.sort_by_key(|f| std::cmp::Reverse(f.0));
    found.into_iter().map(|f| f.1).collect()
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    const HEAD: &str = "SYSTEM    FeCo
NQ_eff             2
NT_eff             3

NE               NE_
IREL               3
EFERMI       0.81631
INFO      SPR-KKR-ASA

   IQ  NLQ
    1    3
    2    3
   IT       TXT_T      CONC  NAT IQAT
    1 Fe               1.00000    1    1
    2 Co_2             0.50000    1    2
    3 Ni_2             0.50000    1    2
";

    /// A path file as `blochsf.f` writes it: 3 energies, two directions
    /// Γ–X and M–Γ (a jump at X|M), 4 k-points (the corner written twice is
    /// not, here: one point per direction end). Value = 1000·IS + 100·IQ +
    /// 10·IE + IK (1-based), so each place can be checked.
    pub fn path_files(dir: &Path, with_spol: bool) -> PathBuf {
        let (ne, nq, nk) = (3, 2, 4);
        let mut s = String::from("KEYWORD   BSF\n");
        s += &HEAD.replace("NE_", &ne.to_string());
        s += "################################################################################\n#DATASET  T_BSF\nMODE      EK-REL    \n";
        s += &format!("NE        {ne:>6}\nNK        {nk:>6}\n####\nEMIN EMAX     0.4000    1.0000\n####\n");
        s += "NKDIR              2\n          GG-GD-X \n          M -GS-GG\n####\nINDKDIR            2\nINDKDIR            4\n####\n";
        s += &format!("NK        {nk:>6}\n    0.0000\n    0.5000\n    0.5000\n    1.2071\n####\n");
        let v = |is: usize, iq: usize, ie: usize, ik: usize| (1000 * is + 100 * iq + 10 * ie + ik) as f64;
        for ie in 1..=ne {
            for is in 1..=2 {
                for iq in 1..=nq {
                    for ik in 1..=nk {
                        s += &format!("{:12.5E}\n", v(is, iq, ie, ik));
                    }
                }
            }
        }
        for ie in 1..=ne {
            for iq in 1..=nq {
                for ik in 1..=nk {
                    s += &format!("{:12.5E}\n", v(3, iq, ie, ik));
                }
            }
        }
        let main = dir.join("T_BSF.bsf");
        std::fs::write(&main, s).unwrap();
        if with_spol {
            let mut p = String::from("KEYWORD   BSF-SPOL\n");
            p += &HEAD.replace("NE_", &ne.to_string());
            p += "####\n#DATASET  T_BSF\nMODE      EK-REL    \n";
            p += &format!("NE        {ne:>6}\nNK        {nk:>6}\n####\nEMIN EMAX     0.4000    1.0000\n####\n");
            p += "NKDIR              2\n          GG-GD-X \n          M -GS-GG\n####\nINDKDIR            2\nINDKDIR            4\n####\n";
            p += &format!("NK        {nk:>6}\n    0.0000\n    0.5000\n    0.5000\n    1.2071\n####\n");
            for ie in 1..=ne {
                for op in 1..=4 {
                    for iq in 1..=nq {
                        for ik in 1..=nk {
                            p += &format!("{:12.5E}\n", -(op as f64) * v(0, iq, ie, ik));
                        }
                    }
                }
            }
            std::fs::write(dir.join("T_BSF_spol.bsf"), p).unwrap();
        }
        main
    }

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("cview_bsf_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn path_layout_channels_and_corners() {
        let d = tmp("path");
        let main = path_files(&d, true);
        let b = parse(main.to_str().unwrap()).unwrap();
        assert_eq!(b.sites, vec!["Fe", "Co0.5Ni0.5"]);
        assert_eq!((b.rows(), b.columns()), (3, 4));
        let Grid::Path { energy, corners, .. } = &b.grid else { panic!() };
        assert!((energy[1] - 0.7).abs() < 1e-12);
        let names: Vec<&str> = corners.iter().map(|c| c.label.as_str()).collect();
        assert_eq!(names, vec!["Γ", "X|M", "Γ"]);
        // [site][E][k]: site 2, E 3, k 4 of spin up = 2000 + 200 + 30 + 4.
        let up = b.channel(&Channel::Spin(2)).unwrap();
        assert_eq!(up[12 + 2 * 4 + 3], 2234.0);
        assert_eq!(b.channel(&Channel::Total).unwrap()[0], 3111.0);
        assert_eq!(b.channel(&Channel::Spin(1)).unwrap()[5], 1122.0);
        // σz is operator 4: −4 × (100·IQ + 10·IE + IK).
        let sz = b.channel(&Channel::Observable(Observable::Spin, 2)).unwrap();
        assert_eq!(sz[12 + 4 + 1], -4.0 * 222.0);
        // Opening the companion reads the same family.
        let again = parse(d.join("T_BSF_spol.bsf").to_str().unwrap()).unwrap();
        assert_eq!(again.channels.len(), b.channels.len());
        assert_eq!(find_in(&d), vec![main]);
        std::fs::remove_dir_all(&d).ok();
    }

    /// A CONST-E file, 3 × 2 k-points on 2 sites, with the given
    /// VECK1/VECK2[/VECKA] lines.
    fn plane_file(dir: &Path, veck: &str) -> PathBuf {
        let (nk1, nk2, nq) = (3, 2, 2);
        let mut s = String::from("KEYWORD   BSF\n");
        s += &HEAD.replace("NE_", "1");
        s += "####\n#DATASET  P_BSF\nMODE      CONST-E   \nNK1               3\nNK2               2\nERYD         0.81631   0.00200\n####\n";
        s += veck;
        let v = |is: usize, iq: usize, ik1: usize, ik2: usize| (1000 * is + 100 * iq + 10 * ik1 + ik2) as f64;
        for ik1 in 1..=nk1 {
            for is in 1..=2 {
                for iq in 1..=nq {
                    for ik2 in 1..=nk2 {
                        s += &format!("{:12.5E}\n", v(is, iq, ik1, ik2));
                    }
                }
            }
        }
        for ik1 in 1..=nk1 {
            for iq in 1..=nq {
                for ik2 in 1..=nk2 {
                    s += &format!("{:12.5E}\n", v(3, iq, ik1, ik2));
                }
            }
        }
        let p = dir.join("P_BSF.bsf");
        std::fs::write(&p, s).unwrap();
        p
    }

    /// The plane's origin and coordinates.
    fn origin(b: &Bsf) -> ([f64; 3], bool, Vec<f64>, Vec<f64>) {
        let Grid::Plane { ka, ka_known, x, y, .. } = &b.grid else { panic!() };
        (*ka, *ka_known, x.clone(), y.clone())
    }

    #[test]
    fn constant_energy_plane() {
        let d = tmp("plane");
        let p = plane_file(&d, "NK1               3\nVECK1         1.0000    0.0000    0.0000\nNK2               2\nVECK2         0.0000    0.5000    0.0000\n####\n");
        let b = parse(p.to_str().unwrap()).unwrap();
        let Grid::Plane { energy, .. } = &b.grid else { panic!() };
        assert!((energy - 0.81631).abs() < 1e-9);
        let (ka, known, x, y) = origin(&b);
        assert_eq!((ka, known), ([0.0; 3], false));
        assert_eq!(x, vec![0.0, 0.5, 1.0]);
        assert_eq!(y, vec![0.0, 0.5]);
        assert!(b.notes.iter().any(|n| n.contains("taken as 0")));
        // Rows are k2, columns k1: site 1, k2 = 2, k1 = 3 → row 1, col 2.
        assert_eq!(b.channel(&Channel::Total).unwrap()[3 + 2], 3132.0);
        std::fs::remove_dir_all(&d).ok();
    }

    // SPR-KKR 9 writes VECKA. The corners are K1 and K2 themselves; the edges
    // K − KA. A plane centred on Γ at kz = 0.25 runs from −0.5 to 0.5.
    #[test]
    fn plane_origin_from_the_file() {
        let d = tmp("plane97");
        let p = plane_file(
            &d,
            "NK1               3\nVECK1         0.5000   -0.5000    0.2500\nNK2               2\nVECK2        -0.5000    0.5000    0.2500\n\
             VECKA        -0.5000   -0.5000    0.2500\n####\n",
        );
        let b = parse(p.to_str().unwrap()).unwrap();
        let (ka, known, x, y) = origin(&b);
        assert_eq!((ka, known), ([-0.5, -0.5, 0.25], true));
        assert_eq!(x, vec![-0.5, 0.0, 0.5]);
        assert_eq!(y, vec![-0.5, 0.5]);
        let Grid::Plane { k1, k2, ka, .. } = &b.grid else { panic!() };
        assert_eq!(crate::model::spectral::plane_offset(*k1, *k2, *ka), [0.0, 0.0, 0.25]);
        std::fs::remove_dir_all(&d).ok();
    }

    // Before 9 the output echoes KA after naming the .bsf; an output for
    // another plane (other K1) is not used.
    #[test]
    fn plane_origin_from_the_output() {
        let d = tmp("plane86");
        let p = plane_file(
            &d,
            "NK1               3\nVECK1         0.5000   -0.5000    0.2500\nNK2               2\nVECK2        -0.5000    0.5000    0.2500\n####\n",
        );
        let out = |k1: &str, ka: &str| {
            format!(
                " SPRKKR\n          Bloch-SF  :  (11) P_BSF.bsf\n\n          NK1 =    3    K1 =  ( {k1} )   |K1| =  1.000\n\
                 \x20         NK2 =    2    K2 =  (  -0.500   0.500   0.250 )   |K2| =  1.000\n\n VECKA {ka}\n"
            )
        };
        std::fs::write(d.join("other.out"), out("  1.000   0.000   0.000", "0.0 0.0 0.0")).unwrap();
        let b = parse(p.to_str().unwrap()).unwrap();
        assert!(!origin(&b).1, "an output with another K1 was used");
        std::fs::write(d.join("run.log"), out("  0.500  -0.500   0.250", "-0.500000000000000      -0.500000000000000       0.250000000000000")).unwrap();
        let b = parse(p.to_str().unwrap()).unwrap();
        let (ka, known, x, _) = origin(&b);
        assert_eq!((ka, known), ([-0.5, -0.5, 0.25], true));
        assert_eq!(x, vec![-0.5, 0.0, 0.5]);
        assert!(b.notes.iter().any(|n| n.contains("run.log")));
        std::fs::remove_dir_all(&d).ok();
    }

    // 9.7 with BSFORB: `_ORB.bsf`, the same layout as `_spol.bsf`.
    #[test]
    fn orbital_moment_file() {
        let d = tmp("orb");
        let main = path_files(&d, true);
        let spol = d.join("T_BSF_spol.bsf");
        let text = std::fs::read_to_string(&spol).unwrap().replacen("BSF-SPOL", "BSF-ORB", 1);
        std::fs::remove_file(&spol).unwrap();
        std::fs::write(d.join("T_BSF_ORB.bsf"), text).unwrap();
        for p in [main.clone(), d.join("T_BSF_ORB.bsf")] {
            let b = parse(p.to_str().unwrap()).unwrap();
            let lz = b.channel(&Channel::Observable(Observable::Orbital, 2)).unwrap();
            assert_eq!(lz[12 + 4 + 1], -4.0 * 222.0);
            assert!(b.channel(&Channel::Observable(Observable::Spin, 2)).is_none());
        }
        assert_eq!(find_in(&d), vec![main]);
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn damaged_files_do_not_panic() {
        let d = tmp("damage");
        crate::io::damage::check_at(&path_files(&d, true), 60, &crate::io::damage::open);
        crate::io::damage::check_at(&d.join("T_BSF_spol.bsf"), 60, &crate::io::damage::open);
        let veck = "VECK1     1.0 0.0 0.0\nVECK2     0.0 1.0 0.0\nVECKA     0.0 0.0 0.0\n####\n";
        crate::io::damage::check_at(&plane_file(&d, veck), 60, &crate::io::damage::open);
        std::fs::remove_dir_all(&d).ok();
    }
}
