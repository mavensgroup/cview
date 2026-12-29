// src/io/bxsf.rs
//
// XCrySDen's band grid (BXSF), written for Fermi surfaces by Quantum
// ESPRESSO (fs.x), vaspkit, Wannier90, WIEN2k and others:
//
//   BEGIN_INFO
//     Fermi Energy: 7.58663
//   END_INFO
//   BEGIN_BLOCK_BANDGRID_3D
//     <a comment word>
//     BEGIN_BANDGRID_3D            (or BANDGRID_3D_BANDS)
//       <number of bands>
//       n1 n2 n3
//       <origin>
//       <three reciprocal vectors>
//     BAND: 1
//       n1 n2 n3 energies, the last index fastest
//     …
//     END_BANDGRID_3D
//   END_BLOCK_BANDGRID_3D
//
// The format's grid is "general": it holds both ends of each axis, so the
// last plane repeats the first. Quantum ESPRESSO writes it so; vaspkit writes
// the periodic grid without the repeated planes. Taking one for the other
// would stretch the surface by a grid step, so the planes are compared.
//
// Runs with spin give two files (`…up.bxsf`, `…dw.bxsf`): opening either
// reads both.

use crate::io::sprkkr_dos::fortran_float;
use crate::model::fermi::{FermiBand, FermiData};
use std::io;
use std::path::{Path, PathBuf};

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// True for a band grid: by its extension or its first lines.
pub fn sniff(path: &str) -> bool {
    use std::io::Read;
    if path.to_lowercase().ends_with(".bxsf") {
        return true;
    }
    let Ok(f) = std::fs::File::open(path) else { return false };
    let mut head = Vec::new();
    f.take(4096).read_to_end(&mut head).ok();
    let head = String::from_utf8_lossy(&head);
    head.contains("BEGIN_INFO") && (head.contains("Fermi Energy") || head.contains("BANDGRID"))
}

/// The files beside the tab's: band grids in `dir`, newest first.
pub fn find_in(dir: &Path) -> Vec<PathBuf> {
    let mut found: Vec<(std::time::SystemTime, PathBuf)> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|e| e.file_name().to_string_lossy().to_lowercase().ends_with(".bxsf"))
        .map(|e| (e.metadata().and_then(|m| m.modified()).unwrap_or(std::time::UNIX_EPOCH), e.path()))
        .collect();
    found.sort_by_key(|f| std::cmp::Reverse(f.0));
    found.into_iter().map(|f| f.1).collect()
}

/// Read a band grid, and with it the other spin's when `path` is one of a
/// pair.
pub fn parse(path: &str) -> io::Result<FermiData> {
    let p = Path::new(path);
    let mut data = parse_str(&std::fs::read_to_string(p)?)?;
    if let Some((sibling, spin)) = other_spin(p) {
        match std::fs::read_to_string(&sibling).and_then(|t| parse_str(&t)) {
            Ok(mut o) if o.dims == data.dims && o.rec == data.rec => {
                data.bands.iter_mut().for_each(|b| b.spin = Some(spin));
                o.bands.iter_mut().for_each(|b| b.spin = Some(1 - spin));
                // One zero for both; a constrained moment has two.
                let shift = (data.efermi - o.efermi) as f32;
                if shift.abs() > 1e-4 {
                    data.notes.push(format!("the two spins have different E_F ({} and {} eV); each is drawn at its own", data.efermi, o.efermi));
                    o.bands.iter_mut().flat_map(|b| &mut b.energy).for_each(|e| *e += shift);
                }
                data.bands.append(&mut o.bands);
                data.bands.sort_by_key(|b| b.spin);
                data.notes.push(format!("read with the other spin, {}", sibling.display()));
            }
            Ok(_) => data.notes.push(format!("{} has another grid and was left out", sibling.display())),
            Err(e) => data.notes.push(format!("could not read the other spin, {}: {e}", sibling.display())),
        }
    }
    Ok(data)
}

/// The file of the other spin beside `path`, and the spin of `path`.
fn other_spin(path: &Path) -> Option<(PathBuf, usize)> {
    let stem = path.file_stem()?.to_str()?;
    let ext = path.extension()?.to_str()?;
    for (own, others, spin) in [("up", ["dw", "dn", "down"].as_slice(), 0), ("dw", &["up"], 1), ("dn", &["up"], 1), ("down", &["up"], 1)] {
        let Some(base) = stem.strip_suffix(own) else { continue };
        let found = others.iter().map(|o| path.with_file_name(format!("{base}{o}.{ext}"))).find(|p| p.is_file());
        if let Some(f) = found {
            return Some((f, spin));
        }
    }
    None
}

fn parse_str(text: &str) -> io::Result<FermiData> {
    // E_F: in the info block, "Fermi Energy: x".
    let mut efermi = None;
    let mut words = Vec::new();
    let mut in_grid = false;
    for line in text.lines() {
        let t = line.split('#').next().unwrap_or("").trim();
        if !in_grid {
            if let Some((_, v)) = t.split_once("Fermi Energy") {
                efermi = efermi.or_else(|| fortran_float(v.trim_start_matches([':', '=', ' ', '\t']).split_whitespace().next()?));
            }
            in_grid = t.contains("BANDGRID_3D") && !t.contains("BLOCK");
        } else if t.contains("END_BANDGRID") {
            // Further grids, if any, are other crystals or cuts.
            break;
        } else {
            words.extend(t.split_whitespace());
        }
    }
    let efermi = efermi.ok_or_else(|| bad("this BXSF has no 'Fermi Energy:' line"))?;
    if !in_grid {
        return Err(bad("this BXSF has no BANDGRID_3D block"));
    }
    let mut w = words.into_iter().peekable();
    let mut count = |what: &str| -> io::Result<usize> {
        w.next().and_then(|t| t.parse::<usize>().ok()).filter(|n| *n > 0).ok_or_else(|| bad(format!("BXSF: bad {what}")))
    };
    let n_bands = count("number of bands")?;
    let n = [count("grid")?, count("grid")?, count("grid")?];
    let mut number = |what: &str| -> io::Result<f64> { w.next().and_then(fortran_float).filter(|v| v.is_finite()).ok_or_else(|| bad(format!("BXSF: bad {what}"))) };
    let origin = [number("origin")?, number("origin")?, number("origin")?];
    let mut rec = [[0.0; 3]; 3];
    for x in rec.iter_mut().flatten() {
        *x = number("reciprocal vectors")?;
    }
    let size = super::checked_size(&n)?;
    if n.iter().any(|x| *x < 2) || size > text.len() {
        return Err(bad(format!("BXSF: a grid of {} x {} x {} is more than the file holds", n[0], n[1], n[2])));
    }
    let mut raw: Vec<(usize, Vec<f32>)> = Vec::new();
    for _ in 0..n_bands {
        // "BAND: 3", "BAND:3".
        let index = match w.next() {
            Some(t) if t.starts_with("BAND") => match t.trim_start_matches("BAND").trim_start_matches(':') {
                "" => w.next().map(|t| t.trim_start_matches(':')).filter(|t| !t.is_empty()).or_else(|| w.next()),
                rest => Some(rest),
            },
            _ => return Err(bad(format!("BXSF: the file ends after {} of {n_bands} bands", raw.len()))),
        };
        let index = index.and_then(|t| t.parse::<usize>().ok()).ok_or_else(|| bad("BXSF: a band without a number"))?;
        let mut e = Vec::with_capacity(super::reserve_for(size));
        for _ in 0..size {
            let v = w.next().and_then(fortran_float).filter(|v| v.is_finite());
            e.push(v.ok_or_else(|| bad(format!("BXSF: band {index} is incomplete")))? as f32);
        }
        raw.push((index, e));
    }

    // Does the last plane of each axis repeat the first, in every band?
    let at = |e: &[f32], i: usize, j: usize, k: usize| e[(i * n[1] + j) * n[2] + k];
    let repeats = |axis: usize| {
        let (a, b) = ([1, 0, 0][axis], [2, 2, 1][axis]);
        raw.iter().all(|(_, e)| {
            (0..n[a]).all(|u| {
                (0..n[b]).all(|v| {
                    let mut p = [0; 3];
                    (p[a], p[b]) = (u, v);
                    let first = at(e, p[0], p[1], p[2]);
                    p[axis] = n[axis] - 1;
                    (first - at(e, p[0], p[1], p[2])).abs() < 2e-3
                })
            })
        })
    };
    let general = [0, 1, 2].map(|a| n[a] > 2 && repeats(a));
    let dims = [0, 1, 2].map(|a| n[a] - usize::from(general[a]));
    let mut notes = Vec::new();
    if general != [true; 3] {
        notes.push(
            "the grid does not repeat its first planes at the end, as the BXSF format asks: it is taken for a periodic grid \
             without them (as vaspkit writes it)"
                .to_string(),
        );
    }
    if origin.iter().any(|x| x.abs() > 1e-6) {
        notes.push(format!("the grid starts at k = ({}, {}, {}), not at \u{0393}: it is drawn as if it did", origin[0], origin[1], origin[2]));
    }
    let bands = raw
        .into_iter()
        .map(|(number, e)| {
            let mut energy = Vec::with_capacity(dims.iter().product());
            for k in 0..dims[2] {
                for j in 0..dims[1] {
                    energy.extend((0..dims[0]).map(|i| at(&e, i, j, k)));
                }
            }
            FermiBand { number, spin: None, energy }
        })
        .collect();
    Ok(FermiData { efermi, rec, dims, bands, notes })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One band, E = i + 10 j + 100 k on a 2 × 3 × 2 periodic grid.
    fn sample(general: bool) -> String {
        let n = [2, 3, 2];
        let m = n.map(|x| x + usize::from(general));
        let mut s = format!(
            " BEGIN_INFO\n  # a comment\n  Fermi Energy:  0.5\n END_INFO\n BEGIN_BLOCK_BANDGRID_3D\n test\n BEGIN_BANDGRID_3D\n 1\n {} {} {}\n 0 0 0\n 1 0 0\n 0 2 0\n 0 0 3\n BAND:  7\n",
            m[0], m[1], m[2]
        );
        for i in 0..m[0] {
            for j in 0..m[1] {
                let row: Vec<String> = (0..m[2]).map(|k| format!("{:.4}", (i % n[0] + 10 * (j % n[1]) + 100 * (k % n[2])) as f64)).collect();
                s.push_str(&format!("  {}\n", row.join(" ")));
            }
        }
        s + " END_BANDGRID_3D\n END_BLOCK_BANDGRID_3D\n"
    }

    #[test]
    fn both_kinds_of_grid_give_the_same_bands() {
        let (a, b) = (parse_str(&sample(true)).unwrap(), parse_str(&sample(false)).unwrap());
        assert_eq!((a.dims, a.efermi, a.bands[0].number), ([2, 3, 2], 0.5, 7));
        assert_eq!(a.bands[0].energy, b.bands[0].energy);
        assert_eq!(a.bands[0].energy[..4], [0.0, 1.0, 10.0, 11.0], "first index fastest");
        assert!(a.notes.is_empty() && b.notes.len() == 1);
        assert_eq!(a.rec[1], [0.0, 2.0, 0.0]);
    }

    #[test]
    fn the_two_spins_are_read_together() {
        let dir = std::env::temp_dir().join(format!("cview-bxsf-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("ni_fsup.bxsf"), sample(true)).unwrap();
        std::fs::write(dir.join("ni_fsdw.bxsf"), sample(true).replace("BAND:  7", "BAND: 8")).unwrap();
        let d = parse(dir.join("ni_fsdw.bxsf").to_str().unwrap()).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(d.bands.iter().map(FermiBand::name).collect::<Vec<_>>(), ["Band 7 \u{2191}", "Band 8 \u{2193}"]);
    }

    #[test]
    fn damaged_files_do_not_panic() {
        crate::io::damage::check_text(&sample(true), |t| {
            let _ = parse_str(t);
        });
    }
}
