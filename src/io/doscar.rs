// src/io/doscar.rs
//
// VASP DOSCAR. Layout:
//
//   NIONS NIONS PDOS-flag 0      (flag 1 when projected DOS follow, LORBIT)
//   volume, cell lengths, POTIM  (unused)
//   TEBEG
//   CAR
//   SYSTEM
//   EMAX EMIN NEDOS EFERMI 1.0
//   NEDOS lines: E, DOS, integrated DOS   (ISPIN 1 or non-collinear)
//            or  E, DOS↑, DOS↓, int↑, int↓  (ISPIN 2)
//   then, when the flag is 1, per ion: the EMAX… line again and NEDOS lines
//   of E followed by the projected DOS, one column per orbital × channel:
//     ISPIN 1:        o1 o2 …
//     ISPIN 2:        o1↑ o1↓ o2↑ o2↓ …
//     non-collinear:  o1 o1x o1y o1z o2 …   (total and magnetization axes)
//   with orbitals s p d (f) for LORBIT 10, or the lm components s py pz px
//   dxy dyz dz2 dxz dx2-y2 (f…) for LORBIT 11/12.
//
// The total is states/eV per cell; projected DOS are states/eV per ion. But
// a run with NSW > 1 (a relaxation) writes the last step's total and running
// count divided by NSW, however many steps it took, and the projected DOS
// whole (checked against vasprun.xml on VASP 5.4.4 runs of 1 to 23 steps).
// `parse` undoes that when NSW is known from the run's files and the
// electron count confirms it. A
// DOSCAR has no element names: they come from the POSCAR/CONTCAR beside it
// (the species and counts lines), one component per species group, so two
// "Ce" groups stay two components as in the POSCAR. Every ion's columns are
// also kept as written in `Dos::sites`, for single atoms, orbitals and the
// spin parts.

use crate::io::sprkkr_dos::fortran_float;
use crate::model::dos::{Dos, DosComponent, SiteDos};
use crate::model::orbital::{column_ls, l_name};
use std::io;
use std::path::Path;

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// True if `path` starts like a DOSCAR (four integers, then "CAR" on line
/// 4). An EIGENVAL starts the same way and differs on line 6.
pub fn sniff(path: &str) -> bool {
    use std::io::BufRead;
    let Ok(f) = std::fs::File::open(path) else { return false };
    let lines: Vec<String> = std::io::BufReader::new(f).lines().take(4).map_while(Result::ok).collect();
    lines.len() == 4
        && lines[0].split_whitespace().count() == 4
        && lines[0].split_whitespace().all(|t| t.parse::<i64>().is_ok())
        && lines[3].trim() == "CAR"
        && !crate::io::eigenval::is_eigenval(path)
}

/// Species groups `(name, count)` from a POSCAR/CONTCAR's lines 6–7 (VASP 5).
pub fn species_groups(poscar: &str) -> Option<Vec<(String, usize)>> {
    let lines: Vec<&str> = poscar.lines().collect();
    let names: Vec<&str> = lines.get(5)?.split_whitespace().collect();
    let counts: Vec<usize> = lines.get(6)?.split_whitespace().map_while(super::count).collect();
    if names.is_empty() || names.iter().any(|n| n.parse::<f64>().is_ok()) || counts.len() != names.len() {
        return None;
    }
    Some(names.iter().map(|n| super::poscar::species_symbol(n)).zip(counts).collect())
}

/// Species from the CONTCAR or POSCAR beside `doscar` with `n_ions` ions.
pub(crate) fn species_beside(doscar: &Path, n_ions: usize) -> Option<(Vec<(String, usize)>, String)> {
    let dir = doscar.parent()?;
    for name in ["CONTCAR", "POSCAR"] {
        let p = dir.join(name);
        let Ok(text) = std::fs::read_to_string(&p) else { continue };
        if let Some(g) = species_groups(&text) {
            if g.iter().map(|x| x.1).sum::<usize>() == n_ions {
                return Some((g, name.to_string()));
            }
        }
    }
    None
}

/// True if the INCAR beside `doscar` asks for a non-collinear run.
pub(crate) fn incar_noncollinear(doscar: &Path) -> bool {
    let Some(dir) = doscar.parent() else { return false };
    let Ok(text) = std::fs::read_to_string(dir.join("INCAR")) else { return false };
    text.lines().any(|l| {
        let l = l.split(['#', '!']).next().unwrap_or("").to_uppercase().replace(' ', "");
        (l.starts_with("LSORBIT=") || l.starts_with("LNONCOLLINEAR=")) && (l.contains("=.T") || l.contains("=T"))
    })
}

pub fn parse(path: &str) -> io::Result<Dos> {
    let p = Path::new(path);
    let text = std::fs::read_to_string(p)?;
    let n_ions = text
        .lines()
        .next()
        .and_then(|l| l.split_whitespace().next())
        .and_then(|t| t.parse::<usize>().ok())
        .unwrap_or(0);
    let species = species_beside(p, n_ions);
    let mut raw = read_text(&text)?;
    let run = RunInfo::beside(p);
    let scale = nsw_divisor(&raw, &run);
    if let Some(n) = scale {
        for r in &mut raw.total {
            for x in r.iter_mut().skip(1) {
                *x *= n as f64;
            }
        }
    }
    let mut dos = assemble(raw, species.as_ref().map(|s| s.0.as_slice()), incar_noncollinear(p))?;
    if let Some(n) = scale {
        dos.rescaled = Some(n);
        dos.notes.push(format!(
            "total DOS and electron count multiplied by {n}: in a run with NSW = {n}, VASP writes the last step's \
             total to the DOSCAR divided by NSW (the projected DOS is not divided)"
        ));
    }
    // The DOS of a band run: line mode in the KPOINTS beside it.
    let kpoints = p.parent().and_then(|d| std::fs::read_to_string(d.join("KPOINTS")).ok()).unwrap_or_default();
    if kpoints.lines().nth(2).is_some_and(|l| l.trim_start().to_lowercase().starts_with('l')) {
        dos.on_path = true;
        dos.notes.push(
            "the KPOINTS beside it is a band path (line mode): this DOS sums the path's k-points and is not the \
             crystal's DOS (shown as written)"
                .into(),
        );
    }
    if species.is_none() && !dos.components.is_empty() {
        crate::utils::console::log_warn(&format!(
            "{}: no CONTCAR/POSCAR with {} atoms beside it; projected DOS summed over all atoms",
            p.display(),
            n_ions
        ));
    }
    if let Some(nelect) = run.nelect {
        let n: f64 = dos.electrons().iter().sum();
        if (n - nelect).abs() > 0.5f64.max(0.02 * nelect) {
            dos.counts_reliable = false;
            dos.notes.push(format!(
                "the DOS holds {n:.2} electrons below E_F but the run has NELECT = {nelect}: \
                 this DOSCAR does not cover the valence band (a run with too few k-points?)"
            ));
        }
    }
    if dos.system.is_empty() {
        dos.system = p.parent().and_then(|d| d.file_name()).map(|d| d.to_string_lossy().to_string()).unwrap_or_default();
    }
    Ok(dos)
}

/// Parse DOSCAR text. `species`: POSCAR groups in ion order (None: one
/// component, "All atoms"). `noncollinear` settles the one ambiguous width
/// (16 projected columns: lm with f, or s p d f × 4 non-collinear).
pub fn parse_str(text: &str, species: Option<&[(String, usize)]>, noncollinear: bool) -> io::Result<Dos> {
    assemble(read_text(text)?, species, noncollinear)
}

/// The numbers of a DOSCAR, as written.
fn read_text(text: &str) -> io::Result<Raw> {
    let mut lines = text.lines();
    let head: Vec<&str> = lines.by_ref().take(6).collect();
    if head.len() < 5 || head[3].trim() != "CAR" {
        return Err(bad("not a DOSCAR (no CAR line)"));
    }
    let first: Vec<usize> = head[0].split_whitespace().filter_map(|t| t.parse().ok()).collect();
    let (n_ions, has_pdos) = (first.first().copied().unwrap_or(0), first.get(2) == Some(&1));
    let system = head[4].trim();
    let system = if system == "unknown system" { "" } else { system }.to_string();
    let Some(grid) = head.get(5) else {
        return Err(bad("this DOSCAR has only its 5-line header, no DOS. VASP writes the DOS near the end of a run, so this run stopped before that, or is still going"));
    };
    let g: Vec<f64> = grid.split_whitespace().filter_map(fortran_float).collect();
    if g.len() < 4 {
        return Err(bad(format!("bad energy-grid line '{}'", grid.trim())));
    }
    let (nedos, ef) = (g[2] as usize, g[3]);
    if nedos == 0 {
        return Err(bad("NEDOS is 0"));
    }

    let mut rows = lines.filter(|l| !l.trim().is_empty());
    fn block<'a>(rows: &mut impl Iterator<Item = &'a str>, nedos: usize, what: &str) -> io::Result<Vec<Vec<f64>>> {
        let mut out = Vec::with_capacity(super::reserve_for(nedos));
        for k in 0..nedos {
            let l = rows.next().ok_or_else(|| bad(format!("{what}: file ends after {k} of {nedos} energies")))?;
            let v: Option<Vec<f64>> = l.split_whitespace().map(fortran_float).collect();
            out.push(v.ok_or_else(|| bad(format!("{what}: bad number in '{}'", l.trim())))?);
        }
        Ok(out)
    }

    let mut total = block(&mut rows, nedos, "total DOS")?;
    exact_energies(&mut total, g[1], g[0]);
    let mut ions = Vec::new();
    if has_pdos {
        for ion in 0..n_ions {
            if rows.next().is_none() {
                return Err(bad(format!("projected DOS stop at ion {} of {n_ions}", ion + 1)));
            }
            ions.push(block(&mut rows, nedos, &format!("projected DOS of ion {}", ion + 1))?);
        }
    }
    Ok(Raw { system, ef, total, ions, n_ions })
}

/// VASP's energies are evenly spaced from EMIN to EMAX, but the rows give
/// them to 0.001 eV only: on a fine grid the steps then come out uneven by
/// several percent, and integrals over them (electron counts, moments) are
/// off. The header has both ends to 8 digits, so use its grid, where every
/// row agrees with it to the digits printed.
fn exact_energies(rows: &mut [Vec<f64>], emin: f64, emax: f64) {
    let last = rows.len().saturating_sub(1).max(1) as f64;
    let at = |k: usize| emin + (emax - emin) * k as f64 / last;
    if rows.iter().enumerate().all(|(k, r)| r.first().is_some_and(|e| (e - at(k)).abs() < 5.1e-4)) {
        for (k, r) in rows.iter_mut().enumerate() {
            r[0] = at(k);
        }
    }
}

/// A VASP DOS in DOSCAR's column layout, before the ions are grouped:
/// what the DOSCAR and vasprun.xml readers both produce.
pub(crate) struct Raw {
    pub system: String,
    /// E_F, eV (absolute, as the energies).
    pub ef: f64,
    /// NEDOS rows: E, then DOS per spin, then the integrated DOS per spin.
    pub total: Vec<Vec<f64>>,
    /// Per ion, NEDOS rows: E, then the projected columns in DOSCAR order
    /// (orbital-major; spin or the four non-collinear parts inside).
    pub ions: Vec<Vec<Vec<f64>>>,
    pub n_ions: usize,
}

/// Build the `Dos`: l-sum each ion's orbitals, average ions over their
/// species group, and check the electron count.
pub(crate) fn assemble(raw: Raw, species: Option<&[(String, usize)]>, noncollinear: bool) -> io::Result<Dos> {
    let Raw { system, ef, total: tot, ions: ion_rows, n_ions } = raw;
    let nedos = tot.len();
    if nedos == 0 {
        return Err(bad("the DOS has no energies"));
    }
    let tc = tot[0].len();
    let spins = match tc {
        3 => 1,
        5 => 2,
        n => return Err(bad(format!("total DOS has {n} columns (expected 3 or 5)"))),
    };
    if let Some(k) = tot.iter().position(|r| r.len() != tc) {
        return Err(bad(format!("row {} of the total DOS has {} columns, the first has {tc}", k + 1, tot[k].len())));
    }
    let energy: Vec<f64> = tot.iter().map(|r| r[0] - ef).collect();
    let file_total: Vec<Vec<f64>> = (0..spins).map(|s| tot.iter().map(|r| r[1 + s]).collect()).collect();
    let integrated: Vec<Vec<f64>> = (0..spins).map(|s| tot.iter().map(|r| r[1 + spins + s]).collect()).collect();

    // Projected DOS, per ion: `ion[orbital l][spin][energy]`.
    let mut ions: Vec<Vec<Vec<Vec<f64>>>> = Vec::new();
    let mut n_l = 0;
    // The same, unsummed, for single atoms and orbitals.
    let mut site_ls: Vec<usize> = Vec::new();
    let mut channels = 1;
    let mut site_data: Vec<f32> = Vec::new();
    for (ion, b) in ion_rows.iter().enumerate() {
        let m = b.first().map_or(0, |r| r.len().saturating_sub(1));
        let (per_orb, ncl) = if spins == 2 {
            (2, false)
        } else if noncollinear || matches!(m, 12 | 36 | 64) {
            (4, true)
        } else {
            (1, false)
        };
        let ls = (m % per_orb == 0)
            .then(|| column_ls(m / per_orb))
            .flatten()
            .ok_or_else(|| bad(format!("ion {}: {m} projected columns, an unknown layout", ion + 1)))?;
        let nl = ls.iter().max().map_or(0, |l| l + 1);
        n_l = n_l.max(nl);
        if ion == 0 {
            (site_ls, channels) = (ls.clone(), per_orb);
            site_data.reserve_exact(n_ions * ls.len() * per_orb * nedos);
        } else if ls.len() != site_ls.len() {
            return Err(bad(format!("ion {} has {} projected orbitals, the first ion {}", ion + 1, ls.len(), site_ls.len())));
        }
        for o in 0..ls.len() {
            for ch in 0..per_orb {
                let col = 1 + o * per_orb + ch;
                site_data.extend((0..nedos).map(|k| b.get(k).and_then(|r| r.get(col)).copied().unwrap_or(0.0) as f32));
            }
        }
        let mut d = vec![vec![vec![0.0; nedos]; spins]; nl];
        for (k, r) in b.iter().enumerate().take(nedos) {
            for (o, &l) in ls.iter().enumerate() {
                for (s, channel) in d[l].iter_mut().enumerate() {
                    // Non-collinear: the first of the four is the total.
                    let col = 1 + o * per_orb + if ncl { 0 } else { s };
                    channel[k] += r.get(col).copied().unwrap_or(0.0);
                }
            }
        }
        ions.push(d);
    }
    // Group ions into components.
    let groups: Vec<(String, usize)> = match species {
        Some(g) if g.iter().map(|x| x.1).sum::<usize>() == n_ions => g.to_vec(),
        _ => vec![("All atoms".to_string(), n_ions)],
    };
    let known = groups[0].0 != "All atoms";
    let sites = (!ions.is_empty()).then(|| SiteDos {
        // Without species an atom is "atom 3".
        elements: groups.iter().flat_map(|g| vec![if known { g.0.clone() } else { "atom ".into() }; g.1]).collect(),
        component: groups.iter().enumerate().flat_map(|(i, g)| vec![i; g.1]).collect(),
        ls: site_ls,
        channels,
        n_energy: nedos,
        data: site_data,
    });
    let mut components = Vec::new();
    if !ions.is_empty() {
        let mut start = 0;
        let names: Vec<&String> = groups.iter().map(|g| &g.0).collect();
        for (gi, (name, count)) in groups.iter().enumerate() {
            let members = &ions[start..start + count];
            start += count;
            let mut pdos = vec![vec![vec![0.0; nedos]; spins]; n_l];
            for ion in members {
                for (l, orb) in ion.iter().enumerate() {
                    for (s, ch) in orb.iter().enumerate() {
                        for (k, x) in ch.iter().enumerate() {
                            pdos[l][s][k] += x / *count as f64;
                        }
                    }
                }
            }
            // Drop the empty high-l channels (O f when Ce sets the width).
            while pdos.len() > 1 && pdos.last().is_some_and(|o| o.iter().flatten().all(|x| *x == 0.0)) {
                pdos.pop();
            }
            // Two groups of one element ("Ce Ce O"): number them.
            let label = if names.iter().filter(|n| **n == name).count() > 1 {
                let k = names[..=gi].iter().filter(|n| **n == name).count();
                format!("{name} #{k}")
            } else {
                name.clone()
            };
            components.push(DosComponent {
                label,
                element: name.clone(),
                concentration: 1.0,
                sites: *count,
                orbitals: (0..pdos.len()).map(l_name).collect(),
                pdos,
            });
        }
    }

    let mut dos = Dos {
        format: "VASP",
        system,
        energy,
        fermi_note: format!("{ef} eV"),
        efermi: Some(ef),
        on_path: false,
        spins,
        per: "cell",
        file_total: Some(file_total),
        integrated: Some(integrated),
        counts_reliable: true,
        rescaled: None,
        notes: Vec::new(),
        components,
        sites,
    };

    // The parts cannot add up to more than the whole: if they do, the total
    // was divided by NSW and nothing beside the file says so.
    let area = |v: &[f64]| dos.energy.windows(2).zip(v.windows(2)).map(|(e, v)| 0.5 * (v[0] + v[1]) * (e[1] - e[0])).sum::<f64>();
    let whole: f64 = (0..dos.spins).map(|s| area(&dos.total(s))).sum();
    let parts: f64 = dos.components.iter().map(|c| c.multiplicity() * (0..dos.spins).map(|s| area(&c.sum(s))).sum::<f64>()).sum();
    if whole > 0.0 && parts > 1.5 * whole {
        dos.counts_reliable = false;
        dos.notes.push(format!(
            "the projected DOS add up to {:.0} times the total: this is the DOSCAR of a relaxation, whose total VASP \
             divides by NSW. Put the run's OUTCAR, vasprun.xml or INCAR beside it and CView undoes that",
            parts / whole
        ));
        return Ok(dos);
    }

    // Tetrahedron DOS (ISMEAR = -5) can hold single-point spikes that the
    // running count leaves out; then the DOS does not integrate to it.
    let counted = dos.electrons();
    let integral: Vec<f64> = (0..dos.spins).map(|s| dos.integrate_to_fermi(&dos.total(s))).collect();
    let off = counted.iter().zip(&integral).any(|(n, i)| (n - i).abs() > 0.5f64.max(0.02 * n.abs()));
    if off {
        dos.counts_reliable = false;
        dos.notes.push(format!(
            "the total DOS integrates to {:.1} electrons below E_F but VASP's own running count in the \
             file is {:.1}: the DOS has spikes too narrow for its energy grid (common with ISMEAR = -5). \
             The cell totals reported are VASP's count{}",
            integral.iter().sum::<f64>(),
            counted.iter().sum::<f64>(),
            if dos.components.is_empty() {
                "."
            } else {
                "; the per-type counts come from integrating the projected DOS and can be off the same way."
            }
        ));
    }
    Ok(dos)
}

/// What the run's other files say about it.
#[derive(Default, Clone, Copy, Debug)]
struct RunInfo {
    nsw: Option<u32>,
    nelect: Option<f64>,
}

impl RunInfo {
    /// From the OUTCAR beside `doscar`, else the vasprun.xml; NSW last from
    /// the INCAR, which may have been edited since the run.
    fn beside(doscar: &Path) -> RunInfo {
        use std::io::BufRead;
        let mut info = RunInfo::default();
        let Some(dir) = doscar.parent() else { return info };
        for name in ["OUTCAR", "vasprun.xml"] {
            let Ok(f) = std::fs::File::open(dir.join(name)) else { continue };
            // Both print the two near the top.
            for l in std::io::BufReader::new(f).lines().take(50_000).map_while(Result::ok) {
                let t = l.trim_start();
                let value = |key: &str| -> Option<&str> {
                    let v = if t.starts_with('<') {
                        t.contains(&format!("name=\"{key}\"")).then(|| t.split('>').nth(1)?.split('<').next())?
                    } else {
                        t.strip_prefix(key)?.trim_start().strip_prefix('=')
                    };
                    v?.split_whitespace().next()
                };
                info.nsw = info.nsw.or_else(|| value("NSW")?.parse().ok());
                info.nelect = info.nelect.or_else(|| value("NELECT").and_then(fortran_float));
                if info.nsw.is_some() && info.nelect.is_some() {
                    return info;
                }
            }
        }
        if info.nsw.is_none() {
            let text = std::fs::read_to_string(dir.join("INCAR")).unwrap_or_default();
            info.nsw = text
                .lines()
                .flat_map(|l| l.split(['#', '!']).next().unwrap_or("").split(';'))
                .filter_map(|t| t.split_once('='))
                .find(|(k, _)| k.trim().eq_ignore_ascii_case("NSW"))
                .and_then(|(_, v)| v.split_whitespace().next()?.parse().ok());
        }
        info
    }
}

/// NSW, when the file's total has been divided by it. The file must say so
/// itself: its electrons below E_F are NELECT only after multiplying; with
/// NELECT unknown, its last running count (two states per band, so a whole
/// number when the energy window holds all bands) is whole only then.
fn nsw_divisor(raw: &Raw, run: &RunInfo) -> Option<u32> {
    let n = run.nsw.filter(|n| *n > 1)?;
    let f = n as f64;
    let spins = match raw.total.first()?.len() {
        3 => 1,
        5 => 2,
        _ => return None,
    };
    let count = |r: &Vec<f64>| -> f64 { r[1 + spins..].iter().sum() };
    let divided = match run.nelect {
        Some(ne) if ne > 0.0 => {
            // The grid points around E_F: an atom's count jumps there.
            let k = raw.total.partition_point(|r| r[0] <= raw.ef);
            let lo = k.checked_sub(1).map_or(0.0, |k| count(&raw.total[k]));
            let hi = raw.total.get(k).map_or(lo, count);
            lo * f < 1.1 * ne && hi * f > 0.9 * ne && hi < 0.9 * ne
        }
        _ => {
            let end = count(raw.total.last()?);
            let off = |x: f64| (x - x.round()).abs();
            // The file's four decimals, times NSW.
            end > 0.0 && off(end) > 1e-3 && off(end * f) < (1.5e-4 * f * spins as f64).min(0.1)
        }
    };
    divided.then_some(n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::orbital::Orbital;

    fn doscar(spin: bool, pdos_cols: usize, n_ions: usize) -> String {
        let mut s = format!(
            "{n_ions:4}{n_ions:4}   1   0\n  0.1E+02  0.1E-08  0.1E-08  0.1E-08  0.5E-15\n  1.0E-004\n  CAR \n unknown system\n"
        );
        let grid = "      5.0  -5.0    3      1.0  1.0\n";
        s.push_str(grid);
        for (k, e) in [-5.0, 1.0, 5.0].iter().enumerate() {
            let up = 1.0 + k as f64;
            if spin {
                s.push_str(&format!("{e:9.3} {up:.4E} {:.4E} 0.0E+00 0.0E+00\n", up / 2.0));
            } else {
                s.push_str(&format!("{e:9.3} {up:.4E} 0.0E+00\n"));
            }
        }
        for ion in 0..n_ions {
            s.push_str(grid);
            for e in [-5.0, 1.0, 5.0] {
                s.push_str(&format!("{e:9.3}"));
                for c in 0..pdos_cols {
                    s.push_str(&format!(" {:.4E}", 0.1 * (ion + 1) as f64 * if c % 2 == 0 { 1.0 } else { 0.5 }));
                }
                s.push('\n');
            }
        }
        s
    }

    #[test]
    fn integrals_use_the_exact_energy_grid() {
        // 0.0137 eV steps, printed to 0.001: 14, 13, 14, 14 … meV.
        let (n, emin, step) = (401usize, -4.0, 0.0137);
        let emax = emin + step * (n - 1) as f64;
        let mut s = String::from("   1   1   0   0\n 0.1E+02 1 1 1 1\n 1.0E-004\n  CAR \n Fe\n");
        s += &format!("{emax:.8} {emin:.8} {n} 0.50000000 1.0\n");
        // A narrow peak below E_F, whose integral feels each step.
        let g = |e: f64| (-((e + 1.0) / 0.02).powi(2)).exp();
        for k in 0..n {
            let e = emin + step * k as f64;
            s += &format!("{e:9.3} {:.4E} 0.0E+00\n", g(e)).replace("E-", "E-0");
        }
        let d = parse_str(&s, None, false).unwrap();
        assert!((d.energy[1] - d.energy[0] - step).abs() < 1e-7);
        let exact = 0.02 * std::f64::consts::PI.sqrt();
        assert!((d.integrate_to_fermi(&d.total(0)) / exact - 1.0).abs() < 1e-3);
        // Rows that do not follow the header keep their own energies.
        let d = parse_str(&s.replace(&format!("{emax:.8}"), "9.00000000"), None, false).unwrap();
        assert!((d.energy[1] - d.energy[0] - 0.014).abs() < 1e-9);
    }

    #[test]
    fn spin_polarized_lm_projected() {
        let groups = vec![("Ca".to_string(), 1), ("S".to_string(), 1)];
        let d = parse_str(&doscar(true, 18, 2), Some(&groups), false).unwrap();
        assert_eq!((d.spins, d.per, d.format), (2, "cell", "VASP"));
        assert_eq!(d.energy, vec![-6.0, 0.0, 4.0]);
        assert_eq!(d.total(0), vec![1.0, 2.0, 3.0]);
        let ca = &d.components[0];
        assert_eq!(ca.orbitals, vec!["s", "p", "d"]);
        // p = three lm columns of 0.1 (spin up).
        assert!((ca.pdos[1][0][0] - 0.3).abs() < 1e-12);
        assert!((ca.pdos[1][1][0] - 0.15).abs() < 1e-12);
        assert!((d.components[1].pdos[0][0][0] - 0.2).abs() < 1e-12);
        // Every atom and orbital on its own: S is atom 2, p_z its third column.
        let sites = d.sites.as_ref().unwrap();
        assert_eq!((sites.channels, sites.ls.len(), sites.name(1).as_str()), (2, 9, "S2"));
        assert!((sites.average(&[1], Some(Orbital::M(2)), 1)[0] - 0.1).abs() < 1e-6);
        assert!((sites.average(&[0, 1], Some(Orbital::L(1)), 0)[2] - 0.45).abs() < 1e-6);
        assert!((sites.average(&[0], None, 0)[0] - ca.sum(0)[0]).abs() < 1e-6);
    }

    #[test]
    fn f_columns_and_duplicate_species() {
        let groups = vec![("Ce".to_string(), 1), ("Ce".to_string(), 1), ("O".to_string(), 1)];
        let mut text = doscar(false, 16, 3);
        // Zero the f columns of the O ion (last block).
        let lines: Vec<String> = text.lines().map(String::from).collect();
        let n = lines.len();
        let fixed: Vec<String> = lines
            .into_iter()
            .enumerate()
            .map(|(i, l)| {
                if i + 3 >= n {
                    let mut t: Vec<String> = l.split_whitespace().map(String::from).collect();
                    for v in t.iter_mut().skip(10) {
                        *v = "0.0000E+00".into();
                    }
                    t.join(" ")
                } else {
                    l
                }
            })
            .collect();
        text = fixed.join("\n");
        let d = parse_str(&text, Some(&groups), false).unwrap();
        let labels: Vec<&str> = d.components.iter().map(|c| c.label.as_str()).collect();
        assert_eq!(labels, vec!["Ce #1", "Ce #2", "O"]);
        assert_eq!(d.components[0].orbitals.len(), 4);
        assert_eq!(d.components[2].orbitals, vec!["s", "p", "d"]);
        // Non-collinear reading of the same width: s p d f × 4.
        let d = parse_str(&text, Some(&groups), true).unwrap();
        assert_eq!(d.components[0].orbitals.len(), 4);
        // Its four columns per orbital are the total and the spin along x, y, z.
        let sites = d.sites.as_ref().unwrap();
        assert!(sites.has_spin_parts() && sites.ls == vec![0, 1, 2, 3]);
        assert!((sites.average(&[0], Some(Orbital::L(0)), 0)[0] - 0.1).abs() < 1e-6);
        assert!((sites.average(&[0], Some(Orbital::L(0)), 3)[0] - 0.05).abs() < 1e-6);
    }

    #[test]
    fn total_only_and_header_only() {
        let text = doscar(false, 0, 2).replace("   1   0\n", "   0   0\n");
        let text: String = text.lines().take(9).map(|l| format!("{l}\n")).collect();
        let d = parse_str(&text, None, false).unwrap();
        assert!(d.components.is_empty());
        assert_eq!(d.total(0), vec![1.0, 2.0, 3.0]);
        let head: String = text.lines().take(5).map(|l| format!("{l}\n")).collect();
        assert!(parse_str(&head, None, false).unwrap_err().to_string().contains("no DOS"));
    }

    #[test]
    fn species_lines() {
        let p = "x\n1.0\n1 0 0\n0 1 0\n0 0 1\n  Ce   Ce_3  O_s\n 1 7 16\nDirect\n";
        assert_eq!(
            species_groups(p).unwrap(),
            vec![("Ce".to_string(), 1), ("Ce".to_string(), 7), ("O".to_string(), 16)]
        );
        assert!(species_groups("x\n1.0\n1 0 0\n0 1 0\n0 0 1\n 1 7\nDirect\n").is_none());
    }

    /// Total 8 electrons at E_F and 24 in all, divided by NSW = 99.
    fn relaxed(dir: &Path) -> std::path::PathBuf {
        std::fs::create_dir_all(dir).unwrap();
        let mut s = String::from("   1   1   1   0\n 0.1E+02 1 1 1 1\n 1.0E-004\n  CAR \n Fe\n");
        let grid = "  5.0 -5.0    4   1.0  1.0\n";
        s += grid;
        for (e, d, n) in [(-5.0, 0.0, 0.0), (-1.0, 2.0, 4.0), (1.0, 2.0, 8.0), (5.0, 2.0, 24.0)] {
            s += &format!("{e} {:.4E} {:.4E}\n", d / 99.0, n / 99.0);
        }
        s += grid;
        for e in [-5.0, -1.0, 1.0, 5.0] {
            s += &format!("{e} 0.5E+00 0.0E+00 1.0E+00\n");
        }
        let p = dir.join("DOSCAR");
        std::fs::write(&p, s).unwrap();
        p
    }

    #[test]
    fn a_doscar_without_a_dos_says_why() {
        let dir = std::env::temp_dir().join(format!("cview_doscar_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("DOSCAR");
        let header = "   1   1   1   0\n  0.1E+02  0.2E-09  0.2E-09  0.2E-09  0.5E-15\n  1.0E-004\n  CAR \n unknown system\n";
        for (text, says) in [(header, "only its 5-line header"), ("", "empty")] {
            std::fs::write(&p, text).unwrap();
            let e = crate::io::load_dos(&p.to_string_lossy()).unwrap_err().to_string();
            assert!(e.contains(says), "{e}");
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_relaxations_total_is_divided_by_nsw() {
        let d = std::env::temp_dir().join(format!("cview_doscar_nsw_{}", std::process::id()));
        std::fs::remove_dir_all(&d).ok();
        let p = relaxed(&d);
        let path = p.to_str().unwrap();
        // Nothing beside it: left as written, and said so.
        let alone = parse(path).unwrap();
        assert!(alone.rescaled.is_none() && !alone.counts_reliable);
        assert!(alone.notes.iter().any(|n| n.contains("divides by NSW")), "{:?}", alone.notes);
        let ok = |what: &str| {
            let x = parse(path).unwrap();
            assert_eq!(x.rescaled, Some(99), "{what}");
            assert!((x.total(0)[2] - 2.0).abs() < 1e-2 && (x.electrons()[0] - 8.0).abs() < 1e-2, "{what}");
            // The projected DOS is not divided, so it is left alone.
            assert_eq!(x.components[0].pdos[2][0][0], 1.0);
        };
        std::fs::write(d.join("INCAR"), "IBRION = 2 ; NSW = 99 ! steps\n").unwrap();
        ok("INCAR");
        // The INCAR was edited later: the OUTCAR has the run's own value.
        std::fs::write(d.join("INCAR"), "NSW = 0\n").unwrap();
        std::fs::write(d.join("OUTCAR"), "   NSW    =     99    number of steps for IOM\n   NELECT =       8.0000    total number of electrons\n").unwrap();
        ok("OUTCAR");
        std::fs::remove_file(d.join("OUTCAR")).unwrap();
        std::fs::write(d.join("vasprun.xml"), "<modeling>\n  <i type=\"int\" name=\"NSW\">    99</i>\n   <i name=\"NELECT\">      8.00000000</i>\n").unwrap();
        ok("vasprun.xml");
        // A run whose total is whole is not touched, whatever NSW says.
        let raw = read_text(&doscar(false, 0, 1).replace("   1   0\n", "   0   0\n").replace("0.0000E+00", "8.0")).unwrap();
        assert!(nsw_divisor(&raw, &RunInfo { nsw: Some(0), nelect: None }).is_none());
        let whole = Raw { system: String::new(), ef: 0.0, total: vec![vec![-1.0, 1.0, 8.0], vec![1.0, 1.0, 24.0]], ions: Vec::new(), n_ions: 1 };
        assert!(nsw_divisor(&whole, &RunInfo { nsw: Some(99), nelect: Some(8.0) }).is_none());
        assert!(nsw_divisor(&whole, &RunInfo { nsw: Some(99), nelect: None }).is_none());
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn damaged_files_do_not_panic() {
        crate::io::damage::check("DOSCAR", doscar(true, 18, 2).as_bytes());
        crate::io::damage::check("DOSCAR", doscar(false, 9, 2).as_bytes());
    }
}
