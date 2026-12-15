// src/io/vasprun_dos.rs
//
// The density of states in a VASP `vasprun.xml`, for runs that left no
// DOSCAR (or whose DOSCAR was deleted to save space). Layout:
//
//   <incar>/<parameters>   ISPIN, LNONCOLLINEAR, LSORBIT, ICHARG, NELECT, SYSTEM
//   <kpoints> <generation param="listgenerated">   (line mode: a band path)
//   <atominfo> <array name="atoms"> <rc><c>Ti</c><c>1</c></rc> …
//   <calculation> … <eigenvalues> …
//     <dos>
//       <i name="efermi"> E_F </i>
//       <total> <set comment="spin s"> <r> E DOS integrated </r> …
//       <partial> <set comment="ion i"> <set comment="spin s">
//                 <r> E s py pz px dxy … </r> …
//     </dos>
//     <projected> …   (projected eigenvalues: most of a LORBIT file)
//
// The file is read line by line and reading stops at </dos>: a band run's
// vasprun runs to hundreds of MB, nearly all of it the <projected> block
// after the DOS, which is never read. The DOS is rewritten in DOSCAR's
// column layout and assembled by `doscar::assemble`, so both files give the
// same `Dos`. Species come from the file itself (no POSCAR needed).

use crate::io::doscar::{self, Raw};
use crate::io::sprkkr_dos::fortran_float;
use crate::model::dos::Dos;
use std::io::{self, BufRead};
use std::path::Path;

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// The text of a one-line element: `<i name="ISPIN"> 2</i>` → "2".
fn inner(line: &str) -> Option<&str> {
    let start = line.find('>')? + 1;
    let end = line.rfind("</")?;
    (end >= start).then(|| line[start..end].trim())
}

/// The number in `comment="spin 2"` / `comment="ion 14"`.
fn set_index(line: &str, what: &str) -> Option<usize> {
    let key = format!("comment=\"{what} ");
    let rest = &line[line.find(&key)? + key.len()..];
    rest[..rest.find('"')?].trim().parse().ok()
}

/// A `<r> … </r>` row of numbers.
fn row(line: &str) -> Option<Vec<f64>> {
    let t = line.trim().strip_prefix("<r>")?.strip_suffix("</r>")?;
    t.split_whitespace().map(fortran_float).collect()
}

#[derive(Default)]
struct Read {
    system: String,
    noncollinear: bool,
    icharg: Option<i64>,
    nelect: Option<f64>,
    line_mode: bool,
    /// (element, atom type) per ion.
    atoms: Vec<(String, usize)>,
    efermi: Option<f64>,
    /// Per spin set: rows of E, DOS, integrated.
    total: Vec<Vec<Vec<f64>>>,
    /// Per ion, per spin set: rows of E and the orbitals.
    partial: Vec<Vec<Vec<Vec<f64>>>>,
}

/// Read up to the end of the first `<dos>` block. `cancelled` is polled
/// every few thousand lines (a vasprun without a DOS is read to its end).
fn read(r: impl BufRead, cancelled: &dyn Fn() -> bool) -> io::Result<Option<Read>> {
    #[derive(PartialEq)]
    enum At {
        Head,
        Atoms,
        Dos,
        Total,
        Partial,
    }
    let mut out = Read::default();
    let mut at = At::Head;
    let mut spin = 0usize;
    let mut ion = 0usize;
    let mut found = false;
    // VASP 6 with a KPOINTS_OPT writes that path's k-points, eigenvalues,
    // projections and DOS before the run's own: pass over them.
    let mut in_opt = false;
    for (n, line) in r.lines().enumerate() {
        if n % 4096 == 0 && cancelled() {
            return Ok(None);
        }
        let line = line?;
        let t = line.trim_start();
        match at {
            At::Head if in_opt => {
                in_opt = !["</dos>", "</eigenvalues_kpoints_opt", "</projected_kpoints_opt"].iter().any(|e| t.starts_with(e));
            }
            At::Head => {
                if t.starts_with("<dos comment=\"kpoints_opt\"")
                    || t.starts_with("<eigenvalues_kpoints_opt")
                    || t.starts_with("<projected_kpoints_opt")
                {
                    in_opt = true;
                } else if t.starts_with("<i ") {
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
                    }
                } else if t.starts_with("<generation") {
                    out.line_mode = t.contains("listgenerated");
                } else if t.starts_with("<array name=\"atoms\"") {
                    at = At::Atoms;
                } else if t.starts_with("<dos") {
                    at = At::Dos;
                    found = true;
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
            At::Dos => {
                if t.starts_with("<i ") && t.contains("name=\"efermi\"") {
                    out.efermi = inner(t).and_then(fortran_float);
                } else if t.starts_with("<total>") {
                    at = At::Total;
                } else if t.starts_with("<partial>") {
                    at = At::Partial;
                } else if t.starts_with("</dos>") {
                    break;
                }
            }
            At::Total => {
                if let Some(s) = set_index(t, "spin") {
                    spin = s.max(1) - 1;
                    while out.total.len() <= spin {
                        out.total.push(Vec::new());
                    }
                } else if let Some(r) = row(t) {
                    if let Some(set) = out.total.get_mut(spin) {
                        set.push(r);
                    }
                } else if t.starts_with("</total>") {
                    at = At::Dos;
                }
            }
            At::Partial => {
                if let Some(i) = set_index(t, "ion") {
                    ion = i.max(1) - 1;
                    while out.partial.len() <= ion {
                        out.partial.push(Vec::new());
                    }
                } else if let Some(s) = set_index(t, "spin") {
                    spin = s.max(1) - 1;
                    if let Some(sets) = out.partial.get_mut(ion) {
                        while sets.len() <= spin {
                            sets.push(Vec::new());
                        }
                    }
                } else if let Some(r) = row(t) {
                    if let Some(set) = out.partial.get_mut(ion).and_then(|s| s.get_mut(spin)) {
                        set.push(r);
                    }
                } else if t.starts_with("</partial>") {
                    at = At::Dos;
                }
            }
        }
    }
    Ok(found.then_some(out))
}

/// The ions grouped as VASP lists them: consecutive atoms of one type.
fn species_groups(atoms: &[(String, usize)]) -> Vec<(String, usize)> {
    let mut groups: Vec<(String, usize, usize)> = Vec::new();
    for (el, ty) in atoms {
        match groups.last_mut() {
            Some(g) if g.2 == *ty && g.0 == *el => g.1 += 1,
            _ => groups.push((el.clone(), 1, *ty)),
        }
    }
    // "Fe_pv" or "Fe/abc" (POTCAR names) → "Fe".
    groups.into_iter().map(|(el, n, _)| (el.split(['_', '/']).next().unwrap_or(&el).to_string(), n)).collect()
}

/// The DOS from a read vasprun, in DOSCAR's layout, then assembled.
fn to_dos(v: Read) -> io::Result<Dos> {
    let ef = v.efermi.ok_or_else(|| bad("the <dos> block has no efermi"))?;
    // Non-collinear runs write the total once; DOS per spin otherwise.
    let total_sets: Vec<&Vec<Vec<f64>>> = if v.noncollinear { v.total.iter().take(1).collect() } else { v.total.iter().collect() };
    let nedos = total_sets.first().map_or(0, |s| s.len());
    if nedos == 0 || total_sets.iter().any(|s| s.len() != nedos) {
        return Err(bad("the <dos> block has no total DOS, or spins of different lengths (did the run stop while writing it?)"));
    }
    let spins = total_sets.len();
    if spins > 2 {
        return Err(bad(format!("{spins} spin sets in the total DOS of a collinear run")));
    }
    let total: Vec<Vec<f64>> = (0..nedos)
        .map(|k| {
            let mut r = vec![total_sets[0][k][0]];
            r.extend(total_sets.iter().map(|s| s[k].get(1).copied().unwrap_or(0.0)));
            r.extend(total_sets.iter().map(|s| s[k].get(2).copied().unwrap_or(0.0)));
            r
        })
        .collect();
    // Per ion: E, then orbital-major columns with the spin sets inside
    // (o1↑ o1↓ o2↑ …; non-collinear o1 o1x o1y o1z o2 …), as in a DOSCAR.
    let mut ions = Vec::with_capacity(v.partial.len());
    for (i, sets) in v.partial.iter().enumerate() {
        if sets.is_empty() || sets.iter().any(|s| s.len() != nedos) {
            return Err(bad(format!("the projected DOS of ion {} is incomplete", i + 1)));
        }
        let n_orb = sets[0][0].len() - 1;
        ions.push(
            (0..nedos)
                .map(|k| {
                    let mut r = vec![sets[0][k][0]];
                    for o in 0..n_orb {
                        r.extend(sets.iter().map(|s| s[k].get(1 + o).copied().unwrap_or(0.0)));
                    }
                    r
                })
                .collect::<Vec<Vec<f64>>>(),
        );
    }
    let groups = species_groups(&v.atoms);
    let n_ions = if ions.is_empty() { v.atoms.len() } else { ions.len() };
    let species = (groups.iter().map(|g| g.1).sum::<usize>() == n_ions).then_some(groups.as_slice());
    let system = if v.system == "unknown system" { String::new() } else { v.system.clone() };
    let mut dos = doscar::assemble(Raw { system, ef, total, ions, n_ions }, species, v.noncollinear)?;
    dos.format = "VASP vasprun.xml";

    if let Some(nelect) = v.nelect {
        let n: f64 = dos.electrons().iter().sum();
        if (n - nelect).abs() > 0.5f64.max(0.02 * nelect) {
            dos.counts_reliable = false;
            dos.notes.push(format!(
                "the DOS holds {n:.2} electrons below E_F but the run has NELECT = {nelect}: it does not cover the valence band"
            ));
        }
    }
    if v.line_mode {
        dos.notes.push(
            "the k-points are a band path (line mode), not a sampling of the Brillouin zone: this DOS sums the \
             path's k-points and is not the crystal's DOS (shown as written)"
                .into(),
        );
    }
    if v.icharg.is_some_and(|c| c >= 10) {
        dos.notes.push(format!(
            "non-self-consistent run (ICHARG = {}): VASP finds E_F = {ef} eV from this run's own k-points, which \
             can differ from the self-consistent run's E_F; energies are measured from it as written",
            v.icharg.unwrap_or(11)
        ));
    }
    Ok(dos)
}

/// Read the DOS of a vasprun.xml; `cancelled` stops the read (None).
pub fn parse_cancellable(path: &str, cancelled: &dyn Fn() -> bool) -> io::Result<Option<Dos>> {
    let f = std::fs::File::open(path)?;
    let Some(v) = read(io::BufReader::with_capacity(1 << 20, f), cancelled)? else {
        if cancelled() {
            return Ok(None);
        }
        return Err(bad(
            "this vasprun.xml has no density of states (no <dos> block: the run stopped early, or it is a \
             relaxation that wrote none)",
        ));
    };
    let mut dos = to_dos(v)?;
    if dos.system.is_empty() {
        let p = Path::new(path);
        dos.system = p.parent().and_then(|d| d.file_name()).map(|d| d.to_string_lossy().to_string()).unwrap_or_default();
    }
    Ok(Some(dos))
}

pub fn parse(path: &str) -> io::Result<Dos> {
    parse_cancellable(path, &|| false).map(|d| d.expect("not cancelled"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A spin-polarised, LORBIT = 11 band run: 2 Ti + 1 S, three energies.
    fn sample(ncl: bool) -> String {
        let mut s = String::from(
            "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>\n<modeling>\n <incar>\n  <i type=\"string\" name=\"SYSTEM\">TiS2 test</i>\n",
        );
        s.push_str(&format!(
            "  <i type=\"int\" name=\"ICHARG\">    11</i>\n </incar>\n <kpoints>\n  <generation param=\"listgenerated\">\n  </generation>\n </kpoints>\n\
             <parameters>\n   <i name=\"NELECT\">     10.00000000</i>\n   <i type=\"logical\" name=\"LNONCOLLINEAR\"> {}  </i>\n </parameters>\n",
            if ncl { "T" } else { "F" }
        ));
        s.push_str(" <atominfo>\n  <array name=\"atoms\" >\n   <set>\n    <rc><c>Ti</c><c>   1</c></rc>\n    <rc><c>Ti</c><c>   1</c></rc>\n    <rc><c>S </c><c>   2</c></rc>\n   </set>\n  </array>\n </atominfo>\n");
        s.push_str(" <calculation>\n  <eigenvalues>\n   <r>   -1.0 1.0 </r>\n  </eigenvalues>\n  <dos>\n   <i name=\"efermi\">      1.00000000 </i>\n   <total>\n    <array>\n     <set>\n");
        let spins = if ncl { 1 } else { 2 };
        for sp in 1..=spins {
            s.push_str(&format!("      <set comment=\"spin {sp}\">\n"));
            for (k, e) in [-4.0, 1.0, 6.0].iter().enumerate() {
                let n = 5.0 * k as f64 / sp as f64;
                s.push_str(&format!("       <r>   {e:.4}   {:.4}   {n:.4} </r>\n", 1.0 + k as f64));
            }
            s.push_str("      </set>\n");
        }
        s.push_str("     </set>\n    </array>\n   </total>\n   <partial>\n    <array>\n     <set>\n");
        let psets = if ncl { 4 } else { 2 };
        for ion in 1..=3 {
            s.push_str(&format!("      <set comment=\"ion {ion}\">\n"));
            for sp in 1..=psets {
                s.push_str(&format!("       <set comment=\"spin {sp}\">\n"));
                for e in [-4.0, 1.0, 6.0] {
                    // s = ion, the three p = 0.1·spin, the five d = 1.
                    s.push_str(&format!("        <r> {e:.4} {:.4} 0.1 0.1 0.1 1 1 1 1 1 </r>\n", ion as f64).replace(" 0.1 0.1 0.1 ", &format!(" {0} {0} {0} ", 0.1 * sp as f64)));
                }
                s.push_str("       </set>\n");
            }
            s.push_str("      </set>\n");
        }
        s.push_str("     </set>\n    </array>\n   </partial>\n  </dos>\n  <projected>\n   <r> never read </r>\n");
        s
    }

    #[test]
    fn reads_the_dos_block_and_stops_there() {
        let v = read(io::Cursor::new(sample(false)), &|| false).unwrap().unwrap();
        assert_eq!(v.atoms.len(), 3);
        assert!(v.line_mode && v.icharg == Some(11) && !v.noncollinear);
        let d = to_dos(v).unwrap();
        assert_eq!(d.spins, 2);
        assert_eq!(d.energy, vec![-5.0, 0.0, 5.0]);
        assert_eq!(d.components.len(), 2);
        let ti = &d.components[0];
        assert_eq!((ti.label.as_str(), ti.sites), ("Ti", 2));
        assert_eq!(ti.orbitals, vec!["s", "p", "d"]);
        // s averaged over the two Ti (1 and 2); p summed over px py pz per spin.
        assert!((ti.pdos[0][0][1] - 1.5).abs() < 1e-12);
        assert!((ti.pdos[1][0][1] - 0.3).abs() < 1e-12 && (ti.pdos[1][1][1] - 0.6).abs() < 1e-12);
        assert!((ti.pdos[2][1][0] - 5.0).abs() < 1e-12);
        assert_eq!(d.components[1].label, "S");
        // Totals and the running count come from the file, per spin.
        assert_eq!(d.file_total.as_ref().unwrap()[1], vec![1.0, 2.0, 3.0]);
        assert_eq!(d.integrated.as_ref().unwrap()[1][1], 2.5);
        assert_eq!(d.system, "TiS2 test");
        assert!(d.notes.iter().any(|n| n.contains("band path")));
        assert!(d.notes.iter().any(|n| n.contains("ICHARG = 11")));
    }

    #[test]
    fn noncollinear_takes_the_total_of_the_four_parts() {
        let d = to_dos(read(io::Cursor::new(sample(true)), &|| false).unwrap().unwrap()).unwrap();
        assert_eq!(d.spins, 1);
        // p: the first of the four parts (0.1 each of px py pz).
        assert!((d.components[0].pdos[1][0][0] - 0.3).abs() < 1e-12);
        // The other three are kept as the spin along x, y, z.
        let sites = d.sites.as_ref().unwrap();
        assert!(sites.has_spin_parts());
        assert!((sites.average(&[0], Some(crate::model::orbital::Orbital::L(1)), 3)[0] - 1.2).abs() < 1e-6);
    }

    /// VASP 6: the KPOINTS_OPT path's DOS comes first and is not the crystal's.
    #[test]
    fn the_kpoints_opt_dos_is_passed_over() {
        let opt = "  <dos comment=\"kpoints_opt\">\n   <i name=\"efermi\">  9.0 </i>\n   <total>\n    <set comment=\"spin 1\">\n     <r> 0 7 7 </r>\n    </set>\n   </total>\n  </dos>\n\
                   <eigenvalues_kpoints_opt comment=\"kpoints_opt\">\n   <kpoints>\n    <generation param=\"listgenerated\">\n    </generation>\n   </kpoints>\n  </eigenvalues_kpoints_opt>\n";
        let text = sample(false).replace("param=\"listgenerated\"", "param=\"Gamma\"").replace("  <eigenvalues>\n", &format!("{opt}  <eigenvalues>\n"));
        let v = read(io::Cursor::new(text), &|| false).unwrap().unwrap();
        assert!(v.efermi == Some(1.0) && v.total.len() == 2 && !v.line_mode);
    }

    #[test]
    fn no_dos_block_and_cancel() {
        let text = "<modeling>\n <calculation>\n  <eigenvalues>\n  </eigenvalues>\n </calculation>\n</modeling>\n";
        assert!(read(io::Cursor::new(text), &|| false).unwrap().is_none());
        assert!(read(io::Cursor::new(sample(false)), &|| true).unwrap().is_none());
    }
}
