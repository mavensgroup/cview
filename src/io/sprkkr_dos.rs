// src/io/sprkkr_dos.rs
//
// SPR-KKR density of states (`<dataset>_DOS.dos`, written by TASK DOS):
//
//   KEYWORD   DOS
//   SYSTEM    GaMnNi2
//   NQ_eff             4
//   NT_eff             3
//   NE              1000
//   EFERMI       0.74818
//      IQ  NLQ
//       1    3            (one line per site: number of l channels)
//      IT       TXT_T      CONC  NAT IQAT
//       1 Ga               1.00000    1    1
//       3 Ni               1.00000    2    3    4
//   DOS-FMT:  OLD-SPRKKR
//   <record per energy>
//
// Each record is E (Ry), Im E, then for every type, spin channel 1 then 2,
// the DOS of each l (states/Ry per atom of the type), in Fortran E10.4
// fields, 8 to a line with 10-column indented continuation lines. Checked
// against xband's own plots of the same file; in the files we have, channel
// 1 is the majority spin. Channels are kept in file order.

use crate::model::dos::{Dos, DosComponent, RY_EV};
use crate::model::orbital::l_name;
use std::collections::HashMap;
use std::io;

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// True if `path` starts like an SPR-KKR DOS file.
pub fn sniff(path: &str) -> bool {
    use std::io::BufRead;
    let Ok(f) = std::fs::File::open(path) else { return false };
    let mut line = String::new();
    std::io::BufReader::new(f).read_line(&mut line).is_ok() && {
        let t: Vec<&str> = line.split_whitespace().collect();
        t.first() == Some(&"KEYWORD") && t.get(1) == Some(&"DOS")
    }
}

/// A Fortran real: `0.1234E-01`, `-.2000E+00`, `0.1234D-01`, or with a
/// three-digit exponent and no letter, `0.1234-100`.
pub(crate) fn fortran_float(s: &str) -> Option<f64> {
    let s = s.trim().replace(['D', 'd'], "E");
    if let Ok(v) = s.parse() {
        return Some(v);
    }
    if !s.contains('E') {
        let k = s.char_indices().skip(1).find(|(_, c)| *c == '+' || *c == '-')?.0;
        return format!("{}E{}", &s[..k], &s[k..]).parse().ok();
    }
    None
}

/// Element symbol at the start of a type name ("Ni", "Fe_1", "MN2").
fn element_of(label: &str) -> String {
    let mut chars = label.chars().filter(|c| c.is_ascii_alphabetic());
    let Some(first) = chars.next() else { return label.to_string() };
    let mut el = first.to_ascii_uppercase().to_string();
    if let Some(second) = label.chars().nth(1).filter(|c| c.is_ascii_alphabetic()) {
        el.push(second.to_ascii_lowercase());
    }
    el
}

pub fn parse(path: &str) -> io::Result<Dos> {
    parse_str(&std::fs::read_to_string(path)?)
}

pub fn parse_str(text: &str) -> io::Result<Dos> {
    let mut lines = text.lines();
    let mut kv: HashMap<String, String> = HashMap::new();
    let mut nlq: Vec<usize> = Vec::new();
    // (label, concentration, sites, first site)
    let mut types: Vec<(String, f64, usize, usize)> = Vec::new();
    let mut table = "";
    let mut fmt = None;

    for line in lines.by_ref() {
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.is_empty() {
            continue;
        }
        if t[0] == "DOS-FMT:" {
            fmt = Some(t.get(1).copied().unwrap_or("").to_string());
            break;
        }
        match t.as_slice() {
            ["IQ", "NLQ", ..] => table = "sites",
            ["IT", "TXT_T", ..] => table = "types",
            [n, l, ..] if table == "sites" && n.parse::<usize>().is_ok() => {
                // l < NLQ: never more than a few.
                nlq.push(l.parse().ok().filter(|l| *l <= 20).ok_or_else(|| bad(format!("bad NLQ line '{}'", line.trim())))?);
            }
            [it, label, conc, nat, iq, ..] if table == "types" && it.parse::<usize>().is_ok() => {
                let conc: f64 = conc.parse().map_err(|_| bad(format!("bad CONC in '{}'", line.trim())))?;
                let nat: usize = nat.parse().map_err(|_| bad(format!("bad NAT in '{}'", line.trim())))?;
                let iq: usize = iq.parse().map_err(|_| bad(format!("bad IQAT in '{}'", line.trim())))?;
                types.push((label.to_string(), conc, nat, iq));
            }
            [key, rest @ ..] => {
                table = "";
                kv.insert(key.to_string(), rest.join(" "));
            }
            [] => {}
        }
    }
    let fmt = fmt.ok_or_else(|| bad("no DOS-FMT line: not an SPR-KKR DOS file"))?;
    if fmt != "OLD-SPRKKR" {
        return Err(bad(format!("DOS-FMT {fmt} is not supported yet (only OLD-SPRKKR)")));
    }
    let get = |k: &str| kv.get(k).ok_or_else(|| bad(format!("{k} missing from the header")));
    let ne: usize = get("NE")?.parse().map_err(|_| bad("bad NE"))?;
    let ef: f64 = get("EFERMI")?.parse().map_err(|_| bad("bad EFERMI"))?;
    if types.is_empty() {
        return Err(bad("no atom types (IT TXT_T CONC NAT IQAT table) in the header"));
    }
    let n_l: Vec<usize> = types
        .iter()
        .map(|t| nlq.get(t.3.saturating_sub(1)).copied().unwrap_or(3))
        .collect();
    let per_record = 2 + 2 * n_l.iter().sum::<usize>();

    // All fields in order: 10-column fields, a continuation line indented
    // by 10 blanks. Whitespace-separated numbers are read as such.
    let mut vals: Vec<f64> = Vec::with_capacity(super::reserve_for(super::checked_size(&[ne, per_record])?));
    for line in lines {
        let body = line.strip_prefix("          ").unwrap_or(line).trim_end();
        if body.trim().is_empty() {
            continue;
        }
        if body.trim().contains(char::is_whitespace) {
            for tok in body.split_whitespace() {
                vals.push(fortran_float(tok).ok_or_else(|| bad(format!("bad number '{tok}'")))?);
            }
        } else {
            let b = body.as_bytes();
            for chunk in b.chunks(10) {
                let s = std::str::from_utf8(chunk).map_err(|_| bad("non-ASCII data"))?;
                vals.push(fortran_float(s).ok_or_else(|| bad(format!("bad number '{s}'")))?);
            }
        }
    }
    if vals.len() != ne * per_record {
        return Err(bad(format!(
            "expected {ne} energies × {per_record} numbers, found {} numbers",
            vals.len()
        )));
    }

    let mut components: Vec<DosComponent> = types
        .iter()
        .zip(&n_l)
        .map(|((label, conc, nat, _), &nl)| DosComponent {
            label: label.clone(),
            element: element_of(label),
            concentration: *conc,
            sites: *nat,
            orbitals: (0..nl).map(l_name).collect(),
            pdos: vec![vec![Vec::with_capacity(ne), Vec::with_capacity(ne)]; nl],
        })
        .collect();
    let mut energy = Vec::with_capacity(ne);
    for rec in vals.chunks(per_record) {
        energy.push((rec[0] - ef) * RY_EV);
        let mut k = 2;
        for c in components.iter_mut() {
            for spin in 0..2 {
                for l in 0..c.orbitals.len() {
                    c.pdos[l][spin].push(rec[k] / RY_EV);
                    k += 1;
                }
            }
        }
    }

    let dos = Dos {
        format: "SPR-KKR",
        system: kv.get("SYSTEM").cloned().unwrap_or_default(),
        energy,
        fermi_note: format!("{ef} Ry"),
        efermi: Some(ef * RY_EV),
        on_path: false,
        spins: 2,
        per: "formula unit",
        file_total: None,
        integrated: None,
        counts_reliable: true,
        rescaled: None,
        notes: Vec::new(),
        components,
        // The file has atom types only.
        sites: None,
    };
    Ok(dos)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two types (Fe on one site, Ni on two), s/p/d, two energies; the
    /// layout of SPR-KKR's OLD-SPRKKR output.
    const SAMPLE: &str = "\
KEYWORD   DOS
TITLE     test
SYSTEM    FeNi2
NQ_eff             3
NT_eff             2

NE                 2
IREL               3
EFERMI       0.50000
INFO      SPR-KKR-ASA  834

   IQ  NLQ
    1    3
    2    3
    3    3
   IT       TXT_T      CONC  NAT IQAT
    1 Fe               1.00000    1    1
    2 Ni               0.50000    2    2    3
DOS-FMT:  OLD-SPRKKR
0.4000E+000.1000E-010.1000E+010.2000E+010.3000E+010.4000E+010.5000E+010.6000E+01
          0.1000E+000.1000E+000.1000E+000.1000E+000.1000E+000.1000E+00
0.6000E+000.1000E-010.1000E+010.2000E+010.3000E+010.4000E+010.5000E+010.6000E+01
          0.1000E+000.1000E+000.1000E+000.1000E+000.1000E+000.1234-100
";

    #[test]
    fn reads_the_old_sprkkr_layout() {
        let d = parse_str(SAMPLE).unwrap();
        assert_eq!(d.system, "FeNi2");
        assert_eq!(d.components.len(), 2);
        let fe = &d.components[0];
        assert_eq!(fe.orbitals, vec!["s", "p", "d"]);
        assert_eq!((fe.sites, d.components[1].sites), (1, 2));
        assert!((d.components[1].multiplicity() - 1.0).abs() < 1e-12);
        // Energies in eV from E_F.
        assert!((d.energy[0] + 0.1 * RY_EV).abs() < 1e-9);
        // File order kept: channel 1 is (1, 2, 3), channel 2 (4, 5, 6).
        assert!((fe.pdos[2][0][0] - 3.0 / RY_EV).abs() < 1e-12);
        assert!((fe.pdos[0][1][0] - 4.0 / RY_EV).abs() < 1e-12);
        // Ni d, file channel 2 at the second energy: written without an E.
        assert!(d.components[1].pdos[2][1][1].abs() < 1e-90);
    }

    #[test]
    fn wrong_count_and_unknown_format_are_errors() {
        let short = SAMPLE.replace("NE                 2", "NE                 3");
        assert!(parse_str(&short).is_err());
        let other = SAMPLE.replace("OLD-SPRKKR", "NEW-THING");
        assert!(parse_str(&other).unwrap_err().to_string().contains("NEW-THING"));
    }

    #[test]
    fn fortran_numbers() {
        assert_eq!(fortran_float("-.2000E+00"), Some(-0.2));
        assert_eq!(fortran_float("0.5D+01"), Some(5.0));
        assert!((fortran_float("0.1234-100").unwrap() - 0.1234e-100).abs() < 1e-110);
        assert_eq!(element_of("Ni_2"), "Ni");
        assert_eq!(element_of("MN"), "Mn");
    }

    #[test]
    fn damaged_files_do_not_panic() {
        crate::io::damage::check("a.dos", SAMPLE.as_bytes());
    }
}
