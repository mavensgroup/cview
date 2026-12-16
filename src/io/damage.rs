// src/io/damage.rs
//
// For tests only: what the readers do with damaged files. A reader may give
// an error or whatever could be read, but it must never panic (in a GTK
// callback that ends CView) nor allocate what a damaged count asks for.

use super::*;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::PathBuf;

/// What a broken number is replaced by.
const NUMBERS: [&str; 9] = ["nan", "inf", "-1", "0", "1e308", "99999999999", "18446744073709551615", "x", ""];

/// A folder of its own for a test.
fn folder() -> PathBuf {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static N: AtomicUsize = AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!("cview_damage_{}_{}", std::process::id(), N.fetch_add(1, Ordering::Relaxed)));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Evenly spaced choice of at most `most` of 0..n.
fn some(n: usize, most: usize) -> Vec<usize> {
    let m = n.min(most);
    (0..m).map(|i| i * n / m).collect()
}

/// `whole` with one thing wrong in each copy, and what it is.
fn damaged(whole: &[u8], most: usize) -> Vec<(String, Vec<u8>)> {
    let mut out: Vec<(String, Vec<u8>)> =
        some(whole.len(), most).into_iter().map(|n| (format!("cut at byte {n}"), whole[..n].to_vec())).collect();
    let lines: Vec<&[u8]> = whole.split_inclusive(|b| *b == b'\n').collect();
    for n in some(lines.len(), most) {
        out.push((format!("line {} gone", n + 1), [lines[..n].concat(), lines[n + 1..].concat()].concat()));
        out.push((format!("line {} twice", n + 1), [lines[..=n].concat(), lines[n..].concat()].concat()));
    }
    // Numbers: every run of characters a number can have.
    let part = |b: u8| b.is_ascii_digit() || b"+-.eE".contains(&b);
    let mut numbers: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < whole.len() {
        let end = (i..whole.len()).find(|&j| !part(whole[j])).unwrap_or(whole.len());
        if whole[i..end].iter().any(u8::is_ascii_digit) {
            numbers.push((i, end));
        }
        i = end.max(i + 1);
    }
    for n in some(numbers.len(), most) {
        let (a, b) = numbers[n];
        let line = whole[..a].iter().filter(|c| **c == b'\n').count() + 1;
        let old = String::from_utf8_lossy(&whole[a..b]);
        for new in NUMBERS {
            out.push((format!("{new:?} for {old:?} on line {line}"), [&whole[..a], new.as_bytes(), &whole[b..]].concat()));
        }
    }
    out
}

/// Opens damaged copies of `content` under `name`, and fails naming the
/// damage that made a reader panic.
pub(crate) fn check(name: &str, content: &[u8]) {
    let dir = folder();
    let path = dir.join(name);
    std::fs::write(&path, content).unwrap();
    assert!(read(path.to_str().unwrap()), "{name}: no reader takes the undamaged sample");
    check_at(&path, 60, &open);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The same for a parser that takes text.
pub(crate) fn check_text(text: &str, read: impl Fn(&str)) {
    let dir = folder();
    let path = dir.join("text");
    std::fs::write(&path, text).unwrap();
    check_at(&path, 60, &|p| read(&String::from_utf8_lossy(&std::fs::read(p).unwrap())));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The same for a file in its place, with the files it needs around it. The
/// file is whole again afterwards.
pub(crate) fn check_at(path: &Path, most: usize, read: &dyn Fn(&str)) {
    let whole = std::fs::read(path).unwrap();
    let p = path.to_str().unwrap();
    let mut bad: Vec<String> = Vec::new();
    for (what, content) in std::iter::once(("whole".to_string(), whole.clone())).chain(damaged(&whole, most)) {
        std::fs::write(path, &content).unwrap();
        let t = std::time::Instant::now();
        if let Err(e) = catch_unwind(AssertUnwindSafe(|| read(p))) {
            bad.push(format!("{what}: {}", crate::utils::task::panic_message(e.as_ref())));
        }
        if t.elapsed().as_secs_f64() > 20.0 {
            bad.push(format!("{what}: took {:.0} s", t.elapsed().as_secs_f64()));
        }
    }
    std::fs::write(path, &whole).unwrap();
    assert!(bad.is_empty(), "{p}: {} damaged files made the reader panic or hang, e.g.\n{}", bad.len(), bad[..bad.len().min(12)].join("\n"));
}

/// What CView does with a structure as soon as it is shown or analysed.
fn use_structure(s: &Structure) {
    use crate::physics::analysis::{kpath, symmetry};
    use crate::physics::operations::{conversion, spacegroup_build};
    if s.atoms.len() > 300 {
        return;
    }
    let tolerance = symmetry::DEFAULT_TOLERANCE;
    let _ = symmetry::analyze(s, tolerance);
    let _ = kpath::calculate_kpath(s, tolerance);
    let _ = conversion::convert_structure(s, conversion::CellType::Primitive, tolerance);
    let _ = spacegroup_build::describe(s, tolerance);
}

/// Everything opening a file can lead to: the tests for its kind, and the
/// reader of each kind it passes for.
pub(crate) fn open(path: &str) {
    read(path);
}

/// The same, telling whether any reader could read the file.
fn read(path: &str) -> bool {
    let never = || false;
    let mut good = false;
    if let Ok(d) = load_document(path, FrameChoice::Last) {
        use_structure(&d.structure);
        good = true;
    }
    if volumetric::is_volumetric_file(path) || path.ends_with("CHGCAR") {
        good |= volumetric::parse(path).is_ok();
    }
    if is_dos_file(path) {
        good |= load_dos_cancellable(path, &never).is_ok();
    }
    if is_bands_file(path) || vasprun::sniff(path) {
        for fat in [None, Some(&vasprun_bands::Fat::default())] {
            good |= load_bands_cancellable(path, fat, &never).is_ok();
        }
    }
    if vasprun::sniff(path) {
        good |= vasprun_dos::parse(path).is_ok();
    }
    if sprkkr_bsf::sniff(path) {
        good |= sprkkr_bsf::parse(path).is_ok();
    }
    good
}

/// `CVIEW_DAMAGE_FILES=dir cargo test damaged_real_files`: the same for real
/// files, all those in `dir`. `1__POSCAR` is opened as `POSCAR`.
#[test]
fn damaged_real_files() {
    let Some(dir) = std::env::var_os("CVIEW_DAMAGE_FILES") else { return };
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir).unwrap().flatten().map(|e| e.path()).filter(|p| p.is_file()).collect();
    files.sort();
    let mut failed = Vec::new();
    for f in files {
        let full = f.file_name().unwrap().to_string_lossy().to_string();
        let name = full.split_once("__").map_or(full.as_str(), |(_, n)| n);
        let dir = folder();
        std::fs::copy(&f, dir.join(name)).unwrap();
        let t = std::time::Instant::now();
        if let Err(e) = catch_unwind(AssertUnwindSafe(|| check_at(&dir.join(name), 25, &open))) {
            failed.push(format!("{full}: {}", crate::utils::task::panic_message(e.as_ref())));
        }
        println!("{full} {:.1} s", t.elapsed().as_secs_f64());
        let _ = std::fs::remove_dir_all(&dir);
    }
    assert!(failed.is_empty(), "{}", failed.join("\n\n"));
}
