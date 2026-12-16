# Bug-fix plan: reading structures, symmetry tolerance, k-path, crashes

Written 2026-12-16 from the full review. All of this should land before the next `v*` tag.

Every bug marked **reproduced** was run through CView's own library (and the app
itself where it says so) with the Quantum ESPRESSO work included. Line numbers
are from that state.

**State:** all fourteen bugs were confirmed on the old code and are fixed on
`fix/structure-input`. The tests are `tests/structure_input.rs`,
`tests/kpath_cells.rs`, `tests/no_atoms_left.rs` and the
`damaged_files_do_not_panic` test of each reader. See *Finished when* for what
is left.

## Before starting

- [x] QE work committed and `feat/dft-postprocess` merged into `main` (local).
- [x] `git switch -c fix/structure-input` from `main`.
- [x] Baseline: `cargo test` passes (389 tests); `cargo clippy` stops on one false
      alarm (3.6).

## Overview

| # | Bug | Effect | Severity |
|---|---|---|---|
| 3.1 | KPOINTS export is in a different basis from CView's primitive cell | Wrong band structure, no warning | **Critical** |
| 1.1 | POSCAR negative scale factor multiplied in | Lattice 40 times too large | **Critical** |
| 1.2 | CIF duplicate test uses a fractional tolerance | Extra atoms | **Critical** |
| 1.3 | CIF with several `data_` blocks | Crystals merged | **Critical** |
| 1.4 | CIF with a space-group symbol but no operations | Missing or extra atoms | **Critical** |
| 1.5 | R centring added to rhombohedral axes | Three times the atoms | **Critical** |
| 1.6 | CIF rows read line by line | 0 atoms, phantom atoms, wrong positions | High |
| 2.1 | Fixed symmetry tolerance of 1e-4 Å | Wrong space group | High |
| 3.2 | Face-centred orthorhombic axes not sorted | k-points outside the zone | High |
| 3.3 | C-centred monoclinic cell not reduced | k-points outside the zone | High |
| 3.4 | Symmetry or Band Path on an empty structure | App aborts | High |
| 3.5 | Atom count trusted before reading | App aborts | High |
| 1.7 | POSCAR: more counts than species | File does not open, no message | Medium |
| 3.6 | No tests or clippy in CI | Regressions unnoticed | Medium |

3.1, 1.1 and 1.5 were found while preparing this file and are not in the review.

Suggested order: 3.4 and 3.5 (small), 3.6 (so the rest is guarded), 1.1 and 1.7,
1.2 to 1.6 together (one reader rewrite), 2.1, then 3.1 to 3.3 together.

---

# Step 1: Reading structures

## 1.1 POSCAR: negative scale factor. Reproduced

**Where:** `src/io/poscar.rs:46` (`val * scale`); the same in
`src/io/chgcar.rs:155-157`.

**Cause:** in VASP a negative scale factor is the cell volume in Å³. CView
multiplies by it.

```
Si
-40.0
0 2.7 2.7
2.7 0 2.7
2.7 2.7 0
Si
2
Direct
0 0 0
0.25 0.25 0.25
```

**Now:** lattice vectors of components -108 Å. The space group still comes out as
227, so nothing looks wrong. **Expected:** volume 40 Å³ (factor 1.0053).

**Fix:** if `scale < 0`, use `(|scale| / |det(lattice)|).cbrt()`. Refuse 0. Share
one function between the two readers. Cartesian positions take the same factor.

**Also here, lower priority:**
- Three scale factors on the line are refused ("Invalid scaling factor").
- A species such as `Si_sv/1a2b3c` is kept whole as the element name (reproduced),
  so it has no element data. Cut at `_` or `/`. Newer VASP versions write a
  POTCAR hash this way as far as I recall; check a real CONTCAR first.

**Tests:** negative scale gives volume 40; the same for a CHGCAR header; Cartesian
positions with a negative scale.

## 1.2 CIF: duplicate atoms after symmetry expansion. Reproduced

**Where:** `src/io/cif.rs:290` (`let epsilon = 1e-3`), used at 327-329. Already
described in `audit_results/FINDINGS.md` §4.1, never applied.

**Cause:** images are compared per axis in fractional units, so the tolerance
depends on cell size, and 0.001 is exactly the rounding step of 3-digit
coordinates: 0.333 and its image 0.334 count as two atoms.

**Input:** wurtzite ZnO (P6₃mc, a = 3.2495, c = 5.2069, all 12 operations), Zn at
(1/3, 2/3, 0), O at (1/3, 2/3, 0.3821), written with different rounding:

| Written as | Atoms | Space group at 1e-4 | Correct |
|---|---|---|---|
| 0.333 / 0.667 | **12** | 186 | 4 atoms, 186 |
| 0.3333 / 0.6667 | 4 | **36** | 4 atoms, 186 |
| 0.33333 / 0.66667 | 4 | 186 | 4 atoms, 186 |

**Fix:**
1. Build the lattice before the expansion loop and compare real minimum-image
   distances, about 0.05 Å.
2. Replace each atom by the mean of its coincident images (unwrapped to the same
   cell). This puts 0.3333 exactly on 1/3, so row 2 is right at any tolerance.
3. Keep the existing rule that different elements on one site are both kept.

**Watch for:** split sites of the same element closer than 0.05 Å would merge.
Log the merged count when occupancies are below 1.

**Tests:** the three rows above; export and reload keeps the atom count (COD
`3000042` went 46 → 44, 194 → 6); split sites survive.

## 1.3 CIF: several data blocks become one structure. Reproduced

**Where:** `src/io/cif.rs`, the `data_` branch. It only closes the loop; atoms,
cell and operations carry over to the next block.

**Now:** a block with CsCl followed by one with NaCl gives Cs1 Na1 Cl2 in the
last cell.

**Fix:** parse each block separately. Open the first block that has a cell and
atom sites, and write a log line naming it and the ones skipped. Opening every
block in its own tab can come later.

**Tests:** two structures give the first one; a first block holding only
publication text is skipped.

## 1.4 CIF: space-group symbol without operations. Reproduced

**Where:** `src/io/cif.rs:269-286`. With no operation loop only the identity is
used, then centring is added from the first letter of the symbol. No warning.

| Input | Now | Correct |
|---|---|---|
| `F d -3 m :1`, Si at 0,0,0 | **4 atoms, Fm-3m** | 8 atoms, Fd-3m |
| `~/Cu50Zn50.cif`: `I-43m`, 26 atoms listed, rhombohedral cell | **52 atoms** | 26 atoms |
| `F m -3 m`, Na and Cl | 8 atoms | 8 atoms (right by luck) |

**Fix:** the operations are already in the code:
`spacegroup_build::operations(hall_number)`.
1. Find the setting from, in order: the Hall symbol, the H-M symbol with its
   setting (`:1`, `:2`, `:H`, `:R`), the space-group number.
2. Check that the cell fits the setting (`spacegroup_build::param_rules`). If it
   doesn't, as in `Cu50Zn50.cif`, add nothing, read the list as P1 and warn.
3. If the symbol allows two origins and doesn't say which, use the standard
   setting and warn.
4. Log "no operations in the file; expanded from <symbol>".

**Tests:** the three rows; a P1 file is unchanged; the ambiguous-origin warning.

## 1.5 CIF: R centring added to rhombohedral axes. Reproduced

**Where:** `centering_translations` in `src/io/cif.rs`. Any symbol starting with
`R` gets the hexagonal translations (2/3,1/3,1/3), (1/3,2/3,2/3), although the
rhombohedral cell is already primitive.

**Input:** arsenic, `R -3 m :R`, a = 4.131, α = 54.10°, the 12 operations in
rhombohedral axes, As at (0.2276, 0.2276, 0.2276).

**Now:** 6 atoms, C2/m. **Expected:** 2 atoms, R-3m (166).

**Fix:** add the R translations only for a hexagonal cell (a = b, α = β = 90°,
γ = 120°), not for `:R` or a = b = c with equal angles.

**Tests:** arsenic in both axes gives 2 and 6 atoms, both 166; `Bi2Se3.cif` keeps
15 atoms.

## 1.6 CIF: rows read line by line. Reproduced

**Where:** `src/io/cif.rs`: `split_whitespace` in `parse_atom_row`, `row_label`
and the others; `parse_cif_float` (line 909) returns 0.0 for anything it can't
read.

| Input | Now |
|---|---|
| A row wrapped over two lines | Dropped. **0 atoms**, reported as a successful load, then 3.4 |
| Quoted label with a space (`'Cs 1' 0 0 0`) | Columns shift: wrong positions, element `X` |
| After the atom loop, a tag whose quoted value is on the next line | Extra atom `X` |
| Coordinate `?` or `.` | Atom placed at 0 |
| Tags with other capitals (`_Cell_length_a`) | Refused: "Cell lengths must be positive" |

**Fix:** a small tokenizer: values, quoted strings, `;` text blocks, comments,
tags in lower case. Fill loops by column count, not by line, and end a loop at
the next tag, `loop_` or `data_`. Skip sites without coordinates and log how many.
**A file with no atoms must be an error.** Do this first; 1.2 to 1.5 sit on top.

Keep it fast: ShelXL files hold 100,000+ line text blocks.

**Tests:** each row of the table; the current CIF and mCIF tests unchanged.

## 1.7 POSCAR: more counts than species. Reproduced

**Where:** `src/io/poscar.rs:127`, index out of bounds (species `Si`, counts
`1 1`).

It panics on the worker thread, and `src/utils/task.rs:132` treats a dead worker
as a cancelled one, so from the code **nothing opens and nothing is said** (not
checked in the app).

**Fix:** return an error when the two lengths differ. In `task::spawn`, catch a
panic in the worker and report it with `console::log_error`, so a bug in any
reader is at least visible.

---

# Step 2: Symmetry tolerance

## 2.1 The tolerance is fixed at 1e-4 Å. Reproduced

**Where:** `src/physics/analysis/symmetry.rs:20` (`SYMPREC`). Used by the Symmetry
tab, `kpath.rs:68`, `operations/conversion.rs:67`,
`operations/spacegroup_build.rs:814` and `820`, and through `symmetry::analyze` by
the SPR-KKR writer (`io/sprkkr.rs:599`).

Space group found after adding random noise to a perfect cell:

| Noise (Å) | Si, at 1e-4 (now) | at 1e-3 | at 1e-2 |
|---|---|---|---|
| 1e-5 | 227 | 227 | 227 |
| 1e-4 | **1** | 227 | 227 |
| 5e-4 | **1** | 1 | 227 |
| 1e-3 | **1** | 1 | 227 |
| 5e-3 | **1** | 1 | 1 |

NaCl behaves the same. So a structure relaxed without symmetry is usually P1 here.

**Fix:**
1. `symmetry_tolerance` in `Config`, with `#[serde(default = "...")]`.
2. A tolerance field in the Symmetry tab, with the group shown for the chosen
   value, and a hint when a looser tolerance gives a higher group.
3. All callers use the same value; the reason for the single constant (panels
   must agree) still holds. Pass it in rather than reading a global.
4. Changing it clears `kpath_result`.
5. Conversion to the standard cell moves atoms by up to the tolerance: log the
   largest shift.

**To decide:** the default. I suggest **1e-2 Å**. It handles the noise above, but
real distortions smaller than that disappear, so the tab must show the value.
The alternative is 1e-3, which fixes rounded CIFs but not 5e-4 Å noise.

**Paper:** FINDINGS §7 and the manuscript describe 1e-4 as the tolerance used. The
audit calls `analyze`, so pin it to 1e-4 there to keep its numbers reproducible.

**Do 1.2 first:** at 1e-2 the ZnO file with 12 atoms fails outright, because the
duplicates are within the tolerance.

**Docs:** `docs/src/guide/symmetry.md:18-19` states the fixed value.

---

# Step 3: K-path, crashes, CI

How the k-path was tested: 150 random cells for each of 9 lattice families, one
atom each. A point "outside the zone" is closer to another reciprocal lattice
point than to Γ. A special point must never be.

## 3.1 Exported KPOINTS don't match CView's primitive cell. Reproduced

**Where:** header text in `src/ui/analysis/kpath_tab.rs` (near 235); basis in
`src/physics/analysis/kpath.rs` (`sc_primitive_lattice`); cell from
`src/physics/operations/conversion.rs:76` (`prim_std_cell`).

The exported file says its points are valid for the cell from "Structure > Toggle
Primitive/Conventional". The points are in the Setyawan-Curtarolo (SC) primitive
cell; the toggle gives moyo's. Comparing the two metrics:

| Lattice | Same | Different |
|---|---|---|
| MCL | 0 | **150** |
| MCLC1 / MCLC3 / MCLC5 | 32 / 33 / 10 | **40 / 19 / 16** |
| ORCC | 110 | **40** |
| TET, HEX, BCT, ORCF, ORCI, RHL | all | 0 |

Cubic, plain orthorhombic and triclinic were not in this test. Where the cells
differ, following the header gives a wrong band structure without any error.

**Fix (recommended):** have each step of `sc_conventional_params` also return its
integer change of basis, and write the k-points in the basis of the cell CView
gives the user. The points stay the same in space, only their coordinates change.
**Alternative:** make the toggle, or a new "k-path cell" command, produce the SC
cell. Simpler, but the user must then use exactly that cell.

**Fix 3.2 and 3.3 with this one.** Sorting or reducing axes without carrying the
basis change would make ORCF and more MCLC cells differ from moyo's too.

**Check also:** `vasprun_bands::standard_labels` compares the two metrics and gives
no corner names when they differ. With the basis change it can name them, which is
the open "corner names for cells not in the standard setting" in
`docs/src/todo.md`.

**Tests:** for all 14 Bravais lattices, fractional k-points times the reciprocal
basis of `convert_structure(.., Primitive)` have the same length as the SC points,
and the metrics agree.

**Docs:** say in `docs/src/guide/kpath.md` which cell the points belong to, and in
the release notes that earlier exports for monoclinic and base-centred
orthorhombic cells should be checked.

## 3.2 Face-centred orthorhombic axes not sorted. Reproduced

**Where:** `src/physics/analysis/bravais.rs:231`. F and I orthorhombic fall through
to `_ => ita.clone()`, but SC needs a < b < c.

| Family | Axis order from moyo | Cells | Result |
|---|---|---|---|
| ORCF1, ORCF2 | a < b < c | 131 | all correct |
| ORCF2 | b < c < a | 19 | **all outside the zone** (Y, C, H, C₁, H₁) |
| ORCI | a < b < c | 24 | correct |
| ORCI | b < a < c | 126 | points valid, but **X/Y and R/S names swapped** |

ORCI was confirmed against ASE: for a, b, c = 4, 5, 6, |X| must be 1.1345 Å⁻¹;
CView gives 1.0647, which is Y.

**Fix:** sort the axes for F and I, and for P too, whose labels follow the same
rule (P was only checked on one already sorted cell). Any permutation keeps these
centrings. An odd one changes handedness, so flip one axis. Record it for 3.1.

**Tests:** all 6 axis orders of one ORCF and one ORCI cell give the same labels and
lengths; no point outside the zone.

## 3.3 C-centred monoclinic cell not reduced. Reproduced, cause found

**Where:** the monoclinic branch of the same function.

The C cell isn't unique: b and c in the oblique plane can be chosen in many ways.
The SC formulas only hold for the reduced choice.

| b, c pair | Cells | Points outside the zone |
|---|---|---|
| Reduced: \|b·c\| ≤ b²/2 and \|b·c\| ≤ c² | 118 | **0** |
| Not reduced | 32 | **28** |

ASE's tables, given cells I generated, follow the same rule: reduced 137 of 137
fine, not reduced 86 of 168 wrong (ignoring its F3 point, which lies outside in
every MCLC1 cell). So the formulas are right and the cell choice is wrong.

**Fix:** reduce before classifying, in SC naming (b in the centred face):
repeat `c → c − n·b` and `b → b − 2m·c` until both conditions hold. The factor 2
keeps the centring in the a-b face. Then fold α below 90° as now. The type
(MCLC1 to 5) must be decided after this. Record the change for 3.1.

**Tests:** 500 random cells with no point outside the zone; a cell and the same
cell with `c + b` give the same type and lengths.

## 3.4 Symmetry and Band Path abort on an empty structure. Reproduced in the app

**Where:** `symmetry.rs:56` and `kpath.rs:66`. moyo 0.7.7 unwraps a `None`
(`search/solve.rs:102`) when there are no atoms. A panic inside a GTK callback
can't unwind, so the app aborts and every open tab is lost.

**Steps:** open a CIF with wrapped atom rows (1.6), then Analysis > Symmetry or
Band Path. Exit code 134 both times; `BaTiO3.cif` is fine.

**Fix:** return early for no atoms or a singular lattice in `analyze_with_symprec`,
`calculate_kpath`, `convert_structure` and `describe`. Other inputs may panic in
moyo too, so wrap the calls in one helper using `catch_unwind` that returns an
error. Deleting all atoms may lead to the same abort; check it.

**Tests:** each of the four with 0 atoms returns an error.

## 3.5 Atom counts trusted before reading. Reproduced in the app

**Where:** `src/io/lammps_dump.rs:273-280`. `n` comes from the file and is
allocated at once. Not a panic but an abort, so `catch_unwind` can't help.

**Steps:** a dump with `99999999999` under `ITEM: NUMBER OF ATOMS`. Opening it ends
the app: "memory allocation of 799999999992 bytes failed".

**Fix:** refuse a count that can't fit in the file (an atom line needs at least a
few bytes), or grow the vectors while reading with `with_capacity(n.min(65_536))`.

**Same pattern, not tested, go through them together:** `xyz.rs:70`,
`chgcar.rs:213` and `371`, `volumetric.rs:951`, `978`, `997`, `1091`, `1112`,
`doscar.rs:177`, `265`, `299`, `eigenval.rs:159`, `sprkkr_bsf.rs:271`, `381`,
`447`, `sprkkr_dos.rs:129`, `qe_dos.rs:757-759`, `qe_bands.rs:623-629`. Also use
`checked_mul` for grid sizes.

**Tests:** the dump above returns an error.

## 3.6 No tests or clippy in CI

**Where:** `.github/workflows/` has only `release.yml` (tags `v*`, `test-v*`; builds
only) and `deploy.yml` (docs, tags `d*`).

**Fix:**
- [x] `ci.yml` on push and pull request: `cargo test --locked` and `cargo clippy`.
      The runner needs libadwaita 1.4 or newer, so use a Fedora container.
- [x] Clippy error: `model/vesta_bonds.rs:236`, `("Dy", "As", 3.14)`, is a bond
      length, not π. Put `#[allow(clippy::approx_constant)]` on the table.
- [x] 21 clippy warnings; fix them, then add `-D warnings`.
- [x] `rust-version` is 1.75 but `io/sprkkr.rs:975` uses `std::path::absolute`
      (1.79). README says 1.70+. Make all three agree.
- [x] Run the tests in `release.yml` before building.

A corruption test is worth keeping: cut files short, delete lines and replace
numbers with `nan`, `-1` or a huge value, then require that no reader panics. 1,500
such files each for CIF, POSCAR and QE input found only 1.7. XYZ and PDB have not
been tested, because 3.5 ended the run first.

---

# Finished when

- [x] Every input in this file is a test and passes.
- [ ] `cargo test` and `cargo clippy` pass in CI. (They pass in a clean Fedora
      container with the same steps; GitHub runs them after the first push.)
- [x] (primary sample; results in `audit_results/FINDINGS.md` §14) The corpus audit is rerun. Atom counts will change where 1.2 to 1.5 were
      wrong: explain each difference, and check whether numbers in the paper move.
- [x] Docs updated: `symmetry.md`, `kpath.md`, `visualization.md`, `todo.md`.
- [x] Release notes (`packaging/release-notes/next.md`) tell users to recheck KPOINTS exported for monoclinic and
      base- or face-centred orthorhombic cells, structures from POSCARs with a
      negative scale, and CIFs of the kinds in 1.2 to 1.5.

# Decided (2026-12-16, can still be changed)

The suggested choice was taken for each of the three questions below. Also:
`rust-version` is 1.87, which nalgebra 0.34 needs; the clippy lints
`needless_range_loop`, `too_many_arguments` and `type_complexity` are allowed.


1. Default symmetry tolerance: 1e-2 Å (suggested) or 1e-3 Å.
2. KPOINTS: write points for CView's own primitive cell (suggested), or add a
   "k-path cell" command.
3. CIF with several structures: open the first and log the rest (suggested), or
   open each in a tab.
