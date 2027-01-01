# To Do

Planned features, roughly in priority order. Contributions are welcome —
open an issue before starting on one so work isn't duplicated.

## Next: post-processing

In this order:

- [x] **Bands and DOS in one figure** when both are available: one energy
  axis, matching colours for atom types and orbitals, spin in both panels.
- [x] **Band gap** readout: band edges and their k-points, direct or indirect,
  each spin channel, effective masses.
- [x] **Fermi surfaces** from BXSF files, cut at the Brillouin zone, by band or
  Fermi velocity, both spins, with electron count and moment.
- [ ] Phonon mode animation.
- [x] **Planar-averaged potential and work function** of slabs; profiles of any
  density, also between two atoms.

## Building and editing structures

- [x] **Build a structure from a space group** and its unique atomic sites
  (asymmetric unit), and edit an existing structure the same way.
- [x] **Add, move and replace atoms** by typed coordinates or at an
  interstitial site, with undo and redo for every structure edit.
- [x] **Drag atoms** with the mouse (`Ctrl` + drag), alone or with the selection.

## Visualization

- [x] **Bond rules per element pair** (minimum/maximum distance, boundary
  handling), shared by bonds, polyhedra and bond valence.
- [x] **Magnetic moments as arrows**, read from VASP (INCAR `MAGMOM` or
  OUTCAR beside a POSCAR/CONTCAR, vasprun.xml), Quantum Espresso output,
  magnetic CIF (`.mcif`, with the magnetic space-group operations) and
  extended XYZ.
- [x] **Magnetic order**: set moments per site, build antiferromagnetic
  cells from a propagation vector (FM, A-, C-, G-type presets), and write
  them for VASP (`MAGMOM`, in POSCAR order) and Quantum Espresso (one
  species per moment, `starting_magnetization`).
- [x] **Spin textures** (spirals, skyrmions): colour by direction, arrows
  without atoms, and Quantum Espresso input that stays within pw.x's
  species limit.
- [x] **OVF files** (mumax3, OOMMF, Spirit): magnetization textures shown
  as arrows.
- [x] **OVF snapshot series** play in the Trajectory Player, with moment
  arrows and a colour map.
- [x] Topological charge Q and skyrmion radius per frame in the Trajectory Player.
- [x] **DFT+U orbitals** in the 3D charge density window: occupied orbitals or
  shell spin density from the OUTCAR occupation matrices, drawn on their atoms.
- [x] **Defect figures** in the 3D charge density window: crop box, bonds,
  markers (cube, ring, dot) with labels placed clear of the atoms, atom
  highlights, and figures rendered from a scene file without the GUI.
- [x] **LAMMPS molecular systems**: elements, molecules and bonds from the
  data file, chains made whole across the box, lines and backbone-tube views
  coloured by molecule.
- [x] Magnetic moment arrows in the 3D charge density window.
- [ ] **Thermal ellipsoids** from anisotropic displacement parameters in CIF.
- [ ] Overlay two structures in one view.

## Post-processing (DFT output)

- [x] **Charge density** from VASP CHGCAR: 2D slices, 3D isosurfaces,
  difference mode (Post-process → Charge Density).
- [x] **Density slices as publication figures**: matplotlib styles, labelled
  contours at round values, planes through three atoms, logarithmic and fixed
  colour scales, and the same figure as a matplotlib script.
- [x] VASP `LOCPOT` (local potential, eV) and `ELFCAR` (ELF) in the same
  window, in their own units and with their own spin channels.
- [x] **SPR-KKR density of states** (`*.dos`): total, per atom type and
  per orbital, spin-resolved, with electron counts and spin moments to E_F
  (Post-process → Density of States).
- [x] **Bloch spectral function** from SPR-KKR (`*.bsf`, with `*_spol.bsf`),
  along the k-path and on a k-plane (constant-energy maps), as heatmaps
  with a colour bar in the plot layer (Post-process → Bloch Spectral
  Function).
- [x] BSF from SPR-KKR 9.7: the observable files `_ORB`, `_ETD`, `_ALF`,
  and the plane's origin KA (in the 9.7 file; for 8.6 from the output
  beside it).
- [x] SPR-KKR DOS read from 8.6 and 9.7 output and from a CPA alloy
  (FeRh 50:50). SPR-KKR 7.7 to 9.7 write only `DOS-FMT: OLD-SPRKKR`.
- [x] DOSCAR of a relaxation: the total VASP divides by NSW is restored
  (checked against `vasprun.xml` on 44 runs).
- [x] Band runs: E_F from the self-consistent run beside them; checked
  against EIGENVAL and PROCAR for HfS₂ and bcc Fe.
- [x] Bands from `KPOINTS_OPT` (VASP 6); checked on a VASP 6.4.1 file only.
- [x] Spin direction in spin–orbit (non-collinear) runs: spin x, y, z of the
  DOS, and bands coloured by it; checked on a WS₂ monolayer.
- [x] E_F for a band run from a self-consistent run that left only an OUTCAR.
- [x] **VASP density of states** (DOSCAR): total, per species group and
  per orbital; totals and moments from VASP's running count.
- [x] VASP DOS from `vasprun.xml` (streamed, stops at `</dos>`).
- [x] Plots in a **matplotlib style** (`.mplstyle`: matplotlib defaults,
  seaborn, SciencePlots science/nature, the user's stylelib).
- [x] One plot layer for all line plots (`rendering/plot.rs`), with
  **Matplotlib Script** export (the same figure as a matplotlib script + CSV).
- [x] XRD pattern on the plot layer; the `plotters` crate is gone.
- [x] matplotlib's DejaVu Sans/Serif come with CView, so styles render with the
  same fonts on every system.
- [x] DOS and fat bands of chosen atoms (near a defect, say) and of single
  orbitals (VASP). SPR-KKR's `.dos` has only types and s, p, d, f.
- [x] **Band structure** from VASP `vasprun.xml`: streamed, path corners
  named from a line-mode KPOINTS or the lattice's standard points, spin up
  and down, fat bands per atom type and orbital.
- [x] Bands from `EIGENVAL`/`PROCAR` (runs without a vasprun.xml).
- [x] Corner names for cells that are not in the standard setting.
- [x] **Quantum Espresso DOS and PDOS** (`dos.x` `*.dos`, `projwfc.x`
  `*.pdos_tot` / `*.pdos_atm#…`, `E_F` and `nelec` from XML / `nscf.out`,
  single orbitals mapped from QE `ylmr2` order, SOC `j`-shells summed per l;
  checked on B2 FeCo with QE 7.5/7.6).
- [x] **Quantum Espresso bands and fat bands** (`pw.x` bands XML, `bands.x`
  `filband` with automatic spin-up/down pairing, corner names from
  `K_POINTS {crystal_b}` / `{tpiba_b}`, fat bands from `projwfc.x`
  `filproj` or `atomic_proj.xml` + `projwfc.out`; checked on B2 FeCo with
  QE 7.5).
- [x] **Volumetric data from XSF, Gaussian Cube, and QE `pp.x` `filplot`**
  in the existing Charge Density window (2D slices, 3D isosurfaces,
  difference mode, enclosed charge; checked on QE 7.5 `pp.x` total and spin
  density for B2 FeCo).

## File formats

- [x] CIF reader rewritten: files with several structures, space-group
  symbols without operations, rhombohedral axes, wrapped rows and rounded
  coordinates.
- [x] Damaged files give an error instead of a crash, in every reader.
- [ ] Structures from WIEN2k, CASTEP, FHI-aims and ABINIT.

## Analysis

- [x] Symmetry tolerance set in the Symmetry tab (0.01 Å by default).
- [x] Band-path k-points written for the cell shown, or for CView's own
  primitive cell; orthorhombic axes in any order, unreduced monoclinic cells.
- [x] **Measurements on five or more atoms** (centroid, plane fit), and buttons
  for distances, angles, dihedrals, all pairs, centroid and plane.

## Automation

- [ ] Command-line conversion, standardization, k-path and figure export
  without opening the window.
- [ ] Python scripting.
