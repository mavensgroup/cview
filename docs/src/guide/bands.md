# Band Structure

**Post-process → Band Structure…** plots the electronic bands of a VASP or Quantum ESPRESSO band-structure run, as plain bands or as **fat bands** (each band's weight on an atom type, or on atoms you choose, and orbital). For VASP spin–orbit runs it can colour the bands by spin direction. It reads VASP `vasprun.xml`, `EIGENVAL`, `PROCAR`, and Quantum ESPRESSO `data-file-schema.xml` / `<prefix>.xml` and `bands.x` output (`filband`).

## Opening a file

- From the menu, CView reads the `vasprun.xml` of the current tab, if the tab is one. Otherwise it reads the newest `*vasprun*.xml`, `EIGENVAL`, `PROCAR`, Quantum ESPRESSO bands XML (`<prefix>.xml` / `<outdir>/<prefix>.save/data-file-schema.xml`), or `bands.x` output in the folder of the tab's file.
- **Open…** reads any of these. **File → Open** on `EIGENVAL`, `PROCAR`, a `bands.x` file (`&plot nbnd= …, nks= … /`), or a QE `calculation = 'bands'` XML also opens this window.
- The run must be a band run: a line-mode `KPOINTS` (or the zero-weight path of a hybrid-functional run). A run on an ordinary k-mesh has no path to plot, and the window says so.

To make one from a finished run, copy its `POSCAR` (the `CONTCAR` after a relaxation), `POTCAR`, `INCAR` and `CHGCAR` into a new folder beside it, for example `bands/`. There, set `ICHARG = 11` and `NSW = 0` in the `INCAR`, use `ISMEAR = 0` or `1` instead of the tetrahedron method, keep `LORBIT = 11` for fat bands, and write the path in `KPOINTS`:

```text
bcc path
50
Line-mode
reciprocal
0.0  0.0 0.0   \Gamma
0.5 -0.5 0.5   H

0.5 -0.5 0.5   H
0.0  0.0 0.5   N
```

Corners may be listed once or twice, and an explicit list of k-points works as well as line mode: without line mode, CView takes a corner wherever the step between k-points changes.

CView reads a `vasprun.xml` as a stream. Plain bands come from the eigenvalues near the start of the file, so even a file of several hundred MB opens in a fraction of a second.

### EIGENVAL and PROCAR

Use these when the `vasprun.xml` is gone. Keep the run's other files beside them, because neither file holds the cell, the elements or E<sub>F</sub>:

| From | CView takes | Without it |
| :--- | :--- | :--- |
| `CONTCAR` or `POSCAR` | cell and atom types | distances are not in Å⁻¹ and atoms have no element |
| `DOSCAR`, or `OUTCAR` | E<sub>F</sub> | type it in **E_F** |
| `KPOINTS` | the path and its point names | see *Point names* below |
| `OUTCAR` or `INCAR` | whether the run is self-consistent, and non-collinear | |

An `EIGENVAL` has energies only. **Load Fat Bands** then reads the `PROCAR` beside it, and refuses one whose energies differ (a file from another run). `PROCAR` rounds weights to 0.001; `vasprun.xml` has four digits.

### KPOINTS_OPT

A VASP 6 run with a `KPOINTS_OPT` file computes the bands along that path together with the self-consistent run. CView plots that path, with E<sub>F</sub> from the run's own mesh. VASP 6.4.1 can write broken projections for it (not numbers, or far above 1). CView then refuses the fat bands and says why; the plain bands are sound.

### Quantum ESPRESSO

- **XML (`<prefix>.xml` / `<outdir>/<prefix>.save/data-file-schema.xml`).** A `pw.x` run with `calculation = 'bands'` and `K_POINTS {crystal_b}` (or `{tpiba_b}`) writes the cell, atoms, k-points, both spin channels and the SCF/NSCF E<sub>F</sub> in one XML file. An SCF/NSCF XML on a Monkhorst–Pack mesh is refused with a note on the canvas.
- **`bands.x` output (`filband`).** Files starting with `&plot nbnd= …, nks= … /` are read directly. For spin-polarized runs where `bands.x` wrote separate files (`*_up.dat` and `*_dn.dat` / `*_down.dat`), opening either pairs the other automatically. Cell, atoms and E<sub>F</sub> are taken from the QE XML or `pw.x` / `dos.x` files beside it; without an XML, k-path distances are shown in units of 2π/alat.
- **Point names.** CView reads corner labels from a `K_POINTS {crystal_b}` or `{tpiba_b}` block in a `*.in` / `*.pwi` / `*.qe` file beside the run (`0.0 0.5 0.0 12 ! X`), falling back to Setyawan–Curtarolo standard points.
- **Fat bands (`projwfc.x`).** Run `projwfc.x` on the band run. **Load Fat Bands** reads `filproj` (`*.projwfc_up` + `*.projwfc_down` for `nspin = 2`, or the single `filproj` file for `nspin = 1` / non-collinear), or falls back to `<outdir>/<prefix>.save/atomic_proj.xml` together with the state table in `projwfc*.out`. Multiple radial shells (semicore + valence) are summed per (atom, l, m), QE's real spherical harmonic order (`ylmr2`) is mapped onto the standard single-orbital labels, and spin–orbit (`lspinorb`) runs are summed per l.

## The plot

- **Path.** Energies are plotted against the distance along the k-path (Å⁻¹, with the 2π included). The path's corner points are ticks along the x axis, each with a line down the axes. Where the path jumps from one point to another (for example `X|R`), the bands are broken and no distance is added.
- **Point names.**
  - A line-mode `KPOINTS` beside the file names the points: `0.5 0.0 0.0 ! X`, or the name as a fourth column without the `!`.
  - Without one, CView names them from the lattice's standard points (Setyawan–Curtarolo, the convention of CView's band-path tool), also when the run's cell is in another setting. The symmetry used is the lattice's, not the atoms', so a supercell with a vacancy keeps its host's path.
  - A corner that is none of these points is left unnamed, and the System Log says why.
- **Spins.** A spin-polarized run opens with **Side by side**: two panels, spin up and spin down, sharing the energy axis (matplotlib's `plt.subplots(1, 2, sharey=True)`; the figure keeps the style's size). **Overlaid** draws both in one panel, spin up solid and spin down dashed. **Spin up** and **Spin down** draw one channel. With fat bands, the legend is on the spin-up panel.
- **E<sub>F</sub>.** A non-self-consistent band run (`ICHARG = 11`) works E<sub>F</sub> out again from the k-points of its path, which is wrong for a metal (by 0.15 eV for bcc Fe). So CView looks for the self-consistent run it started from, and measures energies from that run's E<sub>F</sub>:
  - It looks at the `*vasprun*.xml` files in the band run's folder, the folder above, and that folder's other subfolders, or at the `EIGENVAL` of a folder without one.
  - A run counts only if it is self-consistent, has the same atoms, spins and cell, and has the same band energies (to 0.02 eV) at a k-point both runs share.
  - The line under the plot and the System Log name the run used. **SCF E_F** and **File E_F** switch between the two values.
  - If no such run is found, the file's own E<sub>F</sub> is used and the System Log says so. Type the right value in **E_F**.
- **Energy window.** Set it with **E − E_F from … to …** (eV).

## Fat bands

**Load Fat Bands** reads the orbital projections, which needs a run with `LORBIT` set. These projections are most of a `vasprun.xml` (about 500 MB for 47 atoms, 234 bands and 280 k-points). CView streams them on a worker and adds them up per atom type and orbital as it reads, so this takes a few seconds and very little memory.

One switch then appears per atom type and orbital the run has weight in (Ti s, Ti p, Ti d, S s, S p, …), each with its colour. A switched-on choice is drawn as dots on the bands:
- **Weight.** A dot's weight is the band's projection on that orbital, summed over all atoms of the type. It is below 1, since projections inside the atomic spheres miss the charge between them.
- **Size.** A dot's area is its weight × **Dot size**: matplotlib's `s`, in pt², for a weight of 1. Weights below 0.01 are left out.
- **Colours.** In fat-band mode the band lines take the text colour. Each choice keeps the same colour whichever others are switched on.

**Single orbitals** offers each orbital (p<sub>y</sub>, d<sub>xy</sub>, d<sub>z²</sub>, …) instead of s, p, d, f. It needs `LORBIT = 11`.

**Atoms.** Type atom numbers (`3, 5-8`, from 1 in the POSCAR's order) and press Enter, or use **From Selection** to take the atoms selected in the main view. CView reads the projections again and offers the orbitals of those atoms, summed, beside the atom types'.

CView adds a note in the System Log when a band's weight is far above 1. A normalised state cannot have that: it is probably a *ghost state* of the POTCAR. Such a band is flat and can lie in the gap, so check it before quoting a gap.

### Spin direction (spin–orbit runs)

In a non-collinear run the menu beside **Load Fat Bands** offers **Spin along x, y, z**. Every band then gets dots coloured by its spin projection on that axis, summed over all atoms: red for positive, blue for negative, with a colour bar. The axes are relative to the run's `SAXIS`. The scale is symmetric and never goes beyond ±1. The values are projections inside the atomic spheres, so a fully polarised band shows somewhat less than 1.

As in matplotlib, the dots are drawn under the lines. With a style that has thick lines, small weights can hide under them; a thinner `lines.linewidth` in your style helps.

## Style and saving

The plot follows the same [matplotlib style](dos.md#plot-style) as the DOS window, chosen with **Style** in the toolbar or in Preferences. The figure size is the style's `figure.figsize`.

- **Save Figure…** writes PDF, SVG or PNG at the style's size (PNG at `savefig.dpi`).
- **Export Data…** writes every band at every k-point as CSV, for each spin: distance, the k-point (fractional), then E − E<sub>F</sub> of each band. The path's corners are listed in the header.
- **Matplotlib Script…** writes a Python script with its data beside it:
  - `name.csv`: the plotted bands, with NaN rows where the path jumps
  - `name.scatter.csv`: the fat-band dots, when shown

  Running it draws the same figure with matplotlib itself: the same style, no figure size of its own, the same ticks, limits and legend place.
