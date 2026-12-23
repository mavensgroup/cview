# Density of States

**Post-process → Density of States…** plots a density of states written by a DFT code. It reads:

- **VASP** `DOSCAR`, or the DOS inside `vasprun.xml` when there is no DOSCAR: total DOS, and the projected DOS when `LORBIT` is set (10 or 11/12), per atom type, per atom and per orbital. It handles spin-polarized, non-spin-polarized and non-collinear (spin–orbit) runs.
- **Quantum ESPRESSO** `dos.x` (`*.dos`) and `projwfc.x` (`*.pdos_tot`, `*.pdos_atm#…`): total DOS, and per atom type, per atom and per orbital when `projwfc.x` files are present.
- **SPR-KKR** `<dataset>_DOS.dos`, written by `TASK DOS`.

## Opening a file

- From the menu, CView looks in the folder of the structure in the current tab:
  - If the tab is a `vasprun.xml`, it reads the DOS from that file.
  - Otherwise it opens the newest DOS file there (`DOSCAR*`, SPR-KKR or Quantum ESPRESSO `*.dos`, or QE `*.pdos_tot`), for example the DOSCAR beside the CONTCAR, the `.dos` beside a `.pot` or `nscf.out`, or a `projwfc.x` `.pdos_tot`.
  - Failing that, it reads the newest `*vasprun*.xml` there (`vasprun.xml`, `1.vasprun.xml`, …).

  `*_SCFSTART.dos` files are skipped: SPR-KKR writes them at the start of a self-consistent run, not as a DOS calculation.
- If nothing is found, the window opens empty. Use **Open…** to choose a file.
- If a file cannot be read, the window says why. The usual case is a `DOSCAR` with only its 5-line header: VASP writes the DOS near the end of a run, so that run stopped early or is still going.
- **File → Open** on a DOSCAR, `.dos`, `.pdos_tot` or `.pdos_atm#…` file opens it straight in this window rather than as a structure. A `vasprun.xml` opened that way is a structure (its last ionic step); its DOS is read from this window's **Open…**, or from the menu while its tab is active.

## The plot

Energy runs along the horizontal axis as E − E<sub>F</sub> in eV, with the Fermi level dashed at zero. The DOS is in states/eV. SPR-KKR writes rydbergs and states/Ry; CView converts both.

The plot shows the file's data as written. CView never swaps, merges, smooths or corrects curves. With two spin channels, the file's first channel (spin up) is drawn upward and the second (spin down) mirrored downward. **Sum of spins** adds the two instead.

| Control | What it does |
| :--- | :--- |
| **Show** | **Atom types**: the total and one curve per type. ***X* orbitals**: one type's total and its orbitals. **Chosen atoms**: one curve per atom in the **Atoms** field. **Chosen atoms: orbitals**: the average of those atoms and its orbitals |
| **s p d f** / **Single orbitals** | Orbital views: summed over each l, or one by one (p<sub>y</sub>, p<sub>z</sub>, p<sub>x</sub>, d<sub>xy</sub>, …), which needs VASP `LORBIT = 11` or non-SOC QE `projwfc.x` |
| **Atoms** | Atoms by number, from 1 in the file's order (`POSCAR` or QE `ATOMIC_POSITIONS`): `3, 5-8` (VASP and QE) |
| **From Selection** | Fills **Atoms** with the atoms selected in the main view, when its current tab shows the same structure |
| **Spin split** / **Sum of spins** | Spin up above, spin down mirrored below; or their sum |
| **Total DOS** / **Spin along x, y, z** | Non-collinear runs, in place of the two above (see below) |
| **Per atom** | Atom types only: plot each type per atom rather than per formula unit. The total is then hidden, because it is per formula unit |
| **Total** | Show or hide the total, a thin line with a grey fill behind the coloured curves |
| Curve switches | Show or hide each type or orbital. A curve keeps its colour when others are hidden |
| **E − E<sub>F</sub> from / to** | Energy window, eV |
| **DOS max** | Fixed upper limit of the DOS axis; 0 fits the visible curves |

Per formula unit (SPR-KKR) or per cell (VASP, Quantum ESPRESSO) means each type is weighted by its sites in the cell and its concentration (for a CPA alloy component), so the type curves add up to the total.

Curves of chosen atoms are per atom. Use them for a defect's neighbours, for example, against the same element far from it.

The window opens on the energies that hold states, within −8 to 4 eV: empty stretches at the ends are left out. Without a spin split the DOS axis starts at zero.

When a plot has more curves than its style has colours, the colours start again with dashed lines.

Move the pointer over the plot to read every curve at that energy; with spin split, the readout shows up / down.

## VASP specifics

- **vasprun.xml.** CView reads the file as a stream and stops at the end of its DOS. The projected eigenvalues after it (the fat-band data, most of a `LORBIT` run's file) are never read, so a 500 MB file opens in a fraction of a second. The atom types come from the file itself. The System Log notes two things about band-structure runs, while still drawing the data as written:
  - The k-points are a band path (line mode) rather than a sampling of the Brillouin zone, so the DOS VASP wrote sums the path's k-points and is not the crystal's DOS.
  - In a non-self-consistent run (`ICHARG = 11`), VASP finds E<sub>F</sub> again from that run's own k-points, so it can differ from the self-consistent run's E<sub>F</sub>.
- **Atom types.** A DOSCAR has no element names, so CView reads the species and counts lines of the `CONTCAR` (or `POSCAR`) beside it, when that has the same number of atoms. Each species group in that file is one type. When a POSCAR lists the same element twice (`Ce Ce O`, for example a Ce³⁺ site with its own POTCAR or U), the two groups stay separate as **Ce #1** and **Ce #2**. Without a matching POSCAR, all atoms form one type, **All atoms**, and the System Log says so.
- **Orbitals.** With `LORBIT = 11` the file has every lm component (p<sub>y</sub>, p<sub>z</sub>, p<sub>x</sub>, …). **s p d f** adds them up; **Single orbitals** shows each. An f channel that is zero for a type (O in a cell with Ce) is dropped.
- **Total versus types.** The filled total is VASP's own total DOS. The type curves are projections inside the PAW spheres, so they add up to less than the total; the difference is the interstitial.
- **Non-collinear runs** (`vasp_ncl`, spin–orbit coupling) have no spin up and down, but a total and the spin density along three axes. **Total DOS** shows the total. **Spin along x, y, z** shows that spin part of the projected DOS, positive and negative, relative to the run's `SAXIS`. VASP writes no spin part for the cell's total, so the black curve is then the **Sum of atoms**.
- **`KPOINTS_OPT` (VASP 6).** Such a run also writes a DOS from the band path's k-points. CView passes over it and reads the DOS of the run's own mesh.

## Quantum ESPRESSO specifics

- **`dos.x` and `projwfc.x` together.** Opening a `dos.x` file (`<prefix>.dos`) also attaches matching `<prefix>.pdos_atm#…` files beside it when they share the same energy grid (allowing `projwfc.x`'s extra trailing grid point without interpolating). If their grids differ, CView shows the `dos.x` total and notes in the System Log that you can open `<prefix>.pdos_tot` directly to view the projected DOS.
- **Opening `projwfc.x` directly.** `*.pdos_tot` and `*.pdos_atm#…` files do not contain E<sub>F</sub>. CView reads E<sub>F</sub> (or the highest occupied level for an insulator) and the electron count from the run's XML (`<prefix>.xml` or `<outdir>/<prefix>.save/data-file-schema.xml`), else from the `<prefix>.dos` beside it, else from `pw.x` output (`nscf.out` preferred over `scf.out`). Without any of those, energies are shown unshifted with a warning in the System Log.
- **Multiple radial shells.** Pseudopotentials with semicore states produce more than one wavefunction file per angular momentum on the same atom (for example 3s and 4s, or 3p and 4p). CView sums all radial shells of each (atom, l, m), matching `projwfc.x`'s own Löwdin charges and VASP's DOSCAR.
- **Single orbitals.** For non-SOC runs, CView maps Quantum ESPRESSO's real spherical harmonic order (`ylmr2`: p<sub>z</sub>, p<sub>x</sub>, p<sub>y</sub>; d<sub>z²</sub>, d<sub>xz</sub>, d<sub>yz</sub>, d<sub>x²−y²</sub>, d<sub>xy</sub>; …) onto the standard orbital labels. For spin–orbit runs (`_j0.5`, `_j1.5`, …), the columns are m<sub>j</sub> eigenstates rather than real harmonics, so CView sums each l into **s p d f** and disables **Single orbitals**.
- **Species labels.** Distinct QE species labels (such as `Fe1` and `Fe2` in an antiferromagnetic run) stay separate atom types while matching the main view's elements for **From Selection**.
- **Electron counts.** `dos.x` writes one spin-summed `Int dos(E)` column even for `nspin = 2`. For non-spin-polarized runs CView reports that running count directly; for `nspin = 2` it integrates the up and down channels and checks their sum against `Int dos(E_F)` and the run's electron count. With tetrahedra and narrow semicore spikes, the grid integral can miss states that `Int dos(E)` counts; CView then marks the counts as in doubt and reports both numbers in the System Log.

## Electron counts and moments

On loading, the **Structure Info** tab reports the electrons below E<sub>F</sub> and the spin moment (up − down, μ<sub>B</sub>) for the whole cell or formula unit, and per atom of each type. The same numbers appear in one line under the plot.

For VASP, the cell totals are the DOSCAR's own running electron count (its integrated-DOS columns), read from the file. This matches `NELECT` and the magnetization in the OUTCAR. Per-type counts are not in the file, so CView integrates the projected DOS to get them. That integral can be badly wrong when the DOS has spikes too narrow for its energy grid, which is common with the tetrahedron method (`ISMEAR = -5`) and localized f states. CView checks the integral of the total DOS against VASP's count. When they disagree, it still shows the per-type counts, marks them as in doubt, and explains why in the System Log.

CView also compares the count with `NELECT` (from the OUTCAR beside a DOSCAR, or from the `vasprun.xml` itself). When they disagree (too few k-points, for example), CView logs a warning and marks the counts as in doubt; the plot is drawn as usual.

**Energy grid.** A DOSCAR gives its energies to 0.001 eV only. CView takes the evenly spaced grid from the file's header, which has eight digits, so the integrals are not off by the rounding.

**DOSCAR of a relaxation.** In a run with `NSW` above 1, VASP writes the last step's total DOS and electron count to the DOSCAR divided by `NSW`, however many steps it took, but leaves the projected DOS whole. With `NSW = 99` the total is 99 times too small and lies under its own parts. CView multiplies the total back. It takes `NSW` from the `OUTCAR`, `vasprun.xml` or `INCAR` beside the DOSCAR, and does this only when the electron count confirms it. The line under the plot, the System Log and the exported files say so. With none of those files beside it, the total is drawn as written and the System Log warns that the parts exceed it. A `vasprun.xml` does not have this problem.

For SPR-KKR, all counts are integrals over the file's energy window only. Semicore states below the window are not counted, so the electron counts are valence counts in that window. The `.dos` file holds atom types and s, p, d, f sums only, so single orbitals and atoms cannot be shown. The moments should match the spin moments in SPR-KKR's output, up to sign. SPR-KKR may print the moment with the opposite sign, depending on its spin quantisation axis.

## Plot style

The plot follows a **matplotlib style**. CView reads `.mplstyle` files, matplotlib's own format, and draws with what they set:
- figure size (`figure.figsize`)
- fonts and font sizes
- line widths
- tick direction, length and minor ticks
- spines and grid
- legend frame and placement (`legend.loc`, including `best`)
- colour cycle (`axes.prop_cycle`)

Anything a style leaves out keeps matplotlib's default, so with no style the figure looks like plain matplotlib. CView never picks a figure size of its own: draw each figure at the size it will have in print (`figure.figsize`), and its text and lines come out as the style says.

What CView settles itself, in every plot:
- **Margins** fit the labels, as `figure.constrained_layout.use` does; `figure.subplot.*` is not used. A label longer than the page is high gets smaller.
- **The legend** goes above the axes when every place inside would cover a curve, and always in band plots. A `legend.loc` other than `best` is kept.
- **Colours** of the cycle that look like `text.color` are passed over, since totals and reference lines take that colour.
- **Guides** (the corners of a k-path) take `grid.color` and `grid.linewidth`. On a dark colour map the Fermi level is white.
- **Contours** take `contour.linewidth`, or half of `lines.linewidth` when that is not set.
- **Symbols** of quantities are italic (*E*, *k*, *ρ*), units and names upright.

Choose the style with **Style** in the window's toolbar, or in **Preferences → Export / Plot → Plot Style**. Name it the way `plt.style.use` does:

| Style | What it is |
| :--- | :--- |
| `default` | matplotlib's defaults (6.4 × 4.8 in, DejaVu Sans 10 pt, tab10 colours) |
| `seaborn-v0_8` | the seaborn look bundled with matplotlib (grey background, white grid) |
| `science` | SciencePlots' general paper style (3.5 × 2.625 in, serif, inward ticks on all sides, minor ticks) |
| `science, nature` | SciencePlots' Nature layer on top of `science` (3.3 × 2.5 in, sans-serif 7 pt) |
| *your style* | any `.mplstyle` in your matplotlib stylelib (`~/.config/matplotlib/stylelib`, or `$MPLCONFIGDIR/stylelib`), listed by name |
| a path | any `.mplstyle` file, chosen with **File…** in Preferences |

Separate several styles with commas to apply them in order, as matplotlib does (`mystyle, mystyle-1col`). A name CView cannot find is reported in the System Log and skipped.

Notes:

- SciencePlots' `science` style is not the *Science* journal's. *Nature*'s own figure guide asks for sans-serif text of 5–7 pt, 89 mm (single column) or 183 mm (double column) wide, editable text with embedded fonts, and a colour-blind-safe palette without red/green pairs. `science, nature` gives the size and fonts, but its colour cycle is SciencePlots' (it includes green and red). For a palette Nature recommends, use a style of your own with that `axes.prop_cycle`.
- LaTeX is not run (`text.usetex` is ignored), so `science` text uses the style's serif font rather than Computer Modern.
- `savefig.bbox: tight` crops matplotlib's saved figure to its contents. CView keeps the `figure.figsize` size.
- For your own style: about 1.2 pt for `lines.linewidth` suits a one-column figure (3.4 in), and `lines.dash_capstyle: butt` keeps the gaps of thin dashed lines open.
- Fonts: matplotlib ships its own copies of DejaVu Sans and DejaVu Serif, so it always has them; CView uses the fonts installed on your system. When a style's font is missing (DejaVu Serif for `science` is often not installed, and DejaVu is rarely installed on Windows or macOS), CView uses the next font in the style's list and says so in the System Log. Text widths then differ slightly from matplotlib's; install the font to match exactly.
- The canvas shows the figure at its real proportions, scaled to fit the window, so the screen shows what Save Figure writes.

## Saving

- **Save Figure…** writes PDF, SVG or PNG (chosen by the extension) at the style's `figure.figsize`. PNG is written at `savefig.dpi` (or `figure.dpi` when that says `figure`), and the dpi is recorded in the file. PDF keeps text as text with the fonts embedded, as journals ask.
- **Matplotlib Script…** writes a Python script and, beside it, a CSV of the plotted data. Running it (`python3 GaMnNi2_dos.py`) draws the same figure with matplotlib itself:
  - the same style, by `plt.style.use(...)`
  - no figure size of its own (the style's `figure.figsize` decides)
  - CView's energy and DOS limits
  - the legend where CView put it

  It saves a PDF beside itself. Use it to get a figure you can edit further in matplotlib. It needs matplotlib 3.8 or later, plus `SciencePlots` for the `science` and `nature` styles. It sets `text.usetex = False` to match CView; delete that line to typeset with LaTeX.
- **Export Data…** writes the plotted curves as CSV over the file's whole energy range: energy, then each curve, with spin up and spin down as separate positive columns, in file order, when spin is split.
