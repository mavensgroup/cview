# Bloch Spectral Function

**Post-process → Bloch Spectral Function…** plots the Bloch spectral function A(k, E) that SPR-KKR writes with `TASK BSF`. You can plot it along a k-path, as a band structure that shows the broadening of a disordered (CPA) alloy, or as a map over a plane of k at one energy, such as a Fermi-surface cut.

## Opening a file

- From the menu, CView reads the newest SPR-KKR `*.bsf` in the folder of the current tab's file.
- **Open…**, File → Open and the command line also take a `.bsf`.

SPR-KKR writes `<dataset>.bsf`. A relativistic run also writes one observable file beside it, with the same grid:

| File | TASK line (SPR-KKR 9.7) | Observable |
|---|---|---|
| `<dataset>_spol.bsf` | `TASK BSF` (the default) | spin σ |
| `<dataset>_ORB.bsf` | `TASK BSF BSFORB` | orbital moment l |
| `<dataset>_ETD.bsf` | `TASK BSF BSFETD` | electric toroidal dipole G = l × σ |
| `<dataset>_ALF.bsf` | `TASK BSF BSFALF` | current, Dirac α (j = cα) |

SPR-KKR 8.6 writes only `_spol.bsf`. Opening the main file or any of these reads them together.

## Running SPR-KKR

A Bloch spectral function needs a converged potential (`*.pot_new`). The following inputs are for `kkrgen`, which reads its input on stdin (`kkrgen < FeCo_BSF.inp > FeCo_BSF.out`).

Along a path:

```text
CONTROL  DATASET     = FeCo
         ADSI        = BSF
         POTFIL      = FeCo.pot_new

TAU      BZINT= POINTS  NKTAB= 250

ENERGY   GRID={3}  NE={100}
         ImE=0.002 Ry   EMIN=0.4 EMAX=1.0 Ry

TASK     BSF
         NK = 100    KPATH = 1
```

`KPATH` picks one of SPR-KKR's standard paths for the lattice; `NK` is the total number of k-points along it. Keep the `TAU` line: without it, SPR-KKR has no room for the path and stops with `IK > NKTABMAX`. A small `ImE` gives sharp bands.

On a plane of k, at one energy (here E<sub>F</sub>), centred on Γ at k<sub>z</sub> = 0.25 (2π/a):

```text
ENERGY   GRID={3}  NE={1}
         ImE=0.002 Ry   EMIN=0.81631 EMAX=0.81631 Ry

TASK     BSF
         NK1 = 60    K1 = {0.5, -0.5, 0.25}
         NK2 = 60    K2 = {-0.5, 0.5, 0.25}
         KA = {-0.5, -0.5, 0.25}
```

KA is one corner of the plane and K1, K2 the corners next to it: SPR-KKR samples k = KA + s₁(K1 − KA) + s₂(K2 − KA) for s₁, s₂ from 0 to 1. KA is 0 when not given. If K2 − KA is not perpendicular to K1 − KA, SPR-KKR makes it so.

For ordered FeCo (2 sites), the path above takes 4 s and the 60 × 60 plane a few seconds. The CPA alloy FeRh with 80 × 79 points takes under a minute.

## The plot

- **Along a path**:
  - A(k, E) is shown as a heatmap against E − E<sub>F</sub> in eV.
  - The path's corners from the file are ticks along the x axis, each with a line down the axes. A corner where the path jumps is named `X|M`. SPR-KKR's own names are used (`GG` = Γ, …).
  - E<sub>F</sub> is dashed at zero. The x axis is the distance along the path in 2π/a, as SPR-KKR writes it.
- **On a plane**:
  - The axes are the coordinates of k along the plane's two edges, K1 − KA and K2 − KA, in 2π/a and drawn to equal scale. They are measured from Γ, so a plane centred on Γ runs from −0.5 to 0.5 with Γ at 0.
  - The title gives the energy and, for a plane that does not pass through Γ, the point at the axes' (0, 0), e.g. "through (0, 0, 0.25)".
  - SPR-KKR 9 writes KA in the `.bsf`. SPR-KKR 8.6 does not, but it prints KA in its output. CView looks beside the `.bsf` for that output: the file that names the `.bsf` and has the same K1. If no such output is there, KA is taken as 0 and a note says so. That is wrong if the input set KA, so keep the output beside the `.bsf`.

The values are drawn as SPR-KKR writes them, in its own (arbitrary) units. The colour scale is a view choice and changes no data. Values that a log scale cannot show (zero, or the small negative numbers a spin channel can have) are left blank, as matplotlib leaves them.

## What to show

- **Total**: the whole spectral function.
- **Spin up | down**: spin up and spin down side by side, sharing the energy axis and one colour scale.
- **Spin up**, **Spin down**: one channel. In the file, channel 2 is spin up and channel 1 spin down: in ferromagnetic FeCo, the filled majority d-bands are in channel 2.
- **σx, σy, σz**: the spin polarisation from `*_spol.bsf`, on a diverging colour map centred on zero. Red is positive, blue negative. This shows majority and minority bands in one panel without them hiding each other.
- **lx (orbital)**, **Gx (toroidal)**, **αx (current)**, and their y and z: the 9.7 observables, drawn in the same way.
- **Site**: all sites summed, or one site. A CPA site is named by its types and concentrations, e.g. `Fe0.5Rh0.5`.

A non-relativistic run (IREL = 1) has identical spin channels, so they are not offered.

## Colour scale

- **Log scale** (the default) spans **Decades** below the largest value shown. Spectral peaks are much higher than the background, so a log scale shows both. It opens with as many decades (1 to 3) as lie between the background and the highest peak of the file, so the colours go to the bands.
- **Linear scale** puts the top colour at **Top at %** of the largest value shown. A polarisation is always linear, from −top to +top.
- **Colours**:
  - **Default** is the style's `image.cmap` for A(k, E) (matplotlib's viridis unless the style sets one) and `RdBu_r` for a polarisation.
  - Any of matplotlib's maps can be picked instead, with **Reversed** for its `_r` form. The colours are matplotlib's own tables.
- **E − E_F from … to …** sets the energy window. The colour scale follows the largest value inside it.
- **E_F (Ry)** sets the energy zero; **File E_F** goes back to the file's.

## Style and saving

The plot follows the same [matplotlib style](dos.md#plot-style) as the DOS and band windows. The figure size is the style's `figure.figsize`. The colour bar stands beside the axes, as high as they are.

- **Save Figure…** writes PDF, SVG or PNG. In PDF and SVG the map is an image at the style's `savefig.dpi`, with the axes, text and colour bar as vectors. This is what matplotlib does with `rasterized=True`.
- **Export Data…** writes every channel at every grid point as CSV, summed over sites and per site: the k (or k₁, k₂) coordinate, then E − E<sub>F</sub> in eV.
- **Matplotlib Script…** writes a Python script and the map beside it (`name.map.csv`: x in the first row, y in the first column). It draws the same figure with `pcolormesh(…, shading="nearest")` and `fig.colorbar`, in the same style, with the same colour scale.
