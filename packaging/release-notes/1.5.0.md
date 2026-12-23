### New

- **Density slices are publication figures.** The 2D page of the Charge
  Density window is drawn anew, in your matplotlib style, and shows exactly
  what it saves (PDF, SVG, PNG):
  - planes through any **three atoms**, besides faces and (h k l) planes, and
    views larger than one cell;
  - contours at round values, with the values on the lines if you like,
    negative ones dashed;
  - a colour scale that stays the same as the plane moves and is not used up
    by the nuclei, logarithmic if you like, or with ends you type;
  - cubic interpolation between grid points; position and value under the
    pointer;
  - **Matplotlib Script**, which draws the same figure with matplotlib.

  The font sizes and line width for slices in Preferences are gone: the plot
  style sets them.

- **All plots are ready for a paper as they come out** (DOS, bands, spectral
  functions, XRD, density slices), in any matplotlib style:
  - fat bands are smooth ribbons whose width is the weight, instead of dots;
    where a band has two characters both show;
  - the legend moves above the axes where it would cover a curve; margins fit
    the labels, and labels fit the page;
  - each DOS curve has a light fill, the total stands behind the others, the
    axis starts at zero, and empty energies are left out;
  - the colours of a spectral function start at its background, and E_F is
    white on dark maps;
  - k-path corners are light guide lines, symbols (*E*, *k*, *ρ*) are italic,
    and the strongest XRD peak always keeps its (h k l).

  Matplotlib scripts draw the same. Their fat-band data file is now
  `name.ribbon.csv` (it was `name.scatter.csv`).

- **Local potential and ELF:** the Charge Density window reads VASP `LOCPOT`
  (in eV) and `ELFCAR`, with spin up, spin down, their average and
  difference. Before, both were divided by the cell volume and their second
  spin grid was taken for a magnetization.

### Changed

- The Symmetry and Band Path pages of the Analysis window search in the
  background, so the window stays usable on a large cell. For more than 500
  atoms they wait for **Find Space Group** / **Find Band Path**, because the
  search can take minutes there and cannot be stopped once started.

### Fixed: numbers that were wrong

- **Charge density, Miller-plane slices:** the density was drawn shifted
  within the plane (by half the cell in a cubic crystal), so it did not lie
  under its atoms, and in cells that are not orthogonal the wrong plane was
  sampled. Figures and `.npy` data exported from an (hkl) slice by earlier
  versions should be made again.
- **Charge density, XY / XZ / YZ slices:** the slice was the grid plane below
  the chosen position, and was stretched by one grid step against its atoms
  and axes.
- **Charge density slices are drawn to scale:** they were stretched to fill
  the window, and oblique cells were drawn as rectangles, so round atoms
  looked like ellipses.
- **Non-collinear `CHGCAR`:** the magnetization shown was m_x; it is now the
  component along the spin axis.
- **Void analysis:** the largest sphere could be too small by several
  hundredths of an Å, and in strongly sheared cells far off. It no longer
  depends on the grid or on the cell that describes the crystal.
- **Shortest periodic distance, bond counts in the bond rules, bond-valence
  roles:** right in strongly sheared cells too, and bond counts right in
  small cells with long cutoffs.
- **XRD:** the form factor of Pu was that of Np⁴⁺. Cells longer than about
  50 Å along one axis (slabs) no longer lose their high-angle peaks.
- **DOSCAR:** integrals (electrons per type, moments) use the exact energy grid
  instead of energies rounded to 0.001 eV; they change by up to about 0.3 %.
