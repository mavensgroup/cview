### New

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
  the window, and oblique cells (hexagonal, for example) were drawn as
  rectangles, so round atoms looked like ellipses. Miller planes are now
  turned so that a lattice vector lies level.
- **Exported charge density slices are ready to use:** they were a 22-inch
  page with tiny labels and wide empty bands. Now the size comes from the plot
  style, the page is cut to the slice, axes have round numbers, and the colour
  bar names the quantity and its unit.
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
- **Charge density slices:** no stray black lines between the atoms.
