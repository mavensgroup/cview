### New: post-processing of DFT runs

The **Post-process** menu reads what a calculation wrote:

- **Density of states** from VASP (`DOSCAR`, `vasprun.xml`), Quantum ESPRESSO
  (`dos.x`, `projwfc.x`) and SPR-KKR (`*.dos`): total, per atom type and per
  orbital, for both spins. VASP and Quantum ESPRESSO also per chosen atom.
- **Band structure** from VASP (`vasprun.xml`, `EIGENVAL`, `PROCAR`) and Quantum
  ESPRESSO (`pw.x`, `bands.x`), with fat bands and named path corners.
- **Bloch spectral function** from SPR-KKR (`*.bsf`), along a path or on a plane
  of k.
- **Charge density** now also from XSF, Gaussian Cube and `pp.x` files.

The density of states, band structure and spectral function plots follow
matplotlib styles, and export the figure, the data and a matplotlib script that
redraws it.

### New: LAMMPS molecules

Molecules and bonds are read from LAMMPS data files, with line and backbone
views and colouring by molecule.

### Please check results from earlier versions

Versions up to 1.3.7 could give wrong results without a warning. Export or open
these again:

- **Band-path `KPOINTS`** exported for monoclinic, base-centred orthorhombic or
  face-centred orthorhombic crystals. The k-points could belong to a different
  primitive cell, or lie outside the Brillouin zone. For body-centred
  orthorhombic crystals only the names X/Y and R/S could be swapped.
- **POSCAR and CHGCAR with a negative scale factor.** It is the cell volume, but
  was used as a factor, so the cell had the wrong size.
- **CIF files** with rounded coordinates such as `0.3333`, with several
  structures in one file, with a space-group symbol but no symmetry operations,
  in rhombohedral axes, or with wrapped rows. Atoms could be doubled, missing or
  mixed between structures. Check the number of atoms and the formula.

### Changed

- The symmetry tolerance is now 0.01 Å (it was 0.0001 Å) and is set in the
  Symmetry tab. Relaxed structures that were found as P1 now give their real
  space group. Lower it to see a distortion smaller than that.
- macOS: the download is for Apple Silicon with macOS 15 or newer. 1.3.7 was the
  last version for Intel Macs.
- Symmetry, band path, void analysis, cell conversion and Space Group & Sites
  are off for OVF meshes and LAMMPS molecular systems, which are not crystals.
  On an OVF mesh the symmetry search used to freeze CView.
- Damaged or empty files give an error message instead of closing CView.
- If CView closes unexpectedly, it saves what happened in `crash.log` and says
  where at the next start. Please send that file with a bug report (see
  Installation → Troubleshooting).

