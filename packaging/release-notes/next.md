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
- Damaged or empty files give an error message instead of closing CView.

