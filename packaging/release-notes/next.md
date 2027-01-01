### New

- **Move atoms with the mouse:** hold `Ctrl` and drag an atom, alone or with
  the rest of the selection. The distance moved and the nearest atom are shown
  as you go; `Esc` calls it off, and each move is one step of Undo.
- **Measurements on five or more atoms:** centroid, distances and the
  least-squares plane. Buttons beside Structure Info give distances, angles,
  dihedral angles, all pairs, the centroid or the plane of the selected atoms.
  Selected atoms carry their letter (A, B, C…) on the structure.

### Changed

- **Toggle Primitive/Conventional** and **Space Group & Sites** look for the
  symmetry in the background: a large supercell no longer freezes the window.
- CView can be installed on Windows with `winget install
  MAVENsResearchGroup.CView`.

### Fixed

- **The y axis arrow pointed the wrong way** in the main view and in exported
  figures: it was upside down compared with the atoms, which were right.
  Figures that show the axes should be exported again.
- **Default Atom Scale** and **Default Bond Radius** in Preferences had no
  effect.
- Clicking where one atom covers another selected the one behind.
- The Scale and Radius sliders kept the values of the previous tab.
- Structure Info scrolled sideways after a wide line and hid the beginning of
  the others.
