### New

- **Bands and density of states in one figure** (Band Structure window →
  **Density of states**): one energy axis, and the same colour for the same
  atom type, orbital or spin in both panels. CView finds the DOS of the
  self-consistent run, or of a run in a DOS folder, by itself. Saved as PDF,
  SVG, PNG or a matplotlib script, in your plot style.
- **Band gap:** size, direct or indirect, where the band edges are, the
  smallest direct gap, the gap of each spin channel, and effective masses.
  Filled bands are counted from the electrons, not guessed from E_F, and
  CView says when the k-mesh shows a smaller gap than the path. **Mark band
  gap** draws it; **VBM** measures energies from the valence band's top.
- **Fermi surfaces** (Post-process → Fermi Surface) from BXSF files of
  Quantum ESPRESSO, vaspkit, Wannier90 and others: each band's surface cut at
  the first Brillouin zone, both spins together, coloured by band or by Fermi
  velocity, at E_F or off it. The filled part of each band, the electron count
  and the spin moment are given. Figures in your plot style.
- **Profiles and work functions** (Charge Density window → **Profile**): the
  planar and macroscopic average of a density, potential or difference, and
  the values along the line between two atoms. For a slab's potential the
  vacuum level on each side, work function, ionisation energy and electron
  affinity, with a warning when the vacuum is not flat (as when the file was
  written with `LVTOT` instead of `LVHAR`).
- **Bonds** in density slices, and **moment arrows** in the 3D page of the Charge
  Density window.
- E_F for a band run is also found in a self-consistent run that left only an
  `OUTCAR`.
- A band run that does not agree with its self-consistent run is explained in
  the System Log (often a missing `LMAXMIX`).

### Changed

- matplotlib's DejaVu fonts come with CView: figures in its default and
  SciencePlots styles look the same on Windows, macOS and Linux.

### Fixed

- **Quantum ESPRESSO potentials and ELF** from `pp.x` (`plot_num` 1, 2, 8, 11,
  12) were read as charge densities, with a wrong unit and scale. Potentials
  are now in eV. Cube files of them are recognised by name.
