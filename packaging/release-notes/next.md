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
- A band run that does not agree with its self-consistent run is explained in
  the System Log (often a missing `LMAXMIX`).
