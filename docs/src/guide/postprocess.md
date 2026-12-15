# Post-processing

The **Post-process** menu holds the tools that read what a DFT run wrote, as opposed to the [Analysis](analysis.md) tools, which work from the loaded structure alone. Its entries are grouped in labelled sections:

| Section | Entry | Reads |
| :--- | :--- | :--- |
| **Volumetric** | [Charge Density…](charge_density.md) | VASP `CHGCAR` (charge and magnetization density), with difference mode, 2D slices and 3D isosurfaces |
| **Electronic** | [Density of States…](dos.md) | VASP `DOSCAR` or `vasprun.xml`, SPR-KKR `*.dos`: total, per atom type, per atom and per orbital, spin-resolved |
| | [Band Structure…](bands.md) | VASP `vasprun.xml`, `EIGENVAL` or `PROCAR`: bands along the k-path, spin-resolved, fat bands per atom type, chosen atoms and orbital, and spin direction in spin–orbit runs |
| | [Bloch Spectral Function…](bsf.md) | SPR-KKR `*.bsf`: A(k, E) along the k-path or on a plane of k, total, per spin, spin polarisation, per site |

Quantum Espresso bands are planned for the Electronic section; see [To Do](../todo.md).
