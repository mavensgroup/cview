# Post-processing

The **Post-process** menu holds the tools that read what a DFT run wrote, as opposed to the [Analysis](analysis.md) tools, which work from the loaded structure alone. Its entries are grouped in labelled sections:

| Section | Entry | Reads |
| :--- | :--- | :--- |
| **Volumetric** | [Charge Density…](charge_density.md) | VASP `CHGCAR` (charge and magnetization density), `LOCPOT` (local potential) and `ELFCAR` (ELF), XSF (`*.xsf` 3D datagrid), Gaussian Cube (`*.cube` / `*.cub`), and Quantum ESPRESSO `pp.x` `filplot`, with difference mode, 2D slices and 3D isosurfaces |
| **Electronic** | [Density of States…](dos.md) | VASP `DOSCAR` or `vasprun.xml`, Quantum ESPRESSO `dos.x` (`*.dos`) / `projwfc.x` (`*.pdos_tot`, `*.pdos_atm#…`), SPR-KKR `*.dos`: total, per atom type, per atom and per orbital, spin-resolved |
| | [Band Structure…](bands.md) | VASP `vasprun.xml`, `EIGENVAL`, `PROCAR`; Quantum ESPRESSO bands XML (`data-file-schema.xml` / `<prefix>.xml`) and `bands.x` output (with `projwfc.x` fat bands): bands along the k-path, spin-resolved, fat bands per atom type, chosen atoms and orbital, and spin direction in VASP spin–orbit runs |
| | [Bloch Spectral Function…](bsf.md) | SPR-KKR `*.bsf`: A(k, E) along the k-path or on a plane of k, total, per spin, spin polarisation, per site |
| | [Fermi Surface…](fermi.md) | BXSF band grids (Quantum ESPRESSO, vaspkit, Wannier90): the surface in the Brillouin zone, by band or Fermi velocity, both spins, electron count |

See [To Do](../todo.md) for upcoming post-processing tools.
