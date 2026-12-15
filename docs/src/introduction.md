# CView: Crystal Structure Visualization & Analysis

![License](https://img.shields.io/badge/license-MIT-blue.svg)
![Language](https://img.shields.io/badge/rust-1.75%2B-orange.svg)
![GTK4](https://img.shields.io/badge/Toolkit-GTK4-46a946?logo=gtk&logoColor=white)
![Linux](https://img.shields.io/badge/Linux-FCC624?logo=linux&logoColor=black)
![Windows](https://img.shields.io/badge/Windows-fcc624?logo=microsoft&logoColor=white)
![macOS](https://img.shields.io/badge/macOS-fcc624?logo=apple&logoColor=black)

**CView** is a high-performance crystallographic tool written in **Rust** and **GTK4**. It bridges the gap between structure visualization and *ab-initio* calculation setup (VASP, QE, SPRKKR).

>[!TIP]
>**Quick Start**: Download pre-built binaries for Linux, macOS, or Windows from the [**Releases Page**](https://github.com/mavensgroup/cview/releases/latest). See [Installation](installation.md) for details.

>[!IMPORTANT]
>This version of `CView` is built on **GTK4**, which primarily utilizes the CPU for rendering.<br>
>While the engine is optimized, it is designed for **crystal structures** (unit cells, supercells, slabs). It handles systems up to $\approx 5000$ atoms with ease, but it is **not suitable** for visualizing massive biological macromolecules (e.g., proteins, DNA) containing millions of atoms.<br>
>The largest molecule we have tested is of $6000$ atoms core shell polymer.

>[!TIP]
>CView is not just a viewer; it is a **pre-calculation validator**. It focuses on Reciprocal Space and Geometric consistency to prevent wasted CPU hours on incorrect VASP/QE inputs.

![Screenshot of CView](images/screenshot_main.png)

---

##  Why CView?

| Feature | Description |
| :--- | :--- |
| **Fast & Lightweight** | Built on Rust/GTK4. The main viewer needs no GPU; the 3D charge density view and the trajectory player use OpenGL 3.3, which any laptop from the last decade provides. |
| **Analysis First** | Dedicated tools for [K-Paths](guide/kpath.md), [Slabs](guide/slabs.md), and [Void Analysis](guide/voids.md). |
| **DFT Ready** | Native support for VASP (including every step of a `vasprun.xml`), Quantum Espresso and SPRKKR. LAMMPS dumps are read too — a dump is the same box-plus-coordinates trajectory data as the others, just from a classical-MD code, so it reuses the same reader rather than widening CView's scope. With the data file's bonds, polymers can be shown as backbone tubes or lines, coloured by molecule. Relaxations and MD runs play back in the [Trajectory Player](guide/visualization.md#trajectories-relaxation-and-md). |
| **Magnetism** | Moments from VASP, Quantum Espresso, magnetic CIF and mumax3/OOMMF files shown as colour-coded arrows; build antiferromagnetic cells from a propagation vector and write the `MAGMOM` / `starting_magnetization` for the calculation. See [Magnetism](guide/magnetism.md). |
| **Publication Quality** | Export high-resolution PNG, PDF, and SVG figures with Cairo-based rendering, and journal-ready [3D charge density figures](guide/charge_density.md#3d-isosurfaces) at a physical size and dpi, with [DFT+U orbitals](guide/charge_density.md#orbital-glyphs-dftu) drawn on their atoms. |

---

## Documentation Overview

This manual is divided into three parts:

1.  **[Installation](installation.md)**: Get CView running on Linux, Windows, or macOS.
2.  **[User Guide](guide/analysis.md)**: Deep dive into the scientific methodology.
    * **[K-Path Visualization](guide/kpath.md)**: Brillouin zone construction and HSP selection.
    * **[XRD Simulation](guide/xrd.md)**: Structure factors and powder diffraction patterns.
    * **[Surface Slabs](guide/slabs.md)**: Creating vacuum-padded slabs for surface science.
    * **[Post-processing](guide/postprocess.md)**: DFT output files: [Charge Density](guide/charge_density.md) (CHGCAR slices and isosurfaces)
    * **[Magnetism](guide/magnetism.md)**: Magnetic moments, ordered cells and spin textures
3.  **[Tutorials](tutorials)**: To Do.

---

## Quick Start

Get up and running in seconds.

### Clone and Run
```bash
git clone https://github.com/mavensgroup/cview.git
cd cview
cargo run --release
```
See the [Installation Page](installation.md) for detailed OS-specific instructions.

---

## Supported Formats

Format | VASP | Quantum Espresso | SPRKKR | CIF / XYZ | PDB | LAMMPS dump / data |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Read** | 🟢 | 🟢 | 🟢 | 🟢 | 🟢 | 🟢 |
| **Write** | 🟢 | 🟠 | 🟠 | 🟢 | 🟢 | — |

---

## Links

>[!WARNING]
>This is a beta release. While the core functionality is operational, the software may contain incomplete features, bugs, or unstable behaviour.

Contributions from testers and developers are welcome.

- [Source Code](https://github.com/mavensgroup/cview)
- [Bug Report](https://github.com/mavensgroup/cview/issues)
- [PR](https://github.com/mavensgroup/cview/pulls)


## License & Citation

**CView** is open-source software licensed under the **MIT** Licence.

If you use CView in your research, please cite the paper:

> Banerjee, R. (2026). *CView*: a Rust-based integrated environment for inorganic crystallographic analysis and high-fidelity visualization. *J. Appl. Cryst.* **59**(6). [https://doi.org/10.1107/S1600576726009003](https://doi.org/10.1107/S1600576726009003)

```bibtex
@article{Banerjee2026CView,
  author    = {Banerjee, Rudra},
  title     = {{CView}: a {Rust}-based integrated environment for inorganic
               crystallographic analysis and high-fidelity visualization},
  journal   = {Journal of Applied Crystallography},
  volume    = {59},
  number    = {6},
  year      = {2026},
  publisher = {International Union of Crystallography (IUCr)},
  doi       = {10.1107/S1600576726009003}
}
```
