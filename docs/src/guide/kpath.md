# High symmetry _k-points_ and _k-path_

Electronic structure calculations (Band Structures) requires sampling the energy eigenvalues along specific high-symmetry lines in the first Brillouin Zone. This module automates the generation of these paths.

## Implementation

### 1. Brillouin Zone Standardization
The code relies on the **Moyo** library to first determine the Bravais lattice type (e.g., FCC, BCC, HEX). This step is crucial because the definition of "High Symmetry Points" depends entirely on the lattice symmetry.

### 2. High Symmetry Points
CView implements standard K-point definitions (typically following the **Setyawan-Curtarolo** convention).
* **Input**: Real space structure.
* **Transformation**: Converted to Primitive Reciprocal space.
* **Mapping**: Standard points (e.g., $\Gamma = [0,0,0]$, $X = [0, 0.5, 0]$) are generated based on the detected space group.

### 3. Path Generation
The module generates two data sets:
1.  **Linear Path**: A sequence of k-points (e.g., $\Gamma \rightarrow X \rightarrow W \rightarrow K \rightarrow \Gamma$) for band structure plotting.
2.  **Wireframe**: A list of Cartesian line segments representing the edges of the first Brillouin Zone, used for 3D visualization in the UI.

### Which cell the k-points belong to

Fractional k-points only mean something together with a cell: the same numbers used with another cell are other points. CView writes the exported `KPOINTS` for a cell you can save:

- If the structure shown is already primitive, the points are for **that cell, as it is**.
- If not, they are for the primitive cell from `Structure → Toggle Primitive/Conventional`. Switch to it, save it as the `POSCAR`, and use the two together. The Band Path tab reminds you of this.

The first line of the exported file says which of the two it is.

The points themselves are the Setyawan–Curtarolo ones. Their tables assume a certain choice of axes: sorted lengths for orthorhombic cells, and a reduced cell for C-centred monoclinic ones. CView makes that choice internally and then converts the points to your cell, so any setting of the axes gives the same path.

> **Check older exports.** Up to version 1.3.7, `KPOINTS` files for monoclinic and base-centred orthorhombic crystals could be in the axes of a different primitive cell than the one CView gave, and some points of face-centred orthorhombic and C-centred monoclinic crystals were in the wrong place. For body-centred orthorhombic crystals the names X/Y and R/S could be swapped. Export these again before you rely on them.

### Coordinate Systems
The internal logic handles the matrix multiplication to convert between:
* **Fractional Reciprocal Coordinates**: Used for DFT inputs (e.g., KPOINTS file).
* **Cartesian Reciprocal Coordinates**: Used for the 3D wireframe visualization in CView.
