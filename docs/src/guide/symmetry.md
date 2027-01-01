# Symmetry Analysis



The Symmetry module identifies the underlying crystallographic space group of the loaded structure. It is essential for reducing computational cost in DFT calculations and validating experimental structures.

## Algorithmic Implementation

CView utilizes the **Moyo** library (a Rust ecosystem equivalent to Spglib) to perform symmetry determination. The analysis pipeline proceeds as follows:

1.  **Lattice Standardization**: The internal `Structure` (Cartesian coordinates) is converted into a `Moyo::Cell`, utilizing the lattice vectors as columns of a $3\times3$ matrix.
2.  **Coordinate Transformation**: Atomic positions are transformed from Cartesian ($r_{cart}$) to Fractional ($r_{frac}$) coordinates via the inverse lattice matrix:
    $$r_{frac} = M_{lattice}^{-1} \cdot r_{cart}$$
3.  **Symmetry Search**: The algorithm searches for symmetry operations (rotations $R$ and translations $t$) that map the crystal onto itself:
    $$R \cdot r + t \equiv r' \pmod 1$$
    where $r$ and $r'$ are atomic positions of the same species.

### Tolerance

The tolerance is how far an atom may be from its symmetric place and still count as being there. It is **0.01 Å** unless you change it in the Symmetry tab, and CView remembers your value. Symmetry analysis, the band path, the primitive/conventional conversion and the Space Group Builder all use the same one.

- A structure relaxed without symmetry, or one with rounded coordinates, is often off by about 0.001 Å. With a smaller tolerance such a structure is found as *P*1.
- A real distortion smaller than the tolerance is not seen. To study one, lower the tolerance in the Symmetry tab.
- When a looser tolerance would give a higher space group, the tab says so under the tolerance.
- Converting to the primitive or conventional cell puts the atoms exactly on their symmetric places, so they can move by up to the tolerance. The System Log gives the largest shift.

The SPR-KKR potential writer keeps its own strict tolerance of 0.0001 Å.

### Large cells

The search runs in the background: the Symmetry and Band Path pages show *Searching…* and the window stays usable. Its time grows steeply with the number of atoms (a rock-salt supercell: 512 atoms 2 s, 1,000 atoms about 30 s, and the looser-tolerance check takes twice that again), and once started it cannot be stopped. So for more than 500 atoms the pages do not search on their own: press **Find Space Group** or **Find Band Path**. For a supercell it is much faster to find the symmetry of the cell it was made from.

**Toggle Primitive/Conventional** and **Space Group & Sites** search in the background too, for a cell of any size. Space Group & Sites shows a small window with a **Cancel** button while it waits.

Up to version 1.3.7 the tolerance was fixed at 0.0001 Å.

## Outputs

The module returns a `SymmetryInfo` struct containing:

- **Space Group Number**: The International Tables for Crystallography (ITA) number (1–230).
- **International Symbol**: The Hermann-Mauguin notation (e.g., $Pm\overline{3}m$, $Fm\overline{3}m$).
- **Crystal System**: The classification (Triclinic, Monoclinic, Orthorhombic, Tetragonal, Trigonal, Hexagonal, or Cubic).

## Usage Reference
This analysis is performed "read-only" regarding the structure; it calculates descriptors without altering the atomic coordinates of the active tab.

A structure without atoms, or with a cell of zero volume, has no symmetry to find: the tab says so.
