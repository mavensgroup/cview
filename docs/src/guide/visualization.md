# Loading & Visualization

This section outlines the core workflows for importing structure files, managing the workspace, and controlling the visual representation of crystal structures.


## File Operations

### Opening Files
To load a structure, navigate to `File → Open (Ctrl + O)` in the application menu. CView utilizes the native file chooser of your operating system to ensure a familiar experience.

**Supported Formats:**
CView automatically detects the file type based on extension and content. You can open the following formats:

| Format | Extensions | Description |
| :--- | :--- | :--- |
| **CIF** | `.cif` | Standard Crystallographic Information Files. |
| **Magnetic CIF** | `.mcif` (or a `.cif` with magnetic operations) | Magnetic space-group operations and site moments, shown as arrows. See [Magnetism](magnetism.md). |
| **VASP** | `POSCAR`, `CONTCAR`, `.vasp` | Standard VASP structure inputs and outputs. Magnetic moments are read from an `INCAR` or `OUTCAR` in the same folder. |
| **VASP run** | `vasprun.xml` (any name; recognised by content) | Every ionic step of a relaxation or MD run, with its energy and largest force, and its magnetic moments. |
| **Quantum Espresso** | `.in`, `.out`, `.pwi`, `.qe` | Inputs, and every geometry of a relax, vc-relax or MD output (starting with the input structure), with energies, forces and magnetic moments. |
| **LAMMPS** | `.dump`, `.lammpstrj`, `.dat`, any name starting with `ITEM: TIMESTEP` | Text dumps: wrapped, scaled or unwrapped positions; orthogonal or triclinic boxes; every frame. Species come from an `element` or `mass` column, else from a data file beside the dump, otherwise atoms are shown as `Type n`. A `mol` column is read. See [Molecular systems](#molecular-systems-lammps). |
| **LAMMPS data** | `.data`, `.lmp`, `.lammps`, `.dat`, `data.*` (recognised by content) | `read_data` files: box, atoms (styles atomic, charge, bond, angle, molecular, full; image flags applied), masses (giving the elements) and bonds. Coefficients, angles, dihedrals and impropers are skipped. |
| **SPR-KKR** | `.pot`, `.pot_new`, `.sys` | Munich SPR-KKR potential and system files. Chemical disorder (CPA sites with several occupants) is read as mixed sites and written back as CPA sites. Reading needs nothing extra (`.pot`, `.pot_new`, `.pot_out`). Writing uses CView's own writer by default; set the environment variable `CVIEW_PYTHON` to a Python that has ase2sprkkr to write with ase2sprkkr instead — an optional improvement, never a requirement (see [Building Structures](building.md#exporting-a-disordered-alloy-to-spr-kkr)). |
| **XYZ** | `.xyz` | Cartesian coordinates (Standard and Extended XYZ, including a `magmoms` column). |
| **OVF** | `.ovf`, `.omf`, `.ohf` | Magnetization textures from mumax3, OOMMF and Spirit (OVF 1.0 and 2.0, text or binary), one arrow per mesh cell. See [Magnetism](magnetism.md#ovf-files-mumax3-oommf-spirit). |
| **PDB** | `.pdb`, `.ent` | Protein Data Bank records. Reads the `CRYST1` cell, `ATOM`/`HETATM` sites, occupancies and formal charges; the first `MODEL` only. Files without a real cell load as non-periodic molecules. |

**What CView does with special cases:**

- **CIF with several structures** (several `data_` blocks): the first block with a cell and atoms is opened. The System Log lists the others.
- **CIF with a space-group symbol or number but no symmetry operations**: the operations are taken from the symbol. If the symbol does not say which origin or setting is meant, CView picks the one that agrees with the chemical formula in the file, and the System Log says which one it used.
- **CIF coordinates rounded to a few digits** (`0.3333` for 1/3): an atom within 0.05 Å of a symmetry element is put on it, so it is not doubled.
- **POSCAR/CHGCAR with a negative scale factor**: it is the cell volume in Å³, as in VASP.
- **A file that is damaged or has no atoms**: CView says what is wrong and opens nothing.

>[!NOTE]
>**Why LAMMPS, in a DFT-oriented tool?** A LAMMPS dump is, at its core, the same data CView already parses for every other trajectory: a box plus a per-atom coordinate list, one frame after another — structurally the same problem as an Extended XYZ trajectory or a QE `vc-relax` log, just with LAMMPS's own column layout. Reading it slots into the trajectory machinery built for `vasprun.xml`/QE/MD output rather than opening a new area of the code. CView does not run LAMMPS, reads no force-field parameters (only the bond list and masses of a data file), and writes no LAMMPS input — it is a geometry viewer for a dump file someone already produced, exactly as it is for a VASP or QE run.

### Trajectories (Relaxation and MD)

Files with several frames — `vasprun.xml`, Quantum Espresso relax/MD output, LAMMPS dumps — open as one structure in the main view: the **first** or **last** frame, set in `Preferences → General → Relaxation / MD files open at`. All frames are kept. A series of OVF magnetization snapshots (mumax3, OOMMF, Spirit) is a trajectory too, and opens at the snapshot you chose; see [Magnetism](magnetism.md#snapshot-series-movies).

`Structure → Trajectory Player… (Ctrl + Shift + P)` plays them in a separate window drawn on the GPU:

* Play, step and jump with the buttons or **Space**, **, / .** (or **← / →**), **Home / End**; set the speed in frames per second.
* For relaxations, the energy of every step is plotted under the view (click to jump), with the energy, ΔE and largest force of the current step on screen. Without energies (an OVF series), the plot shows the mean moment ⟨m_x⟩, ⟨m_y⟩, ⟨m_z⟩ per frame instead, and the simulation time is shown. On a magnetization mesh the plot also shows the topological charge **Q** per frame (dashed, on its own axis at the right), so nucleation and annihilation show up as steps; see [Topological charge](magnetism.md#topological-charge-and-skyrmion-radius).
* **View x / y / z** looks down a Cartesian axis and refits the view. **Tilt** looks at the film from 55° off its normal (the far edge away from you), the usual angle for skyrmion figures, and refits. A magnetization mesh opens in this view; other trajectories open in the main view's orientation.
* When the frames carry magnetic moments, a row of moment controls appears: **Arrows** on/off, **Length**, **Width**, and **Colour** (*Direction*: hue from the in-plane angle, white at +z, charcoal at −z, as in mumax3; *m_z (rainbow)*; *m_z (blue–white–red)*; *Up / down*; or one colour; see [Magnetism](magnetism.md#showing-the-moments)). Direction and the m_z scales get a colour legend in the bottom-right corner. For a magnetization mesh there are also **Every** (an arrow on every n-th cell in the plane, the arrows growing to match) and **Colour map** (every cell drawn as a flat tile in its moment's colour, faded towards the background so the arrows on top, in full colour, stand out; on a film several cells thick only the layer facing you is tiled). A large mesh opens with the colour map on and the arrows thinned to about 24 along the longest side, which stays readable when the film is tilted. The view is antialiased.
* **Show in Main View** copies the current frame into the main window for measurements, analysis and vector export; **Undo** restores the previous structure.
* **Save Image…** writes the 3D view as a PNG at twice the window's resolution, supersampled, with the colour legend.
* A single OVF snapshot opens in the player too, without the transport controls, the plot or Show in Main View, for the tilted view and its Q and R readout.

### Molecular systems (LAMMPS)

A polymer melt or a solvated system of tens of thousands of atoms is unreadable as balls and sticks, and its bonds are not a matter of distance: the force field defines them. CView takes them from the LAMMPS **data file**:

* **Opening a dump** looks in the same folder for a data file with the same number of atoms (`*.data`, `*.lmp`, `*.lammps`, `*.dat` or `data.*`; one with the dump's name wins, then the newest). Its masses name the elements of a dump that has only `type`, and its bonds are drawn instead of searching for neighbours. The System Log says which file was used. If the data file is elsewhere, use `File → Load LAMMPS Topology…` with the dump's tab open (this resets the tab's undo history, as opening a file does). The atom IDs must match the dump's.
* **Opening a data file** on its own shows the system it describes.
* **Molecules** are the bonded pieces of the system. The molecule ID column is used only when there are no bonds: files disagree on what it means (CHARMM-GUI writes the residue number there, the same in every chain).
* **Whole molecules.** Positions in a dump are wrapped atom by atom, which cuts chains at the box faces. CView moves atoms by box vectors so that every molecule is whole, then each molecule so that its centre is in the box. With bonds this follows the bond graph; with only molecule IDs, neighbouring atoms in the file with the same ID. Every frame is treated the same way, so the Trajectory Player shows whole molecules too. Periodic images are not drawn.

A tab with a topology has a **Molecules** group at the top of the element list in the sidebar:

| Control | What it does |
| :--- | :--- |
| **Show: Atoms** | Ball and stick, with the file's bonds. |
| **Show: Lines** | Bonds only, as thin lines in the colours of their two atoms; atoms without bonds (ions) as dots. The fastest view of a large system. |
| **Show: Backbone tube** | A smooth tube along each chain: the longest path through its non-hydrogen atoms. Side groups are left out; molecules too small for a backbone (fewer than 6 heavy atoms: water, ions, small solvents) are drawn as lines. Tube thickness follows the bond radius under Appearance. |
| **Colour by molecule** | One colour per molecule (64 colours, repeating), for atoms, lines and tubes. |
| **Hide hydrogens** | Leaves hydrogens and their bonds out. |

Systems above 2000 atoms open with chains as tubes (or lines when there are no chains) and colour by molecule. Picked atoms are ringed in the Lines and Backbone views.

**What still means something.** Positions are in the dump's length unit (Å for `units real` and `metal`, σ for `lj`), so distances, angles and bond lengths measured in CView are real. The crystallographic analyses (symmetry, band path, XRD, bond valence, Bravais lattice, voids) assume a crystal: on an amorphous MD box their results say nothing. The Trajectory Player uses the file's bonds but draws balls and sticks only.

### Tab Management
CView uses a tabbed interface to handle multiple structures simultaneously. The application employs a **smart loading strategy** to keep the workspace clean:

* **Replacement Mode:** If the current active tab is empty (labelled "Untitled" with no structure), opening a file will replace this tab.
* **New Tab Mode:** If a structure is already loaded, the new file will open in a separate, closable tab.

>[!NOTE]
>Upon successfully loading a file, the application logs the event in the **Interaction Log** and automatically refreshes the **Sidebar** to display the atom list for the new structure.

### Saving & Exporting

#### Saving Data
To convert a loaded structure into a different format, use `File → Save As (Shift+ Ctrl+ S)`. The output format is determined by the selected file filter in the dialog.

##### Available Output Formats:

- CIF (*.cif)
- VASP POSCAR (POSCAR, *.vasp)
- SPR-KKR Potential (*.pot)
- Quantum Espresso Input (*.in)
- XYZ (*.xyz)
- PDB (*.pdb)

>[!NOTE]
>A structure with magnetic moments keeps them in some formats: a saved **POSCAR** also gets the `ISPIN`/`MAGMOM` tags in an `INCAR` beside it (only when there is none), **Quantum Espresso** input gets one species per moment with `starting_magnetization`, and **XYZ** gets a `magmoms` column. CIF output does not carry moments. See [Magnetism](magnetism.md#writing-the-moments-for-dft).


## Visualization Controls
Once a structure is loaded, the View menu provides tools to orient and inspect the crystal lattice.

### Standard Views
Quickly align the camera to specific crystallographic axes to inspect symmetry or stacking sequences.

- View Along A: Aligns camera with the a-axis (y=−90°).
- View Along B: Aligns camera with the b-axis (x=90°).
- View Along C: Aligns camera with the c-axis (Standard Plan View).
- Reset View: Restores the default zoom (1.0) and rotation (0,0).

### Rotation Modes
You can customize the pivot point around which the camera rotates, depending on whether you are inspecting the atomic cluster or the lattice boundaries.

|Mode|Description|
|:---|:---|
|Centroid|	Rotates around the geometric centre of the atoms. Best for inspecting molecules or specific bonding environments.|
|Unit Cell|	Rotates around the centre of the unit cell box. Best for understanding the lattice boundaries relative to the origin.|

### Exporting Visuals
For publications and presentations, `CView` offers high-fidelity export options via the `File → Export (Ctrl + E)` menu.

PNG Image: Renders a high-resolution raster image (default resolution: $2000\times 1500$ pixels). Ideal for slides and quick sharing.

PDF Document: Exports the scene as a vector graphic. This is recommended for academic papers, as it allows for infinite scaling without loss of quality.

SVG Document: Exports an editable vector graphic.

---

## Advanced Appearance Controls

### Sidebar Overview

The **Sidebar** (right panel) is the primary control interface for customizing the visual representation. It contains several collapsible sections:

1. **View Controls**: Camera orientation, rotation center
2. **Appearance**: Atom size, bond thickness, colors
3. **Bond Valence**: BVS-based coloring (see [BVS Guide](bvs.md))
4. **Element Colors**: Per-element colour, transparency, and polyhedra controls; for a LAMMPS system with a topology, the **Molecules** group comes first (see [Molecular systems](#molecular-systems-lammps))

Under **Appearance**, a structure with magnetic moments also uses the **Magnetic Moments** group: show or hide the arrows, draw them without the atom spheres, set their length and choose how they are coloured. See [Magnetism](magnetism.md#showing-the-moments).

### Color Modes

CView offers two coloring schemes, accessible via the **Bond Valence** expander's **Color Mode** dropdown:

| Mode | Description | Use Case |
|:---|:---|:---|
| **Element Colors** | Standard CPK colours (C=gray, O=red, etc.) | General visualization, publication figures |
| **Bond Valence** | Heatmap based on the magnitude of BVS deviation | Identifying poorly matched coordination environments |

**Bond Valence Mode**: Colors atoms by the absolute difference between calculated and expected BVS:
- **Green**: Good agreement
- **Yellow/orange**: Increasing deviation
- **Red**: Large deviation

Selecting this mode recalculates BVS and writes a detailed report to the Structure Info panel.

See the [Bond Valence Sum Guide](bvs.md) for details on the calculation.

### Transparency Controls

Each element in the structure has an individual transparency slider in the **Atom List** section:

- **Use case**: Highlight specific atomic species by making others semi-transparent
- **Example**: In a LiCoO₂ battery cathode, make Li transparent to see the CoO₂ layers clearly

**Tip**: Combine transparency with polyhedra (see below) to visualize coordination environments.

### Bond Customization

The **Bonds** section in the sidebar controls:

- **Bond Radius**: Thickness of bond cylinders (0.12 Å, or the **Default Bond Radius** of Preferences → Appearance, where **Default Atom Scale** is too). The defaults apply to the structure on screen and to every one opened later.
- **Bond Rules…**: Which element pairs bond, and over what distance (also **View → Bond Rules…**)
- **Bond Color**: RGB picker for custom bond colors

#### Bond rules

Bonds are decided per element pair: atoms A and B are bonded when their distance $d$ satisfies $d_{\min}(A,B) < d \leq d_{\max}(A,B)$ (and $d \geq 0.4$ Å; closer atoms are overlapping or split sites). The same rules decide the bonds in the main view, the coordination polyhedra and coordination numbers, and the Trajectory Player.

The defaults are **VESTA's bond list** (K. Momma & F. Izumi, *J. Appl. Cryst.* **44**, 1272 (2011)), 914 element pairs, as distributed with pymatgen. So a structure shows the bonds a VESTA user expects: Ti–O (≤ 2.354 Å) and Ba–O (≤ 3.148 Å) in BaTiO₃ but no Ba–Ti, Fe–O in an iron oxide but no Fe–Fe. Pairs VESTA does not list are not bonded, with one exception: VESTA lists no metal–metal pairs and so draws metals and intermetallics without bonds, whereas CView bonds elements that have no listed partner in the structure by covalent radii:
$$
d \leq t \times (r_{\text{cov},A} + r_{\text{cov},B})
$$
with tolerance $t$ (default 1.15, set in Preferences and in the Bond Rules window). A Heusler alloy therefore still shows its bonds.

The **Bond Rules** window lists every element pair in the structure with:

| Column | Meaning |
|---|---|
| ✓ | Whether the pair bonds |
| Min, Max | The distance range (Å) |
| Default | Where the default comes from: *VESTA*, *covalent*, *—* (no default; the length shown is a covalent suggestion) or *edited* |
| Shortest | The shortest distance between the two elements in the structure, periodic images included |
| Bonds/cell | How many bonds the rule draws per cell |

So to bond Ba–Ti in BaTiO₃, tick the pair: the shortest Ba–Ti distance (3.471 Å) is below the suggested 3.841 Å, and the table shows the 8 bonds per cell it adds. Edits apply at once and belong to the structure (tab); only the pairs you change are stored, so substituting an element brings in its default rules. **Reset to Defaults** forgets the changes. The window follows the active tab.

---

## Coordination Polyhedra

CView can visualize **coordination polyhedra** around cation centers — a feature essential for understanding ionic and metal-oxide structures.

### What are Coordination Polyhedra?

A coordination polyhedron is the 3D shape formed by connecting the nearest-neighbor anions around a central cation. Common geometries include:

- **Tetrahedral** (CN = 4): SiO₄ in silicates
- **Octahedral** (CN = 6): TiO₆ in perovskites  
- **Cubic** (CN = 8): CsCl structure

### Accessing Polyhedra Controls

**Location**: Sidebar → **Appearance** → **Element Colors**

**Controls**:
1. **Auto-detect Polyhedra** button: Automatically enables polyhedra for elements with average coordination number 4–8
2. **Per-element checkboxes**: Manually enable/disable polyhedra for specific elements
   - Checkbox labels show the average CN (e.g., "Ti (CN 6)")
3. **Poly Opacity** slider: Adjust polyhedra opacity (5–95%; higher is more opaque). This sets the value for the current structure; the default for new tabs is in Preferences → Polyhedra.
4. **Color by** dropdown: what colours the polyhedra
   - **Element** (the central atom's colour) or **Custom color**
   - **A computed property**: coordination number, mean bond length, Baur distortion Δ, quadratic elongation ⟨λ⟩, bond-angle variance σ², or volume. A colour scale is drawn in the bottom-right of the viewport and in exported images. The scale follows the range of the polyhedra on screen; if they all share one value, the legend states it instead of drawing a gradient. Where a property is undefined for a polyhedron (⟨λ⟩ and σ² need a reference shape for that coordination number), it is drawn grey.
5. **Polyhedra report** button: writes a summary to *Structure Info*: per polyhedron type, the count, mean metrics, and how the polyhedra link (the mean number of other polyhedra each shares one vertex = corner, two = edge, three or more = face). Linkage is computed from the structure's own periodic images, so polyhedra on the cell boundary are counted correctly.

**Inspecting one polyhedron**: click the central atom of a polyhedron in the viewport. Besides the usual selection report, *Structure Info* lists its coordination number, mean and range of bond lengths, Δ, ⟨λ⟩, σ² and volume.

### Appearance (Preferences → Polyhedra)

How polyhedra are drawn is a saved preference, separate from what is shown:

- **Edges**: None, Subtle (default) or Strong. Only real polyhedron edges are drawn, not the diagonals across flat faces.
- **Default opacity**, **Back-face opacity** (faces turned away from you are drawn fainter, which keeps overlapping polyhedra readable), **Shading strength** (0 is flat), **Mute element colors**, and the **Colormap** used for property colouring.

Changes apply to the current structure immediately and are used for new tabs. Which elements are shown, the colour-by choice and the bond range belong to the structure and are not saved.

### How Polyhedra are Computed

**Algorithm** (implemented in `rendering/polyhedra.rs`):
1. Identify cation centers (user-selected or auto-detected)
2. Find nearest anion neighbors within the bond cutoff distance
3. Compute the **convex hull** of the anion positions
4. Merge coplanar vertices into single flat faces (a square face is one polygon, triangulated once)
5. Render with proper depth sorting (Polyhedra → Bonds → Atoms)

**Critical detail**: Polyhedra vertices are restricted to **anions only**. This prevents chemically meaningless polyhedra (e.g., around O in oxides).

>[!NOTE]
>The two-tier ghost system ensures polyhedra are correctly computed across periodic boundaries — ghost atoms used for coordination detection are different from those rendered visually.

### Settings

Polyhedra use the configured bond tolerance, a maximum bond-distance cap, and an internal coordination range of 4–12. The sidebar exposes element selection, auto-detection, opacity, colour-by and the bond range; Preferences exposes how polyhedra are drawn. Coordination-number filters are not exposed.

### Practical Example: BaTiO₃

In the cubic perovskite BaTiO₃:
- **Ti⁴⁺** is octahedrally coordinated by 6 oxygen atoms → **TiO₆ octahedra**
- **Ba²⁺** has 12-fold coordination → **Cuboctahedral** (can be hidden if noisy)

**Workflow**:
1. Load BaTiO₃ structure
2. Click "Auto-Detect" in the sidebar
3. Ti polyhedra appear as blue octahedra
4. Adjust transparency to see through to the unit cell

This visualization immediately reveals the corner-sharing connectivity characteristic of perovskites.

---

## Measurements

Click atoms one after the other. Each gets a letter, A, B, C… in the order you pick them, and *Structure Info* reports what their number suggests:

| Atoms | Report |
|:---|:---|
| 2 | The distance. In a crystal also the shortest distance to a periodic copy of B, if another copy is nearer. |
| 3 | The angle A-B-C and the three distances |
| 4 | The dihedral angle A-B-C-D, the two angles and the distances along it |
| 5 or more | The centroid (Å and fractional), the distances from A, and the plane through the atoms |

Distances, angles and the dihedral of up to four atoms are also drawn on the structure. The letters are left out for more than 26 atoms.

The buttons beside the *Structure Info* tab ask for one measurement of the selected atoms, whatever their number suggests. A button is greyed out while too few atoms (or too many) are selected.

| Button | Atoms | Gives |
|:---|:---|:---|
| **Distance** | 2 or more | Distances along the picking order, each with the shortest periodic one if that is shorter |
| **Angle** | 3 or more | For three atoms, the angle at each of them; for more, the angles along the picking order |
| **Dihedral** | 4 or more | Dihedral angles along the picking order |
| **All Pairs** | 2 to 50 | The distance of every pair, shortest first |
| **Centroid** | 2 or more | The centroid and each atom's distance from it: how far a cation sits off the centre of its cage, for example, when compared with the cation's position |
| **Plane** | 3 or more | The least-squares plane: its normal, the RMSD, and each atom's distance from it, positive along the normal |

Everything is measured between the copies you clicked. The normal is a Cartesian vector, not (h k l). Long lists stop after 30 lines, except **All Pairs**.

---

## Keyboard Shortcuts

| Shortcut | Action |
|:---|:---|
| `Ctrl + O` | Open file |
| `Shift + Ctrl + S` | Save structure as... |
| `Ctrl + E` | Export image (PNG/PDF/SVG) |
| `Ctrl + ,` | Preferences |
| `Ctrl + W` | Close tab |
| `Ctrl + Z` | Undo the last structure edit (delete, supercell, slab, substitution, cell toggle…) |
| `Ctrl + Shift + Z` or `Ctrl + Y` | Redo |
| `Delete` | Delete the selected atoms |
| `Ctrl + A` / `Esc` | Select all atoms / clear the selection |
| `T` | Toggle Primitive ↔ Conventional cell (canvas focused) |
| `Ctrl + Shift + C` | Matrix transformation tool |
| `Ctrl + M` | Add Miller plane |
| `Ctrl + B` | Toggle bonds |
| `Ctrl + Shift + B` | Toggle full-unit-cell/ghost display |
| `Ctrl + Shift + P` | Trajectory Player (relaxation / MD files) |
| **Mouse scroll** | Zoom in/out |
| **Left-click drag** | Rotate structure |
| **Click** an atom | Select it, or take it out of the selection |
| **Shift + drag** | Select the atoms in a box |
| **Ctrl + drag** an atom | [Move it](building.md#moving-atoms-with-the-mouse), with the other selected atoms if it is one of them; `Esc` calls it off |

---

## Performance Notes

The **main viewer** — structure loading, all analysis, Supercell/Basis/Slab, and PNG/PDF/SVG export — is CPU-based rendering using GTK4/Cairo:
- Smooth interaction up to ~5000 atoms
- Real-time rotation and zoom
- No GPU drivers required (runs on any laptop)

Two **optional** windows use OpenGL 3.3 instead, because Cairo cannot do what they need: the [3D Isosurface](charge_density.md#3d-isosurfaces) page has to depth-sort and alpha-blend overlapping translucent lobes in real time as you drag a slider, and the [Trajectory Player](#trajectories-relaxation-and-md) has to redraw every atom at interactive frame rates while scrubbing through hundreds of MD/relaxation steps — both are workloads Cairo's CPU rasterizer is not built for. Neither window is required for normal use, and the GPU floor is low (OpenGL 3.3, any laptop from the last decade). If you never open them, CView never touches your GPU.

For nanoparticles or proteins with tens of thousands of atoms in the main view, consider specialized GPU-accelerated tools like OVITO or VMD.
