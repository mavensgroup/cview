# Building Structures

CView provides several tools to manipulate and construct crystal structures. These operations are accessible via the **Structure** menu and enable you to prepare input geometries for *ab-initio* calculations.

Supercell, Basis, Atoms, Atom Instances, Magnetic and Slab are the six tabs of one **Structure** window. Each menu entry opens the window on its own tab. All but Slab share a **Preview** pane: a flat schematic of the cell in the same style as the Slab cutting-plane view (white canvas, element-coloured dots, wireframe cell, the same fixed isometric orientation). It is a preview, not the 3D viewport, so it has no shading or bonds. Highlighted atoms get a dark ring:

- **Supercell** previews the structure the current matrix would produce, before you press Transform.
- **Basis** highlights the atoms an action would touch: the atoms selected in the main view, and every atom of the element typed into *Find*.
- **Atoms** previews the structure with the atom added, moved or replaced, and rings the atoms that change.
- **Atom Instances** highlights the rows selected in the list.
- **Magnetic** previews the structure with the moments (and, for a propagation vector, the larger cell) you have set up, with magnetic arrows.

The window is not modal, so you can keep it open next to the main view.

Every change to the structure (from this window, the Space Group editor, deleting atoms, the primitive/conventional toggle or the Trajectory Player) is one step of **Edit → Undo** (`Ctrl + Z`) and **Edit → Redo** (`Ctrl + Shift + Z`). The last 50 steps are kept for each tab.

---

## Building from a Space Group

**File → New from Space Group…** (Ctrl+N) builds a crystal the way it is tabulated: a space group, the cell parameters and the unique sites (the asymmetric unit). **Structure → Space Group & Sites…** opens the same window on the current structure, so you can change the cell, swap an element or move a site and apply the result to the tab (Ctrl+Z undoes it).

- **Space group.** Type a number or a symbol into *Find* (`225`, `Fm-3m`, `P21/c`), or pick from the list. Groups with more than one setting (monoclinic unique axis and cell choice, origin choice 1 or 2, hexagonal or rhombohedral axes for R groups) list them under *Setting*; the ITA standard setting is chosen first.
- **Unit cell.** Only the free parameters can be edited: for a cubic group b and c follow a and the angles stay at 90°, for hexagonal axes γ is 120°, and so on.
- **Wyckoff positions.** Under the group, every Wyckoff position of the chosen setting is listed with its multiplicity and letter (e.g. `4a`), site symmetry and coordinates, from the most special position down to the general one. You don't need to remember them: click a position to add a site there.
- **Sites.** One row per unique site: label, element, Wyckoff position, its free parameters and occupancy. Only the parameters the position leaves free can be typed (x for `24e (x, 0, 0)`, z for `6c (0, 0, z)`); the other coordinates are greyed and show the values the position fixes. Fractions such as `1/3` are accepted. The *Site* column shows the position the site actually ends up on: if the parameters land it on a more special position (x = 0 on 24e is 4a), it is shown in yellow with an explanation. A site within 0.05 Å of a special position is moved onto it. Sites that land on top of each other are reported under the table.

The preview shows the conventional cell as you type. **Create** opens it in a new tab; **Apply** (when editing) replaces the current structure.

When editing, the structure is first standardized: you get its space group in the standard setting, the conventional cell and one site per symmetry orbit, each on its Wyckoff position (Bi₂Se₃ reads as R-3m with Bi on 6c and Se on 3a and 6c). A structure with partially occupied sites, or a molecule, is listed in P1 with every atom as its own site.

---

## Basis Operations

The **Basis** tab (`Structure → Basis...`) allows you to perform chemical modifications to your structure.

### Element Substitution

**Replace an element**: replace all instances of one element with another, or only some of them.

**Use Cases**:
- Alloying studies (e.g., replacing Ni with Co in Ni₂MnGa)
- Doping simulations (e.g., substituting Ca with Sr in perovskites)
- **Partial substitution and disordered models** (e.g., one O of the three in BaTiO₃ replaced by N, or a random 25% of the O sites in a supercell)
- Creating hypothetical structures for screening

**How to use**:
1. Open `Structure → Basis...`
2. In **Replace an element**, enter the source element in *Find* and the new element in *Replace with*. The *Atoms to replace* count starts at all of them ("of 3" in BaTiO₃).
3. To replace only some, lower the count. The atoms that will change are ringed in the preview.
   - By default these are the first atoms of that element, in the order of the atom list.
   - Tick **Choose at random** to draw them at random instead, and **Pick again** for another draw. A random draw is reproducible within a session (it is not drawn from the system clock), so repeating a step gives the same atoms.
4. Click **Replace**. Replacing fewer than all is logged as a partial substitution (for example "1 of 3 O → N").

For a disordered model you usually want a supercell first (`Structure → Supercell...`), so that the replaced fraction can be something other than 1/3 or 2/3. To choose specific atoms by hand, select them in the main view and use **Selected atoms** below.

>[!NOTE]
>This operation preserves all atomic positions and lattice parameters — only the element identity changes. The structure's formula is updated to match.

### Mixed Occupancy (Disordered Sites)

For a disordered alloy or solid solution you want each site to hold *both* elements at fractional occupancies (for example Fe₀.₅Ni₀.₅, or O₀.₆₇N₀.₃₃), not a fixed pattern of swapped atoms.

**In the Basis tab**
1. In **Replace an element**, enter *Find* and *Replace with* as usual and choose how many sites to affect (all by default; the count and **Choose at random** work as above).
2. Tick **Mix in as a partial occupancy**, set the **Fraction of Replace-with on each site**, and click **Mix in**.

Each chosen site keeps its element at `1 − fraction` of its occupancy, and the new element takes `fraction`, at the same position. For example, mixing N into every O of BaTiO₃ at 0.33 leaves three sites of O 0.67 / N 0.33.

To mix specific sites by hand, select them in the main view and use **Mix in** under **Selected atoms**.

**What you will see**: the main view and the Structure preview draw a mixed site as a sphere split into sectors by occupancy. Structure Info gains an `Occ` column and the formula carries the fractions (for example `BaN0.33O2.67Ti`).

**What uses the occupancies**: XRD and bond-valence sums weight each species by its occupancy (a virtual-crystal approximation). Supercells copy mixed sites unchanged.

>[!WARNING]
>**Slab generation and primitive/conventional conversion do not support mixed sites** and will refuse with a message rather than return a wrong structure. Build the slab or convert the cell first, then set the mixed occupancies.
>
>**Saving mixed sites**:
>- **SPR-KKR (`.pot`)** is the format built for this: a mixed site is written as a CPA site with several occupants and concentrations (see below).
>- **CIF (`.cif`)** writes the occupancy of every atom, with a mixed site as one row per species at the same position (the standard split-site form).
>- **POSCAR, Quantum Espresso, XYZ and PDB** have no way to hold a mixture here, so a mixed site is written as overlapping atoms and a warning is logged.

### Exporting a Disordered Alloy to SPR-KKR

SPR-KKR treats a disordered alloy with the coherent-potential approximation (CPA). Its files describe it as:

- a **site** (`IQ`) is a crystallographic position, listed once;
- the **OCCUPATION** section gives each site `NOQ` occupants, each a **type** (`ITOQ`) with a concentration (`CONC`); the concentrations on a site add up to 1;
- every (site, element) pair is its **own type**, with its own potential, so Fe on site 1 and Fe on site 2 are different types.

**Reading** SPR-KKR potentials needs nothing extra: CView opens `.pot`, and the files an SCF run writes (`.pot_new`, `.pot_out`, any `.pot_*`), including their CPA sites. Positions and concentrations are read; the potential itself and the SCF results are not.

**Writing** (`Save As → .pot`) uses CView's own writer by default — Python is never required, and a save is identical on every machine. **ase2sprkkr** is an optional improvement, not a requirement: point CView at a Python that has it and writing switches to the reference implementation, which follows whatever SPR-KKR file format that ase2sprkkr produces.

1. Install it with `pip install ase2sprkkr`, then set the `CVIEW_PYTHON` environment variable to that interpreter (a virtualenv or conda environment works) before starting CView. Without `CVIEW_PYTHON`, CView never probes for a `python3`/`python` on the `PATH` — saving a `.pot` touches no interpreter at all unless you asked it to.
2. CView hands over the cell and the sites with their occupants; atoms that share a position and are partly occupied become one site with several occupants. Each site stays its own site (ase2sprkkr's symmetry merging is switched off), so Fe₀.₄Cr₀.₃Al₀.₃ on four sites gives `NQ 4`, `NT 12`, `NOQ 3` on every site, as in a file ase2sprkkr writes for the same alloy.
3. The log says which writer produced the file ("written by ase2sprkkr 3.5.1"). ase2sprkkr runs with a 60 s timeout; if it hangs or fails, CView falls back to its own writer and logs why.

**Without `CVIEW_PYTHON`** (the default), CView writes the file itself and logs that it did, with a reminder of the environment variable that switches to ase2sprkkr — no warning, since this is the expected path for most users. That built-in writer produces a FORMAT 7 start potential. It was checked against an ase2sprkkr file for a four-site Cr/Fe/Al alloy (the global parameters, SCF-INFO, occupation, reference system, magnetisation, mesh and types match) and its Bravais table against xband's, but it has not been run in SPR-KKR itself. Prefer the ase2sprkkr route for real calculations. In the built-in file:
- `ALAT` is in bohr, the vectors and site positions are in units of `ALAT`, and the cell is rotated to the standard setting (first vector along x, second in the xy plane). This changes no distance or angle.
- `BRAVAIS` is detected from the cell (one of SPR-KKR's 14 lattices).
- **Core and valence electrons** (`NCORT`, `NVALT`) follow the noble-gas core below each element (Cr 18/6, Fe 18/8, Al 10/3, Cu 18/11). Check them for elements with shallow semicore states (for example Ga 3d, Sn 4d, rare-earth 4f).
- Everything else is the SPR-KKR default (reference potentials, mesh, a non-magnetic direction). Set SCF options in your SPR-KKR input file.

**Both writers**: concentrations that do not add to 1 on a site are normalised and a warning is logged; vacancies are not written.

CView also reads these files, including potentials written by an SCF run (`ALAT 9.85E+00` style numbers), and shows each CPA site as a pie.

### Selection-Based Editing

**Selective Modification**: Change the element type of specific atoms rather than all instances.

**Workflow**:
1. Select atoms in the viewport (click each one, or hold `Shift` and drag a box)
2. Open `Structure → Basis...`; the **Selected atoms** card shows how many atoms are selected, and the preview highlights them
3. Enter the replacement element symbol
4. Click **Change element**

**Atom Removal**: Press `Delete` (or **Edit → Delete Selected**) after selecting atoms to create vacancies or remove unwanted species. `Ctrl + A` selects every atom drawn, `Esc` clears the selection.

---

## Adding, Moving and Replacing Atoms

The **Atoms** tab (**Edit → Add, Move or Replace Atoms...** or **Structure → Atoms...**) edits single atoms: it adds them and moves them by typed coordinates, and changes the element of the selected ones. The **Coordinates** card chooses fractional or Cartesian (Å) input for both cards below it; switching converts what is already typed. Fractional fields accept fractions such as `1/3`. A structure with no cell (a plain XYZ molecule) is always Cartesian.

**Add an atom**: type the element and its position, or pick one of the **interstitial sites** found by Analysis → Void Analysis (the list appears once sites have been screened for the tab; picking one also fills in the screened ion when no element is typed). The preview shows the new atom ringed, and the line under the fields gives the nearest other atom and its distance, in red when the two would overlap (closer than half the sum of their covalent radii). **Add atom** appends it and leaves it selected, ready to move.

**Move the selected atoms**: select atoms in the main view, then
- **Shift by** moves all of them by the same vector (fractional or Å). The fields keep their values after **Move**, so pressing it again repeats the step.
- **Move to** places a single selected atom at a position; the fields start at its current one.

The moved atoms stay selected. Positions are kept exactly as typed, never wrapped into the cell; an atom pushed more than half a cell outside it is not drawn, and the status line says so (**Basis → Standardize positions** wraps it back in).

### Moving atoms with the mouse

Hold `Ctrl` and drag an atom in the main view. If it is selected, the whole selection moves with it; otherwise it moves alone.

- Atoms move in the plane of the screen and keep their depth: turn the structure first to choose the direction.
- While you drag, a label shows how far you have come and the nearest atom that stays in place, in red when the two overlap. Distances and angles between selected atoms are updated too.
- `Esc` calls the move off. Letting go makes it one step of **Edit → Undo**, and the selection stays.
- All periodic copies of an atom move together. An atom left more than about half a cell outside the cell is put back into it by whole lattice vectors, which the System Log reports.

For an exact position, use **Shift by** or **Move to** above. The cells of an OVF magnetization mesh cannot be moved.

### Replacing atoms

**Replace the selected atoms**: type the new element; the status line says what will change (e.g. `2 Ti, 1 O → Zr`) and the preview shows it. **Replace** changes them and keeps them selected. To replace every atom of an element, only some of them, or to mix an element into a site as a partial occupancy, use the **Basis** tab described above.

---

## Cell Type Conversion

### Primitive vs. Conventional Cells

Crystallographic structures can be represented in two standard forms:

| Cell Type | Description | Use Case |
|:---|:---|:---|
| **Primitive** | Minimum volume unit containing one formula unit | Electronic structure calculations (smaller = faster) |
| **Conventional** | Standard IUCr representation matching symmetry axes | Visualization, publication figures |

**Example**: Face-centered cubic (FCC) structures:
- **Conventional**: Cubic cell with atoms at corners + face centers (4 atoms)
- **Primitive**: Rhombohedral cell (1 atom)

### Toggling Cell Type

**Keyboard Shortcut**: Press `T` (with the canvas focused) to toggle between primitive and conventional representations.

**Menu Access**: `Structure → Toggle Primitive/Conventional`

**What happens**:
- CView uses the `moyo` library (spglib wrapper) to detect space group symmetry
- Atomic positions are transformed to the new basis
- The converted cell replaces the active structure. It is made from the structure as it is now, with your edits, and is one step of **Edit → Undo**.
- The search runs in the background, because it can take minutes on a large supercell (see [Large cells](symmetry.md#large-cells)). You can keep working; if you change the structure before the search ends, the result is not applied, and the System Log says so.

>[!TIP]
>Use **primitive cells** for DFT calculations to minimize computational cost. Use **conventional cells** for visualizing crystallographic relationships and comparing to literature structures.

### Standardization

The **Positions** card of the Basis tab provides **Standardize positions [0, 1)**, which wraps atomic fractional coordinates into the unit cell. It does not perform crystallographic IUCr standardization; use primitive/conventional conversion for Moyo-based standard cells.

---

## Atom Instance Management

The **Atom Instances** tab provides session-only cosmetic overrides for individual atoms. It lets you filter the atom list and apply or reset a display label and colour for selected sites.

**Access**: `Structure → Atom Instances...`

>[!NOTE]
>These overrides are not written to structure files. Use `View → Hide Symmetric Basis` or `Ctrl + Shift + B` to toggle visible periodic images.

---

## Magnetic Moments and Order

The **Magnetic** tab (`Structure → Magnetic Moments...`) sets a moment on each atom and builds antiferromagnetic cells from a propagation vector (ferro-, A-, C- and G-type presets), then gives the INCAR tags for the result. See [Magnetism](magnetism.md).

---

## Related Operations

For creating larger structures from unit cells, see:
- [Supercells](supercells.md) — Expand periodicity (NxMxP repetitions)
- [Slab Generation](slabs.md) — Create surfaces with vacuum padding
