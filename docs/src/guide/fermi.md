# Fermi Surface

**Post-process → Fermi Surface** draws the surface E(k) = E<sub>F</sub> of each band inside the first Brillouin zone, from a band grid in XCrySDen's **BXSF** format. Opening a `.bxsf` file also brings up this window. From the menu it takes the newest `.bxsf` beside the current tab's file.

## Making a BXSF file

- **Quantum ESPRESSO:** `fs.x` after an `nscf` run on a uniform k-mesh.
- **VASP:** vaspkit writes `FERMISURFACE.bxsf` (tasks 261 and 262).
- **Wannier90:** `fermi_surface_plot = true`.

A spin-polarized run gives two files, such as `ni_fsup.bxsf` and `ni_fsdw.bxsf`. Open either one: CView reads both and shows them together (↑, ↓).

The format asks for grids whose last plane repeats the first. Quantum ESPRESSO writes them so and vaspkit does not. CView compares the planes and treats each file rightly; the System Log says when the planes were not repeated.

## What is shown

- **Bands.** One switch per band that comes within 1 eV of E<sub>F</sub>. Those with a surface at E<sub>F</sub> are on, in the first colours of your plot style.
- **Two sides.** The full colour faces the empty states, the pale one the filled states. A pocket that shows its full colour outside holds electrons; one that shows the pale side outside holds holes.
- **Fermi velocity** colours the surface by |∇E| instead, relative to the largest value shown. A BXSF does not say what unit its k is in, so no absolute velocity is given.
- **E − E<sub>F</sub>** moves the energy of the surface, as if electrons were added or removed without changing the bands.
- **Opacity** lets inner sheets show through outer ones.
- **Special points** names the zone's high-symmetry points (Setyawan–Curtarolo), each where it is nearest to you.
- **Look along** k<sub>x</sub>, k<sub>y</sub> or k<sub>z</sub>. Drag to turn, scroll to zoom.

The grid of such files is coarse. CView refines it by cubic interpolation, which goes exactly through the file's values. Where bands cross, a coarse grid still gives rippled sheets; only a finer k-mesh helps.

## Checking the file

The line under the picture gives the part of the zone each band fills, the number of electrons in all bands of the file and, for two spins, the moment. Compare them with the run: copper's 11 valence electrons, for example, or nickel's 0.6 μ<sub>B</sub>. (`fs.x` writes only the bands near E<sub>F</sub>, so the filled ones below are missing from the count.) A count that is off by more than about 1 % means a mesh too coarse, or an E<sub>F</sub> that does not belong to these bands.

## Saving

**Save Figure…** writes PDF, SVG or PNG in the [plot style](dos.md#plot-style): its `figure.figsize` is the most the figure takes, the page is cut to what is on it, and the surface is rendered at `savefig.dpi`. Legend, colour bar and names stay vectors in PDF and SVG. The figure shows the whole zone from the side you see, whatever the zoom.
