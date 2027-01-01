// src/state.rs
// Updated to use Config defaults

use crate::config::{Config, RenderStyle};
use crate::model::miller::MillerPlane;
use crate::model::structure::Structure;
use crate::model::topology::is_hydrogen;
use crate::physics::analysis::{
    interstitial::InterstitialSite, kpath::KPathResult, voids::VoidResult,
};
use nalgebra::{Rotation3, UnitQuaternion, Vector3};
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct ViewState {
    /// Camera orientation as a unit quaternion. Mouse drag composes screen-space
    /// deltas onto this (trackball behavior); presets and Euler sliders set it
    /// from absolute angles. Quaternion form keeps composition numerically stable
    /// across many incremental drags.
    pub rotation: UnitQuaternion<f64>,
    pub zoom: f64,
    pub pan_x: f64,
    pub pan_y: f64,
    pub show_bonds: bool,
    pub show_axes: [bool; 3],
    pub bond_cutoff: f64,
    pub scale: f64,
    pub show_full_unit_cell: bool,
    /// Whether the interstitial site overlay is drawn. Defaults on, so a
    /// freshly computed screen is visible without a second action.
    pub show_interstitial_sites: bool,
}

impl ViewState {
    pub fn from_config(config: &Config) -> Self {
        Self {
            rotation: UnitQuaternion::identity(),
            zoom: config.default_zoom,
            pan_x: 0.0,
            pan_y: 0.0,
            show_bonds: config.default_show_bonds,
            show_axes: [config.default_show_axes; 3],
            bond_cutoff: config.default_bond_tolerance,
            scale: 30.0,
            show_full_unit_cell: config.default_show_full_cell,
            show_interstitial_sites: true,
        }
    }

    /// Rotation matrix the renderer applies to world-space points.
    pub fn rotation_matrix(&self) -> Rotation3<f64> {
        self.rotation.to_rotation_matrix()
    }

    /// Set absolute orientation from XYZ-intrinsic Euler angles in degrees
    /// (composition order `Rz * Ry * Rx`, matching the previous behavior).
    pub fn set_euler_xyz_deg(&mut self, rx_deg: f64, ry_deg: f64, rz_deg: f64) {
        self.rotation = UnitQuaternion::from_euler_angles(
            rx_deg.to_radians(),
            ry_deg.to_radians(),
            rz_deg.to_radians(),
        );
    }

    /// Decompose to XYZ-intrinsic Euler angles in degrees. Used to seed the
    /// sidebar sliders; values may be negative or wrap, and gimbal-lock cases
    /// produce one of many equivalent decompositions.
    pub fn euler_xyz_deg(&self) -> (f64, f64, f64) {
        let (rx, ry, rz) = self.rotation.euler_angles();
        (rx.to_degrees(), ry.to_degrees(), rz.to_degrees())
    }

    /// Apply a screen-space rotation increment (trackball). `yaw_deg` rotates
    /// around the screen's vertical axis (horizontal drag), `pitch_deg` around
    /// the screen's horizontal axis (vertical drag). Left-multiplied so the
    /// delta is interpreted in camera space regardless of current orientation.
    pub fn apply_screen_rotation_deg(&mut self, yaw_deg: f64, pitch_deg: f64) {
        let yaw = UnitQuaternion::from_axis_angle(&Vector3::y_axis(), yaw_deg.to_radians());
        let pitch = UnitQuaternion::from_axis_angle(&Vector3::x_axis(), pitch_deg.to_radians());
        self.rotation = yaw * pitch * self.rotation;
    }

    pub fn reset_rotation(&mut self) {
        self.rotation = UnitQuaternion::identity();
    }
}

impl Default for ViewState {
    fn default() -> Self {
        Self {
            rotation: UnitQuaternion::identity(),
            zoom: 1.0,
            pan_x: 0.0,
            pan_y: 0.0,
            show_bonds: true,
            show_axes: [true, true, true],
            bond_cutoff: 1.15,
            scale: 30.0,
            show_full_unit_cell: true,
            show_interstitial_sites: true,
        }
    }
}

/// One picked atom instance. Selection is keyed by `unique_id` from the
/// renderer's scene pass, so each ghost copy at the cell boundary is a
/// distinct selectable target. `cart_pos` is the actual world position of
/// the clicked instance — required because ghost copies sit at cartesian
/// offsets that differ from the underlying `structure.atoms[original_index]`.
#[derive(Debug, Clone)]
pub struct SelectedAtom {
    pub unique_id: usize,
    pub original_index: usize,
    pub cart_pos: [f64; 3],
    pub element: String,
    /// Pick order, stamped by `InteractionState::select`. Measurements read
    /// atoms in this order, so the second atom clicked is the angle vertex
    /// whatever its index happens to be.
    pub seq: u64,
}

/// Per-atom render override. Purely cosmetic — never written to any IO format.
/// Keyed by `Atom` index in `Structure.atoms`. Lives only in the session;
/// reload from file resets it. Use the Structure → Atom Instances dialog to edit.
#[derive(Debug, Clone, Default)]
pub struct AtomOverride {
    /// Display label shown in tooltips/dialog (e.g. "Fe1", "Fe_oct"). Element
    /// identity stays in `Atom.element`; this is just a tag for the user.
    pub display_label: Option<String>,
    /// RGB in 0..=1. When set, replaces the element's color at draw time.
    pub color: Option<(f64, f64, f64)>,
    /// Multiplier on the element's covalent radius. None ⇒ 1.0.
    pub radius_scale: Option<f64>,
}

impl AtomOverride {
    pub fn is_empty(&self) -> bool {
        self.display_label.is_none() && self.color.is_none() && self.radius_scale.is_none()
    }
}

/// Atoms being moved with the mouse. The structure is not touched until they
/// are let go: the scene draws them at `delta` meanwhile.
pub struct AtomDrag {
    /// Atoms moved, by index into `structure.atoms`.
    pub atoms: std::collections::HashSet<usize>,
    /// The instance under the pointer.
    pub grabbed: SelectedAtom,
    /// How far they have been moved, Å (Cartesian).
    pub delta: [f64; 3],
    /// The projection when the drag began, kept until it ends.
    pub view: crate::rendering::scene::SceneBounds,
    /// Called off (Esc, or an edit in the meantime): nothing moves any more,
    /// and the rest of the gesture does nothing.
    pub cancelled: bool,
}

#[derive(Default)]
pub struct InteractionState {
    pub atom_drag: Option<AtomDrag>,
    pub selected: HashMap<usize, SelectedAtom>,
    pub is_shift_pressed: bool,
    pub selection_box: Option<((f64, f64), (f64, f64))>,
    /// Cumulative drag offset reported on the previous drag-update event.
    /// Reset to (0, 0) on drag-begin. Used to derive per-frame deltas for
    /// trackball rotation, since GTK's GestureDrag reports cumulative offset.
    pub drag_prev_offset: (f64, f64),
    /// Counter behind `SelectedAtom::seq`. Only ever increases, so the order
    /// survives deselecting an atom in the middle of a pick sequence.
    pub selection_seq: u64,
}

impl InteractionState {
    /// Add `atom` to the selection, stamped with the next pick number.
    /// Returns false (and leaves the existing entry alone) if that instance
    /// is already selected.
    pub fn select(&mut self, mut atom: SelectedAtom) -> bool {
        if self.selected.contains_key(&atom.unique_id) {
            return false;
        }
        self.selection_seq += 1;
        atom.seq = self.selection_seq;
        self.selected.insert(atom.unique_id, atom);
        true
    }

    /// Where a picked atom is on screen now: its place, or where it is being
    /// dragged.
    pub fn position_of(&self, atom: &SelectedAtom) -> [f64; 3] {
        let mut p = atom.cart_pos;
        if let Some(d) = self.atom_drag.as_ref().filter(|d| !d.cancelled && d.atoms.contains(&atom.original_index)) {
            p.iter_mut().zip(d.delta).for_each(|(x, d)| *x += d);
        }
        p
    }

    /// Selected atoms in the order they were picked.
    pub fn selected_in_order(&self) -> Vec<&SelectedAtom> {
        let mut v: Vec<&SelectedAtom> = self.selected.values().collect();
        v.sort_by_key(|a| a.seq);
        v
    }
}

/// How the atom list after an edit relates to the one before it. Decides
/// which per-atom state (the selection, cosmetic overrides) still applies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Edit {
    /// Same atoms at the same places; only species or occupancy changed.
    /// The selection and the overrides still point at the right atoms.
    Species,
    /// Existing atoms keep their indices, but positions or the cell changed,
    /// or atoms were appended at the end. Overrides still apply; the
    /// selection does not (it is keyed by rendered instance, which moves).
    Geometry,
    /// Atoms removed, inserted or reordered, or a new cell altogether.
    /// Nothing keyed by atom index survives.
    Reindexed,
}

/// The structure as it was before one edit.
#[derive(Clone)]
pub struct Snapshot {
    pub structure: Structure,
    /// What the edit was called ("Supercell", "Deleted 2 atom(s)").
    pub op: String,
    pub edit: Edit,
    /// The tab's topology at the time (an edit that reindexes atoms drops it).
    pub topology: Option<std::sync::Arc<crate::model::topology::Topology>>,
}

/// Undo and redo for one tab's structure. Every edit is recorded through
/// `TabState::commit`; the inverse of an edit has the same `Edit` kind, so a
/// snapshot carries it both ways.
#[derive(Default)]
pub struct History {
    undo: Vec<Snapshot>,
    redo: Vec<Snapshot>,
}

impl History {
    /// Steps kept. A snapshot is a whole structure, and large MD cells are
    /// megabytes each.
    pub const LIMIT: usize = 50;

    fn record(&mut self, snap: Snapshot) {
        self.redo.clear();
        self.undo.push(snap);
        if self.undo.len() > Self::LIMIT {
            self.undo.remove(0);
        }
    }

    pub fn clear(&mut self) {
        self.undo.clear();
        self.redo.clear();
    }

    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }
}

/// How a molecular system (one with a `Topology`) is drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MolRepr {
    /// Ball and stick, as for any structure.
    Atoms,
    /// Bonds as thin lines in the colours of their atoms; unbonded atoms
    /// as dots.
    Lines,
    /// A tube along each chain's backbone; molecules too small for one are
    /// drawn as lines.
    Backbone,
}

/// Per-tab display options for a molecular system. Not saved.
#[derive(Clone, Debug)]
pub struct MolecularView {
    pub repr: MolRepr,
    /// Colour atoms, lines and tubes by molecule rather than element.
    pub color_by_molecule: bool,
    pub hide_hydrogen: bool,
}

impl Default for MolecularView {
    fn default() -> Self {
        Self { repr: MolRepr::Atoms, color_by_molecule: false, hide_hydrogen: false }
    }
}

/// Atom indices along each chain's backbone.
pub type Backbones = std::rc::Rc<Vec<Vec<u32>>>;

/// Backbones need at least this many heavy atoms; smaller molecules
/// (water, ions, small solvents) get none.
pub const MIN_BACKBONE_ATOMS: usize = 6;

/// Interstitial sites found for one candidate ion, ready to draw.
///
/// Held per tab rather than globally: two tabs can be screening different
/// ions in different structures at once, and the overlay has to follow the
/// structure it was computed from.
#[derive(Clone, Debug)]
pub struct InterstitialOverlay {
    /// Display label of the ion screened, e.g. "Li\u{207a}".
    pub ion: String,
    /// Shannon radius used as the fit threshold, in Å.
    pub ion_radius: f64,
    pub sites: Vec<InterstitialSite>,
}

pub struct TabState {
    /// Names this tab for the whole session; indices shift when tabs close.
    pub id: u64,
    pub structure: Option<Structure>,
    pub original_structure: Option<Structure>,
    pub miller_planes: Vec<MillerPlane>,
    pub file_name: String,
    pub view: ViewState,
    pub interaction: InteractionState,
    pub style: RenderStyle,
    pub kpath_result: Option<KPathResult>,
    pub void_result: Option<VoidResult>,
    /// Interstitial site overlay, when one has been computed for this tab.
    pub interstitial: Option<InterstitialOverlay>,
    pub bvs_cache: Vec<f64>,
    pub bvs_cache_valid: bool,
    /// Per-atom cosmetic overrides keyed by index into `structure.atoms`.
    /// Indices that aren't present here render with element defaults.
    pub overrides: HashMap<usize, AtomOverride>,
    /// Covalent-equivalent radius per species the element table does not
    /// know (LAMMPS `Type n`); everything else uses the table.
    pub species_radius: HashMap<String, f64>,
    /// All frames of the file this tab was opened from, when it had more
    /// than one (relaxation, MD). Played by the Trajectory Player window.
    pub trajectory: Option<std::rc::Rc<crate::model::trajectory::Trajectory>>,
    /// Frame of `trajectory` the structure was taken from.
    pub trajectory_frame: usize,
    /// Bond rules the user changed, by element pair. Every other pair follows
    /// the defaults (`model::bonds::default_rules`) for the elements present,
    /// so substituting an element brings in its default rules.
    pub bond_overrides: HashMap<(String, String), crate::model::bonds::BondRule>,
    /// Undo/redo of structure edits. Written only by `commit`, `undo`, `redo`.
    pub history: History,
    /// Molecules and bonds from the file (LAMMPS). Read it through
    /// `topology()`, which ignores it once the atoms no longer match.
    pub topology: Option<std::sync::Arc<crate::model::topology::Topology>>,
    /// How the molecules are drawn, when there is a topology.
    pub molecular: MolecularView,
    /// Full path of the file the tab was opened from (None for a structure
    /// built in the app). Post-process windows look for output files beside it.
    pub source_path: Option<std::path::PathBuf>,
    /// Backbone paths, keyed by the topology and which atoms are hydrogen.
    backbones: std::cell::RefCell<Option<(u64, Backbones)>>,
    /// The grid of an OVF mesh structure, with the fingerprint of the
    /// positions it was found from: checked on use, so no edit or load path
    /// has to remember to clear it.
    mesh_grid: std::cell::RefCell<Option<(u64, std::rc::Rc<crate::model::mesh_grid::MeshGrid>)>>,
}

impl TabState {
    pub fn new(global_config: &Config) -> Self {
        static NEXT_ID: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);
        Self {
            id: NEXT_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
            structure: None,
            original_structure: None,
            miller_planes: Vec::new(),
            file_name: String::from("Untitled"),
            view: ViewState::from_config(global_config),
            interaction: InteractionState::default(),
            style: global_config.tab_style(),
            kpath_result: None,
            void_result: None,
            interstitial: None,
            bvs_cache: Vec::new(),
            bvs_cache_valid: false,
            overrides: HashMap::new(),
            species_radius: HashMap::new(),
            trajectory: None,
            trajectory_frame: 0,
            bond_overrides: HashMap::new(),
            history: History::default(),
            mesh_grid: Default::default(),
            topology: None,
            molecular: MolecularView::default(),
            source_path: None,
            backbones: Default::default(),
        }
    }

    /// The molecular topology, while it still describes the structure's
    /// atoms (same count; edits that reorder atoms drop it in `commit`).
    pub fn topology(&self) -> Option<&crate::model::topology::Topology> {
        let t = self.topology.as_deref()?;
        let n = self.structure.as_ref()?.atoms.len();
        (t.n_atoms() == n).then_some(t)
    }

    /// Why the tools made for crystals (symmetry, band path, primitive and
    /// conventional cells, Wyckoff sites, voids) do not apply to this tab, or
    /// `None` when they do. An OVF mesh has cells of a magnetization grid,
    /// not atoms; a molecular system from LAMMPS has molecules in a box and
    /// no crystal order, and is large enough that a symmetry search would
    /// run for minutes with the window frozen. A LAMMPS crystal (no bonds;
    /// one molecule, or one per atom) is a crystal.
    pub fn not_a_crystal(&self) -> Option<&'static str> {
        let s = self.structure.as_ref()?;
        if s.is_ovf_mesh() {
            return Some("This is an OVF magnetization mesh: its sites are cells of a micromagnetic grid, not atoms of a crystal.");
        }
        let molecular = self
            .topology()
            .is_some_and(|t| t.has_bonds() || (t.n_molecules > 1 && (t.n_molecules as usize) < t.n_atoms()));
        if molecular {
            return Some("This is a molecular system (LAMMPS): molecules in a simulation box, not a crystal with a unit cell.");
        }
        None
    }

    /// The topology's bonds, when it has any: they replace the bond rules.
    pub fn explicit_bonds(&self) -> Option<&[[u32; 2]]> {
        self.topology().filter(|t| t.has_bonds()).map(|t| t.bonds.as_slice())
    }

    /// Molecule colour of atom `index`, when colouring by molecule.
    pub fn molecule_color(&self, index: usize) -> Option<(f64, f64, f64)> {
        if !self.molecular.color_by_molecule {
            return None;
        }
        let id = *self.topology()?.molecule.get(index)?;
        crate::model::topology::molecule_color(id)
    }

    /// Whether atom `index` is left out of the main view (hidden hydrogen).
    pub fn atom_hidden(&self, index: usize) -> bool {
        self.molecular.hide_hydrogen
            && self.topology().is_some()
            && self.structure.as_ref().and_then(|s| s.atoms.get(index)).is_some_and(|a| is_hydrogen(&a.element))
    }

    /// Backbone of every chain (atom indices along it). Cached.
    pub fn backbones(&self) -> Backbones {
        use std::hash::{Hash, Hasher};
        let (Some(t), Some(s)) = (self.topology(), self.structure.as_ref()) else {
            return Default::default();
        };
        let mut h = std::collections::hash_map::DefaultHasher::new();
        (t as *const _ as usize).hash(&mut h);
        t.bonds.len().hash(&mut h);
        for a in &s.atoms {
            is_hydrogen(&a.element).hash(&mut h);
        }
        let key = h.finish();
        let mut cache = self.backbones.borrow_mut();
        if let Some((k, b)) = cache.as_ref() {
            if *k == key {
                return b.clone();
            }
        }
        let b = std::rc::Rc::new(t.backbones(|k| is_hydrogen(&s.atoms[k].element), MIN_BACKBONE_ATOMS));
        *cache = Some((key, b.clone()));
        b
    }

    /// Set the topology that came with the file and pick a sensible view:
    /// bonds from the file, no periodic images, chains as tubes and colour
    /// by molecule for large systems.
    pub fn set_topology(&mut self, topology: Option<crate::model::topology::Topology>) {
        self.topology = topology.map(std::sync::Arc::new);
        self.backbones.borrow_mut().take();
        let Some(t) = self.topology() else { return };
        let (bonded, many) = (t.has_bonds(), t.n_molecules > 1);
        let n = t.n_atoms();
        let has_chains = bonded && !self.backbones().is_empty();
        self.molecular = MolecularView {
            repr: match (n > 2000, has_chains, bonded) {
                (false, _, _) => MolRepr::Atoms,
                (true, true, _) => MolRepr::Backbone,
                (true, false, true) => MolRepr::Lines,
                (true, false, false) => MolRepr::Atoms,
            },
            color_by_molecule: many,
            hide_hydrogen: false,
        };
        if bonded {
            self.view.show_bonds = true;
        }
        self.view.show_full_unit_cell = false;
    }

    /// The grid of the structure, when it is an OVF magnetization mesh.
    /// Cached: the main view asks on every redraw.
    pub fn mesh_grid(&self) -> Option<std::rc::Rc<crate::model::mesh_grid::MeshGrid>> {
        use crate::model::mesh_grid::{positions_fingerprint, MeshGrid};
        let s = self.structure.as_ref().filter(|s| s.is_ovf_mesh())?;
        let key = positions_fingerprint(s.atoms.iter().map(|a| a.position));
        let mut cache = self.mesh_grid.borrow_mut();
        if let Some((k, g)) = cache.as_ref() {
            if *k == key {
                return Some(g.clone());
            }
        }
        let positions: Vec<[f64; 3]> = s.atoms.iter().map(|a| a.position).collect();
        let g = std::rc::Rc::new(MeshGrid::of(&positions)?);
        *cache = Some((key, g.clone()));
        Some(g)
    }

    /// Replace the structure with `new` as one undoable step called `op`.
    ///
    /// Every operation that changes the structure goes through here: it keeps
    /// the old structure for Undo, drops the Redo history, clears whatever
    /// per-atom state `edit` says no longer applies, drops derived analysis,
    /// and records the change in the console.
    pub fn commit(&mut self, op: &str, new: Structure, edit: Edit) {
        if let Some(old) = self.structure.take() {
            // Operations that rebuild the atom list from elements and
            // positions (slab, cell conversion, space-group rebuild) have no
            // moment to give the new atoms. Say so rather than lose them
            // silently.
            let had = old.atoms.iter().any(|a| a.magmom.is_some());
            let has = new.atoms.iter().any(|a| a.magmom.is_some());
            if had && !has {
                crate::utils::console::log_warn(&format!(
                    "{}: magnetic moments are not carried over by this operation",
                    op
                ));
            }
            self.history.record(Snapshot { structure: old, op: op.to_string(), edit, topology: self.topology.clone() });
        }
        if edit == Edit::Reindexed {
            // Atom indices no longer match the bonds.
            self.topology = None;
        }
        crate::utils::console::structure_changed(op, &new);
        self.structure = Some(new);
        self.after_replace(edit);
    }

    /// Step back one edit. Returns false when there is nothing to undo.
    pub fn undo(&mut self) -> bool {
        let Some(snap) = self.history.undo.pop() else { return false };
        let Snapshot { structure, op, edit, topology } = snap;
        let cur_topology = std::mem::replace(&mut self.topology, topology);
        if let Some(cur) = self.structure.replace(structure) {
            self.history.redo.push(Snapshot { structure: cur, op: op.clone(), edit, topology: cur_topology });
        }
        if let Some(s) = &self.structure {
            crate::utils::console::structure_changed(&format!("Undo: {}", op), s);
        }
        self.after_replace(edit);
        true
    }

    /// Re-apply the last undone edit. Returns false when there is none.
    pub fn redo(&mut self) -> bool {
        let Some(snap) = self.history.redo.pop() else { return false };
        let Snapshot { structure, op, edit, topology } = snap;
        let cur_topology = std::mem::replace(&mut self.topology, topology);
        if let Some(cur) = self.structure.replace(structure) {
            // Not `record`: that would clear the rest of the redo stack.
            self.history.undo.push(Snapshot { structure: cur, op: op.clone(), edit, topology: cur_topology });
        }
        if let Some(s) = &self.structure {
            crate::utils::console::structure_changed(&format!("Redo: {}", op), s);
        }
        self.after_replace(edit);
        true
    }

    fn after_replace(&mut self, edit: Edit) {
        // An edit during a drag (undo, by keyboard) wins over it.
        if let Some(d) = &mut self.interaction.atom_drag {
            d.cancelled = true;
        }
        if edit != Edit::Species {
            self.interaction.selected.clear();
        }
        match edit {
            Edit::Reindexed => self.overrides.clear(),
            _ => {
                // Undoing an append leaves overrides on atoms that are gone.
                let n = self.structure.as_ref().map_or(0, |s| s.atoms.len());
                self.overrides.retain(|&i, _| i < n);
            }
        }
        self.invalidate_derived();
    }

    /// Tolerance on covalent radii for the pairs that use them.
    pub fn bond_tolerance(&self) -> f64 {
        if (0.1..=2.0).contains(&self.view.bond_cutoff) {
            self.view.bond_cutoff
        } else {
            1.15
        }
    }

    /// The bond rule of every element pair in the structure: the user's
    /// where they changed one, the default otherwise.
    pub fn bond_rules(&self) -> Vec<crate::model::bonds::BondRule> {
        use crate::model::bonds::{default_rules, pair_key};
        let Some(s) = &self.structure else { return Vec::new() };
        let mut seen: std::collections::HashSet<&str> = Default::default();
        let elements: Vec<String> = s
            .atoms
            .iter()
            .filter(|a| seen.insert(a.element.as_str()))
            .map(|a| a.element.clone())
            .collect();
        let mut rules = default_rules(&elements, self.bond_tolerance());
        for r in &mut rules {
            if let Some(o) = self.bond_overrides.get(&pair_key(&r.a, &r.b)) {
                *r = o.clone();
            }
        }
        rules
    }

    /// Lookup table of the enabled bond rules, for bond searches.
    pub fn bond_table(&self) -> crate::model::bonds::BondTable {
        crate::model::bonds::BondTable::from_rules(&self.bond_rules())
    }

    /// Base (covalent-equivalent) radius of a species, before atom scale and
    /// per-atom overrides.
    pub fn base_radius(&self, element: &str) -> f64 {
        self.species_radius
            .get(element)
            .copied()
            .unwrap_or_else(|| crate::model::elements::get_covalent_radius(element))
    }

    /// Give generic `Type n` species (files with no element names) distinct
    /// colours and a diameter of about one length unit, and drop bonds, which
    /// the element table cannot judge for them.
    pub fn style_generic_species(&mut self) {
        const PALETTE: [(f64, f64, f64); 8] = [
            (0.93, 0.36, 0.34), (0.36, 0.52, 0.93), (0.95, 0.78, 0.25), (0.40, 0.78, 0.50),
            (0.70, 0.45, 0.85), (0.95, 0.60, 0.30), (0.40, 0.80, 0.85), (0.85, 0.50, 0.65),
        ];
        let Some(s) = &self.structure else { return };
        let mut any = false;
        for a in &s.atoms {
            let Some(n) = a.element.strip_prefix("Type ").and_then(|n| n.parse::<usize>().ok()) else {
                continue;
            };
            any = true;
            self.style
                .element_colors
                .entry(a.element.clone())
                .or_insert(PALETTE[n.max(1).saturating_sub(1) % PALETTE.len()]);
            self.species_radius.entry(a.element.clone()).or_insert(1.25);
        }
        if any {
            self.view.show_bonds = false;
        }
        self.style_ovf_mesh();
    }

    /// A magnetization mesh (OVF from mumax3, OOMMF, Spirit): its sites are
    /// cells nanometres apart carrying unit-scale vectors, so show the
    /// arrows alone at about one cell spacing, small grey dots for picking,
    /// no bonds and no periodic images. Runs only when every site is an OVF
    /// cell.
    fn style_ovf_mesh(&mut self) {
        use crate::io::ovf::SITE_NAME;
        let Some(s) = &self.structure else { return };
        if s.atoms.is_empty() || s.atoms.iter().any(|a| a.element != SITE_NAME) {
            return;
        }
        // Cell spacing: the nearest neighbour of the first few sites.
        let mut spacing = f64::MAX;
        for a in s.atoms.iter().take(8) {
            for b in &s.atoms {
                let d: f64 = (0..3).map(|k| (a.position[k] - b.position[k]).powi(2)).sum::<f64>().sqrt();
                if d > 1e-9 {
                    spacing = spacing.min(d);
                }
            }
        }
        if spacing == f64::MAX {
            spacing = 1.0;
        }
        let largest = s
            .atoms
            .iter()
            .filter_map(|a| a.magmom)
            .map(|m| (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt())
            .fold(0.0, f64::max)
            .max(1e-9);
        self.style.moment_arrows_only = true;
        self.style.show_moments = true;
        self.style.moment_color_mode = crate::config::MomentColorMode::MzRainbow;
        self.style.moment_scale = 0.9 * spacing / largest;
        let n_atoms = s.atoms.len();
        // Thin dense meshes in the main view so arrows don't clutter on top
        // of the colour map: about 24 along the longest side, as the player.
        // A bulk mesh gets no map (only its surface layer would show).
        let (stride, bulk) = self.mesh_grid().map_or((1, false), |g| (g.stride_for(24), g.bulk));
        self.style.moment_color_map = n_atoms > 64 && !bulk;
        self.style.moment_stride = stride;
        self.style.element_colors.insert(SITE_NAME.to_string(), (0.6, 0.6, 0.6));
        self.species_radius.insert(SITE_NAME.to_string(), 0.12 * spacing);
        self.view.show_bonds = false;
        self.view.show_full_unit_cell = false;
    }

    /// Color to use for atom at `index`: override if present, else None
    /// (caller falls back to element/BVS color).
    pub fn override_color(&self, index: usize) -> Option<(f64, f64, f64)> {
        self.overrides.get(&index).and_then(|o| o.color)
    }

    /// Multiplier on covalent radius for atom at `index` (defaults to 1.0).
    pub fn override_radius_scale(&self, index: usize) -> f64 {
        self.overrides
            .get(&index)
            .and_then(|o| o.radius_scale)
            .unwrap_or(1.0)
    }

    /// Display label for atom at `index`, or `None` if unset.
    pub fn override_label(&self, index: usize) -> Option<&str> {
        self.overrides
            .get(&index)
            .and_then(|o| o.display_label.as_deref())
    }

    pub fn invalidate_bvs_cache(&mut self) {
        self.bvs_cache_valid = false;
    }

    /// Drop everything derived from the current structure.
    ///
    /// Call after ANY mutation — delete, undo, supercell, cell conversion,
    /// element substitution. Cached analysis outlives the structure it was
    /// computed from otherwise, and a stale interstitial overlay is worse
    /// than none: it draws sites that look authoritative on a framework that
    /// no longer has them.
    pub fn invalidate_derived(&mut self) {
        self.invalidate_bvs_cache();
        self.kpath_result = None;
        self.void_result = None;
        self.interstitial = None;
    }

    pub fn get_bvs_values(&mut self) -> &[f64] {
        if !self.bvs_cache_valid {
            if let Some(ref structure) = self.structure {
                use crate::physics::bond_valence::calculator::calculate_bvs_all_auto;
                self.bvs_cache = calculate_bvs_all_auto(structure);
                self.bvs_cache_valid = true;
            }
        }
        &self.bvs_cache
    }
}

pub struct AppState {
    /// Files being read on worker threads. Dropping a handle cancels its job,
    /// so they are held for the session (a handle is one flag; finished
    /// ones cost nothing).
    pub load_jobs: Vec<crate::utils::task::JobHandle>,
    pub tabs: Vec<TabState>,
    pub active_tab_index: usize,
    pub config: Config,
}

impl AppState {
    pub fn new() -> Self {
        let (config, msg) = Config::load();
        crate::utils::console::log_info(&msg);
        Self {
            load_jobs: vec![],
            tabs: vec![],
            active_tab_index: 0,
            config,
        }
    }

    pub fn new_with_log() -> (Self, String) {
        let (config, log) = Config::load();
        let initial_tab = TabState::new(&config);
        let state = Self {
            load_jobs: vec![],
            config,
            tabs: vec![initial_tab],
            active_tab_index: 0,
        };
        (state, log)
    }

    /// The tab called `id`, while it is still open and still holds the same
    /// structure as `expected`: for a result computed on a worker, which must
    /// not overwrite what the user did in the meantime.
    pub fn tab_unchanged(&mut self, id: u64, expected: &Structure) -> Option<&mut TabState> {
        self.tabs
            .iter_mut()
            .find(|t| t.id == id)
            .filter(|t| t.structure.as_ref() == Some(expected))
    }

    pub fn active_tab(&self) -> &TabState {
        &self.tabs[self.active_tab_index]
    }

    pub fn active_tab_mut(&mut self) -> &mut TabState {
        &mut self.tabs[self.active_tab_index]
    }

    pub fn save_config(&self) -> String {
        self.config.save()
    }

    pub fn add_tab(&mut self, structure: Structure, filename: String) {
        let mut new_tab = TabState::new(&self.config);
        new_tab.original_structure = Some(structure.clone());
        new_tab.structure = Some(structure);
        new_tab.file_name = filename;
        if let Some(ref s) = new_tab.structure {
            new_tab.bvs_cache.resize(s.atoms.len(), 0.0);
        }
        new_tab.style_generic_species();
        self.tabs.push(new_tab);
        self.active_tab_index = self.tabs.len() - 1;
    }

    pub fn remove_tab(&mut self, index: usize) {
        if index < self.tabs.len() {
            self.tabs.remove(index);
            if self.tabs.is_empty() {
                self.active_tab_index = 0;
            } else if self.active_tab_index >= self.tabs.len() {
                self.active_tab_index = self.tabs.len() - 1;
            } else if index < self.active_tab_index {
                self.active_tab_index -= 1;
            }
        }
    }

    pub fn toggle_selection(&mut self, atom: SelectedAtom) {
        let tab = self.active_tab_mut();
        if tab.interaction.selected.remove(&atom.unique_id).is_none() {
            tab.interaction.select(atom);
        }
    }

    /// Delete the selected atoms (every rendered copy of them) as one
    /// undoable step.
    pub fn delete_selected(&mut self) {
        let tab = self.active_tab_mut();
        if tab.interaction.selected.is_empty() {
            crate::utils::console::log_info("No atoms selected.");
            return;
        }
        let Some(structure) = &tab.structure else {
            crate::utils::console::log_info("No structure loaded.");
            return;
        };
        // Ghost copies share an original_index: delete each atom once.
        let mut indices: Vec<usize> =
            tab.interaction.selected.values().map(|s| s.original_index).collect();
        indices.sort_unstable();
        indices.dedup();
        let new = crate::physics::operations::basis::remove_selection(structure, &indices);
        let op = format!("Deleted {} atom(s)", indices.len());
        tab.commit(&op, new, Edit::Reindexed);
    }

    /// Take hold of `grabbed` to move it: with the rest of the selection when
    /// it is part of it, alone when it is not. `view` is the projection it was
    /// picked in.
    pub fn begin_atom_drag(&mut self, grabbed: SelectedAtom, view: crate::rendering::scene::SceneBounds) {
        let interaction = &mut self.active_tab_mut().interaction;
        // Any copy of a selected atom takes hold of the selection: copies
        // move together.
        let selected = interaction.selected.values().any(|a| a.original_index == grabbed.original_index);
        let atoms = if selected {
            interaction.selected.values().map(|a| a.original_index).collect()
        } else {
            [grabbed.original_index].into()
        };
        interaction.atom_drag = Some(AtomDrag { atoms, grabbed, delta: [0.0; 3], view, cancelled: false });
    }

    /// The pointer is now (dx, dy) pixels from where the drag began.
    pub fn drag_atoms_to(&mut self, dx: f64, dy: f64) {
        if let Some(d) = self.active_tab_mut().interaction.atom_drag.as_mut().filter(|d| !d.cancelled) {
            d.delta = d.view.drag_vector(dx, dy);
        }
    }

    /// Let go of the atoms: their move becomes one edit, and the selection
    /// stays as it was. A drag left behind on another tab is dropped. Returns
    /// whether anything moved.
    pub fn end_atom_drag(&mut self) -> bool {
        use crate::physics::operations::atom_edit;
        let active = self.active_tab_index;
        let mut drag = None;
        for (i, tab) in self.tabs.iter_mut().enumerate() {
            let taken = tab.interaction.atom_drag.take();
            if i == active {
                drag = taken;
            }
        }
        let Some(d) = drag.filter(|d| !d.cancelled && d.delta != [0.0; 3]) else { return false };
        let tab = self.active_tab_mut();
        let Some(s) = &tab.structure else { return false };
        let mut moved: Vec<usize> = d.atoms.into_iter().collect();
        moved.sort_unstable();
        let mut new = atom_edit::translate_atoms(s, &moved, d.delta);
        // Images are not drawn for a molecular system, so there is nothing to
        // bring back into view.
        let wrapped = if new.is_periodic && tab.topology().is_none() {
            atom_edit::wrap_far_atoms(&mut new, &moved, crate::rendering::scene::COORD_RANGE)
        } else {
            0
        };
        let [x, y, z] = d.delta;
        let what = match moved.as_slice() {
            [i] => format!("{} #{i}", new.atoms[*i].element),
            many => format!("{} atoms", many.len()),
        };
        let op = format!("Moved {what} by {:.3} Å ({x:.3}, {y:.3}, {z:.3})", (x * x + y * y + z * z).sqrt());
        let contact = atom_edit::closest_contact(&new, &moved);
        let close = contact.filter(|&(i, j, dist)| atom_edit::overlapping(&new, i, j, dist)).map(|(i, j, dist)| {
            format!(
                "{} #{i} is now only {dist:.3} Å from {} #{j}: the atoms overlap.",
                new.atoms[i].element, new.atoms[j].element
            )
        });

        let picks: Vec<SelectedAtom> = tab.interaction.selected_in_order().into_iter().cloned().collect();
        tab.commit(&op, new, Edit::Geometry);
        if wrapped > 0 {
            crate::utils::console::log_info(&format!(
                "{wrapped} atom(s) taken out of the cell were put back in it by whole lattice vectors."
            ));
        }
        if let Some(text) = close {
            crate::utils::console::log_warn(&text);
        }
        self.reselect(picks);
        true
    }

    /// Pick the same instances again after an edit that moved atoms but kept
    /// their indices; an image no longer drawn gives way to the atom itself.
    fn reselect(&mut self, picks: Vec<SelectedAtom>) {
        if picks.is_empty() {
            return;
        }
        let (atoms, _, _) =
            crate::rendering::scene::calculate_scene(self.active_tab(), &self.config, 1.0, 1.0, false, None, None);
        let drawn: HashMap<usize, [f64; 3]> =
            atoms.iter().filter(|a| !a.is_coord_only).map(|a| (a.unique_id, a.cart_pos)).collect();
        let own: HashMap<usize, (usize, [f64; 3])> =
            atoms.iter().filter(|a| !a.is_ghost).map(|a| (a.original_index, (a.unique_id, a.cart_pos))).collect();
        let interaction = &mut self.active_tab_mut().interaction;
        for p in picks {
            let place = drawn.get(&p.unique_id).map(|&c| (p.unique_id, c)).or_else(|| own.get(&p.original_index).copied());
            if let Some((unique_id, cart_pos)) = place {
                interaction.select(SelectedAtom { unique_id, cart_pos, ..p });
            }
        }
    }

    /// Select the in-cell instance of each atom in `indices`, in that pick
    /// order, replacing the selection. Used after an edit that clears the
    /// selection (add, move) so the edited atoms stay picked.
    pub fn select_atoms(&mut self, indices: &[usize]) {
        // Instance ids depend only on the structure, not the canvas size.
        let (atoms, _, _) = crate::rendering::scene::calculate_scene(
            self.active_tab(),
            &self.config,
            1.0,
            1.0,
            false,
            None,
            None,
        );
        let interaction = &mut self.active_tab_mut().interaction;
        interaction.selected.clear();
        for &i in indices {
            if let Some(a) = atoms.iter().find(|a| a.original_index == i && !a.is_ghost) {
                interaction.select(SelectedAtom {
                    unique_id: a.unique_id,
                    original_index: i,
                    cart_pos: a.cart_pos,
                    element: a.element.clone(),
                    seq: 0,
                });
            }
        }
    }

    pub fn undo(&mut self) {
        if !self.active_tab_mut().undo() {
            crate::utils::console::log_info("Nothing to undo.");
        }
    }

    pub fn redo(&mut self) {
        if !self.active_tab_mut().redo() {
            crate::utils::console::log_info("Nothing to redo.");
        }
    }
}

impl Default for AppState {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn crystal_tools_are_off_for_meshes_and_molecules_only() {
        use crate::model::topology::Topology;
        use crate::model::{Atom, Structure};
        use std::sync::Arc;
        let atom = |el: &str, x: f64| Atom {
            element: el.into(),
            position: [x, 0.0, 0.0],
            original_index: 0,
            oxidation: None,
            occupancy: 1.0,
            magmom: None,
        };
        let tab = |els: &[&str], topology: Option<Topology>| {
            let mut t = TabState::new(&Config::default());
            t.structure = Some(Structure {
                lattice: [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]],
                atoms: els.iter().enumerate().map(|(i, e)| atom(e, i as f64)).collect(),
                formula: String::new(),
                is_periodic: true,
            });
            t.topology = topology.map(Arc::new);
            t
        };
        let cell = crate::io::ovf::SITE_NAME;
        assert!(tab(&[cell, cell, cell], None).not_a_crystal().is_some(), "OVF mesh");
        assert!(tab(&["Na", "Cl"], None).not_a_crystal().is_none(), "a crystal");
        let four = ["C", "H", "C", "H"];
        let bonded = Topology::new(4, None, vec![[0, 1], [2, 3]]);
        assert!(tab(&four, Some(bonded)).not_a_crystal().is_some(), "molecules with bonds");
        let two_molecules = Topology::new(4, Some(vec![1, 1, 2, 2]), vec![]);
        assert!(tab(&four, Some(two_molecules)).not_a_crystal().is_some(), "two molecules");
        // LAMMPS crystals in `full` style: one molecule, or one per atom.
        let one = Topology::new(4, Some(vec![1, 1, 1, 1]), vec![]);
        assert!(tab(&four, Some(one)).not_a_crystal().is_none(), "one molecule");
        let each = Topology::new(4, Some(vec![1, 2, 3, 4]), vec![]);
        assert!(tab(&four, Some(each)).not_a_crystal().is_none(), "one per atom");
    }

    use super::*;
    use crate::model::structure::Atom;

    fn chain(elements: &[&str]) -> Structure {
        let atoms = elements
            .iter()
            .enumerate()
            .map(|(i, el)| Atom {
                element: el.to_string(),
                position: [i as f64, 0.0, 0.0],
                original_index: i,
                oxidation: None,
                occupancy: 1.0,
                magmom: None,
            })
            .collect();
        Structure {
            lattice: [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]],
            atoms,
            formula: String::new(),
            is_periodic: true,
        }
    }

    fn elements(tab: &TabState) -> Vec<String> {
        tab.structure.as_ref().unwrap().atoms.iter().map(|a| a.element.clone()).collect()
    }

    fn tab_with(s: Structure) -> TabState {
        let mut tab = TabState::new(&Config::default());
        tab.structure = Some(s);
        tab
    }

    #[test]
    fn undo_redo_walk_the_history() {
        let mut tab = tab_with(chain(&["Fe", "O"]));
        tab.commit("a", chain(&["Co", "O"]), Edit::Species);
        tab.commit("b", chain(&["Co"]), Edit::Reindexed);
        assert!(tab.undo());
        assert_eq!(elements(&tab), ["Co", "O"]);
        assert!(tab.undo());
        assert_eq!(elements(&tab), ["Fe", "O"]);
        assert!(!tab.undo());
        assert!(tab.redo());
        assert!(tab.redo());
        assert_eq!(elements(&tab), ["Co"]);
        assert!(!tab.redo());
    }

    #[test]
    fn a_new_edit_drops_the_redo_history() {
        let mut tab = tab_with(chain(&["Fe"]));
        tab.commit("a", chain(&["Co"]), Edit::Species);
        tab.undo();
        tab.commit("b", chain(&["Ni"]), Edit::Species);
        assert!(!tab.redo());
        tab.undo();
        assert_eq!(elements(&tab), ["Fe"]);
    }

    #[test]
    fn history_is_bounded() {
        let mut tab = tab_with(chain(&["Fe"]));
        for _ in 0..History::LIMIT + 10 {
            tab.commit("x", chain(&["Fe"]), Edit::Species);
        }
        let mut n = 0;
        while tab.undo() {
            n += 1;
        }
        assert_eq!(n, History::LIMIT);
    }

    #[test]
    fn edit_kind_decides_what_per_atom_state_survives() {
        let sel = SelectedAtom {
            unique_id: 0,
            original_index: 0,
            cart_pos: [0.0; 3],
            element: "Fe".into(),
            seq: 0,
        };
        let mut tab = tab_with(chain(&["Fe", "O"]));
        tab.interaction.select(sel.clone());
        tab.overrides.insert(1, AtomOverride { color: Some((1.0, 0.0, 0.0)), ..Default::default() });

        tab.commit("species", chain(&["Co", "O"]), Edit::Species);
        assert_eq!(tab.interaction.selected.len(), 1);
        assert!(tab.overrides.contains_key(&1));

        // Appending keeps overrides; undoing the append prunes the ones
        // past the end.
        tab.commit("append", chain(&["Co", "O", "H"]), Edit::Geometry);
        assert!(tab.interaction.selected.is_empty());
        tab.overrides.insert(2, AtomOverride::default());
        tab.undo();
        assert!(tab.overrides.contains_key(&1));
        assert!(!tab.overrides.contains_key(&2));

        tab.commit("delete", chain(&["Co"]), Edit::Reindexed);
        assert!(tab.overrides.is_empty());
    }

    #[test]
    fn delete_selected_is_undoable_and_updates_the_formula() {
        let mut app = AppState {
            load_jobs: vec![],
            tabs: vec![tab_with(chain(&["Fe", "O", "O"]))],
            active_tab_index: 0,
            config: Config::default(),
        };
        for (uid, idx) in [(0, 1), (7, 1)] {
            // Two rendered copies of the same atom delete it once.
            app.active_tab_mut().interaction.select(SelectedAtom {
                unique_id: uid,
                original_index: idx,
                cart_pos: [0.0; 3],
                element: "O".into(),
                seq: 0,
            });
        }
        app.delete_selected();
        assert_eq!(elements(app.active_tab()), ["Fe", "O"]);
        assert_eq!(app.active_tab().structure.as_ref().unwrap().formula, "FeO");
        app.undo();
        assert_eq!(elements(app.active_tab()), ["Fe", "O", "O"]);
    }

    /// An app showing `s` in an 800 × 600 window, turned so that the screen
    /// axes are not the cell's.
    fn app_with(s: Structure) -> AppState {
        let mut app =
            AppState { load_jobs: vec![], tabs: vec![tab_with(s)], active_tab_index: 0, config: Config::default() };
        app.active_tab_mut().view.set_euler_xyz_deg(20.0, 35.0, 10.0);
        app
    }

    type Scene = (Vec<crate::rendering::scene::RenderAtom>, crate::rendering::scene::SceneBounds);

    fn scene(app: &AppState) -> Scene {
        let (atoms, _, bounds) =
            crate::rendering::scene::calculate_scene(app.active_tab(), &app.config, 800.0, 600.0, false, None, None);
        (atoms, bounds)
    }

    /// The atom itself (not an image) as picked on screen.
    fn instance(app: &AppState, index: usize) -> SelectedAtom {
        let (atoms, _) = scene(app);
        let a = atoms.iter().find(|a| a.original_index == index && !a.is_ghost).unwrap();
        SelectedAtom {
            unique_id: a.unique_id,
            original_index: index,
            cart_pos: a.cart_pos,
            element: a.element.clone(),
            seq: 0,
        }
    }

    fn on_screen(app: &AppState, unique_id: usize) -> [f64; 3] {
        scene(app).0.iter().find(|a| a.unique_id == unique_id).unwrap().screen_pos
    }

    #[test]
    fn a_dragged_atom_stays_under_the_pointer_and_at_its_depth() {
        let mut app = app_with(chain(&["Fe", "O", "O"]));
        let grabbed = instance(&app, 1);
        let (id, before, other) = (grabbed.unique_id, on_screen(&app, grabbed.unique_id), instance(&app, 0).unique_id);
        let still = on_screen(&app, other);
        let (_, bounds) = scene(&app);
        app.begin_atom_drag(grabbed, bounds);
        // Far enough to leave the cell, where the fit to the window would
        // otherwise zoom out, and the atom would stop being drawn.
        for (dx, dy) in [(30.0, -12.0), (900.0, 700.0)] {
            app.drag_atoms_to(dx, dy);
            let now = on_screen(&app, id);
            assert!((now[0] - before[0] - dx).abs() < 1e-6 && (now[1] - before[1] - dy).abs() < 1e-6, "{now:?}");
            assert!((now[2] - before[2]).abs() < 1e-9, "depth changed");
            assert_eq!(on_screen(&app, other), still, "the rest of the view must hold still");
        }
        // Nothing is edited until the button is released.
        assert_eq!(app.active_tab().structure.as_ref().unwrap().atoms[1].position, [1.0, 0.0, 0.0]);
        assert!(!app.active_tab().history.can_undo());
    }

    #[test]
    fn letting_go_is_one_undoable_edit_that_keeps_the_selection() {
        let mut app = app_with(chain(&["Fe", "O", "O"]));
        for i in [2, 0] {
            let a = instance(&app, i);
            app.toggle_selection(a);
        }
        let (_, bounds) = scene(&app);
        let d = bounds.drag_vector(25.0, 10.0);
        // Atom 2 is selected, so atom 0 goes with it; atom 1 stays.
        let grabbed = instance(&app, 2);
        app.begin_atom_drag(grabbed, bounds);
        for step in 1..=5 {
            app.drag_atoms_to(5.0 * step as f64, 2.0 * step as f64);
        }
        assert!(app.end_atom_drag());
        let at = |app: &AppState, i: usize| app.active_tab().structure.as_ref().unwrap().atoms[i].position;
        for (i, x0) in [(0, 0.0), (2, 2.0)] {
            for (got, want) in at(&app, i).iter().zip([x0 + d[0], d[1], d[2]]) {
                assert!((got - want).abs() < 1e-9);
            }
        }
        assert_eq!(at(&app, 1), [1.0, 0.0, 0.0]);
        // Same atoms, same order, measured where they are now.
        let picked: Vec<(usize, [f64; 3])> = app
            .active_tab()
            .interaction
            .selected_in_order()
            .iter()
            .map(|a| (a.original_index, a.cart_pos))
            .collect();
        assert_eq!(picked.iter().map(|p| p.0).collect::<Vec<_>>(), [2, 0]);
        for (i, p) in picked {
            assert!(p.iter().zip(at(&app, i)).all(|(a, b)| (a - b).abs() < 1e-9));
        }
        app.undo();
        assert_eq!(at(&app, 2), [2.0, 0.0, 0.0]);
        assert!(!app.active_tab().history.can_undo(), "one drag is one step");
    }

    #[test]
    fn an_unselected_atom_moves_alone() {
        let mut app = app_with(chain(&["Fe", "O", "O"]));
        let sel = instance(&app, 0);
        app.toggle_selection(sel);
        let (_, bounds) = scene(&app);
        let grabbed = instance(&app, 1);
        app.begin_atom_drag(grabbed, bounds);
        app.drag_atoms_to(20.0, 0.0);
        assert!(app.end_atom_drag());
        let s = app.active_tab().structure.as_ref().unwrap();
        assert_eq!(s.atoms[0].position, [0.0; 3]);
        assert_ne!(s.atoms[1].position, [1.0, 0.0, 0.0]);
        let ids: Vec<usize> = app.active_tab().interaction.selected.values().map(|a| a.original_index).collect();
        assert_eq!(ids, [0]);
    }

    #[test]
    fn an_atom_taken_far_out_of_the_cell_comes_back_into_it() {
        let mut app = app_with(chain(&["Fe", "O"]));
        let (_, bounds) = scene(&app);
        let grabbed = instance(&app, 1);
        app.begin_atom_drag(grabbed, bounds);
        app.drag_atoms_to(5000.0, 3000.0);
        assert!(app.end_atom_drag());
        let p = app.active_tab().structure.as_ref().unwrap().atoms[1].position;
        assert!(p.iter().all(|x| (0.0..10.0).contains(x)), "{p:?}");
    }

    #[test]
    fn a_drag_that_is_called_off_changes_nothing() {
        let mut app = app_with(chain(&["Fe", "O"]));
        let start = |app: &mut AppState| {
            let (_, bounds) = scene(app);
            let grabbed = instance(app, 1);
            app.begin_atom_drag(grabbed, bounds);
            app.drag_atoms_to(40.0, 0.0);
        };
        // Esc.
        start(&mut app);
        app.active_tab_mut().interaction.atom_drag.as_mut().unwrap().cancelled = true;
        app.drag_atoms_to(80.0, 0.0);
        assert!(!app.end_atom_drag());
        // An edit from the keyboard in the meantime.
        start(&mut app);
        app.active_tab_mut().commit("x", chain(&["Fe"]), Edit::Reindexed);
        assert!(!app.end_atom_drag());
        assert_eq!(elements(app.active_tab()), ["Fe"]);
        // Another tab in front when the button is released.
        start_on_first_then_switch(&mut app);
        assert!(!app.end_atom_drag());
        assert!(app.tabs.iter().all(|t| t.interaction.atom_drag.is_none()));
    }

    fn start_on_first_then_switch(app: &mut AppState) {
        let (_, bounds) = scene(app);
        let grabbed = instance(app, 0);
        app.begin_atom_drag(grabbed, bounds);
        app.drag_atoms_to(40.0, 0.0);
        app.tabs.push(tab_with(chain(&["Ni"])));
        app.active_tab_index = 1;
    }

    #[test]
    fn a_result_from_a_worker_finds_its_tab_only_while_nothing_changed() {
        let s = chain(&["Fe", "O"]);
        let mut app = app_with(s.clone());
        app.tabs.insert(0, tab_with(chain(&["Ni"])));
        let id = app.tabs[1].id;
        assert_ne!(app.tabs[0].id, id);
        // Closing a tab before it moves it, and it is still found.
        app.remove_tab(0);
        assert!(app.tab_unchanged(id, &s).is_some());
        app.tabs[0].commit("x", chain(&["Co", "O"]), Edit::Species);
        assert!(app.tab_unchanged(id, &s).is_none(), "edited meanwhile");
        app.tabs[0].undo();
        assert!(app.tab_unchanged(id, &s).is_some());
        app.remove_tab(0);
        assert!(app.tab_unchanged(id, &s).is_none(), "closed meanwhile");
    }
}
