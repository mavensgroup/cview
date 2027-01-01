// src/config.rs
// Persistent preferences — serialized to ~/.config/cview/settings.json
//
// Settings are grouped into:
//   GENERAL     — loaded into ViewState on tab creation (all effective)
//   APPEARANCE  — colors in RenderStyle, display toggles
//   EXPORT/PLOT — font sizes, line widths, default colormap for charge density export
//
// Legacy/aspirational fields are retained for backward-compatible JSON deserialization
// but are NOT exposed in the Preferences UI.  They carry `#[serde(default)]` so
// missing keys in old config files won't cause parse failures.

use directories::ProjectDirs;
use serde::{Deserialize, Serialize};
use std::cell::RefCell;
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufReader, BufWriter};
use std::path::PathBuf;
use std::rc::Rc;

// Import SOTA sprite cache
use crate::model::elements::ColorScheme;
use crate::rendering::sprite_cache::SpriteCache;

// ============================================================================
// ENUMS
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub enum RotationCenter {
    #[default]
    Centroid,
    UnitCell,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum ExportFormat {
    Png,
    Pdf,
}

/// How moment arrows are coloured.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub enum MomentColorMode {
    /// Up/Down when the moments are collinear, Direction when they are not
    /// (canted, spirals, skyrmions).
    #[default]
    Auto,
    /// Up or down along the structure's magnetic axis (the direction of
    /// its largest moment): sublattices of an antiferro- or ferrimagnet.
    UpDown,
    /// Hue from the in-plane angle; white at +z, black at −z (the usual
    /// spin-texture colouring).
    Direction,
    /// m_z on a Blue–Cyan–Green–Yellow–Orange–Red rainbow scale (as in
    /// Nature / npj Computational Materials skyrmion figures).
    MzRainbow,
    /// m_z on the CHGCAR plotter's diverging Blue–White–Red scale.
    Mz,
    /// One colour for every arrow.
    Single,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub enum ColorMode {
    #[default]
    Element,
    BondValence,
    Coordination,
    Charge,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub enum RenderQuality {
    #[default]
    Fast,
    High,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub enum AntialiasLevel {
    None,
    Fast,
    #[default]
    Good,
    Best,
}

// ============================================================================
// EXPORT / PLOT SETTINGS
// ============================================================================

/// Settings for charge density plot export (font sizes, line widths, default colormap).
/// All values are user-tunable via the Preferences → Export / Plot tab.
#[derive(Serialize, Deserialize, Debug, Clone)]
pub struct ExportPlotSettings {
    // LEGACY: the fonts and line width of density slices before they took
    // the plot style's. Read so old files keep loading; not shown.
    /// Axis label font size in pt (e.g. "a (Å)")
    #[serde(default = "d_font_axis")]
    pub font_size_axis_label: f64,
    /// Tick number font size in pt
    #[serde(default = "d_font_tick")]
    pub font_size_tick_label: f64,
    /// Plane annotation font size in pt (e.g. "(001) z = 0.500")
    #[serde(default = "d_font_annotation")]
    pub font_size_annotation: f64,
    /// Colorbar value font size in pt
    #[serde(default = "d_font_colorbar")]
    pub font_size_colorbar: f64,
    /// Isoline line width for export
    #[serde(default = "d_isoline_width")]
    pub isoline_line_width: f64,
    /// Colour map a density slice starts with: 0 = automatic (the plot style's),
    /// 1 = plasma, 2 = bwr, 3 = gray
    #[serde(default = "d_colormap_idx")]
    pub default_colormap: usize,
}

fn d_plot_style() -> String {
    crate::rendering::mpl_style::DEFAULT_SPEC.to_string()
}

fn d_symmetry_tolerance() -> f64 {
    crate::physics::analysis::symmetry::DEFAULT_TOLERANCE
}

fn d_font_axis() -> f64 {
    18.0
}
fn d_font_tick() -> f64 {
    14.0
}
fn d_font_annotation() -> f64 {
    16.0
}
fn d_font_colorbar() -> f64 {
    13.0
}
fn d_isoline_width() -> f64 {
    1.8
}
fn d_colormap_idx() -> usize {
    0
}

impl Default for ExportPlotSettings {
    fn default() -> Self {
        Self {
            font_size_axis_label: 18.0,
            font_size_tick_label: 14.0,
            font_size_annotation: 16.0,
            font_size_colorbar: 13.0,
            isoline_line_width: 1.8,
            default_colormap: 0,
        }
    }
}

// ============================================================================
// RENDER STYLE
// ============================================================================

#[derive(Clone, Debug)]
pub struct RenderStyle {
    pub atom_scale: f64,
    pub bond_radius: f64,
    pub bond_color: (f64, f64, f64),
    pub background_color: (f64, f64, f64),
    pub metallic: f64,
    pub roughness: f64,
    pub transmission: f64,
    pub element_colors: HashMap<String, (f64, f64, f64)>,
    pub color_mode: ColorMode,
    // BVS thresholds live here (per-tab, tuned live via sidebar sliders).
    // These are NOT exposed in Preferences — they are structure-dependent.
    pub bvs_threshold_good: f64,
    pub bvs_threshold_warn: f64,

    // Polyhedra settings. `polyhedra_settings` is per-structure and session
    // only (which elements, colour-by). `polyhedra_style` is how they are
    // drawn: saved, edited in Preferences, copied into each new tab.
    pub polyhedra_settings: Option<PolyhedraSettings>,
    pub polyhedra_style: PolyhedraStyle,

    // SOTA LRU sprite cache (not serialized)
    pub atom_cache: Rc<RefCell<SpriteCache>>,
    pub show_labels: bool,

    // Magnetic moment arrows. Session-only, like `show_labels`: they only
    // matter for structures that carry moments.
    pub show_moments: bool,
    /// Arrow length per μB, Å.
    pub moment_scale: f64,
    pub moment_color_mode: MomentColorMode,
    /// Hide the spheres of atoms that carry a moment, leaving the arrows
    /// (spin textures, where the spheres hide the pattern).
    pub moment_arrows_only: bool,
    /// Draw a faded cell colour-map underlay on OVF magnetization meshes.
    pub moment_color_map: bool,
    /// Draw an arrow on every n-th cell of an OVF magnetization mesh.
    pub moment_stride: usize,
    /// Up arrows, and every arrow in `Single` mode.
    pub moment_color: (f64, f64, f64),
    pub moment_color_down: (f64, f64, f64),
}

// Manual Serialize implementation (skip atom_cache)
impl Serialize for RenderStyle {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        use serde::ser::SerializeStruct;
        let mut state = serializer.serialize_struct("RenderStyle", 11)?;
        state.serialize_field("atom_scale", &self.atom_scale)?;
        state.serialize_field("bond_radius", &self.bond_radius)?;
        state.serialize_field("bond_color", &self.bond_color)?;
        state.serialize_field("background_color", &self.background_color)?;
        state.serialize_field("metallic", &self.metallic)?;
        state.serialize_field("roughness", &self.roughness)?;
        state.serialize_field("transmission", &self.transmission)?;
        state.serialize_field("color_mode", &self.color_mode)?;
        state.serialize_field("bvs_threshold_good", &self.bvs_threshold_good)?;
        state.serialize_field("bvs_threshold_warn", &self.bvs_threshold_warn)?;
        state.serialize_field("polyhedra_style", &self.polyhedra_style)?;
        state.end()
    }
}

// Manual Deserialize implementation
impl<'de> Deserialize<'de> for RenderStyle {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        #[derive(Deserialize)]
        struct RenderStyleData {
            atom_scale: f64,
            bond_radius: f64,
            bond_color: (f64, f64, f64),
            background_color: (f64, f64, f64),
            metallic: f64,
            roughness: f64,
            transmission: f64,
            color_mode: ColorMode,
            bvs_threshold_good: f64,
            bvs_threshold_warn: f64,
            // Absent in settings files written before polyhedra styling was saved.
            #[serde(default)]
            polyhedra_style: PolyhedraStyle,
        }

        let data = RenderStyleData::deserialize(deserializer)?;
        Ok(RenderStyle {
            atom_scale: data.atom_scale,
            bond_radius: data.bond_radius,
            bond_color: data.bond_color,
            background_color: data.background_color,
            metallic: data.metallic,
            roughness: data.roughness,
            transmission: data.transmission,
            element_colors: HashMap::new(),
            color_mode: data.color_mode,
            bvs_threshold_good: data.bvs_threshold_good,
            bvs_threshold_warn: data.bvs_threshold_warn,
            polyhedra_settings: None,
            polyhedra_style: data.polyhedra_style,
            atom_cache: Rc::new(RefCell::new(SpriteCache::default())),
            show_labels: false,
            show_moments: true,
            moment_scale: DEFAULT_MOMENT_SCALE,
            moment_color_mode: MomentColorMode::default(),
            moment_arrows_only: false,
            moment_color_map: true,
            moment_stride: 1,
            moment_color: DEFAULT_MOMENT_COLOR,
            moment_color_down: DEFAULT_MOMENT_COLOR_DOWN,
        })
    }
}

impl RenderStyle {
    /// This style with a sprite cache of its own (a clone would share it).
    fn with_fresh_cache(&self, cache_size_mb: usize) -> Self {
        // The size comes from a file people can edit: 0 would cache nothing,
        // and a huge one would be reserved up front.
        let mb = cache_size_mb.clamp(16, 2048);
        Self { atom_cache: Rc::new(RefCell::new(SpriteCache::new(mb as f64))), ..self.clone() }
    }
}

impl Default for RenderStyle {
    fn default() -> Self {
        Self {
            atom_scale: 0.4,
            bond_radius: 0.12,
            bond_color: (0.5, 0.5, 0.5),
            background_color: (0.9, 0.9, 0.9),
            metallic: 0.0,
            roughness: 0.3,
            transmission: 0.0,
            element_colors: HashMap::new(),
            color_mode: ColorMode::Element,
            bvs_threshold_good: 0.15,
            bvs_threshold_warn: 0.40,
            polyhedra_settings: None,
            polyhedra_style: PolyhedraStyle::default(),
            atom_cache: Rc::new(RefCell::new(SpriteCache::default())),
            show_labels: false,
            show_moments: true,
            moment_scale: DEFAULT_MOMENT_SCALE,
            moment_color_mode: MomentColorMode::default(),
            moment_arrows_only: false,
            moment_color_map: true,
            moment_stride: 1,
            moment_color: DEFAULT_MOMENT_COLOR,
            moment_color_down: DEFAULT_MOMENT_COLOR_DOWN,
        }
    }
}

/// Visible arrow length (outside the atom, both ends together) per μB, Å:
/// 3.6 μB on Fe in FeO sticks out 0.9 Å each way.
pub const DEFAULT_MOMENT_SCALE: f64 = 0.5;
pub const DEFAULT_MOMENT_COLOR: (f64, f64, f64) = (0.80, 0.10, 0.10);
pub const DEFAULT_MOMENT_COLOR_DOWN: (f64, f64, f64) = (0.10, 0.30, 0.85);

// ============================================================================
// MAIN CONFIG
// ============================================================================

#[derive(Serialize, Deserialize, Debug, Clone)]
pub struct Config {
    // ── GENERAL (7) — all effective via ViewState::from_config ──
    #[serde(default = "d_true")]
    pub default_show_full_cell: bool,
    #[serde(default = "d_true")]
    pub default_show_bonds: bool,
    #[serde(default = "d_bond_tol")]
    pub default_bond_tolerance: f64,
    #[serde(default)]
    pub rotation_mode: RotationCenter,
    #[serde(default = "d_one")]
    pub default_zoom: f64,
    #[serde(default = "d_true")]
    pub auto_center_structure: bool,
    #[serde(default)]
    pub remember_last_view: bool,
    /// Frame of a multi-frame file (relaxation, MD) shown on open.
    #[serde(default)]
    pub open_frame: crate::model::trajectory::FrameChoice,

    // ── APPEARANCE (6) — colors live in style, toggles via ViewState ──
    #[serde(default)]
    pub color_scheme: ColorScheme,
    #[serde(default)]
    pub render_quality: RenderQuality,
    #[serde(default = "d_true")]
    pub default_show_axes: bool,
    #[serde(default = "d_true")]
    pub default_show_unit_cell: bool,
    #[serde(default = "d_true")]
    pub show_ghost_atoms: bool,
    #[serde(default = "d_atom_scale")]
    pub default_atom_scale: f64,
    #[serde(default = "d_bond_rad")]
    pub default_bond_radius: f64,

    // ── EXPORT / PLOT — charge density export defaults ──
    #[serde(default)]
    pub export_plot: ExportPlotSettings,
    /// Matplotlib style for plots (DOS now), as `plt.style.use` names it:
    /// style names or `.mplstyle` paths, comma-separated.
    #[serde(default = "d_plot_style")]
    pub plot_style: String,
    /// How far atoms may be from their symmetric places, Å: one value for
    /// the Symmetry tab, the band path, cell conversion and the Space Group
    /// Builder. Set in the Symmetry tab.
    #[serde(default = "d_symmetry_tolerance")]
    pub symmetry_tolerance: f64,

    // ── LEGACY — retained for backward-compat JSON deserialization only ──
    // These fields are NOT exposed in the Preferences UI.
    #[serde(default)]
    pub auto_calc_bvs: bool,
    #[serde(default = "d_true")]
    pub show_bvs_report: bool,
    #[serde(default = "d_true")]
    pub warn_poor_bvs: bool,
    #[serde(default)]
    pub antialias_level: AntialiasLevel,
    #[serde(default = "d_max_atoms")]
    pub max_atoms_display: usize,
    #[serde(default = "d_true")]
    pub use_hardware_acceleration: bool,
    #[serde(default = "d_true")]
    pub enable_sprite_cache: bool,
    #[serde(default = "d_cache")]
    pub cache_size_mb: usize,
    #[serde(default)]
    pub show_fps: bool,
    #[serde(default)]
    pub verbose_logging: bool,
    #[serde(default)]
    pub enable_experimental: bool,
    #[serde(default)]
    pub show_measurement_labels: bool,
    #[serde(default)]
    pub auto_detect_format: bool,
    #[serde(default)]
    pub style: RenderStyle,
    #[serde(default)]
    pub load_conventional: bool,
}

// Defaults
fn d_true() -> bool {
    true
}
fn d_one() -> f64 {
    1.0
}
fn d_bond_tol() -> f64 {
    1.15
}
fn d_atom_scale() -> f64 {
    0.4
}
fn d_bond_rad() -> f64 {
    0.12
}
fn d_max_atoms() -> usize {
    10000
}
fn d_cache() -> usize {
    200
}

impl Default for Config {
    fn default() -> Self {
        Self {
            default_show_full_cell: true,
            default_show_bonds: true,
            default_bond_tolerance: 1.15,
            rotation_mode: RotationCenter::Centroid,
            default_zoom: 1.0,
            auto_center_structure: true,
            remember_last_view: false,
            open_frame: Default::default(),

            color_scheme: ColorScheme::default(),
            render_quality: RenderQuality::Fast,
            default_show_axes: true,
            default_show_unit_cell: true,
            show_ghost_atoms: true,
            default_atom_scale: 0.4,
            default_bond_radius: 0.12,

            export_plot: ExportPlotSettings::default(),
            plot_style: d_plot_style(),
            symmetry_tolerance: d_symmetry_tolerance(),

            // Legacy — kept for serde compat
            auto_calc_bvs: false,
            show_bvs_report: true,
            warn_poor_bvs: true,
            antialias_level: AntialiasLevel::Good,
            max_atoms_display: 10000,
            use_hardware_acceleration: true,
            enable_sprite_cache: true,
            cache_size_mb: 200,
            show_fps: false,
            verbose_logging: false,
            enable_experimental: false,
            show_measurement_labels: false,
            auto_detect_format: true,

            style: RenderStyle::default(),
            load_conventional: false,
        }
    }
}

impl Config {
    /// The style a new tab starts with: the saved one, with the default atom
    /// scale and bond radius of Preferences and a sprite cache of its own.
    pub fn tab_style(&self) -> RenderStyle {
        let mut style = self.style.with_fresh_cache(self.cache_size_mb);
        // As far as the sliders go; a hand-edited 0 would hide every atom.
        style.atom_scale = self.default_atom_scale.clamp(0.1, 1.5);
        style.bond_radius = self.default_bond_radius.clamp(0.01, 0.5);
        style
    }

    pub fn load() -> (Self, String) {
        let path = Self::get_path();
        if path.exists() {
            match File::open(&path) {
                Ok(file) => {
                    let reader = BufReader::new(file);
                    match serde_json::from_reader(reader) {
                        Ok(cfg) => (cfg, format!("Config loaded from {:?}", path)),
                        Err(e) => (Self::default(), format!("Error: {}. Using defaults.", e)),
                    }
                }
                Err(e) => (Self::default(), format!("Error: {}. Using defaults.", e)),
            }
        } else {
            (
                Self::default(),
                "No config found. Using defaults.".to_string(),
            )
        }
    }

    pub fn save(&self) -> String {
        let path = Self::get_path();
        if let Some(parent) = path.parent() {
            let _ = fs::create_dir_all(parent);
        }

        match File::create(&path) {
            Ok(file) => {
                let writer = BufWriter::new(file);
                match serde_json::to_writer_pretty(writer, self) {
                    Ok(_) => format!("Config saved to {:?}", path),
                    Err(e) => format!("Failed: {}", e),
                }
            }
            Err(e) => format!("Could not create config: {}", e),
        }
    }

    fn get_path() -> PathBuf {
        if let Some(proj) = ProjectDirs::from("com", "example", "cview") {
            proj.config_dir().join("settings.json")
        } else {
            PathBuf::from("settings.json")
        }
    }
}

// ============================================================================
// POLYHEDRA SETTINGS
// ============================================================================

/// Per-structure polyhedra choices (session only): what is drawn, not how.
#[derive(Debug, Clone)]
pub struct PolyhedraSettings {
    pub show_polyhedra: bool,
    pub enabled_elements: Vec<String>,
    pub min_coordination: usize,
    pub max_coordination: usize,
    pub color_mode: PolyhedraColorMode,
    /// Hard distance cap for coordination bonds (Å). Overrides the covalent-radius
    /// formula when set below the formula result. User-tunable via sidebar slider.
    pub max_bond_dist: f64,
}

/// What colours a polyhedron.
#[derive(Debug, Clone, PartialEq)]
pub enum PolyhedraColorMode {
    /// The centre atom's element colour.
    Element,
    Custom(f64, f64, f64),
    /// A computed property, mapped through the style's colormap.
    Property(PolyProperty),
}

/// Per-polyhedron quantities that can colour it. Metric definitions are in
/// `rendering::polyhedra::PolyhedronMetrics`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PolyProperty {
    Coordination,
    MeanBondLength,
    BaurDistortion,
    QuadraticElongation,
    AngleVariance,
    Volume,
}

impl PolyProperty {
    pub const ALL: [PolyProperty; 6] = [
        PolyProperty::Coordination,
        PolyProperty::MeanBondLength,
        PolyProperty::BaurDistortion,
        PolyProperty::QuadraticElongation,
        PolyProperty::AngleVariance,
        PolyProperty::Volume,
    ];

    pub fn label(self) -> &'static str {
        match self {
            PolyProperty::Coordination => "Coordination number",
            PolyProperty::MeanBondLength => "Mean bond length",
            PolyProperty::BaurDistortion => "Baur distortion Δ",
            PolyProperty::QuadraticElongation => "Quadratic elongation ⟨λ⟩",
            PolyProperty::AngleVariance => "Bond-angle variance σ²",
            PolyProperty::Volume => "Volume",
        }
    }

    pub fn unit(self) -> &'static str {
        match self {
            PolyProperty::Coordination => "",
            PolyProperty::MeanBondLength => " Å",
            PolyProperty::BaurDistortion => "",
            PolyProperty::QuadraticElongation => "",
            PolyProperty::AngleVariance => " deg²",
            PolyProperty::Volume => " Å³",
        }
    }
}

impl Default for PolyhedraSettings {
    fn default() -> Self {
        Self {
            show_polyhedra: false,
            enabled_elements: vec![],
            min_coordination: 4,
            max_coordination: 12,
            color_mode: PolyhedraColorMode::Element,
            max_bond_dist: 3.5,
        }
    }
}

/// How polyhedra edges are drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum EdgeStyle {
    None,
    #[default]
    Subtle,
    Strong,
}

/// How polyhedra are drawn (saved; edited in Preferences). All fields default
/// so settings files from older versions keep loading.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct PolyhedraStyle {
    /// Face opacity, 0.05..0.95 (higher = more opaque).
    pub opacity: f64,
    pub edge_style: EdgeStyle,
    /// Strength of the directional shading: 0 = flat, 1 = full contrast.
    pub shading: f64,
    /// Faces turned away from the viewer are drawn at this fraction of the
    /// opacity, which keeps overlapping translucent polyhedra from muddying.
    pub back_face_opacity: f64,
    /// 0 = full element colour, 1 = grey. Applies to element/custom colours,
    /// not to property colouring.
    pub desaturation: f64,
    pub colormap: crate::rendering::colormap::Colormap,
}

impl Default for PolyhedraStyle {
    fn default() -> Self {
        Self {
            opacity: 0.45,
            edge_style: EdgeStyle::Subtle,
            shading: 0.6,
            back_face_opacity: 0.5,
            desaturation: 0.15,
            colormap: crate::rendering::colormap::Colormap::Viridis,
        }
    }
}

#[cfg(test)]
mod polyhedra_style_tests {
    use super::*;

    #[test]
    fn settings_file_without_polyhedra_style_still_loads() {
        // A `style` block as written before polyhedra styling was saved.
        let json = r#"{
            "atom_scale": 0.4, "bond_radius": 0.12,
            "bond_color": [0.5,0.5,0.5], "background_color": [0.9,0.9,0.9],
            "metallic": 0.0, "roughness": 0.3, "transmission": 0.0,
            "color_mode": "Element",
            "bvs_threshold_good": 0.15, "bvs_threshold_warn": 0.4
        }"#;
        let style: RenderStyle = serde_json::from_str(json).expect("old style must load");
        assert_eq!(style.polyhedra_style, PolyhedraStyle::default());
    }

    #[test]
    fn a_new_tab_takes_its_sizes_from_preferences() {
        let config = Config { default_atom_scale: 0.8, default_bond_radius: 0.2, ..Config::default() };
        let style = crate::state::TabState::new(&config).style;
        assert_eq!((style.atom_scale, style.bond_radius), (0.8, 0.2));
        // Each tab has its own sprite cache.
        assert!(!Rc::ptr_eq(&config.tab_style().atom_cache, &style.atom_cache));
        // A settings file edited by hand must not hide every atom, or reserve
        // all the memory there is.
        let odd = Config { default_atom_scale: 0.0, cache_size_mb: usize::MAX, ..Config::default() };
        assert!(odd.tab_style().atom_scale > 0.0);
    }

    #[test]
    fn polyhedra_style_round_trips_through_the_style() {
        let mut style = RenderStyle::default();
        style.polyhedra_style.edge_style = EdgeStyle::Strong;
        style.polyhedra_style.opacity = 0.7;
        style.polyhedra_style.colormap = crate::rendering::colormap::Colormap::Plasma;
        let json = serde_json::to_string(&style).unwrap();
        let back: RenderStyle = serde_json::from_str(&json).unwrap();
        assert_eq!(back.polyhedra_style, style.polyhedra_style);
    }

    #[test]
    fn partial_polyhedra_style_fills_missing_fields_with_defaults() {
        let s: PolyhedraStyle = serde_json::from_str(r#"{"opacity": 0.8}"#).unwrap();
        assert_eq!(s.opacity, 0.8);
        assert_eq!(s.edge_style, EdgeStyle::Subtle);
    }
}
