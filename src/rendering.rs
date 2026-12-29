pub mod band_plot;
pub mod bsf_plot;
pub mod colormap;
pub mod dos_plot;
pub mod fonts;
pub mod mpl_style;
pub mod export;
pub mod figure;
pub mod gl;
pub mod occupancy;
pub mod painter;
pub mod mpl_cmaps;
pub mod plot;
pub mod profile_plot;
pub mod polyhedra;
pub mod polyhedra_lighting;
pub mod primitives;
pub mod scene;
pub mod slice_plot;
pub mod sprite_cache;
pub mod xrd_plot;

// Re-export specific functions to keep the API clean for the rest of the app
pub use export::setup_drawing;
pub use export::{export_pdf, export_png};

// NOTE: rendering_charge_density.rs has been removed.
// All charge density rendering is now consolidated in
// ui::analysis::charge_density_tab (draw_scene, draw_colorbar, etc.)
