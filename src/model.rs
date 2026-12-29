//src/model/mod.rs
pub mod bonds;
pub mod bvs;
pub mod bands;
pub mod dos;
pub mod spectral;
pub mod elements;
pub mod fermi;
pub mod mesh_grid;
pub mod miller;
pub mod orbital;
pub mod structure;
pub mod topology;
pub mod trajectory;
pub mod vesta_bonds;
pub mod wyckoff_table;

// Re-exports for cleaner imports
pub use elements::{ColorScheme, get_element_color};
pub use structure::{Atom, Structure};
