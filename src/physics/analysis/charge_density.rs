// src/physics/analysis/charge_density.rs
//
// The channels of a volumetric file (total, spin up and down, their
// difference): names, units and values. Planar cuts through them are in
// `slice`.

use crate::io::chgcar::{ChgcarData, Quantity};
use std::borrow::Cow;

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// Which density channel to visualize
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum DensityChannel {
    Total,
    SpinUp,
    SpinDown,
    Magnetization,
}

impl DensityChannel {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Total => "Total",
            Self::SpinUp => "Spin-up",
            Self::SpinDown => "Spin-down",
            Self::Magnetization => "Magnetization",
        }
    }

    /// Symbol and unit of the values, for a colour bar, with the markup of
    /// `rendering::plot` labels.
    pub fn value_label(&self, quantity: Quantity, normalize: bool) -> String {
        let s = match quantity {
            Quantity::Elf => quantity.symbol().to_string(),
            _ => format!("<i>{}</i>", quantity.symbol()),
        };
        let density = quantity == Quantity::Density;
        let symbol = match self {
            Self::Total => s,
            Self::SpinUp => format!("{s}↑"),
            Self::SpinDown => format!("{s}↓"),
            Self::Magnetization if density => "<i>m</i>".into(),
            Self::Magnetization => format!("{s}↑ − {s}↓"),
        };
        let unit = match (density, *self == Self::Magnetization, normalize) {
            (true, true, true) => "<i>μ</i><sub>B</sub>/Å³",
            (true, true, false) => "<i>μ</i><sub>B</sub>",
            (true, false, false) => "e",
            _ => quantity.unit(),
        };
        if unit.is_empty() { symbol } else { format!("{symbol} ({unit})") }
    }

    /// What the channel of a `quantity` holds, for titles.
    pub fn title(&self, quantity: Quantity, spin_polarized: bool) -> String {
        if quantity == Quantity::Density {
            return format!("{} density", self.label());
        }
        let mut name = quantity.name().to_string();
        name[..1].make_ascii_uppercase();
        match self {
            Self::Total if !spin_polarized => name,
            Self::Total => format!("{name}, average of the spins"),
            Self::SpinUp => format!("{name}, spin up"),
            Self::SpinDown => format!("{name}, spin down"),
            Self::Magnetization => format!("{name}, spin up − spin down"),
        }
    }

    pub fn is_diverging(&self) -> bool {
        *self == Self::Magnetization
    }
}

/// Which crystallographic plane to slice along
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SlicePlane {
    /// Slice perpendicular to c-axis (constant fractional z)
    XY,
    /// Slice perpendicular to b-axis (constant fractional y)
    XZ,
    /// Slice perpendicular to a-axis (constant fractional x)
    YZ,
}

// ---------------------------------------------------------------------------
// Channel data selection — zero-copy for Total via Cow
// ---------------------------------------------------------------------------

/// Get the density data for a given channel. `normalize`: per volume (a
/// potential or ELF always is what it is).
/// Returns `Cow::Borrowed` for Total (zero-copy), `Cow::Owned` for derived channels.
pub fn get_channel_data<'a>(
    chgcar: &'a ChgcarData,
    channel: DensityChannel,
    normalize: bool,
) -> Option<Cow<'a, [f64]>> {
    let scale = if normalize { chgcar.value_scale() } else { 1.0 };
    let scaled = |v: Vec<f64>| -> Cow<'a, [f64]> { Cow::Owned(if scale == 1.0 { v } else { v.iter().map(|x| x / scale).collect() }) };
    match channel {
        DensityChannel::Total if scale == 1.0 => Some(Cow::Borrowed(&chgcar.charge_total)),
        DensityChannel::Magnetization if scale == 1.0 => chgcar.charge_mag.as_deref().map(Cow::Borrowed),
        DensityChannel::Total => Some(Cow::Owned(chgcar.normalized_total())),
        DensityChannel::Magnetization => chgcar.normalized_mag().map(Cow::Owned),
        DensityChannel::SpinUp => chgcar.charge_up().map(scaled),
        DensityChannel::SpinDown => chgcar.charge_down().map(scaled),
    }
}
