// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a physics' broadband noise sources ("Broadband noise sources"): Proudman's
//! acoustic power of the turbulence with its constant and compressibility correction, the
//! boundary-layer (Curle) power of the walls with its wall pressure ratio, the reference power
//! of the levels, and the density and speed of sound of the fluid the sound travels in
//! (automatic from the physics' fluid until set). Each change is a `broadband_noise.set`
//! command with the whole settings.

use super::{text, Panel};
use eframe::egui;
use fluidcraft_case::broadband::{has_k_and_epsilon, BroadbandNoise};
use fluidcraft_case::setup::{Continuum, Setup};
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// Whether `key` of a physics' panel belongs to the broadband noise panel.
pub(super) fn is_key(key: &str) -> bool {
    key == "broadband_noise" || key.starts_with("broadband_noise.")
}

/// The command for a change of the broadband noise panel of physics `c`: `broadband_noise`
/// (on/off), and `broadband_noise.<field>` for each setting (`density` and `sound_speed` null
/// to go back to automatic).
pub(super) fn edit(c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let set = |b: Option<BroadbandNoise>| {
        Some((
            "broadband_noise.set",
            json!({"physics": c.name, "broadband_noise": b}),
        ))
    };
    if key == "broadband_noise" {
        return set(new
            .as_bool()?
            .then(|| c.broadband_noise.clone().unwrap_or_default()));
    }
    let mut b = c.broadband_noise.clone().unwrap_or_default();
    match key.strip_prefix("broadband_noise.")? {
        "proudman" => b.proudman = new.as_bool()?,
        "alpha_epsilon" => b.alpha_epsilon = new.as_f64()?,
        "compressibility_correction" => b.compressibility_correction = new.as_bool()?,
        "boundary_layer" => b.boundary_layer = new.as_bool()?,
        "wall_pressure_ratio" => b.wall_pressure_ratio = new.as_f64()?,
        "reference_power" => b.reference_power = new.as_f64()?,
        "density" => b.density = new.as_f64(),
        "sound_speed" => b.sound_speed = new.as_f64(),
        _ => return None,
    }
    set(Some(b))
}

impl Panel<'_> {
    /// The broadband noise sources of physics `c`.
    pub(super) fn broadband_noise(&mut self, ui: &mut egui::Ui, s: &Setup, c: &Continuum) {
        let on = c.broadband_noise.is_some();
        let why = if on {
            None
        } else if c.free_surface() {
            Some("the broadband noise sources are for one fluid: a free surface has two")
        } else if !has_k_and_epsilon(c.turbulence) {
            Some("they need k and ε from a k-ε or k-ω model (k-ω SST): pick one under Turbulence")
        } else {
            None
        };
        self.check(ui, "broadband_noise", "Broadband noise sources", on, why);
        let Some(b) = &c.broadband_noise else { return };
        self.check(
            ui,
            "broadband_noise.proudman",
            "   Proudman acoustic power (turbulence)",
            b.proudman,
            None,
        );
        if b.proudman {
            self.num(
                ui,
                "broadband_noise.alpha_epsilon",
                "      Proudman constant α_ε",
                b.alpha_epsilon,
                "",
                Dim::NONE,
            );
            self.check(
                ui,
                "broadband_noise.compressibility_correction",
                "      Compressibility correction",
                b.compressibility_correction,
                None,
            );
        }
        self.check(
            ui,
            "broadband_noise.boundary_layer",
            "   Boundary-layer power (walls)",
            b.boundary_layer,
            None,
        );
        if b.boundary_layer {
            self.num(
                ui,
                "broadband_noise.wall_pressure_ratio",
                "      Wall pressure ratio p_rms/τ_w",
                b.wall_pressure_ratio,
                "",
                Dim::NONE,
            );
        }
        self.num(
            ui,
            "broadband_noise.reference_power",
            "   Reference acoustic power",
            b.reference_power,
            "W/m³",
            Dim::POWER_DENSITY,
        );
        let (rho0, a0) = b.medium(s, c).map_or(
            (1.225, fluidcraft_case::acoustics::AIR_SOUND_SPEED),
            |(d, a)| (d.value, a.value),
        );
        self.auto_num(
            ui,
            "broadband_noise.density",
            "   Density of the fluid",
            b.density,
            rho0,
            "kg/m³",
            Dim::DENSITY,
        );
        self.auto_num(
            ui,
            "broadband_noise.sound_speed",
            "   Speed of sound",
            b.sound_speed,
            a0,
            "m/s",
            Dim::VELOCITY,
        );
        let fields: Vec<&str> = fluidcraft_api::broadband::planned_fields(c)
            .into_iter()
            .map(|(n, _, _)| n)
            .collect();
        let fields = if fields.is_empty() {
            "none (they need a k-ε or k-ω model)".to_string()
        } else {
            fields.join(", ")
        };
        text(ui, "   Fields", egui::RichText::new(fields).weak());
        text(
            ui,
            "   Totals",
            egui::RichText::new("in the run notes, and broadband_noise.totals for a saved state")
                .weak(),
        );
    }
}
