// SPDX-License-Identifier: AGPL-3.0-or-later
//! Broadband noise source commands. A physics' estimates are switched on, changed and off with
//! the setup command `broadband_noise.set`; a partial `broadband_noise` object changes what it
//! gives and keeps the rest ([`merged`]). `broadband_noise.estimate` works the formulas out for
//! one set of turbulence values without a run, and `broadband_noise.totals` adds up the acoustic
//! power of the region and of each wall surface in a run's saved fields
//! ([`fluidcraft_case::broadband`] has the formulas and their sources).

use crate::commands::{cmd, ApiError, CommandSpec, Output};
use crate::session::Session;
use fluidcraft_case::broadband::{turbulent_mach, BroadbandNoise, REFERENCE_POWER};
use fluidcraft_case::setup::{Continuum, Setup};
use fluidcraft_fv::broadband::{LEVEL, POWER, SURFACE_LEVEL, SURFACE_POWER};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};

fn bad(m: impl Into<String>) -> ApiError {
    ApiError {
        code: "bad_params",
        message: m.into(),
    }
}

fn state(m: impl Into<String>) -> ApiError {
    ApiError {
        code: "state",
        message: m.into(),
    }
}

pub fn commands() -> Vec<CommandSpec> {
    vec![
        cmd(
            "broadband_noise.estimate",
            true,
            "Work out the broadband noise source formulas for one set of turbulence values, without a run: Proudman's acoustic power per volume (W/m³ and dB) from the turbulent kinetic energy k and its dissipation rate ε (or ω, with ε = 0.09 k ω), and the boundary-layer (Curle) surface acoustic power per area (W/m² and dB) from a wall shear stress (Pa) and the wall cell's k. The fluid is air at 15 °C unless density and sound_speed are given; constants as in broadband_noise.set. Also gives the turbulent Mach number √(2k)/a₀.",
            estimate,
        ),
        cmd(
            "broadband_noise.totals",
            true,
            "Add up the broadband noise sources of a run's fields: the acoustic power of the whole region (Proudman, the integral of Acoustic power over the cells, W and dB re 1e-12 W), the cell and value where it is largest, and the boundary-layer power each wall surface radiates (the integral of Surface acoustic power over its faces, W and dB). From the current run or opened state, or with run (and step) from a stored run's saved fields. The estimates rank where the noise comes from; they are not the sound at a listener.",
            totals,
        ),
    ]
}

/// `broadband_noise.set` changes the settings it is given and keeps the rest, as
/// `ventilation.set` does: a partial object is laid over the physics' current settings when it
/// has some; `null` switches the estimates off. Other commands pass unchanged.
pub(crate) fn merged(s: &Session, id: &str, mut v: Value) -> Value {
    if id != "broadband_noise.set" {
        return v;
    }
    let Some(old) = v
        .get("physics")
        .and_then(Value::as_str)
        .and_then(|n| s.case.setup.physics.by_name(n))
        .and_then(|c| c.broadband_noise.as_ref())
        .and_then(|b| serde_json::to_value(b).ok())
    else {
        return v;
    };
    if let Some(new) = v.get_mut("broadband_noise").filter(|x| x.is_object()) {
        let mut base = old;
        if let (Value::Object(b), Value::Object(p)) = (&mut base, std::mem::take(new)) {
            for (k, x) in p {
                b.insert(k, x);
            }
        }
        *new = base;
    }
    v
}

fn default_density() -> f64 {
    1.225
}
fn default_sound_speed() -> f64 {
    fluidcraft_case::acoustics::AIR_SOUND_SPEED
}

/// One set of turbulence values for [`estimate`].
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Estimate {
    /// Turbulent kinetic energy k, m²/s².
    pub k: f64,
    /// Its dissipation rate ε, m²/s³ (or give omega).
    #[serde(default)]
    pub epsilon: Option<f64>,
    /// The specific dissipation rate ω, 1/s, of a k-ω model: ε = 0.09 k ω.
    #[serde(default)]
    pub omega: Option<f64>,
    /// A wall shear stress, Pa, for the boundary-layer surface power (the wall cell's k is k).
    #[serde(default)]
    pub wall_shear_stress: Option<f64>,
    /// Density of the fluid, kg/m³ (1.225: air at 15 °C).
    #[serde(default = "default_density")]
    pub density: f64,
    /// Speed of sound, m/s (340.29: air at 15 °C).
    #[serde(default = "default_sound_speed")]
    pub sound_speed: f64,
    /// The settings' constants (α_ε, compressibility correction, p_rms/τ_w, reference power);
    /// the defaults of broadband_noise.set when absent.
    #[serde(default)]
    pub settings: Option<BroadbandNoise>,
}

fn estimate(_: &mut Session, p: Estimate) -> Result<Output, ApiError> {
    let b = p.settings.unwrap_or_default();
    if let Some(e) = b.problem() {
        return Err(bad(e));
    }
    let positive = |name: &str, v: f64| {
        if v.is_finite() && v > 0.0 {
            Ok(v)
        } else {
            Err(bad(format!("{name} must be above zero")))
        }
    };
    let rho = positive("density", p.density)?;
    let a0 = positive("sound_speed", p.sound_speed)?;
    if !(p.k.is_finite() && p.k >= 0.0) {
        return Err(bad("k must be zero or more, m²/s²"));
    }
    let eps = match (p.epsilon, p.omega) {
        (Some(e), None) => e,
        (None, Some(w)) => 0.09 * p.k * w,
        (Some(_), Some(_)) => return Err(bad("give epsilon or omega, not both")),
        (None, None) => {
            return Err(bad(
                "give the dissipation rate: epsilon (m²/s³) or omega (1/s)",
            ))
        }
    };
    if !(eps.is_finite() && eps >= 0.0) {
        return Err(bad("the dissipation rate must be zero or more"));
    }
    let mt = turbulent_mach(p.k, a0);
    let power = b.proudman_power(rho, a0, p.k, eps);
    let mut out = json!({
        "turbulent_mach": mt,
        "epsilon": eps,
        "acoustic_power": power,
        "acoustic_power_level": b.level(power),
        "units": {"acoustic_power": "W/m³", "acoustic_power_level": format!("dB re {:e} W/m³", b.reference_power), "surface_acoustic_power": "W/m²"},
        "formula": "P_A = α_ε ρ₀ ε M_t⁵, M_t = √(2k)/a₀ (Proudman 1952; α_ε = 0.1, Sarkar & Hussaini 1993)",
    });
    if mt > 0.3 {
        out["note"] = json!(format!("the turbulent Mach number {mt:.2} is above 0.3: Proudman's formula assumes a small Mach number"));
    }
    if let Some(tau) = p.wall_shear_stress {
        if !(tau.is_finite() && tau >= 0.0) {
            return Err(bad("wall_shear_stress must be zero or more, Pa"));
        }
        let i = b.surface_power(rho, rho, a0, tau / rho, p.k);
        out["surface_acoustic_power"] = json!(i);
        out["surface_acoustic_power_level"] = json!(b.level(i));
        out["surface_formula"] = json!("I = (C_τ τ_e)² k_w / (12 π ρ₀ a₀³), k_w = max(k, u_τ²/√C_μ), τ_e = ρ √C_μ k_w (Curle 1955 with FluidCraft's estimate of the correlation area)");
    }
    Ok(out.into())
}

/// Which run's fields [`totals`] adds up.
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Totals {
    /// A stored run (its number in results.list); the current run or opened state when absent.
    #[serde(default)]
    pub run: Option<u32>,
    /// The saved step of that run (its latest saved fields when absent).
    #[serde(default)]
    pub step: Option<u64>,
}

fn totals(s: &mut Session, p: Totals) -> Result<Output, ApiError> {
    let fields = match p.run {
        Some(n) => s.load_fields(n, p.step).map_err(state)?,
        None => s.fields().map_err(state)?,
    };
    let reference = s
        .case
        .setup
        .physics
        .iter()
        .find_map(|c| c.broadband_noise.as_ref())
        .map_or(REFERENCE_POWER, |b| b.reference_power);
    let t = sum_up(&fields, reference).ok_or_else(|| {
        state("these fields have no broadband noise sources: switch them on for the physics (broadband_noise.set) and run")
    })?;
    Ok(t.into())
}

/// The totals of the fields `f` as JSON, with levels against `reference`: None when they hold
/// no broadband noise source field.
pub fn sum_up(f: &fluidcraft_post::FieldSet, reference: f64) -> Option<Value> {
    use fluidcraft_post::ZoneMesh;
    let z = f.zones.first()?;
    let ZoneMesh::Poly(mesh) = &z.mesh else {
        return None;
    };
    let db = |w: f64| fluidcraft_case::broadband::level_db(w, reference);
    let volume = z.field(POWER).map(|p| {
        let vol = mesh.cell_volumes();
        let total: f64 = p
            .values
            .iter()
            .zip(vol)
            .map(|(p, v)| if p.is_finite() { p * v } else { 0.0 })
            .sum();
        let (c, max) =
            p.values.iter().enumerate().fold(
                (0, 0.0),
                |(c, m), (i, v)| if *v > m { (i, *v) } else { (c, m) },
            );
        json!({
            "acoustic_power": total,
            "level": db(total),
            "loudest_cell": c,
            "loudest_at": mesh.cell_centres()[c],
            "largest_power_per_volume": max,
            "largest_level": db(max),
        })
    });
    // the walls: the wall cells' values over the faces of each surface that has them
    let walls = z.field(SURFACE_POWER).map(|p| {
        let (own, sf) = (mesh.owner(), mesh.face_areas());
        let mut v = vec![];
        for patch in mesh.patches() {
            let (mut w, mut a, mut on) = (0.0, 0.0, 0);
            for face in patch.faces() {
                let x = p.values[own[face]];
                if x.is_finite() {
                    let area = fluidcraft_mesh::geom::norm(sf[face]);
                    w += x * area;
                    a += area;
                    on += 1;
                }
            }
            // a surface with most of its faces on wall cells (not an inlet beside a wall)
            if on * 2 > patch.len {
                v.push((patch.name.clone(), w, a));
            }
        }
        v.sort_by(|x, y| y.1.total_cmp(&x.1));
        v
    });
    if volume.is_none() && walls.is_none() {
        return None;
    }
    let walls = walls.unwrap_or_default();
    let all: f64 = walls.iter().map(|w| w.1).sum();
    Some(json!({
        "region": volume,
        "walls": walls.iter().map(|(n, w, a)| json!({"surface": n, "acoustic_power": w, "level": db(*w), "area": a, "mean_surface_power": w / a.max(1e-300)})).collect::<Vec<_>>(),
        "walls_total": (!walls.is_empty()).then(|| json!({"acoustic_power": all, "level": db(all)})),
        "units": {"acoustic_power": "W", "level": format!("dB re {reference:e} W"), "largest_power_per_volume": "W/m³", "area": "m²", "mean_surface_power": "W/m²"},
        "note": "estimates that rank where the noise comes from (ANSYS FLUENT 12.0 Theory Guide §14.1.3: they do not predict the sound at receivers); levels at a listener need the far-field noise (acoustics.compute)",
        "fields": [POWER, LEVEL, SURFACE_POWER, SURFACE_LEVEL],
    }))
}

/// The fields a physics' broadband noise sources add, for scenes before a run.
pub fn planned_fields(
    p: &Continuum,
) -> Vec<(&'static str, &'static str, fluidcraft_post::FieldKind)> {
    let s = fluidcraft_post::FieldKind::Scalar;
    let Some(b) = p.broadband_noise.as_ref().filter(|_| {
        !p.free_surface() && fluidcraft_case::broadband::has_k_and_epsilon(p.turbulence)
    }) else {
        return vec![];
    };
    let mut v = vec![];
    if b.proudman {
        v.extend([(POWER, "W/m³", s), (LEVEL, "dB", s)]);
    }
    if b.boundary_layer {
        v.extend([(SURFACE_POWER, "W/m²", s), (SURFACE_LEVEL, "dB", s)]);
    }
    v
}

/// What the advisor needs about the broadband noise sources of physics `p` (None when they are
/// off).
pub(crate) fn advice_facts(s: &Setup, p: &Continuum) -> Option<fluidcraft_advisor::BroadbandFacts> {
    let settings = p.broadband_noise.clone()?;
    let sound_speed = settings.medium(s, p).map(|(_, a)| a.value);
    Some(fluidcraft_advisor::BroadbandFacts {
        physics: p.name.clone(),
        settings,
        turbulence: p.turbulence,
        transient: p.time == fluidcraft_case::setup::Time::Transient,
        sound_speed,
    })
}

#[cfg(test)]
mod tests {
    use crate::commands::execute;
    use crate::session::Session;
    use serde_json::json;
    use std::sync::Arc;

    #[test]
    fn estimate_without_a_run() {
        let mut s = Session::new(Arc::new(|| {}));
        // k = 6, ε = 50 in air at 340 m/s and 1.2 kg/m³: 6.58734e-10 W/m³, 28.19 dB
        let v = execute(&mut s, "broadband_noise.estimate", json!({"k": 6.0, "epsilon": 50.0, "density": 1.2, "sound_speed": 340.0, "wall_shear_stress": 1.2})).unwrap().json;
        assert!(
            (v["acoustic_power"].as_f64().unwrap() - 6.58734e-10).abs() < 1e-15,
            "{v}"
        );
        assert!(
            (v["acoustic_power_level"].as_f64().unwrap() - 28.187).abs() < 1e-3,
            "{v}"
        );
        assert!(v["surface_acoustic_power"].as_f64().unwrap() > 0.0, "{v}");
        // ω instead of ε
        let w = execute(
            &mut s,
            "broadband_noise.estimate",
            json!({"k": 6.0, "omega": 50.0 / (0.09 * 6.0), "density": 1.2, "sound_speed": 340.0}),
        )
        .unwrap()
        .json;
        assert!(
            (w["acoustic_power"].as_f64().unwrap() - 6.58734e-10).abs() < 1e-15,
            "{w}"
        );
        // neither, or both
        assert!(execute(&mut s, "broadband_noise.estimate", json!({"k": 6.0})).is_err());
        assert!(execute(
            &mut s,
            "broadband_noise.estimate",
            json!({"k": 6.0, "epsilon": 1.0, "omega": 1.0})
        )
        .is_err());
        // no run yet: no totals, and a reason
        let e = execute(&mut s, "broadband_noise.totals", json!({})).unwrap_err();
        assert_eq!(e.code, "state");
    }

    /// Partial settings change what they give and keep the rest; null switches them off.
    #[test]
    fn settings_through_the_commands() {
        let mut s = Session::new(Arc::new(|| {}));
        let phys = s.case.setup.physics.0[0].name.clone();
        let get = |s: &Session| {
            s.case
                .setup
                .physics
                .by_name(&phys)
                .unwrap()
                .broadband_noise
                .clone()
        };
        execute(
            &mut s,
            "broadband_noise.set",
            json!({"physics": phys, "broadband_noise": {}}),
        )
        .unwrap();
        assert_eq!(
            get(&s),
            Some(fluidcraft_case::broadband::BroadbandNoise::default())
        );
        execute(
            &mut s,
            "broadband_noise.set",
            json!({"physics": phys, "broadband_noise": {"sound_speed": 343.0}}),
        )
        .unwrap();
        execute(
            &mut s,
            "broadband_noise.set",
            json!({"physics": phys, "broadband_noise": {"compressibility_correction": true}}),
        )
        .unwrap();
        let b = get(&s).unwrap();
        assert_eq!(
            (b.sound_speed, b.compressibility_correction, b.proudman),
            (Some(343.0), true, true)
        );
        // a bad value is refused with the reason
        let e = execute(
            &mut s,
            "broadband_noise.set",
            json!({"physics": phys, "broadband_noise": {"alpha_epsilon": -1.0}}),
        )
        .unwrap_err();
        assert!(e.message.contains("α_ε"), "{}", e.message);
        execute(
            &mut s,
            "broadband_noise.set",
            json!({"physics": phys, "broadband_noise": null}),
        )
        .unwrap();
        assert_eq!(get(&s), None);
    }
}
