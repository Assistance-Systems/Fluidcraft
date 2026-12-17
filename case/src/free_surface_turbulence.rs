// SPDX-License-Identifier: AGPL-3.0-or-later
//! Turbulence in free-surface (VOF) runs: the settings and the case checks.
//!
//! The free-surface solver runs the turbulence model the physics picks, whenever it takes it
//! ([`takes`]): the RANS models of the k-ω, k-ε and Spalart–Allmaras families, LES, DES and SAS.
//! (Before this, case-driven free-surface runs were laminar whatever the physics said.) Away from
//! the free surface the momentum convection of a scale-resolving model is the low-dissipation
//! scheme of single-phase runs; in the cells the surface cuts (0.01 < α < 0.99) and next to them
//! it keeps the bounded upwind-biased scheme, so that the density jump does not make the central
//! scheme oscillate (`fluidcraft_fv::vof::scale`). QCR and Kato–Launder production apply as in
//! single-phase runs.
//!
//! * **turbulence damping at the interface** ([`InterfaceDamping`], STAR-CCM+ "turbulence
//!   damping" of the VOF model, Fluent "Turbulence Damping"): the steep velocity gradient
//!   at a sharp interface makes the model produce turbulence there that the real interface
//!   suppresses (the heavier phase cannot move freely across it), which thickens the interface
//!   layer, drags the surface waves down and spoils stratified flows. The remedy of Egorov
//!   (2004) is an extra source in the specific dissipation rate ω of the k-ω family, built from
//!   the interfacial area density A_i = 2 α_i |∇α_i| and the cell size Δn,
//!
//!   S_ω = A_i Δn β ρ (B · 6 μ / (β ρ Δn²))²,
//!
//!   the value ω_i = B · 6 μ / (β ρ Δn²) being the one the wall treatment imposes next to a wall
//!   (Menter 1994) times the damping factor B. It drives ω to a large value at the interface and
//!   so ν_t = k/ω down (Frederix et al. 2018; Fan & Anglart 2019 write the equation out and
//!   discuss the factor and the length Δn). Off by default; it acts in k-ω SST and the DES and
//!   SAS built on it.
//!
//! Sources:
//! * Y. Egorov (2004), *Contribution to the validation of CFD for two-phase flows* (the damping
//!   source; the formula is quoted from Fan & Anglart 2019 below).
//! * E. M. A. Frederix, A. Mathur, D. Dovizio, B. J. Geurts, E. M. J. Komen (2018),
//!   "Reynolds-averaged modeling of turbulence damping near a large-scale interface in
//!   two-phase flow", *Nuclear Engineering and Design* 333, 122–130.
//! * W. Fan, H. Anglart (2019), "Progress in phenomenological modeling of turbulence damping
//!   around a two-phase interface", *Fluids* 4(3), 136 (the source term, A_i = 2 α_i |∇α_i|,
//!   the length Δn, and the factor B: 10 after Menter's wall value, 1 after Menter & Esch; "no
//!   universal guideline").
//! * F. R. Menter (1994), "Two-equation eddy-viscosity turbulence models for engineering
//!   applications", *AIAA Journal* 32(8), 1598–1605 (ω of the viscous sublayer).

use crate::issue::{Issue, NodePath};
use crate::resolved::Resolved;
use crate::setup::{Continuum, Turbulence};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// α band of the interface cells: below it a cell is air, above it water; in between the free
/// surface cuts it. The momentum convection keeps its upwind-biased scheme there and on the
/// faces that touch such a cell.
pub const INTERFACE_BAND: (f64, f64) = (0.01, 0.99);

/// Rule id of the automatic damping factor.
pub const DAMPING_RULE: &str = "vof.interface_damping.factor";

/// The damping factor B when the case gives none: 10, the factor of Menter's near-wall ω
/// (Menter 1994); Fan & Anglart (2019) quote 1 as the other usual value and find the best one
/// depends on the mesh.
pub const DEFAULT_DAMPING_FACTOR: f64 = 10.0;

/// Turbulence damping at the interface.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct InterfaceDamping {
    /// The damping factor B of the extra source in ω (1: weak, 10: Menter's near-wall value,
    /// more for coarse cells; the best value depends on the mesh).
    #[serde(default = "InterfaceDamping::auto_factor")]
    pub factor: Resolved<f64>,
}

impl InterfaceDamping {
    pub fn auto_factor() -> Resolved<f64> {
        Resolved::auto(
            DEFAULT_DAMPING_FACTOR,
            DAMPING_RULE,
            "B = 10, the factor of Menter's near-wall ω (1994); 1 is the weaker usual choice, and the best value depends on the mesh (Fan & Anglart 2019)",
            vec![],
        )
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        let b = self.factor.value;
        (!(b.is_finite() && b > 0.0)).then(|| "the interface damping factor must be above zero (1 weak, 10 the usual value)".into())
    }
}

impl Default for InterfaceDamping {
    fn default() -> InterfaceDamping {
        InterfaceDamping { factor: InterfaceDamping::auto_factor() }
    }
}

/// How the physics' turbulence model runs with a free surface.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FreeSurfaceTurbulence {
    /// Damping of turbulence at the interface (None: off).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub interface_damping: Option<InterfaceDamping>,
}

/// Whether the free-surface solver runs the turbulence model of physics `c`: whenever the physics
/// has a free surface, is not laminar or inviscid and picks a model the solver takes ([`takes`]).
pub fn model_runs(c: &Continuum) -> bool {
    c.free_surface() && c.turbulence != Turbulence::Laminar && c.turbulence != Turbulence::Inviscid && takes(c.turbulence)
}

/// Whether the free-surface solver takes turbulence model `t`: the eddy-viscosity models of
/// the k-ω, k-ε and Spalart–Allmaras families, LES, DES and SAS. Not the Reynolds stress and
/// algebraic stress models, the elliptic-blending model and the transition models.
pub fn takes(t: Turbulence) -> bool {
    matches!(
        t,
        Turbulence::KOmegaSst
            | Turbulence::SpalartAllmaras
            | Turbulence::RealizableKEpsilon
            | Turbulence::StandardKEpsilon
            | Turbulence::RngKEpsilon
            | Turbulence::KOmega
            | Turbulence::Les
            | Turbulence::Des
            | Turbulence::KOmegaSstSas
    )
}

/// Whether the model of physics `c` takes interface damping: k-ω SST, and the DES (with SST
/// under it) and SAS built on it.
pub fn damping_applies(c: &Continuum) -> bool {
    match c.turbulence {
        Turbulence::KOmegaSst | Turbulence::KOmegaSstSas => true,
        Turbulence::Des => c.scale_resolving.as_ref().is_none_or(|s| s.des_base == crate::scale_resolving::DesBase::KOmegaSst),
        _ => false,
    }
}

/// Switch the damping at the interface of physics `c` on or off (`damping`) with its factor
/// (`factor`; a factor switches the damping on). Fields left out stay as they are.
pub(crate) fn set(c: &mut Continuum, damping: Option<bool>, factor: Option<f64>) -> Result<(), String> {
    if factor.is_some_and(|b| !(b.is_finite() && b > 0.0)) {
        return Err("the interface damping factor must be above zero (1 weak, 10 the usual value)".into());
    }
    if damping == Some(false) {
        c.free_surface_turbulence = None;
    } else if damping == Some(true) || factor.is_some() {
        let b = c.free_surface_turbulence.get_or_insert_with(FreeSurfaceTurbulence::default);
        let d = b.interface_damping.get_or_insert_with(InterfaceDamping::default);
        if let Some(v) = factor {
            d.factor.set(v);
        }
    }
    Ok(())
}

/// What the free-surface solver does not take of physics `c`'s turbulence choice, if anything.
/// Only a physics that asks for a model the solver does not take is an error; laminar and
/// inviscid flow ask for nothing.
pub fn unsupported(c: &Continuum) -> Option<String> {
    if !c.free_surface() || c.turbulence == Turbulence::Laminar || c.turbulence == Turbulence::Inviscid {
        return None;
    }
    (!takes(c.turbulence)).then(|| format!("{} is not available with a free surface", c.turbulence.label()))
}

/// The case checks of physics `c` (`node`: its tree node): what the free-surface solver does not
/// take of the turbulence choice, and settings the run would leave unused, each with a fix.
pub fn issues(c: &Continuum, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    let fs = c.free_surface();
    if fs && c.turbulence.is_scale_resolving() {
        if c.scale_resolving.as_ref().is_some_and(|s| s.synthetic_inflow) {
            v.push(
                Issue::warning(
                    node.child("scale_resolving"),
                    "synthetic inflow turbulence is for single-phase runs: a free-surface run starts the water with a steady inflow, and the eddies grow downstream",
                )
                .rule("physics.vof_synthetic_inflow")
                .fix("Switch it off", "scale_resolving.set", json!({"physics": c.name, "synthetic_inflow": false})),
            );
        }
        if c.multiphase.is_some() || c.cavitation.is_some() {
            v.push(
                Issue::warning(node.clone(), "LES, DES and SAS with cavitation or more than two fluids have not been checked: the subgrid and hybrid viscosity ride on the mixture density, and the interface-cell test uses the water fraction α")
                    .rule("physics.vof_scale_resolving_mixture"),
            );
        }
    }
    if let Some(b) = &c.free_surface_turbulence {
        let at = node.child("free_surface_turbulence");
        if !fs {
            v.push(
                Issue::warning(at.clone(), "turbulence settings for a free surface are on, but this physics has no free surface: the run goes without them")
                    .rule("physics.free_surface_turbulence_unused")
                    .fix("Switch them off", "free_surface_turbulence.set", json!({"physics": c.name, "interface_damping": false})),
            );
        }
        if let Some(d) = &b.interface_damping {
            if let Some(p) = d.problem() {
                v.push(Issue::error(at.child("interface_damping"), p).rule("physics.interface_damping_factor").fix(
                    "Use the usual factor (10)",
                    "free_surface_turbulence.set",
                    json!({"physics": c.name, "damping_factor": DEFAULT_DAMPING_FACTOR}),
                ));
            }
            if fs && !damping_applies(c) && takes(c.turbulence) {
                v.push(
                    Issue::warning(
                        at.child("interface_damping"),
                        format!("interface damping adds a source to ω, which {} does not have: the run goes without it", c.turbulence.label()),
                    )
                    .rule("physics.interface_damping_unused")
                    .fix("Use k-ω SST", "physics.set", json!({"name": c.name, "turbulence": Turbulence::KOmegaSst.id()})),
                );
            }
            if fs && c.turbulence == Turbulence::Laminar {
                v.push(
                    Issue::warning(at.child("interface_damping"), "interface damping needs a turbulence model: the flow is laminar").rule("physics.interface_damping_unused").fix(
                        "Use k-ω SST",
                        "physics.set",
                        json!({"name": c.name, "turbulence": Turbulence::KOmegaSst.id()}),
                    ),
                );
            }
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{Phases, Setup, SetupEdit, Time};

    fn sea(t: Turbulence) -> Setup {
        let air = crate::setup::material("Air").unwrap();
        let mut s = crate::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let c = &mut s.physics.0[0];
        c.phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        c.time = Time::Transient;
        c.gravity = Some(crate::setup::STANDARD_GRAVITY);
        c.turbulence = t;
        s
    }

    fn edit(s: &mut Setup, p: serde_json::Value) -> Result<(), String> {
        let mut p = p;
        p["command"] = json!("free_surface_turbulence.set");
        let e: SetupEdit = serde_json::from_value(p).unwrap();
        assert_eq!(e.id(), "free_surface_turbulence.set");
        s.apply(e).map(|_| ())
    }

    fn rules(s: &Setup) -> Vec<String> {
        s.issues()
            .into_iter()
            .filter(|i| {
                i.rule.starts_with("physics.vof_")
                    || i.rule.contains("interface_damping")
                    || i.rule.starts_with("physics.free_surface_turbulence")
                    || i.rule == "physics.des_free_surface"
            })
            .map(|i| i.rule)
            .collect()
    }

    #[test]
    fn the_chosen_model_runs_and_old_files_load() {
        let s = sea(Turbulence::KOmegaSst);
        let c = &s.physics.0[0];
        assert!(c.free_surface_turbulence.is_none() && model_runs(c), "the chosen RANS model runs");
        // a block written by an earlier version, with the switch `on`, loads
        let old: FreeSurfaceTurbulence = serde_json::from_value(json!({"on": true})).unwrap();
        assert!(old.interface_damping.is_none());
        let j = serde_json::to_value(c).unwrap();
        assert!(j.get("free_surface_turbulence").is_none(), "{j}");
        let back: Continuum = serde_json::from_value(j).unwrap();
        assert_eq!(&back, c);
        // scale-resolving models always run
        for t in [Turbulence::Les, Turbulence::Des, Turbulence::KOmegaSstSas] {
            assert!(model_runs(sea(t).physics.get(0).unwrap()), "{t:?}");
        }
        // laminar flow never does
        assert!(!model_runs(sea(Turbulence::Laminar).physics.get(0).unwrap()));
        for t in [Turbulence::KOmegaSst, Turbulence::SpalartAllmaras, Turbulence::StandardKEpsilon] {
            assert!(model_runs(sea(t).physics.get(0).unwrap()), "{t:?}");
        }
        assert!(!model_runs(sea(Turbulence::SsgLrrRsm).physics.get(0).unwrap()));
    }

    #[test]
    fn damping_commands_and_checks() {
        let mut s = sea(Turbulence::KOmegaSst);
        edit(&mut s, json!({"physics": "Fluid", "interface_damping": true})).unwrap();
        let d = s.physics.get(0).unwrap().free_surface_turbulence.clone().unwrap().interface_damping.unwrap();
        assert_eq!(d.factor.value, DEFAULT_DAMPING_FACTOR);
        assert!(!d.factor.locked);
        edit(&mut s, json!({"physics": "Fluid", "damping_factor": 30.0})).unwrap();
        let d = s.physics.get(0).unwrap().free_surface_turbulence.clone().unwrap().interface_damping.unwrap();
        assert!((d.factor.value, d.factor.locked) == (30.0, true));
        assert!(edit(&mut s, json!({"physics": "Fluid", "damping_factor": -1.0})).is_err());
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        // damping off: no block, the model still runs
        edit(&mut s, json!({"physics": "Fluid", "interface_damping": false})).unwrap();
        assert!(s.physics.get(0).unwrap().free_surface_turbulence.is_none());
        // a model without ω: unused, with a fix
        let mut s = sea(Turbulence::SpalartAllmaras);
        edit(&mut s, json!({"physics": "Fluid", "interface_damping": true})).unwrap();
        assert_eq!(rules(&s), vec!["physics.interface_damping_unused"]);
        let i = s.issues().into_iter().find(|i| i.rule == "physics.interface_damping_unused").unwrap();
        assert_eq!(i.fix.unwrap().params["turbulence"], "k_omega_sst");
    }

    #[test]
    fn what_is_not_taken_has_a_fix_and_des_is_no_longer_refused() {
        let s = sea(Turbulence::Des);
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        let s = sea(Turbulence::KOmegaSstSas);
        assert!(rules(&s).is_empty());
        // a model the solver does not take: the free-surface rule, with the fix
        let s = sea(Turbulence::KOmegaSstGammaReTheta);
        assert_eq!(rules(&s), vec!["physics.free_surface_turbulence"]);
        let mut s = sea(Turbulence::Des);
        s.physics.get_mut(0).unwrap().scale_resolving = Some(crate::scale_resolving::ScaleResolving { synthetic_inflow: true, ..Default::default() });
        assert_eq!(rules(&s), vec!["physics.vof_synthetic_inflow"]);
    }
}
