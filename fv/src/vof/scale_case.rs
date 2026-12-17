// SPDX-License-Identifier: AGPL-3.0-or-later
//! The turbulence of a free-surface physics, built from the case: which model runs, with which
//! constants, inflow, wall treatment, damping at the interface and statistics
//! ([`fluidcraft_case::free_surface_turbulence`], [`super::scale`]).

#![allow(clippy::result_large_err)]

use super::inter::{FreeSurfaceBc, TwoPhase};
use super::scale::ScaleSettings;
use crate::turbulence::{Inflow, Model};
use crate::{scale_resolving, V3};
use fluidcraft_case::free_surface_turbulence as fst;
use fluidcraft_case::setup::{BoundaryKind, Continuum, InletTurbulence, Region, Turbulence, WallTreatment};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::NodePath;

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// The solver's model for a physics' turbulence choice, with the Kato–Launder production of the
/// k-ε models if the physics asks for it; `None` for laminar flow and for a model the
/// free-surface solver does not take.
pub fn model_of(phys: &Continuum) -> Option<Model> {
    if !fst::takes(phys.turbulence) {
        return None;
    }
    Some(match phys.turbulence {
        Turbulence::KOmegaSst => Model::KOmegaSst,
        Turbulence::SpalartAllmaras => Model::SpalartAllmaras,
        Turbulence::RealizableKEpsilon => Model::RealizableKEpsilon,
        Turbulence::StandardKEpsilon => Model::StandardKEpsilon { kato_launder: phys.kato_launder },
        Turbulence::RngKEpsilon => Model::RngKEpsilon { kato_launder: phys.kato_launder },
        Turbulence::KOmega => Model::KOmega,
        Turbulence::KOmegaSstSas => Model::SstSas,
        t => scale_resolving::model_of(t, &phys.scale_resolving.clone().unwrap_or_default())?,
    })
}

/// Switch on the turbulence of physics `phys` in run `s` of region `reg`, if it asks for any
/// (whatever model it picks that the solver takes) and for the time statistics. `bcs` are the patches' conditions. Returns
/// a line for the run's notes about what runs.
pub(super) fn attach(s: &mut TwoPhase, reg: &Region, phys: &Continuum, bcs: &[(String, FreeSurfaceBc)], inlets: &[(String, Inflow)], nu: f64, pnode: &str) -> Result<Option<String>, SolverError> {
    let sr = phys.scale_resolving.clone().unwrap_or_default();
    let statistics = sr.statistics_on(phys.turbulence.is_scale_resolving());
    if let Some(why) = fst::unsupported(phys) {
        return Err(err(why, pnode, "choose k-ω SST, Spalart–Allmaras, a k-ε model, LES, DES or SST-SAS for a free surface"));
    }
    if !fst::model_runs(phys) && !statistics {
        return Ok(None);
    }
    let ph = s.settings.phases;
    let nu_w = ph.mu_water / ph.rho_water;
    // the inlets: the speed that sizes the turbulence and the time scales, and the first one's
    // direction for the flow-through time
    let mut inlet_speed: f64 = 0.0;
    let mut direction: Option<V3> = None;
    let mut inflow: Option<Inflow> = None;
    for b in reg.boundaries.iter() {
        if let BoundaryKind::Inlet { speed, direction: d, .. } = &b.kind {
            let speed = speed.abs();
            inlet_speed = inlet_speed.max(speed);
            if let Some(e) = fluidcraft_case::setup::unit(*d) {
                direction.get_or_insert(e);
            }
            if inflow.is_none() {
                let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(speed, nu_w));
                let (k, omega) = t.k_omega(speed.max(1e-6), nu_w);
                inflow = Some(Inflow { k, omega });
            }
        }
    }
    // without an inlet the water moves under gravity: the speed of a fall over the domain's height
    let g = fluidcraft_mesh::geom::norm(s.gravity());
    let (lo, hi) = s.m.mesh.bounds();
    let height = (0..3).map(|i| (hi[i] - lo[i]) * s.gravity()[i].abs() / g.max(1e-300)).sum::<f64>();
    let speed_ref = if inlet_speed > 0.0 {
        inlet_speed
    } else if g > 0.0 {
        (g * height).sqrt()
    } else {
        1.0
    };
    // the start: the physics' initial turbulence at the fastest cell at the start, else the first
    // inlet's, else the default intensity and viscosity ratio at the fastest inlet's speed
    let start_speed = (0..s.m.n_cells())
        .map(|c| (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt())
        .filter(|v| v.is_finite())
        .fold(0.0, f64::max);
    let inflow = match phys.initial_turbulence {
        Some(t) => Inflow::from_intensity(if start_speed > 0.0 { start_speed } else { speed_ref.max(1e-6) }, t.intensity, t.viscosity_ratio, nu),
        None => inlets.first().map(|t| t.1).or(inflow).unwrap_or_else(|| Inflow::from_intensity(inlet_speed.max(1e-6), InletTurbulence::INTENSITY, InletTurbulence::VISCOSITY_RATIO, nu_w)),
    };
    let per_inlet: Vec<(&str, Inflow)> = inlets.iter().map(|(n, t)| (n.as_str(), *t)).collect();
    let walls: Vec<String> = bcs.iter().filter(|(_, b)| matches!(b, FreeSurfaceBc::Wall(_))).map(|(n, _)| n.clone()).collect();
    let statistics_start = statistics.then(|| match (sr.statistics_start(), direction) {
        (Some(t), _) => t,
        (None, Some(d)) => scale_resolving::statistics_start(&sr, scale_resolving::flow_through_time(&s.m, d, inlet_speed.max(1e-9))),
        (None, None) => 0.0,
    });
    if !fst::model_runs(phys) {
        // statistics of a laminar or an unmodelled free-surface run
        s.enable_statistics(statistics_start.unwrap_or(0.0));
        return Ok(Some(format!("time statistics from t = {:.3} s", statistics_start.unwrap_or(0.0))));
    }
    let Some(model) = model_of(phys) else {
        return Err(err(format!("{} is not available with a free surface", phys.turbulence.label()), pnode, "choose k-ω SST"));
    };
    let treatment = match phys.turbulence {
        Turbulence::Les => crate::turbulence::WallTreatment::AllYPlus,
        _ => match phys.wall_treatment {
            WallTreatment::AllYPlus => crate::turbulence::WallTreatment::AllYPlus,
            WallTreatment::LowYPlus => crate::turbulence::WallTreatment::LowYPlus,
            WallTreatment::WallFunctions => crate::turbulence::WallTreatment::WallFunctions,
        },
    };
    let settings = ScaleSettings {
        constant: sr.constant(),
        time_scale: model.scale_resolving().then(|| scale_resolving::time_scale(&s.m, &walls, speed_ref)),
        damping_factor: phys.free_surface_turbulence.as_ref().and_then(|b| b.interface_damping.as_ref()).filter(|_| fst::damping_applies(phys)).map(|d| d.factor.value),
        statistics_start,
        qcr: phys.qcr.as_ref().map(|q| q.variant),
    };
    s.enable_turbulence_with(model, treatment, inflow, &per_inlet, &settings).map_err(|e| err(e, pnode, "choose k-ω SST"))?;
    // a plain RANS model the physics picks runs without a note: a note says why a run is not as the
    // physics asks, or what a scale-resolving run, damping or statistics add
    if !model.scale_resolving() && settings.damping_factor.is_none() && statistics_start.is_none() {
        return Ok(None);
    }
    let mut note = format!("turbulence: {} in the free-surface solver", model.label());
    if model.scale_resolving() {
        note.push_str(", low-dissipation momentum convection away from the surface (upwind-biased where 0.01 < α < 0.99)");
    }
    if let Some(b) = settings.damping_factor {
        note.push_str(&format!(", interface damping B = {b}"));
    }
    if let Some(t) = statistics_start {
        note.push_str(&format!(", time statistics from t = {t:.3} s"));
    }
    Ok(Some(note))
}
