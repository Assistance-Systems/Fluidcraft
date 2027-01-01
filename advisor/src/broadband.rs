// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules for the broadband noise sources (`bp.broadband.*`): what the estimates are good
//! for (ranking the places that make the noise, not the sound at a listener), the converged
//! steady RANS run they are made from, the turbulence model whose ε sets their level, and the
//! solver that computes them.

use crate::{Facts, SolverKind};
use fluidcraft_case::broadband::BroadbandNoise;
use fluidcraft_case::setup::Turbulence;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The broadband noise sources of the physics the flow is in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct BroadbandFacts {
    /// Physics name (tree node `physics/<name>/broadband_noise`).
    pub physics: String,
    /// The settings as set.
    pub settings: BroadbandNoise,
    pub turbulence: Turbulence,
    pub transient: bool,
    /// The speed of sound the estimates take, m/s.
    #[serde(default)]
    pub sound_speed: Option<f64>,
}

/// Orders of magnitude a steady run's residuals should fall before its turbulence is trusted
/// for the noise estimates (ERCOFTAC Best Practice Guidelines: three or more, with the
/// monitored quantities settled).
const CONVERGED_DROP: f64 = 3.0;

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.broadband else { return };
    let node = NodePath::new(&["physics", &x.physics, "broadband_noise"]);
    if f.solver == SolverKind::Lbm {
        v.push(
            Issue::warning(
                node,
                "the lattice Boltzmann method computes the flow alone: the broadband noise sources are worked out by the finite-volume method from its RANS turbulence",
            )
            .rule("bp.broadband.ignored_by_lbm")
            .fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": "steady"}})),
        );
        return;
    }
    v.push(
        Issue::info(node.clone(), "the broadband noise sources rank the regions and walls that make the noise: they are estimates from the steady turbulence, not the sound at a listener (that is the far-field noise of a transient run)")
            .rule("bp.broadband.ranking"),
    );
    converged(f, x, &node, v);
    epsilon(x, &node, v);
}

/// The latest run is not the converged steady RANS solution the estimates are made from.
fn converged(f: &Facts, x: &BroadbandFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let Some(r) = &f.run else { return };
    let why = if let Some(e) = &r.failed {
        format!("the latest run failed ({e})")
    } else if !r.steady || x.transient {
        "the latest run is transient: its k and ε are those of one moment".to_string()
    } else {
        match &r.residual_drop {
            Some((eq, drop)) if *drop < CONVERGED_DROP => format!(
                "the residual of {eq} fell only {drop:.1} orders of magnitude in the latest run"
            ),
            _ => return,
        }
    };
    v.push(
        Issue::warning(node.clone(), format!("{why}: the broadband noise sources need the k and ε of a converged steady RANS solution, so the noise map may still change"))
            .rule("bp.broadband.converged")
            .hint("run on until the residuals have fallen three orders or more and the reports have settled"),
    );
}

/// The level follows ε k^{5/2}, so the turbulence model's ε sets it.
fn epsilon(x: &BroadbandFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let model = match x.turbulence {
        Turbulence::KOmegaSst
        | Turbulence::KOmegaSstGamma
        | Turbulence::KOmega
        | Turbulence::KOmegaSstSas => "a k-ω model, whose ε is 0.09 k ω",
        Turbulence::RealizableKEpsilon | Turbulence::StandardKEpsilon | Turbulence::RngKEpsilon => {
            "a k-ε model, whose ε near walls comes from its two-layer treatment"
        }
        _ => return,
    };
    v.push(
        Issue::info(node.clone(), format!("Proudman's acoustic power goes with ε k^(5/2), and this run takes them from {model}: another turbulence model, wall treatment or mesh moves the levels, so compare designs run with the same ones"))
            .rule("bp.broadband.epsilon_model"),
    );
}
