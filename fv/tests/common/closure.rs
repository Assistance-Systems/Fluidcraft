// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the tests of turning blades close the turbulence with.

use serde_json::{json, Value};

/// (Not every machine is run with all of them.)
#[allow(dead_code)]
#[derive(Clone, Copy, PartialEq)]
pub enum Closure {
    /// k-ω SST as it is.
    Sst,
    /// With the curvature correction (SST-CC), so that the model feels that the flow turns.
    Corrected,
    /// With the equation for the intermittency (γ), so that the boundary layer starts laminar.
    Transition,
}

impl Closure {
    /// What a case calls the model.
    pub fn model(self) -> &'static str {
        match self {
            Closure::Transition => "k_omega_sst_gamma",
            _ => "k_omega_sst",
        }
    }

    /// The case's setting `curvature_correction`.
    pub fn correction(self) -> Option<Value> {
        (self == Closure::Corrected).then(|| json!({}))
    }

    /// The end of a run's line, which says what else than k-ω SST it was run with.
    pub fn told(self) -> &'static str {
        match self {
            Closure::Sst => "",
            Closure::Corrected => " (with the curvature correction)",
            Closure::Transition => " (with the transition equation)",
        }
    }
}
