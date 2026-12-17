// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules for a structure coupled to the flow beyond what the beam needs (`bp.fsi.*`): a
//! light structure coupled with a method that is not a quasi-Newton one, and the nearly
//! incompressible material of the finite-element solid. The coupling's facts
//! ([`crate::FsiFacts`]) carry the coupling as set and the structure's added-mass ratio.

use crate::Facts;
use fluidcraft_case::fsi::{Acceleration, CouplingScheme, FsiCoupling, Structure};
use fluidcraft_case::{Issue, NodePath};
use serde_json::json;

/// Added-mass ratio (fluid moved over structure mass) from which relaxation alone struggles.
pub const LIGHT_STRUCTURE: f64 = 0.3;
/// Poisson's ratio from which displacement-based elements over-stiffen noticeably.
pub const NEARLY_INCOMPRESSIBLE: f64 = 0.48;

pub fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.fsi else { return };
    let c = &x.coupling;
    let node = NodePath::new(&["fsi", &c.name]);
    if x.transient && c.coupling == CouplingScheme::Implicit && c.acceleration != Acceleration::IqnIls {
        if let Some(r) = x.added_mass_ratio.filter(|r| *r >= LIGHT_STRUCTURE) {
            let change = FsiCoupling { acceleration: Acceleration::IqnIls, ..c.clone() };
            v.push(
                Issue::warning(node.clone(), format!("the fluid this structure moves weighs about {r:.1} times the structure (a low density ratio), and the coupling iterations use {}: a fixed or Aitken relaxation needs many iterations here and diverges when the ratio is near or above 1", acceleration_word(c.acceleration)))
                    .rule("bp.fsi.low_density_ratio")
                    .fix("Use IQN-ILS", "fsi.set", json!({ "fsi": change })),
            );
        }
    }
    if let Structure::Solid(sd) = &c.structure {
        if sd.poisson_ratio >= NEARLY_INCOMPRESSIBLE && sd.poisson_ratio < 0.5 {
            v.push(
                Issue::warning(node, format!("the solid's Poisson's ratio is {}: a nearly incompressible material makes displacement-based elements too stiff (volumetric locking), the flap deflects less than it should", sd.poisson_ratio))
                    .rule("bp.fsi.solid_incompressible")
                    .hint("for a flap that mostly bends, a Poisson's ratio of 0.45 changes its bending stiffness by under 1 % and avoids the locking; a mixed displacement–pressure formulation is not available yet"),
            );
        }
    }
}

fn acceleration_word(a: Acceleration) -> &'static str {
    match a {
        Acceleration::Constant => "a fixed relaxation factor",
        Acceleration::Aitken => "Aitken relaxation",
        Acceleration::IqnIls => "IQN-ILS",
    }
}
