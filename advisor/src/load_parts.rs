// SPDX-License-Identifier: AGPL-3.0-or-later
//! Forces on parts of a body. A force or moment report on a part that is one surface can only
//! give the total; and a report on a body of many surfaces gives only the total unless it asks
//! for one value per surface. Two hints, never more than information:
//!
//! * `bp.reports.split_parts`: the only part is a single surface (an STL has no names inside it),
//!   and the case reports a force or moment: offer to split it by angle, so that the load can be
//!   read per wheel, mirror or panel.
//! * `bp.reports.per_surface`: the body has several surfaces, and a force or moment report on all
//!   of them shows the total only: point at "Per surface".

use crate::Facts;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The parts of the body and the load reports on them.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct LoadPartFacts {
    /// Each part with the number of surfaces it has and the name of its first.
    pub parts: Vec<(String, usize, String)>,
    /// Force, moment, coefficient and centre-of-pressure reports taken on every surface, with
    /// no breakdown.
    pub total_only: Vec<String>,
    /// How many load reports there are in all, on the whole body or on named surfaces.
    pub loads: usize,
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(l) = &f.load_parts else { return };
    if l.loads == 0 || f.wind_study() {
        return;
    }
    let surfaces: usize = l.parts.iter().map(|p| p.1).sum();
    if let [(part, 1, surface)] = l.parts.as_slice() {
        v.push(
            Issue::info(
                NodePath::new(&["geometry", "parts", part, "surfaces"]),
                format!("part \"{part}\" is one surface, so a force report can only give the load on all of it; to read the load on a wheel, a mirror or a panel, split it into surfaces first"),
            )
            .rule("bp.reports.split_parts")
            .fix("Split by angle", "part.surface.split", json!({"part": part, "surface": surface, "by": "angle"}))
            .hint("Split by angle cuts where neighbouring triangles bend by more than 89° (or the part's feature angle): the pieces get names like Body_1, Body_2. Rename them (F2) and tick Per surface on the force report to see each one's share"),
        );
    } else if surfaces > 1 {
        if let Some(r) = l.total_only.first() {
            v.push(
                Issue::info(
                    NodePath::new(&["reports", r]),
                    format!("\"{r}\" is the load on the whole body; the body has {surfaces} surfaces, and \"Per surface\" in the report's panel gives the value on each of them besides the total"),
                )
                .rule("bp.reports.per_surface")
                .hint("Each surface's share is listed in % under the report in Report values. Finite-volume runs give it; the lattice solver gives the total only"),
            );
        }
    }
}
