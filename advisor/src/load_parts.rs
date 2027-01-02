// SPDX-License-Identifier: AGPL-3.0-or-later
//! Forces on parts of a body. A force or moment report on a part that is one surface can only
//! give the total; and a report on a body of many surfaces gives only the total unless it asks
//! for one value per surface. Two hints, never more than information:
//!
//! * `bp.reports.split_parts`: the only part is a single surface (an STL has no names inside it),
//!   and the case reports a force or moment: offer to split it, so that the load can be read per
//!   house, wheel, mirror or panel: apart where it is in separate pieces, else by angle.
//! * `bp.reports.per_surface`: the body has several surfaces, and a force or moment report on all
//!   of them shows the total only: point at "Per surface".

use crate::{Facts, SolverKind};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The parts of the body and the load reports on them.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct LoadPartFacts {
    /// Each part with the number of surfaces it has and the name of its first.
    pub parts: Vec<(String, usize, String)>,
    /// How many pieces the triangles are in that share no edge, where all of them are one surface (0: not counted).
    #[serde(default)]
    pub apart: usize,
    /// Force, moment, coefficient and centre-of-pressure reports taken on every surface, with
    /// no breakdown.
    pub total_only: Vec<String>,
    /// How many load reports there are in all, on the whole body or on named surfaces.
    pub loads: usize,
}

/// The most pieces of a surface that are worth a name each: a file whose triangles are not joined to one another has thousands.
const PIECES: usize = 50;

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(l) = &f.load_parts else { return };
    if l.loads == 0 || f.wind_study() {
        return;
    }
    let surfaces: usize = l.parts.iter().map(|p| p.1).sum();
    if let [(part, 1, surface)] = l.parts.as_slice() {
        let node = NodePath::new(&["geometry", "parts", part, "surfaces"]);
        let split = |by: &str| json!({"part": part, "surface": surface, "by": by});
        let issue = if (2..=PIECES).contains(&l.apart) {
            Issue::info(
                node,
                format!("part \"{part}\" is one surface made of {} separate pieces, so a force report can only give the load on all of them together; split them apart to read the load on each", l.apart),
            )
            .fix("Split apart", "part.surface.split", split("apart"))
            .hint("Split apart makes a surface of each piece that shares no edge with another, with names like Body_1, Body_2. Rename them (F2) and tick Per surface on the force report to see each one's share. Split by angle cuts a piece at its sharp edges")
        } else {
            Issue::info(node, format!("part \"{part}\" is one surface, so a force report can only give the load on all of it; to read the load on a wheel, a mirror or a wall, split it into surfaces first"))
                .fix("Split by angle", "part.surface.split", split("angle"))
                .hint("Split by angle cuts where neighbouring triangles bend by more than 89° (or the part's feature angle): the pieces get names like Body_1, Body_2. Rename them (F2) and tick Per surface on the force report to see each one's share")
        };
        v.push(issue.rule("bp.reports.split_parts"));
    } else if surfaces > 1 {
        // (on the lattice, one that takes some of the surfaces has all there is to tell of already)
        let known = f.solver != SolverKind::Fv && l.loads > l.total_only.len();
        if let Some(r) = l.total_only.first().filter(|_| !known) {
            let whole = format!("\"{r}\" is the load on the whole body; the body has {surfaces} surfaces");
            let issue = |then: &str| Issue::info(NodePath::new(&["reports", r]), format!("{whole}, and {then}"));
            let issue = if f.solver == SolverKind::Fv {
                issue("\"Per surface\" in the report's panel gives the value on each of them besides the total")
                    .fix("Give each surface's too", "object.patch", json!({"kind": "report", "name": r, "path": "/per_surface", "value": true}))
                    .hint("Each surface's share is listed in % under the report in Report values")
            } else {
                issue("a report of its own, with that surface ticked, gives the load on one of them")
                    .hint("The lattice solver takes up to 8 such reports. The finite-volume solver gives the load on each surface in one")
            };
            v.push(issue.rule("bp.reports.per_surface"));
        }
    }
}
