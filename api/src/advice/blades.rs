// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the rotors on their blade elements of the case's first region
//! (propeller disks in mode `blade_element`, actuator lines): their size and rotation rate, the
//! cell size the automated mesh gives them, an actuator line's points and Gaussian width, the
//! blade's chord, whether its sections take the thin-aerofoil default, and what the latest run
//! said about their angles of attack.

use crate::session::Session;
use fluidcraft::case::{Case, MeshKind, PolySource};
use fluidcraft_advisor::BladeFacts;
use fluidcraft_case::blades::{Blades, BEYOND_POLARS};
use fluidcraft_case::setup::ZoneShape;
use fluidcraft_case::zones::{DiskMode, ZoneModel};

/// The rotors on their blade elements of `case`'s first region.
pub(super) fn blade_facts(case: &Case) -> Vec<BladeFacts> {
    let Some(r) = case.setup.regions.get(0) else { return vec![] };
    r.zones
        .iter()
        .filter_map(|z| {
            let ZoneShape::Cylinder { centre, radius, .. } = z.shape else { return None };
            let (line, hub, rps, blades, points, width) = match &z.model {
                ZoneModel::ActuatorDisk(d) if d.mode == DiskMode::BladeElement => (false, d.hub_radius, d.rps(), d.blades.as_ref()?, None, None),
                ZoneModel::ActuatorLine(l) => (true, l.hub_radius, l.rpm / 60.0, &l.blades, l.points, l.width),
                _ => return None,
            };
            Some(BladeFacts {
                region: r.name.clone(),
                zone: z.name.clone(),
                line,
                radius,
                hub,
                rps,
                mesh: automated_cell(case, centre),
                points,
                width,
                chord: chord(blades, radius),
                default_polar: blades.uses_default_polar(),
                beyond_polars: None,
            })
        })
        .collect()
}

/// The blade's chord at 70 % of the radius `radius`, m.
fn chord(b: &Blades, radius: f64) -> f64 {
    b.station(0.7).chord * radius
}

/// The automated mesh and the cell size it gives the point `at`: its base size, halved down to
/// the finest refinement zone that holds it, the mesh's own or a physics zone's (as for propeller
/// disks). None for other meshes and before the base size is chosen.
fn automated_cell(c: &Case, at: [f64; 3]) -> Option<(String, f64)> {
    let m = c.active_mesh()?;
    let MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, .. } } = &m.kind else { return None };
    let own = c.setup.regions.get(0).into_iter().flat_map(|r| r.zones.iter()).filter(|p| p.shape.contains(at)).filter_map(|p| p.refine.size(&p.model, *base_size));
    let asked = zones.iter().filter(|z| z.shape.contains(at) && z.size > 0.0).map(|z| z.size).chain(own).fold(f64::INFINITY, f64::min);
    let cell = match (*base_size > 0.0, asked.is_finite()) {
        (true, true) if asked < *base_size => base_size / 2f64.powi((base_size / asked).log2().ceil() as i32),
        (true, _) => *base_size,
        (false, true) => asked,
        (false, false) => return None,
    };
    Some((m.name.clone(), cell))
}

/// What the latest run of the session (when it was made from this setup) said about the
/// angles of attack of `blades`: its warning that they left the polars.
pub(super) fn run_notes(s: &Session, blades: &mut [BladeFacts]) {
    if blades.is_empty() {
        return;
    }
    let Some(notes) = s.run.as_ref().map(|r| r.progress(|p| p.notes.clone())) else { return };
    for b in blades.iter_mut() {
        let me = format!("\"{}\":", b.zone);
        b.beyond_polars = notes.iter().rev().find(|n| n.contains(&me) && n.contains(BEYOND_POLARS)).cloned();
    }
}
