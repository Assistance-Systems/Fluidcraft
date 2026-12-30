// SPDX-License-Identifier: AGPL-3.0-or-later
//! What no flow can do, so that a run which does it says so: a speed beyond anything there is (the run has diverged, long before its
//! numbers become infinite), and more energy in a steady flow than what comes in with it, in some of its cells or in all that leaves it
//! (the run ended, but its answer is wrong).

use crate::simple::Simple;
use crate::turbulence::TurbBc;
use crate::V3;
use fluidcraft_case::solver::EnergySpot;
use fluidcraft_mesh::geom::{dot, norm};

/// The speed past which a flow has run away, m/s. Nothing this program computes comes near it (a capsule enters the atmosphere at
/// 1.1e4 m/s), and a flow that grows without end passes it tens of iterations before its numbers become infinite.
pub(crate) const RUNAWAY: f64 = 1e6;

/// Whether `u` is a velocity a flow can have: numbers, and a speed below [`RUNAWAY`].
pub(crate) fn sane(u: V3) -> bool {
    dot(u, u) < RUNAWAY * RUNAWAY
}

/// How many times the energy that drives a steady flow its total pressure may rise above what comes in, before [`excess`] names it.
/// Exactly solved it does not rise at all. The thin cells on the sharp edges of a blunt part, too few to follow the flow there, stay
/// above it on the default mesh, and the flow is wrong in them alone: a ball ends at 0.2 times, a wing at 1.0, a car at 1.3, a plate
/// across the flow at 3.5, and a cube on the ground swings between 2 and 5.5.
pub const LIMIT: f64 = 10.0;

/// How much more energy than it came in with a steady flow may leave with, as a share of what drives it, before [`excess`] says so.
/// Exactly solved it leaves with less: that is the pressure lost on its way.
pub const GAIN: f64 = 0.05;

/// The place where a steady flow holds the most energy, and what it leaves with ([`most_energy`]).
#[derive(Clone, Copy, Debug)]
pub struct Energy {
    pub cell: usize,
    /// The speed there, m/s.
    pub speed: f64,
    /// How far the total pressure there is above the highest that comes in, over the energy that drives the flow (negative: below it).
    pub times: f64,
    /// Cells past [`LIMIT`].
    pub past: usize,
    /// How much more energy the flow leaves with than it came in with, over what drives it (negative: it has lost some on its way);
    /// `None` where walls that move do work on it.
    pub gained: Option<f64>,
}

/// Where a steady flow holds the most energy, against what comes in with it, and how much it leaves with.
///
/// The total pressure p + ½ρ|u|² of a steady flow of constant density is largest on its boundary: friction only takes from it, and
/// nothing inside adds to it (the maximum principle of the total head, Gilbarg and Weinberger 1974, Russ. Math. Surv. 29, 109–123).
/// So what the flow carries out through its openings is less than what it carries in, by what friction takes.
/// `None` where that does not hold: a run in time, a density that varies, forces inside the flow (fans, rotating frames, buoyancy), a
/// mesh that moves or takes values from another, no opening, or a wall that drags a laminar flow along (a bearing's pressure).
pub fn most_energy(flow: &Simple) -> Option<Energy> {
    let m = &flow.m;
    let ni = m.n_internal();
    let face = |b: usize| [0, 1, 2].map(|i| flow.u[i].boundary[b]);
    let kind = |b: usize| &flow.kinds[m.face_patch[b]];
    let faces = 0..m.mesh.n_faces() - ni;
    let moves = faces.clone().any(|b| matches!(kind(b), TurbBc::Wall) && norm(face(b)) > 0.0);
    let dragged = flow.turbulence.is_none() && moves;
    if flow.transient.is_some() || flow.density.is_some() || flow.buoyancy.is_some() || !flow.sources.is_empty() || flow.motion.is_some() || flow.constraint.is_some() || dragged {
        return None;
    }
    // what comes in, and the difference between the openings that drives the flow (or the speed of its boundary, when that is more)
    let (mut most, mut least, mut fastest) = (f64::NEG_INFINITY, f64::INFINITY, 0.0f64);
    let (mut more, mut enters) = (0.0, 0.0);
    for b in faces {
        let (p, u) = (flow.p.boundary[b], face(b));
        match kind(b) {
            TurbBc::Empty => continue,
            TurbBc::Wall => {}
            _ if flow.no_flux[b] => continue,
            _ => {
                let (total, out) = (p + 0.5 * dot(u, u), flow.flux[ni + b]);
                (most, least) = (most.max(total), least.min(p));
                more += out * total;
                enters -= out.min(0.0);
            }
        }
        fastest = fastest.max(norm(u));
    }
    let drives = (most - least).max(0.5 * fastest * fastest);
    if !(drives > 0.0 && drives.is_finite()) {
        return None;
    }
    let cell = |c: usize| [0, 1, 2].map(|i| flow.u[i].cells[c]);
    let times = |c: usize| (flow.p.cells[c] + 0.5 * dot(cell(c), cell(c)) - most) / drives;
    let c = (0..m.n_cells()).max_by(|&a, &b| times(a).total_cmp(&times(b)))?;
    let gained = (!moves && enters > 0.0).then(|| more / (enters * drives));
    Some(Energy { cell: c, speed: norm(cell(c)), times: times(c), past: (0..m.n_cells()).filter(|&c| times(c) > LIMIT).count(), gained })
}

/// Where a flow holds more energy than can have come in, when it does, or leaves with more ([`most_energy`], [`LIMIT`], [`GAIN`]).
pub fn excess(flow: &Simple) -> Option<EnergySpot> {
    let e = most_energy(flow).filter(|e| e.times.is_finite())?;
    let gained = e.gained.filter(|g| *g > GAIN && g.is_finite());
    (e.past > 0 || gained.is_some()).then(|| EnergySpot { at: flow.m.mesh.cell_centres()[e.cell], speed: e.speed, times: e.times, cells: e.past, gained })
}

/// The line a finished run ends with when its flow holds that much.
pub fn note(e: &EnergySpot) -> String {
    if let (0, Some(g)) = (e.cells, e.gained) {
        return format!(
            "the flow leaves with more energy than it came in with, by {:.0} % of what drives it. No steady flow gains energy on its way, so the solution is wrong. Cells of two sizes across a passage can do this: give Base size and Surface size the same value, or leave both to FluidCraft, and run again",
            100.0 * g
        );
    }
    let [x, y, z] = e.at;
    format!(
        "the flow holds {:.0} times more energy than what drives it at ({x:.4}, {y:.4}, {z:.4}) m, where it moves at {:.3e} m/s ({} cells like it). No steady flow gains energy on its way, so the solution is wrong there: check the mesh near that point, and let the run go on until its residuals have fallen",
        e.times, e.speed, e.cells
    )
}
