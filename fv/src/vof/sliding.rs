// SPDX-License-Identifier: AGPL-3.0-or-later
//! Sliding meshes in free-surface runs: a rotating zone whose cells turn with the rotor every
//! time step and slide along the rest of the mesh at its interfaces ("Rigid body motion" in
//! STAR-CCM+, sliding mesh in Fluent), for the volume-of-fluid solver.
//!
//! Every time step, before the step is solved ([`super::run::FreeSurfaceRun`]'s `begin_step`):
//!
//! 1. the zone turns by Ω Δt from the mesh as built and its interfaces are glued again
//!    ([`crate::interface::SlidingMesh::turn`]): each overlap of a rotor face with a stator face
//!    is an internal face (a piece) between their cells;
//! 2. the solver takes the new mesh ([`TwoPhase::replace_mesh`]): the faces' swept volumes over
//!    the step become the mesh flux (the space conservation law holds: a rigid turn changes no
//!    cell's volume, Demirdžić and Perić 1988), the face fluxes follow their faces, the new
//!    pieces get the interpolated velocity's flux, and both levels of fluxes are made divergence
//!    free in every cell. The α step then carries the fraction through this step's pieces, with
//!    the flux relative to the moving faces: each piece's flux leaves one cell and enters the
//!    other in full, so every fluid's volume is conserved to round-off (Rai 1986), and the
//!    relative flux conserves every cell's volume, so α stays bounded. The temperature, when
//!    heat is on, and the turbulence are carried by the same relative flux;
//! 3. the walls that turn with the zone move with its cells; their normal velocity is their
//!    faces' swept volume over the step, so nothing crosses them relative to their faces; walls
//!    that turn on their own slide along themselves.
//!
//! The velocity stays the absolute one everywhere; in the zone momentum is carried by the flow
//! flux minus the mesh flux (the arbitrary Lagrangian–Eulerian form; Ferziger, Perić and Street
//! 2020).
//!
//! **Accuracy.** Unlike a frozen rotor, where the centrifugal force is a potential the pressure
//! holds face by face, here the flow is turned by the pressure gradient against the momentum the
//! cells carry, as in any inertial frame. Next to a wall the pressure has no normal gradient of
//! its own, so the cells along a curved wall (a tank's) take only part of the gradient that turns
//! the flow there and their velocities lag behind it: on the coarse tank of the tests (20 cells
//! round, 2 across) the liquid turning as a solid body settles with 4 % less angular momentum
//! than it should, while its surface is the paraboloid within 3 % of its rise. Finer cells at
//! the walls make it smaller. The momentum equation takes the whole viscous stress while a zone
//! turns ([`TwoPhase::transpose_stress`]).
//!
//! # Time step and checks
//!
//! The automatic time step of a run with a sliding zone also keeps the rotor's turn per step at
//! [`crate::interface::case::DEGREES_PER_STEP`] (0.5° to 2° per step, ITTC 2014). The run's notes
//! give the turn per step, the Courant number of the cells along the sliding interfaces (relative
//! to the moving faces) and whether the free surface crosses an interface: the surface then
//! passes through the interface's pieces, which are new every step and cut the cells next to the
//! interface into shapes the compressive fraction scheme was not made for (Ubbink and Issa
//! 1999), so the surface is smeared there: keep the interface clear of the surface where the
//! set-up allows, as Torré et al. (2007) did with the rotating domain in the vessel's bottom
//! dish, below the liquid.
//!
//! Sources: M. M. Rai, A conservative treatment of zonal boundaries for Euler equation
//! calculations, Journal of Computational Physics 62(2), 472–503, 1986. I. Demirdžić and M.
//! Perić, Space conservation law in finite volume calculations of fluid flow, International
//! Journal for Numerical Methods in Fluids 8(9), 1037–1050, 1988. J. H. Ferziger, M. Perić and
//! R. L. Street, Computational Methods for Fluid Dynamics, 4th ed., Springer, 2020. ITTC,
//! Recommended Procedures and Guidelines 7.5-03-03-01, Practical Guidelines for Ship
//! Self-Propulsion CFD, 2014. O. Ubbink and R. I. Issa, A method for capturing sharp fluid
//! interfaces on arbitrary meshes, Journal of Computational Physics 153(1), 26–50, 1999. J.-P.
//! Torré, D. F. Fletcher, T. Lasuye and C. Xuereb, Single and
//! multiphase CFD approaches for modelling partially baffled stirred vessels: comparison of
//! experimental data with numerical predictions, Chemical Engineering Science 62(22),
//! 6246–6262, 2007.

// SolverError carries the issue list a user sees; it is built once per run, so its size does not matter
#![allow(clippy::result_large_err)]

use super::inter::TwoPhase;
use crate::interface::case::SlidingZone;
use crate::interface::SlidingMesh;
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::rotation::Spin;
use fluidcraft_case::rotation::{NOTE_SLIDING_COURANT, NOTE_SURFACE_AT_SLIDING};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::NodePath;
use fluidcraft_mesh::interface::flow_across;
use fluidcraft_mesh::MeshError;

/// Below this share of liquid, or above one minus it, a cell next to a sliding interface is not
/// cut by the free surface.
const CUT: f64 = 0.01;

/// Turn `sliding` on by Ω Δt for the time step `dt` that free-surface run `s` is about to take,
/// glue its interfaces again and hand the new mesh to `s` ([`TwoPhase::replace_mesh`]).
/// `inside` marks the zone's cells; `wall(patch, x, on_zone)` gives the velocity at the end of
/// the step of the face of wall patch `patch` at `x` (on the zone's cells or not): its part along
/// the face is kept, its normal part is the face's swept volume over the step.
pub fn advance(sliding: &mut SlidingMesh, s: &mut TwoPhase, dt: f64, inside: &[bool], wall: &dyn Fn(usize, V3, bool) -> V3) -> Result<(), MeshError> {
    let angle = sliding.angle() + sliding.omega * dt;
    let t = sliding.turn(angle)?;
    let m = FvMesh::new(t.mesh);
    let (fc, own) = (m.mesh.face_centres(), m.mesh.owner());
    let mut walls = vec![];
    for &k in s.wall_patches() {
        for f in m.mesh.patches()[k].faces() {
            walls.push((f, wall(k, fc[f], inside[own[f]])));
        }
    }
    s.replace_mesh(m, &t.from, &t.swept, &walls, dt);
    Ok(())
}

/// The case's zone that turns as a sliding mesh in a free-surface run (see the module
/// documentation).
pub struct VofSliding {
    pub zone: SlidingZone,
    /// For each patch, the rotation of the wall it is when it turns (with the zone or on its
    /// own).
    turning: Vec<Option<Spin>>,
    /// Whether each cell is in the zone.
    inside: Vec<bool>,
    /// A checkpoint without the zone's angle is being read (a start from another run on the same
    /// cells): its face data are made from its velocity.
    fresh: bool,
}

impl VofSliding {
    /// The sliding zone `zone` of a run on a mesh with `patches` patches.
    pub fn new(zone: SlidingZone, patches: usize) -> VofSliding {
        let mut turning = vec![None; patches];
        for &(k, spin, _) in zone.turning_walls() {
            if k < patches {
                turning[k] = Some(spin);
            }
        }
        let inside = zone.inside().to_vec();
        VofSliding { zone, turning, inside, fresh: false }
    }

    /// Turn the zone on by Ω Δt for the time step `dt` that `s` is about to take.
    pub fn advance(&mut self, s: &mut TwoPhase, dt: f64) -> Result<(), SolverError> {
        let turning = &self.turning;
        let wall = |k: usize, x: V3, _on_zone: bool| turning.get(k).copied().flatten().map_or([0.0; 3], |spin| spin.velocity(x));
        advance(&mut self.zone.mesh, s, dt, &self.inside, &wall).map_err(|e| SolverError {
            node: Some(NodePath::from("solvers/solver")),
            hint: Some(
                "the interfaces must stay surfaces of revolution about the zone's axis that cover each other at every angle: check the zone's axis and the interfaces' surfaces"
                    .into(),
            ),
            ..SolverError::new(format!(
                "sliding zone {}: {}",
                self.zone.name,
                match e {
                    MeshError::Topology(m) => m,
                    e => e.to_string(),
                }
            ))
        })
    }

    /// The time step that turns the rotor by [`crate::interface::case::DEGREES_PER_STEP`], s (None
    /// for a rotor at rest).
    pub fn time_step(&self) -> Option<f64> {
        self.zone.time_step()
    }

    /// Angle the rotor has turned since the start, rad.
    pub fn angle(&self) -> f64 {
        self.zone.angle()
    }

    /// The cells on either side of the sliding interfaces' pieces as glued now.
    fn interface_cells(&self, s: &TwoPhase) -> Vec<usize> {
        let (own, nb) = (s.m.mesh.owner(), s.m.mesh.neighbour());
        let mut cells: Vec<usize> = self.zone.mesh.reports().iter().flat_map(|r| r.new_faces.iter().flat_map(|&(f, _)| [own[f], nb[f]])).collect();
        cells.sort_unstable();
        cells.dedup();
        cells
    }

    /// Whether the free surface crosses a sliding interface now: the number of cells next to it
    /// that it cuts.
    pub fn surface_cells(&self, s: &TwoPhase) -> usize {
        self.interface_cells(s).into_iter().filter(|&c| s.alpha.cells[c] > CUT && s.alpha.cells[c] < 1.0 - CUT).count()
    }

    /// The largest Courant number of the cells along the sliding interfaces for a step `dt`,
    /// with the flux relative to the moving faces.
    pub fn interface_courant(&self, s: &TwoPhase, dt: f64) -> f64 {
        let co = super::alpha::cell_courant(&s.m, &s.relative_flux(), dt);
        self.interface_cells(s).into_iter().map(|c| co[c]).fold(0.0, f64::max)
    }

    /// What the step of `dt` that run `s` just took (ending at `time`) found that deserves a
    /// word once, each with a key for it: the rotor turned more than the 2° per step the ITTC's
    /// guidelines allow, the Courant number at the sliding interfaces passed 1, the free surface
    /// reached them.
    pub fn check(&self, s: &TwoPhase, dt: f64, time: f64) -> Vec<(String, String)> {
        let mut v = vec![];
        let name = &self.zone.name;
        let deg = (self.zone.spin.omega * dt).to_degrees().abs();
        let (lo, hi) = fluidcraft_case::rotation::SLIDING_DEGREES_PER_STEP_RANGE;
        if deg > hi * (1.0 + 1e-9) {
            v.push((
                format!("sliding.degrees.{name}"),
                format!("sliding zone {name} turned {deg:.2}° in a time step, more than the {lo}° to {hi}° per step the ITTC's guidelines ask of a turning rotor (ITTC 2014): set the time step to automatic, or lower it"),
            ));
        }
        let co = self.interface_courant(s, dt);
        if co > 1.0 {
            v.push((
                format!("sliding.courant.{name}"),
                format!("{NOTE_SLIDING_COURANT}{name} reached {co:.2} at t = {time:.4} s: the fluids crossed more than a cell in a step there, through pieces that change every step; lower the time step"),
            ));
        }
        if self.surface_cells(s) > 0 {
            v.push((
                format!("sliding.surface.{name}"),
                format!("{NOTE_SURFACE_AT_SLIDING}{name} at t = {time:.4} s: it is smeared where it passes through them; keep the rotor's zone and its interfaces clear of the surface where the set-up allows"),
            ));
        }
        v
    }

    /// The zone in plain words for the run's notes: how far it turned at how many degrees per
    /// time step, its interfaces as glued now (pieces, cover, flow across), the Courant number at
    /// them and whether the free surface crosses them.
    pub fn report_lines(&self, s: &TwoPhase, dt: f64) -> Vec<String> {
        let deg = self.angle().to_degrees();
        let per_step = (self.zone.spin.omega * dt).to_degrees().abs();
        let mut v = vec![format!(
            "sliding zone {}: turned {:.1}° ({:.2} revolutions), {:.3}° per time step (0.5° to 2° recommended, ITTC 2014); Courant number at its interfaces {:.3}",
            self.zone.name,
            deg,
            deg / 360.0,
            per_step,
            self.interface_courant(s, dt)
        )];
        for r in self.zone.mesh.reports() {
            v.push(format!(
                "sliding interface {}: {} pieces, every face covered to {:.2} % or better, {:.4e} m³/s across",
                r.name,
                r.pieces,
                100.0 * r.min_cover,
                flow_across(r, &s.flux)
            ));
        }
        let cut = self.surface_cells(s);
        if cut > 0 {
            v.push(format!("the free surface crosses the sliding interfaces of zone {} ({cut} cells next to them are cut by it)", self.zone.name));
        }
        v
    }

    /// Write the zone's angle and the mesh flux of the step that led to it.
    pub fn save(&self, s: &TwoPhase, w: &mut Writer) {
        w.f64("sliding.angle", self.angle());
        w.f64s("sliding.mesh_flux", &s.mesh_flux);
    }

    /// Before the solver reads checkpoint `r`: turn the zone to the angle it was written at, so
    /// that the face data in it fit the mesh. A checkpoint without the angle (a start from
    /// another run on the same cells, such as a frozen-rotor run) starts the zone at angle zero,
    /// and its face fluxes are made from the velocity ([`VofSliding::after_load`]).
    pub fn before_load(&mut self, s: &mut TwoPhase, r: &Reader) -> Result<(), CheckpointError> {
        self.fresh = !r.has("sliding.angle");
        let angle = if self.fresh { 0.0 } else { r.f64("sliding.angle")? };
        let mesh = self.zone.mesh.place(angle).map_err(|e| CheckpointError::Mismatch(format!("sliding zone {}: {e}", self.zone.name)))?;
        s.restore_mesh(FvMesh::new(mesh));
        if r.has("flux") {
            s.flux = vec![0.0; r.f64s("flux")?.len()];
        }
        Ok(())
    }

    /// After the solver has read checkpoint `r`: the mesh flux of the step that led to the saved
    /// angle, or for a start from another run the face fluxes from the velocity; then the walls'
    /// velocities as the zone stands.
    pub fn after_load(&mut self, s: &mut TwoPhase, r: &Reader) -> Result<(), CheckpointError> {
        let nf = s.m.mesh.n_faces();
        if self.fresh || s.flux.len() != nf {
            if !self.fresh {
                return Err(CheckpointError::Mismatch(format!("sliding zone {}: the checkpoint's face data are for another mesh", self.zone.name)));
            }
            s.flux_from_velocity();
            s.mesh_flux = vec![0.0; nf];
            self.fresh = false;
        } else if r.has("sliding.mesh_flux") {
            let mf = r.f64s("sliding.mesh_flux")?;
            if mf.len() != nf {
                return Err(CheckpointError::Mismatch(format!("sliding zone {}: the checkpoint's mesh flux is for another mesh", self.zone.name)));
            }
            s.mesh_flux = mf;
        }
        // the walls that turn, where they stand now
        let ni = s.m.n_internal();
        let (fc, sf) = (s.m.mesh.face_centres().to_vec(), s.m.mesh.face_areas().to_vec());
        let patches: Vec<usize> = s.wall_patches().to_vec();
        for k in patches {
            let Some(spin) = self.turning.get(k).copied().flatten() else { continue };
            let faces: Vec<usize> = s.m.mesh.patches()[k].faces().collect();
            for f in faces {
                let v = spin.velocity(fc[f]);
                let a = fluidcraft_mesh::geom::norm(sf[f]).max(1e-300);
                let vn = fluidcraft_mesh::geom::dot(v, sf[f]) / a;
                for i in 0..3 {
                    s.u[i].boundary[f - ni] = v[i] - vn * sf[f][i] / a + s.mesh_flux[f] / a * sf[f][i] / a;
                }
            }
        }
        Ok(())
    }
}
