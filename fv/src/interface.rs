// SPDX-License-Identifier: AGPL-3.0-or-later
//! Non-conformal interfaces and sliding meshes in the finite-volume solver.
//!
//! # Interfaces that stay where they are
//!
//! Two parts of a mesh that touch along a surface without sharing its faces (a refined block
//! next to a coarse one, a rotating zone meshed on its own, a part swapped in) are joined by
//! [`fluidcraft_mesh::interface::glue`]: every overlap of a face of one side with a face of the
//! other becomes an internal face (a "piece") between their two cells. The glued mesh goes to
//! [`FvMesh::new`] like any other, and every operator treats the pieces as internal faces: the
//! flux through a piece leaves one cell and enters the other in full, so the interface is
//! conservative by construction. A frozen rotor (a rotating zone solved in its own frame with a
//! momentum source, MRF) needs nothing more: glue its interfaces once and run.
//!
//! # Sliding meshes
//!
//! [`SlidingMesh`] turns a zone of cells (a rotor, a stirrer) rigidly about an axis at a steady
//! rate in a transient run; the zone meets the rest of the mesh at interfaces. Every time step,
//! after [`Simple::begin_step`] and before the step's outer iterations,
//! [`SlidingMesh::advance`]:
//!
//! 1. turns the zone's points from the mesh as built by the angle reached (no drift);
//! 2. glues the interfaces again ([`fluidcraft_mesh::interface::glue_about`], which moves
//!    points along the surface of revolution the interface follows, so both sides stay covered
//!    exactly);
//! 3. hands the new mesh to the solver ([`Simple::replace_mesh`]): the faces that stay carry
//!    their fluxes (the current and the old levels) and swept volumes over; the new pieces get
//!    the interpolated velocities' flux; the faces' swept volumes become the mesh flux, so the
//!    space conservation law holds (the zone's cells keep their volumes, and the faces of a
//!    cylinder, disc or cone turning about its own axis sweep nothing net, so the pieces carry no
//!    mesh flux); walls of the zone ([`crate::simple::FlowBc::MovingWall`]) move at Ω × r.
//!
//! The velocity stays the absolute one everywhere; the convective flux in the zone is the flow
//! flux minus the mesh flux (ALE form), as for any moving mesh.
//!
//! ## For other models
//!
//! * Find the zone's cells: [`region_of`] (the cells connected to an interface side without
//!   crossing a boundary), or any cell list (`crate::sources::cells_in` on an `FvMesh` of the
//!   mesh as built).
//! * [`SlidingMesh::new`] checks the set-up and returns the glued mesh at angle zero; build the
//!   solver on it ([`FvMesh::new`], [`Simple::new`]) with the zone's walls as
//!   [`crate::simple::FlowBc::MovingWall`].
//! * Each step: `s.begin_step(); sliding.advance(&mut s)?;` then the outer iterations and
//!   `s.end_step()` (or [`SlidingMesh::turn_to`] for a prescribed angle).
//! * [`SlidingMesh::reports`] gives the interfaces as glued now (pieces, coverage, the pieces'
//!   faces for [`fluidcraft_mesh::interface::flow_across`]).
//!
//! What it does not do (yet): change the rate during a run (set [`SlidingMesh::omega`] between
//! steps; the angle is integrated step by step), keep the wall distance of the turbulence models
//! up to date as the zone turns (it is the distance at the start; [`case`] does that for the
//! case's runs), or slide along anything but a surface of revolution about the axis. Every step
//! glues the whole interface again, which costs about as much as building the mesh's geometry
//! once.
//!
//! [`case`] sets a case's rotating zone up as a sliding mesh in the solver of the case
//! ([`crate::solver::FvSolver`]): which interfaces bound it, its walls, the time step,
//! restarts and what scenes draw.
//!
//! Sources: I. E. Sutherland and G. W. Hodgman, "Reentrant polygon clipping", Communications of
//! the ACM 17(1), 32–42, 1974 (the clipping). M. M. Rai, "A conservative treatment of zonal
//! boundaries for Euler equation calculations", Journal of Computational Physics 62(2),
//! 472–503, 1986 (fluxes through patched, sliding zone boundaries that conserve). P. D. Thomas
//! and C. K. Lombard, "Geometric conservation law and its application to flow computations on
//! moving grids", AIAA Journal 17(10), 1030–1037, 1979 (the space conservation law).
#![allow(clippy::needless_range_loop)]

pub mod case;

use crate::simple::Simple;
use crate::{FvMesh, V3};
use fluidcraft_mesh::coupled::Rigid;
use fluidcraft_mesh::geom::{cross, norm, scale, sub};
use fluidcraft_mesh::interface::{glue_about, Glued, InterfaceReport, InterfaceSpec};
use fluidcraft_mesh::{MeshError, PolyMesh};

/// The cells connected to the faces of surface `patch` through internal faces: the region a
/// patch bounds, such as a rotating zone meshed on its own. Empty when the mesh has no such
/// surface.
pub fn region_of(mesh: &PolyMesh, patch: &str) -> Vec<usize> {
    let Some(p) = mesh.patches().iter().find(|p| p.name == patch) else { return vec![] };
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    let ni = mesh.n_internal_faces();
    let mut inside = vec![false; mesh.n_cells()];
    let mut todo: Vec<usize> = p.faces().map(|f| own[f]).collect();
    while let Some(c) = todo.pop() {
        if inside[c] {
            continue;
        }
        inside[c] = true;
        for &f in mesh.cell_faces(c) {
            if f < ni {
                let o = if own[f] == c { nb[f] } else { own[f] };
                if !inside[o] {
                    todo.push(o);
                }
            }
        }
    }
    (0..mesh.n_cells()).filter(|&c| inside[c]).collect()
}

/// A zone of cells that turns about an axis, joined to the rest of the mesh by interfaces that
/// are glued again every time step. See the module documentation.
#[derive(Clone, Debug)]
pub struct SlidingMesh {
    /// The mesh as built, interfaces open and the zone at angle zero.
    base: PolyMesh,
    interfaces: Vec<InterfaceSpec>,
    /// Whether each point of `base` turns with the zone.
    turns: Vec<bool>,
    /// A point on the axis.
    pub origin: V3,
    /// Unit vector along the axis; the zone turns right-handed about it.
    pub axis: V3,
    /// Rate of turn, rad/s.
    pub omega: f64,
    /// Angle turned so far, rad.
    angle: f64,
    /// For every face of `base`, its index in the solver's mesh now (`None` for the interfaces'
    /// own faces, which the pieces replace).
    now: Vec<Option<usize>>,
    reports: Vec<InterfaceReport>,
}

fn err(msg: String) -> MeshError {
    MeshError::Topology(format!("sliding mesh: {msg}"))
}

impl SlidingMesh {
    /// Set up a zone `zone` (cells of `base`) turning about the axis through `origin` along
    /// `axis` at `omega` rad/s, joined to the rest of `base` by `interfaces` (whose sides are
    /// open surfaces of `base`). Returns the sliding mesh and the mesh glued at angle zero, to
    /// build the solver on.
    pub fn new(base: PolyMesh, zone: &[usize], origin: V3, axis: V3, omega: f64, interfaces: Vec<InterfaceSpec>) -> Result<(SlidingMesh, PolyMesh), MeshError> {
        let l = norm(axis);
        if !(l > 0.0 && l.is_finite()) {
            return Err(err("the axis of turning has no direction: give a non-zero axis vector".into()));
        }
        if zone.is_empty() {
            return Err(err("the turning zone has no cells: pick the cells (or the region) that turn".into()));
        }
        if interfaces.is_empty() {
            return Err(err("the turning zone has no interface to slide along: add the interface between the zone and the rest".into()));
        }
        let n = base.n_cells();
        let mut in_zone = vec![false; n];
        for &c in zone {
            if c >= n {
                return Err(err(format!("cell {c} is not in the mesh ({n} cells)")));
            }
            in_zone[c] = true;
        }
        let mut turns = vec![false; base.n_points()];
        let mut stays = vec![false; base.n_points()];
        for c in 0..n {
            for &f in base.cell_faces(c) {
                for &p in base.face(f) {
                    if in_zone[c] {
                        turns[p] = true;
                    } else {
                        stays[p] = true;
                    }
                }
            }
        }
        if let Some(p) = (0..turns.len()).find(|&p| turns[p] && stays[p]) {
            let x = base.points()[p];
            return Err(err(format!(
                "the turning zone shares the point ({:.4}, {:.4}, {:.4}) with the cells that stay: it must meet the rest of the mesh only at its interfaces (mesh the zone on its own, or pick all of its cells)",
                x[0], x[1], x[2]
            )));
        }
        // an internal face between the zone and the rest would tear
        let (own, nb) = (base.owner(), base.neighbour());
        if let Some(f) = (0..base.n_internal_faces()).find(|&f| in_zone[own[f]] != in_zone[nb[f]]) {
            let x = base.face_centres()[f];
            return Err(err(format!(
                "the turning zone is joined to the rest by an ordinary face at ({:.4}, {:.4}, {:.4}): it must meet the rest only at its interfaces",
                x[0], x[1], x[2]
            )));
        }
        let mut s = SlidingMesh { base, interfaces, turns, origin, axis: scale(axis, 1.0 / l), omega, angle: 0.0, now: vec![], reports: vec![] };
        let g = s.glue_at(0.0)?;
        s.now = g.old_face;
        s.reports = g.interfaces;
        Ok((s, g.mesh))
    }

    /// Angle turned so far, rad.
    pub fn angle(&self) -> f64 {
        self.angle
    }

    /// The interfaces as glued now.
    pub fn reports(&self) -> &[InterfaceReport] {
        &self.reports
    }

    /// The mesh as built (interfaces open, the zone at angle zero).
    pub fn base(&self) -> &PolyMesh {
        &self.base
    }

    /// For every face of the mesh as built ([`SlidingMesh::base`]), its index in the solver's
    /// mesh now (`None` for the interfaces' own faces, which the pieces replace).
    pub fn faces_now(&self) -> &[Option<usize>] {
        &self.now
    }

    /// Turn the zone to `angle` (rad, from the mesh as built) without a solver, glue the
    /// interfaces there and return the glued mesh: for a restart that goes on where the zone
    /// stood when the checkpoint was written ([`SlidingMesh::advance`] then turns on from it).
    pub fn place(&mut self, angle: f64) -> Result<PolyMesh, MeshError> {
        let g = self.glue_at(angle)?;
        self.angle = angle;
        self.now = g.old_face;
        self.reports = g.interfaces;
        Ok(g.mesh)
    }

    /// Velocity of the zone's rigid turn at point `x`, Ω × (x − origin).
    pub fn velocity(&self, x: V3) -> V3 {
        scale(cross(self.axis, sub(x, self.origin)), self.omega)
    }

    fn points_at(&self, angle: f64) -> Vec<V3> {
        let t = Rigid::rotation(self.axis, self.origin, angle);
        self.base.points().iter().zip(&self.turns).map(|(&p, &turns)| if turns { t.apply(p) } else { p }).collect()
    }

    fn glue_at(&self, angle: f64) -> Result<Glued, MeshError> {
        let mut m = self.base.clone();
        if angle != 0.0 {
            m.set_points(self.points_at(angle));
        }
        glue_about(&m, &self.interfaces, Some((self.origin, self.axis)))
    }

    /// Turn the zone on by Ω Δt within the current time step of `s` (after
    /// [`Simple::begin_step`], before its outer iterations).
    pub fn advance(&mut self, s: &mut Simple) -> Result<(), MeshError> {
        let dt = s.transient.as_ref().map(|t| t.dt).ok_or_else(|| err("the solver is not running in time: start a transient run first".into()))?;
        self.turn_to(s, self.angle + self.omega * dt)
    }

    /// Turn the zone to `angle` (rad, from the mesh as built) within the current time step of
    /// `s`, glue the interfaces again and hand the new mesh to `s` ([`Simple::replace_mesh`]).
    pub fn turn_to(&mut self, s: &mut Simple, angle: f64) -> Result<(), MeshError> {
        let t = self.turn(angle)?;
        s.replace_mesh(FvMesh::new(t.mesh), &t.from, &t.swept, Some(&t.wall));
        Ok(())
    }

    /// Turn the zone to `angle` (rad, from the mesh as built) and glue the interfaces again,
    /// without a solver: the new mesh and, for each of its faces, the face of the mesh before the
    /// turn it comes from, the volume it swept and the velocity of the zone's turn at it (zero on
    /// the faces that stay), for a solver's own `replace_mesh` (the free-surface solver's,
    /// [`crate::vof::inter::TwoPhase::replace_mesh`]).
    pub fn turn(&mut self, angle: f64) -> Result<Turn, MeshError> {
        let old = self.points_at(self.angle);
        let new = self.points_at(angle);
        let g = self.glue_at(angle)?;
        let nf = g.mesh.n_faces();
        // the face of the mesh as built that each new face comes from
        let mut base_of = vec![None; nf];
        for (b, f) in g.old_face.iter().enumerate() {
            if let Some(f) = f {
                base_of[*f] = Some(b);
            }
        }
        let from: Vec<Option<usize>> = base_of.iter().map(|b| b.and_then(|b| self.now[b])).collect();
        let swept: Vec<f64> = base_of
            .iter()
            .map(|b| match b {
                Some(b) if self.base.face(*b).iter().any(|&p| self.turns[p]) => {
                    let face = self.base.face(*b);
                    let o: Vec<fluidcraft_motion::Vec3> = face.iter().map(|&p| fluidcraft_motion::v3(old[p][0], old[p][1], old[p][2])).collect();
                    let n: Vec<fluidcraft_motion::Vec3> = face.iter().map(|&p| fluidcraft_motion::v3(new[p][0], new[p][1], new[p][2])).collect();
                    fluidcraft_motion::swept_volume(&o, &n)
                }
                _ => 0.0,
            })
            .collect();
        let fc = g.mesh.face_centres();
        let wall: Vec<V3> = (0..nf).map(|f| if base_of[f].is_some_and(|b| self.base.face(b).iter().any(|&p| self.turns[p])) { self.velocity(fc[f]) } else { [0.0; 3] }).collect();
        self.angle = angle;
        self.now = g.old_face;
        self.reports = g.interfaces;
        Ok(Turn { mesh: g.mesh, from, swept, wall })
    }
}

/// A zone turned by [`SlidingMesh::turn`]: the glued mesh and what each of its faces was.
#[derive(Clone, Debug)]
pub struct Turn {
    /// The mesh with the zone turned and the interfaces glued again.
    pub mesh: PolyMesh,
    /// For every face, the face of the mesh before the turn it comes from (`None`: a new piece of
    /// an interface).
    pub from: Vec<Option<usize>>,
    /// The volume every face swept in the turn (zero on the faces that stay and the new pieces).
    pub swept: Vec<f64>,
    /// The velocity of the zone's turn at the faces that turn with it (zero elsewhere).
    pub wall: Vec<V3>,
}
