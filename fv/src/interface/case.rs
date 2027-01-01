// SPDX-License-Identifier: AGPL-3.0-or-later
//! A case's rotating zone solved as a sliding mesh ("Rigid body motion" in STAR-CCM+, "Mesh
//! motion" / sliding mesh in Fluent): what [`crate::solver::FvSolver`] does with a zone whose
//! rotor motion is `sliding_mesh`.
//!
//! # Setting it up
//!
//! The zone's cells are the cells inside its interfaces, not the cells of its shape: the rotor
//! is meshed apart from the stator, bounded by a surface of revolution about the axis (a
//! cylinder in the gap between the blade tips and the stator, the discs that close it), and
//! joined to the stator by mesh interfaces ([`fluidcraft_case::periodic::MeshInterface`]).
//! [`join_region`] sorts the region's interfaces: one whose one side's cells lie mostly (by
//! volume) inside the zone's shape and whose other side's lie mostly outside it bounds the
//! zone and slides; the others are glued once, as [`crate::periodic::join_region`] does. The
//! zone's cells are then the cells connected to the sliding interfaces' rotor sides
//! ([`super::region_of`]), and [`SlidingMesh::new`] checks that they meet the rest only there.
//! An interface that is not a surface of revolution about the zone's axis cannot slide: the
//! run says so before it starts.
//!
//! # Walls and boundaries in the zone
//!
//! A wall that turns with the zone (wall motion *turns with zone*, or turning on its own at the
//! zone's rate about its axis with most of its area on the zone's cells) is a moving wall: on
//! the zone's cells, which carry it round, it moves at the whole Ω × r; any part of it outside
//! them slides along itself (the part of Ω × r along each face), as a wall that turns on its own
//! does. Every other boundary on the zone's cells (a wall at rest, an inlet, an outlet, a
//! symmetry plane) turns with the cells too, so it must be a surface of revolution about the
//! axis that slides along itself (a shroud, a casing, an end disc): one that is not would move
//! through the fluid, and the run stops with the fix. Walls keep their velocities as their faces
//! turn (they are set again after every turn).
//!
//! # Every time step
//!
//! After [`crate::simple::Simple::begin_step`], [`SlidingZone::advance`] turns the zone by
//! Ω Δt and glues its interfaces again ([`SlidingMesh::advance`]; momentum, turbulence,
//! heat and scalars are carried by the flow flux minus the mesh flux, the space conservation law
//! holds and the interfaces conserve what crosses them), then brings what hangs on the faces up
//! to date: the walls' velocities, the face viscosity of a non-Newtonian fluid, the wall
//! distance of the turbulence model (the distance to the walls where they are now; a laminar
//! run shows the distance at the start), and the mesh that scenes draw (the mesh as it came,
//! the rotor turned to where it stands now, [`crate::periodic::DisplayMesh`]). Forces, moments
//! and the rotor's torque are taken on the walls where they are, every step.
//!
//! # Time step
//!
//! [`SlidingZone::time_step`] turns the rotor by [`DEGREES_PER_STEP`] per time step, the middle
//! of the 0.5° to 2° per step that the ITTC's guidelines for self-propulsion computations ask of
//! a turning propeller (ITTC 2014). The case's automatic time step follows it
//! ([`fluidcraft_case::rotation::refresh_time_step`]); an LES or DES takes the smaller of it and
//! its Courant step. Time statistics start, when automatic, after
//! [`REVOLUTIONS_BEFORE_STATISTICS`] revolutions at the earliest (and after the usual two
//! flow-throughs), so the start-up has gone and the flow repeats from one revolution to the
//! next: FluidCraft's lower bound for a run started from a frozen rotor; started from rest,
//! laminar stirred tanks took about 15 (Re = 40) to 35 (Re = 1200) revolutions to become
//! periodic (Bakker et al. 1997). A run is periodic when what it watches (torque, a force, the
//! velocity at a point) changes by less than a few per cent from one period to the next (ANSYS
//! Fluent 12.0 User's Guide, 2009, section 11.2.3).
//!
//! # Restarts
//!
//! A checkpoint holds the zone's angle (`sliding.angle`) and the mesh motion's state; reading it
//! turns the zone to that angle first ([`SlidingMesh::place`]), so the face data fit, and the run
//! goes on bit for bit as if it had not stopped. A checkpoint without the angle is a start from
//! another run on the same cells (a steady frozen-rotor run of the same case, whose flow field
//! is the usual initial condition of a sliding mesh, ANSYS Fluent 12.0 Theory Guide, 2009,
//! section 2.3.1, and reaches the periodic state in fewer revolutions than a start from rest):
//! the zone starts at angle zero, the cell fields are read, the face fluxes are made from the
//! velocity and the time stepping starts afresh.
//!
//! # Not yet
//!
//! One sliding zone per region, not mixed with frozen-rotor zones, periodic pairs, overset meshes
//! or thermal radiation (each is refused with a fix). The rate is steady. Time statistics
//! average each cell where it is: in the zone that is the average as the rotor sees the flow.
//!
//! Sources: M. M. Rai, "A conservative treatment of zonal boundaries for Euler equation
//! calculations", Journal of Computational Physics 62(2), 472–503, 1986 (sliding zonal
//! boundaries that conserve). J. H. Ferziger, M. Perić and R. L. Street, Computational Methods
//! for Fluid Dynamics, 4th ed., Springer, 2020 (moving grids, the space conservation law,
//! sliding interfaces). I. Demirdžić and M. Perić, "Space conservation law in finite volume
//! calculations of fluid flow", International Journal for Numerical Methods in Fluids 8(9),
//! 1037–1050, 1988. ITTC, Recommended Procedures and Guidelines 7.5-03-03-01, "Practical
//! Guidelines for Ship Self-Propulsion CFD", revision 00, 2014 (the propeller advances 0.5° to
//! 2° per time step). A. Bakker, R. D. LaRoche, M.-H. Wang and R. V. Calabrese, "Sliding mesh
//! simulation of laminar flow in stirred reactors", Chemical Engineering Research and Design
//! (Transactions of the IChemE, Part A) 75(A1), 42–44, 1997 (revolutions to the periodic state).
//! ANSYS Fluent 12.0 Theory Guide, section 2.3.1, "The Multiple Reference Frame Model", and User's
//! Guide, section 11.2.3, "Solution Strategies for Sliding Meshes", ANSYS Inc., 2009.

// SolverError carries what the user sees and is built once per run, so its size does not matter
#![allow(clippy::result_large_err)]
use super::{region_of, SlidingMesh};
use crate::periodic::{DisplayMesh, RegionJoin};
use crate::simple::Simple;
use crate::turbulence::{wall_distance, WallState};
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::rotation::{spin_of, RotatingMode, Spin};
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Region, Time};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::zones::{PhysicsZone, ZoneModel};
use fluidcraft_case::NodePath;
use fluidcraft_mesh::coupled::Rigid;
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::interface::{flow_across, glue, InterfaceSpec};
use fluidcraft_mesh::{MeshError, PatchKind, PolyMesh};

/// Degrees the rotor turns in one automatic time step.
pub const DEGREES_PER_STEP: f64 = fluidcraft_case::rotation::SLIDING_DEGREES_PER_STEP;

/// Revolutions of the rotor before automatic time statistics start, at the earliest.
pub const REVOLUTIONS_BEFORE_STATISTICS: f64 = fluidcraft_case::rotation::SLIDING_SETTLING_REVOLUTIONS;

/// Largest share of the zone's motion that may go through a boundary on the zone's cells that
/// does not turn with it (as for the walls at rest in a frozen rotor's zone).
const SURFACE_OF_REVOLUTION: f64 = 0.1;

/// Largest share of the zone's motion that may go through its sliding interfaces: they must be
/// surfaces of revolution about the axis.
const INTERFACE_OF_REVOLUTION: f64 = 0.02;

/// What to do when a sliding zone has no interface around it.
pub const HOW_TO_INTERFACE: &str = "mesh the rotor's surroundings as a part of its own, bounded by a surface of revolution about the axis (a cylinder in the gap between the blade tips and the stator, closed by discs), and join it to the stator with a mesh interface (interface.add) that has the rotor part's outer surfaces on one side and the stator's matching surfaces on the other; or set the zone's rotor motion to frozen rotor";

/// Whether physics zone `z` is a rotating zone solved as a sliding mesh.
pub fn slides(z: &PhysicsZone) -> bool {
    matches!(&z.model, ZoneModel::Rotating(r) if r.mode == RotatingMode::SlidingMesh)
}

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

fn mesh_message(e: MeshError) -> String {
    match e {
        MeshError::Topology(s) => s,
        e => e.to_string(),
    }
}

/// The case boundary of mesh patch `patch` in region `reg` (by name, or by a surface it lists),
/// or the wall a part's surface is when no boundary takes it.
fn boundary_of(reg: &Region, patch: &str) -> Option<Boundary> {
    reg.boundaries
        .iter()
        .find(|b| b.name == patch || b.surfaces.iter().any(|s| s == patch))
        .cloned()
        .or_else(|| (!patch.starts_with("domain/")).then(|| Boundary::default_wall(patch)))
}

/// How much of the rotation `spin` over faces `faces` goes through them rather than along them:
/// √(Σ (v·n)² A / Σ |v|² A), 0 on a surface of revolution about the axis.
fn normal_share(mesh: &PolyMesh, faces: impl Iterator<Item = usize>, spin: &Spin) -> f64 {
    let (fc, sf) = (mesh.face_centres(), mesh.face_areas());
    let (mut normal, mut all) = (0.0, 0.0);
    for f in faces {
        let v = spin.velocity(fc[f]);
        let a = norm(sf[f]).max(1e-300);
        normal += dot(v, sf[f]).powi(2) / a;
        all += dot(v, v) * a;
    }
    if all > 0.0 {
        (normal / all).sqrt()
    } else {
        0.0
    }
}

/// Whether both sides of the interface `spec` follow a surface of revolution about the axis of `spin`: the cylinder, disc or cone
/// round a rotor that was meshed apart.
pub(crate) fn goes_round(mesh: &PolyMesh, spec: &InterfaceSpec, spin: &Spin) -> bool {
    [&spec.side_a, &spec.side_b].into_iter().all(|side| {
        let faces = side.iter().filter_map(|n| mesh.patch(n)).flat_map(|p| p.faces());
        normal_share(mesh, faces, spin) < INTERFACE_OF_REVOLUTION
    })
}

/// A rotating zone of a case that turns as a sliding mesh in a transient run (see the module
/// documentation).
pub struct SlidingZone {
    /// The zone's name.
    pub name: String,
    pub spin: Spin,
    /// The cells and their interfaces as they turn.
    pub mesh: SlidingMesh,
    /// Whether each cell is in the zone (the same cells in every mesh the zone turns through).
    inside: Vec<bool>,
    /// The wall patches that turn with the zone (moving walls).
    moving: Vec<String>,
    /// The walls whose velocities follow their faces: patch index, rotation, and whether the
    /// wall turns with the zone (the whole Ω × r on the zone's cells; elsewhere, and for a wall
    /// that turns on its own, the part along the face).
    walls: Vec<(usize, Spin, bool)>,
    /// The mesh as it came (interfaces open, the zone at angle zero), its points that turn with
    /// the zone, and for each of its faces the face of the sliding mesh's base it is.
    raw: PolyMesh,
    raw_turns: Vec<bool>,
    raw_faces: Vec<Option<usize>>,
    /// A checkpoint without the zone's angle is being read (a start from another run): its face
    /// data are made from its velocity.
    fresh: bool,
}

/// Join the periodic pairs and interfaces of region `reg` (physics `phys`, node `node`) into
/// `mesh` and set up its sliding zone, when it has one: the interfaces around the zone are glued
/// by [`SlidingMesh`] (and again every time step), the others once. A region without a sliding
/// zone goes to [`crate::periodic::join_region`] as it is. `overset`: the run has overset
/// meshes.
pub fn join_region(reg: &Region, phys: &Continuum, node: &str, mesh: PolyMesh, overset: bool) -> Result<(RegionJoin, Option<SlidingZone>), SolverError> {
    let sliding: Vec<&PhysicsZone> = reg.zones.iter().filter(|z| slides(z)).collect();
    let Some(z) = sliding.first().copied() else {
        return Ok((crate::periodic::join_region(reg, node, mesh)?, None));
    };
    let znode = format!("{node}/zones/{}", z.name);
    let fail = |message: String, hint: &str| err(message, &znode, hint);
    if let Some(p) = z.problem() {
        return Err(fail(p, "fix the zone's settings"));
    }
    // a sliding mesh slides along glued interfaces; a mixing plane averages the sliding out
    if let Some(i) = reg.interfaces.iter().find(|i| !i.is_glued()) {
        return Err(err(
            format!("interface {} is a mixing plane, and zone {} a sliding mesh, which slides along glued interfaces", i.name, z.name),
            &format!("{node}/interfaces/{}", i.name),
            "glue the interface for the sliding mesh, or set the zone's rotor motion to frozen rotor for a steady run with the mixing plane",
        ));
    }
    if phys.time != Time::Transient {
        return Err(fail(
            format!("zone {} is a sliding mesh, which turns the rotor's cells in time, and physics {} is steady", z.name, phys.name),
            "set the physics' time to transient, or the zone's rotor motion to frozen rotor for a steady run",
        ));
    }
    if let Some(other) = sliding.get(1) {
        return Err(fail(
            format!("region {} has more than one sliding zone ({} and {}): one per region for now", reg.name, z.name, other.name),
            "make all but one of them frozen rotors",
        ));
    }
    if let Some(f) = reg.zones.iter().find(|f| matches!(&f.model, ZoneModel::Rotating(r) if r.mode == RotatingMode::FrozenRotor)) {
        return Err(fail(
            format!("zone {} is a frozen rotor in the region of sliding zone {}: the two do not mix yet", f.name, z.name),
            "make both zones frozen rotors, or put the other rotor in a region of its own",
        ));
    }
    if !reg.periodic.is_empty() {
        return Err(fail(
            format!("region {} has periodic pairs, which do not work with a sliding mesh yet", reg.name),
            "mesh the whole circumference and remove the periodic pairs, or set the zone's rotor motion to frozen rotor",
        ));
    }
    if overset {
        return Err(fail("overset meshes do not work with a sliding mesh yet".into(), "set the zone's rotor motion to frozen rotor"));
    }
    if phys.energy.as_ref().is_some_and(|e| e.radiation.is_some()) {
        return Err(fail(
            format!("physics {} has thermal radiation, which does not work with a sliding mesh yet", phys.name),
            "switch the radiation off, or set the zone's rotor motion to frozen rotor",
        ));
    }
    let ZoneModel::Rotating(rot) = &z.model else { unreachable!("a sliding zone is a rotating zone") };
    let spin = rot.spin(&z.shape).ok_or_else(|| fail(format!("zone {} has no rotation axis", z.name), "give the zone an axis, or make it a cylinder"))?;
    if mesh.patches().iter().any(|p| p.kind == PatchKind::Empty) && spin.axis[2].abs() < 1.0 - 1e-9 {
        return Err(fail(
            format!("zone {} turns about an axis in the plane of a 2D mesh: in 2D the axis must point out of the plane (along z)", z.name),
            "set the axis to (0, 0, 1)",
        ));
    }
    let inode = format!("{node}/interfaces");
    for i in reg.interfaces.iter() {
        if let Some(e) = i.problem() {
            return Err(err(format!("interface {}: {e}", i.name), &format!("{inode}/{}", i.name), "fix the interface's settings"));
        }
    }
    // which interfaces lie around the zone: one side's cells mostly inside its shape, the
    // other's mostly outside
    let (cc, vol) = (mesh.cell_centres(), mesh.cell_volumes());
    let share = |i: &str, names: &[String]| -> Result<f64, SolverError> {
        let mut cells = vec![false; mesh.n_cells()];
        for n in names {
            if mesh.patch(n).is_none() {
                let have: Vec<&str> = mesh.patches().iter().map(|p| p.name.as_str()).collect();
                return Err(err(
                    format!("interface {i}: the mesh has no surface \"{n}\"; it has {}", have.join(", ")),
                    &format!("{inode}/{i}"),
                    "pick the interface's surfaces from the mesh's",
                ));
            }
            for c in region_of(&mesh, n) {
                cells[c] = true;
            }
        }
        let (mut inside, mut all) = (0.0, 0.0);
        for c in (0..cells.len()).filter(|&c| cells[c]) {
            all += vol[c];
            if z.shape.contains(cc[c]) {
                inside += vol[c];
            }
        }
        Ok(if all > 0.0 { inside / all } else { 0.0 })
    };
    let (mut slide, mut fixed, mut rotor_sides) = (vec![], vec![], vec![]);
    for i in reg.interfaces.iter() {
        let spec = InterfaceSpec { name: i.name.clone(), side_a: i.side_a.clone(), side_b: i.side_b.clone() };
        let (a, b) = (share(&i.name, &i.side_a)?, share(&i.name, &i.side_b)?);
        let rotor = match (a >= 0.5, b >= 0.5) {
            (true, false) => &i.side_a,
            (false, true) => &i.side_b,
            _ => {
                fixed.push(spec);
                continue;
            }
        };
        // the rotor's side must be a surface of revolution about the axis to slide along it
        let faces = rotor.iter().filter_map(|n| mesh.patch(n)).flat_map(|p| p.faces());
        let off = normal_share(&mesh, faces, &spin);
        if off > INTERFACE_OF_REVOLUTION {
            return Err(err(
                format!("interface {} lies around sliding zone {} but is not a surface of revolution about the zone's axis ({:.0} % of the rotor's motion goes through it): the zone cannot slide along it", i.name, z.name, 100.0 * off),
                &format!("{inode}/{}", i.name),
                "mesh the interface as a cylinder, disc or cone about the axis, or check the zone's axis and its origin",
            ));
        }
        rotor_sides.extend(rotor.iter().cloned());
        slide.push(spec);
    }
    if slide.is_empty() {
        let what = if reg.interfaces.is_empty() {
            format!("region {} has no mesh interface", reg.name)
        } else {
            format!("none of region {}'s interfaces has one side mostly inside the zone's shape and the other mostly outside", reg.name)
        };
        return Err(fail(format!("zone {} is a sliding mesh, which slides along interfaces between the rotor's cells and the rest, and {what}", z.name), HOW_TO_INTERFACE));
    }
    // the interfaces that stay are glued once
    let (base, raw_faces): (PolyMesh, Vec<Option<usize>>) = match fixed.is_empty() {
        true => (mesh.clone(), (0..mesh.n_faces()).map(Some).collect()),
        false => {
            let g = glue(&mesh, &fixed).map_err(|e| {
                let msg = mesh_message(e);
                let name = fixed.iter().map(|s| s.name.as_str()).filter(|n| msg.starts_with(&format!("interface {n}:"))).max_by_key(|n| n.len());
                let at = name.map_or(inode.clone(), |n| format!("{inode}/{n}"));
                err(msg, &at, "the two sides must touch and cover each other: check that they lie on the same surface, and that each side names all of its surfaces")
            })?;
            (g.mesh, g.old_face)
        }
    };
    let mut inside = vec![false; base.n_cells()];
    for n in &rotor_sides {
        for c in region_of(&base, n) {
            inside[c] = true;
        }
    }
    let cells: Vec<usize> = (0..base.n_cells()).filter(|&c| inside[c]).collect();
    let (sliding_mesh, glued) = SlidingMesh::new(base, &cells, spin.origin, spin.axis, spin.omega, slide).map_err(|e| {
        let msg = mesh_message(e);
        let hint = if msg.starts_with("interface ") {
            "the two sides of a sliding interface must touch and cover each other on a surface of revolution about the zone's axis: check the interface's surfaces and the zone's axis"
        } else {
            HOW_TO_INTERFACE
        };
        fail(format!("zone {}: {msg}", z.name), hint)
    })?;
    // the boundaries on the zone's cells
    let rotor = crate::mrf::SlidingRotor { name: &z.name, spin, inside: &inside };
    let (own, ni) = (glued.owner(), glued.n_internal_faces());
    let (mut moving, mut walls) = (vec![], vec![]);
    for (k, p) in glued.patches().iter().enumerate() {
        if p.kind == PatchKind::Empty {
            continue;
        }
        let Some(b) = boundary_of(reg, &p.name) else {
            continue;
        };
        let on_zone: Vec<usize> = p.faces().filter(|&f| f >= ni && inside[own[f]]).collect();
        let turns = rotor.turns(&glued, reg, k);
        if turns {
            moving.push(p.name.clone());
        }
        if let (Some(m), BoundaryKind::Wall { slip: false }) = (&b.motion, &b.kind) {
            if let Ok(s) = spin_of(m, reg) {
                if turns || !on_zone.is_empty() {
                    walls.push((k, if turns { spin } else { s }, turns));
                }
            }
        }
        if turns || on_zone.is_empty() {
            continue;
        }
        let off = normal_share(&glued, on_zone.iter().copied(), &spin);
        if off > SURFACE_OF_REVOLUTION {
            let (what, hint) = match b.kind {
                BoundaryKind::Wall { slip: false } => {
                    ("wall", "if it is part of the rotor, set its wall motion to turn with the zone; if it stands still, mesh it outside the zone's interfaces")
                }
                _ => ("boundary", "mesh it outside the zone's interfaces, or make it a surface of revolution about the axis"),
            };
            return Err(err(
                format!(
                    "{what} {} lies on the cells of sliding zone {}, which turn, but does not turn with the zone and is not a surface of revolution about its axis ({:.0} % of the zone's motion goes through it): it would move through the fluid",
                    b.name,
                    z.name,
                    100.0 * off
                ),
                &format!("{node}/boundaries/{}", b.name),
                hint,
            ));
        }
    }
    // what scenes draw: the mesh as it came, the zone turned with the rotor
    let mut raw_turns = vec![false; mesh.n_points()];
    for &c in &cells {
        for &f in mesh.cell_faces(c) {
            for &q in mesh.face(f) {
                raw_turns[q] = true;
            }
        }
    }
    let zone = SlidingZone { name: z.name.clone(), spin, mesh: sliding_mesh, inside, moving, walls, raw: mesh, raw_turns, raw_faces, fresh: false };
    let display = zone.display(&glued);
    let interfaces = zone.mesh.reports().to_vec();
    Ok((RegionJoin { mesh: glued, pairs: vec![], interfaces, display: Some(display) }, Some(zone)))
}

impl SlidingZone {
    /// Whether mesh patch `patch` is a wall that turns with the zone (a moving wall).
    pub fn moves(&self, patch: &str) -> bool {
        self.moving.iter().any(|m| m == patch)
    }

    /// Whether each cell is in the zone.
    pub fn inside(&self) -> &[bool] {
        &self.inside
    }

    /// The walls whose velocities follow their faces as the zone turns: patch index, rotation,
    /// and whether the wall turns with the zone (the whole Ω × r on the zone's cells; elsewhere,
    /// and for a wall that turns on its own, the part along the face). For solvers other than
    /// [`Simple`] (the free-surface solver, [`crate::vof::sliding`]).
    pub fn turning_walls(&self) -> &[(usize, Spin, bool)] {
        &self.walls
    }

    /// The zone as a rotor for [`crate::mrf::Rotation::build_with`].
    pub fn rotor(&self) -> crate::mrf::SlidingRotor<'_> {
        crate::mrf::SlidingRotor { name: &self.name, spin: self.spin, inside: &self.inside }
    }

    /// The time step that turns the rotor by [`DEGREES_PER_STEP`], s (None for a rotor at rest).
    pub fn time_step(&self) -> Option<f64> {
        let w = self.spin.omega.abs();
        (w > 0.0 && w.is_finite()).then(|| DEGREES_PER_STEP.to_radians() / w)
    }

    /// The largest time step of the run: the smaller of `other` (an LES's Courant step) and
    /// [`SlidingZone::time_step`].
    pub fn max_dt(&self, other: Option<f64>) -> Option<f64> {
        match (other, self.time_step()) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        }
    }

    /// The start of the time statistics: `start` when the case gives one
    /// (`sr.statistics_start()`), else at least [`REVOLUTIONS_BEFORE_STATISTICS`] revolutions.
    pub fn statistics_start(&self, sr: &fluidcraft_case::scale_resolving::ScaleResolving, start: f64) -> f64 {
        let w = self.spin.omega.abs();
        match sr.statistics_start() {
            Some(_) => start,
            None if w > 0.0 => start.max(REVOLUTIONS_BEFORE_STATISTICS * std::f64::consts::TAU / w),
            None => start,
        }
    }

    /// Angle the rotor has turned since the start, rad.
    pub fn angle(&self) -> f64 {
        self.mesh.angle()
    }

    /// The mesh as it came with the zone turned to where it stands now, for scenes; `solver` is
    /// the solver's mesh now.
    pub fn display(&self, solver: &PolyMesh) -> DisplayMesh {
        let mut m = self.raw.clone();
        let angle = self.mesh.angle();
        if angle != 0.0 {
            let t = Rigid::rotation(self.mesh.axis, self.mesh.origin, angle);
            m.set_points(self.raw.points().iter().zip(&self.raw_turns).map(|(&p, &turns)| if turns { t.apply(p) } else { p }).collect());
        }
        let now = self.mesh.faces_now();
        let faces: Vec<Option<usize>> = self.raw_faces.iter().map(|f| f.and_then(|b| now[b])).collect();
        DisplayMesh::new(m, &faces, solver)
    }

    /// Turn the zone on by Ω Δt within the time step `flow` has begun, and bring what hangs on
    /// the faces up to date (see the module documentation). `display` is the mesh scenes draw
    /// and `distance` the wall distance the solver shows.
    pub fn advance(&mut self, flow: &mut Simple, display: &mut Option<DisplayMesh>, distance: &mut Vec<f64>) -> Result<(), SolverError> {
        self.mesh.advance(flow).map_err(|e| {
            err(
                format!("sliding zone {}: {}", self.name, mesh_message(e)),
                "solvers/solver",
                "the interfaces must stay surfaces of revolution about the zone's axis that cover each other at every angle: check the zone's axis and the interfaces' surfaces",
            )
        })?;
        self.moved(flow, display, distance);
        Ok(())
    }

    /// After the zone has turned: the walls' velocities, the face viscosity of a non-Newtonian
    /// fluid, the turbulence model's wall distance and the mesh scenes draw.
    fn moved(&self, flow: &mut Simple, display: &mut Option<DisplayMesh>, distance: &mut Vec<f64>) {
        self.set_wall_velocities(flow);
        if let Some(v) = flow.laminar_viscosity.as_mut() {
            let (ni, nf) = (flow.m.n_internal(), flow.m.mesh.n_faces());
            let old = std::mem::take(&mut v.nu_face);
            let mut faces = crate::ops::interpolate(&flow.m, &v.nu);
            if old.len() >= nf - ni {
                faces[ni..].copy_from_slice(&old[old.len() - (nf - ni)..]);
            }
            v.nu_face = faces;
        }
        if let Some(t) = flow.turbulence.as_mut() {
            t.y = wall_distance(&flow.m, &t.wall.patches);
            distance.clone_from(&t.y);
        }
        *display = Some(self.display(&flow.m.mesh));
    }

    /// The velocities of the walls whose faces turn (and of all faces of the walls that turn
    /// with the zone, which [`Simple::begin_step`] stops): Ω × r on the zone's cells for a wall
    /// that turns with it, the part of its rotation along the face elsewhere.
    fn set_wall_velocities(&self, flow: &mut Simple) {
        let m = &flow.m.mesh;
        let (fc, sf, own, ni) = (m.face_centres(), m.face_areas(), m.owner(), m.n_internal_faces());
        for &(k, spin, with_zone) in &self.walls {
            for f in m.patches()[k].faces() {
                let a = norm(sf[f]);
                let n = sf[f].map(|s| s / a.max(1e-300));
                let v = spin.velocity(fc[f]);
                let vn = dot(v, n);
                let v: V3 = if with_zone && self.inside[own[f]] { v } else { [0, 1, 2].map(|i| v[i] - vn * n[i]) };
                for (i, c) in flow.u.iter_mut().enumerate() {
                    c.boundary[f - ni] = v[i];
                }
            }
        }
    }

    /// Write the zone's angle and the mesh motion's state.
    pub fn save(&self, flow: &Simple, w: &mut Writer) {
        w.f64("sliding.angle", self.mesh.angle());
        flow.save_motion(w);
    }

    /// Before the solver reads checkpoint `r`: turn the zone to the angle it was written at, so
    /// that the face data in it fit the mesh. A checkpoint without the angle (a start from
    /// another run on the same cells, such as a steady frozen-rotor run) starts the zone at
    /// angle zero, and its face data are read but made again from the velocity
    /// ([`SlidingZone::after_load`]).
    pub fn before_load(&mut self, flow: &mut Simple, r: &Reader) -> Result<(), CheckpointError> {
        self.fresh = !r.has("sliding.angle");
        let angle = if self.fresh { 0.0 } else { r.f64("sliding.angle")? };
        let mesh = self.mesh.place(angle).map_err(|e| CheckpointError::Mismatch(format!("sliding zone {}: {}", self.name, mesh_message(e))))?;
        flow.restore_mesh(FvMesh::new(mesh));
        // the face data are read into vectors of their own length (the mesh's now; another
        // run's, which are then replaced, for a start from it)
        if r.has("flux") {
            flow.flux = vec![0.0; r.f64s("flux")?.len()];
        }
        if let (Some(v), true) = (flow.laminar_viscosity.as_mut(), r.has("viscosity.faces")) {
            v.nu_face = vec![0.0; r.f64s("viscosity.faces")?.len()];
        }
        Ok(())
    }

    /// After the solver has read checkpoint `r` (and before it rebuilds its wall state): the
    /// mesh motion's state, or for a start from another run the face fluxes from the velocity and
    /// a fresh start of the time stepping; then the walls, the wall distance and the display, as
    /// after a turn.
    pub fn after_load(&mut self, flow: &mut Simple, r: &Reader, display: &mut Option<DisplayMesh>, distance: &mut Vec<f64>) -> Result<(), CheckpointError> {
        let nf = flow.m.mesh.n_faces();
        if self.fresh {
            flow.motion = None;
            for c in flow.u.iter_mut().chain([&mut flow.p]) {
                c.old = None;
                c.old_old = None;
            }
            for s in flow.scalars.iter_mut() {
                s.field.old = None;
                s.field.old_old = None;
            }
            if let Some(t) = flow.turbulence.as_mut() {
                t.drop_old();
            }
            if let Some(t) = flow.transient.as_mut() {
                t.flux_old = None;
                t.flux_old_old = None;
            }
            flow.flux_from_velocity();
            if let Some(v) = flow.laminar_viscosity.as_mut() {
                v.nu_face = crate::ops::interpolate(&flow.m, &v.nu);
            }
            self.fresh = false;
        } else {
            flow.load_motion(r)?;
            let viscosity = flow.laminar_viscosity.as_ref().map_or(nf, |v| v.nu_face.len());
            if flow.flux.len() != nf || viscosity != nf {
                return Err(CheckpointError::Mismatch(format!("sliding zone {}: the checkpoint's face data are for another mesh", self.name)));
            }
        }
        if let Some(t) = flow.turbulence.as_mut() {
            let law = t.wall.law.clone();
            t.wall = WallState::new(&flow.m, t.wall.patches.clone(), t.wall.treatment, flow.settings.nu);
            t.wall.law = law;
        }
        self.moved(flow, display, distance);
        Ok(())
    }

    /// The zone in plain words for the run's summary: how far it turned, at how many degrees per
    /// time step, and its interfaces as glued now (pieces, cover, the flow across).
    pub fn report_lines(&self, flow: &Simple) -> Vec<String> {
        let deg = self.mesh.angle().to_degrees();
        let per_step = flow.transient.as_ref().map(|t| (self.spin.omega * t.dt).to_degrees().abs());
        let mut v = vec![format!(
            "sliding zone {}: turned {:.1}° ({:.2} revolutions){}",
            self.name,
            deg,
            deg / 360.0,
            per_step.map_or(String::new(), |d| format!(", {d:.3}° per time step"))
        )];
        for r in self.mesh.reports() {
            v.push(format!(
                "sliding interface {}: {} pieces, every face covered to {:.2} % or better, {:.4e} m³/s across",
                r.name,
                r.pieces,
                100.0 * r.min_cover,
                flow_across(r, &flow.flux)
            ));
        }
        v
    }
}
