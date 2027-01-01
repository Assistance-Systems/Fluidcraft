// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotating frames ("moving reference frame", MRF, "frozen rotor") and rotating walls.
//!
//! # The equations
//!
//! In a frame that turns at the constant angular velocity Ω about an axis through `o`, with
//! r = x − o, the velocity relative to the frame w = u − Ω × r (u the absolute velocity) obeys
//! (Batchelor 1967; Greenspan 1968, ch. 1)
//!
//! ```text
//! ∂w/∂t + (w·∇)w + 2Ω × w + Ω × (Ω × r) = −∇p/ρ + ν∇²w,      ∇·w = 0.
//! ```
//!
//! Writing it for the absolute velocity, with w = u − Ω × r, (w·∇)(Ω × r) = Ω × w,
//! ∇²(Ω × r) = 0 and Ω × r steady in the turning frame, the Coriolis and centrifugal terms
//! combine into one:
//!
//! ```text
//! ∂u/∂t + (w·∇)u + Ω × u = −∇p/ρ + ν∇²u,      ∇·u = ∇·w = 0,
//! ```
//!
//! (the same follows from (du/dt)_inertial = (du/dt)_rotating + Ω × u for the absolute velocity
//! of a fluid particle). Because ∇·w = 0, (w·∇)u = ∇·(w ⊗ u): in a rotating zone the absolute
//! velocity, the turbulence and the scalars are carried by the flux relative to the frame,
//! F − (Ω × r)·S, and the momentum equation gets the force −Ω × u per unit mass. Outside the
//! zones Ω = 0 and the equations are the usual ones, so the absolute velocity is continuous
//! across the zone's surface without any change of frame: the reason for solving for the
//! absolute velocity (the formulation of Luo, Issa and Gosman 1994 is in relative terms with a
//! transformation at the interface). Continuity is the same in both frames (∇·(Ω × r) = 0),
//! so the pressure equation keeps the absolute flux.
//!
//! In the code, [`RotatingZone`] is a [`MomentumSource`]: the force −Ω × u and the frame's flux
//! through the faces ([`MomentumSource::frame_flux`]), which [`crate::simple::Simple`]
//! subtracts from the flux that carries momentum, turbulence and scalars.
//!
//! The force couples the velocity components, so it is explicit, from the velocities u* at the
//! start of the outer iteration, with a shift that cancels at convergence: f = −Ω × u* +
//! s (u* − u). With s = 0 an error of a cell grows by Ω/A per outer iteration (A the cell's
//! own convection and diffusion coefficient per unit volume), which diverges on coarse cells
//! and in fluid turning with the frame; s = Ω²/A makes the factor Ω/√(A² + Ω²) < 1
//! ([`RotatingZone::add`]).
//!
//! The force is also balanced against the pressure ([`MomentumSource::balanced_force`]): in a
//! solid-body rotation its centrifugal part Ω²r holds up the pressure rise ½ρΩ²r². The solver
//! carries it to the face fluxes with the pressure's own coefficient, and the pressure at the
//! walls rises along it. Through H/a instead, the product of 1/a (which changes next to walls)
//! and a force that changes linearly gave a false flux, and a false swirl of 20 % of the tip
//! speed in a closed rotating box on 12 × 12 cells; with it the error is 1 % there and falls
//! with the mesh (the cell pressure gradient next to a wall is first order).
//!
//! # Which faces carry the frame's flux
//!
//! The frame's flux is (Ω × r_f)·S_f on the faces between two cells of the zone, and on the
//! boundary faces of the walls that turn with the zone (blades, hub). Those walls move at
//! Ω × r, so the absolute flux through them is (Ω × r)·S and the relative flux is zero, as on
//! a wall at rest in its own frame. The faces of the zone's surface (one cell in the zone, the
//! other outside) keep the absolute flux: the cell outside needs it, and a flux that differs
//! between the two sides of a face would not conserve momentum. Other boundary faces (walls at
//! rest, inlets, outlets, symmetry planes) keep the absolute flux too.
//!
//! On a surface of revolution about the axis (Ω × r)·S vanishes, so leaving it out there
//! changes nothing; the zone's surface should be one (the advisor checks the zone's shape).
//! On a mesh whose faces only approximate it, stair-stepped across a Cartesian mesh, the
//! frame's flux on the left-out faces is not zero, and the relative flux of the cells along the
//! zone's surface would not be divergence free: a source in every transported quantity. So the
//! frame's flux is projected once, when the zone is built: it is corrected by a potential,
//! F = (Ω × r)·S − G_f (φ_N − φ_P) on the faces inside the zone, where φ solves the discrete
//! Laplace problem Σ_f G_f (φ_N − φ_P) = Σ_f F_f over each cell of the zone, with no
//! correction through the zone's surface or the walls. The corrected frame flux is then
//! divergence free in every cell (to the linear solver's tolerance) and zero through the
//! zone's surface, so a uniform field stays uniform. Where the surface is a surface of
//! revolution φ is zero; on a stair-stepped one the correction stays in the cells along it
//! (it alternates in sign with the steps). G_f = |S_f|/|d_f| (any positive weights give a
//! divergence-free flux; these give the smallest change in the least-squares sense).
//!
//! # Rotating walls
//!
//! A wall that turns with a zone moves at Ω × (x_f − o) on each face. A wall that turns on its
//! own (a shaft, a rotating cylinder or disk, no zone) takes the part of Ω × (x_f − o) along
//! its face: a surface of revolution slides along itself, and its faces, which only
//! approximate it, then pass no flow. A wall that is not a surface of revolution would move
//! through the fluid; a fixed mesh cannot follow that without a rotating zone around it, and
//! the run says so ([`Rotation::warnings`]).
//!
//! # Reports
//!
//! [`Rotation::loads`]: the torque of the fluid on each rotor's walls about its axis (N·m,
//! right-handed), the shaft power that turns it against that torque, P = −T ω (W, positive
//! when the rotor drives the fluid), and the moment coefficient C_M = 2|T|/(ρ ω² R⁵) with R the
//! largest radius of its walls and T the torque on all of them, the coefficient of enclosed
//! rotating disks (Daily and Nece 1960); for a disk that is both faces (some references quote
//! it per face, half as large).
//!
//! The shear stress on a wall that turns is μ ∂(u − Ω × r)/∂n: a rigid rotation has no strain,
//! and the velocity relative to the wall's own rigid motion vanishes on the wall, so its
//! normal derivative is the whole traction. The difference of the cell's velocity with the
//! face's own, which serves walls at rest or sliding straight, misses μ u_θ/r on a rotating
//! cylinder (3/8 of the torque of the circular Couette flow in `tests/rotating.rs`);
//! [`Rotation::build`] gives [`Simple::wall_spin`] the walls' rotation so that the forces,
//! moments and wall shear stress of every report take it into account.
//!
//! Sources: G. K. Batchelor (1967), An Introduction to Fluid Dynamics, Cambridge University
//! Press (the equation of motion relative to rotating axes). S. V. Patankar (1980),
//! Numerical Heat Transfer and Fluid Flow, Hemisphere (ch. 4, source-term linearisation).
//! M. M. Francois et al. (2006), A balanced-force algorithm for continuous and sharp
//! interfacial surface tension models within a volume tracking framework, J. Comput. Phys.
//! 213, 141–173 (a force and the pressure gradient discretised alike). H. P. Greenspan (1968),
//! The Theory of Rotating Fluids, Cambridge University Press (ch. 1). J. Y. Luo, R. I. Issa and
//! A. D. Gosman (1994), Prediction of impeller-induced flows in mixing vessels using multiple
//! frames of reference, IChemE Symposium Series 136, 549–556. J. W. Daily and R. E. Nece
//! (1960), Chamber dimension effects on induced flow and frictional resistance of enclosed
//! rotating disks, ASME J. Basic Eng. 82, 217–230.
#![allow(clippy::needless_range_loop)]

use crate::simple::Simple;
use crate::solve::{self, Arith, Controls};
use crate::sources::{cells_in, MomentumSource, SourceContext};
use crate::{FvMesh, LduMatrix, PatchKind, V3};
use fluidcraft_case::rotation::{spin_of, RotatingMode, Spin, WallMotion};
use fluidcraft_case::setup::{Boundary, BoundaryKind, Region, ZoneShape};
use fluidcraft_case::zones::{PhysicsZone, Rotating, ZoneModel};
use fluidcraft_mesh::geom::{cross, dot, norm};

/// What went wrong building a rotating zone or wall: the message, the boundary at fault (None:
/// the zone itself) and what to do.
#[derive(Clone, Debug, PartialEq)]
pub struct Problem {
    pub message: String,
    pub boundary: Option<String>,
    pub hint: String,
}

/// One frozen-rotor zone: the force −Ω × u on its cells and the frame's flux through its faces
/// (see the module documentation).
pub struct RotatingZone {
    name: String,
    spin: Spin,
    cells: Vec<usize>,
    inside: Vec<bool>,
    flux: Vec<f64>,
    /// The diagonal shift s = Ω²/A of each cell of `cells` (see [`RotatingZone::prepare`]).
    shift: Vec<f64>,
    /// The largest net flux of the frame out of a cell after the projection, over the mean
    /// |frame flux| of a face of the zone: zero up to the linear solver's tolerance, unless a
    /// part of the zone is closed by a boundary that is not a surface of revolution and does
    /// not turn with it.
    pub defect: f64,
}

impl RotatingZone {
    /// A zone named `name` turning with `spin` over `cells`; `turning` marks the boundary faces
    /// (index face − internal faces) of the walls that turn with it.
    pub fn new(m: &FvMesh, name: &str, spin: Spin, cells: Vec<usize>, turning: &[bool]) -> RotatingZone {
        let mut inside = vec![false; m.n_cells()];
        for &c in &cells {
            inside[c] = true;
        }
        let (flux, defect) = frame_flux(m, &spin, &inside, turning);
        let shift = vec![0.0; cells.len()];
        RotatingZone { name: name.to_string(), spin, cells, inside, flux, shift, defect }
    }

    pub fn spin(&self) -> Spin {
        self.spin
    }

    pub fn cells(&self) -> &[usize] {
        &self.cells
    }

    /// The frame's flux through every face (projected, positive out of the owner).
    pub fn flux(&self) -> &[f64] {
        &self.flux
    }
}

impl MomentumSource for RotatingZone {
    fn name(&self) -> &str {
        &self.name
    }

    /// The stabilising shift of each cell: s = Ω²/A, with A the cell's convection (relative
    /// flux) and laminar diffusion coefficient per unit volume (see [`RotatingZone::add`]).
    fn prepare(&mut self, ctx: &SourceContext) {
        let m = ctx.mesh;
        let (sf, vol, ni) = (m.mesh.face_areas(), m.mesh.cell_volumes(), m.n_internal());
        let (omega, patches) = (self.spin.omega, m.mesh.patches());
        for (k, &c) in self.cells.iter().enumerate() {
            let mut a = 0.0;
            for &f in m.mesh.cell_faces(c) {
                if f >= ni && patches[m.face_patch[f - ni]].kind == PatchKind::Empty {
                    continue;
                }
                a += ctx.nu * norm(sf[f]) / norm(m.delta[f]).max(1e-300) + 0.5 * (ctx.flux[f] - self.flux[f]).abs();
            }
            let a = (a / vol[c]).max(1e-9 * omega.abs()).max(1e-300);
            self.shift[k] = omega * omega / a;
        }
    }

    /// −Ω × u, explicit (it couples the components; it does no work, being normal to u), with
    /// a shift that vanishes once the outer iterations converge: f = −Ω × u* + s (u* − u), u*
    /// the velocity at the start of the outer iteration. Without it the explicit force makes
    /// the outer iterations diverge wherever Ω exceeds the cell's own coefficient A (coarse
    /// cells, fluid turning with the frame): the error of a cell then grows by
    /// |s − iΩ|/(A + s) per iteration, above 1 for s = 0, and s = Ω²/A gives the smallest
    /// factor, Ω/√(A² + Ω²) < 1 (the negative-slope source linearisation of Patankar 1980,
    /// ch. 4, applied to a source that does not depend on its own component).
    fn add(&self, ctx: &SourceContext, i: usize, su: &mut [f64], sp: &mut [f64]) {
        let w = self.spin.vector();
        for (k, &c) in self.cells.iter().enumerate() {
            let u = [ctx.u[0].cells[c], ctx.u[1].cells[c], ctx.u[2].cells[c]];
            let s = self.shift[k];
            su[c] += s * u[i] - cross(w, u)[i];
            sp[c] += s;
        }
    }

    fn frame_flux(&self, _mesh: &FvMesh) -> Option<Vec<f64>> {
        Some(self.flux.clone())
    }

    /// −Ω × u in the zone's cells and on the boundary faces next to them (with the walls'
    /// velocities): in a solid-body rotation it is the centripetal pressure gradient's
    /// counterpart Ω² r, and the pressure at a wall that turns with the frame rises outwards as
    /// ρ Ω² r·n.
    fn balanced_force(&self, ctx: &SourceContext, cell: &mut [V3], boundary: &mut [V3]) -> bool {
        let w = self.spin.vector();
        for &c in &self.cells {
            let f = cross(w, [ctx.u[0].cells[c], ctx.u[1].cells[c], ctx.u[2].cells[c]]);
            (0..3).for_each(|i| cell[c][i] -= f[i]);
        }
        let (own, ni) = (ctx.mesh.mesh.owner(), ctx.mesh.n_internal());
        for (b, out) in boundary.iter_mut().enumerate() {
            if self.inside[own[ni + b]] {
                let f = cross(w, [ctx.u[0].boundary[b], ctx.u[1].boundary[b], ctx.u[2].boundary[b]]);
                (0..3).for_each(|i| out[i] -= f[i]);
            }
        }
        true
    }

    /// The swirl ratio of the zone: the fluid's angular momentum about the axis over that of
    /// a solid-body rotation with the frame (1: the fluid turns with the rotor, 0: at rest).
    fn report(&self, ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        let (cc, vol) = (ctx.mesh.mesh.cell_centres(), ctx.mesh.mesh.cell_volumes());
        let s = &self.spin;
        let (mut l, mut solid) = (0.0, 0.0);
        for &c in &self.cells {
            let r = [cc[c][0] - s.origin[0], cc[c][1] - s.origin[1], cc[c][2] - s.origin[2]];
            let u = [ctx.u[0].cells[c], ctx.u[1].cells[c], ctx.u[2].cells[c]];
            l += vol[c] * dot(cross(r, u), s.axis);
            let rr = s.radius(cc[c]);
            solid += vol[c] * s.omega * rr * rr;
        }
        if solid == 0.0 {
            return vec![];
        }
        vec![("swirl ratio (angular momentum of the fluid over a solid-body rotation with the frame)".into(), l / solid, "")]
    }
}

/// The frame's flux of `spin` through every face of `m` (positive out of the owner), projected
/// so that it is divergence free in every cell and zero through the surface of the cells marked
/// `inside` (see the module documentation). `turning` marks the boundary faces (face − internal
/// faces) of walls that turn with the frame: they keep their flux (Ω × r)·S. Also returns the
/// remaining defect (see [`RotatingZone::defect`]).
pub fn frame_flux(m: &FvMesh, spin: &Spin, inside: &[bool], turning: &[bool]) -> (Vec<f64>, f64) {
    let mesh = &m.mesh;
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    let (fc, sf) = (mesh.face_centres(), mesh.face_areas());
    let (n, ni, nf) = (m.n_cells(), m.n_internal(), mesh.n_faces());
    let within = |f: usize| f < ni && inside[own[f]] && inside[nb[f]];
    let mut flux = vec![0.0; nf];
    for f in 0..nf {
        let counts = if f < ni { within(f) } else { inside[own[f]] && turning.get(f - ni).copied().unwrap_or(false) };
        if counts {
            flux[f] = dot(spin.velocity(fc[f]), sf[f]);
        }
    }
    let div = |flux: &[f64]| {
        let mut d = vec![0.0; n];
        for f in 0..nf {
            d[own[f]] += flux[f];
            if f < ni {
                d[nb[f]] -= flux[f];
            }
        }
        d
    };
    let raw = div(&flux);
    let count = (0..nf).filter(|&f| flux[f] != 0.0).count().max(1);
    let scale = flux.iter().map(|f| f.abs()).sum::<f64>() / count as f64;
    if scale == 0.0 {
        return (flux, 0.0);
    }

    // the zone's connected parts (through the faces inside it), each with its own potential
    let mut parent: Vec<usize> = (0..n).collect();
    fn root(p: &mut [usize], mut c: usize) -> usize {
        while p[c] != c {
            p[c] = p[p[c]];
            c = p[c];
        }
        c
    }
    for f in (0..ni).filter(|&f| within(f)) {
        let (a, b) = (root(&mut parent, own[f]), root(&mut parent, nb[f]));
        if a != b {
            parent[a.max(b)] = a.min(b);
        }
    }
    // a part closed by a boundary that does not turn with the frame (and is no surface of
    // revolution) has a net flux the potential cannot remove: spread it evenly over the part
    let mut total = vec![0.0; n];
    let mut cells = vec![0usize; n];
    for c in (0..n).filter(|&c| inside[c]) {
        let r = root(&mut parent, c);
        total[r] += raw[c];
        cells[r] += 1;
    }
    let mut a = LduMatrix::zeros(m);
    for f in (0..ni).filter(|&f| within(f)) {
        let g = norm(sf[f]) / norm(m.delta[f]).max(1e-300);
        a.upper[f] = -g;
        a.lower[f] = -g;
        a.diag[own[f]] += g;
        a.diag[nb[f]] += g;
    }
    let mut pinned = vec![false; n];
    for c in 0..n {
        if !inside[c] || a.diag[c] == 0.0 {
            a.diag[c] = 1.0;
            continue;
        }
        let r = root(&mut parent, c);
        a.source[c] = -(raw[c] - total[r] / cells[r] as f64);
        // the level of φ is free in each part: hold its first cell (exact, as the right-hand
        // side sums to zero over the part)
        if !pinned[r] {
            pinned[r] = true;
            a.diag[c] *= 2.0;
        }
    }
    let mut phi = vec![0.0; n];
    let ctl = Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 5000 };
    solve::with_arith(Arith::Double, || solve::pcg(&a, m, &mut phi, &ctl));
    for f in (0..ni).filter(|&f| within(f)) {
        flux[f] += a.upper[f] * (phi[nb[f]] - phi[own[f]]);
    }
    let left = div(&flux);
    let defect = (0..n).filter(|&c| inside[c]).map(|c| left[c].abs()).fold(0.0, f64::max) / scale;
    (flux, defect)
}

/// How fast the frame's `flux` ([`frame_flux`]) goes round the axis in each of `cells`, over how fast the frame does: 1 in cells of plane
/// faces, but for those along a zone's surface that the mesh follows in steps. There the corrected flux goes past the corners, and the
/// frame's force has to go by it ([`crate::vof::rotation`]).
pub(crate) fn rates(m: &FvMesh, spin: &Spin, cells: &[usize], flux: &[f64]) -> Vec<f64> {
    let (cc, fc, sf) = (m.mesh.cell_centres(), m.mesh.face_centres(), m.mesh.face_areas());
    // the mean velocity in a cell, times its volume, of what goes through its faces and makes up for itself: the sum of flux times the way to the face. Of `flux`, and of the
    // frame's own
    let mut mean = vec![[[0.0; 3]; 2]; m.n_cells()];
    for f in 0..m.mesh.n_faces() {
        let through = [flux[f], dot(spin.velocity(fc[f]), sf[f])];
        let sides = [Some((m.mesh.owner()[f], 1.0)), m.mesh.neighbour().get(f).map(|c| (*c, -1.0))];
        for (c, out) in sides.into_iter().flatten() {
            let at = m.mesh.face_centre_seen_by(f, c);
            for (mean, through) in mean[c].iter_mut().zip(through) {
                (0..3).for_each(|i| mean[i] += out * through * (at[i] - cc[c][i]));
            }
        }
    }
    let rate = |c: &usize| {
        let [corrected, own] = mean[*c];
        let square = dot(own, own);
        if square > 0.0 {
            dot(corrected, own) / square
        } else {
            1.0
        }
    };
    cells.iter().map(rate).collect()
}

/// The case boundary of mesh patch `patch` in region `reg`, as the solver binds them (by name,
/// or by a surface it lists).
fn boundary_of<'a>(reg: &'a Region, patch: &str) -> Option<&'a Boundary> {
    reg.boundaries.iter().find(|b| b.name == patch || b.surfaces.iter().any(|s| s == patch))
}

/// The share of the area of patch `k` whose face centres lie inside `shape`.
fn share_inside(m: &FvMesh, k: usize, shape: &ZoneShape) -> f64 {
    let (fc, sf) = (m.mesh.face_centres(), m.mesh.face_areas());
    let (mut inside, mut all) = (0.0, 0.0);
    for f in m.mesh.patches()[k].faces() {
        let a = norm(sf[f]);
        all += a;
        if shape.contains(fc[f]) {
            inside += a;
        }
    }
    if all > 0.0 {
        inside / all
    } else {
        0.0
    }
}

/// How much of the frame's motion Ω × r over patch `k` goes through the patch rather than
/// along it: √(Σ (v·n)² A / Σ |v|² A), 0 on a surface of revolution about the axis.
fn normal_share(m: &FvMesh, k: usize, spin: &Spin) -> f64 {
    let (fc, sf) = (m.mesh.face_centres(), m.mesh.face_areas());
    let (mut normal, mut all) = (0.0, 0.0);
    for f in m.mesh.patches()[k].faces() {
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

/// Whether wall patch `k` turns with zone `z` (rotation `spin`): its boundary moves with the
/// zone, or turns on its own at the zone's rate about the zone's axis and lies mostly inside it.
fn turns_with_zone(m: &FvMesh, reg: &Region, z: &PhysicsZone, spin: &Spin, k: usize) -> bool {
    let p = &m.mesh.patches()[k];
    if p.kind == PatchKind::Empty {
        return false;
    }
    let Some(b) = boundary_of(reg, &p.name) else { return false };
    if !matches!(b.kind, BoundaryKind::Wall { slip: false }) {
        return false;
    }
    match &b.motion {
        Some(WallMotion::WithZone { zone }) => *zone == z.name,
        Some(own @ WallMotion::Rotating { .. }) => spin_of(own, reg).is_ok_and(|s| s.same_as(spin, 1e-6)) && share_inside(m, k, &z.shape) > 0.5,
        Some(WallMotion::Slides { .. }) | None => false,
    }
}

/// The frozen-rotor source of rotating zone `z` (model `r`) of region `reg` over `cells`, with
/// the walls that turn with it. A sliding-mesh zone, a zone without an axis, or a 2D mesh with
/// an axis in its plane is a problem.
pub fn zone_source(m: &FvMesh, reg: &Region, z: &PhysicsZone, r: &Rotating, cells: Vec<usize>) -> Result<RotatingZone, Problem> {
    let problem = |message: String, hint: &str| Problem { message, boundary: None, hint: hint.into() };
    if r.mode == RotatingMode::SlidingMesh {
        return Err(problem(
            format!(
                "zone {} is a sliding mesh, whose cells turn instead of carrying a frame's force: it is set up with its interfaces (crate::interface::case), not as a frame",
                z.name
            ),
            "build the solver from the case, which sets the sliding mesh up, or set the zone's rotor motion to frozen rotor",
        ));
    }
    let spin = r.spin(&z.shape).ok_or_else(|| problem(format!("zone {} has no rotation axis", z.name), "give the zone an axis, or make it a cylinder"))?;
    let flat = m.mesh.patches().iter().any(|p| p.kind == PatchKind::Empty);
    if flat && spin.axis[2].abs() < 1.0 - 1e-9 {
        return Err(problem(
            format!("zone {} turns about an axis in the plane of a 2D mesh: in 2D the axis must point out of the plane (along z)", z.name),
            "set the axis to (0, 0, 1)",
        ));
    }
    let ni = m.n_internal();
    let mut turning = vec![false; m.mesh.n_faces() - ni];
    for k in 0..m.mesh.patches().len() {
        if turns_with_zone(m, reg, z, &spin, k) {
            for f in m.mesh.patches()[k].faces() {
                turning[f - ni] = true;
            }
        }
    }
    Ok(RotatingZone::new(m, &z.name, spin, cells, &turning))
}

/// The part of `v` along a face with area vector `s`: `v` minus its normal part.
pub fn tangential(v: V3, s: V3) -> V3 {
    let a2 = dot(s, s).max(1e-300);
    let k = dot(v, s) / a2;
    [0, 1, 2].map(|i| v[i] - k * s[i])
}

/// A frozen-rotor zone's frame, for the relative velocity.
#[derive(Clone, Debug)]
pub struct Frame {
    pub name: String,
    pub spin: Spin,
    pub cells: Vec<usize>,
}

/// Something that turns and takes a torque: a rotating zone's walls, or a wall that turns on
/// its own.
#[derive(Clone, Debug)]
pub struct Rotor {
    /// The zone's name, or the boundary's for a wall that turns on its own.
    pub name: String,
    /// It is a rotating zone (its walls turn with it).
    pub zone: bool,
    pub spin: Spin,
    /// Its wall patches.
    pub patches: Vec<String>,
    /// The largest distance of its walls' face centres from the axis, m.
    pub radius: f64,
}

/// The torque and power of a [`Rotor`].
#[derive(Clone, Debug, PartialEq)]
pub struct RotorLoad {
    pub name: String,
    pub zone: bool,
    pub rpm: f64,
    /// Torque of the fluid on the rotor's walls about its axis (right-handed), N·m.
    pub torque: f64,
    /// Shaft power that keeps the rotor turning against that torque, −T ω, W (positive: the
    /// rotor drives the fluid).
    pub power: f64,
    /// 2|T|/(ρ ω² R⁵); NaN for a rotor at rest.
    pub coefficient: f64,
    /// R, m.
    pub radius: f64,
}

/// A rotating zone solved as a sliding mesh ([`crate::interface::case`]), for
/// [`Rotation::build_with`]: its cells turn with it, so the walls that turn with it move at the
/// whole Ω × r on the faces of its cells.
#[derive(Clone, Copy, Debug)]
pub struct SlidingRotor<'a> {
    pub name: &'a str,
    pub spin: Spin,
    /// Whether each cell is in the zone.
    pub inside: &'a [bool],
}

impl SlidingRotor<'_> {
    /// Whether wall patch `k` of `mesh` turns with the zone: it turns with it by name, or turns on
    /// its own at the zone's rate about the zone's axis with most of its area on the zone's
    /// cells.
    pub fn turns(&self, mesh: &fluidcraft_mesh::PolyMesh, reg: &Region, k: usize) -> bool {
        let p = &mesh.patches()[k];
        if p.kind == PatchKind::Empty {
            return false;
        }
        let Some(b) = boundary_of(reg, &p.name) else { return false };
        if !matches!(b.kind, BoundaryKind::Wall { slip: false }) {
            return false;
        }
        match &b.motion {
            Some(WallMotion::WithZone { zone }) => zone == self.name,
            Some(own @ WallMotion::Rotating { .. }) => spin_of(own, reg).is_ok_and(|s| s.same_as(&self.spin, 1e-6)) && self.area_share(mesh, k) > 0.5,
            Some(WallMotion::Slides { .. }) | None => false,
        }
    }

    /// The share of the area of patch `k` on the zone's cells.
    pub fn area_share(&self, mesh: &fluidcraft_mesh::PolyMesh, k: usize) -> f64 {
        let (sf, own) = (mesh.face_areas(), mesh.owner());
        let (mut inside, mut all) = (0.0, 0.0);
        for f in mesh.patches()[k].faces() {
            let a = norm(sf[f]);
            all += a;
            if self.inside[own[f]] {
                inside += a;
            }
        }
        if all > 0.0 {
            inside / all
        } else {
            0.0
        }
    }
}

/// The rotating walls and frames of a run.
#[derive(Clone, Debug, Default)]
pub struct Rotation {
    pub rotors: Vec<Rotor>,
    pub frames: Vec<Frame>,
    /// Things in the set-up that are likely wrong but do not stop the run.
    pub warnings: Vec<String>,
}

impl Rotation {
    /// Give the turning walls of region `reg` their velocities (per face) and collect the
    /// rotors and the frozen-rotor frames. Call it once the flow is built, before it starts.
    pub fn build(flow: &mut Simple, reg: &Region) -> Result<Rotation, Problem> {
        Self::build_with(flow, reg, None)
    }

    /// [`Rotation::build`] for a region whose zone `sliding` is solved as a sliding mesh: the
    /// walls that turn with it move at Ω × r on the faces of its cells, which turn with it, and
    /// slide along themselves elsewhere; it is a rotor, and a frame of the relative velocity.
    pub fn build_with(flow: &mut Simple, reg: &Region, sliding: Option<&SlidingRotor>) -> Result<Rotation, Problem> {
        let (rot, velocities) = Self::plan(&flow.m, reg, sliding)?;
        let m = &flow.m;
        let ni = m.n_internal();
        // the walls' velocities, and the absolute flux through them, from the first iteration on
        for (f, v) in velocities {
            for (i, c) in flow.u.iter_mut().enumerate() {
                c.boundary[f - ni] = v[i];
            }
            flow.flux[f] = dot(v, flow.m.mesh.face_areas()[f]);
        }
        // their rigid rotation, for the shear stress on them
        let m = &flow.m;
        let mut spin = vec![[0.0; 3]; m.mesh.n_faces() - ni];
        for r in &rot.rotors {
            for p in m.mesh.patches().iter().filter(|p| r.patches.contains(&p.name)) {
                for f in p.faces() {
                    spin[f - ni] = r.spin.vector();
                }
            }
        }
        flow.wall_spin = (!rot.rotors.is_empty()).then_some(spin);
        Ok(rot)
    }

    /// What [`Rotation::build_with`] finds on mesh `m`, for any solver: the rotors, the
    /// frozen-rotor frames and the warnings, and the velocity of every face of a wall that turns
    /// (face, velocity), which the solver gives its walls.
    pub fn plan(m: &FvMesh, reg: &Region, sliding: Option<&SlidingRotor>) -> Result<(Rotation, Vec<(usize, V3)>), Problem> {
        let mut rot = Rotation::default();
        let frozen: Vec<(&PhysicsZone, Spin)> = reg
            .zones
            .iter()
            .filter_map(|z| match &z.model {
                ZoneModel::Rotating(r) if r.mode == RotatingMode::FrozenRotor => r.spin(&z.shape).map(|s| (z, s)),
                _ => None,
            })
            .collect();
        for (z, spin) in &frozen {
            rot.frames.push(Frame { name: z.name.clone(), spin: *spin, cells: cells_in(m, &z.shape) });
        }
        if let Some(s) = sliding {
            rot.frames.push(Frame { name: s.name.to_string(), spin: s.spin, cells: (0..m.n_cells()).filter(|&c| s.inside[c]).collect() });
        }
        let (fc, sf) = (m.mesh.face_centres(), m.mesh.face_areas());
        let mut velocities: Vec<(usize, V3)> = vec![];
        for (k, p) in m.mesh.patches().iter().enumerate() {
            if p.kind == PatchKind::Empty {
                continue;
            }
            let Some(b) = boundary_of(reg, &p.name) else { continue };
            let wall = matches!(b.kind, BoundaryKind::Wall { slip: false });
            let Some(motion) = &b.motion else {
                // a wall at rest in a rotating zone is right only as a surface of revolution
                // about the axis (a casing, a shaft at rest)
                for (z, spin) in frozen.iter().filter(|(z, _)| wall && share_inside(m, k, &z.shape) > 0.5) {
                    let share = normal_share(m, k, spin);
                    if share > 0.1 {
                        rot.warnings.push(format!(
                            "wall {} lies inside rotating zone {} but stands still, and is not a surface of revolution about the zone's axis ({:.0} % of the frame's motion is through it): if it is part of the rotor, set its wall motion to turn with the zone",
                            b.name,
                            z.name,
                            100.0 * share
                        ));
                    }
                }
                continue;
            };
            let fail = |message: String, hint: &str| Problem { message, boundary: Some(b.name.clone()), hint: hint.into() };
            if !wall {
                return Err(fail(format!("boundary {} {}, but only no-slip walls turn", b.name, motion.describe()), "remove its wall motion, or make it a no-slip wall"));
            }
            if let WallMotion::Slides { velocity } = motion {
                // a belt, a lid, a moving ground: the velocity's part along each face, no rotor
                // and no torque. The wall treatment reads the velocity relative to it (u minus
                // the wall's), so it needs nothing more.
                if let Some(p) = motion.problem() {
                    return Err(fail(format!("boundary {}: {p}", b.name), "fix its wall motion"));
                }
                for f in p.faces() {
                    velocities.push((f, tangential(*velocity, sf[f])));
                }
                continue;
            }
            let spin = spin_of(motion, reg).map_err(|e| fail(format!("boundary {}: {e}", b.name), "fix its wall motion"))?;
            // a wall that turns with a frozen-rotor zone moves at the whole Ω × r (the frame
            // carries the normal part); on its own it slides along itself
            let zone = frozen.iter().find(|(z, s)| turns_with_zone(m, reg, z, s, k)).map(|(z, _)| *z);
            // (a zone solved as a sliding mesh: its walls' faces on its cells turn with them)
            let slides = sliding.filter(|s| zone.is_none() && s.turns(&m.mesh, reg, k));
            if let (Some(WallMotion::WithZone { zone: name }), None, None) = (&b.motion, zone, slides) {
                return Err(fail(
                    format!("boundary {} turns with zone {name}, which is a sliding mesh, and the solver was set up without its sliding interface", b.name),
                    "build the solver from the case, which sets the sliding mesh up, or set the zone's rotor motion to frozen rotor",
                ));
            }
            let (mut normal, mut speed, mut radius, mut outside, mut area) = (0.0, 0.0, 0.0_f64, 0.0, 0.0);
            for f in p.faces() {
                let a = norm(sf[f]);
                let n = sf[f].map(|s| s / a.max(1e-300));
                let v = spin.velocity(fc[f]);
                let vn = dot(v, n);
                normal += vn * vn * a;
                speed += dot(v, v) * a;
                radius = radius.max(spin.radius(fc[f]));
                area += a;
                match zone {
                    Some(z) => {
                        velocities.push((f, v));
                        if !z.shape.contains(fc[f]) {
                            outside += a;
                        }
                    }
                    None if slides.is_some_and(|s| s.inside[m.mesh.owner()[f]]) => velocities.push((f, v)),
                    None => {
                        if slides.is_some() {
                            outside += a;
                        }
                        velocities.push((f, [0, 1, 2].map(|i| v[i] - vn * n[i])))
                    }
                }
            }
            let share = if speed > 0.0 { (normal / speed).sqrt() } else { 0.0 };
            match zone {
                // a wall that turns with a sliding zone and reaches out of its cells: only the
                // part on them turns with the mesh
                None if slides.is_some() => {
                    if outside > 0.01 * area && share > 0.1 {
                        rot.warnings.push(format!(
                            "{:.0} % of wall {} lies outside the cells of sliding zone {}, which it turns with, and it is not a surface of revolution about the axis: that part only slides along itself; make the zone (the cells inside its interfaces) enclose the whole rotor",
                            100.0 * outside / area,
                            p.name,
                            slides.map_or("", |s| s.name)
                        ));
                    }
                }
                None if share > 0.1 => rot.warnings.push(format!(
                    "wall {} turns on its own but is not a surface of revolution about its axis (its faces move through the fluid at {:.0} % of their speed): only the part of the motion along the wall is kept; put a rotating zone around it and let the wall turn with the zone",
                    p.name,
                    100.0 * share
                )),
                // a surface of revolution about the axis (a shaft, a hub) slides along itself on
                // both sides of the zone's surface; a blade cut by it moves through the stator's fluid
                Some(z) if outside > 0.01 * area && share > 0.1 => rot.warnings.push(format!(
                    "{:.0} % of wall {} lies outside rotating zone {}, which it turns with: the zone's surface cuts through the rotor; make the zone enclose the whole rotor",
                    100.0 * outside / area,
                    p.name,
                    z.name
                )),
                _ => {}
            }
            let name = zone.map_or(b.name.clone(), |z| z.name.clone());
            let name = slides.map_or(name, |s| s.name.to_string());
            let in_zone = zone.is_some() || slides.is_some();
            match rot.rotors.iter_mut().find(|r| r.name == name && r.zone == in_zone) {
                Some(r) => {
                    r.patches.push(p.name.clone());
                    r.radius = r.radius.max(radius);
                }
                None => rot.rotors.push(Rotor { name, zone: in_zone, spin, patches: vec![p.name.clone()], radius }),
            }
        }
        Ok((rot, velocities))
    }

    /// Torque, power and moment coefficient of every rotor, from the latest iteration (density
    /// `rho`, kg/m³).
    pub fn loads(&self, flow: &Simple, rho: f64) -> Vec<RotorLoad> {
        self.rotors
            .iter()
            .map(|r| {
                let names: Vec<&str> = r.patches.iter().map(String::as_str).collect();
                let s = &r.spin;
                let mut torque = 0.0;
                for (x, f) in flow.face_forces(&names) {
                    let arm = [x[0] - s.origin[0], x[1] - s.origin[1], x[2] - s.origin[2]];
                    torque += rho * dot(cross(arm, f), s.axis);
                }
                let coefficient = if s.omega != 0.0 && r.radius > 0.0 { 2.0 * torque.abs() / (rho * s.omega * s.omega * r.radius.powi(5)) } else { f64::NAN };
                RotorLoad { name: r.name.clone(), zone: r.zone, rpm: s.rpm(), torque, power: -torque * s.omega, coefficient, radius: r.radius }
            })
            .collect()
    }

    /// The rotors' loads in plain words, one line each.
    pub fn summary(&self, flow: &Simple, rho: f64) -> Vec<String> {
        self.loads(flow, rho)
            .into_iter()
            .map(|l| {
                let what = if l.zone { format!("rotating zone {}", l.name) } else { format!("wall {}", l.name) };
                let cm = if l.coefficient.is_finite() {
                    format!(", moment coefficient 2|T|/(ρω²R⁵) = {} with R = {} m (the largest radius of its walls)", sig(l.coefficient), sig(l.radius))
                } else {
                    String::new()
                };
                format!("{what} at {} rpm: torque of the fluid about the axis {} N·m, shaft power {} W{cm}", sig(l.rpm), sig(l.torque), sig(l.power))
            })
            .collect()
    }

    /// The velocity relative to the frozen-rotor frames, u − Ω × r in their cells and u
    /// elsewhere, three components per cell; None without frames.
    pub fn relative_velocity(&self, flow: &Simple) -> Option<Vec<f64>> {
        if self.frames.is_empty() {
            return None;
        }
        let n = flow.m.n_cells();
        let cc = flow.m.mesh.cell_centres();
        let mut v: Vec<f64> = (0..n).flat_map(|c| [0, 1, 2].map(|i| flow.u[i].cells[c])).collect();
        for fr in &self.frames {
            for &c in &fr.cells {
                let w = fr.spin.velocity(cc[c]);
                for i in 0..3 {
                    v[3 * c + i] -= w[i];
                }
            }
        }
        Some(v)
    }
}

/// `x` to four significant digits.
fn sig(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    let mag = x.abs().log10().floor() as i32;
    if !(-3..6).contains(&mag) {
        return format!("{x:.3e}");
    }
    let dec = (3 - mag).max(0) as usize;
    format!("{x:.dec$}")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ops;
    use crate::simple::{FlowBc, Settings};
    use fluidcraft_mesh::block::BlockMesh;

    fn spin_z(rpm: f64) -> Spin {
        Spin::from_rpm(rpm, [0.5, 0.5, 0.0], [0.0, 0.0, 1.0]).unwrap()
    }

    #[test]
    fn the_frame_force_is_minus_omega_cross_u() {
        let m = FvMesh::new(BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]).build().unwrap());
        let spin = Spin::from_rpm(60.0, [0.0; 3], [1.0, 2.0, 2.0]).unwrap();
        let z = RotatingZone::new(&m, "Rotor", spin, vec![0, 3], &[]);
        let mut u = [0, 1, 2].map(|i| crate::field::ScalarField::uniform(&m, ["Ux", "Uy", "Uz"][i], 0.0, crate::Bc::Fixed));
        let vel = [0.3, -1.2, 2.0];
        for (i, c) in u.iter_mut().enumerate() {
            c.cells.iter_mut().for_each(|x| *x = vel[i]);
        }
        let flux = vec![0.0; m.mesh.n_faces()];
        let ctx = SourceContext { mesh: &m, u: &u, flux: &flux, nu: 1e-3, time: None };
        let mut z = z;
        z.prepare(&ctx);
        let w = spin.vector();
        let expect = [w[1] * vel[2] - w[2] * vel[1], w[2] * vel[0] - w[0] * vel[2], w[0] * vel[1] - w[1] * vel[0]];
        for i in 0..3 {
            let (mut su, mut sp) = (vec![0.0; 8], vec![0.0; 8]);
            z.add(&ctx, i, &mut su, &mut sp);
            for c in 0..8 {
                // f = su − sp u: the stabilising shift cancels at the velocity it was built from
                let want = if c == 0 || c == 3 { -expect[i] } else { 0.0 };
                let f = su[c] - sp[c] * vel[i];
                assert!((f - want).abs() < 1e-9, "component {i}, cell {c}: {f} vs {want}");
                assert!(sp[c] >= 0.0 && (sp[c] > 0.0) == (c == 0 || c == 3));
            }
        }
        // the shift is Ω²/A, A = Σ ν|S|/|d| / V (no flow): a corner cell of side ½ has three
        // faces to its neighbours (|d| = ½) and three walls (|d| = ¼)
        let a = 1e-3 * (3.0 * 0.25 / 0.5 + 3.0 * 0.25 / 0.25) / 0.125;
        assert!((z.shift[0] - spin.omega * spin.omega / a).abs() < 1e-9 * z.shift[0]);
        // it does no work: (−Ω × u)·u = 0
        assert!(dot(expect, vel).abs() < 1e-12);
    }

    /// A cube of `n`³ cells over the unit cube with a cylinder zone about z through its middle.
    fn cube(n: usize) -> (FvMesh, Vec<bool>) {
        let m = FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3]).build().unwrap());
        let shape = ZoneShape::Cylinder { centre: [0.5, 0.5, 0.5], axis: [0.0, 0.0, 1.0], radius: 0.35, length: 0.6 };
        let mut inside = vec![false; m.n_cells()];
        for c in cells_in(&m, &shape) {
            inside[c] = true;
        }
        (m, inside)
    }

    #[test]
    fn the_frame_flux_is_divergence_free_per_cell_and_zero_through_the_zones_surface() {
        // a stair-stepped cylinder in a Cartesian mesh: (Ω × r)·S on its surface faces is not
        // zero, the projected flux must be
        let (m, inside) = cube(10);
        let spin = spin_z(600.0);
        let (flux, defect) = frame_flux(&m, &spin, &inside, &[]);
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        let div = ops::divergence(&m, &flux);
        let scale = 0.35 * spin.omega * 0.01; // Ω R h²: a face's frame flux
        for c in 0..m.n_cells() {
            assert!(div[c].abs() < 1e-9 * scale, "cell {c}: {}", div[c]);
        }
        assert!(defect < 1e-9, "{defect}");
        for f in 0..m.mesh.n_faces() {
            let through_surface = f >= ni || inside[own[f]] != inside[nb[f]];
            if through_surface || !inside[own[f]] {
                assert_eq!(flux[f], 0.0, "face {f}");
            }
        }
        // inside, away from the surface, it is the frame's own flux (Ω × r)·S
        let (fc, sf) = (m.mesh.face_centres(), m.mesh.face_areas());
        let mut exact = 0;
        for f in 0..ni {
            let r = spin.radius(fc[f]);
            if inside[own[f]] && inside[nb[f]] && r < 0.15 && (fc[f][2] - 0.5).abs() < 0.15 {
                let want = dot(spin.velocity(fc[f]), sf[f]);
                assert!((flux[f] - want).abs() < 0.02 * scale, "face {f} at r = {r}: {} vs {want}", flux[f]);
                exact += 1;
            }
        }
        assert!(exact > 10);
        // the raw flux, unprojected, is not divergence free in the cells along the surface
        let raw: Vec<f64> = (0..m.mesh.n_faces()).map(|f| if f < ni && inside[own[f]] && inside[nb[f]] { dot(spin.velocity(fc[f]), sf[f]) } else { 0.0 }).collect();
        let worst = ops::divergence(&m, &raw).iter().fold(0.0_f64, |a, d| a.max(d.abs()));
        assert!(worst > 0.1 * scale, "{worst}");
    }

    #[test]
    fn a_zone_filling_the_domain_needs_no_correction() {
        // all cells turn and so do all walls: (Ω × r)·S as it is, divergence free on its own
        let m = FvMesh::new(BlockMesh::new([6, 6, 6], [0.0; 3], [1.0; 3]).build().unwrap());
        let spin = spin_z(100.0);
        let inside = vec![true; m.n_cells()];
        let turning = vec![true; m.mesh.n_faces() - m.n_internal()];
        let (flux, defect) = frame_flux(&m, &spin, &inside, &turning);
        let (fc, sf) = (m.mesh.face_centres(), m.mesh.face_areas());
        for f in 0..m.mesh.n_faces() {
            let want = dot(spin.velocity(fc[f]), sf[f]);
            assert!((flux[f] - want).abs() < 1e-12, "face {f}");
        }
        assert!(defect < 1e-9, "{defect}");
    }

    /// A 2D box of `n` × `n` cells around the origin, all sides walls `"walls"`.
    fn box_2d(n: usize) -> Simple {
        box_2d_with(n, |x| x)
    }

    /// [`box_2d`] with its points moved to `place` of where they were.
    fn box_2d_with(n: usize, place: impl Fn(V3) -> V3) -> Simple {
        let mesh = BlockMesh::new_2d(n, n, [-1.0, -1.0], [1.0, 1.0], 0.1)
            .side(0, "walls", PatchKind::Wall)
            .side(1, "walls", PatchKind::Wall)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "walls", PatchKind::Wall)
            .build()
            .unwrap();
        let mut m = FvMesh::new(mesh);
        let points = m.mesh.points().iter().map(|&x| place(x)).collect();
        m.set_points(points);
        Simple::new(m, &[("walls", FlowBc::Wall([0.0; 3]))], Settings { nu: 0.05, ..Default::default() }).unwrap()
    }

    #[test]
    fn a_frame_in_fluid_at_rest_makes_no_swirl() {
        // the absolute-velocity form: fluid at rest stays at rest under a rotating frame
        // (in relative terms it is a solid-body rotation backwards)
        let mut s = box_2d(16);
        let spin = Spin::from_rpm(60.0, [0.0; 3], [0.0, 0.0, 1.0]).unwrap();
        let shape = ZoneShape::Cylinder { centre: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 0.6, length: 1.0 };
        let cells = cells_in(&s.m, &shape);
        assert!(cells.len() > 50);
        let z = RotatingZone::new(&s.m, "Rotor", spin, cells, &[]);
        assert!(z.defect < 1e-9, "{}", z.defect);
        s.add_momentum_source(Box::new(z));
        for _ in 0..30 {
            s.iterate();
        }
        for i in 0..2 {
            let worst = s.u[i].cells.iter().fold(0.0_f64, |a, v| a.max(v.abs()));
            assert!(worst < 1e-10, "u{i}: {worst}");
        }
    }

    /// A closed 2D box of `n` × `n` cells whose walls turn with a zone that fills it, run to
    /// convergence: the largest error of the velocity over the tip speed, and the pressure
    /// rise from the cell nearest the axis to a corner cell over ½ Ω² (r₁² − r₀²).
    fn solid_body(n: usize) -> (f64, f64) {
        solid_body_in(box_2d(n))
    }

    /// [`solid_body`] in the box `s`.
    fn solid_body_in(mut s: Simple) -> (f64, f64) {
        let reg: Region = serde_json::from_value(serde_json::json!({
            "name": "Box", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [{"name": "walls", "surfaces": [], "type": "wall", "motion": {"type": "with_zone", "zone": "Rotor"}}],
            "zones": [{"name": "Rotor", "shape": {"type": "box", "min": [-2, -2, -1], "max": [2, 2, 1]},
                       "model": {"type": "rotating", "rpm": 30.0, "origin": [0, 0, 0], "axis": [0, 0, 1]}}]
        }))
        .unwrap();
        let z = reg.zones.by_name("Rotor").unwrap();
        let ZoneModel::Rotating(r) = &z.model else { unreachable!() };
        let spin = r.spin(&z.shape).unwrap();
        let cells = cells_in(&s.m, &z.shape);
        assert_eq!(cells.len(), s.m.n_cells());
        let src = zone_source(&s.m, &reg, z, r, cells).unwrap();
        assert!(src.defect < 1e-9, "{}", src.defect);
        s.add_momentum_source(Box::new(src));
        let rot = Rotation::build(&mut s, &reg).unwrap();
        assert_eq!(rot.rotors.len(), 1);
        assert!(rot.rotors[0].zone && rot.warnings.is_empty(), "{:?}", rot.warnings);
        s.settings.alpha_u = 0.7;
        if !s.m.lopsided.is_empty() {
            // as the program starts a steady run
            s.settings.fresh_boundary = true;
            s.set_velocity(|_| [0.0; 3]);
            s.potential_start();
        }
        for _ in 0..200 {
            s.iterate();
        }
        let cc = s.m.mesh.cell_centres();
        let rel = rot.relative_velocity(&s).unwrap();
        let mut worst = 0.0_f64;
        for c in 0..s.m.n_cells() {
            let want = spin.velocity(cc[c]);
            for i in 0..2 {
                worst = worst.max((s.u[i].cells[c] - want[i]).abs());
                assert!((rel[3 * c + i] - (s.u[i].cells[c] - want[i])).abs() < 1e-12);
            }
        }
        let r2 = |c: usize| cc[c][0].powi(2) + cc[c][1].powi(2);
        let (centre, corner) = ((0..s.m.n_cells()).min_by(|&a, &b| r2(a).total_cmp(&r2(b))).unwrap(), (0..s.m.n_cells()).max_by(|&a, &b| r2(a).total_cmp(&r2(b))).unwrap());
        let rise = (s.p.cells[corner] - s.p.cells[centre]) / (0.5 * spin.omega * spin.omega * (r2(corner) - r2(centre)));
        (worst / (spin.omega * 1.0), rise)
    }

    /// A channel of height 1 whose top wall slides: Couette flow, the profile u = U y.
    fn couette_channel(top: serde_json::Value) -> (Simple, Rotation) {
        let u_top = 2.0;
        let mesh = BlockMesh::new_2d(6, 10, [0.0, 0.0], [3.0, 1.0], 0.1)
            .side(0, "left", PatchKind::Patch)
            .side(1, "right", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Wall)
            .side(3, "top", PatchKind::Wall)
            .build()
            .unwrap();
        let bcs = [("left", FlowBc::inlet(move |x| [u_top * x[1], 0.0, 0.0])), ("right", FlowBc::Outlet(0.0)), ("bottom", FlowBc::Wall([0.0; 3])), ("top", FlowBc::Wall([0.0; 3]))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, ..Default::default() }).unwrap();
        let reg: Region = serde_json::from_value(serde_json::json!({
            "name": "Channel", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [{"name": "top", "surfaces": [], "type": "wall", "motion": top}, {"name": "bottom", "surfaces": [], "type": "wall"}]
        }))
        .unwrap();
        let rot = Rotation::build(&mut s, &reg).unwrap();
        (s, rot)
    }

    #[test]
    fn a_sliding_wall_drags_the_fluid_into_the_linear_couette_profile() {
        // the velocity asked for has a part through the wall (0.7 along Y): it is dropped
        let (mut s, rot) = couette_channel(serde_json::json!({"type": "slides", "velocity": [2.0, 0.7, 0.0]}));
        assert!(rot.rotors.is_empty() && rot.warnings.is_empty(), "a sliding wall is no rotor: {:?}", rot.warnings);
        let ni = s.m.n_internal();
        for f in s.m.mesh.patch("top").unwrap().faces() {
            let got = [s.u[0].boundary[f - ni], s.u[1].boundary[f - ni], s.flux[f]];
            assert!((got[0] - 2.0).abs() < 1e-12 && got[1].abs() < 1e-12 && got[2].abs() < 1e-12, "{got:?}");
        }
        for f in s.m.mesh.patch("bottom").unwrap().faces() {
            assert_eq!(s.u[0].boundary[f - ni], 0.0);
        }
        s.settings.alpha_u = 0.7;
        for _ in 0..300 {
            s.iterate();
        }
        let cc = s.m.mesh.cell_centres();
        let worst = (0..s.m.n_cells()).map(|c| (s.u[0].cells[c] - 2.0 * cc[c][1]).abs().max(s.u[1].cells[c].abs())).fold(0.0_f64, f64::max);
        assert!(worst < 0.05, "largest deviation {worst} from u = U y (U = 2)");
        // and the wall shear is the analytic one, ν U / h = 0.02 (the sign of the traction the
        // wall puts on the fluid, which it drags along +X, taken against the wall's own velocity)
        let top = s.m.mesh.patch("top").unwrap();
        let shear: Vec<f64> = s.wall_shear().into_iter().filter(|(f, _)| top.faces().contains(f)).map(|(_, t)| t[0]).collect();
        assert!(!shear.is_empty());
        for t in shear {
            assert!((t.abs() - 0.02).abs() < 0.004, "wall shear {t}");
        }
    }

    #[test]
    fn the_part_of_a_velocity_through_a_face_is_dropped() {
        assert_eq!(tangential([1.0, 2.0, 3.0], [0.0, 4.0, 0.0]), [1.0, 0.0, 3.0]);
        assert_eq!(tangential([5.0, 0.0, 0.0], [0.0, 0.0, 0.5]), [5.0, 0.0, 0.0]);
        assert_eq!(tangential([1.0, 1.0, 0.0], [1.0, 1.0, 0.0]), [0.0, 0.0, 0.0]);
    }

    #[test]
    fn a_closed_rotating_box_turns_its_fluid_as_a_solid_body() {
        // all walls turn with the zone, which fills the box: the exact answer is u = Ω × r,
        // relative velocity zero, p = ½ ρ Ω² r² + const; the error (next to the walls, where
        // the cell pressure gradient is first order) falls with the mesh
        let (coarse, _) = solid_body(6);
        let (fine, rise) = solid_body(12);
        assert!(fine < 0.015, "largest error {fine} of the tip speed");
        assert!(coarse / fine > 3.0, "errors {coarse} and {fine} of the tip speed on 6² and 12² cells");
        assert!((rise - 1.0).abs() < 0.02, "pressure rise {rise} of ½ρΩ²Δ(r²)");
    }

    #[test]
    fn crushed_layers_on_a_wall_of_the_rotating_box_leave_the_solid_body_rotation() {
        // three rows of cells crushed to a hundredth of the cells above them and less, on the lower
        // wall: the frame's force reaches the face over the stack as the pressure there does
        // (`simple::pressure_coefficient`), so the fluid turns as without the stack. The solver before
        // 2026-12-23 had 3.6 tip speeds with layers of 1 mm, and diverged with thinner ones
        let n = 12;
        let (without, _) = solid_body(n - 3);
        for layer in [1e-3, 1e-4, 1e-5, 1e-6] {
            let crush = move |x: V3| {
                let (row, stack) = ((x[1] + 1.0) * n as f64 / 2.0, 3.0 * layer);
                let height = if row <= 3.0 { row * layer } else { stack + (row - 3.0) / (n as f64 - 3.0) * (2.0 - stack) };
                [x[0], height - 1.0, x[2]]
            };
            let s = box_2d_with(n, crush);
            assert_eq!(s.m.lopsided.len(), n);
            let (worst, rise) = solid_body_in(s);
            assert!(worst < without, "layers of {layer} m: largest error {worst} of the tip speed, {without} without them");
            assert!((rise - 1.0).abs() < 0.005, "layers of {layer} m: pressure rise {rise} of ½ρΩ²Δ(r²)");
        }
    }
}
