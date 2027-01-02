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
//! # The force in the iterations
//!
//! The force couples the velocity components, so it is explicit. It turns a velocity round and makes it no larger, but a step along the force as it is at the
//! start ends further out, √(1 + (Ω/R)²) times as far for a time step of 1/R, and an iteration of a steady run is such a step (`simple/steady.rs`). So every
//! small disturbance that is even over many cells grew: up to 0.14.0 air at rest in a closed box, with a zone in it whose frame turns, set itself spinning with up
//! to 8 m/s in 40 iterations where next to no friction held it. (A shift Ω²/A, with A what flows and diffuses through the cell, stopped the disturbances from
//! cell to cell alone.)
//!
//! So a steady run takes the force ahead, from the velocities that the iteration is on its way to, u + (u − u_before), and holds the zone's cells back
//! by R = 2Ω at least ([`MomentumSource::inertia`]): one iteration goes no further than the frame turns in half a radian. From there on every disturbance dies
//! out, whatever flows and diffuses through the cell, and below it some grow. Both leave nothing behind once the iterations converge. A run in time settles
//! within each of its steps. There the force is that of the round before, held back by Ω²Δt, which makes what a round leaves of an error less than it was.
//!
//! # What the pressure holds up
//!
//! In a fluid that turns with the frame the force is Ω²r, outwards, and the pressure ½ρΩ²r² stands against it. Where the fluid turns λ times as fast the force is
//! λΩ²r. The pressure holds λ²Ω²r of it, and the frame's flux takes the rest away as it carries the velocity round. The two parts go different ways:
//!
//! - What the pressure holds goes to the faces as what it asks of the pressure ([`MomentumSource::balanced_force`]): the rise over the way from the centre of one
//!   cell to that of the next, ½(f₁ + f₂)·d, which is what ½Ω²r² rises by between any two points.
//! - The rest goes there with the cells' velocities, as what the frame's flux takes away does, and the two cancel on the faces as they do in the cells. With the
//!   whole force as such a rise they do not: ½(f₁ + f₂) has nothing left of a wave from cell to cell, which the flux carries on. A rotor that hovers lost its
//!   lift that way, after 250 iterations on 26 000 cells.
//!
//! Each cell gets its whole force, and λ² times what the pressure's operators in it are off by for a fluid that turns with the frame, which is known beforehand.
//! So a closed box that turns is exact on cells of any shape. Put in the cells alone the force left a false swirl of 20 % of the tip speed in such a box of
//! 12 × 12 cells, for 1/a changes next to the walls. Carried to the faces with the pressure's coefficient (up to 0.14.0) it left 1 % on boxes, 4 % on cells laid
//! like bricks and 22 % where those were stretched four times.
//!
//! Where the zone ends inside a fluid that turns with it, the force ends too, but the pressure goes on rising: outside the zone the fluid brings its own momentum
//! along. A fluid that turns as one body through such an edge is still off by 3 to 12 % of the walls' speed there, in a box of 12 × 12 cells that turns with it
//! (13 to 21 % up to 0.14.0). A zone should end where the fluid does not turn.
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
//! # The force along an edge that goes in steps
//!
//! In a stream that is the same all the way round, what the frame's flux takes away as it carries the velocity round is just what −Ω × u brings, so the frame
//! leaves the stream alone. Along the steps the corrected flux goes round slower than the frame: it has to go past the corners, and hardly any of it reaches
//! into a cell that stands out by itself. So the force in a cell goes by how fast the flux turns there, −αΩ × u, with α the flux's mean velocity in the cell
//! along the frame's own over that of the frame ([`rates`]). It is 1 inside the zone, and everywhere in one whose surface the mesh follows, as
//! far as the faces are plane: the flux through warped ones is corrected too, by a thousandth or so.
//!
//! With the whole force up to its edge a zone took swirl from all that left it, or gave it some if the frame turned the other way: a third of Ωr times the
//! size of a cell, whatever the stream had. Water with r u_θ = 0.36 that went out at r = 1.5 through the edge of an empty zone with Ω = 1 kept 0.310 of it on
//! cells of 0.1 there and 0.335 on cells of 0.05. Now it keeps it to 0.002 and 0.0004, and the velocities are as near to the exact ones as without a zone.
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
//! Press (the equation of motion relative to rotating axes). M. M. Francois et al. (2006), A balanced-force algorithm for continuous and sharp
//! interfacial surface tension models within a volume tracking framework, J. Comput. Phys.
//! 213, 141–173 (a force and the pressure gradient discretised alike). H. P. Greenspan (1968),
//! The Theory of Rotating Fluids, Cambridge University Press (ch. 1). J. Y. Luo, R. I. Issa and
//! A. D. Gosman (1994), Prediction of impeller-induced flows in mixing vessels using multiple
//! frames of reference, IChemE Symposium Series 136, 549–556. J. W. Daily and R. E. Nece
//! (1960), Chamber dimension effects on induced flow and frictional resistance of enclosed
//! rotating disks, ASME J. Basic Eng. 82, 217–230.
#![allow(clippy::needless_range_loop)]

use crate::field::{Bc, ScalarField};
use crate::simple::{ways, Simple};
use crate::solve::{self, Arith, Controls};
use crate::sources::{cells_in, Balanced, MomentumSource, SourceContext};
use crate::{FvMesh, LduMatrix, PatchKind, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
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
    /// What the pressure's operators make, in each cell of `cells`, of the pressure in a fluid that turns with the frame, beyond Ω²r: nothing on cells
    /// that are all alike.
    beyond: Vec<V3>,
    /// How fast the frame's flux goes round in each cell of `cells`, over how fast the frame does ([`rates`]).
    rates: Vec<f64>,
    /// The force on each cell of `cells` in this iteration ([`RotatingZone::prepare`]).
    force: Vec<V3>,
    /// The velocities of `cells` in the iteration before, once there has been one, in a steady run.
    last: Vec<V3>,
    /// How strongly this iteration holds the cells back, 1/s.
    inertia: f64,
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
        let (cc, fc) = (m.mesh.cell_centres(), m.mesh.face_centres());
        let outwards: Vec<V3> = cc.iter().map(|x| turning_force(&spin, *x)).collect();
        let on_faces: Vec<V3> = fc[m.n_internal()..].iter().map(|x| turning_force(&spin, *x)).collect();
        let p = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
        let through = ways::in_cells(m, &p, &ways::rises(m, &outwards, Some(&on_faces), |_| 0.5));
        let beyond = cells.iter().map(|&c| [0, 1, 2].map(|i| through[c][i] - outwards[c][i])).collect();
        let (force, rates) = (vec![[0.0; 3]; cells.len()], rates(m, &spin, &cells, &flux));
        RotatingZone { name: name.to_string(), spin, cells, inside, flux, beyond, rates, force, last: vec![], inertia: 0.0, defect }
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

    /// How much of the pressure in a fluid that turns with the frame stands in one with the velocity `u` at `x`: λ², where λ is what the fluid turns
    /// with over what the frame does.
    fn part(&self, x: V3, u: V3) -> f64 {
        let along = self.spin.velocity(x);
        let v2 = dot(along, along);
        if v2 == 0.0 {
            return 0.0;
        }
        (dot(u, along) / v2).clamp(0.0, 1.0).powi(2)
    }
}

/// Ω²r, outwards: the slope of the pressure at `x` in a fluid that turns with `spin`.
fn turning_force(spin: &Spin, x: V3) -> V3 {
    cross(spin.velocity(x), spin.vector())
}

impl MomentumSource for RotatingZone {
    fn name(&self) -> &str {
        &self.name
    }

    /// The force of this iteration: −αΩ × u, with the velocities that the iteration is on its way to in a steady run, and what the pressure's operators
    /// are off by for a fluid that turns with the frame, by how much this one does.
    fn prepare(&mut self, ctx: &SourceContext) {
        let (w, cc) = (self.spin.vector(), ctx.mesh.mesh.cell_centres());
        let now: Vec<V3> = self.cells.iter().map(|c| std::array::from_fn(|i| ctx.u[i].cells[*c])).collect();
        self.force = (0..now.len())
            .map(|k| {
                let u = now[k];
                let next = self.last.get(k).map_or(u, |last| [0, 1, 2].map(|i| 2.0 * u[i] - last[i]));
                let (whole, part) = (cross(next, w), self.part(cc[self.cells[k]], u));
                [0, 1, 2].map(|i| self.rates[k] * whole[i] + part * self.beyond[k][i])
            })
            .collect();
        let omega = self.spin.omega.abs();
        (self.inertia, self.last) = match ctx.time {
            None => (2.0 * omega, now),
            Some((dt, _)) => (omega * omega * dt, vec![]),
        };
    }

    fn add(&self, _ctx: &SourceContext, i: usize, su: &mut [f64], _sp: &mut [f64]) {
        self.cells.iter().zip(&self.force).for_each(|(&c, force)| su[c] += force[i]);
    }

    fn inertia(&self) -> Option<(&[usize], f64)> {
        Some((&self.cells, self.inertia))
    }

    /// The velocities that the next iteration takes its force ahead from.
    fn save(&self, w: &mut Writer, key: &str) {
        if !self.last.is_empty() {
            w.f64s(&format!("{key}.velocities_before"), self.last.as_flattened());
        }
    }

    fn load(&mut self, r: &Reader, key: &str) -> Result<(), CheckpointError> {
        let name = format!("{key}.velocities_before");
        if r.has(&name) {
            let mut last = vec![[0.0; 3]; self.cells.len()];
            r.f64s_into(&name, last.as_flattened_mut())?;
            self.last = last;
        }
        Ok(())
    }

    fn frame_flux(&self, _mesh: &FvMesh) -> Option<Vec<f64>> {
        Some(self.flux.clone())
    }

    /// λ²Ω²r in the zone's cells, and on the boundary beside them with the velocities there: the pressure at a wall that turns with the frame rises outwards
    /// as ρΩ²r·n.
    fn balanced_force(&self, ctx: &SourceContext) -> Option<Balanced> {
        let m = ctx.mesh;
        let (cc, fc, ni) = (m.mesh.cell_centres(), m.mesh.face_centres(), m.n_internal());
        let held = |x: V3, u: V3| {
            let part = self.part(x, u);
            turning_force(&self.spin, x).map(|f| part * f)
        };
        let mut cells = vec![[0.0; 3]; m.n_cells()];
        self.cells.iter().for_each(|&c| cells[c] = held(cc[c], std::array::from_fn(|i| ctx.u[i].cells[c])));
        let behind = &m.mesh.owner()[ni..];
        let on = |b: usize| if self.inside[behind[b]] { held(fc[ni + b], std::array::from_fn(|i| ctx.u[i].boundary[b])) } else { [0.0; 3] };
        Some(Balanced { cells, boundary: (0..behind.len()).map(on).collect(), covers: self.inside.clone() })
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
/// faces, but for those along a zone's surface that the mesh follows in steps (see the module documentation).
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
    use fluidcraft_mesh::block::{hex_faces, BlockMesh, CellShape};
    use fluidcraft_mesh::build::{build, PatchSpec};

    fn spin_z(rpm: f64) -> Spin {
        Spin::from_rpm(rpm, [0.5, 0.5, 0.0], [0.0, 0.0, 1.0]).unwrap()
    }

    #[test]
    fn the_frame_force_is_minus_omega_cross_u() {
        let m = FvMesh::new(BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]).build().unwrap());
        let spin = Spin::from_rpm(60.0, [0.0; 3], [1.0, 2.0, 2.0]).unwrap();
        let mut z = RotatingZone::new(&m, "Rotor", spin, vec![0, 3], &[]);
        // (two cells with no face between them, through which no flux of the frame goes)
        assert_eq!(z.rates, [0.0, 0.0]);
        z.rates.fill(1.0);
        let (w, cc, beyond, flux) = (spin.vector(), m.mesh.cell_centres(), z.beyond.clone(), vec![0.0; m.mesh.n_faces()]);
        // the force on every cell where the fluid has `velocity`, what of it the pressure stands against, and how strongly the cells are held back
        let mut forces = |velocity: &dyn Fn(V3) -> V3, time: Option<(f64, f64)>| {
            let mut u = ["Ux", "Uy", "Uz"].map(|name| ScalarField::uniform(&m, name, 0.0, Bc::Fixed));
            u.iter_mut().enumerate().for_each(|(i, u)| (0..8).for_each(|c| u.cells[c] = velocity(cc[c])[i]));
            let ctx = SourceContext { mesh: &m, u: &u, flux: &flux, nu: 1e-3, time };
            z.prepare(&ctx);
            let mut force = vec![[0.0; 3]; 8];
            for i in 0..3 {
                let (mut su, mut sp) = (vec![0.0; 8], vec![0.0; 8]);
                z.add(&ctx, i, &mut su, &mut sp);
                force.iter_mut().zip(&su).for_each(|(f, su)| f[i] = *su);
                assert!(sp.iter().all(|sp| *sp == 0.0));
            }
            let held = z.balanced_force(&ctx).unwrap();
            assert!((0..8).all(|c| held.covers[c] == (c == 0 || c == 3)));
            // (the walls beside the two cells are at rest)
            assert!(held.boundary.iter().all(|f| *f == [0.0; 3]));
            let (cells, inertia) = z.inertia().unwrap();
            assert_eq!(cells, [0, 3]);
            (force, held.cells, inertia)
        };
        let same = |a: V3, b: V3| assert!((0..3).all(|i| (a[i] - b[i]).abs() < 1e-9), "{a:?} vs {b:?}");
        // a stream against the frame leaves the pressure nothing to stand against
        let (first, second) = ([0.3, -1.2, 2.0], [0.1, -1.0, 2.2]);
        let (force, held, inertia) = forces(&|_| first, None);
        for c in 0..8 {
            same(force[c], if c == 0 || c == 3 { [w[2] * first[1] - w[1] * first[2], w[0] * first[2] - w[2] * first[0], w[1] * first[0] - w[0] * first[1]] } else { [0.0; 3] });
            same(held[c], [0.0; 3]);
        }
        assert!((inertia - 2.0 * spin.omega).abs() < 1e-9);
        // it does no work: (−Ω × u)·u = 0
        assert!(dot(force[0], first).abs() < 1e-9);
        // a steady run takes it ahead by what the last iteration changed, and one in time does not
        same(forces(&|_| second, None).0[3], cross([0, 1, 2].map(|i| 2.0 * second[i] - first[i]), w));
        let (force, _, inertia) = forces(&|_| second, Some((1e-3, 0.0)));
        same(force[3], cross(second, w));
        assert!((inertia - spin.omega.powi(2) * 1e-3).abs() < 1e-9);
        // in a fluid that turns λ times as fast as the frame the pressure stands against λ²Ω²r of λΩ²r
        for part in [1.0, 0.5] {
            let (force, held, _) = forces(&|x| spin.velocity(x).map(|v| part * v), Some((1e-3, 0.0)));
            for (k, c) in [0, 3].into_iter().enumerate() {
                let outwards = cross(spin.velocity(cc[c]), w);
                same(held[c], outwards.map(|f| part * part * f));
                same(force[c], [0, 1, 2].map(|i| part * outwards[i] + part * part * beyond[k][i]));
            }
        }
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
        let cells: Vec<usize> = (0..m.n_cells()).collect();
        assert!(rates(&m, &spin, &cells, &flux).iter().all(|rate| (rate - 1.0).abs() < 1e-9));
    }

    /// Square cells, `n` to a length of 1, between two squares round the axis, 2 and 4 wide.
    fn squares(n: usize) -> FvMesh {
        let (wide, side) = (4 * n, 4 * n + 1);
        let at = |i: usize| i as f64 / n as f64 - 2.0;
        let points = (0..2 * side * side).map(|p| [at(p % side), at(p / side % side), 0.1 * (p / side / side) as f64]).collect();
        let cells = (0..wide * wide).map(|c| [c % wide, c / wide]).filter(|c| !c.iter().all(|i| (n..3 * n).contains(i)));
        let corners = |p: usize| [p, p + 1, p + side + 1, p + side].into_iter();
        let faces = |[i, j]: [usize; 2]| hex_faces(&corners(j * side + i).chain(corners((side + j) * side + i)).collect::<Vec<_>>().try_into().unwrap());
        let patches = [("inside", PatchKind::Patch), ("outside", PatchKind::Patch), ("right", PatchKind::Patch), ("flat", PatchKind::Empty)];
        let patch = |_: &[usize], x: &[V3]| {
            let all = |is: fn(&V3) -> bool| x.iter().all(is);
            if all(|x| x[2] == 0.0) || all(|x| x[2] > 0.0) {
                3
            } else if all(|x| x[0] == 2.0) {
                2
            } else {
                usize::from(!all(|x| x[0].abs().max(x[1].abs()) < 1.5))
            }
        };
        FvMesh::new(build(points, &cells.map(faces).collect::<Vec<_>>(), &patches.map(|(name, kind)| PatchSpec::new(name, kind)), patch).unwrap())
    }

    /// Water that goes outwards and round an axis, the same all the way round it (r u_r = 0.24, r u_θ = 0.36), on square cells, after it has settled: how far the velocity is from
    /// that (the root of the mean square). A zone with the radius 1.7 turns at `omega`.
    fn a_stream_through_an_edge(n: usize, omega: f64) -> f64 {
        let stream = |x: V3| {
            let r2 = x[0] * x[0] + x[1] * x[1];
            [(0.24 * x[0] - 0.36 * x[1]) / r2, (0.24 * x[1] + 0.36 * x[0]) / r2, 0.0]
        };
        let m = squares(n);
        // (what goes in and out through the faces' centres does not quite make up for itself: the right side takes the rest)
        let (fc, sf, ni) = (m.mesh.face_centres(), m.mesh.face_areas(), m.n_internal());
        let rest: f64 = (ni..m.mesh.n_faces()).map(|f| dot(stream(fc[f]), sf[f])).sum::<f64>() / 0.4;
        let given = FlowBc::inlet(stream);
        let bcs = [("inside", given.clone()), ("outside", given), ("right", FlowBc::inlet(move |x| [stream(x)[0] - rest, stream(x)[1], 0.0]))];
        let mut s = Simple::new(m, &bcs, Settings { nu: 1e-6, ..Default::default() }).unwrap();
        let spin = Spin::from_rpm(omega * 30.0 / std::f64::consts::PI, [0.0; 3], [0.0, 0.0, 1.0]).unwrap();
        let shape = ZoneShape::Cylinder { centre: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.7, length: 1.0 };
        let cells = cells_in(&s.m, &shape);
        // (the frame goes on through the square inside, or its flux would have to go round the corners there too)
        let turning: Vec<bool> = (ni..s.m.mesh.n_faces()).map(|f| s.m.mesh.patches()[s.m.face_patch[f - ni]].name == "inside").collect();
        s.add_momentum_source(Box::new(RotatingZone::new(&s.m, "Rotor", spin, cells, &turning)));
        s.set_velocity(stream);
        for _ in 0..200 {
            s.iterate();
        }
        let cc = s.m.mesh.cell_centres();
        let off: f64 = (0..s.m.n_cells()).map(|c| (0..2).map(|i| (s.u[i].cells[c] - stream(cc[c])[i]).powi(2)).sum::<f64>()).sum();
        (off / s.m.n_cells() as f64).sqrt()
    }

    #[test]
    fn a_stream_keeps_its_swirl_where_it_leaves_a_zone_whose_edge_goes_in_steps() {
        for n in [5, 10] {
            let [still, with, against] = [0.0, 1.0, -1.0].map(|omega| a_stream_through_an_edge(n, omega));
            println!("{n} cells to a length of 1: off by {still:.5} in a zone at rest, {with:.5} in one that turns with the stream, {against:.5} against it");
            assert!(with < 1.5 * still + 1e-4 && against < 1.5 * still + 1e-4, "{n}: {still}, {with}, {against}");
        }
    }

    /// A square box of `n` × `n` boxes around the origin, all sides walls `"walls"`.
    fn box_2d(n: usize) -> Simple {
        box_of(CellShape::Hex, n, |x| x)
    }

    /// The same with cells of another `shape`, their points moved to `place` of where they were. Tetrahedra fill a slice between two symmetry planes.
    fn box_of(shape: CellShape, n: usize, place: impl Fn(V3) -> V3) -> Simple {
        let in_space = shape == CellShape::Tet;
        let block = if in_space {
            BlockMesh::new([n, n, 2], [-1.0, -1.0, 0.0], [1.0, 1.0, 4.0 / n as f64]).side(4, "front", PatchKind::Symmetry).side(5, "back", PatchKind::Symmetry)
        } else {
            BlockMesh::new_2d(n, n, [-1.0, -1.0], [1.0, 1.0], 0.1)
        };
        let mesh = (0..4).fold(block.shape(shape), |block, k| block.side(k, "walls", PatchKind::Wall)).build().unwrap();
        let mut m = FvMesh::new(mesh);
        let points = m.mesh.points().iter().map(|&x| place(x)).collect();
        m.set_points(points);
        let mut bcs = vec![("walls", FlowBc::Wall([0.0; 3]))];
        if in_space {
            bcs.extend([("front", FlowBc::Symmetry), ("back", FlowBc::Symmetry)]);
        }
        Simple::new(m, &bcs, Settings { nu: 0.05, ..Default::default() }).unwrap()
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

    /// The closed box `s` with walls that turn with a zone that fills it, after `iterations`: the largest error of the velocity over the tip speed, and the
    /// pressure's rise from the cell nearest the axis to a corner cell over ½ Ω² (r₁² − r₀²).
    fn solid_body_in(mut s: Simple, iterations: usize) -> (f64, f64) {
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
        for _ in 0..iterations {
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

    /// All walls turn with the zone, which fills the box: right is u = Ω × r, nothing in the frame that turns, and p = ½ρΩ²r². Every part of the solver
    /// has that exactly on any cells: what the frame's force asks the pressure to rise by over the way between two cells is what this pressure rises by.
    #[test]
    fn a_closed_box_turns_its_fluid_as_one_body_on_cells_of_every_shape() {
        // (tetrahedra take 1000 iterations to come as near)
        for (shape, limit) in [(CellShape::Hex, 1e-6), (CellShape::Prism, 1e-6), (CellShape::Poly, 1e-6), (CellShape::Tet, 1e-3)] {
            for ratio in [1.0f64, 1.13] {
                // the widths of the cells grow by `ratio` from one to the next
                let n = 12;
                let grown = |x: f64| if ratio == 1.0 { x } else { 2.0 * (ratio.powf((x + 1.0) * n as f64 / 2.0) - 1.0) / (ratio.powi(n) - 1.0) - 1.0 };
                let (worst, rise) = solid_body_in(box_of(shape, n as usize, |x| [grown(x[0]), grown(x[1]), x[2]]), 400);
                println!("{shape:?} {ratio}: {worst:.2e} of the tip speed, rise {rise:.6}");
                assert!(worst < limit, "{shape:?}, each {ratio} times as wide as the last: {worst} of the tip speed");
                assert!((rise - 1.0).abs() < 2.0 * limit, "{shape:?}: pressure rise {rise} of ½ρΩ²Δ(r²)");
            }
        }
    }

    #[test]
    fn crushed_layers_on_a_wall_of_the_rotating_box_leave_the_solid_body_rotation() {
        // three rows of cells crushed to a hundredth of the cells above them and less, on the lower wall: the fluid turns as without them. The solver before
        // 2026-12-23 had 3.6 tip speeds with layers of 1 mm, and diverged with thinner ones
        let n = 12;
        for layer in [1e-3, 1e-4, 1e-5, 1e-6] {
            let crush = move |x: V3| {
                let (row, stack) = ((x[1] + 1.0) * n as f64 / 2.0, 3.0 * layer);
                let height = if row <= 3.0 { row * layer } else { stack + (row - 3.0) / (n as f64 - 3.0) * (2.0 - stack) };
                [x[0], height - 1.0, x[2]]
            };
            let s = box_of(CellShape::Hex, n, crush);
            assert_eq!(s.m.lopsided.len(), n);
            let (worst, rise) = solid_body_in(s, 200);
            println!("{layer}: {worst:.2e} of the tip speed, rise {rise:.6}");
            assert!(worst < 1e-6, "layers of {layer} m: largest error {worst} of the tip speed");
            assert!((rise - 1.0).abs() < 1e-6, "layers of {layer} m: pressure rise {rise} of ½ρΩ²Δ(r²)");
        }
    }

    /// Flat cells laid like bricks along a wall, 17 to 170 times as long as high: the way from one row to the next lies along their faces. No mesher should make them,
    /// but the run must not be lost ([`crate::simple`], `walls.rs`). At 17 and 55 times the fluid turns as it should to 0.5 % of the tip speed (12 % off in 0.14.0). At 170
    /// times the speed across the lowest rows, which no flux through their faces tells of, goes up in one cell and down in the next by 22 %, and over all cells it is 5 % off
    /// (15 and 7 % in 0.14.0).
    #[test]
    fn flat_bricks_along_a_wall_that_turns_do_not_lose_the_flow() {
        let n = 12;
        for layer in [1e-2, 3e-3, 1e-3] {
            let flat = move |x: V3| {
                let (row, stack) = ((x[1] + 1.0) * n as f64 / 2.0, 3.0 * layer);
                let height = if row <= 3.0 { row * layer } else { stack + (row - 3.0) / (n as f64 - 3.0) * (2.0 - stack) };
                [x[0], height - 1.0, x[2]]
            };
            let (worst, rise) = solid_body_in(box_of(CellShape::Poly, n, flat), 200);
            println!("bricks {layer}: {worst:.2e} of the tip speed, rise {rise:.6}");
            assert!(worst < if layer < 2e-3 { 0.25 } else { 0.01 }, "bricks {layer} m high: largest error {worst} of the tip speed");
        }
    }
}
