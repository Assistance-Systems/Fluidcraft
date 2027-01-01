// SPDX-License-Identifier: AGPL-3.0-or-later
//! Periodic pairs and non-conformal interfaces in the finite-volume solver.
//!
//! The mesh joins the two sides of a periodic pair, or the two sides of an interface, into
//! internal faces ([`fluidcraft_mesh::periodic`], [`fluidcraft_mesh::interface`]): every operator
//! then couples the cells across them implicitly, with the centre-to-centre vector and the
//! interpolation weight measured across the period ([`crate::FvMesh`]). A translational period
//! needs nothing more: scalars, gradients and the velocity components are the same on both
//! sides.
//!
//! A rotational period turns vectors: the velocity leaving through one side comes in through
//! the other turned by the period's angle. Gradients and centre-to-centre vectors are turned
//! into each cell's frame by the operators. The velocity components are solved one at a time:
//! the matrix of component i holds what component i of the cell across the period makes of its
//! turned velocity, and what the other two make goes into the source, from the latest velocities
//! ([`turn_matrix`], and [`turn_neighbours`] for the fluxes). At convergence the coupling is
//! exact. Every velocity gradient is made with the turned neighbour velocities
//! ([`velocity_gradient`], [`component_gradients`]), its limiter goes by them
//! ([`convected_gradient`]), the face fluxes turn the neighbour's velocity before it is
//! interpolated ([`face_vector`]), and the explicit parts of convection (the higher-order
//! correction) and diffusion (the non-orthogonal correction) are formed from the turned
//! velocity and velocity gradient of the cell across the period ([`turn_explicit`]). Whatever else
//! takes a vector or a tensor from that cell turns it too ([`FvMesh::from_neighbour`],
//! [`FvMesh::tensor_from_neighbour`]). A converged sector then gives the same solution as the full
//! ring of sectors: `tests/sector_of_a_ring.rs` holds one against the other, for every model that
//! does. Not turned yet: the six stresses of the Reynolds stress model, the directions of
//! radiation by discrete ordinates and between surfaces, a liquid film and particles.
//!
//! [`FlowDriver`] holds the flow through a translational pair at a given bulk velocity or mass
//! flow (fully developed periodic flow: channels, pipes, periodic hills): a uniform pressure
//! gradient along the period acts on the fluid as a momentum source (Patankar, Liu and Sparrow
//! 1977: the pressure of a streamwise-periodic flow is a mean gradient plus a periodic part, and
//! the mean gradient is fixed by the flow rate). Every outer iteration the gradient is set to
//! the one that balances the drag, plus a share of the flow deficit over the flow a unit
//! gradient change brings in one iteration ([`FlowDriver::update`]).
//!
//! Sources: S. V. Patankar, C. H. Liu and E. M. Sparrow, "Fully developed flow and heat
//! transfer in ducts having streamwise-periodic variations of cross-sectional area", Journal of
//! Heat Transfer 99(2), 180–186, 1977.
#![allow(clippy::needless_range_loop)]
#![allow(clippy::result_large_err)]

use crate::field::ScalarField;
use crate::grad;
use crate::matrix::LduMatrix;
use crate::ops::{self, Convection};
use crate::simple::Simple;
use crate::sources::{MomentumSource, SourceContext};
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::periodic::{FlowDrive, PeriodicTransform};
use fluidcraft_case::setup::Region;
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::zones::ZoneModel;
use fluidcraft_case::NodePath;
use fluidcraft_mesh::geom::{dot, sub};
use fluidcraft_mesh::interface::{glue_about, InterfaceReport, InterfaceSpec};
use fluidcraft_mesh::periodic::{couple, PairReport, PeriodicKind, PeriodicSpec};
use fluidcraft_mesh::{MeshError, PolyMesh};

/// The tensor `g` (one row per component) after a rotation that takes a vector `v` to `turn(v)`: R g Rᵀ.
pub fn turned(g: [V3; 3], turn: impl Fn(V3) -> V3) -> [V3; 3] {
    let rows = g.map(&turn);
    let columns = [0, 1, 2].map(|j| turn([rows[0][j], rows[1][j], rows[2][j]]));
    [0, 1, 2].map(|i| [0, 1, 2].map(|j| columns[j][i]))
}

/// Least-squares gradients of the first `dims` components of a vector field, with the
/// velocities across rotational periodic faces turned into each cell's frame. Without
/// rotational faces these are the plain [`grad::least_squares`] gradients.
pub fn component_gradients(m: &FvMesh, comps: &[ScalarField], dims: usize) -> Vec<Vec<V3>> {
    let mut g: Vec<Vec<V3>> = if dims == 3 && comps.len() == 3 {
        grad::least_squares3(m, [&comps[0], &comps[1], &comps[2]]).into()
    } else {
        (0..dims).map(|i| grad::least_squares(m, &comps[i])).collect()
    };
    if m.mesh.coupled().is_some_and(|c| c.rotates()) && comps.len() >= 3 {
        for (i, gi) in g.iter_mut().enumerate() {
            correct_turned(m, comps, i, gi);
        }
    }
    g
}

/// [`velocity_gradient`] of all three components, in one pass over the faces where no face
/// turns the velocities (the same to the bit).
pub fn velocity_gradients(m: &FvMesh, u: &[ScalarField; 3]) -> [Vec<V3>; 3] {
    if m.mesh.coupled().is_some_and(|c| c.rotates()) {
        return [0, 1, 2].map(|i| velocity_gradient(m, u, i));
    }
    grad::least_squares3(m, [&u[0], &u[1], &u[2]])
}

/// The least-squares gradient of velocity component `i`, with the velocities across rotational
/// periodic faces turned into each cell's frame (the plain gradient without them).
pub fn velocity_gradient(m: &FvMesh, u: &[ScalarField; 3], i: usize) -> Vec<V3> {
    let mut g = grad::least_squares(m, &u[i]);
    if m.mesh.coupled().is_some_and(|c| c.rotates()) {
        correct_turned(m, u, i, &mut g);
    }
    g
}

/// Add to the least-squares gradient `g` of component `i` what the turned neighbour values
/// change, in the cells next to rotational faces ([`turned_change`]).
fn correct_turned(m: &FvMesh, u: &[ScalarField], i: usize, g: &mut [V3]) {
    for cell in rotational_cells(m) {
        let dg = turned_change(m, u, i, cell);
        for k in 0..3 {
            g[cell][k] += dg[k];
        }
    }
}

/// The cells that touch a rotational periodic face, sorted.
fn rotational_cells(m: &FvMesh) -> Vec<usize> {
    let Some(c) = m.mesh.coupled() else { return vec![] };
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let mut cells: Vec<usize> = c.faces().iter().filter(|cf| c.rotation_of(cf.face).is_some()).flat_map(|cf| [own[cf.face], nb[cf.face]]).collect();
    cells.sort_unstable();
    cells.dedup();
    cells
}

/// What turning the velocities across the rotational faces of cell `cell` into its frame
/// changes in the least-squares gradient of component `i` there: A⁻¹ Σ w d (φ_turned − φ_plain),
/// with A the cell's least-squares matrix ([`grad::least_squares`]).
fn turned_change(m: &FvMesh, u: &[ScalarField], i: usize, cell: usize) -> V3 {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let mut b = [0.0; 3];
    let mut turned_any = false;
    for &f in m.mesh.cell_faces(cell) {
        if f >= m.n_internal() || m.rotation(f).is_none() {
            continue;
        }
        turned_any = true;
        let other = if own[f] == cell { nb[f] } else { own[f] };
        let d = m.delta_from(f, cell);
        let w = 1.0 / dot(d, d);
        let jump = velocity_across(m, u, f, other)[i] - u[i].cells[other];
        for k in 0..3 {
            b[k] += w * d[k] * jump;
        }
    }
    if !turned_any {
        return [0.0; 3];
    }
    grad::solve3(ls_matrix(m, &u[i], cell), b)
}

/// The velocity in cell `o` as the cell on the other side of internal face `f` sees it.
fn velocity_across(m: &FvMesh, u: &[ScalarField], f: usize, o: usize) -> V3 {
    let v = [u[0].cells[o], u[1].cells[o], u[2].cells[o]];
    if m.mesh.owner()[f] == o {
        m.from_owner(f, v)
    } else {
        m.from_neighbour(f, v)
    }
}

/// The gradient `g` of velocity component `i` as convection with `scheme` takes it: [`grad::for_convection`], or with
/// `limit` [`grad::limited_for_convection`], against the velocities across rotational faces as the cell sees them.
pub fn convected_gradient(m: &FvMesh, u: &[ScalarField; 3], i: usize, g: &[V3], scheme: Convection, limit: bool) -> Vec<V3> {
    let mut limited = if limit { grad::limited_for_convection(m, &u[i], g) } else { grad::for_convection(m, &u[i], g, scheme) };
    if m.mesh.coupled().is_some_and(|c| c.rotates()) {
        for c in rotational_cells(m) {
            limited[c] = convected_gradient_at(m, u, i, g[c], c, scheme, limit);
        }
    }
    limited
}

/// [`convected_gradient`] in cell `c`.
fn convected_gradient_at(m: &FvMesh, u: &[ScalarField; 3], i: usize, g: V3, c: usize, scheme: Convection, limit: bool) -> V3 {
    let across = |f: usize, o: usize| velocity_across(m, u, f, o)[i];
    if let Some(l) = m.bent_layers().filter(|l| l.holds(c)) {
        l.slope(m, &u[i], g, c, across)
    } else if limit || m.poor || grad::extrapolates(scheme) && m.overreaching().is_some_and(|o| o[c]) {
        grad::barth_jespersen_among(m, &u[i], g, c, across)
    } else {
        g
    }
}

/// What slopes of a velocity are for ([`slopes_to_faces`]).
#[derive(Clone, Copy, PartialEq, Debug)]
pub(crate) enum For {
    /// To weigh them against the change from cell to cell (`ops::velocity_shares`), over the ways of [`FvMesh::way`].
    Scheme,
    /// To take HbyA, or a velocity, to the faces that the fluid crosses, over the ways of [`FvMesh::way_of_hbya`].
    Faces,
    /// The same, with only a part of them in cells that overreach beside a much thinner one ([`FvMesh::kept_slopes`]).
    HeldFaces,
}

/// The slopes `g` of the velocity `u` (its first `dims` components) as they are `meant`: made along the layer in the thin cells of layers that
/// bend ([`grad::layers`]), but for the faces not beside a sharp edge.
pub(crate) fn slopes_to_faces(m: &FvMesh, u: &[ScalarField], g: &mut [Vec<V3>], dims: usize, meant: For) {
    let (layers, kept) = (m.bent_layers(), m.kept_slopes().filter(|_| meant == For::HeldFaces));
    if layers.is_none() && kept.is_none() {
        return;
    }
    for (i, g) in g.iter_mut().enumerate().take(dims) {
        let across = |f: usize, o: usize| velocity_across(m, u, f, o)[i];
        let new = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| match layers.filter(|l| if meant == For::Scheme { l.holds(c) } else { l.leads(c) }) {
            Some(l) => l.slope(m, &u[i], g[c], c, across),
            None => kept.map_or(g[c], |kept| g[c].map(|x| kept[c] * x)),
        });
        *g = new;
    }
}

/// The gradient of velocity component `j` in cell `c`, as [`velocity_gradient`] makes it.
pub(crate) fn gradient_at(m: &FvMesh, u: &[ScalarField; 3], j: usize, c: usize) -> V3 {
    let g = grad::least_squares_at(m, &u[j], c);
    let dg = turned_change(m, u, j, c);
    [g[0] + dg[0], g[1] + dg[1], g[2] + dg[2]]
}

/// The least-squares matrix of cell `c`, as [`grad::least_squares`] builds it.
fn ls_matrix(m: &FvMesh, phi: &ScalarField, c: usize) -> [[f64; 3]; 3] {
    use crate::field::Bc;
    let ni = m.n_internal();
    let sf = m.mesh.face_areas();
    let mut a = [[0.0f64; 3]; 3];
    for &f in m.mesh.cell_faces(c) {
        let d = if f < ni {
            m.delta_from(f, c)
        } else if *phi.bc_of(m, f) == Bc::Empty {
            let s = sf[f];
            let l = fluidcraft_mesh::geom::norm(s);
            let n = [s[0] / l, s[1] / l, s[2] / l];
            let w = 1.0 / dot(m.delta[f], m.delta[f]);
            for i in 0..3 {
                for j in 0..3 {
                    a[i][j] += w * n[i] * n[j] * dot(m.delta[f], m.delta[f]);
                }
            }
            continue;
        } else {
            m.delta[f]
        };
        let w = 1.0 / dot(d, d);
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += w * d[i] * d[j];
            }
        }
    }
    a
}

/// The velocity on coupled internal face `f` (periodic or interface) in its owner's frame:
/// each cell's value extrapolated with its gradient to the face as that cell sees it (over the
/// way of [`FvMesh::way_of_hbya`]), the neighbour's turned into the owner's frame, then the mean of the two
/// by their shares of the way between the centres. `v` holds the cell values per component, `grads` their gradients (the first `dims`).
pub fn face_vector(m: &FvMesh, f: usize, v: &[Vec<f64>], grads: &[Vec<V3>], dims: usize) -> V3 {
    let (p, n) = (m.mesh.owner()[f], m.mesh.neighbour()[f]);
    let cc = m.mesh.cell_centres();
    let (xp, xn) = (m.way_of_hbya(f, p, sub(m.mesh.face_centres()[f], cc[p])), m.way_of_hbya(f, n, sub(m.mesh.face_centre_seen_by(f, n), cc[n])));
    let mut vp = [0.0; 3];
    let mut vn = [0.0; 3];
    for i in 0..dims {
        vp[i] = v[i][p] + dot(grads[i][p], xp);
        vn[i] = v[i][n] + dot(grads[i][n], xn);
    }
    let vn = m.from_neighbour(f, vn);
    let w = m.share_of_way(f);
    let mut out = [0.0; 3];
    for i in 0..dims {
        out[i] = w * vp[i] + (1.0 - w) * vn[i];
    }
    out
}

/// Σ_f ∇u_i·S_f over the faces of every cell, for the three components of a vector `u` with the gradients `grad_u`
/// ([`velocity_gradients`]): what its diffusion with Γ = 1 brings into the cell ([`ops::laplacian_flux`]), with the
/// vector and the gradients of the cell across a rotational period turned.
pub fn vector_laplacian(m: &FvMesh, u: &[ScalarField; 3], grad_u: &[Vec<V3>]) -> [Vec<f64>; 3] {
    let ones = ops::uniform_gamma(m, 1.0);
    let flux = [0, 1, 2].map(|i| ops::laplacian_flux(m, &ones, &u[i], Some(&grad_u[i])));
    let mut net = [0, 1, 2].map(|i| ops::divergence(m, &flux[i]));
    let Some(c) = m.mesh.coupled().filter(|c| c.rotates()) else { return net };
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    for f in c.faces().iter().map(|cf| cf.face).filter(|&f| c.rotation_of(f).is_some()) {
        let (p, n) = (own[f], nb[f]);
        let (vp, vn) = ([0, 1, 2].map(|i| u[i].cells[p]), m.from_neighbour(f, [0, 1, 2].map(|i| u[i].cells[n])));
        let (gp, gn) = ([0, 1, 2].map(|i| grad_u[i][p]), m.tensor_from_neighbour(f, [0, 1, 2].map(|i| grad_u[i][n])));
        let [ss, ds, k0, k1, k2] = m.diffusion()[f];
        let w = ops::way_weight(m.weight[f]);
        let into_p = [0, 1, 2].map(|i| {
            let straight = ss / ds * (vn[i] - vp[i]);
            straight + ops::limited(dot([k0, k1, k2], ops::interpolate3(w, gp[i], gn[i])), straight, m.poor)
        });
        let out_of_n = m.from_owner(f, into_p);
        for i in 0..3 {
            net[i][p] += into_p[i] - flux[i][f];
            net[i][n] -= out_of_n[i] - flux[i][f];
        }
    }
    net
}

/// The cell across a rotational period in the momentum equation of component `i` (matrix `a`, after its assembly): the
/// matrix couples component i of the two cells, the physics couples component i of one cell to the turned velocity of the
/// other. What component i itself makes of that velocity goes into the matrix, what the other two make goes to the source,
/// from the current velocities. Does nothing without rotational faces.
///
/// The friction between two such cells takes ½a|u_p − R u_n|² off, and every component in its turn now makes the least of
/// it, so it never grows, whatever the angle. With all of the difference in the source it grew where the faces of the pair
/// hold a cell harder than its relaxation and its time step do, as beside thin cells in a slice of half a turn.
pub fn turn_matrix(m: &FvMesh, u: &[ScalarField; 3], i: usize, a: &mut LduMatrix) {
    let Some(c) = m.mesh.coupled().filter(|c| c.rotates()) else { return };
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let of_the_others = |c: usize| {
        let mut v = [u[0].cells[c], u[1].cells[c], u[2].cells[c]];
        v[i] = 0.0;
        v
    };
    let mut along = [0.0; 3];
    along[i] = 1.0;
    for cf in c.faces() {
        let f = cf.face;
        let Some(t) = c.rotation_of(f) else { continue };
        let (p, n) = (own[f], nb[f]);
        a.source[p] -= a.upper[f] * t.rotate_back(of_the_others(n))[i];
        a.source[n] -= a.lower[f] * t.rotate(of_the_others(p))[i];
        let own_part = t.rotate(along)[i];
        a.upper[f] *= own_part;
        a.lower[f] *= own_part;
    }
}

/// What the cells across a rotational period bring into `h`, the momentum equation of component `i` without its own
/// cell's part, beyond the plain coupling of component i to component i in `a`: the turned velocity's difference from it.
pub fn turn_neighbours(m: &FvMesh, u: &[ScalarField; 3], i: usize, a: &LduMatrix, h: &mut [f64]) {
    let Some(c) = m.mesh.coupled().filter(|c| c.rotates()) else { return };
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let vel = |c: usize| [u[0].cells[c], u[1].cells[c], u[2].cells[c]];
    for cf in c.faces() {
        let f = cf.face;
        let Some(t) = c.rotation_of(f) else { continue };
        let (p, n) = (own[f], nb[f]);
        let (up, un) = (vel(p), vel(n));
        h[p] -= a.upper[f] * (t.rotate_back(un)[i] - un[i]);
        h[n] -= a.lower[f] * (t.rotate(up)[i] - up[i]);
    }
}

/// How the momentum equation made the face values of the velocity, for [`turn_explicit`].
#[derive(Clone, Copy)]
pub enum Carried<'a> {
    /// Those of the upwind cells.
    Upwind,
    /// With a scheme that weighs the whole velocity: the shares of [`ops::velocity_shares`].
    Shares(&'a [f64]),
    /// With another scheme ([`Convection::weighs`]), whose gradients are limited always with `limit`, else on a poor mesh. `blend` has the upwind weights of the
    /// cells of [`ops::convection_hybrid`], where the hybrid scheme takes them, and `to_faces` the gradients that convection takes
    /// in place of the full ones, where there are any (`grad::walls`).
    Scheme { scheme: Convection, blend: Option<&'a [f64]>, limit: bool, to_faces: Option<&'a [Vec<V3>; 3]> },
}

/// Deferred correction of the explicit parts of the momentum equation of component `i` (matrix
/// `a`) at rotational periodic faces. The operators form them one component at a time, from
/// the other cell's component i: the higher-order part of convection ([`ops::convection`] with
/// the volume fluxes `flux`, as `carried` says) and the non-orthogonal part of diffusion
/// ([`ops::laplacian`] with `gamma` on the faces). Here each cell gets them from the other cell's
/// turned velocity and velocity gradient, as across an ordinary face; the difference goes to the
/// source. Does nothing without rotational faces.
pub fn turn_explicit(m: &FvMesh, u: &[ScalarField; 3], i: usize, a: &mut LduMatrix, flux: &[f64], gamma: &[f64], carried: Carried) {
    let Some(c) = m.mesh.coupled().filter(|c| c.rotates()) else { return };
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let (fc, cc) = (m.mesh.face_centres(), m.mesh.cell_centres());
    let vel = |c: usize| [u[0].cells[c], u[1].cells[c], u[2].cells[c]];
    // the velocity gradient of a cell, one row per component, and as convection limits it
    let tensor = |c: usize| [0, 1, 2].map(|j| gradient_at(m, u, j, c));
    let limited = |c: usize, g: [V3; 3]| {
        let Carried::Scheme { scheme, limit, to_faces, .. } = carried else { return g };
        let g = to_faces.map_or(g, |g| [0, 1, 2].map(|j| g[j][c]));
        [0, 1, 2].map(|j| convected_gradient_at(m, u, j, g[j], c, scheme, limit))
    };
    let times = |g: &[V3; 3], x: V3| [dot(g[0], x), dot(g[1], x), dot(g[2], x)];
    for cf in c.faces() {
        let f = cf.face;
        let Some(t) = c.rotation_of(f) else { continue };
        let (p, n) = (own[f], nb[f]);
        let (vp, vn) = (vel(p), vel(n));
        let (gp, gn) = (tensor(p), tensor(n));
        let w = m.weight[f];

        // convection: the face value from the upwind cell, as each side sees it
        let fl = flux[f];
        let from_p = fl >= 0.0;
        // linear upwind's change from the upwind cell to the face: the upwind cell's own equation is right, the
        // other one gets the change turned
        let extrapolated = |share: f64, a: &mut LduMatrix| {
            if from_p {
                let du = times(&limited(p, gp), m.way(f, p, sub(fc[f], cc[p])));
                a.source[n] += share * fl * (t.rotate(du)[i] - du[i]);
            } else {
                let du = times(&limited(n, gn), m.way(f, n, sub(m.mesh.face_centre_seen_by(f, n), cc[n])));
                a.source[p] -= share * fl * (t.rotate_back(du)[i] - du[i]);
            }
        };
        // how much of the scheme is linear upwind, and how much linear interpolation
        let (upwind, linear) = match carried {
            Carried::Upwind | Carried::Scheme { scheme: Convection::Upwind, .. } => (0.0, 0.0),
            Carried::Shares(s) => (0.0, s[f]),
            Carried::Scheme { scheme: Convection::LinearUpwind, .. } => (1.0, 0.0),
            Carried::Scheme { blend, .. } => {
                let upwind = blend.map_or(0.0, |s| s[p].max(s[n]).clamp(0.0, 1.0));
                (upwind, 1.0 - upwind)
            }
        };
        if upwind > 0.0 {
            extrapolated(upwind, a);
        }
        if linear > 0.0 {
            let more = |xp: f64, xn: f64| linear * (w * xp + (1.0 - w) * xn - if from_p { xp } else { xn });
            let plain = more(vp[i], vn[i]);
            a.source[p] -= fl * (more(vp[i], t.rotate_back(vn)[i]) - plain);
            a.source[n] += fl * (more(t.rotate(vp)[i], vn[i]) - plain);
        }

        // diffusion: the non-orthogonal part, from the face gradient w G_p + (1 − w) R⁻¹ G_n R
        let [ss, ds, k0, k1, k2] = m.diffusion()[f];
        let (coef, k) = (gamma[f] * ss / ds, [k0, k1, k2]);
        let w = ops::way_weight(w);
        let gn_i = m.from_neighbour(f, gn[i]);
        let gf_i = [0, 1, 2].map(|l| w * gp[i][l] + (1.0 - w) * gn_i[l]);
        let plain = ops::limited(gamma[f] * dot(k, gf_i), coef * (vn[i] - vp[i]), m.poor);
        let gn_k = t.rotate_back(times(&gn, t.rotate(k)));
        let gk = [0, 1, 2].map(|j| w * dot(gp[j], k) + (1.0 - w) * gn_k[j]);
        let in_p = ops::limited(gamma[f] * gk[i], coef * (t.rotate_back(vn)[i] - vp[i]), m.poor);
        let in_n = ops::limited(gamma[f] * t.rotate(gk)[i], coef * (vn[i] - t.rotate(vp)[i]), m.poor);
        a.source[p] += in_p - plain;
        a.source[n] -= in_n - plain;
    }
}

/// What a [`FlowDriver`] holds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DriveTarget {
    /// Mean velocity through the pair, m/s.
    BulkVelocity(f64),
    /// Volume flow through the pair, m³/s.
    VolumeFlow(f64),
    /// A fixed pressure gradient (kinematic, m/s², along the period): no control.
    Gradient(f64),
}

/// Holds the flow of a fully developed periodic flow with a uniform pressure gradient along
/// the period, applied as a momentum source (see the module documentation). As a
/// [`MomentumSource`] it corrects its gradient at the start of every outer iteration
/// ([`MomentumSource::prepare`]) from the flow through the pair.
#[derive(Clone, Debug)]
pub struct FlowDriver {
    /// The pair's name, for logs and reports.
    pub name: String,
    /// Unit vector along the period, from side A to side B: the flow direction.
    pub direction: V3,
    pub target: DriveTarget,
    /// The faces of the pair in the joined mesh and their sides
    /// ([`fluidcraft_mesh::periodic::PairReport::new_faces`]).
    pub faces: Vec<(usize, f64)>,
    /// Area of the pair's cross-section, m².
    pub area: f64,
    /// The pressure gradient now, kinematic (m/s², the driving force per unit mass along
    /// `direction`; −dp/dx / ρ).
    pub gradient: f64,
    /// The latest bulk velocity through the pair, m/s.
    pub bulk_velocity: f64,
    /// Momentum under-relaxation of the solver (for the response estimate).
    pub alpha_u: f64,
    /// Share of the estimated correction applied per outer iteration.
    pub relax: f64,
    /// Fluid density, kg/m³, to report the pressure gradient in Pa/m.
    pub rho: f64,
    /// The bulk velocity at the last update.
    previous: Option<f64>,
}

impl FlowDriver {
    /// A driver for a joined pair, starting from `gradient` (m/s²).
    pub fn new(pair: &fluidcraft_mesh::periodic::PairReport, target: DriveTarget, gradient: f64) -> Result<FlowDriver, String> {
        if !pair.transform.is_translation() {
            return Err(format!("periodic pair {}: a flow driver needs a translational pair (a rotational one has no streamwise direction)", pair.name));
        }
        let t = pair.offset();
        let l = fluidcraft_mesh::geom::norm(t);
        if l <= 0.0 {
            return Err(format!("periodic pair {}: the period is zero", pair.name));
        }
        let gradient = match target {
            DriveTarget::Gradient(g) => g,
            _ => gradient,
        };
        Ok(FlowDriver {
            name: pair.name.clone(),
            direction: [t[0] / l, t[1] / l, t[2] / l],
            target,
            faces: pair.new_faces.clone(),
            area: pair.area,
            gradient,
            bulk_velocity: 0.0,
            alpha_u: 0.8,
            relax: 0.8,
            rho: 1.0,
            previous: None,
        })
    }

    /// Volume flow through the pair (m³/s, along the period) from the face fluxes.
    pub fn flow(&self, flux: &[f64]) -> f64 {
        self.faces.iter().map(|&(f, s)| -s * flux[f]).sum()
    }

    /// The bulk velocity the driver holds, m/s (`None` for a fixed gradient).
    pub fn target_velocity(&self) -> Option<f64> {
        match self.target {
            DriveTarget::BulkVelocity(u) => Some(u),
            DriveTarget::VolumeFlow(q) => Some(q / self.area.max(1e-300)),
            DriveTarget::Gradient(_) => None,
        }
    }

    /// The momentum source per unit volume and density (m/s²) for every cell: the pressure
    /// gradient along the period.
    pub fn force(&self) -> V3 {
        [0, 1, 2].map(|i| self.gradient * self.direction[i])
    }

    /// After an outer iteration: measure the flow through the pair and correct the gradient.
    /// `response` is the bulk velocity one outer iteration adds for a unit gradient change (s;
    /// [`FlowDriver::estimate_response`]) and `relax` (0–1] the share of the deficit to make up
    /// per iteration. The change of the bulk velocity since the last iteration is what the
    /// gradient did beyond the drag it balances, so it is taken back:
    /// Δβ = (relax (U* − U_b) − ΔU_b) / response, which sets the gradient to the one that
    /// balances the drag plus the share of the deficit. (Correcting by the deficit alone lets the
    /// corrections pile up while the flow takes its time to follow, and the gradient swings.)
    pub fn update(&mut self, flux: &[f64], response: f64, relax: f64) {
        let ub = self.flow(flux) / self.area.max(1e-300);
        let before = self.previous.replace(ub);
        self.bulk_velocity = ub;
        if let Some(u) = self.target_velocity() {
            if response > 0.0 && response.is_finite() {
                let drift = before.map_or(0.0, |b| ub - b);
                self.gradient += (relax * (u - ub) - drift) / response;
            }
        }
    }

    /// The bulk velocity one outer iteration adds through the pair for a unit change of the
    /// gradient (s), estimated from the flow: the mean over the pair's faces of the SIMPLEC
    /// coefficient V / (a/α − Σ a_nb) of the cells on either side, with the coefficients built
    /// from the laminar viscosity, the upwind part of convection and the time step, and α the
    /// momentum under-relaxation; times 1.5. Measured on laminar channels the flow follows by
    /// 0.9–1 times the mean coefficient, the eddy viscosity (which the sources do not see) only
    /// slows it, and the correction ([`FlowDriver::update`]) stays stable as long as the flow
    /// follows by less than 1.4 times the estimate (with `relax` 0.8): the factor is the margin.
    pub fn estimate_response(&self, ctx: &SourceContext) -> f64 {
        let m = ctx.mesh;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, vol) = (m.mesh.face_areas(), m.mesh.cell_volumes());
        let ni = m.n_internal();
        let alpha = self.alpha_u.clamp(0.05, 1.0);
        let r = |c: usize| {
            let (mut diag, mut off) = (0.0, 0.0);
            for &f in m.mesh.cell_faces(c) {
                if f >= ni && m.mesh.patch_of_face(f).is_some_and(|k| m.mesh.patches()[k].kind == fluidcraft_mesh::PatchKind::Empty) {
                    continue;
                }
                let s = sf[f];
                let ds = crate::ops::diffusion_ds(m.delta[f], s);
                let diff = if ds > 0.0 { ctx.nu * dot(s, s) / ds } else { 0.0 };
                // the flux out of c
                let out = if own[f] == c { ctx.flux[f] } else { -ctx.flux[f] };
                diag += diff + out.max(0.0);
                if f < ni {
                    off += diff + (-out).max(0.0);
                }
            }
            let unsteady = ctx.time.map_or(0.0, |(dt, _)| vol[c] / dt);
            let a = (diag + unsteady).max(off) / alpha;
            let rest = (a - off).max(1e-6 * a);
            if rest > 0.0 {
                vol[c] / rest
            } else {
                0.0
            }
        };
        let (mut s, mut w) = (0.0, 0.0);
        for &(f, _) in &self.faces {
            let wa = dot(sf[f], self.direction).abs();
            s += wa * 0.5 * (r(own[f]) + r(nb[f]));
            w += wa;
        }
        if w > 0.0 {
            1.5 * s / w
        } else {
            0.0
        }
    }

    /// The bulk velocity a unit pressure-gradient change brings through the pair (s): the mean
    /// over the pair's faces of the momentum equation's V/(a − Σ|a_nb|), from its matrix `a`.
    pub fn response(&self, m: &FvMesh, a: &LduMatrix) -> f64 {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let vol = m.mesh.cell_volumes();
        let mut off = vec![0.0; m.n_cells()];
        for f in 0..m.n_internal() {
            off[own[f]] += a.upper[f].abs();
            off[nb[f]] += a.lower[f].abs();
        }
        let r = |c: usize| vol[c] / (a.diag[c] - off[c]).max(1e-12 * a.diag[c].abs()).max(1e-300);
        let sf = m.mesh.face_areas();
        let (mut s, mut w) = (0.0, 0.0);
        for &(f, _) in &self.faces {
            let wa = dot(sf[f], self.direction).abs();
            s += wa * 0.5 * (r(own[f]) + r(nb[f]));
            w += wa;
        }
        if w > 0.0 {
            s / w
        } else {
            0.0
        }
    }
}

impl MomentumSource for FlowDriver {
    fn name(&self) -> &str {
        &self.name
    }

    fn prepare(&mut self, ctx: &SourceContext) {
        let r = self.estimate_response(ctx);
        self.update(ctx.flux, r, self.relax);
    }

    fn save(&self, w: &mut Writer, key: &str) {
        w.f64(&format!("{key}.gradient"), self.gradient);
        if let Some(u) = self.previous {
            w.f64(&format!("{key}.bulk_velocity"), u);
        }
    }

    fn load(&mut self, r: &Reader, key: &str) -> Result<(), CheckpointError> {
        let (gradient, velocity) = (format!("{key}.gradient"), format!("{key}.bulk_velocity"));
        // (a gradient you set is the case's)
        if self.target_velocity().is_some() && r.has(&gradient) {
            self.gradient = r.f64(&gradient)?;
            if r.has(&velocity) {
                self.bulk_velocity = r.f64(&velocity)?;
                self.previous = Some(self.bulk_velocity);
            }
        }
        Ok(())
    }

    fn add(&self, _ctx: &SourceContext, i: usize, su: &mut [f64], _sp: &mut [f64]) {
        let f = self.gradient * self.direction[i];
        if f != 0.0 {
            su.iter_mut().for_each(|s| *s += f);
        }
    }

    fn uniform_force(&self) -> Option<V3> {
        matches!(self.target, DriveTarget::Gradient(_)).then(|| self.force())
    }

    fn report(&self, _ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        vec![("bulk velocity".into(), self.bulk_velocity, "m/s"), ("pressure gradient along the period".into(), -self.rho * self.gradient, "Pa/m")]
    }
}

/// A region's periodic pairs and mesh interfaces joined into its mesh ([`join_region`]).
pub struct RegionJoin {
    /// The mesh to solve on.
    pub mesh: PolyMesh,
    /// What joining found for each pair, in the region's order.
    pub pairs: Vec<PairReport>,
    /// What gluing found for each interface, in the region's order.
    pub interfaces: Vec<InterfaceReport>,
    /// The mesh as it came, for scenes; `None` when the region joins nothing.
    pub display: Option<DisplayMesh>,
}

/// The mesh as it came, its joined surfaces still boundaries: what scenes draw, since a face
/// across a period, or a piece of an interface, belongs to two places at once. It has the
/// cells of the solver's mesh, in the same order.
#[derive(Clone, Debug)]
pub struct DisplayMesh {
    pub mesh: PolyMesh,
    /// For each boundary face of `mesh` (counted from its first boundary face), the boundary
    /// face of the solver's mesh it is (counted the same way); `None` for joined faces.
    boundary: Vec<Option<usize>>,
    /// Boundary faces of the solver's mesh.
    solver_boundary: usize,
}

impl DisplayMesh {
    /// `faces`: for every face of `mesh`, the face of `solver` it became (`None`: replaced by
    /// the pieces of an interface).
    pub fn new(mesh: PolyMesh, faces: &[Option<usize>], solver: &PolyMesh) -> DisplayMesh {
        let (ni, si) = (mesh.n_internal_faces(), solver.n_internal_faces());
        let boundary = (ni..mesh.n_faces()).map(|f| faces[f].filter(|&g| g >= si).map(|g| g - si)).collect();
        DisplayMesh { mesh, boundary, solver_boundary: solver.n_faces() - si }
    }

    /// Values on the boundary faces of the solver's mesh (any number per face) on this mesh's
    /// boundary faces, NaN on the joined ones.
    pub fn boundary_values(&self, v: &[f64]) -> Vec<f64> {
        let k = v.len().checked_div(self.solver_boundary).unwrap_or(0);
        let mut out = vec![f64::NAN; k * self.boundary.len()];
        for (b, s) in self.boundary.iter().enumerate() {
            if let Some(s) = *s {
                out[k * b..k * b + k].copy_from_slice(&v[k * s..k * s + k]);
            }
        }
        out
    }
}

/// The message of a mesh error, and the pair or interface among `names` it is about (the
/// mesh crate starts its messages with "<what> <name>:").
fn blame<'a>(e: MeshError, what: &str, names: impl Iterator<Item = &'a str>) -> (String, Option<&'a str>) {
    let msg = match e {
        MeshError::Topology(s) => s,
        e => e.to_string(),
    };
    let mut names: Vec<&str> = names.collect();
    // the longest name first, so "Pair 1" does not take the errors of "Pair 10"
    names.sort_by_key(|n| std::cmp::Reverse(n.len()));
    let name = names.into_iter().find(|n| msg.starts_with(&format!("{what} {n}:")));
    (msg, name)
}

/// Join the periodic pairs and mesh interfaces of region `reg` (node `node`) into `mesh`,
/// whose patches are named as the case's surfaces: the pairs first
/// ([`fluidcraft_mesh::periodic::couple`]), then the interfaces
/// ([`fluidcraft_mesh::interface::glue`]). Errors name the pair or interface and what to
/// change. A region that joins nothing keeps its mesh as it is.
pub fn join_region(reg: &Region, node: &str, mesh: PolyMesh) -> Result<RegionJoin, SolverError> {
    // a mixing plane's sides stay boundaries: [`crate::mixing`] couples them by averages
    let glued: Vec<&fluidcraft_case::periodic::MeshInterface> = reg.interfaces.iter().filter(|i| i.is_glued()).collect();
    if reg.periodic.is_empty() && glued.is_empty() {
        return Ok(RegionJoin { mesh, pairs: vec![], interfaces: vec![], display: None });
    }
    let fail = |kind: &str, name: Option<&str>, message: String, hint: &str| SolverError {
        node: Some(NodePath(match name {
            Some(n) => format!("{node}/{kind}/{n}"),
            None => format!("{node}/{kind}"),
        })),
        hint: Some(hint.into()),
        ..SolverError::new(message)
    };
    for p in reg.periodic.iter() {
        if let Some(e) = p.problem() {
            return Err(fail("periodic", Some(&p.name), format!("periodic pair {}: {e}", p.name), "fix the pair's settings"));
        }
    }
    for i in glued.iter() {
        if let Some(e) = i.problem() {
            return Err(fail("interfaces", Some(&i.name), format!("interface {}: {e}", i.name), "fix the interface's settings"));
        }
    }
    let specs: Vec<PeriodicSpec> = reg
        .periodic
        .iter()
        .map(|p| PeriodicSpec {
            name: p.name.clone(),
            side_a: p.side_a.clone(),
            side_b: p.side_b.clone(),
            kind: match p.transform {
                PeriodicTransform::Translation { offset } => PeriodicKind::Translation { offset },
                PeriodicTransform::Rotation { axis, origin, angle } => PeriodicKind::Rotation { axis, origin, angle: angle.map(f64::to_radians) },
            },
        })
        .collect();
    let joined = match specs.is_empty() {
        true => None,
        false => Some(couple(&mesh, &specs).map_err(|e| {
            let (msg, name) = blame(e, "periodic pair", reg.periodic.iter().map(|p| p.name.as_str()));
            let hint = "mesh the two sides alike (every face of one side must land on a face of the other), or give the shift or angle from side A to side B";
            fail("periodic", name, msg, hint)
        })?),
    };
    let ispecs: Vec<InterfaceSpec> = glued.iter().map(|i| InterfaceSpec { name: i.name.clone(), side_a: i.side_a.clone(), side_b: i.side_b.clone() }).collect();
    let pairs = joined.as_ref().map(|j| j.pairs.clone()).unwrap_or_default();
    // where each face as it came went
    let mut faces: Vec<Option<usize>> = (0..mesh.n_faces()).map(|f| Some(joined.as_ref().map_or(f, |j| j.old_face[f]))).collect();
    let mut solved = joined.map(|j| j.mesh);
    // An interface round a rotor follows a surface of revolution about the rotor's axis. Its two sides are cut along that surface's normal, as a
    // sliding mesh cuts them: coarse facets of a cylinder cover each other that way, whatever way they are divided.
    let spins: Vec<_> = reg.zones.iter().filter_map(|z| if let ZoneModel::Rotating(r) = &z.model { r.spin(&z.shape) } else { None }).collect();
    let round = |s: &InterfaceSpec| spins.iter().position(|spin| crate::interface::case::goes_round(solved.as_ref().unwrap_or(&mesh), s, spin));
    let round: Vec<Option<usize>> = ispecs.iter().map(round).collect();
    let mut interfaces: Vec<InterfaceReport> = vec![];
    for k in std::iter::once(None).chain((0..spins.len()).map(Some)) {
        let these: Vec<InterfaceSpec> = ispecs.iter().zip(&round).filter(|(_, r)| **r == k).map(|(s, _)| s.clone()).collect();
        if these.is_empty() {
            continue;
        }
        let g = glue_about(solved.as_ref().unwrap_or(&mesh), &these, k.map(|k| (spins[k].origin, spins[k].axis))).map_err(|e| {
            let (msg, name) = blame(e, "interface", glued.iter().map(|i| i.name.as_str()));
            let hint = "the two sides must touch and cover each other: check that they lie on the same surface, and that each side names all of its surfaces";
            fail("interfaces", name, msg, hint)
        })?;
        faces.iter_mut().for_each(|f| *f = f.and_then(|f| g.old_face[f]));
        for (f, _) in interfaces.iter_mut().flat_map(|r| r.new_faces.iter_mut()) {
            *f = g.old_face[*f].expect("the pieces of an interface stay");
        }
        interfaces.extend(g.interfaces);
        solved = Some(g.mesh);
    }
    interfaces.sort_by_key(|r| ispecs.iter().position(|s| s.name == r.name));
    let solved = solved.expect("the region joins something");
    let display = DisplayMesh::new(mesh, &faces, &solved);
    Ok(RegionJoin { mesh: solved, pairs, interfaces, display: Some(display) })
}

/// Hold the flow through every driven pair of region `reg` (node `node`) with a
/// [`FlowDriver`] added to `flow` as a momentum source: a bulk velocity, a mass flow (with
/// the fluid's density `rho`) or a fixed pressure drop per metre. `pairs`: what joining found
/// ([`join_region`]). Add them once the momentum under-relaxation is set: the drivers' response
/// estimate uses it.
pub fn add_drivers(flow: &mut Simple, reg: &Region, node: &str, pairs: &[PairReport], rho: f64) -> Result<(), SolverError> {
    for p in reg.periodic.iter() {
        let Some(drive) = p.drive else { continue };
        let pnode = NodePath(format!("{node}/periodic/{}", p.name));
        let fail = |message: String, hint: &str| SolverError { node: Some(pnode.clone()), hint: Some(hint.into()), ..SolverError::new(message) };
        let report = pairs.iter().find(|r| r.name == p.name).ok_or_else(|| fail(format!("periodic pair {} was not joined", p.name), "check the pair's surfaces"))?;
        let target = match drive {
            FlowDrive::BulkVelocity { velocity } => DriveTarget::BulkVelocity(velocity),
            FlowDrive::MassFlow { mass_flow } => DriveTarget::VolumeFlow(mass_flow / rho),
            // a drop along the period from A to B pushes the fluid from A to B
            FlowDrive::PressureDrop { per_metre } => DriveTarget::Gradient(per_metre / rho),
        };
        let mut d = FlowDriver::new(report, target, 0.0).map_err(|e| fail(e, "drive a translational pair, or remove the drive"))?;
        d.alpha_u = flow.settings.alpha_u;
        d.rho = rho;
        flow.add_momentum_source(Box::new(d));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Bc;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use fluidcraft_mesh::PatchKind;

    fn joined() -> (FvMesh, fluidcraft_mesh::periodic::PairReport) {
        let m = BlockMesh::new([5, 3, 2], [0.0; 3], [2.0, 1.0, 0.4])
            .side(0, "a", PatchKind::Patch)
            .side(1, "b", PatchKind::Patch)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "walls", PatchKind::Wall)
            .build()
            .unwrap();
        // skew the inside of the mesh in a way that repeats along x, so the two sides still match
        let mut m = m;
        let pts = m
            .points()
            .iter()
            .map(|p| {
                let inner = p[1] > 1e-9 && p[1] < 1.0 - 1e-9;
                let dy = if inner { 0.08 * (std::f64::consts::PI * p[0]).sin() } else { 0.0 };
                let dx = if p[0] > 1e-9 && p[0] < 2.0 - 1e-9 { 0.06 * (std::f64::consts::PI * p[1]).sin() } else { 0.0 };
                [p[0] + dx, p[1] + dy, p[2]]
            })
            .collect();
        m.set_points(pts);
        let j = couple(&m, &[PeriodicSpec { name: "x".into(), side_a: vec!["a".into()], side_b: vec!["b".into()], kind: PeriodicKind::Translation { offset: None } }]).unwrap();
        (FvMesh::new(j.mesh), j.pairs[0].clone())
    }

    #[test]
    fn periodic_least_squares_gradient_is_exact_for_a_periodic_linear_field() {
        // φ = y + 2 z is periodic in x: its gradient is exact in every cell, also next to the pair
        let (m, _) = joined();
        let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::Fixed);
        let cc = m.mesh.cell_centres();
        for c in 0..m.n_cells() {
            phi.cells[c] = cc[c][1] + 2.0 * cc[c][2];
        }
        phi.fix_all(&m, |x| x[1] + 2.0 * x[2]);
        let g = grad::least_squares(&m, &phi);
        for (c, gc) in g.iter().enumerate() {
            assert!((gc[0]).abs() < 1e-9 && (gc[1] - 1.0).abs() < 1e-9 && (gc[2] - 2.0).abs() < 1e-9, "cell {c}: {gc:?}");
        }
    }

    /// The slopes that take the velocity to the faces know nothing of the axes: those of a velocity that is turned are the slopes, turned.
    #[test]
    fn the_slopes_to_the_faces_turn_with_the_velocity() {
        for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly] {
            // (cells 32 times as long as high and uneven, the lowest row pressed flat: many of them overreach, and boxes and bricks are thin cells of layers that bend)
            let mut mesh = BlockMesh::new([10, 7, 7], [0.0; 3], [320.0, 7.0, 7.0]).shape(shape).distort(0.2).build().unwrap();
            mesh.set_points(mesh.points().iter().map(|&[x, y, z]| [x, if y < 1.0 { 0.15 * y } else { y - 0.85 }, z]).collect());
            let m = FvMesh::new(mesh);
            assert!(m.kept_slopes().is_some() || matches!(shape, CellShape::Hex | CellShape::Poly) && m.bent_layers().is_some(), "{shape:?}");
            let noise = |c: usize, i: usize| ((c * c * 7919 + 331 * i) % 1009) as f64 / 1009.0 - 0.5;
            let turn = |v: V3| fluidcraft_mesh::coupled::Rigid::rotation([1.0, 2.0, -0.5], [0.0; 3], 0.7).rotate(v);
            let slopes = |of: &dyn Fn(usize) -> V3| {
                let u = [0, 1, 2].map(|i| {
                    let mut s = ScalarField::uniform(&m, "u", 0.0, Bc::ZeroGradient);
                    s.cells = (0..m.n_cells()).map(|c| of(c)[i]).collect();
                    s.update_boundary(&m, None);
                    s
                });
                let mut g = velocity_gradients(&m, &u);
                slopes_to_faces(&m, &u, &mut g, 3, For::HeldFaces);
                g
            };
            let plain = slopes(&|c| [0, 1, 2].map(|i| noise(c, i)));
            let turned = slopes(&|c| turn([0, 1, 2].map(|i| noise(c, i))));
            let (mut most, mut off) = (0.0f64, 0.0f64);
            for c in 0..m.n_cells() {
                for k in 0..3 {
                    let (had, got) = (turn([0, 1, 2].map(|i| plain[i][c][k])), [0, 1, 2].map(|i| turned[i][c][k]));
                    (0..3).for_each(|i| (most, off) = (most.max(got[i].abs()), off.max((got[i] - had[i]).abs())));
                }
            }
            assert!(off < 1e-11 * most, "{shape:?}: {off:.1e} off of {most:.1e}");
        }
    }

    #[test]
    fn the_driver_measures_the_flow_and_corrects_its_gradient() {
        let (m, pair) = joined();
        let mut d = FlowDriver::new(&pair, DriveTarget::BulkVelocity(2.0), 0.0).unwrap();
        assert!((d.direction[0] - 1.0).abs() < 1e-12 && (d.area - 0.4).abs() < 1e-12);
        // uniform u = 1 along x
        let flux: Vec<f64> = m.mesh.face_areas().iter().map(|s| s[0]).collect();
        d.update(&flux, 0.5, 1.0);
        assert!((d.bulk_velocity - 1.0).abs() < 1e-12);
        assert!((d.gradient - 2.0).abs() < 1e-12, "{}", d.gradient);
        assert_eq!(d.force()[0], d.gradient);
    }
}
