//! Implicit finite-volume operators.
//!
//! Each returns an [`LduMatrix`] for one term, written so that terms can be summed into one
//! equation `A φ = source`. Non-linear and higher-order parts are explicit ("deferred
//! corrections") and use the cell gradient passed in; the outer iteration of the solver
//! (or a few non-orthogonal correctors) brings them up to date.
#![allow(clippy::needless_range_loop)]

use crate::field::{Bc, ScalarField};
use crate::matrix::LduMatrix;
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{dot, scale, sub};

/// One face's share of a matrix: `[upper, lower, diag of owner, diag of neighbour, source of
/// owner, source of neighbour]` (boundary faces use the owner entries only).
type FaceTerm = [f64; 6];

/// Faces per parallel task.
const FACES: usize = 2048;

/// Assemble a matrix from per-face terms: the faces in parallel, then every cell gathers its
/// faces' shares (in parallel, no races), so the result does not depend on the thread count.
fn assemble(m: &FvMesh, term: impl Fn(usize) -> FaceTerm + Sync + Send) -> LduMatrix {
    let ni = m.n_internal();
    let own = m.mesh.owner();
    let terms: Vec<FaceTerm> = crate::team::map(m.mesh.n_faces(), FACES, term);
    let mut a = LduMatrix::zeros(m);
    crate::team::chunks2_mut(&mut a.upper, &mut a.lower, FACES, |k, us, ls| {
        for (j, (u, l)) in us.iter_mut().zip(ls).enumerate() {
            let t = &terms[k * FACES + j];
            (*u, *l) = (t[0], t[1]);
        }
    });
    crate::team::chunks2_mut(&mut a.diag, &mut a.source, FACES, |k, ds, ss| {
        for (j, (d, s)) in ds.iter_mut().zip(ss).enumerate() {
            let c = k * FACES + j;
            for &f in m.mesh.cell_faces(c) {
                let t = &terms[f];
                if own[f] == c {
                    *d += t[2];
                    *s += t[4];
                } else if f < ni {
                    *d += t[3];
                    *s += t[5];
                }
            }
        }
    });
    a
}

/// The explicit non-orthogonal correction of a diffusive face flux. On a poor mesh
/// ([`FvMesh::poor`]) it is limited to at most [`NON_ORTH_LIMIT`] times the orthogonal part
/// (Jasak 1996): around a snapped wall and its prism layers (faces at 80°+) the unlimited
/// correction, built from poor gradients, outgrows the implicit part and drives the outer
/// iterations unstable. Limiting only the faces of the worst cells was not enough on the
/// default sphere. Better meshes keep the full correction and second-order accuracy.
///
/// Written with `max` and `min` rather than `clamp`: in a diverging run the orthogonal part
/// turns NaN, and `clamp` with a NaN bound panics before the solver's finiteness check can
/// report the divergence.
pub(crate) fn limited(correction: f64, orthogonal: f64, poor: bool) -> f64 {
    if !poor {
        return correction;
    }
    let cap = NON_ORTH_LIMIT * orthogonal.abs();
    correction.max(-cap).min(cap)
}

/// Largest non-orthogonal correction relative to the orthogonal part of a face flux, on a
/// poor mesh. 1.0 let the corrections at the faces between prism stacks of different thickness
/// (cells 1e-9 m³ under 62 mm cells, 47-73° off orthogonal) as large as the implicit part: the
/// pressure there oscillated and a car's roof edge diverged within 40-90 iterations
/// (DrivAer, 2026-12-30); 0.5 and 0.3 run (cap 0.3 / 0.5 on the same mesh: 600 iterations).
pub const NON_ORTH_LIMIT: f64 = 0.5;
/// Non-orthogonality (degrees) above which a face makes its cells rough and its mesh poor.
pub const LIMIT_ABOVE_DEG: f64 = 70.0;

/// A face is lopsided where one of its two cells takes less than this share of the distance
/// between their centres: the top of a stack of prism layers crushed against the wall, under a
/// core cell of ordinary size. Interpolation to such a face gives the value of the thin cell, which
/// is right at the face and says nothing about the way between the two centres, nearly all of it
/// through the other cell. What a flux takes along that way is made of both cells there
/// ([`way_weight`], and the pressure's coefficient in `Simple::iterate`).
///
/// The layers of a mesh without crushed stacks do not come near it: their last layer is at least
/// 0.0565 of the cell above, a share of 5.3 %.
pub const LOPSIDED: f64 = 0.05;

/// Whether an internal face with interpolation weight `w` is [`LOPSIDED`].
pub(crate) fn lopsided(w: f64) -> bool {
    !(LOPSIDED..=1.0 - LOPSIDED).contains(&w)
}

/// The weight of the owner's gradient in the gradient a non-orthogonal correction takes, at a face
/// with interpolation weight `w`: `w`, and at a [`LOPSIDED`] face the owner's own share of the way
/// between the centres. The gradient of a crushed cell, mostly across it and hundreds of times that
/// of the flow around, made a correction there as large as the implicit part and against it: no
/// pressure passed the face, and the pressure of the stack under it drifted off
/// (a car's cabin on its body, -8000 m²/s² beside -200, 2026-12-23).
#[inline(always)]
pub(crate) fn way_weight(w: f64) -> f64 {
    if lopsided(w) {
        1.0 - w
    } else {
        w
    }
}

/// Whether a face (owner-to-neighbour or owner-to-face-centre `d`, area vector `s`) is more
/// than [`LIMIT_ABOVE_DEG`] off orthogonal.
pub fn strongly_non_orthogonal(s: V3, d: V3) -> bool {
    let ds = dot(d, s);
    let c = LIMIT_ABOVE_DEG.to_radians().cos();
    ds <= 0.0 || ds * ds < c * c * dot(d, d) * dot(s, s)
}

/// d·S of a face for the diffusion terms ([`laplacian`], [`laplacian_flux`]) and for the forces that
/// stand against the pressure's face difference: at least cos 88° |d| |S|, the same for all of them. On
/// a valid mesh no face comes near; a broken one (a folded or overlapping
/// cell, whose neighbour's centre lies behind the face) has d·S near zero or negative, which
/// would make the face's diffusion coefficient huge or negative: anti-diffusion, and the run
/// blew up in its first time step (an imported 2D cylinder mesh with two folded quadrilaterals,
/// 175° off orthogonal, 2026-12-20). The floor keeps the coefficient positive there, and the
/// non-orthogonal correction carries the rest.
pub(crate) fn diffusion_ds(d: V3, s: V3) -> f64 {
    let floor = 88f64.to_radians().cos() * (dot(d, d) * dot(s, s)).sqrt();
    dot(d, s).max(floor)
}

/// Per face the geometry of a diffusive flux: `|S|²`, [`diffusion_ds`] and the
/// non-orthogonal vector `k = S − d |S|²/(d·S)`, computed once per mesh
/// ([`FvMesh::diffusion`]) with the same arithmetic, so the fluxes are the same to the bit.
pub(crate) fn diffusion_geometry(m: &FvMesh) -> Vec<[f64; 5]> {
    let sf = m.mesh.face_areas();
    crate::team::map(m.mesh.n_faces(), FACES, |f| {
        let (s, d) = (sf[f], m.delta[f]);
        let ds = diffusion_ds(d, s);
        let k = sub(s, scale(d, dot(s, s) / ds));
        [dot(s, s), ds, k[0], k[1], k[2]]
    })
}

/// `w a + (1 − w) b`, written out (an array `map` here cost a tenth of the Laplacian).
#[inline(always)]
pub(crate) fn interpolate3(w: f64, a: V3, b: V3) -> V3 {
    [w * a[0] + (1.0 - w) * b[0], w * a[1] + (1.0 - w) * b[1], w * a[2] + (1.0 - w) * b[2]]
}

/// −∇·(Γ ∇φ), with Γ given per face.
///
/// The face gradient is split into an implicit part along the owner–neighbour line and an
/// explicit non-orthogonal correction (the "over-relaxed" split, robust up to large
/// non-orthogonality). Pass `grad = None` to drop the correction.
pub fn laplacian(m: &FvMesh, gamma: &[f64], phi: &ScalarField, grad: Option<&[V3]>) -> LduMatrix {
    let own = m.mesh.owner();
    let ni = m.n_internal();
    let geo = m.diffusion();
    assemble(m, |f| {
        let p = own[f];
        let [ss, ds, k0, k1, k2] = geo[f];
        let k = [k0, k1, k2];
        if f < ni {
            let coef = gamma[f] * ss / ds;
            let corr = grad.map_or(0.0, |g| slanting_flux(m, gamma[f], &geo[f], phi, g, f));
            return [-coef, -coef, coef, coef, corr, -corr];
        }
        match phi.bc_of(m, f) {
            Bc::Fixed => {
                let coef = gamma[f] * ss / ds;
                let mut src = coef * phi.boundary[f - ni];
                if let Some(g) = grad {
                    src += limited(gamma[f] * dot(k, g[p]), coef * (phi.boundary[f - ni] - phi.cells[p]), m.poor);
                }
                [0.0, 0.0, coef, 0.0, src, 0.0]
            }
            Bc::Gradient(gn) => [0.0, 0.0, 0.0, 0.0, gamma[f] * gn * ss.sqrt(), 0.0],
            Bc::ZeroGradient | Bc::Empty => [0.0; 6],
        }
    })
}

/// The non-orthogonal correction of the diffusive flux through internal face `f`: Γ k·∇φ, with the
/// geometry `geo` of the face ([`diffusion_geometry`]) and the cells' gradients `g`.
#[inline(always)]
fn slanting_flux(m: &FvMesh, gamma: f64, geo: &[f64; 5], phi: &ScalarField, g: &[V3], f: usize) -> f64 {
    let (p, n) = (m.mesh.owner()[f], m.mesh.neighbour()[f]);
    let [ss, ds, k0, k1, k2] = *geo;
    let gf = interpolate3(way_weight(m.weight[f]), g[p], m.from_neighbour(f, g[n]));
    limited(gamma * dot([k0, k1, k2], gf), gamma * ss / ds * (phi.cells[n] - phi.cells[p]), m.poor)
}

/// What [`transport_bounded`] takes for a rounding error: this share of the range of the values round a cell and
/// of the value itself. (A mesh of boxes has slants of the first size, which are none, and a linear solver
/// leaves a temperature that is the same everywhere uneven by less than a tenth of the second.)
pub(crate) const ROUNDING: [f64; 2] = [1e-9, 1e-10];

/// In a steady run what moves a cell towards the lowest or the highest of its neighbours passes whole up to this many
/// times what would take it there. Any number keeps a settled solution within its neighbours. With 1 a straight
/// line does not quite pass beside an inlet, whose value is half a cell away and not a whole one; but more than 1 needs
/// the pull, without which the cell swings to and fro from iteration to iteration.
pub(crate) const STRAIGHT: f64 = 2.0;

/// The pull of [`transport_bounded`] in a steady run has its full strength where what moves a cell would take it past
/// that neighbour by one over this share of the way, or more.
pub(crate) const STIFF: f64 = 10.0;

/// The share of its own value a cell may stand from its neighbour without a pull.
pub(crate) const NEAR: f64 = 1e-4;

/// [`convection`] with [`Convection::LimitedLinear`] and [`laplacian`], with the gradients `gl` and `g` of
/// theirs, for a quantity that neither can take past what is round it: a temperature, the share of a gas.
///
/// Their implicit parts take means of neighbours. What makes them second order is explicit and knows no
/// such bounds on a mesh whose cells are not boxes: the scheme's limiter looks at one face at a time, with a
/// gradient that has its own idea of what lies behind the cell, and the non-orthogonal correction looks at
/// nothing. Beside the corners of a hot block in a wind of 293 K, where the temperature falls by a thousand
/// degrees from cell to cell, the two took heat out of air that had none to give: the coldest of it came out
/// at 109 K, and went on falling.
///
/// So every cell looks at what its faces bring it. What only makes the implicit part of a face weaker is
/// harmless. Of what goes beyond, the cell takes what lowers it in proportion to how far it stands above the
/// lowest of its neighbours, and what raises it to how far it stands below the highest ([`STRAIGHT`]). A face
/// passes the least of what its two cells take, so nothing is lost between them. This is the limiter of algebraic
/// flux correction (Kuzmin 2012, J. Comput. Appl. Math. 236, 2317): a settled solution has no cell past all its
/// neighbours (Barrenechea, John and Knobloch 2016, SIAM J. Numer. Anal. 54, 2427), and a straight line passes
/// whole (the same three, 2017, Math. Models Methods Appl. Sci. 27, 525). Where the two schemes keep within the
/// bounds by themselves everything passes, and the matrix is theirs to the last bit. (What crosses the boundary of
/// a cell that slants to it stays as it is: the heat a wall gives and an outlet takes is what the reports count.)
///
/// `steady`: what goes beyond is implicit in the cells where the limiter acts, as a pull towards the
/// neighbour it can reach (Patankar 1980, section 7.2-2), so that no iteration on the way goes past it
/// either: a cell beside the hot block came out up to 14 K colder than the wind without it. The pull has its
/// full strength where the cell would go a tenth past it ([`STIFF`]), and there is none in a cell that stands so
/// close to that neighbour ([`NEAR`]) that going past it is no harm: the layers at a wall that takes no heat
/// differ by a hair, and are held together so tightly that the smallest pull would keep them where they are.
/// A run in time keeps what goes beyond explicit, or a step that has not converged would lose heat, and takes
/// no more than what brings the cell to its neighbour.
pub fn transport_bounded(m: &FvMesh, flux: &[f64], gamma: &[f64], phi: &ScalarField, g: &[V3], gl: &[V3], steady: bool) -> LduMatrix {
    let mut a = convection(m, flux, phi, Convection::LimitedLinear, Some(gl));
    a.add(&laplacian(m, gamma, phi, Some(g)));
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    let geo = m.diffusion();
    // what comes into the owner of each face beyond the implicit part, and out of its neighbour
    let extra: Vec<f64> = crate::team::map(ni, FACES, |f| slanting_flux(m, gamma[f], &geo[f], phi, g, f) - flux[f] * limited_linear(m, phi, gl, f, flux[f]));
    // internal face `f` as cell `c` sees it: the cell on the other side, the implicit part's coefficient, what comes in
    // beyond it, and how much of that only makes the implicit part weaker
    let seen = |c: usize, f: usize| {
        let (other, comes_in, e) = if own[f] == c { (nb[f], -flux[f], extra[f]) } else { (own[f], flux[f], -extra[f]) };
        let hold = gamma[f] * geo[f][0] / geo[f][1] + comes_in.max(0.0);
        let rise = phi.cells[other] - phi.cells[c];
        (other, hold, e, hold * if e < 0.0 { rise.max(0.0) } else { (-rise).max(0.0) })
    };
    let straight = if steady { STRAIGHT } else { 1.0 };
    // per cell, for what goes beyond and lowers it and for what raises it: the share it takes, and the pull per unit of that
    let shares: Vec<[[f64; 2]; 2]> = crate::team::map(m.n_cells(), FACES, |c| {
        let here = phi.cells[c];
        let (mut asked, mut holds, mut lowest, mut highest) = ([0.0; 2], 0.0, here, here);
        for &f in m.mesh.cell_faces(c) {
            let there = if f < ni {
                let (other, hold, e, free) = seen(c, f);
                asked[usize::from(e >= 0.0)] += (e.abs() - free).max(0.0);
                holds += hold;
                phi.cells[other]
            } else {
                let bc = phi.bc_of(m, f);
                holds += (-flux[f]).max(0.0) + if *bc == Bc::Fixed { gamma[f] * geo[f][0] / geo[f][1] } else { 0.0 };
                if flux[f] < 0.0 || matches!(bc, Bc::Fixed | Bc::Gradient(_)) {
                    phi.boundary[f - ni]
                } else {
                    here
                }
            };
            (lowest, highest) = (lowest.min(there), highest.max(there));
        }
        let rounding = ROUNDING[0] * (highest - lowest) + ROUNDING[1] * here.abs();
        let near = NEAR * here.abs();
        let share = |asked: f64, room: f64| {
            if asked > holds * (room + rounding) {
                let there = holds * (room + rounding) / asked;
                [(straight * there).min(1.0), if room > near { (STIFF * (1.0 - there)).min(1.0) * (1.0 - near / room) / room } else { 0.0 }]
            } else {
                [1.0, 0.0]
            }
        };
        [share(asked[0], here - lowest), share(asked[1], highest - here)]
    });
    // what cell `c` takes of what comes in through face `f`
    let takes = |c: usize, f: usize| {
        let (_, _, e, free) = seen(c, f);
        let (share, beyond) = (shares[c][usize::from(e >= 0.0)][0], e.abs() - free);
        if share < 1.0 && beyond > 0.0 {
            (free + share * beyond) / e.abs()
        } else {
            1.0
        }
    };
    let passes: Vec<f64> = crate::team::map(ni, FACES, |f| takes(own[f], f).min(takes(nb[f], f)));
    crate::team::chunks2_mut(&mut a.diag, &mut a.source, FACES, |k, ds, ss| {
        for (j, (d, s)) in ds.iter_mut().zip(ss).enumerate() {
            let c = k * FACES + j;
            let (mut held, mut beyond) = (0.0, 0.0);
            for &f in m.mesh.cell_faces(c).iter().filter(|f| **f < ni) {
                let (_, _, e, free) = seen(c, f);
                if passes[f] < 1.0 {
                    held += (1.0 - passes[f]) * e;
                }
                beyond += (passes[f] * e.abs() - free).max(0.0).copysign(e);
            }
            if held != 0.0 {
                *s -= held;
            }
            let pull = shares[c][usize::from(beyond > 0.0)][1] * beyond.abs();
            if steady && pull > 0.0 {
                *d += pull;
                *s += pull * phi.cells[c];
            }
        }
    });
    a
}

/// How convected face values are formed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Convection {
    /// First order, bounded, very robust.
    Upwind,
    /// Second order: upwind value extrapolated with the upwind cell's gradient.
    LinearUpwind,
    /// Second order: linear interpolation. Unbounded on coarse meshes. An LES takes it
    /// ([`crate::scale_resolving::convection`]): it does not damp the resolved eddies at all.
    Central,
    /// TVD blend of upwind and linear interpolation (OpenFOAM's limitedLinear 1): linear where
    /// the field is smooth, upwind at extrema and steep changes. Keeps turbulence fields, which
    /// change by orders of magnitude near walls, positive and smooth.
    LimitedLinear,
    /// Bounded central differencing for scale-resolving runs (SAS; an LES and the central part
    /// of the DES blend took it until 2026-12-18 and take [`Convection::Central`] now, because
    /// the scheme goes to upwind at every local extremum and then damps the resolved eddies by
    /// the speed of the mean flow): central differencing bounded by the convection boundedness criterion in
    /// normalised-variable form (Gaskell & Lau 1988; Leonard 1991). With the normalised
    /// upwind value φ̃_C = 1 − (φ_D − φ_C)/(2 d·∇φ_C) on an unstructured mesh (d from the upwind
    /// to the downwind cell centre), the face value is central for β_m ≤ φ̃_C < 1, a blend
    /// γ = φ̃_C/β_m of central and upwind for 0 < φ̃_C < β_m, and upwind outside 0 < φ̃_C < 1
    /// (at local extrema): the Gamma scheme of Jasak, Weller & Gosman (1999), with
    /// β_m = [`BOUNDED_CENTRAL_BETA`], their least diffusive value.
    BoundedCentral,
    /// The hybrid central/upwind scheme of detached-eddy simulation (Travin, Shur, Strelets &
    /// Spalart 2000): per face a blend of plain central differencing and linear upwind with the
    /// upwind weight σ that the turbulence model computes ([`convection_hybrid`]): σ is 0 in the
    /// resolved eddies, where no limiter damps them (until 2026-12-18 the central part was the
    /// bounded one, which drained them). Without a σ it is [`Convection::BoundedCentral`].
    Hybrid,
}

/// β_m of [`Convection::BoundedCentral`]: below this normalised upwind value the face value
/// moves from central towards upwind (Jasak, Weller & Gosman 1999, "High resolution NVD
/// differencing scheme for arbitrarily unstructured meshes", Int. J. Numer. Meth. Fluids 31,
/// 431–449; B. P. Leonard, "The ULTIMATE conservative difference scheme applied to unsteady
/// one-dimensional advection", Comput. Methods Appl. Mech. Eng. 88 (1991) 17–74;
/// P. H. Gaskell & A. K. C. Lau, "Curvature-compensated convective transport: SMART, a new
/// boundedness-preserving transport algorithm", Int. J. Numer. Meth. Fluids 8 (1988) 617–641).
pub const BOUNDED_CENTRAL_BETA: f64 = 0.1;

/// The weight of central differencing in [`Convection::BoundedCentral`] at a face, from the
/// upwind cell's value `up`, the downwind one `dn`, and the upwind gradient projected on the
/// vector between the two cell centres, `g_d` = d·∇φ_C. 1: central; 0: upwind.
pub fn bounded_central_weight(up: f64, dn: f64, g_d: f64) -> f64 {
    let jump = dn - up;
    if jump.abs() <= 1e-300 {
        return 1.0;
    }
    let den = 2.0 * g_d;
    if den.abs() <= 1e-300 {
        return 0.0;
    }
    let phi = 1.0 - jump / den;
    if !(phi > 0.0 && phi < 1.0) {
        0.0
    } else if phi >= BOUNDED_CENTRAL_BETA {
        1.0
    } else {
        phi / BOUNDED_CENTRAL_BETA
    }
}

/// ∇·(F φ), with `flux` the volume flux S_f·u through each face (positive out of the owner).
///
/// The implicit part is always upwind, which keeps the matrix diagonally dominant; the
/// higher-order schemes add their difference to upwind as an explicit correction.
pub fn convection(m: &FvMesh, flux: &[f64], phi: &ScalarField, scheme: Convection, grad: Option<&[V3]>) -> LduMatrix {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let fc = m.mesh.face_centres();
    let cc = m.mesh.cell_centres();
    let ni = m.n_internal();
    assemble(m, |f| {
        let p = own[f];
        let fl = flux[f];
        if f >= ni {
            return match phi.bc_of(m, f) {
                Bc::Empty => [0.0; 6],
                Bc::Fixed => [0.0, 0.0, 0.0, 0.0, -fl * phi.boundary[f - ni], 0.0],
                _ => {
                    if fl >= 0.0 {
                        // Outflow: implicit in the owner value, corrected to the extrapolated boundary value.
                        [0.0, 0.0, fl, 0.0, -fl * (phi.boundary[f - ni] - phi.cells[p]), 0.0]
                    } else {
                        [0.0, 0.0, 0.0, 0.0, -fl * phi.boundary[f - ni], 0.0]
                    }
                }
            };
        }
        let n = nb[f];
        let mut t = if fl >= 0.0 { [0.0, -fl, fl, 0.0, 0.0, 0.0] } else { [fl, 0.0, 0.0, -fl, 0.0, 0.0] };
        let up = if fl >= 0.0 { p } else { n };
        let corr = match scheme {
            Convection::Upwind => 0.0,
            Convection::LinearUpwind => match grad {
                // (a periodic face seen from its neighbour lies across the period)
                Some(g) if up == n && m.mesh.coupled_face(f).is_some() => dot(g[up], sub(m.mesh.face_centre_seen_by(f, up), cc[up])),
                Some(g) => dot(g[up], sub(fc[f], cc[up])),
                None => 0.0,
            },
            Convection::Central => {
                let w = m.weight[f];
                w * phi.cells[p] + (1.0 - w) * phi.cells[n] - phi.cells[up]
            }
            Convection::BoundedCentral | Convection::Hybrid => {
                let w = m.weight[f];
                let central = w * phi.cells[p] + (1.0 - w) * phi.cells[n] - phi.cells[up];
                match grad {
                    Some(g) => {
                        let dn = if fl >= 0.0 { n } else { p };
                        // (across a periodic face, the downwind centre as the upwind cell sees it)
                        let d = if m.mesh.coupled_face(f).is_some() { m.delta_from(f, up) } else { sub(cc[dn], cc[up]) };
                        bounded_central_weight(phi.cells[up], phi.cells[dn], dot(g[up], d)) * central
                    }
                    None => central,
                }
            }
            Convection::LimitedLinear => match grad {
                Some(g) => limited_linear(m, phi, g, f, fl),
                None => 0.0,
            },
        };
        t[4] = -fl * corr;
        t[5] = fl * corr;
        t
    })
}

/// What [`Convection::LimitedLinear`] adds to the upwind value at internal face `f`, which the flux `fl`
/// passes, with the cells' gradients `g`.
#[inline(always)]
fn limited_linear(m: &FvMesh, phi: &ScalarField, g: &[V3], f: usize, fl: f64) -> f64 {
    let (p, n) = (m.mesh.owner()[f], m.mesh.neighbour()[f]);
    let (up, dn) = if fl >= 0.0 { (p, n) } else { (n, p) };
    let jump = phi.cells[dn] - phi.cells[up];
    if jump.abs() <= 1e-300 {
        return 0.0;
    }
    let cc = m.mesh.cell_centres();
    let d = if m.mesh.coupled_face(f).is_some() { m.delta_from(f, up) } else { sub(cc[dn], cc[up]) };
    let r = 2.0 * dot(g[up], d) / jump - 1.0;
    let psi = (2.0 * r).clamp(0.0, 1.0);
    let w = m.weight[f];
    psi * (w * phi.cells[p] + (1.0 - w) * phi.cells[n] - phi.cells[up])
}

/// ∇·(F φ) with the hybrid scheme of Travin et al. (2000) ([`Convection::Hybrid`]): at each
/// internal face the explicit correction to upwind is (1 − σ_f) × that of
/// [`Convection::Central`] plus σ_f × that of [`Convection::LinearUpwind`], with σ_f the
/// larger of the upwind weights `sigma` of the face's two cells. Boundary faces as in
/// [`convection`].
pub fn convection_hybrid(m: &FvMesh, flux: &[f64], phi: &ScalarField, grad: &[V3], sigma: &[f64]) -> LduMatrix {
    // upwind, implicit, with the boundary faces; then the blended explicit corrections
    let mut a = convection(m, flux, phi, Convection::Upwind, None);
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let fc = m.mesh.face_centres();
    let cc = m.mesh.cell_centres();
    let ni = m.n_internal();
    let mut src = vec![0.0; m.n_cells()];
    for f in 0..ni {
        let (p, n) = (own[f], nb[f]);
        let fl = flux[f];
        let up = if fl >= 0.0 { p } else { n };
        let w = m.weight[f];
        // across a periodic face, the face as the upwind cell sees it
        let coupled = m.mesh.coupled_face(f).is_some();
        let face = if coupled && up == n { m.mesh.face_centre_seen_by(f, up) } else { fc[f] };
        let c_corr = w * phi.cells[p] + (1.0 - w) * phi.cells[n] - phi.cells[up];
        let u_corr = dot(grad[up], sub(face, cc[up]));
        let s = sigma[p].max(sigma[n]).clamp(0.0, 1.0);
        let corr = (1.0 - s) * c_corr + s * u_corr;
        src[p] -= fl * corr;
        src[n] += fl * corr;
    }
    for c in 0..m.n_cells() {
        a.source[c] += src[c];
    }
    a
}

/// Add a volumetric source density `s` (per unit volume) to the right-hand side.
pub fn add_source(m: &FvMesh, a: &mut LduMatrix, s: impl Fn(V3) -> f64) {
    let cc = m.mesh.cell_centres();
    let vol = m.mesh.cell_volumes();
    for c in 0..m.n_cells() {
        a.source[c] += s(cc[c]) * vol[c];
    }
}

/// Face values of a uniform Γ.
pub fn uniform_gamma(m: &FvMesh, g: f64) -> Vec<f64> {
    vec![g; m.mesh.n_faces()]
}

/// Volume fluxes S_f·u of a velocity field given as a function of position.
pub fn flux_of(m: &FvMesh, u: impl Fn(V3) -> V3) -> Vec<f64> {
    let fc = m.mesh.face_centres();
    let sf = m.mesh.face_areas();
    (0..m.mesh.n_faces()).map(|f| dot(sf[f], u(fc[f]))).collect()
}

/// The face fluxes Γ ∇φ·S_f that [`laplacian`] uses, for the current φ. Positive out of the
/// owner.
pub fn laplacian_flux(m: &FvMesh, gamma: &[f64], phi: &ScalarField, grad: Option<&[V3]>) -> Vec<f64> {
    laplacian_flux_after(m, gamma, phi, grad, &phi.cells)
}

/// [`laplacian_flux`] of the φ that a solve gave, where the system had [`laplacian`] of the cell
/// values `before`: the fluxes of that system, so that they close in every cell as far as it was
/// solved. Used to correct face fluxes after a pressure solve.
///
/// On a poor mesh the explicit part of a flux is limited by the difference across the face
/// ([`limited`]), and the solve has changed that. Limited by the new difference, as until
/// 2026-12-23, the flux through a skewed face was not the one solved for, and the flow did not
/// close: round a car on its automated mesh the imbalances added up to 40 times what the solve had
/// left, and air of 293 K that the car heats came out at down to 63 K.
pub fn laplacian_flux_after(m: &FvMesh, gamma: &[f64], phi: &ScalarField, grad: Option<&[V3]>, before: &[f64]) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    let geo = m.diffusion();
    crate::team::map(m.mesh.n_faces(), FACES, |f| {
        let p = own[f];
        let [ss, ds, k0, k1, k2] = geo[f];
        let coef = gamma[f] * ss / ds;
        let k = [k0, k1, k2];
        if f < ni {
            let n = nb[f];
            let mut fl = coef * (phi.cells[n] - phi.cells[p]);
            if let Some(g) = grad {
                let w = way_weight(m.weight[f]);
                let gn = m.from_neighbour(f, g[n]);
                let gf = interpolate3(w, g[p], gn);
                fl += limited(gamma[f] * dot(k, gf), coef * (before[n] - before[p]), m.poor);
            }
            fl
        } else {
            match phi.bc_of(m, f) {
                Bc::Fixed => {
                    let mut fl = coef * (phi.boundary[f - ni] - phi.cells[p]);
                    if let Some(g) = grad {
                        fl += limited(gamma[f] * dot(k, g[p]), coef * (phi.boundary[f - ni] - before[p]), m.poor);
                    }
                    fl
                }
                Bc::Gradient(gn) => gamma[f] * gn * ss.sqrt(),
                Bc::ZeroGradient | Bc::Empty => 0.0,
            }
        }
    })
}

/// Net outflow of a face flux from every cell: Σ_f ±F_f (the discrete divergence times volume).
pub fn divergence(m: &FvMesh, flux: &[f64]) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    let _ = nb;
    crate::team::map(m.n_cells(), FACES, |c| {
        let mut d = 0.0;
        for &f in m.mesh.cell_faces(c) {
            if own[f] == c {
                d += flux[f];
            } else if f < ni {
                d -= flux[f];
            }
        }
        d
    })
}

/// Interpolate a cell field to the faces linearly (boundary faces take the owner value).
pub fn interpolate(m: &FvMesh, v: &[f64]) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    crate::team::map(m.mesh.n_faces(), FACES, |f| {
        if f < m.n_internal() {
            m.weight[f] * v[own[f]] + (1.0 - m.weight[f]) * v[nb[f]]
        } else {
            v[own[f]]
        }
    })
}

/// Time discretisation of ∂φ/∂t.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TimeScheme {
    /// First order, implicit (backward) Euler.
    Euler,
    /// Second order, three-level backward differences (falls back to Euler on the first step,
    /// while there is no second old level). Assumes a constant time step.
    Bdf2,
}

/// Coefficients (c0, c1, c2) of ∂φ/∂t ≈ (c0 φ − c1 φ_old + c2 φ_oldold) / Δt for `scheme`,
/// given whether two old levels are available.
pub fn ddt_coefficients(scheme: TimeScheme, have_old_old: bool) -> (f64, f64, f64) {
    match (scheme, have_old_old) {
        (TimeScheme::Bdf2, true) => (1.5, 2.0, 0.5),
        _ => (1.0, 1.0, 0.0),
    }
}

/// Matrix of ∂/∂t ∫ φ dV on a moving mesh: like [`ddt`], with the old levels weighted by the
/// old cell volumes (`None` = the current volumes). With the mesh flux of
/// [`crate::simple::Simple::move_mesh`] this satisfies the space conservation law exactly.
pub fn ddt_moving(m: &FvMesh, phi: &ScalarField, dt: f64, scheme: TimeScheme, coef: f64, vol_old: Option<&[f64]>, vol_old_old: Option<&[f64]>) -> LduMatrix {
    let old = phi.old.as_ref().expect("ddt needs an old time level: call store_old first");
    let (c0, c1, c2) = ddt_coefficients(scheme, phi.old_old.is_some());
    let vol = m.mesh.cell_volumes();
    let v1 = vol_old.unwrap_or(vol);
    let v2 = vol_old_old.unwrap_or(v1);
    let mut a = LduMatrix::zeros(m);
    for c in 0..m.n_cells() {
        a.diag[c] = c0 * coef * vol[c] / dt;
        a.source[c] = c1 * coef * v1[c] / dt * old[c];
        if let Some(oo) = &phi.old_old {
            a.source[c] -= c2 * coef * v2[c] / dt * oo[c];
        }
    }
    a
}

/// Matrix of ∫ ∂φ/∂t dV, using the old levels stored in `phi` ([`ScalarField::store_old`]).
/// `coef` multiplies the term (density, or 1). Add it to the rest of the equation.
pub fn ddt(m: &FvMesh, phi: &ScalarField, dt: f64, scheme: TimeScheme, coef: f64) -> LduMatrix {
    let old = phi
        .old
        .as_ref()
        .expect("ddt needs an old time level: call store_old first");
    let (c0, c1, c2) = ddt_coefficients(scheme, phi.old_old.is_some());
    let vol = m.mesh.cell_volumes();
    let mut a = LduMatrix::zeros(m);
    for c in 0..m.n_cells() {
        let k = coef * vol[c] / dt;
        a.diag[c] = c0 * k;
        a.source[c] = c1 * k * old[c];
        if let Some(oo) = &phi.old_old {
            a.source[c] -= c2 * k * oo[c];
        }
    }
    a
}

#[cfg(test)]
mod tests {
    use super::limited;

    #[test]
    fn the_non_orthogonal_limit_caps_and_survives_nan() {
        assert_eq!(limited(5.0, 2.0, false), 5.0);
        // at most half the orthogonal part (NON_ORTH_LIMIT)
        assert_eq!(limited(5.0, -2.0, true), 1.0);
        assert_eq!(limited(-5.0, 2.0, true), -1.0);
        assert_eq!(limited(0.5, 2.0, true), 0.5);
        // a diverging run: NaN must pass through to the solver's finiteness check, not panic
        assert!(limited(f64::NAN, f64::NAN, true).is_nan());
        assert_eq!(limited(1.0, f64::NAN, true), 1.0);
    }
}
