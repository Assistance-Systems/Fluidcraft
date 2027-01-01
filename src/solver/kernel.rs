// SPDX-License-Identifier: AGPL-3.0-or-later
// The hot loops of the lattice Boltzmann step, written once for a float type `R`.
//
// `solver.rs` includes this file twice, into `mod k32` with `type R = f32` and into
// `mod k64` with `type R = f64`, so single and double precision share one source and the
// compiler sees concrete types (no generic float trait in the inner loops).

use super::eddies::relaxes;
use super::{chimera, eq_state_f64, from_cumulants, Bc, Relax, BODY, FLUID, IDX27, MAGIC, VEL, WALL};
use super::surface::{SurfLink, NO_SECOND};
use super::zones::{Law, ZoneTable};
use super::{is_solid, resolve, Face, Still};
use crate::geometry::Grid;
use crate::lattice::{Lattice, QMAX, W27_64, W64};
use rayon::prelude::*;

const W19: [R; 19] = {
    let mut t = [0.0 as R; 19];
    let mut i = 0;
    while i < 19 {
        t[i] = W64[i] as R;
        i += 1;
    }
    t
};

const W27: [R; 27] = {
    let mut t = [0.0 as R; 27];
    let mut i = 0;
    while i < 27 {
        t[i] = W27_64[i] as R;
        i += 1;
    }
    t
};

/// Lattice weight `i` of the velocity set `L`, in `R`.
#[inline(always)]
fn w<L: Lattice>(i: usize) -> R {
    if L::Q == 27 {
        W27[i]
    } else {
        W19[i]
    }
}

/// Relaxation parameters in the working precision.
#[derive(Clone, Copy)]
struct Rx {
    wp: R,
    wm: R,
    tau0: R,
    cs2: R,
    les: bool,
    inc: bool,
}

impl Rx {
    fn of(r: &Relax) -> Rx {
        Rx { wp: r.wp as R, wm: r.wm as R, tau0: r.tau0 as R, cs2: r.cs2 as R, les: r.les, inc: r.inc }
    }
}

/// Shifted second-order equilibrium for a compile-time velocity set.
#[inline(always)]
fn geq_t<L: Lattice>(i: usize, drho: R, rho: R, u: [R; 3], usq: R) -> R {
    let c = L::C[i];
    let cu = c[0] as R * u[0] + c[1] as R * u[1] + c[2] as R * u[2];
    let wi = w::<L>(i);
    wi * drho + wi * rho * (3.0 * cu + 4.5 * cu * cu - 1.5 * usq)
}

/// Density used in the equilibrium momentum flux and the velocity from momentum density.
#[inline(always)]
fn eq_state(rho: R, j: [R; 3], inc: bool) -> (R, [R; 3]) {
    if inc {
        (1.0, j)
    } else {
        let inv = 1.0 / rho;
        (rho, [j[0] * inv, j[1] * inv, j[2] * inv])
    }
}

#[inline(always)]
fn omega_minus(tau: R, lambda: R) -> R {
    1.0 / (lambda / (tau - 0.5) + 0.5)
}

#[inline(always)]
fn local_relax(k: &Kernel, idx: usize) -> Rx {
    let mut r = k.relax;
    if !k.nu_extra.is_empty() {
        let e = k.nu_extra[idx] as R;
        if e > 0.0 {
            r.tau0 += 3.0 * e;
            r.wp = 1.0 / r.tau0;
            r.wm = omega_minus(r.tau0, MAGIC as R);
        }
    }
    r
}

/// Everything a step reads besides the populations.
pub(super) struct Ctx<'a> {
    pub(super) grid: Grid,
    pub(super) faces: [[Face; 2]; 3],
    pub(super) flags: &'a [u8],
    pub(super) bnd: &'a [u32],
    pub(super) qs: &'a [[f32; QMAX]],
    pub(super) mirror: &'a [[u8; QMAX]; 8],
    pub(super) relax: Relax,
    pub(super) uv: &'a [[[f32; 3]; QMAX]],
    /// Whether a wall moves (walls.rs).
    pub(super) moving: bool,
    /// Whether no wall may make or lose fluid ([`seal`]): where the fluid carries something.
    pub(super) tight: bool,
    pub(super) nu_extra: &'a [f32],
    pub(super) ramp: f64,
    pub(super) bcs: &'a [Bc],
    /// The point moments are taken about, in cell indices of this grid (may be fractional).
    pub(super) moment_ref: [f64; 3],
    /// What acts on the fluid, where something does.
    pub(super) zones: &'a ZoneTable,
    /// How fast the mean of the strain goes along (eddies.rs).
    pub(super) follows: f64,
}

struct Kernel<'a> {
    src: &'a [R],
    flags: &'a [u8],
    bnd: &'a [u32],
    qs: &'a [[f32; QMAX]],
    mirror: &'a [[u8; QMAX]; 8],
    relax: Rx,
    uv: &'a [[[f32; 3]; QMAX]],
    moving: bool,
    tight: bool,
    nu_extra: &'a [f32],
    ramp: R,
    zones: &'a ZoneTable,
    follows: f64,
}

/// One time step from `src` into `dst`; returns the force on measured bodies and its moment
/// about `c.moment_ref` (lattice units, lever arms in cells). Each wall link's force lies
/// along its lattice direction, so the fluid cell's centre is as good a lever as the wall
/// point on that link. `steady` has the mean of the strain in each cell, or nothing where the eddies go by all of it.
pub(super) fn step<L: Lattice>(c: &Ctx, src: &[R], dst: &mut [R], steady: &mut [[f32; 6]]) -> ([f64; 3], [f64; 3]) {
    let g = c.grid;
    let (nx, ny, nz) = (g.nx, g.ny, g.nz);
    let nxy = nx * ny;
    let dims = g.dims();
    let faces = c.faces;
    let sym = faces.map(|f| [f[0] == Face::Symmetry, f[1] == Face::Symmetry]);
    let k = Kernel {
        src,
        flags: c.flags,
        bnd: c.bnd,
        qs: c.qs,
        mirror: c.mirror,
        relax: Rx::of(&c.relax),
        uv: c.uv,
        moving: c.moving,
        tight: c.tight,
        nu_extra: c.nu_extra,
        ramp: c.ramp as R,
        zones: c.zones,
        follows: c.follows,
    };
    let flags = c.flags;
    let mr = c.moment_ref;
    // (the means of each row, or none in any)
    let mut means: Vec<&mut [[f32; 6]]> = steady.chunks_mut(nx).collect();
    means.resize_with(ny * nz, Default::default);

    let rows: Vec<([f64; 3], [f64; 3])> = dst
        .par_chunks_mut(nx * L::Q)
        .zip(means)
        .enumerate()
        .map(|(row, (out_row, means))| {
            let (y, z) = (row % ny, row / ny);
            let mut f = [0f64; 3];
            let mut t = [0f64; 3];
            let ys = [((y + 1) % ny) * nx, y * nx, ((y + ny - 1) % ny) * nx];
            let zs = [((z + 1) % nz) * nxy, z * nxy, ((z + nz - 1) % nz) * nxy];
            let row_edge = (sym[1][0] && y == 0) || (sym[1][1] && y == ny - 1) || (sym[2][0] && z == 0) || (sym[2][1] && z == nz - 1);
            for x in 0..nx {
                let idx = x + y * nx + z * nxy;
                if flags[idx] != FLUID {
                    continue;
                }
                let out = &mut out_row[x * L::Q..x * L::Q + L::Q];
                let edge = row_edge || (sym[0][0] && x == 0) || (sym[0][1] && x == nx - 1);
                let mut fc = [0f64; 3];
                if edge {
                    let p = [x, y, z];
                    update::<L, _>(&k, idx, out, means.get_mut(x), &mut fc, |i, s| resolve(dims, &faces, p, L::C[i], s));
                } else {
                    let xs = [(x + 1) % nx, x, (x + nx - 1) % nx];
                    update::<L, _>(&k, idx, out, means.get_mut(x), &mut fc, |i, s| {
                        let c = L::C[i];
                        (xs[(1 - s * c[0]) as usize] + ys[(1 - s * c[1]) as usize] + zs[(1 - s * c[2]) as usize], 0)
                    });
                }
                if k.bnd[idx] != u32::MAX {
                    let r = [x as f64 - mr[0], y as f64 - mr[1], z as f64 - mr[2]];
                    for a in 0..3 {
                        f[a] += fc[a];
                    }
                    t[0] += r[1] * fc[2] - r[2] * fc[1];
                    t[1] += r[2] * fc[0] - r[0] * fc[2];
                    t[2] += r[0] * fc[1] - r[1] * fc[0];
                }
            }
            (f, t)
        })
        .collect();

    pressure_faces::<L>(c, dst);
    // row by row: summed on the threads, the last digits followed which of them took what
    rows.iter().fold(([0.0; 3], [0.0; 3]), |a, b| (std::array::from_fn(|k| a.0[k] + b.0[k]), std::array::from_fn(|k| a.1[k] + b.1[k])))
}

/// Pressure faces: ρ = 1, velocity and stress extrapolated from the interior partner.
fn pressure_faces<L: Lattice>(c: &Ctx, dst: &mut [R]) {
    for bc in c.bcs {
        let ib = bc.inner * L::Q;
        let ob = bc.idx * L::Q;
        if is_solid(c.flags[bc.inner]) {
            for i in 0..L::Q {
                dst[ob + i] = 0.0;
            }
            continue;
        }
        let mut gi = [0.0 as R; QMAX];
        gi[..L::Q].copy_from_slice(&dst[ib..ib + L::Q]);
        let (mut drho, mut j) = (0.0 as R, [0.0 as R; 3]);
        for i in 0..L::Q {
            drho += gi[i];
            for a in 0..3 {
                j[a] += L::C[i][a] as R * gi[i];
            }
        }
        let rho = 1.0 + drho;
        let (ren, un) = eq_state(rho, j, c.relax.inc);
        let usqn = un[0] * un[0] + un[1] * un[1] + un[2] * un[2];
        // regularised non-equilibrium part (Latt et al. 2008): rebuild f_neq from the
        // neighbour's stress tensor only, which filters the non-hydrodynamic modes that make
        // plain extrapolation unstable at low viscosity
        let mut p = [0.0 as R; 6];
        for i in 1..L::Q {
            let ne = gi[i] - geq_t::<L>(i, drho, ren, un, usqn);
            let (cx, cy, cz) = (L::C[i][0] as R, L::C[i][1] as R, L::C[i][2] as R);
            p[0] += cx * cx * ne;
            p[1] += cy * cy * ne;
            p[2] += cz * cz * ne;
            p[3] += cx * cy * ne;
            p[4] += cx * cz * ne;
            p[5] += cy * cz * ne;
        }
        let tr = (p[0] + p[1] + p[2]) / 3.0;
        for i in 0..L::Q {
            let (cx, cy, cz) = (L::C[i][0] as R, L::C[i][1] as R, L::C[i][2] as R);
            let qp = cx * cx * p[0] + cy * cy * p[1] + cz * cz * p[2] + 2.0 * (cx * cy * p[3] + cx * cz * p[4] + cy * cz * p[5]) - tr;
            dst[ob + i] = geq_t::<L>(i, 0.0, 1.0, un, usqn) + w::<L>(i) * 4.5 * qp;
        }
    }
}

/// Pressure faces with fluid at rest outside, link by link: what would go out along a link comes back along it, turned round and with the
/// other sign, and with it twice the even part of the equilibrium at the face (Ginzburg, Verhaeghe & d'Humières, Commun. Comput. Phys. 3
/// (2008) 427-478, "anti-bounce-back"). The face, midway between the cells, then has the pressure it is given, and as much goes through it as
/// that takes. In a fluid at rest no unrest can grow so, whatever faces and walls meet at the edges: turning round and changing sign keep
/// Σ f²/w as it is, and a collision makes it no larger.
///
/// * What goes out leaves with the velocity it has, at the pressure of the fluid outside.
/// * What comes in comes straight in, and has the pressure that is left when it has got its speed: p + ρu²/2 is the same all the way from
///   outside (McGrattan et al., Fire Dynamics Simulator Technical Reference Guide, NIST SP 1018, section 4.6.1).
/// * What is off the equilibrium goes out with a stream. In a stream a collision makes Σ (f - e)²/e no larger, where e is the equilibrium that has
///   its speed. As much off with the other sign is more of that in a link that comes back against the stream than in the one that goes out with
///   it, and small waves along the face would grow, by 4 % a step where fluid goes out with 0.1. So only e(back)/e(out) of it comes back, for the
///   speed across the face. That along it would make a force of what is sheared there.
/// * A link that goes aslant crosses the face half-way between the cell that it leaves and the one inside of where it goes. The equilibrium
///   there is that of the mean of both velocities, and the push of the stream across the face, 3wρu², the mean of both. (With those of the cell
///   it leaves, the edge of a stream would be pushed towards its middle as it goes out. What goes along the face goes out with that cell's
///   velocity all the same, as it must where it goes one way in one cell and the other way in the next.)
///
/// (The velocity of the cell inside for the one outside, as in [`pressure_faces`], will not do here. The pressure beside the face is then wrong by
/// ρ dx²/dt times what the stream along the face takes in or leaves. Smoke that rises there takes in air all the way up, and is drawn to the
/// face as to a wall, where the cells are large with as much force as lifts it.)
///
/// The cells outside get populations that no link asks for besides, so that the sums of all of them are the density at the face and the
/// velocity there: across it that with which the fluid goes through.
pub(super) fn still_faces<L: Lattice>(s: &Still, f: &mut [R]) {
    let inside: &[R] = f;
    let outside: Vec<[R; QMAX]> = s.bcs.par_iter().with_min_len(128).map(|bc| still_cell::<L>(s, inside, bc)).collect();
    for (bc, g) in s.bcs.iter().zip(&outside) {
        f[bc.idx * L::Q..][..L::Q].copy_from_slice(&g[..L::Q]);
    }
}

/// What a cell of [`still_faces`] holds.
fn still_cell<L: Lattice>(s: &Still, f: &[R], bc: &Bc) -> [R; QMAX] {
    let dims = s.grid.dims();
    let (at, inner) = (s.grid.coords3(bc.idx), s.grid.coords3(bc.inner));
    // (the way out: along one axis, or where faces meet along two or three)
    let way: [R; 3] = std::array::from_fn(|a| at[a] as R - inner[a] as R);
    let part = 1.0 / (way[0] * way[0] + way[1] * way[1] + way[2] * way[2]);
    let velocity = |cell: usize, mirrored: usize| -> [R; 3] {
        let (mut drho, mut j) = (0.0 as R, [0.0 as R; 3]);
        for (i, f) in f[cell * L::Q..][..L::Q].iter().enumerate() {
            drho += f;
            for a in 0..3 {
                j[a] += L::C[i][a] as R * f;
            }
        }
        let (_, u) = eq_state(1.0 + drho, j, s.inc);
        std::array::from_fn(|a| if mirrored >> a & 1 == 1 { -u[a] } else { u[a] })
    };
    let beside = (!is_solid(s.flags[bc.inner])).then(|| velocity(bc.inner, 0));
    // the fluid at the face where it has the velocity u: how much more of it than at rest, its density in the flow of momentum, u
    let face = |u: [R; 3]| {
        let goes = way[0] * u[0] + way[1] * u[1] + way[2] * u[2];
        if goes > 0.0 {
            return (0.0, 1.0, u);
        }
        let u = way.map(|w| w * goes * part);
        let less = -1.5 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
        (less, if s.inc { 1.0 } else { 1.0 + less }, u)
    };
    // its equilibrium along link i and along the link the other way, and the sum of both
    let equilibrium = |i: usize, u: [R; 3]| {
        let (less, re, u) = face(u);
        let usq = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
        (geq_t::<L>(i, less, re, u, usq), geq_t::<L>(L::OPP[i], less, re, u, usq))
    };
    let both = |i: usize, u: [R; 3]| {
        let (one, other) = equilibrium(i, u);
        one + other
    };
    let across = |u: [R; 3]| {
        let goes = part * (way[0] * u[0] + way[1] * u[1] + way[2] * u[2]);
        way.map(|w| w * goes)
    };
    let (mut back, mut goes) = ([None; QMAX], 0.0 as R);
    for i in 1..L::Q {
        let (cell, mirrored) = resolve(dims, s.faces, at, L::C[i], 1);
        if s.flags[cell] == FLUID {
            let out = f[cell * L::Q + s.mirror[mirrored][L::OPP[i]] as usize];
            let own = velocity(cell, mirrored);
            let next = beside.unwrap_or(own);
            let between: [R; 3] = std::array::from_fn(|a| 0.5 * (own[a] + next[a]));
            // (twice the even part of the equilibrium at the face)
            let even = both(i, own) + 0.5 * (both(i, across(next)) - both(i, across(own)));
            // (the share that does not come back of what is off the equilibrium)
            let (returned, sent) = equilibrium(i, across(between));
            let lost = ((sent - returned) / (w::<L>(i) + sent)).max(0.0);
            let comes = even - out + lost * (out - equilibrium(i, between).1);
            back[i] = Some(comes);
            goes += out - comes;
        }
    }
    let mut own = [0.0 as R; QMAX];
    let (less, re, u) = beside.map_or((0.0, 1.0, [0.0; 3]), face);
    let across = part * (goes - (way[0] * u[0] + way[1] * u[1] + way[2] * u[2]));
    let u: [R; 3] = std::array::from_fn(|a| u[a] + way[a] * across);
    let usq = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    for i in 0..L::Q {
        own[i] = geq_t::<L>(i, less, re, u, usq);
    }
    for i in 1..L::Q {
        if let Some(back) = back[i] {
            let more = back - own[i];
            own[i] = back;
            own[L::OPP[i]] += more;
            own[0] -= 2.0 * more;
        }
    }
    own
}

/// Density and velocity of one cell's populations, computed in `R`.
pub(super) fn moments(c: &[[i32; 3]], s: &[R], inc: bool) -> (f64, [f64; 3]) {
    let (mut drho, mut j) = (0.0 as R, [0.0 as R; 3]);
    for (i, v) in s.iter().enumerate() {
        drho += *v;
        for a in 0..3 {
            j[a] += c[i][a] as R * *v;
        }
    }
    let rho = 1.0 + drho;
    eq_state_f64(rho as f64, j.map(|v| v as f64), inc)
}

/// What population `i` of cell `idx` gains as it bounces back half a cell away from a wall that moves with the velocity
/// of that link.
#[inline(always)]
fn push<L: Lattice>(k: &Kernel, idx: usize, i: usize) -> R {
    let u = k.uv[k.bnd[idx] as usize][i];
    let c = L::C[i];
    let cu = (c[0] as R * u[0] as R + c[1] as R * u[1] as R + c[2] as R * u[2] as R) * k.ramp;
    6.0 * w::<L>(i) * cu
}

#[inline(always)]
fn update<L: Lattice, F: Fn(usize, i32) -> (usize, usize)>(k: &Kernel, idx: usize, out: &mut [R], mean: Option<&mut [f32; 6]>, force: &mut [f64; 3], nbr: F) {
    let (src, flags, mirror) = (k.src, k.flags, k.mirror);
    let base = idx * L::Q;
    let mut g = [0.0 as R; QMAX];
    g[0] = src[base];
    if k.bnd[idx] == u32::MAX {
        // no wall links: plain pull-streaming
        for i in 1..L::Q {
            let (nb, mask) = nbr(i, -1);
            debug_assert!(nb * L::Q + L::Q <= src.len());
            // SAFETY: `nbr` always returns an in-range cell index and mirror entries are < Q
            g[i] = unsafe { *src.get_unchecked(nb * L::Q + *mirror.get_unchecked(mask).get_unchecked(i) as usize) };
        }
        meet::<L>(k, idx, &g, out, mean);
        return;
    }
    let mut made = 0.0 as R;
    for i in 1..L::Q {
        let (nb, mask) = nbr(i, -1);
        let fl = flags[nb];
        if fl == VEL {
            // velocity bounce-back: a wall moving with the prescribed velocity
            g[i] = src[base + L::OPP[i]] + push::<L>(k, idx, i);
        } else if fl == WALL || fl == BODY {
            // population i arrives from a wall: interpolated bounce-back (surface_m below and surface.wgsl repeat the expression)
            let d = L::OPP[i];
            let q = k.qs[k.bnd[idx] as usize][d] as R;
            let gd = src[base + d];
            let mut v = if q < 0.5 {
                let (nb2, m2) = nbr(i, 1);
                let f2 = flags[nb2];
                if is_solid(f2) || f2 == VEL {
                    gd
                } else {
                    2.0 * q * gd + (1.0 - 2.0 * q) * src[nb2 * L::Q + mirror[m2][d] as usize]
                }
            } else {
                let a = 0.5 / q;
                a * gd + (1.0 - a) * src[base + i]
            };
            made += v - gd;
            if k.moving {
                // the wall takes the fluid with it (walls.rs)
                v += push::<L>(k, idx, i) * if q < 0.5 { 1.0 } else { 0.5 / q };
            }
            g[i] = v;
            if fl == BODY {
                // momentum exchange of the shifted populations, without the constant 2 w_d: that is the
                // force of the reference pressure, which sums to zero over a closed body but pushes a body
                // the domain cuts with it (gauge pressure, as surface_m and lbm.wgsl count)
                let m = (gd + v) as f64;
                force[0] += L::C[d][0] as f64 * m;
                force[1] += L::C[d][1] as f64 * m;
                force[2] += L::C[d][2] as f64 * m;
            }
        } else {
            g[i] = src[nb * L::Q + mirror[mask][i] as usize];
        }
    }
    if k.tight && made != 0.0 {
        seal::<L>(&mut g, made);
    }
    meet::<L>(k, idx, &g, out, mean);
}

/// Take the fluid that the walls have made in a cell out of it, `made` of it, as fluid that goes along with what comes into the cell, `g`.
///
/// What comes back along a link from a wall is found between what went to the wall there and what else goes along that link, so that the
/// wall is where it lies and not midway between two cells. But then it is not as much as went: where the pressure has a slope towards the
/// wall, or gas rises from it, a little fluid is made or lost in every step. The stream of plain fluid evens that out. What the fluid
/// carries would go into the wall with it, or come out of it: a fourth of the fuel of a burner went back into the burner.
#[inline(always)]
fn seal<L: Lattice>(g: &mut [R; QMAX], made: R) {
    let mut j = [0.0 as R; 3];
    for i in 1..L::Q {
        for a in 0..3 {
            j[a] += L::C[i][a] as R * g[i];
        }
    }
    for i in 0..L::Q {
        let c = L::C[i];
        g[i] -= made * w::<L>(i) * (1.0 + 3.0 * (c[0] as R * j[0] + c[1] as R * j[1] + c[2] as R * j[2]));
    }
}

/// The collision of cell `idx`, and what acts on its fluid.
#[inline(always)]
fn meet<L: Lattice>(k: &Kernel, idx: usize, g: &[R; QMAX], out: &mut [R], mean: Option<&mut [f32; 6]>) {
    let r = local_relax(k, idx);
    let law = k.zones.at(idx);
    if L::Q == 27 {
        collide_cumulant(g, &r, law, out, mean, k.follows);
    } else {
        collide(g, &r, out, mean, k.follows);
        if let Some(law) = law {
            accelerate::<L>(g, r.inc, law, out);
        }
    }
}

/// Accelerate the fluid of a cell that came in as `g` and has collided into `out` by the force of
/// `law`: the populations gain what the equilibrium gains from the velocity before to the one
/// after (zones.rs).
fn accelerate<L: Lattice>(g: &[R; QMAX], inc: bool, law: &Law, out: &mut [R]) {
    let (rho, v) = moments(L::C, &g[..L::Q], inc);
    let u = law.meet(v);
    let f = law.force(u).map(|x| x as R);
    let u = u.map(|x| x as R);
    let rho = if inc { 1.0 } else { rho as R };
    let uf = u[0] * f[0] + u[1] * f[1] + u[2] * f[2];
    for i in 0..L::Q {
        let c = L::C[i];
        let cu = c[0] as R * u[0] + c[1] as R * u[1] + c[2] as R * u[2];
        let cf = c[0] as R * f[0] + c[1] as R * f[1] + c[2] as R * f[2];
        out[i] += w::<L>(i) * rho * (3.0 * cf + 9.0 * cu * cf - 3.0 * uf);
    }
}

#[inline(always)]
fn collide(g: &[R; QMAX], r: &Rx, out: &mut [R], mean: Option<&mut [f32; 6]>, follows: f64) {
    // moments, written out per direction pair (see lattice::C for the ordering)
    let mut drho = 0.0 as R;
    for v in g.iter() {
        drho += v;
    }
    let d = |i: usize| g[i] - g[i + 1];
    let jx = d(1) + d(7) + d(9) + d(11) + d(13);
    let jy = d(3) + d(7) - d(9) + d(15) + d(17);
    let jz = d(5) + d(11) - d(13) + d(15) - d(17);
    let rho = 1.0 + drho;
    let (re, u) = eq_state(rho, [jx, jy, jz], r.inc);
    let usq = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
    // c·u for the first direction of each pair (1, 3, …, 17)
    let cu = [u[0], u[1], u[2], u[0] + u[1], u[0] - u[1], u[0] + u[2], u[0] - u[2], u[1] + u[2], u[1] - u[2]];
    const WP: [R; 9] = [W19[1], W19[3], W19[5], W19[7], W19[9], W19[11], W19[13], W19[15], W19[17]];
    let mut eqp = [0.0 as R; 9];
    let mut eqm = [0.0 as R; 9];
    for p in 0..9 {
        eqp[p] = WP[p] * drho + WP[p] * re * (4.5 * cu[p] * cu[p] - 1.5 * usq);
        eqm[p] = WP[p] * re * 3.0 * cu[p];
    }
    let eq0 = W19[0] * drho - W19[0] * re * 1.5 * usq;
    let (wp, wm) = if r.les {
        // non-equilibrium stress Π = Σ c c (f - f_eq) = Σ_pairs 2 c c n⁺
        let mut n = [0.0 as R; 9];
        for p in 0..9 {
            n[p] = 2.0 * (0.5 * (g[2 * p + 1] + g[2 * p + 2]) - eqp[p]);
        }
        let pxx = n[0] + n[3] + n[4] + n[5] + n[6];
        let pyy = n[1] + n[3] + n[4] + n[7] + n[8];
        let pzz = n[2] + n[5] + n[6] + n[7] + n[8];
        let pxy = n[3] - n[4];
        let pxz = n[5] - n[6];
        let pyz = n[7] - n[8];
        let pn = (pxx * pxx + pyy * pyy + pzz * pzz + 2.0 * (pxy * pxy + pxz * pxz + pyz * pyz)).sqrt();
        let t3 = (pxx + pyy + pzz) / 3.0;
        let tau = match mean {
            None => 0.5 * (r.tau0 + (r.tau0 * r.tau0 + 18.0 * std::f64::consts::SQRT_2 as R * r.cs2 * pn / rho).sqrt()),
            Some(mean) => relaxes(r.tau0 as f64, r.cs2 as f64, rho as f64, pn as f64, [pxx - t3, pyy - t3, pzz - t3, pxy, pxz, pyz].map(|v| v as f64), mean, follows) as R,
        };
        // LES runs are under-resolved by definition and sit close to τ = 1/2, so they use the
        // regularised collision (Latt & Chopard 2006): the non-equilibrium part is rebuilt from
        // the stress tensor alone, which removes the non-hydrodynamic modes that otherwise
        // grow into grid-scale noise
        // only the deviatoric stress is kept: the trace (bulk) part relaxes in one step, which
        // damps pressure waves without touching the incompressible flow
        let k = 1.0 - 1.0 / tau;
        let qp = [
            pxx - t3,
            pyy - t3,
            pzz - t3,
            pxx + pyy + 2.0 * pxy - 2.0 * t3,
            pxx + pyy - 2.0 * pxy - 2.0 * t3,
            pxx + pzz + 2.0 * pxz - 2.0 * t3,
            pxx + pzz - 2.0 * pxz - 2.0 * t3,
            pyy + pzz + 2.0 * pyz - 2.0 * t3,
            pyy + pzz - 2.0 * pyz - 2.0 * t3,
        ];
        out[0] = eq0;
        for p in 0..9 {
            let ne = k * WP[p] * 4.5 * qp[p];
            out[2 * p + 1] = eqp[p] + eqm[p] + ne;
            out[2 * p + 2] = eqp[p] - eqm[p] + ne;
        }
        return;
    } else {
        (r.wp, r.wm)
    };
    out[0] = g[0] - wp * (g[0] - eq0);
    for p in 0..9 {
        let (i, k) = (2 * p + 1, 2 * p + 2);
        let a = wp * (0.5 * (g[i] + g[k]) - eqp[p]);
        let b = wm * (0.5 * (g[i] - g[k]) - eqm[p]);
        out[i] = g[i] - a - b;
        out[k] = g[k] - a + b;
    }
}

/// Cumulant collision on D3Q27 (Geier, Schönherr, Pasquali & Krafczyk 2015, "The cumulant
/// lattice Boltzmann equation in three dimensions: theory and validation").
///
/// Populations go to central moments by the chimera transform (z, then y, then x), from there
/// to cumulants. The deviatoric second-order cumulants relax with ω = 1/τ (the shear
/// viscosity), the trace with ω = 1 (bulk viscosity ν/… damped quickly), and every cumulant of
/// order three and higher is set to its equilibrium value, zero. Because cumulants are
/// statistically independent, removing the higher ones does not feed back into the
/// hydrodynamic ones, which is what keeps the scheme stable close to τ = 1/2. The transform runs
/// in double precision in both storage precisions, so the shifted storage needs no special
/// well-conditioned form.
///
/// Where something acts on the fluid (`law`), all of it is accelerated by the force after the
/// collision: the central moments stay, about the velocity it then has (zones.rs).
#[inline(always)]
fn collide_cumulant(g: &[R; QMAX], r: &Rx, law: Option<&Law>, out: &mut [R], mean: Option<&mut [f32; 6]>, follows: f64) {
    let mut f = [[[0f64; 3]; 3]; 3];
    let (mut rho, mut j) = (0f64, [0f64; 3]);
    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                let i = IDX27[a][b][c];
                let v = g[i] as f64 + W27[i] as f64;
                f[a][b][c] = v;
                rho += v;
                j[0] += (a as f64 - 1.0) * v;
                j[1] += (b as f64 - 1.0) * v;
                j[2] += (c as f64 - 1.0) * v;
            }
        }
    }
    let u = j.map(|v| v / rho);

    // populations → central moments k[α][β][γ] (α, β, γ = order in x, y, z)
    for a in 0..3 {
        for b in 0..3 {
            let (k0, k1, k2) = chimera(f[a][b][0], f[a][b][1], f[a][b][2], u[2]);
            f[a][b] = [k0, k1, k2];
        }
    }
    for a in 0..3 {
        for c in 0..3 {
            let (k0, k1, k2) = chimera(f[a][0][c], f[a][1][c], f[a][2][c], u[1]);
            (f[a][0][c], f[a][1][c], f[a][2][c]) = (k0, k1, k2);
        }
    }
    for b in 0..3 {
        for c in 0..3 {
            let (k0, k1, k2) = chimera(f[0][b][c], f[1][b][c], f[2][b][c], u[0]);
            (f[0][b][c], f[1][b][c], f[2][b][c]) = (k0, k1, k2);
        }
    }
    let k = &mut f;

    // second order: shear and bulk parts
    let (k200, k020, k002) = (k[2][0][0], k[0][2][0], k[0][0][2]);
    let mut w1 = 1.0 / r.tau0 as f64;
    if r.les {
        // what the eddies add, from the deviatoric non-equilibrium stress (eddies.rs)
        let t = (k200 + k020 + k002) / 3.0;
        let (dxx, dyy, dzz) = (k200 - t, k020 - t, k002 - t);
        let (pxy, pxz, pyz) = (k[1][1][0], k[1][0][1], k[0][1][1]);
        let pn = (dxx * dxx + dyy * dyy + dzz * dzz + 2.0 * (pxy * pxy + pxz * pxz + pyz * pyz)).sqrt();
        let t0 = r.tau0 as f64;
        let tau = match mean {
            None => 0.5 * (t0 + (t0 * t0 + 18.0 * std::f64::consts::SQRT_2 * r.cs2 as f64 * pn / rho).sqrt()),
            Some(mean) => relaxes(t0, r.cs2 as f64, rho, pn, [dxx, dyy, dzz, pxy, pxz, pyz], mean, follows),
        };
        w1 = 1.0 / tau;
    }
    let w2 = 1.0;
    let mxxmyy = (1.0 - w1) * (k200 - k020);
    let mxxmzz = (1.0 - w1) * (k200 - k002);
    let trace = k200 + k020 + k002;
    let trace = trace + w2 * (rho - trace);
    let c200 = (mxxmyy + mxxmzz + trace) / 3.0;
    let c020 = (trace + mxxmzz - 2.0 * mxxmyy) / 3.0;
    let c002 = (trace + mxxmyy - 2.0 * mxxmzz) / 3.0;
    let c110 = (1.0 - w1) * k[1][1][0];
    let c101 = (1.0 - w1) * k[1][0][1];
    let c011 = (1.0 - w1) * k[0][1][1];

    let u = match law {
        None => u,
        Some(law) => law.after(law.meet(u)),
    };
    let m = from_cumulants(rho, [c200, c020, c002, c110, c101, c011], u);
    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                let i = IDX27[a][b][c];
                out[i] = (m[a][b][c] - W27[i] as f64) as R;
            }
        }
    }
}

/// Gauge momentum exchange `gd + v` of one wall link, from the populations a step reads: the expression of
/// `update`, summed here in double precision, without what the motion of the wall adds
/// ([`super::Solver::wall_push`]). Zero for a cell the step skips. `surface.wgsl` is the same expression on the
/// GPU.
#[allow(clippy::unnecessary_cast)] // a cast in one of the two precisions
pub(super) fn surface_m<L: Lattice>(src: &[R], flags: &[u8], l: &SurfLink) -> f64 {
    let cell = l.cell as usize;
    if flags[cell] != FLUID {
        return 0.0;
    }
    let gd = src[cell * L::Q + l.d as usize];
    let v = if l.k2 == NO_SECOND {
        gd
    } else {
        let x = src[l.other as usize * L::Q + l.k2 as usize];
        let q = l.q as R;
        if q < 0.5 {
            2.0 * q * gd + (1.0 - 2.0 * q) * x
        } else {
            let a = 0.5 / q;
            a * gd + (1.0 - a) * x
        }
    };
    gd as f64 + v as f64
}
