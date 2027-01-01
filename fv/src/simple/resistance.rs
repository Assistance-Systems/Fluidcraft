// SPDX-License-Identifier: AGPL-3.0-or-later
//! Bodies that stand in the flow and hold it back: filters, heat exchangers, nets, plants, what has not melted yet
//! ([`MomentumSource::resists`]).
//!
//! In such a body the pressure falls by the resistance R u along the way, and at its edge that ends at once. The value of the pressure on a face
//! there does not lie halfway between those in the two cells: all of the fall is on the body's side. A solver that takes the mean pushes the
//! last cell outside the body with half of what belongs to the first cell inside it. On even boxes, with a resistance that takes ten times
//! ρu² over a cell, the velocities of the cells beside the edge were 37 % off and the pressure drop over six cells was 10 % too small, up to
//! 0.14.0; on prisms the velocities were 100 % off, and up to 35 times too large in a tight filter.
//!
//! So the force goes to the cells and the faces as the pressure does, as what it makes the pressure fall by along the way over every face
//! ([`super::ways`]), each cell's part up to the face. Two things follow for the solver.
//!
//! * What the body does to the fluid goes by the flow through the faces. That is the flow that the pressure equation makes continuous, and
//!   over a face it falls short of the velocities in the cells by just what is wrong with those ([`velocity_in`]).
//! * The velocity of a cell is held to the one that the fluxes make in it, as strongly as the body holds the fluid
//!   ([`Resistance::hold`]). A cell's own velocity could be anything otherwise: the force would not know of it.
//!
//! And in a tight body, where the pressure is many times what drives the flow, whatever an iteration takes from somewhere else than the
//! new pressure and the new fluxes comes back as a flow of its own:
//!
//! * The velocities of the cells are what the fluxes made them, and taking them to the faces again would only smear the fluxes: the slopes
//!   of the first cells inside have the free fluid outside in them. So the part of a cell's velocity that holds it to the fluxes goes to a
//!   face as the flux there, and so does the resistance, both with the new one ([`Resistance::with_the_new_flux`]). In a tight body that
//!   leaves Darcy's law, and nothing of the iteration before.
//! * The rest of a cell's momentum goes to the faces with their own latest flux as well ([`Held::carry`]). What the cells' velocities gave
//!   of it instead is a resistance below nothing for what goes one way through a face and back through the next, and in a honeycomb, which
//!   holds that back least of all, such a flow grew by a hundredth in every iteration.
//! * A new flux meets at once as much of the body as the iteration needs to settle ([`on_the_way`]), and the cells feel what the pressure has
//!   got of it, not what the body asks of the new fluxes ([`Resistance::met`]). The difference threw the free cells beside a tight body.
//! * Where the way between two cells does not go straight through their face, a part of the pressure's push goes by the slopes in the cells.
//!   These are taken of what the pressure leaves when the bodies have got theirs of it ([`slanted`]), or a filter of short prisms or long
//!   tetrahedra is lost.

use super::ways::Ways;
use super::Simple;
use crate::field::{Bc, ScalarField};
use crate::sources::{MomentumSource, SourceContext};
use crate::{grad, ops, FvMesh, V3};
use fluidcraft_mesh::geom::{dot, sub};

/// The bodies' resistance in one iteration, per unit volume over the reference density (per unit mass where the density is constant).
pub(super) struct Resistance {
    /// The volume fluxes of the iteration before.
    pub flux: Vec<f64>,
    /// The velocity that they make in every cell.
    velocity: Vec<V3>,
    /// The force on the fluid at that velocity.
    force: Vec<V3>,
    /// How the force changes with the velocity, −R: xx, yy, zz, xy, xz and yz of R, 1/s.
    matrix: Vec<[f64; 6]>,
    /// How strongly the velocity is held to that of the fluxes in the momentum equation of each component, 1/s.
    hold: [Vec<f64>; 3],
    /// How much of the pressure the body takes along the way from the centre of a face's owner and of its neighbour to the face, from a flux
    /// that is over what the velocity in the cell gives, per flux.
    against: Vec<[f64; 2]>,
    /// As much of that as a new flux has to meet at once for the iteration to settle.
    at_once: Vec<[f64; 2]>,
}

/// The part of the velocities without the push of the pressure, HbyA, that holds them to those of the fluxes.
pub(super) struct Held<'a> {
    /// Its share of the diagonal of the momentum equation, for every cell.
    pub share: Vec<f64>,
    /// The velocities of the fluxes.
    pub velocity: &'a [V3],
    /// The share of what else is in the momentum equation that does not go to the faces with older fluxes anyway.
    pub rest: Vec<f64>,
}

impl Held<'_> {
    /// Let the fluxes carry their own momentum in a body, and what the relaxation keeps of the latest velocity, `keeps`, in a run in time.
    /// `over` is what the latest fluxes have over the velocities of the cells taken to the faces, and `hbya` the flux without the push of the
    /// pressure.
    pub fn carry(&self, m: &FvMesh, keeps: f64, over: &[f64], hbya: &mut [f64]) {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        for (f, over) in over.iter().enumerate() {
            let (w, p, n) = (m.share_of_way(f), own[f], nb[f]);
            let mean = |x: &[f64]| w * x[p] + (1.0 - w) * x[n];
            hbya[f] += (keeps * (1.0 - mean(&self.share)) + self.share[p].min(self.share[n]) * mean(&self.rest)) * over;
        }
    }
}

/// The velocity that the fluxes `flux` through the faces of the cell `c` make in it: the one with Σ F_f (x_f − x_c) = Σ (u·S_f) (x_f − x_c).
/// Where all faces are plane the right side is V u. On warped ones it is off by a few hundredths of that.
fn velocity_in(m: &FvMesh, flux: &[f64], c: usize) -> V3 {
    velocity_with(m, |f| flux[f], c)
}

/// [`velocity_in`] where `flux(f)` goes through the face `f`.
pub(super) fn velocity_with(m: &FvMesh, flux: impl Fn(usize) -> f64, c: usize) -> V3 {
    let (own, vol) = (m.mesh.owner(), m.mesh.cell_volumes());
    let (mut a, mut b) = ([[0.0; 3]; 3], [0.0; 3]);
    for &f in m.mesh.cell_faces(c) {
        let out = if own[f] == c { 1.0 / vol[c] } else { -1.0 / vol[c] };
        let (x, s) = (way_to(m, f, c), m.area_seen_by(f, c));
        for k in 0..3 {
            b[k] += out * flux(f) * x[k];
            (0..3).for_each(|j| a[k][j] += out * s[j] * x[k]);
        }
    }
    grad::solve3(a, b)
}

/// [`velocity_in`] every cell.
fn velocity_of(m: &FvMesh, flux: &[f64]) -> Vec<V3> {
    crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| velocity_in(m, flux, c))
}

/// R·v.
fn times(r: &[f64; 6], v: V3) -> V3 {
    [r[0] * v[0] + r[3] * v[1] + r[4] * v[2], r[3] * v[0] + r[1] * v[1] + r[5] * v[2], r[4] * v[0] + r[5] * v[1] + r[2] * v[2]]
}

/// The way from the centre of the cell `c` to its face `f`.
pub(super) fn way_to(m: &FvMesh, f: usize, c: usize) -> V3 {
    sub(m.mesh.face_centre_seen_by(f, c), m.mesh.cell_centres()[c])
}

/// How much of the pressure a body with the resistance `matrix` takes along the way from the centres of the two cells beside every face to the
/// face, per flux through that face beyond what the velocities of the cells give, and how much of it a new flux has to meet at once.
///
/// With d the way from the centre of a cell to a face the first is ρ = d·R·d/(d·S). All of what the body in a cell takes is then the matrix
/// M = X R Xᵀ/V + (I − S Xᵀ/V)ᵀ ρ (I − S Xᵀ/V) of the fluxes through its faces, X their ways and S their areas. An iteration that takes M with
/// the latest fluxes and a diagonal D with the new ones settles where M < 2 D. On boxes along the body's own directions M is ρ. On prisms and
/// tetrahedra it is up to four times as much, and in a filter of prisms four times as high as long the flow ran away with ρ. The row sums of M
/// say how much is enough; two thirds of them leave the fastest noise half of what it was, with the other sign.
fn on_the_way(m: &FvMesh, matrix: &[[f64; 6]]) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
    const ENOUGH: f64 = 1.5;
    let (own, nb, ni, vol) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal(), m.mesh.cell_volumes());
    let way = |f: usize, c: usize| {
        let (d, s) = (way_to(m, f, c), m.area_seen_by(f, c));
        (d, if own[f] == c { s } else { s.map(|s| -s) })
    };
    let sides = |f: usize| [Some(own[f]), (f < ni).then(|| nb[f])].map(|c| c.filter(|c| matrix[*c] != [0.0; 6]));
    let against: Vec<[f64; 2]> = crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| {
        sides(f).map(|c| {
            c.map_or(0.0, |c| {
                let (d, s) = way(f, c);
                dot(times(&matrix[c], d), d) / ops::diffusion_ds(d, s)
            })
        })
    });
    let rho = |f: usize, c: usize| against[f][usize::from(own[f] != c)];
    // R/V + Σ ρ S⊗S/V²
    let middle: Vec<[f64; 6]> = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
        let mut t = matrix[c].map(|r| r / vol[c]);
        if matrix[c] != [0.0; 6] {
            for &f in m.mesh.cell_faces(c) {
                let (r, s) = (rho(f, c) / (vol[c] * vol[c]), m.area_seen_by(f, c));
                for (t, (i, j)) in t.iter_mut().zip([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]) {
                    *t += r * s[i] * s[j];
                }
            }
        }
        t
    });
    let at_once = crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| {
        sides(f).map(|c| {
            c.map_or(0.0, |c| {
                let part = |f: usize, g: usize| {
                    let ((df, sf), (dg, sg)) = (way(f, c), way(g, c));
                    let own = if f == g { rho(f, c) } else { 0.0 };
                    own - (rho(f, c) * dot(sf, dg) + rho(g, c) * dot(sg, df)) / vol[c] + dot(times(&middle[c], df), dg)
                };
                let most = part(f, f);
                let row: f64 = m.mesh.cell_faces(c).iter().map(|&g| part(f, g).abs() * (most / part(g, g).max(f64::MIN_POSITIVE)).max(0.0).sqrt()).sum();
                rho(f, c).max(row / ENOUGH)
            })
        })
    });
    (against, at_once)
}

/// The part of the push of the pressure `p` through every face that the difference between the two centres does not give, where these do not
/// lie right across from each other, times `r`. `slope` is the slope of the pressure in the cells, `met` what the bodies and the like have got
/// of it: only what they leave drives a flow. `owners` is the part of the owner's slope on the inner faces ([`super::coefficient::owners_part`]).
pub(super) fn slanted(m: &FvMesh, r: &[f64], p: &ScalarField, slope: &[V3], met: &Ways, owners: &[f64]) -> Vec<f64> {
    let (own, nb, ni, geo) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal(), m.diffusion());
    let mut rise: Vec<f64> = (0..m.mesh.n_faces()).map(|f| if f < ni { p.cells[nb[f]] } else { p.boundary[f - ni] } - p.cells[own[f]]).collect();
    let mut slope = slope.to_vec();
    met.take_off(&mut rise, &mut slope);
    crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| {
        if f >= ni && !matches!(p.bc_of(m, f), Bc::Fixed) {
            return 0.0;
        }
        let [ss, ds, k0, k1, k2] = geo[f];
        let on_face = if f < ni { ops::interpolate3(owners[f], slope[own[f]], m.from_neighbour(f, slope[nb[f]])) } else { slope[own[f]] };
        r[f] * ops::limited(dot([k0, k1, k2], on_face), ss / ds * rise[f], m.poor)
    })
}

impl Resistance {
    /// What the bodies in the flow `s` do to it now; `None` without any, and where none of them holds anything back (all has melted).
    pub fn of(s: &Simple) -> Option<Resistance> {
        let bodies: Vec<&Box<dyn MomentumSource>> = s.sources.iter().filter(|b| b.resists()).collect();
        if bodies.is_empty() {
            return None;
        }
        let (m, n) = (&s.m, s.m.n_cells());
        // (a gas that can be compressed: with the density that its mass fluxes have since the pressure changed)
        let flux = match s.density.as_ref().filter(|d| d.compressible.is_some()) {
            Some(d) => d.mass_flux.iter().zip(&d.faces).map(|(phi, r)| phi / r).collect(),
            None => s.flux.clone(),
        };
        let velocity = velocity_of(m, &flux);
        let u: [ScalarField; 3] = std::array::from_fn(|i| {
            let mut u = s.u[i].clone();
            u.cells = velocity.iter().map(|v| v[i]).collect();
            u
        });
        let push = |u: &[ScalarField; 3]| {
            let ctx = SourceContext { mesh: m, u, flux: &flux, nu: s.settings.nu, time: None };
            let mut force = vec![[0.0; 3]; n];
            let hold: [Vec<f64>; 3] = std::array::from_fn(|i| {
                let (mut given, mut hold) = (vec![0.0; n], vec![0.0; n]);
                bodies.iter().for_each(|b| b.add(&ctx, i, &mut given, &mut hold));
                force.iter_mut().enumerate().for_each(|(c, f)| f[i] = given[c] - hold[c] * u[i].cells[c]);
                hold
            });
            (force, hold)
        };
        let (mut force, mut hold) = push(&u);
        let mut matrix = vec![[0.0; 6]; n];
        let ctx = SourceContext { mesh: m, u: &u, flux: &flux, nu: s.settings.nu, time: None };
        bodies.iter().for_each(|b| b.resistance(&ctx, &mut matrix));
        if matrix.iter().all(|r| *r == [0.0; 6]) && force.iter().all(|f| *f == [0.0; 3]) {
            return None;
        }
        // A force that grows as the square of the velocity changes twice as fast with it as the force over the velocity says. With that alone the
        // flow through a body goes back and forth between two answers for ever.
        const MORE: f64 = 1e-3;
        let faster = push(&u.clone().map(|mut u| {
            u.cells.iter_mut().for_each(|u| *u *= 1.0 + MORE);
            u
        }))
        .0;
        for (c, r) in matrix.iter_mut().enumerate() {
            let v = velocity[c];
            let vv = dot(v, v);
            if *r == [0.0; 6] || vv <= 0.0 {
                continue;
            }
            let along = -dot(sub(faster[c], force[c]), v) / (MORE * vv);
            let over = (along - dot(times(r, v), v) / vv).max(0.0) / vv;
            for (r, (i, j)) in r.iter_mut().zip([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]) {
                *r += over * v[i] * v[j];
            }
        }
        if let Some(d) = &s.density {
            for (c, r) in d.cells.iter().enumerate() {
                force[c] = force[c].map(|f| r * f);
                matrix[c] = matrix[c].map(|k| r * k);
                hold.iter_mut().for_each(|h| h[c] *= r);
            }
        }
        let (against, at_once) = on_the_way(m, &matrix);
        Some(Resistance { flux, velocity, force, matrix, hold, against, at_once })
    }

    /// Hold the velocities to those of the fluxes in the momentum equation of component `i`, whose diagonal and right-hand side these are.
    pub fn hold(&self, m: &FvMesh, i: usize, diag: &mut [f64], source: &mut [f64]) {
        for (c, v) in m.mesh.cell_volumes().iter().enumerate() {
            diag[c] += v * self.hold[i][c];
            source[c] += v * self.hold[i][c] * self.velocity[c][i];
        }
    }

    /// What of HbyA holds the velocities to those of the fluxes, with the diagonal `diag` of the momentum equation. `keeps` of the rest
    /// is the latest velocity and `inertia` that of older ones, which go to the faces with their own fluxes.
    pub fn held(&self, m: &FvMesh, diag: &[f64], keeps: f64, inertia: Option<&[f64]>) -> Held<'_> {
        let share: Vec<f64> = m.mesh.cell_volumes().iter().zip(&self.hold[0]).zip(diag).map(|((v, h), d)| v * h / d).collect();
        let rest = share.iter().zip(diag).enumerate().map(|(c, (s, d))| ((1.0 - s) * (1.0 - keeps) - inertia.map_or(0.0, |t| t[c] / d)).max(0.0)).collect();
        Held { share, velocity: &self.velocity, rest }
    }

    /// The coefficient of the push of the pressure in every cell, `r_at`, as it would be without the bodies.
    pub fn without(&self, r_at: &[f64]) -> Vec<f64> {
        r_at.iter().zip(&self.hold[0]).map(|(r, h)| r / (1.0 - h * r).max(f64::MIN_POSITIVE)).collect()
    }

    /// How much the fluid's velocity changes in every cell when the fluxes become `flux`.
    pub fn change(&self, m: &FvMesh, flux: &[f64]) -> Vec<V3> {
        velocity_of(m, flux).iter().zip(&self.velocity).map(|(now, then)| [0, 1, 2].map(|k| now[k] - then[k])).collect()
    }

    /// How much the bodies make the pressure rise by along the way over every face, from its owner's centre through the face's to the other
    /// side, with the fluxes `flux`, where `change` is what these change in the cells.
    ///
    /// In a cell the body takes R u along the way to a face, u the velocity that the fluxes make there. What the flux through the face is over
    /// u·S meets the resistance along the way too, d·R·d/(d·S) with d the way, and the cell as a whole takes that back from u, so that all of it
    /// together takes from the flow what it does in the cell, u·R·u V, and Σ d·R·d/(d·S) (F − u·S)² besides (an inner product of the mimetic
    /// methods: Brezzi, Lipnikov and Simoncini 2005, Math. Models Methods Appl. Sci. 15, 1533–1551). It never gives anything back, however much
    /// more the body holds back one way than another. Taken along the line between the two centres, which does not go through the middle of the
    /// faces of tetrahedra and prisms, it did: in a honeycomb that holds back a thousand times as much across its channels as along them the
    /// noise in the stream grew.
    pub fn rises(&self, m: &FvMesh, flux: &[f64], change: Option<&[V3]>) -> Vec<f64> {
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let vol = m.mesh.cell_volumes();
        // the velocities and the forces in the cells
        let cells: Vec<(V3, V3)> = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
            if self.matrix[c] == [0.0; 6] {
                return ([0.0; 3], [0.0; 3]);
            }
            let by = change.map_or([0.0; 3], |u| u[c]);
            let less = times(&self.matrix[c], by);
            let u: V3 = std::array::from_fn(|k| self.velocity[c][k] + by[k]);
            let mut force: V3 = std::array::from_fn(|k| self.force[c][k] - less[k]);
            for &f in m.mesh.cell_faces(c) {
                let s = m.area_seen_by(f, c);
                let over = self.against[f][usize::from(own[f] != c)] * (flux[f] - dot(u, s)) / vol[c];
                (0..3).for_each(|k| force[k] += over * s[k]);
            }
            (u, force)
        });
        crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| {
            // what the cell's part of the way adds, from the owner to the neighbour in both
            let part = |c: usize, side: usize| {
                if self.matrix[c] == [0.0; 6] {
                    return 0.0;
                }
                let (d, (u, force)) = (way_to(m, f, c), cells[c]);
                [1.0, -1.0][side] * dot(force, d) - self.against[f][side] * (flux[f] - dot(u, m.area_seen_by(f, c)))
            };
            part(own[f], 0) + if f < ni { part(nb[f], 1) } else { 0.0 }
        })
    }

    /// What the pressure rises by over every face for the bodies when the pressure equation has given the fluxes `flux`, where they asked for
    /// `asked` with the fluxes before: that, and what the new fluxes met at once.
    pub fn met(&self, asked: &[f64], flux: &[f64]) -> Vec<f64> {
        asked.iter().enumerate().map(|(f, a)| a - (self.at_once[f][0] + self.at_once[f][1]) * (flux[f] - self.flux[f])).collect()
    }

    /// Make the flux without the push of the pressure, `hbya`, and the coefficient of that push, `r`, what they are with the new flux through
    /// a face, on the faces that `through` names. `hbya` is without the part of the velocities that holds them to the fluxes, `held`, and
    /// has the resistance of the fluxes of the iteration before in it.
    pub fn with_the_new_flux(&self, m: &FvMesh, held: &Held, hbya: &mut [f64], r: &mut [f64], through: impl Fn(usize) -> bool) {
        let (own, nb, ni, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal(), m.mesh.face_areas());
        for f in (0..m.mesh.n_faces()).filter(|f| through(*f)) {
            let (p, s) = (own[f], sf[f]);
            let (resists, holds) = if f < ni {
                let (w, n) = (m.share_of_way(f), nb[f]);
                (self.at_once[f][0] + self.at_once[f][1], w * held.share[p] + (1.0 - w) * held.share[n])
            } else {
                (self.at_once[f][0], held.share[p])
            };
            if resists == 0.0 && holds == 0.0 {
                continue;
            }
            let against = r[f] * resists * dot(s, s) / ops::diffusion_ds(m.delta[f], s);
            let all = 1.0 - holds + against;
            hbya[f] = (hbya[f] + against * self.flux[f]) / all;
            r[f] /= all;
        }
    }
}
