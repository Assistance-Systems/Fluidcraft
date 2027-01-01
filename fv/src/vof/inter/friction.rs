// SPDX-License-Identifier: AGPL-3.0-or-later
//! The friction inside a thick fluid, taken to its end within the time step.
//!
//! The pressure correctors of [`TwoPhase::step`] bring friction one cell further each, and in the long steps of a thick
//! fluid they leave much of it out ([`crate::thick`], which also says what λ is). A block of honey 10 cm high had spread
//! 25 mm after 0.15 s where 55 mm is right, and one a hundred times as thick stood still.
//!
//! Where it counts ([`TwoPhase::thick`]) the step ends with [`TwoPhase::finish_friction`]:
//!
//! 1. each velocity component from its whole matrix, with the pressure that the correctors have found: friction
//!    as far as it goes;
//! 2. what those velocities have of a source is taken out of them and of the fluxes, by a potential ψ with
//!    ∇·(w ∇ψ) = ∇·u and the change −w ∇ψ. For w it takes the fluid's own answer to a force that is the same
//!    everywhere: the same matrix once more, with the cells' volumes on the right-hand side. Deep in a fluid that is
//!    Δt/ρ; it falls to nothing at a wall, where the fluid cannot follow, and a cell of air that friction holds to
//!    the thick fluid beside it moves no more easily than that fluid. (The correctors' V/A is Δt/ρ/(1 + λ), and
//!    Δt/ρ itself lets the air beside the fluid fly off and the fluid slip along the walls.)
//!
//! ψ is added to the pressure, whose force it is: on the floor under the block the pressure then has the force it
//! has with steps too short to leave out any friction (4 % less without ψ). No step starts from the pressure of
//! the last one, though: the correctors make it anew from the velocities, whatever it was before, and velocities to
//! which friction has been done in full are such that this is stable at any step, as H. Johnston and J.-G. Liu
//! ("Accurate, stable and efficient Navier–Stokes solvers based on explicit treatment of the pressure term",
//! J. Comput. Phys. 199, 2004, 221–259) show for one fluid. It takes one more thing on cells whose
//! velocities stand in the cells' centres: V/A is so small that the pressure answers 1 + λ times too strongly to what
//! the mean of two cells' velocities has of a source, though the flux through the face between them has none. In
//! cells 0.1 mm thin that pressure grew from step to step. So while the pressure is made, a flux goes on from what it
//! was, with what friction and convection do to the cells beside it ([`TwoPhase::off_the_mean`]); the flux that the
//! step ends with is again the mean's, so that fluxes and cells cannot drift apart.
//!
//! Two things that this needs showed in cells much higher than they are wide, where noise grew from step to step. The
//! flux through an open side goes on in the same way as those inside. And where friction is strong the two cells beside
//! a face count by how much their halves of the way between the centres stand against a force, as they do for the
//! pressure. Friction moves air a thousand times as easily as the thick fluid under it, and with the mean of the two the
//! fluid's pressure answered what it did to the air. That let noise grow where λ was 200 and more. In weaker friction the two
//! count by how near they are, as in thin fluids: a wave on a thick fluid, at λ of 1 to 3, then dies out 0.2 to 0.7 % too slowly,
//! and 1.4 to 2.3 % the other way. [`strong`] goes over from the one to the other.
//!
//! The momentum equations solved before the correctors, with the pressure of the last step
//! ([`super::Settings::momentum_predictor`]), bring all the friction in too, and are as exact on even cells while λ is
//! below about a hundred. Beyond it, and in thin cells well before it, they throw the fluid about.

use super::edges::BehindAnEdge;
use super::halves::Halves;
use super::{on_the_faces, through_faces, Settings, TwoPhase};
use crate::field::Bc;
use crate::matrix::LduMatrix;
use crate::ops;
use crate::solve::{self, Controls};
use crate::thick::thick_from;
use crate::{par, V3};
use fluidcraft_mesh::geom::dot;

/// How far the velocities are solved for with their whole matrices: what is left of the error is the start of the next step's, and
/// is caught up with there. (A comparison of two implementations sets [`Settings::predictor_rel_tol`] and
/// [`Settings::pressure_tolerance`] lower.)
pub(crate) fn velocity_tolerance(st: &Settings) -> Controls {
    Controls { tolerance: st.pressure_tolerance.min(1e-12), rel_tol: st.predictor_rel_tol.min(1e-4), max_iter: 1000 }
}

/// An old level of time for the correctors of a step: how much of the velocities in the cells comes from it, `by` one number for
/// all components or one for each, the velocities `u` that it had, and its fluxes.
pub(super) struct Level<'a> {
    pub by: &'a [Vec<f64>],
    pub u: &'a [Vec<f64>; 3],
    pub flux: &'a [f64],
}

/// How the fluxes of a thick fluid go on from what they were ([`TwoPhase::off_the_mean`]): the same for all correctors that use one matrix.
pub(super) struct GoesOn<'a> {
    levels: Vec<Level<'a>>,
    /// How much of what friction does beside each inner face is its owner's.
    shares: Vec<f64>,
    /// For each level how much of the velocity on every face comes from it.
    by: Vec<Vec<f64>>,
}

/// Whether friction is strong, from 0 to 1, where the share `kept` of what makes a velocity is its neighbours', λ/(1 + λ): its sixteenth power.
/// That is 0.03 at λ = 4, a half at 23 and 0.92 at 200.
fn strong(kept: f64) -> f64 {
    kept.clamp(0.0, 1.0).powi(16)
}

impl TwoPhase {
    /// The largest kinematic viscosity of the fluids, m²/s (where one follows a law of the temperature, its mean over
    /// the cells). The eddies of a turbulence model are left out: they are strong where the flow is quick and the steps short.
    fn thickest(&self) -> f64 {
        if let Some(mp) = &self.multiphase {
            return mp.fluids.iter().map(|f| f.mu / f.rho).fold(0.0, f64::max);
        }
        let ph = self.settings.phases;
        let laws = self.heat.as_ref().and_then(|h| h.laws.as_ref().filter(|l| l.viscosity_acts()).map(|l| (l, &h.t.cells)));
        let (liquid, gas) = match laws {
            Some((l, t)) => {
                let mean = |k: usize| t.iter().map(|&t| l.viscosity(k, t)).sum::<f64>() / t.len() as f64;
                (mean(0), mean(1))
            }
            None => (ph.mu_water, ph.mu_air),
        };
        (liquid / ph.rho_water).max(gas / ph.rho_air)
    }

    /// How many times a step brings friction one cell further. None where momentum equations solved before the correctors bring
    /// all of it.
    fn passes(&self) -> usize {
        let st = self.settings;
        if st.momentum_predictor {
            0
        } else {
            st.correctors * st.outer_iterations.max(1)
        }
    }

    /// A step leaves out so much of a fluid's friction that it has to be finished when the first of these numbers, the largest
    /// viscosity, times its length is over the second.
    pub(crate) fn thick_rule(&self) -> (f64, f64) {
        let passes = self.passes();
        let from = if self.thick_from.0 == passes { self.thick_from.1 } else { thick_from(&self.m, passes, &|_| false) };
        (self.thickest(), from)
    }

    /// Whether a step of `dt` leaves out so much of a fluid's friction that it has to be finished.
    pub(crate) fn thick(&mut self, dt: f64) -> bool {
        let (nu, from) = self.thick_rule();
        self.thick_from = (self.passes(), from);
        nu * dt > from
    }

    /// How the fluxes go on from the old `levels` (see [`self`]). `shares` is how much of each inner face is its owner's by how the two cells stand
    /// against a force ([`TwoPhase::shares_of_the_way`]).
    pub(super) fn goes_on<'a>(&self, levels: Vec<Level<'a>>, shares: &[f64]) -> GoesOn<'a> {
        let m = &self.m;
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let on_faces = |shares: &[f64]| -> Vec<Vec<f64>> {
            let of = |x: &[f64]| par::map(m.mesh.n_faces(), |f| if f < ni { shares[f] * x[own[f]] + (1.0 - shares[f]) * x[nb[f]] } else { x[own[f]] });
            levels.iter().map(|l| through_faces(m, l.by, of)).collect()
        };
        let old = on_faces(shares);
        let shares: Vec<f64> = par::map(ni, |f| {
            let near = ops::way_weight(m.weight[f]);
            near + strong(1.0 - old.iter().map(|by| by[f]).sum::<f64>()) * (shares[f] - near)
        });
        let by = on_faces(&shares);
        GoesOn { levels, shares, by }
    }

    /// How much more goes through each face between two cells, and through each open one, when its flux goes on from what it was (see
    /// [`self`]) than what a corrector has `made` of `hbya`, the velocities in the cells without the forces on the faces.
    pub(super) fn off_the_mean(&self, hbya: &[Vec<f64>; 3], made: &(dyn Fn(usize) -> f64 + Sync), on: &GoesOn) -> Vec<f64> {
        let m = &self.m;
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let sf = m.mesh.face_areas();
        // what friction and convection do to the cells' velocities by themselves
        let gains: Vec<V3> = par::map(m.n_cells(), |c| {
            [0, 1, 2].map(|i| {
                let u = self.u[i].cells[c];
                on.levels.iter().fold(hbya[i][c] - u, |x, l| x + l.by[i.min(l.by.len() - 1)][c] * (u - l.u[i][c]))
            })
        });
        par::map(m.mesh.n_faces(), |f| {
            if !self.open(f) {
                return 0.0;
            }
            let was = self.flux[f];
            let since: f64 = on.levels.iter().zip(&on.by).map(|(l, by)| by[f] * (l.flux[f] - was)).sum();
            let near = dot(gains[own[f]], sf[f]);
            let gain = if f < ni { on.shares[f] * near + (1.0 - on.shares[f]) * dot(m.from_neighbour(f, gains[nb[f]]), sf[f]) } else { near };
            was + since + gain - made(f)
        })
    }

    /// The end of a step in a thick fluid (see [`self`]): `mats` are the momentum matrices, of which the first `each` have
    /// diagonals of their own, `force` the forces in the cells with the pressure found, `remembered` what
    /// [`TwoPhase::off_the_mean`] gave the last corrector, `pin` the cell that holds the level where no boundary does, and `held`
    /// the cells that are set from outside. Returns the iterations of the potential's solve, and whether it ran out of them.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn finish_friction(
        &mut self,
        mats: &[LduMatrix],
        each: usize,
        force: &[V3],
        remembered: &[f64],
        pin: usize,
        held: Option<&[bool]>,
        behind: &[BehindAnEdge],
        before: &[f64],
        halves: &Halves,
    ) -> (usize, bool) {
        let st = self.settings;
        let tolerance = velocity_tolerance(&st);
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, vol) = (m.mesh.face_areas(), m.mesh.cell_volumes());
        let (n, ni, nf) = (m.n_cells(), m.n_internal(), m.mesh.n_faces());
        let is_held = |c: usize| held.is_some_and(|h| h[c]);
        // 1. the velocities, and what each has gained
        let mut gain: [Vec<f64>; 3] = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
        for i in 0..self.dims {
            let mut a = mats[i].clone();
            par::update(&mut a.source, |c, x| x + vol[c] * force[c][i]);
            let before = &self.u[i].cells;
            if let Some(h) = held {
                a.freeze(m, h, before);
            }
            let mut x = before.clone();
            solve::bicgstab(&a, m, &mut x, &tolerance);
            gain[i] = par::map(n, |c| if is_held(c) { 0.0 } else { x[c] - before[c] });
        }
        // the answer w to a force that is the same everywhere
        let answer = |a: &LduMatrix| {
            let alone: Vec<f64> = par::map(n, |c| vol[c] / a.diag[c]);
            let mut a = a.clone();
            a.source = vol.to_vec();
            if let Some(h) = held {
                a.freeze(m, h, &alone);
            }
            let mut w = alone.clone();
            solve::bicgstab(&a, m, &mut w, &tolerance);
            // no cell moves less easily than it would with its neighbours held still
            par::update(&mut w, |c, x| x.max(alone[c]));
            w
        };
        let w: Vec<Vec<f64>> = mats[..each].iter().map(answer).collect();
        let w_f = through_faces(m, &w, |w| on_the_faces(m, w, |_, _| 1.0));
        // 2. the flux of the gain; between a crushed cell and a much larger one by their shares of the way (see the correctors)
        let gained = |c: usize| [gain[0][c], gain[1][c], gain[2][c]];
        let mut more: Vec<f64> = par::map(nf, |f| {
            let o = own[f];
            if f < ni {
                if is_held(o) && is_held(nb[f]) {
                    return 0.0;
                }
                let w = m.weight[f];
                w * dot(gained(o), sf[f]) + (1.0 - w) * dot(gained(nb[f]), sf[f]) - remembered[f]
            } else if *self.p_rgh.bc_of(m, f) == Bc::Fixed {
                dot(gained(o), sf[f]) - remembered[f]
            } else {
                0.0
            }
        });
        for &f in &m.lopsided {
            more[f] += (1.0 - 2.0 * m.weight[f]) * (dot(gained(own[f]), sf[f]) - dot(m.from_neighbour(f, gained(nb[f])), sf[f]));
        }
        let div = ops::divergence(m, &more);
        let mut psi = self.p_rgh.clone();
        psi.cells.fill(0.0);
        psi.boundary.fill(0.0);
        let mut a = ops::laplacian(m, &w_f, &psi, None);
        par::update(&mut a.source, |c, src| src - div[c]);
        if !self.pressure_fixed {
            a.diag[pin] *= 2.0;
        }
        if let Some(h) = held {
            a.freeze(m, h, &psi.cells);
        }
        let ctl = Controls { tolerance: st.pressure_tolerance, rel_tol: st.pressure_final_rel_tol, max_iter: 2000 };
        let info = solve::pcg(&a, m, &mut psi.cells, &ctl);
        let out = ops::laplacian_flux(m, &w_f, &psi, None);
        let straight: Vec<f64> = par::map(nf, |f| -out[f]);
        let back = self.in_the_cells(&straight, None, || self.fit_faces(&straight, None));
        par::update(&mut self.flux, |f, x| if f < ni && is_held(own[f]) && is_held(nb[f]) { x } else { x + more[f] - out[f] });
        let over = self.over_the_edges(behind, &self.flux, before, halves);
        for i in 0..self.dims {
            par::update(&mut self.u[i].cells, |c, x| if is_held(c) { x } else { x + gain[i][c] + back[c][i] });
        }
        for (c, u) in self.led_by_the_fluxes(&self.beside_given_fluxes(), &over, halves, held) {
            for i in 0..self.dims {
                self.u[i].cells[c] = u[i];
            }
        }
        for u in &mut self.u[..self.dims] {
            u.update_boundary(&self.m, None);
        }
        // the potential's force is the pressure's: with it the pressure on a floor carries the fluid's weight
        par::update(&mut self.p_rgh.cells, |c, p| if is_held(c) { p } else { p + psi.cells[c] });
        self.p_rgh.update_boundary(&self.m, None);
        (info.iterations, !info.converged && info.iterations >= ctl.max_iter)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vof::inter::Phases;
    use crate::vof::FreeSurfaceBc;
    use crate::{FvMesh, PatchKind};
    use fluidcraft_mesh::block::BlockMesh;

    const SIDES: [&str; 4] = ["left", "right", "bottom", "top"];

    /// A closed square of 1 m in `n` × `n` cells.
    fn square(n: usize) -> FvMesh {
        let mut mesh = BlockMesh::new_2d(n, n, [0.0; 2], [1.0; 2], 0.1);
        for (k, side) in SIDES.into_iter().enumerate() {
            mesh = mesh.side(k, side, PatchKind::Wall);
        }
        FvMesh::new(mesh.build().unwrap())
    }

    #[test]
    fn water_and_air_are_not_thick_and_honey_is() {
        // cells of 5 mm, and the longest step a run takes
        let step = 0.01;
        let start = |mu_water: f64, settings: Settings| {
            let phases = Phases { rho_water: 1400.0, mu_water, ..Phases::water_air() };
            TwoPhase::new(square(200), &SIDES.map(|side| (side, FreeSurfaceBc::Wall([0.0; 3]))), Settings { phases, ..settings }).unwrap()
        };
        assert!(!start(1e-3, Settings::default()).thick(step));
        assert!(start(10.0, Settings::default()).thick(step));
        // short steps leave out nothing, and momentum equations solved before the correctors have it all
        assert!(!start(10.0, Settings::default()).thick(1e-5));
        assert!(!start(10.0, Settings { momentum_predictor: true, ..Settings::default() }).thick(step));
        // the number of correctors may change on the way
        let mut s = start(10.0, Settings::default());
        let dt = 1.2 * thick_from(&s.m, 3, &|_| false) / s.thickest();
        assert!(s.thick(dt));
        s.settings.correctors = 6;
        assert!(!s.thick(dt));
    }
}
