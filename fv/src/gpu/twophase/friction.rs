// SPDX-License-Identifier: AGPL-3.0-or-later
//! The friction inside a thick fluid, taken to its end within the time step, on the device
//! (`TwoPhase::finish_friction`; the notes of `vof/inter/friction.rs` say what it does and why).
//!
//! The plans are made with the first step that needs them, so a case of water and air never compiles their kernels. They
//! work in arrays that the correctors have no more use for by then and that the next step makes again; their own are
//! only how the cells count on the faces, what the fluxes have more than the mean of the cells while the pressure is made,
//! and the zeros the potential has on the boundary.

use super::*;
use crate::vof::inter::friction::velocity_tolerance;

/// The plans of [`GpuTwoPhase::finish_friction`] and what its solves work on.
pub(super) struct Friction {
    /// How much of the fluxes goes on from what they are, and what they have of the old levels', once per outer iteration.
    pub goes_on: Plan,
    /// The start of a corrector, with the fluxes that go on from what they were.
    pub corrector: Plan,
    /// The whole matrix of each velocity component with the forces of the last corrector, and the starts `found` of its solves.
    velocities: Plan,
    found: Vec<GpuArray>,
    /// The matrices again with a force that is the same everywhere, and the starts of the solves for the fluid's answer to it.
    answers: Plan,
    answer: Vec<(DeviceMatrix, GpuArray)>,
    /// The flux of what the velocities have gained, and the matrix of the potential `psi` that takes its sources out.
    potential: Plan,
    psi: GpuArray,
    /// What the potential does to the flux, the velocities and the pressure.
    finish: Ends,
}

impl Friction {
    pub fn new(g: &GpuTwoPhase) -> Result<Friction, String> {
        let dev = &g.dev;
        let (n, nf, dims, each) = (dev.n_cells(), dev.n_faces(), g.dims, g.r_a.len());
        // The old levels' part of the flux is made before the first corrector: its coefficients on the faces are free then, for how much of
        // a flux goes on and what it has of the old levels'.
        let (on, of_old) = (&g.ddt_coef_f, &g.coef_prev_f);
        let face = |name: &str| GpuArray::new(&dev.ctx, dev.prec, name, nf, 1);
        let (shares, off) = (face("thick-shares")?, face("off-the-mean")?);
        let mut goes_on = Plan::new();
        g.faces.shares_of_the_way(dev, &mut goes_on, &g.r_a, &shares)?;
        for weigh in [true, false] {
            for (by, out) in [(&g.ddt_coef, on), (&g.coef_prev, of_old)] {
                through_faces(dev, &mut goes_on, by, OnFaces::ByShares(&shares), &g.faces, out)?;
            }
            if weigh {
                push(&mut goes_on, dev.op("k_tp_strong", &[Wt], &[(Ia, &on.buf), (Ib, &of_old.buf), (Oa, &shares.buf)], &[], &[], dev.n_internal()))?;
            }
        }
        push(&mut goes_on, dev.op("k_tp_goeson", &[], &[(Ia, &g.flux_old.buf), (Ib, &g.flux_prev.buf), (Oa, &on.buf), (Ob, &of_old.buf)], &[], &[], nf))?;

        // (what friction does by itself stands in the place of the last corrector's gains, which are in the velocities by then)
        let mut corrector = g.plans.corrector.clone();
        let divergence = corrector.steps.pop().ok_or("a corrector starts with nothing")?;
        for i in 0..dims {
            let (u, k) = (&g.u[i], i.min(each - 1));
            let levels = [(Ic, &g.ddt_coef[k].buf), (Id, &u.old.buf), (Ie, &g.coef_prev[k].buf), (Ig, &u.old_old.buf)];
            let buffers = [&[(Ia, &g.hbya[i].buf), (Ib, &u.cells.buf)][..], &levels, &[(Oa, &g.gained.buf)]].concat();
            push(&mut corrector, dev.op("k_tp_byitself", &[], &buffers, &[], &[i as u32], n))?;
        }
        push(
            &mut corrector,
            dev.op(
                "k_tp_offmean",
                &[Own, Nbr, Fpat, Sf],
                &[
                    (Ia, &g.gained.buf),
                    (Ib, &g.phig.buf),
                    (Ic, &g.p_rgh.bc_table),
                    (Id, &g.flux.buf),
                    (Ie, &shares.buf),
                    (Ig, &on.buf),
                    (Ih, &of_old.buf),
                    (Oa, &off.buf),
                    (Ob, &g.phi_hbya.buf),
                ],
                &[],
                &[],
                nf,
            ),
        )?;
        corrector.push(divergence);

        // 1. the velocities
        let mut velocities = Plan::new();
        let found = g.hbya[..dims].to_vec();
        for i in 0..dims {
            whole_matrix(dev, &mut velocities, i, &g.a[i], &g.u[i], [&g.gained, &g.tc], &g.bp[i])?;
            dev.copy(&mut velocities, &g.u[i].cells, &found[i])?;
        }
        // The answer w to a force that is the same everywhere, in the arrays of the matrices just solved.
        let mut answers = Plan::new();
        let volumes = &g.bp[0].source;
        answers.push(Step::Copy { src: dev.geom.vol.clone(), dst: volumes.buf.clone(), bytes: volumes.bytes() });
        let w: Vec<GpuArray> = g.bp[..each].iter().map(|b| b.diag.clone()).collect();
        for (r, w) in g.r_a.iter().zip(&w) {
            dev.copy(&mut answers, r, w)?;
        }
        let answer = g.a.iter().zip(&w).map(|(a, w)| (DeviceMatrix { source: volumes.clone(), ..a.clone() }, w.clone())).collect();

        // 2. The potential: the last corrector is done, and its arrays with it.
        let (w_f, before) = (&g.ddt_corr, &g.coef_prev[0]);
        let psi = GpuField { cells: g.ddt_coef[0].clone(), boundary: GpuArray::new(&dev.ctx, dev.prec, "potential-boundary", dev.n_boundary(), 1)?, ..view(&g.p_rgh) };
        let mut potential = Plan::new();
        for (r, w) in g.r_a.iter().zip(&w) {
            push(&mut potential, dev.op("k_tp_atleast", &[], &[(Ia, &r.buf), (Oa, &w.buf)], &[], &[], n))?;
        }
        through_faces(dev, &mut potential, &w, OnFaces::EvenCoefficient, &g.faces, w_f)?;
        // (in 2D the third component stays what it was: nothing)
        let gain = [0, 1, 2].map(|i| if i < dims { &g.bp[i].source } else { &g.hbya[i] });
        for i in 0..dims {
            push(&mut potential, dev.op("k_tp_diff", &[], &[(Ia, &found[i].buf), (Ib, &g.u[i].cells.buf), (Oa, &gain[i].buf)], &[], &[], n))?;
        }
        push(
            &mut potential,
            dev.op(
                "k_tp_gained",
                &[Own, Nbr, Fpat, Wt, Sf],
                &[(Ia, &gain[0].buf), (Ib, &gain[1].buf), (Ic, &g.p_rgh.bc_table), (Id, &gain[2].buf), (Ie, &off.buf), (Oa, &g.phi_hbya.buf)],
                &[],
                &[],
                nf,
            ),
        )?;
        dev.divergence(&mut potential, &g.phi_hbya, &g.div)?;
        push(&mut potential, dev.op("k_tp_add", &[], &[(Ia, &g.flux.buf), (Oa, &g.phi_hbya.buf)], &[], &[], nf))?;
        dev.fill(&mut potential, &psi.cells, 0.0)?;
        dev.zero_matrix(&mut potential, &g.ap);
        dev.laplacian(&mut potential, &g.ap, w_f, &psi, None)?;
        dev.copy(&mut potential, &g.ap.source, &g.src_base)?;
        push(&mut potential, dev.op("k_tp_diff", &[], &[(Ia, &g.src_base.buf), (Ib, &g.div.buf), (Oa, &g.ap.source.buf)], &[], &[], n))?;
        if !g.pressure_fixed {
            push(&mut potential, dev.op("k_pin", &[], &[(Ia, &g.p_ref.buf), (Oa, &g.ap.source.buf), (Ob, &g.ap.diag.buf)], &[], &[1], 1))?;
        }
        g.beside_walls.what_comes(dev, &mut potential)?;
        dev.copy(&mut potential, &g.p_rgh.cells, before)?;
        dev.fill(&mut potential, &g.phig, 0.0)?;

        // Its force stands alone on the faces: `phig` has none.
        let mut finish = Plan::new();
        dev.laplacian_flux(&mut finish, &g.p_flux, w_f, &psi, None)?;
        push(&mut finish, dev.op("k_tp_diff", &[], &[(Ia, &g.phi_hbya.buf), (Ib, &g.p_flux.buf), (Oa, &g.flux.buf)], &[], &[], nf))?;
        if let (true, Some(net)) = (dev.geom.poor, &g.net_gain) {
            net.steps(dev, &mut finish, &g.phig, w_f, &psi, (&g.faces, false))?;
        }
        g.in_the_cells.steps(dev, &mut finish, [&g.phig, &g.p_flux], false, &g.gained)?;
        let h = [0, 1, 2].map(|i| found.get(i).unwrap_or(&g.hbya[i]));
        g.beside_walls.over_the_edges(dev, &mut finish)?;
        g.beside_walls.hold(dev, &mut finish, h, &g.in_the_cells.rough, &g.gained)?;
        for i in 0..dims {
            push(&mut finish, dev.op("k_tp_ucorr", &[], &[(Ia, &found[i].buf), (Ic, &g.gained.buf), (Oa, &g.u[i].cells.buf)], &[], &[i as u32], n))?;
            dev.update_boundary(&mut finish, &g.u[i], None)?;
        }
        push(&mut finish, dev.op("k_tp_sum", &[], &[(Ia, &before.buf), (Ib, &psi.cells.buf), (Oa, &g.p_rgh.cells.buf)], &[], &[], n))?;
        dev.update_boundary(&mut finish, &g.p_rgh, None)?;
        let finish = Ends::new(finish, &g.plans.report, &g.plans.outputs);
        Ok(Friction { goes_on, corrector, velocities, found, answers, answer, potential, psi: psi.cells, finish })
    }

    /// The plans with how many times a step of `outers` outer iterations with `correctors` correctors runs each, as
    /// [`GpuTwoPhase::plans`] gives them. The corrector's are run in place of the others.
    pub fn plans(&self, outers: usize, correctors: usize) -> Vec<(&'static str, Plan, usize)> {
        vec![
            ("thick fluid: how the fluxes go on", self.goes_on.clone(), outers),
            ("thick fluid: corrector start", self.corrector.clone(), outers * correctors),
            ("thick fluid: velocities", self.velocities.clone(), 1),
            ("thick fluid: answers", self.answers.clone(), 1),
            ("thick fluid: potential", self.potential.clone(), 1),
            ("thick fluid: finish", self.finish.plain.clone(), 1),
        ]
    }
}

impl GpuTwoPhase {
    /// The end of a step in a thick fluid: the friction that the correctors leave out. Returns how the potential's solve went,
    /// and with `merged` submissions the numbers of the report (and the outputs of the end of the step, `with_outputs`).
    pub(super) fn finish_friction(&mut self, f: &Friction, merged: bool, with_outputs: bool) -> Result<(SolveInfo, Vec<Vec<f64>>), String> {
        let (method, c) = (self.options.momentum, velocity_tolerance(&self.settings));
        let velocities = self.bp.iter().zip(&f.found).map(|(a, x)| SolveJob { a, x, method, c }).collect::<Vec<_>>();
        let answers = f.answer.iter().map(|(a, x)| SolveJob { a, x, method, c }).collect::<Vec<_>>();
        for (before, jobs) in [(&f.velocities, velocities), (&f.answers, answers)] {
            if !merged {
                self.dev.run(before);
            }
            self.dev.solve_with(&jobs, &SolveAround { before: merged.then_some(before), after: None, read: &[] })?;
        }
        if !merged {
            self.dev.run(&f.potential);
        }
        let ctl = Controls { tolerance: self.settings.pressure_tolerance, rel_tol: self.settings.pressure_final_rel_tol, max_iter: PRESSURE_ITERATIONS };
        let finish = f.finish.pick(true, with_outputs.then_some(self.force_on as usize));
        let solved = self.solve_pressure(ctl, &f.psi, &f.potential, Some(finish), merged, true, with_outputs)?;
        if !merged {
            self.dev.run(&f.finish.plain);
        }
        Ok(solved)
    }
}
