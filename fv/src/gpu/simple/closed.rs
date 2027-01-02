// SPDX-License-Identifier: AGPL-3.0-or-later
//! The pressure on the closed sides of the cells on the device: `Simple::hold_at_closed_sides` of the processor ([`crate::simple`], `walls.rs`),
//! and in a run in time `Simple::foresee_closed_sides`.
//!
//! What the pressure has there of its own is kept from iteration to iteration ([`GpuForce::walls`]). Both rules run in the submissions of a solve, after
//! every block of its iterations: what a run in time foresees in those of the momentum's, the rest in those of the pressure's. So each starts from a copy
//! of what was there before the solve. The kernels are in `closed.wgsl`.

use super::super::field::{DeviceMatrix, GpuArray, GpuField};
use super::super::fvk::Role::{self, *};
use super::super::fvops::{FvDevice, Op, Plan, Step};
use super::GpuForce;
use crate::simple::Simple;

pub(super) struct GpuClosed {
    cells: usize,
    faces: usize,
    /// How many faces let fluid in over a sharp edge of one of these.
    edges: usize,
    dims: usize,
    /// The cells and the faces of their sides (`closed.wgsl`).
    table: wgpu::Buffer,
    asks: GpuArray,
    /// What the kernels hand on, some planes of the table's cells each: the velocity before the iteration and what comes in; the friction; the velocity
    /// of the fluxes; what the cells beside do; how the cells go. And some planes of the table's faces: what comes over their edges, and what they get.
    before: GpuArray,
    friction: GpuArray,
    flow: GpuArray,
    pulls: GpuArray,
    goes: GpuArray,
    brings: GpuArray,
    gets: GpuArray,
    /// What came in over each edge before the iteration.
    comes: GpuArray,
    /// What the pressure had before the solve.
    saved: GpuArray,
    /// The op with the constants of a run in time.
    inertia: Option<Op>,
    ahead: Option<Ahead>,
}

/// What a run in time needs to find the push before the pressure is solved for.
struct Ahead {
    /// How many faces inside the mesh a push changes the flux through, and where the table begins to tell of them.
    told: usize,
    begins: u32,
    /// How much more goes through them for a unit of r_at times the push on each face that tells them, and what that does to its cell.
    tells: GpuArray,
    turns: GpuArray,
}

/// What an iteration says of the cells with closed sides: the velocity in all cells, the pressure, the viscosity on the faces, what the equations kept of
/// the velocity, what the pressure's slope does to a cell's, and where the pressure on the closed sides is.
#[derive(Clone, Copy)]
pub(super) struct Beside<'a> {
    pub u: &'a [GpuField; 3],
    pub p: &'a GpuField,
    pub nu: &'a GpuArray,
    pub kept: &'a GpuArray,
    pub r_at: &'a GpuArray,
    pub force: &'a GpuForce,
}

impl GpuClosed {
    /// None where no cell has a closed side.
    pub fn new(dev: &FvDevice, s: &Simple) -> Result<Option<GpuClosed>, String> {
        let t = s.closed_tables();
        if t.cells == 0 {
            return Ok(None);
        }
        let new = |label: &str, len: usize, planes: usize| GpuArray::new(&dev.ctx, dev.prec, label, len, planes);
        let given = |label: &str, len: usize, planes: usize, values: &[f64]| new(label, len, planes).and_then(|a| a.upload(values).map(|_| a));
        let ahead = if t.told > 0 {
            let begins = 2 * t.cells + 2 + 3 * t.faces + dev.n_boundary() + t.edges;
            let (tells, turns) = (given("closed-sides-tells", t.tells.len(), 1, &t.tells)?, given("closed-sides-turns", t.faces, 4, &t.turns)?);
            Some(Ahead { told: t.told, begins: begins as u32, tells, turns })
        } else {
            None
        };
        let asks = given("asks-of-closed-sides", t.faces, 10, &t.asks)?;
        Ok(Some(GpuClosed {
            cells: t.cells,
            faces: t.faces,
            edges: t.edges,
            dims: s.dims,
            table: dev.ctx.storage_from("closed-sides", bytemuck::cast_slice(&t.table)),
            asks,
            before: new("closed-sides-before", t.cells, 4)?,
            friction: new("closed-sides-friction", t.cells, 6)?,
            flow: new("closed-sides-flow", t.cells, 4)?,
            pulls: new("closed-sides-pulls", t.cells, 3)?,
            goes: new("closed-sides-goes", t.cells, 18)?,
            brings: new("closed-sides-brings", t.faces, 4)?,
            gets: new("closed-sides-gets", t.faces, 5)?,
            comes: new("closed-sides-comes", t.edges.max(1), 1)?,
            saved: new("pressure-of-closed-sides-save", dev.n_boundary(), 1)?,
            inertia: None,
            ahead,
        }))
    }

    #[allow(clippy::too_many_arguments)]
    fn op(
        &self,
        dev: &FvDevice,
        plan: &mut Plan,
        kernel: &'static str,
        geo: &[Role],
        io: &[(Role, &wgpu::Buffer)],
        scalars: &[f64],
        ints: [u32; 2],
        threads: usize,
    ) -> Result<Op, String> {
        let io: Vec<(Role, &wgpu::Buffer)> = io.iter().copied().chain([(Lst, &self.table)]).collect();
        let mut all = [0; 12];
        all[..2].copy_from_slice(&ints);
        all[10..].copy_from_slice(&[self.cells as u32, self.faces as u32]);
        let op = dev.op(kernel, geo, &io, scalars, &all, threads)?;
        plan.push(Step::Dispatch(op.clone()));
        Ok(op)
    }

    /// The velocity `u` that an iteration starts from, and what `carried` brings into the cells.
    pub fn before(&self, dev: &FvDevice, plan: &mut Plan, u: &[GpuField; 3], carried: &GpuArray) -> Result<(), String> {
        let io = [(Ia, &u[0].cells.buf), (Ib, &u[1].cells.buf), (Ic, &u[2].cells.buf), (Id, &carried.buf), (Oa, &self.before.buf)];
        self.op(dev, plan, "k_closed_before", &[Own, Cst, Cfc], &io, &[], [0; 2], self.cells)?;
        if self.edges > 0 {
            self.op(dev, plan, "k_closed_comes", &[Own], &[(Ia, &carried.buf), (Oa, &self.comes.buf)], &[], [0; 2], self.faces)?;
        }
        Ok(())
    }

    /// The friction on component `i`, from the matrix `a` when it holds nothing else yet.
    pub fn friction(&self, dev: &FvDevice, plan: &mut Plan, i: usize, a: &DeviceMatrix) -> Result<(), String> {
        let io = [(Ia, &a.diag.buf), (Ib, &a.source.buf), (Oa, &self.friction.buf)];
        self.op(dev, plan, "k_closed_friction", &[], &io, &[], [i as u32, 0], self.cells).map(|_| ())
    }

    /// The velocity that the fluxes `flux` make in the cells, into `to`.
    fn flow_of(&self, dev: &FvDevice, plan: &mut Plan, flux: &GpuArray, p: &GpuField, to: &GpuArray) -> Result<(), String> {
        let io = [(Ia, &flux.buf), (Ib, &p.cells.buf), (Oa, &to.buf)];
        self.op(dev, plan, "k_closed_flow", &[Own, Nbr, Cst, Cfc, Vol, Sf, Cc, Fc, Fcn], &io, &[], [0; 2], self.cells).map(|_| ())
    }

    /// What the cells of a run in time go on with from the step before, whose fluxes were `old`: once in an iteration, before any of the rest. `density` is
    /// a gas's.
    pub fn went(&mut self, dev: &FvDevice, plan: &mut Plan, u: &[GpuField; 3], old: &GpuArray, p: &GpuField, density: Option<&GpuArray>) -> Result<(), String> {
        self.flow_of(dev, plan, old, p, &self.flow)?;
        let [x, y, z] = [0, 1, 2].map(|i| &u[i].old.buf);
        let io = [(Ia, &self.flow.buf), (Ib, x), (Ic, y), (Id, z), (Ie, &density.unwrap_or(&self.flow).buf), (Oa, &self.goes.buf)];
        let ints = [self.dims as u32, u32::from(density.is_some())];
        self.inertia = Some(self.op(dev, plan, "k_closed_went", &[Vol], &io, &[0.0; 2], ints, self.cells)?);
        Ok(())
    }

    /// Whether this finds a push before the pressure is solved for.
    pub fn foresees(&self) -> bool {
        self.ahead.is_some()
    }

    /// Keep what the pressure has on the sides, and put it back.
    pub fn save(&self, dev: &FvDevice, plan: &mut Plan, force: &GpuForce) -> Result<(), String> {
        dev.copy(plan, &force.walls, &self.saved)
    }

    pub fn restore(&self, dev: &FvDevice, plan: &mut Plan, force: &GpuForce) -> Result<(), String> {
        dev.copy(plan, &self.saved, &force.walls)
    }

    /// What the faces of the closed sides get where the fluid goes through all faces as `flux` says (`Simple::asked_by`), and through the cells behind them
    /// with the velocity of `it`, or with that of `hbya` and the pressure's force `gp`.
    fn asked_by(&self, dev: &FvDevice, plan: &mut Plan, it: Beside, flux: &GpuArray, hbya: Option<(&[GpuArray], &GpuArray)>) -> Result<(), String> {
        let Beside { u, p, nu, kept, r_at, .. } = it;
        let (n, dims) = (self.cells, self.dims as u32);
        self.flow_of(dev, plan, flux, p, &self.flow)?;
        let io = [(Ia, &nu.buf), (Ib, &u[0].cells.buf), (Ic, &u[1].cells.buf), (Id, &u[2].cells.buf), (Oa, &self.pulls.buf)];
        self.op(dev, plan, "k_closed_pulls", &[Own, Nbr, Cst, Cfc, Sf, Dlt], &io, &[], [0; 2], n)?;
        let velocity = |i: usize| hbya.map_or(&u[i].cells.buf, |(hbya, _)| &hbya[i].buf);
        let io = [
            (Ia, &self.flow.buf),
            (Ib, &self.friction.buf),
            (Ic, &self.pulls.buf),
            (Id, &self.before.buf),
            (Ie, &kept.buf),
            (Ig, &r_at.buf),
            (Ih, velocity(0)),
            (Ii, velocity(1)),
            (Ij, velocity(2)),
            (Ik, &hbya.map_or(r_at, |(_, gp)| gp).buf),
            (Oa, &self.goes.buf),
        ];
        self.op(dev, plan, "k_closed_goes", &[Vol], &io, &[], [dims, u32::from(hbya.is_some())], n)?;
        if self.edges > 0 {
            let io =
                [(Ia, &self.comes.buf), (Ib, &u[0].cells.buf), (Ic, &u[1].cells.buf), (Id, &u[2].cells.buf), (Ie, &self.flow.buf), (Ig, &self.asks.buf), (Oa, &self.brings.buf)];
            self.op(dev, plan, "k_closed_brings", &[Own, Nbr], &io, &[], [dims, 0], self.faces)?;
        }
        let io = [(Ia, &nu.buf), (Ib, &self.goes.buf), (Ic, &self.flow.buf), (Id, &self.before.buf), (Ie, &self.asks.buf), (Ig, &self.brings.buf), (Oa, &self.gets.buf)];
        self.op(dev, plan, "k_closed_gets", &[Own, Cst, Cfc, Sf, Dlt], &io, &[], [0; 2], self.faces).map(|_| ())
    }

    fn push(&self, dev: &FvDevice, plan: &mut Plan, it: Beside) -> Result<(), String> {
        let io = [(Ia, &self.gets.buf), (Oa, &it.force.walls.buf), (Ob, &it.p.boundary.buf)];
        self.op(dev, plan, "k_closed_push", &[], &io, &[], [0; 2], self.faces).map(|_| ())
    }

    /// Give the closed sides the pressure and the cells the velocity that their fluxes `flux` ask for (`Simple::hold_at_closed_sides`).
    pub fn hold(&self, dev: &FvDevice, plan: &mut Plan, it: Beside, flux: &GpuArray) -> Result<(), String> {
        self.asked_by(dev, plan, it, flux, None)?;
        self.push(dev, plan, it)?;
        let io = [(Ia, &self.gets.buf), (Oa, &it.u[0].cells.buf), (Ob, &it.u[1].cells.buf), (Oc, &it.u[2].cells.buf)];
        self.op(dev, plan, "k_closed_turn", &[Sf], &io, &[], [self.dims as u32, 0], self.cells).map(|_| ())
    }

    /// Give the closed sides the pressure that this iteration will end with, as far as it can be known before the pressure is solved for, and the flux of
    /// HbyA, `flux_hbya`, what it is the more for with that (`Simple::foresee_closed_sides`). `hbya` and the pressure's force `gp` give the velocity in
    /// the cells, `flux` goes through the faces with the pressure as it is.
    #[allow(clippy::too_many_arguments)]
    pub fn foresee(&self, dev: &FvDevice, plan: &mut Plan, it: Beside, hbya: &[GpuArray], gp: &GpuArray, flux: &GpuArray, flux_hbya: &GpuArray) -> Result<(), String> {
        let Some(Ahead { told, begins, tells, turns }) = &self.ahead else { return Ok(()) };
        self.asked_by(dev, plan, it, flux, Some((hbya, gp)))?;
        let io = [(Ia, &it.r_at.buf), (Ib, &turns.buf), (Oa, &self.gets.buf)];
        self.op(dev, plan, "k_closed_foresee", &[], &io, &[], [0; 2], self.cells)?;
        self.push(dev, plan, it)?;
        let io = [(Ia, &it.r_at.buf), (Ib, &self.gets.buf), (Ic, &tells.buf), (Oa, &flux_hbya.buf)];
        self.op(dev, plan, "k_closed_tells", &[], &io, &[], [*begins, 0], *told).map(|_| ())
    }

    /// The constants of a run in time: the step, and whether it is the first of the run.
    pub fn set_time(&self, dt: f64, first: bool) {
        if let Some(op) = &self.inertia {
            op.set_scalars(&[1.0 / dt, f64::from(u8::from(first))]);
        }
    }
}
