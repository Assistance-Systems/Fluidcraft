// SPDX-License-Identifier: AGPL-3.0-or-later
//! The half of the turbulent stress that the Laplacian leaves out, on the device: `Simple::transposed_stress` of the processor
//! ([`crate::simple`], `stress.rs`). The kernels are in `stress.wgsl`.

use super::super::field::GpuArray;
use super::super::fvk::Role::{self, *};
use super::super::fvops::{FvDevice, Op, Plan, Step};
use crate::simple::{Simple, Through};

/// The viscosity on the faces that the momentum equations take, and what makes the eddy viscosity of it.
#[derive(Clone, Copy)]
pub(super) struct Eddy<'a> {
    pub nu: &'a GpuArray,
    /// The fluid's own part of it, where that is not the reference viscosity everywhere.
    pub own: Option<&'a GpuArray>,
    /// The density on the faces over the reference one, where that varies.
    pub density: Option<&'a GpuArray>,
}

pub(super) struct GpuStress {
    /// How it goes through every boundary face.
    sides: wgpu::Buffer,
    /// What it gives every cell, times its volume.
    gives: GpuArray,
    nu: f64,
    /// The ops that have the reference viscosity.
    ops: Vec<Op>,
}

impl GpuStress {
    /// None without a turbulence model whose stress is made with an eddy viscosity.
    pub fn new(dev: &FvDevice, s: &Simple) -> Result<Option<GpuStress>, String> {
        if s.turbulence.as_ref().is_none_or(|t| t.model.gives_the_whole_stress()) {
            return Ok(None);
        }
        let way = |t: Through| match t {
            Through::Nothing => 0u32,
            Through::All => 1,
            Through::Normal => 2,
        };
        let sides: Vec<u32> = s.stress_through_sides().into_iter().map(way).collect();
        let sides = dev.ctx.storage_from("stress-through-sides", bytemuck::cast_slice(&sides));
        Ok(Some(GpuStress { sides, gives: dev.cell_vector("second-half-of-the-stress")?, nu: s.settings.nu, ops: vec![] }))
    }

    /// What component `j` of the velocity gives with its gradient `g`, before the iteration has touched its boundary values. The first one
    /// starts anew.
    pub fn slopes(&mut self, dev: &FvDevice, plan: &mut Plan, j: usize, g: &GpuArray, eddy: Eddy) -> Result<(), String> {
        let geo = [Own, Nbr, Cst, Cfc, Sf, Wt];
        let op = self.op(dev, "k_stress_slopes", &geo, (Ie, &g.buf), eddy, [j as u32, u32::from(j > 0)])?;
        self.push(plan, op)
    }

    /// What the fluid grows by adds, `theta` in every cell.
    pub fn growth(&mut self, dev: &FvDevice, plan: &mut Plan, theta: &GpuArray, eddy: Eddy) -> Result<(), String> {
        let geo = [Own, Nbr, Cst, Cfc, Sf, Wt];
        let op = self.op(dev, "k_stress_growth", &geo, (Id, &theta.buf), eddy, [0; 2])?;
        self.push(plan, op)
    }

    /// Add what component `i` gets to the source of its equation.
    pub fn put(&self, dev: &FvDevice, plan: &mut Plan, i: usize, source: &GpuArray) -> Result<(), String> {
        let io = [(Ia, &self.gives.buf), (Oa, &source.buf)];
        plan.push(Step::Dispatch(dev.op("k_add_plane", &[], &io, &[], &[i as u32], dev.n_cells())?));
        Ok(())
    }

    fn op(&self, dev: &FvDevice, kernel: &'static str, geo: &[Role], of: (Role, &wgpu::Buffer), eddy: Eddy, ints: [u32; 2]) -> Result<Op, String> {
        let viscosities = [(Ia, &eddy.nu.buf), (Ib, &eddy.own.unwrap_or(eddy.nu).buf), (Ic, &eddy.density.unwrap_or(eddy.nu).buf)];
        let io: Vec<_> = viscosities.into_iter().chain([of, (Lst, &self.sides), (Oa, &self.gives.buf)]).collect();
        let ints = [ints[0], ints[1], u32::from(eddy.own.is_some()), u32::from(eddy.density.is_some())];
        dev.op(kernel, geo, &io, &[self.nu], &ints, dev.n_cells())
    }

    fn push(&mut self, plan: &mut Plan, op: Op) -> Result<(), String> {
        self.ops.push(op.clone());
        plan.push(Step::Dispatch(op));
        Ok(())
    }

    /// Change the reference viscosity.
    pub fn set_viscosity(&mut self, nu: f64) {
        self.nu = nu;
        self.ops.iter().for_each(|op| op.set_scalars(&[nu]));
    }
}
