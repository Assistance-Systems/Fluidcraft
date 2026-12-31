// SPDX-License-Identifier: AGPL-3.0-or-later
//! The slopes of the velocity beside no-slip walls on the device ([`crate::grad::walls`]): in the cells whose sides lean over a wall, and with
//! some schemes in all cells on one, the wall counts only by how well the cells around foretell it.
//!
//! The rule reads the slopes of all three components, and the plans make one component's at a time. So
//! [`FvDevice::look_beside_walls`] first works out, for a velocity, what every wall's change of it counts too much with; it needs the
//! slopes of the leaning cells only. [`FvDevice::take_walls_off`] then takes that off the slopes of a component, where they carry the
//! velocity to the faces, and [`FvDevice::put_walls_back`] gives them back where the friction needs them whole.

use super::field::GpuArray;
use super::fvk::Role::*;
use super::geom::pack;
use super::{FvDevice, GpuField, Plan, Precision, Step};
use crate::grad::walls::LeaningCells;

/// How many numbers there are of every wall.
const PLANES: usize = 11;

/// The leaning cells of a mesh on the device.
pub(super) struct GpuLeaning {
    /// How many cells and wall faces there are.
    n: usize,
    walls: usize,
    /// The cells, where the walls of each begin, and the walls' boundary faces.
    table: wgpu::Buffer,
    /// The cells once more, as the kernels of the gradient take a list.
    list: wgpu::Buffer,
    /// Of every wall what [`LeaningCells::tables`] says ([`PLANES`]).
    geometry: GpuArray,
    /// The slopes of the three components in the cells, in nine planes.
    slopes: GpuArray,
    /// What the walls count too much with, in three planes.
    surplus: GpuArray,
}

impl FvDevice {
    /// Take the leaning cells of the mesh to the device, for the plans that are made from now on.
    pub(super) fn attach_leaning(&mut self, found: &LeaningCells) -> Result<(), String> {
        self.leaning = None;
        if found.is_empty() {
            return Ok(());
        }
        let (index, planes) = found.tables();
        let (n, walls) = (found.len(), planes.len() / PLANES);
        let cells: Vec<f64> = index[..n].iter().map(|&c| c as f64).collect();
        let geometry = GpuArray::new(&self.ctx, self.prec, "leaning-walls", walls, PLANES)?;
        geometry.upload(&planes)?;
        self.leaning = Some(GpuLeaning {
            n,
            walls,
            table: self.ctx.storage_from("leaning-cells", bytemuck::cast_slice(&index)),
            list: self.ctx.storage_from("leaning-list", &pack(self.prec, &cells)),
            geometry,
            slopes: GpuArray::new(&self.ctx, self.prec, "leaning-slopes", n, 9)?,
            surplus: GpuArray::new(&self.ctx, self.prec, "leaning-surplus", walls, 3)?,
        });
        Ok(())
    }

    /// Work out what the walls count too much with in the slopes of the velocity `u`, of which `dims` components are solved.
    /// `work` is a cell vector that this may write in. Nothing on a mesh without leaning cells.
    pub(super) fn look_beside_walls(&self, plan: &mut Plan, u: [&GpuField; 3], dims: usize, work: &GpuArray) -> Result<(), String> {
        let Some(l) = &self.leaning else { return Ok(()) };
        for (i, u) in u.iter().enumerate().take(dims) {
            // (a whole number is exact in a 32-bit real up to 2^24)
            let listed = self.prec == Precision::F64 || self.n_cells() < 1 << 24;
            if !listed || !self.grad_least_squares_in(plan, u, &l.list, l.n, work)? {
                self.grad_least_squares(plan, u, work)?;
            }
            plan.push(Step::Dispatch(self.op("k_lean_pick", &[], &[(Cst, &l.table), (Ie, &work.buf), (Oa, &l.slopes.buf)], &[], &[i as u32], l.n)?));
        }
        let io = [
            (Cst, &l.table),
            (Ia, &l.geometry.buf),
            (Ib, &l.slopes.buf),
            (Ic, &u[0].cells.buf),
            (Id, &u[1].cells.buf),
            (Ie, &u[2].cells.buf),
            (Ig, &u[0].boundary.buf),
            (Ih, &u[1].boundary.buf),
            (Ii, &u[2].boundary.buf),
            (Oa, &l.surplus.buf),
        ];
        plan.push(Step::Dispatch(self.op("k_lean_look", &[], &io, &[], &[0, l.walls as u32], l.n)?));
        Ok(())
    }

    /// Take what the walls count too much with off the slopes `g` of component `i` of the velocity last looked at.
    pub(super) fn take_walls_off(&self, plan: &mut Plan, i: usize, g: &GpuArray) -> Result<(), String> {
        self.walls_in_slopes(plan, i, g, false)
    }

    /// Give the slopes `g` back what [`FvDevice::take_walls_off`] took.
    pub(super) fn put_walls_back(&self, plan: &mut Plan, i: usize, g: &GpuArray) -> Result<(), String> {
        self.walls_in_slopes(plan, i, g, true)
    }

    fn walls_in_slopes(&self, plan: &mut Plan, i: usize, g: &GpuArray, back: bool) -> Result<(), String> {
        let Some(l) = &self.leaning else { return Ok(()) };
        let io = [(Cst, &l.table), (Ia, &l.geometry.buf), (Ib, &l.surplus.buf), (Oa, &g.buf)];
        plan.push(Step::Dispatch(self.op("k_lean_off", &[], &io, &[], &[i as u32, l.walls as u32, back as u32], l.n)?));
        Ok(())
    }
}
