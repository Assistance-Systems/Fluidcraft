// SPDX-License-Identifier: AGPL-3.0-or-later
//! The pressure's force on the fluid in the cells on the device: `Simple::net_gradient` of the processor.
//!
//! The pressure pushes a cell through its faces, so that what it does to one cell it takes from the next ([`crate::grad`],
//! `through_faces`). That takes the slope of the pressure in every cell, fitted with a row along the normal of each face
//! where nobody gives the pressure, or made of what stands on the faces in crushed stacks; the slopes held in the cells that give way; the pressure on every face; the sum over the
//! faces; and what the faces that are not flat push aside. The kernels are in `force.wgsl`. The cells beside sharp edges come last ([`FvDevice::push_beside`]).
//!
//! What the pressure has on the closed sides of its own (`Simple::walls`) lies here, as every part of the iteration that asks
//! the pressure's force asks it too.

use super::super::field::{GpuArray, GpuField};
use super::super::fvk::Role::*;
use super::super::fvops::{FvDevice, Plan, Step};
use super::super::geom::{mark, planes};
use crate::grad;
use crate::simple::{walls, Simple};

/// What the force needs besides the pressure.
pub(super) struct GpuForce {
    /// What the pressure has on the closed faces of its own, one number per face of the boundary.
    pub walls: GpuArray,
    /// The inverse of every cell's matrix, and the vectors of the boundary's faces ([`grad::lines_of`]).
    inverse: GpuArray,
    sides: GpuArray,
    /// What the faces of the boundary tell of the slopes.
    tells: GpuArray,
}

impl GpuForce {
    pub fn new(dev: &FvDevice, s: &Simple) -> Result<GpuForce, String> {
        let (inverse, sides) = grad::lines_of(&s.m, walls::not_given(&s.p));
        let new = |label: &str, len: usize, comps: usize| GpuArray::new(&dev.ctx, dev.prec, label, len, comps);
        let (n, nb) = (dev.n_cells(), dev.n_boundary());
        let force = GpuForce {
            walls: new("pressure-of-closed-sides", nb, 1)?,
            inverse: new("pressure-fit", n, 6)?,
            sides: new("pressure-fit-sides", nb, 3)?,
            tells: new("pressure-over-sides", nb, 1)?,
        };
        force.inverse.upload(&inverse)?;
        force.sides.upload(&planes(&sides))?;
        force.load(s)?;
        Ok(force)
    }

    /// Take what the pressure has on the closed sides from the host.
    pub fn load(&self, s: &Simple) -> Result<(), String> {
        self.walls.upload(&s.walls)
    }

    /// Add what the pressure `p` has on the closed sides of its own to its values on the boundary.
    pub fn put_on(&self, dev: &FvDevice, plan: &mut Plan, p: &GpuField) -> Result<(), String> {
        let io = [(Ia, &self.walls.buf), (Ic, &p.bc_table), (Oa, &p.boundary.buf)];
        plan.push(Step::Dispatch(dev.op("k_put_on", &[Fpat], &io, &[], &[], dev.n_boundary())?));
        Ok(())
    }

    /// The force of the pressure `p` on the cells into `out`; `slope` is a cell vector that this writes its slopes in. (It takes the scratch
    /// array of the faces' sources.)
    pub fn plan(&self, dev: &FvDevice, plan: &mut Plan, p: &GpuField, slope: &GpuArray, out: &GpuArray) -> Result<(), String> {
        let (n, nf, nb) = (dev.n_cells(), dev.n_faces(), dev.n_boundary());
        let (cells, boundary, conditions) = ((Ia, &p.cells.buf), (Ib, &p.boundary.buf), (Ic, &p.bc_table));
        let faces = &dev.scratch()?.fs.buf;
        let mut step = |op| -> Result<(), String> {
            plan.push(Step::Dispatch(op?));
            Ok(())
        };
        step(dev.op("k_force_sides", &[Own, Fpat], &[cells, boundary, conditions, (Id, &self.walls.buf), (Oa, &self.tells.buf)], &[], &[], nb))?;
        let io = [cells, (Ib, &self.tells.buf), (Id, &dev.weighted_differences()?.buf), (Ie, &self.inverse.buf), (Ig, &self.sides.buf), (Oa, &slope.buf)];
        step(dev.op("k_force_slope", &[Own, Nbr, Cst, Cfc], &io, &[], &[], n))?;
        if let Some(l) = &dev.geom.by_faces {
            let io = [cells, (Ib, &self.tells.buf), (Ig, &l.buf), (Oa, &slope.buf)];
            step(dev.op("k_grad_by_faces", &[Own, Nbr, Cst, Cfc], &io, &[], &[l.stride as u32, 1], l.len))?;
        }
        if dev.geom.has(mark::GIVES_WAY) {
            step(dev.op("k_force_held", &[Own, Nbr, Cst, Cfc, Fpat, Cc, Fc, Fcn, Mrk], &[cells, boundary, conditions, (Oa, &slope.buf)], &[], &[], n))?;
        }
        step(dev.op("k_force_faces", &[Own, Nbr, Fpat, Cc, Fc, Dlt, Wt, Mrk], &[cells, boundary, conditions, (Ie, &slope.buf), (Oa, faces)], &[], &[], nf))?;
        step(dev.op("k_force_cells", &[Own, Nbr, Cst, Cfc, Vol, Sf, Mrk], &[cells, (Id, faces), (Ie, &slope.buf), (Oa, &out.buf)], &[], &[], n))?;
        if let Some(w) = &dev.geom.warped {
            let io = [(Ie, &slope.buf), (Ig, w.more.as_ref().unwrap_or(&dev.dummy)), (Oa, &out.buf)];
            step(dev.op("k_force_warped", &[Own, Nbr, Cst, Cfc, Vol, Wt, Mrk, Wpl, Wsk], &io, &[], &[w.more.is_some() as u32], n))?;
        }
        dev.push_beside(plan, p, slope, out)
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::testing::{device, device_of, flow, meshes, noise, same_vectors};
    use super::super::super::Precision;
    use super::*;
    use crate::simple::Settings;

    #[test]
    fn the_pressure_pushes_as_on_the_processor() {
        let Some((ctx, precisions)) = device() else { return };
        let mut seen = 0;
        for (name, m) in meshes() {
            let mut s = flow(m, Settings::default());
            for (b, x) in noise(s.walls.len(), 5).into_iter().enumerate() {
                let closed = s.p.bcs[s.m.face_patch[b]] == crate::field::Bc::ZeroGradient;
                s.walls[b] = if closed { 0.1 * x } else { 0.0 };
            }
            s.see_who_sends();
            let want = s.net_gradient(None);
            for &prec in &precisions {
                let mut dev = device_of(&ctx, &s.m, prec);
                dev.attach_edges(&s.m).unwrap();
                let (p, force) = (dev.field_from(&s.p).unwrap(), GpuForce::new(&dev, &s).unwrap());
                let (slope, out) = (dev.cell_vector("slope").unwrap(), dev.cell_vector("force").unwrap());
                let u = [0, 1, 2].map(|i| dev.field_from(&s.u[i]).unwrap());
                dev.exec(|plan| {
                    dev.see_who_sends(plan, &u)?;
                    force.plan(&dev, plan, &p, &slope, &out)
                })
                .unwrap();
                same_vectors(&out.download_vectors().unwrap(), &want, if prec == Precision::F64 { 1e-11 } else { 1e-4 }, &format!("{name}, {prec:?}"));
                seen |= dev.geom.marked | if dev.geom.warped.as_ref().is_some_and(|w| w.more.is_some()) { 1 << 20 } else { 0 };
            }
        }
        assert_eq!(seen & (mark::GIVES_WAY | mark::THIN_BOX | 1 << 20), mark::GIVES_WAY | mark::THIN_BOX | 1 << 20, "cells of every kind are there: {seen:b}");
    }
}
