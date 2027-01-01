// SPDX-License-Identifier: AGPL-3.0-or-later
//! What comes in through the pressure outlets on the device ([`crate::simple`]'s openings): the pressure on their faces is that
//! outside less what the speed of the incoming fluid has taken, and it brings in the momentum of its own way through the face.

use super::field::GpuArray;
use super::fvk::Role::*;
use super::{FvDevice, Plan, Step};
use crate::simple::{Simple, TOTAL_PRESSURE_RELAX};

/// The faces of a case's pressure outlets on the device.
pub(super) struct GpuOpenings {
    faces: usize,
    cells: usize,
    /// The cells behind the faces, where the faces of each begin, and the faces.
    table: wgpu::Buffer,
    /// The pressure outside, face by face of the table.
    outside: GpuArray,
}

impl GpuOpenings {
    /// None for a case without pressure outlets.
    pub fn new(dev: &FvDevice, s: &Simple) -> Result<Option<GpuOpenings>, String> {
        let own = s.m.mesh.owner();
        let faces = Self::faces(s);
        if faces.is_empty() {
            return Ok(None);
        }
        let mut cells: Vec<usize> = Vec::new();
        let mut first: Vec<usize> = Vec::new();
        for (i, (f, _)) in faces.iter().enumerate() {
            if cells.last() != Some(&own[*f]) {
                cells.push(own[*f]);
                first.push(i);
            }
        }
        first.push(faces.len());
        let table: Vec<u32> = cells.iter().chain(&first).copied().chain(faces.iter().map(|x| x.0)).map(|i| i as u32).collect();
        let outside = GpuArray::new(&dev.ctx, dev.prec, "outlets-outside", faces.len(), 1)?;
        outside.upload(&faces.iter().map(|x| x.1).collect::<Vec<f64>>())?;
        Ok(Some(GpuOpenings { faces: faces.len(), cells: cells.len(), table: dev.ctx.storage_from("outlets", bytemuck::cast_slice(&table)), outside }))
    }

    /// The outlets' faces cell by cell, with the pressure outside.
    fn faces(s: &Simple) -> Vec<(usize, f64)> {
        let mut faces = s.breathing_faces();
        faces.sort_by_key(|(f, _)| (s.m.mesh.owner()[*f], *f));
        faces
    }

    /// Take the pressure outside from the case `s` again.
    pub fn load(&self, s: &Simple) -> Result<(), String> {
        self.outside.upload(&Self::faces(s).iter().map(|x| x.1).collect::<Vec<f64>>())
    }

    /// The pressure on the outlets' faces by what the volume flux `flux` brings in, into the pressure's boundary values `p`. A gas has
    /// the density `density` on the boundary faces.
    pub fn breathe(&self, dev: &FvDevice, plan: &mut Plan, flux: &GpuArray, density: Option<&GpuArray>, p: &GpuArray) -> Result<(), String> {
        let io = [(Cst, &self.table), (Ia, &flux.buf), (Ib, &self.outside.buf), (Ic, density.map_or(&flux.buf, |d| &d.buf)), (Oa, &p.buf)];
        plan.push(Step::Dispatch(dev.op("k_breathe", &[Sf], &io, &[TOTAL_PRESSURE_RELAX], &[density.is_some() as u32, self.cells as u32], self.faces)?));
        Ok(())
    }

    /// The momentum of component `i` that comes in with it, into the source of the component's matrix: `carrier` is the flux that carries
    /// the momentum, `flux` the volume flux, `boundary` the component's boundary values.
    #[allow(clippy::too_many_arguments)]
    pub fn bring_in(&self, dev: &FvDevice, plan: &mut Plan, i: usize, carrier: &GpuArray, flux: &GpuArray, boundary: &GpuArray, source: &GpuArray) -> Result<(), String> {
        let io = [(Cst, &self.table), (Ia, &carrier.buf), (Ib, &flux.buf), (Ic, &boundary.buf), (Oa, &source.buf)];
        plan.push(Step::Dispatch(dev.op("k_inflow", &[Sf], &io, &[], &[i as u32], self.cells)?));
        Ok(())
    }
}
