// SPDX-License-Identifier: AGPL-3.0-or-later
//! What comes over a sharp edge of a wall on the device ([`crate::grad::edges`]).
//!
//! The faces that a layer goes over an edge through are marked beside the layers themselves ([`GpuGeom::layers`](super::geom::GpuGeom)), for the slopes, the schemes and
//! the flux of HbyA. Here is what the two sides send there ([`FvDevice::see_who_sends`], for that flux and for the pressure on these faces), how hard the pressure
//! pushes the cells beside them ([`FvDevice::push_beside`]), and what passes the corners of the cells behind the edges: [`FvDevice::look_over_edges`] works it out for a
//! velocity and the flux that carries it, and [`FvDevice::let_pass`] gives it its own velocity in what a scheme has put in the sums of a component. The kernels are in
//! `layers.wgsl`.

use super::field::GpuArray;
use super::fvk::Role::*;
use super::{FvDevice, GpuField, Plan, Step};
use crate::grad::edges::Edges;
use crate::FvMesh;

/// The cells beside the sharp edges of a mesh on the device.
pub(super) struct GpuEdges {
    /// Where each stack of cells begins and where the last one ends, and then the stacks ([`Edges::stacks`]).
    stacks: wgpu::Buffer,
    n_stacks: usize,
    /// The faces that what passes goes out through.
    lids: wgpu::Buffer,
    n_lids: usize,
    /// For each of them the share of what goes through it that passes, and the velocity of that, in four planes.
    passes: GpuArray,
    /// The owner's share in what comes over every inner face ([`Edges::senders`]), and how far the side that sends counts for more there ([`Edges::long`]).
    senders: GpuArray,
    long: GpuArray,
    /// The cells beside the edges with their faces, and the vectors that go with them ([`Edges::pushes`]).
    beside: wgpu::Buffer,
    n_beside: usize,
    vectors: GpuArray,
}

impl FvDevice {
    /// Take the cells beside the sharp edges of `m` to the device, for the plans that are made from now on.
    pub(super) fn attach_edges(&mut self, m: &FvMesh) -> Result<(), String> {
        self.edges = None;
        let Some(edges) = m.edges() else { return Ok(()) };
        let (stacks, lids) = (edges.stacks(m), Edges::lids(edges));
        let mut table = vec![];
        let mut at = stacks.len() as u32 + 1;
        for length in stacks.iter().map(|s| s.len() as u32).chain([0]) {
            table.push(at);
            at += length;
        }
        table.extend(stacks.iter().flatten());
        let lids: Vec<u32> = lids.iter().map(|f| *f as u32).collect();
        let (beside, vectors) = edges.pushes(m);
        let at_edges = GpuArray::new(&self.ctx, self.prec, "pushes-beside-sharp-edges", vectors.len(), 3)?;
        at_edges.upload_vectors(&vectors)?;
        let senders = GpuArray::new(&self.ctx, self.prec, "who-sends-over-sharp-edges", m.n_internal(), 1)?;
        senders.upload(&vec![0.5; m.n_internal()])?;
        let long = GpuArray::new(&self.ctx, self.prec, "how-long-at-sharp-edges", m.n_internal(), 1)?;
        long.upload(edges.long())?;
        self.edges = Some(GpuEdges {
            stacks: self.ctx.storage_from("cells-beside-sharp-edges", bytemuck::cast_slice(&table)),
            n_stacks: stacks.len(),
            lids: self.ctx.storage_from("lids-behind-sharp-edges", bytemuck::cast_slice(&lids)),
            n_lids: lids.len(),
            passes: GpuArray::new(&self.ctx, self.prec, "passes-sharp-edges", lids.len().max(1), 4)?,
            senders,
            long,
            // (where the first cell begins: after as many numbers as there are cells)
            n_beside: beside.first().map_or(0, |at| *at as usize),
            beside: self.ctx.storage_from("faces-beside-sharp-edges", bytemuck::cast_slice(&beside)),
            vectors: at_edges,
        });
        Ok(())
    }

    /// See with the velocity `u` from which side the stream comes over every sharp edge.
    pub(super) fn see_who_sends(&self, plan: &mut Plan, u: &[GpuField; 3]) -> Result<(), String> {
        let Some(e) = &self.edges else { return Ok(()) };
        let io = [(Ia, &u[0].cells.buf), (Ib, &u[1].cells.buf), (Ic, &u[2].cells.buf), (Id, &e.long.buf), (Oa, &e.senders.buf)];
        plan.push(Step::Dispatch(self.op("k_who_sends", &[Own, Nbr, Sf, Acr], &io, &[], &[], self.n_internal())?));
        Ok(())
    }

    /// The owners' shares in what comes over the edges, one number for every inner face; `None` on a mesh without edges.
    pub(super) fn senders(&self) -> Option<&GpuArray> {
        self.edges.as_ref().map(|e| &e.senders)
    }

    /// Put into `push` how hard the pressure `p` with the slopes `slope` pushes the fluid in the cells beside the edges ([`Edges::push_beside`]).
    pub(super) fn push_beside(&self, plan: &mut Plan, p: &GpuField, slope: &GpuArray, push: &GpuArray) -> Result<(), String> {
        let Some(e) = &self.edges else { return Ok(()) };
        let of_p = [(Ia, &p.cells.buf), (Ib, &p.boundary.buf), (Ie, &slope.buf)];
        let io = [(Lst, &e.beside), (Id, &e.vectors.buf), (Ig, &e.senders.buf), (Oa, &push.buf)];
        let op = self.op("k_push_beside", &[], &[&of_p[..], &io[..]].concat(), &[], &[e.vectors.len as u32], e.n_beside)?;
        plan.push(Step::Dispatch(op));
        Ok(())
    }

    /// Work out what passes the corners of the cells behind the sharp edges where `flux` carries the velocity `u`, for [`FvDevice::let_pass`].
    pub(super) fn look_over_edges(&self, plan: &mut Plan, u: &[GpuField; 3], flux: &GpuArray) -> Result<(), String> {
        let Some(e) = &self.edges else { return Ok(()) };
        let io = [(Lst, &e.stacks), (Ia, &u[0].cells.buf), (Ib, &u[1].cells.buf), (Ic, &u[2].cells.buf), (Id, &flux.buf), (Oa, &e.passes.buf)];
        plan.push(Step::Dispatch(self.op("k_passing", &[], &io, &[], &[e.n_lids as u32], e.n_stacks)?));
        Ok(())
    }

    /// Give what passes its own velocity in `sums`, where a scheme has put what it gives the inner faces beyond the value `phi` of their upwind cells, for the
    /// component `i` of the velocity.
    pub(super) fn let_pass(&self, plan: &mut Plan, i: usize, flux: &GpuArray, phi: &GpuField, sums: &GpuArray) -> Result<(), String> {
        let Some(e) = self.edges.as_ref().filter(|e| e.n_lids > 0) else { return Ok(()) };
        let io = [(Lst, &e.lids), (Ia, &phi.cells.buf), (Ib, &e.passes.buf), (Id, &flux.buf), (Oe, &sums.buf)];
        plan.push(Step::Dispatch(self.op("k_let_pass", &[Own, Nbr], &io, &[], &[i as u32], e.n_lids)?));
        Ok(())
    }
}
