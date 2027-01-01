// SPDX-License-Identifier: AGPL-3.0-or-later
//! How the faces count in the fits of the cells beside them, on the device: how heavy each half of the way between two centres is (the notes of
//! `vof/inter/halves.rs` say why), and what a force on the sides that a stream over a sharp edge crosses moves (`vof/inter/edges.rs`).

use super::*;
use crate::vof::inter::halves::STEEPER;

/// What a face is to a cell at a sharp edge (`TwoPhase::ends_at_edges`), as in `twophase.wgsl`: the one on which the cell ends there, its side
/// away from the wall, and such a side of the cell on the other side of it.
const LEANS: u32 = 1;
const AWAY: u32 = 2;
const BEYOND: u32 = 4;

/// The numbers that `counts_as` in `twophase.wgsl` reads.
#[derive(Clone)]
pub(super) struct HowFacesCount(pub GpuArray);

impl HowFacesCount {
    /// With the cells that end at the `sharp` edges, and halves that are all as heavy.
    pub fn new(dev: &FvDevice, s: &TwoPhase, sharp: &SharpEdges) -> Result<HowFacesCount, String> {
        let (mesh, nf) = (&s.m.mesh, dev.n_faces());
        let (mut heavy, mut entries) = (vec![1.0; 2 * nf], Vec::<u32>::new());
        for [cell, face, side] in s.ends_at_edges(sharp) {
            let beyond = if mesh.owner()[side] == cell { mesh.neighbour()[side] } else { mesh.owner()[side] };
            for (c, f, is) in [(cell, face, LEANS), (cell, side, AWAY), (beyond, side, BEYOND)] {
                let place = &mut heavy[if mesh.owner()[f] == c { f } else { nf + f }];
                if *place > 0.0 {
                    entries.push(0);
                    *place = -(entries.len() as f64);
                }
                entries[-*place as usize - 1] |= is;
            }
        }
        heavy.extend(entries.iter().flat_map(|is| [1.0, 1.0, *is as f64]));
        let all = GpuArray::new(&dev.ctx, dev.prec, "how-faces-count", heavy.len(), 1)?;
        all.upload(&heavy)?;
        Ok(HowFacesCount(all))
    }

    /// Append how heavy the halves are (`TwoPhase::halves`) with the water fraction `alpha` and the density `rho`, which is `of` water and of air,
    /// the `diagonal` of the first component's momentum equation, of which `drag` is friction's, and the mass flux `carried`, whose way over the
    /// edges says which sides it crosses there. Overwrites `slope`, a cell vector.
    pub fn halves(&self, dev: &FvDevice, plan: &mut Plan, alpha: &GpuField, [rho, diagonal, drag, carried]: [&GpuArray; 4], of: [f64; 2], slope: &GpuArray) -> Result<(), String> {
        dev.grad_least_squares(plan, alpha, slope)?;
        let mut buffers = vec![(Ia, &alpha.cells.buf), (Ib, &slope.buf), (Ic, &rho.buf), (Id, &diagonal.buf), (Ie, &drag.buf)];
        buffers.extend([(Ig, &carried.buf), (Oa, &self.0.buf)]);
        push(plan, dev.op("k_tp_halves", &[Own, Nbr, Cst, Cfc, Cc, Fc], &buffers, &[of[0], of[1], STEEPER], &[], dev.n_cells()))
    }

    /// Append `out`, how much of what a face between two cells moves is its owner's (`TwoPhase::shares_of_the_way`), with what a force makes of the
    /// components of the cells' velocities, `r_a`, one for all or one each.
    pub fn shares_of_the_way(&self, dev: &FvDevice, plan: &mut Plan, r_a: &[GpuArray], out: &GpuArray) -> Result<(), String> {
        let last = r_a.len() - 1;
        let buffers = [(Ia, &r_a[0].buf), (Ib, &r_a[last.min(1)].buf), (Ic, &r_a[last].buf), (Ih, &self.0.buf), (Oa, &out.buf)];
        push(plan, dev.op("k_tp_shares", &[Own, Nbr, Wt, Sf], &buffers, &[], &[r_a.len() as u32], dev.n_internal()))
    }
}
