// SPDX-License-Identifier: AGPL-3.0-or-later
//! What walls, planes of symmetry and inlets do to the cells beside them, on the device (the notes of `vof/inter/walls.rs` say what it
//! is and why).

use super::*;

/// What is known of the cells beside the faces of the boundary, and the steps that make and use it.
pub(super) struct BesideWalls {
    /// The flux that says how fast the cells go across those faces, that of the last step, and the latest velocities.
    flux: GpuArray,
    before: GpuArray,
    u: [GpuArray; 3],
    /// The conditions of p_rgh, which tell where the flux is given.
    conditions: wgpu::Buffer,
    /// Two numbers per face of the boundary: how much faster than the fluxes say the cell beside it goes across it, with what comes over
    /// a sharp edge (m/s), and how much the fluxes have to say about that.
    told: GpuArray,
    faces: HowFacesCount,
    edges: Option<BehindEdges>,
}

/// The faces of walls that lie behind sharp edges (`TwoPhase::behind_sharp_edges`).
struct BehindEdges {
    count: usize,
    /// The faces, and those that let fluid in over their edges, as the kernels read them.
    table: wgpu::Buffer,
    /// What `k_tp_edges` and `k_tp_comes` give.
    comes: GpuArray,
}

impl BesideWalls {
    pub fn new(
        dev: &FvDevice,
        sharp: &SharpEdges,
        faces: &HowFacesCount,
        [flux, before]: [&GpuArray; 2],
        u: &[GpuField; 3],
        conditions: &wgpu::Buffer,
    ) -> Result<BesideWalls, String> {
        let edges = if sharp.is_empty() { None } else { Some(BehindEdges::new(dev, sharp)?) };
        let u = [0, 1, 2].map(|i| u[i].cells.clone());
        let told = GpuArray::new(&dev.ctx, dev.prec, "beside-walls", dev.n_boundary(), 2)?;
        Ok(BesideWalls { flux: flux.clone(), before: before.clone(), u, conditions: conditions.clone(), told, faces: faces.clone(), edges })
    }

    /// Append how much the fluxes say about the cells beside walls (`TwoPhase::say_of_the_fluxes`), with the viscosity `mu` on the faces,
    /// the `diagonal` of the first component's momentum equation, friction's part of it, `drag`, and the velocities' `flags`.
    pub fn say_of_the_fluxes(&self, dev: &FvDevice, plan: &mut Plan, [mu, diagonal, drag, flags]: [&GpuArray; 4]) -> Result<(), String> {
        let buffers = [(Ia, &mu.buf), (Ib, &diagonal.buf), (Id, &drag.buf), (Ie, &flags.buf), (Ic, &self.conditions), (Oa, &self.told.buf)];
        push(plan, dev.op("k_tp_say", &[Own, Cst, Cfc, Fpat, Sf, Dlt], &buffers, &[LENGTHWISE], &[], dev.n_boundary()))
    }

    /// Append what comes over the sharp edges in the step (`TwoPhase::behind_edges`), with the viscosity `mu` and the mass flux `carried` on
    /// the faces, the density `rho`, the velocities' `flags` and the constants of the step, `tc`.
    pub fn behind_edges(&self, dev: &FvDevice, plan: &mut Plan, [mu, carried, rho, flags, tc]: [&GpuArray; 5]) -> Result<(), String> {
        let Some(BehindEdges { count, table, comes }) = &self.edges else { return Ok(()) };
        let buffers = [(Lst, table), (Ia, &mu.buf), (Ib, &carried.buf), (Ic, &rho.buf), (Ie, &flags.buf), (Il, &tc.buf), (Oa, &comes.buf)];
        push(plan, dev.op("k_tp_edges", &[Own, Cst, Cfc, Sf, Dlt, Vol], &buffers, &[LENGTHWISE], &[], *count))
    }

    /// Append how fast what comes over the sharp edges goes, with the velocities as they are then: before what changes them, which runs
    /// again after every block of a solve's iterations.
    pub fn what_comes(&self, dev: &FvDevice, plan: &mut Plan) -> Result<(), String> {
        let Some(BehindEdges { count, table, comes }) = &self.edges else { return Ok(()) };
        let mut buffers = vec![(Lst, table), (Oa, &comes.buf)];
        buffers.extend([Ic, Id, Ie].into_iter().zip(self.u.each_ref().map(|x| &x.buf)));
        push(plan, dev.op("k_tp_comes", &[Own, Nbr, Sf], &buffers, &[], &[], *count))
    }

    /// Append how much faster than the flux says the cells behind sharp edges go (`TwoPhase::over_the_edges`), for the flux as it is then
    /// and what [`BesideWalls::what_comes`] has found: before [`BesideWalls::push`] and [`BesideWalls::hold`].
    pub fn over_the_edges(&self, dev: &FvDevice, plan: &mut Plan) -> Result<(), String> {
        let Some(BehindEdges { count, table, comes }) = &self.edges else { return Ok(()) };
        let buffers = [(Lst, table), (Ia, &self.flux.buf), (Ib, &self.before.buf), (Ic, &comes.buf), (Ih, &self.faces.0.buf), (Oa, &self.told.buf)];
        push(plan, dev.op("k_tp_over", &[Own, Cst, Cfc, Sf], &buffers, &[too_thin(dev)], &[], *count))
    }

    /// Append the push of the walls on the cells beside them, for the velocities `h` without the forces on the faces and their `gain` by
    /// those along the lines between the centres (`TwoPhase::with_the_walls_push`). Once for a gain just made.
    pub fn push(&self, dev: &FvDevice, plan: &mut Plan, h: [&GpuArray; 3], gain: &GpuArray) -> Result<(), String> {
        let mut buffers = vec![(Ia, &self.flux.buf), (Ic, &self.conditions), (Ih, &self.faces.0.buf), (Il, &self.told.buf), (Oa, &gain.buf)];
        buffers.extend([Ib, Id, Ie].into_iter().zip(h.map(|x| &x.buf)));
        push(plan, dev.op("k_tp_push", &[Own, Cst, Cfc, Fpat, Sf, Dlt], &buffers, &[ONE_WALL, too_thin(dev)], &[], dev.n_boundary()))
    }

    /// Append to what the velocities `gain` in the cells beside walls what makes them go across the walls as the flux says
    /// (`TwoPhase::led_by_the_fluxes`), where the velocities are `h` and the gain; `rough` as in [`InTheCells`].
    pub fn hold(&self, dev: &FvDevice, plan: &mut Plan, h: [&GpuArray; 3], rough: &GpuArray, gain: &GpuArray) -> Result<(), String> {
        let mut buffers = vec![(Ia, &self.flux.buf), (Ic, &self.conditions), (Ig, &rough.buf), (Ih, &self.faces.0.buf), (Il, &self.told.buf), (Oa, &gain.buf)];
        buffers.extend([Ib, Id, Ie].into_iter().zip(h.map(|x| &x.buf)));
        let flags = [dev.geom.poor as u32];
        push(plan, dev.op("k_tp_walls", &[Own, Cst, Cfc, Fpat, Sf], &buffers, &[ONE_WALL, too_thin(dev), LEAN_ON_FIT], &flags, dev.n_boundary()))
    }
}

impl BehindEdges {
    fn new(dev: &FvDevice, behind: &SharpEdges) -> Result<BehindEdges, String> {
        let mut table: Vec<usize> = behind.iter().map(|(face, _)| *face).collect();
        let mut others = 0;
        for (_, over) in behind {
            table.push(others);
            others += over.len();
        }
        table.push(others);
        table.extend(behind.iter().flat_map(|(_, over)| over));
        let table: Vec<u32> = table.into_iter().map(|x| x as u32).collect();
        let count = behind.len();
        let comes = GpuArray::new(&dev.ctx, dev.prec, "over-the-edges", 2 * (count + others), 1)?;
        Ok(BehindEdges { count, table: dev.ctx.storage_from("sharp-edges", bytemuck::cast_slice(&table)), comes })
    }
}

/// Where a cell is too thin to say how fast it goes across, in the numbers of the device.
pub(super) fn too_thin(dev: &FvDevice) -> f64 {
    TOO_THIN[usize::from(dev.prec == Precision::F32)]
}
