// SPDX-License-Identifier: AGPL-3.0-or-later
//! How HbyA and the velocities go to the faces on the device: `Simple::face_flux_with` of the processor, with its parts
//! ([`crate::simple`], `parts.rs`) and what HbyA has on the sides with a given speed or none (`Simple::across_given_sides`).
//!
//! On a mesh whose cells all have six faces or more, and where no layer bends, the slopes of a velocity take it to every face.
//! Elsewhere the flux is put together component by component: the cells' values, the slopes on the faces where they do as they are, and on
//! the others those that are held in cells that overreach beside a much thinner one, for HbyA by its parts. The kernels are in `parts.wgsl`.

use super::super::field::{DeviceMatrix, GpuArray, GpuField};
use super::super::fvk::Role::*;
use super::super::fvops::{FvDevice, Op, Plan, Step};
use super::super::geom::mark;
use super::{view, GpuForce};
use crate::simple::parts::MUCH;
use crate::simple::Simple;

/// What the equations have of the velocity, for HbyA's parts.
#[derive(Clone, Copy)]
pub(super) struct Equations<'a> {
    /// The largest of the components' diagonals in every cell.
    pub most: &'a GpuArray,
    /// What each component's equation keeps of the latest velocity, as a part of its diagonal (one plane for each).
    pub kept: &'a GpuArray,
    /// The equations.
    pub a: &'a [DeviceMatrix],
}

/// What pushes the fluid in HbyA.
#[derive(Clone, Copy)]
pub(super) struct Push<'a> {
    /// What a force does to the velocity in every cell, the coefficient of the pressure equation.
    pub r_at: &'a GpuArray,
    /// The force of the pressure on the cells.
    pub gp: &'a GpuArray,
}

pub(super) struct ToFaces {
    dims: usize,
    /// 1 on the faces of the boundary that let nothing through.
    closed: GpuArray,
    /// Two cell vectors to work in.
    slope: GpuArray,
    held: GpuArray,
    /// The boundary values that the slopes are made with.
    boundary: Vec<GpuArray>,
    /// The way across the cells to the faces where the speed is given or nothing goes through, times the area, 0 elsewhere, and what HbyA has there.
    way: GpuArray,
    across: GpuArray,
    /// The velocity in the cells behind the boundary before the iteration, in a run in time.
    behind: Option<GpuArray>,
    how: How,
}

enum How {
    /// By the slopes everywhere: the velocity on the faces, an array for each component.
    Plain([GpuArray; 3]),
    Parts(Parts),
}

struct Parts {
    /// Whether the mesh has layers that bend.
    layers: u32,
    /// What the owners and the neighbours send, each for itself, where a layer goes over a sharp edge (two planes of the inner faces; not used on a mesh without).
    apart: GpuArray,
    /// The slopes of the latest velocity in the flux, from the owners and from the neighbours, times what the equations keep of it.
    latest: GpuArray,
    /// What the fluid and time bring into the cells, and a share of the diagonal, one number for every cell each.
    brought: GpuArray,
    share: GpuArray,
}

impl ToFaces {
    /// `slope` and `held` are cell vectors that this may write in while it works.
    pub fn new(dev: &FvDevice, s: &Simple, slope: &GpuArray, held: &GpuArray) -> Result<ToFaces, String> {
        let on_boundary = |label: &str| GpuArray::new(&dev.ctx, dev.prec, label, dev.n_boundary(), 1);
        let (closed, way) = (on_boundary("closed")?, on_boundary("way-to-given-sides")?);
        closed.upload(&s.no_flux.iter().map(|&c| f64::from(u8::from(c))).collect::<Vec<f64>>())?;
        way.upload(&s.ways_to_given_sides())?;
        let layers = dev.geom.has(mark::LAYER);
        let how = if layers || dev.geom.has(mark::FEW_SIDES) {
            How::Parts(Parts {
                layers: u32::from(layers),
                apart: GpuArray::new(&dev.ctx, dev.prec, "flux-over-edges", if s.m.edges().is_some() { dev.n_internal() } else { 1 }, 2)?,
                latest: GpuArray::new(&dev.ctx, dev.prec, "flux-of-the-latest-slopes", dev.n_internal(), 2)?,
                brought: dev.cell_scalar("brought-in")?,
                share: dev.cell_scalar("share-of-hbya")?,
            })
        } else {
            How::Plain([dev.face_scalar("hbya-face0")?, dev.face_scalar("hbya-face1")?, dev.face_scalar("hbya-face2")?])
        };
        let boundary = (0..3).map(|i| on_boundary(&format!("hbya-boundary{i}"))).collect::<Result<_, _>>()?;
        let behind = if s.transient.is_some() { Some(GpuArray::new(&dev.ctx, dev.prec, "velocity-behind-the-boundary", dev.n_boundary(), 3)?) } else { None };
        Ok(ToFaces { dims: s.dims, closed, slope: slope.clone(), held: held.clone(), boundary, way, across: on_boundary("hbya-across")?, behind, how })
    }

    /// Take down the velocity `u` that an iteration starts from in the cells behind the boundary, for [`ToFaces::velocity`] of the time levels before.
    pub fn look_behind(&self, dev: &FvDevice, plan: &mut Plan, u: &[GpuField; 3]) -> Result<(), String> {
        let Some(behind) = &self.behind else { return Ok(()) };
        for (i, u) in u.iter().enumerate().take(self.dims) {
            put(plan, dev.op("k_behind_sides", &[Own], &[(Ia, &u.cells.buf), (Oa, &behind.buf)], &[], &[i as u32], dev.n_boundary()))?;
        }
        Ok(())
    }

    /// 1 on the faces of the boundary that let nothing through.
    pub fn closed(&self) -> &GpuArray {
        &self.closed
    }

    /// Take down what the equation `a` of component `i` keeps of the velocity `u`, which it started from, with the slopes `g` that take it to the
    /// faces.
    #[allow(clippy::too_many_arguments)]
    pub fn keep(&self, dev: &FvDevice, plan: &mut Plan, i: usize, a: &DeviceMatrix, u: &GpuField, g: &GpuArray, kept: &GpuArray) -> Result<(), String> {
        let How::Parts(parts) = &self.how else { return Ok(()) };
        let g = dev.to_faces(plan, u, g, true, &self.held)?;
        let mut share = (kept, i);
        if dev.geom.has(mark::BESIDE_MIRROR) {
            let io = [(Ia, &kept.buf), (Id, &a.diag.buf), (Oa, &parts.share.buf)];
            put(plan, dev.op("k_parts_kept", &[Mrk], &io, &MUCH, &[i as u32], dev.n_cells()))?;
            share = (&parts.share, 0);
        }
        self.slopes(dev, plan, parts, i, g, Some(share), 1 + u32::from(i > 0), &parts.latest)
    }

    /// Begin the flux of HbyA: what is kept of the latest velocity goes with its slopes. `a` is the matrix of the first component, `carried` the flux
    /// that carries the velocity, `density` a gas's. Returns the op whose scalar is c0/Δt (0 in a steady run).
    #[allow(clippy::too_many_arguments)]
    pub fn begin(
        &self,
        dev: &FvDevice,
        plan: &mut Plan,
        a: &DeviceMatrix,
        most: &GpuArray,
        carried: &GpuArray,
        density: Option<&GpuArray>,
        out: &GpuArray,
    ) -> Result<Option<Op>, String> {
        let How::Parts(parts) = &self.how else { return Ok(None) };
        let io = [(Ia, &a.upper.buf), (Ib, &a.lower.buf), (Ic, &carried.buf), (Id, &density.unwrap_or(most).buf), (Oa, &parts.brought.buf)];
        let op = dev.op("k_parts_brought", &[Own, Cst, Cfc, Vol], &io, &[0.0], &[u32::from(density.is_some())], dev.n_cells())?;
        plan.push(Step::Dispatch(op.clone()));
        let io = [(Ia, &most.buf), (Ib, &parts.latest.buf), (Oa, &out.buf), (Ob, &parts.apart.buf)];
        put(plan, dev.op("k_parts_first", &[Own, Nbr, Acr], &io, &[], &[0, 0, 0, 0, parts.layers], dev.n_faces()))?;
        Ok(Some(op))
    }

    /// The part of HbyA's flux that goes with the slopes `g` of component `i` of the velocity `u` that the momentum equation gave.
    #[allow(clippy::too_many_arguments)]
    pub fn given(&self, dev: &FvDevice, plan: &mut Plan, i: usize, u: &GpuField, g: &GpuArray, eq: Equations, out: &GpuArray) -> Result<(), String> {
        let How::Parts(parts) = &self.how else { return Ok(()) };
        let g = dev.to_faces(plan, u, g, true, &self.held)?;
        self.share(dev, plan, parts, i, eq, 0)?;
        self.slopes(dev, plan, parts, i, g, Some((&parts.share, 0)), 0, out)
    }

    /// The rest of the flux of HbyA. `u` is the velocity that the momentum equation gave.
    #[allow(clippy::too_many_arguments)]
    pub fn hbya(&self, dev: &FvDevice, plan: &mut Plan, hbya: &[GpuArray], u: &[GpuField; 3], eq: Equations, push: Push, force: &GpuForce, out: &GpuArray) -> Result<(), String> {
        let io = [(Ia, &push.r_at.buf), (Ib, &force.walls.buf), (Ic, &self.way.buf), (Ie, &push.gp.buf), (Oa, &self.across.buf)];
        put(plan, dev.op("k_across", &[Own, Sf], &io, &[], &[], dev.n_boundary()))?;
        self.through(dev, plan, [&hbya[0], &hbya[1], &hbya[2]], u, Some((eq, push)), None, out)
    }

    /// The flux of the velocity `v` through the faces. It has the conditions of `u`, and lies over it on the boundary as in the cells. One of a time level
    /// before (`old`) lies over the velocity that the iteration started from where a wall or an inlet gives it.
    pub fn velocity(&self, dev: &FvDevice, plan: &mut Plan, v: [&GpuArray; 3], u: &[GpuField; 3], old: bool, out: &GpuArray) -> Result<(), String> {
        if let How::Parts(parts) = &self.how {
            dev.fill(plan, out, 0.0)?;
            dev.fill(plan, &parts.apart, 0.0)?;
        }
        self.through(dev, plan, v, u, None, self.behind.as_ref().filter(|_| old), out)
    }

    #[allow(clippy::too_many_arguments)]
    fn through(
        &self,
        dev: &FvDevice,
        plan: &mut Plan,
        v: [&GpuArray; 3],
        u: &[GpuField; 3],
        hbya: Option<(Equations, Push)>,
        behind: Option<&GpuArray>,
        out: &GpuArray,
    ) -> Result<(), String> {
        let (ni, nf, nb) = (dev.n_internal(), dev.n_faces(), dev.n_boundary());
        for i in 0..3 {
            let io = [
                (Ia, &v[i].buf),
                (Ib, &u[i].cells.buf),
                (Ic, &u[i].bc_table),
                (Id, &u[i].boundary.buf),
                (Ie, &self.across.buf),
                (Ig, &behind.unwrap_or(&self.across).buf),
                (Oa, &self.boundary[i].buf),
            ];
            put(plan, dev.op("k_shift_sides", &[Own, Fpat, Sf], &io, &[], &[i as u32, u32::from(hbya.is_some()), u32::from(behind.is_some())], nb))?;
        }
        let field = [0, 1, 2].map(|i| view(&u[i], v[i], &self.boundary[i]));
        dev.look_beside_walls(plan, [&field[0], &field[1], &field[2]], self.dims, &self.slope)?;
        for i in 0..3 {
            let solved = i < self.dims;
            if solved {
                dev.grad_least_squares(plan, &field[i], &self.slope)?;
                dev.take_walls_off(plan, i, &self.slope)?;
                if let Some((_, push)) = hbya {
                    without_the_change(dev, plan, i, push, &self.slope)?;
                }
            }
            // (through the sides where the speed is given it is that speed that goes)
            let given = |plan: &mut Plan| put(plan, dev.op("k_given_sides", &[Fpat], &[(Ic, &u[i].bc_table), (Id, &u[i].boundary.buf), (Oa, &self.boundary[i].buf)], &[], &[], nb));
            let (cells, boundary, conditions, closed) = ((Ia, &v[i].buf), &self.boundary[i].buf, (Ic, &u[i].bc_table), (Id, &self.closed.buf));
            match &self.how {
                How::Plain(faces) => {
                    given(plan)?;
                    let io = [cells, (Ib, boundary), conditions, closed, (Ie, &self.slope.buf), (Oa, &faces[i].buf)];
                    put(plan, dev.op("k_flux_vf", &[Own, Nbr, Fpat, Wt, Cc, Fc, Fcn], &io, &[], &[i as u32, u32::from(!solved)], nf))?;
                }
                How::Parts(parts) if solved => {
                    let ints = [i as u32, 0, 0, 0, parts.layers];
                    let g = dev.to_faces(plan, &field[i], &self.slope, false, &self.held)?;
                    let io = [cells, (Ie, &g.buf), (Oa, &out.buf), (Ob, &parts.apart.buf)];
                    put(plan, dev.op("k_parts_values", &[Own, Nbr, Wt, Cc, Fc, Fcn, Mrk, Acr, Sf], &io, &[], &ints, ni))?;
                    let g = if dev.geom.kept_slopes.is_some() { dev.to_faces(plan, &field[i], &self.slope, true, &self.held)? } else { g };
                    let share = match hbya {
                        Some((eq, _)) => {
                            self.share(dev, plan, parts, i, eq, 1)?;
                            Some((&parts.share, 0))
                        }
                        None => None,
                    };
                    self.slopes(dev, plan, parts, i, g, share, 0, out)?;
                    given(plan)?;
                    put(plan, dev.op("k_parts_sides", &[Fpat, Sf], &[(Ia, boundary), conditions, closed, (Oa, &out.buf)], &[], &[i as u32], nb))?;
                }
                How::Parts(_) => {}
            }
        }
        match &self.how {
            How::Plain([x, y, z]) => dev.flux_of_face_planes(plan, [x, y, z], out),
            How::Parts(parts) => match dev.senders() {
                Some(senders) => put(plan, dev.op("k_parts_over_edges", &[Acr], &[(Ia, &parts.apart.buf), (Ib, &senders.buf), (Oa, &out.buf)], &[], &[], ni)),
                None => Ok(()),
            },
        }
    }

    /// The share of HbyA in every cell that goes with its own slopes (`own` = 1) or with those of the velocity that the equation gave (0).
    fn share(&self, dev: &FvDevice, plan: &mut Plan, parts: &Parts, i: usize, eq: Equations, own: u32) -> Result<(), String> {
        let io = [(Ia, &eq.kept.buf), (Ib, &eq.most.buf), (Ic, &parts.brought.buf), (Id, &eq.a[i].diag.buf), (Oa, &parts.share.buf)];
        put(plan, dev.op("k_parts_share", &[Mrk], &io, &MUCH, &[i as u32, own], dev.n_cells()))
    }

    /// What the slopes `g` of component `i` give the flux, times a plane of the cells' shares, put in `out` in the way `how` of `k_parts_slopes`.
    #[allow(clippy::too_many_arguments)]
    fn slopes(&self, dev: &FvDevice, plan: &mut Plan, parts: &Parts, i: usize, g: &GpuArray, share: Option<(&GpuArray, usize)>, how: u32, out: &GpuArray) -> Result<(), String> {
        let (of, plane) = share.unwrap_or((&parts.share, 0));
        let io = [(Ia, &of.buf), (Ie, &g.buf), (Oa, &out.buf), (Ob, &parts.apart.buf)];
        let ints = [i as u32, plane as u32, how, u32::from(share.is_none()), parts.layers];
        put(plan, dev.op("k_parts_slopes", &[Own, Nbr, Wt, Cc, Fc, Fcn, Mrk, Acr, Sf], &io, &[], &ints, dev.n_internal()))
    }
}

/// Give the slopes `g` of component `i` of HbyA the push of the pressure with one coefficient for both cells of every face (`simple/coefficient.rs`).
fn without_the_change(dev: &FvDevice, plan: &mut Plan, i: usize, push: Push, g: &GpuArray) -> Result<(), String> {
    let (r, gp, slopes) = ((Ia, &push.r_at.buf), (Ie, &push.gp.buf), (Oa, &g.buf));
    let io = [r, gp, (Id, &dev.weighted_differences()?.buf), (Ig, &dev.inverse_matrices()?.buf), slopes];
    put(plan, dev.op("k_without_change", &[Own, Nbr, Wt, Cst, Cfc, Mrk], &io, &[], &[i as u32], dev.n_cells()))?;
    match &dev.geom.by_faces {
        Some(l) => put(plan, dev.op("k_without_change_by_faces", &[Own, Nbr, Wt, Cst, Cfc], &[r, gp, (Ig, &l.buf), slopes], &[], &[i as u32, l.stride as u32], l.len)),
        None => Ok(()),
    }
}

fn put(plan: &mut Plan, op: Result<Op, String>) -> Result<(), String> {
    plan.push(Step::Dispatch(op?));
    Ok(())
}
