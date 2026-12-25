// SPDX-License-Identifier: AGPL-3.0-or-later
//! The gusts of a wind ([`fluidcraft_case::gusts`]) at the faces it comes in through.
//!
//! A velocity face gives the fluid cells beside it their velocity through their links. Before each step the gusts of
//! that step are added to it: the sum of the waves on the face before the cell, and for a link that comes in aslant the
//! mean of those before the two cells it joins, as the wind itself has it (`link_velocity`). A wave's phase is counted in
//! turns, as whole numbers of 2⁻³² of one. They wrap round by themselves, so the sum is as exact after a million steps
//! as after one, and the processor and the graphics card (`gusts.wgsl`) count alike. The gusts at a step follow from its
//! number alone, so a run that is taken up again has those it would have had.
//!
//! The waves would also make the whole flow through the face swell and shrink, and in a closed tunnel all the air in it
//! would have to follow at once. The flow through the face is therefore held as it is without them: each cell gives up
//! an equal share of what the waves add to it.

use super::{resolve, Solver, FLUID, VEL};
use crate::geometry::V3;
use fluidcraft_case::gusts::Wave;
use rayon::prelude::*;
use std::f64::consts::TAU;

/// The gusts of a wind for a lattice, which blows along the ground.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Gusts {
    /// The waves in the axes of the grid: amplitudes in cells per step, wave numbers in rad/m.
    pub waves: Vec<Wave>,
    /// How strong each wave is in the layers of cells over each other and how fast that grows with the height, per m: all
    /// waves of the lowest layer first. Empty: every wave has its full strength everywhere.
    pub layers: Vec<[f32; 2]>,
    /// How far the wind carries them in a step, m.
    pub carried: V3,
}

/// A wave along a face, as `gusts.wgsl` has it.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
#[cfg_attr(feature = "gpu", derive(bytemuck::Pod, bytemuck::Zeroable))]
pub(crate) struct FaceWave {
    /// What goes with the cosine of the phase, cells per step.
    a: [f32; 3],
    /// The phase on the face at its first cell, at step 0.
    start: u32,
    /// What goes with the sine, times the slope of the wave's strength.
    b: [f32; 3],
    /// How much the phase falls from step to step, and how much it grows from cell to cell along the face's two axes.
    ahead: u32,
    across: [u32; 2],
    /// What the wave adds to the mean flow through the face: this times the cosine of the phase at the first cell, and
    /// `flux_sin` times its sine.
    flux_cos: f32,
    flux_sin: f32,
}

/// A link of a fluid cell to a velocity cell, as `gusts.wgsl` has it.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
#[cfg_attr(feature = "gpu", derive(bytemuck::Pod, bytemuck::Zeroable))]
pub(crate) struct GustLink {
    /// The velocity without the gusts, cells per step.
    mean: [f32; 3],
    /// Its row in the table of the velocities (the boundary cell), and the direction.
    pub(crate) row: u32,
    pub(crate) dir: u32,
    /// The cell beside the face that the link's other end is straight before (in [`GustFace::cells`]), and the axes a
    /// mirror turned round on the way, a bit each.
    from: u32,
    mirrored: u32,
}

/// A cell beside the face: where it is along the face and up, and its links.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
#[cfg_attr(feature = "gpu", derive(bytemuck::Pod, bytemuck::Zeroable))]
pub(crate) struct GustCell {
    pub(crate) at: [u32; 2],
    pub(crate) first: u32,
    pub(crate) links: u32,
}

/// The gusts at one face of the grid.
#[derive(Clone, Debug)]
pub(crate) struct GustFace {
    /// The axis the face stands across.
    pub(crate) axis: usize,
    pub(crate) waves: Vec<FaceWave>,
    /// [`Gusts::layers`], for each layer of cells beside the face.
    pub(crate) layers: Vec<[f32; 2]>,
    pub(crate) cells: Vec<GustCell>,
    pub(crate) links: Vec<GustLink>,
}

/// An angle in 2⁻³² of a turn.
fn turns(angle: f64) -> u32 {
    let t = angle / TAU;
    ((t - t.floor()) * 4_294_967_296.0) as u64 as u32
}

/// The cosine and the sine of an angle in 2⁻³² of a turn, to the last digits of a float. Its own series, and the same in
/// `gusts.wgsl`: what a graphics card has for them may be off in the fourth digit.
#[inline]
fn circle(turns: u32) -> [f32; 2] {
    let quarter = turns.wrapping_add(1 << 29) >> 30;
    let y = turns.wrapping_sub(quarter << 30) as i32 as f32 * (std::f32::consts::TAU / 4_294_967_296.0);
    let y2 = y * y;
    let s = y * (1.0 + y2 * (-1.0 / 6.0 + y2 * (1.0 / 120.0 - y2 / 5040.0)));
    let c = 1.0 + y2 * (-0.5 + y2 * (1.0 / 24.0 + y2 * (-1.0 / 720.0 + y2 / 40320.0)));
    match quarter & 3 {
        0 => [c, s],
        1 => [-s, c],
        2 => [-c, -s],
        _ => [s, -c],
    }
}

impl GustFace {
    /// The gusts at the face on `side` of `axis`; None when no fluid cell has a link to a velocity cell there.
    fn new(s: &Solver, gusts: &Gusts, axis: usize, side: usize) -> Option<GustFace> {
        let (g, d) = (&s.grid, s.grid.dims());
        let across = [1 - axis, 2];
        // the first layer of fluid, and the layer of velocity cells behind it
        let layer = if side == 0 { 1 } else { d[axis] - 2 };
        let behind = if side == 0 { 0 } else { d[axis] - 1 };
        let (mut cells, mut links) = (vec![], vec![]);
        let place = |c: [usize; 3]| (c[across[0]] + d[across[0]] * c[across[1]]) as u32;
        for q in 0..d[across[1]] {
            for p in 0..d[across[0]] {
                let mut c = [0; 3];
                (c[axis], c[across[0]], c[across[1]]) = (layer, p, q);
                let i = g.idx(c[0], c[1], c[2]);
                if s.flags[i] != FLUID || s.bnd[i] == u32::MAX {
                    continue;
                }
                let first = links.len();
                for dir in 1..s.lat.q {
                    let (nb, mirrored) = resolve(d, &s.faces, c, s.lat.c[dir], -1);
                    let from = g.coords3(nb);
                    if s.flags[nb] == VEL && from[axis] == behind {
                        links.push(GustLink { mean: s.uv[s.bnd[i] as usize][dir], row: s.bnd[i], dir: dir as u32, from: place(from), mirrored: mirrored as u32 });
                    }
                }
                if links.len() > first {
                    cells.push(GustCell { at: [p as u32, q as u32], first: first as u32, links: (links.len() - first) as u32 });
                }
            }
        }
        if cells.is_empty() {
            return None;
        }
        // from places on the face to the cells there; one that is no fluid has the wind of the link's own cell
        let mut index = vec![u32::MAX; d[across[0]] * d[across[1]]];
        for (k, c) in cells.iter().enumerate() {
            index[c.at[0] as usize + d[across[0]] * c.at[1] as usize] = k as u32;
        }
        for (k, c) in cells.iter().enumerate() {
            for l in &mut links[c.first as usize..(c.first + c.links) as usize] {
                l.from = Some(index[l.from as usize]).filter(|&i| i != u32::MAX).unwrap_or(k as u32);
            }
        }
        // the wind takes the velocity of a link half a cell before the fluid's first cell
        let mut at = {
            let mut c = [0; 3];
            c[axis] = layer;
            g.center(c[0], c[1], c[2])
        };
        at[axis] += if side == 0 { -0.5 * g.dx } else { 0.5 * g.dx };
        let n = gusts.waves.len();
        let layers = if gusts.layers.is_empty() { vec![[1.0, 0.0]; d[2] * n] } else { gusts.layers.clone() };
        assert_eq!(layers.len(), d[2] * n, "a strength of every wave in every layer");
        let waves = gusts.waves.iter().enumerate().map(|(i, w)| {
            let step = across.map(|a| turns(w.k[a] * g.dx));
            // the mean over the cells the wind comes in through, as what goes with the cosine and the sine of the phase at
            // the first one
            let through = |c: &GustCell| {
                let t = TAU * step[0].wrapping_mul(c.at[0]).wrapping_add(step[1].wrapping_mul(c.at[1])) as f64 / 4_294_967_296.0;
                let [f, slope] = layers[c.at[1] as usize * n + i];
                let (a, b) = (w.a[axis] * f as f64, w.b[axis] * slope as f64);
                (a * t.cos() + b * t.sin(), b * t.cos() - a * t.sin())
            };
            let (c, s) = cells.par_iter().map(through).reduce(|| (0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
            FaceWave {
                a: w.a.map(|a| a as f32),
                start: turns(w.phase + (0..3).map(|a| w.k[a] * at[a]).sum::<f64>()),
                b: w.b.map(|b| b as f32),
                ahead: turns((0..3).map(|a| w.k[a] * gusts.carried[a]).sum()),
                across: step,
                flux_cos: (c / cells.len() as f64) as f32,
                flux_sin: (s / cells.len() as f64) as f32,
            }
        });
        Some(GustFace { axis, waves: waves.collect(), layers, cells, links })
    }

    /// The gusts at step `step` in each of [`GustFace::cells`], cells per step.
    fn at(&self, step: usize) -> Vec<[f32; 3]> {
        let n = self.waves.len();
        let now: Vec<u32> = self.waves.iter().map(|w| w.start.wrapping_sub(w.ahead.wrapping_mul(step as u32))).collect();
        let through = |(w, t): (&FaceWave, &u32)| {
            let [c, s] = circle(*t);
            w.flux_cos * c + w.flux_sin * s
        };
        let flux: f32 = self.waves.iter().zip(&now).map(through).sum();
        // the cosine and the sine of each wave along the first axis, once for all rows
        let long = self.cells.iter().map(|c| c.at[0] + 1).max().unwrap_or(0);
        let along: Vec<[Vec<f32>; 2]> = (0..long)
            .into_par_iter()
            .map(|p| {
                let (c, s) = self.waves.iter().map(|w| circle(w.across[0].wrapping_mul(p)).into()).unzip();
                [c, s]
            })
            .collect();
        let row = |cells: &[GustCell]| -> Vec<[f32; 3]> {
            // the waves as they are in this layer, turned to its phase φ: a cos(φ + θ) + b sin(φ + θ) is
            // (a cos φ + b sin φ) cos θ + (b cos φ − a sin φ) sin θ
            let layer = cells[0].at[1];
            let mut turned: [Vec<f32>; 6] = std::array::from_fn(|_| Vec::with_capacity(n));
            for ((w, t), [f, slope]) in self.waves.iter().zip(&now).zip(&self.layers[layer as usize * n..]) {
                let [c, s] = circle(t.wrapping_add(w.across[1].wrapping_mul(layer)));
                for i in 0..3 {
                    let (a, b) = (w.a[i] * f, w.b[i] * slope);
                    turned[i].push(a * c + b * s);
                    turned[i + 3].push(b * c - a * s);
                }
            }
            cells
                .iter()
                .map(|cell| {
                    let [c, s] = &along[cell.at[0] as usize];
                    let mut u: [f32; 3] = std::array::from_fn(|a| sum_of_two(&turned[a], c, &turned[a + 3], s));
                    u[self.axis] -= flux;
                    u
                })
                .collect()
        };
        self.cells.par_chunk_by(|a, b| a.at[1] == b.at[1]).flat_map_iter(row).collect()
    }
}

/// Σ a b + c d, eight at a time.
#[inline]
fn sum_of_two(a: &[f32], b: &[f32], c: &[f32], d: &[f32]) -> f32 {
    let n = a.len();
    let (a, b, c, d) = (&a[..n], &b[..n], &c[..n], &d[..n]);
    let mut lanes = [0f32; 8];
    for i in 0..n / 8 {
        for (l, sum) in lanes.iter_mut().enumerate() {
            let k = 8 * i + l;
            *sum += a[k] * b[k] + c[k] * d[k];
        }
    }
    lanes.iter().sum::<f32>() + (n / 8 * 8..n).map(|k| a[k] * b[k] + c[k] * d[k]).sum::<f32>()
}

impl Solver {
    /// Let `gusts` come in with the wind through its velocity faces from now on (None: the wind is steady).
    pub fn set_gusts(&mut self, gusts: Option<&Gusts>) {
        for f in std::mem::take(&mut self.gusts) {
            for l in &f.links {
                self.uv[l.row as usize][l.dir as usize] = l.mean;
            }
        }
        let Some(gusts) = gusts.filter(|g| !g.waves.is_empty()) else { return };
        // the upright faces the wind comes in through, and not those it goes along or out of
        let speed = gusts.carried.iter().map(|c| c * c).sum::<f64>().sqrt();
        let comes_in = |axis: usize, side: usize| gusts.carried[axis] * if side == 0 { 1.0 } else { -1.0 } > 0.05 * speed;
        let faces = (0..4).map(|i| (i / 2, i % 2)).filter(|&(axis, side)| self.faces[axis][side] == super::Face::Velocity && comes_in(axis, side));
        self.gusts = faces.filter_map(|(axis, side)| GustFace::new(self, gusts, axis, side)).collect();
        debug_assert!(self.gusts.iter().flat_map(|f| &f.cells).all(|c| c.links > 0));
    }

    /// Give the velocity faces the gusts of step `step`.
    pub(super) fn blow(&mut self, step: usize) {
        for f in &self.gusts {
            let now = f.at(step);
            for (c, here) in f.cells.iter().zip(&now) {
                for l in &f.links[c.first as usize..(c.first + c.links) as usize] {
                    let there = now[l.from as usize];
                    self.uv[l.row as usize][l.dir as usize] =
                        std::array::from_fn(|a| l.mean[a] + 0.5 * (here[a] + if l.mirrored & (1 << a) == 0 { there[a] } else { -there[a] }));
                }
            }
        }
    }
}
