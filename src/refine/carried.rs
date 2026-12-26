// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the fluid carries (`solver/carried.rs`) on several levels.
//!
//! Each level carries it in its own steps. A ghost cell has what is in the cell of the parent that it is in, and what a straight
//! line through the cells beside that one makes of it a quarter of a cell further. One of the eight ghosts that such a cell has
//! room for has as much more as another has less, so what comes into a box is what the parent has there. The line is limited, so
//! that no ghost has more or less than the cells round it. In time the ghosts are on the line between the start and the end of the
//! parent's step. The parent's cells under a box have the mean of their children.
//!
//! # Over the edge of a box
//!
//! A cell of the parent beside a box has worked out what comes over the edge from the cells under it. The box has worked it out too,
//! on more links and in shorter steps, and the two differ. So the cell gets what went over the box's own links in its two steps, and
//! gives back what it had worked out itself (Berger & Colella 1989). Then what goes out of the box comes into the cells round it.
//! What would take a cell past those beside it waits for the next step.
//!
//! The links of a box are half as long as the parent's, and so they do not end in the same cells. Take the parent's link from the
//! cell A to B, one step along x and one along z, and the cells R and S that the first and the second of the two steps lead to from
//! A. Of what the parent has for it the box takes a half straight from A to B, a quarter from A to R and on from R to B, and a
//! quarter by S: that is what the links of A's children do, a child on the side towards R ending in R and one on the side towards
//! both in B, with the ones that lead back from B's children counted for a half and theirs for a half. (Of a link along all three
//! axes a quarter goes straight, and an eighth by each of the six cells between.) The box does the parts of this that begin or end
//! under it. The parts between two cells beside it are the parent's to do, and what it had for the link from A to B tells how much
//! they are. Without them heat that goes evenly past a box would be too little along its sides, and be missed at its edges.
//!
//! # Light fluid at the edge
//!
//! Fluid that is lighter gets the push of its own inertia by the pressure round a cell at the end of a step, and the cells on both sides
//! of the edge must go by what there is then. So a ghost gets that too, where the step puts it for the box's own cells
//! (`Refined::write_ghosts`). And the cells of the parent beside the box, which got their push by what the parent's own step gave the
//! cells under it, get the push for the difference when those have the mean of their children (`Solver::push_beside_box`). With one of
//! the two left out the shortest sound, which turns at every step, grows at the edge until the run breaks.
//!
//! * M. J. Berger & P. Colella (1989), Local adaptive mesh refinement for shock hydrodynamics. *J. Comput. Phys.* 82, 64–84.

use super::{Level, Refined};
use crate::geometry::{Grid, V3};
use crate::solver::carried::{limited, Cargo, Carried, Source, Toll, Way};
use crate::solver::{is_solid, resolve, Solver, FLUID, VEL};
use rayon::prelude::*;

/// The cell of the parent that a ghost is in, and the side of its middle along each axis that it is on: −1 or 1.
#[derive(Clone, Copy)]
struct Within {
    cell: usize,
    side: [f64; 3],
}

impl Within {
    /// That of the cell `cell` of the grid `g`, in the grid `p` with cells twice as large.
    fn of(p: &Grid, g: &Grid, cell: usize) -> Within {
        let c = g.coords3(cell);
        let x = g.center(c[0], c[1], c[2]);
        let at: [f64; 3] = std::array::from_fn(|a| (x[a] - p.origin[a]) / p.dx);
        let near = at.map(f64::round);
        Within { cell: p.idx(near[0] as usize, near[1] as usize, near[2] as usize), side: std::array::from_fn(|a| (at[a] - near[a]).signum()) }
    }
}

/// What the ghosts of a level have of the things that are carried, the values of one ghost after each other.
#[derive(Default)]
pub(crate) struct Rim {
    of: Vec<Within>,
    /// At the start and at the end of the parent's step.
    old: Vec<f64>,
    new: Vec<f64>,
}

impl Refined {
    /// Let the fluid of every level carry `what` from now on, as it is at the start, and let `sources` let out more: all in the
    /// lattice units of the coarsest level. `mouths` is what the fluid has of each thing that comes out of each of the walls' mouths.
    pub fn set_carried(&mut self, what: &[Carried], sources: &[Source], mouths: &[Vec<f64>]) {
        for (l, lv) in self.levels.iter_mut().enumerate() {
            let what = what.iter().map(|w| w.finer(l as u32)).collect();
            let sources = sources.iter().map(|s| s.finer(l as u32)).collect();
            lv.solver.take_on(what, sources, mouths.to_vec());
        }
        self.share_out();
        for l in 1..self.levels.len() {
            self.couple_carried(l);
        }
        self.recouple_state();
    }

    /// Give each cell its part of what the sources let out in a volume: as much of the fluid has as much of it on every level.
    pub(super) fn share_out(&mut self) {
        // how much smaller a cell of the level is than one of the coarsest
        let part = |l: usize| 0.125f64.powi(l as i32);
        let volumes: Vec<usize> = (0..self.levels[0].solver.cargo.sources.len()).filter(|&k| self.levels[0].solver.cargo.sources[k].fills()).collect();
        for k in volumes {
            let on = |(l, lv): (usize, &Level)| {
                let g = lv.solver.grid;
                lv.solver.cargo.outlets[k].cells.iter().filter(|c| self.answers(l, g.coords3(c.0 as usize))).count() as f64 * part(l)
            };
            let whole: f64 = self.levels.iter().enumerate().map(on).sum();
            self.levels.iter_mut().enumerate().for_each(|(l, lv)| lv.solver.cargo.outlets[k].whole = whole / part(l));
        }
    }

    /// The level that each of the sources is on: the coarsest one with cells of the fluid in it or beside it. `None`: there are none.
    pub fn sources_on(&self) -> Vec<Option<usize>> {
        let has = |k: usize, l: usize| {
            let s = &self.levels[l].solver;
            s.cargo.outlets[k].cells.iter().any(|c| self.answers(l, s.grid.coords3(c.0 as usize)))
        };
        (0..self.levels[0].solver.cargo.sources.len()).map(|k| (0..self.levels.len()).find(|l| has(k, *l))).collect()
    }

    /// All there is of the thing with the number `k` in the fluid, Σ ρC over the cells of the coarsest level: each place on the
    /// level that answers for it.
    pub fn whole_amount(&self, k: usize) -> f64 {
        let on = |(l, lv): (usize, &Level)| {
            let (s, g) = (&lv.solver, lv.solver.grid);
            let own = (0..g.n()).filter(|&i| s.flags[i] == FLUID && self.answers(l, g.coords3(i)));
            own.map(|i| s.moments64(i).0 * s.amount(k, i)).sum::<f64>() * 0.125f64.powi(l as i32)
        };
        self.levels.iter().enumerate().map(on).sum()
    }

    /// How much there is of it at the point `p`, on the finest level that has it.
    pub fn sample_amount(&self, k: usize, p: V3) -> f64 {
        self.levels[self.level_read_at(p)].solver.sample_amount(k, p)
    }

    /// The cells of the parent that the ghosts of level `l` are in, and the links over its edge.
    pub(super) fn couple_carried(&mut self, l: usize) {
        let (head, tail) = self.levels.split_at_mut(l);
        let (p, lv) = (&mut head[l - 1].solver, &mut tail[0]);
        let n = p.cargo.what.len();
        if n == 0 {
            lv.rim = Rim::default();
            return;
        }
        let (pg, fg) = (p.grid, lv.solver.grid);
        let of: Vec<Within> = lv.ghosts.par_iter().map(|gh| Within::of(&pg, &fg, gh.cell)).collect();
        let room = vec![0.0; of.len() * n];
        lv.rim = Rim { of, old: room.clone(), new: room };
        let (at, [theirs, own]) = lv.over_the_edge(p);
        p.cargo.tolls[1] = Toll::new(&at, theirs, n);
        lv.solver.cargo.tolls[0] = Toll::new(&at, own, n);
    }

    /// What the ghosts of level `l` have after the parent's present state, into `new` (or `old`).
    pub(super) fn sample_carried(&mut self, l: usize, into_new: bool) {
        let (head, tail) = self.levels.split_at_mut(l);
        let (p, Rim { of, old, new }) = (&head[l - 1].solver, &mut tail[0].rim);
        let n = p.cargo.what.len();
        if n == 0 {
            return;
        }
        let out = if into_new { new } else { old };
        out.par_chunks_mut(n).zip(of).with_min_len(256).for_each(|(out, w)| p.beside(w.cell, w.side.map(|s| 0.25 * s), out));
        if into_new {
            // the parent has done its step: this level begins its own two
            let own = &mut tail[0].solver.cargo.tolls[0];
            own.than.copy_from_slice(&p.cargo.tolls[1].than);
            own.came.fill(0.0);
        }
    }

    /// Give the parent's cells beside level `l` what has gone over its edge in the level's own steps, in place of what the parent
    /// had worked out for its step.
    pub(super) fn settle_carried(&mut self, l: usize) {
        let (head, tail) = self.levels.split_at_mut(l);
        let (p, own) = (&mut head[l - 1].solver, &tail[0].solver.cargo.tolls[0]);
        let Some(n) = Some(p.cargo.what.len()).filter(|n| *n > 0) else { return };
        // (each of them from what there is beside it before any of them gets more)
        let theirs = &p.cargo.tolls[1];
        let gets = |i: usize| {
            let (cell, s) = (theirs.at[i / n] as usize, i % n);
            let more = (0.125 * own.came[i] - theirs.came[i]) / p.moments64(cell).0 + theirs.owed[i];
            let has = p.amount(s, cell);
            let (least, most) = p.round(s, cell);
            let gets = (has + more).clamp(least, most) - has;
            (cell * n + s, gets, more - gets)
        };
        let gets: Vec<(usize, f64, f64)> = (0..own.came.len()).into_par_iter().map(gets).collect();
        let Cargo { now, tolls, .. } = &mut p.cargo;
        for (owed, (at, gets, left)) in tolls[1].owed.iter_mut().zip(gets) {
            *owed = left;
            now.iter_mut().for_each(|now| now.add(at, gets));
        }
    }

    /// Give the ghosts of level `l` what they have at the fraction `t` of the parent's step.
    pub(super) fn fill_carried(&mut self, l: usize, t: f64) {
        let Level { solver, ghosts, rim, .. } = &mut self.levels[l];
        let n = solver.cargo.what.len();
        if let Some(now) = solver.cargo.now.as_mut().filter(|_| n > 0) {
            now.set_cells(n, ghosts.len(), |k| ghosts[k].cell, 256, |_| (), |_, k, out| {
                for (s, v) in out.iter_mut().enumerate() {
                    let (a, b) = (rim.old[k * n + s], rim.new[k * n + s]);
                    *v = a + t * (b - a);
                }
                true
            });
        }
    }

    /// Give the parent's cells under level `l` what their children have.
    pub(super) fn restrict_carried(&mut self, l: usize) {
        let (head, tail) = self.levels.split_at_mut(l);
        let (p, f, covered) = (&mut head[l - 1].solver, &tail[0].solver, &tail[0].covered);
        let (n, flags) = (p.cargo.what.len(), &p.flags);
        if let Some(now) = p.cargo.now.as_mut().filter(|_| n > 0) {
            now.set_cells(n, covered.len(), |k| covered[k].cell, 256, |_| (), |_, k, out| {
                let cv = &covered[k];
                let fluid = || cv.children.iter().filter(|c| !is_solid(f.flags[**c]));
                let Some(&first) = fluid().next().filter(|_| flags[cv.cell] == FLUID) else { return false };
                let cells = fluid().count() as f64;
                for (s, v) in out.iter_mut().enumerate() {
                    // (the mean of eight equal ones is one of them, to the last digit)
                    let one = f.amount(s, first);
                    *v = one + fluid().map(|c| f.amount(s, *c) - one).sum::<f64>() / cells;
                }
                true
            });
        }
    }
}

impl Level {
    /// The cells of the ghosts, each with the cell of the parent that it is in, and a bit for each axis along which it is on the far
    /// side of the middle of that.
    #[cfg(feature = "gpu")]
    pub(crate) fn rim_cells(&self) -> impl Iterator<Item = (usize, usize, u32)> + '_ {
        let far = |w: &Within| (0..3).filter(|&a| w.side[a] > 0.0).map(|a| 1 << a).sum();
        self.ghosts.iter().zip(&self.rim.of).map(move |(g, w)| (g.cell, w.cell, far(w)))
    }

    /// The cells of the parent `p` beside what this level answers for, and what goes over the edge between the two: the links of
    /// the parent, with the part of each that it had for a cell and that others bring now, and the level's own that bring it. Each
    /// has the place first of the cell that it counts for.
    fn over_the_edge(&self, p: &Solver) -> (Vec<u32>, [Vec<(u32, Way)>; 2]) {
        let (pg, f, fg) = (p.grid, &self.solver, self.solver.grid);
        let mut under = vec![false; pg.n()];
        self.covered.iter().filter(|cv| p.flags[cv.cell] == FLUID).for_each(|cv| under[cv.cell] = true);
        // the cell that lies `c` before another
        let before = |s: &Solver, cell: usize, c: [i32; 3]| resolve(s.grid.dims(), &s.faces, s.grid.coords3(cell), c, -1).0;
        let r = self.region.expect("a level with a parent lies in a box of it");
        let cells = (r.lo[2]..r.hi[2]).flat_map(|z| (r.lo[1]..r.hi[1]).flat_map(move |y| (r.lo[0]..r.hi[0]).map(move |x| pg.idx(x, y, z))));
        let beside: Vec<u32> = cells
            .filter(|&i| !under[i] && p.flags[i] == FLUID && p.lat.c[1..p.lat.q].iter().any(|c| under[before(p, i, *c)]))
            .map(|i| i as u32)
            .collect();
        let place = |cell: usize| beside.binary_search(&(cell as u32)).ok().map(|k| k as u32);
        let mut theirs = vec![];
        for (k, &cell) in beside.iter().enumerate() {
            for d in 1..p.lat.q {
                let c = p.lat.c[d];
                let from = before(p, cell as usize, c);
                if p.flags[from] != FLUID {
                    continue;
                }
                // the cells that some of the link's steps along the axes lead to, and what goes by each of them
                let along = (0..3).filter(|&a| c[a] != 0).map(|a| 1 << a).sum::<usize>();
                let some = (1..along).filter(|m| m & !along == 0).map(|m| std::array::from_fn(|a| if m >> a & 1 == 1 { c[a] } else { 0 }));
                let (ours, others): (Vec<usize>, Vec<usize>) = some.map(|c| before(p, cell as usize, c)).filter(|&i| p.flags[i] == FLUID).partition(|&i| under[i]);
                let by = 0.5f32.powi(along.count_ones() as i32);
                let part = if under[from] { 1.0 - by * others.len() as f32 } else { by * ours.len() as f32 };
                let way = |part| Way { cell, dir: d as u8, part };
                if part > 0.0 {
                    theirs.push((k as u32, way(part)));
                }
                if under[from] {
                    theirs.extend(others.into_iter().filter_map(place).map(|k| (k, way(by))));
                }
            }
        }
        let own = (0..fg.n()).into_par_iter().filter(|&i| f.flags[i] == FLUID).filter_map(|i| place(Within::of(&pg, &fg, i).cell).map(|k| (k, i)));
        let own = own.flat_map_iter(|(k, i)| {
            let from = |d: usize| before(f, i, f.lat.c[d]);
            let over: Vec<usize> = (1..f.lat.q).filter(|&d| f.flags[from(d)] == FLUID && under[Within::of(&pg, &fg, from(d)).cell]).collect();
            over.into_iter().map(move |d| (k, Way { cell: i as u32, dir: d as u8, part: 1.0 }))
        });
        let own = own.collect();
        (beside, [theirs, own])
    }
}

impl Solver {
    /// Carry what `old` did, a level over another box: what its cells have where `had` tells which of them is in the same place, and
    /// elsewhere what is there in the `parent`.
    pub(super) fn keep_carried(&mut self, old: &Solver, parent: &Solver, had: impl Fn(usize) -> Option<usize> + Sync) {
        let n = old.cargo.what.len();
        self.take_on(old.cargo.what.clone(), old.cargo.sources.clone(), old.cargo.mouths.clone());
        let (g, Solver { cargo, flags, .. }) = (self.grid, self);
        if let (Some(now), Some(was)) = (cargo.now.as_mut().filter(|_| n > 0), old.cargo.now.as_ref()) {
            now.fill_cells(n, |i, out| match had(i) {
                _ if is_solid(flags[i]) => out.fill(0.0),
                Some(k) => was.cell(k, n, out),
                None => {
                    let w = Within::of(&parent.grid, &g, i);
                    parent.beside(w.cell, w.side.map(|s| 0.25 * s), out);
                }
            });
            cargo.next = Some(now.clone());
        }
    }

    /// The cells of the fluid beside a cell along each axis. (A wall tells nothing of what is carried.)
    fn next_to(&self, cell: usize) -> [[Option<usize>; 2]; 3] {
        let (dims, c) = (self.grid.dims(), self.grid.coords3(cell));
        std::array::from_fn(|a| {
            [-1, 1].map(|way| {
                let mut to = [0; 3];
                to[a] = way;
                Some(resolve(dims, &self.faces, c, to, 1).0).filter(|nb| !is_solid(self.flags[*nb]) && self.flags[*nb] != VEL)
            })
        })
    }

    /// The least and the most of the thing with the number `k` in a cell and those beside it.
    fn round(&self, k: usize, cell: usize) -> (f64, f64) {
        let own = self.amount(k, cell);
        self.next_to(cell).into_iter().flatten().flatten().map(|nb| self.amount(k, nb)).fold((own, own), |(least, most), v| (least.min(v), most.max(v)))
    }

    /// What is carried a little `off` the middle of a cell of the fluid, in cells: on a straight line through what the cells beside it
    /// have, and no more or less than those and the cell itself.
    pub(crate) fn beside(&self, cell: usize, off: [f64; 3], out: &mut [f64]) {
        let near = self.next_to(cell);
        for (s, out) in out.iter_mut().enumerate() {
            let own = self.amount(s, cell);
            let (mut v, mut least, mut most) = (own, own, own);
            for (near, off) in near.iter().zip(off) {
                let [before, after] = near.map(|nb| nb.map(|nb| self.amount(s, nb)));
                for x in [before, after].into_iter().flatten() {
                    (least, most) = (least.min(x), most.max(x));
                }
                if let (Some(before), Some(after)) = (before, after) {
                    v += off * limited(own - before, after - own);
                }
            }
            *out = v.clamp(least, most);
        }
    }
}
