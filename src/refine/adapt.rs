// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solution-driven refinement: the boxes of the refinement levels follow the flow.
//!
//! Every so often the flow on each level is checked against a criterion, and the box of the
//! next finer level is moved and resized to cover the cells that exceed it:
//! * vorticity: |ω| Δx / U, the change of the rotational velocity across one cell relative to
//!   the free stream;
//! * velocity gradient: |∇u| Δx / U (Frobenius norm), which also catches shear layers and
//!   stagnation regions without rotation.
//!
//! Both scale with the cell size, so one threshold gives nested boxes on its own: a feature
//! is refined until its cells resolve it to the threshold. Each box also keeps the part with
//! its margin (the `keep` boxes), and each box holds the next finer one with a margin.
//!
//! Hysteresis keeps the grid from flapping: a box grows (with 15 % spare on each side) only
//! when the flagged cells leave it, and shrinks only when it is more than 2.5 times the
//! volume it needs. When the new boxes would hold more cells than the limit, the threshold is
//! raised until they fit.
//!
//! A resized level keeps the populations of every cell it shared with its old box; new cells
//! are filled from the parent like the ghost layer (trilinear density, velocity and strain,
//! regularised populations).

use super::{Field, Level, Macro, Refined, Region, GHOST};
use crate::geometry::Grid;
use crate::solver::{is_solid, Face, Setup, Solver};
use rayon::prelude::*;

/// What decides where the grid is refined while the flow runs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Criterion {
    /// |ω| Δx / U: vortices, wakes and boundary layers.
    #[default]
    Vorticity,
    /// |∇u| Δx / U: also shear layers and stagnation regions.
    VelocityGradient,
}

/// A box in physical coordinates, `(lo, hi)`.
pub type Bounds = ([f64; 3], [f64; 3]);

/// Settings for [`Refined::regrid`].
#[derive(Clone, Debug)]
pub struct Adapt {
    pub criterion: Criterion,
    /// Refine cells where the criterion exceeds this.
    pub threshold: f64,
    /// Free-stream speed in lattice units (the same on every level).
    pub u_ref: f64,
    /// Most cells all levels together may hold (0: no limit).
    pub max_cells: usize,
    /// Box each refinement level must always cover, finest last (level l at index l − 1).
    pub keep: Vec<Bounds>,
    /// Cells of level 0 kept clear of the first box at the domain faces (sponge and margin).
    pub clear: usize,
}

/// What a [`Refined::regrid`] did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RegridReport {
    /// Per refinement level (level l at index l − 1): its box was moved or resized.
    pub changed: Vec<bool>,
    /// Cells of all levels before and after.
    pub cells_before: usize,
    pub cells_after: usize,
    /// Threshold used (raised from the setting when the cell limit was reached).
    pub threshold: f64,
    /// The boxes the criterion asked for did not fit under the cell limit even at a raised
    /// threshold; the grid was left as it was.
    pub capped: bool,
}

impl RegridReport {
    pub fn any(&self) -> bool {
        self.changed.iter().any(|&c| c)
    }
}

/// Physical box covered by the cells of `g`.
pub fn grid_bounds(g: &Grid) -> Bounds {
    let d = g.dims();
    (std::array::from_fn(|a| g.origin[a] - 0.5 * g.dx), std::array::from_fn(|a| g.origin[a] + (d[a] as f64 - 0.5) * g.dx))
}

fn union(a: Bounds, b: Bounds) -> Bounds {
    (std::array::from_fn(|k| a.0[k].min(b.0[k])), std::array::from_fn(|k| a.1[k].max(b.1[k])))
}

fn grow(b: Bounds, m: [f64; 3]) -> Bounds {
    (std::array::from_fn(|k| b.0[k] - m[k]), std::array::from_fn(|k| b.1[k] + m[k]))
}

fn clip(b: Bounds, to: Bounds) -> Bounds {
    (std::array::from_fn(|k| b.0[k].max(to.0[k])), std::array::from_fn(|k| b.1[k].min(to.1[k])))
}

fn contains(outer: Bounds, inner: Bounds, tol: f64) -> bool {
    (0..3).all(|k| outer.0[k] <= inner.0[k] + tol && outer.1[k] >= inner.1[k] - tol)
}

fn volume(b: Bounds) -> f64 {
    (0..3).map(|k| (b.1[k] - b.0[k]).max(0.0)).product()
}

/// The box of cells of parent grid `p` that covers `b`, kept `edge` cells from its faces.
fn snap(p: &Grid, b: Bounds, edge: usize) -> Region {
    let d = p.dims();
    let cell = |x: f64, a: usize| (x - (p.origin[a] - 0.5 * p.dx)) / p.dx;
    let mut r = Region { lo: [0; 3], hi: [0; 3] };
    for a in 0..3 {
        r.lo[a] = ((cell(b.0[a], a) + 1e-6).floor().max(0.0) as usize).max(edge);
        r.hi[a] = ((cell(b.1[a], a) - 1e-6).ceil().max(0.0) as usize).min(d[a].saturating_sub(edge));
    }
    r
}

/// The grid of the level that covers `r` of parent `p`.
pub(crate) fn child_grid(p: &Grid, r: &Region) -> Grid {
    let dx = p.dx / 2.0;
    let origin = std::array::from_fn(|a| p.origin[a] + (r.lo[a] as f64 - 0.5) * p.dx + 0.5 * dx);
    Grid::new(r.size().map(|n| 2 * n), origin, dx)
}

fn same_grid(a: &Grid, b: &Grid) -> bool {
    a.dims() == b.dims() && (0..3).all(|k| (a.origin[k] - b.origin[k]).abs() < 1e-6 * a.dx)
}

/// Parent cells between a box and its parent's edge. Two are the least the coupling needs;
/// with three, a fine box ending in the wake close to its parent's end gave the sphere a
/// drag 1.8 % high (two interfaces crossing the wake three coarse cells apart), with six it
/// matched the fixed boxes to 0.01 %.
const MARGIN: f64 = 6.0;

impl Refined {
    /// The criterion at every cell of level `l` (0 at solid and ghost cells), lattice units
    /// divided by `u_ref`: |ω| Δx / U or |∇u| Δx / U.
    pub fn indicator(&self, l: usize, criterion: Criterion, u_ref: f64) -> Vec<f32> {
        let s = &self.levels[l].solver;
        let g = s.grid;
        let field = Field::new(s, [0; 3], g.dims());
        let inv = 1.0 / u_ref as f32;
        (0..g.n())
            .into_par_iter()
            .map(|i| {
                let f = s.flags[i];
                if is_solid(f) || f == GHOST {
                    return 0.0;
                }
                let du = field.grad_at(g.coords3(i));
                let v = match criterion {
                    Criterion::Vorticity => {
                        let w = [du[2][1] - du[1][2], du[0][2] - du[2][0], du[1][0] - du[0][1]];
                        (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt()
                    }
                    Criterion::VelocityGradient => du.iter().flatten().map(|v| v * v).sum::<f64>().sqrt(),
                };
                v as f32 * inv
            })
            .collect()
    }

    /// Move and resize the refinement boxes to follow the flow (see the module text). Levels
    /// whose box stays are left untouched; the coupling is rebuilt either way when anything
    /// changed. The number of levels does not change.
    pub fn regrid(&mut self, a: &Adapt) -> Result<RegridReport, String> {
        let (mut report, grids) = self.plan_regrid(a)?;
        if let Some(g) = grids {
            self.apply_regrid(&g)?;
            report.cells_after = self.cells().0;
        }
        Ok(report)
    }

    /// The first half of [`Refined::regrid`]: the new grids, `None` when nothing changes. It
    /// reads only the levels that have a finer one (the finest level's state is not needed).
    pub fn plan_regrid(&self, a: &Adapt) -> Result<(RegridReport, Option<Vec<Grid>>), String> {
        let n = self.levels.len();
        let before = self.cells().0;
        let mut report = RegridReport { changed: vec![false; n.saturating_sub(1)], cells_before: before, cells_after: before, threshold: a.threshold, capped: false };
        if n < 2 {
            return Ok((report, None));
        }
        if a.keep.len() != n - 1 {
            return Err(format!("{} keep boxes for {} refinement levels", a.keep.len(), n - 1));
        }
        // criterion on every level that has a finer one
        let ind: Vec<Vec<f32>> = (0..n - 1).map(|l| self.indicator(l, a.criterion, a.u_ref)).collect();
        let cur: Vec<Grid> = self.levels.iter().map(|lv| lv.solver.grid).collect();
        let mut thr = a.threshold;
        let mut plan = None;
        for _ in 0..10 {
            let grids = self.plan(a, &ind, &cur, thr)?;
            let cells: usize = grids.iter().map(|g| g.n()).sum();
            if a.max_cells == 0 || cells <= a.max_cells || grids.iter().zip(&cur).all(|(g, c)| same_grid(g, c)) {
                plan = Some(grids);
                break;
            }
            thr *= 1.4;
        }
        report.threshold = thr;
        let Some(grids) = plan else {
            report.capped = true;
            return Ok((report, None));
        };
        for l in 1..n {
            report.changed[l - 1] = !same_grid(&grids[l], &cur[l]);
        }
        if !report.any() {
            return Ok((report, None));
        }
        report.cells_after = grids.iter().map(|g| g.n()).sum();
        Ok((report, Some(grids)))
    }

    /// The second half of [`Refined::regrid`]: move the levels onto `grids` (from
    /// [`Refined::plan_regrid`]).
    pub fn apply_regrid(&mut self, grids: &[Grid]) -> Result<(), String> {
        let n = self.levels.len();
        assert_eq!(grids.len(), n);
        let cur: Vec<Grid> = self.levels.iter().map(|lv| lv.solver.grid).collect();
        // rebuild top-down: each level's new cells come from its (already rebuilt) parent
        for l in 1..n {
            let pg = grids[l - 1];
            let g = grids[l];
            let r = Region {
                lo: std::array::from_fn(|k| ((g.origin[k] - 0.5 * g.dx - (pg.origin[k] - 0.5 * pg.dx)) / pg.dx).round() as usize),
                hi: std::array::from_fn(|k| ((g.origin[k] - 0.5 * g.dx - (pg.origin[k] - 0.5 * pg.dx)) / pg.dx).round() as usize + g.dims()[k] / 2),
            };
            self.levels[l].region = Some(r);
            if !same_grid(&g, &cur[l]) {
                let finest = l + 1 == n;
                let lv = self.resized(l, g, finest)?;
                self.levels[l] = lv;
            }
        }
        for l in 1..n {
            self.couple(l);
        }
        self.recouple_state();
        Ok(())
    }

    /// New grids of all levels (level 0 unchanged) for threshold `thr`.
    fn plan(&self, a: &Adapt, ind: &[Vec<f32>], cur: &[Grid], thr: f64) -> Result<Vec<Grid>, String> {
        let n = cur.len();
        let g0 = cur[0];
        let dxs: Vec<f64> = (0..n).map(|l| g0.dx / (1u64 << l) as f64).collect();
        // where each level may reach: level 1 keeps `clear` coarse cells from the faces, each
        // further level MARGIN parent cells inside its parent's reach
        let mut reach = vec![grid_bounds(&g0); n];
        reach[1] = grow(reach[0], [-(a.clear as f64) * dxs[0]; 3]);
        for l in 2..n {
            reach[l] = grow(reach[l - 1], [-MARGIN * dxs[l - 1]; 3]);
        }
        // boxes, finest first: what the criterion and the part need, plus room for the box
        // inside, then hysteresis against the current box
        let mut want = vec![grid_bounds(&g0); n];
        for l in (1..n).rev() {
            let g = cur[l - 1];
            let mut t = a.keep[l - 1];
            if let Some(f) = flagged(&g, &ind[l - 1], thr as f32) {
                t = union(t, f);
            }
            if l + 1 < n {
                t = union(t, grow(want[l + 1], [MARGIN * dxs[l]; 3]));
            }
            // the part's box always stays, even where it reaches closer to the faces
            t = union(clip(t, reach[l]), a.keep[l - 1]);
            let c = grid_bounds(&cur[l]);
            want[l] = if contains(c, t, 1e-9 * dxs[l]) && volume(c) <= 2.5 * volume(t) {
                c
            } else {
                let spare: [f64; 3] = std::array::from_fn(|k| (0.15 * (t.1[k] - t.0[k])).max(2.0 * dxs[l - 1]));
                // the spare room never pushes a box past its reach, and never shrinks it below
                // what the finer box needs
                union(clip(grow(t, spare), reach[l]), t)
            };
        }
        // snap top-down onto each new parent
        let mut grids = vec![g0];
        for l in 1..n {
            let p = grids[l - 1];
            let edge = if l == 1 { a.clear } else { 2 };
            let r = snap(&p, want[l], edge);
            let d = p.dims();
            for k in 0..3 {
                if r.lo[k] < 2 || r.hi[k] + 2 > d[k] || r.hi[k] < r.lo[k] + 4 {
                    return Err(format!("refinement level {l} does not fit inside level {} with a margin", l - 1));
                }
            }
            grids.push(child_grid(&p, &r));
        }
        // each box must still hold the next one with two parent cells of margin and the part
        for l in 1..n {
            let b = grid_bounds(&grids[l]);
            if !contains(b, a.keep[l - 1], 1e-9 * dxs[l]) {
                return Err(format!("refinement level {l} no longer covers the part"));
            }
            if l + 1 < n && !contains(grow(b, [-2.0 * dxs[l]; 3]), grid_bounds(&grids[l + 1]), 1e-6 * dxs[l]) {
                return Err(format!("refinement level {} does not fit inside level {l} with a margin", l + 1));
            }
        }
        Ok(grids)
    }

    /// Level `l` rebuilt over grid `g`: shared cells keep their populations, new ones are
    /// filled from the parent (level `l − 1`, already on its new grid).
    fn resized(&mut self, l: usize, g: Grid, finest: bool) -> Result<Level, String> {
        let r = self.levels[l].region.unwrap();
        let old = &mut self.levels[l].solver;
        let setup = Setup {
            grid: g,
            collision: old.collision,
            faces: [[Face::Periodic; 2]; 3],
            nu: old.nu,
            smagorinsky: old.relax.les.then(|| old.relax.cs2.sqrt()),
            obstacles: if finest { std::mem::take(&mut old.obstacles) } else { vec![] },
            velocity: Box::new(|_| [0.0; 3]),
            ramp_steps: 0,
            incompressible: old.relax.inc,
            sponge: None,
            precision: old.precision(),
        };
        let mut s = Solver::new(setup);
        let d = g.dims();
        for idx in 0..g.n() {
            let c = g.coords3(idx);
            if (0..3).any(|k| c[k] == 0 || c[k] + 1 == d[k]) {
                if is_solid(s.flags[idx]) {
                    self.levels[l].solver.obstacles = std::mem::take(&mut s.obstacles);
                    return Err(format!("the part reaches the edge of refinement level {l}"));
                }
                s.flags[idx] = GHOST;
            }
        }
        let old = &self.levels[l].solver;
        let parent = &self.levels[l - 1].solver;
        let pg = parent.grid;
        // the parent around the new box, for filling new cells
        let field = Field::new(parent, r.lo.map(|v| v - 2), std::array::from_fn(|k| r.hi[k] + 2));
        let og = old.grid;
        let od = og.dims();
        let off: [i64; 3] = std::array::from_fn(|k| ((g.origin[k] - og.origin[k]) / g.dx).round() as i64);
        // the same zones on the new cells, their disks pushing as they do now
        s.lay_zones(old.zones.zones.clone(), l as u32, old.zones.room, Some(old.zones.loads()));
        let (lat, relax, q) = (s.lat, s.relax, s.lat.q);
        let (flags, zones) = (&s.flags, &s.zones);
        s.src.fill_cells(q, |idx, cell| {
            let c = g.coords3(idx);
            let oc: [i64; 3] = std::array::from_fn(|k| c[k] as i64 + off[k]);
            if (0..3).all(|k| oc[k] >= 0 && (oc[k] as usize) < od[k]) {
                let oi = og.idx(oc[0] as usize, oc[1] as usize, oc[2] as usize);
                old.src.cell(oi, q, cell);
            } else if !is_solid(flags[idx]) {
                // the child's time step is half the parent's
                let m: Macro = field.interp(&pg, g.center(c[0], c[1], c[2]), 0.5);
                super::rebuild_with(lat, relax, zones.at(idx), &m, cell);
            }
        });
        s.sync_buffers();
        s.time = old.time;
        s.force = old.force;
        s.torque = old.torque;
        s.moment_ref = old.moment_ref;
        Ok(Level { solver: s, region: Some(r), ghosts: vec![], covered: vec![], old: vec![], new: vec![] })
    }
}

/// Physical box around the cells of grid `g` whose indicator exceeds `thr`, one cell wider
/// on each side; `None` when no cell does.
fn flagged(g: &Grid, ind: &[f32], thr: f32) -> Option<Bounds> {
    let d = g.dims();
    let (lo, hi) = ind
        .par_iter()
        .enumerate()
        .filter(|(_, &v)| v > thr)
        .map(|(i, _)| {
            let c = g.coords3(i);
            (c, c)
        })
        .reduce(|| ([usize::MAX; 3], [0; 3]), |a, b| (std::array::from_fn(|k| a.0[k].min(b.0[k])), std::array::from_fn(|k| a.1[k].max(b.1[k]))));
    if lo[0] == usize::MAX {
        return None;
    }
    let _ = d;
    Some((std::array::from_fn(|k| g.origin[k] + (lo[k] as f64 - 1.5) * g.dx), std::array::from_fn(|k| g.origin[k] + (hi[k] as f64 + 1.5) * g.dx)))
}
