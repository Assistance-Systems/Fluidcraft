// SPDX-License-Identifier: AGPL-3.0-or-later
//! The 2D backward-facing step of Driver & Seegmiller (1985) as the NASA Turbulence Modeling
//! Resource (TMR) sets it up ("2DBFS", <https://turbmodels.larc.nasa.gov/backstep_val.html>),
//! for any RANS model and wall treatment.
//!
//! A turbulent boundary layer, about 1.5 H thick, runs over a step of height H into a channel
//! 9/8 as tall. The flow separates at the step's edge and reattaches on the floor behind it at
//! x/H = 6.26 ± 0.10 in the experiment; the reattachment length is the case's key measure.
//!
//! **Geometry** (lengths in step heights, H = 1; x = 0 at the step):
//! * inflow channel 1 < y < 9 from the inlet at x = −130 to the step;
//! * the step face x = 0, 0 < y < 1;
//! * the channel behind the step 0 < y < 9 up to the outlet at x = 50;
//! * floor ("bottom") and roof ("top") are no-slip walls from x = −110 on; ahead of that both
//!   are symmetry planes ("symmetry"), as in TMR, so the uniform inflow meets the walls at a
//!   leading edge. TMR chose the inflow length so that the boundary layers growing from there
//!   have about the measured thickness and skin friction near x/H = −4.
//!
//! **Flow:** incompressible, Re_H = U_ref H / ν = 36 000, where U_ref is the speed at the
//! centre of the channel near x/H = −4 (TMR's reference for C_f, C_p and the profiles; TMR
//! runs M = 0.128 with a back pressure that gives that Mach number there). The inlet speed is
//! [`U_IN`], chosen so that U_ref comes out close to 1; the post-processing normalises with the
//! U_ref of the solution itself. Inlet turbulence: TMR's free stream, Tu = 0.061 % and
//! ν_t/ν = 0.009 ([`tmr_freestream`]); models that carry other quantities convert from k and ω.
//!
//! **Mesh** ([`mesh`], [`Grid`]): structured hexahedra, one cell thick (2D), in TMR's four
//! zones (inflow channel, approach to the step, the bubble 0 < x < 8, recovery to the
//! outlet). The column next to the step is thin (y+ ≈ 1 on the step face too) and the columns
//! behind it grow to a uniform spacing. With columns as wide as the uniform spacing the
//! SIMPLEC iteration ends in a limit cycle in the cells at the step's edge (see the validation
//! README). The cells are rectangles: unlike TMR's grids, whose lines spread out behind the
//! step's edge, the fine rows along y = 1 run on to the outlet. [`Grid::spread`] spreads them
//! as TMR does, but the sheared cells this makes in the shear layer keep the iteration from
//! settling.
//!
//! **Iteration** ([`Controls`], [`solve_with`]): SIMPLEC from a uniform start until the
//! residuals fall below a tolerance or the solution stops changing (the reattachment point and
//! the wall shear of the recovery, [`Watch`]); [`converged`] tells which, and whether the
//! residuals are low enough.
//!
//! **Post-processing** ([`Results`]): the reattachment point x_r/H (where the wall shear on
//! the floor behind the step turns positive), C_f and C_p along the lower wall at the measured
//! stations (C_p shifted to zero at x/H = 40, as TMR plots it), and u/U_ref profiles at
//! x/H = −4, 1, 4, 6 and 10. The reference numbers (the experiment and TMR's CFL3D results)
//! are read from `validation/fv-backstep/reference.csv` ([`reference`]); [`shape_checks`]
//! and [`compare`] turn a solution into checks that any model can be held to.

use fluidcraft_fv::simple::{FlowBc, Residuals, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::{grad, FvMesh, V3};
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::time::Instant;

/// Reynolds number on the step height and U_ref.
pub const RE_H: f64 = 36_000.0;
/// Kinematic viscosity for H = 1 and U_ref = 1.
pub const NU: f64 = 1.0 / RE_H;
/// Inlet speed: the boundary layers on both walls displace the flow, so the centre of the
/// channel near the step runs faster than the inlet. With this speed U_ref is close to 1.
pub const U_IN: f64 = 0.95;
/// TMR's Mach number, for the free-stream turbulence (k and ω scale with the speed of sound).
pub const MACH: f64 = 0.128;
/// Inlet, start of the walls, outlet (x/H).
pub const X_IN: f64 = -130.0;
pub const X_WALL: f64 = -110.0;
pub const X_OUT: f64 = 50.0;
/// The roof (y/H); the floor is at y = 1 ahead of the step and at y = 0 behind it.
pub const Y_TOP: f64 = 9.0;
/// Where U_ref is taken: the centre of the inflow channel at x/H = −4.
pub const X_REF: f64 = -4.0;
pub const Y_REF: f64 = 5.0;
/// C_p is shifted to zero here (TMR's convention for the plots, also used by the data).
pub const X_CP_ZERO: f64 = 40.0;
/// Stations of the velocity profiles (x/H).
pub const PROFILE_STATIONS: [f64; 5] = [-4.0, 1.0, 4.0, 6.0, 10.0];
/// Span of the one-cell-thick mesh.
pub const SPAN: f64 = 0.1;

/// TMR's free stream for the k-ω models, in units of the speed of sound a = U_ref / M:
/// k = 9e-9 a², ω = 1e-6 a²/ν, i.e. Tu = 0.061 % and ν_t/ν = 0.009.
pub fn tmr_freestream() -> Inflow {
    let a2 = (1.0 / MACH).powi(2);
    Inflow {
        k: 9e-9 * a2,
        omega: 1e-6 * a2 / NU,
    }
}

/// Cell counts and wall spacing of a mesh (lengths in step heights).
#[derive(Clone, Copy, Debug)]
pub struct Grid {
    /// Columns along the symmetry planes ahead of the walls, −130 < x < −110.
    pub nx_ahead: usize,
    /// Columns along the inflow channel, −110 < x < −4.
    pub nx_inflow: usize,
    /// Columns in the approach to the step, −4 < x < 0, growing upstream from the step.
    pub nx_approach: usize,
    /// Columns behind the step, 0 < x < 8 (see `step_cell`).
    pub nx_bubble: usize,
    /// Columns from x = 8 to the outlet, growing from the spacing of the bubble.
    pub nx_recovery: usize,
    /// Rows across the inflow channel, 1 < y < 9, clustered at both walls.
    pub ny_channel: usize,
    /// Rows across the step face, 0 < y < 1, clustered at both ends.
    pub ny_step: usize,
    /// Height of the cells on the floor and the roof (and of the rows along y = 1). With
    /// u_τ ≈ 0.038 U_ref ahead of the step, 1.5e-3 puts the first cell centre at y+ ≈ 1.
    pub first: f64,
    /// Length of the first wall cell at the walls' leading edge, x = −110.
    pub leading_edge: f64,
    /// Distance behind the step over which the fine rows along y = 1 spread out (as in TMR's
    /// grids): from there on the rows are clustered only at the floor and the roof. 0 keeps
    /// every cell a rectangle.
    pub spread: f64,
    /// Width of the column next to the step; behind it the columns grow by `step_growth` per
    /// column up to a uniform spacing. 0: uniform spacing from the step on.
    pub step_cell: f64,
    pub step_growth: f64,
}

impl Grid {
    /// About 11 000 cells, y+ ≈ 1 on every wall: the quick test.
    pub fn coarse() -> Grid {
        Grid {
            nx_ahead: 4,
            nx_inflow: 40,
            nx_approach: 24,
            nx_bubble: 82,
            nx_recovery: 24,
            ny_channel: 48,
            ny_step: 32,
            first: 1.5e-3,
            leading_edge: 1.0,
            spread: 0.0,
            step_cell: 2e-3,
            step_growth: 1.2,
        }
    }

    /// Every count multiplied by `f` (rounded), the first cell, the leading-edge cell and the
    /// column at the step divided by it, and the `f`-th root of the growth behind the step: a
    /// member of the same family, `f` times finer.
    pub fn refined(&self, f: f64) -> Grid {
        let n = |v: usize| ((v as f64 * f).round() as usize).max(2);
        Grid {
            nx_ahead: n(self.nx_ahead),
            nx_inflow: n(self.nx_inflow),
            nx_approach: n(self.nx_approach),
            nx_bubble: n(self.nx_bubble),
            nx_recovery: n(self.nx_recovery),
            ny_channel: n(self.ny_channel),
            ny_step: n(self.ny_step),
            first: self.first / f,
            leading_edge: self.leading_edge / f,
            spread: self.spread,
            step_cell: self.step_cell / f,
            step_growth: self.step_growth.powf(1.0 / f),
        }
    }

    pub fn cells(&self) -> usize {
        let up = self.nx_ahead + self.nx_inflow + self.nx_approach;
        let down = self.nx_bubble + self.nx_recovery;
        up * self.ny_channel + down * (self.ny_channel + self.ny_step)
    }

    /// x of the mesh lines, inlet to outlet.
    pub fn x_nodes(&self) -> Vec<f64> {
        let bubble = if self.step_cell > 0.0 {
            capped(self.nx_bubble, 8.0, self.step_cell, self.step_growth)
        } else {
            (0..=self.nx_bubble)
                .map(|i| i as f64 * 8.0 / self.nx_bubble as f64)
                .collect()
        };
        let d0 = bubble[1];
        let d8 = bubble[self.nx_bubble] - bubble[self.nx_bubble - 1];
        // approach: growing upstream from the spacing at the step
        let approach = super::graded(self.nx_approach, 4.0, d0);
        let d4 = approach[self.nx_approach] - approach[self.nx_approach - 1];
        let mut x: Vec<f64> = vec![];
        // ahead of the walls: growing towards the inlet from the leading-edge cell
        let ahead = super::graded(self.nx_ahead, X_WALL - X_IN, self.leading_edge);
        x.extend(ahead.iter().rev().map(|v| X_WALL - v));
        let inflow = two_sided(self.nx_inflow, X_REF - X_WALL, self.leading_edge, d4);
        x.extend(inflow.iter().skip(1).map(|v| X_WALL + v));
        x.extend(approach.iter().rev().skip(1).map(|v| -v));
        x.extend(bubble.iter().skip(1));
        let recovery = super::graded(self.nx_recovery, X_OUT - 8.0, d8);
        x.extend(recovery.iter().skip(1).map(|v| 8.0 + v));
        x
    }

    /// y of the mesh lines at the step, floor behind the step to the roof; the step's edge
    /// (y = 1) is line `ny_step`. Ahead of the step the lines from there up are the same.
    pub fn y_nodes(&self) -> Vec<f64> {
        let mut y = two_sided(self.ny_step, 1.0, self.first, self.first);
        let channel = two_sided(self.ny_channel, Y_TOP - 1.0, self.first, self.first);
        y.extend(channel.iter().skip(1).map(|v| 1.0 + v));
        y
    }

    /// y of the mesh lines from x = `spread` on: clustered at the floor and the roof only, line
    /// `ny_step` still at y = 1.
    pub fn y_nodes_far(&self) -> Vec<f64> {
        let mut y = super::graded(self.ny_step, 1.0, self.first);
        let s1 = y[self.ny_step] - y[self.ny_step - 1];
        let channel = two_sided(self.ny_channel, Y_TOP - 1.0, s1, self.first);
        y.extend(channel.iter().skip(1).map(|v| 1.0 + v));
        y
    }

    /// How far the lines at x ≥ 0 have moved from [`Grid::y_nodes`] to [`Grid::y_nodes_far`]:
    /// 0 at the step, 1 from x = `spread` on, smooth in between.
    pub fn spreading(&self, x: f64) -> f64 {
        if self.spread <= 0.0 {
            return 0.0;
        }
        let t = (x / self.spread).clamp(0.0, 1.0);
        t * t * (3.0 - 2.0 * t)
    }
}

/// Node positions from 0 to `len` for `n` cells whose sizes grow geometrically from `d0` at
/// the start and from `d1` at the end, by the same ratio, towards a widest cell in between:
/// cell i has the size min(d0 rⁱ, d1 rⁿ⁻¹⁻ⁱ), with r found so the cells fill `len`. When the
/// two do not meet, the sizes simply grow from `d0`, and the last one stays below `d1`.
pub fn two_sided(n: usize, len: f64, d0: f64, d1: f64) -> Vec<f64> {
    let sizes = |r: f64| -> Vec<f64> {
        (0..n)
            .map(|i| (d0 * r.powi(i as i32)).min(d1 * r.powi((n - 1 - i) as i32)))
            .collect()
    };
    let total = |r: f64| sizes(r).iter().sum::<f64>();
    assert!(
        total(1.0) < len,
        "{n} cells of at least {} do not fit in {len}",
        d0.min(d1)
    );
    let (mut lo, mut hi) = (1.0f64, 2.0f64);
    while total(hi) < len {
        hi *= 2.0;
    }
    for _ in 0..200 {
        let r = 0.5 * (lo + hi);
        if total(r) < len {
            lo = r
        } else {
            hi = r
        }
    }
    let s = sizes(0.5 * (lo + hi));
    let scale = len / s.iter().sum::<f64>();
    let mut x = vec![0.0];
    for v in s {
        x.push(x.last().unwrap() + v * scale);
    }
    x
}

/// Node positions from 0 to `len` for `n` cells that grow from `first` by `ratio` per cell up
/// to a largest size, which is found so the cells fill `len` (uniform from there on).
pub fn capped(n: usize, len: f64, first: f64, ratio: f64) -> Vec<f64> {
    let sizes = |cap: f64| -> Vec<f64> { (0..n).map(|i| (first * ratio.powi(i as i32)).min(cap)).collect() };
    let total = |cap: f64| sizes(cap).iter().sum::<f64>();
    assert!(
        first * n as f64 <= len,
        "{n} cells of at least {first} do not fit in {len}"
    );
    let (mut lo, mut hi) = (first, len);
    for _ in 0..200 {
        let c = 0.5 * (lo + hi);
        if total(c) < len {
            lo = c
        } else {
            hi = c
        }
    }
    let s = sizes(0.5 * (lo + hi));
    let scale = len / s.iter().sum::<f64>();
    let mut x = vec![0.0];
    for v in s {
        x.push(x.last().unwrap() + v * scale);
    }
    x
}

/// The mesh: quadrilaterals on the vertical lines [`Grid::x_nodes`] and the rows
/// [`Grid::y_nodes`] (spreading out behind the step if `spread` > 0), without the block under
/// the inflow channel (x < 0, y < 1). Patches: inlet, outlet, symmetry (floor and roof ahead
/// of x = −110), bottom (floor at y = 1 ahead of the step and at y = 0 behind it), step (the
/// face x = 0, 0 < y < 1), top (roof), frontAndBack.
pub fn mesh(g: &Grid) -> PolyMesh {
    let xs = g.x_nodes();
    let ys = g.y_nodes();
    let far = g.y_nodes_far();
    let (nx, ny) = (xs.len() - 1, ys.len() - 1);
    let i_step = g.nx_ahead + g.nx_inflow + g.nx_approach;
    let j_edge = g.ny_step;
    assert!(xs[i_step].abs() < 1e-12 && (ys[j_edge] - 1.0).abs() < 1e-12);
    // a point (i, j) of the plane exists unless it lies under the inflow channel
    let exists = |i: usize, j: usize| i >= i_step || j >= j_edge;
    let mut id = vec![usize::MAX; (nx + 1) * (ny + 1)];
    let mut plane = vec![];
    for j in 0..=ny {
        for i in 0..=nx {
            if exists(i, j) {
                id[i + (nx + 1) * j] = plane.len();
                let b = if i > i_step { g.spreading(xs[i]) } else { 0.0 };
                plane.push([xs[i], ys[j] + b * (far[j] - ys[j])]);
            }
        }
    }
    let np = plane.len();
    let mut pts = Vec::with_capacity(2 * np);
    for z in [0.0, SPAN] {
        pts.extend(plane.iter().map(|p| [p[0], p[1], z]));
    }
    let pid = |i: usize, j: usize, k: usize| id[i + (nx + 1) * j] + k * np;
    let mut cells = vec![];
    for j in 0..ny {
        for i in 0..nx {
            if i < i_step && j < j_edge {
                continue;
            }
            let c = [
                pid(i, j, 0),
                pid(i + 1, j, 0),
                pid(i + 1, j + 1, 0),
                pid(i, j + 1, 0),
                pid(i, j, 1),
                pid(i + 1, j, 1),
                pid(i + 1, j + 1, 1),
                pid(i, j + 1, 1),
            ];
            cells.push(hex_faces(&c));
        }
    }
    let specs = [
        PatchSpec::new("inlet", PatchKind::Patch),
        PatchSpec::new("outlet", PatchKind::Patch),
        PatchSpec::new("symmetry", PatchKind::Symmetry),
        PatchSpec::new("bottom", PatchKind::Wall),
        PatchSpec::new("step", PatchKind::Wall),
        PatchSpec::new("top", PatchKind::Wall),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    let tol = 1e-9;
    build(pts, &cells, &specs, |_, p| {
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| p.iter().all(f);
        let xc = p.iter().map(|q| q[0]).sum::<f64>() / p.len() as f64;
        if all(&|q| q[2].abs() < tol) || all(&|q| (q[2] - SPAN).abs() < tol) {
            6
        } else if all(&|q| (q[0] - X_IN).abs() < tol) {
            0
        } else if all(&|q| (q[0] - X_OUT).abs() < tol) {
            1
        } else if all(&|q| q[0].abs() < tol) {
            4
        } else if xc < X_WALL {
            2
        } else if all(&|q| (q[1] - Y_TOP).abs() < tol) {
            5
        } else {
            3
        }
    })
    .unwrap()
}

/// How often (in iterations) [`solve_with`] looks at the solution ([`Watch`]).
pub const MONITOR_EVERY: usize = 25;

/// How the case is iterated.
#[derive(Clone, Copy, Debug)]
pub struct Controls {
    /// ν, under-relaxation of momentum and pressure, convection scheme.
    pub settings: Settings,
    /// Under-relaxation of the turbulence equations (the model's own default if `None`).
    pub alpha_turbulence: Option<f64>,
    /// Stop when all residuals are below this.
    pub tol: f64,
    /// Or stop once the solution has stopped changing over the last `window` iterations: the
    /// reattachment point stayed within a band `settle_x_r` wide (in H), and the wall shear in
    /// the recovery ([`Watch`]), which settles last, within `settle` of its value.
    pub settle_x_r: f64,
    pub settle: f64,
    pub window: usize,
    /// A run stopped that way counts as converged only if all its residuals are below this
    /// (a limit cycle somewhere in the field keeps them above it).
    pub stall: f64,
    pub max_iter: usize,
}

impl Default for Controls {
    /// Settings that converge the case robustly (see the validation README).
    fn default() -> Controls {
        Controls {
            settings: Settings {
                nu: NU,
                alpha_u: 0.8,
                alpha_p: 1.0,
                ..Default::default()
            },
            alpha_turbulence: None,
            tol: 1e-6,
            settle_x_r: 0.01,
            settle: 0.005,
            window: 300,
            stall: 1e-3,
            max_iter: 4000,
        }
    }
}

/// Why a run stopped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// All residuals fell below `tol`.
    Converged,
    /// The solution stopped changing.
    Settled,
    /// `max_iter` was reached.
    MaxIter,
    /// A residual turned NaN or infinite.
    Diverged,
}

/// What [`solve_with`] watches to see whether the solution still changes: the bubble, and the
/// recovery downstream, which settles last.
#[derive(Clone, Copy, Debug)]
pub struct Watch {
    pub iteration: usize,
    /// The reattachment point x_r/H, as in [`Results::x_r`].
    pub x_r: f64,
    /// Mean wall shear on the floor in the recovery, 16 < x/H < 36 (kinematic).
    pub tau_recovery: f64,
}

impl Watch {
    pub fn of(iteration: usize, s: &Simple) -> Watch {
        let wall = lower_wall(s);
        let behind: Vec<(f64, f64)> = wall.iter().filter(|w| w.x > 0.0).map(|w| (w.x, w.tau_x)).collect();
        let recovery: Vec<f64> = wall
            .iter()
            .filter(|w| w.x > 16.0 && w.x < 36.0)
            .map(|w| w.tau_x)
            .collect();
        Watch {
            iteration,
            x_r: bubble(&behind).0,
            tau_recovery: recovery.iter().sum::<f64>() / recovery.len().max(1) as f64,
        }
    }
}

/// How much the watched quantities moved over the last iterations of a run ([`Run::drift`]).
#[derive(Clone, Copy, Debug)]
pub struct Drift {
    /// Width of the band x_r stayed in, in H.
    pub x_r: f64,
    /// Width of the band of the recovery's wall shear, relative to its last value.
    pub tau_recovery: f64,
}

/// A converged (or not) run.
pub struct Run {
    pub simple: Simple,
    pub model: Model,
    pub treatment: WallTreatment,
    pub controls: Controls,
    pub iterations: usize,
    pub stop: Stop,
    pub residuals: Residuals,
    /// The watched quantities every [`MONITOR_EVERY`] iterations.
    pub history: Vec<Watch>,
    pub seconds: f64,
}

impl Run {
    /// How much the watched quantities moved over the last `window` iterations (infinite if the
    /// history is shorter or a quantity is missing from it).
    pub fn drift(&self, window: usize) -> Drift {
        let inf = Drift {
            x_r: f64::INFINITY,
            tau_recovery: f64::INFINITY,
        };
        let Some(last) = self.history.last() else {
            return inf;
        };
        if last.iteration < window {
            return inf;
        }
        let recent: Vec<&Watch> = self
            .history
            .iter()
            .filter(|h| h.iteration + window >= last.iteration)
            .collect();
        let band = |f: fn(&Watch) -> f64| {
            let v: Vec<f64> = recent.iter().map(|h| f(h)).collect();
            if v.iter().any(|x| !x.is_finite()) {
                return f64::INFINITY;
            }
            v.iter().cloned().fold(f64::MIN, f64::max) - v.iter().cloned().fold(f64::MAX, f64::min)
        };
        Drift {
            x_r: band(|h| h.x_r),
            tau_recovery: band(|h| h.tau_recovery) / last.tau_recovery.abs(),
        }
    }

    /// Whether the solution has stopped changing by the measures of `c` (see [`Controls`]).
    pub fn settled(&self, c: &Controls) -> bool {
        let d = self.drift(c.window);
        d.x_r < c.settle_x_r && d.tau_recovery < c.settle
    }

    /// The largest of the residuals of the last iteration.
    pub fn worst_residual(&self) -> f64 {
        let r = &self.residuals;
        r.u.iter()
            .take(self.simple.dims)
            .chain([&r.p])
            .chain(&r.turbulence)
            .cloned()
            .fold(0.0, f64::max)
    }
}

/// Set the case up on `mesh` with `model`, `treatment` and the inlet turbulence `inflow`, and
/// iterate SIMPLEC until the residuals fall below `c.tol`, the solution stops changing (see
/// [`Controls`]) or `c.max_iter` is reached. The flow starts uniform (U_IN ahead of the step,
/// 8/9 of it behind) with the inflow turbulence. `log` is called every iteration (iteration,
/// residuals, the solver).
pub fn solve_with(
    mesh: PolyMesh,
    model: Model,
    treatment: WallTreatment,
    inflow: Inflow,
    c: &Controls,
    mut log: impl FnMut(usize, &Residuals, &Simple),
) -> Run {
    let t0 = Instant::now();
    let bcs = [
        ("inlet", FlowBc::inlet(|_| [U_IN, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("bottom", FlowBc::Wall([0.0; 3])),
        ("step", FlowBc::Wall([0.0; 3])),
        ("top", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, c.settings).unwrap();
    s.set_velocity(|x| [if x[0] < 0.0 { U_IN } else { U_IN * 8.0 / 9.0 }, 0.0, 0.0]);
    s.enable_turbulence(model, treatment, inflow, &[]).unwrap();
    if let (Some(a), Some(t)) = (c.alpha_turbulence, s.turbulence.as_mut()) {
        t.model.set_relaxation(a);
    }
    let mut run = Run {
        simple: s,
        model,
        treatment,
        controls: *c,
        iterations: 0,
        stop: Stop::MaxIter,
        residuals: Residuals {
            u: [f64::NAN; 3],
            p: f64::NAN,
            continuity: f64::NAN,
            turbulence: [f64::NAN; 2],
            scalars: f64::NAN,
        },
        history: vec![],
        seconds: 0.0,
    };
    while run.iterations < c.max_iter {
        run.iterations += 1;
        let it = run.iterations;
        run.residuals = run.simple.iterate();
        log(it, &run.residuals, &run.simple);
        let r = &run.residuals;
        if r.u.iter().chain([&r.p]).chain(&r.turbulence).any(|v| !v.is_finite()) {
            run.stop = Stop::Diverged;
            break;
        }
        if r.below(run.simple.dims, c.tol) {
            run.stop = Stop::Converged;
            break;
        }
        if it.is_multiple_of(MONITOR_EVERY) {
            run.history.push(Watch::of(it, &run.simple));
            if run.settled(c) {
                run.stop = Stop::Settled;
                break;
            }
        }
    }
    run.seconds = t0.elapsed().as_secs_f64();
    run
}

/// Whether a run converged: all residuals below `tol`, or the solution settled with the
/// residuals below `stall` (see [`Controls`]).
pub fn converged(run: &Run) -> Check {
    let c = &run.controls;
    let worst = run.worst_residual();
    let ok = match run.stop {
        Stop::Converged => true,
        Stop::Settled => worst < c.stall,
        Stop::MaxIter | Stop::Diverged => false,
    };
    let d = run.drift(c.window);
    Check::new(
        ok,
        format!(
            "converged ({:?} after {} iterations): over the last {} iterations x_r moved {:.4} H (limit {}), the recovery's wall shear {:.2} % (limit {} %); largest residual {worst:.1e} (limit {:.0e})",
            run.stop,
            run.iterations,
            c.window,
            d.x_r,
            c.settle_x_r,
            100.0 * d.tau_recovery,
            100.0 * c.settle,
            if run.stop == Stop::Converged { c.tol } else { c.stall }
        ),
    )
}

/// [`solve_with`] with the default [`Controls`], no log.
pub fn solve(mesh: PolyMesh, model: Model, treatment: WallTreatment, inflow: Inflow) -> Run {
    solve_with(mesh, model, treatment, inflow, &Controls::default(), |_, _, _| {})
}

/// How often [`progress`] prints.
pub const PROGRESS_EVERY: usize = 500;

/// A `log` for [`solve_with`]: every [`PROGRESS_EVERY`] iterations, print the residuals, the
/// reattachment point and C_f in the recovery (which settles last), so that a long run shows
/// how it is getting on.
pub fn progress(it: usize, r: &Residuals, s: &Simple) {
    if !it.is_multiple_of(PROGRESS_EVERY) {
        return;
    }
    let res = Results::new(s, &[]);
    println!(
        "  iteration {it}: residuals u {:.1e} {:.1e}, p {:.1e}, turbulence {:.1e} {:.1e}; x_r/H {:.3}, C_f at x/H = 20, 30, 40: {:.3e}, {:.3e}, {:.3e}",
        r.u[0],
        r.u[1],
        r.p,
        r.turbulence[0],
        r.turbulence[1],
        res.x_r,
        res.cf_at(20.0),
        res.cf_at(30.0),
        res.cf_at(40.0)
    );
}

/// Value of a cell field at a point: the nearest cell centre's value moved there with the cell
/// gradient (second order on smooth fields).
pub fn probe(s: &Simple, field: &[f64], gradient: &[V3], p: V3) -> f64 {
    let cc = s.m.mesh.cell_centres();
    let c = (0..cc.len())
        .min_by(|&a, &b| dist2(cc[a], p).total_cmp(&dist2(cc[b], p)))
        .unwrap();
    field[c] + (0..3).map(|i| gradient[c][i] * (p[i] - cc[c][i])).sum::<f64>()
}

fn dist2(a: V3, b: V3) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum()
}

/// One wall face of the lower wall ("bottom"): position, wall shear (x component, kinematic)
/// and the wall pressure (kinematic).
#[derive(Clone, Copy, Debug)]
pub struct WallPoint {
    pub x: f64,
    pub tau_x: f64,
    pub p: f64,
}

/// The faces of the lower wall, sorted by x.
pub fn lower_wall(s: &Simple) -> Vec<WallPoint> {
    let m = &s.m;
    let range = m.mesh.patch("bottom").expect("the backward-facing step mesh").faces();
    let fc = m.mesh.face_centres();
    let own = m.mesh.owner();
    let gp = grad::least_squares(m, &s.p);
    let mut out: Vec<WallPoint> = s
        .wall_shear()
        .into_iter()
        .filter(|(f, _)| range.contains(f))
        .map(|(f, tau)| {
            let c = own[f];
            let p = s.p.cells[c] + (0..3).map(|i| gp[c][i] * m.delta[f][i]).sum::<f64>();
            WallPoint {
                x: fc[f][0],
                tau_x: tau[0],
                p,
            }
        })
        .collect();
    out.sort_by(|a, b| a.x.total_cmp(&b.x));
    out
}

/// Linear interpolation in a table sorted by x; NaN outside it.
pub fn interpolate(table: &[(f64, f64)], x: f64) -> f64 {
    table
        .windows(2)
        .find(|w| w[0].0 <= x && x <= w[1].0)
        .map(|w| {
            let ((x0, y0), (x1, y1)) = (w[0], w[1]);
            if x1 > x0 {
                y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            } else {
                y0
            }
        })
        .unwrap_or(f64::NAN)
}

/// Where a table crosses zero between two of its points, interpolated linearly.
fn zero_crossing(a: (f64, f64), b: (f64, f64)) -> f64 {
    a.0 + (b.0 - a.0) * a.1 / (a.1 - b.1)
}

/// The bubble behind the step from the wall shear (x, τ_x) on the floor behind it, sorted by
/// x: the reattachment point (where τ_x turns positive after its minimum), the end of the
/// corner bubble (where it last turns negative before the minimum) and the index of the
/// minimum. NaN where there is no such crossing.
fn bubble(behind: &[(f64, f64)]) -> (f64, f64, usize) {
    let k_min = (0..behind.len())
        .min_by(|&a, &b| behind[a].1.total_cmp(&behind[b].1))
        .unwrap();
    let mut x_r = f64::NAN;
    let mut x_corner = f64::NAN;
    if behind[k_min].1 < 0.0 {
        if let Some(k) = (k_min..behind.len() - 1).find(|&k| behind[k].1 < 0.0 && behind[k + 1].1 >= 0.0) {
            x_r = zero_crossing(behind[k], behind[k + 1]);
        }
        if let Some(k) = (0..k_min).rev().find(|&k| behind[k].1 >= 0.0 && behind[k + 1].1 < 0.0) {
            x_corner = zero_crossing(behind[k], behind[k + 1]);
        }
    }
    (x_r, x_corner, k_min)
}

/// The reattachment point x_r/H of a solution, as in [`Results::x_r`].
pub fn reattachment(s: &Simple) -> f64 {
    let behind: Vec<(f64, f64)> = lower_wall(s)
        .iter()
        .filter(|w| w.x > 0.0)
        .map(|w| (w.x, w.tau_x))
        .collect();
    bubble(&behind).0
}

/// What the case measures in a solution.
#[derive(Clone, Debug)]
pub struct Results {
    /// Speed at the centre of the channel at x/H = −4.
    pub u_ref: f64,
    /// Reattachment point x_r/H: where C_f on the floor turns from negative to positive
    /// downstream of its minimum. NaN if the flow does not separate.
    pub x_r: f64,
    /// End of the corner bubble at the foot of the step (where C_f turns negative behind the
    /// step), NaN if there is none.
    pub x_corner: f64,
    /// Smallest C_f behind the step and where it is.
    pub cf_min: (f64, f64),
    /// C_f = τ_w / (½ U_ref²) along the lower wall (x, C_f), sorted by x.
    pub cf: Vec<(f64, f64)>,
    /// C_p along the lower wall, zero at x/H = 40.
    pub cp: Vec<(f64, f64)>,
    /// u/U_ref along vertical lines at [`PROFILE_STATIONS`]: (x, [(y, u)]).
    pub profiles: Vec<(f64, Vec<(f64, f64)>)>,
    /// Smallest, largest and mean y+ of the wall cells.
    pub y_plus: (f64, f64, f64),
    /// Largest ν_t / ν.
    pub nut_max: f64,
}

impl Results {
    /// Evaluate a solution. Profiles are sampled at the heights `ys` (all of them that lie in
    /// the fluid at each station).
    pub fn new(s: &Simple, ys: &[f64]) -> Results {
        let gu = grad::least_squares(&s.m, &s.u[0]);
        let u = &s.u[0].cells;
        let u_ref = probe(s, u, &gu, [X_REF, Y_REF, 0.5 * SPAN]);
        let q = 0.5 * u_ref * u_ref;
        let wall = lower_wall(s);
        let cf: Vec<(f64, f64)> = wall.iter().map(|w| (w.x, w.tau_x / q)).collect();
        let pw: Vec<(f64, f64)> = wall.iter().map(|w| (w.x, w.p)).collect();
        let p0 = interpolate(&pw, X_CP_ZERO);
        let cp = pw.iter().map(|&(x, p)| (x, (p - p0) / q)).collect();
        let behind: Vec<(f64, f64)> = cf.iter().copied().filter(|p| p.0 > 0.0).collect();
        let (x_r, x_corner, k_min) = bubble(&behind);
        let cf_min = behind[k_min];
        let profiles = PROFILE_STATIONS
            .iter()
            .map(|&x| {
                let floor = if x < 0.0 { 1.0 } else { 0.0 };
                let pts = ys
                    .iter()
                    .filter(|&&y| y > floor && y < Y_TOP)
                    .map(|&y| (y, probe(s, u, &gu, [x, y, 0.5 * SPAN]) / u_ref))
                    .collect();
                (x, pts)
            })
            .collect();
        let t = s.turbulence.as_ref();
        let y_plus = t.and_then(|t| t.wall.y_plus_summary(&s.m)).unwrap_or((0.0, 0.0, 0.0));
        let nut_max = t.map_or(0.0, |t| t.nut().iter().cloned().fold(0.0, f64::max) / s.settings.nu);
        Results {
            u_ref,
            x_r,
            x_corner,
            cf_min,
            cf,
            cp,
            profiles,
            y_plus,
            nut_max,
        }
    }

    pub fn cf_at(&self, x: f64) -> f64 {
        interpolate(&self.cf, x)
    }

    pub fn cp_at(&self, x: f64) -> f64 {
        interpolate(&self.cp, x)
    }

    /// u/U_ref at (x, y), x one of the [`PROFILE_STATIONS`].
    pub fn u_at(&self, x: f64, y: f64) -> f64 {
        self.profiles
            .iter()
            .find(|p| (p.0 - x).abs() < 1e-9)
            .map_or(f64::NAN, |p| interpolate(&p.1, y))
    }

    /// Write cf.csv, cp.csv and profiles.csv into `dir` (for plots).
    pub fn write_csv(&self, dir: &std::path::Path) -> std::io::Result<()> {
        std::fs::create_dir_all(dir)?;
        let table = |rows: &[(f64, f64)], head: &str| {
            let mut s = format!("{head}\n");
            for (a, b) in rows {
                s += &format!("{a},{b}\n");
            }
            s
        };
        std::fs::write(dir.join("cf.csv"), table(&self.cf, "x/H,cf"))?;
        std::fs::write(dir.join("cp.csv"), table(&self.cp, "x/H,cp"))?;
        let mut s = String::from("x/H,y/H,u/Uref\n");
        for (x, pts) in &self.profiles {
            for (y, u) in pts {
                s += &format!("{x},{y},{u}\n");
            }
        }
        std::fs::write(dir.join("profiles.csv"), s)
    }
}

/// One row of `validation/fv-backstep/reference.csv`.
#[derive(Clone, Debug)]
pub struct Reference {
    /// "experiment" or "cfl3d_sst".
    pub case: String,
    pub metric: String,
    pub value: f64,
    pub lo: Option<f64>,
    pub hi: Option<f64>,
}

/// The reference values, from `validation/fv-backstep/reference.csv` (compiled in).
pub fn reference() -> Vec<Reference> {
    let text = include_str!("../../../validation/fv-backstep/reference.csv");
    let num = |s: &str| s.trim().parse::<f64>().ok();
    text.lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| {
            let c: Vec<&str> = l.splitn(6, ',').collect();
            assert!(c.len() == 6, "reference.csv: {l}");
            Reference {
                case: c[0].trim().into(),
                metric: c[1].trim().into(),
                value: num(c[2]).unwrap_or_else(|| panic!("reference.csv: {l}")),
                lo: num(c[3]),
                hi: num(c[4]),
            }
        })
        .collect()
}

/// A value with the band the reference gives for it, if any: (value, lo, hi).
pub type Banded = (f64, Option<f64>, Option<f64>);

/// C_f at a station: (x/H, C_f, the measured band if given).
pub type CfStation = (f64, f64, Option<(f64, f64)>);

/// The reference data of one source ("experiment" or "cfl3d_sst"), by kind.
#[derive(Clone, Debug, Default)]
pub struct Data {
    /// Reattachment x_r/H and its band, if given.
    pub x_r: Option<Banded>,
    /// C_f at stations.
    pub cf: Vec<CfStation>,
    /// C_p (shifted to zero near x/H = 40) at stations.
    pub cp: Vec<(f64, f64)>,
    /// u/U_ref: (x/H, y/H, u).
    pub u: Vec<(f64, f64, f64)>,
}

/// Parse the metric names of reference.csv: `x_r/H`, `cf(x/H=…)`, `cp(x/H=…)`,
/// `u/Uref(x/H=…;y/H=…)`.
pub fn data(case: &str) -> Data {
    let mut d = Data::default();
    let arg = |m: &str, key: &str| -> f64 {
        let i = m.find(key).unwrap_or_else(|| panic!("{m}: no {key}")) + key.len();
        let rest = &m[i..];
        let end = rest.find([';', ')']).unwrap_or(rest.len());
        rest[..end].parse().unwrap_or_else(|_| panic!("{m}"))
    };
    for r in reference().into_iter().filter(|r| r.case == case) {
        let m = r.metric.as_str();
        if m == "x_r/H" {
            d.x_r = Some((r.value, r.lo, r.hi));
        } else if m.starts_with("cf(") {
            d.cf.push((arg(m, "x/H="), r.value, r.lo.zip(r.hi)));
        } else if m.starts_with("cp(") {
            d.cp.push((arg(m, "x/H="), r.value));
        } else if m.starts_with("u/Uref(") {
            d.u.push((arg(m, "x/H="), arg(m, "y/H="), r.value));
        } else {
            panic!("reference.csv: unknown metric {m}");
        }
    }
    d
}

/// Print a run: convergence, the reattachment, and C_f, C_p and the profiles against the
/// experiment and TMR's CFL3D SST.
pub fn print(run: &Run, res: &Results) {
    let exp = data("experiment");
    let cfl = data("cfl3d_sst");
    let label = format!("{} {:?}", run.model.label(), run.treatment);
    println!(
        "{label}: {} cells, {} iterations in {:.0} s ({:?}), residuals u {:.1e} {:.1e}, p {:.1e}, turbulence {:.1e} {:.1e}",
        run.simple.m.n_cells(),
        run.iterations,
        run.seconds,
        run.stop,
        run.residuals.u[0],
        run.residuals.u[1],
        run.residuals.p,
        run.residuals.turbulence[0],
        run.residuals.turbulence[1]
    );
    let every = (run.history.len() / 12).max(1);
    let hist: Vec<String> = run
        .history
        .iter()
        .step_by(every)
        .map(|h| format!("{}: {:.3}", h.iteration, h.x_r))
        .collect();
    let d = run.drift(run.controls.window);
    println!(
        "  x_r/H while iterating: {}; over the last {} iterations x_r within {:.4}, recovery wall shear within {:.2} %",
        hist.join(", "),
        run.controls.window,
        d.x_r,
        100.0 * d.tau_recovery
    );
    println!(
        "  U_ref {:.4} (inlet {U_IN}), y+ of the wall cells {:.2}..{:.2} (mean {:.2}), max ν_t/ν {:.0}",
        res.u_ref, res.y_plus.0, res.y_plus.1, res.y_plus.2, res.nut_max
    );
    let (xe, _, _) = exp.x_r.unwrap();
    let (xc, _, _) = cfl.x_r.unwrap();
    println!(
        "  reattachment x_r/H = {:.3}: experiment {xe} ({:+.1} %), CFL3D SST {xc} ({:+.1} %); corner bubble to x/H = {:.2}, C_f min {:.2e} at x/H = {:.2}",
        res.x_r,
        100.0 * (res.x_r / xe - 1.0),
        100.0 * (res.x_r / xc - 1.0),
        res.x_corner,
        res.cf_min.1,
        res.cf_min.0
    );
    println!("  {:>8} {:>10} {:>10} {:>10}   C_f", "x/H", "here", "exp", "CFL3D");
    for (&(x, e, _), &(_, c, _)) in exp.cf.iter().zip(&cfl.cf) {
        println!("  {x:8.3} {:10.3e} {e:10.3e} {c:10.3e}", res.cf_at(x));
    }
    println!("  {:>8} {:>10} {:>10} {:>10}   C_p", "x/H", "here", "exp", "CFL3D");
    for (&(x, e), &(_, c)) in exp.cp.iter().zip(&cfl.cp) {
        println!("  {x:8.3} {:10.4} {e:10.4} {c:10.4}", res.cp_at(x));
    }
    for &x in &PROFILE_STATIONS {
        let (d_exp, d_cfl) = (profile_rms(res, &exp, x), profile_rms(res, &cfl, x));
        println!("  u/U_ref at x/H = {x}: rms difference {d_exp:.3} from the experiment, {d_cfl:.3} from CFL3D SST");
    }
}

/// Root-mean-square difference of u/U_ref from a reference profile at station `x`.
pub fn profile_rms(res: &Results, d: &Data, x: f64) -> f64 {
    let diffs: Vec<f64> =
        d.u.iter()
            .filter(|p| (p.0 - x).abs() < 1e-9)
            .map(|&(_, y, u)| res.u_at(x, y) - u)
            .filter(|v| v.is_finite())
            .collect();
    (diffs.iter().map(|v| v * v).sum::<f64>() / diffs.len().max(1) as f64).sqrt()
}

/// One check of a solution: what was compared and whether it passed.
#[derive(Clone, Debug)]
pub struct Check {
    pub what: String,
    pub ok: bool,
}

impl Check {
    pub fn new(ok: bool, what: String) -> Check {
        Check { what, ok }
    }
}

/// Print the checks and panic with the failed ones, if any.
pub fn assert_checks(label: &str, checks: &[Check]) {
    for c in checks {
        println!("  [{}] {}", if c.ok { "ok" } else { "FAILED" }, c.what);
    }
    let failed: Vec<&str> = checks.iter().filter(|c| !c.ok).map(|c| c.what.as_str()).collect();
    assert!(
        failed.is_empty(),
        "{label}: {} check(s) failed:\n  {}",
        failed.len(),
        failed.join("\n  ")
    );
}

/// The shape of C_f and C_p along the lower wall, as the experiment has it, for any model: the
/// flow separates at the step, with a small counter-rotating bubble in the corner and the
/// largest backflow in the middle of the main bubble; it reattaches once, and the skin
/// friction then recovers steadily; the pressure drops behind the step and rises through
/// reattachment to a maximum shortly after it, by about the measured amount, and then falls
/// slowly with the friction of the channel.
pub fn shape_checks(res: &Results) -> Vec<Check> {
    let exp = data("experiment");
    let mut out = vec![];
    let (x_min, cf_min) = res.cf_min;
    out.push(Check::new(
        res.x_r.is_finite() && res.x_r > 4.0 && res.x_r < 9.0,
        format!(
            "the flow reattaches behind the step: x_r/H = {:.3} (between 4 and 9)",
            res.x_r
        ),
    ));
    out.push(Check::new(
        cf_min < 0.0 && x_min > 1.5 && x_min < 0.8 * res.x_r,
        format!("strongest backflow inside the bubble: C_f min {cf_min:.2e} at x/H = {x_min:.2} (1.5 < x/H < 0.8 x_r)"),
    ));
    out.push(Check::new(
        res.x_corner.is_finite() && res.x_corner > 0.1 && res.x_corner < 2.5,
        format!(
            "a corner bubble at the foot of the step, to x/H = {:.2} (0.1 to 2.5; 1.3 in CFL3D SST)",
            res.x_corner
        ),
    ));
    let reverse_after = res
        .cf
        .iter()
        .filter(|p| p.0 > res.x_r + 0.5 && p.0 < X_CP_ZERO && p.1 <= 0.0)
        .count();
    out.push(Check::new(
        reverse_after == 0,
        format!("no second separation from x_r + 0.5 H to x/H = 40 ({reverse_after} faces with C_f ≤ 0)"),
    ));
    let recovery: Vec<(f64, f64)> = exp
        .cf
        .iter()
        .filter(|p| p.0 > res.x_r + 2.0)
        .map(|p| (p.0, res.cf_at(p.0)))
        .collect();
    let rising = recovery.windows(2).all(|w| w[1].1 > w[0].1);
    out.push(Check::new(
        rising && recovery.len() >= 5,
        format!(
            "C_f rises steadily after reattachment at the measured stations from x/H = {:.1}: {}",
            recovery.first().map_or(f64::NAN, |p| p.0),
            recovery
                .iter()
                .map(|p| format!("{:.2e}", p.1))
                .collect::<Vec<_>>()
                .join(", ")
        ),
    ));
    let behind: Vec<(f64, f64)> = res
        .cp
        .iter()
        .copied()
        .filter(|p| p.0 > 0.0 && p.0 < X_CP_ZERO)
        .collect();
    let lowest = behind.iter().copied().min_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let highest = behind.iter().copied().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    out.push(Check::new(
        lowest.0 < 0.75 * res.x_r,
        format!(
            "C_p lowest in the bubble: {:.4} at x/H = {:.2} (before 0.75 x_r; measured near 3)",
            lowest.1, lowest.0
        ),
    ));
    out.push(Check::new(
        highest.0 > res.x_r && highest.0 < res.x_r + 8.0,
        format!(
            "C_p highest after reattachment: {:.4} at x/H = {:.2} (x_r to x_r + 8; measured at 9)",
            highest.1, highest.0
        ),
    ));
    let rise = highest.1 - lowest.1;
    let rise_exp =
        exp.cp.iter().map(|p| p.1).fold(f64::MIN, f64::max) - exp.cp.iter().map(|p| p.1).fold(f64::MAX, f64::min);
    out.push(Check::new(
        (rise / rise_exp - 1.0).abs() < 0.25,
        format!(
            "pressure rise through reattachment {rise:.4}, measured {rise_exp:.4} ({:+.1} %, within 25 %)",
            100.0 * (rise / rise_exp - 1.0)
        ),
    ));
    let falling = res
        .cp
        .iter()
        .filter(|p| p.0 > highest.0 + 2.0 && p.0 < X_CP_ZERO)
        .collect::<Vec<_>>();
    out.push(Check::new(
        falling.windows(2).all(|w| w[1].1 <= w[0].1 + 1e-4),
        format!(
            "C_p falls from x/H = {:.1} to 40 (friction of the channel)",
            highest.0 + 2.0
        ),
    ));
    out
}

/// How close a solution has to be to a reference ([`compare`]).
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    /// |x_r − x_r,ref| in step heights.
    pub x_r: f64,
    /// Relative C_f difference ahead of the step (x/H = −4 to −0.8).
    pub cf_upstream: f64,
    /// Relative difference of the smallest C_f (strongest backflow) in the bubble.
    pub cf_min: f64,
    /// Relative C_f difference in the recovery, x/H = 16 to 36.
    pub cf_recovery: f64,
    /// Root-mean-square difference of u/U_ref along each profile.
    pub u_rms: f64,
}

/// Compare with the reference data of `case` ("experiment" or "cfl3d_sst").
pub fn compare(res: &Results, case: &str, lim: &Limits) -> Vec<Check> {
    let d = data(case);
    let mut out = vec![];
    let rel = |v: f64, r: f64| v / r - 1.0;
    if let Some((x_r, _, _)) = d.x_r {
        out.push(Check::new(
            (res.x_r - x_r).abs() <= lim.x_r,
            format!(
                "{case}: x_r/H {:.3} vs {x_r} ({:+.3}, limit ±{})",
                res.x_r,
                res.x_r - x_r,
                lim.x_r
            ),
        ));
    }
    for &(x, c, _) in d.cf.iter().filter(|p| p.0 < 0.0) {
        let v = res.cf_at(x);
        out.push(Check::new(
            rel(v, c).abs() <= lim.cf_upstream,
            format!(
                "{case}: C_f at x/H = {x}: {v:.3e} vs {c:.3e} ({:+.1} %, limit ±{:.0} %)",
                100.0 * rel(v, c),
                100.0 * lim.cf_upstream
            ),
        ));
    }
    let behind: Vec<&CfStation> = d.cf.iter().filter(|p| p.0 > 0.0).collect();
    if let Some(&&(x, c, _)) = behind.iter().min_by(|a, b| a.1.total_cmp(&b.1)) {
        let v = res.cf_min.1;
        out.push(Check::new(
            rel(v, c).abs() <= lim.cf_min,
            format!(
                "{case}: smallest C_f {v:.3e} at x/H = {:.2} vs {c:.3e} at {x} ({:+.0} %, limit ±{:.0} %)",
                res.cf_min.0,
                100.0 * rel(v, c),
                100.0 * lim.cf_min
            ),
        ));
    }
    for &&(x, c, _) in behind.iter().filter(|p| p.0 > 16.0) {
        let v = res.cf_at(x);
        out.push(Check::new(
            rel(v, c).abs() <= lim.cf_recovery,
            format!(
                "{case}: C_f at x/H = {x}: {v:.3e} vs {c:.3e} ({:+.1} %, limit ±{:.0} %)",
                100.0 * rel(v, c),
                100.0 * lim.cf_recovery
            ),
        ));
    }
    for &x in &PROFILE_STATIONS {
        let rms = profile_rms(res, &d, x);
        out.push(Check::new(
            rms <= lim.u_rms,
            format!(
                "{case}: u/U_ref at x/H = {x}: rms difference {rms:.3} (limit {})",
                lim.u_rms
            ),
        ));
    }
    out
}

/// The heights of the measured profile points (y/H), for [`Results::new`].
pub fn profile_heights() -> Vec<f64> {
    let mut ys: Vec<f64> = data("experiment").u.iter().map(|p| p.1).collect();
    ys.sort_by(f64::total_cmp);
    ys.dedup();
    ys
}
