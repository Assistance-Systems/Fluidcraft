//! Wall-resolved large-eddy simulation of the turbulent flow over a backward-facing step, on the GPU: the set-up of Le, Moin &
//! Kim (1997, JFM 330, "Direct numerical simulation of turbulent flow over a backward-facing step"): Re_h = U0 h / nu = 5100,
//! expansion ratio 1.2 (inflow channel 5 h tall, 6 h behind the step), a turbulent boundary layer of thickness about 1 h coming
//! in over 10 h ahead of the step, 30 h of channel behind it, 4 h across the span (periodic), the roof a slip wall, a pressure
//! outlet. The DNS reattachment length is 6.28 h (the experiment of Jovic & Driver 1994 gave 6.0 h).
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_backstep -- --refine 1 --run 400
//! ```
//!
//! Lengths are in step heights h, velocities in U0, so nu = 1/5100. The inflow is a mean turbulent boundary layer (Coles'
//! profile for Re_theta about 670) with synthetic eddies on top ([`fluidcraft_fv::sem`], scaled by a profile of the
//! fluctuations and given a shear stress), written to the inlet's faces on the device before every step.
//!
//! Options: `--refine F` (the cell counts times F; 1 is the production grid of about 1.6 million cells, 0.5 a quarter of that),
//! `--dt D` (0.02), `--outer M` (outer iterations per step, 3), `--run T` (the time to run to, in h/U0), `--stats-from T`,
//! `--stats-every K` (steps between samples, 5), `--report R` (steps between lines, 100), `--out DIR` (the files: `out/`),
//! `--checkpoint-every N` (steps between checkpoints, 1000), `--resume` (continue from `DIR/checkpoint.bin`),
//! `--max-steps N` (stop after N steps of this process with exit code 3, so a script can start the next one: the host memory of
//! a process that records many dispatches grows without end on some drivers), `--steps N` (just N steps, no files, for timing),
//! `--no-gpu` (the CPU solver, for a machine with no card) and `--software` (accept a software adapter).
//!
//! Output (in `DIR`): `log.txt`-style lines on stdout, `checkpoint.bin`, and with `--profiles` (or at the end of the run) the
//! time averages: `floor.csv` (mean skin friction and pressure along the floor, with the reattachment point), `profile_x*.csv`
//! (mean velocity and resolved Reynolds stresses at the stations x/h = -3, 1, 4, 6, 10), `summary.txt`.

use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::periodic::PeriodicPair;
use fluidcraft_case::scale_resolving::{ScaleResolving, Statistics, SubgridModel};
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_fv::gpu::{self, GpuSimple, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::sem::SyntheticEddies;
use fluidcraft_fv::simple::Simple;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::stats::TimeStatistics;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::io::Write as _;
use std::time::Instant;

const RE_H: f64 = 5100.0;
const NU: f64 = 1.0 / RE_H;
/// Inflow plane and outlet, in step heights from the step.
const X_IN: f64 = -10.0;
const X_OUT: f64 = 30.0;
/// The floor ahead of the step is at y = 1 (the inflow channel is 5 h tall, up to the roof at y = 6); behind it the floor is at y = 0.
const Y_TOP: f64 = 6.0;
const SPAN: f64 = 4.0;
/// Boundary layer thickness at the inflow plane (it is about 1.2 h at the step), in h; Coles' wake strength.
const DELTA_IN: f64 = 1.0;
const COLES_PI: f64 = 0.5;
const KAPPA: f64 = 0.41;

// ---- the mesh --------------------------------------------------------------------------------------------------------

/// `n` cells over `[a, b]` growing from a first cell of `first` by a constant ratio (the ratio is found; 1 when uniform fits).
fn geometric(a: f64, b: f64, n: usize, first: f64) -> Vec<f64> {
    let l = b - a;
    let sum = |r: f64| if (r - 1.0).abs() < 1e-12 { first * n as f64 } else { first * (r.powi(n as i32) - 1.0) / (r - 1.0) };
    let (mut lo, mut hi) = (0.2, 3.0);
    for _ in 0..200 {
        let r = 0.5 * (lo + hi);
        if sum(r) > l {
            hi = r;
        } else {
            lo = r;
        }
    }
    let r = 0.5 * (lo + hi);
    let mut x = vec![a];
    let mut d = first;
    for _ in 0..n {
        x.push(x.last().unwrap() + d);
        d *= r;
    }
    // remove the bisection's last rounding
    let k = (b - a) / (x[n] - a);
    for v in x.iter_mut().skip(1) {
        *v = a + (*v - a) * k;
    }
    x
}

/// `n` cells over `[a, b]`, the cells at both ends `d` tall (hyperbolic tangent clustering).
fn clustered(a: f64, b: f64, n: usize, d: f64) -> Vec<f64> {
    let l = b - a;
    let face = |s: f64, j: usize| 0.5 * (1.0 + (s * (2.0 * j as f64 / n as f64 - 1.0)).tanh() / s.tanh());
    let (mut lo, mut hi) = (1e-6, 14.0);
    for _ in 0..200 {
        let s = 0.5 * (lo + hi);
        if face(s, 1) * l > d {
            lo = s;
        } else {
            hi = s;
        }
    }
    let s = 0.5 * (lo + hi);
    (0..=n).map(|j| a + l * face(s, j)).collect()
}

/// The cell counts (before `refine`) and the first cell of the walls, in h.
#[derive(Clone, Copy, Debug)]
struct Grid {
    /// x: ahead of the step, behind it to x = 10, from 10 to the outlet
    nx: [usize; 3],
    /// y: under the roof of the step's face (0 to 1), above it (1 to 6)
    ny: [usize; 2],
    nz: usize,
    /// the first cell of the floors and of the shear layer
    first: f64,
}

impl Grid {
    fn new(refine: f64) -> Grid {
        let k = |n: f64| ((n * refine).round() as usize).max(4);
        Grid { nx: [k(90.0), k(125.0), k(60.0)], ny: [k(36.0), k(70.0)], nz: k(56.0), first: 0.0045 }
    }
    fn cells(&self) -> usize {
        let nx: usize = self.nx.iter().sum();
        let ny: usize = self.ny.iter().sum();
        // the lower left block (x < 0, y < 1) does not exist
        (nx * ny - self.nx[0] * self.ny[0]) * self.nz
    }
    fn x_nodes(&self) -> Vec<f64> {
        let mut x: Vec<f64> = (0..=self.nx[0]).map(|i| X_IN * (1.0 - i as f64 / self.nx[0] as f64)).collect();
        let d2 = 10.0 / self.nx[1] as f64;
        x.extend((1..=self.nx[1]).map(|i| d2 * i as f64));
        let tail = geometric(10.0, X_OUT, self.nx[2], d2);
        x.extend(tail.into_iter().skip(1));
        x
    }
    fn y_nodes(&self) -> Vec<f64> {
        let mut y = clustered(0.0, 1.0, self.ny[0], self.first);
        y.extend(geometric(1.0, Y_TOP, self.ny[1], self.first).into_iter().skip(1));
        y
    }
}

/// Patches: inlet, outlet, top (slip), floor (y = 1 ahead of the step and y = 0 behind it), step (the face x = 0, 0 < y < 1),
/// zmin, zmax (a periodic pair).
fn mesh(g: &Grid) -> PolyMesh {
    let xs = g.x_nodes();
    let ys = g.y_nodes();
    let (nx, ny) = (xs.len() - 1, ys.len() - 1);
    let (i_step, j_edge) = (g.nx[0], g.ny[0]);
    let exists = |i: usize, j: usize| i >= i_step || j >= j_edge;
    let mut id = vec![usize::MAX; (nx + 1) * (ny + 1)];
    let mut plane = vec![];
    for j in 0..=ny {
        for i in 0..=nx {
            if exists(i, j) {
                id[i + (nx + 1) * j] = plane.len();
                plane.push([xs[i], ys[j]]);
            }
        }
    }
    let np = plane.len();
    let dz = SPAN / g.nz as f64;
    let mut pts = Vec::with_capacity(np * (g.nz + 1));
    for k in 0..=g.nz {
        pts.extend(plane.iter().map(|p| [p[0], p[1], dz * k as f64]));
    }
    let pid = |i: usize, j: usize, k: usize| id[i + (nx + 1) * j] + k * np;
    let mut cells = Vec::with_capacity(g.cells());
    for k in 0..g.nz {
        for j in 0..ny {
            for i in 0..nx {
                if i < i_step && j < j_edge {
                    continue;
                }
                let c = [pid(i, j, k), pid(i + 1, j, k), pid(i + 1, j + 1, k), pid(i, j + 1, k), pid(i, j, k + 1), pid(i + 1, j, k + 1), pid(i + 1, j + 1, k + 1), pid(i, j + 1, k + 1)];
                cells.push(hex_faces(&c));
            }
        }
    }
    let specs = [
        PatchSpec::new("inlet", PatchKind::Patch),
        PatchSpec::new("outlet", PatchKind::Patch),
        PatchSpec::new("top", PatchKind::Symmetry),
        PatchSpec::new("floor", PatchKind::Wall),
        PatchSpec::new("step", PatchKind::Wall),
        PatchSpec::new("zmin", PatchKind::Patch),
        PatchSpec::new("zmax", PatchKind::Patch),
    ];
    let tol = 1e-9;
    build(pts, &cells, &specs, |_, p| {
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| p.iter().all(f);
        if all(&|q| q[2].abs() < tol) {
            5
        } else if all(&|q| (q[2] - SPAN).abs() < tol) {
            6
        } else if all(&|q| (q[0] - X_IN).abs() < tol) {
            0
        } else if all(&|q| (q[0] - X_OUT).abs() < tol) {
            1
        } else if all(&|q| q[0].abs() < tol) {
            4
        } else if all(&|q| (q[1] - Y_TOP).abs() < tol) {
            2
        } else {
            3
        }
    })
    .unwrap_or_else(|e| panic!("{e}"))
}

// ---- the inflow ------------------------------------------------------------------------------------------------------

/// Reichardt's (1951) law of the wall in wall units.
fn reichardt(yp: f64) -> f64 {
    (1.0 + KAPPA * yp).ln() / KAPPA + 7.8 * (1.0 - (-yp / 11.0).exp() - yp / 11.0 * (-yp / 3.0).exp())
}

/// The mean turbulent boundary layer at the inflow plane: Coles' law of the wake over Reichardt's inner law, with u_tau found
/// so that the speed is 1 at the edge delta. Returns (u_tau, U(d) for a distance d from the wall).
struct Layer {
    utau: f64,
}

impl Layer {
    fn new() -> Layer {
        let wake = |eta: f64| 2.0 * (std::f64::consts::FRAC_PI_2 * eta).sin().powi(2);
        let u_at = |ut: f64, d: f64| {
            let eta = (d / DELTA_IN).min(1.0);
            reichardt(d * ut / NU) + COLES_PI / KAPPA * wake(eta)
        };
        let (mut lo, mut hi) = (0.01, 0.2);
        for _ in 0..100 {
            let ut = 0.5 * (lo + hi);
            if ut * u_at(ut, DELTA_IN) > 1.0 {
                hi = ut;
            } else {
                lo = ut;
            }
        }
        Layer { utau: 0.5 * (lo + hi) }
    }
    fn u(&self, d: f64) -> f64 {
        let eta = (d / DELTA_IN).min(1.0);
        let wake = 2.0 * (std::f64::consts::FRAC_PI_2 * eta).sin().powi(2);
        (self.utau * (reichardt(d * self.utau / NU) + COLES_PI / KAPPA * wake)).min(1.0)
    }
    /// RMS of the streamwise fluctuation (in U0) at distance d: Spalart-like inner peak of 2.7 u_tau at y+ = 15, an outer decay, none beyond the layer.
    fn urms(&self, d: f64) -> f64 {
        let yp = d * self.utau / NU;
        let eta = d / DELTA_IN;
        let a = yp / 15.0;
        let inner = 2.7 * a * (1.0 - a).exp();
        let outer = 2.3 * (1.0 - eta.min(1.0)).powf(1.5) * (1.0 - (-yp / 20.0).exp());
        let free = if eta > 1.0 { 0.0 } else { 1.0 };
        free * self.utau * inner.max(outer)
    }
}

/// The synthetic eddies of the inlet with their scaling.
struct Inflow {
    eddies: SyntheticEddies,
    /// the face index among the boundary faces of the first inlet face, and the mean velocity and fluctuation scales of each face
    first: usize,
    mean: Vec<f64>,
    scale: Vec<[f64; 3]>,
}

const UV_CORRELATION: f64 = 0.45;

impl Inflow {
    fn new(flow: &Simple, sigma: f64) -> Inflow {
        let patch = flow.m.mesh.patches().iter().position(|p| p.name == "inlet").expect("an inlet patch");
        let faces = flow.m.mesh.patches()[patch].faces();
        let fc = flow.m.mesh.face_centres();
        let centres: Vec<[f64; 3]> = faces.clone().map(|f| fc[f]).collect();
        let layer = Layer::new();
        let mean = centres.iter().map(|c| layer.u(c[1] - 1.0)).collect();
        let scale = centres
            .iter()
            .map(|c| {
                let d = c[1] - 1.0;
                let u = layer.urms(d);
                // v and w fluctuations vanish toward the wall faster than u
                let wall = 1.0 - (-d * layer.utau / NU / 8.0).exp();
                [u, 0.55 * u * wall, 0.7 * u]
            })
            .collect();
        Inflow { eddies: SyntheticEddies::new(&centres, [1.0, 0.0, 0.0], 1.0, 1.0, sigma, 0x5EED_BA5E), first: faces.start - flow.m.n_internal(), mean, scale }
    }

    /// Move the eddies on by dt and return the inlet's velocities.
    fn velocities(&mut self, dt: f64) -> Vec<[f64; 3]> {
        self.eddies.advance(dt);
        let b = (1.0 - UV_CORRELATION * UV_CORRELATION).sqrt();
        self.eddies
            .fluctuations()
            .iter()
            .zip(self.mean.iter().zip(&self.scale))
            .map(|(f, (m, s))| [m + s[0] * f[0], s[1] * (b * f[1] - UV_CORRELATION * f[0]), s[2] * f[2]])
            .collect()
    }
}

// ---- the case --------------------------------------------------------------------------------------------------------

fn setup() -> Setup {
    let case = json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": NU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "transient", "turbulence": "les", "gravity": null,
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [0.83, 0.0, 0.0]}}],
        "regions": [{"name": "Step", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Roof", "surfaces": ["top"], "type": "symmetry"},
                        {"name": "Walls", "surfaces": ["floor", "step"], "type": "wall"}]}]
    });
    let mut s: Setup = serde_json::from_value(case).unwrap();
    let mut sr = ScaleResolving { subgrid: SubgridModel::Wale, statistics: Statistics::On, ..ScaleResolving::default() };
    sr.statistics_start.set(0.0);
    sr.refresh();
    s.physics.0[0].scale_resolving = Some(sr);
    s.apply(SetupEdit::AddPeriodic { region: "Step".into(), pair: PeriodicPair::translation("Span", &["zmin"], &["zmax"]) }).unwrap();
    s
}

/// The flow with its start field: the boundary layer in the inflow channel, 5/6 of U0 behind the step.
fn make(g: &Grid, dt: f64) -> Simple {
    let m = mesh(g);
    let mut s = FvSolver::new(&setup(), "Step", m).unwrap_or_else(|e| panic!("{e}"));
    let layer = Layer::new();
    let cc = s.flow.m.mesh.cell_centres().to_vec();
    for (c, x) in cc.iter().enumerate() {
        let u = if x[0] < 0.0 || x[1] > 1.0 {
            if x[0] < 0.0 { layer.u(x[1] - 1.0) } else { 5.0 / 6.0 * layer.u(x[1] - 1.0).max(0.9).min(1.0) * 1.0 }
        } else {
            0.0
        };
        s.flow.u[0].cells[c] = u;
    }
    let mut flow = s.flow;
    flow.start_transient(dt, TimeScheme::Bdf2);
    flow
}

// ---- checkpoints -----------------------------------------------------------------------------------------------------

fn save(path: &str, flow: &Simple, st: &TimeStatistics, inflow: &Inflow, steps: u64) {
    let mut w = Writer::new();
    w.u64("steps", steps);
    for i in 0..3 {
        let f = &flow.u[i];
        w.f64s(&format!("u{i}.cells"), &f.cells);
        w.f64s(&format!("u{i}.boundary"), &f.boundary);
        if let Some(o) = &f.old {
            w.f64s(&format!("u{i}.old"), o);
        }
        if let Some(o) = &f.old_old {
            w.f64s(&format!("u{i}.old_old"), o);
        }
    }
    w.f64s("p.cells", &flow.p.cells);
    w.f64s("p.boundary", &flow.p.boundary);
    w.f64s("flux", &flow.flux);
    if let Some(t) = &flow.transient {
        w.f64("time", t.time);
        if let Some(f) = &t.flux_old {
            w.f64s("flux.old", f);
        }
        if let Some(f) = &t.flux_old_old {
            w.f64s("flux.old_old", f);
        }
    }
    st.save(&mut w);
    inflow.eddies.save(&mut w, "sem.inlet");
    let tmp = format!("{path}.tmp");
    std::fs::write(&tmp, w.finish()).unwrap_or_else(|e| panic!("{tmp}: {e}"));
    std::fs::rename(&tmp, path).unwrap_or_else(|e| panic!("{path}: {e}"));
}

/// Read a checkpoint into `flow`, `st` and `inflow`; returns the steps made.
fn load(path: &str, flow: &mut Simple, st: &mut TimeStatistics, inflow: &mut Inflow) -> u64 {
    let r = Reader::new(std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"))).unwrap_or_else(|e| panic!("{path}: {e}"));
    let get = |name: &str| r.f64s(name).unwrap_or_else(|e| panic!("{path}: {name}: {e}"));
    for i in 0..3 {
        flow.u[i].cells = get(&format!("u{i}.cells"));
        flow.u[i].boundary = get(&format!("u{i}.boundary"));
        flow.u[i].old = r.has(&format!("u{i}.old")).then(|| get(&format!("u{i}.old")));
        flow.u[i].old_old = r.has(&format!("u{i}.old_old")).then(|| get(&format!("u{i}.old_old")));
    }
    flow.p.cells = get("p.cells");
    flow.p.boundary = get("p.boundary");
    flow.flux = get("flux");
    let t = flow.transient.as_mut().expect("a transient flow");
    t.time = r.f64("time").unwrap();
    t.flux_old = r.has("flux.old").then(|| get("flux.old"));
    t.flux_old_old = r.has("flux.old_old").then(|| get("flux.old_old"));
    st.load(&r).unwrap_or_else(|e| panic!("{path}: statistics: {e}"));
    inflow.eddies.load(&r, "sem.inlet").unwrap();
    r.u64("steps").unwrap()
}

// ---- post-processing -------------------------------------------------------------------------------------------------

/// The time averages, averaged over the span: arrays by (i, j) of the plane.
struct Plane {
    xs: Vec<f64>,
    ys: Vec<f64>,
    /// cell (i, j) -> list of cells over the span
    cells: Vec<Vec<usize>>,
    nx: usize,
}

impl Plane {
    fn new(flow: &Simple, g: &Grid) -> Plane {
        let (xs, ys) = (g.x_nodes(), g.y_nodes());
        let (nx, ny) = (xs.len() - 1, ys.len() - 1);
        let mut cells = vec![vec![]; nx * ny];
        for (c, p) in flow.m.mesh.cell_centres().iter().enumerate() {
            let i = xs.partition_point(|x| *x < p[0]) - 1;
            let j = ys.partition_point(|y| *y < p[1]) - 1;
            cells[i + nx * j].push(c);
        }
        Plane { xs, ys, cells, nx }
    }
    fn avg(&self, i: usize, j: usize, f: impl Fn(usize) -> f64) -> f64 {
        let c = &self.cells[i + self.nx * j];
        c.iter().map(|&c| f(c)).sum::<f64>() / c.len().max(1) as f64
    }
}

/// Write the averages and return (reattachment point, text of the summary).
fn write_results(dir: &str, flow: &Simple, st: &TimeStatistics, g: &Grid, time: f64) -> (f64, String) {
    let pl = Plane::new(flow, g);
    let (nx, i_step, j_edge) = (pl.nx, g.nx[0], g.ny[0]);
    let mut floor = String::from("x,cf,u_first_cell,p_first_cell\n");
    let mut rows: Vec<(f64, f64)> = vec![];
    for i in 0..nx {
        // the first row on the floor: y = 1 ahead of the step (row j_edge), y = 0 behind it (row 0)
        let j = if i < i_step { j_edge } else { 0 };
        if pl.cells[i + nx * j].is_empty() {
            continue;
        }
        let xc = 0.5 * (pl.xs[i] + pl.xs[i + 1]);
        let y1 = 0.5 * (pl.ys[j + 1] - pl.ys[j]);
        let u = pl.avg(i, j, |c| st.mean_u[0][c]);
        let p = pl.avg(i, j, |c| st.mean_p[c]);
        // the wall shear from the linear profile of the first cell (the subgrid viscosity is small there): tau = nu u / y1, cf = 2 tau / U0^2
        let cf = 2.0 * NU * u / y1;
        floor += &format!("{xc:.5},{cf:.6e},{u:.6e},{p:.6e}\n");
        rows.push((xc, u));
    }
    std::fs::write(format!("{dir}/floor.csv"), floor).unwrap();
    // the reattachment point: the first zero of the mean first-cell velocity behind the step, going downstream from the corner vortex
    let behind: Vec<&(f64, f64)> = rows.iter().filter(|r| r.0 > 0.0).collect();
    let mut xr = f64::NAN;
    // skip the corner eddy: look from where the velocity is last negative
    let last_neg = behind.iter().rposition(|r| r.1 < 0.0);
    if let Some(k) = last_neg {
        if k + 1 < behind.len() {
            let (a, b) = (behind[k], behind[k + 1]);
            xr = a.0 + (b.0 - a.0) * (0.0 - a.1) / (b.1 - a.1);
        }
    }
    // profiles at the stations
    for x in [-3.0, 1.0, 4.0, 6.0, 10.0] {
        let i = pl.xs.partition_point(|v| *v < x) - 1;
        let w = ((x - pl.xs[i]) / (pl.xs[i + 1] - pl.xs[i])).clamp(0.0, 1.0);
        let i2 = (i + 1).min(nx - 1);
        let mut csv = String::from("y,U,V,uu,vv,ww,uv\n");
        let jlo = if x < 0.0 { j_edge } else { 0 };
        for j in jlo..pl.ys.len() - 1 {
            if pl.cells[i + nx * j].is_empty() {
                continue;
            }
            let at = |f: &dyn Fn(usize) -> f64| (1.0 - w) * pl.avg(i, j, f) + w * pl.avg(i2, j, f);
            let yc = 0.5 * (pl.ys[j] + pl.ys[j + 1]);
            csv += &format!(
                "{yc:.5},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}\n",
                at(&|c| st.mean_u[0][c]),
                at(&|c| st.mean_u[1][c]),
                at(&|c| st.covariance(0, c)),
                at(&|c| st.covariance(1, c)),
                at(&|c| st.covariance(2, c)),
                at(&|c| st.covariance(3, c))
            );
        }
        std::fs::write(format!("{dir}/profile_x{x}.csv"), csv).unwrap();
    }
    let text = format!(
        "time {time:.1} h/U0, statistics over {:.1} h/U0 ({} samples)\nreattachment length x_r/h = {xr:.3} (DNS of Le, Moin & Kim 1997: 6.28; experiment of Jovic & Driver 1994: 6.0 +- 0.15)\n",
        st.time, st.samples
    );
    std::fs::write(format!("{dir}/summary.txt"), &text).unwrap();
    (xr, text)
}

// ---- the run ---------------------------------------------------------------------------------------------------------

struct Options {
    refine: f64,
    dt: f64,
    outer: usize,
    run: f64,
    stats_from: f64,
    stats_every: u64,
    report: u64,
    out: String,
    checkpoint_every: u64,
    resume: bool,
    max_steps: Option<u64>,
    steps: Option<u64>,
    no_gpu: bool,
    software: bool,
    f32: bool,
}

fn parse() -> Options {
    let mut o = Options {
        refine: 1.0,
        dt: 0.02,
        outer: 3,
        run: 0.0,
        stats_from: 100.0,
        stats_every: 5,
        report: 100,
        out: "out".into(),
        checkpoint_every: 1000,
        resume: false,
        max_steps: None,
        steps: None,
        no_gpu: false,
        software: false,
        f32: false,
    };
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    let num = |i: usize| -> f64 { args.get(i).and_then(|v| v.parse().ok()).unwrap_or_else(|| panic!("{} wants a number", args[i - 1])) };
    while i < args.len() {
        match args[i].as_str() {
            "--refine" => o.refine = num(i + 1),
            "--dt" => o.dt = num(i + 1),
            "--outer" => o.outer = num(i + 1) as usize,
            "--run" => o.run = num(i + 1),
            "--stats-from" => o.stats_from = num(i + 1),
            "--stats-every" => o.stats_every = num(i + 1) as u64,
            "--report" => o.report = num(i + 1) as u64,
            "--checkpoint-every" => o.checkpoint_every = num(i + 1) as u64,
            "--max-steps" => o.max_steps = Some(num(i + 1) as u64),
            "--steps" => o.steps = Some(num(i + 1) as u64),
            "--out" => o.out = args.get(i + 1).cloned().expect("--out wants a folder"),
            "--resume" => {
                o.resume = true;
                i += 1;
                continue;
            }
            "--no-gpu" => {
                o.no_gpu = true;
                i += 1;
                continue;
            }
            "--software" => {
                o.software = true;
                i += 1;
                continue;
            }
            "--f32" => {
                o.f32 = true;
                i += 1;
                continue;
            }
            other => panic!("unknown option {other}"),
        }
        i += 2;
    }
    o
}

fn main() {
    let o = parse();
    let g = Grid::new(o.refine);
    std::fs::create_dir_all(&o.out).unwrap();
    let ckpt = format!("{}/checkpoint.bin", o.out);
    let t0 = Instant::now();
    let mut flow = make(&g, o.dt);
    let cells = flow.m.n_cells();
    println!("backward-facing step, LES (WALE), Re_h {RE_H}: {} x {} x {} cells in x, y, z = {cells} cells, dt {} (BDF2, {} outer iterations); mesh and fields {:.1} s", g.nx.iter().sum::<usize>(), g.ny.iter().sum::<usize>(), g.nz, o.dt, o.outer, t0.elapsed().as_secs_f64());
    let layer = Layer::new();
    println!("inflow: Coles boundary layer, delta {DELTA_IN} h, u_tau {:.4} U0 (cf {:.2e}), wall unit {:.4} h; first cell {:.4} h = {:.2} wall units", layer.utau, 2.0 * layer.utau * layer.utau, NU / layer.utau, g.first, g.first * layer.utau / NU);
    let (cmax, cmean) = flow.courant_stats(o.dt);
    println!("start Courant number: largest {cmax:.2}, mean {cmean:.3}");

    let mut inflow = Inflow::new(&flow, 0.2);
    let mut st = TimeStatistics::new(cells, o.stats_from);
    let mut steps = 0u64;
    if o.resume && std::path::Path::new(&ckpt).exists() {
        steps = load(&ckpt, &mut flow, &mut st, &mut inflow);
        println!("resumed from {ckpt}: {steps} steps, t = {:.2}, {} statistics samples", flow.transient.as_ref().unwrap().time, st.samples);
    }

    let precision = if o.f32 { Precision::F32 } else { Precision::F64 };
    let mut device: Option<GpuSimple> = None;
    if !o.no_gpu {
        let ctx = gpu::context().unwrap_or_else(|e| panic!("no GPU: {e}"));
        println!("device: {}", ctx.adapter_name);
        if ctx.adapter_name.contains("Cpu") && !o.software {
            panic!("only a software adapter was found: add --software to run on it anyway, or --no-gpu");
        }
        let blockers = flow.gpu_blockers();
        if !blockers.is_empty() {
            panic!("the case has something the device does not: {}", blockers.join("; "));
        }
        let t = Instant::now();
        device = Some(GpuSimple::new(&ctx, &flow, precision).unwrap_or_else(|e| panic!("{e}")));
        println!("device solver made in {:.1} s", t.elapsed().as_secs_f64());
    }

    let started = Instant::now();
    let this_process = steps;
    let mut time = flow.transient.as_ref().unwrap().time;
    let mut worst_step = 0.0f64;
    loop {
        if let Some(n) = o.steps {
            if steps - this_process >= n {
                break;
            }
        } else if time >= o.run {
            break;
        }
        // the inlet's values of this step
        let v = inflow.velocities(o.dt);
        for (k, u) in v.iter().enumerate() {
            for i in 0..3 {
                flow.u[i].boundary[inflow.first + k] = u[i];
            }
        }
        let tstep = Instant::now();
        let r = match device.as_mut() {
            Some(d) => {
                d.set_boundary_velocity(inflow.first, &v).unwrap_or_else(|e| panic!("{e}"));
                let r = d.step(o.outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
                if steps % o.stats_every == 0 && r.time >= o.stats_from {
                    d.add_statistics(&mut st).unwrap_or_else(|e| panic!("{e}"));
                }
                r.time
            }
            None => {
                let r = flow.step(o.outer, 0.0);
                if steps % o.stats_every == 0 && r.time >= o.stats_from {
                    st.add(r.time, o.dt * o.stats_every as f64, [&flow.u[0].cells, &flow.u[1].cells, &flow.u[2].cells], &flow.p.cells);
                }
                r.time
            }
        };
        worst_step = worst_step.max(tstep.elapsed().as_secs_f64());
        time = r;
        steps += 1;
        if o.steps.is_none() && (steps % o.report == 0 || time >= o.run) {
            if let Some(d) = device.as_ref() {
                d.to_host(&mut flow).unwrap_or_else(|e| panic!("{e}"));
            }
            let (co, _) = flow.courant_stats(o.dt);
            let umax = flow.u[0].cells.iter().cloned().fold(f64::MIN, f64::max);
            let umin = flow.u[0].cells.iter().cloned().fold(f64::MAX, f64::min);
            let bad = flow.u[0].cells.iter().any(|v| !v.is_finite());
            println!(
                "step {steps}, t = {time:.2}: Courant {co:.2}, u in [{umin:.3}, {umax:.3}], {:.2} s per step (worst {worst_step:.2}), {:.0} s in this process, {} samples",
                started.elapsed().as_secs_f64() / (steps - this_process) as f64,
                started.elapsed().as_secs_f64(),
                st.samples
            );
            if bad {
                eprintln!("the velocity is not finite: stopping");
                std::process::exit(2);
            }
            worst_step = 0.0;
            if st.samples > 0 && steps % (o.report * 20) == 0 {
                let (xr, text) = write_results(&o.out, &flow, &st, &g, time);
                println!("{}  (x_r now {xr:.3})", text.lines().next().unwrap_or(""));
            }
        }
        if o.steps.is_none() && steps % o.checkpoint_every == 0 {
            if let Some(d) = device.as_ref() {
                d.to_host(&mut flow).unwrap_or_else(|e| panic!("{e}"));
            }
            save(&ckpt, &flow, &st, &inflow, steps);
            println!("checkpoint at step {steps}");
        }
        if let Some(n) = o.max_steps {
            if steps - this_process >= n && time < o.run {
                if let Some(d) = device.as_ref() {
                    d.to_host(&mut flow).unwrap_or_else(|e| panic!("{e}"));
                }
                save(&ckpt, &flow, &st, &inflow, steps);
                println!("{n} steps made in this process: checkpoint at step {steps}, exit 3 (start it again with --resume)");
                std::process::exit(3);
            }
        }
    }
    if o.steps.is_some() {
        let n = (steps - this_process) as f64;
        println!("{} steps in {:.1} s: {:.3} s per step", steps - this_process, started.elapsed().as_secs_f64(), started.elapsed().as_secs_f64() / n);
        return;
    }
    if let Some(d) = device.as_ref() {
        d.to_host(&mut flow).unwrap_or_else(|e| panic!("{e}"));
    }
    save(&ckpt, &flow, &st, &inflow, steps);
    let (_, text) = write_results(&o.out, &flow, &st, &g, time);
    print!("{text}");
    std::fs::File::create(format!("{}/done", o.out)).unwrap().write_all(b"done\n").unwrap();
    println!("done");
}
