//! Validation cases with published reference values.
//!
//! * Plane Poiseuille flow (exact solution), walls on and off the lattice
//! * DFG / Schäfer–Turek flow around a cylinder, 2D-1 (Re = 20, steady) and 2D-2 (Re = 100, periodic)
//! * Sphere drag at Re = 100, analytic geometry and STL mesh

use crate::geometry::{Cuboid, Cylinder, Grid, HalfSpace, Sphere, TriMesh};
use crate::output;
use crate::sim::Sim;
use crate::solver::{Face, Obstacle, Setup, Solver, FLUID};
use crate::stl;
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

pub struct Metric {
    pub name: &'static str,
    pub value: f64,
    /// Reference value and accepted reference band (lo, hi).
    pub reference: Option<(f64, f64, f64)>,
}

pub struct CaseResult {
    pub case: String,
    /// ran on the GPU backend
    pub backend_gpu: bool,
    pub params: Vec<(&'static str, f64)>,
    pub metrics: Vec<Metric>,
    pub cells: usize,
    pub steps: usize,
    pub seconds: f64,
}

impl CaseResult {
    pub fn mlups(&self) -> f64 {
        self.cells as f64 * self.steps as f64 / self.seconds / 1e6
    }

    /// Check `--max-error METRIC=PCT` limits (|error against the reference| in percent) and print
    /// one line per limit. True when all pass. A limit on a metric this case does not report is
    /// skipped, so one set of limits can cover several runs.
    pub fn check_max_errors(&self, limits: &[(String, f64)]) -> bool {
        let mut ok = true;
        for (name, max) in limits {
            let Some(m) = self.metrics.iter().find(|m| m.name == name) else { continue };
            let Some((r, _, _)) = m.reference else { continue };
            let err = 100.0 * (m.value - r) / r;
            let pass = err.is_finite() && err.abs() <= *max;
            ok &= pass;
            println!("   check {:<8} |error| {:.2} % (limit {max} %): {}", m.name, err.abs(), if pass { "PASS" } else { "FAIL" });
        }
        ok
    }

    pub fn print(&self) {
        let p: Vec<String> = self.params.iter().map(|(k, v)| format!("{k}={v}")).collect();
        let b = if self.backend_gpu { "GPU" } else { "CPU" };
        println!("── {} ({b})  [{}]", self.case, p.join(", "));
        for m in &self.metrics {
            match m.reference {
                Some((r, lo, hi)) => {
                    let err = (m.value - r) / r * 100.0;
                    let band = if m.value >= lo && m.value <= hi { "inside reference band" } else { "outside reference band" };
                    println!("   {:<14} {:>12.6}   ref {:>10.6}  ({:+.2} %, {band} [{lo}, {hi}])", m.name, m.value, r, err);
                }
                None => println!("   {:<14} {:>12.6}", m.name, m.value),
            }
        }
        println!(
            "   {} cells × {} steps in {:.1} s  ({:.1} MLUPS)",
            self.cells,
            self.steps,
            self.seconds,
            self.mlups()
        );
    }

    pub fn append_json(&self, path: &Path) {
        let mut p: Vec<String> = self.params.iter().map(|(k, v)| format!("\"{k}\":{v}")).collect();
        if self.backend_gpu {
            p.push("\"gpu\":1".into());
        }
        let m: Vec<String> = self
            .metrics
            .iter()
            .map(|m| match m.reference {
                Some((r, lo, hi)) => format!(
                    "\"{}\":{{\"value\":{},\"reference\":{},\"band\":[{},{}],\"error_pct\":{:.4}}}",
                    m.name,
                    m.value,
                    r,
                    lo,
                    hi,
                    (m.value - r) / r * 100.0
                ),
                None => format!("\"{}\":{{\"value\":{}}}", m.name, m.value),
            })
            .collect();
        let line = format!(
            "{{\"case\":\"{}\",\"params\":{{{}}},\"metrics\":{{{}}},\"cells\":{},\"steps\":{},\"seconds\":{:.2},\"mlups\":{:.2}}}\n",
            self.case,
            p.join(","),
            m.join(","),
            self.cells,
            self.steps,
            self.seconds,
            self.mlups()
        );
        if let Ok(mut f) = OpenOptions::new().create(true).append(true).open(path) {
            let _ = f.write_all(line.as_bytes());
        }
    }
}

fn out_dir() -> PathBuf {
    let d = PathBuf::from("results");
    let _ = fs::create_dir_all(&d);
    d
}

/// Plane Poiseuille flow between two walls `h` cells apart. The lower wall sits `offset` cells
/// above a lattice node, so `offset = 0.5` is the classic half-way wall and other values test
/// the interpolated bounce-back. Checks velocity profile and pressure gradient against the
/// exact solution u(y) = 4 U y (h − y) / h², dp/dx = −8 μ U / h².
pub fn poiseuille(h: f64, offset: f64) -> CaseResult {
    let umax = 0.02f64;
    let nu = 0.1f64;
    let y0 = 1.0 + offset;
    let y1 = y0 + h;
    let ny = y1.ceil() as usize + 2;
    let nx = 64;
    let grid = Grid::new([nx, ny, 1], [0.0; 3], 1.0);
    let profile = move |y: f64| if y > y0 && y < y1 { 4.0 * umax * (y - y0) * (y1 - y) / (h * h) } else { 0.0 };
    let setup = Setup {
        collision: crate::sim::collision(),
        grid,
        faces: [[Face::Velocity, Face::Pressure], [Face::Periodic, Face::Periodic], [Face::Periodic, Face::Periodic]],
        nu,
        smagorinsky: None,
        obstacles: vec![
            Obstacle { shape: Box::new(HalfSpace { n: [0.0, -1.0, 0.0], d: -y0 }), measure: false },
            Obstacle { shape: Box::new(HalfSpace { n: [0.0, 1.0, 0.0], d: y1 }), measure: false },
        ],
        velocity: Box::new(move |p| [profile(p[1]), 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true, sponge: None,
        precision: crate::sim::precision(),
    };
    let mut sim = Sim::new(Solver::new(setup));
    let steps = (12.0 * h * h / nu) as usize + 4000;
    let t0 = Instant::now();
    sim.advance(steps);
    let secs = t0.elapsed().as_secs_f64();
    let sim_gpu = sim.is_gpu();
    let s = sim.state();

    let xm = nx / 2;
    let pts: Vec<(f64, f64)> = (0..ny)
        .filter(|&y| s.flags[grid.idx(xm, y, 0)] == FLUID)
        .map(|y| (profile(y as f64), s.moments(grid.idx(xm, y, 0)).1[0] as f64))
        .collect();
    let (mut e2, mut n2, mut emax) = (0.0, 0.0, 0.0f64);
    for &(ua, un) in &pts {
        e2 += (un - ua).powi(2);
        n2 += ua * ua;
        emax = emax.max((un - ua).abs() / umax);
    }
    // shape-only error: best-fit amplitude removes the small flow-rate change caused by
    // compressibility (density drops along the channel, so velocity rises slightly)
    let amp = pts.iter().map(|(a, n)| a * n).sum::<f64>() / pts.iter().map(|(a, _)| a * a).sum::<f64>();
    let shape_max = pts.iter().map(|(a, n)| (n - amp * a).abs() / (amp * umax)).fold(0.0, f64::max);
    let col_rho = |x: usize| {
        let v: Vec<f64> =
            (0..ny).map(|y| grid.idx(x, y, 0)).filter(|&i| s.flags[i] == FLUID).map(|i| s.moments(i).0 as f64).collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    let (xa, xb) = (16, 48);
    let (ra, rb) = (col_rho(xa), col_rho(xb));
    let grad = (ra - rb) / 3.0 / (xb - xa) as f64;
    // incompressible model: dynamic viscosity is ρ0 ν with ρ0 = 1
    let grad_exact = 8.0 * nu * amp * umax / (h * h);

    CaseResult {
        case: "poiseuille".into(),
        params: vec![("h_cells", h), ("wall_offset", offset), ("nu", nu), ("u_max", umax)],
        metrics: vec![
            Metric { name: "profile_L2_err", value: (e2 / n2).sqrt(), reference: None },
            Metric { name: "profile_max_err", value: emax, reference: None },
            Metric { name: "shape_max_err", value: shape_max, reference: None },
            Metric { name: "dpdx_rel_err", value: (grad - grad_exact) / grad_exact, reference: None },
        ],
        backend_gpu: sim_gpu,
        cells: grid.n(),
        steps,
        seconds: secs,
    }
}

/// DFG benchmark "flow around a cylinder" (Schäfer & Turek 1996). `case` 1 = 2D-1 (Re 20,
/// steady), 2 = 2D-2 (Re 100, periodic vortex shedding). `n` = cells per cylinder diameter.
pub fn cylinder(n: usize, case: u32, umax: f64, images: bool) -> CaseResult {
    let dx = 0.1 / n as f64;
    let ny_fluid = (0.41 / dx).round() as usize;
    let h = ny_fluid as f64 * dx;
    assert!((h - 0.41).abs() < 1e-9, "n must make 0.41/dx an integer (use n = 10, 20, 30, 40, …)");
    let nx = (2.2 / dx).round() as usize + 1;
    let ny = ny_fluid + 2;
    // velocity bounce-back puts the inlet half a cell in from the first layer: x = 0 there
    let grid = Grid::new([nx, ny, 1], [-0.5 * dx, -0.5 * dx, 0.0], dx);
    let (re, umax_phys) = if case == 1 { (20.0, 0.3) } else { (100.0, 1.5) };
    let umean_phys = umax_phys * 2.0 / 3.0;
    let umean = umax * 2.0 / 3.0;
    let nu = umean * n as f64 / re;
    let dt_phys = dx * umax / umax_phys;
    let profile = move |y: f64| if y > 0.0 && y < 0.41 { 4.0 * umax * y * (0.41 - y) / (0.41 * 0.41) } else { 0.0 };
    let setup = Setup {
        collision: crate::sim::collision(),
        grid,
        faces: [[Face::Velocity, Face::Pressure], [Face::Wall, Face::Wall], [Face::Periodic, Face::Periodic]],
        nu,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Cylinder { cx: 0.2, cy: 0.2, r: 0.05 }), measure: true }],
        velocity: Box::new(move |p| [profile(p[1]), 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true, sponge: None,
        precision: crate::sim::precision(),
    };
    let mut sim = Sim::new(Solver::new(setup));
    let coef = 2.0 / (umean * umean * n as f64);
    let t0 = Instant::now();
    let flow_through = (nx as f64 / umean) as usize;
    let mut steps = 0;
    let mut metrics = Vec::new();
    let tag = if case == 1 { "2d1" } else { "2d2" };
    let tag = if umax == 0.075 { tag.to_string() } else { format!("{tag}_u{umax}") };

    if case == 1 {
        let chunk = 1000;
        let mut prev = f64::NAN;
        let mut f;
        loop {
            f = sim.advance(chunk);
            steps += chunk;
            let cd = f[0] * coef;
            let change = ((cd - prev) / cd).abs();
            prev = cd;
            if (steps >= 2 * flow_through && change < 1e-7) || steps >= 30 * flow_through {
                break;
            }
        }
        let cd = f[0] * coef;
        let cl = f[1] * coef;
        let s = sim.state();
        let ra = s.sample_rho([0.15, 0.2, 0.0]).unwrap_or(f64::NAN);
        let rb = s.sample_rho([0.25, 0.2, 0.0]).unwrap_or(f64::NAN);
        let dp = (ra - rb) / 3.0 * (umax_phys / umax).powi(2);
        metrics.push(Metric { name: "C_D", value: cd, reference: Some((5.57953523384, 5.57, 5.59)) });
        metrics.push(Metric { name: "C_L", value: cl, reference: Some((0.010618948146, 0.0104, 0.0110)) });
        metrics.push(Metric { name: "delta_p", value: dp, reference: Some((0.11752016697, 0.1172, 0.1176)) });
    } else {
        // run to a periodic state, then record one force sample per step
        let settle = (6.0 / dt_phys) as usize;
        let record = (4.0 / dt_phys) as usize;
        sim.advance(settle);
        let mut cd = Vec::with_capacity(record);
        let mut cl = Vec::with_capacity(record);
        for _ in 0..record {
            let f = sim.advance(1);
            cd.push(f[0] * coef);
            cl.push(f[1] * coef);
        }
        steps = settle + record;
        let mean = cl.iter().sum::<f64>() / cl.len() as f64;
        let ups: Vec<f64> = (1..cl.len())
            .filter(|&k| cl[k - 1] < mean && cl[k] >= mean)
            .map(|k| (k - 1) as f64 + (mean - cl[k - 1]) / (cl[k] - cl[k - 1]))
            .collect();
        let periods = ups.len().saturating_sub(1);
        let period_steps = if periods > 0 { (ups[ups.len() - 1] - ups[0]) / periods as f64 } else { f64::NAN };
        let freq = 1.0 / (period_steps * dt_phys);
        let st = freq * 0.1 / umean_phys;
        let (a, b) = (ups[0] as usize, ups[ups.len() - 1] as usize);
        let cdmax = cd[a..b].iter().cloned().fold(f64::MIN, f64::max);
        let clmax = cl[a..b].iter().cloned().fold(f64::MIN, f64::max);
        let half = (a + b) / 2;
        let clmax1 = cl[a..half].iter().cloned().fold(f64::MIN, f64::max);
        let clmax2 = cl[half..b].iter().cloned().fold(f64::MIN, f64::max);
        metrics.push(Metric { name: "C_D_max", value: cdmax, reference: Some((3.2200, 3.22, 3.24)) });
        // band: 1996 participants' range [0.99, 1.01] widened to include the later
        // high-resolution FEATFLOW value 0.9859
        metrics.push(Metric { name: "C_L_max", value: clmax, reference: Some((0.9859, 0.985, 1.01)) });
        metrics.push(Metric { name: "Strouhal", value: st, reference: Some((0.30188, 0.295, 0.305)) });
        metrics.push(Metric { name: "periods_used", value: periods as f64, reference: None });
        metrics.push(Metric { name: "C_L_max_drift", value: (clmax2 - clmax1) / clmax, reference: None });
        if images {
            let mut csv = String::from("t,C_D,C_L\n");
            for k in 0..cd.len() {
                csv += &format!("{:.5},{:.6},{:.6}\n", (settle + k) as f64 * dt_phys, cd[k], cl[k]);
            }
            let _ = fs::write(out_dir().join(format!("cylinder_{tag}_n{n}_forces.csv")), csv);
        }
    }
    let secs = t0.elapsed().as_secs_f64();
    let sim_gpu = sim.is_gpu();
    let s = sim.state();
    if images {
        let sc = (880 / nx).max(1);
        let _ = output::speed_xy(&s, 0, umax as f32, sc).save_png(&out_dir().join(format!("cylinder_{tag}_n{n}_speed.png")));
        let wref = (umax / n as f64 * 4.0) as f32;
        let _ = output::vorticity_xy(&s, 0, wref, sc).save_png(&out_dir().join(format!("cylinder_{tag}_n{n}_vorticity.png")));
    }
    CaseResult {
        case: format!("cylinder_{tag}"),
        params: vec![("cells_per_D", n as f64), ("Re", re), ("u_max_lattice", umax), ("tau", s.tau())],
        metrics,
        backend_gpu: sim_gpu,
        cells: grid.n(),
        steps,
        seconds: secs,
    }
}

/// Sphere in uniform flow. Quarter domain with two symmetry planes (valid while the wake is
/// steady and axisymmetric, Re < ~210). `half_width` is the distance from the axis to the
/// far-field faces and `upstream` the distance from the inlet to the sphere centre, both in
/// diameters. With `from_stl` the sphere is written to and read back from a
/// binary STL file (icosphere, 5120 triangles), exercising the full mesh pipeline.
pub fn sphere(n: usize, re: f64, from_stl: bool, half_width: f64, upstream: f64, images: bool) -> CaseResult {
    let d = 1.0f64;
    let dx = d / n as f64;
    let (up, down) = (upstream, 8.0);
    let nx = ((up + down) / dx).round() as usize + 1;
    let nw = (half_width / dx).round() as usize;
    // velocity bounce-back puts the inlet half a cell in from the first layer
    let grid = Grid::new([nx, nw, nw], [-up - 0.5 * dx, 0.5 * dx, 0.5 * dx], dx);
    let u = 0.05f64;
    let nu = u * n as f64 / re;
    let shape: Box<dyn crate::geometry::Shape> = if from_stl {
        let path = out_dir().join("sphere_d1.stl");
        stl::write_stl(&path, &stl::icosphere([0.0; 3], 0.5, 4)).expect("write STL");
        Box::new(TriMesh::new(stl::read_stl(&path).expect("read STL")))
    } else {
        Box::new(Sphere { c: [0.0; 3], r: 0.5 })
    };
    let setup = Setup {
        collision: crate::sim::collision(),
        grid,
        faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Velocity], [Face::Symmetry, Face::Velocity]],
        nu,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape, measure: true }],
        velocity: Box::new(move |_| [u, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true, sponge: None,
        precision: crate::sim::precision(),
    };
    let mut sim = Sim::new(Solver::new(setup));
    let area = std::f64::consts::PI * (n as f64 / 2.0).powi(2);
    let coef = 4.0 / (0.5 * u * u * area);
    let flow_through = (nx as f64 / u) as usize;
    // C_D is averaged over blocks of 500 steps (about one acoustic round trip), which filters
    // the slowly decaying pressure waves; the run stops when the last six block means agree
    // to 0.1 % and reports the mean of the last four
    let block = 500;
    let t0 = Instant::now();
    let mut steps = 0;
    let mut hist: Vec<f64> = Vec::new();
    loop {
        let f = sim.advance(block);
        steps += block;
        hist.push(f[0] * coef);
        let k = hist.len();
        let spread = if k >= 6 {
            let w = &hist[k - 6..];
            let (lo, hi) = w.iter().fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
            (hi - lo) / hi
        } else {
            1.0
        };
        eprintln!("   sphere n={n}: step {steps:>6}  <C_D> = {:.5}  spread(6 blocks) = {spread:.2e}", hist[k - 1]);
        if (steps >= 2 * flow_through && spread < 1e-3) || steps >= 8 * flow_through {
            break;
        }
    }
    let secs = t0.elapsed().as_secs_f64();
    let sim_gpu = sim.is_gpu();
    let s = sim.state();
    let cd = hist[hist.len() - 4..].iter().sum::<f64>() / 4.0;
    // Schiller–Naumann (1933) standard-drag correlation
    let sn = 24.0 / re * (1.0 + 0.15 * re.powf(0.687));
    let tag = if from_stl { "stl" } else { "analytic" };
    let tag = format!("{tag}_n{n}_up{up}_w{half_width}");
    if images {
        let sc = (900 / nx).max(1);
        let _ = output::speed_xz(&s, 0, u as f32, true, sc).save_png(&out_dir().join(format!("sphere_{tag}_speed.png")));
    }
    CaseResult {
        case: format!("sphere_{}", if from_stl { "stl" } else { "analytic" }),
        params: vec![
            ("cells_per_D", n as f64),
            ("Re", re),
            ("half_width_D", half_width),
            ("upstream_D", up),
            ("u_lattice", u),
            ("tau", s.tau()),
            ("body_cells_quarter", s.body_cells() as f64),
        ],
        metrics: vec![Metric { name: "C_D", value: cd, reference: Some((sn, sn * 0.97, sn * 1.03)) }],
        backend_gpu: sim_gpu,
        cells: grid.n(),
        steps,
        seconds: secs,
    }
}

/// Turbulent flow past a square cylinder at Re = 22 000 (Lyn et al. 1995; Rodi et al. 1997
/// LES workshop). Domain as in the workshop: inlet 4.5 D upstream of the front face, outlet
/// 14.5 D behind the rear face, free-slip side walls 6.5 D from the cylinder (7.1 % blockage),
/// periodic span. Smagorinsky LES with regularised collision; a sponge layer at inlet and
/// outlet. `n` = cells per side, `span` in diameters, `cs` = Smagorinsky constant.
pub fn square_cylinder(n: usize, span: f64, cs: f64, images: bool) -> CaseResult {
    let re = 22_000.0f64;
    let dx = 1.0 / n as f64;
    let (up, down, side) = (4.5, 14.5, 6.5);
    let nx = ((up + 1.0 + down) / dx).round() as usize;
    let ny = ((2.0 * side + 1.0) / dx).round() as usize;
    let nz = ((span / dx).round() as usize).max(1);
    // cell centres sit half a cell off the cylinder faces (x = 0..1, y = 0..1), so the faces
    // lie exactly mid-link
    let grid = Grid::new([nx, ny, nz], [-up + 0.5 * dx, -side + 0.5 * dx, 0.5 * dx], dx);
    let u = 0.05f64;
    let nu = u * n as f64 / re;
    let setup = Setup {
        collision: crate::sim::collision(),
        grid,
        faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Symmetry], [Face::Periodic, Face::Periodic]],
        nu,
        smagorinsky: Some(cs),
        obstacles: vec![Obstacle {
            shape: Box::new(Cuboid { lo: [0.0, 0.0, f64::NEG_INFINITY], hi: [1.0, 1.0, f64::INFINITY] }),
            measure: true,
        }],
        velocity: Box::new(move |_| [u, 0.0, 0.0]),
        ramp_steps: (20.0 * n as f64 / u) as usize / 10,
        incompressible: true,
        sponge: Some(((n).max(8), 0.15)),
        precision: crate::sim::precision(),
    };
    let mut sim = Sim::new(Solver::new(setup));
    let t_unit = n as f64 / u; // steps per convective time D/U
    let settle = (60.0 * t_unit) as usize;
    let record = (100.0 * t_unit) as usize;
    let coef = 1.0 / (0.5 * u * u * n as f64 * nz as f64);
    let t0 = Instant::now();
    let chunk = (settle / 12).max(1);
    for k in 0..12 {
        let f = sim.advance(chunk);
        eprintln!("   square n={n}: settling {:>3.0} %  C_D = {:.3}", 100.0 * (k + 1) as f64 / 12.0, f[0] * coef);
    }
    let settle = 12 * chunk;
    // force samples: every step on the CPU, 10-step averages on the GPU (fewer read-backs)
    let every = if sim.is_gpu() { 10 } else { 1 };
    let samples = record / every;
    let mut cd = Vec::with_capacity(samples);
    let mut cl = Vec::with_capacity(samples);
    for k in 0..samples {
        let f = sim.advance(every);
        cd.push(f[0] * coef);
        cl.push(f[1] * coef);
        if k % (samples / 10).max(1) == 0 {
            let m = cd.iter().sum::<f64>() / cd.len() as f64;
            eprintln!("   square n={n}: averaging {:>3.0} %  mean C_D = {m:.3}", 100.0 * k as f64 / samples as f64);
        }
    }
    let record = samples * every;
    let secs = t0.elapsed().as_secs_f64();
    let sim_gpu = sim.is_gpu();
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let rms = |v: &[f64]| {
        let m = mean(v);
        (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / v.len() as f64).sqrt()
    };
    // shedding frequency from the dominant peak of the lift spectrum (direct DFT on a
    // coarse frequency grid around the expected value, refined by parabolic interpolation)
    let mcl = mean(&cl);
    let power = |st: f64| {
        let w = 2.0 * std::f64::consts::PI * st / t_unit * every as f64;
        let (mut re_, mut im) = (0.0, 0.0);
        for (k, v) in cl.iter().enumerate() {
            let a = w * k as f64;
            re_ += (v - mcl) * a.cos();
            im += (v - mcl) * a.sin();
        }
        re_ * re_ + im * im
    };
    let sts: Vec<f64> = (0..=400).map(|i| 0.05 + 0.25 * i as f64 / 400.0).collect();
    let pw: Vec<f64> = sts.iter().map(|&st| power(st)).collect();
    let i = (1..pw.len() - 1).max_by(|&a, &b| pw[a].partial_cmp(&pw[b]).unwrap()).unwrap();
    let (a, b, c) = (pw[i - 1], pw[i], pw[i + 1]);
    let shift = 0.5 * (a - c) / (a - 2.0 * b + c);
    let st = sts[i] + shift * (sts[1] - sts[0]);

    if images {
        let mut csv = String::from("t_star,C_D,C_L\n");
        for k in 0..cd.len() {
            csv += &format!("{:.4},{:.5},{:.5}\n", (settle + k * every) as f64 / t_unit, cd[k], cl[k]);
        }
        let _ = fs::write(out_dir().join(format!("square_n{n}_forces.csv")), csv);
        let s = sim.state();
        let sc = (900 / nx).max(1);
        let k = nz / 2;
        let _ = output::speed_xy(&s, k, u as f32, sc).save_png(&out_dir().join(format!("square_n{n}_speed.png")));
        let wref = (u / n as f64 * 3.0) as f32;
        let _ = output::vorticity_xy(&s, k, wref, sc).save_png(&out_dir().join(format!("square_n{n}_vorticity.png")));
    }
    CaseResult {
        case: "square_cylinder".into(),
        params: vec![
            ("cells_per_D", n as f64),
            ("Re", re),
            ("span_D", span),
            ("smagorinsky", cs),
            ("u_lattice", u),
            ("tau", sim.setup().tau()),
        ],
        metrics: vec![
            Metric { name: "C_D_mean", value: mean(&cd), reference: Some((2.1, 2.0, 2.2)) },
            Metric { name: "Strouhal", value: st, reference: Some((0.133, 0.129, 0.137)) },
            Metric { name: "C_L_rms", value: rms(&cl), reference: None },
            Metric { name: "C_D_rms", value: rms(&cd), reference: None },
        ],
        backend_gpu: sim_gpu,
        cells: grid.n(),
        steps: settle + record,
        seconds: secs,
    }
}

pub fn results_file() -> PathBuf {
    out_dir().join("validation.jsonl")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A result with `metrics` given as (name, value, reference): no run is behind it.
    fn result(metrics: &[(&'static str, f64, Option<f64>)]) -> CaseResult {
        CaseResult {
            case: "test".into(),
            backend_gpu: false,
            params: vec![],
            metrics: metrics.iter().map(|&(name, value, reference)| Metric { name, value, reference: reference.map(|r| (r, 0.9 * r, 1.1 * r)) }).collect(),
            cells: 1,
            steps: 1,
            seconds: 1.0,
        }
    }

    fn limit(metric: &str, pct: f64) -> Vec<(String, f64)> {
        vec![(metric.to_string(), pct)]
    }

    #[test]
    fn a_max_error_limit_passes_above_the_error_and_fails_below_it() {
        // C_D is 3 % off its reference
        let r = result(&[("C_D", 2.06, Some(2.0))]);
        assert!(r.check_max_errors(&limit("C_D", 5.0)));
        assert!(r.check_max_errors(&limit("C_D", 3.0 + 1e-9)));
        assert!(!r.check_max_errors(&limit("C_D", 2.0)));
        assert!(!r.check_max_errors(&limit("C_D", 0.0)));
        // the error counts in either direction
        let r = result(&[("C_D", 1.94, Some(2.0))]);
        assert!(r.check_max_errors(&limit("C_D", 5.0)));
        assert!(!r.check_max_errors(&limit("C_D", 2.0)));
        // no limits: nothing to miss
        assert!(r.check_max_errors(&[]));
    }

    #[test]
    fn every_limit_has_to_pass() {
        let r = result(&[("C_D", 2.06, Some(2.0)), ("St", 0.2, Some(0.1))]);
        assert!(r.check_max_errors(&[("C_D".to_string(), 5.0), ("St".to_string(), 150.0)]));
        // St is 100 % off: one limit missed is a failure, whichever comes first
        assert!(!r.check_max_errors(&[("C_D".to_string(), 5.0), ("St".to_string(), 50.0)]));
        assert!(!r.check_max_errors(&[("St".to_string(), 50.0), ("C_D".to_string(), 5.0)]));
    }

    #[test]
    fn a_limit_on_a_metric_that_cannot_be_checked_is_skipped() {
        // a metric without a reference (as every metric of the Poiseuille cases), and a name the case does not report
        let r = result(&[("profile_L2_err", 1.0, None), ("C_D", 2.0, Some(2.0))]);
        assert!(r.check_max_errors(&limit("profile_L2_err", 0.0)));
        assert!(r.check_max_errors(&limit("Strouhal", 0.0)));
        assert!(r.check_max_errors(&limit("C_D", 0.0)));
    }

    #[test]
    fn a_value_that_is_not_a_number_misses_every_limit() {
        for value in [f64::NAN, f64::INFINITY] {
            let r = result(&[("C_D", value, Some(2.0))]);
            assert!(!r.check_max_errors(&limit("C_D", 1e9)), "{value}");
        }
    }
}
