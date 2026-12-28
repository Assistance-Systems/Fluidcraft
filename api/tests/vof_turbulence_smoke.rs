//! Stability smoke test of k-ω SST in the free-surface solver, by Studio's own path: the
//! lifeboat template on its automated sea (the hull cut into a coarse octree mesh as a no-slip
//! wall, whole-domain motion), run through the run engine for a few hundred time steps with the
//! physics' k-ω SST and again laminar. Not part of the normal run: it takes many minutes.
//!
//! ```text
//! cargo test --release -p fluidcraft-api --test vof_turbulence_smoke -- --ignored --nocapture
//! ```
//!
//! Environment (see [`Params`]): `FC_SMOKE_STEPS` the number of time steps, `FC_SMOKE_CELL` the
//! hull, band and entry cell size in m, `FC_SMOKE_DROP` and `FC_SMOKE_SLIDE` the drop height and
//! the slide length in m, `FC_SMOKE_MASS` the boat's mass in kg, `FC_SMOKE_MODELS` the turbulence
//! models to run, comma separated. A run stops as soon as it diverges. It prints every tenth
//! step: the time step, the largest Courant number, the largest speed and eddy viscosity
//! (against the water's viscosity) and the wall time per step.

use fluidcraft::case::{StopCriterion, StopKind};
use fluidcraft_api::fv::{run, FvJob};
use fluidcraft_api::run::{RunEvent, RunRequest};
use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::cell::RefCell;

/// The water's kinematic viscosity the eddy viscosity is measured against (the template's sea
/// water: about 1.0e-6 m²/s).
const NU: f64 = 1.0e-6;

fn env<T: std::str::FromStr>(name: &str, default: T) -> T {
    std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(default)
}

/// What the sea is set up with; the environment changes each of them.
struct Params {
    /// Time steps to take (200: about two seconds, the boat in the water for the last one).
    steps: usize,
    /// The cell size of the hull zone, the band and the entry refinement, m (0.8).
    cell: f64,
    /// The height of the ramp end above the water, and the slide before it, m (1.5 and 1).
    drop: f64,
    slide: f64,
    /// The boat's mass, kg (40000: more than the 17 t of water its hull displaces. A 14 t boat
    /// blew up at this cell size at about step 100, with the model and without it, to the same
    /// speeds, so that is the coarse mesh and the coupling, not the model).
    mass: f64,
}

impl Params {
    fn from_env() -> Params {
        Params { steps: env("FC_SMOKE_STEPS", 200), cell: env("FC_SMOKE_CELL", 0.8), drop: env("FC_SMOKE_DROP", 1.5), slide: env("FC_SMOKE_SLIDE", 1.0), mass: env("FC_SMOKE_MASS", 40000.0) }
    }
}

/// A session with the lifeboat template on a coarse sea plan (whole-domain motion), its hull in
/// `dir`, with the physics' turbulence model set to `turbulence` and reports of the largest
/// speed and eddy viscosity.
fn lifeboat_sea(dir: &std::path::Path, turbulence: &str, p: &Params) -> Session {
    let mut s = Session::default();
    let hull = dir.join("hull.stl");
    // an 8 m × 2 m × 2 m ellipsoid around its CG
    let mut tris = fluidcraft::stl::icosphere([0.0; 3], 1.0, 2);
    for t in &mut tris {
        for v in t.iter_mut() {
            v[0] *= 4.0;
        }
    }
    fluidcraft::stl::write_stl(&hull, &tris).unwrap();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": hull, "scale": 1.0, "mass": p.mass, "cg": [0.0, 0.0, 0.0], "inertia": [2e4, 1e5, 1e5], "drop_height": p.drop, "ramp_angle": 0.61, "slide_length": p.slide});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    let size = json!(format!("{} m", p.cell));
    for (field, value) in [("body_mesh_motion", json!("whole_domain")), ("hull_cell", size.clone()), ("band_cell", size.clone()), ("entry_cell", size)] {
        execute(&mut s, "value.set", json!({"node": "regions/Sea/sea_mesh", "field": field, "value": value})).unwrap();
    }
    let physics = s.case.setup.physics.0[0].name.clone();
    execute(&mut s, "physics.set", json!({"name": physics, "turbulence": turbulence})).unwrap();
    // over the whole domain, by the region's name (the free-surface run calls its one zone Fluid)
    let max = |field: &str, name: &str| json!({"name": name, "type": "volume", "statistic": "maximum", "field": field, "parts": ["Sea"]});
    execute(&mut s, "report.add", json!({"report": max("Velocity", "Max speed")})).unwrap();
    if turbulence != "laminar" {
        // the report pickers offer the eddy viscosity before the run exists
        execute(&mut s, "report.add", json!({"report": max("Turbulent viscosity", "Max nut")})).unwrap();
    }
    s.case.stopping = [StopCriterion::new(StopKind::Steps { steps: p.steps })].into_iter().collect();
    s
}

/// What a run of the sea says about itself.
struct Outcome {
    summary: String,
    /// Steps taken, and the step at which the run was stopped for diverging, if it was.
    steps: usize,
    diverged_at: Option<usize>,
    /// Mean wall time per step over the second half of the run, s.
    step_time: f64,
    /// The largest speed, m/s, and eddy viscosity, m²/s (NaN laminar), over the steps taken.
    speed_max: f64,
    nut_max: f64,
    /// The largest Courant number over the steps taken.
    courant_max: f64,
    /// The run's notes (the end-of-run wall y+ note among them).
    notes: Vec<String>,
}

/// Whether the run has blown up at `step`: a speed or eddy viscosity past a bound no sea of
/// this kind comes near, or (after the first steps, which may lack values) one that is not a
/// number.
fn blown_up(step: usize, speed: f64, nut_over_nu: Option<f64>, courant: f64) -> bool {
    let values = [Some(speed), nut_over_nu, Some(courant)];
    values.iter().flatten().any(|v| v.is_infinite() || (step > 5 && v.is_nan())) || speed > 100.0 || nut_over_nu.is_some_and(|v| v > 1e7)
}

fn run_sea(turbulence: &str, p: &Params) -> Outcome {
    let dir = std::env::temp_dir().join(format!("fluidcraft-vof-smoke-{turbulence}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let case = lifeboat_sea(&dir, turbulence, p).case.clone();
    let key = |name: &str| case.reports.by_name(name).and_then(|r| r.solver_key());
    let (speed_key, nut_key) = (key("Max speed").expect("a key for the speed report"), key("Max nut"));
    let (tx, rx) = std::sync::mpsc::channel();
    let seen = RefCell::new(Outcome {
        summary: String::new(),
        steps: 0,
        diverged_at: None,
        step_time: f64::NAN,
        speed_max: 0.0,
        nut_max: if nut_key.is_some() { 0.0 } else { f64::NAN },
        courant_max: 0.0,
        notes: Vec::new(),
    });
    let per_step = RefCell::new(Vec::<f64>::new());
    let t0 = std::time::Instant::now();
    run(
        FvJob { case: case.clone(), part_box: None },
        case.stopping.clone(),
        case.reports.clone(),
        None,
        &|e| match e {
            RunEvent::Error(m) => panic!("{turbulence}: run failed: {m}"),
            RunEvent::Ready { summary, .. } => seen.borrow_mut().summary = summary,
            RunEvent::Note(n) => seen.borrow_mut().notes.push(n),
            RunEvent::Finished { .. } => {
                let _ = tx.send(RunRequest::Stop);
            }
            RunEvent::Sample { sample, status, .. } => {
                let mut o = seen.borrow_mut();
                o.steps = sample.step;
                let speed = sample.surface_stat(speed_key);
                let nut = nut_key.map_or(f64::NAN, |k| sample.surface_stat(k));
                let status = status.unwrap_or_default();
                let courant = status.courant_max.unwrap_or(f64::NAN);
                o.speed_max = o.speed_max.max(speed);
                if nut_key.is_some() {
                    o.nut_max = o.nut_max.max(nut);
                }
                o.courant_max = o.courant_max.max(courant);
                per_step.borrow_mut().push(status.seconds_per_step);
                if sample.step % 10 == 0 || sample.step == 1 {
                    println!(
                        "{turbulence} step {:4}: t {:.4} s, dt {:.2e} s, Courant {:.2}, interface Courant {:.2}, {} inner, max |u| {:.3e} m/s, max nu_t/nu {:.2e}, {:.2} s/step, {:.0} s wall",
                        sample.step,
                        sample.time,
                        status.time_step.unwrap_or(f64::NAN),
                        courant,
                        status.interface_courant.unwrap_or(f64::NAN),
                        status.inner_iterations.unwrap_or(0),
                        speed,
                        nut / NU,
                        status.seconds_per_step,
                        t0.elapsed().as_secs_f64()
                    );
                }
                // a run that has blown up is not worth the hours it would take to end
                if blown_up(sample.step, speed, nut_key.map(|_| nut / NU), courant) {
                    if o.diverged_at.is_none() {
                        o.diverged_at = Some(sample.step);
                        println!("{turbulence} step {}: diverged (max |u| {speed:.3e} m/s, nu_t/nu {:.2e}, Courant {courant}): stopping", sample.step, nut / NU);
                    }
                    let _ = tx.send(RunRequest::Stop);
                }
            }
            _ => {}
        },
        rx,
    );
    let mut o = seen.into_inner();
    let times = per_step.into_inner();
    let half = &times[times.len() / 2..];
    o.step_time = half.iter().sum::<f64>() / half.len().max(1) as f64;
    std::fs::remove_dir_all(&dir).ok();
    o
}

#[test]
#[ignore = "takes many minutes: run with --ignored --nocapture"]
fn the_lifeboat_sea_runs_stably_with_k_omega_sst() {
    let params = Params::from_env();
    let models: String = env("FC_SMOKE_MODELS", "k_omega_sst,laminar".to_string());
    let mut results = vec![];
    for m in models.split(',') {
        let o = run_sea(m, &params);
        println!(
            "{m}: {}\n  {} steps, {:.2} s per step; max |u| {:.3} m/s; max Courant {:.2}; max nu_t/nu {:.2}; diverged at {:?}",
            o.summary,
            o.steps,
            o.step_time,
            o.speed_max,
            o.courant_max,
            o.nut_max / NU,
            o.diverged_at
        );
        // the end-of-run y+ note, if the hull was wetted: the sea mesh has no prism layers, so it
        // must not ask for a thinner first one
        let y_note = o.notes.iter().find(|n| n.starts_with("Wall y+")).cloned();
        println!("{m}: wall y+ note: {}", y_note.as_deref().unwrap_or("none (the hull is dry or has no wall faces)"));
        if let Some(n) = &y_note {
            assert!(!n.contains("make the first prism layer"), "{m}: the sea mesh has no prism layer to thin: {n}");
        }
        results.push((m.to_string(), o));
    }
    if let [(_, a), (_, b)] = &results[..] {
        println!("{} costs {:.0} % more per step than {}", results[0].0, 100.0 * (a.step_time / b.step_time - 1.0), results[1].0);
    }
    for (m, o) in &results {
        // finite and bounded: no run past the blow-up bounds, the eddy viscosity of a wake
        // behind a body in water within a million times the water's viscosity
        assert!(o.diverged_at.is_none(), "{m} diverged at step {:?}", o.diverged_at);
        assert!(o.steps == params.steps, "{m} took {} steps of {}", o.steps, params.steps);
        assert!(o.speed_max.is_finite() && o.speed_max < 100.0, "{m}: max speed {}", o.speed_max);
        assert!(o.nut_max.is_nan() || (o.nut_max >= 0.0 && o.nut_max / NU < 1e6), "{m}: nu_t/nu {}", o.nut_max / NU);
        if m != "laminar" {
            assert!(o.summary.split(';').next().unwrap().contains("k-ω SST") && !o.summary.contains("the run is laminar"), "{m}: {}", o.summary);
        }
    }
    // the model damps the flow, it does not drive it: no faster than the laminar run
    if let (Some((_, sst)), Some((_, laminar))) = (results.iter().find(|(m, _)| m != "laminar"), results.iter().find(|(m, _)| m == "laminar")) {
        assert!(sst.speed_max <= 1.5 * laminar.speed_max, "k-ω SST max speed {} against {} laminar", sst.speed_max, laminar.speed_max);
    }
}
