// SPDX-License-Identifier: AGPL-3.0-or-later
//! The quick runs of the particle validation cases (`validation/particles-*`): the tracking
//! against exact solutions, and the mechanism each published case rests on, on small meshes.
//! `cargo test -p fluidcraft-particles --test validation`.

use fluidcraft_case::particles::{Coupling, DragLaw, Injector, InjectorShape, ParticleBc, ParticleModel};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PolyMesh;
use fluidcraft_particles::physics::{drag_factor, relaxation_time, reynolds};
use fluidcraft_particles::{CarrierFlow, Cloud, CloudSetup, Fluid, PatchRule};
use std::sync::Arc;

/// Air at about 20 °C.
const AIR: Fluid = Fluid { density: 1.2, viscosity: 1.8e-5 };
const G: f64 = 9.81;

fn cloud(mesh: &Arc<PolyMesh>, model: ParticleModel, injectors: Vec<Injector>, bc: impl Fn(&str) -> ParticleBc) -> Cloud {
    let patches = mesh.patches().iter().map(|p| Some(PatchRule { boundary: p.name.clone(), bc: bc(&p.name) })).collect();
    let n = injectors.len();
    Cloud::new(mesh.clone(), CloudSetup { model, injectors, injector_patches: vec![vec![]; n], patches })
}

/// The flow `u(x)` at the cell centres of `mesh`.
fn flow(mesh: &PolyMesh, u: impl Fn([f64; 3]) -> [f64; 3], gravity: [f64; 3]) -> CarrierFlow {
    let v = mesh.cell_centres().iter().map(|c| u(*c)).collect();
    CarrierFlow::new(mesh, v, &vec![false; mesh.patches().len()], AIR, gravity)
}

/// An injector of one parcel of diameter `d` and density `rho` starting at `x` with velocity `v`.
fn one(name: &str, x: [f64; 3], v: [f64; 3], d: f64, rho: f64) -> Injector {
    Injector { shape: InjectorShape::Point { position: x, velocity: v }, parcels: 1, ..Injector::point(name, x, d, rho) }
}

/// `particles-stokes-settling`: a 30 µm water droplet released at rest in still air, on a
/// distorted tetrahedral mesh. With Stokes drag its velocity and fall follow the exact solution
/// v(t) = w (1 − e^(−t/τ)) and z₀ − z(t) = w (t − τ (1 − e^(−t/τ))), with the terminal speed
/// w = (ρ_p − ρ_f) g d² / (18 μ) and τ = ρ_p d² / (18 μ), to round-off, through the cells it
/// crosses. With the default Schiller–Naumann drag it settles where drag balances gravity, 2 %
/// below Stokes' speed at its Reynolds number of 0.05.
#[test]
fn stokes_settling() {
    let mesh = Arc::new(BlockMesh::new([3, 3, 5], [0.0; 3], [0.03, 0.03, 0.05]).shape(CellShape::Tet).distort(0.2).build().unwrap());
    let (d, rho) = (30e-6, 998.0);
    let still = flow(&mesh, |_| [0.0; 3], [0.0, 0.0, -G]);
    let w = (rho - AIR.density) * G * d * d / (18.0 * AIR.viscosity);
    let tau = relaxation_time(rho, d, AIR.viscosity, 1.0);
    let start = [0.015, 0.015, 0.044];
    for drag in [DragLaw::Stokes, DragLaw::SchillerNaumann] {
        let model = ParticleModel { drag, dispersion: false, ..ParticleModel::default() };
        let mut c = cloud(&mesh, model, vec![one("Droplet", start, [0.0; 3], d, rho)], |_| ParticleBc::Stick);
        c.release(&still, 0.0, Some(0.01));
        for _ in 0..30 {
            c.advance(&still, 0.01);
            let p = &c.parcels[0];
            if drag == DragLaw::Stokes {
                let (t, e) = (p.age, (-p.age / tau).exp());
                assert!((p.v[2] + w * (1.0 - e)).abs() < 1e-9 * w, "t = {t}: v = {} against {}", p.v[2], -w * (1.0 - e));
                let fall = w * (t - tau * (1.0 - e));
                assert!((start[2] - p.x[2] - fall).abs() < 1e-10, "t = {t}: fell {} against {fall}", start[2] - p.x[2]);
            }
        }
        let p = &c.parcels[0];
        assert!(p.v[0].abs() < 1e-15 && p.v[1].abs() < 1e-15);
        assert_ne!(c.tracker.locate(start).unwrap().cell, p.place.cell, "the droplet crosses cells");
        assert_eq!(c.tracker.counts(), (0, 0), "no fallback searches, nothing lost");
        if drag == DragLaw::SchillerNaumann {
            // the speed where Schiller–Naumann drag balances gravity
            let mut ws = w;
            for _ in 0..50 {
                ws = w / drag_factor(DragLaw::SchillerNaumann, reynolds(&AIR, d, ws));
            }
            eprintln!("terminal speed: Stokes {w:.6e} m/s (exact {w:.6e}), Schiller-Naumann {:.6e} m/s ({:+.2} %)", -p.v[2], 100.0 * (-p.v[2] / w - 1.0));
            assert!((-p.v[2] - ws).abs() < 1e-6 * ws, "{} against {ws}", -p.v[2]);
            assert!(ws < w && ws > 0.975 * w, "{ws} against Stokes' {w}");
        }
    }
}

/// `particles-relaxation`: a 100 µm particle (τ = 31 ms) released at rest into a uniform 0.5 m/s
/// stream, and one shot at 0.5 m/s into still air, on a distorted polyhedral mesh. With Stokes
/// drag both follow the exact exponential relaxation, v(t) = U + (v₀ − U) e^(−t/τ) and
/// x(t) = x₀ + U t + (v₀ − U) τ (1 − e^(−t/τ)), to round-off; the shot one stops after its
/// stopping distance v₀ τ.
#[test]
fn relaxation() {
    let mesh = Arc::new(BlockMesh::new([20, 2, 2], [0.0; 3], [0.1, 0.01, 0.01]).shape(CellShape::Poly).distort(0.15).build().unwrap());
    let (d, rho) = (100e-6, 1000.0);
    let tau = relaxation_time(rho, d, AIR.viscosity, 1.0);
    let model = ParticleModel { drag: DragLaw::Stokes, dispersion: false, ..ParticleModel::default() };
    let x0 = [0.0055, 0.0045, 0.0052];
    for (u, v0) in [(0.5, 0.0), (0.0, 0.5)] {
        let f = flow(&mesh, |_| [u, 0.0, 0.0], [0.0; 3]);
        let mut c = cloud(&mesh, model.clone(), vec![one("Bead", x0, [v0, 0.0, 0.0], d, rho)], |n| if n == "xmax" { ParticleBc::Escape } else { ParticleBc::ELASTIC });
        c.release(&f, 0.0, Some(0.005));
        for _ in 0..30 {
            c.advance(&f, 0.005);
            let p = &c.parcels[0];
            let (t, e) = (p.age, (-p.age / tau).exp());
            let v = u + (v0 - u) * e;
            let x = x0[0] + u * t + (v0 - u) * tau * (1.0 - e);
            assert!((p.v[0] - v).abs() < 1e-9 * 0.5, "u = {u}, t = {t}: v = {} against {v}", p.v[0]);
            assert!((p.x[0] - x).abs() < 1e-10, "u = {u}, t = {t}: x = {} against {x}", p.x[0]);
            assert!((p.x[1] - x0[1]).abs() < 1e-12 && (p.x[2] - x0[2]).abs() < 1e-12);
        }
        let p = &c.parcels[0];
        assert!(c.tracker.locate(x0).unwrap().cell != p.place.cell, "the particle crosses cells");
        assert_eq!(c.tracker.counts(), (0, 0));
        if u == 0.0 {
            // after five relaxation times it has covered all but e⁻⁵ of its stopping distance
            assert!(p.age > 4.5 * tau);
            eprintln!("stopping distance after {:.2} τ: {:.6e} m, v₀ τ = {:.6e} m", p.age / tau, p.x[0] - x0[0], v0 * tau);
            assert!(((p.x[0] - x0[0]) / (v0 * tau) - 1.0).abs() < (-4.5f64).exp(), "stopped after {} m", p.x[0] - x0[0]);
        }
    }
}

/// `particles-bend-deposition`: particles deposit in a bend because their inertia carries them
/// across the turning flow. In the plane stagnation-point flow u = a (−x, y) towards a sticking
/// wall at x = 0, a particle with Stokes drag obeys τ ẍ + ẋ + a x = 0 across the wall: it
/// reaches the wall only when that oscillation is under-damped, at a Stokes number St = a τ
/// above ¼, and otherwise comes ever closer without touching it. Parcels start with the flow's
/// velocity at x = 0.94 m and y₀ = 0.15 … 0.35 m and leave at y = 1 m unless they hit the wall
/// first. Solving the equation for each start gives 0, 3, 4 and 4 of the 4 on the wall at
/// St = 0.1, 0.5, 1 and 2 (at St = 0.5 the parcel from y₀ = 0.35 is carried out at y = 1 m
/// first; each of these outcomes holds with a wide margin).
#[test]
fn impaction_needs_a_stokes_number_above_a_quarter() {
    let mesh = Arc::new(BlockMesh::new([40, 20, 1], [0.0; 3], [1.0, 1.0, 0.05]).build().unwrap());
    let a = 10.0;
    let f = flow(&mesh, |x| [-a * x[0], a * x[1], 0.0], [0.0; 3]);
    let d = 100e-6;
    let model = ParticleModel { drag: DragLaw::Stokes, dispersion: false, ..ParticleModel::default() };
    let mut on_wall = vec![];
    for st in [0.1, 0.5, 1.0, 2.0] {
        // the density that gives τ = St / a
        let rho = st / a * 18.0 * AIR.viscosity / (d * d);
        let injectors = [0.15, 0.2, 0.25, 0.35].iter().map(|&y| one(&format!("y{y}"), [0.94, y, 0.025], [-a * 0.94, a * y, 0.0], d, rho)).collect();
        let mut c = cloud(&mesh, model.clone(), injectors, |n| match n {
            "xmin" => ParticleBc::Stick,
            "xmax" | "ymax" => ParticleBc::Escape,
            _ => ParticleBc::ELASTIC,
        });
        c.track_steady(&f);
        let count = |name: &str, stuck: bool| c.fates.boundaries.iter().find(|b| b.boundary == name).map_or(0, |b| if stuck { b.stuck.parcels } else { b.escaped.parcels });
        let (stuck, out) = (count("xmin", true), count("ymax", false));
        assert_eq!(stuck + out, 4, "St = {st}: {}", c.fates.summary());
        on_wall.push(stuck);
    }
    eprintln!("parcels on the wall (of 4) at St = 0.1, 0.5, 1, 2: {on_wall:?}");
    assert_eq!(on_wall, [0, 3, 4, 4]);
}

/// `particles-grid-dispersion`: the random walk in homogeneous turbulence (k = 0.5 m²/s²,
/// ε = 2 m²/s³) carried by a uniform 5 m/s stream. Each eddy gives a fluid particle a velocity
/// u′ of variance 2k/3 for its lifetime t_e = l_e / √(2k/3), l_e = C_μ^¾ k^{3/2} / ε, so after n
/// eddies the spread across the stream has the variance n (2k/3) t_e² (a sum of n independent
/// steps). Heavy particles falling through the eddies (the crossing-trajectories effect that
/// Snyder and Lumley measured) spread less.
#[test]
fn random_walk_dispersion() {
    let mesh = Arc::new(BlockMesh::new([16, 4, 4], [0.0, -0.5, -0.5], [4.0, 0.5, 0.5]).build().unwrap());
    let n = mesh.n_cells();
    let (k, eps) = (0.5, 2.0);
    let f = flow(&mesh, |_| [5.0, 0.0, 0.0], [-G, 0.0, 0.0]).with_turbulence(vec![k; n], vec![eps; n]);
    let var_u = 2.0 * k / 3.0;
    let te = 0.09f64.powf(0.75) * k.powf(1.5) / eps / var_u.sqrt();
    let eddies = 8.0;
    let parcels = 2000;
    // the variance of where the parcels are across the stream after `eddies` eddy lifetimes
    let spread = |d: f64, rho: f64| -> f64 {
        let model = ParticleModel { max_time: eddies * te, tracks_kept: 2 * parcels, ..ParticleModel::default() };
        let inj = Injector { shape: InjectorShape::Point { position: [0.2, 0.0, 0.0], velocity: [5.0, 0.0, 0.0] }, parcels, ..Injector::point("Beads", [0.0; 3], d, rho) };
        let mut c = cloud(&mesh, model, vec![inj], |n| if n == "xmin" || n == "xmax" { ParticleBc::Escape } else { ParticleBc::ELASTIC });
        c.track_steady(&f);
        assert_eq!(c.fates.in_flow.parcels, u64::from(parcels), "{}", c.fates.summary());
        let ends: Vec<[f64; 2]> = c.results(0.0, None, (5.0, 1.0)).tracks.iter().map(|t| t.points.last().map(|e| [f64::from(e[1]), f64::from(e[2])]).unwrap()).collect();
        assert_eq!(ends.len(), parcels as usize);
        let m = ends.len() as f64;
        let mean = [0, 1].map(|i| ends.iter().map(|e| e[i]).sum::<f64>() / m);
        ends.iter().map(|e| (e[0] - mean[0]).powi(2) + (e[1] - mean[1]).powi(2)).sum::<f64>() / (2.0 * (m - 1.0))
    };
    let tracer = spread(1e-6, 1000.0);
    let want = eddies * var_u * te * te;
    // 4000 samples: the variance is known to about ±2 % (one standard error)
    assert!((tracer / want - 1.0).abs() < 0.08, "tracers: {tracer} against {want}");
    let heavy = spread(200e-6, 2500.0);
    eprintln!(
        "lateral variance after {eddies} eddies: tracers {tracer:.4e} m² (random walk {want:.4e} m², {:+.1} %), 200 µm glass {heavy:.4e} m² ({:.2} of the tracers')",
        100.0 * (tracer / want - 1.0),
        heavy / tracer
    );
    assert!(heavy < 0.6 * tracer, "heavy: {heavy} against tracers' {tracer}");
}

/// `particles-channel-two-way`: two-way coupling gives the fluid the momentum the particles take
/// from it (Crowe, Sharma and Stock's particle source in cell). Grit released at rest into a
/// 3 m/s stream: the force on the fluid summed over the cells is minus the momentum flux the
/// particles gain in a steady tracking, and minus their momentum gain over a time step in a
/// transient one; one-way coupling leaves the fluid alone.
#[test]
fn two_way_coupling_returns_the_drag_to_the_flow() {
    let mesh = Arc::new(BlockMesh::new([10, 2, 2], [0.0; 3], [1.0, 0.2, 0.2]).shape(CellShape::Poly).build().unwrap());
    let f = flow(&mesh, |_| [3.0, 0.0, 0.0], [0.0; 3]);
    let vol = mesh.cell_volumes();
    let grit = |coupling| {
        let model = ParticleModel { coupling, dispersion: false, ..ParticleModel::default() };
        let inj = Injector { parcels: 10, mass_flow: 0.2, ..one("Grit", [0.01, 0.1, 0.1], [0.0; 3], 50e-6, 2500.0) };
        cloud(&mesh, model, vec![inj], |n| if n == "xmax" { ParticleBc::Escape } else { ParticleBc::ELASTIC })
    };
    // steady: Σ S V = −ṁ (v_out − v_in), N
    let mut c = grit(Coupling::TwoWay);
    c.track_steady(&f);
    let force: f64 = c.source.iter().zip(vol).map(|(s, v)| s[0] * v).sum();
    let tracks = c.results(0.0, None, (3.0, 1.0)).tracks;
    let v_out = tracks.iter().map(|t| f64::from(*t.speed.last().unwrap())).sum::<f64>() / tracks.len() as f64;
    assert!(v_out > 1.0);
    assert!((force + 0.2 * v_out).abs() < 1e-6 * 0.2 * v_out, "{force} N against {}", -0.2 * v_out);
    // transient: Σ S V dt = −Σ m Δv over a step, N·s
    let mut c = grit(Coupling::TwoWay);
    let dt = 0.01;
    c.release(&f, 0.0, Some(dt));
    c.advance(&f, dt);
    let before: Vec<(u64, f64)> = c.parcels.iter().map(|p| (p.id, p.v[0])).collect();
    c.advance(&f, dt);
    assert_eq!(c.parcels.len(), 10);
    let gained: f64 = c.parcels.iter().map(|p| p.mass * (p.v[0] - before.iter().find(|b| b.0 == p.id).unwrap().1)).sum();
    let given: f64 = c.source.iter().zip(vol).map(|(s, v)| s[0] * v * dt).sum();
    assert!(gained > 0.0);
    eprintln!("steady: force on the fluid {force:.6e} N, momentum flux gained {:.6e} N; step: impulse {given:.6e} N·s, gained {gained:.6e} N·s", 0.2 * v_out);
    assert!((given + gained).abs() < 1e-9 * gained, "{given} N·s against {}", -gained);
    // one-way: no force on the fluid
    let mut c = grit(Coupling::OneWay);
    c.track_steady(&f);
    assert!(c.source.iter().all(|s| *s == [0.0; 3]));
}
