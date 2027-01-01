// SPDX-License-Identifier: AGPL-3.0-or-later
//! Liquid films on walls through the case contract ([`fluidcraft_fv::film`]): a film fed at the
//! top of an inclined plate settles at the Nusselt thickness in a steady run, a film in a
//! transient run conserves its liquid, and runs without films are unchanged bit for bit.

mod golden;

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

/// A 2D box: inlet on the left, outlet on the right, walls below and above.
fn channel_mesh() -> PolyMesh {
    BlockMesh::new_2d(12, 6, [0.0, 0.0], [1.2, 0.3], 0.1)
        .side(0, "xmin", PatchKind::Patch)
        .side(1, "xmax", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Air through the channel at 1 m/s, with `extra` merged into the physics.
fn channel(time: &str, turbulence: &str, extra: Value) -> Setup {
    let mut physics = json!({"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": time, "turbulence": turbulence,
                             "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}});
    for (k, v) in extra.as_object().unwrap() {
        physics[k] = v.clone();
    }
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Channel", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["xmin"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outlet", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
                        {"name": "Floor", "surfaces": ["bottom"], "type": "wall"},
                        {"name": "Roof", "surfaces": ["top"], "type": "wall"}]}]
    }))
    .unwrap();
    s.resolve();
    s
}

/// FNV-1a over the bits of every cell and boundary field the solver shows.
fn fingerprint(s: &FvSolver) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    let f = s.fields();
    // the Courant number every run in time shows, and the wall shear stress in the wall cells
    // (for the skin friction coefficient), shown since these fingerprints were taken (#229), are
    // left out: the solver works them out from the same state
    for info in f.names(0).into_iter().filter(|i| i.name != "Courant number" && i.name != "Wall shear stress") {
        eat(&f.cell_values(0, &info.name).unwrap());
    }
    // (less what it shows on the faces for reports, which it works out from the same state)
    for info in f.boundary_names(0).into_iter().filter(|i| !golden::for_reports(&i.name)) {
        eat(&f.boundary_values(0, &info.name).unwrap());
    }
    h
}

fn run(setup: &Setup, steps: usize, dt: f64, outer: usize) -> FvSolver {
    let mut s = FvSolver::new(setup, "Channel", channel_mesh()).unwrap();
    for _ in 0..steps {
        step_coupled(&mut s, &mut [], dt, outer, 0.0).unwrap();
    }
    s
}

/// Steady laminar, transient laminar with heat, and steady k-ω SST, without a film.
fn fingerprints_without_films() -> [u64; 3] {
    let laminar = channel("steady", "laminar", json!({}));
    let heat = channel("transient", "laminar", json!({"energy": {"initial_temperature": 293.15}}));
    let sst = channel("steady", "k_omega_sst", json!({}));
    [fingerprint(&run(&laminar, 15, 1.0, 1)), fingerprint(&run(&heat, 3, 0.05, 6)), fingerprint(&run(&sst, 10, 1.0, 1))]
}

/// The fingerprints of these runs before liquid films went in (computed with the code of
/// fbc96cb on the reference machine's floating point, see `golden/mod.rs`), except the third, the
/// k-ω SST run: SST takes the cell mean of its ω sources next to walls since 2026-12-19, so it was
/// taken again then (it was 12253404262651516849).
/// All three were taken again on 2026-12-25 (they were 9379349742044341369, 5731753959551455263 and
/// 6385780551229614551). The second, in time, when the face fluxes took in what the iterations of a
/// step hold back, and kept what they have over the interpolated velocity for a time that goes by
/// the flow and not by the step: its small speeds across the channel moved by up to 1.4 %,
/// everything else by less than 10⁻⁴ of itself. In the other two every field is the same within
/// 2·10⁻¹³ of itself.
/// All three were taken again on 2027-01-01 (they were 2328808895728703257, 17798271206050020069
/// and 779702916449246029), when the pressure on a wall came to count what the fluid beside it
/// does, a steady run came to be held back by a time step of its own, and the turbulent stress got
/// its transposed half. The pressure moved by up to 4 %, the eddy viscosity of the k-ω SST run by
/// up to 2 % and the rest by less than 0.3 %. After sixty times as many steps the pressure is
/// within 5 % of what it was then, and the rest within 1 %.
const WITHOUT_FILMS: [u64; 3] = [17356756518073946939, 2957092385695953779, 11079034948578018177];

/// Runs without a liquid film give the same results as before, bit for bit.
#[test]
fn runs_without_films_are_unchanged_bit_for_bit() {
    let now = fingerprints_without_films();
    println!("fingerprints: {now:?}");
    golden::check("runs without films", now, WITHOUT_FILMS, fingerprints_without_films);
}

/// A closed 2D room with still air: a feeder wall on the left, a drain on the right, the floor
/// below, with `film` as the physics' liquid film and gravity `gravity`.
fn room(time: &str, gravity: [f64; 3], film: Value) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": time, "turbulence": "laminar",
                     "gravity": gravity, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "film": film}],
        "regions": [{"name": "Channel", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Feeder", "surfaces": ["xmin"], "type": "wall"},
                        {"name": "Drain", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
                        {"name": "Floor", "surfaces": ["bottom"], "type": "wall"},
                        {"name": "Roof", "surfaces": ["top"], "type": "wall"}]}]
    }))
    .unwrap();
    s.resolve();
    s
}

/// The film fed at the top of a floor tilted by 30° (gravity turned) settles at Nusselt's
/// thickness in a steady run through the case contract, and shows its fields on the floor.
#[test]
fn falling_film_through_the_case_contract() {
    let theta = 30f64.to_radians();
    let (q, width) = (1e-5, 0.1);
    let rho = fluidcraft_case::film::WATER_DENSITY;
    let film = json!({"walls": [{"boundary": "Floor"}], "feeds": [{"boundary": "Feeder", "mass_flow": rho * q * width}]});
    let setup = room("steady", [9.81 * theta.sin(), -9.81 * theta.cos(), 0.0], film);
    assert!(fluidcraft_case::film::issues(&setup).is_empty(), "{:?}", fluidcraft_case::film::issues(&setup));
    let mut s = run(&setup, 3, 1.0, 1);
    let link = s.film().expect("a film").clone();
    assert!(link.lock().settle());
    let h_n = (3.0 * 1e-3 * q / (rho * 9.81 * theta.sin())).cbrt();
    // Nusselt's velocities: q / h on average over the film, half as much again at its surface
    let film = link.lock();
    let (mean, surface) = (film.velocity(), film.surface_velocity());
    drop(film);
    assert_eq!((mean.len(), surface.len()), (12, 12));
    for (m, s) in mean.iter().zip(&surface) {
        assert!((m[0] / (q / h_n) - 1.0).abs() < 1e-5, "mean velocity {m:?} against {}", q / h_n);
        assert!((s[0] / (1.5 * q / h_n) - 1.0).abs() < 1e-5, "surface velocity {s:?} against {}", 1.5 * q / h_n);
        assert!(m[1].abs() < 1e-12 && s[1].abs() < 1e-12);
    }
    let f = s.fields();
    let names: Vec<String> = f.boundary_names(0).into_iter().map(|i| i.name).collect();
    for n in ["Film thickness", "Film velocity", "Film mass per area", "Film deposition rate"] {
        assert!(names.iter().any(|x| x == n), "{n} in {names:?}");
    }
    let h = f.boundary_values(0, "Film thickness").unwrap();
    let on: Vec<f64> = h.iter().copied().filter(|v| !v.is_nan()).collect();
    assert_eq!(on.len(), 12, "one value per floor face");
    for v in on {
        assert!((v / h_n - 1.0).abs() < 1e-5, "{v} against Nusselt {h_n}");
    }
    // and in the cells next to the floor, which scenes colour the walls with
    let cells: Vec<String> = f.names(0).into_iter().map(|i| i.name).collect();
    assert!(cells.iter().any(|x| x == "Film thickness"), "{cells:?}");
    let hc = f.cell_values(0, "Film thickness").unwrap();
    let on: Vec<f64> = hc.iter().copied().filter(|v| !v.is_nan()).collect();
    assert_eq!(on.len(), 12, "one value per cell on the floor");
    assert!(on.iter().all(|v| (v / h_n - 1.0).abs() < 1e-5));
    let u = f.cell_values(0, "Film velocity").unwrap();
    assert_eq!(u.len(), 3 * hc.len());
    // the run's notes: the film on the floor, what was fed and what left at the drain
    let lines = s.report_lines();
    assert!(lines.iter().any(|l| l.starts_with("liquid film on Floor")), "{lines:?}");
    assert!(lines.iter().any(|l| l.contains("left at the edges: Drain")), "{lines:?}");
    let r = link.lock().results(0.0);
    assert!((r.left_total() / r.fed - 1.0).abs() < 1e-5);
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
}

/// In time the film runs down the tilted floor with every step of the flow: its liquid is what
/// was fed in less what left, to round-off, and a restart continues it exactly.
#[test]
fn transient_film_conserves_its_liquid_and_restarts() {
    use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
    let theta = 10f64.to_radians();
    let film = json!({"walls": [{"boundary": "Floor", "initial_thickness": 2e-4}], "feeds": [{"boundary": "Feeder", "mass_flow": 1e-3}]});
    let setup = room("transient", [9.81 * theta.sin(), -9.81 * theta.cos(), 0.0], film);
    let mut s = run(&setup, 4, 0.05, 4);
    let link = s.film().unwrap().clone();
    {
        let f = link.lock();
        let b = &f.budget;
        assert!(b.fed > 0.0 && b.initial > 0.0);
        assert!((b.expected() - f.mass()).abs() <= 1e-12 * f.mass(), "{b:?} against {}", f.mass());
        assert!((f.time - 0.2).abs() < 1e-12);
    }
    let mut w = Writer::new();
    s.save(&mut w);
    let mut b = FvSolver::new(&setup, "Channel", channel_mesh()).unwrap();
    b.load(&mut Reader::new(w.finish()).unwrap()).unwrap();
    for x in [&mut s, &mut b] {
        step_coupled(x, &mut [], 0.05, 4, 0.0).unwrap();
    }
    let (ha, hb) = (s.film().unwrap().lock().thickness(), b.film().unwrap().lock().thickness());
    assert_eq!(ha, hb);
}

/// The gas's shear drives the film along the wall: with no gravity, the film's mean velocity is
/// the Couette film's τ h / (2μ) with the wall shear stress the flow shows, face by face (to a
/// part in a thousand: the gas's pressure falling along the channel pushes the film a little
/// too).
#[test]
fn gas_shear_drives_the_film() {
    let mut setup = channel("steady", "laminar", json!({"film": {"walls": [{"boundary": "Floor", "initial_thickness": 1e-4}]}}));
    setup.physics.0[0].gravity = None;
    let mut s = run(&setup, 20, 1.0, 1);
    let f = s.fields();
    let (h, u, tau) = (f.boundary_values(0, "Film thickness").unwrap(), f.boundary_values(0, "Film velocity").unwrap(), f.boundary_values(0, "Wall shear stress").unwrap());
    let mut faces = 0;
    for b in 0..h.len() {
        if h[b].is_nan() {
            continue;
        }
        faces += 1;
        assert!(tau[3 * b] > 0.0, "the air drags the film downstream");
        let couette = tau[3 * b] * h[b] / (2.0 * 1e-3);
        assert!((u[3 * b] / couette - 1.0).abs() < 1e-3, "face {b}: {} against {couette}", u[3 * b]);
        assert!(u[3 * b + 1].abs() < 1e-12 * couette.abs());
    }
    assert_eq!(faces, 12);
    // settled, the film is pushed off the floor at the outlet
    let link = s.film().unwrap().clone();
    link.lock().settle();
    let r = link.lock().results(0.0);
    assert!(r.left.iter().any(|(b, m)| b == "Outlet" && *m > 0.0), "{r:?}");
    let _ = s.report_lines();
    step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
}

/// A film fed at one edge of a level floor and driven by a shear that is given (0.5 Pa) settles at
/// the Couette film: h = (2 μ q / τ)^½, mean velocity τ h / (2 μ), surface velocity τ h / μ, on
/// every face, on 5 faces as on 80. The values are those of
/// `validation/film-shear-driven/reference.csv`.
#[test]
fn a_given_shear_settles_the_couette_film() {
    use fluidcraft_fv::film::{Beyond, FilmLiquid, FilmMesh, FilmRun};
    let (tau, q, width) = (0.5, 2e-6, 0.01);
    for n in [5, 20, 80] {
        let mesh = BlockMesh::new([n, 1, 1], [0.0; 3], [0.05, width, 0.01]).side(4, "floor", PatchKind::Wall).build().unwrap();
        let floor: Vec<Option<u16>> = mesh.patches().iter().map(|p| (p.name == "floor").then_some(0)).collect();
        let beyond: Vec<Beyond> = mesh.patches().iter().map(|p| if p.name == "xmin" { Beyond::Open(0) } else if p.name == "xmax" { Beyond::Open(1) } else { Beyond::Closed }).collect();
        let film = FilmMesh::new(&mesh, &floor, vec!["floor".into()], &beyond, vec!["feeder".into(), "end".into()]);
        let liquid = FilmLiquid::water();
        let rho = liquid.density;
        assert_eq!(liquid.viscosity, 1e-3);
        let mut run = FilmRun::new(film, liquid, [0.0; 3]);
        run.set_gas(&vec![[tau, 0.0, 0.0]; run.n_cells()], &vec![1e5; run.n_cells()]);
        assert!(run.add_feed(0, rho * q * width));
        assert!(run.settle(), "{:?}", run.notes);
        assert_eq!(run.n_cells(), n);
        for ((h, u), top) in run.thickness().iter().zip(run.velocity()).zip(run.surface_velocity()) {
            for (what, value, exact) in [("thickness", *h, 8.944272e-5), ("mean velocity", u[0], 2.236068e-2), ("surface velocity", top[0], 4.472136e-2)] {
                assert!((value / exact - 1.0).abs() < 1e-5, "{n} faces: {what} {value} against {exact}");
            }
        }
        let r = run.results(0.0);
        assert!((r.left_total() / r.fed - 1.0).abs() < 1e-5, "{:?}", r.left);
    }
}

/// A 2D channel over a backward-facing step, one cell (1 cm) thick, on cells of 1 cm: the plate
/// at y = 2 cm from the inlet (x = 0) to its sharp edge at x = 10 cm, the step's face below the
/// edge, the floor behind it at y = 0 to the outlet at x = 30 cm, the roof at y = 6 cm.
fn step_mesh() -> PolyMesh {
    use fluidcraft_mesh::block::hex_faces;
    use fluidcraft_mesh::build::{build, PatchSpec};
    let (nx, ny, d, depth) = (30, 6, 0.01, 0.01);
    let (edge, step) = (10, 2);
    let mut pts = vec![];
    for k in 0..2 {
        for j in 0..=ny {
            for i in 0..=nx {
                pts.push([i as f64 * d, j as f64 * d, k as f64 * depth]);
            }
        }
    }
    let pid = |i: usize, j: usize, k: usize| i + (nx + 1) * (j + (ny + 1) * k);
    let mut cells = vec![];
    for j in 0..ny {
        for i in 0..nx {
            if i < edge && j < step {
                continue;
            }
            let c = [pid(i, j, 0), pid(i + 1, j, 0), pid(i + 1, j + 1, 0), pid(i, j + 1, 0), pid(i, j, 1), pid(i + 1, j, 1), pid(i + 1, j + 1, 1), pid(i, j + 1, 1)];
            cells.push(hex_faces(&c));
        }
    }
    let specs = [
        PatchSpec::new("inlet", PatchKind::Patch),
        PatchSpec::new("outlet", PatchKind::Patch),
        PatchSpec::new("plate", PatchKind::Wall),
        PatchSpec::new("step", PatchKind::Wall),
        PatchSpec::new("floor", PatchKind::Wall),
        PatchSpec::new("top", PatchKind::Wall),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    let (x_edge, y_step, tol) = (edge as f64 * d, step as f64 * d, 1e-9);
    build(pts, &cells, &specs, |_, p| {
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| p.iter().all(f);
        if all(&|q| q[2].abs() < tol) || all(&|q| (q[2] - depth).abs() < tol) {
            6
        } else if all(&|q| q[0].abs() < tol) {
            0
        } else if all(&|q| (q[0] - nx as f64 * d).abs() < tol) {
            1
        } else if all(&|q| (q[1] - ny as f64 * d).abs() < tol) {
            5
        } else if all(&|q| (q[0] - x_edge).abs() < tol) {
            3
        } else if all(&|q| (q[1] - y_step).abs() < tol) {
            2
        } else {
            4
        }
    })
    .unwrap()
}

/// Friedrich et al. (2008) drove a film along a plate to a sharp edge with the gas over it and
/// measured how much of it separated there. FluidCraft has no separation: the film runs round
/// the edge onto the step's face and down it to the floor, and all of its liquid stays on the
/// walls or leaves at the film's open edges (the smoke test of `film-edge-separation`).
#[test]
fn a_film_runs_round_a_sharp_edge_without_separating() {
    let mut setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [5.0, 0.0, 0.0]},
                     "film": {"walls": [{"boundary": "Plate", "initial_thickness": 2e-4}, {"boundary": "Step"}, {"boundary": "Floor"}]}}],
        "regions": [{"name": "Channel", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["inlet"], "type": "inlet", "speed": 5.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Plate", "surfaces": ["plate"], "type": "wall"},
                        {"name": "Step", "surfaces": ["step"], "type": "wall"},
                        {"name": "Floor", "surfaces": ["floor"], "type": "wall"},
                        {"name": "Roof", "surfaces": ["top"], "type": "wall"}]}]
    }))
    .unwrap();
    setup.resolve();
    assert!(fluidcraft_case::film::issues(&setup).is_empty(), "{:?}", fluidcraft_case::film::issues(&setup));
    let mut s = FvSolver::new(&setup, "Channel", step_mesh()).unwrap();
    assert!(s.warnings().is_empty(), "{:?}", s.warnings());
    for _ in 0..10 {
        step_coupled(&mut s, &mut [], 0.05, 4, 0.0).unwrap();
    }
    let link = s.film().unwrap().clone();
    let f = link.lock();
    // the film reached the step's face over the edge, and ran down it
    let r = f.results(0.5);
    let wall = |name: &str| r.walls.iter().find(|w| w.boundary == name).unwrap();
    assert!(wall("Step").mass > 0.0, "{r:?}");
    assert!(wall("Plate").mass < r.initial, "{r:?}");
    // nothing separated: the liquid on the walls and what left at the open edges is what was there
    let b = &f.budget;
    assert!((b.expected() - f.mass()).abs() <= 1e-12 * b.initial, "{b:?} against {}", f.mass());
    assert!((r.mass() + r.left_total() - r.initial).abs() <= 1e-12 * r.initial, "{r:?}");
}
