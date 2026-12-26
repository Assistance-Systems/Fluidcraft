// SPDX-License-Identifier: AGPL-3.0-or-later
//! Thermal radiation through the case contract: a closed 2D cavity with a hot and a cold wall
//! and insulated top and bottom, run by `FvSolver` from a setup with radiation on (P-1,
//! discrete ordinates, surface-to-surface). The heat the hot wall gives (conducted and radiated)
//! leaves through the cold wall, the insulated walls settle where they radiate what they
//! conduct, the fields reach the scenes, and a checkpoint restart is exact. Small meshes: these
//! are smoke tests; the validation cases (validation/fv-radiation-*) hold the references, and
//! run the slab, cube and cavity tests here. With gravity on, the cavity is the benchmark of Wang,
//! Xin & Le Quéré (2006).

use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::radiation::{Radiation, RadiationModel, SurfaceRadiation};
use fluidcraft_case::setup::{Energy, Setup, SetupEdit, ThermalBc};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::radiation as rad;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// A 0.1 m square cavity, `n` × `n` cells.
fn mesh(n: usize) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(n, n, [0.0, 0.0], [0.1, 0.1], 0.01)
        .side(0, "hot", PatchKind::Wall)
        .side(1, "cold", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// The cavity's setup: a still gas (no gravity) conducting 0.05 W/(m·K), hot wall 600 K,
/// cold wall 300 K, insulated top and bottom, with `radiation`.
fn setup(time: &str, radiation: Radiation) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Hot gas", "density": 0.6, "viscosity": 3e-5,
                       "thermal": {"specific_heat": 1050.0, "conductivity": 0.05, "expansion": 0.002}}],
        "physics": [{"name": "Gas", "phases": {"type": "single", "material": "Hot gas"}, "time": time,
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Cavity", "physics": "Gas",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Hot wall", "surfaces": ["hot"], "type": "wall"},
                        {"name": "Cold wall", "surfaces": ["cold"], "type": "wall"},
                        {"name": "Insulated walls", "surfaces": ["bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap();
    s.apply(SetupEdit::SetEnergy { physics: "Gas".into(), energy: Some(Energy::at(450.0)) }).unwrap();
    for (name, t) in [("Hot wall", 600.0), ("Cold wall", 300.0)] {
        s.apply(SetupEdit::SetBoundaryThermal { region: "Cavity".into(), name: name.into(), thermal: Some(ThermalBc::Temperature { value: t }) }).unwrap();
    }
    s.apply(SetupEdit::SetBoundaryRadiation { region: "Cavity".into(), name: "Insulated walls".into(), radiation: Some(SurfaceRadiation::wall(0.6)) }).unwrap();
    s.apply(SetupEdit::SetRadiation { physics: "Gas".into(), radiation: Some(radiation) }).unwrap();
    let issues: Vec<_> = s.issues().into_iter().filter(|i| i.rule.starts_with("radiation") || i.rule.starts_with("boundary.radiation")).collect();
    assert!(issues.is_empty(), "{issues:?}");
    s
}

/// Total heat into the fluid through `patch` (W per metre of depth... of the 0.01 m slice).
fn wall_power(s: &FvSolver, field: &str, patch: &str) -> f64 {
    let q = s.fields().boundary_values(0, field).unwrap();
    let m = &s.flow.m;
    let ni = m.n_internal();
    let sf = m.mesh.face_areas();
    m.mesh.patch(patch).unwrap().faces().map(|f| q[f - ni] * fluidcraft_mesh::geom::norm(sf[f])).sum()
}

fn models() -> Vec<(&'static str, Radiation)> {
    vec![("P-1", Radiation::p1(5.0)), ("S4", Radiation::discrete_ordinates(4, 2.0)), ("surface-to-surface", Radiation::new(RadiationModel::SurfaceToSurface))]
}

#[test]
fn the_hot_walls_heat_leaves_through_the_cold_wall() {
    for (name, rad) in models() {
        let mut s = FvSolver::new(&setup("steady", rad.clone()), "Cavity", mesh(12)).unwrap();
        for _ in 0..400 {
            step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
        }
        let hot = wall_power(&s, "Wall heat flux", "hot");
        let cold = wall_power(&s, "Wall heat flux", "cold");
        let insulated = wall_power(&s, "Wall heat flux", "bottom") + wall_power(&s, "Wall heat flux", "top");
        let radiated = wall_power(&s, "Radiative heat flux", "hot");
        println!("{name}: hot wall {hot:.4} W ({radiated:.4} W radiated), cold wall {cold:.4} W, insulated {insulated:.2e} W");
        assert!(hot > 0.0 && radiated > 0.0 && radiated < hot, "{name}");
        assert!((cold / hot + 1.0).abs() < 0.01, "{name}: heat balance {hot} {cold}");
        assert!(insulated.abs() < 1e-6 * hot, "{name}: the insulated walls let {insulated} W through");
        // the insulated walls settle between the two temperatures
        let tw = s.fields().boundary_values(0, "Wall temperature").unwrap();
        let ni = s.flow.m.n_internal();
        for f in s.flow.m.mesh.patch("top").unwrap().faces() {
            assert!(tw[f - ni] > 300.0 && tw[f - ni] < 600.0, "{name}: {}", tw[f - ni]);
        }
        let cells: Vec<String> = s.fields().names(0).into_iter().map(|i| i.name).collect();
        assert_eq!(cells.contains(&"Incident radiation".to_string()), rad.model != RadiationModel::SurfaceToSurface, "{name}: {cells:?}");
    }
}

#[test]
fn radiation_adds_to_the_heat_a_wall_gives() {
    // the same cavity without radiation conducts less from the hot wall
    let rad = Radiation::discrete_ordinates(4, 2.0);
    let mut with = FvSolver::new(&setup("steady", rad), "Cavity", mesh(8)).unwrap();
    let mut plain = setup("steady", Radiation::discrete_ordinates(4, 2.0));
    plain.apply(SetupEdit::SetRadiation { physics: "Gas".into(), radiation: None }).unwrap();
    let mut without = FvSolver::new(&plain, "Cavity", mesh(8)).unwrap();
    for _ in 0..300 {
        step_coupled(&mut with, &mut [], 1.0, 1, 0.0).unwrap();
        step_coupled(&mut without, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let (a, b) = (wall_power(&with, "Wall heat flux", "hot"), wall_power(&without, "Wall heat flux", "hot"));
    println!("hot wall with radiation {a:.4} W, without {b:.4} W");
    assert!(a > 1.5 * b, "{a} {b}");
    assert!(without.fields().boundary_values(0, "Radiative heat flux").is_none());
}

/// Air that rises along a hot wall and sinks along a cold one while the walls also radiate to one
/// another, the insulated top and bottom with them: the benchmark of Wang, Xin & Le Quéré (2006),
/// C. R. Mécanique 334, 48–57, at Rayleigh number `ra` with walls of `emissivity`, on `n` × `n` cells
/// clustered towards the walls. Returns the hot wall's mean Nusselt numbers: what the air carries off,
/// what the wall radiates, and both.
fn air_between_radiating_walls(ra: f64, emissivity: f64, n: usize) -> [f64; 3] {
    // their cavities: 10 K about 293.5 K, 0.025 W/(m K), Pr = 0.71
    let side = [(1e4, 0.021), (1e5, 0.045), (1e6, 0.097)].into_iter().find(|s| s.0 == ra).unwrap().1;
    let (t0, dt, lambda, density, cp) = (293.5, 10.0, 0.025, 1.2, 1005.0);
    let diffusivity = lambda / (density * cp);
    let nu = 0.71 * diffusivity;
    let gravity = ra * nu * diffusivity / (dt / t0 * f64::powi(side, 3));
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air of the benchmark", "density": density, "viscosity": density * nu,
                       "thermal": {"specific_heat": cp, "conductivity": lambda, "expansion": 1.0 / t0}}],
        "physics": [{"name": "Gas", "phases": {"type": "single", "material": "Air of the benchmark"}, "time": "steady",
                     "turbulence": "laminar", "gravity": [0.0, -gravity, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "energy": {"initial_temperature": t0, "buoyancy": true}}],
        "regions": [{"name": "Cavity", "physics": "Gas",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Hot wall", "surfaces": ["hot"], "type": "wall"},
                        {"name": "Cold wall", "surfaces": ["cold"], "type": "wall"},
                        {"name": "Insulated walls", "surfaces": ["bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap();
    for (name, t) in [("Hot wall", t0 + 0.5 * dt), ("Cold wall", t0 - 0.5 * dt)] {
        s.apply(SetupEdit::SetBoundaryThermal { region: "Cavity".into(), name: name.into(), thermal: Some(ThermalBc::Temperature { value: t }) }).unwrap();
    }
    if emissivity > 0.0 {
        for name in ["Hot wall", "Cold wall", "Insulated walls"] {
            s.apply(SetupEdit::SetBoundaryRadiation { region: "Cavity".into(), name: name.into(), radiation: Some(SurfaceRadiation::wall(emissivity)) }).unwrap();
        }
        s.apply(SetupEdit::SetRadiation { physics: "Gas".into(), radiation: Some(Radiation::new(RadiationModel::SurfaceToSurface)) }).unwrap();
    }
    let mut mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
        .side(0, "hot", PatchKind::Wall)
        .side(1, "cold", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let towards_the_walls = |x: f64| 0.5 * side * (1.0 + (1.2 * (2.0 * x - 1.0)).tanh() / f64::tanh(1.2));
    let points = mesh.points().iter().map(|p| [towards_the_walls(p[0]), towards_the_walls(p[1]), side * p[2]]).collect();
    mesh.set_points(points);
    let mut s = FvSolver::new(&s, "Cavity", mesh).unwrap();
    // over the hot wall's area: a tenth of its height deep
    let nusselt = |s: &FvSolver, field: &str, patch: &str| wall_power(s, field, patch) * side / (lambda * dt * side * 0.1 * side);
    let mut before = 0.0;
    for iteration in 1..=8000 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
        if iteration % 100 == 0 {
            let now = nusselt(&s, "Wall heat flux", "hot");
            if (now / before - 1.0).abs() < 1e-5 {
                let radiated = if emissivity > 0.0 { nusselt(&s, "Radiative heat flux", "hot") } else { 0.0 };
                let cold = nusselt(&s, "Wall heat flux", "cold");
                assert!((cold / now + 1.0).abs() < 1e-3, "Ra {ra:e}: {now} in, {cold} out");
                return [now - radiated, radiated, now];
            }
            before = now;
        }
    }
    panic!("Ra {ra:e}, emissivity {emissivity}, {n} cells: the heat does not settle ({before})");
}

/// The hot wall's mean Nusselt numbers at Rayleigh number `ra` on `n` × `n` cells lie within `share` of
/// those of the benchmark's Table 1 (the case's reference.csv), at each of its three emissivities.
fn meets_the_benchmark(ra: &str, n: usize, share: f64) {
    let table = include_str!("../../validation/fv-radiation-cavity/reference.csv");
    for emissivity in ["0", "0.2", "0.8"] {
        let got = air_between_radiating_walls(ra.parse().unwrap(), emissivity.parse().unwrap(), n);
        let mut line = format!("Ra {ra}, emissivity {emissivity}, {n} x {n} cells:");
        for (metric, got) in ["hot_nu_c", "hot_nu_r", "hot_nu_t"].into_iter().zip(got) {
            // (without radiation the table has the one number)
            let row = format!("ra{ra}_eps{emissivity},{metric},");
            let Some(rest) = table.lines().find_map(|l| l.strip_prefix(&row)) else { continue };
            let want: f64 = rest.split(',').next().unwrap().parse().unwrap();
            let off = got / want - 1.0;
            line += &format!(" {metric} {got:.3} ({:+.2} %)", 100.0 * off);
            assert!(off.abs() < share, "{line} is more than {} % from the benchmark's {want}", 100.0 * share);
        }
        eprintln!("{line}");
    }
}

#[test]
fn air_between_radiating_walls_carries_the_heat_of_the_benchmark() {
    meets_the_benchmark("1e4", 32, 0.005);
    meets_the_benchmark("1e5", 32, 0.005);
}

/// The whole table, and at Ra = 10⁶ a third mesh.
#[test]
#[ignore = "several minutes; the case's standard tier runs it"]
fn air_between_radiating_walls_carries_the_heat_of_the_benchmark_on_finer_cells() {
    meets_the_benchmark("1e4", 64, 0.005);
    meets_the_benchmark("1e5", 64, 0.005);
    meets_the_benchmark("1e6", 32, 0.02);
    meets_the_benchmark("1e6", 64, 0.005);
    meets_the_benchmark("1e6", 96, 0.005);
}

#[test]
fn transient_restart_with_radiation_is_exact() {
    let make = || FvSolver::new(&setup("transient", Radiation::discrete_ordinates(4, 2.0)), "Cavity", mesh(6)).unwrap();
    let mut a = make();
    for _ in 0..3 {
        step_coupled(&mut a, &mut [], 0.5, 5, 0.0).unwrap();
    }
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    step_coupled(&mut a, &mut [], 0.5, 5, 0.0).unwrap();
    let mut b = make();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    step_coupled(&mut b, &mut [], 0.5, 5, 0.0).unwrap();
    let (ta, tb) = (a.flow.scalar("T").unwrap(), b.flow.scalar("T").unwrap());
    let diff = ta.cells.iter().zip(&tb.cells).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    assert!(diff < 1e-10, "the restart continues exactly: {diff}");
    let (ga, gb) = (&a.flow.radiation.as_ref().unwrap().radiation.g, &b.flow.radiation.as_ref().unwrap().radiation.g);
    assert!(ga.iter().zip(gb).all(|(x, y)| (x - y).abs() <= 1e-9 * x.abs()));
}

#[test]
fn radiation_settings_are_checked() {
    let mut s = setup("steady", Radiation::discrete_ordinates(4, 2.0));
    // radiation needs heat
    let mut cold = s.clone();
    cold.apply(SetupEdit::SetEnergy { physics: "Gas".into(), energy: None }).unwrap();
    let e = cold.apply(SetupEdit::SetRadiation { physics: "Gas".into(), radiation: Some(Radiation::p1(1.0)) }).unwrap_err();
    assert!(e.contains("energy.set"), "{e}");
    assert!(cold.issues().iter().any(|i| i.rule == "boundary.radiation_unused"));
    // numbers out of range are refused
    assert!(s.apply(SetupEdit::SetRadiation { physics: "Gas".into(), radiation: Some(Radiation::p1(0.0)) }).is_err());
    assert!(s.apply(SetupEdit::SetRadiation { physics: "Gas".into(), radiation: Some(Radiation::discrete_ordinates(5, 1.0)) }).is_err());
    let bad = SurfaceRadiation::wall(1.5);
    assert!(s.apply(SetupEdit::SetBoundaryRadiation { region: "Cavity".into(), name: "Hot wall".into(), radiation: Some(bad) }).is_err());
    // surface-to-surface leaves the absorption out, and says so
    let mut s2s = Radiation::new(RadiationModel::SurfaceToSurface);
    s2s.absorption = 1.0;
    s.apply(SetupEdit::SetRadiation { physics: "Gas".into(), radiation: Some(s2s) }).unwrap();
    let i = s.issues().into_iter().find(|i| i.rule == "radiation.s2s_participating").unwrap();
    assert!(i.fix.is_some());
    // a radiation temperature on a wall is misplaced
    let warm = SurfaceRadiation { emissivity: None, temperature: Some(500.0) };
    s.apply(SetupEdit::SetBoundaryRadiation { region: "Cavity".into(), name: "Hot wall".into(), radiation: Some(warm) }).unwrap();
    assert!(s.issues().iter().any(|i| i.rule == "boundary.radiation_kind"));
    // old case files without radiation still read, and a round trip keeps it
    let text = serde_json::to_string(&s).unwrap();
    let back: Setup = serde_json::from_str(&text).unwrap();
    assert_eq!(back, s);
    let e = Energy::at(300.0);
    assert!(serde_json::to_value(&e).unwrap().get("radiation").is_none());
}

/// E_3(τ) = ∫₀¹ μ e^{−τ/μ} dμ (Simpson's rule).
fn e3(tau: f64) -> f64 {
    let n = 20_000;
    let h = 1.0 / n as f64;
    let f = |mu: f64| if mu <= 0.0 { 0.0 } else { mu * (-tau / mu).exp() };
    let s: f64 = (1..n).map(|k| f(k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 }).sum();
    (s + f(0.0) + f(1.0)) * h / 3.0
}

/// The radiation surfaces of mesh `m` by patch name.
fn surfaces(m: &fluidcraft_fv::FvMesh, of: impl Fn(&str) -> rad::Surface) -> Vec<rad::Surface> {
    m.mesh.patches().iter().map(|p| if p.kind == PatchKind::Empty { rad::Surface::Empty } else { of(&p.name) }).collect()
}

/// Mean net radiative flux into the fluid through patch `name`, W/m².
fn mean_flux(m: &fluidcraft_fv::FvMesh, r: &rad::Radiation, name: &str) -> f64 {
    let ni = m.n_internal();
    let sf = m.mesh.face_areas();
    let (q, a) = m.mesh.patch(name).unwrap().faces().fold((0.0, 0.0), |(q, a), f| {
        let af = fluidcraft_mesh::geom::norm(sf[f]);
        (q + r.q[f - ni] * af, a + af)
    });
    q / a
}

/// validation/fv-radiation-slab, quick tier: an isothermal gray gas between cold black walls
/// against the exact wall flux σ T⁴ (1 − 2 E_3(τ)) (Modest, *Radiative Heat Transfer*, the
/// isothermal gray slab), and the radiative equilibrium of a slab between a hot and a cold
/// wall, the same at both (its size: the test below).
#[test]
fn gray_slab_against_the_exact_solution() {
    let n = 40;
    let m = fluidcraft_fv::FvMesh::new(
        BlockMesh::new_2d(n, 1, [0.0, 0.0], [1.0, 0.1], 0.1)
            .side(0, "xmin", PatchKind::Wall)
            .side(1, "xmax", PatchKind::Wall)
            .side(2, "sides", PatchKind::Symmetry)
            .side(3, "sides", PatchKind::Symmetry)
            .build()
            .unwrap(),
    );
    let surf = surfaces(&m, |p| if p == "sides" { rad::Surface::Symmetry } else { rad::Surface::Wall { emissivity: 1.0 } });
    let nb = m.mesh.n_faces() - m.n_internal();
    let tg: f64 = 1000.0;
    let eb = rad::SIGMA * tg.powi(4);
    for tau in [0.1, 1.0, 2.0] {
        let exact = 1.0 - 2.0 * e3(tau);
        for order in [4, 8] {
            let mut r = rad::Radiation::new(&m, rad::Model::DiscreteOrdinates { order }, rad::Medium::absorbing(tau), surf.clone(), tg).unwrap();
            r.solve(&m, &vec![tg; m.n_cells()], &vec![0.0; nb]);
            let q = -mean_flux(&m, &r, "xmax") / eb;
            println!("slab τ = {tau}: S{order} q/σT⁴ = {q:.4}, exact {exact:.4} ({:+.2} %)", 100.0 * (q / exact - 1.0));
            if order == 8 {
                assert!((q / exact - 1.0).abs() < 0.03, "S8 at τ = {tau}: {q} against {exact}");
            }
        }
    }
    // radiative equilibrium (no conduction): the gas takes the temperature at which it emits
    // what it absorbs, 4 σ T⁴ = G; the flux is the same through the whole slab
    let (t1, t2) = (1000.0f64, 500.0f64);
    let ni = m.n_internal();
    let fc = m.mesh.face_centres();
    let tw: Vec<f64> = (0..nb).map(|b| if fc[b + ni][0] < 0.5 { t1 } else { t2 }).collect();
    let mut r = rad::Radiation::new(&m, rad::Model::DiscreteOrdinates { order: 8 }, rad::Medium::absorbing(1.0), surf, 800.0).unwrap();
    let mut t = vec![800.0; m.n_cells()];
    for _ in 0..400 {
        r.solve(&m, &t, &tw);
        t = r.g.iter().map(|g| (g / (4.0 * rad::SIGMA)).powf(0.25)).collect();
    }
    let psi = mean_flux(&m, &r, "xmin") / (rad::SIGMA * (t1.powi(4) - t2.powi(4)));
    let psi_out = -mean_flux(&m, &r, "xmax") / (rad::SIGMA * (t1.powi(4) - t2.powi(4)));
    println!("radiative equilibrium at τ = 1: Ψ = q/σ(T₁⁴ − T₂⁴) = {psi:.4} (hot wall), {psi_out:.4} (cold wall)");
    assert!((psi / psi_out - 1.0).abs() < 1e-3, "the flux is the same through the slab: {psi} {psi_out}");
    assert!(psi > 0.4 && psi < 0.7, "{psi}");
}

/// The exact flux Ψ(τ) = q / σ(T₁⁴ − T₂⁴) through a gray gas in radiative equilibrium between two
/// black walls, from the equation of transfer: Φ(t) = ½ [E₂(t) + ∫₀^τ Φ(t′) E₁(|t − t′|) dt′] is
/// solved for a Φ that is constant in each of `n` layers, thinner towards the walls, and
/// Ψ = 1 − 2 ∫₀^τ Φ E₂ dt. The integrals over the layers are differences of E₃, so nothing else is
/// approximate, and the error falls with n².
fn equilibrium_flux(tau: f64, n: usize) -> f64 {
    let edge: Vec<f64> = (0..=n).map(|i| 0.5 * tau * (1.0 - (std::f64::consts::PI * i as f64 / n as f64).cos())).collect();
    let far: Vec<Vec<f64>> = edge.iter().map(|a| edge.iter().map(|b| e3((a - b).abs())).collect()).collect();
    let e2: Vec<f64> = (0..n).map(|i| far[0][i] - far[0][i + 1]).collect();
    // rows: d Φ − ½ ∬ E₁ Φ = ½ ∫ E₂, with the right side as the last column
    let mut a: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            let d = edge[i + 1] - edge[i];
            let seen = |j: usize| if i == j { 2.0 * (d - 0.5 + far[i][i + 1]) } else { (far[i][j] + far[i + 1][j + 1] - far[i][j + 1] - far[i + 1][j]).abs() };
            (0..n).map(|j| if i == j { d } else { 0.0 } - 0.5 * seen(j)).chain([0.5 * e2[i]]).collect()
        })
        .collect();
    // the matrix is diagonally dominant: Gauss–Jordan without pivoting
    for k in 0..n {
        let row: Vec<f64> = a[k].iter().map(|v| v / a[k][k]).collect();
        for (i, r) in a.iter_mut().enumerate() {
            let f = r[k];
            r.iter_mut().zip(&row).for_each(|(v, p)| *v = if i == k { *p } else { *v - f * p });
        }
    }
    1.0 - 2.0 * a.iter().zip(&e2).map(|(r, e)| r[n] * e).sum::<f64>()
}

/// A gray gas that neither conducts nor flows between two black walls: it takes the temperature at
/// which it gives off what it takes up, and passes Ψ(τ) on (Heaslet & Warming 1965). The exact
/// values are those of `validation/fv-radiation-slab/reference.csv`. S8 comes to them as the cells
/// get finer, at the first order of the step scheme.
#[test]
fn a_slab_in_radiative_equilibrium_passes_the_exact_flux() {
    let (t1, t2) = (1000.0f64, 500.0f64);
    let e = rad::SIGMA * (t1.powi(4) - t2.powi(4));
    let flux = |tau: f64, n: usize| {
        let m = fluidcraft_fv::FvMesh::new(
            BlockMesh::new_2d(n, 1, [0.0, 0.0], [1.0, 0.1], 0.1)
                .side(0, "xmin", PatchKind::Wall)
                .side(1, "xmax", PatchKind::Wall)
                .side(2, "sides", PatchKind::Symmetry)
                .side(3, "sides", PatchKind::Symmetry)
                .build()
                .unwrap(),
        );
        let surf = surfaces(&m, |p| if p == "sides" { rad::Surface::Symmetry } else { rad::Surface::Wall { emissivity: 1.0 } });
        let (ni, nb) = (m.n_internal(), m.mesh.n_faces() - m.n_internal());
        let fc = m.mesh.face_centres();
        let tw: Vec<f64> = (0..nb).map(|b| if fc[b + ni][0] < 0.5 { t1 } else { t2 }).collect();
        let mut r = rad::Radiation::new(&m, rad::Model::DiscreteOrdinates { order: 8 }, rad::Medium::absorbing(tau), surf, 800.0).unwrap();
        let mut t = vec![800.0; m.n_cells()];
        let settled = (0..4000).any(|_| {
            r.solve(&m, &t, &tw);
            let new: Vec<f64> = r.g.iter().map(|g| (g / (4.0 * rad::SIGMA)).powf(0.25)).collect();
            let moved = new.iter().zip(&t).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            t = new;
            moved < 1e-7
        });
        assert!(settled, "τ = {tau}: the temperature does not settle");
        let (hot, cold) = (mean_flux(&m, &r, "xmin") / e, -mean_flux(&m, &r, "xmax") / e);
        assert!((hot / cold - 1.0).abs() < 1e-4, "τ = {tau}: {hot} leaves the hot wall, {cold} reaches the cold one");
        hot
    };
    for (tau, exact) in [(0.1, 0.915703), (0.5, 0.704169), (1.0, 0.553406), (2.0, 0.390060), (5.0, 0.207658)] {
        let (coarse, fine) = (equilibrium_flux(tau, 20), equilibrium_flux(tau, 40));
        let solved = fine + (fine - coarse) / 3.0;
        assert!((solved / exact - 1.0).abs() < 5e-4, "τ = {tau}: Ψ = {solved} from the equation of transfer, {exact} in reference.csv");
        let off: Vec<f64> = [40, 80, 160, 320].iter().map(|&n| flux(tau, n) / exact - 1.0).collect();
        println!("equilibrium, τ = {tau}: exact Ψ = {exact:.4}; S8 on 40, 80, 160 and 320 cells is off by {}", off.iter().map(|e| format!("{:+.2} %", 100.0 * e)).collect::<Vec<_>>().join(", "));
        assert!(off[3].abs() < 0.012, "τ = {tau}: {off:?}");
        // halving the cells halves what is left of the way to S8's own answer
        let ratio = (off[1] - off[2]) / (off[2] - off[3]);
        assert!((ratio - 2.0).abs() < 0.2, "τ = {tau}: {off:?}");
    }
}

/// validation/fv-radiation-cube, quick tier: a cube of hot gray gas (κ L = 1) in cold black
/// walls (Fiveland 1984; Kim & Huh 2000 set the benchmark). The six walls take the same heat,
/// all the gas emits net reaches them, and the flux at a wall's centre stays below the
/// isothermal slab's, which sees more gas.
#[test]
fn cubic_enclosure_of_hot_gas() {
    let n = 7;
    let m = fluidcraft_fv::FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3]).build().unwrap());
    let nb = m.mesh.n_faces() - m.n_internal();
    let tg: f64 = 1000.0;
    let eb = rad::SIGMA * tg.powi(4);
    let slab = 1.0 - 2.0 * e3(1.0);
    let names: Vec<String> = m.mesh.patches().iter().map(|p| p.name.clone()).collect();
    for model in [rad::Model::P1, rad::Model::DiscreteOrdinates { order: 4 }, rad::Model::DiscreteOrdinates { order: 8 }] {
        let surf = surfaces(&m, |_| rad::Surface::Wall { emissivity: 1.0 });
        let mut r = rad::Radiation::new(&m, model, rad::Medium::absorbing(1.0), surf, tg).unwrap();
        let t = vec![tg; m.n_cells()];
        r.solve(&m, &t, &vec![0.0; nb]);
        let walls: Vec<f64> = names.iter().map(|p| -mean_flux(&m, &r, p) / eb).collect();
        // the face at the centre of each wall
        let ni = m.n_internal();
        let fc = m.mesh.face_centres();
        let centre = |f: usize| fc[f].iter().filter(|x| (**x - 0.5).abs() < 1e-9).count() == 2;
        let mid: Vec<f64> = (0..nb).filter(|&b| centre(b + ni)).map(|b| -r.q[b] / eb).collect();
        println!("cube, {model:?}: mean wall flux {:.4} σT⁴, at the wall centres {:.4} σT⁴ (slab {slab:.4})", walls[0], mid[0]);
        let spread = walls.iter().chain(&mid).fold(0.0f64, |a, w| a.max((w / walls[0] - 1.0).abs()).max(0.0));
        assert_eq!(mid.len(), 6, "{model:?}");
        assert!(walls.iter().all(|w| (w / walls[0] - 1.0).abs() < 1e-9), "{model:?}: the walls differ: {walls:?}");
        assert!(mid.iter().all(|w| (w / mid[0] - 1.0).abs() < 1e-9), "{model:?}: the wall centres differ: {mid:?} ({spread})");
        let into_walls: f64 = walls.iter().sum::<f64>() * eb;
        let vol = m.mesh.cell_volumes();
        let emitted: f64 = r.heat_source(&t).iter().zip(vol).map(|(s, v)| -s * v).sum();
        assert!((into_walls / emitted - 1.0).abs() < 1e-5, "{model:?}: walls {into_walls} W, gas {emitted} W");
        assert!(mid[0] > 0.4 && mid[0] < slab, "{model:?}: {} at the centre", mid[0]);
    }
}
