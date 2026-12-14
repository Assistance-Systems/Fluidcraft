// SPDX-License-Identifier: AGPL-3.0-or-later
//! Temperature-dependent properties in the pressure-based solver, end to end through the case
//! contract (Material.laws, species.transport):
//!
//! * a laminar water channel between a cold and a hot wall, fully developed, against the
//!   semi-analytic solution with μ(T(y)): τ(y) = τ₀ + G y, u = ∫ τ/μ dy, no slip on both walls
//!   and the inflow's flow rate;
//! * the Sieder–Tate trend: heating a liquid lowers its wall friction below the friction at its
//!   bulk viscosity, heating a gas raises it (Sieder & Tate 1936; Kays & Crawford, *Convective
//!   Heat and Mass Transfer*, laminar property-ratio corrections f/f_cp = (μ_w/μ_b)^m);
//! * the energy balance with a specific heat that follows the temperature: the heat put in at
//!   the wall is what the flow carries out as enthalpy, ṁ (h(T_out) − h(T_in)), not ṁ c_p,ref ΔT;
//! * mixture-averaged transport of hydrogen in air: its diffusivity by Chapman–Enskog.

use fluidcraft_case::properties::Fluid;
use fluidcraft_case::property_law::PropertyLaw;
use fluidcraft_case::setup::{material, Material, Setup, SetupEdit};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

fn mesh(nx: usize, ny: usize, size: [f64; 2]) -> PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], size, 0.1)
        .side(0, "xmin", PatchKind::Patch)
        .side(1, "xmax", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// A steady laminar channel of `mat` with an inflow of `speed` at `t_in`, the bottom and top
/// walls at the given temperatures (None: a heat flux of `flux` W/m² on the bottom, the top
/// adiabatic).
#[allow(clippy::too_many_arguments)]
fn channel(mat: Material, speed: f64, t_in: f64, walls: Option<(f64, f64)>, flux: f64, size: [f64; 2], cells: (usize, usize), iterations: usize) -> FvSolver {
    let physics = json!({"name": "Fluid", "phases": {"type": "single", "material": mat.name}, "time": "steady", "turbulence": "laminar",
                         "initial": {"type": "uniform", "velocity": [speed, 0.0, 0.0]}, "energy": {"initial_temperature": t_in}});
    let wall = |name: &str, side: &str, thermal: Value| json!({"name": name, "surfaces": [side], "type": "wall", "thermal": thermal});
    let (bottom, top) = match walls {
        Some((b, t)) => (json!({"type": "temperature", "value": b}), json!({"type": "temperature", "value": t})),
        None => (json!({"type": "heat_flux", "value": flux}), json!({"type": "heat_flux", "value": 0.0})),
    };
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": speed, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": t_in}},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        wall("Bottom", "bottom", bottom),
        wall("Top", "top", top)]);
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Box", "physics": "Fluid", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0}, "boundaries": boundaries}]
    }))
    .unwrap();
    s.apply(SetupEdit::AddMaterial { material: mat }).unwrap();
    s.resolve();
    let mut solver = FvSolver::new(&s, "Box", mesh(cells.0, cells.1, size)).unwrap();
    for _ in 0..iterations {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap();
    }
    solver
}

/// Water with the IAPWS 2008 viscosity (Material.laws), or as it is.
fn water(viscosity_law: bool) -> Material {
    let mut w = material("Water").unwrap();
    if viscosity_law {
        w.laws.viscosity = Some(PropertyLaw::Reference { fluid: Fluid::Water });
    }
    w
}

/// The wall shear stress magnitude over ρ_ref (m²/s²) on the face of `patch` nearest `x`.
fn shear_at(s: &FvSolver, patch: &str, x: f64) -> f64 {
    let m = &s.flow.m;
    let c = m.mesh.face_centres();
    let faces: Vec<usize> = m.mesh.patch(patch).unwrap().faces().collect();
    let f = *faces.iter().min_by(|a, b| (c[**a][0] - x).abs().total_cmp(&(c[**b][0] - x).abs())).unwrap();
    let t = s.flow.wall_shear().into_iter().find(|(g, _)| *g == f).unwrap().1;
    (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt()
}

/// The cell column nearest `x`: (y, T, u) bottom to top.
fn column(s: &FvSolver, x: f64) -> Vec<(f64, f64, f64)> {
    let m = &s.flow.m;
    let cc = m.mesh.cell_centres();
    let t = s.flow.scalar_index("T").unwrap();
    let xs = (0..cc.len()).map(|c| cc[c][0]).min_by(|a, b| (a - x).abs().total_cmp(&(b - x).abs())).unwrap();
    let mut v: Vec<(f64, f64, f64)> = (0..cc.len()).filter(|&c| (cc[c][0] - xs).abs() < 1e-9).map(|c| (cc[c][1], s.flow.scalars[t].field.cells[c], s.flow.u[0].cells[c])).collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    v
}

/// The fully developed laminar flow between walls y = 0 and y = h with viscosity μ(y) and flow
/// rate q per unit depth: τ = τ₀ + G y, u(y) = ∫₀^y τ/μ, u(h) = 0, ∫ u = q. Returns u at the
/// first cell centres from either wall, `yp` from it, and the wall shears (bottom, top), Pa.
fn developed(mu: &dyn Fn(f64) -> f64, h: f64, q: f64, yp: f64) -> ((f64, f64), (f64, f64)) {
    let n = 4000;
    let dy = h / n as f64;
    // I_k = ∫ s^k / μ ds, and the same up to yp and from h − yp
    let integral = |a: f64, b: f64, k: i32| -> f64 {
        let m = ((b - a) / dy).ceil().max(1.0) as usize;
        let d = (b - a) / m as f64;
        (0..m).map(|i| a + (i as f64 + 0.5) * d).map(|s| s.powi(k) / mu(s) * d).sum()
    };
    let (i0, i1, i2) = (integral(0.0, h, 0), integral(0.0, h, 1), integral(0.0, h, 2));
    // u(h) = τ₀ I0 + G I1 = 0 and q = ∫ (h − s) τ(s)/μ(s) ds = τ₀ (h I0 − I1) + G (h I1 − I2)
    let (a11, a12, a21, a22) = (i0, i1, h * i0 - i1, h * i1 - i2);
    let det = a11 * a22 - a12 * a21;
    let tau0 = -a12 * q / det;
    let g = a11 * q / det;
    let u = |y: f64| tau0 * integral(0.0, y, 0) + g * integral(0.0, y, 1);
    ((u(yp), u(h - yp)), (tau0.abs(), (tau0 + g * h).abs()))
}

/// A channel of water between a wall at 20 °C and one at 80 °C, where the viscosity falls by
/// almost two thirds across it: once the flow is developed, the shear on each wall is the
/// semi-analytic one with μ(T(y)) of the run's own temperatures, within 1.5 % (the run's wall
/// flux μ_w u_P/y_P carries the wall's whole share of the momentum balance, so it is compared
/// with the exact wall shear; 20 cells across). Without the law both walls have the same shear.
#[test]
fn water_between_a_cold_and_a_hot_wall_matches_the_developed_solution() {
    let (h, l, speed) = (0.01, 0.12, 5e-4);
    let (nx, ny) = (48, 20);
    let s = channel(water(true), speed, 323.15, Some((293.15, 353.15)), 0.0, [l, h], (nx, ny), 500);
    let x = 0.1;
    let col = column(&s, x);
    // μ(T(y)), T linear between the cell centres and the walls
    let law = water(true);
    let mut pts = vec![(0.0, 293.15)];
    pts.extend(col.iter().map(|(y, t, _)| (*y, *t)));
    pts.push((h, 353.15));
    let t_at = |y: f64| fluidcraft_case::property_law::interpolate(&pts, y);
    let mu = |y: f64| law.viscosity_at_temperature(t_at(y));
    let yp = col[0].0;
    let ((ub, ut), (tb, tt)) = developed(&mu, h, speed * h, yp);
    let rho = law.density;
    let (eb, et) = (mu(0.0) * ub / yp, mu(h) * ut / yp);
    let (sb, st) = (rho * shear_at(&s, "bottom", x), rho * shear_at(&s, "top", x));
    eprintln!("developed: bottom {tb:.4e} Pa (from u at the first cell {eb:.4e}), top {tt:.4e} Pa ({et:.4e}); run: bottom {sb:.4e}, top {st:.4e}");
    assert!((sb - tb).abs() < 0.015 * tb, "bottom: run {sb}, developed {tb}");
    assert!((st - tt).abs() < 0.015 * tt, "top: run {st}, developed {tt}");
    // the velocity leans towards the hot, thinner side: the hot wall's shear differs
    assert!((st / sb - 1.0).abs() > 0.1, "{}", st / sb);
    // constant viscosity: the same shear on both walls
    let c = channel(water(false), speed, 323.15, Some((293.15, 353.15)), 0.0, [l, h], (nx, ny), 500);
    let (cb, ct) = (shear_at(&c, "bottom", x), shear_at(&c, "top", x));
    assert!((cb - ct).abs() < 1e-3 * cb, "{cb} {ct}");
}

/// Sieder & Tate's trend: water heated by walls at 80 °C has less wall friction than it would
/// at its bulk viscosity (μ_w < μ_b), within 0.1 of the hand estimate (μ_w/μ_b)^0.58 of the
/// property-ratio method for heated liquids in laminar flow (Deissler 1951; Kays & Crawford);
/// air heated by its walls, its viscosity rising with the temperature (power law n = 0.666,
/// White Table 1-2; density held constant here), has more.
#[test]
fn heating_lowers_a_liquids_wall_friction_and_raises_a_gases() {
    let (h, l) = (0.01, 0.1);
    let ratio = |mat: Material, speed: f64, t_in: f64, t_w: f64, x: f64| -> (f64, f64) {
        let s = channel(mat.clone(), speed, t_in, Some((t_w, t_w)), 0.0, [l, h], (40, 16), 400);
        let col = column(&s, x);
        // bulk temperature (velocity-weighted) and the friction at the bulk viscosity
        let (uq, tq): (f64, f64) = col.iter().fold((0.0, 0.0), |(a, b), (_, t, u)| (a + u, b + u * t));
        let tb = tq / uq;
        let mut laws = mat.clone();
        laws.sutherland = None;
        let (mu_b, mu_w) = (laws.viscosity_at_temperature(tb), laws.viscosity_at_temperature(t_w));
        let yp = col[0].0;
        let tau_cp = mu_b * 6.0 * speed / h * (1.0 - yp / h);
        let tau = mat.density * 0.5 * (shear_at(&s, "bottom", x) + shear_at(&s, "top", x));
        (tau / tau_cp, mu_w / mu_b)
    };
    let (f, r) = ratio(water(true), 5e-3, 293.15, 353.15, 0.06);
    eprintln!("water: f/f_cp {f:.3}, μ_w/μ_b {r:.3}, (μ_w/μ_b)^0.58 {:.3}", r.powf(0.58));
    assert!(f < 1.0 && f > r, "{f} {r}");
    assert!((f - r.powf(0.58)).abs() < 0.1, "f/f_cp {f} against (μ_w/μ_b)^0.58 = {}", r.powf(0.58));
    let mut air = material("Air").unwrap();
    air.viscosity = 1.716e-5;
    air.laws.viscosity = Some(PropertyLaw::PowerLaw { temperature: 273.15, exponent: 0.666 });
    let (f, r) = ratio(air, 0.05, 300.0, 600.0, 0.03);
    eprintln!("air: f/f_cp {f:.3}, μ_w/μ_b {r:.3}");
    assert!(f > 1.0 && f < r * r, "{f} {r}");
}

/// A specific heat that doubles from 300 to 400 K (a table): the heat put in at the wall
/// (2 kW/m² over 0.1 m) leaves with the flow as ṁ (h(T_out) − h(T_in)) by the table's own
/// enthalpy, within 1 %; ṁ c_p,ref ΔT would be far off.
#[test]
fn the_heat_put_in_leaves_as_the_enthalpy_of_the_specific_heats_law() {
    let mut oil = material("Water").unwrap();
    oil.name = "Test fluid".into();
    oil.vapour_pressure = None;
    let th = oil.thermal.as_mut().unwrap();
    th.specific_heat = 2000.0;
    oil.laws.specific_heat = Some(PropertyLaw::Table { points: vec![(300.0, 2000.0), (400.0, 4000.0)] });
    let (h, l, speed, q) = (0.01, 0.1, 2e-3, 2000.0);
    let s = channel(oil.clone(), speed, 300.0, None, q, [l, h], (40, 16), 600);
    let m = &s.flow.m;
    let ni = m.n_internal();
    let t = s.flow.scalar_index("T").unwrap();
    let law = oil.laws.specific_heat.clone().unwrap();
    let enthalpy = |t: f64| law.enthalpy(t, 2000.0).unwrap();
    let sf = m.mesh.face_areas();
    // mass flow and the enthalpy it carries through the outlet; in through the inlet
    let mut carried = 0.0;
    let mut mdot = 0.0;
    for (patch, sign) in [("xmax", 1.0), ("xmin", 1.0)] {
        for f in m.mesh.patch(patch).unwrap().faces() {
            let flow = sign * s.flow.flux[f] * oil.density;
            carried += flow * enthalpy(s.flow.scalars[t].field.boundary[f - ni]);
            if patch == "xmax" {
                mdot += flow;
            }
        }
    }
    let _ = sf;
    let put_in = q * l * 0.1; // the mesh is 0.1 deep
    let t_out = 300.0 + carried / mdot / 2000.0;
    eprintln!("heat in {put_in:.4} W, enthalpy out {carried:.4} W, mean outlet temperature by c_p,ref {t_out:.2} K");
    assert!((carried - put_in).abs() < 0.01 * put_in, "enthalpy carried out {carried} W, heat put in {put_in} W");
}

/// Hydrogen released into air with mixture-averaged transport: its diffusivity in the air at
/// 300 K is the Chapman–Enskog one, about 0.80 cm²/s (Bird, Stewart & Lightfoot 2002,
/// eq. 17.3-12 with Table E.1; measured 0.78 cm²/s at 298 K, Marrero & Mason 1972), where the
/// constant one was 0.61; and the run shows it as a field.
#[test]
fn hydrogen_in_air_diffuses_by_kinetic_theory() {
    let physics = json!({"name": "Fluid", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                         "density": {"type": "ideal_gas"},
                         "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "energy": {"initial_temperature": 300.0}});
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 0.05, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": 300.0}, "species": [{"gas": "h2", "mass_fraction": 0.02}]},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]);
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Box", "physics": "Fluid", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0}, "boundaries": boundaries}]
    }))
    .unwrap();
    s.apply(SetupEdit::AddSpecies { physics: "Fluid".into(), component: fluidcraft_case::species::Component::of("h2") }).unwrap();
    s.apply(SetupEdit::SetSpeciesTransport { physics: "Fluid".into(), transport: Some(Default::default()) }).unwrap();
    s.resolve();
    let mut solver = FvSolver::new(&s, "Box", mesh(12, 6, [0.06, 0.02])).unwrap();
    for _ in 0..3 {
        step_coupled(&mut solver, &mut [], 0.01, 4, 0.0).unwrap();
    }
    let f = solver.fields();
    let d = f.cell_values(0, "H2 diffusivity").unwrap_or_else(|| panic!("fields: {:?}", f.names(0).iter().map(|i| i.name.clone()).collect::<Vec<_>>()));
    let mean = d.iter().sum::<f64>() / d.len() as f64;
    assert!((mean - 0.80e-4).abs() < 0.06e-4, "D(H₂) {mean} m²/s");
    let mu = f.cell_values(0, "Dynamic viscosity").unwrap();
    assert!(mu.iter().all(|m| (m - 1.85e-5).abs() < 0.05e-5), "air's viscosity at 300 K: {:?}", &mu[..3]);
}
