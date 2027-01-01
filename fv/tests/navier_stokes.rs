// SPDX-License-Identifier: AGPL-3.0-or-later
//! The density-based solver with viscosity and heat conduction (laminar Navier–Stokes) against
//! exact solutions: Couette flow heated by its own friction, the laminar boundary layer on a
//! flat plate at Mach 2 against the compressible similarity solution, and the heat flux at the
//! stagnation point of a cylinder at Mach 3.5 against the stagnation-point similarity solution,
//! both of which this file solves from their equations (White, *Viscous Fluid Flow*, 3rd ed.,
//! ch. 7).

use fluidcraft_case::gas::{IdealGas, Viscosity};
use fluidcraft_fv::compressible::{Euler, FluxScheme, GasBc, Prim, Viscous, WallHeat};
use fluidcraft_fv::{FvMesh, PatchKind};
use fluidcraft_mesh::block::BlockMesh;

/// Couette flow: gas between a wall at rest (y = 0) and one sliding along z at `u` m/s
/// (y = h), both held at `tw` K. With constant μ and k the steady flow is exact: the velocity
/// grows linearly across the gap, and the friction heats the gas to the parabola
/// T = T_w + Pr U² / (2 c_p) · η (1 − η), η = y / h. The flow runs along z, out of the plane of
/// the one-cell-wide 2D mesh, so the sides need no inflow or outflow: their mirror conditions
/// see no flow through them.
struct Couette {
    /// Cell centres' η and the computed velocity (m/s) and temperature (K) there.
    profile: Vec<(f64, f64, f64)>,
    /// Shear stress on the resting wall along z (Pa) and the heat flux from it into the gas
    /// (W/m²).
    bottom: (f64, f64),
    /// The same on the sliding wall.
    top: (f64, f64),
}

const AIR: IdealGas = IdealGas::AIR;
const MU: f64 = 1.8e-5;
const PRANDTL: f64 = 0.72;

fn couette(ny: usize, h: f64, u: f64, tw: f64) -> Couette {
    let mesh = BlockMesh::new_2d(1, ny, [0.0, 0.0], [h / ny as f64, h], h / ny as f64)
        .side(0, "sides", PatchKind::Symmetry)
        .side(1, "sides", PatchKind::Symmetry)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let still = Prim {
        rho: AIR.density(1e5, tw),
        u: [0.0; 3],
        p: 1e5,
    };
    let held = WallHeat::Temperature(tw);
    let mut e = Euler::new(
        FvMesh::new(mesh),
        AIR,
        &[
            ("bottom", GasBc::Wall { velocity: [0.0; 3], heat: held }),
            ("top", GasBc::Wall { velocity: [0.0, 0.0, u], heat: held }),
        ],
        still,
    )
    .unwrap();
    e.viscous = Some(Viscous {
        mu: Viscosity::Constant { mu: MU },
        prandtl: PRANDTL,
    });
    // start from the exact velocity so only the heat has to settle, then let both settle: the
    // slowest of them decays as exp(−π² ν t / h²)
    e.set_state(|x| Prim {
        u: [0.0, 0.0, u * x[1] / h],
        ..still
    });
    let mut last = f64::NAN;
    for _ in 0..400 {
        for _ in 0..200 {
            e.iterate().unwrap();
        }
        let t = e.temperature();
        let mid = t[ny / 2];
        if (mid - last).abs() < 1e-9 * mid {
            break;
        }
        last = mid;
    }
    let cc = e.mesh.mesh.cell_centres().to_vec();
    let w = e.prims();
    let t = e.temperature();
    let profile = (0..ny).map(|c| (cc[c][1] / h, w[c].u[2], t[c])).collect();
    let load = |patch: &str| {
        let l = e.wall_loads(patch).unwrap();
        (l[0].shear[2], l[0].heat)
    };
    Couette {
        profile,
        bottom: load("bottom"),
        top: load("top"),
    }
}

/// Couette flow heated by its own friction: the velocity profile, the temperature parabola, the
/// shear stress μ U / h on both walls and the heat μ U² / (2 h) that each wall takes away (a
/// heat flux of −μ U² / (2 h) into the gas).
#[test]
fn couette_flow_heats_by_friction_as_the_exact_solution_says() {
    let (h, u, tw) = (2e-5, 300.0, 300.0);
    let ny = 16;
    let r = couette(ny, h, u, tw);
    let cp = AIR.cp();
    let rise = PRANDTL * u * u / (8.0 * cp);
    let mut worst_u: f64 = 0.0;
    let mut worst_t: f64 = 0.0;
    for &(eta, w, t) in &r.profile {
        worst_u = worst_u.max((w - u * eta).abs() / u);
        let exact = tw + 4.0 * rise * eta * (1.0 - eta);
        worst_t = worst_t.max((t - exact).abs() / rise);
    }
    let tau = MU * u / h;
    let q = MU * u * u / (2.0 * h);
    println!(
        "Couette, {ny} cells: rise {rise:.3} K; worst velocity error {:.2e} of U, worst temperature error {:.2e} of the rise",
        worst_u, worst_t
    );
    println!(
        "  shear bottom {:.4} top {:.4} (exact ±{tau:.4} Pa); heat into the gas at the bottom {:.1} top {:.1} (exact {:.1} W/m²)",
        r.bottom.0, r.top.0, r.bottom.1, r.top.1, -q
    );
    assert!(worst_u < 1e-3, "velocity off the straight line by {worst_u:.2e} of U");
    assert!(worst_t < 0.01, "temperature off the parabola by {worst_t:.3} of the {rise:.2} K rise");
    // the gas drags the resting wall along and holds the sliding one back
    assert!((r.bottom.0 / tau - 1.0).abs() < 0.005, "shear on the resting wall {} Pa, exact {tau} Pa", r.bottom.0);
    assert!((r.top.0 / -tau - 1.0).abs() < 0.005, "shear on the sliding wall {} Pa, exact {} Pa", r.top.0, -tau);
    // each wall takes half the friction work away
    for (name, heat) in [("resting", r.bottom.1), ("sliding", r.top.1)] {
        assert!((-heat / q - 1.0).abs() < 0.005, "heat flux from the {name} wall into the gas {heat} W/m², exact {} W/m²", -q);
    }
}

/// The compressible laminar boundary layer on a flat plate with zero pressure gradient, from
/// the similarity equations in Howarth–Dorodnitsyn (Illingworth–Levy) variables (White, ch. 7):
///
/// (C f″)′ + f f″ = 0 and (C g′ / Pr)′ + f g′ + (γ − 1) M² C f″² = 0,
///
/// with f′ = u / U, g = T / T_e and the Chapman–Rubesin factor C = ρμ / (ρ_e μ_e), here
/// (μ(T) / μ_e) / g at constant pressure. The plate is adiabatic (g′(0) = 0). Returns
/// c_f √Re_x = √2 C_w f″(0) and the wall's (recovery) temperature ratio g(0).
fn similarity(mach: f64, gamma: f64, prandtl: f64, mu: Viscosity, te: f64) -> (f64, f64) {
    let mue = mu.at(te);
    let c = |g: f64| mu.at(g * te) / mue / g;
    // y = [f, f', C f'', g, C g' / Pr]
    let rhs = |y: [f64; 5]| -> [f64; 5] {
        let cc = c(y[3]);
        let fpp = y[2] / cc;
        let gp = prandtl * y[4] / cc;
        [y[1], fpp, -y[0] * fpp, gp, -y[0] * gp - (gamma - 1.0) * mach * mach * cc * fpp * fpp]
    };
    let end = |s: [f64; 2]| -> [f64; 2] {
        let mut y = [0.0, 0.0, s[0], s[1], 0.0];
        let (h, n) = (0.005, 2000);
        for _ in 0..n {
            let k1 = rhs(y);
            let k2 = rhs(std::array::from_fn(|i| y[i] + 0.5 * h * k1[i]));
            let k3 = rhs(std::array::from_fn(|i| y[i] + 0.5 * h * k2[i]));
            let k4 = rhs(std::array::from_fn(|i| y[i] + h * k3[i]));
            y = std::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
        }
        [y[1] - 1.0, y[3] - 1.0]
    };
    // Newton on the two unknown wall values, from the incompressible shear and a recovery
    // factor of √Pr
    let mut s = [0.47, 1.0 + prandtl.sqrt() * 0.5 * (gamma - 1.0) * mach * mach];
    for _ in 0..50 {
        let r = end(s);
        if r[0].abs().max(r[1].abs()) < 1e-11 {
            break;
        }
        let d = 1e-7;
        let a = end([s[0] + d, s[1]]);
        let b = end([s[0], s[1] + d]);
        let j = [[(a[0] - r[0]) / d, (b[0] - r[0]) / d], [(a[1] - r[1]) / d, (b[1] - r[1]) / d]];
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        s[0] -= (j[1][1] * r[0] - j[0][1] * r[1]) / det;
        s[1] -= (j[0][0] * r[1] - j[1][0] * r[0]) / det;
    }
    (2f64.sqrt() * s[0], s[1])
}

/// The similarity solution itself: Blasius in the incompressible limit, and the published
/// recovery factor near √Pr at Mach 2.
#[test]
fn the_similarity_solution_is_blasius_at_low_speed() {
    let (cf, _) = similarity(1e-3, 1.4, 0.72, Viscosity::Constant { mu: 1.8e-5 }, 300.0);
    assert!((cf - 0.664).abs() < 1e-3, "c_f √Re_x = {cf}, Blasius 0.664");
    let (cf, g) = similarity(2.0, 1.4, 0.72, Viscosity::AIR, 300.0);
    let r = (g - 1.0) / (0.2 * 4.0);
    println!("Mach 2, Sutherland, 300 K: c_f √Re_x = {cf:.4}, T_w / T_e = {g:.4}, recovery factor {r:.4}");
    assert!((r - 0.72f64.sqrt()).abs() < 0.02, "recovery factor {r}");
    assert!(cf < 0.664 && cf > 0.55, "c_f √Re_x = {cf}");
}

struct Plate {
    /// (x, c_f √Re_x, wall temperature / free-stream temperature) at the plate's faces.
    wall: Vec<(f64, f64, f64)>,
    iterations: usize,
    residual_drop: f64,
}

/// Air at Mach 2 and 300 K along an adiabatic flat plate 1 m long at a Reynolds number of
/// 100 000, the plate starting 0.1 m behind the inlet; `nx` by `ny` cells, the rows growing
/// 1:`grading` from the plate up to `height`. The Mach wave from the leading edge climbs at
/// 30°: from a top 0.3 m up, what the free stream there reflects of it lands behind the plate.
fn plate(nx: usize, ny: usize, height: f64, grading: f64, iterations: usize) -> Plate {
    let (mach, t, re, len) = (2.0, 300.0, 1e5, 1.0);
    let visc = Viscous::AIR;
    let speed = mach * AIR.sound_speed(t);
    let rho = re * visc.mu.at(t) / (speed * len);
    let inf = Prim::free_stream(&AIR, mach, [1.0, 0.0, 0.0], AIR.pressure(rho, t), t);
    let mesh = BlockMesh::new_2d(nx, ny, [-0.1, 0.0], [len, height], 0.01)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "plate", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .grading([1.0, grading, 1.0])
        .build()
        .unwrap()
        .split_patch("plate", "ahead", |c| c[0] < 0.0)
        .unwrap();
    let mut e = Euler::new(
        FvMesh::new(mesh),
        AIR,
        &[
            ("inlet", GasBc::FreeStream(inf)),
            ("outlet", GasBc::Outflow),
            ("top", GasBc::FreeStream(inf)),
            ("ahead", GasBc::SlipWall),
        ],
        inf,
    )
    .unwrap();
    e.viscous = Some(visc);
    let hist = e.converge(8.0, iterations).unwrap();
    let first = hist.iter().cloned().fold(0.0, f64::max);
    let patch = e.mesh.mesh.patch("plate").unwrap().clone();
    let fc = e.mesh.mesh.face_centres().to_vec();
    let own = e.mesh.mesh.owner().to_vec();
    let temp = e.temperature();
    let loads = e.wall_loads("plate").unwrap();
    let q = 0.5 * rho * speed * speed;
    let wall = patch
        .faces()
        .zip(&loads)
        .map(|(f, l)| {
            let x = fc[f][0];
            let rex = re * x / len;
            (x, l.shear[0] / q * rex.sqrt(), temp[own[f]] / t)
        })
        .collect();
    Plate {
        wall,
        iterations: hist.len(),
        residual_drop: hist.last().unwrap() / first,
    }
}

/// The laminar boundary layer on an adiabatic flat plate at Mach 2: skin friction and the
/// recovery temperature against the compressible similarity solution.
#[test]
#[ignore = "about 70 s with --release: run with --release -- --ignored"]
fn laminar_flat_plate_at_mach_2_matches_the_similarity_solution() {
    let (cf_exact, g_exact) = similarity(2.0, 1.4, 0.72, Viscosity::AIR, 300.0);
    let p = plate(110, 56, 0.3, 40.0, 40000);
    // from 0.2 m the leading edge is far enough; behind 0.8 m what the top reflects of the
    // leading edge's Mach wave comes back down
    let mid: Vec<_> = p.wall.iter().filter(|w| w.0 > 0.2 && w.0 < 0.8).collect();
    let cf = mid.iter().map(|w| w.1).sum::<f64>() / mid.len() as f64;
    let g = mid.iter().map(|w| w.2).sum::<f64>() / mid.len() as f64;
    println!(
        "flat plate, Mach 2: {} iterations, residual down {:.1e}; c_f √Re_x {cf:.4} (similarity {cf_exact:.4}, {:+.2} %), T_w / T_e {g:.4} (similarity {g_exact:.4}, {:+.2} %)",
        p.iterations,
        p.residual_drop,
        100.0 * (cf / cf_exact - 1.0),
        100.0 * (g / g_exact - 1.0)
    );
    for w in p.wall.iter().step_by(10) {
        println!("  x {:.3}: c_f √Re_x {:.4}, T_w / T_e {:.4}", w.0, w.1, w.2);
    }
    assert!((cf / cf_exact - 1.0).abs() < 0.015, "c_f √Re_x {cf}, similarity {cf_exact}");
    assert!((g / g_exact - 1.0).abs() < 0.005, "T_w / T_e {g}, similarity {g_exact}");
}

/// A case made laminar on the density-based solver: the wind-tunnel template with an ideal gas,
/// a Mach 2 free stream at 300 K and 1 kPa (Re about 4·10⁵ per metre, so a few cells span the
/// boundary layer) and the part's surface held at 350 K, on a channel whose floor behind x = 0
/// is the part. The part's wall holds the gas and takes the temperature, the tunnel sides stay
/// slip walls, and the drag along the flat floor, which no pressure can push along, is
/// friction; a slip part has none.
#[test]
fn a_laminar_case_holds_the_gas_at_its_walls_and_feels_friction() {
    use fluidcraft_case::setup::templates::wind_tunnel;
    use fluidcraft_case::setup::{material, BoundaryKind, EquationOfState, SetupEdit, ThermalBc, Time, Turbulence};
    use fluidcraft_case::solver::{ReportQuantity, ReportSpec, Solver};
    use fluidcraft_fv::compressible::solver::GasSolver;
    let mut setup = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
    setup
        .apply(SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: Some(Time::Steady),
            turbulence: Some(Turbulence::Laminar),
            wall_treatment: None,
            gravity: None,
            gravity_off: false,
            phases: None,
            initial: None,
            equation_of_state: Some(EquationOfState::air()),
            reference_pressure: None,
        })
        .unwrap();
    let region = &mut setup.regions.0[0];
    // gauge pressures: the case's reference is sea level
    let gauge = 1000.0 - EquationOfState::SEA_LEVEL_PRESSURE;
    region.boundaries.0[0].kind = BoundaryKind::FreeStream {
        mach: 2.0,
        direction: [1.0, 0.0, 0.0],
        pressure: gauge,
        temperature: 300.0,
    };
    // the outlet holds the free stream's pressure where the boundary layer leaves subsonic
    region.boundaries.0[1].kind = BoundaryKind::Outlet { pressure: gauge };
    let part = region.boundaries.0.iter_mut().find(|b| b.surfaces.contains(&"Part/surface".to_string())).unwrap();
    part.thermal = Some(ThermalBc::Temperature { value: 350.0 });
    let mesh = || {
        BlockMesh::new_2d(40, 20, [-0.2, 0.0], [1.0, 0.1], 0.01)
            .side(0, "domain/x-", PatchKind::Patch)
            .side(1, "domain/x+", PatchKind::Patch)
            .side(2, "Part/surface", PatchKind::Wall)
            .side(3, "domain/y+", PatchKind::Wall)
            .grading([1.0, 20.0, 1.0])
            .build()
            .unwrap()
            .split_patch("Part/surface", "domain/y-", |c| c[0] < 0.0)
            .unwrap()
    };
    let drag = ReportSpec {
        id: "drag".into(),
        quantity: ReportQuantity::Force {
            body: Some("Part/surface".into()),
            direction: [1.0, 0.0, 0.0],
        },
    };
    let heat = ReportSpec {
        id: "heat".into(),
        quantity: ReportQuantity::SurfaceAverage {
            field: "Wall heat flux".into(),
            surface: "Part/surface".into(),
            component: 0,
        },
    };
    let run = |setup: &fluidcraft_case::setup::Setup| {
        let mut s = GasSolver::from_setup(setup, "Tunnel", mesh(), FluxScheme::Hllc).unwrap();
        s.first_order = 50;
        for _ in 0..1500 {
            s.begin_step(1.0).unwrap();
            s.outer_iter(&[]).unwrap();
            s.end_step().unwrap();
        }
        s
    };
    let s = run(&setup);
    assert!(s.name().contains("Navier–Stokes, laminar"), "{}", s.name());
    let patch = |name: &str| s.euler.mesh.mesh.patches().iter().position(|p| p.name == name).unwrap();
    assert_eq!(
        s.euler.bcs[patch("Part/surface")],
        Some(GasBc::Wall {
            velocity: [0.0; 3],
            heat: WallHeat::Temperature(350.0)
        })
    );
    assert_eq!(s.euler.bcs[patch("domain/y+")], Some(GasBc::SlipWall));
    assert_eq!(s.euler.bcs[patch("domain/y-")], Some(GasBc::SlipWall));
    // the wall fields: the part's faces at 350 K, every other boundary face without a value
    let f = s.fields();
    let names: Vec<String> = f.boundary_names(0).into_iter().map(|i| i.name).collect();
    assert_eq!(names, ["Mass flux", "Wall shear stress", "Wall heat flux", "Wall temperature"]);
    let tw = f.boundary_values(0, "Wall temperature").unwrap();
    let ni = s.euler.mesh.n_internal();
    for (k, p) in s.euler.mesh.mesh.patches().iter().enumerate() {
        for face in p.faces() {
            let t = tw[face - ni];
            if k == patch("Part/surface") {
                assert_eq!(t, 350.0);
            } else {
                assert!(t.is_nan(), "{}: {t}", p.name);
            }
        }
    }
    let samples = s.sample(&[drag.clone(), heat.clone()]);
    let (d, q) = (samples[0].value, samples[1].value);
    println!("laminar case: friction drag {d:.4} N, mean heat flux into the gas {q:.1} W/m²");
    // Mach 2 air at 300 K recovers to about 500 K by an insulated wall, so the 350 K floor is
    // heated by the gas: heat flows from the gas into it
    assert!(d > 0.0, "friction drag {d} N");
    assert!(q < 0.0, "heat flux into the gas {q} W/m²");
    assert_eq!(samples[1].unit, "W/m²");
    // a slip part: no friction, no heat, no wall fields
    let region = &mut setup.regions.0[0];
    let part = region.boundaries.0.iter_mut().find(|b| b.surfaces.contains(&"Part/surface".to_string())).unwrap();
    part.kind = BoundaryKind::Wall { slip: true };
    let s = run(&setup);
    assert_eq!(s.euler.bcs[patch("Part/surface")], Some(GasBc::SlipWall));
    assert!(s.sample(&[drag])[0].value.abs() < 1e-9 * d);
}

/// The laminar boundary layer at a two-dimensional stagnation point (Hiemenz flow) with
/// properties that change with temperature, from the similarity equations in Levy–Lees
/// variables (White, ch. 7):
///
/// (C f″)′ + f f″ + (g − f′²) = 0 and (C g′ / Pr)′ + f g′ = 0,
///
/// with f′ = u / u_e, g = T / T_e and C = ρμ / (ρ_e μ_e). At the stagnation point the edge is
/// the gas brought to rest (T_e = T₀, no friction heating left in the energy equation) and the
/// density across the layer goes as 1 / g; the wall is held at g_w. Returns C f″ and
/// s = C g′ / Pr at the wall: the heat flux from the gas into the wall is
/// q = c_p T_e s √(ρ_e μ_e a), with a = du_e/dx the velocity gradient along the wall at the
/// edge. The far end of the integration moves out step by step, each start from the last.
fn stagnation_similarity(prandtl: f64, mu: Viscosity, te: f64, gw: f64) -> (f64, f64) {
    let mue = mu.at(te);
    let c = |g: f64| mu.at(g * te) / mue / g;
    // y = [f, f', C f'', g, C g' / Pr]
    let rhs = |y: [f64; 5]| -> [f64; 5] {
        let cc = c(y[3]);
        let fpp = y[2] / cc;
        let gp = prandtl * y[4] / cc;
        [y[1], fpp, -y[0] * fpp - (y[3] - y[1] * y[1]), gp, -y[0] * gp]
    };
    let end = |s: [f64; 2], eta: f64| -> [f64; 2] {
        let mut y = [0.0, 0.0, s[0], gw, s[1]];
        let h = 0.005;
        for _ in 0..(eta / h).round() as usize {
            let k1 = rhs(y);
            let k2 = rhs(std::array::from_fn(|i| y[i] + 0.5 * h * k1[i]));
            let k3 = rhs(std::array::from_fn(|i| y[i] + 0.5 * h * k2[i]));
            let k4 = rhs(std::array::from_fn(|i| y[i] + h * k3[i]));
            y = std::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
        }
        [y[1] - 1.0, y[3] - 1.0]
    };
    // Newton on the two unknown wall values, from Hiemenz's shear and a heat flux of about
    // half the temperature step
    let mut s = [1.0, 0.5 * (1.0 - gw) / prandtl];
    for eta in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0] {
        for _ in 0..50 {
            let r = end(s, eta);
            if r[0].abs().max(r[1].abs()) < 1e-11 {
                break;
            }
            let d = 1e-7;
            let a = end([s[0] + d, s[1]], eta);
            let b = end([s[0], s[1] + d], eta);
            let j = [[(a[0] - r[0]) / d, (b[0] - r[0]) / d], [(a[1] - r[1]) / d, (b[1] - r[1]) / d]];
            let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
            s[0] -= (j[1][1] * r[0] - j[0][1] * r[1]) / det;
            s[1] -= (j[0][0] * r[1] - j[1][0] * r[0]) / det;
        }
    }
    (s[0], s[1])
}

/// The stagnation-point solution itself: Hiemenz's wall shear in the incompressible limit, and
/// the heat transfer near the usual 0.57 Pr^0.4 there.
#[test]
fn the_stagnation_point_solution_is_hiemenz_at_constant_properties() {
    let (f, s) = stagnation_similarity(0.7, Viscosity::Constant { mu: 1.8e-5 }, 300.0, 0.999);
    let nu = 0.7 * s / 0.001;
    println!("Hiemenz: f''(0) = {f:.4}, g'(0) / (1 − g_w) = {nu:.4} at Pr 0.7");
    assert!((f - 1.2326).abs() < 1e-3, "f''(0) = {f}, Hiemenz 1.2326");
    assert!((nu / (0.570 * 0.7f64.powf(0.4)) - 1.0).abs() < 0.01, "{nu}");
}

struct Stagnation {
    /// Heat flux from the gas into the wall at the stagnation point, W/m².
    q: f64,
    /// The same from the similarity solution, with the edge as the run has it: the gas at rest
    /// at the run's stagnation pressure and total temperature, and its velocity gradient.
    q_theory: f64,
    /// Velocity gradient along the wall at the stagnation point from the run's wall pressure,
    /// and Newton's estimate from the stagnation pressure alone, 1/s.
    a: f64,
    a_newton: f64,
    /// Pressure at the stagnation point over the pitot pressure (behind a normal shock).
    p_ratio: f64,
    /// (angle from the stagnation line, heat flux into the wall, pressure by the wall) at the
    /// wall's faces, nearest the line first.
    wall: Vec<(f64, f64, f64)>,
    iterations: usize,
    residual_drop: f64,
}

/// The wall of a stagnation-point run: (angle from the stagnation line, heat flux into the
/// wall, pressure by the wall) at each face, nearest the line first.
fn stagnation_wall(e: &Euler) -> Vec<(f64, f64, f64)> {
    let patch = e.mesh.mesh.patch("cylinder").unwrap().clone();
    let fc = e.mesh.mesh.face_centres().to_vec();
    let own = e.mesh.mesh.owner().to_vec();
    let p = e.pressure();
    let loads = e.wall_loads("cylinder").unwrap();
    let mut wall: Vec<(f64, f64, f64)> = patch.faces().zip(&loads).map(|(f, l)| (fc[f][1].atan2(-fc[f][0]), -l.heat, p[own[f]])).collect();
    wall.sort_by(|a, b| a.0.abs().total_cmp(&b.0.abs()));
    wall
}

/// Air at Mach 3.5 and −10 °C (Santa's case) but at 1 kPa, about 30 km up, on the front half of
/// a circular cylinder of radius `radius` held at 300 K, with the flux `flux`. Polar mesh: `nt`
/// cells around, twice as fine at the stagnation point as on average, and rows growing by the
/// factor `growth` from about `first` m at the wall to 3 radii in front and 6.5 at the
/// shoulders, where the flow leaves supersonic. The rows are smooth across the stagnation line:
/// a corner there makes the bow shock cross the cells at an angle just where the stagnation
/// streamline passes through it, and a false jet runs down the line to the wall
/// (VALIDATION.md). Runs until the residual falls six orders, or three with the heat flux at
/// the stagnation point steady to 10⁻⁴ over 2000 iterations, for a mesh on which the residual
/// levels off.
fn stagnation(radius: f64, nt: usize, first: f64, growth: f64, flux: FluxScheme, iterations: usize) -> Stagnation {
    use std::f64::consts::PI;
    let (mach, t_inf, p_inf, t_wall) = (3.5, 263.15, 1000.0, 300.0);
    // rows to reach 2 radii out with the first `first` thick
    let nr = ((1.0 + 2.0 * radius * (growth - 1.0) / first).ln() / growth.ln()).ceil() as usize;
    let mut mesh = BlockMesh::new_2d(nt, nr, [0.0, 0.0], [1.0, 1.0], 0.05 * radius)
        .side(0, "exit", PatchKind::Patch)
        .side(1, "exit", PatchKind::Patch)
        .side(2, "cylinder", PatchKind::Wall)
        .side(3, "far", PatchKind::Patch)
        .grading([1.0, growth.powi(nr as i32 - 1), 1.0])
        .build()
        .unwrap();
    let pts: Vec<_> = mesh
        .points()
        .iter()
        .map(|p| {
            let s = 2.0 * p[0] - 1.0;
            let th = PI - 0.5 * PI * s * (0.5 + 0.5 * s * s);
            let outer = 3.0 + 3.5 * (1.0 - (th - PI).cos());
            let r = radius * (1.0 + p[1] * (outer - 1.0));
            [r * th.cos(), r * th.sin(), p[2]]
        })
        .collect();
    mesh.set_points(pts);
    let inf = Prim::free_stream(&AIR, mach, [1.0, 0.0, 0.0], p_inf, t_inf);
    let wall = GasBc::Wall { velocity: [0.0; 3], heat: WallHeat::Temperature(t_wall) };
    let mut e = Euler::new(FvMesh::new(mesh), AIR, &[("far", GasBc::FreeStream(inf)), ("exit", GasBc::Outflow), ("cylinder", wall)], inf).unwrap();
    e.viscous = Some(Viscous::AIR);
    e.settings.flux = flux;
    let heat = |e: &Euler| {
        let w = stagnation_wall(e);
        0.5 * (w[0].1 + w[1].1)
    };
    let (mut hist, mut top, mut last) = (Vec::new(), 0.0f64, f64::NAN);
    for i in 0..iterations {
        let r = e.iterate().unwrap();
        top = top.max(r);
        hist.push(r);
        if r <= 1e-6 * top {
            break;
        }
        if i % 2000 == 1999 {
            let q = heat(&e);
            if r <= 1e-3 * top && ((q - last) / q).abs() < 1e-4 {
                break;
            }
            last = q;
        }
    }
    let wall = stagnation_wall(&e);
    // the stagnation point lies between the two faces nearest the line
    let q = 0.5 * (wall[0].1 + wall[1].1);
    // the edge: p = p_s − c sin²θ + d sin⁴θ fitted over 20° either side gives the stagnation
    // pressure and the velocity gradient a = √(2c / ρ_e) / R
    let pts: Vec<(f64, f64)> = wall.iter().filter(|w| w.0.abs() < 20f64.to_radians()).map(|w| (w.0.sin().powi(2), w.2)).collect();
    let [p_s, slope, _] = quadratic_fit(&pts);
    let t0 = t_inf * (1.0 + 0.2 * mach * mach);
    let rho_e = AIR.density(p_s, t0);
    let a = (-2.0 * slope / rho_e).sqrt() / radius;
    let a_newton = (2.0 * (p_s - p_inf) / rho_e).sqrt() / radius;
    let mu = Viscous::AIR.mu;
    let (_, s) = stagnation_similarity(Viscous::AIR.prandtl, mu, t0, t_wall / t0);
    let shock = fluidcraft_case::gas::normal_shock(1.4, mach);
    let pitot = p_inf * shock.pressure_ratio * fluidcraft_case::gas::total_pressure_ratio(1.4, shock.mach);
    Stagnation {
        q,
        q_theory: AIR.cp() * t0 * s * (rho_e * mu.at(t0) * a).sqrt(),
        a,
        a_newton,
        p_ratio: p_s / pitot,
        wall,
        iterations: hist.len(),
        residual_drop: hist.last().unwrap() / top,
    }
}

/// Least squares of y on 1, x and x²: the three coefficients.
fn quadratic_fit(pts: &[(f64, f64)]) -> [f64; 3] {
    // normal equations, solved by Cramer's rule
    let m: [[f64; 3]; 3] = std::array::from_fn(|r| std::array::from_fn(|c| pts.iter().map(|p| p.0.powi((r + c) as i32)).sum()));
    let v: [f64; 3] = std::array::from_fn(|r| pts.iter().map(|p| p.0.powi(r as i32) * p.1).sum());
    let det = |m: &[[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(&m);
    std::array::from_fn(|k| {
        let mut mk = m;
        for r in 0..3 {
            mk[r][k] = v[r];
        }
        det(&mk) / d
    })
}

/// One run's results, as the validation write-up lists them.
fn report(name: &str, radius: f64, s: &Stagnation) {
    println!(
        "{name}, R = {radius} m: q {:.1} kW/m², similarity {:.1} ({:+.2} %); a {:.0} 1/s (Newton {:.0}); p_s / pitot {:.4}; {} iterations, residual down {:.1e}",
        s.q / 1e3,
        s.q_theory / 1e3,
        100.0 * (s.q / s.q_theory - 1.0),
        s.a,
        s.a_newton,
        s.p_ratio,
        s.iterations,
        s.residual_drop
    );
    for w in s.wall.iter().filter(|w| w.0 > 0.0 && w.0 < 30f64.to_radians()).step_by(2) {
        println!("  θ {:5.2}°: q {:.1} kW/m², p {:.0} Pa", w.0.to_degrees(), w.1 / 1e3, w.2);
    }
}

/// Heat flux at the stagnation point of a cylinder at Mach 3.5, 1 kPa, wall at 300 K: Rudolph's
/// nose (R = 5.5 cm, Re = 5·10⁴ on the radius), with HLLC, the default flux. Within 2 % of the
/// stagnation-point similarity solution with the edge the run has; that edge within 2 % of the
/// pitot pressure and 5 % of Newton's velocity gradient; and the heat flux highest at the line
/// and falling smoothly from it (a false jet along the line makes a narrow peak there). A body
/// ten times as large does not settle on this mesh (VALIDATION.md), so it is not asserted.
#[test]
#[ignore = "about 6 min with --release: run with --release -- --ignored"]
fn stagnation_point_heat_flux_on_a_cylinder_at_mach_3_5_matches_the_similarity_solution() {
    let nose = stagnation(0.055, 96, 1e-5, 1.1, FluxScheme::Hllc, 60000);
    report("nose", 0.055, &nose);
    assert!(nose.residual_drop < 1e-3, "residual down only {:.1e}", nose.residual_drop);
    assert!((nose.q / nose.q_theory - 1.0).abs() < 0.02, "q {}, similarity {}", nose.q, nose.q_theory);
    assert!((nose.p_ratio - 1.0).abs() < 0.02, "stagnation pressure over pitot {}", nose.p_ratio);
    assert!((nose.a / nose.a_newton - 1.0).abs() < 0.05, "a {}, Newton {}", nose.a, nose.a_newton);
    let near: Vec<_> = nose.wall.iter().filter(|w| w.0 > 0.0 && w.0 < 25f64.to_radians()).collect();
    assert!(near.iter().all(|w| w.1 < 1.005 * nose.q), "{near:?}");
    let ten = near.iter().find(|w| w.0 > 10f64.to_radians()).unwrap();
    assert!(ten.1 > 0.95 * nose.q, "{} at {:.1}°, {} at the line", ten.1, ten.0.to_degrees(), nose.q);
}
