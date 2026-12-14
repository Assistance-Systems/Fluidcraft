// SPDX-License-Identifier: AGPL-3.0-or-later
//! The coupling on small slabs of fluid at rest and solid, against exact series-resistance
//! results: one-dimensional conduction makes linear profiles, which the finite-volume
//! operators and the interface conductance reproduce exactly, so the checks are to round-off.

use super::*;
use crate::scalar::{ScalarBc, ScalarSpec};
use crate::simple::{FlowBc, Settings};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// ρ c_p of the fluid, J/(m³·K).
const RHO_CP: f64 = 1000.0;
/// Thermal diffusivity of the fluid (ν = 1e-3 m²/s, Pr = 1): k_f = ρ c_p α = 1 W/(m·K).
const ALPHA: f64 = 1e-3;
/// The slabs' cross-section, m.
const WIDTH: f64 = 0.06;
const DEPTH: f64 = 0.04;
const AREA: f64 = WIDTH * DEPTH;
/// The shared surface.
const SHARED: &str = "Block/surface";

/// Fluid at rest in 0 < x < `l` with `n` cells, held at `hot` K on its xmin side; its xmax
/// side is the wall it shares with a solid (or a thin wall), the rest adiabatic walls.
fn fluid(l: f64, n: [usize; 3], hot: f64, start: f64) -> Simple {
    let mut b = BlockMesh::new(n, [0.0; 3], [l, WIDTH, DEPTH])
        .side(0, "hot", PatchKind::Wall)
        .side(1, SHARED, PatchKind::Wall);
    for k in 2..6 {
        b = b.side(k, "sides", PatchKind::Wall);
    }
    let bcs = [
        ("hot", FlowBc::Wall([0.0; 3])),
        (SHARED, FlowBc::Wall([0.0; 3])),
        ("sides", FlowBc::Wall([0.0; 3])),
    ];
    let mut f = Simple::new(
        FvMesh::new(b.build().unwrap()),
        &bcs,
        Settings {
            nu: ALPHA,
            ..Default::default()
        },
    )
    .unwrap();
    f.add_scalar(
        ScalarSpec::temperature(ALPHA, 1.0, start)
            .bc("hot", ScalarBc::Value(hot))
            .bc(SHARED, ScalarBc::Value(start)),
    )
    .unwrap();
    f
}

/// A solid slab from x = `x0`, `l` thick, with `n` cells; its xmin side is the shared surface,
/// its xmax side "Block/back" has condition `back`, the rest is adiabatic.
fn solid(
    x0: f64,
    l: f64,
    n: [usize; 3],
    k: f64,
    source: f64,
    back: SolidBc,
    start: f64,
) -> SolidRegion {
    let mut b = BlockMesh::new(n, [x0, 0.0, 0.0], [x0 + l, WIDTH, DEPTH])
        .side(0, SHARED, PatchKind::Wall)
        .side(1, "Block/back", PatchKind::Wall);
    for s in 2..6 {
        b = b.side(s, "Block/sides", PatchKind::Wall);
    }
    SolidRegion::new(
        "Block",
        FvMesh::new(b.build().unwrap()),
        2e6,
        [k; 3],
        source,
        start,
        &[("Block/back".into(), back)],
    )
    .unwrap()
}

/// Outer iterations of the coupled steady problem.
fn iterate(flow: &mut Simple, cht: &mut Cht, n: usize) {
    for _ in 0..n {
        flow.iterate();
        cht.solve_solids(flow);
        cht.to_fluid(flow);
    }
}

/// Values of the fluid's temperature on the shared surface.
fn wall_temperatures(flow: &Simple) -> Vec<f64> {
    let ni = flow.m.n_internal();
    flow.m
        .mesh
        .patch(SHARED)
        .unwrap()
        .faces()
        .map(|f| flow.scalars[0].field.boundary[f - ni])
        .collect()
}

/// Heat into the fluid through patch `name`, W, by the fluid's own discretisation.
fn fluid_heat(flow: &Simple, name: &str) -> f64 {
    let sf = flow.m.mesh.face_areas();
    flow.scalar_wall_flux(0, &[name])
        .iter()
        .map(|(f, q)| RHO_CP * q * norm(sf[*f]))
        .sum()
}

#[test]
fn a_composite_slab_has_the_exact_interface_temperature() {
    // 0.1 m of fluid (k = 1) held at 400 K, then 0.05 m of solid (k = 5) cooled by h = 50 to
    // 290 K: q = ΔT / (L_f/k_f + L_s/k_s + 1/h), T_interface = 400 − q L_f/k_f. The faces on
    // the shared surface do not match (3 × 2 against 2 × 3).
    let (lf, ls, ks, h) = (0.1, 0.05, 5.0, 50.0);
    let mut flow = fluid(lf, [10, 3, 2], 400.0, 300.0);
    let s = solid(
        lf,
        ls,
        [7, 2, 3],
        ks,
        0.0,
        SolidBc::Convection { h, ambient: 290.0 },
        300.0,
    );
    let mut cht = Cht::new(RHO_CP, 0);
    let notes = cht.add_solid(&mut flow, s, &[SHARED.into()]).unwrap();
    assert!(notes.is_empty(), "{notes:?}");
    cht.start(&mut flow);
    iterate(&mut flow, &mut cht, 400);
    let q = (400.0 - 290.0) / (lf / 1.0 + ls / ks + 1.0 / h);
    let t_interface = 400.0 - q * lf;
    for t in wall_temperatures(&flow) {
        assert!((t - t_interface).abs() < 1e-8, "{t} against {t_interface}");
    }
    // the solid's own boundary value there is the same interface temperature
    let ni = cht.solids[0].m.n_internal();
    for f in cht.solids[0].m.mesh.patch(SHARED).unwrap().faces() {
        let t = cht.solids[0].t.boundary[f - ni];
        assert!(
            (t - t_interface).abs() < 1e-8,
            "solid side {t} against {t_interface}"
        );
    }
    // the heat: from the fluid into the solid, and out to the surroundings
    let into_fluid = cht.solid_heat_flow(0);
    assert!(
        (into_fluid + q * AREA).abs() < 1e-9 * q * AREA,
        "{into_fluid} against {}",
        -q * AREA
    );
    let back = cht.solids[0]
        .m
        .mesh
        .patches()
        .iter()
        .position(|p| p.name == "Block/back")
        .unwrap();
    let out: f64 = cht.solids[0]
        .boundary_heat(&[back])
        .iter()
        .map(|x| x.1)
        .sum();
    assert!((out - q * AREA).abs() < 1e-9 * q * AREA, "{out}");
}

#[test]
fn the_heat_made_in_a_solid_crosses_into_the_fluid_to_round_off() {
    // 2e4 W/m³ in 0.05 m of solid (k = 10) insulated at the back: all of it, q = q''' L_s =
    // 1000 W/m², crosses into 0.1 m of fluid (k = 1) held at 300 K, so the interface is at
    // 300 + q L_f/k_f = 400 K and the back at 400 + q''' L_s²/(2k) = 402.5 K. The shared faces
    // do not match: 5 × 3 against 4 × 7.
    let (lf, ls, ks, gen) = (0.1, 0.05, 10.0, 2e4);
    let mut flow = fluid(lf, [8, 5, 3], 300.0, 300.0);
    let s = solid(lf, ls, [6, 4, 7], ks, gen, SolidBc::Adiabatic, 300.0);
    let mut cht = Cht::new(RHO_CP, 0);
    cht.add_solid(&mut flow, s, &[SHARED.into()]).unwrap();
    cht.start(&mut flow);
    iterate(&mut flow, &mut cht, 600);
    let made = cht.solids[0].heat_generated();
    assert!((made - gen * ls * AREA).abs() < 1e-12);
    // the pairs carry it all, the fluid's discretisation takes it in, and it leaves the fluid
    // at its held side
    let pairs = cht.solid_heat_flow(0);
    let taken = cht.fluid_heat_in(&flow, 0);
    let left = fluid_heat(&flow, "hot");
    for (what, v) in [
        ("pairs", pairs),
        ("fluid side", taken),
        ("fluid's held side", -left),
    ] {
        assert!((v - made).abs() < 1e-9 * made, "{what}: {v} against {made}");
    }
    for t in wall_temperatures(&flow) {
        assert!((t - 400.0).abs() < 1e-7, "{t}");
    }
    // the cell centres carry the exact parabola lifted by q''' Δx²/(8k), as the half cell at
    // the interface is taken as linear: the last one, half a cell before the back, comes out
    // at the back's exact 402.5 K
    let tmax = cht.solids[0].t.cells.iter().copied().fold(0.0, f64::max);
    assert!((tmax - 402.5).abs() < 1e-7, "{tmax}");
}

#[test]
fn a_thin_wall_adds_its_resistance_in_series() {
    // 0.1 m of fluid (k = 1) held at 400 K; a 5 mm steel wall (k = 50) on its other side with
    // h = 20 to 280 K outside: q = ΔT / (L_f/k_f + t/k + 1/h)
    let (lf, t, k, h) = (0.1, 0.005, 50.0, 20.0);
    let mut flow = fluid(lf, [10, 2, 2], 400.0, 300.0);
    let mut cht = Cht::new(RHO_CP, 0);
    cht.add_thin_wall(
        &mut flow,
        "Wall",
        &[SHARED.into()],
        t,
        k,
        3.6e6,
        0.0,
        SolidBc::Convection { h, ambient: 280.0 },
        300.0,
    )
    .unwrap();
    cht.start(&mut flow);
    iterate(&mut flow, &mut cht, 300);
    let q = (400.0 - 280.0) / (lf + t / k + 1.0 / h);
    let flows = cht.heat_flows();
    assert_eq!(flows[0].0, "Wall");
    assert!(
        (flows[0].1 + q * AREA).abs() < 1e-9 * q * AREA,
        "{} against {}",
        flows[0].1,
        -q * AREA
    );
    // the fluid sees the wall's inner surface temperature
    for tw in wall_temperatures(&flow) {
        assert!((tw - (400.0 - q * lf)).abs() < 1e-8, "{tw}");
    }
    assert!((fluid_heat(&flow, SHARED) + q * AREA).abs() < 1e-9 * q * AREA);
}

#[test]
fn a_transient_solid_heats_up_as_the_coupled_fluid_supplies_it() {
    // time stepping: the heat the fluid gives in each step is stored in the solid (insulated at
    // the back), so the solid's heat content grows by exactly the heat that crossed
    let mut flow = fluid(0.02, [6, 2, 2], 400.0, 300.0);
    let s = solid(0.02, 0.01, [4, 3, 2], 200.0, 0.0, SolidBc::Adiabatic, 300.0);
    let mut cht = Cht::new(RHO_CP, 0);
    cht.add_solid(&mut flow, s, &[SHARED.into()]).unwrap();
    cht.start(&mut flow);
    let dt = 0.5;
    flow.start_transient(dt, TimeScheme::Euler);
    let content = |c: &Cht| {
        let s = &c.solids[0];
        s.rho_cp
            * s.m
                .mesh
                .cell_volumes()
                .iter()
                .zip(&s.t.cells)
                .map(|(v, t)| v * t)
                .sum::<f64>()
    };
    let start = content(&cht);
    let mut crossed = 0.0;
    for _ in 0..5 {
        flow.begin_step();
        cht.begin_step(dt, TimeScheme::Euler);
        iterate(&mut flow, &mut cht, 60);
        flow.end_step();
        crossed += -cht.solid_heat_flow(0) * dt;
    }
    let gained = content(&cht) - start;
    assert!(gained > 0.0);
    assert!(
        (gained - crossed).abs() < 1e-8 * gained,
        "{gained} against {crossed}"
    );
}
