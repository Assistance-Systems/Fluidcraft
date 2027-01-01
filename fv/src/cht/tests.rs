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
    of_block(BlockMesh::new(n, [0.0; 3], [l, WIDTH, DEPTH]), hot, start)
}

/// [`fluid`] on the block `b`.
fn of_block(b: BlockMesh, hot: f64, start: f64) -> Simple {
    let mut b = b.side(0, "hot", PatchKind::Wall).side(1, SHARED, PatchKind::Wall);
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

/// The same as a run does it, with the solids in one system with the fluid's temperature.
fn iterate_joined(flow: &mut Simple, cht: &mut Cht, n: usize) {
    for _ in 0..n {
        assert!(cht.joins(flow));
        flow.solids = Some(Box::new(std::mem::replace(cht, Cht::new(1.0, 0))));
        flow.iterate();
        *cht = *flow.solids.take().unwrap();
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

// ---- the solids in one system with the fluid's temperature ----

/// 0.1 m of fluid (k = 1) held at 300 K, its cells 200 times thinner at the other side, where a slab of 0.05 m (k = 10)
/// makes 1000 W/m² that can go nowhere else: the surface they share comes to 400 K and the back of the slab to 402.5 K.
fn a_slab_behind_thin_cells() -> (Simple, Cht) {
    let (lf, ls) = (0.1, 0.05);
    let b = BlockMesh::new([20, 4, 3], [0.0; 3], [lf, WIDTH, DEPTH]).grading([1.0 / 200.0, 1.0, 1.0]);
    let mut flow = of_block(b, 300.0, 300.0);
    let mut cht = Cht::new(RHO_CP, 0);
    cht.add_solid(&mut flow, solid(lf, ls, [6, 5, 7], 10.0, 2e4, SolidBc::Adiabatic, 300.0), &[SHARED.into()]).unwrap();
    cht.start(&mut flow);
    (flow, cht)
}

/// Solved in turns the slab rises by what drives its heat through the first half cell, 0.13 K in an iteration here, and
/// has hundreds of them to go. In one system with the fluid it is there at once.
#[test]
fn thin_cells_at_a_wall_do_not_hold_the_solid_back() {
    let hottest = |joined: bool, n: usize| {
        let (mut flow, mut cht) = a_slab_behind_thin_cells();
        if joined {
            iterate_joined(&mut flow, &mut cht, n)
        } else {
            iterate(&mut flow, &mut cht, n)
        }
        cht.solids[0].t.cells.iter().copied().fold(0.0, f64::max)
    };
    let (turns, one) = (hottest(false, 20), hottest(true, 2));
    assert!(turns < 320.0, "{turns} K after 20 iterations in turns");
    assert!((one - 402.5).abs() < 1.0, "{one} K after two in one system");
    let settled = hottest(true, 12);
    assert!((settled - 402.5).abs() < 1e-6, "{settled} K after 12");
}

/// Where the temperature moves the flow the solids go a twentieth of the way in an iteration, and it is the way to the right
/// temperature. (Here nothing pulls on the fluid, so it stays at rest.)
#[test]
fn solids_go_a_share_of_the_way_where_the_temperature_moves_the_flow() {
    let (mut flow, mut cht) = a_slab_behind_thin_cells();
    flow.buoyancy = Some(crate::scalar::Buoyancy { gravity: [0.0; 3], terms: vec![] });
    let hottest = |cht: &Cht| cht.solids[0].t.cells.iter().copied().fold(0.0, f64::max);
    let mut left = 102.5;
    for n in [1, 9, 10, 30, 50] {
        iterate_joined(&mut flow, &mut cht, n);
        left *= 0.95f64.powi(n as i32);
        assert!((402.5 - hottest(&cht) - left).abs() < 0.2, "{} K short after {n} more, {left} by hand", 402.5 - hottest(&cht));
    }
    // a fluid that goes on changing leaves much more to solve than the heat of the solids, and does not hold them short
    for k in 0..300 {
        for (c, t) in flow.scalars[0].field.cells.iter_mut().enumerate() {
            *t += 5.0 * (((c + k) % 7) as f64 - 3.0);
        }
        iterate_joined(&mut flow, &mut cht, 1);
    }
    assert!((hottest(&cht) - 402.5).abs() < 0.02, "{} K", hottest(&cht));
}

/// What the two ways come to is the same to round-off: on faces that do not match, through solids that touch, with the
/// outside's conditions and a joint, and through a thin wall.
#[test]
fn one_system_gives_what_the_turns_settle_at() {
    let (lf, la, lb) = (0.1, 0.05, 0.03);
    let pair = || {
        let mut flow = fluid(lf, [10, 3, 2], 400.0, 300.0);
        let mut first = solid(lf, la, [7, 2, 3], 5.0, 1e4, INSULATED, 300.0);
        first.open(&["Block/back".into()]);
        let mut bcs = along().to_vec();
        bcs.push(("xmax", SolidBc::Convection { h: 50.0, ambient: 290.0 }));
        let second = block("Second", ([lf + la, 0.0, 0.0], [lf + la + lb, WIDTH, DEPTH]), [5, 4, 5], 2.0, 0.0, &bcs, 300.0);
        let mut cht = Cht::new(RHO_CP, 0);
        cht.add_solid(&mut flow, first, &[SHARED.into()]).unwrap();
        cht.add_solid(&mut flow, second, &[]).unwrap();
        cht.connect(&flow, &|_, _| 0.01).unwrap();
        cht.start(&mut flow);
        (flow, cht)
    };
    let wall = || {
        let mut flow = fluid(lf, [10, 2, 2], 400.0, 300.0);
        let mut cht = Cht::new(RHO_CP, 0);
        cht.add_thin_wall(&mut flow, "Wall", &[SHARED.into()], 0.005, 50.0, 3.6e6, 3e5, SolidBc::Convection { h: 20.0, ambient: 280.0 }, 300.0).unwrap();
        cht.start(&mut flow);
        (flow, cht)
    };
    let moving = || {
        let (mut flow, cht) = wall();
        // (nothing pulls on the fluid, so it stays at rest)
        flow.buoyancy = Some(crate::scalar::Buoyancy { gravity: [0.0; 3], terms: vec![] });
        (flow, cht)
    };
    let of = |(mut flow, mut cht): (Simple, Cht), joined: bool, n: usize| {
        if joined {
            iterate_joined(&mut flow, &mut cht, n)
        } else {
            iterate(&mut flow, &mut cht, n)
        }
        let inside = cht.solids.iter().flat_map(|s| s.t.cells.clone()).chain(cht.thin_walls.iter().flat_map(|w| w.t.clone()));
        [flow.scalars[0].field.cells.clone(), wall_temperatures(&flow), inside.collect()].concat()
    };
    let walls = of(wall(), false, 400);
    let all = [
        ("two solids", of(pair(), false, 600), of(pair(), true, 15)),
        ("a thin wall", walls.clone(), of(wall(), true, 15)),
        ("a thin wall whose heat moves the flow", walls, of(moving(), true, 15)),
    ];
    for (what, turns, one) in all {
        assert!(!turns.is_empty() && turns.len() == one.len());
        for (a, b) in turns.iter().zip(&one) {
            assert!((a - b).abs() < 1e-6, "{what}: {a} K in turns, {b} K in one system");
        }
    }
}

// ---- solids that touch each other ----

/// A solid called `name` in the box from `lo` to `hi` with `n` cells, its six sides the patches
/// "<name>/xmin" … "<name>/zmax", each with its condition in `bcs` or open to what touches it.
fn block(name: &str, (lo, hi): (V3, V3), n: [usize; 3], k: f64, source: f64, bcs: &[(&str, SolidBc)], start: f64) -> SolidRegion {
    let mut b = BlockMesh::new(n, lo, hi);
    let sides = ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"].map(|s| format!("{name}/{s}"));
    for (i, s) in sides.iter().enumerate() {
        b = b.side(i, s, PatchKind::Wall);
    }
    let given: Vec<(String, SolidBc)> = bcs.iter().map(|(s, bc)| (format!("{name}/{s}"), *bc)).collect();
    let open: Vec<String> = sides.iter().filter(|s| !given.iter().any(|(g, _)| g == *s)).cloned().collect();
    let mut s = SolidRegion::new(name, FvMesh::new(b.build().unwrap()), 2e6, [k; 3], source, start, &given).unwrap();
    s.open(&open);
    s
}

const INSULATED: SolidBc = SolidBc::Adiabatic;

/// The four sides along x of a slab that carry no heat.
fn along() -> [(&'static str, SolidBc); 4] {
    ["ymin", "ymax", "zmin", "zmax"].map(|s| (s, INSULATED))
}

/// Mean temperature and heat out (W) of patch `name` of solid `k`.
fn on_patch(cht: &Cht, k: usize, name: &str) -> (f64, f64) {
    let s = &cht.solids[k];
    let i = s.m.mesh.patches().iter().position(|p| p.name == name).unwrap();
    let ni = s.m.n_internal();
    let faces = s.boundary_heat(&[i]);
    let t = faces.iter().map(|(f, _)| s.t.boundary[f - ni]).sum::<f64>() / faces.len() as f64;
    (t, faces.iter().map(|x| x.1).sum())
}

#[test]
fn two_solids_in_series_have_the_exact_temperatures_and_the_jump_between_them() {
    // 0.1 m of fluid (k = 1) held at 400 K, 0.05 m of a first solid (k = 5), a joint of
    // R″ = 0.01 m²·K/W, 0.03 m of a second (k = 2), cooled by h = 50 to 290 K. No two meshes match.
    let (lf, la, lb, ka, kb, r, h) = (0.1, 0.05, 0.03, 5.0, 2.0, 0.01, 50.0);
    let mut flow = fluid(lf, [10, 3, 2], 400.0, 300.0);
    let first = {
        let mut s = solid(lf, la, [7, 2, 3], ka, 0.0, INSULATED, 300.0);
        s.open(&["Block/back".into()]);
        s
    };
    let mut bcs = along().to_vec();
    bcs.push(("xmax", SolidBc::Convection { h, ambient: 290.0 }));
    let x = lf + la;
    let second = block("Second", ([x, 0.0, 0.0], [x + lb, WIDTH, DEPTH]), [5, 4, 5], kb, 0.0, &bcs, 300.0);
    let mut cht = Cht::new(RHO_CP, 0);
    cht.add_solid(&mut flow, first, &[SHARED.into()]).unwrap();
    cht.add_solid(&mut flow, second, &[]).unwrap();
    let c = cht.connect(&flow, &|a, b| if (a, b) == ("Block", "Second") { r } else { panic!("{a} {b}") }).unwrap();
    assert_eq!(c.anew, [true, true]);
    assert_eq!(c.notes, ["solids Block and Second touch over 24.0 cm², with a contact resistance of 1.000e-2 m²·K/W"]);
    assert!((cht.contacts[0].area() - AREA).abs() < 1e-9 * AREA);
    cht.start(&mut flow);
    iterate(&mut flow, &mut cht, 400);
    let q = (400.0 - 290.0) / (lf + la / ka + r + lb / kb + 1.0 / h);
    let near = |what: &str, got: f64, want: f64, tolerance: f64| assert!((got - want).abs() < tolerance, "{what}: {got} against {want}");
    let t0 = 400.0 - q * lf;
    let t1 = t0 - q * la / ka;
    let t2 = t1 - q * r;
    for t in wall_temperatures(&flow) {
        near("the fluid's wall", t, t0, 1e-7);
    }
    near("the first solid's side of the joint", on_patch(&cht, 0, "Block/back").0, t1, 1e-7);
    near("the second's", on_patch(&cht, 1, "Second/xmin").0, t2, 1e-7);
    near("the cooled side", on_patch(&cht, 1, "Second/xmax").0, 290.0 + q / h, 1e-7);
    // one heat flow all the way through, and the same number on either side of the joint
    let w = q * AREA;
    near("through the joint", cht.contacts[0].heat_flow(), w, 1e-8 * w);
    near("out of the first solid", on_patch(&cht, 0, "Block/back").1, w, 1e-8 * w);
    near("into the second", on_patch(&cht, 1, "Second/xmin").1, -w, 1e-8 * w);
    near("out at the back", on_patch(&cht, 1, "Second/xmax").1, w, 1e-8 * w);
}

#[test]
fn two_halves_in_perfect_contact_are_one_solid() {
    // a bar with heat made in it, held at 300 K at one end and cooled on its far one, whole and in
    // two halves whose faces match: the same temperature in every cell, after one solve
    let (l, k, q) = (0.08, 3.0, 5e4);
    let cold = ("xmin", SolidBc::Temperature(300.0));
    let film = ("xmax", SolidBc::Convection { h: 20.0, ambient: 280.0 });
    let mut flow = fluid(0.01, [2, 1, 1], 300.0, 300.0);
    let mut run = |parts: Vec<SolidRegion>| {
        let mut cht = Cht::new(RHO_CP, 0);
        for s in parts {
            cht.add_solid(&mut flow, s, &[]).unwrap();
        }
        cht.connect(&flow, &|_, _| 0.0).unwrap();
        cht.start(&mut flow);
        cht.solve_solids(&flow);
        cht
    };
    let at = |x0: f64, x1: f64, n: usize, name: &str, end: &[(&str, SolidBc)]| {
        let bcs = [&along()[..], end].concat();
        block(name, ([1.0 + x0, 0.0, 0.0], [1.0 + x1, WIDTH, DEPTH]), [n, 4, 3], k, q, &bcs, 300.0)
    };
    let whole = run(vec![at(0.0, l, 16, "Bar", &[cold, film])]);
    let halves = run(vec![at(0.0, 0.5 * l, 8, "Left", &[cold]), at(0.5 * l, l, 8, "Right", &[film])]);
    assert!(whole.contacts.is_empty() && halves.contacts.len() == 1);
    assert_eq!(halves.contacts[0].overlap.pairs.len(), 12, "the faces match one to one");
    // (cells by x: the block's numbering runs along x first)
    let line = |s: &SolidRegion| s.t.cells.iter().take(s.m.n_cells() / 12).copied().collect::<Vec<_>>();
    let (one, two) = (line(&whole.solids[0]), [line(&halves.solids[0]), line(&halves.solids[1])].concat());
    assert_eq!(one.len(), two.len());
    for (a, b) in one.iter().zip(&two) {
        assert!((a - b).abs() < 1e-8, "{a} against {b}");
    }
    // the heat made leaves at the two ends
    let made = q * l * AREA;
    let out = on_patch(&halves, 0, "Left/xmin").1 + on_patch(&halves, 1, "Right/xmax").1;
    assert!((out / made - 1.0).abs() < 1e-9, "{out} W of {made} W");
}

#[test]
fn a_small_part_on_a_large_one_passes_its_heat_through_the_area_they_share() {
    // a chip of 20 × 20 mm that makes 8 W on a board of 60 × 40 mm, off its middle; the chip's
    // other sides are insulated and the board is held at 300 K underneath, so all 8 W cross the
    // joint. The chip's edges fall inside the board's cells.
    let (r, w) = (5e-4, 8.0);
    let chip_volume = 0.02 * 0.02 * 0.005;
    let closed = ["xmin", "xmax", "ymin", "ymax", "zmax"].map(|s| (s, INSULATED));
    let chip = block("Chip", ([1.012, 0.007, 0.01], [1.032, 0.027, 0.015]), [7, 7, 4], 100.0, w / chip_volume, &closed, 300.0);
    let sides = ["xmin", "xmax", "ymin", "ymax"].map(|s| (s, INSULATED));
    let board = block("Board", ([1.0, 0.0, 0.0], [1.06, 0.04, 0.01]), [22, 15, 5], 20.0, 0.0, &[&sides[..], &[("zmin", SolidBc::Temperature(300.0))]].concat(), 300.0);
    let mut flow = fluid(0.01, [2, 1, 1], 300.0, 300.0);
    let mut cht = Cht::new(RHO_CP, 0);
    // (the order they come in does not matter)
    cht.add_solid(&mut flow, board, &[]).unwrap();
    cht.add_solid(&mut flow, chip, &[]).unwrap();
    let c = cht.connect(&flow, &|_, _| r).unwrap();
    let area = cht.contacts[0].area();
    assert!((area / 4e-4 - 1.0).abs() < 0.01, "{area} m² against 4 cm²");
    // (the area is sampled: 4.0 cm² to three figures or nearly)
    let [touch, bare] = &c.notes[..] else { panic!("{:?}", c.notes) };
    assert!(touch.starts_with("solids Board and Chip touch over 4.0") && touch.ends_with(" cm², with a contact resistance of 5.000e-4 m²·K/W"), "{touch}");
    assert!(bare.starts_with("solid Board: 83% of its surface (20.0 cm²) touches neither"), "{bare}");
    cht.start(&mut flow);
    cht.solve_solids(&flow);
    assert!((cht.contacts[0].heat_flow() / -w - 1.0).abs() < 1e-9, "{} W from the board to the chip", cht.contacts[0].heat_flow());
    let (_, down) = on_patch(&cht, 0, "Board/zmin");
    assert!((down / w - 1.0).abs() < 1e-9, "{down} W");
    // the jump across the joint is the resistance's, over the area
    let (chip_side, _) = on_patch(&cht, 1, "Chip/zmin");
    let s = &cht.solids[0];
    let (ni, centres) = (s.m.n_internal(), s.m.mesh.face_centres());
    let under: Vec<f64> = s.m.mesh.patch("Board/zmax").unwrap().faces().filter(|&f| (centres[f][0] - 1.022).abs() < 0.009 && (centres[f][1] - 0.017).abs() < 0.009).map(|f| s.t.boundary[f - ni]).collect();
    let board_side = under.iter().sum::<f64>() / under.len() as f64;
    let jump = w * r / 4e-4;
    assert!((chip_side - board_side - jump).abs() < 0.06 * jump, "{chip_side} above {board_side}: {jump} K expected");
    // and the chip is hotter than anything else
    assert!(cht.solids[1].mean_temperature() > chip_side);
}

#[test]
fn an_insulating_joint_passes_no_heat_and_the_outside_condition_holds_where_nothing_touches() {
    // two blocks in a row between 400 K and convection to 300 K: with a joint that no heat
    // crosses, the first stays at 400 K and the second at 300 K
    let hot = ("xmin", SolidBc::Temperature(400.0));
    let first = block("Hot", ([1.0, 0.0, 0.0], [1.05, WIDTH, DEPTH]), [5, 3, 2], 10.0, 0.0, &[&along()[..], &[hot]].concat(), 350.0);
    // the second's far side has no condition of its own: it is the outside's
    let mut second = block("Cold", ([1.05, 0.0, 0.0], [1.1, WIDTH, DEPTH]), [4, 2, 3], 10.0, 0.0, &along(), 350.0);
    second.outside = SolidBc::Convection { h: 25.0, ambient: 300.0 };
    let mut flow = fluid(0.01, [2, 1, 1], 300.0, 300.0);
    let mut cht = Cht::new(RHO_CP, 0);
    cht.add_solid(&mut flow, first, &[]).unwrap();
    cht.add_solid(&mut flow, second, &[]).unwrap();
    let c = cht.connect(&flow, &|_, _| f64::INFINITY).unwrap();
    assert_eq!(c.notes, [
        "solids Hot and Cold touch over 24.0 cm², and no heat crosses there",
        "solid Cold: the condition for its outside holds on 50% of its surface (24.0 cm²)",
    ]);
    let run = |cht: &mut Cht, flow: &mut Simple| {
        cht.start(flow);
        for _ in 0..3 {
            cht.solve_solids(flow);
        }
    };
    run(&mut cht, &mut flow);
    assert_eq!(cht.contacts[0].heat_flow(), 0.0);
    for (k, t) in [(0, 400.0), (1, 300.0)] {
        assert!(cht.solids[k].t.cells.iter().all(|x| (x - t).abs() < 1e-8), "{:?}", cht.solids[k].t.cells);
    }
    // the same blocks in perfect contact: q = ΔT / (L/k + 1/h) all the way
    cht.connect(&flow, &|_, _| 0.0).unwrap();
    run(&mut cht, &mut flow);
    let w = 100.0 / (0.1 / 10.0 + 1.0 / 25.0) * AREA;
    for (what, got) in [("in", -on_patch(&cht, 0, "Hot/xmin").1), ("across", cht.contacts[0].heat_flow()), ("out", on_patch(&cht, 1, "Cold/xmax").1)] {
        assert!((got / w - 1.0).abs() < 1e-9, "{what}: {got} W against {w} W");
    }
}

#[test]
fn two_bodies_brought_together_meet_at_the_temperature_of_their_effusivities() {
    // two bodies too thick to feel their far ends, at 400 K and 300 K, brought together at t = 0:
    // the surface they share takes T = (e_a T_a + e_b T_b) / (e_a + e_b) at once and keeps it, with
    // e = √(k ρ c_p) (Incropera & DeWitt, §5.7, two semi-infinite solids in contact), and the heat
    // that has crossed grows as 2 √(t/π) ΔT e_a e_b / (e_a + e_b)
    let (l, n) = (0.05, 100);
    let (ka, kb): (f64, f64) = (40.0, 10.0);
    let mut flow = fluid(0.01, [2, 1, 1], 300.0, 300.0);
    let mut cht = Cht::new(RHO_CP, 0);
    let a = block("A", ([1.0 - l, 0.0, 0.0], [1.0, 0.01, 0.01]), [n, 1, 1], ka, 0.0, &[&along()[..], &[("xmin", INSULATED)]].concat(), 400.0);
    let b = block("B", ([1.0, 0.0, 0.0], [1.0 + l, 0.01, 0.01]), [n, 1, 1], kb, 0.0, &[&along()[..], &[("xmax", INSULATED)]].concat(), 300.0);
    let rho_cp = a.rho_cp;
    cht.add_solid(&mut flow, a, &[]).unwrap();
    cht.add_solid(&mut flow, b, &[]).unwrap();
    cht.connect(&flow, &|_, _| 0.0).unwrap();
    cht.start(&mut flow);
    // (α = 2e-5 and 5e-6 m²/s: 5 s reach 4 √(α t) = 40 mm into the first)
    let (dt, steps) = (0.05, 100);
    let mut crossed = 0.0;
    for _ in 0..steps {
        cht.begin_step(dt, TimeScheme::Euler);
        cht.solve_solids(&flow);
        crossed += cht.contacts[0].heat_flow() * dt;
    }
    let (ea, eb) = ((ka * rho_cp).sqrt(), (kb * rho_cp).sqrt());
    let exact = (ea * 400.0 + eb * 300.0) / (ea + eb);
    for (k, name) in [(0, "A/xmax"), (1, "B/xmin")] {
        let (t, _) = on_patch(&cht, k, name);
        assert!((t - exact).abs() < 0.05, "{name}: {t} K against {exact} K");
    }
    let t = dt * steps as f64;
    let heat = 2.0 * (t / std::f64::consts::PI).sqrt() * 100.0 * ea * eb / (ea + eb) * 1e-4;
    assert!((crossed / heat - 1.0).abs() < 0.02, "{crossed} J against {heat} J");
    // what left the one is in the other
    let content = |k: usize| cht.solids[k].rho_cp * cht.solids[k].mean_temperature() * l * 1e-4;
    let (lost, gained) = (rho_cp * 400.0 * l * 1e-4 - content(0), content(1) - rho_cp * 300.0 * l * 1e-4);
    assert!((lost / crossed - 1.0).abs() < 1e-6 && (gained / crossed - 1.0).abs() < 1e-6, "{lost} J, {gained} J, {crossed} J");
}

/// A part that stands on a floor has the ends of the floor's prism layers on its foot, a dozen thin faces under each of the
/// others. The cells inside it go by the faces that most of its surface has, and not by those.
#[test]
fn the_cells_of_a_solid_go_by_most_of_its_surface() {
    let mut side = BlockMesh { grading: [1.0, 1.0, 200.0], ..BlockMesh::new([6, 1, 16], [0.0; 3], [0.03, 0.01, 0.01]) };
    side.sides[2] = ("Chip/front".into(), side.sides[2].1);
    let m = side.build().unwrap();
    let size = case::face_size(&m, "Chip").unwrap();
    assert!((3.0e-3..3.5e-3).contains(&size), "{size}");
    // (one by one half of them are no wider than this)
    let mut all: Vec<f64> = m.patch("Chip/front").unwrap().faces().map(|f| norm(m.face_areas()[f]).sqrt()).collect();
    all.sort_by(f64::total_cmp);
    assert!(all[all.len() / 2] < 1.3e-3, "{all:?}");
    assert_eq!(case::face_size(&m, "Board"), None);
}

/// A plate with one fin, thinner than the cells that would do for the plate: the mesh for the heat inside has the fin,
/// and where cells of your own are too large for it the run says so.
#[test]
fn a_fin_is_in_the_solids_mesh_or_the_run_says_that_it_is_not() {
    let (l, across, tops) = (0.03, [0.0, 0.01425, 0.01575, 0.03], [0.003, 0.015, 0.003]);
    let mut tris: Vec<[V3; 3]> = vec![];
    let mut quad = |a: V3, b: V3, c: V3, d: V3| tris.extend([[a, b, c], [a, c, d]]);
    for (side, top) in across.windows(2).zip(tops) {
        let (a, b) = (side[0], side[1]);
        quad([0.0, a, 0.0], [0.0, b, 0.0], [l, b, 0.0], [l, a, 0.0]);
        quad([0.0, a, top], [l, a, top], [l, b, top], [0.0, b, top]);
        for (c, d) in [(0.0, 0.003), (0.003, top)].into_iter().filter(|(c, d)| d > c) {
            quad([0.0, a, c], [0.0, a, d], [0.0, b, d], [0.0, b, c]);
            quad([l, a, c], [l, b, c], [l, b, d], [l, a, d]);
        }
    }
    for (y, c, d) in [(across[0], 0.0, 0.003), (across[1], 0.003, 0.015)] {
        quad([0.0, y, c], [l, y, c], [l, y, d], [0.0, y, d]);
    }
    for (y, c, d) in [(across[2], 0.003, 0.015), (across[3], 0.0, 0.003)] {
        quad([0.0, y, c], [0.0, y, d], [l, y, d], [l, y, c]);
    }
    let fluid = BlockMesh::new([1; 3], [-0.1; 3], [0.1; 3]).build().unwrap();
    let mesh = |size: Option<f64>| {
        let mut setup = fluidcraft_case::setup::Setup::default();
        let sink = fluidcraft_case::solid::Solid::part("Sink", "Sink", "Aluminium");
        setup.solids.add(fluidcraft_case::solid::Solid { cell_size: size, ..sink });
        let (meshes, notes) = case::mesh_solids(&setup, case::SolidMeshes::Surfaces(vec![("Sink/surface".into(), tris.clone())]), &fluid).unwrap();
        assert!(meshes.len() == 1 && meshes[0].0 == "Sink");
        (meshes[0].1.volume(), notes)
    };
    let whole = 0.03 * 0.03 * 0.003 + 0.03 * 0.0015 * 0.012;
    let (volume, notes) = mesh(None);
    assert!((volume / whole - 1.0).abs() < 1e-9 && notes.len() == 1, "{volume} of {whole} m3, {notes:?}");
    let (volume, notes) = mesh(Some(0.004));
    assert!(
        volume < 0.9 * whole && notes.iter().any(|n| n.starts_with("solid Sink: 2") && n.contains("% of the solid's surface has no cells behind it")),
        "{volume} of {whole} m3, {notes:?}"
    );
}
