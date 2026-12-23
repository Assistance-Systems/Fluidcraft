// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solid parts that touch each other, through the solver contract: set up with the case's
//! commands, meshed one by one from their own surfaces, and solved together with the fluid,
//! against exact results for solids in series with a contact resistance between them (Incropera &
//! DeWitt, *Fundamentals of Heat and Mass Transfer*, §3.1.4 contact resistance, §3.3.1 radial
//! conduction).

use fluidcraft_case::setup::{Energy, Setup, SetupEdit, ThermalBc};
use fluidcraft_case::solid::{HeatSource, Joint, Solid, SolidBc, SolidProperties};
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::cht::case::SolidMeshes;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, V3};
use serde_json::json;
use std::f64::consts::PI;

/// The gap of still fluid (k = 1 W/(m·K)) and its cross-section, m.
const GAP: f64 = 0.1;
const WIDTH: f64 = 0.06;
const DEPTH: f64 = 0.04;
const AREA: f64 = WIDTH * DEPTH;

/// Still fluid in a gap held at 400 K on one side (x = 0), with the solid parts `parts` (name,
/// surfaces, conductivity in W/(m·K)).
fn setup(time: &str, parts: &[(&str, &[&str], f64)]) -> Setup {
    let list: Vec<_> = parts.iter().map(|(name, surfaces, _)| json!({"name": name, "file": "part.stl", "scale": 1.0, "surfaces": surfaces})).collect();
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Still fluid", "density": 1000.0, "viscosity": 1.0,
                       "thermal": {"specific_heat": 1.0, "conductivity": 1.0, "expansion": 3e-3}}],
        "physics": [{"name": "Still", "phases": {"type": "single", "material": "Still fluid"}, "time": time,
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Gap", "physics": "Still",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Hot", "surfaces": ["hot"], "type": "wall"},
                        {"name": "Sides", "surfaces": ["sides"], "type": "wall"}]}],
        "parts": list
    }))
    .unwrap();
    s.apply(SetupEdit::SetEnergy { physics: "Still".into(), energy: Some(Energy::at(300.0)) }).unwrap();
    s.apply(SetupEdit::SetBoundaryThermal { region: "Gap".into(), name: "Hot".into(), thermal: Some(ThermalBc::Temperature { value: 400.0 }) }).unwrap();
    for (name, _, k) in parts {
        s.apply(SetupEdit::AddSolid { solid: Solid::part(name, name, "Copper") }).unwrap();
        s.apply(SetupEdit::SetSolidMaterial { name: name.to_string(), material: "Test solid".into(), properties: Some(SolidProperties::new(2000.0, 1000.0, *k)) }).unwrap();
    }
    s
}

/// Set the condition of a solid's surface, or of its outside when none is named.
fn hold(s: &mut Setup, solid: &str, surface: Option<&str>, condition: SolidBc) {
    let name = solid.to_string();
    s.apply(match surface {
        Some(x) => SetupEdit::SetSolidBoundary { name, surfaces: vec![format!("{solid}/{x}")], condition: Some(condition) },
        None => SetupEdit::SetSolidOutside { name, condition: Some(condition) },
    })
    .unwrap();
}

fn join(s: &mut Setup, a: &str, b: &str, joint: Joint) {
    s.apply(SetupEdit::SetSolidContact { solids: [a.into(), b.into()], contact: Some(joint) }).unwrap();
}

/// The gap's mesh, 10 × 3 × 2 cells; its far side (x = 0.1 m) is the surface `far`.
fn gap(far: &str) -> fluidcraft_mesh::PolyMesh {
    let mut b = BlockMesh::new([10, 3, 2], [0.0; 3], [GAP, WIDTH, DEPTH]).side(0, "hot", PatchKind::Wall).side(1, far, PatchKind::Wall);
    for k in 2..6 {
        b = b.side(k, "sides", PatchKind::Wall);
    }
    b.build().unwrap()
}

/// The surfaces of a box between `lo` and `hi` as triangles: "front" (low x), "back" and "sides".
fn box_surfaces(part: &str, lo: V3, hi: V3) -> Vec<(String, Vec<[V3; 3]>)> {
    let p = |i: usize| [0, 1, 2].map(|a| if i >> a & 1 == 0 { lo[a] } else { hi[a] });
    let quad = |q: [usize; 4]| [[p(q[0]), p(q[1]), p(q[2])], [p(q[0]), p(q[2]), p(q[3])]];
    let sides = [[0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]].into_iter().flat_map(quad).collect();
    vec![(format!("{part}/front"), quad([0, 4, 6, 2]).to_vec()), (format!("{part}/back"), quad([1, 3, 7, 5]).to_vec()), (format!("{part}/sides"), sides)]
}

const BOX: &[&str] = &["front", "back", "sides"];

fn heat(s: &FvSolver, surface: &str) -> f64 {
    let quantity = ReportQuantity::SurfaceAverage { field: "Heat flow".into(), surface: surface.into(), component: 0 };
    s.sample(&[ReportSpec { id: "q".into(), quantity }])[0].value
}

fn run(s: &mut FvSolver, iterations: usize) {
    for _ in 0..iterations {
        step_coupled(s, &mut [], 1.0, 1, 0.0).unwrap();
    }
}

#[test]
fn two_parts_with_paste_between_them_conduct_the_exact_heat() {
    // still fluid, a block, a layer of paste, a heat sink and the convection behind it, all in
    // series: q = ΔT / Σ R. The two parts are meshed one by one from their own surfaces.
    let (chip, sink, h) = ((0.03, 5.0), (0.05, 20.0), 50.0);
    let paste = Joint::Layer { thickness: 2e-4, conductivity: 0.01 };
    let mut st = setup("steady", &[("Chip", BOX, chip.1), ("Sink", BOX, sink.1)]);
    hold(&mut st, "Sink", Some("back"), SolidBc::Convection { coefficient: h, ambient: 290.0 });
    join(&mut st, "Sink", "Chip", paste);
    let wrong: Vec<String> = st.issues().into_iter().filter(|i| i.rule.starts_with("solid")).map(|i| i.message).collect();
    assert!(wrong.is_empty(), "{wrong:?}");
    let (x1, x2) = (GAP + chip.0, GAP + chip.0 + sink.0);
    let surfaces = [box_surfaces("Chip", [GAP, 0.0, 0.0], [x1, WIDTH, DEPTH]), box_surfaces("Sink", [x1, 0.0, 0.0], [x2, WIDTH, DEPTH])].concat();
    let mut s = FvSolver::with_solids(&st, "Gap", gap("Chip/front"), SolidMeshes::Surfaces(surfaces)).unwrap();
    let notes = s.solid_notes().join("\n");
    assert!(notes.contains("solids Chip and Sink touch over 24.0 cm², with a contact resistance of 2.000e-2 m²·K/W"), "{notes}");
    // (what lies between them is no surface without a use, as it would be for a part alone)
    assert!(!notes.contains("is not in the fluid mesh"), "{notes}");
    run(&mut s, 600);
    let q = (400.0 - 290.0) / (GAP + chip.0 / chip.1 + paste.resistance() + sink.0 / sink.1 + 1.0 / h);
    for (surface, expected) in [("Chip/front", -q * AREA), ("Chip/back", q * AREA), ("Sink/front", -q * AREA), ("Sink/back", q * AREA)] {
        let got = heat(&s, surface);
        assert!((got / expected - 1.0).abs() < 1e-6, "{surface}: {got} W against {expected} W");
    }
    let c = &s.cht().unwrap().contacts[0];
    let [(_, chip_side), (_, sink_side)] = c.sides(&s.cht().unwrap().solids);
    let exact = 400.0 - q * (GAP + chip.0 / chip.1);
    assert!((chip_side - exact).abs() < 1e-5 && (chip_side - sink_side - q * paste.resistance()).abs() < 1e-5, "{chip_side} K and {sink_side} K against {exact} K");
    // what the run says of it at the end
    let said = s.report_lines().join("\n");
    let w = q * AREA;
    assert!(said.contains(&format!("Solid Chip: {:.4} W into the fluid, {w:.4} W to Sink", -w)), "{said}");
    assert!(said.contains(&format!("Contact between Chip and Sink: {chip_side:.2} K on Chip and {sink_side:.2} K on Sink, a step of {:.2} K over 24.0 cm²", q * paste.resistance())), "{said}");
}

/// The surfaces of a tube around the z axis at (1, 0), from `inner` to `outer` radius (m) and 20 mm
/// long, each circle a polygon of `n` corners turned by `turn` rad: "inside", "outside", "ends".
fn tube(part: &str, inner: f64, outer: f64, n: usize, turn: f64) -> Vec<(String, Vec<[V3; 3]>)> {
    let at = |r: f64, i: usize, z: f64| {
        let a = turn + 2.0 * PI * i as f64 / n as f64;
        [1.0 + r * a.cos(), r * a.sin(), z]
    };
    let quad = |a: V3, b: V3, c: V3, d: V3| [[a, b, c], [a, c, d]];
    let (mut inside, mut outside, mut ends) = (vec![], vec![], vec![]);
    let l = LENGTH;
    for i in 0..n {
        let j = (i + 1) % n;
        inside.extend(quad(at(inner, i, 0.0), at(inner, i, l), at(inner, j, l), at(inner, j, 0.0)));
        outside.extend(quad(at(outer, i, 0.0), at(outer, j, 0.0), at(outer, j, l), at(outer, i, l)));
        ends.extend(quad(at(inner, i, 0.0), at(inner, j, 0.0), at(outer, j, 0.0), at(outer, i, 0.0)));
        ends.extend(quad(at(inner, i, l), at(outer, i, l), at(outer, j, l), at(inner, j, l)));
    }
    vec![(format!("{part}/inside"), inside), (format!("{part}/outside"), outside), (format!("{part}/ends"), ends)]
}

const LENGTH: f64 = 0.02;
const TUBE: &[&str] = &["inside", "outside", "ends"];

#[test]
fn lagging_on_a_pipe_touches_it_all_the_way_round() {
    // a pipe held at 400 K inside with a layer around it that is cooled from outside: radial
    // conduction through both and the joint between them. The two are drawn with circles of a
    // different number of corners, so their surfaces lie up to 40 µm apart.
    let r = [0.020, 0.024, 0.030];
    let (pipe, layer, h) = (15.0, 25.0, 2000.0);
    for joint in [Joint::Resistance { value: 3e-4 }, Joint::Perfect] {
        let mut st = setup("steady", &[("Pipe", TUBE, pipe), ("Lagging", TUBE, layer)]);
        hold(&mut st, "Pipe", Some("inside"), SolidBc::Temperature { value: 400.0 });
        hold(&mut st, "Pipe", Some("ends"), SolidBc::Adiabatic);
        hold(&mut st, "Lagging", Some("ends"), SolidBc::Adiabatic);
        hold(&mut st, "Lagging", None, SolidBc::Convection { coefficient: h, ambient: 300.0 });
        join(&mut st, "Pipe", "Lagging", joint);
        for name in ["Pipe", "Lagging"] {
            st.solids.0.iter_mut().find(|s| s.name == name).unwrap().cell_size = Some(1e-3);
        }
        let surfaces = [tube("Pipe", r[0], r[1], 48, 0.0), tube("Lagging", r[1], r[2], 60, 0.03)].concat();
        let mut s = FvSolver::with_solids(&st, "Gap", gap("sides"), SolidMeshes::Surfaces(surfaces)).unwrap();
        run(&mut s, 10);
        let cht = s.cht().unwrap();
        let sum = (r[1] / r[0]).ln() / pipe + joint.resistance() / r[1] + (r[2] / r[1]).ln() / layer + 1.0 / (h * r[2]);
        let exact = 2.0 * PI * LENGTH * 100.0 / sum;
        let q = cht.contacts[0].heat_flow();
        assert!((q / exact - 1.0).abs() < 0.01, "{joint:?}: {q} W against {exact} W");
        // the shared surface is found whole, and nothing of it is left bare
        let shared = 2.0 * PI * r[1] * LENGTH;
        let area = cht.contacts[0].area();
        assert!((area / shared - 1.0).abs() < 0.01, "{area} m² against {shared} m²");
        // what comes in inside goes across the joint and out
        let (into, out) = (-heat(&s, "Pipe/inside"), heat(&s, "Lagging/outside"));
        assert!((into / q - 1.0).abs() < 1e-6 && (out / q - 1.0).abs() < 1e-6, "{into} W in, {q} W across, {out} W out");
    }
}

#[test]
fn heat_with_nowhere_to_go_stops_a_steady_run_before_it_starts() {
    let chip = || box_surfaces("Chip", [1.0, 0.0, 0.0], [1.01, 0.01, 0.01]);
    let board = |x: f64| box_surfaces("Board", [x, 0.0, 0.0], [x + 0.01, 0.01, 0.01]);
    let make = |time: &str, x: f64, change: &dyn Fn(&mut Setup)| {
        let mut st = setup(time, &[("Chip", BOX, 10.0), ("Board", BOX, 10.0)]);
        st.apply(SetupEdit::SetSolidHeatSource { name: "Chip".into(), heat_source: Some(HeatSource::Total { value: 2.0 }) }).unwrap();
        change(&mut st);
        FvSolver::with_solids(&st, "Gap", gap("sides"), SolidMeshes::Surfaces([chip(), board(x)].concat()))
    };
    // the chip touches the board, and neither touches anything else
    let e = make("steady", 1.01, &|_| {}).err().unwrap();
    assert!(e.message.contains("solids Chip, Board touch each other, take up 2.0000 W") && e.message.contains("solid.outside"), "{e}");
    // apart, it is the chip alone
    let e = make("steady", 1.05, &|_| {}).err().unwrap();
    assert!(e.message.contains("solid Chip takes up 2.0000 W"), "{e}");
    // in time it warms, and with a way out for the board there is a steady state
    assert!(make("transient", 1.01, &|_| {}).is_ok());
    let cooled = |st: &mut Setup| hold(st, "Board", None, SolidBc::Temperature { value: 300.0 });
    let mut s = make("steady", 1.01, &cooled).unwrap();
    run(&mut s, 3);
    assert!((s.cht().unwrap().contacts[0].heat_flow() / 2.0 - 1.0).abs() < 1e-9);
    // a joint between solids that touch nowhere is said to do nothing
    let far = |st: &mut Setup| {
        cooled(st);
        hold(st, "Chip", None, SolidBc::Temperature { value: 300.0 });
        join(st, "Chip", "Board", Joint::Insulated);
    };
    let s = make("steady", 1.05, &far).unwrap();
    assert!(s.solid_notes().iter().any(|n| n.contains("solids Chip and Board are given a contact, but they touch nowhere")), "{:?}", s.solid_notes());
}
