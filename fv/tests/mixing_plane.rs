// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mixing planes (fluidcraft_fv::mixing): an annulus about z cut across at z = LEN into two
//! blocks that are not joined, the upstream one ending in `rotor_out`, the downstream one
//! starting at `stator_in`. The exchange passes an axisymmetric swirling flow unchanged, conserves
//! the mass of every band to round-off (also between rows of different pitch), makes a
//! non-uniform inflow uniform round the circumference with the same band fluxes, and lets no flow
//! come back with a speed that the pressure behind the plane has not given it; the case runs end
//! to end; a glued interface is the old one, bit for bit.
use fluidcraft_case::mixing::{InterfaceSide, MixingAveraging};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::mixing::{Axis, BandLayout, MixingPlane, Spec};
use fluidcraft_fv::scalar::ScalarSpec;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::geom::norm;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::f64::consts::TAU;

const R1: f64 = 1.0;
const R2: f64 = 2.0;
const LEN: f64 = 0.5;
const NAMES: [&str; 8] = ["inlet", "rotor_out", "stator_in", "outlet", "rotor_hub", "stator_hub", "casing", "sides"];

/// One block of the annulus: `nt` cells round over `sector` radians from angle `t0` (a whole
/// ring when `sector` is 2π), `nr` across from R1 to R2, `nz` along z. The casing is turned by `lean`
/// (radians) against the hub, as the sides between twisted blades are, and every other corner on it lies
/// the share `dent` of its radius further in, as on a casing of coarse facets.
#[derive(Clone, Copy)]
struct Block {
    nt: usize,
    nr: usize,
    nz: usize,
    t0: f64,
    sector: f64,
    lean: f64,
    dent: f64,
}

fn ring(nt: usize, nr: usize, t0: f64) -> Block {
    Block { nt, nr, nz: 3, t0, sector: TAU, lean: 0.0, dent: 0.0 }
}

/// The two blocks, the upstream one from z = 0 to LEN and the downstream one from LEN to 2 LEN.
fn stage(blocks: [Block; 2]) -> PolyMesh {
    let mut points = Vec::new();
    let mut cells = Vec::new();
    let mut second = 0;
    for (k, b) in blocks.into_iter().enumerate() {
        let base = points.len();
        if k == 1 {
            second = base;
        }
        let whole = (b.sector - TAU).abs() < 1e-12;
        let columns = if whole { b.nt } else { b.nt + 1 };
        let id = |i: usize, j: usize, z: usize| base + i + (b.nr + 1) * (j % columns + columns * z);
        for z in 0..=b.nz {
            for j in 0..columns {
                for i in 0..=b.nr {
                    let share = i as f64 / b.nr as f64;
                    let casing = if j % 2 == 1 { R2 * (1.0 - b.dent) } else { R2 };
                    let (r, t) = (R1 + (casing - R1) * share, b.t0 + b.sector * j as f64 / b.nt as f64 + b.lean * share);
                    points.push([r * t.cos(), r * t.sin(), LEN * (k as f64 + z as f64 / b.nz as f64)]);
                }
            }
        }
        for z in 0..b.nz {
            for j in 0..b.nt {
                for i in 0..b.nr {
                    let c =
                        [id(i, j, z), id(i + 1, j, z), id(i + 1, j + 1, z), id(i, j + 1, z), id(i, j, z + 1), id(i + 1, j, z + 1), id(i + 1, j + 1, z + 1), id(i, j + 1, z + 1)];
                    cells.push(hex_faces(&c));
                }
            }
        }
    }
    let specs: Vec<PatchSpec> =
        NAMES.iter().map(|&n| PatchSpec::new(n, if n.contains("hub") || n == "casing" || n == "sides" { PatchKind::Wall } else { PatchKind::Patch })).collect();
    build(points, &cells, &specs, |f, p| {
        let r = |q: &V3| q[0].hypot(q[1]);
        let at = |v: f64| p.iter().all(|q| (r(q) - v).abs() < 1e-9);
        let end = |z: f64| p.iter().all(|q| (q[2] - z).abs() < 1e-12);
        let upstream = f[0] < second;
        match () {
            _ if end(0.0) => 0,
            _ if end(LEN) && upstream => 1,
            _ if end(LEN) => 2,
            _ if end(2.0 * LEN) => 3,
            _ if at(R1) && upstream => 4,
            _ if at(R1) => 5,
            _ if at(R2) => 6,
            _ => 7,
        }
    })
    .unwrap()
}

/// The boundaries of a stage that `inlet` flows into, the plane's sides as the solver gives them:
/// an outlet upstream, an inlet downstream.
fn boundaries(inlet: FlowBc) -> Vec<(&'static str, FlowBc)> {
    let mut bcs = vec![("inlet", inlet), ("rotor_out", FlowBc::Outlet(0.0)), ("stator_in", FlowBc::inlet(|_| [0.0; 3])), ("outlet", FlowBc::Outlet(0.0))];
    bcs.extend(["rotor_hub", "stator_hub", "casing", "sides"].map(|n| (n, FlowBc::Wall([0.0; 3]))));
    bcs
}

/// The flow on `mesh`, with k-ω SST and a passive scalar.
fn flow_on(mesh: PolyMesh) -> Simple {
    let mut flow = Simple::new(FvMesh::new(mesh), &boundaries(FlowBc::inlet(|_| [0.0, 0.0, 1.0])), Settings::default()).unwrap();
    flow.enable_sst(0.01, 10.0);
    flow.add_scalar(ScalarSpec::passive("dye", 1e-9, 0.0)).unwrap();
    flow
}

fn radius(x: V3) -> f64 {
    x[0].hypot(x[1])
}

/// Velocity of axial speed `ax(x)` and swirl `sw(x)` (u_θ) at `x`.
fn swirling(x: V3, ax: f64, sw: f64) -> V3 {
    let r = radius(x);
    [-sw * x[1] / r, sw * x[0] / r, ax]
}

/// Give the flow cell values from `u`, `p`, `k`, `omega` and the dye `c` (functions of the
/// position), and its zero-gradient boundaries the values next to them.
fn set_fields(flow: &mut Simple, u: impl Fn(V3) -> V3, p: impl Fn(V3) -> f64, k: impl Fn(V3) -> f64, omega: impl Fn(V3) -> f64, c: impl Fn(V3) -> f64) {
    let cc = flow.m.mesh.cell_centres().to_vec();
    flow.set_velocity(&u);
    for (i, x) in cc.iter().enumerate() {
        flow.p.cells[i] = p(*x);
        flow.scalars[0].field.cells[i] = c(*x);
    }
    flow.p.update_boundary(&flow.m, None);
    flow.scalars[0].field.update_boundary(&flow.m, None);
    let t = flow.turbulence.as_mut().unwrap();
    for f in t.model.fields_mut() {
        let g: &dyn Fn(V3) -> f64 = if f.name == "k" { &k } else { &omega };
        for (i, x) in cc.iter().enumerate() {
            f.cells[i] = g(*x);
        }
        f.update_boundary(&flow.m, None);
    }
}

fn plane(flow: &Simple, averaging: MixingAveraging) -> MixingPlane {
    let spec = Spec {
        name: "Stage",
        upstream: &["rotor_out".to_string()],
        downstream: &["stator_in".to_string()],
        axis: Axis::new([0.0; 3], [0.0, 0.0, 1.0]).unwrap(),
        bands: None,
        averaging,
    };
    MixingPlane::new(&flow.m, &spec).unwrap()
}

fn faces(flow: &Simple, patch: &str) -> Vec<usize> {
    flow.m.mesh.patch(patch).unwrap().faces().collect()
}

#[test]
fn an_axisymmetric_swirling_flow_passes_the_plane_unchanged() {
    // the same rings on both sides, the downstream one turned by half a cell
    let mut flow = flow_on(stage([ring(24, 4, 0.0), ring(24, 4, TAU / 48.0)]));
    let ax = |x: V3| 1.0 + 0.5 * (radius(x) - R1);
    let sw = |x: V3| 0.8 * radius(x) + 0.3 / radius(x);
    let p = |x: V3| 2.0 + radius(x).powi(2);
    let k = |x: V3| 0.01 * (1.0 + radius(x));
    let omega = |x: V3| 10.0 + radius(x);
    let c = |x: V3| 3.0 - radius(x);
    set_fields(&mut flow, |x| swirling(x, ax(x), sw(x)), p, k, omega, c);
    let mut mp = plane(&flow, MixingAveraging::Mass);
    // four rings across: at least ten bands asked for, merged to one ring each
    assert_eq!((mp.raw_bands, mp.bands, mp.layout), (10, 4, BandLayout::Radial));
    assert_eq!((mp.upstream.coverage, mp.downstream.coverage), (1.0, 1.0));
    mp.update(&mut flow);
    let (ni, fc) = (flow.m.n_internal(), flow.m.mesh.face_centres().to_vec());
    let close = |a: f64, b: f64, what: &str, x: V3| assert!((a - b).abs() < 1e-12 * (1.0 + b.abs()), "{what} at {x:?}: {a} against {b}");
    for f in faces(&flow, "stator_in") {
        let x = fc[f];
        let u = swirling(x, ax(x), sw(x));
        for (d, ud) in u.iter().enumerate() {
            close(flow.u[d].boundary[f - ni], *ud, "velocity", x);
        }
        close(flow.scalars[0].field.boundary[f - ni], c(x), "dye", x);
        for t in flow.turbulence.as_ref().unwrap().model.fields() {
            close(t.boundary[f - ni], if t.name == "k" { k(x) } else { omega(x) }, &t.name, x);
        }
    }
    for f in faces(&flow, "rotor_out") {
        close(flow.p.boundary[f - ni], p(fc[f]), "pressure", fc[f]);
    }
    let s = mp.summary(&flow, 1000.0);
    assert!(s.imbalance < 1e-10, "{s:?}");
    // one ring per band, the same on both sides: nothing to mix out, no loss
    assert!((s.total_pressure_up - s.mixed_out_up).abs() < 1e-9 * s.total_pressure_up.abs(), "{s:?}");
    assert!(s.mixing_loss().abs() < 1e-9 * s.total_pressure_up.abs(), "{s:?}");
    // the next iteration leaves that pressure as it is: behind the plane is the next row, not an opening to still air at a pressure of zero
    let wrote: Vec<f64> = faces(&flow, "rotor_out").iter().map(|f| flow.p.boundary[f - ni]).collect();
    flow.iterate();
    let has: Vec<f64> = faces(&flow, "rotor_out").iter().map(|f| flow.p.boundary[f - ni]).collect();
    assert_eq!(wrote, has);
}

/// A flow that changes round the circumference, everywhere downstream through the plane.
fn uneven(flow: &mut Simple) {
    let th = |x: V3| x[1].atan2(x[0]);
    set_fields(
        flow,
        |x| {
            let mut u = swirling(x, 1.0 + 0.3 * (3.0 * th(x)).cos() + 0.2 * radius(x), 0.5 + 0.2 * (2.0 * th(x)).sin());
            u[0] += 0.1 * x[0] / radius(x); // a little radial flow
            u[1] += 0.1 * x[1] / radius(x);
            u
        },
        |x| 1.0 + 0.4 * th(x).sin(),
        |x| 0.02 + 0.01 * th(x).cos(),
        |x| 12.0 + 3.0 * (2.0 * th(x)).cos(),
        |x| 1.0 + 0.5 * th(x).cos() * radius(x),
    );
}

/// Each band's flow through each side, m³/s (positive downstream), and its band.
fn band_sums(flow: &Simple, mp: &MixingPlane) -> (Vec<f64>, Vec<f64>) {
    let (mut up, mut down) = (vec![0.0; mp.bands], vec![0.0; mp.bands]);
    for (i, &f) in mp.upstream.faces.iter().enumerate() {
        up[mp.upstream.band[i]] += flow.flux[f];
    }
    for (i, &f) in mp.downstream.faces.iter().enumerate() {
        down[mp.downstream.band[i]] -= flow.flux[f];
    }
    (up, down)
}

#[test]
fn every_band_keeps_its_mass_to_round_off_also_between_rows_of_different_pitch() {
    // 40 cells round and 4 across upstream, 32 and 3 downstream, turned
    let mut flow = flow_on(stage([ring(40, 4, 0.0), ring(32, 3, 0.1)]));
    uneven(&mut flow);
    let mut mp = plane(&flow, MixingAveraging::Mass);
    assert_eq!(mp.bands, 3, "the bands are merged until each has faces on both sides");
    assert!(mp.upstream.band.iter().chain(&mp.downstream.band).all(|b| *b < 3));
    mp.update(&mut flow);
    let (up, down) = band_sums(&flow, &mp);
    for b in 0..3 {
        assert!(up[b] > 0.0 && (down[b] - up[b]).abs() < 1e-13 * up[b], "band {b}: {} in, {} out", down[b], up[b]);
    }
    // the inlet faces carry it: a fresh iteration takes these fluxes as they are
    let ni = flow.m.n_internal();
    let sf = flow.m.mesh.face_areas();
    for f in faces(&flow, "stator_in") {
        let u: V3 = [0, 1, 2].map(|d| flow.u[d].boundary[f - ni]);
        let un = u[0] * sf[f][0] + u[1] * sf[f][1] + u[2] * sf[f][2];
        assert!((un - flow.flux[f]).abs() < 1e-15 * (1.0 + un.abs()));
    }
    assert!(mp.summary(&flow, 1.0).imbalance < 1e-10);
    // one passage of five upstream, of seven downstream: the downstream band takes 5/7 of the
    // upstream band's flow, and the same flow over the whole circumference; so it does when the
    // passages' sides lean, one way upstream and the other downstream
    for lean in [0.0, 0.4] {
        let pitch = |nt: usize, n: usize, lean: f64| Block { nt, nr: 3, nz: 2, t0: 0.3, sector: TAU / n as f64, lean, dent: 0.0 };
        let mut flow = flow_on(stage([pitch(8, 5, 0.5 * lean), pitch(6, 7, -lean)]));
        uneven(&mut flow);
        let mut mp = plane(&flow, MixingAveraging::Mass);
        assert!((mp.upstream.coverage - 0.2).abs() < 1e-12 && (mp.downstream.coverage - 1.0 / 7.0).abs() < 1e-12, "{} and {}", mp.upstream.coverage, mp.downstream.coverage);
        mp.update(&mut flow);
        let (up, down) = band_sums(&flow, &mp);
        for b in 0..mp.bands {
            assert!((down[b] - up[b] * 5.0 / 7.0).abs() < 1e-12 * up[b], "band {b}: {} in, {} out", down[b], up[b]);
        }
        let s = mp.summary(&flow, 1.0);
        assert!(s.imbalance < 1e-9 && (s.mass_flow[0] - 5.0 * up.iter().sum::<f64>()).abs() < 1e-12, "{s:?}");
    }
    // a whole ring is a whole ring, however uneven its casing is
    let flow = flow_on(stage([Block { dent: 0.03, ..ring(24, 4, 0.0) }, ring(20, 4, 0.05)]));
    let mp = plane(&flow, MixingAveraging::Mass);
    assert_eq!((mp.upstream.coverage, mp.downstream.coverage), (1.0, 1.0));
}

#[test]
fn a_non_uniform_inflow_leaves_the_plane_uniform_round_the_circumference() {
    let mut flow = flow_on(stage([ring(40, 4, 0.0), ring(32, 3, 0.1)]));
    uneven(&mut flow);
    let mut mp = plane(&flow, MixingAveraging::Mass);
    mp.update(&mut flow);
    let (ni, fc) = (flow.m.n_internal(), flow.m.mesh.face_centres().to_vec());
    let swirl = |flow: &Simple, f: usize| {
        let x = fc[f];
        let r = radius(x);
        r * (-flow.u[0].boundary[f - ni] * x[1] / r + flow.u[1].boundary[f - ni] * x[0] / r)
    };
    let k_of = |flow: &Simple, f: usize| flow.turbulence.as_ref().unwrap().model.fields()[0].boundary[f - ni];
    // the upstream side's fluxes of dye, angular momentum and k, band by band (all of it flows out)
    let mut fluxes_up = vec![[0.0; 3]; mp.bands];
    for (i, &f) in mp.upstream.faces.iter().enumerate() {
        let fl = flow.flux[f];
        assert!(fl > 0.0);
        let b = mp.upstream.band[i];
        fluxes_up[b][0] += fl * flow.scalars[0].field.boundary[f - ni];
        fluxes_up[b][1] += fl * swirl(&flow, f);
        fluxes_up[b][2] += fl * k_of(&flow, f);
    }
    let mut fluxes_down = vec![[0.0; 3]; mp.bands];
    // in each band: one through-flow velocity, one radial velocity, one r u_θ, one dye
    let mut seen: Vec<Option<[f64; 4]>> = vec![None; mp.bands];
    for (i, &f) in mp.downstream.faces.iter().enumerate() {
        let b = mp.downstream.band[i];
        let x = fc[f];
        let r = radius(x);
        let u: V3 = [0, 1, 2].map(|d| flow.u[d].boundary[f - ni]);
        let v = [u[2], (u[0] * x[0] + u[1] * x[1]) / r, swirl(&flow, f), flow.scalars[0].field.boundary[f - ni]];
        match seen[b] {
            None => seen[b] = Some(v),
            Some(w) => (0..4).for_each(|j| assert!((v[j] - w[j]).abs() < 1e-12 * (1.0 + w[j].abs()), "band {b}, quantity {j}: {} against {}", v[j], w[j])),
        }
        let fl = -flow.flux[f];
        fluxes_down[b][0] += fl * v[3];
        fluxes_down[b][1] += fl * v[2];
        fluxes_down[b][2] += fl * k_of(&flow, f);
    }
    // the same band fluxes: mass (above), dye, angular momentum and turbulence
    for b in 0..mp.bands {
        for j in 0..3 {
            let (a, d) = (fluxes_up[b][j], fluxes_down[b][j]);
            assert!((a - d).abs() < 1e-12 * a.abs().max(1e-12), "band {b}, flux {j}: {a} up, {d} down");
        }
    }
    let s = mp.summary(&flow, 1000.0);
    // mixing the wakes out loses total pressure: the mixed-out value lies below the mass average
    assert!(s.mixed_out_up < s.total_pressure_up, "{s:?}");
}

#[test]
fn flow_that_comes_back_through_the_plane_has_taken_its_speed_from_the_pressure_behind_it() {
    // a jet through a part of the inlet draws along the fluid beside it, and more comes in through the plane
    let jet = FlowBc::inlet(|x| [0.0, 0.0, if x[0] > 0.8 { 3.0 } else { 0.02 }]);
    let mut flow = Simple::new(FvMesh::new(stage([ring(24, 4, 0.0), ring(20, 4, 0.05)])), &boundaries(jet), Settings { nu: 0.01, ..Settings::default() }).unwrap();
    let mut mp = plane(&flow, MixingAveraging::Mass);
    for _ in 0..200 {
        mp.update(&mut flow);
        flow.iterate();
    }
    mp.update(&mut flow);
    let ni = flow.m.n_internal();
    let area = |f: usize| norm(flow.m.mesh.face_areas()[f]);
    let mut behind = vec![[0.0; 2]; mp.bands];
    for (&f, &b) in mp.downstream.faces.iter().zip(&mp.downstream.band) {
        behind[b][0] += area(f) * flow.p.boundary[f - ni];
        behind[b][1] += area(f);
    }
    let mut fastest = 0.0f64;
    for (&f, &b) in mp.upstream.faces.iter().zip(&mp.upstream.band) {
        let back = (-flow.flux[f] / area(f)).max(0.0);
        let left = behind[b][0] / behind[b][1] - 0.5 * back * back;
        let p = flow.p.boundary[f - ni];
        assert!((p - left).abs() < 1e-5, "face {f}: {p} where {left} is left at {back} back through the plane");
        fastest = fastest.max(back);
    }
    println!("it comes back at up to {fastest:.3}");
    assert!(fastest > 0.1, "{fastest}");
}

/// A stage case: the rotor (zone "Rotor", turning about z at 30 rpm, its hub with it) upstream,
/// the stator downstream, the interface "Stage" between them with `kind` (None: glued).
fn case(kind: Option<serde_json::Value>, time: &str, mode: &str, inlet_first: bool) -> Setup {
    let (inlet, outlet) = if inlet_first { ("inlet", "outlet") } else { ("outlet", "inlet") };
    let mut interface = json!({"name": "Stage", "side_a": ["rotor_out"], "side_b": ["stator_in"]});
    if let Some(k) = kind {
        interface["kind"] = k;
    }
    serde_json::from_value(json!({
        "materials": [{"name": "Oil", "density": 1000.0, "viscosity": 100.0}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": time,
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Gap", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": [inlet], "type": "inlet", "speed": 1.0, "direction": [0.0, 0.0, if inlet_first { 1.0 } else { -1.0 }]},
                        {"name": "Outlet", "surfaces": [outlet], "type": "outlet", "pressure": 0.0},
                        {"name": "Hub", "surfaces": ["rotor_hub"], "type": "wall", "motion": {"type": "with_zone", "zone": "Rotor"}},
                        {"name": "Walls", "surfaces": ["stator_hub", "casing", "sides"], "type": "wall"}],
                     "interfaces": [interface],
                     "zones": [{"name": "Rotor", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.25], "axis": [0.0, 0.0, 1.0], "radius": 2.5, "length": LEN},
                                "model": {"type": "rotating", "rpm": 30.0, "mode": mode}}]}]
    }))
    .unwrap()
}

fn mixing() -> Option<serde_json::Value> {
    Some(json!({"type": "mixing_plane"}))
}

#[test]
fn a_stage_with_a_mixing_plane_runs_and_reports_the_plane() {
    let mut s = FvSolver::new(&case(mixing(), "steady", "frozen_rotor", true), "Gap", stage([ring(24, 4, 0.0), ring(20, 4, 0.05)])).unwrap();
    for _ in 0..30 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let line = s.report_lines().into_iter().find(|l| l.starts_with("mixing plane Stage: ")).expect("the plane's note");
    println!("{line}");
    assert!(line.contains("4 radial bands, mass-averaged"), "{line}");
    let imbalance: f64 = line.split("mass imbalance ").nth(1).and_then(|t| t.split(' ').next()).and_then(|v| v.parse().ok()).unwrap();
    assert!(imbalance < 0.01, "{line}");
    // the flow got through: about 1000 kg/m³ · 1 m/s · 3π/4·… over the ring's area
    let area = std::f64::consts::PI * (R2 * R2 - R1 * R1);
    let flow: f64 = line.split(": ").nth(1).and_then(|t| t.split(' ').next()).and_then(|v| v.parse().ok()).unwrap();
    assert!((flow / (1000.0 * area) - 1.0).abs() < 0.02, "{line}");
    // the notes say which side turns and how the upstream side was found
    let sides = s.report_lines().into_iter().find(|l| l.starts_with("mixing plane Stage: ") && l.contains(" is upstream ")).expect("which side turns");
    assert_eq!(sides, "mixing plane Stage: side A turns with zone Rotor, side B stands still; side A is upstream (from the inlets)");
    // the bands are a face field, and a cell field of the cells along the plane that scenes draw
    let fields = s.fields();
    let bands = fields.boundary_values(0, "Mixing plane band").expect("the band field");
    let numbered: Vec<f64> = bands.iter().copied().filter(|v| v.is_finite()).collect();
    assert_eq!(numbered.len(), 24 * 4 + 20 * 4);
    assert!(numbered.iter().all(|b| (1.0..=4.0).contains(b)));
    let cells = fields.cell_values(0, "Mixing plane band").expect("the band cell field");
    let numbered: Vec<f64> = cells.iter().copied().filter(|v| v.is_finite()).collect();
    assert_eq!(numbered.len(), 24 * 4 + 20 * 4);
    assert!(numbered.iter().all(|b| (1.0..=4.0).contains(b)));
    assert!(s.flow.u[2].cells.iter().all(|v| v.is_finite()));
}

#[test]
fn the_upstream_side_is_found_from_the_inlets() {
    let mesh = stage([ring(12, 2, 0.0), ring(12, 2, 0.1)]);
    for (inlet_first, side) in [(true, InterfaceSide::SideA), (false, InterfaceSide::SideB)] {
        let setup = case(mixing(), "steady", "frozen_rotor", inlet_first);
        let reg = setup.regions.by_name("Gap").unwrap();
        let phys = setup.physics.by_name("Flow").unwrap();
        let plan = fluidcraft_fv::mixing::case::plan(reg, phys, "regions/Gap", &mesh).unwrap().unwrap();
        let p = &plan.planes[0];
        assert_eq!((p.upstream_side, p.found), (side, "from the inlets"));
        // the rotor's side turns, and gives the axis
        assert_eq!((p.zone.as_str(), p.turning), ("Rotor", Some(InterfaceSide::SideA)));
        assert!(plan.flow_bc("rotor_out").is_some() && plan.flow_bc("casing").is_none());
    }
}

#[test]
fn a_mixing_plane_is_refused_in_a_run_through_time_beside_a_sliding_mesh_or_without_a_rotor() {
    let mesh = || stage([ring(12, 2, 0.0), ring(12, 2, 0.1)]);
    let message = |setup: Setup| match FvSolver::new(&setup, "Gap", mesh()) {
        Ok(_) => panic!("built"),
        Err(e) => (e.message, e.node.map(|n| n.0), e.hint.unwrap_or_default()),
    };
    let (m, node, hint) = message(case(mixing(), "transient", "frozen_rotor", true));
    assert!(m.contains("steady") && node.as_deref() == Some("regions/Gap/interfaces/Stage") && hint.contains("steady"), "{m}");
    let (m, _, hint) = message(case(mixing(), "transient", "sliding_mesh", true));
    assert!(m.contains("sliding mesh") && hint.contains("glue"), "{m}");
    let mut setup = case(mixing(), "steady", "frozen_rotor", true);
    setup.regions.0[0].zones.0.clear();
    setup.regions.0[0].boundaries.0[2].motion = None;
    let (m, _, hint) = message(setup);
    assert!(m.contains("no rotating zone") && hint.contains("rotating zone"), "{m}");
}

#[test]
fn a_glued_interface_is_the_old_one_bit_for_bit() {
    // the same rings on both sides: the interface glues face to face
    let run = |kind: Option<serde_json::Value>| {
        let mut s = FvSolver::new(&case(kind, "steady", "frozen_rotor", true), "Gap", stage([ring(16, 2, 0.0), ring(16, 2, 0.0)])).unwrap();
        for _ in 0..5 {
            step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
        }
        let mut v: Vec<u64> = s.flow.flux.iter().map(|x| x.to_bits()).collect();
        v.extend(s.flow.p.cells.iter().chain(&s.flow.u[2].cells).map(|x| x.to_bits()));
        (v, s.report_lines())
    };
    let (old, lines) = run(None);
    let (glued, _) = run(Some(json!({"type": "glued"})));
    assert!(old == glued, "a case that names the glued kind runs as one from before the kind existed");
    assert!(lines.iter().all(|l| !l.starts_with("mixing plane")), "{lines:?}");
}
