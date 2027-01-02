// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs without temperature-dependent properties are unchanged, bit for bit, by them:
//! fingerprints of heat runs through the case contract (a steady laminar air channel between
//! hot walls, a steady k-ω SST water channel heated from below with buoyancy, a transient
//! ideal-gas room of air with a warm inflow, a transient gas mixture with hydrogen along a hot
//! wall, and the first steps of a laminar methane flame) taken with the code before the
//! property laws and mixture-averaged transport went in (e2959fb).

mod golden;

use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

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
    eat(&s.flow.flux);
    h
}

fn mesh(nx: usize, ny: usize, size: [f64; 2], kinds: [PatchKind; 4]) -> PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], size, 0.1).side(0, "xmin", kinds[0]).side(1, "xmax", kinds[1]).side(2, "bottom", kinds[2]).side(3, "top", kinds[3]).build().unwrap()
}

const CHANNEL: [PatchKind; 4] = [PatchKind::Patch, PatchKind::Patch, PatchKind::Wall, PatchKind::Wall];

fn setup(physics: Value, boundaries: Value) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Box", "physics": "Fluid",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap();
    s.resolve();
    s
}

/// Air at 300 K flows between walls at 400 K, laminar and steady, at constant density.
fn air_channel() -> u64 {
    let physics = json!({"name": "Fluid", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": "laminar",
                         "initial": {"type": "uniform", "velocity": [0.2, 0.0, 0.0]}, "energy": {"initial_temperature": 300.0}});
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": 300.0}},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall", "thermal": {"type": "temperature", "value": 400.0}}]);
    let mut solver = FvSolver::new(&setup(physics, boundaries), "Box", mesh(20, 8, [0.2, 0.02], CHANNEL)).unwrap();
    for _ in 0..25 {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap();
    }
    fingerprint(&solver)
}

/// Water at 293 K in a k-ω SST channel heated from below (20 kW/m²), with buoyancy.
fn water_channel() -> u64 {
    let physics = json!({"name": "Fluid", "phases": {"type": "single", "material": "Water"}, "time": "steady", "turbulence": "k_omega_sst",
                         "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.5, 0.0, 0.0]},
                         "energy": {"initial_temperature": 293.0, "buoyancy": true}});
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0]},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Heater", "surfaces": ["bottom"], "type": "wall", "thermal": {"type": "heat_flux", "value": 20000.0}},
        {"name": "Top", "surfaces": ["top"], "type": "wall"}]);
    let mut solver = FvSolver::new(&setup(physics, boundaries), "Box", mesh(16, 8, [0.4, 0.04], CHANNEL)).unwrap();
    for _ in 0..15 {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap();
    }
    fingerprint(&solver)
}

/// A transient ideal-gas room of air (Sutherland viscosity) with a warm inflow at 350 K.
fn gas_room() -> u64 {
    let physics = json!({"name": "Fluid", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                         "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                         "density": {"type": "ideal_gas"}, "energy": {"initial_temperature": 293.15}});
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": 350.0}},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]);
    let mut solver = FvSolver::new(&setup(physics, boundaries), "Box", mesh(12, 6, [1.2, 0.6], CHANNEL)).unwrap();
    for _ in 0..3 {
        step_coupled(&mut solver, &mut [], 0.05, 6, 0.0).unwrap();
    }
    fingerprint(&solver)
}

/// A transient mixture of hydrogen and CO2 in air along a wall at 380 K.
fn hydrogen_room() -> u64 {
    let physics = json!({"name": "Fluid", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                         "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                         "density": {"type": "ideal_gas"}, "energy": {"initial_temperature": 293.15},
                         "species": {"components": [{"gas": "h2"}, {"gas": "co2", "initial": 0.001}]}});
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0],
         "species": [{"gas": "h2", "mass_fraction": 0.01}, {"gas": "co2", "mass_fraction": 0.02}]},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Hot", "surfaces": ["bottom"], "type": "wall", "thermal": {"type": "temperature", "value": 380.0}},
        {"name": "Top", "surfaces": ["top"], "type": "wall"}]);
    let mut solver = FvSolver::new(&setup(physics, boundaries), "Box", mesh(12, 6, [1.2, 0.6], CHANNEL)).unwrap();
    for _ in 0..3 {
        step_coupled(&mut solver, &mut [], 0.05, 6, 0.0).unwrap();
    }
    fingerprint(&solver)
}

/// The first steps of a laminar premixed methane flame lit at the open end of a short tube
/// (the library's one-step methane, the solver's constant transport).
fn flame() -> u64 {
    let (wf, wo) = (0.016_042_46, 0.031_998_8);
    let o2 = fluidcraft_case::combustion::thermo::air_oxygen();
    let yf = 1.0 / (1.0 + 2.0 * wo / wf / o2);
    let yo = (1.0 - yf) * o2;
    let physics = json!({"name": "Fluid", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                         "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "density": {"type": "ideal_gas"},
                         "energy": {"initial_temperature": 300.0},
                         "species": {"carrier": "n2", "components": [{"gas": "ch4", "initial": yf}, {"gas": "o2", "initial": yo}, {"gas": "co2"}, {"gas": "h2o"}]}});
    let boundaries = json!([
        {"name": "Closed end", "surfaces": ["xmin"], "type": "wall"},
        {"name": "Open end", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}]);
    let mut s = setup(physics, boundaries);
    s.apply(SetupEdit::PresetReactions { physics: "Fluid".into(), mechanism: "methane_1step".into(), rate: None }).unwrap();
    let zone = json!({"name": "Spark", "shape": {"type": "box", "min": [0.003, -1.0, -1.0], "max": [1.0, 1.0, 1.0]}, "temperature": 2300.0, "duration": 1e-3});
    s.apply(SetupEdit::SetIgnition { physics: "Fluid".into(), ignition: serde_json::from_value(zone).unwrap() }).unwrap();
    let m = mesh(40, 1, [0.004, 1e-3], [PatchKind::Wall, PatchKind::Patch, PatchKind::Symmetry, PatchKind::Symmetry]);
    let mut solver = FvSolver::new(&s, "Box", m).unwrap();
    for _ in 0..6 {
        step_coupled(&mut solver, &mut [], 2e-4, 4, 1e-9).unwrap();
    }
    fingerprint(&solver)
}

fn fingerprints() -> [u64; 5] {
    [air_channel(), water_channel(), gas_room(), hydrogen_room(), flame()]
}

/// Computed with the code before the property laws went in (e2959fb), on the reference machine's
/// floating point (see `golden/mod.rs`), except the second, a k-ω SST run: SST takes the cell mean of its ω sources next to
/// walls since 2026-12-19, so it was taken again then (it was 15503844074848305491).
///
/// Four were taken again on 2026-12-24. The heated air channel (it was 2711830152941486357) and the
/// flame (9656374551968991348), when the temperature and the gas shares were kept between what is
/// round them (`ops::transport_bounded`): the flame's highest temperature went from 2533.8 to 2534.3 K.
/// The two gas rooms (9489749684806049088 and 2167131811447994513), when the reported wall shear
/// stress and y+ took the density of the gas at the wall: every other field was the same to the last bit.
/// All five were taken again on 2026-12-25 (they were 13904430077441532103, 12260524105602420604,
/// 14848340323612726532, 3453577037839020625 and 10722980573781049804). The last three, in time, when the
/// face fluxes took in what the iterations of a step hold back, and kept what they have over the
/// interpolated velocity for a time that goes by the flow and not by the step: in the first steps of the
/// two gas rooms the speed along the wall moved by up to 6 % and the one across it, 0.08 m/s at most, by
/// up to 28 %; the speeds of the flame moved by up to 9 %. In the first two every field is the same
/// within 10⁻¹³ of itself.
/// The flame was taken once more that day (it was 2099270869205557168), when the time term of its velocity took
/// the densities that go with its continuity equation (`VariableDensity::time_densities`): its pressure moved by
/// 0.3 % and its speed by 0.14 %, all other fields stayed within 10⁻¹¹ of themselves.
/// All five were taken again on 2027-01-01 (they were 3938849603023576969, 8203115532954604383,
/// 15007752752951659444, 631363552074649956 and 16610481074052893285), when the pressure on a wall came to
/// count what the fluid beside it does, a steady run came to be held back by a time step of its own, what
/// weighs came to be held by the pressure through the faces of its cells, and what comes in through an opening
/// came from still surroundings. In the air and the water channel the friction on the walls and the pressure
/// moved by up to 4 %, the speed by up to 2.4 and 0.8 %; in the two gas rooms the pressure by up to 3 % and the
/// speed by 0.6 %; in the flame, which draws gas in through the open end when the spark goes out, by up to 7
/// and 6 %. After sixty times as many steps the channels are within 3 % of what they were then, the speeds of
/// the gas rooms within 8 % (root mean squares), and the burnt gas is at rest in both.
const BEFORE: [u64; 5] = [17411615056230609866, 14336598774321376061, 4344314344273865411, 11604482989311624157, 6134073946667160961];

/// Runs with constant properties (and the gas runs with their built-in laws) give the same
/// results as before, bit for bit.
#[test]
fn runs_without_property_laws_are_unchanged_bit_for_bit() {
    let now = fingerprints();
    println!("fingerprints: {now:?}");
    golden::check("runs without property laws", now, BEFORE, fingerprints);
}
