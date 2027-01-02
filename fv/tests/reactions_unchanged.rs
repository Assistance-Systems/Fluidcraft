// SPDX-License-Identifier: AGPL-3.0-or-later
//! Gas-mixture runs without reactions are unchanged, bit for bit, by the reacting-flow model:
//! fingerprints of species runs through the case contract (a transient laminar room with a
//! methane and CO2 mixture coming in, and a steady k-ε channel of methane into nitrogen and
//! oxygen, the mixture a methane flame burns in) taken with the code before reactions went in.

mod golden;

use fluidcraft_case::setup::Setup;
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
    // (for the skin friction coefficient), shown since these fingerprints were taken, are left
    // out: the solver works them out from the same state, the time step and the wall shear on
    // the boundary faces, which stays in
    for info in f.names(0).into_iter().filter(|i| i.name != "Courant number" && i.name != "Wall shear stress") {
        eat(&f.cell_values(0, &info.name).unwrap());
    }
    // (less what it shows on the faces for reports, which it works out from the same state)
    for info in f.boundary_names(0).into_iter().filter(|i| !golden::for_reports(&i.name)) {
        eat(&f.boundary_values(0, &info.name).unwrap());
    }
    h
}

fn mesh(nx: usize, ny: usize, size: [f64; 2], kinds: [PatchKind; 4]) -> PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], size, 0.1).side(0, "xmin", kinds[0]).side(1, "xmax", kinds[1]).side(2, "bottom", kinds[2]).side(3, "top", kinds[3]).build().unwrap()
}

fn setup(physics: Value, boundaries: Value) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Box", "physics": "Gas",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap();
    s.resolve();
    s
}

/// A laminar room, transient: a methane and CO2 mixture comes in warm at the left, leaves at
/// the right.
fn room() -> u64 {
    let physics = json!({"name": "Gas", "phases": {"type": "single", "material": "Air"}, "time": "transient", "turbulence": "laminar",
                         "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                         "density": {"type": "ideal_gas"}, "energy": {"initial_temperature": 293.15},
                         "species": {"components": [{"gas": "ch4"}, {"gas": "co2", "initial": 0.001}]}});
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0],
         "thermal": {"type": "temperature", "value": 330.0}, "species": [{"gas": "ch4", "mass_fraction": 0.05}, {"gas": "co2", "mass_fraction": 0.02}]},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]);
    let s = setup(physics, boundaries);
    let mut solver = FvSolver::new(&s, "Box", mesh(12, 6, [1.2, 0.6], [PatchKind::Patch, PatchKind::Patch, PatchKind::Wall, PatchKind::Wall])).unwrap();
    for _ in 0..3 {
        step_coupled(&mut solver, &mut [], 0.05, 6, 0.0).unwrap();
    }
    fingerprint(&solver)
}

/// A steady k-ε channel: methane into nitrogen with oxygen (the mixture of a methane flame,
/// without its reactions).
fn channel() -> u64 {
    let physics = json!({"name": "Gas", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": "standard_k_epsilon",
                         "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]},
                         "density": {"type": "ideal_gas"}, "energy": {"initial_temperature": 300.0},
                         "species": {"carrier": "n2", "components": [{"gas": "ch4"}, {"gas": "o2", "initial": 0.233}, {"gas": "co2"}, {"gas": "h2o"}]}});
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 2.0, "direction": [1.0, 0.0, 0.0],
         "species": [{"gas": "ch4", "mass_fraction": 0.3}, {"gas": "o2", "mass_fraction": 0.16}]},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]);
    let s = setup(physics, boundaries);
    let mut solver = FvSolver::new(&s, "Box", mesh(16, 6, [1.6, 0.3], [PatchKind::Patch, PatchKind::Patch, PatchKind::Wall, PatchKind::Wall])).unwrap();
    for _ in 0..15 {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap();
    }
    fingerprint(&solver)
}

fn fingerprints() -> [u64; 2] {
    [room(), channel()]
}

/// Computed with the code before reactions went in (8cb925e), on the reference machine's floating
/// point (see `golden/mod.rs`).
///
/// The channel is turbulent with a density that varies: its turbulence model now takes the
/// molecular viscosity of each cell (mu/rho of the mixture), not one reference value, so its
/// fingerprint was renewed with the local-viscosity change. The laminar room is untouched. The
/// channel was taken again on 2026-12-23, when the ε equation of its standard k-ε model took the k
/// just solved (it was 6523626640501148257), and when its eddy viscosity got a bound where the strain
/// is strong (16715669686988764550). Both were taken again on 2026-12-24, when the reported wall
/// shear stress and y+ took the density and the viscosity of the gas at the wall (they were
/// 2335355248016412054 and 4675330955460890367): every other field was the same to the last bit.
/// Both were taken again on 2026-12-25 (they were 3083309240518612892 and 10433456524506585036). The
/// room, in time, when the face fluxes took in what the iterations of a step hold back, and kept what
/// they have over the interpolated velocity for a time that goes by the flow and not by the step: in
/// its first steps the speed along the wall moved by up to 6 % and the one across it, 0.07 m/s at
/// most, by up to 24 %. In the channel every field is the same within 10⁻¹³ of itself.
/// Both were taken again on 2027-01-01 (they were 10544580390898226892 and 12942246693303819281),
/// when the pressure on a wall came to count what the gas beside it does, and a gas that weighs
/// came to be held by the pressure through the faces of its cells: the pressure moved by up to 3 %,
/// and everything else by less than 0.7 %.
const BEFORE: [u64; 2] = [18189661673048785048, 11848287556140744807];

/// Species runs without reactions give the same results as before, bit for bit.
#[test]
fn species_runs_without_reactions_are_unchanged_bit_for_bit() {
    let now = fingerprints();
    println!("fingerprints: {now:?}");
    golden::check("species runs without reactions", now, BEFORE, fingerprints);
}
