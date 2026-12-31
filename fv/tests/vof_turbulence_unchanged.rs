// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs that do not use scale-resolving turbulence with a free surface are unchanged by it, bit
//! for bit: a fingerprint of a few steps of laminar, k-ω SST and k-ε free-surface runs on a tiny
//! sloshing box (the solver driven directly, as before), and of single-phase LES and DES runs
//! through the case contract, taken with the code before the free-surface LES, DES and SAS went
//! in (590aace).
//!
//! The fingerprints are compared where the maths library gives the bits of the machine they were
//! taken on. Elsewhere two runs must give the same fingerprint (see `golden`).

mod golden;

use fluidcraft_case::scale_resolving::{DesVariant, ScaleResolving};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::FieldSource;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// FNV-1a over the bits of every cell and boundary field the solver shows.
fn fingerprint(f: &dyn FieldSource) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    // the Courant number and the wall shear stress, shown since main grew them, and the flow on
    // the boundary faces (velocity, pressure, mass flux), are worked out from the same state
    for info in f.names(0).into_iter().filter(|i| i.name != "Courant number" && i.name != "Wall shear stress") {
        eat(&f.cell_values(0, &info.name).unwrap());
    }
    for info in f.boundary_names(0).into_iter().filter(|i| !["Velocity", "Pressure", "Mass flux"].contains(&i.name.as_str())) {
        eat(&f.boundary_values(0, &info.name).unwrap());
    }
    h
}

/// A closed box 1 × 0.5 × 1 m of 6 × 3 × 6 cells with the water in a tilted layer: it sloshes.
fn sloshing_box() -> TwoPhase {
    let mesh = BlockMesh::new([6, 3, 6], [0.0; 3], [1.0, 0.5, 1.0])
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "walls", PatchKind::Wall)
        .side(5, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let settings = Settings { gravity: [0.0, 0.0, -9.81], ..Default::default() };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &[("walls", FreeSurfaceBc::Wall([0.0; 3]))], settings).unwrap();
    s.set_water(|x| x[2] < 0.5 + 0.15 * (x[0] - 0.5));
    s
}

fn free_surface_run(model: Option<Model>) -> u64 {
    let mut s = sloshing_box();
    if let Some(m) = model {
        let inflow = Inflow::from_intensity(1.0, 0.01, 10.0, 1e-6);
        s.enable_turbulence(m, WallTreatment::AllYPlus, inflow, &[]).unwrap();
    }
    for _ in 0..6 {
        s.step(0.01);
    }
    fingerprint(&s)
}

fn free_surface_fingerprints() -> [u64; 4] {
    [
        free_surface_run(None),
        free_surface_run(Some(Model::KOmegaSst)),
        free_surface_run(Some(Model::StandardKEpsilon { kato_launder: false })),
        free_surface_run(Some(Model::SpalartAllmaras)),
    ]
}

/// A channel 2 × 0.5 × 0.5 m of 10 × 6 × 4 cells: inflow at x = 0, walls at y = 0 and 0.5.
fn channel_mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new([10, 6, 4], [0.0; 3], [2.0, 0.5, 0.5])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "sides", PatchKind::Symmetry)
        .side(5, "sides", PatchKind::Symmetry)
        .build()
        .unwrap()
}

fn single_phase(turbulence: &str, sr: ScaleResolving) -> u64 {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.8e-5}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": "transient",
                     "turbulence": turbulence, "gravity": null,
                     "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["walls"], "type": "wall"},
                        {"name": "Sides", "surfaces": ["sides"], "type": "symmetry"}]}]
    }))
    .unwrap();
    s.physics.0[0].scale_resolving = Some(sr);
    let mut f = FvSolver::new(&s, "Channel", channel_mesh()).unwrap();
    let cc = f.flow.m.mesh.cell_centres().to_vec();
    for (c, x) in cc.iter().enumerate() {
        let (a, b) = (std::f64::consts::TAU * x[0], std::f64::consts::TAU * 2.0 * x[2]);
        f.flow.u[1].cells[c] += 0.2 * a.sin() * b.cos();
        f.flow.u[2].cells[c] += 0.2 * a.cos() * b.sin();
    }
    let dt = f.max_dt().unwrap();
    for _ in 0..3 {
        step_coupled(&mut f, &mut [], dt, 8, 0.0).unwrap();
    }
    fingerprint(&f)
}

fn single_phase_fingerprints() -> [u64; 2] {
    let mut les = ScaleResolving::default();
    les.statistics_start.set(0.0);
    let des = ScaleResolving { des: DesVariant::Iddes, ..les.clone() };
    [single_phase("les", les), single_phase("des", des)]
}

/// Fingerprints of the free-surface runs (laminar, k-ω SST, standard k-ε, Spalart–Allmaras) and
/// of the single-phase LES and DES runs, taken with the code of 590aace; the three runs with a
/// turbulence model were taken again with main's code (4ee1275, which had changed them since)
/// and are what that code gives without this change, bit for bit. The single-phase LES run (the first of the two) was taken
/// again on 2026-12-18, when LES took plain central differencing for the momentum (it had the bounded central scheme; the
/// fingerprint was 15019799377622011511), and so was the DES run next to it (the central part of the DES blend took plain central
/// differencing the same day; its fingerprint was 1249142572405273255). The DES run (SST-based) was taken again on 2026-12-19,
/// when SST took the cell mean of its ω sources next to walls (it was 15774676072941407687); the LES run and the free-surface runs
/// kept theirs. The standard k-ε run was taken again on 2026-12-23, when its ε equation took the k just solved (it was
/// 18346296027929684980), and when its eddy viscosity got a bound where the strain is strong (12907208695134548847). The three
/// free-surface runs with a turbulence model were taken again on 2026-12-30, when their equations, which are solved once in a time
/// step, lost the under-relaxation that let 0.7 of the step's change through (`turbulence_in_time.rs`; they were
/// 1900854215124468151, 14956452617115342197 and 8414627380272684379). The laminar run kept its own. All four were taken once
/// more the same day, when a cell beside a wall took the part of its velocity that goes across the wall from the fluxes
/// (`vof_walls.rs`; they were 8340304120269663875, 4915598935251267098, 8699246205463775601 and 1730400080189534113): the
/// velocities moved by 2 % of themselves (1.8e-3 of 7.9e-2 m/s, root mean squares), all of it across the walls in the cells
/// beside them, the fraction of water by 5e-7 at most and the eddy viscosity by 1 % of its largest. And a third time that
/// day, when a face between water and air took each fluid's share of the way between the centres, and the water of every cell
/// its own weight (`vof_faces.rs`; they were 17334751584332523958, 13888585096050642412, 10623907805064509968 and
/// 10858439316747167251): the velocities moved by 0.017 of 0.061 m/s in the water and by 0.042 of 0.093 m/s in the air (root
/// mean squares), and the fraction of water by 0.009 at most. And on 2026-12-31, when what convection takes to the faces left
/// out the fall to the speed of the walls (`vof_walls.rs`; they were 13026618324387122123, 8131301598182302262,
/// 12014738600390812398 and 7066112283285202646): the velocities moved by 0.1 %, and the fraction of water by 5e-6 at most.
const FREE_SURFACE: [u64; 4] = [3122826707649928235, 18019789320758501350, 1966775462375092987, 9697681746831136651];
/// Both single-phase runs were taken again on 2026-12-25, when a symmetry plane and a slip wall got a speed of exactly zero across
/// them (they were 14912676454829817282 and 1405604731108888392): they had let 0.1 m/s through the planes. The four free-surface
/// runs kept theirs. They were taken again on 2026-12-26 (6532032028895837025 and 9007741303746021651), when the step that such a
/// run picks went by the middle size of a cell and those round it: on this even mesh that is the same size but for the last of its
/// sixteen digits, and every field is the same within 2e-13 of its largest value.
const SINGLE_PHASE: [u64; 2] = [14121502210417282000, 2659573173935348134];

#[test]
fn free_surface_runs_without_scale_resolving_turbulence_are_unchanged_bit_for_bit() {
    let now = free_surface_fingerprints();
    println!("free surface fingerprints: {now:?}");
    golden::check("free-surface runs", now, FREE_SURFACE, free_surface_fingerprints);
}

#[test]
fn single_phase_les_and_des_are_unchanged_bit_for_bit() {
    let now = single_phase_fingerprints();
    println!("single-phase fingerprints: {now:?}");
    golden::check("single-phase LES and DES runs", now, SINGLE_PHASE, single_phase_fingerprints);
}
