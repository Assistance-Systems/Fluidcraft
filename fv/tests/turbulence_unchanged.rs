// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs with the turbulence models that were there before the γ-Re_θ transition model
//! (Langtry & Menter 2009) and the elliptic-blending k-ε model (Billard & Laurence 2012) went
//! in are unchanged by them, bit for bit: a fingerprint of a few SIMPLE iterations of every
//! steady RANS model (and laminar flow) on a small TMR flat-plate mesh, each with the wall
//! treatments it is used with, taken with the code before the two models went in.

mod common;
mod golden;

use common::*;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Model, WallTreatment};
use fluidcraft_fv::FvMesh;

/// FNV-1a over the bits of every cell value, boundary value and face flux of the flow and of
/// every turbulence field and the eddy viscosity.
fn fingerprint(s: &Simple) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    for c in &s.u {
        eat(&c.cells);
        eat(&c.boundary);
    }
    eat(&s.p.cells);
    eat(&s.p.boundary);
    eat(&s.flux);
    if let Some(t) = &s.turbulence {
        for f in t.model.fields() {
            eat(&f.cells);
            eat(&f.boundary);
        }
        eat(t.nut());
    }
    h
}

/// `iterations` SIMPLE iterations of the TMR plate on a 20 × 20 mesh (first cell at y+ ≈ 1 near
/// x = 1) with `model` (laminar: None) and `treatment`.
fn run(model: Option<Model>, treatment: WallTreatment, iterations: usize) -> u64 {
    let bcs = [
        ("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    let settings = Settings {
        nu: NU,
        alpha_u: 0.7,
        alpha_p: 0.3,
        ..Default::default()
    };
    let mut s = Simple::new(FvMesh::new(tmr_mesh(4, 16, 20, 1.0)), &bcs, settings).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    if let Some(model) = model {
        s.enable_turbulence(model, treatment, tmr_freestream(), &[])
            .unwrap();
    }
    for _ in 0..iterations {
        s.iterate();
    }
    fingerprint(&s)
}

/// The models and wall treatments fingerprinted, in the order of [`BEFORE`].
fn cases() -> Vec<(Option<Model>, WallTreatment)> {
    use WallTreatment::*;
    vec![
        (None, LowYPlus),
        (Some(Model::KOmegaSst), LowYPlus),
        (Some(Model::KOmegaSst), AllYPlus),
        (Some(Model::KOmegaSstGamma), LowYPlus),
        (Some(Model::SpalartAllmaras), LowYPlus),
        (Some(Model::RealizableKEpsilon), AllYPlus),
        (Some(Model::RealizableKEpsilon), WallFunctions),
        (Some(Model::KOmega), LowYPlus),
        (
            Some(Model::StandardKEpsilon { kato_launder: true }),
            AllYPlus,
        ),
        (
            Some(Model::StandardKEpsilon {
                kato_launder: false,
            }),
            WallFunctions,
        ),
        (
            Some(Model::RngKEpsilon {
                kato_launder: false,
            }),
            AllYPlus,
        ),
        (Some(Model::Earsm), LowYPlus),
        (Some(Model::SsgLrrRsm), LowYPlus),
    ]
}

/// Computed with the code before the two models went in (fbc96cb), on the reference machine's
/// floating point (see `golden/mod.rs`), except cases 1 to 3 (k-ω SST with the low-y+ and the all-y+
/// wall treatment, and SST-γ): SST takes the cell mean of its ω sources next to walls since
/// 2026-12-19, so those three were taken again then (they were 5195270973709302919,
/// 11904353596863264937 and 487228148683970971); the other ten kept their fingerprints. Cases 6, 10
/// and 12 were taken again on 2026-12-23, when a loss made implicit got a limit and a row with a
/// runaway sink came to count less in the solve (they were 7654561161274132579,
/// 3399434169535222245 and 13023375867505761540). After 800 iterations the velocities of cases 6 and
/// 10 are the same within 2·10⁻⁶. In case 12 the old rule kept shear stresses from changing sign:
/// its eddy viscosity was 2.4 % from that of the scheme without the rule, and is now within 10⁻¹¹.
/// Cases 8 to 10 (standard and RNG k-ε) were taken again the same day, when the ε equation got a sink
/// that holds each step to the balance of its sources (they were 11242891665916994159,
/// 18385682452746430351 and 16958687667512172262). Both forms get to the same flow: after 5000
/// iterations the velocities agree within 2·10⁻⁵ and the eddy viscosity within 10⁻³. The new form is
/// at rest by then; the old one kept moving, next to the plate's leading edge by a fifth of the eddy
/// viscosity an iteration. They were taken once more later that day, when the two models got a bound on
/// the eddy viscosity where the strain is strong (they were 7150588509518888371, 18285028924382379096 and
/// 1105914270357433511): settled, it lowers the eddy viscosity in some cells over the leading edge, by a
/// seventh at most, and the friction of this plate stays within 10⁻⁵ (0.6 to 0.8 % at x = 0.97 on the
/// finer one of `turbulence_zoo.rs`).
/// All were taken again on 2026-12-25, when a symmetry plane and a slip wall got a speed of exactly zero
/// across them (the ones before: this file at 4410516). After these few iterations the speed across the
/// stream, 0.015 m/s at most, is up to 29 % from what it was, the pressure and the speed along the stream
/// less than 1 %.
/// All were taken again on 2027-01-01 (the ones before: this file at 9ba6719c), when the pressure on a
/// wall came to count what the fluid beside it does, a steady run came to be held back by a time step
/// of its own, the turbulent stress got its transposed half, and the scheme that limits the velocity
/// came to do so with one share for all of it. The speed across the stream, 0.0145 m/s at most before
/// and 0.0125 now, moved by 23 % (root mean squares), the speed along it by less than 1 %, the
/// turbulence by less than 5 % but for the k of SST-γ, which is small here (11 %). After sixty times as
/// many iterations the speed across the stream still differs by 22 %, all else by less than 7 %.
const BEFORE: [u64; 13] = [
    9292128004942509559,
    7630322348199812010,
    8809996290807186052,
    11307108408421969005,
    10660539698431188615,
    2004954887646162665,
    9371018206131692191,
    3601564089128572914,
    7563330317696881945,
    12489794919959199329,
    8621369389176894232,
    8752705063186779069,
    12947730968969833178,
];

#[test]
fn the_existing_turbulence_models_are_unchanged_bit_for_bit() {
    let now: Vec<u64> = cases().into_iter().map(|(m, t)| run(m, t, 12)).collect();
    println!("fingerprints: {now:?}");
    for (i, ((m, t), (a, b))) in cases().into_iter().zip(now.iter().zip(BEFORE)).enumerate() {
        golden::check(&format!("case {i}: {m:?} with {t:?}"), *a, b, || {
            let (m, t) = cases().into_iter().nth(i).unwrap();
            run(m, t, 12)
        });
    }
}
