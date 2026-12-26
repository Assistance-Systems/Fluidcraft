// SPDX-License-Identifier: AGPL-3.0-or-later
//! One folded cell in a mesh from another program must not stop a run or drive the fluid: every diffusion term
//! and every force that stands against the pressure takes the same distance across a face, which stays
//! positive (`ops::diffusion_ds`).

#[path = "common/folded.rs"]
mod folded;

use fluidcraft_case::eulerian::{DragLaw, LiftModel, Pair, PairKind, TurbulentDispersion, WallLubrication};
use fluidcraft_fv::eulerian::{self, PatchBc, TwoFluid};
use fluidcraft_fv::vof::inter;
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::PatchKind;
use folded::{channel, fastest, mesh, open_box, steepest, FOLDS};

#[test]
fn air_flows_past_a_folded_cell() {
    let run = |fold: [f64; 2]| {
        let mut s = channel(fold);
        for _ in 0..150 {
            s.iterate();
        }
        (steepest(&s.m), fastest(&[&s.u[0].cells, &s.u[1].cells]))
    };
    let (_, right) = run([0.0; 2]);
    for fold in FOLDS {
        let (steep, top) = run(fold);
        println!("steepest face {steep:.0} degrees: at most {top:.3} m/s, {right:.3} without the fold");
        assert!(steep > 100.0);
        assert!((top - right).abs() < 0.05 * right, "{top} m/s against {right}");
    }
}

#[test]
fn still_water_stays_still_round_a_folded_cell() {
    for fold in FOLDS {
        // the surface above the folded cell, and through it
        for level in [0.152, 0.0975] {
            let mut s = open_box(fold, inter::Settings::default());
            s.set_calm_water(level);
            let mut top = 0.0f64;
            for _ in 0..100 {
                s.step(1e-3);
                top = top.max(fastest(&[&s.u[0].cells, &s.u[1].cells]));
            }
            println!("steepest face {:.0} degrees, water to {level} m: at most {top:.1e} m/s", steepest(&s.m));
            assert!(top < 1e-6, "still water moves at {top} m/s");
        }
    }
}

#[test]
fn bubbles_rise_past_a_folded_cell() {
    use PatchKind::{Patch, Wall};
    let pair = Pair {
        drag: DragLaw::SchillerNaumann,
        lift: LiftModel::None,
        virtual_mass: 0.5,
        dispersion: TurbulentDispersion::None,
        lubrication: WallLubrication::None,
        diameter: 3e-3,
        rho_c: 1000.0,
        mu_c: 1e-3,
        rho_d: 1.2,
        mu_d: 1.8e-5,
        fluid: true,
        surface_tension: 0.07,
        gravity: 9.81,
        packing: 1.0,
        kind: PairKind::BubblesInLiquid,
    };
    for fold in FOLDS {
        let m = FvMesh::new(mesh([Wall, Wall, Patch, Wall], fold));
        let (n, steep) = (m.n_cells(), steepest(&m));
        let bcs = [
            ("left".to_string(), PatchBc::Wall),
            ("right".to_string(), PatchBc::Wall),
            ("bottom".to_string(), PatchBc::Inlet { uc: [0.0; 3], ud: [0.0, 0.2, 0.0], alpha: 0.05 }),
            ("top".to_string(), PatchBc::Degassing),
        ];
        let mut s = TwoFluid::new(m, &bcs, eulerian::Settings::new(pair, [0.0, -9.81, 0.0]), vec![0.0; n], &|_| [0.0; 3], None).unwrap();
        let (mut water, mut gas) = (0.0f64, 0.0f64);
        for _ in 0..300 {
            let dt = s.max_dt().min(0.01);
            gas = gas.max(s.step(dt).unwrap().alpha_max);
            water = water.max(fastest(&[&s.uc[0].cells, &s.uc[1].cells]));
        }
        println!("steepest face {steep:.0} degrees: water at most {water:.2} m/s, gas fraction at most {gas:.3}");
        assert!(water < 0.5 && gas < 0.1, "water {water} m/s, gas {gas}");
    }
}
