// SPDX-License-Identifier: AGPL-3.0-or-later
//! Code verification of the far-field solvers against exact sound fields: the flow of a point
//! source sampled on a surface round it and fed to formulation 1A must give back the source's
//! own pressure at receivers outside (Brentner & Farassat 2003, Prog. Aerosp. Sci. 39, §5; the
//! permeable checks of Di Francescantonio 1997, J. Sound Vib. 202). Run with
//! `cargo test -p fluidcraft-acoustics --test exact`.

use fluidcraft_acoustics::analytic::{ConvectedMonopole, Dipole, Field, Monopole, Rotating};
use fluidcraft_acoustics::fwh::{curle, solve, wall_force, Flow, Medium, Motion, Panels, Signal, Surface, V3};
use fluidcraft_acoustics::geometry::{sphere, PanelSet};
use rayon::prelude::*;
use std::f64::consts::PI;

const C0: f64 = 340.0;
const RHO0: f64 = 1.2;

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// The surface of `set` moving by `motion`, carrying `field`'s density, velocity and pressure at
/// the times `times` (velocities kept as their departure from the stream, as the recorder does).
fn sampled(field: &dyn Field, set: &PanelSet, times: &[f64], motion: Motion) -> Surface {
    let flow = field.medium().flow;
    let mut s = Surface {
        times: times.to_vec(),
        area: set.area.clone(),
        centre: set.centre.clone(),
        normal: set.normal.clone(),
        motion,
        flow: Flow::Walls { p: vec![] },
        p_shift: 0.0,
        u_shift: flow,
    };
    let n = set.len();
    let values: Vec<(f32, [f32; 3], f32)> = (0..times.len() * n)
        .into_par_iter()
        .map(|i| {
            let (k, j) = (i / n, i % n);
            let (p, u, rho) = field.at(s.position(j, k), times[k]);
            (p as f32, sub(u, flow).map(|v| v as f32), rho as f32)
        })
        .collect();
    s.flow = Flow::Permeable { rho: Some(values.iter().map(|v| v.2).collect()), u: values.iter().map(|v| v.1).collect(), p: values.iter().map(|v| v.0).collect() };
    s
}

/// The largest difference between the signal and the field's pressure at `x`, over the largest
/// pressure there.
fn error(sig: &Signal, field: &dyn Field, x: V3) -> f64 {
    let exact: Vec<f64> = (0..sig.len()).map(|i| field.at(x, sig.time(i)).0).collect();
    let peak = exact.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    sig.p.iter().zip(&exact).fold(0.0f64, |m, (a, b)| m.max((a - b).abs())) / peak
}

fn times(dt: f64, n: usize) -> Vec<f64> {
    (0..n).map(|k| 0.01 + k as f64 * dt).collect()
}

/// A monopole and a point force at rest, sampled on a permeable sphere off their centre: the
/// receivers 10 m away hear them to within half a percent (measured 0.1 % or better), and a
/// sphere of samples too short for the sound to cross it is refused.
#[test]
fn permeable_sphere_gives_back_a_monopole_and_a_dipole() {
    let omega = 2.0 * PI * 100.0;
    let set = sphere([0.1, -0.05, 0.08], 1.0, 0.1);
    let t = times(1.0 / (100.0 * 32.0), 128);
    let receivers = [[10.0, 0.0, 0.0], [0.0, -7.0, 7.0], [-3.0, 2.0, -8.0]];
    let mono = Monopole { centre: [0.0; 3], q: 4.0 * PI / (RHO0 * omega), omega, c0: C0, rho0: RHO0 };
    let dip = Dipole { centre: [0.0; 3], force: [0.3, 1.0, -0.5], omega, c0: C0, rho0: RHO0 };
    for (name, f) in [("monopole", &mono as &dyn Field), ("dipole", &dip as &dyn Field)] {
        let s = sampled(f, &set, &t, Motion::Fixed);
        let sig = solve(&s, &f.medium(), &receivers).unwrap();
        for (x, g) in receivers.iter().zip(&sig) {
            assert!(g.len() > 64, "{name}: {} samples", g.len());
            let e = error(g, f, *x);
            println!("{name} at {x:?}: error {e:.4}");
            assert!(e < 0.005, "{name} at {x:?}: error {e:.4}");
        }
    }
    // the sound needs 2R/c to cross the sphere: 8 samples are not enough
    let s = sampled(&mono, &set, &t[..8], Motion::Fixed);
    assert!(solve(&s, &mono.medium(), &receivers).is_err());
}

/// A monopole held in a wind tunnel's stream at Mach 0.3, its flow sampled on a sphere at rest
/// in the tunnel: the receivers, at rest in the tunnel too, hear the convected field upstream,
/// downstream and to the side (the Galilean change of frame of the far field).
#[test]
fn a_monopole_in_a_stream_is_heard_up_and_downstream() {
    let omega = 2.0 * PI * 100.0;
    let field = ConvectedMonopole { centre: [0.0; 3], q: 4.0 * PI / (RHO0 * omega), omega, c0: C0, rho0: RHO0, flow: [0.3 * C0, 0.0, 0.0] };
    let set = sphere([0.0; 3], 1.0, 0.1);
    let t = times(1.0 / (100.0 * 32.0), 160);
    let receivers = [[-10.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [5.0, -5.0, 5.0]];
    let s = sampled(&field, &set, &t, Motion::Fixed);
    let sig = solve(&s, &field.medium(), &receivers).unwrap();
    for (x, g) in receivers.iter().zip(&sig) {
        let e = error(g, &field, *x);
        println!("convected monopole at {x:?}: error {e:.4}");
        assert!(e < 0.005, "at {x:?}: error {e:.4}");
    }
    // without the stream the upstream and downstream receivers would be far off
    let still = solve(&s, &Medium::still(C0, RHO0), &receivers[..2]).unwrap();
    assert!(error(&still[0], &field, receivers[0]) > 0.1);
}

/// A monopole and a dipole on a rotor arm (Mach 0.3 at the source), heard through a permeable
/// sphere at rest round the rotor, and the monopole through a small sphere turning with it
/// (panels up to Mach 0.45: the moving-surface terms of formulation 1A).
#[test]
fn rotating_sources_are_heard_through_fixed_and_turning_surfaces() {
    let (omega, spin) = (2.0 * PI * 150.0, 0.3 * C0 / 0.3);
    let axis = [0.0, 0.0, 1.0];
    let mono = Rotating::monopole([0.0; 3], axis, 0.3, spin, 4.0 * PI / (RHO0 * omega), omega, C0, RHO0);
    let dip = Rotating::dipole([0.0; 3], axis, 0.3, 0.02, spin, 40.0 * PI / (RHO0 * omega), omega, C0, RHO0);
    let receivers = [[10.0, 0.0, 0.0], [0.0, 6.0, 8.0], [-4.0, -4.0, -6.0]];
    let t = times(1.0 / (150.0 * 48.0), 200);
    let fixed = sphere([0.0; 3], 1.0, 0.1);
    for (name, f) in [("rotating monopole", &mono), ("rotating dipole", &dip)] {
        let s = sampled(f, &fixed, &t, Motion::Fixed);
        let sig = solve(&s, &f.medium(), &receivers).unwrap();
        for (x, g) in receivers.iter().zip(&sig) {
            let e = error(g, f, *x);
            println!("{name}, fixed sphere, at {x:?}: error {e:.4}");
            assert!(e < 0.005, "{name} at {x:?}: error {e:.4}");
        }
    }
    // a sphere round the monopole, turning with it: centred where the monopole is at t = 0
    let at0 = mono.path(0.3, 0.0, 0.0).0;
    let turning = sphere(at0, 0.15, 0.03);
    let s = sampled(&mono, &turning, &t, Motion::Rotating { origin: [0.0; 3], omega: [0.0, 0.0, spin] });
    let sig = solve(&s, &mono.medium(), &receivers).unwrap();
    for (x, g) in receivers.iter().zip(&sig) {
        let e = error(g, &mono, *x);
        println!("rotating monopole, turning sphere, at {x:?}: error {e:.4}");
        assert!(e < 0.005, "turning surface at {x:?}: error {e:.4}");
    }
}

/// Solid walls that move: a sphere whose wall breathes with a monopole's flow (radially by the
/// fluid's displacement, recorded as moving panels) and carries its pressure gives the
/// monopole outside it, thickness noise and loading noise together.
#[test]
fn breathing_walls_give_thickness_and_loading_noise() {
    let omega = 2.0 * PI * 100.0;
    let a = 0.5;
    let mono = Monopole { centre: [0.0; 3], q: 4.0 * PI / (RHO0 * omega), omega, c0: C0, rho0: RHO0 };
    let set = sphere([0.0; 3], a, 0.05);
    let t = times(1.0 / (100.0 * 32.0), 128);
    let (n, kn) = (set.len(), t.len());
    // the wall's displacement: ξ = ∫ u_r dt = (q(τ)/(c a) + ∫q dτ / a²) / 4π at τ = t − a/c
    let xi = |time: f64| {
        let tau = time - a / C0;
        (mono.q * (omega * tau).sin() / (C0 * a) - mono.q * (omega * tau).cos() / (omega * a * a)) / (4.0 * PI)
    };
    let mut centre = Vec::with_capacity(n * kn);
    let mut normal = Vec::with_capacity(n * kn);
    let mut p = Vec::with_capacity(n * kn);
    for &time in &t {
        for j in 0..n {
            let (y, nn) = (set.centre[j], set.normal[j]);
            let d = xi(time);
            let x = [y[0] + nn[0] * d, y[1] + nn[1] * d, y[2] + nn[2] * d];
            centre.push(x);
            normal.push(nn.map(|v| v as f32));
            p.push(mono.at(x, time).0 as f32);
        }
    }
    let s = Surface {
        times: t.clone(),
        area: set.area.clone(),
        centre: set.centre.clone(),
        normal: set.normal.clone(),
        motion: Motion::Sampled { centre, normal },
        flow: Flow::Walls { p },
        p_shift: 0.0,
        u_shift: [0.0; 3],
    };
    let receivers = [[8.0, 0.0, 0.0], [0.0, -3.0, 4.0]];
    let sig = solve(&s, &mono.medium(), &receivers).unwrap();
    for (x, g) in receivers.iter().zip(&sig) {
        let e = error(g, &mono, *x);
        println!("breathing walls at {x:?}: error {e:.4}");
        assert!(e < 0.02, "at {x:?}: error {e:.4}");
        // both parts matter: neither alone is the monopole
        let peak = |v: &[f64]| v.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        assert!(peak(&g.thickness) > 0.1 * peak(&g.p) && peak(&g.loading) > 0.1 * peak(&g.p));
    }
}

/// A small sphere (k a = 0.04) at rest whose wall pressure is P sin ωt cos θ pushes on the
/// fluid with F = (4π a²/3) P sin ωt: formulation 1A on its walls, Curle's compact dipole of its
/// total force and the exact field of that point force agree.
#[test]
fn compact_walls_agree_with_curle_and_the_point_force() {
    let omega = 2.0 * PI * 100.0;
    let (a, amp) = (0.02, 1000.0);
    let d = [0.6, 0.0, 0.8];
    let set = sphere([0.5, 0.2, -0.1], a, a / 5.0);
    let t = times(1.0 / (100.0 * 32.0), 96);
    let n = set.len();
    let mut p = Vec::with_capacity(n * t.len());
    for &time in &t {
        for nn in &set.normal {
            p.push((amp * (omega * time).sin() * (nn[0] * d[0] + nn[1] * d[1] + nn[2] * d[2])) as f32);
        }
    }
    let s = Surface {
        times: t.clone(),
        area: set.area.clone(),
        centre: set.centre.clone(),
        normal: set.normal.clone(),
        motion: Motion::Fixed,
        flow: Flow::Walls { p },
        p_shift: 0.0,
        u_shift: [0.0; 3],
    };
    let f0 = 4.0 * PI * a * a / 3.0 * amp;
    let exact = Dipole { centre: [0.5, 0.2, -0.1], force: d.map(|v| v * f0), omega, c0: C0, rho0: RHO0 };
    // (away from the dipole's silent plane, where the panels' small error in the force's
    // direction would be all there is to hear)
    let receivers = [[3.5, 0.2, -0.1], [0.5, 0.2, 2.9], [-1.0, 2.0, 2.5]];
    let m = Medium::still(C0, RHO0);
    let walls = solve(&s, &m, &receivers).unwrap();
    let (force, centre) = wall_force(&s);
    let compact = curle(&t, &force, centre, &m, &receivers).unwrap();
    for ((x, w), c) in receivers.iter().zip(&walls).zip(&compact) {
        let (ew, ec) = (error(w, &exact, *x), error(c, &exact, *x));
        println!("compact sphere at {x:?}: walls error {ew:.4}, Curle error {ec:.4}");
        assert!(ew < 0.01 && ec < 0.01, "at {x:?}: walls {ew:.4}, Curle {ec:.4}");
        assert!(c.thickness.iter().all(|v| *v == 0.0));
    }
    // Curle's dipole of the exact force is the exact field but for the time sampling
    let exact_force: Vec<V3> = t.iter().map(|time| exact.force.map(|v| v * (omega * time).sin())).collect();
    let point = curle(&t, &exact_force, exact.centre, &m, &receivers).unwrap();
    for (x, c) in receivers.iter().zip(&point) {
        let e = error(c, &exact, *x);
        assert!(e < 1e-3, "Curle at {x:?}: {e:.2e}");
    }
}
