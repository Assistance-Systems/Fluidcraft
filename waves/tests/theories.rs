// SPDX-License-Identifier: AGPL-3.0-or-later
//! Regular wave theories checked against each other and against the exact free-surface
//! conditions.

use fluidcraft_waves::{regular::*, G};
use std::f64::consts::PI;

/// Largest violation of the free-surface conditions over a wave period, made dimensionless:
/// kinematic ∂η/∂t + u ∂η/∂x − w (by c·kH) and dynamic Bernoulli in the frame moving with
/// the wave (by g H).
fn surface_residuals(w: &RegularWave) -> (f64, f64) {
    let c = w.celerity();
    let n = 64;
    let mut kin: f64 = 0.0;
    let mut bern = Vec::new();
    for i in 0..n {
        let th = 2.0 * PI * i as f64 / n as f64;
        let h = 1e-6;
        let eta = w.eta_at(th);
        let deta = (w.eta_at(th + h) - w.eta_at(th - h)) / (2.0 * h); // dη/dθ
        let (u, ww) = w.velocity_at(th, eta);
        // θ = kx − ωt: ∂η/∂t = −ω dη/dθ, ∂η/∂x = k dη/dθ.
        kin = kin.max((-w.omega * deta + u * w.k * deta - ww).abs());
        bern.push(0.5 * ((u - c).powi(2) + ww * ww) + G * eta);
    }
    let bmax = bern.iter().cloned().fold(f64::MIN, f64::max);
    let bmin = bern.iter().cloned().fold(f64::MAX, f64::min);
    (kin / (c * w.k * w.height), (bmax - bmin) / (G * w.height))
}

fn max_diff(a: &RegularWave, b: &RegularWave) -> f64 {
    let n = 64;
    let mut e: f64 = 0.0;
    for i in 0..n {
        let th = 2.0 * PI * i as f64 / n as f64;
        e = e.max((a.eta_at(th) - b.eta_at(th)).abs() / a.height);
        let z = a.eta_at(th).min(b.eta_at(th)) - 0.05 * a.height;
        let (ua, wa) = a.velocity_at(th, z);
        let (ub, wb) = b.velocity_at(th, z);
        let scale = a.omega * a.height;
        e = e.max((ua - ub).abs() / scale).max((wa - wb).abs() / scale);
    }
    e.max((a.k - b.k).abs() / b.k)
}

#[test]
fn stream_function_satisfies_surface_conditions() {
    for (h, t, d) in [(0.1, 2.0, 1.0), (5.0, 9.0, 100.0), (1.0, 10.0, 5.0), (12.0, 12.0, 50.0), (0.4, 6.0, 1.0)] {
        let w = RegularWave::new(Theory::StreamFunction, h, t, d, CurrentCriterion::MassTransport(0.0)).unwrap();
        let (k, b) = surface_residuals(&w);
        eprintln!("SF H={h} T={t} d={d}: λ={:.3} kd={:.3} kin={k:.1e} bern={b:.1e} N={}", w.wave_length(), w.k * d, w.eta.len());
        assert!(k < 1e-6 && b < 1e-6, "H={h} T={t} d={d}: kinematic {k:.1e}, Bernoulli {b:.1e}");
        assert!(w.mass_transport.abs() < 1e-10);
    }
}

#[test]
fn stokes5_converges_to_stream_function_at_fifth_order() {
    // The error of kη is O(ε⁶), so relative to the height (ε/k) the difference falls as ε⁵:
    // halving H divides it by 32. A wrong coefficient at order n would give 2^(n−1).
    for (t, d) in [(4.0, 4.0), (6.0, 8.0), (5.0, 100.0)] {
        let mut prev: Option<f64> = None;
        let mut orders = Vec::new();
        for f in [0.32, 0.16, 0.08] {
            let lambda0 = 2.0 * PI / fluidcraft_waves::linear_wave_number(2.0 * PI / t, d, 0.0, G);
            let hb = fluidcraft_waves::breaking_height(lambda0, d);
            let h = f * hb;
            let cur = CurrentCriterion::MassTransport(0.0);
            let s5 = RegularWave::new(Theory::Stokes5, h, t, d, cur).unwrap();
            let sf = fluidcraft_waves::stream::solve(h, 2.0 * PI / t, d, cur, Some(40), G).unwrap();
            let e = max_diff(&s5, &sf);
            if let Some(p) = prev {
                orders.push((p / e).log2());
            }
            eprintln!("T={t} d={d} kd={:.2} H/Hb={f}: diff {e:.2e}", sf.k * d);
            prev = Some(e);
        }
        eprintln!("orders {orders:?}");
        assert!(orders.last().unwrap() > &4.7, "T={t} d={d}: Stokes 5 converges at order {orders:?}, expected 5");
    }
}

#[test]
fn stokes2_converges_at_second_order() {
    for (t, d) in [(4.0, 4.0), (5.0, 100.0)] {
        let mut prev: Option<f64> = None;
        let mut order = 0.0;
        for f in [0.08, 0.04, 0.02] {
            let lambda0 = 2.0 * PI / fluidcraft_waves::linear_wave_number(2.0 * PI / t, d, 0.0, G);
            let h = f * fluidcraft_waves::breaking_height(lambda0, d);
            let cur = CurrentCriterion::Eulerian(0.0);
            let s2 = RegularWave::new(Theory::Stokes2, h, t, d, cur).unwrap();
            let sf = fluidcraft_waves::stream::solve(h, 2.0 * PI / t, d, cur, Some(30), G).unwrap();
            let e = max_diff(&s2, &sf);
            if let Some(p) = prev {
                order = (p / e).log2();
            }
            prev = Some(e);
        }
        assert!(order > 1.8, "Stokes 2 order {order}");
    }
}

#[test]
fn eulerian_and_mass_transport_currents_agree_between_theories() {
    // Stokes 5 and the stream function must give the same return current (D2, D4).
    let (h, t, d) = (2.0, 7.0, 15.0);
    let s5 = RegularWave::new(Theory::Stokes5, h, t, d, CurrentCriterion::MassTransport(0.0)).unwrap();
    let sf = RegularWave::new(Theory::StreamFunction, h, t, d, CurrentCriterion::MassTransport(0.0)).unwrap();
    eprintln!("ū1: S5 {} SF {}", s5.current_euler, sf.current_euler);
    assert!((s5.current_euler - sf.current_euler).abs() < 0.01 * sf.current_euler.abs());
    // With a current the period seen at a fixed point shortens the wave less: λ grows.
    let w0 = RegularWave::new(Theory::StreamFunction, h, t, d, CurrentCriterion::Eulerian(0.0)).unwrap();
    let w1 = RegularWave::new(Theory::StreamFunction, h, t, d, CurrentCriterion::Eulerian(1.0)).unwrap();
    let s1 = RegularWave::new(Theory::Stokes5, h, t, d, CurrentCriterion::Eulerian(1.0)).unwrap();
    assert!(w1.wave_length() > w0.wave_length());
    assert!((s1.wave_length() / w1.wave_length() - 1.0).abs() < 0.01);
}

#[test]
fn breaking_wave_is_refused() {
    let lambda0 = 2.0 * PI / fluidcraft_waves::linear_wave_number(2.0 * PI / 5.0, 100.0, 0.0, G);
    let e = RegularWave::new(Theory::StreamFunction, 0.16 * lambda0, 5.0, 100.0, CurrentCriterion::default());
    assert!(e.is_err());
    assert!(e.unwrap_err().contains("breaks"));
}

#[test]
fn recommendation_follows_le_mehaute_regions() {
    use fluidcraft_waves::recommend;
    let cur = CurrentCriterion::default();
    // Tiny wave in deep water: linear.
    assert_eq!(recommend(0.05, 8.0, 100.0, cur, 0.02, G).unwrap().theory, Theory::Airy);
    // Steep deep-water wave: Stokes.
    let r = recommend(8.0, 9.0, 200.0, cur, 0.02, G).unwrap();
    eprintln!("steep deep: {r:?}");
    assert!(matches!(r.theory, Theory::Stokes2 | Theory::Stokes5));
    // Long wave in shallow water: stream function.
    let r = recommend(1.5, 12.0, 5.0, cur, 0.02, G).unwrap();
    eprintln!("shallow: {r:?}");
    assert_eq!(r.theory, Theory::StreamFunction);
    assert!(r.ursell > 25.0);
}
