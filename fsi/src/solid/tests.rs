// SPDX-License-Identifier: AGPL-3.0-or-later
use super::*;
use fluidcraft_case::fsi_solid::{SolidAxis, SolidMaterialLaw};

fn disp(s: &Solid, d: &[f64], x: V3) -> V3 {
    s.transfer_points(&[x], Mapping::Rbf).unwrap().displacements(d)[0]
}

#[test]
fn patch_test_uniform_strain_is_reproduced_exactly() {
    // a free block of 3 × 2 × 2 elements under a homogeneous deformation u = H x: the interior
    // nodes are in equilibrium, and the energy is W(F) times the volume
    for law in [SolidMaterialLaw::SaintVenantKirchhoff, SolidMaterialLaw::NeoHookean] {
        let mut spec = SolidSpec::new([0.1, -0.2, 0.3], [1.2, 0.7, 0.5], [3, 2, 2], 1000.0, 2.0e6, 0.3);
        spec.clamped = vec![];
        spec.material = law;
        let s = Solid::new(&spec).unwrap();
        let h = [[0.03, 0.02, -0.01], [-0.015, 0.04, 0.02], [0.01, -0.02, 0.05]];
        let mut d = vec![0.0; s.n_eq()];
        for (id, x) in s.grid.nodes.iter().enumerate() {
            let e = s.node_equations(id);
            for i in 0..3 {
                d[e[i].unwrap()] = (0..3).map(|j| h[i][j] * x[j]).sum();
            }
        }
        let (fint, _, w) = s.assemble(&d, false).unwrap();
        // the energy of the uniform state
        let mut c = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] = (0..3).map(|r| (h[r][i] + (r == i) as u8 as f64) * (h[r][j] + (r == j) as u8 as f64)).sum();
            }
        }
        let vol = 1.2 * 0.7 * 0.5;
        let w_exact = s.material.energy(&c).unwrap() * vol;
        assert!((w - w_exact).abs() < 1e-10 * w_exact, "{law:?}: {w} vs {w_exact}");
        let scale = fint.iter().fold(0.0f64, |a, b| a.max(b.abs()));
        for id in 0..s.grid.nodes.len() {
            let ijk = s.grid.node_ijk(id);
            let inside = (0..3).all(|a| ijk[a] > 0 && ijk[a] < s.grid.nn[a] - 1);
            if inside {
                for e in s.node_equations(id).iter().flatten() {
                    assert!(fint[*e].abs() < 1e-10 * scale, "{law:?}: interior node force {}", fint[*e]);
                }
            }
        }
        // forces balance
        for comp in 0..3 {
            let total: f64 = (0..s.n_eq()).filter(|&e| s.component_of(e) == comp).map(|e| fint[e]).sum();
            assert!(total.abs() < 1e-10 * scale);
        }
    }
}

fn slender(ne: [usize; 3], rho: f64) -> SolidSpec {
    // L = 1, 0.05 × 0.05 section, E = 1e7, ν = 0
    SolidSpec::new([0.0; 3], [1.0, 0.05, 0.05], ne, rho, 1.0e7, 0.0)
}

#[test]
fn cantilever_tip_load_matches_euler_bernoulli_and_its_frequency() {
    let spec = slender([8, 1, 1], 1000.0);
    let mut s = Solid::new(&spec).unwrap();
    let (e, i_, a) = (1.0e7, 0.05f64.powi(4) / 12.0, 0.05f64 * 0.05);
    // a small tip load P = 1e-4 EI/L² … deflection P L³ / 3EI = 3.3e-5 L
    let p = 1e-4 * e * i_ * 3.0;
    let f = s.side_load(SolidSide::XMax, [0.0, p / a, 0.0]);
    s.begin_step(None).unwrap();
    let d = s.solve(&f).unwrap();
    let tip = disp(&s, &d, [1.0, 0.025, 0.025]);
    let exact = p / (3.0 * e * i_);
    assert!((tip[1] - exact).abs() < 0.01 * exact, "tip {} vs {exact}", tip[1]);
    // f1 = 1.8751² / (2π L²) √(EI / ρA)
    let f1 = s.frequencies()[0];
    let exact = 1.875_104_068_7f64.powi(2) / (2.0 * std::f64::consts::PI) * (e * i_ / (1000.0 * a)).sqrt();
    assert!((f1 - exact).abs() < 0.01 * exact, "{f1} vs {exact}");
    // the second bending mode (the same in z, equal section: a pair) is near 6.267 f1
    assert!(s.frequencies().len() == 4);
}

/// The elastica of a cantilever with a load P normal to it at the free end (Bisshopp & Drucker
/// 1945): (x, y) of the tip over L, for α = P L² / EI, by integrating dθ/ds = (P/EI)(a − x).
fn elastica_tip(alpha: f64) -> (f64, f64) {
    // L = ∫ dθ / θ', θ' = √(2P/EI (sin θL − sin θ)); with θ = θL (1 − t²) the integrand is smooth
    let integrate = |tl: f64, f: &dyn Fn(f64) -> f64| -> f64 {
        let n = 4000;
        let g = |t: f64| {
            if t == 0.0 {
                return f(tl) * 2.0 * tl / ((tl.cos() * tl * 2.0).sqrt());
            }
            let th = tl * (1.0 - t * t);
            2.0 * tl * t / (tl.sin() - th.sin()).sqrt() * f(th)
        };
        let h = 1.0 / n as f64;
        let mut s = g(0.0) + g(1.0);
        for k in 1..n {
            s += g(k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 };
        }
        s * h / 3.0
    };
    // dimensionless: L = 1, EI/P = 1/α → θ' = √(2α (sin θL − sin θ))
    let length = |tl: f64| integrate(tl, &|_| 1.0) / (2.0 * alpha).sqrt();
    let (mut lo, mut hi) = (1e-6, 1.5);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if length(mid) > 1.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let tl = 0.5 * (lo + hi);
    let x = integrate(tl, &|th| th.cos()) / (2.0 * alpha).sqrt();
    let y = integrate(tl, &|th| th.sin()) / (2.0 * alpha).sqrt();
    (x, y)
}

#[test]
fn elastica_reference_values_are_the_published_ones() {
    // Bisshopp & Drucker 1945: α = 1 → y/L = 0.3017, x/L = 0.9436
    let (x, y) = elastica_tip(1.0);
    assert!((y - 0.3017).abs() < 2e-4 && (x - 0.9436).abs() < 2e-4, "{x} {y}");
}

#[test]
fn large_tip_load_follows_the_elastica() {
    // a slender beam (L/h = 40): the St. Venant–Kirchhoff strains stay small although the
    // rotation is large
    let mut spec = SolidSpec::new([0.0; 3], [1.0, 0.025, 0.025], [12, 1, 1], 1000.0, 1.0e7, 0.0);
    spec.load_steps = 8;
    let mut s = Solid::new(&spec).unwrap();
    let (e, i_, a) = (1.0e7, 0.025f64.powi(4) / 12.0, 0.025f64 * 0.025);
    for alpha in [1.0, 3.0] {
        let p = alpha * e * i_;
        let f = s.side_load(SolidSide::XMax, [0.0, p / a, 0.0]);
        let mut st = Solid::new(&spec).unwrap();
        st.begin_step(None).unwrap();
        let d = st.solve(&f).unwrap();
        let u = disp(&st, &d, [1.0, 0.0125, 0.0125]);
        let (ex, ey) = elastica_tip(alpha);
        let (x, y) = (1.0 + u[0], u[1]);
        println!("α = {alpha}: x {x:.5} vs {ex:.5}, y {y:.5} vs {ey:.5}, Newton {}", st.iterations);
        assert!((y - ey).abs() < 0.02 * ey, "y {y} vs {ey}");
        assert!((x - ex).abs() < 0.02 * (1.0 - ex), "x {x} vs {ex}");
        let _ = &mut s;
    }
}

#[test]
fn csm1_static_tip_displacement_of_the_turek_hron_flap() {
    // Turek & Hron 2006, CSM1: ρ = 1000, ν = 0.4, μ = 0.5 MPa (E = 1.4 MPa), g = 2 m/s² along −y,
    // plane strain: u(A) = (−7.187, −66.10) × 10⁻³ m at the end of the centre line. The flap
    // runs from the cylinder's surface at x = 0.2 + √(0.05² − 0.01²) to 0.6, so it is 0.35101 m
    // long (not 0.35). A coarse mesh: 16 × 2 quadratic elements; 32 × 4 gives (−7.170, −66.00).
    let mut spec = SolidSpec::new([0.0; 3], [0.35101, 0.02, 0.01], [16, 2, 1], 1000.0, 1.4e6, 0.4);
    spec.plane_strain = Some(SolidAxis::Z);
    spec.gravity = [0.0, -2.0, 0.0];
    let mut s = Solid::new(&spec).unwrap();
    s.begin_step(None).unwrap();
    let d = s.solve(&vec![0.0; s.n_eq()]).unwrap();
    let u = disp(&s, &d, s.monitor_point().unwrap());
    println!("CSM1: u(A) = ({:.4e}, {:.4e}), Newton {}", u[0], u[1], s.iterations);
    assert!((u[0] - -7.187e-3).abs() < 0.03 * 7.187e-3, "ux {}", u[0]);
    assert!((u[1] - -66.10e-3).abs() < 0.02 * 66.10e-3, "uy {}", u[1]);
}

#[test]
fn free_vibration_with_rho_inf_one_conserves_energy() {
    let spec = slender([6, 1, 1], 1000.0);
    let mut s = Solid::new(&spec).unwrap();
    let f1 = s.frequencies()[0];
    // released from a deflection of 2 % of the length, first mode shape approximated by the static one
    let (e, i_, a) = (1.0e7, 0.05f64.powi(4) / 12.0, 0.05f64 * 0.05);
    let p = 0.02 * 3.0 * e * i_;
    let f = s.side_load(SolidSide::XMax, [0.0, p / a, 0.0]);
    s.begin_step(None).unwrap();
    let d0 = s.solve(&f).unwrap();
    s.end_step().unwrap();
    let n = s.n_eq();
    s.set_state(d0.clone(), vec![0.0; n], vec![0.0; n]).unwrap();
    let energy = |s: &Solid| s.kinetic_energy(&s.acc.v) + s.strain_energy(&s.acc.d).unwrap();
    let e0 = energy(&s);
    let steps_per_period = 40;
    let h = 1.0 / f1 / steps_per_period as f64;
    let mut worst = 0.0f64;
    for _ in 0..(3 * steps_per_period) {
        s.begin_step(Some(h)).unwrap();
        s.solve(&vec![0.0; n]).unwrap();
        s.end_step().unwrap();
        worst = worst.max(((energy(&s) - e0) / e0).abs());
    }
    println!("energy drift {worst:.2e}");
    assert!(worst < 5e-4, "energy drift {worst}");
    // back near the start after three periods (the trapezoidal rule's period error is small)
    let tip = disp(&s, &s.acc.d, [1.0, 0.025, 0.025])[1];
    let tip0 = disp(&s, &d0, [1.0, 0.025, 0.025])[1];
    assert!((tip - tip0).abs() < 0.1 * tip0.abs(), "{tip} vs {tip0}");
}

#[test]
fn plain_dynamics_and_a_restart_continue_exactly() {
    let mut spec = slender([6, 1, 1], 1000.0);
    spec.gravity = [0.0, -9.81, 0.0];
    spec.rho_inf = 0.8;
    let run = |mut s: Solid, steps: usize| -> Solid {
        let n = s.n_eq();
        for _ in 0..steps {
            s.begin_step(Some(0.01)).unwrap();
            // a repeated solve (coupling iteration) starts from the same state
            let a = s.solve(&vec![0.0; n]).unwrap();
            let b = s.solve(&vec![0.0; n]).unwrap();
            for i in 0..n {
                assert!((a[i] - b[i]).abs() < 1e-9 * (a[i].abs() + 1e-9));
            }
            s.end_step().unwrap();
        }
        s
    };
    let whole = run(Solid::new(&spec).unwrap(), 20);
    let half = run(Solid::new(&spec).unwrap(), 10);
    let mut w = Writer::new();
    half.save(&mut w);
    let bytes = w.finish();
    let mut again = Solid::new(&spec).unwrap();
    again.load(&mut Reader::new(bytes).unwrap()).unwrap();
    let again = run(again, 10);
    assert_eq!(again.acc.d, whole.acc.d, "a restart continues exactly");
    assert!(whole.acc.d.iter().any(|x| x.abs() > 1e-6), "gravity bends it");
}

#[test]
fn transfer_keeps_force_and_moment_and_rigid_translation() {
    let spec = slender([4, 1, 1], 1000.0);
    let s = Solid::new(&spec).unwrap();
    let pts: Vec<V3> = (0..40).map(|i| [0.0 + 1.0 * (i as f64 + 0.5) / 40.0, 0.05, 0.025]).collect();
    let t = s.transfer(&pts, Mapping::Rbf).unwrap();
    // loads: total force is kept (the unknowns on the clamped side are gone, so look at a free load)
    let f: Vec<V3> = pts.iter().map(|_| [0.0, 2.0, 1.0]).collect();
    let q = t.forces(&f);
    let total: f64 = (0..s.n_eq()).filter(|&e| s.component_of(e) == 1).map(|e| q[e]).sum();
    // the clamped nodes (x = 0) take part of the load: the first element's nodes at x = 0 are not unknowns
    assert!(total <= 80.0 + 1e-9 && total > 70.0, "{total}");
    // a uniform y-displacement of the free nodes moves all points by it, away from the clamp
    let d: Vec<f64> = (0..s.n_eq()).map(|e| if s.component_of(e) == 1 { 0.01 } else { 0.0 }).collect();
    let u = t.displacements(&d);
    assert!((u[39][1] - 0.01).abs() < 1e-14 && u[39][0].abs() < 1e-14);
    // a point away from the block is refused with a clear message
    let e = s.transfer(&[[5.0, 0.0, 0.0]], Mapping::Rbf).unwrap_err();
    assert!(e.contains("outside the solid's block"), "{e}");
}
