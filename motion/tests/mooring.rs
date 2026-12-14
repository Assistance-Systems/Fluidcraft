// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mooring lines against exact results, the quick runs of the validation cases
//! `mooring-static-catenary` and `mooring-oc4-deepcwind-free-decay`.
//!
//! * The static catenary: a chain from an anchor on the seabed to a fairlead 200 m above it,
//!   against the closed-form inextensible catenary with touchdown (Irvine 1981, ch. 1;
//!   Faltinsen 1990, ch. 8): hanging length √(h² + 2ah), fairlead tension H + wh, length on the
//!   seabed, anchor tension with and without seabed friction; and a line pulled straight along
//!   the seabed, stretched as an elastic bar, H = EA (x/L − 1).
//! * The OC4-DeepCwind semi-submersible's three catenary lines (Robertson et al. 2014,
//!   NREL/TP-5000-60601, table 5-1) holding its platform mass (table 3-3) with no water: the
//!   lines balance at the start, and the platform swings in surge with the period 2π √(m/K)
//!   that the stiffness of the offset curve gives.
//!
//! `cargo test -p fluidcraft-motion --test mooring -- --nocapture`

use fluidcraft_motion::mooring::catenary::{solve, CatenaryLine, Shape};
use fluidcraft_motion::mooring::{natural_periods, Line, LineKind, MooringSystem};
use fluidcraft_motion::{v3, Dofs, Kinematics, Mat3, SixDof, Vec3, NO_LOADS};

/// Standard gravity, m/s².
const G: f64 = 9.80665;

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The reference values of `validation/mooring-static-catenary/reference.csv`: w = 1000 N/m,
/// fairlead 200 m above the seabed, H = 1 MN (a = H/w = 1000 m), 1000 m of chain.
#[test]
fn static_catenary_against_its_exact_solution() {
    let (w, h, big_h, len) = (1000.0f64, 200.0f64, 1.0e6f64, 1000.0f64);
    let a = big_h / w;
    let hanging = (h * h + 2.0 * a * h).sqrt();
    let x = len - hanging + a * (hanging / a).asinh();
    // the closed forms, as reference.csv lists them
    assert!(rel(hanging, 663.324958071) < 1e-11 && rel(x, 959.037545644) < 1e-11, "{hanging} {x}");
    let chain = CatenaryLine { length: len, weight: w, ea: f64::INFINITY, seabed_friction: 0.0, seabed: true };
    let s = solve(&chain, x, h, None).unwrap();
    let rows = [
        ("horizontal tension H [N]", s.h, big_h),
        ("vertical tension at the fairlead V [N]", s.v, w * hanging),
        ("fairlead tension T = H + w h [N]", s.tension(), big_h + w * h),
        ("length on the seabed [m]", s.laid, len - hanging),
        ("anchor tension [N]", s.anchor_tension(), big_h),
    ];
    let mut worst: f64 = 0.0;
    for (what, got, exact) in rows {
        println!("{what:<42} {got:>18.6} exact {exact:>18.6} error {:.1e}", rel(got, exact));
        worst = worst.max(rel(got, exact));
    }
    assert_eq!(s.shape, Shape::Touchdown);
    assert!(worst < 1e-9, "largest error {worst:.1e}");
    // with seabed friction C_B = 0.5 the laid chain takes up C_B w per metre before the anchor
    let rough = CatenaryLine { seabed_friction: 0.5, ..chain };
    let s = solve(&rough, x, h, None).unwrap();
    let exact = big_h - 0.5 * w * (len - hanging);
    println!("{:<42} {:>18.6} exact {exact:>18.6} error {:.1e}", "anchor tension, C_B = 0.5 [N]", s.anchor_tension(), rel(s.anchor_tension(), exact));
    assert!(rel(exact, 831662.479036) < 1e-11);
    assert!(rel(s.anchor_tension(), exact) < 1e-9 && rel(s.h, big_h) < 1e-9, "{s:?}");
    // the OC4 chain (EA 753.6 MN) pulled 2 m past its length along the seabed: a stretched bar
    let oc4 = CatenaryLine { length: 835.5, weight: 108.63 * G, ea: 753.6e6, seabed_friction: 0.0, seabed: true };
    let s = solve(&oc4, 837.5, 0.0, None).unwrap();
    let exact = 753.6e6 * (837.5 / 835.5 - 1.0);
    println!("{:<42} {:>18.6} exact {exact:>18.6} error {:.1e}", "chain pulled straight on the seabed [N]", s.h, rel(s.h, exact));
    assert!(s.shape == Shape::Taut && rel(s.h, exact) < 1e-12, "{s:?}");
}

/// The OC4-DeepCwind mooring (Robertson et al. 2014, table 5-1): three chains at 120°, one
/// along −x, fairleads 40.868 m from the centre line and 14 m below the water, anchors at
/// 837.6 m and 200 m below it, 835.5 m long, 108.63 kg/m in water, EA 753.6 MN. The CG is
/// 13.46 m below the water (table 3-3), the world origin at the water line.
fn oc4() -> MooringSystem {
    let chain = CatenaryLine { length: 835.5, weight: 108.63 * G, ea: 753.6e6, seabed_friction: 0.0, seabed: true };
    let lines = [180.0f64, 300.0, 60.0]
        .iter()
        .enumerate()
        .map(|(i, deg)| {
            let (s, c) = deg.to_radians().sin_cos();
            Line {
                name: format!("Line {}", i + 1),
                anchor: v3(837.6 * c, 837.6 * s, -200.0),
                fairlead: v3(40.868 * c, 40.868 * s, -14.0),
                kind: LineKind::Catenary { line: chain, last: None },
                mbl: None,
            }
        })
        .collect();
    MooringSystem::new(lines, v3(0.0, 0.0, -13.46), Vec3::Z)
}

#[test]
fn oc4_platform_swings_in_surge_with_the_period_of_its_lines() {
    let mass = 1.3473e7;
    let mut m = oc4();
    let k0 = Kinematics { pos: v3(0.0, 0.0, -13.46), ..Default::default() };
    // at the start the three lines balance: each pulls with the same tension
    let start = m.pretensions(&k0);
    let l0 = m.static_loads(&k0);
    let t0 = start[0].tension;
    assert!(start.iter().all(|s| rel(s.tension, t0) < 1e-9 && s.laid > 0.0), "{start:?}");
    assert!(l0.force[0].abs().max(l0.force[1].abs()) < 1e-9 * t0, "{:?}", l0.force);
    let kk = m.stiffness(&k0, 1e-3);
    let period = natural_periods(mass, &kk)[0].expect("the lines hold the platform in surge");
    println!("pretension {:.1} kN per line ({:.1} m on the seabed), surge stiffness {:.2} kN/m, period on the lines {period:.2} s", t0 / 1e3, start[0].laid, kk.0[0][0] / 1e3);
    // the platform alone, no water: let go 2 m downstream, surge only
    let x0 = 2.0;
    let mut body = SixDof::new(mass, Mat3::diag(v3(6.827e9, 6.827e9, 1.226e10)), Kinematics { pos: k0.pos + v3(x0, 0.0, 0.0), ..Default::default() })
        .with_gravity(Vec3::ZERO)
        .with_dofs(Dofs { surge: true, ..Dofs::NONE });
    m.start(&mut body);
    let dt = period / 200.0;
    let (mut t, mut last) = (0.0, x0);
    let mut crossings = vec![];
    while t < 3.2 * period {
        let k = m.advance(&mut body, dt, |_| NO_LOADS, 2);
        t += dt;
        if last > 0.0 && k.pos.x <= 0.0 {
            crossings.push(t - dt * k.pos.x / (k.pos.x - last));
        }
        last = k.pos.x;
    }
    let measured = (crossings[crossings.len() - 1] - crossings[0]) / (crossings.len() - 1) as f64;
    println!("free decay from {x0} m: period {measured:.3} s against {period:.3} s from the stiffness ({:+.2} %)", 100.0 * (measured / period - 1.0));
    assert!(crossings.len() >= 3, "{crossings:?}");
    assert!(rel(measured, period) < 0.01, "period {measured} s vs {period} s");
}
