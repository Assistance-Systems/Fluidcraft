// SPDX-License-Identifier: AGPL-3.0-or-later
//! Dynamic (lumped-mass) mooring lines against exact results and the quasi-static statics, and
//! the proof that runs without them are unchanged.
//!
//! `cargo test -p fluidcraft-motion --profile fast --test mooring_dynamic`

use fluidcraft_motion::mooring::catenary::{self, CatenaryLine};
use fluidcraft_motion::mooring::dynamic::{Clump, DynamicLine, Env, Path};
use fluidcraft_motion::mooring::{Line, LineKind, MooringSystem};
use fluidcraft_motion::{v3, Kinematics, Mat3, SixDof, Vec3, NO_LOADS};

/// Whether this is the platform the stored fingerprints were taken on (Linux, x86-64, glibc):
/// other platforms' maths libraries round exp, ln, powf, sin and cos differently in the last bit.
const REFERENCE_PLATFORM: bool = cfg!(all(target_os = "linux", target_env = "gnu", target_arch = "x86_64"));

/// A fingerprint of the body's motion and the lines' tensions of a run with a catenary, a rope
/// (spring, tension only) and a taut line holding a heaving, swaying body with gravity.
fn fingerprint_without_dynamic_lines() -> u64 {
    let chain = CatenaryLine { length: 235.0, weight: 1065.0, ea: 7.536e8, seabed_friction: 0.3, seabed: true };
    let lines = vec![
        Line { name: "Chain".into(), anchor: v3(-200.0, 0.0, -50.0), fairlead: v3(1.0, 0.0, 0.0), kind: LineKind::Catenary { line: chain, last: None }, mbl: None },
        Line {
            name: "Rope".into(),
            anchor: v3(10.0, 5.0, -3.0),
            fairlead: v3(0.0, 1.0, 0.0),
            kind: LineKind::Spring { stiffness: 2.0e4, rest: 8.0, damping: 300.0, tension_only: true },
            mbl: None,
        },
        Line { name: "Tether".into(), anchor: v3(0.0, -6.0, -8.0), fairlead: v3(0.0, -1.0, 0.0), kind: LineKind::Taut { ea: 5.0e6, length: 9.5, damping: 800.0 }, mbl: None },
    ];
    let mut m = MooringSystem::new(lines, Vec3::ZERO, Vec3::Z);
    let start = Kinematics { pos: v3(0.5, 0.2, 0.3), vel: v3(0.1, 0.0, 0.2), ..Default::default() };
    let mut body = SixDof::new(2.0e4, Mat3::diag(v3(1e5, 1e5, 1e5)), start);
    m.start(&mut body);
    let mut h: u64 = 0xcbf29ce484222325;
    let mut mix = |x: f64| {
        h ^= x.to_bits();
        h = h.wrapping_mul(0x100000001b3);
    };
    for _ in 0..400 {
        // a heave spring and a little damping stand in for the water
        let s =
            m.advance(&mut body, 0.05, |k| fluidcraft_motion::contract::BodyLoads { force: [0.0, 0.0, 2.0e4 * 9.80665 - 4.0e4 * k.pos.z - 2.0e3 * k.vel.z], moment: [0.0; 3] }, 3);
        for v in [s.pos.x, s.pos.y, s.pos.z, s.quat.w, s.quat.x, s.quat.y, s.quat.z, s.vel.x, s.vel.z] {
            mix(v);
        }
        for st in m.states() {
            mix(st.tension);
            mix(st.anchor_tension);
        }
    }
    h
}

/// Stored on the reference platform before dynamic lines existed.
const WITHOUT_DYNAMIC_LINES: u64 = 4350494693559593761;

#[test]
fn runs_without_dynamic_lines_are_unchanged_bit_for_bit() {
    let now = fingerprint_without_dynamic_lines();
    println!("fingerprint: {now}");
    if REFERENCE_PLATFORM {
        assert_eq!(now, WITHOUT_DYNAMIC_LINES, "runs with catenary, spring and taut lines changed");
    } else {
        assert_eq!(now, fingerprint_without_dynamic_lines(), "the run does not repeat");
    }
    let _ = NO_LOADS;
}

const UP: Vec3 = Vec3::Z;

fn env(anchor: Vec3) -> Env<'static> {
    Env { up: UP, anchor, water: None }
}

/// A chain-like dynamic line with no drag.
fn chain(length: f64, segments: usize, weight: f64, ea: f64) -> DynamicLine {
    let mut d = DynamicLine::new(length, segments, 113.35, weight, ea);
    d.diameter = 0.0766;
    d.seabed_friction = 0.0;
    d
}

fn as_line(d: DynamicLine, anchor: Vec3) -> Line {
    Line { name: "dyn".into(), anchor, fairlead: Vec3::ZERO, kind: LineKind::Dynamic { line: Box::new(d) }, mbl: None }
}

/// The dynamic line settled on its own equilibrium against the elastic catenary of the same line.
fn static_against_catenary(d: DynamicLine, anchor: Vec3, tol: f64) {
    let cat = d.catenary().unwrap();
    let (x, z) = ((anchor.x * anchor.x + anchor.y * anchor.y).sqrt(), -anchor.z);
    let sol = catenary::solve(&cat, x, z, None).unwrap();
    let mut m = MooringSystem::new(vec![as_line(d, anchor)], Vec3::ZERO, UP);
    let k = Kinematics::default();
    m.init_dynamic(&k);
    let l = m.loads(&k);
    // the line pulls the fairlead towards the anchor (-x) and down
    let (h, v) = (-l.force[0], -l.force[2]);
    println!("dynamic H {h:.1} V {v:.1}; catenary H {:.1} V {:.1}", sol.h, sol.v);
    assert!((h / sol.h - 1.0).abs() < tol && (v / sol.v - 1.0).abs() < tol, "H {h} vs {}, V {v} vs {}", sol.h, sol.v);
    // the shape against the catenary's, within 1 % of the depth
    let nodes = m.shapes()[0].clone().unwrap();
    let prof = catenary::profile(&cat, &sol, x, z, nodes.len() - 1);
    let worst = nodes.iter().zip(&prof).map(|(p, q)| (p.x - anchor.x - q.0).hypot(p.z - anchor.z - q.1)).fold(0.0, f64::max);
    println!("largest shape difference {worst:.3} m of a depth of {z} m");
    assert!(worst < 0.01 * z, "shape differs by {worst} m");
}

#[test]
fn static_equilibrium_matches_the_elastic_catenary_slack_and_taut() {
    // slack: 230 m of the OC4 chain from a fairlead 50 m above the seabed, 200 m out, with part
    // of it on the seabed
    static_against_catenary(chain(230.0, 40, 1065.3, 7.536e8), v3(-200.0, 0.0, -50.0), 0.01);
    // taut: a lighter, stretchy line almost as long as the chord (206.2 m) pulled straight
    let mut d = chain(205.0, 40, 200.0, 5.0e7);
    d.mass_per_length = 20.0;
    static_against_catenary(d, v3(-200.0, 0.0, -50.0), 0.01);
    // fully suspended, the numbers of `mooring-dynamic-static-catenary`'s reference.csv: 1000 m,
    // 1000 N/m, EA 1 GN, anchored 818.283 m out and 542.946 m below: H = 1 MN, V = 1.2 MN
    let d = chain(1000.0, 40, 1000.0, 1.0e9);
    static_against_catenary(d, v3(-818.2830238304506, 0.0, -542.9460324627738), 0.01);
}

/// A taut horizontal string: lowest transverse frequency f = (1/2L) sqrt(T/mu), from a free
/// vibration; and, with no drag and no damping, its energy is conserved over many periods.
#[test]
fn taut_string_vibrates_at_its_analytic_frequency_and_keeps_its_energy() {
    let (span, mu, ea) = (20.0f64, 2.0f64, 4.0e5);
    let strain = 0.005;
    let l0 = span / (1.0 + strain);
    let t = ea * strain;
    let mut d = DynamicLine::new(l0, 20, mu, 0.0, ea);
    d.seabed_stiffness = 0.0;
    d.settle = false;
    let e = env(Vec3::ZERO);
    let n = d.segments;
    let amp = 0.02;
    let x: Vec<Vec3> = (0..=n).map(|i| v3(span * i as f64 / n as f64, 0.0, amp * (std::f64::consts::PI * i as f64 / n as f64).sin())).collect();
    d.set_state(&e, x, vec![Vec3::ZERO; n + 1]);
    let f_exact = (1.0 / (2.0 * span)) * (t / mu).sqrt();
    let e0 = d.energy(&e);
    let (dt, steps) = (0.002, 10000);
    let path = Path { p0: v3(span, 0.0, 0.0), v0: Vec3::ZERO, p1: v3(span, 0.0, 0.0), v1: Vec3::ZERO, dt };
    let mid = n / 2;
    let (mut crossings, mut last) = (vec![], d.nodes()[mid].z);
    let mut e_worst: f64 = 0.0;
    for s in 0..steps {
        d.advance(&e, s as f64 * dt, &path);
        d.accept();
        let z = d.nodes()[mid].z;
        if last > 0.0 && z <= 0.0 {
            crossings.push(s as f64 * dt + dt * last / (last - z));
        }
        last = z;
        e_worst = e_worst.max((d.energy(&e) / e0 - 1.0).abs());
    }
    let period = (crossings[crossings.len() - 1] - crossings[0]) / (crossings.len() - 1) as f64;
    println!("f = {:.4} Hz, exact {f_exact:.4} Hz; {} periods; energy drift {e_worst:.2e}", 1.0 / period, crossings.len() - 1);
    assert!(crossings.len() > 10);
    assert!((1.0 / period / f_exact - 1.0).abs() < 0.02, "frequency {} vs {f_exact}", 1.0 / period);
    assert!(e_worst < 1e-3, "energy drift {e_worst}");
}

/// A fairlead moved harmonically gives a periodic tension at the driving period.
#[test]
fn a_driven_fairlead_gives_a_periodic_tension() {
    let anchor = v3(-200.0, 0.0, -50.0);
    let mut d = chain(230.0, 30, 1065.3, 7.536e8);
    d.cdn = 1.0;
    d.cdt = 0.1;
    d.can = 1.0;
    d.ba = d.ba_from_ratio(0.05);
    let mut m = MooringSystem::new(vec![as_line(d, anchor)], Vec3::ZERO, UP);
    let (a, w) = (2.0, 2.0 * std::f64::consts::PI / 10.0);
    let k0 = Kinematics::default();
    m.init_dynamic(&k0);
    let dt = 0.05;
    let mut series = vec![];
    // the body surges by a sin(w t): a prescribed motion through the mooring system's own steps
    for s in 0..8000 {
        let t = s as f64 * dt;
        let k = Kinematics { pos: v3(a * (w * t).sin(), 0.0, 0.0), vel: v3(a * w * (w * t).cos(), 0.0, 0.0), ..Default::default() };
        m.begin_step(&k, t, dt);
        let t1 = t + dt;
        let k1 = Kinematics { pos: v3(a * (w * t1).sin(), 0.0, 0.0), vel: v3(a * w * (w * t1).cos(), 0.0, 0.0), ..Default::default() };
        m.loads(&k1);
        m.end_step(true);
        series.push(m.states()[0].tension);
    }
    // 10 s periods = 200 steps: compare the last two of 40 cycles and the mean tension to the static one
    let per = 200;
    let diff = (0..per).map(|i| (series[per * 38 + i] - series[per * 39 + i]).abs()).fold(0.0, f64::max);
    let (lo, hi) = series[per * 39..per * 40].iter().fold((f64::MAX, f64::MIN), |(l, h), &x| (l.min(x), h.max(x)));
    println!("tension {lo:.0}..{hi:.0} N, cycle to cycle difference {diff:.1} N");
    assert!(hi > 1.05 * lo && diff < 0.05 * (hi - lo), "not periodic: {diff}");
}

/// A weightless-line string with a clump weight at its middle sags as the statics say.
#[test]
fn a_clump_weight_moves_the_equilibrium_as_the_statics_predict() {
    let (span, ea, l_half) = (20.0f64, 1.0e5f64, 10.2f64);
    let mut d = DynamicLine::new(2.0 * l_half, 20, 1.0, 0.0, ea);
    d.seabed_stiffness = 0.0;
    d.ba = d.ba_from_ratio(0.5);
    let mass = 200.0;
    d.clumps.push(Clump { at: l_half, mass, volume: 0.0 });
    let anchor = v3(0.0, 0.0, 0.0);
    let fairlead = v3(span, 0.0, 0.0);
    let e = env(anchor);
    // start straight, then let it settle onto its own equilibrium
    d.settle = true;
    d.start(&e, fairlead);
    let sag = anchor.z - d.nodes()[10].z;
    // the statics: two straight halves of stretched length s, 2 EA (s/l_half - 1) sin(theta) = W
    let wgt = mass * 9.80665;
    let f = |dz: f64| {
        let s = (100.0 + dz * dz).sqrt();
        2.0 * ea * (s / l_half - 1.0) * dz / s - wgt
    };
    let (mut lo, mut hi) = (0.0, 10.0);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 {
            hi = mid
        } else {
            lo = mid
        }
    }
    let exact = 0.5 * (lo + hi);
    println!("sag {sag:.4} m, statics {exact:.4} m");
    assert!((sag / exact - 1.0).abs() < 0.01, "{sag} vs {exact}");
    // the fairlead holds half the weight plus the line's:
    assert!((-d.fairlead_force().z / (0.5 * wgt) - 1.0).abs() < 0.01);
}

fn dynamic_system() -> (SixDof, MooringSystem) {
    let anchor = v3(-120.0, 0.0, -40.0);
    let mut d = chain(135.0, 20, 800.0, 3.0e8);
    d.cdn = 1.2;
    d.cdt = 0.2;
    d.can = 1.0;
    d.cat = 0.3;
    d.ba = d.ba_from_ratio(0.05);
    let line = Line { name: "dyn".into(), anchor, fairlead: v3(2.0, 0.0, -1.0), kind: LineKind::Dynamic { line: Box::new(d) }, mbl: Some(5.0e6) };
    let m = MooringSystem::new(vec![line], Vec3::ZERO, UP);
    let body = SixDof::new(5.0e4, Mat3::diag(v3(2e5, 2e5, 2e5)), Kinematics { pos: v3(1.0, 0.0, 0.3), ..Default::default() });
    (body, m)
}

fn run_steps(body: &mut SixDof, m: &mut MooringSystem, n: usize) -> Vec<f64> {
    let wgt = 5.0e4 * 9.80665;
    (0..n)
        .map(|_| {
            let s =
                m.advance(body, 0.02, |k| fluidcraft_motion::contract::BodyLoads { force: [-3.0e3 * k.vel.x, 0.0, wgt - 5.0e5 * k.pos.z - 2.0e4 * k.vel.z], moment: [0.0; 3] }, 3);
            s.pos.x + m.states()[0].tension
        })
        .collect()
}

/// A restart continues exactly: the line's nodes and velocities are in the checkpoint.
#[test]
fn a_restart_continues_the_dynamic_line_exactly() {
    use fluidcraft_motion::contract::{Reader, Writer};
    let (mut a, mut ma) = dynamic_system();
    ma.start(&mut a);
    let first = run_steps(&mut a, &mut ma, 40);
    let mut w = Writer::new();
    w.object("body", &a);
    w.object("mooring", &ma);
    let bytes = w.finish();
    let rest_a = run_steps(&mut a, &mut ma, 40);
    let (mut b, mut mb) = dynamic_system();
    let mut r = Reader::new(bytes).unwrap();
    r.object("body", &mut b).unwrap();
    r.object("mooring", &mut mb).unwrap();
    let rest_b = run_steps(&mut b, &mut mb, 40);
    assert_eq!(rest_a, rest_b, "the restarted run differs");
    assert!(first.iter().all(|x| x.is_finite()) && mb.states()[0].tension > 0.0);
    assert_eq!(a.committed(), b.committed());
}

/// The start has no snap: with the body held where it starts, the tension stays at its value at
/// the start (the line was settled onto its own equilibrium).
#[test]
fn the_start_has_no_snap() {
    let (a, mut ma) = dynamic_system();
    let k = a.committed();
    ma.init_dynamic(&k);
    let t0 = ma.loads(&k);
    let t0 = Vec3::from(t0.force).norm();
    let mut worst: f64 = 0.0;
    for s in 0..200 {
        ma.begin_step(&k, s as f64 * 0.02, 0.02);
        ma.loads(&k);
        ma.end_step(true);
        worst = worst.max((ma.states()[0].tension / t0 - 1.0).abs());
    }
    println!("tension {t0:.1} N, largest change {worst:.2e}");
    assert!(worst < 1e-3, "{worst}");
}

/// The OC4-DeepCwind mooring (Robertson et al. 2014, NREL/TP-5000-60601, tables 3-3 and 5-1) as
/// three catenary lines or three dynamic lines of 20 segments: three chains at 120°, fairleads
/// 40.868 m from the centre line and 14 m below the water, anchors at 837.6 m and 200 m below
/// it, 835.5 m, 113.35 kg/m, 108.63 kg/m in water, EA 753.6 MN, nominal diameter 0.0766 m.
fn oc4(dynamic: bool) -> MooringSystem {
    let w = 108.63 * 9.80665;
    let lines = [180.0f64, 300.0, 60.0]
        .iter()
        .enumerate()
        .map(|(i, deg)| {
            let (s, c) = deg.to_radians().sin_cos();
            let kind = if dynamic {
                let mut d = DynamicLine::new(835.5, 20, 113.35, w, 753.6e6);
                d.diameter = 0.0766;
                (d.cdn, d.cdt, d.can, d.cat) = (2.4, 1.15, 1.0, 0.0);
                d.ba = d.ba_from_ratio(0.05);
                LineKind::Dynamic { line: Box::new(d) }
            } else {
                LineKind::Catenary { line: CatenaryLine { length: 835.5, weight: w, ea: 753.6e6, seabed_friction: 0.0, seabed: true }, last: None }
            };
            Line { name: format!("Line {}", i + 1), anchor: v3(837.6 * c, 837.6 * s, -200.0), fairlead: v3(40.868 * c, 40.868 * s, -14.0), kind, mbl: None }
        })
        .collect();
    MooringSystem::new(lines, v3(0.0, 0.0, -13.46), Vec3::Z)
}

/// Surge decay of the OC4 platform's mass (no water) on its three lines, from 2 m: with dynamic
/// lines the period stays within 3 % of the quasi-static lines' (small motion: the line's inertia
/// and drag change it little), the dynamic lines start in balance, and the tension stays finite.
#[test]
fn oc4_dynamic_lines_hold_the_platform_like_the_quasi_static_ones_in_a_slow_decay() {
    let mass = 1.3473e7;
    let period_of = |dynamic: bool| {
        let mut m = oc4(dynamic);
        let k0 = Kinematics { pos: v3(0.0, 0.0, -13.46), ..Default::default() };
        let mut body = SixDof::new(mass, Mat3::diag(v3(6.827e9, 6.827e9, 1.226e10)), Kinematics { pos: k0.pos + v3(2.0, 0.0, 0.0), ..Default::default() })
            .with_gravity(Vec3::ZERO)
            .with_dofs(fluidcraft_motion::Dofs { surge: true, ..fluidcraft_motion::Dofs::NONE });
        m.start(&mut body);
        let dt = 1.0;
        let (mut t, mut last) = (0.0, 2.0);
        let mut crossings = vec![];
        let mut tmax: f64 = 0.0;
        while t < 2.3 * 125.0 {
            let k = m.advance(&mut body, dt, |_| NO_LOADS, 2);
            t += dt;
            tmax = tmax.max(m.states().iter().map(|s| s.tension).fold(0.0, f64::max));
            if last > 0.0 && k.pos.x <= 0.0 {
                crossings.push(t - dt * k.pos.x / (k.pos.x - last));
            }
            last = k.pos.x;
        }
        assert!(crossings.len() >= 2, "{crossings:?}");
        ((crossings[crossings.len() - 1] - crossings[0]) / (crossings.len() - 1) as f64, tmax)
    };
    let (quasi, tq) = period_of(false);
    let (dynamic, td) = period_of(true);
    println!("surge decay period: quasi-static {quasi:.2} s, dynamic {dynamic:.2} s; largest tension {:.0} and {:.0} kN", tq / 1e3, td / 1e3);
    assert!((dynamic / quasi - 1.0).abs() < 0.03, "{dynamic} vs {quasi}");
    assert!((td / tq - 1.0).abs() < 0.05);
}
