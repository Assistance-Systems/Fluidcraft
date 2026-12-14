// SPDX-License-Identifier: AGPL-3.0-or-later
//! WP-MOT-05: the launch calculator (Utskytingskalkulator).
//!
//! A free-fall lifeboat slides down its ramp, tips over the ramp end and falls. The CFD run only
//! needs to start just above the water, so this calculator integrates the three phases as a
//! planar rigid body (x forward, z up, pitch positive bow-down) and hands the CFD its state:
//! position, velocity, pitch and pitch rate when the lowest hull point is 0.3–0.5 m above the
//! water. The user gives physical inputs only (ramp angle, height, slide length, friction,
//! mass, CG, pitch inertia, keel line) and never types an impact speed.
//!
//! 1. **Skid**: the keel lies on the ramp, the boat slides with a = g(sin β − μ cos β) − drag/m.
//!    Ends when the CG is over the ramp end.
//! 2. **Rotation**: the keel rests on the ramp end (a line contact seen in 2D as a point). The
//!    boat slides over the edge and pitches; the contact force N is solved from the condition
//!    that the keel stays on the edge (Lagrange multiplier, with Baumgarte stabilisation), and
//!    friction μN acts along the keel. Ends when the stern passes the edge or N drops to zero.
//! 3. **Free fall**: gravity and air drag ½ρ C_D A |v| v, constant pitch rate. Ends at the
//!    hand-off height.
//!
//! Sources: Newton–Euler equations for a planar rigid body with a unilateral sliding contact
//! (e.g. Meriam & Kraige, *Engineering Mechanics: Dynamics*, ch. 6); Baumgarte (1972) for the
//! constraint stabilisation. The phase split follows the usual description of free-fall
//! lifeboat launching (e.g. Boef 1992, *Launch and impact of free-fall lifeboats*, Ocean Eng.).

use crate::contract::{advise, Input, Issue, Resolved, RigidBodyState, Severity};
use crate::math::{v3, Quat, Vec3};
use crate::sixdof::STANDARD_GRAVITY;
use crate::state::Kinematics;
use serde::{Deserialize, Serialize};

/// The straight part of the keel that slides on the ramp, in geometry coordinates.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct KeelLine {
    /// x of the aft end of the skid [m].
    pub aft_x: f64,
    /// x of the forward end of the skid [m].
    pub fore_x: f64,
    /// Height of the skid line [m].
    pub z: f64,
}

/// Inputs of the launch calculator, all physical.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct LaunchParams {
    /// Name of the body being launched (for the tree path of issues).
    pub body: String,
    /// Fully loaded mass [kg].
    pub mass: f64,
    /// Pitch moment of inertia about the CG [kg·m²].
    pub pitch_inertia: f64,
    /// CG in geometry coordinates [m] (x forward, z up; y is ignored).
    pub cg: Vec3,
    pub keel: KeelLine,
    /// Hull points in geometry coordinates used to find the lowest point for the hand-off (for
    /// example the vertices of the hull). Empty: the keel ends.
    pub hull_points: Vec<Vec3>,
    /// Ramp angle below horizontal [deg].
    pub ramp_angle_deg: f64,
    /// Height of the ramp end above still water [m].
    pub ramp_end_height: f64,
    /// Distance the boat slides along the ramp before its CG is over the ramp end [m].
    pub slide_length: f64,
    /// Friction coefficient between skid and ramp (steel on greased steel ≈ 0.05–0.1).
    pub friction: f64,
    /// Drag coefficient × frontal area [m²]; 0 neglects air drag.
    pub drag_area: f64,
    /// Air density [kg/m³].
    pub air_density: f64,
    /// Height of the lowest hull point above the water at which the CFD takes over [m].
    /// None: automatic (0.4 m).
    pub handoff_height: Option<f64>,
    /// Integration step [s]. None: automatic.
    pub dt: Option<f64>,
}

impl Default for LaunchParams {
    fn default() -> Self {
        LaunchParams {
            body: "Lifeboat".into(),
            mass: 10_000.0,
            pitch_inertia: 60_000.0,
            cg: v3(0.0, 0.0, 1.2),
            keel: KeelLine { aft_x: -4.0, fore_x: 4.0, z: 0.0 },
            hull_points: vec![],
            ramp_angle_deg: 35.0,
            ramp_end_height: 20.0,
            slide_length: 3.0,
            friction: 0.08,
            drag_area: 0.0,
            air_density: 1.225,
            handoff_height: None,
            dt: None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Phase {
    Skid,
    Rotation,
    FreeFall,
}

/// A phase change, for the study steps "start", "release" and "impact" and the timeline.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LaunchEvent {
    pub t: f64,
    pub phase: Phase,
    pub what: String,
}

/// One trajectory sample (CG, world frame; water surface at z = 0, ramp end at x = 0).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct TrajectoryPoint {
    pub t: f64,
    pub phase: Phase,
    pub x: f64,
    pub z: f64,
    pub pitch_deg: f64,
    pub vx: f64,
    pub vz: f64,
    pub pitch_rate_deg_s: f64,
    /// Contact force on the ramp [N] (0 in free fall).
    pub contact_force: f64,
}

/// What the CFD run starts from.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct HandOff {
    /// Body state at hand-off: CG position, orientation, velocities (world frame).
    pub state: RigidBodyState,
    /// Time since the boat started sliding [s].
    pub time: f64,
    /// Height of the lowest hull point above the water [m].
    pub height_above_water: Resolved<f64>,
    pub pitch_deg: f64,
    pub pitch_rate_deg_s: f64,
    /// CG speed [m/s].
    pub speed: f64,
    /// Angle of the CG velocity below horizontal [deg].
    pub path_angle_deg: f64,
    pub events: Vec<LaunchEvent>,
    pub trajectory: Vec<TrajectoryPoint>,
    /// Warnings found while solving (e.g. friction near the sliding limit).
    pub issues: Vec<Issue>,
}

fn iss(node: &str, sev: Severity, rule: &str, msg: String, fix: &str, _field: &str) -> Issue {
    advise(sev, node, rule, msg, fix)
}

/// Planar state [x, z, θ, vx, vz, ω].
type S6 = [f64; 6];

fn rot(th: f64, b: Vec3) -> Vec3 {
    // rotation by θ about +y
    let (s, c) = th.sin_cos();
    v3(c * b.x + s * b.z, b.y, -s * b.x + c * b.z)
}

/// The launch calculator (roadmap contract `LaunchPhase::solve(params) -> HandOff`).
pub struct LaunchPhase;

impl LaunchPhase {
    /// Preflight of the inputs; errors stop [`LaunchPhase::solve`].
    pub fn check(p: &LaunchParams) -> Vec<Issue> {
        let node = format!("bodies/{}/launch", p.body);
        let mut out = vec![];
        let beta = p.ramp_angle_deg.to_radians();
        if !(p.mass > 0.0) {
            out.push(iss(&node, Severity::Error, "launch.mass", format!("The mass is {} kg.", p.mass), "Enter the fully loaded mass in kg.", "mass"));
        }
        if !(p.pitch_inertia > 0.0) {
            out.push(iss(
                &node,
                Severity::Error,
                "launch.inertia",
                "The pitch inertia must be above zero.".into(),
                "Enter Iyy about the CG from the weight calculation (typical: m·(0.25·L)²).",
                "pitch_inertia",
            ));
        }
        if !(p.ramp_angle_deg > 0.0 && p.ramp_angle_deg < 90.0) {
            out.push(iss(
                &node,
                Severity::Error,
                "launch.ramp_angle",
                format!("The ramp angle {}° is outside 0–90°.", p.ramp_angle_deg),
                "Enter the ramp angle below horizontal, typically 30–40°.",
                "ramp_angle_deg",
            ));
        } else if beta.sin() <= p.friction * beta.cos() {
            out.push(iss(
                &node,
                Severity::Error,
                "launch.no_slide",
                format!("With friction {} on a {}° ramp the boat will not start sliding (it needs tan β > μ, here {:.3}).", p.friction, p.ramp_angle_deg, beta.tan()),
                "Lower the friction coefficient (greased skids are 0.05–0.1) or check the ramp angle.",
                "friction",
            ));
        }
        if p.keel.fore_x <= p.keel.aft_x {
            out.push(iss(
                &node,
                Severity::Error,
                "launch.keel",
                "The forward end of the skid is not ahead of the aft end.".into(),
                "Give the skid from aft (smaller x) to forward (larger x).",
                "keel",
            ));
        } else if !(p.cg.x > p.keel.aft_x && p.cg.x < p.keel.fore_x) {
            out.push(iss(
                &node,
                Severity::Warning,
                "launch.cg_over_keel",
                "The CG is not above the skid, so the boat would tip before it slides.".into(),
                "Check the CG x coordinate and the skid ends.",
                "cg",
            ));
        }
        if p.cg.z <= p.keel.z {
            out.push(iss(
                &node,
                Severity::Error,
                "launch.cg_below_keel",
                "The CG is at or below the skid line.".into(),
                "Check the CG height and the skid height (same frame and units, m).",
                "cg",
            ));
        }
        if p.slide_length < 0.0 {
            out.push(iss(
                &node,
                Severity::Error,
                "launch.slide_length",
                "The slide length is negative.".into(),
                "Enter how far the boat slides before its CG is over the ramp end (0 if it starts there).",
                "slide_length",
            ));
        }
        let h = p.handoff_height.unwrap_or(0.4);
        if p.ramp_end_height <= h + 0.5 {
            out.push(iss(
                &node,
                Severity::Error,
                "launch.too_low",
                format!("The ramp end is only {} m above the water.", p.ramp_end_height),
                "Enter the height of the ramp end above still water (drop height), in m.",
                "ramp_end_height",
            ));
        }
        if let Some(h) = p.handoff_height {
            if !(0.3..=0.5).contains(&h) {
                out.push(iss(
                    &node,
                    Severity::Warning,
                    "launch.handoff",
                    format!("The hand-off height {h} m is outside the usual 0.3–0.5 m."),
                    "Use the automatic value unless you have a reason: lower risks starting inside the water, higher wastes CFD time in air.",
                    "handoff_height",
                ));
            }
        }
        out
    }

    pub fn solve(p: &LaunchParams) -> Result<HandOff, Vec<Issue>> {
        let node = format!("bodies/{}/launch", p.body);
        let mut issues = LaunchPhase::check(p);
        if issues.iter().any(|i| i.severity == Severity::Error) {
            return Err(issues);
        }
        let g = STANDARD_GRAVITY;
        let beta = p.ramp_angle_deg.to_radians();
        let m = p.mass;
        let iyy = p.pitch_inertia;
        // body coordinates relative to the CG (2D: x, z)
        let zk = p.keel.z - p.cg.z;
        let (xa, xf) = (p.keel.aft_x - p.cg.x, p.keel.fore_x - p.cg.x);
        let pts: Vec<Vec3> = if p.hull_points.is_empty() { vec![v3(xa, 0.0, zk), v3(xf, 0.0, zk)] } else { p.hull_points.iter().map(|q| *q - p.cg).collect() };
        let handoff = match p.handoff_height {
            Some(h) => Resolved::user(h),
            None => Resolved::auto(
                0.4,
                "motion.launch.handoff_height",
                "middle of the 0.3–0.5 m band: close enough to save CFD time in air, far enough that the start is surely dry",
                vec![],
            ),
        };
        let h_off = handoff.value;
        let dt = p.dt.unwrap_or(1e-4);
        let edge = v3(0.0, 0.0, p.ramp_end_height);
        let t_r = v3(beta.cos(), 0.0, -beta.sin());
        let drag = |v: Vec3| -> Vec3 { v * (-0.5 * p.air_density * p.drag_area * v.norm()) };
        let gv = v3(0.0, 0.0, -g);

        // initial state: keel on the ramp, CG foot `slide_length` before the edge
        let foot = edge - t_r * p.slide_length;
        let cg0 = foot - rot(beta, v3(0.0, 0.0, zk));
        let mut s: S6 = [cg0.x, cg0.z, beta, 0.0, 0.0, 0.0];
        let mut t = 0.0;
        let mut traj = vec![];
        let mut events = vec![LaunchEvent { t: 0.0, phase: Phase::Skid, what: "release: the boat starts sliding".into() }];
        let pos = |s: &S6| v3(s[0], 0.0, s[1]);
        let vel = |s: &S6| v3(s[3], 0.0, s[4]);

        // ---- phase 1: skid along the ramp
        let skid = |s: &S6| -> (S6, f64) {
            let v = vel(s);
            let n_force = m * g * beta.cos();
            // kinetic friction from the start: the preflight ensures tan β > μ
            let a = (g * beta.sin() - p.friction * n_force / m + drag(v).dot(t_r) / m).max(0.0);
            let acc = t_r * a;
            ([s[3], s[4], 0.0, acc.x, acc.z, 0.0], n_force)
        };
        // along-ramp distance of the CG foot past its start
        let slid = |s: &S6| (pos(s) + rot(beta, v3(0.0, 0.0, zk)) - foot).dot(t_r);
        if p.slide_length > 0.0 {
            let (ns, nt) = integrate(s, t, dt, &skid, |s| p.slide_length - slid(s), &mut traj, Phase::Skid, 60.0);
            s = ns;
            t = nt;
        }
        events.push(LaunchEvent { t, phase: Phase::Rotation, what: format!("tipping starts: the CG is over the ramp end at {:.2} m/s", vel(&s).norm()) });

        // ---- phase 2: rotation over the ramp end
        let lambda = 200.0; // Baumgarte rate [1/s]
        let contact = |s: &S6| -> (S6, f64) {
            let (c, th, w) = (pos(s), s[2], s[5]);
            let v = vel(s);
            let n = rot(th, Vec3::Z);
            let tt = rot(th, Vec3::X);
            let r = edge - c;
            // slip velocity of the keel point at the edge, along the keel
            let vp = v + v3(w * r.z, 0.0, -w * r.x);
            let slip = vp.dot(tt);
            let mu_s = if slip.abs() > 1e-9 { -p.friction * slip.signum() } else { 0.0 };
            let k = n + tt * mu_s;
            let rxk = r.z * k.x - r.x * k.z;
            let d = r.dot(n);
            let dd = -v.dot(n) + w * r.dot(tt);
            let target = -2.0 * lambda * dd - lambda * lambda * (d - zk);
            let fd = drag(v);
            // constraint: −a·n − 2ω v·t + α r·t − ω² r·n = target, a = g + D/m + N k/m, α = N (r×k)/I
            let coef = -1.0 / m + rxk * r.dot(tt) / iyy;
            let rhs = target + (gv + fd / m).dot(n) + 2.0 * w * v.dot(tt) + w * w * r.dot(n);
            let nf = rhs / coef;
            let acc = gv + fd / m + k * (nf / m);
            let alpha = nf * rxk / iyy;
            ([s[3], s[4], s[5], acc.x, acc.z, alpha], nf)
        };
        // contact location along the keel (body x of the edge)
        let xi = |s: &S6| rot(-s[2], edge - pos(s)).x;
        let start_rot = traj.len();
        let (ns, nt) = integrate(s, t, dt, &contact, |s| (xi(s) - xa).min(contact(s).1), &mut traj, Phase::Rotation, 60.0);
        s = ns;
        t = nt;
        let left_by_stern = xi(&s) - xa <= 1e-6;
        events.push(LaunchEvent {
            t,
            phase: Phase::FreeFall,
            what: if left_by_stern { "free fall: the stern leaves the ramp".into() } else { "free fall: the boat lifts off the ramp end".into() },
        });
        if traj.len() > start_rot && traj[start_rot..].iter().any(|q| q.contact_force < -1e-6 * m * g) {
            issues.push(iss(&node, Severity::Warning, "launch.contact_negative", "The contact force went negative during tipping.".into(), "Reduce the integration step.", "dt"));
        }

        // ---- phase 3: free fall to the hand-off height
        let fall = |s: &S6| -> (S6, f64) {
            let acc = gv + drag(vel(s)) / m;
            ([s[3], s[4], s[5], acc.x, acc.z, 0.0], 0.0)
        };
        let lowest = |s: &S6| pts.iter().map(|q| (pos(s) + rot(s[2], *q)).z).fold(f64::INFINITY, f64::min);
        if lowest(&s) <= h_off {
            issues.push(iss(
                &node,
                Severity::Warning,
                "launch.handoff_during_contact",
                "The boat reaches the hand-off height while still on the ramp.".into(),
                "Raise the ramp end height or check the hull points.",
                "ramp_end_height",
            ));
        } else {
            let (ns, nt) = integrate(s, t, dt, &fall, |s| lowest(s) - h_off, &mut traj, Phase::FreeFall, 60.0);
            s = ns;
            t = nt;
        }
        events.push(LaunchEvent { t, phase: Phase::FreeFall, what: format!("hand-off to CFD: lowest hull point {:.2} m above the water", lowest(&s)) });

        let k = Kinematics { pos: pos(&s), quat: Quat::from_axis_angle(Vec3::Y, s[2]), vel: vel(&s), omega: v3(0.0, s[5], 0.0), acc: gv + drag(vel(&s)) / m, alpha: Vec3::ZERO };
        let hv = Resolved { value: lowest(&s), ..handoff };
        let v = vel(&s);
        Ok(HandOff {
            state: k.into(),
            time: t,
            height_above_water: hv,
            pitch_deg: s[2].to_degrees(),
            pitch_rate_deg_s: s[5].to_degrees(),
            speed: v.norm(),
            path_angle_deg: (-v.z).atan2(v.x).to_degrees(),
            events,
            trajectory: traj,
            issues,
        })
    }

    /// The inputs explained as auto values (for the properties panel).
    pub fn explain_handoff(p: &LaunchParams) -> Resolved<f64> {
        match p.handoff_height {
            Some(h) => Resolved::user(h),
            None => Resolved::auto(0.4, "motion.launch.handoff_height", "middle of the 0.3–0.5 m band", vec![Input::new("band", "0.3–0.5 m")]),
        }
    }
}

/// RK4 until `event(s)` crosses zero from above (or `t_max`), the crossing located by
/// bisection on the last step. Records samples every ~1 ms.
fn integrate(mut s: S6, mut t: f64, dt: f64, f: &dyn Fn(&S6) -> (S6, f64), event: impl Fn(&S6) -> f64, traj: &mut Vec<TrajectoryPoint>, phase: Phase, t_max: f64) -> (S6, f64) {
    let rk4 = |s: &S6, h: f64| -> S6 {
        let add = |a: &S6, b: &S6, k: f64| -> S6 { std::array::from_fn(|i| a[i] + k * b[i]) };
        let k1 = f(s).0;
        let k2 = f(&add(s, &k1, h / 2.0)).0;
        let k3 = f(&add(s, &k2, h / 2.0)).0;
        let k4 = f(&add(s, &k3, h)).0;
        std::array::from_fn(|i| s[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]))
    };
    let sample = |s: &S6, t: f64, traj: &mut Vec<TrajectoryPoint>| {
        traj.push(TrajectoryPoint { t, phase, x: s[0], z: s[1], pitch_deg: s[2].to_degrees(), vx: s[3], vz: s[4], pitch_rate_deg_s: s[5].to_degrees(), contact_force: f(s).1 });
    };
    let every = ((1e-3 / dt).round() as usize).max(1);
    let mut n = 0usize;
    sample(&s, t, traj);
    if event(&s) <= 0.0 {
        return (s, t);
    }
    while t < t_max {
        let s1 = rk4(&s, dt);
        if event(&s1) <= 0.0 {
            // bisection on the step length
            let (mut lo, mut hi) = (0.0, dt);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if event(&rk4(&s, mid)) > 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            s = rk4(&s, hi);
            t += hi;
            sample(&s, t, traj);
            return (s, t);
        }
        s = s1;
        t += dt;
        n += 1;
        if n.is_multiple_of(every) {
            sample(&s, t, traj);
        }
    }
    (s, t)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base() -> LaunchParams {
        LaunchParams::default()
    }

    #[test]
    fn skid_exit_speed_is_exact() {
        let p = base();
        let r = LaunchPhase::solve(&p).unwrap();
        let b = p.ramp_angle_deg.to_radians();
        let v_exact = (2.0 * STANDARD_GRAVITY * (b.sin() - p.friction * b.cos()) * p.slide_length).sqrt();
        let tip = r.trajectory.iter().find(|q| q.phase == Phase::Rotation).unwrap();
        let v = (tip.vx * tip.vx + tip.vz * tip.vz).sqrt();
        assert!((v - v_exact).abs() < 1e-9, "{v} vs {v_exact}");
    }

    #[test]
    fn energy_is_conserved_without_friction_and_drag() {
        let p = LaunchParams { friction: 0.0, ..base() };
        let r = LaunchPhase::solve(&p).unwrap();
        let e =
            |q: &TrajectoryPoint| 0.5 * p.mass * (q.vx * q.vx + q.vz * q.vz) + 0.5 * p.pitch_inertia * q.pitch_rate_deg_s.to_radians().powi(2) + p.mass * STANDARD_GRAVITY * q.z;
        let e0 = e(&r.trajectory[0]);
        let worst = r.trajectory.iter().map(|q| (e(q) - e0).abs() / e0).fold(0.0, f64::max);
        assert!(worst < 1e-6, "{worst}");
        // the boat pitches bow-down and leaves steeper than the ramp
        assert!(r.pitch_deg > p.ramp_angle_deg && r.pitch_rate_deg_s > 0.0);
    }

    #[test]
    fn handoff_height_and_free_fall_kinematics() {
        let p = base();
        let r = LaunchPhase::solve(&p).unwrap();
        assert!((r.height_above_water.value - 0.4).abs() < 1e-6);
        assert!(r.height_above_water.is_auto());
        // after leaving the ramp: constant horizontal speed and pitch rate, vertical a = −g
        let ff: Vec<_> = r.trajectory.iter().filter(|q| q.phase == Phase::FreeFall).collect();
        let (a, b) = (ff[1], ff[ff.len() - 1]);
        assert!((a.vx - b.vx).abs() < 1e-9 && (a.pitch_rate_deg_s - b.pitch_rate_deg_s).abs() < 1e-9);
        assert!(((b.vz - a.vz) / (b.t - a.t) + STANDARD_GRAVITY).abs() < 1e-6);
        // drop of about 20 m: speed near sqrt(2 g h)
        assert!(r.speed > 15.0 && r.speed < 25.0, "{}", r.speed);
        assert_eq!(r.events.len(), 4);
    }

    #[test]
    fn friction_and_drag_slow_the_boat() {
        let r0 = LaunchPhase::solve(&LaunchParams { friction: 0.0, ..base() }).unwrap();
        let r1 = LaunchPhase::solve(&base()).unwrap();
        let r2 = LaunchPhase::solve(&LaunchParams { drag_area: 5.0, ..base() }).unwrap();
        assert!(r1.speed < r0.speed && r2.speed < r1.speed);
    }

    #[test]
    fn step_convergence() {
        let a = LaunchPhase::solve(&LaunchParams { dt: Some(2e-4), ..base() }).unwrap();
        let b = LaunchPhase::solve(&LaunchParams { dt: Some(1e-4), ..base() }).unwrap();
        assert!((a.pitch_deg - b.pitch_deg).abs() < 1e-4 && (a.speed - b.speed).abs() < 1e-5, "{} {}", a.pitch_deg - b.pitch_deg, a.speed - b.speed);
    }

    #[test]
    fn preflight_blocks_impossible_inputs() {
        let e = LaunchPhase::solve(&LaunchParams { friction: 0.9, ..base() }).unwrap_err();
        assert!(e.iter().any(|i| i.rule == "launch.no_slide"));
        let e = LaunchPhase::solve(&LaunchParams { cg: v3(0.0, 0.0, -1.0), ..base() }).unwrap_err();
        assert!(e.iter().any(|i| i.rule == "launch.cg_below_keel"));
    }
}
