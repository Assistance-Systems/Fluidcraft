// SPDX-License-Identifier: AGPL-3.0-or-later
//! Bridge from the case setup (`fluidcraft_case::setup`, owned by S1) to this crate's models:
//! a setup `Body` becomes a [`BodySpec`] / [`SixDof`], its `Launch` becomes [`LaunchParams`],
//! [`motion_issues`] adds the motion preflight (CG inside the hull, physical inertia, launch
//! inputs, floating check) to the setup's own issues, without repeating the checks the setup
//! already makes. Where a command can put the problem right (`body.set`), the issue carries that
//! one-click fix.

use crate::body::{BodySpec, Dofs, HullSurface, InertiaInput, InitialPose};
use crate::contract::Issue;
use crate::contract::RigidBodyState;
use crate::hydrostatics::{mass_check, ExpectedFloating, MassCheckTolerance, SEA_WATER};
use crate::launch::{HandOff, KeelLine, LaunchParams, LaunchPhase};
use crate::math::Vec3;
use crate::sixdof::SixDof;
use fluidcraft_case::setup::{Body, BodyMotion, Setup};
use serde_json::json;

/// Rules the setup itself already checks; dropped from [`motion_issues`] to avoid doubles.
const COVERED_BY_SETUP: &[&str] =
    &["motion.mass.not_positive", "motion.inertia.not_positive", "launch.mass", "launch.inertia", "launch.ramp_angle"];

impl From<&Body> for BodySpec {
    fn from(b: &Body) -> BodySpec {
        let dofs = match &b.motion {
            BodyMotion::Fixed => Dofs::NONE,
            BodyMotion::Free { dofs: d } => Dofs { surge: d[0], sway: d[1], heave: d[2], roll: d[3], pitch: d[4], yaw: d[5] },
        };
        BodySpec {
            name: b.name.clone(),
            mass: b.mass,
            cg: b.cg.into(),
            inertia: InertiaInput::Principal { ixx: b.inertia[0], iyy: b.inertia[1], izz: b.inertia[2] },
            dofs,
            release_time: 0.0,
            // the body starts where its geometry is; a launch replaces this with the hand-off
            initial: InitialPose { cg_position: b.cg.into(), velocity: b.initial_velocity.into(), ..Default::default() },
        }
    }
}

/// The skid line estimated from the hull: the points within 2 % of the hull height above its
/// lowest point, from the aftmost to the foremost of them, at the lowest height.
pub fn keel_from_hull(hull: &HullSurface) -> Option<KeelLine> {
    let pts: Vec<Vec3> = hull.triangles.iter().flatten().copied().collect();
    let (zmin, zmax) = pts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p.z), b.max(p.z)));
    if !zmin.is_finite() {
        return None;
    }
    let band = zmin + 0.02 * (zmax - zmin);
    let low: Vec<&Vec3> = pts.iter().filter(|p| p.z <= band).collect();
    let (aft, fore) = low.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p.x), b.max(p.x)));
    (fore > aft).then_some(KeelLine { aft_x: aft, fore_x: fore, z: zmin })
}

/// Launch-calculator inputs for a body with a launch. The hull gives the skid line and the
/// points for the lowest-point hand-off; without it the skid is assumed under the CG.
pub fn launch_params(b: &Body, hull: Option<&HullSurface>) -> Option<LaunchParams> {
    let l = b.launch.as_ref()?;
    let keel = hull.and_then(keel_from_hull).unwrap_or(KeelLine { aft_x: b.cg[0] - 1.0, fore_x: b.cg[0] + 1.0, z: b.cg[2] - 1.0 });
    let hull_points = hull.map(|h| h.triangles.iter().flatten().copied().collect()).unwrap_or_default();
    Some(LaunchParams {
        body: b.name.clone(),
        mass: b.mass,
        pitch_inertia: b.inertia[1],
        cg: b.cg.into(),
        keel,
        hull_points,
        ramp_angle_deg: l.ramp_angle.to_degrees(),
        ramp_end_height: l.ramp_end_height,
        slide_length: l.slide_length,
        friction: l.friction.value,
        drag_area: l.drag_area.value,
        air_density: 1.225,
        handoff_height: Some(l.handoff_height.value),
        dt: None,
    })
}

/// Where the CFD takes over: the body's state at the start of the water-entry run, in the CFD
/// frame, and the pose the geometry (and so the mesh) was drawn in.
#[derive(Clone, Debug)]
pub struct StartPose {
    /// The body at the CFD start: CG position, orientation, velocity and angular velocity.
    /// Start the 6-DOF model from this.
    pub state: RigidBodyState,
    /// The pose of the geometry as drawn (CG at `Body::cg`, no rotation). A mesh built around the
    /// drawn geometry is put in the start pose before the run (`sea_mesh::mesh_in_pose`), as a mesh
    /// built in the hand-off pose (`sea_mesh::hull_in_pose`) already is. Either takes `state` as its
    /// [`crate::WholeDomainMotion`] reference, so that the first mesh update is the identity.
    pub reference: RigidBodyState,
    /// The launch calculation, when the body has a launch (events, trajectory, auto values).
    pub handoff: Option<HandOff>,
}

/// The start of the water-entry run for a setup body. Without a launch the body starts where
/// it is drawn with its starting speed. With a launch, the launch calculator runs and the
/// body starts at the hand-off: the launch frame has calm water at z = 0, so the hand-off is
/// lifted onto `water_level` (the `CalmWater` level) and kept above the drawn CG in x and y, so
/// the drawn domain stays around the boat.
pub fn start_pose(b: &Body, hull: Option<&HullSurface>, water_level: f64) -> Result<StartPose, Vec<Issue>> {
    let reference = RigidBodyState { pos: b.cg, ..Default::default() };
    let Some(p) = launch_params(b, hull) else {
        return Ok(StartPose { state: RigidBodyState { vel: b.initial_velocity, ..reference }, reference, handoff: None });
    };
    let h = LaunchPhase::solve(&p)?;
    let mut state = h.state;
    state.pos = [b.cg[0], b.cg[1], water_level + h.state.pos[2]];
    Ok(StartPose { state, reference, handoff: Some(h) })
}

/// A 6-DOF model for a setup body, started from [`start_pose`] (the launch hand-off when the
/// body has a launch). Gravity and coupling are left to the caller.
pub fn six_dof(b: &Body, hull: Option<&HullSurface>, water_level: f64) -> Result<SixDof, Vec<Issue>> {
    let spec = BodySpec::from(b);
    let start = start_pose(b, hull, water_level)?;
    let node = format!("bodies/{}", b.name);
    let i = spec.resolved_inertia(hull).map_err(|e| vec![Issue::error(node.as_str(), e).rule("motion.inertia.unavailable")])?.value;
    Ok(SixDof::new(spec.mass, i, start.state.into()).with_dofs(spec.dofs))
}

/// Motion preflight for a whole setup. `hull` gives a body's closed hull surface when the
/// geometry is loaded (None skips the geometry checks).
pub fn motion_issues(setup: &Setup, hull: impl Fn(&Body) -> Option<HullSurface>) -> Vec<Issue> {
    let mut out = vec![];
    for b in setup.bodies.iter() {
        let h = hull(b);
        let spec = BodySpec::from(b);
        let mut v = spec.check(h.as_ref());
        // a body the user set as fixed is meant not to move
        v.retain(|i| !matches!(b.motion, BodyMotion::Fixed) || i.rule != "motion.dofs.none");
        if let Some(p) = launch_params(b, h.as_ref()) {
            v.extend(LaunchPhase::check(&p));
        }
        if let (Some(h), true) = (h.as_ref(), b.free() && b.mass > 0.0) {
            if h.open_edges() == 0 && h.mass_properties().volume > 0.0 {
                v.extend(mass_check(&spec, h, SEA_WATER, &ExpectedFloating::default(), MassCheckTolerance::default()).issues);
            }
        }
        out.extend(v.into_iter().map(|i| body_fix(i, b, h.as_ref())));
    }
    out.retain(|i| !COVERED_BY_SETUP.contains(&i.rule.as_str()));
    out
}

fn set_body(i: Issue, label: String, b: Body) -> Issue {
    i.fix(label, "body.set", json!({ "body": b }))
}

/// The one-click fix for a body issue, where a `body.set` can put it right.
fn body_fix(i: Issue, b: &Body, hull: Option<&HullSurface>) -> Issue {
    let mut nb = b.clone();
    match i.rule.as_str() {
        "motion.cg.outside_hull" => {
            let Some(h) = hull else { return i };
            let mm = b.cg.map(|c| c / 1000.0);
            if h.contains(mm.into()) {
                nb.cg = mm;
                set_body(i, format!("Use metres: CG ({:.3}, {:.3}, {:.3}) m", mm[0], mm[1], mm[2]), nb)
            } else {
                let c = h.mass_properties().centroid;
                nb.cg = [c.x, c.y, c.z];
                set_body(i, format!("Put the CG at the hull's volume centre ({:.2}, {:.2}, {:.2}) m", c.x, c.y, c.z), nb)
            }
        }
        "motion.inertia.triangle" | "launch.inertia" if b.mass > 0.0 => {
            let Some(mp) = hull.map(|h| h.mass_properties()).filter(|m| m.volume > 0.0) else { return i };
            // a solid of the hull's shape with the body's mass: a first estimate, refined later
            let d = mp.inertia_unit_density.scale(b.mass / mp.volume).0;
            nb.inertia = [d[0][0], d[1][1], d[2][2]];
            set_body(i, format!("Estimate from the hull as a solid: Ixx {:.0}, Iyy {:.0}, Izz {:.0} kg·m²", nb.inertia[0], nb.inertia[1], nb.inertia[2]), nb)
        }
        "motion.dofs.none" => {
            nb.motion = BodyMotion::Fixed;
            set_body(i, "Make the body fixed".into(), nb)
        }
        "launch.handoff" => {
            let Some(l) = nb.launch.as_mut() else { return i };
            l.handoff_height = fluidcraft_case::setup::Launch::new(l.ramp_angle, l.ramp_end_height, l.slide_length).handoff_height;
            set_body(i, "Use the automatic hand-off height (0.4 m)".into(), nb)
        }
        "launch.no_slide" => {
            let Some(l) = nb.launch.as_mut() else { return i };
            let f = fluidcraft_case::setup::Launch::new(l.ramp_angle, l.ramp_end_height, l.slide_length).friction;
            if l.ramp_angle.tan() <= f.value {
                return i;
            }
            l.friction = f;
            set_body(i, "Use the typical skid friction (0.07)".into(), nb)
        }
        _ => i,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::v3;
    use fluidcraft_case::setup::Launch;
    use fluidcraft_case::Provenance;

    fn lifeboat() -> Body {
        Body {
            name: "Lifeboat".into(),
            surfaces: vec!["hull/hull".into()],
            mass: 8000.0,
            cg: [0.0, 0.0, 0.6],
            inertia: [4000.0, 40000.0, 40000.0],
            motion: BodyMotion::Free { dofs: [true, false, true, false, true, false] },
            initial_velocity: [0.0; 3],
            launch: Some(Launch::new(35f64.to_radians(), 20.0, 3.0)),
            mooring: Default::default(),
            provenance: Provenance::default(),
        }
    }

    fn hull() -> HullSurface {
        HullSurface::cuboid(v3(-4.0, -1.0, 0.0), v3(4.0, 1.0, 2.0))
    }

    #[test]
    fn body_and_launch_convert() {
        let b = lifeboat();
        let s = BodySpec::from(&b);
        assert_eq!(s.dofs, Dofs::planar_xz());
        let k = keel_from_hull(&hull()).unwrap();
        assert_eq!((k.aft_x, k.fore_x, k.z), (-4.0, 4.0, 0.0));
        let p = launch_params(&b, Some(&hull())).unwrap();
        assert!((p.ramp_angle_deg - 35.0).abs() < 1e-12 && (p.friction - 0.07).abs() < 1e-12);
        // the 6-DOF model starts at the launch hand-off: falling, pitched bow-down
        let m = six_dof(&b, Some(&hull()), 2.0).unwrap();
        let st = m.committed();
        assert!(st.vel.z < -10.0 && st.euler().1 > 0.5, "{st:?}");
        // in the CFD frame: above the drawn CG in x and y, lowest hull point 0.4 m above the water
        let sp = start_pose(&b, Some(&hull()), 2.0).unwrap();
        assert_eq!((sp.state.pos[0], sp.state.pos[1]), (0.0, 0.0));
        assert_eq!(sp.reference.pos, b.cg);
        let k = crate::Kinematics::from(sp.state);
        let low = hull().triangles.iter().flatten().map(|q| k.point_world(*q - crate::Vec3::from(b.cg)).z).fold(f64::INFINITY, f64::min);
        assert!((low - 2.4).abs() < 0.02, "{low}");
        // without a launch the body starts where it is drawn
        let mut nb = b.clone();
        nb.launch = None;
        nb.initial_velocity = [1.0, 0.0, 0.0];
        let sp = start_pose(&nb, None, 2.0).unwrap();
        assert!(sp.handoff.is_none() && sp.state.pos == nb.cg && sp.state.vel == [1.0, 0.0, 0.0]);
    }

    #[test]
    fn setup_preflight_adds_motion_checks_without_doubles() {
        let mut setup = Setup::default();
        let mut b = lifeboat();
        b.cg = [0.0, 0.0, 1500.0]; // mm typed as m
        setup.bodies.0.push(b);
        let issues = motion_issues(&setup, |_| Some(hull()));
        let rules: Vec<&str> = issues.iter().map(|i| i.rule.as_str()).collect();
        assert!(rules.contains(&"motion.cg.outside_hull"), "{rules:?}");
        assert!(issues.iter().all(|i| !COVERED_BY_SETUP.contains(&i.rule.as_str())));
        // the fixes are real setup commands, and applying them clears the issues
        for i in issues.iter().filter(|i| i.fix.is_some()) {
            let f = i.fix.as_ref().unwrap();
            assert!(["body.set"].contains(&f.command.as_str()), "{}", f.command);
            let mut p = f.params.clone();
            p["command"] = f.command.clone().into();
            setup.apply(serde_json::from_value(p).unwrap()).unwrap();
        }
        let after: Vec<String> = motion_issues(&setup, |_| Some(hull())).into_iter().map(|i| i.rule).collect();
        assert!(!after.iter().any(|r| r == "motion.cg.outside_hull"), "{after:?}");
        assert_eq!(setup.bodies.iter().next().unwrap().cg, [0.0, 0.0, 1.5], "mm read as m");
        assert!(issues.iter().all(|i| !COVERED_BY_SETUP.contains(&i.rule.as_str())));
        assert!(issues.iter().any(|i| i.node.0 == "bodies/Lifeboat"));
    }

    #[test]
    fn free_fall_template_runs_through_the_launch_calculator() {
        use fluidcraft_case::setup::templates::{free_fall_lifeboat, Lifeboat};
        let setup = free_fall_lifeboat(&Lifeboat {
            hull: "hull.stl".into(),
            scale: 1.0,
            mass: 14000.0,
            cg: [4.0, 0.0, 1.2],
            inertia: [2e4, 1e5, 1e5],
            drop_height: 32.0,
            ramp_angle: 35f64.to_radians(),
            slide_length: 6.0,
            water: "Sea water".into(),
            hull_length: None,
        });
        // a 9 m × 3 m × 3 m box standing in for the hull geometry
        let h = HullSurface::cuboid(v3(-0.5, -1.5, 0.0), v3(8.5, 1.5, 3.0));
        let issues = motion_issues(&setup, |_| Some(h.clone()));
        assert!(issues.iter().all(|i| !i.is_error()), "{issues:?}");
        let b = setup.bodies.iter().next().unwrap();
        let p = launch_params(b, Some(&h)).unwrap();
        let r = LaunchPhase::solve(&p).unwrap();
        assert!(r.speed > 20.0 && r.speed < 27.0, "{}", r.speed);
    }

    #[test]
    fn every_motion_fix_applies_and_clears_its_issue() {
        let mut setup = Setup::default();
        let mut b = lifeboat();
        b.inertia = [4000.0, 40000.0, 400000.0]; // breaks Izz <= Ixx + Iyy
        let l = b.launch.as_mut().unwrap();
        l.handoff_height = fluidcraft_case::Resolved::user(2.0);
        l.friction = fluidcraft_case::Resolved::user(0.9);
        setup.bodies.0.push(b);
        let mut fixed = lifeboat();
        fixed.name = "Davit".into();
        fixed.launch = None;
        fixed.motion = BodyMotion::Free { dofs: [false; 6] };
        setup.bodies.0.push(fixed);
        let want = ["motion.inertia.triangle", "launch.handoff", "launch.no_slide", "motion.dofs.none"];
        // a fix replaces the whole object, so take each one from a fresh check (as the app does)
        for r in want {
            let issues = motion_issues(&setup, |_| Some(hull()));
            let i = issues.iter().find(|i| i.rule == r).unwrap_or_else(|| panic!("no {r} in {issues:?}"));
            let f = i.fix.as_ref().unwrap_or_else(|| panic!("{r} has no fix"));
            let mut p = f.params.clone();
            p["command"] = f.command.clone().into();
            setup.apply(serde_json::from_value(p).unwrap()).unwrap();
        }
        let after: Vec<String> = motion_issues(&setup, |_| Some(hull())).into_iter().map(|i| i.rule).collect();
        assert!(want.iter().all(|r| !after.iter().any(|a| a == r)), "{after:?}");
    }
}
