// SPDX-License-Identifier: AGPL-3.0-or-later
//! WP-MOT-01: the "moving body" object (Legeme / STAR: DFBI body, Fluent: six-DOF zone).
//!
//! Everything about one moving body sits here: mass, centre of gravity, inertia (typed, from
//! radii of gyration, or from the hull geometry), which motions are free, when it is released,
//! and where it starts. [`BodySpec::check`] is the preflight: it catches the typical mistakes
//! (inertia not physical, CG outside the hull, nothing free to move) and says how to fix them.
//!
//! Coordinates: the body frame is the geometry's own frame (the CAD frame of the hull). The CG
//! is given in that frame. At t = 0 the body frame is placed in the world by `initial`.

use crate::contract::{advise, Input, Issue, Resolved, Severity};
use crate::math::{v3, Mat3, Quat, Vec3};
use crate::state::Kinematics;
use serde::{Deserialize, Serialize};

/// Which of the six motions are free. Translations are along world axes; rotations are about
/// world axes through the CG. For a 2D case (x–z plane) use [`Dofs::planar_xz`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Dofs {
    /// Translation along x (STAR: surge when x is forward).
    pub surge: bool,
    pub sway: bool,
    pub heave: bool,
    /// Rotation about x.
    pub roll: bool,
    pub pitch: bool,
    pub yaw: bool,
}

impl Default for Dofs {
    fn default() -> Self {
        Dofs::ALL
    }
}

impl Dofs {
    pub const ALL: Dofs = Dofs { surge: true, sway: true, heave: true, roll: true, pitch: true, yaw: true };
    pub const NONE: Dofs = Dofs { surge: false, sway: false, heave: false, roll: false, pitch: false, yaw: false };
    /// Motion in the x–z plane: surge, heave and pitch (the free-fall lifeboat in 2D).
    pub const fn planar_xz() -> Dofs {
        Dofs { surge: true, sway: false, heave: true, roll: false, pitch: true, yaw: false }
    }
    pub const fn heave_only() -> Dofs {
        Dofs { surge: false, sway: false, heave: true, roll: false, pitch: false, yaw: false }
    }
    pub fn translation_mask(&self) -> Vec3 {
        v3(self.surge as u8 as f64, self.sway as u8 as f64, self.heave as u8 as f64)
    }
    pub fn rotation_mask(&self) -> Vec3 {
        v3(self.roll as u8 as f64, self.pitch as u8 as f64, self.yaw as u8 as f64)
    }
    pub fn count(&self) -> usize {
        [self.surge, self.sway, self.heave, self.roll, self.pitch, self.yaw].iter().filter(|&&b| b).count()
    }
}

/// How the inertia is given. Moments are about the CG, in the body frame.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum InertiaInput {
    /// Principal moments along the body axes [kg·m²].
    Principal { ixx: f64, iyy: f64, izz: f64 },
    /// Full symmetric tensor [kg·m²] (products of inertia with the usual minus sign included).
    Tensor { tensor: Mat3 },
    /// Radii of gyration [m]: I = m·k².
    RadiiOfGyration { kxx: f64, kyy: f64, kzz: f64 },
    /// Solid of uniform density filling the hull, scaled to the given mass.
    FromGeometry,
    /// Rule of thumb from the hull's length and beam: kxx = 0.35·B, kyy = kzz = 0.25·L.
    /// Only for a first run; replace with the real values from the weight calculation.
    Estimate,
}

/// Initial placement and velocity of the body (world frame).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct InitialPose {
    /// World position of the CG [m].
    pub cg_position: Vec3,
    /// Roll, pitch, yaw [deg] (z-y'-x''; positive pitch lowers the bow).
    pub orientation_deg: Vec3,
    /// CG velocity [m/s].
    pub velocity: Vec3,
    /// Angular velocity [deg/s], world axes.
    pub angular_velocity_deg: Vec3,
}

impl Default for InitialPose {
    fn default() -> Self {
        InitialPose { cg_position: Vec3::ZERO, orientation_deg: Vec3::ZERO, velocity: Vec3::ZERO, angular_velocity_deg: Vec3::ZERO }
    }
}

/// A closed triangulated hull in body-frame coordinates (outward normals, counter-clockwise
/// vertex order seen from outside).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct HullSurface {
    pub triangles: Vec<[Vec3; 3]>,
}

/// The moving body object.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct BodySpec {
    pub name: String,
    /// Total mass [kg], fully loaded (people, fuel, equipment).
    pub mass: f64,
    /// CG in body (geometry) coordinates [m].
    pub cg: Vec3,
    pub inertia: InertiaInput,
    pub dofs: Dofs,
    /// The body is held fixed until this time [s], then moves freely.
    pub release_time: f64,
    pub initial: InitialPose,
}

impl Default for BodySpec {
    fn default() -> Self {
        BodySpec { name: "Body".into(), mass: 1.0, cg: Vec3::ZERO, inertia: InertiaInput::FromGeometry, dofs: Dofs::ALL, release_time: 0.0, initial: InitialPose::default() }
    }
}

/// Volume, centroid and inertia of a solid of unit density bounded by a closed surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MassProperties {
    pub volume: f64,
    pub centroid: Vec3,
    /// Inertia about the centroid for unit density [m⁵].
    pub inertia_unit_density: Mat3,
    pub bbox_min: Vec3,
    pub bbox_max: Vec3,
}

impl HullSurface {
    /// Mass properties by signed tetrahedra from the origin (divergence theorem).
    pub fn mass_properties(&self) -> MassProperties {
        let mut vol = 0.0;
        let mut first = Vec3::ZERO;
        let mut cov = Mat3::ZERO; // ∫ x xᵀ dV
        let canon = Mat3([[2.0, 1.0, 1.0], [1.0, 2.0, 1.0], [1.0, 1.0, 2.0]]).scale(1.0 / 120.0);
        let (mut lo, mut hi) = (v3(f64::MAX, f64::MAX, f64::MAX), v3(f64::MIN, f64::MIN, f64::MIN));
        for t in &self.triangles {
            let a = Mat3::from_cols(t[0], t[1], t[2]);
            let d = a.det();
            vol += d / 6.0;
            first += (t[0] + t[1] + t[2]) * (d / 24.0);
            cov = cov.add(&a.mul_mat(&canon).mul_mat(&a.transpose()).scale(d));
            for p in t {
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
        }
        let c = if vol != 0.0 { first / vol } else { Vec3::ZERO };
        // shift covariance to the centroid
        let mut cc = cov.0;
        for i in 0..3 {
            for j in 0..3 {
                cc[i][j] -= vol * c[i] * c[j];
            }
        }
        let tr = cc[0][0] + cc[1][1] + cc[2][2];
        let inertia = Mat3::diag(v3(tr, tr, tr)).add(&Mat3(cc).scale(-1.0));
        MassProperties { volume: vol, centroid: c, inertia_unit_density: inertia, bbox_min: lo, bbox_max: hi }
    }

    /// Generalised winding number of the surface around `p` (1 inside, 0 outside), from the
    /// solid angle of each triangle (Van Oosterom & Strackee 1983).
    pub fn winding_number(&self, p: Vec3) -> f64 {
        let mut omega = 0.0;
        for t in &self.triangles {
            let (a, b, c) = (t[0] - p, t[1] - p, t[2] - p);
            let (la, lb, lc) = (a.norm(), b.norm(), c.norm());
            let num = a.dot(b.cross(c));
            let den = la * lb * lc + a.dot(b) * lc + a.dot(c) * lb + b.dot(c) * la;
            omega += 2.0 * num.atan2(den);
        }
        omega / (4.0 * std::f64::consts::PI)
    }

    pub fn contains(&self, p: Vec3) -> bool {
        self.winding_number(p) > 0.5
    }

    /// Number of edges not shared by exactly two triangles with opposite orientation
    /// (0 for a closed, consistently oriented surface).
    pub fn open_edges(&self) -> usize {
        use std::collections::HashMap;
        let key = |p: Vec3| (p.x.to_bits(), p.y.to_bits(), p.z.to_bits());
        let mut count: HashMap<((u64, u64, u64), (u64, u64, u64)), i32> = HashMap::new();
        for t in &self.triangles {
            for k in 0..3 {
                let (a, b) = (key(t[k]), key(t[(k + 1) % 3]));
                *count.entry((a, b)).or_default() += 1;
                *count.entry((b, a)).or_default() -= 1;
            }
        }
        count.values().filter(|&&c| c != 0).count() / 2
    }

    /// Axis-aligned box hull with `lo`/`hi` corners, for tests and simple cases.
    pub fn cuboid(lo: Vec3, hi: Vec3) -> HullSurface {
        let p = |i: usize| v3(if i & 1 == 0 { lo.x } else { hi.x }, if i & 2 == 0 { lo.y } else { hi.y }, if i & 4 == 0 { lo.z } else { hi.z });
        // faces as outward quads (counter-clockwise from outside)
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        let mut triangles = Vec::new();
        for q in quads {
            triangles.push([p(q[0]), p(q[1]), p(q[2])]);
            triangles.push([p(q[0]), p(q[2]), p(q[3])]);
        }
        HullSurface { triangles }
    }

    pub fn transformed(&self, f: impl Fn(Vec3) -> Vec3) -> HullSurface {
        HullSurface { triangles: self.triangles.iter().map(|t| [f(t[0]), f(t[1]), f(t[2])]).collect() }
    }
}

const FIX_INERTIA: &str = "Take Ixx, Iyy, Izz from the weight calculation, or choose \"radii of gyration\" (typical: kxx ≈ 0.35·beam, kyy ≈ kzz ≈ 0.25·length).";

impl BodySpec {
    fn node(&self) -> String {
        format!("bodies/{}", self.name)
    }

    /// Inertia tensor about the CG in the body frame, with where it came from.
    pub fn resolved_inertia(&self, hull: Option<&HullSurface>) -> Result<Resolved<Mat3>, String> {
        let m = self.mass;
        Ok(match &self.inertia {
            InertiaInput::Principal { ixx, iyy, izz } => Resolved::user(Mat3::diag(v3(*ixx, *iyy, *izz))),
            InertiaInput::Tensor { tensor } => Resolved::user(*tensor),
            InertiaInput::RadiiOfGyration { kxx, kyy, kzz } => Resolved::user(Mat3::diag(v3(m * kxx * kxx, m * kyy * kyy, m * kzz * kzz))),
            InertiaInput::FromGeometry => {
                let h = hull.ok_or("inertia from geometry needs the hull surface")?;
                let mp = h.mass_properties();
                if mp.volume <= 0.0 {
                    return Err("the hull has no enclosed volume (open or inside-out surface)".into());
                }
                // shift from the geometric centroid to the given CG (parallel axis)
                let rho = m / mp.volume;
                let d = self.cg - mp.centroid;
                let shift = Mat3::diag(v3(d.norm2(), d.norm2(), d.norm2()))
                    .add(&Mat3([[d.x * d.x, d.x * d.y, d.x * d.z], [d.y * d.x, d.y * d.y, d.y * d.z], [d.z * d.x, d.z * d.y, d.z * d.z]]).scale(-1.0));
                let i = mp.inertia_unit_density.scale(rho).add(&shift.scale(m));
                Resolved::auto(
                    i,
                    "motion.inertia.from_geometry",
                    "uniform solid filling the hull, scaled to the body mass and shifted to the CG",
                    vec![Input::new("mass", format!("{m} kg")), Input::new("hull volume", format!("{:.4} m³", mp.volume))],
                )
            }
            InertiaInput::Estimate => {
                let h = hull.ok_or("the inertia estimate needs the hull surface for length and beam")?;
                let mp = h.mass_properties();
                let ext = mp.bbox_max - mp.bbox_min;
                let (l, b) = (ext.x, ext.y);
                let (kxx, kyy) = (0.35 * b, 0.25 * l);
                Resolved::auto(
                    Mat3::diag(v3(m * kxx * kxx, m * kyy * kyy, m * kyy * kyy)),
                    "motion.inertia.estimate",
                    "I = m·k² with kxx = 0.35·B, kyy = kzz = 0.25·L (rule of thumb)",
                    vec![Input::new("mass", format!("{m} kg")), Input::new("length L", format!("{l:.3} m")), Input::new("beam B", format!("{b:.3} m"))],
                )
            }
        })
    }

    /// Body state at t = 0 (held until `release_time`).
    pub fn initial_state(&self) -> Kinematics {
        let d = |v: Vec3| v * std::f64::consts::PI / 180.0;
        let o = d(self.initial.orientation_deg);
        Kinematics {
            pos: self.initial.cg_position,
            quat: Quat::from_euler(o.x, o.y, o.z),
            vel: self.initial.velocity,
            omega: d(self.initial.angular_velocity_deg),
            ..Default::default()
        }
    }

    /// Preflight for the body. Errors block running; warnings colour the node yellow.
    pub fn check(&self, hull: Option<&HullSurface>) -> Vec<Issue> {
        let node = self.node();
        let mut out = Vec::new();
        let mut push = |s, rule: &str, msg: String, fix: &str| out.push(advise(s, &node, rule, msg, fix));
        if !(self.mass > 0.0 && self.mass.is_finite()) {
            push(
                Severity::Error,
                "motion.mass.not_positive",
                format!("The mass is {} kg; it must be above zero.", self.mass),
                "Enter the fully loaded mass in kg (lifeboat with people, fuel and equipment).",
            );
        }
        if self.dofs.count() == 0 {
            push(
                Severity::Warning,
                "motion.dofs.none",
                "No motion is free, so the body will not move.".into(),
                "Tick the motions that should be free (for a lifeboat drop in 2D: surge, heave and pitch).",
            );
        }
        if self.release_time < 0.0 {
            push(
                Severity::Error,
                "motion.release.negative",
                "The release time is negative.".into(),
                "Use 0 s to release at the start, or a later time to let the flow settle first.",
            );
        }
        if let Some(h) = hull {
            let open = h.open_edges();
            if open > 0 {
                push(
                    Severity::Error,
                    "motion.hull.open",
                    format!("The hull surface has {open} open or badly oriented edges, so its volume and the inside of the hull are undefined."),
                    "Close the hull in the CAD model (or export it as a solid) and import it again.",
                );
            } else {
                let mp = h.mass_properties();
                if mp.volume < 0.0 {
                    push(
                        Severity::Error,
                        "motion.hull.inside_out",
                        "The hull surface is inside out (its normals point inwards).".into(),
                        "Flip the face normals in the CAD export.",
                    );
                } else if !h.contains(self.cg) {
                    push(
                        Severity::Error,
                        "motion.cg.outside_hull",
                        format!("The centre of gravity ({:.3}, {:.3}, {:.3}) m lies outside the hull.", self.cg.x, self.cg.y, self.cg.z),
                        "Check the CG coordinates and that they are in the same frame and units as the geometry (mm vs m is the usual mistake).",
                    );
                }
            }
        }
        match self.resolved_inertia(hull) {
            Err(e) => push(Severity::Error, "motion.inertia.unavailable", format!("The inertia cannot be computed: {e}."), FIX_INERTIA),
            Ok(r) => {
                let i = r.value;
                if !i.is_symmetric(1e-9) {
                    push(Severity::Error, "motion.inertia.not_symmetric", "The inertia tensor is not symmetric (Ixy must equal Iyx, and so on).".into(), FIX_INERTIA);
                } else {
                    let ev = i.sym_eigenvalues();
                    if ev[0] <= 0.0 {
                        push(
                            Severity::Error,
                            "motion.inertia.not_positive",
                            format!(
                                "The inertia is not positive definite (smallest principal moment {:.4e} kg·m²). A real body always has three positive principal moments.",
                                ev[0]
                            ),
                            FIX_INERTIA,
                        );
                    } else if ev[0] + ev[1] < ev[2] * (1.0 - 1e-9) {
                        push(Severity::Error, "motion.inertia.triangle", format!("The principal moments {:.4e}, {:.4e}, {:.4e} kg·m² break the rule that any two together must be at least the third, so no real mass distribution has them.", ev[0], ev[1], ev[2]), FIX_INERTIA);
                    }
                }
                if r.is_auto() && matches!(self.inertia, InertiaInput::Estimate) {
                    push(
                        Severity::Warning,
                        "motion.inertia.estimate",
                        "The inertia is a rule-of-thumb estimate.".into(),
                        "Fine for a first run; enter the values from the weight calculation before using results.",
                    );
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn boxhull() -> HullSurface {
        HullSurface::cuboid(v3(-2.0, -0.5, -1.0), v3(2.0, 0.5, 1.0))
    }

    #[test]
    fn box_mass_properties_match_formula() {
        let mp = boxhull().mass_properties();
        assert!((mp.volume - 8.0).abs() < 1e-12);
        assert!(mp.centroid.norm() < 1e-12);
        // I = V/12 (b² + c²)
        let i = mp.inertia_unit_density;
        assert!((i.0[0][0] - 8.0 / 12.0 * (1.0 + 4.0)).abs() < 1e-12);
        assert!((i.0[1][1] - 8.0 / 12.0 * (16.0 + 4.0)).abs() < 1e-12);
        assert!((i.0[2][2] - 8.0 / 12.0 * (16.0 + 1.0)).abs() < 1e-12);
        assert!(i.0[0][1].abs() < 1e-12);
        assert_eq!(boxhull().open_edges(), 0);
    }

    #[test]
    fn winding_number_inside_outside() {
        let h = boxhull();
        assert!((h.winding_number(v3(0.1, 0.2, 0.3)) - 1.0).abs() < 1e-9);
        assert!(h.winding_number(v3(3.0, 0.0, 0.0)).abs() < 1e-9);
    }

    #[test]
    fn preflight_catches_typical_mistakes() {
        let h = boxhull();
        let mut b = BodySpec { name: "Lifeboat".into(), mass: 1000.0, cg: v3(0.0, 0.0, -0.2), inertia: InertiaInput::FromGeometry, ..Default::default() };
        assert!(b.check(Some(&h)).is_empty(), "{:?}", b.check(Some(&h)));
        b.cg = v3(1500.0, 0.0, 0.0); // mm instead of m
        assert!(b.check(Some(&h)).iter().any(|i| i.rule == "motion.cg.outside_hull" && i.message.contains("mm")));
        b.cg = Vec3::ZERO;
        b.inertia = InertiaInput::Principal { ixx: 1.0, iyy: 1.0, izz: 5.0 };
        assert!(b.check(Some(&h)).iter().any(|i| i.rule == "motion.inertia.triangle"));
        b.inertia = InertiaInput::Principal { ixx: -1.0, iyy: 1.0, izz: 1.0 };
        assert!(b.check(Some(&h)).iter().any(|i| i.rule == "motion.inertia.not_positive" && i.severity == Severity::Error));
        let mut open = h.clone();
        open.triangles.pop();
        assert!(b.check(Some(&open)).iter().any(|i| i.rule == "motion.hull.open"));
    }

    #[test]
    fn geometry_inertia_moves_with_cg() {
        let h = boxhull();
        let b = BodySpec { mass: 8.0, cg: v3(0.0, 0.0, 0.5), inertia: InertiaInput::FromGeometry, ..Default::default() };
        let i = b.resolved_inertia(Some(&h)).unwrap();
        assert!(i.is_auto());
        assert!((i.value.0[0][0] - (5.0 / 12.0 * 8.0 + 8.0 * 0.25)).abs() < 1e-12);
        assert!((i.value.0[2][2] - 17.0 / 12.0 * 8.0).abs() < 1e-12);
    }
}
