// SPDX-License-Identifier: AGPL-3.0-or-later
//! WP-VAL-14 (reference part): mass check, floating equilibrium and self-righting
//! (Massesjekk og flytelikevekt).
//!
//! Before an expensive drop run FluidCraft checks that the body's mass, CG and hull agree with
//! each other and with the boat's hydrostatic data: where it floats (draft, trim, heel), whether
//! it is stable upright, and whether it rights itself from any heel angle (required for
//! enclosed lifeboats). The CFD static-floating case of VAL-14 compares against these values.
//!
//! Displaced volume and centre of buoyancy come from the closed hull surface clipped at the
//! still-water plane z = 0 and the divergence theorem (the water-plane cap contributes nothing
//! because the integrands vanish at z = 0). Equilibrium is found with a damped Newton
//! iteration on heave, heel and trim. Sources: Rawson & Tupper, *Basic Ship Theory*, ch. 3–4;
//! Biran & López-Pulido, *Ship Hydrostatics and Stability*, ch. 2–5.

use crate::body::{BodySpec, HullSurface};
use crate::contract::{advise, Input, Issue, Resolved, Severity};
use crate::math::{v3, Quat, Vec3};
use serde::{Deserialize, Serialize};

/// Sea water [kg/m³].
pub const SEA_WATER: f64 = 1025.0;

/// Pose of the floating body: CG position in the world and orientation (roll = heel,
/// pitch = trim, positive bow down).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pose {
    pub cg_z: f64,
    pub heel: f64,
    pub trim: f64,
}

impl Pose {
    fn quat(&self) -> Quat {
        Quat::from_euler(self.heel, self.trim, 0.0)
    }
}

/// Displaced volume [m³] and centre of buoyancy (world frame, CG at x = y = 0).
pub fn displacement(hull: &HullSurface, cg_geom: Vec3, pose: Pose) -> (f64, Vec3) {
    let q = pose.quat();
    let place = |p: Vec3| q.rotate(p - cg_geom) + v3(0.0, 0.0, pose.cg_z);
    let (mut vol, mut mx, mut my, mut mz) = (0.0, 0.0, 0.0, 0.0);
    let mut poly: Vec<Vec3> = Vec::with_capacity(4);
    for t in &hull.triangles {
        let w = [place(t[0]), place(t[1]), place(t[2])];
        // clip to z ≤ 0 (Sutherland–Hodgman against one plane)
        poly.clear();
        for i in 0..3 {
            let (a, b) = (w[i], w[(i + 1) % 3]);
            if a.z <= 0.0 {
                poly.push(a);
            }
            if (a.z <= 0.0) != (b.z <= 0.0) {
                let s = a.z / (a.z - b.z);
                let mut p = a + (b - a) * s;
                p.z = 0.0;
                poly.push(p);
            }
        }
        for k in 1..poly.len().saturating_sub(1) {
            let (a, b, c) = (poly[0], poly[k], poly[k + 1]);
            let nz = 0.5 * (b - a).cross(c - a).z; // n_z · area
            let sz = a.z + b.z + c.z;
            vol += nz * sz / 3.0;
            // ∫ f g dA = A/12 (Σ fᵢgᵢ + Σf Σg) for linear f, g on a triangle
            let fg = |f: [f64; 3], g: [f64; 3]| (f[0] * g[0] + f[1] * g[1] + f[2] * g[2] + (f[0] + f[1] + f[2]) * (g[0] + g[1] + g[2])) / 12.0;
            let zs = [a.z, b.z, c.z];
            mx += nz * fg([a.x, b.x, c.x], zs);
            my += nz * fg([a.y, b.y, c.y], zs);
            mz += nz * 0.5 * fg(zs, zs);
        }
    }
    let b = if vol > 0.0 { v3(mx / vol, my / vol, mz / vol) } else { Vec3::ZERO };
    (vol, b)
}

/// Floating equilibrium.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Equilibrium {
    /// CG height above still water [m].
    pub cg_z: f64,
    pub heel_deg: f64,
    pub trim_deg: f64,
    /// Depth of the lowest hull point below the water [m].
    pub draft: f64,
    pub volume: f64,
    /// Remaining force and moment imbalance relative to the weight (and weight × size).
    pub residual: f64,
    pub converged: bool,
}

fn lowest(hull: &HullSurface, cg_geom: Vec3, pose: Pose) -> f64 {
    let q = pose.quat();
    hull.triangles.iter().flatten().map(|p| (q.rotate(*p - cg_geom)).z + pose.cg_z).fold(f64::INFINITY, f64::min)
}

/// Residuals: buoyancy mass minus body mass (relative), and B − G horizontal offsets
/// (relative to the hull size), with free heel/trim selected by `free`.
fn residuals(hull: &HullSurface, cg: Vec3, mass: f64, rho: f64, p: Pose, size: f64) -> [f64; 3] {
    let (v, b) = displacement(hull, cg, p);
    [(rho * v - mass) / mass, b.y / size, b.x / size]
}

/// Solve for heave and the selected angles (heel: index 1, trim: index 2) by damped Newton.
fn solve(hull: &HullSurface, cg: Vec3, mass: f64, rho: f64, mut p: Pose, free_heel: bool) -> (Pose, f64, bool) {
    let mp = hull.mass_properties();
    let size = (mp.bbox_max - mp.bbox_min).norm();
    let idx: Vec<usize> = if free_heel { vec![0, 1, 2] } else { vec![0, 2] };
    let get = |p: &Pose, k: usize| [p.cg_z, p.heel, p.trim][k];
    let set = |p: &mut Pose, k: usize, v: f64| match k {
        0 => p.cg_z = v,
        1 => p.heel = v,
        _ => p.trim = v,
    };
    let eq = |p: Pose| {
        let r = residuals(hull, cg, mass, rho, p, size);
        idx.iter().map(|&k| r[k]).collect::<Vec<f64>>()
    };
    let norm = |r: &[f64]| r.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut r = eq(p);
    for _ in 0..100 {
        if norm(&r) < 1e-11 {
            return (p, norm(&r), true);
        }
        let n = idx.len();
        let mut j = vec![vec![0.0; n]; n];
        for (c, &k) in idx.iter().enumerate() {
            let h = if k == 0 { 1e-6 * size } else { 1e-6 };
            let mut q = p;
            set(&mut q, k, get(&p, k) + h);
            let rq = eq(q);
            for row in 0..n {
                j[row][c] = (rq[row] - r[row]) / h;
            }
        }
        let dx = match lin_solve(j, r.iter().map(|x| -x).collect()) {
            Some(d) => d,
            None => break,
        };
        // limit the angle step to 10° and the heave step to a tenth of the hull size
        let mut lam = 1.0f64;
        for (c, &k) in idx.iter().enumerate() {
            let cap = if k == 0 { 0.1 * size } else { 10f64.to_radians() };
            if dx[c].abs() * lam > cap {
                lam = cap / dx[c].abs();
            }
        }
        // backtracking
        let mut accepted = false;
        for _ in 0..30 {
            let mut q = p;
            for (c, &k) in idx.iter().enumerate() {
                set(&mut q, k, get(&p, k) + lam * dx[c]);
            }
            let rq = eq(q);
            if norm(&rq) < norm(&r) {
                p = q;
                r = rq;
                accepted = true;
                break;
            }
            lam *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    let res = norm(&r);
    (p, res, res < 1e-8)
}

fn lin_solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let piv = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[piv][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..n {
            let f = a[r][c] / a[c][c];
            for k in c..n {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        x[r] = (b[r] - (r + 1..n).map(|k| a[r][k] * x[k]).sum::<f64>()) / a[r][r];
    }
    Some(x)
}

/// Upright floating equilibrium (heave, heel, trim free), started level at a guessed draft.
pub fn equilibrium(hull: &HullSurface, cg_geom: Vec3, mass: f64, rho: f64) -> Equilibrium {
    let mp = hull.mass_properties();
    // start: level, water line at the depth a box of the bounding size would float at
    let ext = mp.bbox_max - mp.bbox_min;
    let t0 = (mass / rho / (ext.x * ext.y)).min(ext.z);
    let start = Pose { cg_z: cg_geom.z - (mp.bbox_min.z + t0), heel: 0.0, trim: 0.0 };
    let (p, res, ok) = solve(hull, cg_geom, mass, rho, start, true);
    let (v, _) = displacement(hull, cg_geom, p);
    Equilibrium { cg_z: p.cg_z, heel_deg: p.heel.to_degrees(), trim_deg: p.trim.to_degrees(), draft: -lowest(hull, cg_geom, p), volume: v, residual: res, converged: ok }
}

/// Righting lever GZ [m] at fixed heel angles (heave and trim free); positive rights the boat.
pub fn gz_curve(hull: &HullSurface, cg_geom: Vec3, mass: f64, rho: f64, heel_deg: &[f64]) -> Vec<(f64, f64)> {
    let eq = equilibrium(hull, cg_geom, mass, rho);
    let mut p = Pose { cg_z: eq.cg_z, heel: 0.0, trim: eq.trim_deg.to_radians() };
    heel_deg
        .iter()
        .map(|&phi| {
            p.heel = phi.to_radians();
            let (q, _, _) = solve(hull, cg_geom, mass, rho, p, false);
            p = q;
            let (_, b) = displacement(hull, cg_geom, q);
            // buoyancy acts up at B; heel φ > 0 rolls about +x, which turns +y up and −y down.
            // A righting moment is about −x, i.e. B lies at negative y relative to G.
            (phi, -b.y)
        })
        .collect()
}

/// What the hydrostatics booklet (or the weight calculation) says the boat does.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ExpectedFloating {
    /// Draft at the lowest point [m].
    pub draft: Option<f64>,
    pub trim_deg: Option<f64>,
    pub heel_deg: Option<f64>,
}

/// Tolerances of the mass check, with defaults.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct MassCheckTolerance {
    pub draft: f64,
    pub trim_deg: f64,
    pub heel_deg: f64,
}

impl Default for MassCheckTolerance {
    fn default() -> Self {
        MassCheckTolerance { draft: 0.02, trim_deg: 1.0, heel_deg: 1.0 }
    }
}

/// Result of the mass check.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct MassCheck {
    pub equilibrium: Equilibrium,
    /// Metacentric height from the small-angle GZ slope [m].
    pub gm: Resolved<f64>,
    pub gz: Vec<(f64, f64)>,
    /// Smallest heel angle in (0°, 180°) where GZ turns negative; None = self-righting.
    pub vanishing_angle_deg: Option<f64>,
    pub issues: Vec<Issue>,
}

/// The preflight mass check: blocks the run (errors) when the boat sinks, is unstable upright,
/// does not right itself, or floats differently from the expected values.
pub fn mass_check(spec: &BodySpec, hull: &HullSurface, rho: f64, expected: &ExpectedFloating, tol: MassCheckTolerance) -> MassCheck {
    let node = format!("bodies/{}", spec.name);
    let mut issues = vec![];
    let mk = |sev: Severity, rule: &str, msg: String, fix: &str, _field: &str| advise(sev, node.as_str(), rule, msg, fix);
    let mp = hull.mass_properties();
    let max_mass = rho * mp.volume;
    let eq = equilibrium(hull, spec.cg, spec.mass, rho);
    if spec.mass >= max_mass {
        issues.push(mk(
            Severity::Error,
            "motion.float.sinks",
            format!("The body ({:.0} kg) is heavier than the water its closed hull can displace ({:.0} kg), so it sinks.", spec.mass, max_mass),
            "Check the mass (kg, not g or t) and that the hull is the full enclosed boat.",
            "mass",
        ));
    } else if !eq.converged {
        issues.push(mk(
            Severity::Error,
            "motion.float.no_equilibrium",
            "No floating position was found near upright.".into(),
            "Check the CG; a CG far off the centre line or very high makes the boat capsize.",
            "cg",
        ));
    }
    let angles: Vec<f64> = (1..=36).map(|i| 5.0 * i as f64).collect();
    // GZ/sin φ = GM + O(φ²): Richardson extrapolation from 1° and 0.5°
    let small = gz_curve(hull, spec.cg, spec.mass, rho, &[0.5, 1.0]);
    let g = |k: usize| small[k].1 / small[k].0.to_radians().sin();
    let gm = (4.0 * g(0) - g(1)) / 3.0;
    let gz = gz_curve(hull, spec.cg, spec.mass, rho, &angles);
    let vanishing = gz.iter().find(|(phi, g)| *phi < 179.0 && *g < 0.0).map(|(phi, _)| *phi);
    let gm_r = Resolved::auto(
        gm,
        "motion.float.gm",
        "GM = limit of GZ/sin φ at small heel (Richardson from 0.5° and 1°), from the hull and CG",
        vec![Input::new("mass", format!("{} kg", spec.mass)), Input::new("CG z", format!("{} m", spec.cg.z))],
    );
    if gm <= 0.0 {
        issues.push(mk(
            Severity::Error,
            "motion.float.unstable",
            format!("The boat is unstable upright (GM = {gm:.3} m): it would capsize."),
            "Lower the CG (check its height and units).",
            "cg",
        ));
    } else if let Some(a) = vanishing {
        issues.push(mk(
            Severity::Warning,
            "motion.float.not_self_righting",
            format!("The boat does not right itself: the righting lever turns negative at {a:.0}° heel."),
            "Enclosed free-fall lifeboats must self-right; check the CG height and that the hull includes the canopy.",
            "cg",
        ));
    }
    let mut cmp = |name: &str, rule: &str, got: f64, want: Option<f64>, tol: f64, unit: &str| {
        if let Some(w) = want {
            if (got - w).abs() > tol {
                issues.push(mk(
                    Severity::Error,
                    rule,
                    format!("The computed {name} is {got:.3} {unit}, but the boat's data says {w:.3} {unit} (tolerance {tol} {unit}). Mass, CG and hull do not agree."),
                    "Check the mass and CG against the weight calculation, and that the hull geometry is the as-built boat.",
                    "mass",
                ));
            }
        }
    };
    cmp("draft", "motion.float.draft_mismatch", eq.draft, expected.draft, tol.draft, "m");
    cmp("trim", "motion.float.trim_mismatch", eq.trim_deg, expected.trim_deg, tol.trim_deg, "°");
    cmp("heel", "motion.float.heel_mismatch", eq.heel_deg, expected.heel_deg, tol.heel_deg, "°");
    MassCheck { equilibrium: eq, gm: gm_r, gz, vanishing_angle_deg: vanishing, issues }
}

#[cfg(test)]
mod tests {
    use super::*;

    // box barge L × B × D = 8 × 2 × 2, keel at z = 0
    fn barge() -> HullSurface {
        HullSurface::cuboid(v3(-4.0, -1.0, 0.0), v3(4.0, 1.0, 2.0))
    }

    #[test]
    fn displacement_of_level_box() {
        let (v, b) = displacement(&barge(), v3(0.0, 0.0, 0.8), Pose { cg_z: 0.3, heel: 0.0, trim: 0.0 });
        // keel at −0.5 → draft 0.5
        assert!((v - 8.0).abs() < 1e-12, "{v}");
        assert!(b.x.abs() < 1e-12 && b.y.abs() < 1e-12 && (b.z + 0.25).abs() < 1e-12);
    }

    #[test]
    fn box_equilibrium_and_gm_match_analytic() {
        let (m, kg) = (8000.0, 0.6);
        let eq = equilibrium(&barge(), v3(0.0, 0.0, kg), m, SEA_WATER);
        let t = m / (SEA_WATER * 16.0);
        assert!(eq.converged && (eq.draft - t).abs() < 1e-9, "{eq:?}");
        assert!(eq.heel_deg.abs() < 1e-6 && eq.trim_deg.abs() < 1e-6);
        // wall-sided box: GZ = sin φ (GM + ½ BM tan² φ), valid before the deck edge or bilge emerge
        let gm = t / 2.0 + 4.0 / (12.0 * t) - kg;
        let bm = 4.0 / (12.0 * t);
        for (phi, gz) in gz_curve(&barge(), v3(0.0, 0.0, kg), m, SEA_WATER, &[2.0, 5.0, 10.0]) {
            let p = phi.to_radians();
            let exact = p.sin() * (gm + 0.5 * bm * p.tan().powi(2));
            assert!((gz - exact).abs() < 1e-6, "φ={phi}: {gz} vs {exact}");
        }
    }

    #[test]
    fn longitudinal_cg_offset_gives_trim() {
        let (m, kg, xg) = (8000.0, 0.6, 0.05);
        let eq = equilibrium(&barge(), v3(xg, 0.0, kg), m, SEA_WATER);
        let t = m / (SEA_WATER * 16.0);
        let gml = t / 2.0 + 64.0 / (12.0 * t) - kg;
        // wall-sided: tan θ (GML + ½ BML tan²θ) = xg; tiny angle so the linear term dominates
        let exact = (xg / gml).atan().to_degrees();
        assert!(eq.converged && (eq.trim_deg - exact).abs() < 1e-3 * exact.abs().max(1e-3), "{} vs {exact}", eq.trim_deg);
        // CG forward → bow down → positive trim
        assert!(eq.trim_deg > 0.0);
    }

    #[test]
    fn mass_check_blocks_bad_cases() {
        let hull = barge();
        let good = BodySpec { name: "Barge".into(), mass: 8000.0, cg: v3(0.0, 0.0, 0.6), ..Default::default() };
        let t = 8000.0 / (SEA_WATER * 16.0);
        let r = mass_check(&good, &hull, SEA_WATER, &ExpectedFloating { draft: Some(t + 0.01), ..Default::default() }, MassCheckTolerance::default());
        assert!(r.issues.iter().all(|i| i.severity != Severity::Error), "{:?}", r.issues);
        // a flat closed box with a low CG rights itself from any angle
        assert!(r.vanishing_angle_deg.is_none(), "{:?}", r.gz);
        // booklet says 0.6 m draft → mismatch blocks the run
        let r = mass_check(&good, &hull, SEA_WATER, &ExpectedFloating { draft: Some(0.6), ..Default::default() }, MassCheckTolerance::default());
        assert!(r.issues.iter().any(|i| i.rule == "motion.float.draft_mismatch" && i.is_error()));
        // CG far too high → unstable
        let high = BodySpec { cg: v3(0.0, 0.0, 1.9), ..good.clone() };
        let r = mass_check(&high, &hull, SEA_WATER, &ExpectedFloating::default(), MassCheckTolerance::default());
        assert!(r.issues.iter().any(|i| i.rule == "motion.float.unstable"), "{:?} gm {:?}", r.issues, r.gm.value);
        // a wide, shallow raft with a mid-height CG is stable upright but also stable upside
        // down, so it does not self-right
        let raft = HullSurface::cuboid(v3(-4.0, -2.0, 0.0), v3(4.0, 2.0, 1.0));
        let rb = BodySpec { name: "Raft".into(), mass: 6000.0, cg: v3(0.0, 0.0, 0.5), ..Default::default() };
        let r = mass_check(&rb, &raft, SEA_WATER, &ExpectedFloating::default(), MassCheckTolerance::default());
        assert!(r.gm.value > 0.0 && r.vanishing_angle_deg.is_some(), "{:?}", r.gz);
        assert!(r.issues.iter().any(|i| i.rule == "motion.float.not_self_righting"));
        // too heavy → sinks
        let heavy = BodySpec { mass: 40_000.0, ..good };
        let r = mass_check(&heavy, &hull, SEA_WATER, &ExpectedFloating::default(), MassCheckTolerance::default());
        assert!(r.issues.iter().any(|i| i.rule == "motion.float.sinks"));
    }
}
