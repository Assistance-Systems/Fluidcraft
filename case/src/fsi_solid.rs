// SPDX-License-Identifier: AGPL-3.0-or-later
//! The case contract of the finite-element solid ("Solid Stress" in STAR-CCM+, the "Mechanical"
//! system of Fluent's System Coupling): a block of elastic material, meshed with quadratic
//! hexahedra, that deforms under the fluid's loads, its own weight and its inertia, with large
//! displacements and rotations (geometric nonlinearity). The solver is in `fluidcraft-fsi`
//! (`solid` module); this is the values, their checks and the plain-language defaults.
//!
//! Old case files have no solid and load unchanged.

use crate::fsi::{FsiCoupling, Structure};
use crate::issue::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// A coordinate axis.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SolidAxis {
    X,
    Y,
    Z,
}

impl SolidAxis {
    pub fn index(self) -> usize {
        match self {
            SolidAxis::X => 0,
            SolidAxis::Y => 1,
            SolidAxis::Z => 2,
        }
    }
    pub fn label(self) -> &'static str {
        ["x", "y", "z"][self.index()]
    }
}

/// A side (face) of the solid block.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SolidSide {
    XMin,
    XMax,
    YMin,
    YMax,
    ZMin,
    ZMax,
}

impl SolidSide {
    pub const ALL: [SolidSide; 6] = [
        SolidSide::XMin,
        SolidSide::XMax,
        SolidSide::YMin,
        SolidSide::YMax,
        SolidSide::ZMin,
        SolidSide::ZMax,
    ];
    pub fn axis(self) -> usize {
        match self {
            SolidSide::XMin | SolidSide::XMax => 0,
            SolidSide::YMin | SolidSide::YMax => 1,
            SolidSide::ZMin | SolidSide::ZMax => 2,
        }
    }
    /// The side is at the high end of its axis.
    pub fn is_max(self) -> bool {
        matches!(self, SolidSide::XMax | SolidSide::YMax | SolidSide::ZMax)
    }
    /// The side across the block.
    pub fn opposite(self) -> SolidSide {
        match self {
            SolidSide::XMin => SolidSide::XMax,
            SolidSide::XMax => SolidSide::XMin,
            SolidSide::YMin => SolidSide::YMax,
            SolidSide::YMax => SolidSide::YMin,
            SolidSide::ZMin => SolidSide::ZMax,
            SolidSide::ZMax => SolidSide::ZMin,
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            SolidSide::XMin => "x min",
            SolidSide::XMax => "x max",
            SolidSide::YMin => "y min",
            SolidSide::YMax => "y max",
            SolidSide::ZMin => "z min",
            SolidSide::ZMax => "z max",
        }
    }
}

/// The material law: how stress follows the strain when the body deforms a lot.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SolidMaterialLaw {
    /// St. Venant–Kirchhoff: stress linear in the Green–Lagrange strain. Accurate up to
    /// moderate strains (a few tens of per cent); the material of Turek and Hron's benchmarks.
    #[default]
    SaintVenantKirchhoff,
    /// Compressible neo-Hookean: a rubber-like law that stays stable when the body is
    /// compressed hard, and for large strains.
    NeoHookean,
}

impl SolidMaterialLaw {
    pub fn label(self) -> &'static str {
        match self {
            SolidMaterialLaw::SaintVenantKirchhoff => "St. Venant–Kirchhoff",
            SolidMaterialLaw::NeoHookean => "Neo-Hookean (compressible)",
        }
    }
}

/// A block of elastic material meshed with quadratic hexahedra, held at some of its sides.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SolidSpec {
    /// The block's corner with the smallest x, y and z, m (as built).
    pub corner: [f64; 3],
    /// The block's size along x, y and z, m.
    pub size: [f64; 3],
    /// Elements along x, y and z. The elements are quadratic (27 nodes), so one or two across
    /// the thickness of a bending plate are enough.
    #[serde(default = "default_divisions")]
    pub divisions: [usize; 3],
    /// Sides held fixed (clamped): no displacement of any node on them. The first one picks the
    /// end the default monitor point is across from.
    #[serde(default = "default_clamped")]
    pub clamped: Vec<SolidSide>,
    /// Plane strain in the plane across this axis: nodes may not move along it, for 2-D cases
    /// where the fluid mesh is one cell thick. None: a fully 3-D solid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plane_strain: Option<SolidAxis>,
    /// Density of the material in the undeformed state, kg/m³.
    pub density: f64,
    /// Young's modulus E, Pa.
    pub youngs_modulus: f64,
    /// Poisson's ratio ν, below 0.5 (0.4 for the rubber-like flaps of the benchmarks, 0.3 for
    /// metals).
    #[serde(default = "default_poisson")]
    pub poisson_ratio: f64,
    #[serde(default)]
    pub material: SolidMaterialLaw,
    /// Body acceleration (gravity) on the solid, m/s²; zero when the weight does not matter
    /// or the flow's pressure already includes it.
    #[serde(default)]
    pub gravity: [f64; 3],
    /// Damping as a share of critical in the first two modes of the structure at rest
    /// (Rayleigh, as for the beam).
    #[serde(default)]
    pub damping_ratio: f64,
    /// Spectral radius of the time integration at infinite frequency, 0 to 1: 1 keeps the
    /// energy of free vibration (trapezoidal rule), lower values damp the highest, unresolved
    /// frequencies (generalized-α, Chung & Hulbert 1993).
    #[serde(default = "default_rho_inf")]
    pub rho_inf: f64,
    /// Load increments of a steady (static) solve that starts from rest. Later solves take the
    /// whole change at once and cut it when Newton's method does not converge.
    #[serde(default = "default_load_steps")]
    pub load_steps: usize,
    /// Newton's method stops when the force imbalance is below this share of the loads.
    #[serde(default = "default_newton_tolerance")]
    pub newton_tolerance: f64,
    /// Most Newton iterations per load increment or time step.
    #[serde(default = "default_newton_iterations")]
    pub newton_iterations: usize,
}

fn default_divisions() -> [usize; 3] {
    [10, 2, 1]
}
fn default_clamped() -> Vec<SolidSide> {
    vec![SolidSide::XMin]
}
fn default_poisson() -> f64 {
    0.4
}
fn default_rho_inf() -> f64 {
    1.0
}
fn default_load_steps() -> usize {
    10
}
fn default_newton_tolerance() -> f64 {
    1e-9
}
fn default_newton_iterations() -> usize {
    25
}

fn finite_pos(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

impl SolidSpec {
    /// A block with the usual settings: clamped at x min, 3-D, no gravity.
    pub fn new(
        corner: [f64; 3],
        size: [f64; 3],
        divisions: [usize; 3],
        density: f64,
        youngs_modulus: f64,
        poisson_ratio: f64,
    ) -> SolidSpec {
        SolidSpec {
            corner,
            size,
            divisions,
            clamped: default_clamped(),
            plane_strain: None,
            density,
            youngs_modulus,
            poisson_ratio,
            material: SolidMaterialLaw::default(),
            gravity: [0.0; 3],
            damping_ratio: 0.0,
            rho_inf: default_rho_inf(),
            load_steps: default_load_steps(),
            newton_tolerance: default_newton_tolerance(),
            newton_iterations: default_newton_iterations(),
        }
    }

    /// Lamé's first parameter λ and the shear modulus μ, Pa.
    pub fn lame(&self) -> (f64, f64) {
        let (e, nu) = (self.youngs_modulus, self.poisson_ratio);
        (
            e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)),
            e / (2.0 * (1.0 + nu)),
        )
    }

    /// Elements across the block's thinnest dimension that is not the plane-strain axis.
    pub fn elements_across_thickness(&self) -> usize {
        let mut best: Option<(f64, usize)> = None;
        for a in 0..3 {
            if self.plane_strain.is_some_and(|p| p.index() == a) {
                continue;
            }
            if best.is_none_or(|(s, _)| self.size[a] < s) {
                best = Some((self.size[a], self.divisions[a]));
            }
        }
        best.map_or(0, |b| b.1)
    }

    /// Number of elements.
    pub fn elements(&self) -> usize {
        self.divisions.iter().product()
    }

    /// What is wrong with the values, in plain words.
    pub fn problem(&self) -> Option<String> {
        if !self.corner.iter().all(|c| c.is_finite()) || !self.size.iter().all(|&s| finite_pos(s)) {
            return Some(
                "the solid block needs a finite corner and a size above zero along x, y and z"
                    .into(),
            );
        }
        if self.divisions.contains(&0) {
            return Some("the solid block needs at least one element along each direction (10 × 2 × 1 is a good start for a flap)".into());
        }
        if self.divisions.iter().product::<usize>() > 200_000 {
            return Some(
                "the solid block has over 200 000 elements: use fewer, the elements are quadratic"
                    .into(),
            );
        }
        if !finite_pos(self.density) || !finite_pos(self.youngs_modulus) {
            return Some("the solid's density and Young's modulus must be above zero".into());
        }
        if !(self.poisson_ratio.is_finite()
            && self.poisson_ratio > -1.0
            && self.poisson_ratio < 0.5)
        {
            return Some(
                "Poisson's ratio of the solid must lie between −1 and 0.5, and the material stays well behaved to about 0.49 (0.3 for metals, 0.4 for rubber-like flaps)".into(),
            );
        }
        if self.clamped.is_empty() && self.gravity == [0.0; 3] {
            // allowed: a free body is held in place by the fluid only; the check below warns
        }
        if !self.gravity.iter().all(|g| g.is_finite()) {
            return Some("the solid's gravity must be finite".into());
        }
        if !(self.damping_ratio.is_finite() && (0.0..1.0).contains(&self.damping_ratio)) {
            return Some("the damping ratio is a share of critical damping, from 0 to below 1 (0.01–0.05 for most structures)".into());
        }
        if !(self.rho_inf.is_finite() && (0.0..=1.0).contains(&self.rho_inf)) {
            return Some("the spectral radius ρ∞ of the time integration must lie from 0 to 1 (1 keeps the energy, 0.8–0.9 damps the highest frequencies)".into());
        }
        if self.load_steps == 0 || self.newton_iterations == 0 {
            return Some("the load steps and the Newton iterations must be at least 1".into());
        }
        if !finite_pos(self.newton_tolerance) || self.newton_tolerance >= 1.0 {
            return Some(
                "Newton's tolerance is a share of the loads, above 0 and below 1 (1e-9 is usual)"
                    .into(),
            );
        }
        if self
            .clamped
            .iter()
            .enumerate()
            .any(|(i, s)| self.clamped[..i].contains(s))
        {
            return Some("a side of the solid is clamped twice: list each side once".into());
        }
        if let Some(p) = self.plane_strain {
            if self.divisions[p.index()] != 1 {
                return Some(format!(
                    "plane strain holds the solid's motion along {}: give it one element along {} (a plane-strain flap is one element thick)",
                    p.label(),
                    p.label()
                ));
            }
        }
        None
    }

    /// Mass of the block, kg.
    pub fn mass(&self) -> f64 {
        self.density * self.size.iter().product::<f64>()
    }

    /// First natural frequency (Hz), approximately, when the block is a cantilever clamped at
    /// one end: the Euler–Bernoulli value for its thinnest bending direction (Blevins 1979,
    /// table 8-1, λ₁ = 1.8751). None when the clamping is not a single end.
    pub fn estimate_first_frequency(&self) -> Option<f64> {
        if self.clamped.len() != 1 {
            return None;
        }
        let a = self.clamped[0].axis();
        let l = self.size[a];
        let others: Vec<usize> = (0..3).filter(|&i| i != a).collect();
        // bending through the thinnest side that may move; plane strain stiffens by 1/(1−ν²)
        let free: Vec<usize> = others
            .iter()
            .copied()
            .filter(|&i| self.plane_strain.is_none_or(|p| p.index() != i))
            .collect();
        let t = free
            .iter()
            .map(|&i| self.size[i])
            .fold(f64::INFINITY, f64::min);
        if !t.is_finite() {
            return None;
        }
        let e = if self.plane_strain.is_some() {
            self.youngs_modulus / (1.0 - self.poisson_ratio * self.poisson_ratio)
        } else {
            self.youngs_modulus
        };
        let lambda = 1.875_104_068_711_961f64;
        Some(
            lambda * lambda / (2.0 * std::f64::consts::PI * l * l)
                * (e * t * t / (12.0 * self.density)).sqrt(),
        )
    }

    /// Mass of fluid (density `fluid_density`) the block moves along when it bends, over its
    /// own mass: the added mass of a flat plate moving square to itself, ρ π c²/4 per length
    /// for a plate c across (Newman, Marine Hydrodynamics, 1977), for a cantilever clamped at
    /// one end; used to judge the coupling (Causin, Gerbeau & Nobile 2005, Comput. Methods Appl.
    /// Mech. Engrg. 194:4506–4527). None when the clamping is not a single end.
    pub fn added_mass_ratio(&self, fluid_density: f64) -> Option<f64> {
        if self.clamped.len() != 1 {
            return None;
        }
        let a = self.clamped[0].axis();
        let others: Vec<usize> = (0..3).filter(|&i| i != a).collect();
        let free: Vec<usize> = others
            .iter()
            .copied()
            .filter(|&i| self.plane_strain.is_none_or(|p| p.index() != i))
            .collect();
        let t = free
            .iter()
            .map(|&i| self.size[i])
            .fold(f64::INFINITY, f64::min);
        if !t.is_finite() {
            return None;
        }
        // the plate's width across the bending direction: the larger of the other sides, or its length
        let c = self.size[a].min(
            others
                .iter()
                .map(|&i| self.size[i])
                .fold(0.0, f64::max)
                .max(t),
        );
        let c = if self.plane_strain.is_some() {
            self.size[a]
        } else {
            c
        };
        let per_length = self.density * others.iter().map(|&i| self.size[i]).product::<f64>();
        Some(fluid_density * std::f64::consts::PI * c * c / 4.0 / per_length)
    }
}

/// The set-up checks of a coupling whose structure is a solid, at `fsi/<name>`: a solid held
/// nowhere, elements too long for their thickness, and one element across the thickness.
pub fn issues(c: &FsiCoupling, sd: &SolidSpec) -> Vec<Issue> {
    let mut v = vec![];
    if sd.problem().is_some() {
        return v; // the structure check says what is wrong
    }
    let node = NodePath::new(&["fsi", &c.name]);
    let set = |change: SolidSpec| json!({ "fsi": FsiCoupling { structure: Structure::Solid(change), ..c.clone() } });
    if sd.clamped.is_empty() {
        v.push(
            Issue::error(node.clone(), format!("FSI \"{}\": the solid is not held anywhere, so the fluid's loads would carry it away (its stiffness is singular): clamp a side", c.name))
                .rule("fsi.solid_unheld")
                .fix("Clamp the x min side", "fsi.set", set(SolidSpec { clamped: vec![SolidSide::XMin], ..sd.clone() })),
        );
    }
    // element shapes over the axes that bend (not the plane-strain axis)
    let axes: Vec<usize> = (0..3)
        .filter(|&a| sd.plane_strain.is_none_or(|p| p.index() != a))
        .collect();
    let edge = |a: usize| sd.size[a] / sd.divisions[a] as f64;
    let (long, short) = (
        axes.iter()
            .copied()
            .max_by(|&a, &b| edge(a).total_cmp(&edge(b))),
        axes.iter()
            .copied()
            .min_by(|&a, &b| edge(a).total_cmp(&edge(b))),
    );
    if let (Some(l), Some(s)) = (long, short) {
        let ratio = edge(l) / edge(s);
        if ratio > 10.0 {
            let mut d = sd.divisions;
            d[l] = (d[l] as f64 * ratio / 4.0).ceil() as usize;
            v.push(
                Issue::warning(
                    node.clone(),
                    format!("FSI \"{}\": the solid's elements are {ratio:.0} times longer along {} than along {}; quadratic elements stay accurate up to an aspect ratio of about 10 (a ratio of 2 to 4 is the benchmark practice)", c.name, ["x", "y", "z"][l], ["x", "y", "z"][s]),
                )
                .rule("fsi.solid_aspect_ratio")
                .fix(format!("Use {} elements along {}", d[l], ["x", "y", "z"][l]), "fsi.set", set(SolidSpec { divisions: d, ..sd.clone() })),
            );
        }
    }
    if let Some(t) = axes
        .iter()
        .copied()
        .min_by(|&a, &b| sd.size[a].total_cmp(&sd.size[b]))
    {
        if sd.divisions[t] < 2
            && sd.size[t] * 4.0
                < sd.size[axes
                    .iter()
                    .copied()
                    .max_by(|&a, &b| sd.size[a].total_cmp(&sd.size[b]))
                    .unwrap_or(t)]
        {
            let mut d = sd.divisions;
            d[t] = 2;
            v.push(
                Issue::info(
                    node,
                    format!("FSI \"{}\": one quadratic element across the thickness of the solid ({}) follows bending (a parabola through the thickness) but shows the stress as one parabola only; two or more give the stress and a thick flap's shear", c.name, ["x", "y", "z"][t]),
                )
                .rule("fsi.solid_across_thickness")
                .fix(format!("Use 2 elements along {}", ["x", "y", "z"][t]), "fsi.set", set(SolidSpec { divisions: d, ..sd.clone() })),
            );
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_and_checks() {
        let s: SolidSpec = serde_json::from_value(serde_json::json!({
            "corner": [0.0, 0.0, 0.0], "size": [0.35, 0.02, 0.01], "density": 1000.0, "youngs_modulus": 1.4e6
        }))
        .unwrap();
        assert_eq!(s.divisions, [10, 2, 1]);
        assert_eq!(s.clamped, vec![SolidSide::XMin]);
        assert_eq!(s.material, SolidMaterialLaw::SaintVenantKirchhoff);
        assert_eq!(s.rho_inf, 1.0);
        assert!(s.problem().is_none());
        let (lam, mu) = s.lame();
        // E = 1.4e6, ν = 0.4: μ = 0.5e6, λ = 2.0e6 / 0.2·0.4... = E ν / ((1+ν)(1−2ν))
        assert!(
            (mu - 0.5e6).abs() < 1e-6 && (lam - 2.0e6).abs() < 1e-6,
            "{lam} {mu}"
        );
        let mut bad = s.clone();
        bad.poisson_ratio = 0.5;
        assert!(bad.problem().unwrap().contains("Poisson"));
        bad = s.clone();
        bad.plane_strain = Some(SolidAxis::Z);
        bad.divisions = [10, 2, 3];
        assert!(bad.problem().unwrap().contains("plane strain"));
        assert_eq!(s.elements_across_thickness(), 1);
        // the flag of CSM1: 0.35 × 0.02, ρ = 1000, E = 1.4e6, plane strain: f1 ≈ 1.0 Hz
        let mut flag = SolidSpec::new([0.0; 3], [0.35, 0.02, 0.01], [10, 2, 1], 1000.0, 1.4e6, 0.4);
        flag.plane_strain = Some(SolidAxis::Z);
        let f = flag.estimate_first_frequency().unwrap();
        assert!(f > 0.9 && f < 1.2, "{f}");
    }

    #[test]
    fn set_up_checks_come_with_fixes_that_apply() {
        let c = |sd: &SolidSpec| FsiCoupling::new("Flap", vec!["Flap/surface".into()], Structure::Solid(sd.clone()));
        let mut sd = SolidSpec::new([0.0; 3], [1.0, 0.02, 0.05], [4, 2, 1], 1000.0, 1.0e6, 0.4);
        sd.plane_strain = Some(SolidAxis::Z);
        // 0.25 m long elements, 0.01 m thick: a ratio of 25
        let v = issues(&c(&sd), &sd);
        let i = v.iter().find(|i| i.rule == "fsi.solid_aspect_ratio").expect("aspect ratio");
        let fix = i.fix.as_ref().unwrap();
        assert_eq!(fix.command, "fsi.set");
        let fixed: FsiCoupling = serde_json::from_value(fix.params["fsi"].clone()).unwrap();
        let Structure::Solid(new) = &fixed.structure else { panic!() };
        assert!(new.divisions[0] > 4);
        assert!(!issues(&fixed, new).iter().any(|i| i.rule == "fsi.solid_aspect_ratio"));
        // held nowhere
        sd.clamped.clear();
        let v = issues(&c(&sd), &sd);
        assert!(v.iter().any(|i| i.rule == "fsi.solid_unheld" && i.is_error()));
    }
}
