// SPDX-License-Identifier: AGPL-3.0-or-later
//! Trees, hedges and other plants the wind blows through
//! ([`crate::zones::ZoneModel::Vegetation`]): their leaves and branches hold the flow back, turn
//! part of its energy into turbulence and can cool the air. The plants are not meshed; a zone
//! gives the volume their crowns fill.
//!
//! **Drag.** Per unit volume of the zone the plants push back on the fluid with
//!
//! ```text
//! F = −ρ C_d a |u| u
//! ```
//!
//! with the leaf area density a (the one-sided area of the leaves per volume of crown, m²/m³)
//! and the leaves' drag coefficient C_d, *without* the ½ of other drag coefficients: this is the
//! form in which field studies of canopies measure and give C_d. Its inverse is the drag length
//! ℓ_d = 1/(C_d a) (Majumdar et al. 2024, "The drag length is key to quantifying tree canopy
//! drag", arXiv:2411.01570): a crown several drag lengths deep lets little wind through.
//!
//! **Turbulence.** The leaves' wakes turn the work of the mean flow into turbulence, and the
//! large eddies break up on the leaves into small ones that die out fast. In the k and ε
//! equations:
//!
//! ```text
//! S_k = C_d a (β_p |u|³ − β_d |u| k)
//! S_ε = C_d a (C_ε4 β_p |u|³ ε/k − C_ε5 β_d |u| ε)
//! ```
//!
//! with the constants of [`CanopyTurbulence`].

use crate::resolved::{Input, Resolved};
use crate::setup::ZoneShape;
use serde::{Deserialize, Serialize};

/// Trees, hedges and other plants in a zone ("Canopy" or "Vegetation" models; in Fluent and
/// STAR-CCM+ a momentum source with a leaf area density).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Vegetation {
    /// What grows there. It gives the leaf area density and the drag coefficient you do not
    /// give yourself.
    #[serde(default)]
    pub plant: Plant,
    /// Leaf area density, the mean over the zone's height, m²/m³: the one-sided area of the
    /// leaves per volume of crown (the leaf area index over the crown's height). Left out: the
    /// plant's typical value.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub leaf_area_density: Option<f64>,
    /// Drag coefficient C_d of the leaves in F = −ρ C_d a |u| u (no ½), about 0.1 to 0.3. Left
    /// out: the plant's typical value.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub drag: Option<f64>,
    /// How the leaves are spread over the zone's height.
    #[serde(default, skip_serializing_if = "LeafProfile::is_even")]
    pub leaves: LeafProfile,
    /// The turbulence the plants make and break up, in a run with a k-ε or k-ω model.
    #[serde(default, skip_serializing_if = "CanopyTurbulence::is_default")]
    pub turbulence: CanopyTurbulence,
    /// Heat the leaves take from the air as they evaporate water, W per m³ of the zone, in a
    /// run with the energy equation. 0: none.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub cooling: f64,
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

/// What grows in a vegetation zone, with a typical leaf area density and drag coefficient.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Plant {
    /// A tree in leaf, in a street, a park or a garden.
    #[default]
    Tree,
    /// A tree without its leaves: branches and trunk only.
    BareTree,
    /// Spruce and other dense conifers.
    Spruce,
    /// A pine forest: thin crowns, open below them.
    PineForest,
    /// A deciduous forest in leaf, from the ground to the treetops.
    DeciduousForest,
    /// A trimmed hedge.
    Hedge,
}

impl Plant {
    pub const ALL: [Plant; 6] = [Plant::Tree, Plant::BareTree, Plant::Spruce, Plant::PineForest, Plant::DeciduousForest, Plant::Hedge];

    /// The name in case files and commands ("bare_tree").
    pub fn id(self) -> &'static str {
        match self {
            Plant::Tree => "tree",
            Plant::BareTree => "bare_tree",
            Plant::Spruce => "spruce",
            Plant::PineForest => "pine_forest",
            Plant::DeciduousForest => "deciduous_forest",
            Plant::Hedge => "hedge",
        }
    }

    /// The name to show.
    pub fn label(self) -> &'static str {
        match self {
            Plant::Tree => "Tree in leaf",
            Plant::BareTree => "Tree without leaves",
            Plant::Spruce => "Spruce",
            Plant::PineForest => "Pine forest",
            Plant::DeciduousForest => "Deciduous forest",
            Plant::Hedge => "Hedge",
        }
    }

    /// Its typical leaf area density (m²/m³) and drag coefficient, and where they are from.
    pub fn typical(self) -> (f64, f64, &'static str) {
        match self {
            // C_d = 0.2 with a = 1 m²/m³ is what most simulations of trees in towns take (Majumdar et
            // al. 2024, sec. 5: a drag length of 5 m; the median of 4.6 m)
            Plant::Tree => (1.0, 0.2, "what most wind simulations of trees in towns use (Majumdar et al. 2024)"),
            // the branch area index of 72 solitary broadleaved trees was 0.3 to 1.9 per ground area
            // under the crown (Deak Sjöman, Hirons & Sjöman 2015, J. Environ. Qual., doi
            // 10.2134/jeq2015.02.0069): 1.4 over a crown 7 m high
            Plant::BareTree => (0.2, 0.2, "a branch area index of 1.4 over a crown 7 m high (Deak Sjöman et al. 2015 measured 0.3 to 1.9)"),
            // the black spruce stand of Amiro (1990), a leaf area index of 10 over 10 m, as Katul et al.
            // (2004) take it
            Plant::Spruce => (1.0, 0.2, "the spruce forest of Amiro (1990) in Katul et al. (2004)"),
            // the jack pine stand of Amiro (1990, Boundary-Layer Meteorol. 51, 99–121) as Majumdar et al.
            // (2024, Table A.2) take it
            Plant::PineForest => (0.17, 0.17, "the jack pine forest of Amiro (1990) in Majumdar et al. (2024)"),
            // a leaf area index of 4.9 over 23 m (Baldocchi & Meyers 1988, Boundary-Layer Meteorol. 43,
            // 345–364), C_d as Katul et al. (2004) take it
            Plant::DeciduousForest => (0.21, 0.15, "the oak and hickory forest of Baldocchi & Meyers (1988), a leaf area index of 4.9 over 23 m"),
            // a pressure loss of 1.67 dynamic pressures per metre (Gromke, Jamarkattel & Ruck 2016,
            // Atmos. Environ. 139, 75–86, the more open of their two hedges) is C_d a = 0.83 1/m
            Plant::Hedge => (4.2, 0.2, "a pressure loss of 1.67 dynamic pressures per metre of hedge (Gromke et al. 2016)"),
        }
    }
}

/// How the leaf area is spread over the height of a vegetation zone, from its lowest point to
/// its highest. The mean over the height is always the zone's leaf area density.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "spread", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum LeafProfile {
    /// The same all the way up: a crown that a sphere, a cylinder or a box fills.
    #[default]
    Even,
    /// A forest from the ground up: few leaves at the bottom, most at a height of their own,
    /// none at the very top (the shape of Lalić & Mihailović 2004).
    Crown {
        /// The height with the most leaves, as a share of the zone's height (0.6).
        densest: f64,
    },
    /// A measured profile: rows of the height (a share of the zone's height, 0 to 1) and the
    /// leaf area density there in any unit; straight lines between the rows, the end rows'
    /// values beyond them.
    Table { points: Vec<[f64; 2]> },
}

impl LeafProfile {
    pub fn is_even(&self) -> bool {
        *self == LeafProfile::Even
    }

    /// The name in case files and commands ("crown").
    pub fn id(&self) -> &'static str {
        match self {
            LeafProfile::Even => "even",
            LeafProfile::Crown { .. } => "crown",
            LeafProfile::Table { .. } => "table",
        }
    }

    /// The name to show.
    pub fn label(&self) -> &'static str {
        match self {
            LeafProfile::Even => "Evenly",
            LeafProfile::Crown { .. } => "As in a forest, densest at one height",
            LeafProfile::Table { .. } => "From a table",
        }
    }

    /// One of each kind to start from.
    pub fn starts() -> [LeafProfile; 3] {
        [LeafProfile::Even, LeafProfile::Crown { densest: 0.6 }, LeafProfile::Table { points: vec![[0.0, 0.5], [0.6, 1.5], [1.0, 0.5]] }]
    }

    fn problem(&self) -> Option<String> {
        match self {
            LeafProfile::Even => None,
            LeafProfile::Crown { densest } => {
                (!(densest.is_finite() && *densest > 0.0 && *densest < 1.0)).then(|| "the height with the most leaves is a share of the zone's height, above 0 and below 1".into())
            }
            LeafProfile::Table { points } => {
                if points.len() < 2 {
                    return Some("the table of leaves over the height needs at least two rows (height as a share of the zone's, leaf area density)".into());
                }
                if points.iter().any(|p| !(p[0].is_finite() && (0.0..=1.0).contains(&p[0]))) {
                    return Some("the heights in the table of leaves are shares of the zone's height, from 0 to 1".into());
                }
                if points.windows(2).any(|w| w[1][0] <= w[0][0]) {
                    return Some("the heights in the table of leaves must increase from row to row".into());
                }
                if points.iter().any(|p| !(p[1].is_finite() && p[1] >= 0.0)) || points.iter().all(|p| p[1] == 0.0) {
                    return Some("the leaf area densities in the table of leaves must be zero or above, and one of them above zero".into());
                }
                None
            }
        }
    }

    /// The profile's own shape at height share `s`, before it is scaled to a mean of one.
    fn raw(&self, s: f64) -> f64 {
        let s = s.clamp(0.0, 1.0);
        match self {
            LeafProfile::Even => 1.0,
            LeafProfile::Crown { densest } => {
                if s >= 1.0 {
                    return 0.0;
                }
                let r = (1.0 - densest) / (1.0 - s);
                let n = if s < *densest { 6.0 } else { 0.5 };
                r.powf(n) * (n * (1.0 - r)).exp()
            }
            LeafProfile::Table { points } => {
                let k = points.partition_point(|p| p[0] <= s);
                match (k.checked_sub(1).map(|i| points[i]), points.get(k)) {
                    (Some(a), Some(b)) => a[1] + (b[1] - a[1]) * (s - a[0]) / (b[0] - a[0]),
                    (Some(a), None) => a[1],
                    (None, Some(b)) => b[1],
                    (None, None) => 1.0,
                }
            }
        }
    }

    /// The mean of [`LeafProfile::raw`] over the height.
    fn mean(&self) -> f64 {
        match self {
            LeafProfile::Even => 1.0,
            LeafProfile::Table { points } if !points.is_empty() => {
                let (first, last) = (points[0], points[points.len() - 1]);
                first[0] * first[1] + (1.0 - last[0]) * last[1] + points.windows(2).map(|w| 0.5 * (w[0][1] + w[1][1]) * (w[1][0] - w[0][0])).sum::<f64>()
            }
            _ => {
                // midpoints: the crown's shape has a corner where its two parts meet
                let n = 4000;
                (0..n).map(|i| self.raw((i as f64 + 0.5) / n as f64)).sum::<f64>() / n as f64
            }
        }
    }

    /// The leaf area density at a height, a share of the zone's, over its mean over the height.
    pub fn relative(&self) -> impl Fn(f64) -> f64 + Send + Sync + 'static {
        let (own, mean) = (self.clone(), self.mean());
        move |s| if mean > 0.0 { own.raw(s) / mean } else { 0.0 }
    }
}

/// The constants of the turbulence plants make and break up (the module's S_k and S_ε).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CanopyConstants {
    /// The share of the work of the mean flow on the leaves that turns into turbulence, β_p.
    pub beta_p: f64,
    /// How fast the leaves break up the large eddies, β_d.
    pub beta_d: f64,
    /// C_ε4: the ε equation's share of what is made.
    pub c_e4: f64,
    /// C_ε5: the ε equation's share of what is broken up.
    pub c_e5: f64,
}

/// Which constants the plants' turbulence takes. In a uniform forest much deeper than its drag
/// length the k-ε equations with these terms have an exact solution, whose friction velocity
/// over the wind speed at the treetops is 0.27 with the default, 0.17 with Liu's constants and
/// 0.71 with Green's; measured over forests and crops it is about 0.3 (Raupach, Antonia &
/// Rajagopalan 1991 give less than 0.33). That is why the default is what it is.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "constants", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum CanopyTurbulence {
    /// β_p = 1, β_d = 5.1, C_ε4 = C_ε5 = 0.9 (Katul, Mahrt, Poggi & Sanz 2004; the values of
    /// most later work on trees in towns).
    #[default]
    Katul2004,
    /// β_p = 1, β_d = 4, C_ε4 = 1.5, C_ε5 = 0.6 (Liu, Chen, Black & Novak 1996).
    Liu1996,
    /// β_p = 1, β_d = 4, C_ε4 = C_ε5 = 1.5 (Green 1992).
    Green1992,
    /// Constants of your own.
    Own(CanopyConstants),
    /// None: the plants only hold the flow back.
    DragOnly,
}

impl CanopyTurbulence {
    /// Every choice; constants of your own start from the default's.
    pub const ALL: [CanopyTurbulence; 5] = [
        CanopyTurbulence::Katul2004,
        CanopyTurbulence::Liu1996,
        CanopyTurbulence::Green1992,
        CanopyTurbulence::Own(CanopyConstants { beta_p: 1.0, beta_d: 5.1, c_e4: 0.9, c_e5: 0.9 }),
        CanopyTurbulence::DragOnly,
    ];

    fn is_default(&self) -> bool {
        *self == CanopyTurbulence::default()
    }

    /// The name in case files and commands ("katul2004").
    pub fn id(&self) -> &'static str {
        match self {
            CanopyTurbulence::Katul2004 => "katul2004",
            CanopyTurbulence::Liu1996 => "liu1996",
            CanopyTurbulence::Green1992 => "green1992",
            CanopyTurbulence::Own(_) => "own",
            CanopyTurbulence::DragOnly => "drag_only",
        }
    }

    /// The name to show.
    pub fn label(&self) -> &'static str {
        match self {
            CanopyTurbulence::Katul2004 => "Katul et al. (2004)",
            CanopyTurbulence::Liu1996 => "Liu et al. (1996)",
            CanopyTurbulence::Green1992 => "Green (1992)",
            CanopyTurbulence::Own(_) => "Constants of your own",
            CanopyTurbulence::DragOnly => "None, only the drag",
        }
    }

    /// The constants, or None when the plants only hold the flow back.
    pub fn constants(&self) -> Option<CanopyConstants> {
        let c = |beta_d, c_e4, c_e5| Some(CanopyConstants { beta_p: 1.0, beta_d, c_e4, c_e5 });
        match self {
            CanopyTurbulence::Katul2004 => c(5.1, 0.9, 0.9),
            CanopyTurbulence::Liu1996 => c(4.0, 1.5, 0.6),
            CanopyTurbulence::Green1992 => c(4.0, 1.5, 1.5),
            CanopyTurbulence::Own(own) => Some(*own),
            CanopyTurbulence::DragOnly => None,
        }
    }

    fn problem(&self) -> Option<String> {
        let c = self.constants()?;
        [c.beta_p, c.beta_d, c.c_e4, c.c_e5].iter().any(|x| !(x.is_finite() && *x >= 0.0)).then(|| "the constants of the plants' turbulence must be zero or above".into())
    }
}

impl Vegetation {
    /// What is wrong with the settings, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.leaf_area_density.is_some_and(|a| !(a.is_finite() && a > 0.0)) {
            return Some("the leaf area density must be above 0 m²/m³".into());
        }
        if self.drag.is_some_and(|c| !(c.is_finite() && c > 0.0)) {
            return Some("the leaves' drag coefficient must be above 0".into());
        }
        if !(self.cooling.is_finite() && self.cooling >= 0.0) {
            return Some("the heat the leaves take from the air must be zero or above".into());
        }
        self.leaves.problem().or_else(|| self.turbulence.problem())
    }

    fn resolved(&self, given: Option<f64>, typical: f64, rule: &str, what: &str) -> Resolved<f64> {
        match given {
            Some(x) => Resolved::user(x),
            None => Resolved::auto(typical, rule, format!("{what}, typical for the plant: {}", self.plant.typical().2), vec![Input::new("plant", self.plant.label())]),
        }
    }

    /// The leaf area density (mean over the height, m²/m³) with where it came from.
    pub fn density_resolved(&self) -> Resolved<f64> {
        self.resolved(self.leaf_area_density, self.plant.typical().0, "vegetation.leaf_area_density", "a leaf area density")
    }

    /// The leaves' drag coefficient with where it came from.
    pub fn drag_resolved(&self) -> Resolved<f64> {
        self.resolved(self.drag, self.plant.typical().1, "vegetation.drag", "a drag coefficient (without the ½)")
    }

    /// C_d a, the mean over the height, 1/m.
    pub fn resistance(&self) -> f64 {
        self.density_resolved().value * self.drag_resolved().value
    }

    /// The drag length 1/(C_d a), m.
    pub fn drag_length(&self) -> f64 {
        1.0 / self.resistance()
    }

    /// The leaf area index of plants that fill `shape` and grow along the unit vector `up`: the
    /// leaf area over each square metre of ground under them, m²/m².
    pub fn leaf_area_index(&self, shape: &ZoneShape, up: [f64; 3]) -> f64 {
        self.density_resolved().value * shape.volume() / shape.shadow(up).max(1e-300)
    }

    /// C_d a at any point of zone shape `shape`, 1/m, with `up` the direction the plants grow
    /// in; the height runs from the shape's lowest point to its highest.
    pub fn resistance_in(&self, shape: &ZoneShape, up: [f64; 3]) -> impl Fn([f64; 3]) -> f64 + Send + Sync + 'static {
        let up = crate::setup::unit(up).unwrap_or([0.0, 0.0, 1.0]);
        let (lo, hi) = shape.extent(up);
        let (mean, relative) = (self.resistance(), self.leaves.relative());
        move |p| {
            let z = p[0] * up[0] + p[1] * up[1] + p[2] * up[2];
            mean * relative(if hi > lo { (z - lo) / (hi - lo) } else { 0.5 })
        }
    }
}

/// The direction plants grow in: against the gravity of the physics, or +Z without one.
pub fn up(gravity: Option<[f64; 3]>) -> [f64; 3] {
    gravity.and_then(|g| crate::setup::unit(g.map(|x| -x))).unwrap_or([0.0, 0.0, 1.0])
}

/// The case checks of region `r`'s vegetation (tree node `node`): cooling needs the energy
/// equation of the region's physics `c`, and acts in single-phase runs.
pub fn issues(r: &crate::setup::Region, c: Option<&crate::setup::Continuum>, node: &crate::issue::NodePath) -> Vec<crate::issue::Issue> {
    let Some(c) = c else { return vec![] };
    r.zones
        .iter()
        .filter_map(|z| {
            let crate::zones::ZoneModel::Vegetation(v) = &z.model else { return None };
            if v.cooling <= 0.0 {
                return None;
            }
            let at = node.child("zones").child(&z.name);
            if c.free_surface() {
                return Some(
                    crate::issue::Issue::warning(at, format!("zone \"{}\" cools the air, which free-surface runs do not take yet: only its drag acts", z.name))
                        .rule("zone.vegetation_cooling_free_surface"),
                );
            }
            c.energy.is_none().then(|| {
                crate::issue::Issue::warning(at, format!("zone \"{}\" cools the air, but physics \"{}\" has no heat; its cooling is ignored", z.name, c.name))
                    .rule("zone.vegetation_cooling_no_energy")
                    .fix("Switch heat on", "energy.set", serde_json::json!({"physics": c.name, "energy": crate::setup::Energy::at(293.15)}))
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_plant_gives_what_is_left_out() {
        let v: Vegetation = serde_json::from_value(serde_json::json!({})).unwrap();
        assert_eq!(v, Vegetation::default());
        assert_eq!((v.density_resolved().value, v.drag_resolved().value), (1.0, 0.2));
        assert!((v.drag_length() - 5.0).abs() < 1e-12 && (v.leaf_area_index(&ZoneShape::Box { min: [0.0; 3], max: [3.0, 5.0, 4.0] }, [0.0, 0.0, 1.0]) - 4.0).abs() < 1e-12);
        let why = v.density_resolved();
        assert!(why.is_auto() && why.explain("a").contains("Majumdar") && why.explain("a").contains("Tree in leaf"), "{}", why.explain("a"));
        let w: Vegetation = serde_json::from_value(serde_json::json!({"plant": "hedge", "drag": 0.5})).unwrap();
        assert!(!w.drag_resolved().is_auto() && (w.resistance() - 2.1).abs() < 1e-12);
        // what is not set stays out of the file
        assert_eq!(serde_json::to_value(&v).unwrap(), serde_json::json!({"plant": "tree"}));
        assert_eq!(serde_json::to_value(&w).unwrap(), serde_json::json!({"plant": "hedge", "drag": 0.5}));
        for p in Plant::ALL {
            let (a, c, why) = p.typical();
            assert!(a > 0.0 && c > 0.0 && !why.is_empty());
            assert_eq!(serde_json::to_value(p).unwrap(), p.id());
            // drag lengths measured in the field and used in simulations lie between about 1 and 40 m
            assert!((1.0..40.0).contains(&(1.0 / (a * c))), "{p:?}");
        }
    }

    #[test]
    fn leaves_keep_their_mean_over_the_height() {
        let profiles = [
            LeafProfile::Even,
            LeafProfile::Crown { densest: 0.4 },
            LeafProfile::Crown { densest: 0.7 },
            LeafProfile::Table { points: vec![[0.2, 0.0], [0.5, 3.0], [0.9, 1.0]] },
        ];
        for p in &profiles {
            let at = p.relative();
            let n = 100_000;
            let mean = (0..n).map(|i| at((i as f64 + 0.5) / n as f64)).sum::<f64>() / n as f64;
            assert!((mean - 1.0).abs() < 1e-4, "{p:?}: {mean}");
        }
        // the crown's shape: most at its height, few leaves at the ground, none at the top
        let crown = LeafProfile::Crown { densest: 0.6 };
        let at = crown.relative();
        assert!(at(0.6) > at(0.55) && at(0.6) > at(0.65) && at(0.0) < 0.2 * at(0.6) && at(1.0) == 0.0);
        // (Lalić & Mihailović: L/L_m = r^6 exp(6 (1 − r)), r = (h − z_m)/(h − z), below z_m)
        let r = 0.4f64 / 0.7;
        assert!((at(0.3) / at(0.6) - r.powi(6) * (6.0 * (1.0 - r)).exp()).abs() < 1e-12);
        let table = &profiles[3];
        let at = table.relative();
        assert!((at(0.35) / at(0.5) - 0.5).abs() < 1e-12 && at(0.1) == 0.0 && (at(1.0) / at(0.5) - 1.0 / 3.0).abs() < 1e-12);
    }

    #[test]
    fn the_height_is_the_shapes_own() {
        let v = Vegetation { leaf_area_density: Some(2.0), drag: Some(0.25), leaves: LeafProfile::Table { points: vec![[0.0, 0.0], [1.0, 1.0]] }, ..Default::default() };
        // a crown 10 m high on a trunk of 5 m: nothing at its foot, twice the mean at its top
        let shape = ZoneShape::Cylinder { centre: [0.0, 0.0, 10.0], axis: [0.0, 0.0, 1.0], radius: 3.0, length: 10.0 };
        let at = v.resistance_in(&shape, [0.0, 0.0, 9.81]);
        assert!(at([0.0, 0.0, 5.0]).abs() < 1e-12 && (at([1.0, 0.0, 10.0]) - 0.5).abs() < 1e-12 && (at([0.0, 0.0, 15.0]) - 1.0).abs() < 1e-12);
        assert_eq!(up(Some([0.0, -9.81, 0.0])), [0.0, 1.0, 0.0]);
        assert_eq!(up(None), [0.0, 0.0, 1.0]);
        // a ball and a lying cylinder
        assert_eq!(ZoneShape::Sphere { centre: [0.0, 0.0, 4.0], radius: 2.0 }.extent([0.0, 0.0, 1.0]), (2.0, 6.0));
        let (lo, hi) = ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 2.0, length: 10.0 }.extent([0.0, 0.0, 1.0]);
        assert!((lo + 2.0).abs() < 1e-12 && (hi - 2.0).abs() < 1e-12);
        let (lo, hi) = ZoneShape::Box { min: [0.0; 3], max: [1.0, 2.0, 3.0] }.extent([0.0, 0.6, 0.8]);
        assert!(lo.abs() < 1e-12 && (hi - 3.6).abs() < 1e-12);
    }

    #[test]
    fn problems_are_found() {
        let v = Vegetation::default();
        assert!(v.problem().is_none());
        assert!(Vegetation { leaf_area_density: Some(0.0), ..v.clone() }.problem().unwrap().contains("leaf area density"));
        assert!(Vegetation { drag: Some(-0.1), ..v.clone() }.problem().unwrap().contains("drag coefficient"));
        assert!(Vegetation { cooling: -1.0, ..v.clone() }.problem().unwrap().contains("heat"));
        assert!(Vegetation { leaves: LeafProfile::Crown { densest: 1.0 }, ..v.clone() }.problem().unwrap().contains("share"));
        let table = |points: Vec<[f64; 2]>| Vegetation { leaves: LeafProfile::Table { points }, ..Vegetation::default() }.problem();
        assert!(table(vec![[0.0, 1.0]]).unwrap().contains("two rows"));
        assert!(table(vec![[0.0, 1.0], [2.0, 1.0]]).unwrap().contains("0 to 1"));
        assert!(table(vec![[0.5, 1.0], [0.5, 2.0]]).unwrap().contains("increase"));
        assert!(table(vec![[0.0, 0.0], [1.0, 0.0]]).unwrap().contains("above zero"));
        assert!(table(vec![[0.0, 0.0], [1.0, 1.0]]).is_none());
        let own = CanopyTurbulence::Own(CanopyConstants { beta_p: 1.0, beta_d: -1.0, c_e4: 1.0, c_e5: 1.0 });
        assert!(Vegetation { turbulence: own, ..v }.problem().unwrap().contains("constants"));
    }

    #[test]
    fn the_turbulence_constants_read_and_write() {
        let v: Vegetation = serde_json::from_value(serde_json::json!({"turbulence": {"constants": "liu1996"}})).unwrap();
        assert_eq!(v.turbulence.constants(), Some(CanopyConstants { beta_p: 1.0, beta_d: 4.0, c_e4: 1.5, c_e5: 0.6 }));
        let own = serde_json::json!({"constants": "own", "beta_p": 0.8, "beta_d": 4.0, "c_e4": 1.1, "c_e5": 1.2});
        let v: Vegetation = serde_json::from_value(serde_json::json!({"turbulence": own})).unwrap();
        assert_eq!(v.turbulence.constants().unwrap().beta_p, 0.8);
        assert_eq!(serde_json::to_value(&v).unwrap()["turbulence"], own);
        assert!(CanopyTurbulence::DragOnly.constants().is_none());
        for t in CanopyTurbulence::ALL {
            assert_eq!(serde_json::to_value(t).unwrap()["constants"], t.id());
            assert!(t.problem().is_none());
        }
        assert_eq!(CanopyTurbulence::ALL[3].constants(), CanopyTurbulence::default().constants());
        for l in LeafProfile::starts() {
            assert_eq!(serde_json::to_value(&l).unwrap()["spread"], l.id());
            assert!(l.problem().is_none() && !l.label().is_empty());
        }
    }

    #[test]
    fn cooling_asks_for_the_energy_equation() {
        let air = crate::setup::material("Air").unwrap();
        let mut s = crate::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let tree: crate::zones::PhysicsZone = serde_json::from_value(serde_json::json!({
            "name": "Oak", "shape": {"type": "sphere", "centre": [0, 0, 0], "radius": 0.2},
            "model": {"type": "vegetation", "plant": "tree", "cooling": 250.0}
        }))
        .unwrap();
        assert_eq!((tree.model.id(), tree.model.label()), ("vegetation", "Vegetation"));
        s.regions.0[0].zones.add(tree);
        let rules = |s: &crate::setup::Setup| s.issues().into_iter().map(|i| i.rule).collect::<Vec<_>>();
        assert!(rules(&s).iter().any(|r| r == "zone.vegetation_cooling_no_energy"), "{:?}", rules(&s));
        let i = s.issues().into_iter().find(|i| i.rule == "zone.vegetation_cooling_no_energy").unwrap();
        let f = i.fix.unwrap();
        let mut e = f.params.clone();
        e["command"] = f.command.clone().into();
        s.apply(serde_json::from_value(e).unwrap()).unwrap();
        assert!(!rules(&s).iter().any(|r| r.starts_with("zone.vegetation")), "{:?}", rules(&s));
    }
}
