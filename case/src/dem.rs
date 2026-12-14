// SPDX-License-Identifier: AGPL-3.0-or-later
//! The discrete element method (DEM) of the particle model: particles that touch, push and
//! rub each other and the walls (STAR-CCM+: "Discrete Element Model" of a Lagrangian phase;
//! Fluent: "DEM collision" of the discrete phase model).
//!
//! With DEM on, every computed particle is one real sphere (no parcels). Spheres that overlap
//! push each other apart with soft-sphere contact forces (Cundall and Strack 1979, "A discrete
//! numerical model for granular assemblies", Géotechnique 29(1), 47–65):
//!
//! * normal: Hertz's elastic force with the damping of Tsuji, Tanaka and Ishida (1992),
//!   "Lagrangian numerical simulation of plug flow of cohesionless particles in a horizontal
//!   pipe", Powder Technol. 71, 239–250, its coefficient set so that a head-on impact gives the
//!   material's coefficient of restitution exactly;
//! * tangential: Mindlin's no-slip spring with a dashpot, up to Coulomb's sliding friction;
//! * rolling: a constant torque against the rolling, μ_r R F_n (model A of Ai, Chen, Rotter
//!   and Ooi 2011, "Assessment of rolling resistance models in discrete element simulations",
//!   Powder Technol. 206, 269–282).
//!
//! Walls touch the particles with their own material ([`DemWall`], `boundary.dem`). The
//! particles keep the forces of the flow (drag, buoyancy, pressure gradient) unless the flow is
//! left out ([`Dem::dry`]); in dense packing the drag follows Di Felice (1994), "The voidage
//! function for fluid-particle interaction systems", Int. J. Multiphase Flow 20(1), 153–159.
//!
//! * [`DemMaterial`] – the contact material of particles or walls: Young's modulus, Poisson's
//!   ratio, restitution, sliding and rolling friction; presets in [`MATERIALS`].
//! * [`Dem`] – the DEM settings of a physics' particle model.
//! * [`DemResults`] – what a run gives back: particles, contacts, coordination number, kinetic
//!   energy and the forces the particles put on each wall.
//!
//! Units are SI: moduli in Pa, times in s, forces in N.

use crate::issue::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

fn yes() -> bool {
    true
}

fn is_false(b: &bool) -> bool {
    !*b
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

/// Packing fraction at which random sequential insertion of equal spheres jams, about 38 %
/// (Torquato, Uche and Stillinger 2006, "Random sequential addition of hard spheres in high
/// Euclidean dimensions", Phys. Rev. E 74, 061308: 0.38278 in three dimensions).
pub const INSERTION_LIMIT: f64 = 0.38;

/// The contact material of DEM particles or of a wall. The particles' density is their
/// injector's.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DemMaterial {
    /// A preset's name, or the user's own.
    pub name: String,
    /// Young's modulus, Pa (glass 7e10, steel 2.1e11; DEM studies often soften it to 1e7–1e8 to
    /// take longer steps).
    pub young: f64,
    /// Poisson's ratio (0 to below 0.5).
    pub poisson: f64,
    /// Coefficient of restitution of a head-on impact: the rebound speed over the impact speed
    /// (0: no rebound, 1: elastic).
    pub restitution: f64,
    /// Coefficient of sliding (Coulomb) friction.
    pub friction: f64,
    /// Coefficient of rolling friction μ_r: the torque against rolling is μ_r R F_n (0: the
    /// spheres roll freely).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub rolling: f64,
}

/// The material presets: key, label and where the values come from.
pub const MATERIALS: [(&str, &str, &str); 5] = [
    (
        "glass",
        "Glass beads",
        "Young's modulus and Poisson's ratio of soda-lime glass as in Kharaz, Gorham & Salman (2001), Powder Technol. 120, 281–291; restitution 0.9, friction 0.3 and rolling friction 0.01 are typical starting values for dry glass beads: calibrate them for your material",
    ),
    (
        "steel",
        "Steel",
        "Young's modulus 210 GPa and Poisson's ratio 0.3 (handbook values for steel); restitution 0.9, friction 0.3 and rolling friction 0.01 are typical starting values: calibrate them",
    ),
    (
        "alumina",
        "Aluminium oxide",
        "Young's modulus, Poisson's ratio and the friction 0.092 of 5 mm alumina spheres on glass as in Kharaz, Gorham & Salman (2001), Powder Technol. 120, 281–291; restitution 0.98 is a near-elastic starting value: calibrate it",
    ),
    (
        "aluminium",
        "Aluminium alloy",
        "Young's modulus 70 GPa and Poisson's ratio 0.3, the aluminium alloy of Chung & Ooi (2011), Granular Matter 13, 643–656, Test 2; restitution 0.9, friction 0.3: typical starting values",
    ),
    (
        "soft",
        "Softened particles (E 50 MPa)",
        "a glass bead softened to E = 5e7 Pa so the DEM takes about 40 times longer steps than with glass: bulk flows change little when the stiffness is lowered within limits (Lommen, Schott & Lodewijks 2014, Particuology 12, 107–112), but impact times and peak contact forces do",
    ),
];

impl DemMaterial {
    /// Glass beads ([`MATERIALS`]): E = 70 GPa, ν = 0.25, restitution 0.9, friction 0.3,
    /// rolling friction 0.01.
    pub fn glass() -> DemMaterial {
        DemMaterial { name: "Glass beads".into(), young: 7.0e10, poisson: 0.25, restitution: 0.9, friction: 0.3, rolling: 0.01 }
    }

    /// Steel walls ([`MATERIALS`]): E = 210 GPa, ν = 0.3, restitution 0.9, friction 0.3,
    /// rolling friction 0.01.
    pub fn steel() -> DemMaterial {
        DemMaterial { name: "Steel".into(), young: 2.1e11, poisson: 0.3, restitution: 0.9, friction: 0.3, rolling: 0.01 }
    }

    /// A preset by key ([`MATERIALS`]).
    pub fn preset(key: &str) -> Option<DemMaterial> {
        let m =
            |name: &str, young: f64, poisson: f64, restitution: f64, friction: f64, rolling: f64| DemMaterial { name: name.into(), young, poisson, restitution, friction, rolling };
        Some(match key {
            "glass" => DemMaterial::glass(),
            "steel" => DemMaterial::steel(),
            "alumina" => m("Aluminium oxide", 3.8e11, 0.23, 0.98, 0.092, 0.0),
            "aluminium" => m("Aluminium alloy", 7.0e10, 0.3, 0.9, 0.3, 0.01),
            "soft" => m("Softened particles (E 50 MPa)", 5.0e7, 0.25, 0.9, 0.3, 0.01),
            _ => return None,
        })
    }

    /// The preset this material is (same name and values), if any: its key and source.
    pub fn source(&self) -> Option<(&'static str, &'static str)> {
        MATERIALS.iter().find(|(k, _, _)| DemMaterial::preset(k).as_ref() == Some(self)).map(|(k, _, s)| (*k, *s))
    }

    /// Shear modulus E / (2 (1 + ν)), Pa.
    pub fn shear_modulus(&self) -> f64 {
        self.young / (2.0 * (1.0 + self.poisson))
    }

    pub fn problem(&self) -> Option<String> {
        let what = |s: &str| format!("DEM material {}: {s}", self.name);
        if !(self.young.is_finite() && self.young > 0.0) {
            return Some(what("Young's modulus must be above zero, Pa (glass 7e10, steel 2.1e11, a softened DEM material 1e7 to 1e8)"));
        }
        if !(self.poisson.is_finite() && (0.0..0.5).contains(&self.poisson)) {
            return Some(what("Poisson's ratio goes from 0 to below 0.5 (glass 0.25, steel 0.3)"));
        }
        if !(self.restitution.is_finite() && (0.01..=1.0).contains(&self.restitution)) {
            return Some(what("the coefficient of restitution goes from 0.01 (hardly any rebound) to 1 (elastic)"));
        }
        if !(self.friction.is_finite() && self.friction >= 0.0) || !(self.rolling.is_finite() && self.rolling >= 0.0) {
            return Some(what("the friction coefficients must be zero or more (sliding friction of glass about 0.3)"));
        }
        None
    }
}

/// One wall boundary's own DEM material (`boundary.dem`), overriding the DEM settings' wall
/// material.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DemWall {
    /// The boundary's name (the command fills it in).
    #[serde(default)]
    pub boundary: String,
    pub material: DemMaterial,
}

/// The DEM settings of a physics' particle model: particles that collide with each other and
/// with the walls.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Dem {
    /// The contact material of the particles (an injector may give its own; glass beads by
    /// default).
    #[serde(default = "DemMaterial::glass")]
    pub particles: DemMaterial,
    /// The contact material of the walls (a boundary may give its own; steel by default).
    #[serde(default = "DemMaterial::steel")]
    pub wall: DemMaterial,
    /// Walls with their own material.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub walls: Vec<DemWall>,
    /// The DEM's own time step, s: the flow's time step is cut into as many DEM steps as it
    /// takes. 0 = automatic: [`Dem::rayleigh_fraction`] of the Rayleigh time of the smallest,
    /// softest particle.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub time_step: f64,
    /// The automatic DEM time step as a share of the Rayleigh time; 0 = automatic (0.2).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub rayleigh_fraction: f64,
    /// Dry granular flow: the particles feel gravity and their contacts only, no drag,
    /// buoyancy or pressure-gradient force (the flow is still solved, but does not touch them).
    #[serde(default, skip_serializing_if = "is_false")]
    pub dry: bool,
    /// Correct the drag for the other particles around (Di Felice 1994): dense packing raises
    /// it. On by default; it changes nothing in dilute flow.
    #[serde(default = "yes")]
    pub voidage: bool,
}

impl Default for Dem {
    fn default() -> Self {
        Dem { particles: DemMaterial::glass(), wall: DemMaterial::steel(), walls: vec![], time_step: 0.0, rayleigh_fraction: 0.0, dry: false, voidage: true }
    }
}

impl Dem {
    /// Default share of the Rayleigh time taken as the DEM time step (a fifth: Li, Xu and
    /// Thornton 2005 give the Rayleigh time; DEM practice takes 10–40 % of it, the lower end
    /// for dense packings with many contacts per particle).
    pub const RAYLEIGH_FRACTION: f64 = 0.2;

    pub fn rayleigh_share(&self) -> f64 {
        if self.rayleigh_fraction > 0.0 && self.rayleigh_fraction.is_finite() {
            self.rayleigh_fraction.min(1.0)
        } else {
            Self::RAYLEIGH_FRACTION
        }
    }

    /// The wall material of boundary `name`.
    pub fn wall_material(&self, name: &str) -> &DemMaterial {
        self.walls.iter().find(|w| w.boundary == name).map_or(&self.wall, |w| &w.material)
    }

    /// What is wrong with the settings, in plain words.
    pub fn problem(&self) -> Option<String> {
        if let Some(p) = self.particles.problem().or_else(|| self.wall.problem()) {
            return Some(p);
        }
        for w in &self.walls {
            if let Some(p) = w.material.problem() {
                return Some(format!("boundary {}: {p}", w.boundary));
            }
        }
        if !(self.time_step.is_finite() && self.time_step >= 0.0) {
            return Some("the DEM time step must be zero (automatic) or above, s".into());
        }
        if !(self.rayleigh_fraction.is_finite() && self.rayleigh_fraction >= 0.0) {
            return Some("the share of the Rayleigh time must be zero (automatic: 0.2) or above".into());
        }
        None
    }

    /// One line for reports: the contact model and the materials.
    pub fn describe(&self) -> String {
        let flow = if self.dry {
            "dry (no fluid forces)"
        } else if self.voidage {
            "fluid forces with the Di Felice voidage correction of drag"
        } else {
            "fluid forces"
        };
        format!(
            "DEM: Hertz-Mindlin contacts with Tsuji damping, Coulomb friction{}; particles of {}, walls of {}; {flow}",
            if self.particles.rolling > 0.0 || self.wall.rolling > 0.0 { ", constant-torque rolling resistance (Ai et al. 2011)" } else { "" },
            self.particles.name,
            self.wall.name
        )
    }
}

/// The Rayleigh time of a sphere of radius `r`, density `rho`, shear modulus `g` and Poisson's
/// ratio `nu`: the time a Rayleigh surface wave takes to cross it, π r √(ρ/G) / (0.1631 ν +
/// 0.8766), s (Li, Xu and Thornton 2005, "A comparison of discrete element simulations and
/// experiments for 'sandpiles' composed of spherical particles", Powder Technol. 160, 219–228).
pub fn rayleigh_time(r: f64, rho: f64, g: f64, nu: f64) -> f64 {
    std::f64::consts::PI * r * (rho / g).sqrt() / (0.1631 * nu + 0.8766)
}

/// `boundary.dem`: give wall `name` of region `region` its own DEM material, or (None) let it
/// take the DEM settings' wall material again. The region's physics must have DEM on.
pub fn set_boundary(setup: &mut crate::setup::Setup, region: &str, name: &str, material: Option<DemMaterial>) -> Result<NodePath, String> {
    let r = setup.regions.iter().find(|r| r.name == region).ok_or_else(|| format!("no region {region}"))?;
    if !r.boundaries.iter().any(|b| b.name == name) {
        return Err(format!("region {region} has no boundary {name}"));
    }
    let physics = r.physics.clone();
    let c = setup.physics.0.iter_mut().find(|c| c.name == physics).ok_or_else(|| format!("no physics {physics}"))?;
    let Some(model) = c.particles.as_mut() else {
        return Err(format!("physics {physics} has no particle model: switch particles on (particles.set) with DEM first"));
    };
    let Some(d) = model.dem.as_mut() else {
        return Err(format!("physics {physics} has DEM off: switch it on with particles.set (particles.dem = {{}}) first"));
    };
    let mut next = d.clone();
    next.walls.retain(|w| w.boundary != name);
    if let Some(m) = material {
        next.walls.push(DemWall { boundary: name.into(), material: m });
    }
    if let Some(p) = next.problem() {
        return Err(p);
    }
    *d = next;
    c.provenance.touch();
    Ok(NodePath::new(&["regions", region, name]))
}

/// The volume of a sphere of diameter `d`, m³.
fn sphere(d: f64) -> f64 {
    std::f64::consts::PI * d * d * d / 6.0
}

/// Problems with the DEM settings of `setup` (the settings themselves are checked with the
/// particle model, rule `particles.settings`): DEM in a steady run, with droplets, with
/// erosion, wall materials of boundaries that are no walls, fill injectors without DEM or
/// with more particles than random insertion places.
pub fn issues(setup: &crate::setup::Setup) -> Vec<Issue> {
    use crate::particles::InjectorShape;
    let mut v = vec![];
    let mut dem_on = false;
    for c in setup.physics.iter() {
        let Some(m) = c.particles.as_ref() else {
            continue;
        };
        let Some(d) = m.dem.as_ref() else { continue };
        dem_on = true;
        let node = NodePath::new(&["physics", &c.name, "particles"]);
        let without = |f: &dyn Fn(&mut crate::particles::ParticleModel)| {
            let mut n = m.clone();
            f(&mut n);
            json!({"physics": c.name, "particles": n})
        };
        if c.time != crate::setup::Time::Transient {
            v.push(Issue::error(node.clone(), "DEM moves the particles in time, step by step with the flow: the physics must be transient").rule("dem.steady").fix(
                "Make the physics transient",
                "physics.set",
                json!({"name": c.name, "time": "transient"}),
            ));
        }
        if m.breakup.is_some() || m.evaporation.is_some() {
            v.push(Issue::error(node.clone(), "DEM particles are solid spheres: they neither break up nor evaporate").rule("dem.droplets").fix(
                "Switch breakup and evaporation off",
                "particles.set",
                without(&|n| {
                    n.breakup = None;
                    n.evaporation = None;
                }),
            ));
        }
        if m.erosion.is_some() {
            v.push(Issue::warning(node.clone(), "wall erosion is not worked out from DEM contacts yet: the walls do not erode in this run").rule("dem.erosion").fix(
                "Switch erosion off",
                "particles.set",
                without(&|n| n.erosion = None),
            ));
        }
        for r in setup.regions.iter().filter(|r| r.physics == c.name) {
            for w in &d.walls {
                let wall = r.boundaries.iter().find(|b| b.name == w.boundary).map(|b| matches!(b.kind, crate::setup::BoundaryKind::Wall { .. }));
                if wall != Some(true) {
                    let what = if wall.is_none() { "there is no such boundary" } else { "it is not a wall" };
                    v.push(
                        Issue::warning(node.clone(), format!("a DEM wall material is given for boundary {}, but {what}: it does nothing", w.boundary)).rule("boundary.dem").fix(
                            "Remove it",
                            "boundary.dem",
                            json!({"region": r.name, "name": w.boundary, "material": null}),
                        ),
                    );
                }
            }
        }
        for inj in setup.injectors.iter().filter(|i| i.liquid.is_some()) {
            let mut fixed = inj.clone();
            fixed.liquid = None;
            v.push(
                Issue::error(NodePath::new(&["injectors", &inj.name]), format!("injector \"{}\" releases droplets, but DEM particles are solid spheres", inj.name))
                    .rule("dem.liquid")
                    .fix("Make them solid particles", "injector.set", json!({"injector": fixed})),
            );
        }
    }
    for inj in setup.injectors.iter() {
        let InjectorShape::Fill { min, max, .. } = &inj.shape else {
            continue;
        };
        let node = NodePath::new(&["injectors", &inj.name]);
        if !dem_on {
            let mut i = Issue::error(node.clone(), format!("injector \"{}\" fills a box with a packed bed, which needs the DEM: without it the particles would overlap", inj.name))
                .rule("dem.fill_without_dem");
            if let Some(c) = setup.physics.iter().find(|c| c.particles.is_some()) {
                let mut m = c.particles.clone().unwrap_or_default();
                m.dem = Some(Dem::default());
                i = i.fix("Switch DEM on", "particles.set", json!({"physics": c.name, "particles": m}));
            }
            v.push(i);
            continue;
        }
        let volume = (0..3).map(|k| (max[k] - min[k]).max(0.0)).product::<f64>();
        let solids = f64::from(inj.parcels) * sphere(inj.diameter.mean());
        if volume > 0.0 && solids > INSERTION_LIMIT * volume {
            v.push(
                Issue::warning(
                    node,
                    format!(
                        "injector \"{}\" asks for {} particles, {:.0} % of its box's volume: random insertion fills a box up to about {:.0} %, so some will not fit; make the box larger (they settle into a denser bed) or ask for fewer",
                        inj.name,
                        inj.parcels,
                        100.0 * solids / volume,
                        100.0 * INSERTION_LIMIT
                    ),
                )
                .rule("dem.fill_dense"),
            );
        }
    }
    v
}

// ------------------------------------------------------------------ results

/// The force the particles put on one wall boundary.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct WallLoad {
    pub boundary: String,
    /// Mean force of the particles on the wall over the last time step, N.
    pub force: [f64; 3],
    /// Particles touching it at the end of the step.
    pub contacts: u64,
}

/// What the DEM gives back at one moment of a run.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct DemResults {
    /// The contact model, materials and coupling, in one line.
    pub method: String,
    /// Particles in the domain.
    pub particles: u64,
    /// Particle–particle contacts.
    pub contacts: u64,
    /// Particle–wall contacts.
    pub wall_contacts: u64,
    /// Coordination number: particle–particle contacts per particle, 2 C / N.
    pub coordination: f64,
    /// Kinetic energy of the particles, translation and rotation, J.
    pub kinetic_energy: f64,
    /// Of it, the rotation, J.
    pub rotational_energy: f64,
    /// The DEM time step, s.
    pub time_step: f64,
    /// The Rayleigh time of the smallest, softest particle, s.
    pub rayleigh_time: f64,
    /// DEM steps per time step of the flow.
    pub substeps: u64,
    /// Largest overlap of two particles (or a particle and a wall) in the last step, as a share
    /// of the smaller radius (a few % at most is usual; more means too soft particles or too
    /// long a time step).
    pub max_overlap: f64,
    /// Particles whose centre reached a wall since the start (a contact the time step missed).
    #[serde(default)]
    pub wall_passes: u64,
    /// Particles waiting at their injector for room to enter.
    #[serde(default)]
    pub waiting: u64,
    /// The smallest cell's size over the largest particle diameter (the volume fraction per
    /// cell is noisy below about 3; 0: not known).
    #[serde(default)]
    pub cell_diameters: f64,
    /// Forces on the walls the particles touch.
    #[serde(default)]
    pub walls: Vec<WallLoad>,
    /// The particles' volume fraction in the cells that hold particles (particle centroid
    /// method), for scenes.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub solids: Vec<crate::droplets::CellValue>,
}

impl DemResults {
    /// One line for a run note: "DEM: 520 particles, 1210 contacts (coordination number 4.65),
    /// 38 on walls, kinetic energy 1.2e-5 J; walls: Floor (0, 0, -5.10) N".
    pub fn summary(&self) -> String {
        let mut s = format!(
            "DEM: {} particles, {} contacts (coordination number {:.2}), {} on walls, kinetic energy {:.3e} J",
            self.particles, self.contacts, self.coordination, self.wall_contacts, self.kinetic_energy
        );
        let walls: Vec<String> = self
            .walls
            .iter()
            .filter(|w| w.force.iter().any(|f| *f != 0.0))
            .map(|w| format!("{} ({:.4}, {:.4}, {:.4}) N", w.boundary, w.force[0], w.force[1], w.force[2]))
            .collect();
        if !walls.is_empty() {
            s.push_str(&format!("; force on walls: {}", walls.join(", ")));
        }
        if self.waiting > 0 {
            s.push_str(&format!("; {} particles wait for room at their injector", self.waiting));
        }
        if self.wall_passes > 0 {
            s.push_str(&format!("; {} particles reached a wall with their centre (take a shorter DEM step)", self.wall_passes));
        }
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn presets_defaults_and_checks() {
        let d: Dem = serde_json::from_str("{}").unwrap();
        assert_eq!(d, Dem::default());
        assert!(d.problem().is_none() && d.voidage && !d.dry);
        assert_eq!(d.rayleigh_share(), 0.2);
        for (k, _, _) in MATERIALS {
            let m = DemMaterial::preset(k).unwrap();
            assert!(m.problem().is_none(), "{k}");
            assert_eq!(m.source().unwrap().0, k);
        }
        assert_eq!(d.particles.source().unwrap().0, "glass");
        let bad = DemMaterial { poisson: 0.5, ..DemMaterial::glass() };
        assert!(bad.problem().unwrap().contains("Poisson"));
        let bad = DemMaterial { restitution: 0.0, ..DemMaterial::glass() };
        assert!(bad.problem().unwrap().contains("restitution"));
        let mut d = Dem::default();
        d.walls.push(DemWall { boundary: "Floor".into(), material: DemMaterial::preset("aluminium").unwrap() });
        assert_eq!(d.wall_material("Floor").name, "Aluminium alloy");
        assert_eq!(d.wall_material("Side").name, "Steel");
        d.walls[0].material.young = -1.0;
        assert!(d.problem().unwrap().starts_with("boundary Floor"));
        // Rayleigh time of a 1 mm glass bead: π r √(ρ/G) / (0.1631 ν + 0.8766)
        let g = DemMaterial::glass().shear_modulus();
        let t = rayleigh_time(5e-4, 2500.0, g, 0.25);
        assert!((t - std::f64::consts::PI * 5e-4 * (2500.0 / g).sqrt() / (0.1631 * 0.25 + 0.8766)).abs() < 1e-18);
        assert!(t > 4e-7 && t < 6e-7, "{t}");
    }

    #[test]
    fn summary_line() {
        let r = DemResults {
            particles: 520,
            contacts: 1210,
            coordination: 4.654,
            wall_contacts: 38,
            kinetic_energy: 1.2e-5,
            walls: vec![WallLoad { boundary: "Floor".into(), force: [0.0, 0.0, -5.1], contacts: 30 }, WallLoad { boundary: "Lid".into(), ..Default::default() }],
            ..Default::default()
        };
        let s = r.summary();
        assert!(s.starts_with("DEM: 520 particles, 1210 contacts (coordination number 4.65), 38 on walls"), "{s}");
        assert!(s.contains("Floor (0.0000, 0.0000, -5.1000) N") && !s.contains("Lid"), "{s}");
    }
}
