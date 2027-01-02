// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules for the discrete element method of the particle model (`bp.dem.*`): the DEM step
//! against the Rayleigh time, the cost of stiff particles, rolling resistance for beds and
//! heaps, the coupling and drag of a packed bed in a flow, and, from the latest run, overlaps,
//! spheres that reached a wall and cells against the particle size.

use crate::Facts;
use fluidcraft_case::dem::Dem;
use fluidcraft_case::particles::ParticleModel;
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// Largest DEM step, as a share of the Rayleigh time, before contacts are poorly resolved.
pub const MAX_RAYLEIGH_SHARE: f64 = 0.5;
/// DEM steps per flow step beyond which stiff particles make a run slow.
pub const MANY_SUBSTEPS: f64 = 1e4;
/// Largest overlap, as a share of the radius, for Hertz's small-contact theory to hold.
pub const MAX_OVERLAP: f64 = 0.05;
/// Cells narrower than this many particle diameters make the volume fraction per cell noisy.
pub const CELL_DIAMETERS: f64 = 3.0;
/// The Young's modulus the fix for stiff particles softens them to, Pa.
pub const SOFTENED: f64 = 5e7;

/// The DEM of the physics with the particle model.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DemFacts {
    /// Physics name (tree node `physics/<name>/particles`).
    pub physics: String,
    /// The particle model as set (for fixes); its `dem` is on.
    pub model: ParticleModel,
    /// The flow's time step (transient), s.
    pub time_step: Option<f64>,
    /// The Rayleigh time of the smallest, softest particles, s (0: no injectors).
    pub rayleigh_time: f64,
    /// The DEM step the run will take, s (the one set, or the share of the Rayleigh time).
    pub dem_step: f64,
    /// Injectors whose particles roll without resistance.
    #[serde(default)]
    pub rolling_free: Vec<String>,
    /// Injectors with a contact material of their own (a fix to the model's does not reach
    /// them).
    #[serde(default)]
    pub own_materials: Vec<String>,
    /// Injectors that fill a box with a packed bed.
    #[serde(default)]
    pub fills: Vec<String>,
    /// What the latest run of this setup gave.
    #[serde(default)]
    pub run: Option<DemRunFacts>,
}

/// What the latest run's DEM gave.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DemRunFacts {
    /// Largest overlap in its last time step, as a share of the smaller radius.
    pub max_overlap: f64,
    /// Spheres whose centre reached a wall.
    pub wall_passes: u64,
    /// The smallest cell's size over the largest particle diameter (0: not known).
    pub cell_diameters: f64,
}

fn sci(x: f64) -> String {
    let e = x.abs().log10().floor();
    if (-2.0..4.0).contains(&e) {
        format!("{x:.3}")
    } else {
        format!("{x:.1e}")
    }
}

fn names(v: &[String]) -> String {
    v.iter().map(|n| format!("\"{n}\"")).collect::<Vec<_>>().join(", ")
}

/// The rules on the DEM.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(d) = &f.dem else { return };
    let Some(dem) = d.model.dem.as_ref() else { return };
    let node = NodePath::new(&["physics", &d.physics, "particles"]);
    let set = |change: &dyn Fn(&mut Dem)| {
        let mut m = d.model.clone();
        if let Some(x) = m.dem.as_mut() {
            change(x);
        }
        json!({"physics": d.physics, "particles": m})
    };
    if dem.time_step > 0.0 && d.rayleigh_time > 0.0 && dem.time_step > MAX_RAYLEIGH_SHARE * d.rayleigh_time {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "the DEM step ({} s) is {:.0} % of the Rayleigh time of the smallest, softest particles ({} s): a contact then lasts only a few steps and the integration can blow up; let FluidCraft take a fifth of the Rayleigh time",
                    sci(dem.time_step),
                    100.0 * dem.time_step / d.rayleigh_time,
                    sci(d.rayleigh_time)
                ),
            )
            .rule("bp.dem.time_step")
            .fix("Take the DEM step automatically", "particles.set", set(&|x| x.time_step = 0.0)),
        );
    }
    if let Some(dt) = d.time_step.filter(|dt| *dt > 0.0 && d.dem_step > 0.0) {
        let n = dt / d.dem_step;
        if n > MANY_SUBSTEPS {
            let mut i = Issue::warning(
                node.clone(),
                format!(
                    "each time step of the flow ({} s) takes about {} DEM steps of {} s: the particles are stiff (Young's modulus {}), and the DEM step shrinks with their stiffness; softer particles take longer steps (the step grows as 1/√E)",
                    sci(dt),
                    sci(n.round()),
                    sci(d.dem_step),
                    written(dem.particles.young, "Pa", sci)
                ),
            )
            .rule("bp.dem.substeps");
            if dem.particles.young > SOFTENED {
                i = i.fix(
                    format!("Soften the particles to {}", written(SOFTENED, "Pa", sci)),
                    "particles.set",
                    set(&|x| {
                        x.particles.young = SOFTENED;
                        x.particles.name = format!("{} (softened)", x.particles.name);
                    }),
                );
            }
            v.push(i);
        }
    }
    if !d.rolling_free.is_empty() && (dem.dry || !d.fills.is_empty()) {
        let mut i = Issue::info(
            node.clone(),
            format!(
                "the particles of {} roll without resistance: real grains resist rolling (their shape and roughness), and a bed or heap of perfectly round spheres flows too easily and slumps to too low an angle of repose; give them some rolling friction (0.01 to start, then calibrate)",
                names(&d.rolling_free)
            ),
        )
        .rule("bp.dem.rolling");
        if dem.particles.rolling <= 0.0 && !d.rolling_free.iter().any(|n| d.own_materials.contains(n)) {
            i = i.fix("Give the particles rolling friction 0.01", "particles.set", set(&|x| x.particles.rolling = 0.01));
        }
        v.push(i);
    }
    if !dem.dry && !d.fills.is_empty() {
        if d.model.coupling == fluidcraft_case::particles::Coupling::OneWay {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "a packed bed ({}) in a flow with one-way coupling: the bed does not hold the flow back, so the flow passes through it as if it were not there and the pressure drop across it is missing; couple both ways",
                        names(&d.fills)
                    ),
                )
                .rule("bp.dem.coupling")
                .fix("Couple both ways", "particles.set", {
                    let mut m = d.model.clone();
                    m.coupling = fluidcraft_case::particles::Coupling::TwoWay;
                    json!({"physics": d.physics, "particles": m})
                }),
            );
        }
        if !dem.voidage {
            v.push(
                Issue::warning(
                    node.clone(),
                    "a packed bed in a flow without the voidage correction of drag: in a bed the particles shield each other and the drag on each grows many times over (Di Felice); switch the correction on",
                )
                .rule("bp.dem.voidage")
                .fix("Correct the drag for the voidage", "particles.set", set(&|x| x.voidage = true)),
            );
        }
    }
    let Some(r) = &d.run else { return };
    if r.max_overlap > MAX_OVERLAP {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "in the last run particles overlapped by up to {:.0} % of their radius: Hertz's contact law holds for small overlaps (a few %); the particles are too soft for their speeds, or the DEM step too long",
                    100.0 * r.max_overlap
                ),
            )
            .rule("bp.dem.overlap"),
        );
    }
    if r.wall_passes > 0 {
        let mut i = Issue::warning(
            node.clone(),
            format!(
                "in the last run {} particles reached a wall with their centre: the DEM step missed contacts (too long a step, or too fast or too soft particles); take a shorter DEM step",
                r.wall_passes
            ),
        )
        .rule("bp.dem.wall_passes");
        if dem.time_step > 0.0 {
            i = i.fix("Take the DEM step automatically", "particles.set", set(&|x| x.time_step = 0.0));
        } else {
            let share = (0.5 * dem.rayleigh_share()).max(0.02);
            i = i.fix(format!("Take {share} of the Rayleigh time"), "particles.set", set(&|x| x.rayleigh_fraction = share));
        }
        v.push(i);
    }
    if !dem.dry && r.cell_diameters > 0.0 && r.cell_diameters < CELL_DIAMETERS {
        v.push(
            Issue::info(
                node,
                format!(
                    "the smallest cells are only {:.1} particle diameters wide: the drag of the DEM takes the volume fraction of each cell from the particle centres in it, which is noisy in cells only a few particles wide; cells of {CELL_DIAMETERS:.0} or more diameters suit this kind of coupling",
                    r.cell_diameters
                ),
            )
            .rule("bp.dem.cell_size"),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::particles::Coupling;

    fn facts(d: DemFacts) -> Facts {
        Facts { dem: Some(d), ..Default::default() }
    }

    fn ids(f: &Facts) -> Vec<String> {
        let mut v = vec![];
        rules(f, &mut v);
        for i in &v {
            assert!(crate::RULES.iter().any(|r| r.id == i.rule), "{} is not in the catalog", i.rule);
        }
        v.iter().map(|i| i.rule.clone()).collect()
    }

    fn base() -> DemFacts {
        DemFacts {
            physics: "Air".into(),
            model: ParticleModel { dem: Some(Dem::default()), ..Default::default() },
            time_step: Some(1e-3),
            rayleigh_time: 1e-5,
            dem_step: 2e-6,
            ..Default::default()
        }
    }

    #[test]
    fn a_plain_dem_case_is_fine() {
        assert!(ids(&facts(base())).is_empty());
        // without the DEM nothing applies
        let mut off = base();
        off.model.dem = None;
        off.time_step = Some(10.0);
        assert!(ids(&facts(off)).is_empty());
    }

    #[test]
    fn time_steps() {
        let mut f = base();
        f.model.dem.as_mut().unwrap().time_step = 8e-6;
        f.dem_step = 8e-6;
        assert_eq!(ids(&facts(f.clone())), ["bp.dem.time_step"]);
        let mut v = vec![];
        rules(&facts(f), &mut v);
        assert_eq!(v[0].fix.as_ref().unwrap().params["particles"]["dem"].get("time_step"), None, "automatic again");
        // a millisecond flow step of 1e-8 s DEM steps: 1e5 of them, soften
        let f = DemFacts { dem_step: 1e-8, ..base() };
        assert_eq!(ids(&facts(f.clone())), ["bp.dem.substeps"]);
        let mut v = vec![];
        rules(&facts(f), &mut v);
        assert_eq!(v[0].fix.as_ref().unwrap().params["particles"]["dem"]["particles"]["young"], SOFTENED);
    }

    #[test]
    fn packed_beds() {
        let mut f = base();
        f.fills = vec!["Bed".into()];
        f.rolling_free = vec!["Bed".into()];
        f.model.dem.as_mut().unwrap().voidage = false;
        f.model.dem.as_mut().unwrap().particles.rolling = 0.0;
        assert_eq!(ids(&facts(f.clone())), ["bp.dem.rolling", "bp.dem.coupling", "bp.dem.voidage"]);
        let fixes = |f: &DemFacts| {
            let mut v = vec![];
            rules(&facts(f.clone()), &mut v);
            v[0].fix.as_ref().map(|x| x.params["particles"]["dem"]["particles"]["rolling"].clone())
        };
        assert_eq!(fixes(&f), Some(json!(0.01)));
        // an injector with its own material is not reached by a fix to the model's
        let mut own = f.clone();
        own.own_materials = vec!["Bed".into()];
        assert_eq!(fixes(&own), None);
        f.model.coupling = Coupling::TwoWay;
        f.model.dem.as_mut().unwrap().voidage = true;
        f.rolling_free.clear();
        assert!(ids(&facts(f.clone())).is_empty());
        // dry: the flow does not touch the bed
        f.model.coupling = Coupling::OneWay;
        f.model.dem.as_mut().unwrap().dry = true;
        assert!(ids(&facts(f)).is_empty());
    }

    /// With the DEM the particles collide and each parcel is one particle; dry, the flow does
    /// not touch them: the parcel tracking's rules on dense flow, parcel counts and drag stay
    /// quiet.
    #[test]
    fn parcel_rules_stand_aside() {
        let p = |dem: Option<Dem>| crate::ParticleFacts {
            physics: "Air".into(),
            model: ParticleModel { dem, drag: fluidcraft_case::particles::DragLaw::Stokes, ..Default::default() },
            turbulent: false,
            injectors: vec![crate::InjectorFacts { name: "Bed".into(), parcels: 10, relaxation_time: 1e-3, reynolds: 50.0 }],
            volume_fraction: Some(0.01),
            time_step: Some(1e-3),
        };
        let all = |f: &Facts| crate::advise(f).into_iter().map(|i| i.rule).filter(|r| r.starts_with("bp.particles.")).collect::<Vec<_>>();
        let parcels = Facts { particles: Some(p(None)), ..Default::default() };
        assert_eq!(all(&parcels), ["bp.particles.volume_fraction", "bp.particles.few_parcels", "bp.particles.stokes_drag"]);
        // with the DEM a loading of 1 % asks for two-way coupling, not for collisions
        let dem = Facts { particles: Some(p(Some(Dem::default()))), ..Default::default() };
        assert_eq!(all(&dem), ["bp.particles.volume_fraction", "bp.particles.stokes_drag"]);
        let i = crate::advise(&dem).into_iter().find(|i| i.rule == "bp.particles.volume_fraction").unwrap();
        assert!(i.message.contains("one-way coupling") && i.fix.is_some(), "{}", i.message);
        let dry = Facts { particles: Some(p(Some(Dem { dry: true, ..Dem::default() }))), ..Default::default() };
        assert!(all(&dry).is_empty());
    }

    #[test]
    fn run_rules() {
        let run = DemRunFacts { max_overlap: 0.12, wall_passes: 3, cell_diameters: 1.5 };
        let f = DemFacts { run: Some(run), ..base() };
        assert_eq!(ids(&facts(f.clone())), ["bp.dem.overlap", "bp.dem.wall_passes", "bp.dem.cell_size"]);
        let mut v = vec![];
        rules(&facts(f), &mut v);
        assert_eq!(v[1].fix.as_ref().unwrap().params["particles"]["dem"]["rayleigh_fraction"], 0.1);
        let good = DemRunFacts { max_overlap: 0.01, wall_passes: 0, cell_diameters: 4.0 };
        assert!(ids(&facts(DemFacts { run: Some(good), ..base() })).is_empty());
    }
}
