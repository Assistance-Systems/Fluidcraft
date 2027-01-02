// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on fires ([`fluidcraft_case::fire`]): the mesh against the fire's characteristic
//! diameter D*, heat and an ideal-gas density, gravity, radiation for large fires, a transient
//! run for a fire that grows, openings at the surroundings' pressure, a domain that is higher than
//! the flames, and what a fire in still air has left of a wind tunnel. The lattice Boltzmann
//! method runs fires in time and without their radiation. The catalog entries are in `rules.rs`
//! (`bp.fire.*`).

use crate::{Facts, SolverKind};
use fluidcraft_case::setup::Domain;
use fluidcraft_case::species::DensityModel;
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The fires of the physics the flow is in, as the advisor sees them.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FireFacts {
    /// Physics name (tree node `physics/<name>/fires`).
    pub physics: String,
    pub fires: Vec<OneFire>,
    /// Heat is on.
    pub energy: bool,
    /// The density model as set.
    pub density: DensityModel,
    /// Gravity's magnitude, m/s² (None: gravity off).
    pub g: Option<f64>,
    /// The radiation model's id when radiation is on ("p1", "discrete_ordinates",
    /// "surface_to_surface").
    pub radiation: Option<String>,
    pub transient: bool,
    /// The region's openings (outlets): name and gauge pressure, Pa.
    pub openings: Vec<(String, f64)>,
    /// What the case still has of a wind tunnel when nothing blows through its domain. `None`:
    /// something does, or nothing is left of one.
    pub still: Option<StillAir>,
    /// The region whose domain ends among the flames of a fire, and a domain for it that has room for them.
    pub taller: Option<(String, Domain)>,
}

/// A domain that nothing blows through, and that is still set up for a wind.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct StillAir {
    pub region: String,
    /// The boundaries on the domain's sides that are walls without friction, as a tunnel's are.
    pub closed: Vec<String>,
    /// How many passes of the wind the run counts, and how long they take (s) at the case's speed.
    pub passes: Option<(f64, f64)>,
}

/// One fire.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct OneFire {
    pub name: String,
    /// The highest heat release rate, W.
    pub peak: f64,
    /// The heat release rate changes in time (a t-squared fire, a table).
    pub grows: bool,
    /// The characteristic fire diameter D* at the peak, m.
    pub d_star: f64,
    /// The mesh's cell size at the fire, m, when the mesh plan says (an automated mesh with a
    /// given base size, a lattice).
    pub cell: Option<f64>,
    /// How high its flames are, and how far over their foot the domain ends, m, for a fire in a domain around the parts.
    pub flames: Option<(f64, f64)>,
}

/// D*/δx from 4 to 16 resolves a fire plume: the range of the fire tests that NUREG-1824
/// (U.S. NRC and EPRI, *Verification and Validation of Selected Fire Models for Nuclear Power
/// Plant Applications*, NUREG-1824 / EPRI 1011999, 2007, vol. 7) validated against.
pub const RESOLUTION: (f64, f64) = (4.0, 16.0);

/// From this heat release rate on (W), a fire's radiation is a large heat flow of its own: a
/// third or so of a few hundred kilowatts.
pub const RADIATION_POWER: f64 = 200e3;

fn short(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.2e}")
    } else {
        format!("{}", (x * 100.0).round() / 100.0)
    }
}

/// Every fire finding.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(fs) = &f.fire else { return };
    if fs.fires.is_empty() {
        return;
    }
    let node = NodePath::new(&["physics", &fs.physics, "fires"]);
    let lattice = f.solver == SolverKind::Lbm;
    let pnode = NodePath::new(&["physics", &fs.physics]);
    if !fs.energy {
        v.push(Issue::warning(pnode.child("energy"), "the physics has fires but no heat: the fires' heat goes nowhere and the smoke does not rise").rule("bp.fire.heat").fix(
            "Switch heat on",
            "energy.set",
            json!({"physics": fs.physics, "energy": fluidcraft_case::setup::Energy::at(fluidcraft_case::fire::ROOM_TEMPERATURE)}),
        ));
    }
    if !matches!(fs.density, DensityModel::IdealGas { .. }) {
        v.push(
            Issue::warning(
                pnode.child("density"),
                format!(
                    "the density is {}: a fire heats the gas by hundreds of degrees, far beyond the 10 % density change the Boussinesq approximation covers",
                    fs.density.label().to_lowercase()
                ),
            )
            .rule("bp.fire.heat")
            .fix("Use an ideal-gas density", "density.set", json!({"physics": fs.physics, "density": DensityModel::ideal_gas()})),
        );
    }
    if fs.g.is_none_or(|g| g <= 0.0) {
        v.push(
            Issue::warning(pnode.clone(), "the physics has fires but gravity is off: hot smoke has no buoyancy, so it neither rises nor fills the room from the ceiling down")
                .rule("bp.fire.gravity")
                .fix("Switch gravity on", "physics.set", json!({"name": fs.physics, "gravity": fluidcraft_case::setup::STANDARD_GRAVITY})),
        );
    }
    let carried = matches!(fs.radiation.as_deref(), Some("p1") | Some("discrete_ordinates"));
    if let Some(big) = fs.fires.iter().filter(|x| x.peak >= RADIATION_POWER).max_by(|a, b| a.peak.total_cmp(&b.peak)) {
        // (radiation that is on, and that the lattice leaves out, has a finding of its own)
        if lattice && fs.radiation.is_none() {
            v.push(
                Issue::info(
                    pnode.child("energy"),
                    format!(
                        "fire \"{}\" peaks at {}: a third or so of that leaves it as radiation, and the lattice Boltzmann method does not follow it: walls and floor far from the flames get none of it, and the smoke does not cool by its own",
                        big.name,
                        fluidcraft_case::fire::power(big.peak)
                    ),
                )
                .rule("bp.fire.radiation")
                .fix(
                    "Use the finite-volume method, which has radiation",
                    "solver.set",
                    json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "k_omega_sst"}}),
                ),
            );
        } else if !carried && !lattice {
            let how = match fs.radiation.as_deref() {
                Some(_) => "surface-to-surface radiation has no gas to carry it",
                None => "radiation is off",
            };
            let on = fluidcraft_case::radiation::Radiation::new(fluidcraft_case::radiation::RadiationModel::DiscreteOrdinates);
            v.push(
                Issue::warning(
                    pnode.child("energy"),
                    format!(
                        "fire \"{}\" peaks at {}: its radiation (a third or so of that) heats walls and floor far from the flames and cools the smoke, but {how}, so the run leaves it out",
                        big.name,
                        fluidcraft_case::fire::power(big.peak)
                    ),
                )
                .rule("bp.fire.radiation")
                .fix("Switch radiation on (discrete ordinates)", "radiation.set", json!({"physics": fs.physics, "radiation": on})),
            );
        }
    }
    for x in &fs.fires {
        let fnode = node.child(&x.name);
        if let Some(dx) = x.cell.filter(|h| *h > 0.0) {
            let n = x.d_star / dx;
            if n < RESOLUTION.0 {
                v.push(
                    Issue::warning(
                        fnode.clone(),
                        format!(
                            "fire \"{}\": D* is {} and the cells there {}, so D*/δx is {}: the plume is under-resolved below {}; give the fire {} cells of {} or less",
                            x.name,
                            written(x.d_star, "m", short),
                            written(dx, "m", short),
                            short(n),
                            RESOLUTION.0,
                            if lattice { "a lattice with" } else { "a refinement zone with" },
                            written(x.d_star / RESOLUTION.0, "m", short)
                        ),
                    )
                    .rule("bp.fire.resolution"),
                );
            } else if n > RESOLUTION.1 {
                v.push(
                    Issue::info(
                        fnode.clone(),
                        format!(
                            "fire \"{}\": D*/δx is {} (D* {}, cells {}), finer than the 4 to 16 the fire models were validated over: fine, but cells up to {} would do for the plume",
                            x.name,
                            short(n),
                            written(x.d_star, "m", short),
                            written(dx, "m", short),
                            written(x.d_star / RESOLUTION.1, "m", short)
                        ),
                    )
                    .rule("bp.fire.resolution"),
                );
            }
        }
        if let Some((high, room)) = x.flames.filter(|(high, room)| *high > 1.02 * room) {
            let i = Issue::warning(
                fnode.clone(),
                format!(
                    "fire \"{}\": its flames are {} high, and the domain ends {} over their foot, so all of its heat goes into the gas below that, which gets too hot",
                    x.name,
                    written(high, "m", short),
                    written(room.max(0.0), "m", short)
                ),
            )
            .rule("bp.fire.room");
            v.push(match &fs.taller {
                Some((region, domain)) => i.fix("Make the domain higher", "region.set", json!({"name": region, "domain": domain})),
                None => i,
            });
        }
        if x.grows && !fs.transient {
            v.push(
                Issue::warning(fnode, format!("fire \"{}\" grows in time, but the run is steady: it burns at its peak all the time, and the smoke filling cannot show", x.name))
                    .rule("bp.fire.transient")
                    .fix("Make the run transient", "physics.set", json!({"name": fs.physics, "time": "transient"})),
            );
        }
    }
    // (a tunnel of the lattice has sides of its own)
    for (name, p) in fs.openings.iter().filter(|_| !lattice) {
        if p.abs() > 1e-9 {
            v.push(
                Issue::warning(
                    NodePath::new(&["physics", &fs.physics, "fires"]),
                    format!(
                        "opening \"{name}\" is held at {} against the surroundings: openings to still air outside are at the surroundings' pressure (0); a pressure difference blows through them and moves the smoke layer",
                        written(*p, "Pa", short)
                    ),
                )
                .rule("bp.fire.opening_pressure"),
            );
        }
    }
    if let Some(air) = &fs.still {
        let node = NodePath::new(&["regions", &air.region]);
        let found = if !air.closed.is_empty() {
            let (names, are) = (air.closed.join(", "), if air.closed.len() == 1 { "is a wall" } else { "are walls" });
            Some(Issue::warning(node, format!("nothing blows through the domain, and {names} {are} without friction: the smoke cannot leave there, and the fire draws in no fresh air")))
        } else {
            air.passes.map(|(n, t)| Issue::info(node, format!("the run ends after {} flow-throughs, {} s, but there is no wind to count them by: give it a time in seconds", short(n), short(t))))
        };
        v.extend(found.map(|i| i.rule("bp.fire.still_air").fix("Let the air stand still, with open sides", "case.still_air", json!({"region": air.region}))));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::advise;

    fn room(peak: f64, grows: bool, cell: Option<f64>) -> Facts {
        Facts {
            solver: SolverKind::Fv,
            fire: Some(FireFacts {
                physics: "Air".into(),
                fires: vec![OneFire { name: "Sofa".into(), peak, grows, d_star: fluidcraft_case::fire::characteristic_diameter_in_air(peak), cell, flames: None }],
                energy: true,
                density: DensityModel::ideal_gas(),
                g: Some(9.81),
                radiation: Some("discrete_ordinates".into()),
                transient: true,
                openings: vec![("Door".into(), 0.0)],
                still: None,
                taller: None,
            }),
            ..Default::default()
        }
    }

    fn fire_rules(f: &Facts) -> Vec<String> {
        advise(f).into_iter().map(|i| i.rule).filter(|r| r.starts_with("bp.fire.")).collect()
    }

    #[test]
    fn a_well_set_fire_raises_nothing_and_every_rule_is_catalogued() {
        // 1 MW: D* = 0.96 m, cells of 0.1 m (D*/δx ≈ 9.6)
        let f = room(1e6, true, Some(0.1));
        assert!(fire_rules(&f).is_empty(), "{:?}", fire_rules(&f));
        let mut bad = room(1e6, true, Some(0.5));
        let b = bad.fire.as_mut().unwrap();
        b.energy = false;
        b.density = DensityModel::Boussinesq;
        b.g = None;
        b.radiation = None;
        b.transient = false;
        b.openings[0].1 = 50.0;
        let r = fire_rules(&bad);
        for id in ["bp.fire.heat", "bp.fire.gravity", "bp.fire.radiation", "bp.fire.resolution", "bp.fire.transient", "bp.fire.opening_pressure"] {
            assert!(r.iter().any(|x| x == id), "{id} missing from {r:?}");
        }
        for i in advise(&bad) {
            assert!(crate::rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
        }
    }

    /// The lattice runs a fire in time as it is set, with heat, an ideal gas and gravity, and says that it leaves the radiation out.
    #[test]
    fn the_lattice_runs_a_fire_without_its_radiation() {
        let mut f = room(1e6, true, Some(0.1));
        f.solver = SolverKind::Lbm;
        let fire = f.fire.as_mut().unwrap();
        (fire.radiation, fire.openings[0].1) = (None, 50.0);
        let found: Vec<Issue> = advise(&f).into_iter().filter(|i| i.rule.starts_with("bp.fire.")).collect();
        assert_eq!(found.iter().map(|i| i.rule.as_str()).collect::<Vec<_>>(), ["bp.fire.radiation"]);
        assert!(found[0].severity == fluidcraft_case::Severity::Info && found[0].message.contains("1 MW"), "{}", found[0].message);
        let fire = f.fire.as_mut().unwrap();
        (fire.energy, fire.density, fire.g, fire.fires[0].cell) = (false, DensityModel::Boussinesq, None, Some(0.5));
        let wrong = fire_rules(&f);
        assert!(["bp.fire.heat", "bp.fire.gravity", "bp.fire.resolution"].iter().all(|id| wrong.iter().any(|r| r == id)), "{wrong:?}");
        // one that is no large heat flow
        assert!(fire_rules(&Facts { solver: SolverKind::Lbm, ..room(1e5, false, Some(0.05)) }).is_empty());
    }

    /// Without a wind the sides of a wind tunnel shut the smoke in, and passes of the wind tell nothing of how long to run. One
    /// command puts both right.
    #[test]
    fn a_fire_in_still_air_wants_open_sides_and_a_time() {
        for solver in [SolverKind::Lbm, SolverKind::Fv] {
            let mut f = Facts { solver, ..room(1e5, false, Some(0.05)) };
            let mut says = |still: StillAir| {
                f.fire.as_mut().unwrap().still = Some(still);
                let found: Vec<Issue> = advise(&f).into_iter().filter(|i| i.rule == "bp.fire.still_air").collect();
                assert_eq!(found.len(), 1, "{found:?}");
                assert_eq!(found[0].fix.as_ref().map(|x| (x.command.as_str(), x.params["region"].as_str())), Some(("case.still_air", Some("Tunnel"))));
                (found[0].severity, found[0].message.clone())
            };
            let air = StillAir { region: "Tunnel".into(), closed: vec!["Tunnel sides".into()], passes: Some((2.0, 3.6)) };
            let (severity, message) = says(air.clone());
            assert!(severity == fluidcraft_case::Severity::Warning && message.contains("Tunnel sides is a wall"), "{message}");
            let (severity, message) = says(StillAir { closed: vec![], ..air });
            assert!(severity == fluidcraft_case::Severity::Info && message.contains("2 flow-throughs, 3.6 s"), "{message}");
        }
    }

    /// Flames that reach out of the domain give their heat to the gas in it all the same. A domain that has room for them is the way out.
    #[test]
    fn flames_want_a_domain_that_is_higher_than_they_are() {
        let mut f = room(1e6, false, Some(0.1));
        let mut says = |flames: (f64, f64), taller: Option<(String, Domain)>| {
            let fire = f.fire.as_mut().unwrap();
            (fire.fires[0].flames, fire.taller) = (Some(flames), taller);
            advise(&f).into_iter().filter(|i| i.rule == "bp.fire.room").collect::<Vec<Issue>>()
        };
        assert!(says((2.6, 6.5), None).is_empty() && says((2.6, 2.6), None).is_empty());
        let higher = Domain { z_max: 6.5, ..Domain::part_lengths([2.0; 6]) };
        let found = says((2.6, 1.5), Some(("Tunnel".into(), higher)));
        assert!(found.len() == 1 && found[0].severity == fluidcraft_case::Severity::Warning, "{found:?}");
        assert!(found[0].message.contains("2.6 m high") && found[0].message.contains("ends 1.5 m over"), "{}", found[0].message);
        let fix = found[0].fix.as_ref().unwrap();
        assert_eq!((fix.command.as_str(), fix.params["name"].as_str(), fix.params["domain"]["z_max"].as_f64()), ("region.set", Some("Tunnel"), Some(6.5)));
        assert!(says((2.6, 1.5), None)[0].fix.is_none());
    }

    #[test]
    fn resolution_follows_d_star_over_the_cell_size() {
        // 100 kW in air: D* = 0.382 m; 4 to 16 cells across D* means cells of 2.4 to 9.5 cm
        let d = fluidcraft_case::fire::characteristic_diameter_in_air(1e5);
        assert!((d - 0.3817).abs() < 1e-3, "{d}");
        let coarse = advise(&room(1e5, false, Some(0.15)));
        let i = coarse.iter().find(|i| i.rule == "bp.fire.resolution").unwrap();
        assert!(i.severity == fluidcraft_case::Severity::Warning && i.message.contains("D*/δx is 2.54"), "{}", i.message);
        assert!(fire_rules(&room(1e5, false, Some(0.05))).is_empty());
        let fine = advise(&room(1e5, false, Some(0.02)));
        assert!(fine.iter().any(|i| i.rule == "bp.fire.resolution" && i.severity == fluidcraft_case::Severity::Info));
        // without a known cell size the run's notes give D*/δx instead
        assert!(fire_rules(&room(1e5, false, None)).is_empty());
    }

    #[test]
    fn radiation_only_for_large_fires_without_a_gas_model() {
        let mut small = room(1e5, false, None);
        small.fire.as_mut().unwrap().radiation = None;
        assert!(fire_rules(&small).is_empty());
        let mut s2s = room(5e5, false, None);
        s2s.fire.as_mut().unwrap().radiation = Some("surface_to_surface".into());
        let i = advise(&s2s).into_iter().find(|i| i.rule == "bp.fire.radiation").unwrap();
        assert!(i.message.contains("500 kW") && i.message.contains("surface-to-surface"), "{}", i.message);
        assert!(i.fix.is_some());
    }
}
