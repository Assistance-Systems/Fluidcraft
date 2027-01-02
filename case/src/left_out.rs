// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the solver of a run does not do with the case it is given: settings that stop the run at its start, and
//! settings it leaves out and goes on without.
//!
//! A case holds the same settings whichever solver runs it, and each solver reads its own part of them. [`issues`]
//! says the rest before the run: an error (a rule that ends in `_not_run`) where the solver refuses the case, a warning
//! (`_left_out`) where the answer would not be that of the case as it stands, and a note where the setting changes
//! nothing. What a setting needs whichever solver runs it (a wind profile is on an inlet, surface tension lies between
//! two fluids) is checked with the setting, and a model that has checks of its own for the solvers (`eulerian.*`,
//! `particles.*`, `fsi.*`, the advisor's `bp.*.ignored_by_lbm`) keeps them.
//!
//! `api/tests/settings_left_out.rs` makes every setting in a run of every solver, and wants each one that stops the run
//! or changes nothing to be told here, or to be on its list of what is harmless, with the reason.

use crate::issue::{Issue, NodePath};
use crate::scale_resolving::Statistics;
use crate::setup::{
    inward_normal, unit, Body, BodyMotion, Boundary, BoundaryKind, BoundaryType, Continuum, DensityModel, Energy, EquationOfState, FlowStart, Initial, Phases, Region, Setup, ThermalBc, Time, Turbulence, WallTreatment,
};
use crate::units::In;
use crate::zones::ZoneModel;
use serde_json::{json, Value};

/// The solver a run goes to, which follows from the solver of the case and the physics of its first region.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Runner {
    /// The lattice Boltzmann solver.
    Lattice,
    /// The pressure-based finite-volume solver with one fluid whose density does not follow the pressure.
    OneFluid,
    /// The pressure-based finite-volume solver with an ideal gas.
    Gas,
    /// The free-surface solver.
    FreeSurface,
    /// The solver of the Eulerian multiphase model.
    TwoFluid,
    /// The density-based solver.
    DensityBased,
}

impl Runner {
    /// Its name inside a sentence.
    pub fn name(self) -> &'static str {
        match self {
            Runner::Lattice => "the lattice Boltzmann solver",
            Runner::OneFluid => "the pressure-based solver",
            Runner::Gas => "the pressure-based solver with an ideal gas",
            Runner::FreeSurface => "the free-surface solver",
            Runner::TwoFluid => "the two-fluid (Eulerian) solver",
            Runner::DensityBased => "the density-based solver",
        }
    }
}

/// The settings of region `r` and its physics that `runner` refuses or leaves out.
pub fn issues(setup: &Setup, r: &Region, runner: Runner) -> Vec<Issue> {
    let Some(c) = setup.physics.by_name(&r.physics) else { return vec![] };
    let run = Run { setup, r, c, runner };
    let mut v = vec![];
    for b in r.boundaries.iter() {
        v.extend(run.boundary_type(b));
        v.extend(run.wall_motion(b));
        run.inlet(b, &mut v);
        run.outlet(b, &mut v);
        run.wall_heat(b, &mut v);
    }
    match runner {
        // what has a check of its own is said there
        Runner::Gas => v.extend(gas_refusals(setup, c, r).into_iter().filter(|i| i.rule == GAS_NOT_RUN)),
        Runner::TwoFluid => run.two_fluid_refusals(&mut v),
        Runner::FreeSurface => run.unjoined(&mut v),
        Runner::DensityBased => v.extend(run.nowhere_to_start_from()),
        _ => {}
    }
    v.extend(run.flow_not_run());
    run.bodies(&mut v);
    run.physics(&mut v);
    run.time(&mut v);
    v
}

/// The rule of what an ideal gas on the pressure-based solver does not run with ([`gas_refusals`]).
const GAS_NOT_RUN: &str = "physics.ideal_gas_not_run";

/// What the pressure-based solver does not run together with the ideal gas of physics `c` in region `r` yet, each as an
/// error with a change that takes it away. The solver stops at the first of them; those another check of the case has
/// carry the rule of that check.
pub fn gas_refusals(setup: &Setup, c: &Continuum, r: &Region) -> Vec<Issue> {
    let node = NodePath::new(&["physics", &c.name]);
    let region = NodePath::new(&["regions", &r.name]);
    let refused = |at: &NodePath, what: &str| {
        Issue::error(at.clone(), format!("physics {} is an ideal gas, and the pressure-based solver does not run it together with {what} yet", c.name))
            .rule(GAS_NOT_RUN)
            // (every one of them can be answered by making the flow incompressible)
            .fix("Set the density constant", "physics.set", json!({"name": c.name, "equation_of_state": EquationOfState::ConstantDensity}))
            .hint("Or set the density constant (physics.set with equation_of_state constant_density): the flow is then incompressible.")
    };
    let delete = |kind: &str, name: &str, region: Option<&str>| json!({"kind": kind, "name": name, "region": region});
    let of_physics = |field: &str| {
        let mut p = json!({"physics": c.name});
        p[field] = Value::Null;
        p
    };
    let mut v = vec![];
    if !matches!(c.density, DensityModel::Constant) {
        v.push(
            Issue::error(node.clone(), format!("physics {} is an ideal gas and has a density model of its own besides it", c.name))
                .rule("density.two_models")
                .fix("Keep the ideal gas", "density.set", json!({"physics": c.name, "density": DensityModel::Constant}))
                .hint("The density of an ideal gas follows its temperature and pressure by itself."),
        );
    }
    if c.gravity.is_some() {
        v.push(
            refused(&node, "gravity")
                .fix("Switch gravity off", "physics.set", json!({"name": c.name, "gravity_off": true}))
                .hint("A gas at these speeds does not feel its own weight. For hot air that rises, set the density constant and the density model to an ideal gas (low Mach number)."),
        );
    }
    let energy = node.child("energy");
    if let Some(e) = c.energy.as_ref().filter(|e| e.radiation.is_some()) {
        let mut plain = e.clone();
        plain.radiation = None;
        v.push(refused(&energy, "thermal radiation").fix("Switch radiation off", "energy.set", json!({"physics": c.name, "energy": plain})));
    }
    for s in &c.scalars {
        v.push(refused(&energy, &format!("the passive scalar {}", s.name)).fix(format!("Remove {}", s.name), "scalar.remove", json!({"physics": c.name, "name": s.name})));
    }
    // the turbulence models the gas has been validated with; the solver says itself that it does not run inviscid flow
    if !matches!(c.turbulence, Turbulence::Laminar | Turbulence::KOmegaSst | Turbulence::Inviscid) {
        v.push(
            refused(&node, &format!("the turbulence model {}", c.turbulence.label()))
                .fix("Use k-ω SST", "physics.set", json!({"name": c.name, "turbulence": Turbulence::KOmegaSst.id()}))
                .hint("Or laminar flow. The other models run with constant density."),
        );
    }
    let off = json!({"physics": c.name, "on": false});
    if c.curvature_correction.is_some() {
        v.push(refused(&node, "the curvature correction of the turbulence model").fix("Switch the curvature correction off", "curvature_correction.set", off.clone()));
    }
    if c.qcr.is_some() {
        v.push(refused(&node, "the QCR option of the turbulence model").fix("Switch QCR off", "qcr.set", off.clone()));
    }
    if c.kato_launder {
        v.push(refused(&node, "the Kato–Launder option of the turbulence model").fix("Switch Kato–Launder off", "kato_launder.set", off));
    }
    if c.species.is_some() {
        v.push(refused(&node.child("species"), "gas mixtures").fix("Remove the gases", "species.set", of_physics("species")));
    }
    if c.film.is_some() {
        v.push(refused(&node.child("film"), "a liquid film").fix("Switch the film off", "film.set", of_physics("film")));
    }
    if c.particles.is_some() {
        v.push(refused(&node.child("particles"), "Lagrangian particles").fix("Switch the particles off", "particles.set", of_physics("particles")));
    }
    if c.solar.is_some() {
        v.push(refused(&node.child("solar"), "a solar load").fix("Switch the solar load off", "solar.set", of_physics("solar")));
    }
    if c.ventilation.is_some() {
        v.push(refused(&node.child("ventilation"), "ventilation and comfort results").fix("Switch them off", "ventilation.set", of_physics("ventilation")));
    }
    if c.broadband_noise.is_some() {
        v.push(refused(&node, "broadband noise sources").fix("Switch them off", "broadband_noise.set", of_physics("broadband_noise")));
    }
    for (on, what, rule) in [
        (!c.fires.is_empty(), "fires", "fire.compressible"),
        (c.mixture.is_some(), "the mixture model", "mixture.compressible"),
        (c.eulerian.is_some(), "Eulerian multiphase flow", "eulerian.compressible"),
        (c.evaporation.is_some(), "evaporation", "lee.one_fluid"),
        (c.cavitation.is_some(), "cavitation", "cavitation.one_fluid"),
        (c.multiphase.is_some(), "multiphase flow", "multiphase.free_surface"),
        (c.surface_tension.is_some(), "surface tension", "surface_tension.one_fluid"),
        (c.waves.is_some(), "waves", "waves.no_free_surface"),
    ] {
        if on {
            v.push(refused(&node, what).rule(rule));
        }
    }
    if let Phases::Single { material } = &c.phases {
        if setup.material(material).is_some_and(|m| m.non_newtonian.is_some()) {
            v.push(refused(&node, &format!("the non-Newtonian fluid {material}")).rule("physics.non_newtonian_compressible"));
        }
    }
    for s in setup.solids.iter() {
        v.push(refused(&NodePath::from("solids"), &format!("the conducting solid {}", s.name)).fix(format!("Delete {}", s.name), "setup.delete", delete("solid", &s.name, None)));
    }
    for z in r.zones.iter() {
        let what = format!("the physics zone {} ({})", z.name, z.model.label().to_lowercase());
        v.push(refused(&region.child("zones").child(&z.name), &what).fix(format!("Delete {}", z.name), "setup.delete", delete("zone", &z.name, Some(&r.name))));
    }
    for p in r.periodic.iter() {
        let at = region.child("periodic").child(&p.name);
        v.push(refused(&at, &format!("the periodic pair {}", p.name)).fix(format!("Delete {}", p.name), "setup.delete", delete("periodic", &p.name, Some(&r.name))));
    }
    for i in r.interfaces.iter() {
        let at = region.child("interfaces").child(&i.name);
        v.push(refused(&at, &format!("the mesh interface {}", i.name)).fix(format!("Delete {}", i.name), "setup.delete", delete("interface", &i.name, Some(&r.name))));
    }
    for i in setup.injectors.iter() {
        v.push(refused(&NodePath::new(&["injectors", &i.name]), &format!("the particle injector {}", i.name)).fix(format!("Delete {}", i.name), "setup.delete", delete("injector", &i.name, None)));
    }
    v
}

/// One region, its physics and the solver that runs them.
struct Run<'a> {
    setup: &'a Setup,
    r: &'a Region,
    c: &'a Continuum,
    runner: Runner,
}

/// "Inlet \"Inlet\"", "Wall \"Ground\"": what boundary `b` is, with its name, at the start of a sentence.
fn named(b: &Boundary) -> String {
    let words = called(b);
    format!("{}{}", words[..1].to_uppercase(), &words[1..])
}

/// The same inside a sentence.
fn called(b: &Boundary) -> String {
    format!("{} \"{}\"", b.kind.type_of().words(), b.name)
}

impl Run<'_> {
    fn at(&self, b: &Boundary) -> NodePath {
        NodePath::new(&["regions", &self.r.name, &b.name])
    }

    fn physics_node(&self) -> NodePath {
        NodePath::new(&["physics", &self.c.name])
    }

    /// The finite-volume solvers that read little of what a boundary has beside its type: they came after the
    /// pressure-based solver of one fluid, for which the settings were made.
    fn reads_little(&self) -> bool {
        matches!(self.runner, Runner::FreeSurface | Runner::TwoFluid | Runner::DensityBased)
    }

    /// The density-based solver without friction: every wall lets the gas slide along it and takes no heat.
    fn inviscid(&self) -> bool {
        self.runner == Runner::DensityBased && self.c.turbulence == Turbulence::Inviscid
    }

    /// A setting of boundary `b` that the solver leaves out: what it is, and what the run does instead. The fix takes
    /// it away with `command`, whose parameter `field` is then null.
    fn left_out(&self, b: &Boundary, rule: &str, what: &str, instead: &str, (label, command, field): (&str, &str, &str)) -> Issue {
        let mut params = json!({"region": self.r.name, "name": b.name});
        params[field] = Value::Null;
        Issue::warning(self.at(b), format!("{} has {what}, which {} does not read: {instead}", named(b), self.runner.name())).rule(rule).fix(label, command, params)
    }

    /// A boundary of a type the solver does not have. (A free stream without an ideal gas and a wave inlet without waves
    /// are said with the boundary; the lattice Boltzmann solver has `lbm.boundary_unsupported`.)
    fn boundary_type(&self, b: &Boundary) -> Option<Issue> {
        use BoundaryType::*;
        let kind = b.kind.type_of();
        let to = match (self.runner, kind) {
            // (no wind blows through one of 0 Pa)
            (Runner::FreeSurface | Runner::TwoFluid | Runner::Gas, TotalPressureInlet) if b.kind.draws_from_rest() => Outlet,
            (Runner::FreeSurface | Runner::TwoFluid | Runner::Gas, MassFlowInlet | VolumeFlowInlet | TotalPressureInlet) => Inlet,
            (Runner::DensityBased, MassFlowInlet | VolumeFlowInlet) => Inlet,
            (Runner::Gas, FreeStream) => Inlet,
            (Runner::FreeSurface | Runner::TwoFluid | Runner::Gas, Outflow) => Outlet,
            (Runner::OneFluid | Runner::Gas | Runner::TwoFluid | Runner::DensityBased, CalmSea) => Outlet,
            _ => return None,
        };
        let i = Issue::error(self.at(b), format!("{} is of a type {} does not have: the run stops at its start", named(b), self.runner.name()))
            .rule("boundary.type_not_run")
            .fix(format!("Make it a {}", if to == Inlet { "velocity inlet" } else { "pressure outlet" }), "boundary.type", json!({"region": self.r.name, "name": b.name, "type": to.id()}));
        Some(match kind {
            VolumeFlowInlet => i.hint("The speed of a velocity inlet is the volume flow over the area of the inlet."),
            MassFlowInlet => i.hint("The speed of a velocity inlet is the mass flow over the density and the area of the inlet."),
            TotalPressureInlet if to == Outlet => i.hint("What comes in through it is drawn in from rest. Through an outlet it comes in at the outlet's own pressure."),
            TotalPressureInlet => i.hint("The speed a total pressure drives is about the square root of twice the pressure over the density."),
            FreeStream => i.hint("Or choose the density-based solver, which has the free stream of a gas."),
            _ => i,
        })
    }

    /// A wall that moves in a way the solver does not have.
    fn wall_motion(&self, b: &Boundary) -> Option<Issue> {
        let m = b.motion.as_ref()?;
        let turns = !matches!(m, crate::rotation::WallMotion::Slides { .. });
        let refused = match self.runner {
            Runner::TwoFluid => true,
            Runner::DensityBased => turns && !self.inviscid() && matches!(b.kind, BoundaryKind::Wall { slip: false }),
            _ => false,
        };
        refused.then(|| {
            Issue::error(self.at(b), format!("{} {}, which {} does not do yet: the run stops at its start", named(b), m.describe(), self.runner.name()))
                .rule("boundary.motion_not_run")
                .fix("Let the wall stand still", "boundary.motion", json!({"region": self.r.name, "name": b.name, "motion": null}))
        })
    }

    /// The turbulence of the flow that comes in: the lattice solver lets every flow in smooth, and so does an LES, which
    /// has no model to carry it, unless it makes eddies at the inlet.
    fn inflow_turbulence(&self, b: &Boundary, v: &mut Vec<Issue>) {
        use BoundaryKind::*;
        if !matches!(b.kind, Inlet { .. } | MassFlowInlet { .. } | VolumeFlowInlet { .. } | TotalPressureInlet { .. }) {
            return;
        }
        let (name, les) = (self.runner.name(), self.c.turbulence == Turbulence::Les && matches!(self.runner, Runner::OneFluid | Runner::FreeSurface));
        // eddies are made for one speed all over the inlet
        let one_speed = matches!(b.kind, Inlet { .. }) && b.wind.is_none() && b.profile.is_none() && b.tables.speed.is_none();
        let eddies = self.runner == Runner::OneFluid && self.c.turbulence.is_scale_resolving() && self.c.scale_resolving.as_ref().is_some_and(|s| s.synthetic_inflow);
        let set_eddies = |on: bool| json!({"physics": self.c.name, "synthetic_inflow": on});
        if eddies && !one_speed {
            v.push(
                Issue::warning(self.at(b), format!("no eddies are made at {}: {name} makes them at a velocity inlet whose speed is the same all over and does not change", called(b)))
                    .rule("boundary.eddies_left_out")
                    .fix("Make no eddies at the inlets", "scale_resolving.set", set_eddies(false)),
            );
        }
        if les && b.tables.turbulence_profile.is_some() {
            let made = if eddies && one_speed { "its eddies have the intensity and the size of the inlet's own turbulence" } else { "an LES lets the flow in smooth here" };
            v.push(
                Issue::warning(self.at(b), format!("the table of the turbulence at {} is left out of the run: {made}", called(b)))
                    .rule("boundary.turbulence_left_out")
                    .fix("Remove the table", "boundary.turbulence_profile", json!({"region": self.r.name, "name": b.name, "profile": null})),
            );
        }
        let Some(t) = b.turbulence.as_ref() else { return };
        let locked = [("intensity", t.intensity.locked), ("viscosity_ratio", t.viscosity_ratio.locked), ("length_scale", t.length_scale.locked)].into_iter().find_map(|(field, locked)| locked.then_some(field));
        let (Some(field), true) = (locked, self.runner == Runner::Lattice || (les && !(eddies && one_speed))) else { return };
        let text = format!("the turbulence of {}, {} %, is left out of the run: {}", called(b), (t.intensity.value * 1000.0).round() / 10.0, if les { "an LES lets the flow in smooth" } else { "the lattice Boltzmann solver lets the flow in smooth" });
        let automatic = json!({"node": self.at(b).child("turbulence").to_string(), "field": field});
        v.push(match les {
            true if one_speed && self.runner == Runner::OneFluid => Issue::warning(self.at(b), format!("{text}, unless it makes eddies there")).fix("Make eddies at the inlets", "scale_resolving.set", set_eddies(true)),
            true => Issue::warning(self.at(b), text).fix("Use the automatic turbulence", "value.reset", automatic),
            false => Issue::info(self.at(b), text).fix("Use the automatic turbulence", "value.reset", automatic),
        }
        .rule("boundary.turbulence_left_out"));
    }

    /// What an inlet has beside its speed and direction, and the direction of a total-pressure inlet.
    fn inlet(&self, b: &Boundary, v: &mut Vec<Issue>) {
        if let (Runner::OneFluid | Runner::DensityBased, BoundaryKind::TotalPressureInlet { direction: Some(d), total_pressure, temperature }) = (self.runner, &b.kind) {
            // (straight into the box through one of its sides is what the solvers do)
            let straight = |s: &String| matches!((unit(*d), inward_normal(s)), (Some(e), Some(n)) if e.iter().zip(n).map(|(a, b)| a * b).sum::<f64>() > 1.0 - 1e-6);
            if !b.surfaces.is_empty() && b.surfaces.iter().all(straight) {
                return;
            }
            let normal = BoundaryKind::TotalPressureInlet { direction: None, total_pressure: *total_pressure, temperature: *temperature };
            v.push(
                Issue::warning(self.at(b), format!("{} has a flow direction, which {} does not hold: the flow comes in square to the faces of the inlet", named(b), self.runner.name()))
                    .rule("boundary.direction_left_out")
                    .fix("Flow in normal to the inlet", "boundary.set", json!({"region": self.r.name, "name": b.name, "kind": normal}))
                    .hint("For flow at an angle, use a velocity inlet with that direction."),
            );
        }
        self.inflow_turbulence(b, v);
        let BoundaryKind::Inlet { speed, .. } = b.kind else { return };
        let one_speed = format!("the flow comes in at {} all over the inlet", In(speed, "m/s"));
        if self.reads_little() {
            if b.wind.is_some() {
                v.push(self.left_out(b, "boundary.wind_left_out", "a wind profile", &one_speed, ("Remove the wind profile", "boundary.wind", "wind")));
            }
            if b.profile.is_some() {
                v.push(self.left_out(b, "boundary.profile_left_out", "a velocity profile from a file", &one_speed, ("Remove the profile", "boundary.profile", "profile")));
            }
        }
        // (`boundary.mass_flow_free_surface` says it of the free-surface solver)
        if let Some(m) = b.mass_flow {
            let remove = ("Remove the mass flow", "boundary.mass_flow", "mass_flow");
            match self.runner {
                Runner::Gas => v.push(
                    Issue::error(self.at(b), format!("{} has a mass flow, which {} does not take: the run stops at its start", named(b), self.runner.name()))
                        .rule("boundary.mass_flow_not_run")
                        .fix(remove.0, remove.1, json!({"region": self.r.name, "name": b.name, "mass_flow": null}))
                        .hint("The speed of the inlet is the mass flow over the density of the gas and the area of the inlet."),
                ),
                Runner::Lattice | Runner::TwoFluid | Runner::DensityBased => {
                    v.push(self.left_out(
                        b,
                        "boundary.mass_flow_left_out",
                        &format!("a mass flow of {m} kg/s"),
                        &format!("the flow comes in at the inlet's speed, {}", In(speed, "m/s")),
                        remove,
                    ));
                }
                Runner::OneFluid | Runner::FreeSurface => {}
            }
        }
    }

    /// What an outlet has beside its pressure, and its pressure in the lattice.
    fn outlet(&self, b: &Boundary, v: &mut Vec<Issue>) {
        if let (Runner::DensityBased, BoundaryKind::Outflow { split }) = (self.runner, &b.kind) {
            let others = self.r.boundaries.iter().filter(|o| matches!(o.kind, BoundaryKind::Outflow { .. })).count() > 1;
            if others {
                v.push(
                    Issue::warning(self.at(b), format!("{} is to take {split} of the outflow, which {} does not hold: the gas leaves as it comes to the outlet", named(b), self.runner.name()))
                        .rule("boundary.outflow_split_left_out")
                        .fix("Make it a pressure outlet", "boundary.type", json!({"region": self.r.name, "name": b.name, "type": "outlet"})),
                );
            }
        }
        let BoundaryKind::Outlet { pressure } = b.kind else { return };
        if self.runner == Runner::Lattice && pressure != 0.0 {
            v.push(
                Issue::warning(
                    self.at(b),
                    format!("{} has a pressure of {}, which {} does not read: it holds {} there", named(b), In(pressure, "Pa"), self.runner.name(), In(0.0, "Pa")),
                )
                .rule("boundary.outlet_pressure_left_out")
                .fix("Set the pressure to 0 Pa", "boundary.set", json!({"region": self.r.name, "name": b.name, "kind": {"type": "outlet", "pressure": 0.0}}))
                .hint("The flow and the forces on a part are the same at any pressure of the outlet; only the pressures themselves are lower by it."),
            );
        }
        // (`lbm.boundary_unsupported` says both of the lattice; with one outlet the inlets give its flow, `boundary.target_mass_flow_only_outlet`)
        let more_outlets = self.r.boundaries.iter().filter(|o| matches!(o.kind, BoundaryKind::Outlet { .. })).count() > 1;
        if let (Runner::Gas, Some(_)) = (self.runner, b.target_mass_flow) {
            v.push(
                Issue::error(self.at(b), format!("{} has a target mass flow, which {} does not take: the run stops at its start", named(b), self.runner.name()))
                    .rule("boundary.target_mass_flow_not_run")
                    .fix("Remove the target mass flow", "boundary.target_mass_flow", json!({"region": self.r.name, "name": b.name, "target_mass_flow": null})),
            );
        }
        if !self.reads_little() {
            return;
        }
        if !b.backflow.is_default() {
            v.push(
                Issue::warning(self.at(b), format!("{} is set to let nothing back in, which {} does not do: where the flow turns there, it comes in", named(b), self.runner.name()))
                    .rule("boundary.backflow_left_out")
                    .fix("Let backflow in", "boundary.backflow", json!({"region": self.r.name, "name": b.name, "backflow": "normal"}))
                    .hint("Put the outlet where the flow only leaves, farther from the part."),
            );
        }
        if let Some(m) = b.target_mass_flow.filter(|_| more_outlets) {
            let what = format!("a target mass flow of {m} kg/s");
            v.push(self.left_out(
                b,
                "boundary.target_mass_flow_left_out",
                &what,
                &format!("it holds {}, and takes the flow that gives", In(pressure, "Pa")),
                ("Remove the target mass flow", "boundary.target_mass_flow", "target_mass_flow"),
            ));
        }
        // the free-surface solver takes it
        if self.runner != Runner::FreeSurface && self.c.energy.is_some() && matches!(b.thermal, Some(ThermalBc::Temperature { .. })) {
            let what = "a temperature for what flows back in";
            v.push(self.left_out(b, "boundary.outlet_temperature_left_out", what, "that comes in as warm as the cells beside the outlet", ("Remove the temperature", "boundary.thermal", "thermal")));
        }
    }

    /// The heat of a wall.
    fn wall_heat(&self, b: &Boundary, v: &mut Vec<Issue>) {
        let BoundaryKind::Wall { slip } = b.kind else { return };
        let Some(heat) = b.thermal.filter(|t| self.c.energy.is_some() && self.reads_little() && *t != ThermalBc::Adiabatic) else { return };
        // friction-free walls: no heat crosses them in two of the solvers
        if self.inviscid() || slip && self.runner != Runner::FreeSurface {
            let why = if self.inviscid() { "inviscid flow has no conduction, so the wall is adiabatic" } else { "a slip wall is adiabatic there" };
            v.push(self.left_out(b, "boundary.heat_left_out", "a heat condition", why, ("Remove the heat condition", "boundary.thermal", "thermal")));
            return;
        }
        if let (ThermalBc::Convection { ambient, .. }, Runner::FreeSurface | Runner::DensityBased) = (heat, self.runner) {
            v.push(
                Issue::error(
                    self.at(b),
                    format!("{} gives heat to its surroundings by convection, which {} does not do yet: the run stops at its start", named(b), self.runner.name()),
                )
                .rule("boundary.convection_not_run")
                .fix(
                    format!("Hold the wall at {}", In(ambient, "K")),
                    "boundary.thermal",
                    json!({"region": self.r.name, "name": b.name, "thermal": {"type": "temperature", "value": ambient}}),
                )
                .hint("Or give the wall a heat flux, or none (adiabatic)."),
            );
        } else if b.thin_wall.is_some() && heat.outside_resistance(b.thin_wall).is_some() {
            v.push(self.left_out(b, "boundary.thin_wall_left_out", "a thin wall", "the wall holds back no heat", ("Remove the thin wall", "boundary.thin_wall", "thin_wall")));
        }
    }

    /// What stops the two-fluid solver besides the checks of the model itself (`eulerian.*`).
    fn two_fluid_refusals(&self, v: &mut Vec<Issue>) {
        let (c, r) = (self.c, self.r);
        let node = self.physics_node().child("eulerian");
        let region = NodePath::new(&["regions", &r.name]);
        let stops = |at: NodePath, what: String, rule: &str| Issue::error(at, format!("{what} with the Eulerian multiphase model yet: the run stops at its start")).rule(rule);
        let delete = |kind: &str, name: &str| json!({"kind": kind, "name": name, "region": r.name});
        for z in r.zones.iter() {
            let what = format!("zone \"{}\" ({}) is not available", z.name, z.model.label().to_lowercase());
            v.push(stops(region.child("zones").child(&z.name), what, "eulerian.zone").fix(format!("Delete {}", z.name), "setup.delete", delete("zone", &z.name)));
        }
        for p in r.periodic.iter() {
            let what = format!("periodic pair \"{}\" is not joined", p.name);
            v.push(stops(region.child("periodic").child(&p.name), what, "eulerian.periodic").fix(format!("Delete {}", p.name), "setup.delete", delete("periodic", &p.name)));
        }
        for i in r.interfaces.iter() {
            let what = format!("mesh interface \"{}\" is not joined", i.name);
            v.push(stops(region.child("interfaces").child(&i.name), what, "eulerian.interface").fix(format!("Delete {}", i.name), "setup.delete", delete("interface", &i.name)));
        }
        for b in self.setup.bodies.iter().filter(|b| matches!(b.motion, BodyMotion::Free { .. })) {
            let fixed = Body { motion: BodyMotion::Fixed, ..b.clone() };
            v.push(stops(NodePath::new(&["bodies", &b.name]), format!("body \"{}\" is free to move, which it cannot be", b.name), "eulerian.moving_body").fix("Fix the body", "body.set", json!({"body": fixed})));
        }
        if let Phases::Single { material } = &c.phases {
            if let Some(m) = self.setup.material(material).filter(|m| m.non_newtonian.is_some()) {
                v.push(
                    stops(node.clone(), format!("material \"{material}\" is non-Newtonian, and such a fluid does not run"), "eulerian.non_newtonian")
                        .fix(format!("Give {material} a constant viscosity, {} Pa·s", m.viscosity), "material.non_newtonian", json!({"material": material, "non_newtonian": null}))
                        .hint("Or pick another, Newtonian fluid around the bubbles, drops or particles."),
                );
            }
        }
        if matches!(crate::initial::start_of(self.setup, r), Some(Initial::CalmWater { .. })) {
            let at_rest = json!({"type": "uniform", "velocity": [0.0, 0.0, 0.0]});
            let i = stops(self.physics_node(), "a start from calm water is for a free surface, and there is none".into(), "eulerian.calm_water");
            v.push(match r.initial {
                Some(_) => i.fix("Start at rest", "region.initial", json!({"region": r.name, "initial": at_rest})),
                None => i.fix("Start at rest", "physics.set", json!({"name": c.name, "initial": at_rest})),
            });
        }
    }

    /// The free-surface solver joins no periodic pairs (a mixing plane, which it does not take either, asks for a steady
    /// run: `interface.mixing_plane_steady`).
    fn unjoined(&self, v: &mut Vec<Issue>) {
        for p in self.r.periodic.iter() {
            let at = NodePath::new(&["regions", &self.r.name, "periodic", &p.name]);
            v.push(
                Issue::error(at, format!("periodic pair \"{}\" is not joined by {} yet: the run stops at its start", p.name, self.runner.name()))
                    .rule("periodic.not_run")
                    .fix(format!("Delete {}", p.name), "setup.delete", json!({"kind": "periodic", "name": p.name, "region": self.r.name}))
                    .hint("Mesh the whole domain instead of one of its repeating parts."),
            );
        }
    }

    /// A kind of flow the solver does not have at all.
    fn flow_not_run(&self) -> Option<Issue> {
        let (c, node, name) = (self.c, self.physics_node(), self.runner.name());
        let two = match c.eulerian {
            Some(_) => Some((node.child("eulerian"), "the Eulerian multiphase model", "eulerian.not_run")),
            None => c.free_surface().then(|| (node.clone(), "a free surface", "physics.phases_not_run")),
        };
        match (self.runner, two) {
            (Runner::Lattice, Some((node, two, rule))) => {
                // (both run in time; k-ω SST and laminar flow are what both of them take)
                let turbulence = if c.turbulence == Turbulence::Laminar { Turbulence::Laminar } else { Turbulence::KOmegaSst };
                let method = json!({"method": "fv_rans", "time": Time::Transient, "turbulence": turbulence.id()});
                Some(
                    Issue::error(node, format!("physics \"{}\" has {two}, and {name} runs one fluid, alone", c.name))
                        .rule(rule)
                        .fix("Use the pressure-based finite-volume solver", "solver.set", json!({"method": method})),
                )
            }
            (Runner::OneFluid | Runner::Gas, _) if c.turbulence == Turbulence::Inviscid => Some(
                Issue::error(node, format!("{name} needs a fluid with viscosity, and the flow of physics \"{}\" is inviscid: the run stops at its start", c.name))
                    .rule("physics.inviscid_not_run")
                    .fix("Make the flow laminar", "physics.set", json!({"name": c.name, "turbulence": Turbulence::Laminar.id()}))
                    .hint("Inviscid flow runs on the density-based solver, with an ideal gas. A wall without friction is a slip wall."),
            ),
            (Runner::DensityBased, _) if c.equation_of_state.is_constant_density() => {
                let because = self.setup.needs_constant_density(c);
                let text = format!("{name} needs a gas whose density follows its pressure, and the density of physics \"{}\" is constant", c.name);
                let text = format!("{text}{}: the run stops at its start", because.map_or(String::new(), |model| format!(", as {model} needs")));
                let issue = Issue::error(node, text).rule("physics.constant_density_not_run");
                Some(match because {
                    Some(_) => issue.fix("Use the pressure-based finite-volume solver", "solver.set", self.pressure_based()),
                    None => issue
                        .fix("Make the gas ideal (compressible)", "physics.set", json!({"name": c.name, "equation_of_state": EquationOfState::air()}))
                        .hint("Flow of constant density runs on the pressure-based solver (solver.set with method fv_rans)."),
                })
            }
            _ => None,
        }
    }

    /// The pressure-based solver (for `solver.set`), with the time and the turbulence model of the physics where it is one
    /// that `solver.set` takes.
    fn pressure_based(&self) -> Value {
        let turbulence = match self.c.turbulence {
            Turbulence::Inviscid => Turbulence::Laminar,
            Turbulence::Les | Turbulence::Des | Turbulence::KOmegaSstSas => Turbulence::KOmegaSst,
            of_the_physics => of_the_physics,
        };
        json!({"method": {"method": "fv_rans", "time": self.c.time, "turbulence": turbulence.id()}})
    }

    /// Bodies that are free to move and stand still: only the free-surface solver moves one, the first of the case. (The
    /// two-fluid solver stops at them, `eulerian.moving_body`.)
    fn bodies(&self, v: &mut Vec<Issue>) {
        let (name, moves) = (self.runner.name(), self.runner == Runner::FreeSurface);
        if self.runner == Runner::TwoFluid {
            return;
        }
        for b in self.setup.bodies.iter().skip(moves as usize).filter(|b| matches!(b.motion, BodyMotion::Free { .. })) {
            let first = self.setup.bodies.get(0).filter(|_| moves);
            let why = first.map_or(format!("{name} moves no bodies"), |f| format!("{name} moves one body, the first of the case (\"{}\")", f.name));
            let i = Issue::warning(NodePath::new(&["bodies", &b.name]), format!("body \"{}\" is free to move, and stands still in this run: {why}", b.name))
                .rule("body.motion_left_out")
                .fix("Fix the body", "body.set", json!({"body": Body { motion: BodyMotion::Fixed, ..b.clone() }}));
            v.push(if moves { i } else { i.hint("Bodies move under the forces of the flow in runs with a free surface.") });
        }
    }

    /// The density-based solver starts from the free stream, which a region has from a boundary the gas comes in through.
    fn nowhere_to_start_from(&self) -> Option<Issue> {
        let gas = self.setup.gas(self.c).is_some_and(|g| g.is_ok());
        // an inlet of a type it does not have is said, and its fix gives the region one it has
        let inlet = self.r.boundaries.iter().any(|b| matches!(b.kind, BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. }));
        (gas && !inlet && self.setup.free_stream(self.r).is_none()).then(|| {
            Issue::error(NodePath::new(&["regions", &self.r.name]), format!("no boundary of region \"{}\" lets gas in, and {} starts from the gas that comes in: the run stops at its start", self.r.name, self.runner.name()))
                .rule("region.no_free_stream")
                .hint("Make an outer boundary a free stream (boundary.type free_stream), or an inlet.")
        })
    }

    /// What the physics asks for that the solver does not solve.
    fn physics(&self, v: &mut Vec<Issue>) {
        use Runner::*;
        let (c, node, name) = (self.c, self.physics_node(), self.runner.name());
        let warn = |at: NodePath, text: String, rule: &str| Issue::warning(at, text).rule(rule);
        if matches!(self.runner, FreeSurface | DensityBased) {
            for s in &c.scalars {
                v.push(
                    warn(node.child("energy"), format!("scalar \"{}\" is left out of the run: {name} carries no scalars", s.name), "scalar.left_out")
                        .fix(format!("Remove {}", s.name), "scalar.remove", json!({"physics": c.name, "name": s.name})),
                );
            }
        }
        if self.runner == DensityBased {
            if c.species.is_some() {
                v.push(
                    warn(node.child("species"), format!("the gas mixture is left out of the run: {name} runs one gas, the physics' material"), "species.left_out")
                        .fix("Remove the gases", "species.set", json!({"physics": c.name, "species": null}))
                        .hint("For a mixture of gases at low speed, use the pressure-based solver with constant density and the density model of an ideal gas (low Mach number)."),
                );
            }
            if c.gravity.is_some() {
                let buoyant = c.energy.as_ref().is_some_and(|e| e.buoyancy);
                let what = if buoyant { "gravity, and with it the buoyancy of warm gas, is" } else { "gravity is" };
                v.push(
                    warn(node.clone(), format!("{what} left out of the run: {name} does not have it"), "physics.gravity_left_out")
                        .fix("Switch gravity off", "physics.set", json!({"name": c.name, "gravity_off": true}))
                        .hint("Gravity matters where the gas moves slowly; the pressure-based solver takes it there."),
                );
            }
        }
        if self.runner == DensityBased {
            // nets, porous media, rotating zones and plants have advice of their own (`bp.porous.solver`, `bp.physics.rotation_solver`,
            // `bp.vegetation.solver`)
            let told = |m: &ZoneModel| matches!(m, ZoneModel::Porous(_) | ZoneModel::Net(_) | ZoneModel::Rotating(_) | ZoneModel::Vegetation(_));
            for z in self.r.zones.iter().filter(|z| !told(&z.model)) {
                let at = NodePath::new(&["regions", &self.r.name, "zones", &z.name]);
                v.push(
                    warn(at, format!("zone \"{}\" ({}) has no effect in this run: {name} has no physics zones", z.name, z.model.label().to_lowercase()), "zone.left_out")
                        .fix(format!("Delete {}", z.name), "setup.delete", json!({"kind": "zone", "name": z.name, "region": self.r.name}))
                        .hint("The pressure-based solver takes it, with constant density."),
                );
            }
        }
        if self.runner == DensityBased {
            // its k-ω SST has a wall treatment and a turbulent Prandtl number of its own
            if c.turbulence == Turbulence::KOmegaSst {
                if c.wall_treatment == WallTreatment::WallFunctions {
                    v.push(
                        warn(node.clone(), format!("the wall functions are left out of the run: {name} has none, and solves the flow all the way down to the wall"), "physics.wall_treatment_left_out")
                            .fix("Use low y+", "physics.set", json!({"name": c.name, "wall_treatment": WallTreatment::LowYPlus.id()}))
                            .hint("The first cells at the walls want a y+ of about 1."),
                    );
                }
                if let Some(e) = c.energy.as_ref().filter(|e| e.turbulent_prandtl != Energy::PRANDTL_T) {
                    let energy = Energy { turbulent_prandtl: Energy::PRANDTL_T, ..e.clone() };
                    v.push(
                        warn(node.child("energy"), format!("the turbulent Prandtl number you set, {}, is left out of the run: {name} has one of its own (0.9)", e.turbulent_prandtl), "energy.turbulent_prandtl_left_out")
                            .fix(format!("Use {}", Energy::PRANDTL_T), "energy.set", json!({"physics": c.name, "energy": energy})),
                    );
                }
            }
        }
        if c.turbulence == Turbulence::Les && c.wall_treatment != WallTreatment::AllYPlus && matches!(self.runner, OneFluid | FreeSurface) {
            let text = "is left out of the run: an LES resolves the flow down to the wall where the mesh does, and takes the law of the wall where it does not";
            v.push(
                Issue::info(node.clone(), format!("the wall treatment you set ({}) {text}", c.wall_treatment.label().to_lowercase()))
                    .rule("physics.wall_treatment_left_out")
                    .fix("Use all y+", "physics.set", json!({"name": c.name, "wall_treatment": WallTreatment::AllYPlus.id()})),
            );
        }
        if self.runner == TwoFluid {
            if c.ventilation.is_some() {
                v.push(
                    warn(node.child("ventilation"), format!("ventilation and comfort results are left out of the run: {name} does not work them out"), "ventilation.left_out")
                        .fix("Switch them off", "ventilation.set", json!({"physics": c.name, "ventilation": null})),
                );
            }
            if c.broadband_noise.is_some() {
                v.push(
                    warn(node.clone(), format!("broadband noise sources are left out of the run: {name} does not work them out"), "broadband.left_out")
                        .fix("Switch them off", "broadband_noise.set", json!({"physics": c.name, "broadband_noise": null})),
                );
            }
            if let Phases::Single { material } = &c.phases {
                if self.setup.material(material).is_some_and(|m| m.phase_change.is_some()) {
                    v.push(
                        warn(node.clone(), format!("material \"{material}\" melts and solidifies, which {name} does not have: it stays liquid"), "phase_change.left_out")
                            .fix("Switch the phase change off", "material.phase_change", json!({"material": material, "phase_change": null})),
                    );
                }
            }
        }
        if self.runner == Lattice {
            if c.particles.is_some() {
                let fv = json!({"method": {"method": "fv_rans"}});
                v.push(
                    warn(node.child("particles"), format!("the particles are left out of the run: {name} tracks none"), "particles.left_out")
                        .fix("Use the pressure-based finite-volume solver", "solver.set", fv)
                        .hint("Or switch the particles off (particles.set with particles null)."),
                );
            }
            // it has one density, viscosity, conductivity and specific heat. (Without heat nothing gets warm, which `properties.no_energy` says.)
            if let (Phases::Single { material }, Some(_)) = (&c.phases, &c.energy) {
                let said = self.setup.material(material).and_then(|m| crate::properties::checks::laws_left_out(&m, name));
                v.extend(said.map(|i| if matches!(c.density, DensityModel::IdealGas { .. }) { i } else { i.hint("With the density model of an ideal gas (density.set) the density does follow the temperature here.") }));
            }
            if c.species.as_ref().is_some_and(|s| s.transport.is_some()) {
                let text = "how fast the gases spread, and what the mixture's viscosity and conductivity are, do not follow what it is made of in this run";
                v.push(
                    warn(node.child("species"), format!("{text}: {name} has one diffusivity for each gas, and the material's viscosity and conductivity"), "species.transport_left_out")
                        .fix("Use the constant diffusivities", "species.transport", json!({"physics": c.name, "transport": null}))
                        .hint("Where eddies mix the gases, how fast they spread in a fluid at rest matters little."),
                );
            }
            // (a model that FluidCraft chose for another solver is nobody's setting)
            let chosen = c.turbulence_choice.as_ref().is_none_or(|t| t.locked);
            if chosen && !matches!(c.turbulence, Turbulence::Les | Turbulence::Laminar) {
                v.push(
                    Issue::info(node.clone(), format!("{} is a model of the finite-volume solvers: {name} resolves the eddies its grid can hold, and models the smaller ones with LES where the grid is too coarse for the flow", c.turbulence.label()))
                        .rule("physics.turbulence_left_out")
                        .fix("Set the physics to LES", "physics.set", json!({"name": c.name, "turbulence": Turbulence::Les.id()})),
                );
            }
        }
        self.weight(v);
    }

    /// Gravity on one fluid whose density is the same everywhere: the pressure alone carries the weight, and the solvers
    /// leave that part out of the pressure.
    fn weight(&self, v: &mut Vec<Issue>) {
        let c = self.c;
        let one_fluid = matches!(self.runner, Runner::OneFluid | Runner::Lattice) && matches!(c.phases, Phases::Single { .. }) && c.eulerian.is_none();
        if c.gravity.is_none() || !one_fluid || c.equation_of_state != EquationOfState::ConstantDensity {
            return;
        }
        let lighter = c.energy.as_ref().is_some_and(|e| e.buoyancy) || !c.density.is_constant() || c.species.is_some() || c.scalars.iter().any(|s| s.expansion.is_some_and(|b| b != 0.0));
        let falls = c.particles.is_some() || c.film.is_some() || c.mixture.is_some() || !c.fires.is_empty() || self.setup.bodies.iter().any(|b| matches!(b.motion, BodyMotion::Free { .. }));
        let direction_only = c.ventilation.is_some() || c.solar.is_some() || self.r.boundaries.iter().any(|b| b.wind.is_some());
        if lighter || falls || direction_only {
            return;
        }
        v.push(
            Issue::info(self.physics_node(), "gravity changes nothing in this run: the fluid has one density, so its weight only adds a pressure that grows with the depth. The run leaves that pressure out, and with it the lift it gives a part (its buoyancy)")
                .rule("physics.gravity_no_effect")
                .fix("Switch gravity off", "physics.set", json!({"name": c.name, "gravity_off": true}))
                .hint("Gravity acts on a free surface, on a fluid that is lighter where it is warm (buoyancy), and on particles."),
        );
    }

    /// Where the run starts from, its time steps and its statistics over time.
    fn time(&self, v: &mut Vec<Issue>) {
        let (c, node, name) = (self.c, self.physics_node(), self.runner.name());
        let in_time = c.time == Time::Transient || self.runner == Runner::Lattice;
        // (a steady answer does not hang on its start)
        if in_time && matches!(self.runner, Runner::Lattice | Runner::DensityBased) {
            let inflow = match self.runner {
                Runner::DensityBased => self.setup.free_stream(self.r).map(|f| f.velocity),
                _ => crate::initial::from_inlets(self.r),
            };
            let same = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() <= 1e-6 * b.iter().fold(1.0, |m: f64, x| m.max(x.abs())));
            let other = match crate::initial::start_of(self.setup, self.r) {
                Some(Initial::Uniform { velocity }) => inflow.is_some_and(|u| !same(*velocity, u)),
                Some(Initial::Field { .. }) => true,
                _ => false,
            };
            if other {
                let text = format!("the flow the case starts from is left out of the run: {name} starts from the flow that comes in, everywhere");
                let i = if self.runner == Runner::Lattice { Issue::info(node.clone(), text) } else { Issue::warning(node.clone(), text) };
                let from_inlets = json!({"type": "from_inlets"});
                v.push(match self.r.initial {
                    Some(_) => i.rule("physics.start_velocity_left_out").fix("Start from the inlets", "region.initial", json!({"region": self.r.name, "initial": from_inlets})),
                    None => i.rule("physics.start_velocity_left_out").fix("Start from the inlets", "physics.set", json!({"name": c.name, "initial": from_inlets})),
                });
            }
        }
        let automatic = |field: &str| json!({"node": node.to_string(), "field": field});
        if in_time && matches!(self.runner, Runner::Lattice | Runner::DensityBased) && c.initial_pressure != 0.0 {
            let text =
                format!("the pressure the flow starts at, {}, is left out of the run: {name} starts at the pressure of the flow that comes in", In(c.initial_pressure, "Pa"));
            let i = if self.runner == Runner::Lattice { Issue::info(node.clone(), text) } else { Issue::warning(node.clone(), text) };
            v.push(i.rule("physics.start_left_out").fix("Start at 0 Pa", "initial.set", json!({"physics": c.name, "pressure": 0.0})));
        }
        let les = c.turbulence == Turbulence::Les && matches!(self.runner, Runner::OneFluid | Runner::FreeSurface);
        if (self.runner == Runner::Lattice || les) && c.initial_turbulence.is_some() {
            let name = if les { "an LES" } else { name };
            v.push(
                Issue::info(node.clone(), format!("the turbulence the flow starts with is left out of the run: {name} starts from smooth flow"))
                    .rule("physics.start_left_out")
                    .fix("Start from the inlet's turbulence", "initial.set", json!({"physics": c.name, "turbulence_from_inlet": true})),
            );
        }
        // (their own start is that of a uniform velocity)
        if c.start.locked && c.start.value == FlowStart::PotentialFlow && !matches!(self.runner, Runner::OneFluid | Runner::Gas) {
            v.push(
                Issue::info(node.clone(), format!("the start from potential flow is left out of the run: {name} starts from the starting velocity as it is"))
                    .rule("physics.start_left_out")
                    .fix("Use the automatic start", "value.reset", automatic("start")),
            );
        }
        if in_time && c.time_stepping.locked && c.stepping().is_adaptive() && matches!(self.runner, Runner::TwoFluid | Runner::DensityBased) {
            v.push(
                Issue::warning(node.clone(), format!("the limits you set for adaptive time steps are left out of the run: {name} chooses its time steps itself, at limits of its own"))
                    .rule("physics.time_steps_left_out")
                    .fix("Use automatic time steps", "value.reset", automatic("time_stepping"))
                    .hint("A fixed time step you set is taken."),
            );
        }
        let steps = [("time_step", "the time step you set is", c.time_step.locked), ("time_stepping", "adaptive time steps are", c.time_stepping.locked && c.stepping().is_adaptive())];
        for (field, what, _) in steps.iter().filter(|s| self.runner == Runner::Lattice && s.2) {
            v.push(
                Issue::info(node.clone(), format!("{what} left out of the run: {name} has one time step, which follows from its grid and the speed"))
                    .rule("physics.time_steps_left_out")
                    .fix("Use the automatic time step", "value.reset", automatic(field)),
            );
        }
        let statistics = c.scale_resolving.as_ref().is_some_and(|s| s.statistics == Statistics::On);
        if statistics && (!in_time || matches!(self.runner, Runner::Lattice | Runner::TwoFluid | Runner::DensityBased)) {
            let why = if in_time { format!("{name} takes none") } else { "a steady run has no time to take them over".into() };
            v.push(
                Issue::warning(node.clone(), format!("time statistics (means and fluctuations) are on, and the run has none: {why}"))
                    .rule("physics.statistics_left_out")
                    .fix("Switch them off", "scale_resolving.set", json!({"physics": c.name, "statistics": Statistics::Off.id()})),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Runner::*;
    use super::*;
    use crate::issue::Severity::{self, *};
    use crate::setup::{material, templates::wind_tunnel, SetupEdit};

    fn edit(s: &mut Setup, command: &str, params: &Value) {
        let mut j = params.clone();
        j["command"] = json!(command);
        let e: SetupEdit = serde_json::from_value(j).unwrap_or_else(|e| panic!("{command} {params}: {e}"));
        s.apply(e).unwrap_or_else(|e| panic!("{command} {params}: {e}"));
    }

    /// A tunnel (region "Tunnel" with "Inlet", "Outlet" and "Tunnel sides") as each solver runs it.
    fn tunnel(runner: Runner) -> Setup {
        let water = matches!(runner, FreeSurface | TwoFluid);
        let mut s = wind_tunnel("ball.stl".into(), 1.0, 2.0, material(if water { "Water" } else { "Air" }).unwrap());
        let gas = json!({"type": "ideal_gas"});
        let physics = match runner {
            Lattice => json!({}),
            OneFluid => json!({"time": "steady", "turbulence": "k_omega_sst"}),
            Gas => json!({"time": "steady", "turbulence": "k_omega_sst", "equation_of_state": gas}),
            FreeSurface => json!({"turbulence": "laminar", "gravity": [0.0, 0.0, -9.81], "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "initial": {"type": "calm_water", "level": 0.0}}),
            TwoFluid => json!({"turbulence": "laminar", "gravity": [0.0, 0.0, -9.81]}),
            DensityBased => json!({"turbulence": "k_omega_sst", "equation_of_state": gas}),
        };
        let mut named = physics;
        named["name"] = json!("Fluid");
        edit(&mut s, "physics.set", &named);
        if runner == TwoFluid {
            edit(&mut s, "eulerian.set", &json!({"physics": "Fluid", "eulerian": crate::eulerian::Eulerian::air_bubbles()}));
        }
        s
    }

    fn said(s: &Setup, runner: Runner) -> Vec<Issue> {
        issues(s, s.regions.get(0).unwrap(), runner)
    }

    fn rules(s: &Setup, runner: Runner) -> Vec<String> {
        said(s, runner).into_iter().map(|i| i.rule).collect()
    }

    /// The parameters of a command on a boundary of the tunnel.
    fn on(name: &str, more: Value) -> Value {
        let mut j = json!({"region": "Tunnel", "name": name});
        j.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
        j
    }

    /// The parameters of a command on the tunnel's physics.
    fn of(more: Value) -> Value {
        let mut j = json!({"physics": "Fluid"});
        j.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
        j
    }

    #[test]
    fn a_plain_tunnel_leaves_nothing_out() {
        for runner in [Lattice, OneFluid, Gas, FreeSurface, TwoFluid, DensityBased] {
            assert_eq!(rules(&tunnel(runner), runner), [""; 0], "{runner:?}");
        }
    }

    /// Every rule, in the solvers it is for: what brings it out, and that its fix takes it away.
    #[test]
    fn what_a_solver_does_not_do_is_said_and_the_fix_takes_it_away() {
        let heat = ("energy.set", of(json!({"energy": {"initial_temperature": 293.15}})));
        let wall = ("boundary.set", on("Tunnel sides", json!({"kind": {"type": "wall", "slip": false}})));
        let warm = ("boundary.thermal", on("Tunnel sides", json!({"thermal": {"type": "temperature", "value": 350.0}})));
        let kind = |b: &str, k: Value| ("boundary.set", on(b, json!({"kind": k})));
        let disk = json!({"name": "Disk", "shape": {"type": "cylinder", "centre": [2.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.8, "length": 0.6}, "model": {"type": "actuator_disk", "thrust": 50.0}});
        let pair = json!({"region": "Tunnel", "pair": {"name": "Pair", "side_a": ["domain/y-"], "side_b": ["domain/y+"], "transform": {"type": "translation"}}});
        let join = json!({"region": "Tunnel", "interface": {"name": "Join", "side_a": ["a"], "side_b": ["b"]}});
        let body = json!({"body": {"name": "Ball", "surfaces": ["Part/surface"], "mass": 1.0, "cg": [0.0, 0.0, 0.0], "inertia": [0.1, 0.1, 0.1], "motion": {"type": "free", "dofs": [true, true, true, true, true, true]}}});
        let still = json!({"body": {"name": "Post", "surfaces": ["Post/surface"], "mass": 1.0, "cg": [0.0, 0.0, 0.0], "inertia": [0.1, 0.1, 0.1], "motion": {"type": "fixed"}}});
        let phase_change = json!({"material": "Water", "phase_change": {"latent_heat": 3e5, "solidus": 290.0, "liquidus": 300.0}});
        let thick = json!({"material": "Water", "non_newtonian": {"law": "power_law", "consistency": 0.5, "index": 0.6}});
        let dye = ("scalar.add", of(json!({"scalar": {"name": "dye", "diffusivity": 1e-5}})));
        let outlets = kind("Tunnel sides", json!({"type": "outlet", "pressure": 0.0}));
        let les = ("physics.set", json!({"name": "Fluid", "turbulence": "les", "time": "transient"}));
        let gusts = json!({"method": "nearest", "table": {"name": "gusts", "x": "x", "y": "y", "z": "z", "value": ["I"]}});
        type Table<'a> = Vec<(&'a [Runner], &'a str, Severity, Vec<(&'a str, Value)>)>;
        let table: Table = vec![
            (&[FreeSurface, TwoFluid, DensityBased], "boundary.wind_left_out", Warning, vec![("boundary.wind", on("Inlet", json!({"wind": {"reference_height": 1.0, "roughness_length": 0.01}})))]),
            (&[FreeSurface, TwoFluid, DensityBased], "boundary.profile_left_out", Warning, vec![("boundary.profile", on("Inlet", json!({"profile": {"file": "in.csv"}})))]),
            (&[Lattice, TwoFluid, DensityBased], "boundary.mass_flow_left_out", Warning, vec![("boundary.mass_flow", on("Inlet", json!({"mass_flow": 5.0})))]),
            (&[Gas], "boundary.mass_flow_not_run", Error, vec![("boundary.mass_flow", on("Inlet", json!({"mass_flow": 5.0})))]),
            (&[FreeSurface, TwoFluid, DensityBased, Gas], "boundary.type_not_run", Error, vec![kind("Inlet", json!({"type": "volume_flow_inlet", "volume_flow_rate": 5.0}))]),
            (&[FreeSurface, TwoFluid, DensityBased, Gas], "boundary.type_not_run", Error, vec![kind("Inlet", json!({"type": "mass_flow_inlet", "mass_flow_rate": 5.0}))]),
            (&[FreeSurface, TwoFluid, Gas], "boundary.type_not_run", Error, vec![kind("Inlet", json!({"type": "total_pressure_inlet", "total_pressure": 50.0}))]),
            (&[Gas], "boundary.type_not_run", Error, vec![kind("Inlet", json!({"type": "free_stream", "mach": 0.4, "direction": [1.0, 0.0, 0.0], "temperature": 288.0}))]),
            (&[FreeSurface, TwoFluid, Gas], "boundary.type_not_run", Error, vec![kind("Outlet", json!({"type": "outflow"}))]),
            (&[OneFluid, Gas, TwoFluid, DensityBased], "boundary.type_not_run", Error, vec![kind("Outlet", json!({"type": "calm_sea", "level": 0.0}))]),
            (&[OneFluid, DensityBased], "boundary.direction_left_out", Warning, vec![kind("Inlet", json!({"type": "total_pressure_inlet", "total_pressure": 50.0, "direction": [1.0, 1.0, 0.0]}))]),
            (&[DensityBased], "boundary.outflow_split_left_out", Warning, vec![kind("Outlet", json!({"type": "outflow", "split": 0.4})), kind("Tunnel sides", json!({"type": "outflow", "split": 0.6}))]),
            (&[Lattice], "boundary.outlet_pressure_left_out", Warning, vec![kind("Outlet", json!({"type": "outlet", "pressure": 40.0}))]),
            (&[FreeSurface, TwoFluid, DensityBased], "boundary.backflow_left_out", Warning, vec![("boundary.backflow", on("Outlet", json!({"backflow": "prevent"})))]),
            (&[FreeSurface, TwoFluid, DensityBased], "boundary.target_mass_flow_left_out", Warning, vec![outlets, ("boundary.target_mass_flow", on("Outlet", json!({"target_mass_flow": 2.0})))]),
            (&[Gas], "boundary.target_mass_flow_not_run", Error, vec![("boundary.target_mass_flow", on("Outlet", json!({"target_mass_flow": 2.0})))]),
            (&[TwoFluid, DensityBased], "boundary.outlet_temperature_left_out", Warning, vec![heat.clone(), ("boundary.thermal", on("Outlet", json!({"thermal": {"type": "temperature", "value": 330.0}})))]),
            (&[TwoFluid], "boundary.motion_not_run", Error, vec![wall.clone(), ("boundary.motion", on("Tunnel sides", json!({"motion": {"type": "slides", "velocity": [2.0, 0.0, 0.0]}})))]),
            (&[DensityBased], "boundary.motion_not_run", Error, vec![wall.clone(), ("boundary.motion", on("Tunnel sides", json!({"motion": {"type": "rotating", "rpm": 100.0, "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]}})))]),
            (&[FreeSurface, DensityBased], "boundary.convection_not_run", Error, vec![heat.clone(), wall.clone(), ("boundary.thermal", on("Tunnel sides", json!({"thermal": {"type": "convection", "htc": 20.0, "ambient": 350.0}})))]),
            (&[FreeSurface, TwoFluid, DensityBased], "boundary.thin_wall_left_out", Warning, vec![heat.clone(), wall, warm.clone(), ("boundary.thin_wall", on("Tunnel sides", json!({"thin_wall": {"thickness": 0.05, "conductivity": 0.04}})))]),
            (&[TwoFluid, DensityBased], "boundary.heat_left_out", Warning, vec![heat.clone(), warm.clone()]),
            (&[FreeSurface, DensityBased], "scalar.left_out", Warning, vec![dye.clone()]),
            (&[DensityBased], "species.left_out", Warning, vec![("species.set", of(json!({"species": {"components": [{"gas": "Methane", "initial": 0.1}]}})))]),
            (&[DensityBased], "physics.gravity_left_out", Warning, vec![("physics.set", json!({"name": "Fluid", "gravity": [0.0, 0.0, -9.81]}))]),
            (&[OneFluid, Lattice], "physics.gravity_no_effect", Info, vec![("physics.set", json!({"name": "Fluid", "gravity": [0.0, 0.0, -9.81]}))]),
            (&[DensityBased], "zone.left_out", Warning, vec![("zone.add", json!({"region": "Tunnel", "zone": disk}))]),
            (&[OneFluid], "boundary.turbulence_left_out", Warning, vec![les.clone(), ("boundary.turbulence_profile", on("Inlet", json!({"profile": gusts})))]),
            (&[OneFluid], "boundary.eddies_left_out", Warning, vec![les.clone(), ("scale_resolving.set", of(json!({"synthetic_inflow": true}))), ("boundary.wind", on("Inlet", json!({"wind": {}})))]),
            (&[OneFluid], "physics.start_left_out", Info, vec![les.clone(), ("initial.set", of(json!({"turbulence": {"intensity": 0.05, "viscosity_ratio": 10.0}})))]),
            (&[OneFluid], "physics.wall_treatment_left_out", Info, vec![les, ("physics.set", json!({"name": "Fluid", "wall_treatment": "low_y_plus"}))]),
            (&[DensityBased], "physics.wall_treatment_left_out", Warning, vec![("physics.set", json!({"name": "Fluid", "wall_treatment": "wall_functions"}))]),
            (&[DensityBased], "energy.turbulent_prandtl_left_out", Warning, vec![("energy.set", of(json!({"energy": {"initial_temperature": 293.15, "turbulent_prandtl": 0.5}})))]),
            (&[TwoFluid], "ventilation.left_out", Warning, vec![("ventilation.set", of(json!({"ventilation": {}})))]),
            (&[TwoFluid], "broadband.left_out", Warning, vec![("broadband_noise.set", of(json!({"broadband_noise": {}})))]),
            (&[TwoFluid], "phase_change.left_out", Warning, vec![heat.clone(), ("material.phase_change", phase_change)]),
            (&[Lattice], "particles.left_out", Warning, vec![("particles.set", of(json!({"particles": {}})))]),
            (&[Lattice], "species.transport_left_out", Warning, vec![("species.add", of(json!({"component": {"gas": "Methane", "initial": 0.1}}))), ("species.transport", of(json!({"transport": {"diffusion": {"model": "schmidt", "schmidt": 0.05}}})))]),
            (&[Lattice], "physics.turbulence_left_out", Info, vec![("physics.set", json!({"name": "Fluid", "turbulence": "realizable_k_epsilon"}))]),
            (&[Lattice], "physics.start_velocity_left_out", Info, vec![("physics.set", json!({"name": "Fluid", "initial": {"type": "uniform", "velocity": [1.0, 0.5, 0.0]}}))]),
            (&[Lattice], "physics.start_left_out", Info, vec![("initial.set", of(json!({"pressure": 5.0}))), ("initial.set", of(json!({"turbulence": {"intensity": 0.05, "viscosity_ratio": 10.0}})))]),
            (&[DensityBased], "physics.start_velocity_left_out", Warning, vec![("region.initial", json!({"region": "Tunnel", "initial": {"type": "uniform", "velocity": [1.0, 0.5, 0.0]}}))]),
            (&[DensityBased], "physics.start_left_out", Warning, vec![("initial.set", of(json!({"pressure": 500.0})))]),
            (&[Lattice], "physics.phases_not_run", Error, vec![("physics.set", json!({"name": "Fluid", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "initial": {"type": "calm_water", "level": 0.0}}))]),
            (&[Lattice], "eulerian.not_run", Error, vec![("eulerian.set", of(json!({"eulerian": crate::eulerian::Eulerian::sand()})))]),
            (&[OneFluid, Gas], "physics.inviscid_not_run", Error, vec![("physics.set", json!({"name": "Fluid", "turbulence": "inviscid"}))]),
            (&[DensityBased], "physics.constant_density_not_run", Error, vec![("physics.set", json!({"name": "Fluid", "equation_of_state": {"type": "constant_density"}}))]),
            (&[Lattice, OneFluid, Gas, DensityBased], "body.motion_left_out", Warning, vec![("body.add", body.clone())]),
            (&[FreeSurface], "body.motion_left_out", Warning, vec![("body.add", still), ("body.add", body.clone())]),
            (&[FreeSurface], "periodic.not_run", Error, vec![("periodic.add", pair.clone())]),
            (&[OneFluid, Lattice, TwoFluid, DensityBased], "physics.statistics_left_out", Warning, vec![("scale_resolving.set", of(json!({"statistics": "on"})))]),
            (&[TwoFluid], "eulerian.zone", Error, vec![("zone.add", json!({"region": "Tunnel", "zone": disk}))]),
            (&[TwoFluid], "eulerian.periodic", Error, vec![("periodic.add", pair.clone())]),
            (&[TwoFluid], "eulerian.interface", Error, vec![("interface.add", join.clone())]),
            (&[TwoFluid], "eulerian.moving_body", Error, vec![("body.add", body)]),
            (&[TwoFluid], "eulerian.non_newtonian", Error, vec![("material.non_newtonian", thick)]),
            (&[TwoFluid], "eulerian.calm_water", Error, vec![("physics.set", json!({"name": "Fluid", "initial": {"type": "calm_water", "level": 0.0}}))]),
            (&[Gas], GAS_NOT_RUN, Error, vec![("physics.set", json!({"name": "Fluid", "gravity": [0.0, 0.0, -9.81]}))]),
            (&[Gas], GAS_NOT_RUN, Error, vec![("radiation.set", of(json!({"radiation": {"model": "p1", "absorption": 0.5}})))]),
            (&[Gas], GAS_NOT_RUN, Error, vec![dye]),
            (&[Gas], GAS_NOT_RUN, Error, vec![("physics.set", json!({"name": "Fluid", "turbulence": "realizable_k_epsilon"}))]),
            (&[Gas], GAS_NOT_RUN, Error, vec![("curvature_correction.set", of(json!({"on": true}))), ("qcr.set", of(json!({"on": true}))), ("kato_launder.set", of(json!({"on": true})))]),
            (&[Gas], GAS_NOT_RUN, Error, vec![("species.set", of(json!({"species": {"components": [{"gas": "Methane", "initial": 0.1}]}})))]),
            (&[Gas], GAS_NOT_RUN, Error, vec![("film.set", of(json!({"film": {}}))), ("particles.set", of(json!({"particles": {}})))]),
            (&[Gas], GAS_NOT_RUN, Error, vec![("solar.set", of(json!({"solar": {}}))), ("ventilation.set", of(json!({"ventilation": {}}))), ("broadband_noise.set", of(json!({"broadband_noise": {}})))]),
            (&[Gas], GAS_NOT_RUN, Error, vec![("zone.add", json!({"region": "Tunnel", "zone": disk})), ("periodic.add", pair), ("interface.add", join)]),
        ];
        for (runners, rule, severity, edits) in &table {
            'runner: for &runner in *runners {
                let mut s = tunnel(runner);
                for (command, params) in edits {
                    edit(&mut s, command, params);
                }
                let first = said(&s, runner).into_iter().find(|i| i.rule == *rule).unwrap_or_else(|| panic!("{runner:?}: no {rule} after {edits:?}, but {:?}", rules(&s, runner)));
                assert_eq!(first.severity, *severity, "{first:?}");
                // take the fixes, one after the other, until nothing of the rule is left
                for _ in 0..edits.len() + 1 {
                    let Some(i) = said(&s, runner).into_iter().find(|i| i.rule == *rule) else { break };
                    let f = i.fix.unwrap_or_else(|| panic!("{runner:?}: {rule} has no fix"));
                    if f.command == "solver.set" {
                        // the case's, not the setup's: another solver, which has what is asked for
                        assert_eq!(f.params["method"]["method"], "fv_rans");
                        continue 'runner;
                    }
                    edit(&mut s, &f.command, &f.params);
                }
                assert!(!rules(&s, runner).iter().any(|r| r == rule), "{runner:?}: {rule} is still said after its fixes: {:?}", said(&s, runner));
            }
        }
    }

    /// The lattice has one value for each property of its fluid, however warm it gets. Without heat it does not get warm.
    #[test]
    fn laws_of_the_temperature_are_left_out_on_the_lattice() {
        let mut m = material("Air").unwrap();
        m.laws.viscosity = Some(crate::property_law::PropertyLaw::PowerLaw { temperature: 300.0, exponent: 0.7 });
        for (runner, warm, left_out) in [(Lattice, false, false), (Lattice, true, true), (OneFluid, true, false)] {
            let mut s = tunnel(runner);
            s.materials.0.retain(|x| x.name != m.name);
            s.materials.add(m.clone());
            if warm {
                edit(&mut s, "energy.set", &of(json!({"energy": {"initial_temperature": 293.15}})));
            }
            assert_eq!(rules(&s, runner).iter().any(|r| r == "properties.laws_left_out"), left_out, "{runner:?}, warm: {warm}: {:?}", rules(&s, runner));
        }
    }

    /// The turbulence of an inlet and the way to start, which `value.set` gives and `value.reset` takes back.
    #[test]
    fn numbers_and_choices_of_your_own_that_are_left_out_are_said() {
        for runner in [Lattice, OneFluid, Gas, FreeSurface, TwoFluid, DensityBased] {
            let mut s = tunnel(runner);
            s.refresh_auto();
            assert_eq!(rules(&s, runner), [""; 0], "{runner:?}, the automatic ones");
            let inlet = s.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Inlet").unwrap();
            inlet.turbulence.get_or_insert_with(|| crate::setup::InletTurbulence::auto(2.0, 1.5e-5)).intensity.set(0.08);
            let i = said(&s, runner);
            assert_eq!(i.iter().map(|i| i.rule.as_str()).collect::<Vec<_>>(), if runner == Lattice { vec!["boundary.turbulence_left_out"] } else { vec![] }, "{runner:?}");
            if let Some(i) = i.first() {
                assert!(i.message.contains("8 %"), "{i:?}");
                assert_eq!(i.fix.as_ref().unwrap().params, json!({"node": "regions/Tunnel/Inlet/turbulence", "field": "intensity"}));
            }
            // an LES has no model to carry it, and makes eddies of it where it is told to
            if matches!(runner, OneFluid | FreeSurface) {
                s.physics.0[0].turbulence = Turbulence::Les;
                let i = said(&s, runner);
                assert_eq!(i.iter().map(|i| (i.rule.as_str(), i.severity)).collect::<Vec<_>>(), [("boundary.turbulence_left_out", Warning)], "{runner:?}");
                let fix = i[0].fix.clone().unwrap();
                assert_eq!(fix.command, if runner == OneFluid { "scale_resolving.set" } else { "value.reset" }, "{runner:?}");
                if runner == OneFluid {
                    edit(&mut s, &fix.command, &fix.params);
                    assert_eq!(rules(&s, runner), [""; 0], "with eddies at the inlet");
                    // they are made at a velocity inlet with one speed; the 8 % stay with an inlet that has a flow rate instead
                    edit(&mut s, "boundary.set", &on("Inlet", json!({"kind": {"type": "volume_flow_inlet", "volume_flow_rate": 5.0}})));
                    assert_eq!(rules(&s, runner), ["boundary.eddies_left_out", "boundary.turbulence_left_out"]);
                }
            }
            for (start, left_out) in [(FlowStart::UniformVelocity, false), (FlowStart::PotentialFlow, !matches!(runner, OneFluid | Gas))] {
                let mut s = tunnel(runner);
                s.physics.0[0].start.set(start);
                assert_eq!(rules(&s, runner), if left_out { vec!["physics.start_left_out"] } else { vec![] }, "{runner:?}, {start:?}");
            }
        }
    }

    /// Time steps of your own, which `value.set` gives and `value.reset` takes back.
    #[test]
    fn time_steps_the_solver_does_not_take_are_said() {
        use crate::setup::TimeStepping;
        for (runner, adaptive, fixed) in [(Lattice, true, true), (OneFluid, false, false), (FreeSurface, false, false), (TwoFluid, true, false), (DensityBased, true, false)] {
            let left_out = |s: &Setup| rules(s, runner).iter().any(|r| r == "physics.time_steps_left_out");
            let mut s = tunnel(runner);
            s.physics.0[0].time_step.set(1e-3);
            assert_eq!(left_out(&s), fixed, "{runner:?}, a time step");
            let mut s = tunnel(runner);
            s.physics.0[0].time_stepping.set(TimeStepping::adaptive());
            assert_eq!(left_out(&s), adaptive, "{runner:?}, adaptive steps");
        }
    }

    /// What is left out only where it would have done something: a wall that slides (the density-based solver slides it)
    /// or that has no friction, a target on the only outlet, a direction straight into the box, wall functions without a
    /// turbulence model, gravity with something it acts on.
    #[test]
    fn nothing_is_said_where_nothing_is_lost() {
        let mut s = tunnel(DensityBased);
        edit(&mut s, "boundary.set", &on("Tunnel sides", json!({"kind": {"type": "wall", "slip": false}})));
        edit(&mut s, "boundary.motion", &on("Tunnel sides", json!({"motion": {"type": "slides", "velocity": [2.0, 0.0, 0.0]}})));
        edit(&mut s, "boundary.target_mass_flow", &on("Outlet", json!({"target_mass_flow": 2.0})));
        assert_eq!(rules(&s, DensityBased), [""; 0]);
        edit(&mut s, "boundary.motion", &on("Tunnel sides", json!({"motion": {"type": "rotating", "rpm": 100.0, "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]}})));
        edit(&mut s, "physics.set", &json!({"name": "Fluid", "turbulence": "inviscid", "wall_treatment": "wall_functions"}));
        assert_eq!(rules(&s, DensityBased), [""; 0], "an inviscid wall does not drag the gas along, turning or not");
        let mut s = tunnel(OneFluid);
        edit(&mut s, "boundary.set", &on("Inlet", json!({"kind": {"type": "total_pressure_inlet", "total_pressure": 50.0, "direction": [3.0, 0.0, 0.0]}})));
        assert_eq!(rules(&s, OneFluid), [""; 0]);
        edit(&mut s, "physics.set", &json!({"name": "Fluid", "gravity": [0.0, 0.0, -9.81]}));
        edit(&mut s, "energy.set", &of(json!({"energy": {"initial_temperature": 293.15, "buoyancy": true}})));
        assert_eq!(rules(&s, OneFluid), [""; 0]);
    }

    /// The density-based solver starts from the gas that comes in, and a region with no way in has none.
    #[test]
    fn a_region_no_gas_comes_into_has_nothing_to_start_from() {
        let mut s = tunnel(DensityBased);
        edit(&mut s, "boundary.type", &on("Inlet", json!({"type": "outlet"})));
        assert_eq!(rules(&s, DensityBased), ["region.no_free_stream"]);
        assert!(s.free_stream(s.regions.get(0).unwrap()).is_none());
    }

    /// Whatever stops the gas in the pressure-based solver is an error of the case's check: here, or by the check whose
    /// rule it carries.
    #[test]
    fn every_refusal_of_a_gas_is_an_error_of_the_check() {
        let edits = [
            ("density.set", of(json!({"density": {"type": "ideal_gas", "reference_pressure": 101325.0}})), "density.two_models"),
            ("mixture.set", of(json!({"mixture": {"diameter": 1e-4, "dispersed": {"type": "particles", "name": "sand", "density": 2650.0}}})), "mixture.compressible"),
            ("eulerian.set", of(json!({"eulerian": crate::eulerian::Eulerian::sand()})), "eulerian.compressible"),
            ("evaporation.set", of(json!({"evaporation": {}})), "lee.one_fluid"),
            ("cavitation.set", of(json!({"cavitation": {}})), "cavitation.one_fluid"),
            ("multiphase.set", of(json!({"multiphase": {"fluids": ["Water"]}})), "multiphase.free_surface"),
            ("surface_tension.set", of(json!({"surface_tension": {}})), "surface_tension.one_fluid"),
            ("waves.set", of(json!({"waves": {"wave": {"kind": "regular", "height": 0.2, "period": 2.0}}})), "waves.no_free_surface"),
            ("material.non_newtonian", json!({"material": "Air", "non_newtonian": {"law": "power_law", "consistency": 0.5, "index": 0.6}}), "physics.non_newtonian_compressible"),
            ("fire.set", of(json!({"fire": {"name": "F", "hrr": {"type": "constant", "hrr": 5e4}, "shape": {"type": "box", "min": [-1.0, -1.0, -1.0], "max": [1.0, 1.0, 1.0]}}})), "fire.compressible"),
        ];
        for (command, params, rule) in &edits {
            let mut s = tunnel(Gas);
            edit(&mut s, command, params);
            let (c, r) = (s.physics.get(0).unwrap(), s.regions.get(0).unwrap());
            assert!(gas_refusals(&s, c, r).iter().any(|i| i.rule == *rule), "{command}: the solver stops at it");
            // (cavitation and more fluids bring a free surface with them, which an ideal gas does not have either)
            let said = if c.free_surface() { "physics.ideal_gas" } else { rule };
            let i = s.issues().into_iter().find(|i| i.rule == said).unwrap_or_else(|| panic!("{command}: the check does not have {said}"));
            assert_eq!(i.severity, Error, "{i:?}");
        }
    }
}
