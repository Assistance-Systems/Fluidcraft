// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the fluid of a lattice Boltzmann run carries, heat, gases and smoke, and the mouths that fluid comes out of or goes
//! into. They come from the case's physics and its boundaries. [`crate::solver::Carried`] is what the solver takes of them,
//! and [`Carries::value`] turns what there is of them in a place into what is shown.
//!
//! # How much there is of each
//!
//! The lattice's fluid keeps its volume, so what goes along with it is something that a volume has.
//!
//! * A **gas** goes along as its share X of the volume (its mole fraction). What is let out of it takes up ṁ/ρ_gas, and mixing
//!   keeps that. Its share Y of the mass, parts per million and whether it can burn come from the X of all the gases.
//! * **Heat** goes along as the temperature over that of the surroundings, T − T₀.
//! * A **passive scalar** goes along as it is.
//!
//! With the density of an ideal gas a cubic metre has less in it the warmer it is, so there they go along as
//!
//! ```text
//!     H = T₀ (1 − T₀/T)   and   Z = X T₀/T.
//! ```
//!
//! Such a cubic metre has the heat ρ c_p (T − T₀) = ρ₀ c_p H over the surroundings, and as much of the gas as Z would be at
//! their temperature. Its density is
//!
//! ```text
//!     ρ/ρ₀ = 1 − (M_c/M₀) H/T₀ + Σ (Z − Z₀) (M − M_c)/M₀
//! ```
//!
//! where M is the molar mass of a gas, M_c that of the one that carries them and M₀ that of the surroundings. So the heat and
//! the gas that are let out, and the lift that they have, are right however hot the gas is. (A gas is taken to hold as much
//! heat a mole as the surroundings do.)
//!
//! # Lift
//!
//! What is lighter or heavier than the surroundings gets the lift of that, g (ρ/ρ₀ − 1). With the density of an ideal gas it has
//! its own inertia too: the same push gives light gas more speed, and the air that mixes into it slows it down by as much as it
//! weighs. That is what makes the plume over a fire swell and shrink ([`Thing::lighter`]). With the Boussinesq model it has the
//! inertia of the surroundings.
//!
//! # Fluid that comes out of a surface
//!
//! A surface of a part that is an inlet is a mouth: the end of a stack, an exhaust pipe, a vent. The lattice lets the fluid out
//! straight from the surface. An outlet with a mass flow of its own draws that in.
//!
//! On the lattice a gas has no less inertia than a quarter of that of the surroundings ([`LIGHTEST`]). What comes out and is
//! lighter still, of the density ρ_e, is let out with the speed u √(ρ_e/ρ_l) and with √(ρ_l/ρ_e) times as much of what it carries
//! over what the surroundings have, where ρ_l is that quarter. Then the push of the jet is the real one's, and so are the heat, the
//! gas and the lift that it brings, and it spreads as the real one does (Thring & Newby 1953). Only over the first few widths of
//! the mouth the speed is not right.
//!
//! # How fast the lattice may run
//!
//! Nothing in it may go faster than about a tenth of a cell in a step. So a jet, or what warm air and light gas make by rising,
//! slows the wind down on the lattice where it is much faster than the wind ([`lattice_speed`]).
//!
//! * M. W. Thring & M. P. Newby (1953), Combustion length of enclosed turbulent jet flames. *Symp. (Int.) Combust.* 4,
//!   789–796.
//! * C. J. Chen & W. Rodi (1980), *Vertical Turbulent Buoyant Jets: A Review of Experimental Data*. Pergamon Press.

mod fires;

pub(crate) use fires::plume_reynolds;
pub use fires::{Burns, InSmoke, Where};

use crate::case::{Case, Precision};
use crate::geometry::{add, dot, Grid, TriMesh, V3};
use crate::moving::side;
use crate::reference::part_geometry;
use crate::solver::carried::LIGHTEST;
use crate::solver::{Behind, Carried, Face, OfWall, OverTime, Place, Source};
use crate::tunnel::{TunnelFaces, TunnelOpts, U_LAT, WIND_PEAK_LAT};
use fluidcraft_case::fire::with_products;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, InletGiven, Material, ThermalBc, ZoneShape};
use fluidcraft_case::species::{self as mix, DensityModel, GasProperties, Species};
use fluidcraft_case::zones::{PhysicsZone, ZoneModel};
use rayon::prelude::*;
use std::f64::consts::TAU;
use std::sync::Arc;

/// What a run's fluid carries, and where that comes from and goes: in metres and seconds.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Carries {
    pub things: Vec<Thing>,
    /// How much of each the fluid has that comes in through a side of the tunnel, `[axis][0 = the − side, 1 = the + side]`.
    /// Empty: as much as at the start.
    pub outside: [[Vec<f64>; 2]; 3],
    pub walls: Vec<Through>,
    pub mouths: Vec<Opens>,
    pub releases: Vec<Release>,
    pub fires: Vec<Burns>,
    /// Whether the gas that carries the others is air, so that it tells how much oxygen there is.
    pub in_air: bool,
    pub leaves: Vec<Leaves>,
    /// The density of an ideal gas, that of the surroundings here, kg/m³. `None`: the fluid has one density.
    pub density: Option<f64>,
    /// The fastest that all this makes the fluid go in still air, m/s.
    pub peak: f64,
    /// What to tell of it.
    pub notes: Vec<String>,
    /// Why no run can be made of it.
    pub wrong: Option<String>,
}

/// Something that the fluid carries.
#[derive(Clone, Debug, PartialEq)]
pub struct Thing {
    pub is: Is,
    /// How fast it spreads in a fluid at rest, m²/s.
    pub diffusivity: f64,
    /// The turbulent Prandtl or Schmidt number.
    pub schmidt: f64,
    /// How much of it there is at the start.
    pub start: f64,
    /// The acceleration of a fluid that has one of it more than `level`, m/s².
    pub lift: V3,
    pub level: f64,
    /// How much of the density of the surroundings one of it more than `level` takes away. 0 where the fluid has one density.
    pub lighter: f64,
    /// The least and the most of it that anything in the run has.
    pub range: [f64; 2],
}

/// What it is, and how there is as much of it as there is.
#[derive(Clone, Debug, PartialEq)]
pub enum Is {
    /// The heat of a fluid whose surroundings are at `reference` K, with the density of an ideal gas or without.
    Heat { reference: f64, ideal: bool },
    /// The share of the volume that a gas has.
    Gas { label: String, properties: GasProperties, carrier: GasProperties },
    Scalar { name: String, unit: String },
}

/// A wall that something goes through.
#[derive(Clone, Debug, PartialEq)]
pub struct Through {
    /// A surface of the parts by its name, or a side of the tunnel (`domain/z-`).
    pub surface: String,
    /// What goes through it, by its place among [`Carries::things`].
    pub thing: usize,
    pub how: How,
}

/// How something goes through a wall.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum How {
    /// The wall has as much of it as this.
    Holds(f64),
    /// There is as much of it behind the wall, which lets `lets` m/s of the difference through.
    Behind { value: f64, lets: f64 },
    /// The wall gives the fluid so much of it, m/s.
    Gives(f64),
}

/// Surfaces of the parts that fluid comes out of, or goes into.
#[derive(Clone, Debug, PartialEq)]
pub struct Opens {
    /// The boundary.
    pub name: String,
    /// Each of them, with its area, m².
    pub surfaces: Vec<(String, f64)>,
    /// How fast it comes out on the lattice, m/s. Less than nothing: it goes in.
    pub speed: f64,
    /// What it has of each thing on the lattice.
    pub has: Vec<f64>,
}

impl Opens {
    /// How large it is, m².
    pub fn area(&self) -> f64 {
        self.surfaces.iter().map(|s| s.1).sum()
    }
}

/// A volume that lets out a gas.
#[derive(Clone, Debug, PartialEq)]
pub struct Release {
    pub name: String,
    pub shape: ZoneShape,
    /// When it begins and when it ends, s.
    pub during: [f64; 2],
    /// How much comes out of it, m³/s, and what that has of each thing: `None`, as the fluid there.
    pub flow: f64,
    pub has: Vec<Option<f64>>,
}

/// The leaves of a zone, which take heat from the air to turn water into vapour.
#[derive(Clone, Debug, PartialEq)]
pub struct Leaves {
    pub shape: ZoneShape,
    /// The place of the heat among [`Carries::things`], and how much less of it there is after a second, K/s.
    pub heat: usize,
    pub takes: f64,
}

/// What the solver takes of a run's [`Carries`].
#[derive(Default)]
pub(crate) struct OnLattice {
    pub mouths: Vec<crate::solver::Mouth>,
    /// What comes out of each of them.
    pub comes: Vec<Vec<f64>>,
    pub what: Vec<Carried>,
    pub sources: Vec<Source>,
    /// What each source is of.
    pub whose: Vec<Whose>,
    /// What to tell of all this.
    pub notes: Vec<String>,
}

/// What a source is of, with its number in the run's [`Carries`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Whose {
    Wall(usize),
    Leaves,
    Fire(usize),
    Zone(usize),
}

impl OnLattice {
    fn lets_out(&mut self, whose: Whose, source: Source) {
        self.whose.push(whose);
        self.sources.push(source);
    }
}

/// How much faster than 1 (F/z)^⅓ the middle of a warm or light plume rises at the height z over its source, where F is the
/// lift that goes up in it, m⁴/s³ (Chen & Rodi 1980).
const PLUME: f64 = 3.5;
/// How much of √(2 g′ L) the air beside a warm wall of the height L gets.
const BESIDE_A_WALL: f64 = 0.5;
/// The most that something may spread on the lattice, cells² a step: with more a cell would give away more than it has.
const SPREADS: f64 = 0.2;
/// How many cells a mouth needs for its jet to have the right width from the start.
const WIDE: f64 = 12.0;
/// The most that a gas is shown to be as warm as its surroundings, times. The air beside a wall that gives it more heat than it can take
/// away may get more of it than any temperature stands for.
const HOTTEST: f64 = 50.0;

/// The case's fluid before it carries anything more.
struct Air<'a> {
    physics: &'a Continuum,
    /// The mixture with its diffusivities worked out for its temperature and pressure.
    mixture: Option<Species>,
    /// The molar masses of its gases and then of the carrier, kg/mol.
    masses: Vec<f64>,
    /// T₀, K, and whether the density is that of an ideal gas.
    reference: f64,
    ideal: bool,
    /// Its density, kg/m³, and its kinematic viscosity, m²/s.
    rho: f64,
    nu: f64,
    /// How much heat a m³ takes to get a degree warmer, J/(m³ K), how fast that spreads, m²/s, and how much larger a volume
    /// gets of it.
    heat: f64,
    spreads: f64,
    expands: f64,
}

impl<'a> Air<'a> {
    /// That of the physics `c`, whose fluid is `m` with the density `rho` and the kinematic viscosity `nu`. An error says why
    /// it cannot be run.
    fn of(c: &'a Continuum, m: Option<&Material>, rho: f64, nu: f64) -> Result<Air<'a>, String> {
        if let Some(e) = c.density.problem() {
            return Err(e);
        }
        let reference = c.energy.as_ref().map_or(mix::STANDARD_TEMPERATURE, |e| e.reference());
        let gas = if let DensityModel::IdealGas { reference_pressure } = c.density { Some(reference_pressure) } else { None };
        let mut air = Air { physics: c, mixture: c.species.clone(), masses: vec![], reference, ideal: gas.is_some(), rho, nu, heat: 0.0, spreads: 0.0, expands: 0.0 };
        let mut specific = None;
        if let Some(s) = &mut air.mixture {
            if let Some(e) = s.problem() {
                return Err(e);
            }
            s.refresh(reference, gas.unwrap_or(mix::STANDARD_PRESSURE));
            let gases: Option<Vec<GasProperties>> = s.components.iter().map(|c| c.props()).chain([s.carrier_props()]).collect();
            let gases = gases.ok_or("a gas of the mixture has no properties")?;
            air.masses = gases.iter().map(|g| g.molar_mass).collect();
            if let Some(pressure) = gas {
                // the surroundings' own density, viscosity and specific heat, as in the finite volumes
                let mut y: Vec<f64> = s.components.iter().map(|c| c.initial).collect();
                y.push((1.0 - y.iter().sum::<f64>()).max(0.0));
                let viscosities: Vec<f64> = gases.iter().map(|g| g.viscosity_at(reference)).collect();
                air.rho = mix::ideal_gas_density(pressure, mix::mixture_molar_mass(&y, &air.masses), reference);
                air.nu = mix::wilke_viscosity(&mix::mole_fractions(&y, &air.masses), &viscosities, &air.masses) / air.rho;
                specific = Some(y.iter().zip(&gases).map(|(y, g)| y * g.specific_heat).sum::<f64>());
            }
        }
        if let DensityModel::Polynomial { coefficients } = &c.density {
            air.rho = DensityModel::polynomial(coefficients, reference);
            air.nu = nu * rho / air.rho;
        }
        if !(air.rho > 0.0 && air.rho.is_finite() && air.nu > 0.0 && air.nu.is_finite()) {
            return Err(format!("the density of the fluid is {} kg/m³ at {reference} K: check its density model, the reference pressure and the reference temperature", air.rho));
        }
        if c.energy.is_some() {
            let name = m.map_or("of the tunnel", |m| m.name.as_str());
            let t = m.and_then(|m| m.thermal).ok_or_else(|| format!("material {name} has no heat properties (specific heat, conductivity, expansion): give it them, or use a built-in one (air, water, sea water)"))?;
            air.heat = air.rho * specific.unwrap_or(t.specific_heat);
            (air.spreads, air.expands) = (t.conductivity / air.heat, t.expansion);
        }
        Ok(air)
    }

    /// What it carries, without what its boundaries bring.
    fn carries(&self) -> Carries {
        let in_air = self.mixture.as_ref().is_some_and(|s| s.carrier_properties.is_none() && mix::library_gas(&s.carrier).is_some_and(|g| g.id == "air"));
        Carries { things: self.things(), density: self.ideal.then_some(self.rho), in_air, ..Default::default() }
    }

    /// How the temperature `t`, K, goes along.
    fn warmth(&self, t: f64) -> f64 {
        warmth(self.reference, self.ideal, t)
    }

    /// The temperature at the start, K.
    fn starts_at(&self) -> f64 {
        self.physics.energy.as_ref().map_or(self.reference, |e| e.initial_temperature)
    }

    /// How much a gas that has the share 1 of the volume goes along as at the temperature `t`, K.
    fn packed(&self, t: f64) -> f64 {
        if self.ideal && self.physics.energy.is_some() { self.reference / t } else { 1.0 }
    }

    /// The shares of the volume that the gases have in a mixture where `given` tells the share of the mass that some of them
    /// have. The others have what they had at the start, and the carrier the rest.
    fn shares(&self, given: impl Fn(&mix::Component) -> Option<f64>) -> Vec<f64> {
        let Some(s) = &self.mixture else { return vec![] };
        let mut y: Vec<f64> = s.components.iter().map(|c| given(c).unwrap_or(c.initial).clamp(0.0, 1.0)).collect();
        y.push((1.0 - y.iter().sum::<f64>()).max(0.0));
        let mut x = mix::mole_fractions(&y, &self.masses);
        x.pop();
        x
    }

    /// The things that it carries.
    fn things(&self) -> Vec<Thing> {
        let g = self.physics.gravity.unwrap_or_default();
        let lift = |lighter: f64| g.map(|g| -g * lighter);
        let mut v = vec![];
        let starts = self.shares(|_| None);
        let gases = self.mixture.as_ref().and_then(|s| {
            let carrier = s.carrier_props()?;
            let whole = carrier.molar_mass + starts.iter().zip(&self.masses).map(|(x, m)| x * (m - carrier.molar_mass)).sum::<f64>();
            Some((s, carrier, whole))
        });
        if let Some(e) = &self.physics.energy {
            let lighter = match &self.physics.density {
                DensityModel::Constant if !e.buoyancy => 0.0,
                DensityModel::Constant | DensityModel::Boussinesq => self.expands,
                DensityModel::IdealGas { .. } => gases.as_ref().map_or(1.0, |(_, carrier, whole)| carrier.molar_mass / whole) / self.reference,
                DensityModel::Polynomial { coefficients } => {
                    let at = |t| DensityModel::polynomial(coefficients, t);
                    -(at(self.reference + 0.5) - at(self.reference - 0.5)) / at(self.reference)
                }
            };
            v.push(Thing {
                is: Is::Heat { reference: self.reference, ideal: self.ideal },
                diffusivity: self.spreads,
                schmidt: e.turbulent_prandtl,
                start: self.warmth(e.initial_temperature),
                lift: lift(lighter),
                level: 0.0,
                lighter: if self.ideal { lighter } else { 0.0 },
                range: [0.0; 2],
            });
        }
        if let Some((s, carrier, whole)) = gases {
            let floats = matches!(self.physics.density, DensityModel::Boussinesq | DensityModel::IdealGas { .. });
            for ((c, share), mass) in s.components.iter().zip(starts).zip(&self.masses) {
                let Some(properties) = c.props() else { continue };
                v.push(Thing {
                    is: Is::Gas { label: c.label(), properties, carrier },
                    diffusivity: c.diffusivity.value,
                    schmidt: s.turbulent_schmidt,
                    start: share * self.packed(self.starts_at()),
                    lift: if floats { lift((carrier.molar_mass - mass) / whole) } else { [0.0; 3] },
                    level: share,
                    lighter: if self.ideal { (carrier.molar_mass - mass) / whole } else { 0.0 },
                    range: [0.0; 2],
                });
            }
        }
        for s in &self.physics.scalars {
            v.push(Thing {
                is: Is::Scalar { name: s.name.clone(), unit: s.unit.clone() },
                diffusivity: s.diffusivity,
                schmidt: s.turbulent_schmidt,
                start: s.initial,
                lift: lift(s.expansion.unwrap_or(0.0)),
                level: s.initial,
                lighter: 0.0,
                range: [0.0; 2],
            });
        }
        v.iter_mut().for_each(|t| t.range = [t.start; 2]);
        v
    }

    /// How much the fluid that comes in through `b` has of each of the `things`.
    fn brought(&self, b: &Boundary, things: &[Thing]) -> Vec<f64> {
        let mut shares = self.shares(|c| b.species.iter().find(|s| c.is(&s.gas)).map(|s| s.mass_fraction)).into_iter();
        let warm = if let Some(ThermalBc::Temperature { value }) = b.thermal { value } else { self.starts_at() };
        let amount = |t: &Thing| match &t.is {
            Is::Heat { .. } => self.warmth(warm),
            Is::Gas { .. } => shares.next().map_or(t.start, |x| x * self.packed(warm)),
            Is::Scalar { name, .. } => b.scalars.iter().find(|s| s.scalar == *name && !s.flux).map_or(t.start, |s| s.value),
        };
        things.iter().map(amount).collect()
    }

    /// The density of a fluid that has `has` of the things, over that of the surroundings: 1 where the density is one.
    fn density(&self, things: &[Thing], has: &[f64]) -> f64 {
        if self.ideal { denser(things, |k| has[k]) } else { 1.0 }
    }

    /// What goes through the wall `b`, by the places of the things.
    fn through(&self, b: &Boundary, things: &[Thing]) -> Vec<(usize, How)> {
        let brought = self.brought(b, things);
        let mut v = vec![];
        for (k, t) in things.iter().enumerate() {
            let how = match &t.is {
                Is::Heat { .. } => match b.thermal {
                    Some(c) => match (c.outside_resistance(b.thin_wall), c) {
                        // (h (T_a − T) is h T_a T/T₀² (H_a − H), and beside the wall T is near T₀)
                        (Some((h, t)), _) => How::Behind { value: self.warmth(t), lets: h / self.heat * if self.ideal { t / self.reference } else { 1.0 } },
                        (None, ThermalBc::Temperature { value }) => How::Holds(self.warmth(value)),
                        (None, ThermalBc::HeatFlux { value }) if value != 0.0 => How::Gives(value / self.heat),
                        _ => continue,
                    },
                    None => continue,
                },
                Is::Gas { label, .. } => {
                    let given = |s: &mix::Component| s.label() == *label && b.species.iter().any(|g| s.is(&g.gas));
                    if !self.mixture.iter().flat_map(|s| &s.components).any(given) {
                        continue;
                    }
                    How::Holds(brought[k])
                }
                Is::Scalar { name, .. } => match b.scalars.iter().find(|s| s.scalar == *name) {
                    Some(s) if s.flux && s.value == 0.0 => continue,
                    Some(s) if s.flux => How::Gives(s.value),
                    Some(s) => How::Holds(s.value),
                    None => continue,
                },
            };
            v.push((k, how));
        }
        v
    }
}

/// How the temperature `t`, K, goes along in a fluid with the reference temperature `reference`.
fn warmth(reference: f64, ideal: bool, t: f64) -> f64 {
    if ideal { reference * (1.0 - reference / t) } else { t - reference }
}

/// T/T₀ of an ideal gas that has the part `h` of T₀ in heat ([`warmth`]), and no more than [`HOTTEST`].
fn hotter(h: f64) -> f64 {
    if h < 1.0 - 1.0 / HOTTEST || h.is_nan() { 1.0 / (1.0 - h) } else { HOTTEST }
}

/// The share of the volume that what goes along as 1 of a gas has, in a fluid that has `of` each of the `things`: T/T₀ with
/// the density of an ideal gas.
fn spread(things: &[Thing], of: impl Fn(usize) -> f64) -> f64 {
    let warmer = |(k, t): (usize, &Thing)| if let Is::Heat { reference, ideal: true } = t.is { Some(hotter(of(k) / reference)) } else { None };
    things.iter().enumerate().find_map(warmer).unwrap_or(1.0)
}

/// The mass of the fluid that has `of` each of the `things`, and that of its surroundings: of as much of it as fills the
/// volume of a mole of the surroundings, kg. 0 without any gas.
fn molar(things: &[Thing], of: impl Fn(usize) -> f64) -> (f64, f64) {
    let gases = || things.iter().enumerate().filter_map(|(k, t)| if let Is::Gas { properties, carrier, .. } = &t.is { Some((k, t, properties.molar_mass, carrier.molar_mass)) } else { None });
    let Some((.., carrier)) = gases().next() else { return (0.0, 0.0) };
    let (mut mass, mut whole) = (carrier / spread(things, &of), carrier);
    for (k, t, m, _) in gases() {
        mass += of(k) * (m - carrier);
        whole += t.level * (m - carrier);
    }
    (mass, whole)
}

/// The density of an ideal gas that has `of` each of the `things`, over that of its surroundings.
fn denser(things: &[Thing], of: impl Fn(usize) -> f64) -> f64 {
    let (mass, whole) = molar(things, &of);
    if whole > 0.0 { mass / whole } else { 1.0 / spread(things, of) }
}

/// The length of `v`.
fn long(v: V3) -> f64 {
    dot(v, v).sqrt()
}

/// How fast the middle of a plume rises that has the lift `f`, m⁴/s³, at a height over its source as large as that is wide.
fn plume(f: f64, wide: f64) -> f64 {
    if f > 0.0 && wide > 0.0 { PLUME * (f / wide).cbrt() } else { 0.0 }
}

/// What the fluid of the wind tunnel of `case` carries, for the run with the settings `o`. Where the density follows what
/// there is in the fluid, the run gets the density and the viscosity of the surroundings.
pub(crate) fn of(case: &Case, o: &mut TunnelOpts) -> Carries {
    let none = Carries::default();
    let Some(region) = case.setup.regions.get(0).filter(|_| case.is_tunnel_region()) else { return none };
    let Some(physics) = case.setup.physics.by_name(&region.physics) else { return none };
    let opens = |b: &Boundary| opening(b) && b.surfaces.iter().any(|s| side(s).is_none());
    let nothing = physics.energy.is_none() && physics.species.is_none() && physics.scalars.is_empty() && physics.fires.is_empty();
    if nothing && !region.boundaries.iter().any(opens) {
        return none;
    }
    let mut c = none;
    let made = with_products(physics).and_then(|smoky| {
        let air = Air::of(smoky.as_ref().unwrap_or(physics), o.fluid.as_ref(), o.rho, o.nu)?;
        (o.rho, o.nu) = (air.rho, air.nu);
        if let Some(m) = &mut o.fluid {
            (m.density, m.viscosity) = (air.rho, air.nu * air.rho);
        }
        let boundaries: Vec<&Boundary> = region.boundaries.iter().collect();
        c.fill(case, o, &air, &boundaries)
    });
    c.wrong = made.err();
    c
}

/// What a run with the physics `c`, whose fluid is `m`, carries, without its boundaries.
pub(crate) fn in_physics(c: &Continuum, m: Option<&Material>) -> Carries {
    let (rho, nu) = m.map_or((1.0, 1.0), |m| (m.density, m.nu()));
    let carries = |smoky: Option<Continuum>| {
        let air = Air::of(smoky.as_ref().unwrap_or(c), m, rho, nu)?;
        let all = air.carries();
        // (a fire that cannot burn stops the run)
        let fires = air.burns(&all.things).unwrap_or_default();
        Ok::<_, String>(Carries { fires, ..all })
    };
    with_products(c).and_then(carries).unwrap_or_default()
}

/// What each cell keeps of what the fluid of a run with the settings `o` carries, bytes: how much there is of each thing
/// before a step and after it, how fast the eddies spread it, and where that makes the fluid lighter or heavier, its speed and its
/// pressure.
pub(crate) fn bytes_per_cell(o: &TunnelOpts) -> usize {
    let value = if o.precision == Precision::Double { 8 } else { 4 };
    match o.carries.things.len() {
        0 => 0,
        n => (2 * (n + 1) + if o.carries.things.iter().any(|t| t.lighter != 0.0) { 8 } else { 0 }) * value,
    }
}

/// About how many times as long a step takes with `things` in the fluid ([`Carries::weighs`]) as without: measured on a
/// processor, and on a graphics card what it reads and writes for them beside the flow.
pub(crate) fn longer(things: usize, on_card: bool) -> f64 {
    match (things, on_card) {
        (0, _) => 1.0,
        (n, false) => 2.8 + 0.9 * n as f64,
        (n, true) => 1.5 + 0.5 * n as f64,
    }
}

/// Whether fluid comes in through `b`, or is drawn out of it, as much as it says.
fn opening(b: &Boundary) -> bool {
    match b.kind {
        BoundaryKind::Inlet { .. } | BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } => true,
        BoundaryKind::Outlet { .. } => b.target_mass_flow.is_some(),
        _ => false,
    }
}

impl Carries {
    fn fill(&mut self, case: &Case, o: &TunnelOpts, air: &Air, boundaries: &[&Boundary]) -> Result<(), String> {
        let physics = air.physics;
        if physics.gravity.is_none() {
            if physics.energy.as_ref().is_some_and(|e| e.buoyancy) {
                return Err("buoyancy needs gravity: switch gravity on in the physics, or the buoyancy off".into());
            }
            if let Some(s) = physics.scalars.iter().find(|s| s.expansion.is_some()) {
                return Err(format!("the buoyancy of scalar {} needs gravity: switch gravity on in the physics, or take its expansion coefficient away", s.name));
            }
        }
        *self = air.carries();
        let plain = case.plain_part();
        let lab = TunnelOpts { parts: case.parts_in_lab().into_owned(), ..o.clone() };
        // (a part that cannot be read stops the run)
        let part = part_geometry(&lab, plain.as_ref().map(|(n, s)| (n.as_str(), s.as_slice()))).ok();
        let size = part.as_ref().map_or([0.0; 3], |p| std::array::from_fn(|a| p.hi[a] - p.lo[a]));
        let e = crate::tunnel::extents(size, o.domain.as_ref());
        let room: V3 = std::array::from_fn(|a| size[a] + e[a][0] + e[a][1]);
        for &b in boundaries {
            let brought = air.brought(b, &self.things);
            let opens = opening(b);
            if opens {
                self.know(&brought);
            }
            let wall = matches!(b.kind, BoundaryKind::Wall { slip: false });
            let through = if wall { air.through(b, &self.things) } else { vec![] };
            for surface in &b.surfaces {
                let (at, area) = (side(surface), |s: &str| part.as_ref().map_or(0.0, |p| p.opening(s).0));
                if let (Some((a, s)), BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. }) = (at, &b.kind) {
                    self.know(&brought);
                    self.outside[a][s] = brought.clone();
                }
                for &(thing, how) in &through {
                    let (area, high) = match at {
                        Some((a, _)) => (room[(a + 1) % 3] * room[(a + 2) % 3], if a == 2 { room[0].min(room[1]) } else { room[2] }),
                        None => (area(surface), size[2]),
                    };
                    self.wall(Through { surface: surface.clone(), thing, how }, area, high);
                }
            }
            if !wall && !opens && matches!(b.kind, BoundaryKind::Wall { .. }) && !air.through(b, &self.things).is_empty() {
                self.notes.push(format!("wall {} has no friction, and is a mirror to the lattice: nothing goes through it", b.name));
            }
            if opens {
                self.mouth(b, air, brought, part.as_deref())?;
            }
        }
        self.release(air);
        self.cool(air, &o.zones);
        self.burn(air, boundaries, part.as_deref())
    }

    /// Something in the run has `has` of each of the things.
    fn know(&mut self, has: &[f64]) {
        for (t, v) in self.things.iter_mut().zip(has) {
            t.range = [t.range[0].min(*v), t.range[1].max(*v)];
        }
    }

    /// The acceleration of a fluid that has `has` of the things, m/s².
    fn lift(&self, has: impl Iterator<Item = f64>) -> f64 {
        long(self.things.iter().zip(has).fold([0.0; 3], |sum, (t, v)| std::array::from_fn(|a| sum[a] + t.lift[a] * (v - t.level))))
    }

    /// Something goes through a wall that has the area `area`, m², and is `high`, m.
    fn wall(&mut self, w: Through, area: f64, high: f64) {
        let t = &mut self.things[w.thing];
        let lift = long(t.lift);
        let rises = match w.how {
            How::Holds(v) | How::Behind { value: v, .. } => {
                t.range = [t.range[0].min(v), t.range[1].max(v)];
                BESIDE_A_WALL * (2.0 * lift * (v - t.start).abs() * high).sqrt()
            }
            How::Gives(v) => {
                t.range[usize::from(v > 0.0)] = if v > 0.0 { f64::INFINITY } else { f64::NEG_INFINITY };
                plume(lift * v.abs() * area, area.sqrt())
            }
        };
        self.peak = self.peak.max(rises);
        self.walls.push(w);
    }

    /// The boundary `b` is a mouth of the part, out of which comes what has `brought` of each thing.
    fn mouth(&mut self, b: &Boundary, air: &Air, brought: Vec<f64>, part: Option<&crate::reference::PartGeometry>) -> Result<(), String> {
        let on: Vec<(String, (f64, V3))> = b.surfaces.iter().filter(|s| side(s).is_none()).map(|s| (s.clone(), part.map_or((0.0, [0.0; 3]), |p| p.opening(s)))).collect();
        let area: f64 = on.iter().map(|s| s.1 .0).sum();
        if on.is_empty() || part.is_none() {
            return Ok(());
        }
        if area <= 0.0 {
            return Err(format!("boundary {}: the part has no such surface with an area", b.name));
        }
        let dense = air.density(&self.things, &brought);
        // (m³/s, of what comes out)
        let flow = match b.kind {
            BoundaryKind::Inlet { speed, direction, given } => match b.mass_flow {
                Some(m) => m / (air.rho * dense),
                None if given == InletGiven::Normal => speed * area,
                None => {
                    let out = on.iter().fold([0.0; 3], |sum: V3, s| std::array::from_fn(|a| sum[a] + s.1 .1[a]));
                    let way = fluidcraft_case::setup::unit(direction).unwrap_or_default();
                    let straight = dot(way, out).abs() / long(out).max(1e-300);
                    if straight < 0.98 {
                        let off = straight.clamp(0.0, 1.0).acos().to_degrees();
                        self.notes.push(format!("the flow of inlet {} is set {off:.0}° off the direction straight out of its surface: the lattice lets as much out, but straight", b.name));
                    }
                    speed * dot(way, out).abs()
                }
            },
            BoundaryKind::MassFlowInlet { mass_flow_rate, .. } => mass_flow_rate / (air.rho * dense),
            BoundaryKind::VolumeFlowInlet { volume_flow_rate, .. } => volume_flow_rate,
            _ => -b.target_mass_flow.unwrap_or(0.0) / air.rho,
        };
        // as much push, heat and gas as what comes out has, also where the lattice gives it more inertia
        let part = (dense / dense.max(LIGHTEST)).sqrt();
        let (slower, more) = if flow > 0.0 { (part, 1.0 / part) } else { (1.0, 1.0) };
        let has: Vec<f64> = self.things.iter().zip(&brought).map(|(t, v)| t.start + (v - t.start) * more).collect();
        let speed = flow * slower / area;
        let lifted = if flow > 0.0 { 2.0 * self.lift(has.iter().copied()) * area.sqrt() } else { 0.0 };
        self.peak = self.peak.max((speed * speed + lifted).sqrt());
        self.mouths.push(Opens { name: b.name.clone(), surfaces: on.into_iter().map(|(n, s)| (n, s.0)).collect(), speed, has });
        Ok(())
    }

    /// The zones that let out a gas.
    fn release(&mut self, air: &Air) {
        let Some(s) = &air.mixture else { return };
        let gases: Vec<usize> = (0..self.things.len()).filter(|&k| matches!(self.things[k].is, Is::Gas { .. })).collect();
        // the gas by itself, at the temperature and the pressure of the surroundings
        let all = air.packed(air.starts_at());
        for z in &s.releases {
            let Some(k) = s.components.iter().position(|c| c.is(&z.gas)) else { continue };
            let mut has = vec![None; self.things.len()];
            gases.iter().enumerate().for_each(|(i, &t)| has[t] = Some(if i == k { all } else { 0.0 }));
            let only: Vec<f64> = has.iter().zip(&self.things).map(|(h, t)| h.unwrap_or(t.start)).collect();
            let flow = z.mass_flow / (air.rho * denser(&self.things, |k| only[k]));
            self.know(&only);
            let wide = z.size();
            let lift = self.lift(only.iter().copied());
            self.peak = self.peak.max(plume(lift * flow, wide)).max(flow / (wide * wide));
            let ends = z.duration.map_or(f64::INFINITY, |d| z.start + d);
            self.releases.push(Release { name: z.name.clone(), shape: z.shape.clone(), during: [z.start, ends], flow, has });
        }
    }

    /// The leaves of the zones of plants.
    fn cool(&mut self, air: &Air, zones: &[PhysicsZone]) {
        let Some(heat) = self.things.iter().position(|t| matches!(t.is, Is::Heat { .. })) else { return };
        for z in zones {
            let ZoneModel::Vegetation(plants) = &z.model else { continue };
            if plants.cooling > 0.0 {
                let (takes, volume) = (plants.cooling / air.heat, z.shape.volume());
                self.things[heat].range[0] = f64::NEG_INFINITY;
                self.peak = self.peak.max(plume(long(self.things[heat].lift) * takes * volume, volume.cbrt()));
                self.leaves.push(Leaves { shape: z.shape.clone(), heat, takes });
            }
        }
    }

    /// Whether surfaces of the part let anything out or through.
    pub fn by_surface(&self) -> bool {
        !self.mouths.is_empty() || self.walls.iter().any(|w| side(&w.surface).is_none())
    }

    /// Whether the fluid carries anything, or comes out of the parts.
    pub fn is_empty(&self) -> bool {
        self.things.is_empty() && self.mouths.is_empty()
    }

    /// What the solver takes of all this on `grid`, the coarsest one of a tunnel with the sides `faces` round `mesh`, in steps of
    /// `dt` s, with `levels` of finer cells in it.
    pub(crate) fn on_lattice(&self, faces: &TunnelFaces, mesh: &TriMesh, grid: &Grid, dt: f64, levels: u32) -> Result<OnLattice, String> {
        if let Some(e) = &self.wrong {
            return Err(e.clone());
        }
        let (dx, mut on) = (grid.dx, OnLattice { notes: self.notes.clone(), ..Default::default() });
        let names = crate::geometry::Shape::surface_names(mesh);
        let surface = |name: &str| names.iter().position(|n| n == name).map(|k| k as u32);
        for m in &self.mouths {
            for (name, area) in &m.surfaces {
                let Some(k) = surface(name) else {
                    on.notes.push(format!("{} is on the surface {name}, and the part has none of that name: nothing comes out of it", m.name));
                    continue;
                };
                on.mouths.push(crate::solver::Mouth { obstacle: 0, surface: Some(k), flow: m.speed * dt / dx * area });
                on.comes.push(m.has.clone());
            }
            let wide = m.area().sqrt() / dx * f64::from(1u32 << levels);
            if wide < WIDE && m.speed > 0.0 {
                on.notes.push(format!("the opening {} is {wide:.1} cells wide: a jet needs about {WIDE:.0} to be as wide as it should from the start (finer cells there, or a larger opening)", m.name));
            }
        }
        for (k, t) in self.things.iter().enumerate() {
            let still = t.diffusivity * dt / (dx * dx);
            if still * f64::from(1u32 << levels) > SPREADS {
                return Err(format!("{} spreads too fast in this fluid for the lattice: {:.2} cells² in a step of the finest cells, and {SPREADS} is the most. Use larger cells, a higher speed, or the finite-volume solver", t.name(), still * f64::from(1u32 << levels)));
            }
            let mut walls = vec![];
            for (n, w) in self.walls.iter().enumerate().filter(|(_, w)| w.thing == k) {
                let of = match side(&w.surface) {
                    // (a side that is a mirror has nothing to go through, as the ground under a wind with a friction of its own)
                    Some((a, s)) if faces.kinds[a][s] == Face::Wall => OfWall::Side(a, s),
                    Some(_) => {
                        on.notes.push(format!("nothing of the {} goes through {}, which is a mirror to the lattice", t.name(), w.surface));
                        continue;
                    }
                    None => match surface(&w.surface) {
                        Some(k) => OfWall::Obstacle(0, Some(k)),
                        None => {
                            on.notes.push(format!("the {} of wall {} is left out: the part has no surface of that name", t.name(), w.surface));
                            continue;
                        }
                    },
                };
                match w.how {
                    How::Holds(value) => walls.push((of, Behind { value, resists: 0.0 })),
                    How::Behind { value, lets } => walls.push((of, Behind { value, resists: dx / (lets * dt) })),
                    How::Gives(v) => {
                        let gives = (0..self.things.len()).map(|i| if i == k { v * dt / dx } else { 0.0 }).collect();
                        on.lets_out(Whose::Wall(n), Source { at: Place::Wall(of), during: [0.0, f64::INFINITY], course: None, fluid: 0.0, has: vec![], gives });
                    }
                }
            }
            on.what.push(Carried {
                still,
                schmidt: t.schmidt,
                start: crate::solver::everywhere(t.start),
                outside: self.comes_in(k, faces, grid),
                range: t.range,
                lifts: t.lift.map(|g| g * dt * dt / dx),
                level: t.level,
                lighter: t.lighter,
                walls,
            });
        }
        for l in &self.leaves {
            let shape = l.shape.clone();
            let gives = (0..self.things.len()).map(|i| if i == l.heat { -l.takes * dt } else { 0.0 }).collect();
            on.lets_out(Whose::Leaves, Source { at: Place::Each(Arc::new(move |p| shape.contains(p))), during: [0.0, f64::INFINITY], course: None, fluid: 0.0, has: vec![], gives });
        }
        for (n, b) in self.fires.iter().enumerate() {
            let Some(at) = &b.at else { continue };
            on.lets_out(Whose::Fire(n), b.source(at, dx, dt, levels));
        }
        for (n, r) in self.releases.iter().enumerate() {
            let shape = r.shape.clone();
            let source = Source {
                at: Place::Volume(Arc::new(move |p| shape.contains(p))),
                during: r.during.map(|t| t / dt),
                course: None,
                fluid: r.flow * dt / dx.powi(3),
                has: r.has.clone(),
                gives: vec![],
            };
            on.lets_out(Whose::Zone(n), source);
        }
        Ok(on)
    }

    /// What to tell of the sources `whose` by the level of the lattice that each is on (the coarsest one; `None`: no cell of the fluid is
    /// in it or beside it), where the first level has cells of `dx` m. A zone or a fire that has no cell lets out nothing: an error.
    pub(crate) fn placed(&self, whose: &[Whose], on: &[Option<usize>], dx: f64) -> Result<Vec<String>, String> {
        let mut told = vec![];
        for (whose, on) in whose.iter().zip(on) {
            match (*whose, on) {
                (Whose::Zone(k), None) => return Err(format!("release zone {} holds no cell of the lattice: make the zone larger, or the cells smaller", self.releases[k].name)),
                (Whose::Fire(k), None) => return Err(format!("fire {} holds no cell of the lattice: make it larger, or the cells smaller", self.fires[k].fire.name)),
                (Whose::Fire(k), Some(level)) => told.extend(self.fires[k].told(dx / f64::from(1u32 << level))),
                (Whose::Wall(k), None) => told.push(format!("wall {} has no cell of the fluid beside it: nothing comes from it", self.walls[k].surface)),
                _ => {}
            }
        }
        Ok(told)
    }

    /// How much there is of the thing `k` in what comes in through the sides `faces` of a tunnel on `grid`, by where that is.
    fn comes_in(&self, k: usize, faces: &TunnelFaces, grid: &Grid) -> crate::solver::Amount {
        let (first, dims) = (grid.origin, grid.dims());
        let last: V3 = std::array::from_fn(|a| first[a] + (dims[a] as f64 - 1.0) * grid.dx);
        let (half, start) = (0.5 * grid.dx, self.things[k].start);
        // the sides that let it in, those with a speed of their own before those that hold the pressure
        let mut sides: Vec<(usize, usize, f64)> = vec![];
        for kind in [Face::Velocity, Face::Pressure] {
            for (a, s) in (0..6).map(|i| (i / 2, i % 2)).filter(|&(a, s)| faces.kinds[a][s] == kind) {
                sides.push((a, s, self.outside[a][s].get(k).copied().unwrap_or(start)));
            }
        }
        Arc::new(move |p: V3| {
            let on = |a: usize, s: usize| if s == 0 { p[a] < first[a] + half } else { p[a] > last[a] - half };
            sides.iter().find(|(a, s, _)| on(*a, *s)).map_or(start, |s| s.2)
        })
    }

    /// The fields that are shown of all this, each with its name and its unit.
    pub fn shown(&self) -> Vec<(Shown, String, &str)> {
        let mut v: Vec<(Shown, String, &str)> = vec![];
        let mut burns = false;
        for (k, t) in self.things.iter().enumerate() {
            match &t.is {
                Is::Heat { .. } => v.push((Shown::Temperature(k), "Temperature".into(), "K")),
                Is::Gas { label, properties, .. } => {
                    v.push((Shown::MassFraction(k), format!("{label} mass fraction"), "kg/kg"));
                    v.push((Shown::MoleFraction(k), format!("{label} mole fraction"), "mol/mol"));
                    v.push((Shown::PartsPerMillion(k), format!("{label} concentration"), "ppm"));
                    v.push((Shown::VolumePercent(k), format!("{label} volume percent"), "vol-%"));
                    burns |= properties.flammability.is_some();
                }
                Is::Scalar { name, unit } => v.push((Shown::Scalar(k), name.clone(), unit)),
            }
        }
        if burns {
            v.push((Shown::OfLowerLimit, "Fraction of LFL".into(), ""));
            v.push((Shown::Flammable, "Flammable cloud".into(), ""));
        }
        if self.density.is_some() {
            v.push((Shown::Density, "Density".into(), "kg/m³"));
        }
        v.extend(self.smoke());
        v
    }

    /// Those of them that are shown in the mean over time too, as they are then called: one for each thing, and how far one can see through
    /// the smoke of a fire. They are those of what a cell has in the mean, so that a gas or heat counts by how dense the fluid is.
    pub fn over_time(&self) -> Vec<(Shown, String, &str)> {
        self.shown().into_iter().filter_map(|(shown, name, unit)| {
            let name = match shown {
                Shown::Temperature(_) => "Mean temperature".to_string(),
                Shown::Smoke(InSmoke::Visibility) => "Mean visibility".to_string(),
                Shown::PartsPerMillion(_) | Shown::Scalar(_) => format!("Mean {name}"),
                _ => return None,
            };
            Some((shown, name, unit))
        }).collect()
    }

    /// The fields that a run with all this can read at a point: the velocity, the pressure and these, and what they are `over_time` in one
    /// that keeps that.
    pub fn at_points(&self, over_time: bool) -> Vec<String> {
        let now = ["Velocity", "Pressure"].map(String::from).into_iter().chain(self.shown().into_iter().map(|s| s.1));
        let mean = OverTime::ALL.map(|f| f.name().0.to_string()).into_iter().chain(self.over_time().into_iter().map(|s| s.1));
        now.chain(mean.filter(|_| over_time)).collect()
    }

    /// The field called `name`.
    pub fn field(&self, name: &str) -> Option<Shown> {
        self.shown().into_iter().find(|s| s.1 == name).map(|s| s.0)
    }

    /// One of these fields where the fluid has `has` of each of the things.
    pub fn value(&self, shown: Shown, has: &[f64]) -> f64 {
        // (before a mouth there may be more on the lattice than comes out of it)
        let of = |k: usize| if has[k].is_nan() { has[k] } else { has[k].clamp(self.things[k].range[0], self.things[k].range[1]) };
        // (in the middle of a fire there may be less air than it says that it uses)
        let share = |k: usize| (of(k) * spread(&self.things, of)).min(1.0);
        let burns = || -> Vec<(f64, [f64; 2])> {
            let gas = |(k, t): (usize, &Thing)| if let Is::Gas { properties, .. } = &t.is { properties.flammability.map(|limits| (share(k), limits)) } else { None };
            self.things.iter().enumerate().filter_map(gas).collect()
        };
        match shown {
            Shown::Temperature(k) => match self.things[k].is {
                Is::Heat { reference, ideal: true } => reference * hotter(of(k) / reference),
                Is::Heat { reference, .. } => reference + of(k),
                _ => f64::NAN,
            },
            Shown::MassFraction(k) => match &self.things[k].is {
                Is::Gas { properties, .. } => (of(k) * properties.molar_mass / molar(&self.things, of).0).min(1.0),
                _ => f64::NAN,
            },
            Shown::MoleFraction(k) => share(k),
            Shown::PartsPerMillion(k) => 1e6 * share(k),
            Shown::VolumePercent(k) => 100.0 * share(k),
            Shown::Scalar(k) => of(k),
            Shown::OfLowerLimit => mix::fraction_of_lfl(&burns()),
            Shown::Flammable => f64::from(u8::from(mix::flammable(&burns()))),
            Shown::Density => self.density.unwrap_or(f64::NAN) * denser(&self.things, of),
            Shown::Smoke(what) => self.of_smoke(what, of),
        }
    }

    /// As how many things a step takes its time for them all: light gas with an inertia of its own takes about as long as two more.
    pub fn weighs(&self) -> usize {
        self.things.len() + if self.things.iter().any(|t| t.lighter != 0.0) { 2 } else { 0 }
    }

    /// All of these fields in `cells` cells, where `amount` tells how much a cell has of a thing.
    pub fn fields(&self, cells: usize, amount: impl Fn(usize, usize) -> f64 + Sync) -> Vec<Vec<f64>> {
        self.fields_of(self.shown().into_iter().map(|s| s.0), cells, amount)
    }

    /// The fields `shown` in `cells` cells.
    pub fn fields_of(&self, shown: impl Iterator<Item = Shown>, cells: usize, amount: impl Fn(usize, usize) -> f64 + Sync) -> Vec<Vec<f64>> {
        let n = self.things.len();
        let field = |shown: Shown| {
            let at = |has: &mut Vec<f64>, cell: usize| {
                has.clear();
                has.extend((0..n).map(|k| amount(k, cell)));
                self.value(shown, has)
            };
            (0..cells).into_par_iter().map_init(Vec::new, at).collect()
        };
        shown.map(field).collect()
    }
}

/// A field that is shown of what a run carries: of one of its things, or of all of them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shown {
    Temperature(usize),
    MassFraction(usize),
    MoleFraction(usize),
    PartsPerMillion(usize),
    VolumePercent(usize),
    Scalar(usize),
    /// How much there is of the gases that burn, over the least that does.
    OfLowerLimit,
    /// 1 where it can burn, and 0 elsewhere.
    Flammable,
    Density,
    /// What there is in the smoke of the fires.
    Smoke(InSmoke),
}

impl Thing {
    /// What it is called in a message.
    pub fn name(&self) -> &str {
        match &self.is {
            Is::Heat { .. } => "heat",
            Is::Gas { label: name, .. } | Is::Scalar { name, .. } => name,
        }
    }
}

/// The lattice speed that stands for the tunnel's speed: [`U_LAT`], or less where a jet or a plume beside the wind would go
/// faster than [`WIND_PEAK_LAT`].
pub(crate) fn lattice_speed(o: &TunnelOpts) -> f64 {
    let peak = o.speed.hypot(o.carries.peak);
    if o.speed > 0.0 && peak * U_LAT > WIND_PEAK_LAT * o.speed {
        WIND_PEAK_LAT * o.speed / peak
    } else {
        U_LAT
    }
}

/// How fast still air stirs at the start where something rises in it, as a share of how fast that rises: 0.02 m/s over a gas burner.
const STIRS: f64 = 4e-3;

/// How many waves it stirs in, and how many of the finest cells the shortest and the longest of them are long.
const WAVES: usize = 16;
const LONG: [f64; 2] = [4.0, 20.0];

impl Carries {
    /// Whether anything rises, or sinks, in air that is still but for that.
    fn rises_in_still_air(&self, faces: &TunnelFaces) -> bool {
        self.peak > 0.0 && faces.still() && self.things.iter().any(|t| t.lift != [0.0; 3])
    }

    /// Whether a plume goes up in this run: over a fire, or in still air.
    pub(crate) fn plume(&self, faces: Option<&TunnelFaces>) -> bool {
        !self.fires.is_empty() || faces.is_some_and(|f| self.rises_in_still_air(f))
    }

    /// How the air goes at the start of a run where a plume rises in still air: about how fast, m/s, and how fast at a place (m). `None`:
    /// there is a wind, or nothing rises.
    ///
    /// The air of a room is never quite still. In a run where it is, the plume over a fire in the middle stays alike on all sides until the
    /// rounding of the numbers has grown, which takes seconds and as many as the computer likes. A real plume swings and breaks up
    /// at once. So the air has a few waves in it that draw nowhere together, the same ones in every run.
    pub(crate) fn stirred(&self, faces: &TunnelFaces, cell: f64) -> Option<(f64, impl Fn(V3) -> V3 + Sync)> {
        if !self.rises_in_still_air(faces) {
            return None;
        }
        let speed = STIRS * self.peak;
        let wave = |k: usize| {
            // (parts of a whole that never come back to where they were, so that no two waves are alike)
            let part = |step: f64| (k as f64 * step).fract();
            let up = 1.0 - (2 * k + 1) as f64 / WAVES as f64;
            let flat = (1.0 - up * up).sqrt();
            let ((s, c), (t, r)) = ((TAU * part(0.618_033_988_75)).sin_cos(), (TAU * part(0.754_877_666_25)).sin_cos());
            let across = add([-s, c, 0.0].map(|v| v * r), [-up * c, -up * s, flat].map(|v| v * t));
            let long = cell * LONG[0] * (LONG[1] / LONG[0]).powf(part(0.569_840_291));
            ([flat * c, flat * s, up].map(|v| v * TAU / long), across.map(|v| v * speed * (2.0 / WAVES as f64).sqrt()), TAU * part(0.414_213_562_37))
        };
        let waves: Vec<(V3, V3, f64)> = (0..WAVES).map(wave).collect();
        let goes = move |p: V3| {
            waves.iter().fold([0.0; 3], |u, (along, most, start)| {
                let now = (dot(*along, p) + start).sin();
                add(u, most.map(|v| v * now))
            })
        };
        Some((speed, goes))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::inside::tests::part;
    use crate::parts::{Axis, PartSource};
    use fluidcraft_case::setup::SetupEdit;
    use fluidcraft_case::species::{Component, ReleaseZone, SpeciesCondition};
    use fluidcraft_case::thermal::{Energy, PassiveScalar, ScalarCondition};

    const SPEED: f64 = 5.0;
    pub(super) const T0: f64 = 288.15;
    pub(super) const TOP: &str = "Part surface Top";
    const UP: V3 = [0.0, 0.0, 1.0];

    pub(super) fn physics(c: &mut Case) -> &mut Continuum {
        let name = c.setup.regions.0[0].physics.clone();
        c.setup.physics.0.iter_mut().find(|p| p.name == name).unwrap()
    }

    pub(super) fn boundary<'a>(c: &'a mut Case, name: &str) -> &'a mut Boundary {
        c.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == name).unwrap()
    }

    /// A stack 10 m high and 2 m wide in a wind of 5 m/s. Its top is a boundary of its own, of the kind `top`.
    pub(super) fn stack(top: BoundaryKind) -> Case {
        let mut c = Case::default();
        c.tunnel.speed = SPEED;
        c.tunnel.parts = vec![part("Stack", PartSource::Cylinder { radius: 1.0, length: 10.0, axis: Axis::Z })];
        c.sync_setup();
        c.setup.apply(SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Part surface".into() }).unwrap();
        boundary(&mut c, TOP).kind = top;
        physics(&mut c).gravity = Some([0.0, 0.0, -9.81]);
        c
    }

    fn gases(c: &mut Case, names: &[&str]) {
        physics(c).species = Some(Species { components: names.iter().map(|g| Component::of(g)).collect(), ..Default::default() });
    }

    fn air(speed: f64) -> BoundaryKind {
        BoundaryKind::Inlet { speed, direction: UP, given: InletGiven::SpeedAndDirection }
    }

    pub(super) fn near(a: f64, b: f64, off: f64) -> bool {
        (a - b).abs() <= off * b.abs().max(1e-300)
    }

    #[test]
    fn a_case_without_any_carries_nothing() {
        let c = stack(BoundaryKind::Wall { slip: false });
        let o = c.tunnel_opts();
        assert_eq!(o.carries, Carries::default());
        assert!(o.carries.is_empty() && lattice_speed(&o) == U_LAT);
    }

    /// The run has the air as it is at the temperature that it starts at. The case keeps the material that it has, and one that you change
    /// while the heat is on.
    #[test]
    fn heat_leaves_the_material_of_the_case_alone() {
        let mut c = stack(BoundaryKind::Wall { slip: false });
        gases(&mut c, &["co2"]);
        let was = c.tunnel_material().unwrap();
        let p = physics(&mut c);
        (p.energy, p.density) = (Some(Energy::at(T0 + 50.0)), DensityModel::ideal_gas());
        let warm = 101_325.0 * 0.028_965 / 8.314_463 / (T0 + 50.0);
        for _ in 0..2 {
            c.sync_setup();
            assert_eq!(c.tunnel_material().unwrap(), was);
            assert!(near(c.tunnel_opts().rho, warm, 1e-3) && was.density > 1.1 * warm, "{} from {}", c.tunnel_opts().rho, was.density);
        }
        c.setup.materials.0.iter_mut().find(|m| m.name == was.name).unwrap().viscosity *= 2.0;
        c.sync_setup();
        assert_eq!(c.tunnel_material().unwrap().viscosity, 2.0 * was.viscosity);
        assert!(near(c.tunnel.nu, 2.0 * was.nu(), 1e-9), "{} from {}", c.tunnel.nu, was.nu());
    }

    /// Heat, the gases and the scalars, in that order, each with what lifts it.
    #[test]
    fn heat_gases_and_smoke_come_from_the_physics() {
        let mut c = stack(BoundaryKind::Wall { slip: false });
        gases(&mut c, &["co2", "ch4"]);
        let p = physics(&mut c);
        p.energy = Some(Energy { buoyancy: true, ..Energy::at(T0) });
        p.species.as_mut().unwrap().components[0].initial = 0.01;
        p.scalars = vec![PassiveScalar { name: "Smoke".into(), unit: "mg/m³".into(), diffusivity: 2e-5, turbulent_schmidt: 0.9, initial: 3.0, fraction: false, expansion: Some(-0.02) }];
        let o = c.tunnel_opts();
        let v = &o.carries;
        assert_eq!(v.wrong, None);
        assert_eq!(v.things.iter().map(Thing::name).collect::<Vec<_>>(), ["heat", "CO2", "CH4", "Smoke"]);
        let [heat, co2, ch4, smoke] = &v.things[..] else { panic!() };
        // warm air rises by g over T, whatever the density model: it is that of air
        assert!(near(heat.lift[2], 9.81 / T0, 0.01) && heat.start == 0.0, "{heat:?}");
        assert!(near(heat.diffusivity, o.nu / 0.71, 0.05), "{heat:?}");
        // with one density the gases have no lift of their own
        assert!(co2.lift == [0.0; 3] && ch4.lift == [0.0; 3]);
        // 1 % by mass is 0.66 % by volume
        assert!(near(co2.start, 0.0066, 0.01) && co2.level == co2.start && ch4.start == 0.0, "{co2:?}");
        assert!(near(smoke.lift[2], -9.81 * 0.02, 1e-12) && (smoke.start, smoke.level, smoke.schmidt) == (3.0, 3.0, 0.9), "{smoke:?}");
        // with Boussinesq's density they have: by how much heavier they are than the air
        physics(&mut c).density = DensityModel::Boussinesq;
        let v = c.tunnel_opts().carries;
        assert!(near(v.things[1].lift[2], -9.81 * (44.01 / 28.96 - 1.0), 0.01), "{:?}", v.things[1]);
        assert!(near(v.things[2].lift[2], 9.81 * (1.0 - 16.04 / 28.96), 0.01), "{:?}", v.things[2]);
        // the finite volumes carry them themselves
        c.solver.method = crate::case::SolverMethod::FvRans { time: crate::case::TimeScheme::Steady, turbulence: crate::case::RansModel::KOmegaSst };
        assert_eq!(c.tunnel_opts().carries, Carries::default());
    }

    /// Where a plume rises in still air, the air stirs a little at the start: about as much everywhere, without drawing together, and the same
    /// in every run. In a wind it does not, nor where nothing rises.
    #[test]
    fn still_air_stirs_a_little_where_a_plume_rises() {
        let still = TunnelFaces { kinds: [[Face::Pressure; 2]; 3], free_stream: [0.0; 3], ..TunnelFaces::legacy(SPEED) };
        let heat = Thing { is: Is::Heat { reference: T0, ideal: false }, diffusivity: 2e-5, schmidt: 0.85, start: 0.0, lift: [0.0, 0.0, 0.03], level: 0.0, lighter: 0.0, range: [0.0, 100.0] };
        let warm = Carries { things: vec![heat], peak: 5.0, ..Default::default() };
        let ((speed, goes), (_, again)) = (warm.stirred(&still, 0.1).unwrap(), warm.stirred(&still, 0.1).unwrap());
        assert!(near(speed, 0.02, 1e-12), "{speed}");
        let places: Vec<V3> = (0..20_000).map(|k| [2f64.sqrt(), 3f64.sqrt(), 5f64.sqrt()].map(|s| 40.0 * (k as f64 * s).fract())).collect();
        let mean = places.iter().map(|p| dot(goes(*p), goes(*p))).sum::<f64>() / places.len() as f64;
        assert!(near(mean.sqrt(), speed, 0.05), "{}", mean.sqrt());
        for p in &places[..200] {
            let along = |a: usize, d: f64| goes(std::array::from_fn(|k| p[k] + if k == a { d } else { 0.0 }))[a];
            let draws = (0..3).map(|a| (along(a, 1e-4) - along(a, -1e-4)) / 2e-4).sum::<f64>();
            assert!(draws.abs() < 1e-4 * speed / 0.1 && goes(*p) == again(*p), "{p:?}: {draws}");
        }
        assert!(warm.stirred(&TunnelFaces::legacy(SPEED), 0.1).is_none());
        let level = Carries { things: vec![Thing { lift: [0.0; 3], ..warm.things[0].clone() }], ..warm.clone() };
        assert!(level.stirred(&still, 0.1).is_none());
        let windy = TunnelFaces::legacy(SPEED);
        assert_eq!([warm.plume(Some(&still)), warm.plume(Some(&windy)), warm.plume(None), level.plume(Some(&still))], [true, false, false, false]);
    }

    /// Each way to say how much comes out of a surface, or goes into it.
    #[test]
    fn a_surface_lets_out_what_its_boundary_says() {
        let speed = |kind: BoundaryKind, change: &dyn Fn(&mut Boundary)| {
            let mut c = stack(kind);
            change(boundary(&mut c, TOP));
            let o = c.tunnel_opts();
            assert_eq!((o.carries.wrong.clone(), o.carries.mouths.len()), (None, 1));
            let m = o.carries.mouths[0].clone();
            assert!(near(m.area(), std::f64::consts::PI, 0.01) && m.surfaces[0].0 == "Stack/Top", "{m:?}");
            (m.speed, m.area(), o.rho, o.carries.notes)
        };
        let same = |_: &mut Boundary| ();
        assert!(near(speed(air(8.0), &same).0, 8.0, 1e-9));
        assert!(near(speed(BoundaryKind::Inlet { speed: 8.0, direction: [1.0, 0.0, 0.0], given: InletGiven::Normal }, &same).0, 8.0, 1e-9));
        let (v, area, rho, _) = speed(BoundaryKind::MassFlowInlet { mass_flow_rate: 30.0, direction: Some(UP) }, &same);
        assert!(near(v, 30.0 / rho / area, 1e-9));
        let (v, area, ..) = speed(BoundaryKind::VolumeFlowInlet { volume_flow_rate: 12.0, direction: Some(UP) }, &same);
        assert!(near(v, 12.0 / area, 1e-9));
        let (v, area, rho, _) = speed(air(8.0), &|b| b.mass_flow = Some(30.0));
        assert!(near(v, 30.0 / rho / area, 1e-9));
        // air that is drawn in
        let (v, area, rho, _) = speed(BoundaryKind::Outlet { pressure: 0.0 }, &|b| b.target_mass_flow = Some(30.0));
        assert!(near(v, -30.0 / rho / area, 1e-9));
        // at 60° from straight out as much comes out as half the speed gives, and it is said that it goes straight
        let (v, _, _, notes) = speed(BoundaryKind::Inlet { speed: 8.0, direction: [3f64.sqrt(), 0.0, 1.0], given: InletGiven::SpeedAndDirection }, &same);
        assert!(near(v, 4.0, 1e-9) && notes.len() == 1 && notes[0].contains("60°"), "{v} {notes:?}");
    }

    /// What comes out hot of a stack is much lighter than the air. It comes with the speed that it has, and brings the push, the heat,
    /// the gas and the lift of that. So it does where it is lighter than the lattice can have it, but then with another speed.
    #[test]
    fn a_hot_jet_has_the_push_the_heat_and_the_lift_of_the_real_one() {
        for t in [600.0, 1500.0] {
            jet_that_is_as_hot_as(t);
        }
    }

    fn jet_that_is_as_hot_as(t: f64) {
        let mut c = stack(air(12.0));
        gases(&mut c, &["co2"]);
        physics(&mut c).energy = Some(Energy::at(T0));
        physics(&mut c).density = DensityModel::IdealGas { reference_pressure: 101_325.0 };
        let y = 0.15;
        let top = boundary(&mut c, TOP);
        top.thermal = Some(ThermalBc::Temperature { value: t });
        top.species = vec![SpeciesCondition { gas: "co2".into(), mass_fraction: y }];
        let o = c.tunnel_opts();
        let v = &o.carries;
        assert_eq!(v.wrong, None);
        // the air has the density of its pressure and temperature
        assert!(near(o.rho, 101_325.0 * 0.028_965 / 8.314_463 / T0, 1e-3) && v.density == Some(o.rho), "{}", o.rho);
        let (m, [heat, co2]) = (&v.mouths[0], &v.things[..]) else { panic!() };
        let (Is::Heat { reference, ideal: true }, Is::Gas { properties, carrier, .. }) = (&heat.is, &co2.is) else { panic!() };
        // what comes out: its molar mass, its share of the volume, and its density
        let mass = 1.0 / (y / properties.molar_mass + (1.0 - y) / carrier.molar_mass);
        let x = y / properties.molar_mass * mass;
        let dense = mass / carrier.molar_mass * T0 / t;
        // a push of ρ u², heat of ρ u c_p (T − T₀), gas of ρ u Y and lift of (ρ₀ − ρ) g u, all over ρ₀
        assert!(near(dense.max(LIGHTEST) * m.speed.powi(2), dense * 144.0, 1e-9), "{m:?}");
        assert!((dense < LIGHTEST) == (t > 1000.0) && (dense < LIGHTEST || near(m.speed, 12.0, 1e-9)), "{m:?}");
        let warmer = dense * 12.0 * (t - T0) * carrier.molar_mass / mass;
        assert!(near(m.speed * m.has[0], warmer, 1e-9) && *reference == T0, "{m:?}");
        assert!(near(m.speed * m.has[1] * properties.molar_mass / carrier.molar_mass, dense * 12.0 * y, 1e-9), "{m:?}");
        let lift = m.speed * (heat.lift[2] * m.has[0] + co2.lift[2] * m.has[1]);
        assert!(near(lift, 9.81 * (1.0 - dense) * 12.0, 1e-9), "{lift}, not {}", 9.81 * (1.0 - dense) * 12.0);
        // and what is shown right before it is what comes out, not the more that there is on the lattice
        let shown = v.shown();
        assert_eq!(shown.iter().map(|s| s.1.as_str()).collect::<Vec<_>>(), ["Temperature", "CO2 mass fraction", "CO2 mole fraction", "CO2 concentration", "CO2 volume percent", "Density"]);
        // (in two cells: right before it, and in the air)
        let cells = [m.has.clone(), vec![0.0, 0.0]];
        let fields = v.fields(2, |k, cell| cells[cell][k]);
        for ((field, want), air) in fields.iter().zip([t, y, x, 1e6 * x, 100.0 * x, o.rho * dense]).zip([T0, 0.0, 0.0, 0.0, 0.0, o.rho]) {
            assert!(near(field[0], want, 1e-9) && (field[1] - air).abs() < 1e-9 * want, "{shown:?} {fields:?}");
        }
    }

    /// Walls that are warm, that let heat through, that give heat, and that hold a gas or give a scalar.
    #[test]
    fn walls_hold_or_give_what_their_boundaries_say() {
        let mut c = stack(BoundaryKind::Wall { slip: false });
        gases(&mut c, &["co2"]);
        physics(&mut c).energy = Some(Energy::at(T0));
        physics(&mut c).scalars = vec![PassiveScalar { name: "Dust".into(), unit: String::new(), diffusivity: 1e-5, turbulent_schmidt: 0.7, initial: 0.0, fraction: false, expansion: None }];
        let set = |c: &mut Case, name: &str, t: ThermalBc| boundary(c, name).thermal = Some(t);
        set(&mut c, TOP, ThermalBc::Temperature { value: 350.0 });
        set(&mut c, "Part surface Side", ThermalBc::Convection { htc: 12.0, ambient: 260.0 });
        set(&mut c, "Part surface Bottom", ThermalBc::HeatFlux { value: 500.0 });
        boundary(&mut c, TOP).species = vec![SpeciesCondition { gas: "co2".into(), mass_fraction: 1.0 }];
        boundary(&mut c, "Part surface Bottom").scalars = vec![ScalarCondition { scalar: "Dust".into(), value: 2e-3, flux: true }];
        let o = c.tunnel_opts();
        let heat = o.rho * o.fluid.as_ref().unwrap().thermal.unwrap().specific_heat;
        let v = &o.carries;
        let on = |s: &str| -> Vec<(usize, How)> { v.walls.iter().filter(|w| w.surface == s).map(|w| (w.thing, w.how)).collect() };
        assert_eq!(on("Stack/Top"), [(0, How::Holds(350.0 - T0)), (1, How::Holds(1.0))]);
        assert_eq!(on("Stack/Side"), [(0, How::Behind { value: 260.0 - T0, lets: 12.0 / heat })]);
        assert_eq!(on("Stack/Bottom"), [(0, How::Gives(500.0 / heat)), (2, How::Gives(2e-3))]);
        // what is shown may be colder than the air, and has no end where a wall gives as much as it is told to
        assert_eq!(v.things[0].range, [260.0 - T0, f64::INFINITY]);
        assert_eq!(v.things[1].range, [0.0, 1.0]);
    }

    /// What is told of a wall with no fluid beside it is told of that one, also where several walls give off several things.
    #[test]
    fn a_wall_without_fluid_is_called_by_its_name() {
        let mut c = stack(BoundaryKind::Wall { slip: false });
        physics(&mut c).energy = Some(Energy::at(T0));
        physics(&mut c).scalars = vec![PassiveScalar { name: "Dust".into(), unit: String::new(), diffusivity: 1e-5, turbulent_schmidt: 0.7, initial: 0.0, fraction: false, expansion: None }];
        for name in [TOP, "Part surface Bottom"] {
            boundary(&mut c, name).thermal = Some(ThermalBc::HeatFlux { value: 500.0 });
            boundary(&mut c, name).scalars = vec![ScalarCondition { scalar: "Dust".into(), value: 2e-3, flux: true }];
        }
        let (o, names) = (c.tunnel_opts(), ["Stack/Top", "Stack/Bottom"]);
        let mesh = TriMesh::new(vec![[[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]; 2]).with_groups(vec![0, 1], names.map(String::from).to_vec());
        let on = o.carries.on_lattice(&o.faces.clone().unwrap(), &mesh, &Grid::new([40, 20, 20], [-8.0, -6.0, 0.3], 0.6), 5e-3, 0).unwrap();
        assert_eq!(on.sources.len(), 4);
        for (k, source) in on.sources.iter().enumerate() {
            let Place::Wall(OfWall::Obstacle(0, Some(s))) = source.at else { panic!("not on the part") };
            let levels: Vec<Option<usize>> = (0..4).map(|i| (i != k).then_some(0)).collect();
            let told = o.carries.placed(&on.whose, &levels, 0.6).unwrap();
            assert!(told.len() == 1 && told[0].contains(names[s as usize]), "{told:?} of {}", names[s as usize]);
        }
    }

    /// A zone lets out a gas by itself, at the temperature of the air there.
    #[test]
    fn a_zone_lets_out_a_gas() {
        let mut c = stack(BoundaryKind::Wall { slip: false });
        gases(&mut c, &["ch4", "co2"]);
        physics(&mut c).density = DensityModel::Boussinesq;
        let shape = ZoneShape::Sphere { centre: [5.0, 0.0, 2.0], radius: 0.6 };
        let release = ReleaseZone { name: "Leak".into(), gas: "ch4".into(), mass_flow: 0.2, shape, start: 3.0, duration: Some(4.0) };
        physics(&mut c).species.as_mut().unwrap().releases = vec![release];
        let o = c.tunnel_opts();
        let [r] = &o.carries.releases[..] else { panic!("{:?}", o.carries) };
        // (the lattice's fluid has the density of the case's material: methane by itself is 0.554 times that)
        assert!(near(r.flow, 0.2 / o.rho, 1e-9) || near(r.flow, 0.2 / o.rho / 0.554, 0.01), "{r:?}");
        assert_eq!((r.during, r.has.clone()), ([3.0, 7.0], vec![Some(1.0), Some(0.0)]));
        // the fields of a gas that burns
        assert_eq!(o.carries.shown().last().unwrap().1, "Flammable cloud");
        let shown = |s: Shown, x: f64| o.carries.value(s, &[x, 0.0]);
        assert!(near(shown(Shown::OfLowerLimit, 0.05), 1.0, 0.15), "{}", shown(Shown::OfLowerLimit, 0.05));
        assert_eq!([0.01, 0.08, 0.5].map(|x| shown(Shown::Flammable, x)), [0.0, 1.0, 0.0]);
    }

    /// As many kilograms of the gas come out, and they take up as much room as they do in air that is as warm as at the start,
    /// whatever the reference temperature.
    #[test]
    fn a_zone_lets_out_its_gas_in_air_that_is_not_at_the_reference_temperature() {
        for start in [T0, T0 - 25.0, T0 + 40.0] {
            let mut c = stack(BoundaryKind::Wall { slip: false });
            gases(&mut c, &["ch4"]);
            physics(&mut c).energy = Some(Energy { reference_temperature: Some(T0), ..Energy::at(start) });
            physics(&mut c).density = DensityModel::IdealGas { reference_pressure: 101_325.0 };
            let shape = ZoneShape::Sphere { centre: [5.0, 0.0, 2.0], radius: 0.6 };
            let release = ReleaseZone { name: "Leak".into(), gas: "ch4".into(), mass_flow: 0.2, shape, start: 0.0, duration: None };
            physics(&mut c).species.as_mut().unwrap().releases = vec![release];
            let o = c.tunnel_opts();
            let ([_, ch4], [r]) = (&o.carries.things[..], &o.carries.releases[..]) else { panic!("{:?}", o.carries) };
            let Is::Gas { properties, carrier, .. } = &ch4.is else { panic!("{ch4:?}") };
            let density = 101_325.0 * properties.molar_mass / 8.314_462_618 / start;
            assert!(near(r.flow, 0.2 / density, 1e-6), "{start} K: {} m³/s of {density} kg/m³", r.flow);
            // what goes along as 1 of it is as heavy as at the reference temperature
            let kilograms = r.flow * r.has[1].unwrap() * o.rho * properties.molar_mass / carrier.molar_mass;
            assert!(near(kilograms, 0.2, 1e-6) && r.has[0].is_none(), "{start} K: {kilograms} kg/s");
        }
    }

    /// Air that has got more heat than any temperature stands for is shown as very hot, and not as colder than nothing.
    #[test]
    fn air_with_too_much_heat_is_shown_as_very_hot() {
        let mut c = stack(BoundaryKind::Wall { slip: false });
        physics(&mut c).energy = Some(Energy::at(T0));
        physics(&mut c).density = DensityModel::IdealGas { reference_pressure: 101_325.0 };
        gases(&mut c, &["co2"]);
        boundary(&mut c, TOP).thermal = Some(ThermalBc::HeatFlux { value: 1e6 });
        boundary(&mut c, TOP).species = vec![SpeciesCondition { gas: "co2".into(), mass_fraction: 1.0 }];
        let o = c.tunnel_opts();
        let shown = |s: Shown, h: f64| o.carries.value(s, &[h * T0, 0.1]);
        assert!(near(shown(Shown::Temperature(0), 0.5), 2.0 * T0, 1e-9) && shown(Shown::Temperature(0), f64::NAN).is_nan());
        for h in [0.99, 1.0, 1.2] {
            let (t, x, dense) = (shown(Shown::Temperature(0), h), shown(Shown::MoleFraction(1), h), shown(Shown::Density, h));
            assert!(near(t, HOTTEST * T0, 1e-9) && x == 1.0 && dense > 0.0, "{h}: {t} K, {x}, {dense} kg/m³");
        }
    }

    /// The leaves of a tree take the heat they need from the air among them.
    #[test]
    fn leaves_cool_the_air() {
        let mut c = stack(BoundaryKind::Wall { slip: false });
        let shape = ZoneShape::Box { min: [3.0, -2.0, 0.0], max: [7.0, 2.0, 4.0] };
        let tree = fluidcraft_case::vegetation::Vegetation { cooling: 250.0, ..Default::default() };
        let zone = PhysicsZone { name: "Lime".into(), shape: shape.clone(), model: ZoneModel::Vegetation(tree), refine: Default::default(), provenance: Default::default() };
        c.setup.regions.0[0].zones.add(zone);
        assert!(c.tunnel_opts().carries.is_empty(), "air without heat has none to give");
        physics(&mut c).energy = Some(Energy { buoyancy: true, ..Energy::at(T0) });
        let o = c.tunnel_opts();
        let heat = o.rho * o.fluid.as_ref().unwrap().thermal.unwrap().specific_heat;
        assert_eq!(o.carries.leaves, [Leaves { shape, heat: 0, takes: 250.0 / heat }]);
        // (16 kW from 64 m³: cold air sinks from it)
        let lift = 9.81 / T0 * 16e3 / heat;
        assert!(near(o.carries.peak, PLUME * (lift / 4.0).cbrt(), 0.02), "{}", o.carries.peak);
        assert_eq!(o.carries.things[0].range, [f64::NEG_INFINITY, 0.0]);
    }

    /// A jet much faster than the wind slows that down on the lattice, and so does a plume.
    #[test]
    fn a_fast_jet_slows_the_wind_on_the_lattice() {
        let of = |v: f64| lattice_speed(&stack(air(v)).tunnel_opts());
        assert_eq!(of(SPEED), U_LAT);
        assert!(near(of(40.0), WIND_PEAK_LAT * SPEED / SPEED.hypot(40.0), 1e-9));
        // 20 MW of heat from a floor of 3 m²
        let mut c = stack(BoundaryKind::Wall { slip: false });
        physics(&mut c).energy = Some(Energy { buoyancy: true, ..Energy::at(T0) });
        boundary(&mut c, TOP).thermal = Some(ThermalBc::HeatFlux { value: 20e6 / std::f64::consts::PI });
        let o = c.tunnel_opts();
        let lift = 9.81 / T0 * 20e6 / (o.rho * 1006.0);
        assert!(near(o.carries.peak, PLUME * (lift / std::f64::consts::PI.sqrt()).cbrt(), 0.02), "{}", o.carries.peak);
        assert!(lattice_speed(&o) < 0.5 * U_LAT);
    }

    #[test]
    fn what_cannot_be_run_is_told() {
        // no lift without gravity
        let mut c = stack(BoundaryKind::Wall { slip: false });
        physics(&mut c).gravity = None;
        physics(&mut c).energy = Some(Energy { buoyancy: true, ..Energy::at(T0) });
        assert!(c.tunnel_opts().carries.wrong.unwrap().contains("gravity"));
        // a mirror lets nothing through
        let mut c = stack(BoundaryKind::Wall { slip: false });
        physics(&mut c).energy = Some(Energy::at(T0));
        let side = c.setup.regions.0[0].boundaries.iter().find(|b| b.surfaces.iter().any(|s| s == "domain/z-")).unwrap().name.clone();
        boundary(&mut c, &side).kind = BoundaryKind::Wall { slip: true };
        boundary(&mut c, &side).thermal = Some(ThermalBc::Temperature { value: 300.0 });
        let v = c.tunnel_opts().carries;
        assert!(v.walls.is_empty() && v.notes.len() == 1 && v.notes[0].contains("mirror"), "{:?}", v.notes);
        // a zone that is nowhere
        let nowhere = Carries { releases: vec![Release { name: "Leak".into(), shape: ZoneShape::Sphere { centre: [0.0; 3], radius: 0.1 }, during: [0.0, 1.0], flow: 1.0, has: vec![] }], ..Default::default() };
        assert!(nowhere.placed(&[Whose::Zone(0)], &[None], 0.1).unwrap_err().contains("Leak"));
        assert_eq!(nowhere.placed(&[Whose::Zone(0)], &[Some(0)], 0.1), Ok(vec![]));
    }
}
