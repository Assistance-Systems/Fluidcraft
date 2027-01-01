// SPDX-License-Identifier: AGPL-3.0-or-later
//! The fires of a lattice Boltzmann run ([`fluidcraft_case::fire`]): heat and smoke that the fluid gets in a volume.
//!
//! # The heat
//!
//! A fire burns at the rate Q that its curve has. The share χ_r of it leaves as radiation, and the rest heats the gas. A gas at a
//! constant pressure gets larger as it gets warmer. However warm it is already, that is by
//!
//! ```text
//!     (1 − χ_r) Q / (ρ₀ c_p T₀)
//! ```
//!
//! in m³/s. The fluid of the lattice keeps its volume, so the fire lets out as much of it, and what it lets out goes along as T₀
//! of heat (see [`super`]): a cubic metre of it has the heat ρ₀ c_p T₀ and weighs nothing. Mixed with what is in the cell, that
//! has the temperature, the density and the volume of the heated gas. So the gas gets its heat to the last joule and takes up the
//! room that it should, however hot it is.
//!
//! # The smoke
//!
//! The fuel comes in at the temperature of the surroundings and burns with the air that is there. Both become the fire's products,
//! which are one gas of the mixture. They take up ṁ_p/ρ_p at T₀, where the air took up ṁ_a/ρ_a, and the fire lets out the
//! difference too.
//!
//! Soot, CO, CO₂ and what is left of the oxygen come from how much of the products there is.

use super::{denser, long, molar, plume, side, spread, Air, Carries, Is, Shown, Thing};
use crate::case::Case;
use crate::geometry::{cross, dot, sub, V3};
use crate::reference::PartGeometry;
use crate::solver::{Course, Place, Source};
use fluidcraft_case::fire::{self as smoke, characteristic_diameter, Fire, FireShape, Products};
use fluidcraft_case::setup::{unit, Boundary, ZoneShape};
use fluidcraft_case::units::In;
use std::sync::Arc;

/// A fire of a run.
#[derive(Clone, Debug, PartialEq)]
pub struct Burns {
    /// The fire as the case has it, with what it leaves open filled in.
    pub fire: Fire,
    /// What a kilogram of its fuel makes, and the place of that gas among [`Carries::things`].
    pub products: Products,
    pub smoke: usize,
    /// Where it burns. `None`: that is not known yet.
    pub at: Option<Where>,
    /// How much it lets out when it burns at its most, m³/s.
    pub flow: f64,
    /// How much it gives of each thing then: what raises one m³ of the fluid by one in a second is 1.
    pub gives: Vec<f64>,
    /// D* of it then, m: how large the eddies of its plume are ([`characteristic_diameter`]).
    pub star: f64,
}

/// Where a fire burns.
#[derive(Clone, Debug, PartialEq)]
pub enum Where {
    In(ZoneShape),
    /// Over these triangles, up to so high, m.
    Over(Arc<Vec<[V3; 3]>>, f64),
}

/// What there is in the smoke of the fires.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum InSmoke {
    /// The share of the mass that is soot, and how much of it there is in a volume.
    Soot,
    SootDensity,
    /// How much the soot takes of the light on a metre, and how far one can see a sign through it.
    Extinction,
    Visibility,
    CarbonMonoxide,
    CarbonDioxide,
    /// What is left of the oxygen of the air.
    Oxygen,
}

/// How many cells D* takes at the least, for them to have the eddies of the plume (NUREG-1824, vol. 7).
const PLUME_CELLS: f64 = 4.0;

impl Air<'_> {
    /// The fires of the physics, but not where they are.
    pub(super) fn burns(&self, things: &[Thing]) -> Result<Vec<Burns>, String> {
        if self.physics.fires.is_empty() {
            return Ok(vec![]);
        }
        let heat = things.iter().position(|t| matches!(t.is, Is::Heat { .. })).ok_or("a fire heats the gas, and heat is off: switch it on in the physics")?;
        if !self.ideal {
            return Err("a fire makes the gas hundreds of degrees hotter: give the physics the density of an ideal gas".into());
        }
        let burns = |f: &Fire| -> Result<Burns, String> {
            let mut fire = f.clone();
            fire.refresh();
            let wrong = |e: String| format!("fire {}: {e}", f.name);
            let products = fire.products().map_err(wrong)?;
            let name = fire.products_name();
            let smoke = things.iter().position(|t| matches!(&t.is, Is::Gas { label, .. } if *label == name)).ok_or_else(|| wrong("its products are not in the mixture".into()))?;
            // (m³/s at T₀)
            let most = fire.hrr.peak();
            let warmer = (1.0 - fire.radiative_fraction.value) * most / (self.heat * self.reference);
            let takes_up = |mass: f64, smoky: f64| mass * fire.fuel_rate(most) / (self.rho * denser(things, |k| if k == smoke { smoky } else { 0.0 }));
            let (made, used) = (takes_up(products.per_fuel(), 1.0), takes_up(products.air, 0.0));
            let mut gives = vec![0.0; things.len()];
            (gives[heat], gives[smoke]) = (warmer * self.reference, made);
            let star = characteristic_diameter(most, self.rho, self.heat / self.rho, self.reference, long(self.physics.gravity.unwrap_or_default()));
            Ok(Burns { products, smoke, at: None, flow: warmer + made - used, gives, star, fire })
        };
        self.physics.fires.iter().map(burns).collect()
    }
}

/// How fast the gas over the largest fire of the wind tunnel of `case` rises, as a Reynolds number: √(g D*) over the length D*.
/// `None` without a fire, or where the run will say what is wrong.
pub(crate) fn plume_reynolds(case: &Case) -> Option<f64> {
    let region = case.setup.regions.get(0).filter(|_| case.is_tunnel_region())?;
    let physics = case.setup.physics.by_name(&region.physics).filter(|p| !p.fires.is_empty())?;
    let fluid = case.tunnel_material();
    let air = Air::of(physics, fluid.as_ref(), case.tunnel.rho, case.tunnel.nu).ok()?;
    let g = long(physics.gravity.unwrap_or_default());
    let star = |f: &Fire| characteristic_diameter(f.hrr.peak(), air.rho, air.heat / air.rho, air.reference, g);
    let largest = physics.fires.iter().map(star).fold(0.0, f64::max);
    Some((g * largest).sqrt() * largest / air.nu).filter(|re| *re > 0.0 && re.is_finite())
}

impl Where {
    /// How wide it is, m, for gas that rises along `up`.
    fn wide(&self, up: V3) -> f64 {
        match self {
            Where::In(shape) => {
                let (low, high) = shape.extent(up);
                (shape.volume() / (high - low).max(1e-300)).sqrt()
            }
            Where::Over(on, _) => on.iter().map(|t| 0.5 * long(across(t))).sum::<f64>().sqrt(),
        }
    }

    /// Whether a point is in it, on a grid whose finest cells are `cell` large. There is a layer of them at least over a surface.
    fn has(&self, cell: f64) -> Arc<dyn Fn(V3) -> bool + Send + Sync> {
        match self.clone() {
            Where::In(shape) => Arc::new(move |p| shape.contains(p)),
            Where::Over(on, high) => {
                let high = high.max(cell);
                let over: Vec<([V3; 3], V3)> = on.iter().filter_map(|t| Some((*t, unit(across(t))?))).collect();
                let ends = |end: fn(f64, f64) -> f64, from: f64| -> V3 {
                    let far = |a: usize| over.iter().flat_map(move |(t, n)| t.iter().flat_map(move |v| [v[a], v[a] + high * n[a]])).fold(from, end);
                    std::array::from_fn(far)
                };
                let (low, top) = (ends(f64::min, f64::INFINITY), ends(f64::max, f64::NEG_INFINITY));
                Arc::new(move |p| (0..3).all(|a| p[a] >= low[a] && p[a] <= top[a]) && over.iter().any(|(t, n)| is_over(t, *n, high, p)))
            }
        }
    }
}

/// Twice the area of the triangle `t`, along its normal.
fn across(t: &[V3; 3]) -> V3 {
    cross(sub(t[1], t[0]), sub(t[2], t[0]))
}

/// Whether `p` is straight over the triangle `t` with the unit normal `n`, no further from it than `high`.
fn is_over(t: &[V3; 3], n: V3, high: f64, p: V3) -> bool {
    let up = dot(sub(p, t[0]), n);
    let beside = |k: usize| dot(cross(sub(t[(k + 1) % 3], t[k]), sub(p, t[k])), n) >= 0.0;
    up > 0.0 && up <= high && (0..3).all(beside)
}

impl Burns {
    /// It as a source of the lattice whose cells are `dx` m and whose steps are `dt` s, with `levels` of finer cells.
    pub(super) fn source(&self, at: &Where, dx: f64, dt: f64, levels: u32) -> Source {
        let cells = dt / dx.powi(3);
        let (curve, most) = (self.fire.hrr.clone(), self.fire.hrr.peak());
        let course: Option<Course> = if curve.changes() { Some(Arc::new(move |[from, to]| curve.energy(from * dt, to * dt) / ((to - from) * dt * most))) } else { None };
        Source {
            at: Place::Volume(at.has(dx / f64::from(1u32 << levels))),
            during: [0.0, f64::INFINITY],
            course,
            fluid: self.flow * cells,
            // (what the fire lets out has nothing of the other things in it)
            has: vec![Some(0.0); self.gives.len()],
            gives: self.gives.iter().map(|v| v * cells).collect(),
        }
    }

    /// What to tell of it on a lattice whose finest cells are `cell` m.
    pub(super) fn told(&self, cell: f64) -> Option<String> {
        let (has, name) = (self.star / cell, &self.fire.name);
        (has < PLUME_CELLS).then(|| {
            let (star, most) = (In(self.star, "m"), In(self.star / PLUME_CELLS, "m"));
            format!("the plume of fire {name} is {has:.1} cells across (D* {star:.2}), and needs {PLUME_CELLS:.0} to 16: use cells of {most:.2} or less round it")
        })
    }
}

impl Carries {
    /// The fires of the physics, on the part `part` or in a volume of their own.
    pub(super) fn burn(&mut self, air: &Air, boundaries: &[&Boundary], part: Option<&PartGeometry>) -> Result<(), String> {
        let g = air.physics.gravity.unwrap_or_default();
        for mut b in air.burns(&self.things)? {
            let mut on_it = String::new();
            let at = match (b.fire.shape.zone(), &b.fire.shape) {
                (Some(zone), _) => Where::In(zone),
                (None, shape) => {
                    let FireShape::Burner { boundary, .. } = shape else { continue };
                    let on = boundaries.iter().find(|b| b.name == *boundary).map_or(&[][..], |b| &b.surfaces);
                    if on.iter().any(|s| side(s).is_some()) {
                        return Err(format!("fire {} burns on {boundary}, a side of the tunnel: give it a surface of a part, or a box, a cylinder or a ball of its own", b.fire.name));
                    }
                    // (a part that cannot be read stops the run)
                    let Some(part) = part else { continue };
                    let is_on = |g: u32| part.groups.get(g as usize).is_some_and(|n| on.contains(n));
                    let tris: Vec<[V3; 3]> = part.tris.iter().zip(&part.tri_group).filter(|(_, g)| is_on(**g)).map(|(t, _)| *t).collect();
                    let area: f64 = tris.iter().map(|t| 0.5 * long(across(t))).sum();
                    if area <= 0.0 {
                        return Err(format!("fire {} burns on {boundary}, and the part has no such surface with an area", b.fire.name));
                    }
                    let high = b.fire.flame_height(area);
                    on_it = format!(", over {:.3} of {boundary} and up to {:.2} from it", In(area, "m²"), In(high, "m"));
                    Where::Over(Arc::new(tris), high)
                }
            };
            let (most, away) = (smoke::power(b.fire.hrr.peak()), 100.0 * b.fire.radiative_fraction.value);
            self.notes.push(format!("fire {} burns with up to {most}{on_it}. {away:.0} % of that goes away as radiation, which the lattice does not follow", b.fire.name));
            let most: Vec<f64> = b.gives.iter().map(|v| if b.flow > 0.0 { v / b.flow } else if *v > 0.0 { f64::INFINITY } else { 0.0 }).collect();
            self.know(&most);
            let lift: f64 = long(self.things.iter().zip(&b.gives).fold([0.0; 3], |sum, (t, v)| std::array::from_fn(|a| sum[a] + t.lift[a] * v)));
            self.peak = self.peak.max(plume(lift, at.wide(unit(g).unwrap_or([0.0, 0.0, 1.0]))));
            b.at = Some(at);
            self.fires.push(b);
        }
        Ok(())
    }

    /// The fields that are shown of the smoke, as those of the finite volumes.
    pub(super) fn smoke(&self) -> Vec<(Shown, String, &'static str)> {
        if self.fires.is_empty() {
            return vec![];
        }
        let has = |gas: &str| self.things.iter().any(|t| matches!(&t.is, Is::Gas { label, .. } if label.eq_ignore_ascii_case(gas)));
        let mut v = vec![
            (InSmoke::Soot, "Soot mass fraction", "kg/kg"),
            (InSmoke::SootDensity, "Smoke density", "mg/m³"),
            (InSmoke::Extinction, "Extinction coefficient", "1/m"),
            (InSmoke::Visibility, "Visibility", "m"),
            // (a mixture with CO or CO2 of its own has a field with that name, and that one is the gas it carries)
            (InSmoke::CarbonMonoxide, if has("CO") { "Fire CO concentration" } else { "CO concentration" }, "ppm"),
            (InSmoke::CarbonDioxide, if has("CO2") { "Fire CO2 volume percent" } else { "CO2 volume percent" }, "vol-%"),
        ];
        if self.in_air && !has("O2") {
            v.push((InSmoke::Oxygen, "O2 volume percent", "vol-%"));
        }
        v.into_iter().map(|(what, name, unit)| (Shown::Smoke(what), name.into(), unit)).collect()
    }

    /// One of them where the fluid has `of` each of the things.
    pub(super) fn of_smoke(&self, what: InSmoke, of: impl Fn(usize) -> f64) -> f64 {
        // the mass of the smoke in as much of the fluid as a mole of the surroundings takes up, and of what is a share of it, kg
        let in_smoke = |share: fn(&Products) -> f64| -> f64 { self.fires.iter().map(|b| of(b.smoke) * b.products.gas.molar_mass * share(&b.products)).sum() };
        let (mass, whole) = molar(&self.things, &of);
        let soot = in_smoke(|p| p.soot) / whole * self.density.unwrap_or(f64::NAN);
        // the share of the volume that something of the smoke has. In the middle of a fire there may be less air than it says
        // that it uses, and more smoke than room for it.
        let warmer = spread(&self.things, &of);
        let too_much = (self.fires.iter().map(|b| of(b.smoke)).sum::<f64>() * warmer).max(1.0);
        let share = |kg: f64, molar_mass: f64| kg / molar_mass * warmer / too_much;
        match what {
            InSmoke::Soot => in_smoke(|p| p.soot) / mass.max(in_smoke(|_| 1.0)),
            InSmoke::SootDensity => 1e6 * soot,
            InSmoke::Extinction => smoke::extinction(soot),
            InSmoke::Visibility => smoke::visibility(soot, smoke::SIGN_REFLECTING),
            InSmoke::CarbonMonoxide => 1e6 * share(in_smoke(|p| p.co), smoke::M_CO),
            InSmoke::CarbonDioxide => 100.0 * share(in_smoke(|p| p.co2), smoke::carbon_dioxide_molar_mass()),
            InSmoke::Oxygen => {
                let mut air = (1.0, 0.0);
                for (k, t) in self.things.iter().enumerate() {
                    if let Is::Gas { carrier, .. } = &t.is {
                        air = (air.0 - of(k) * warmer, carrier.molar_mass);
                    }
                }
                100.0 * air.0.max(0.0) * smoke::AIR_OXYGEN * air.1 / smoke::oxygen_molar_mass()
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{near, physics, stack, T0, TOP};
    use super::*;
    use crate::case::Case;
    use crate::geometry::Grid;
    use crate::tunnel::TunnelOpts;
    use fluidcraft_case::fire::{Growth, HrrCurve};
    use fluidcraft_case::setup::BoundaryKind;
    use fluidcraft_case::droplets::GAS_CONSTANT as R;
    use fluidcraft_case::species::{library_gas, Component, GasProperties, Species, STANDARD_PRESSURE as P};

    /// Air, as a mixture has it.
    fn air() -> GasProperties {
        library_gas("air").unwrap().properties
    }

    /// A wall in the wind with the fire `f` in it, in air of 15 °C.
    fn burning(f: Fire) -> Case {
        let mut c = stack(BoundaryKind::Wall { slip: false });
        physics(&mut c).energy = Some(fluidcraft_case::thermal::Energy::at(T0));
        let name = c.setup.physics.0[0].name.clone();
        fluidcraft_case::fire::set(&mut c.setup, &name, f).unwrap();
        fluidcraft_case::fire::resolve(physics(&mut c));
        c
    }

    fn ball(name: &str, hrr: HrrCurve) -> Fire {
        Fire::new(name, FireShape::Sphere { centre: [6.0, 0.0, 1.0], radius: 0.8 }, hrr)
    }

    /// The source of a run with `o`, on cells of 0.2 m and in steps of 5 ms, and what is told of it on the finest of `levels` finer ones.
    fn sources(o: &TunnelOpts, levels: u32) -> (Vec<Source>, Vec<String>) {
        let grid = Grid::new([120, 60, 80], [-8.0, -6.0, 0.1], 0.2);
        let mesh = crate::geometry::TriMesh::new(vec![[[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]]);
        let on = o.carries.on_lattice(&o.faces.clone().unwrap(), &mesh, &grid, 5e-3, levels).unwrap();
        let told = o.carries.placed(&on.whose, &[Some(levels as usize)], grid.dx).unwrap();
        (on.sources, told)
    }

    /// Air that gets a fire's heat and smoke has the temperature, the density, the gases and the size that a real gas has with
    /// them, and as much of what else is in it as before.
    #[test]
    fn a_fire_heats_the_air_and_fills_it_with_smoke() {
        let power = 2e6;
        let o = burning(ball("Bin", HrrCurve::Constant { hrr: power })).tunnel_opts();
        let v = &o.carries;
        assert_eq!((v.wrong.clone(), v.fires.len(), v.in_air), (None, 1, true));
        let names: Vec<String> = v.things.iter().map(|t| t.name().to_string()).collect();
        assert_eq!(names, ["heat", "Bin products"]);
        let (b, m_air) = (&v.fires[0], air().molar_mass);
        let (p, m_smoke) = (b.products, b.products.gas.molar_mass);
        // ten cubic metres of air, after a second of it
        let (volume, rho0) = (10.0, P * m_air / (R * T0));
        let fuel = power / b.fire.fuel.heat_of_combustion.value;
        let moles = volume * P / (R * T0) - fuel * p.air / m_air + fuel * p.per_fuel() / m_smoke;
        // (each mole takes as much heat as one of the surroundings)
        let t = T0 + (1.0 - b.fire.radiative_fraction.value) * power / (moles * air().specific_heat * m_air);
        let real = moles * R * t / P;
        let has: Vec<f64> = b.gives.iter().map(|g| g / (volume + b.flow)).collect();
        assert!(near(volume + b.flow, real, 1e-9), "{} m³, and really {real}", volume + b.flow);
        let mass = volume * rho0 + fuel;
        let made = fuel * p.per_fuel();
        let want = [
            ("Temperature", t),
            ("Density", mass / real),
            ("Bin products mass fraction", made / mass),
            ("Bin products mole fraction", made / m_smoke / moles),
            ("Soot mass fraction", made * p.soot / mass),
            ("Smoke density", 1e6 * made * p.soot / real),
            ("Extinction coefficient", 8700.0 * made * p.soot / real),
            ("Visibility", 3.0 / (8700.0 * made * p.soot / real)),
            ("CO concentration", 1e6 * made * p.co / smoke::M_CO / moles),
            ("CO2 volume percent", 100.0 * made * p.co2 / smoke::carbon_dioxide_molar_mass() / moles),
            ("O2 volume percent", 100.0 * smoke::AIR_OXYGEN * (volume * rho0 - fuel * p.air) / smoke::oxygen_molar_mass() / moles),
        ];
        let shown = v.shown();
        for (name, want) in want {
            let field = v.field(name).unwrap_or_else(|| panic!("{name}: {shown:?}"));
            let is = v.value(field, &has);
            assert!(near(is, want, 1e-9), "{name}: {is}, and really {want}");
        }
        // in the air around it there is nothing of it, and one sees as far as one can
        let air = |name: &str| v.value(v.field(name).unwrap(), &[0.0, 0.0]);
        assert_eq!(["Smoke density", "CO concentration", "CO2 volume percent", "Visibility"].map(air), [0.0, 0.0, 0.0, 30.0]);
        assert!(near(air("O2 volume percent"), 20.95, 2e-3) && near(air("Temperature"), T0, 1e-12), "{}", air("O2 volume percent"));
        // where there is nothing but what the fire lets out, there is no more of anything than there can be
        let all: Vec<f64> = b.gives.iter().map(|g| g / b.flow).collect();
        for (field, name, _) in v.shown() {
            let most = if name.contains("fraction") { 1.0 } else if name.contains("percent") { 100.0 } else { 1e6 };
            assert!((0.0..=most * (1.0 + 1e-9)).contains(&v.value(field, &all)), "{name}: {}", v.value(field, &all));
        }
        assert!(v.peak > 3.0 && v.things[0].range == [0.0, all[0]] && all[0] < T0, "{} m/s, {:?}", v.peak, v.things[0].range);
    }

    /// A fire that grows lets out as much in its steps as its curve has over their time, in large cells and in small ones.
    /// A mixture that carries CO or CO2 itself keeps those names for what it carries, and the fire's own are told apart.
    #[test]
    fn what_a_fire_makes_is_told_from_the_same_gas_carried() {
        let mut c = burning(ball("Bin", HrrCurve::Constant { hrr: 2e6 }));
        physics(&mut c).species = Some(Species { components: ["co", "co2"].iter().map(|g| Component::of(g)).collect(), ..Default::default() });
        let names: Vec<String> = c.tunnel_opts().carries.shown().into_iter().map(|s| s.1).collect();
        for name in ["CO concentration", "CO2 volume percent", "Fire CO concentration", "Fire CO2 volume percent"] {
            assert_eq!(names.iter().filter(|n| *n == name).count(), 1, "{name} among {names:?}");
        }
    }

    #[test]
    fn a_fire_gives_as_much_as_its_curve_has() {
        let grows = HrrCurve::t_squared(Growth::UltraFast, 3e5);
        let table = HrrCurve::Table { points: vec![[0.0, 0.0], [0.4, 5e4], [1.013, 2e5], [2.0, 1e5]] };
        for (curve, levels) in [(grows.clone(), 0), (grows, 2), (table, 1), (HrrCurve::Constant { hrr: 2e5 }, 1)] {
            let o = burning(ball("Bin", curve.clone())).tunnel_opts();
            let (source, notes) = sources(&o, levels);
            // (their plumes are 0.5 and 0.6 m, three of the large cells)
            assert_eq!(notes.is_empty(), levels > 0, "{notes:?}");
            let (s, b, more) = (source[0].finer(levels), &o.carries.fires[0], 1usize << levels);
            // (a cell of 0.2 m, and one of the finest)
            let cell = 0.2f64.powi(3) / (more as f64).powi(3);
            let heats = P * air().molar_mass / (R * T0) * air().specific_heat;
            for steps in [7, 600] {
                let on: f64 = (0..steps * more).map(|k| s.on(k)).sum();
                let heat = on * s.gives[0] * cell * heats;
                let want = 0.65 * curve.energy(0.0, 5e-3 * steps as f64);
                assert!(near(heat, want, 1e-9), "{steps} steps, {levels} finer: {heat} J of {want}, {curve:?}");
                assert!(near(on * s.fluid * cell, b.flow * curve.energy(0.0, 5e-3 * steps as f64) / curve.peak(), 1e-9));
            }
        }
    }

    /// A burner's fire is in the cells over its surface, up to its flames' height, and in the first layer of them at least.
    #[test]
    fn a_burner_burns_over_its_surface() {
        let on = |height: Option<f64>| Fire::new("Pool", FireShape::Burner { boundary: TOP.into(), flame_height: height }, HrrCurve::Constant { hrr: 4e6 });
        let o = burning(on(None)).tunnel_opts();
        assert_eq!(o.carries.wrong, None);
        assert!(crate::tunnel::eddies_over_the_mean(&o), "a plume rises over it, in the wind too");
        let b = &o.carries.fires[0];
        // (the stack's top is round, 2 m across and 5 m over the middle of the part)
        let (area, high) = (std::f64::consts::PI, 0.235 * 4000f64.powf(0.4) - 1.02 * 2.0);
        let Some(Where::Over(tris, up)) = &b.at else { panic!("{:?}", b.at) };
        assert!(near(*up, high, 0.01) && near(b.at.as_ref().unwrap().wide([0.0, 0.0, 1.0]), area.sqrt(), 0.01), "{up} m, not {high}");
        let top = tris[0][0][2];
        let has = b.at.as_ref().unwrap().has(0.1);
        assert!(has([0.3, 0.4, top + 0.01]) && has([0.0, -0.95, top + high - 0.02]) && has([0.0, 0.0, top + 0.5]));
        assert!(!has([0.3, 0.4, top - 0.01]) && !has([0.0, 0.0, top + high + 0.02]) && !has([0.8, 0.8, top + 0.2]));
        // a sheet of flames lower than a cell
        let low = burning(on(Some(0.02))).tunnel_opts().carries.fires[0].at.clone().unwrap().has(0.1);
        assert!(low([0.3, 0.4, top + 0.09]) && !low([0.3, 0.4, top + 0.11]));
        assert!(o.carries.notes.iter().any(|n| n.contains("Pool") && n.contains("Part surface Top")), "{:?}", o.carries.notes);
    }

    /// A run that is taken up again has the heat and the smoke of its fire, the hour of its curve and the mean of its eddies: it goes on as if
    /// it had not stopped.
    #[test]
    fn a_fire_burns_on_in_a_run_that_is_taken_up_again() {
        use crate::lbm::{read_state, state_bytes};
        use crate::tunnel::{read_for_run, TunnelCase};
        let on = FireShape::Sphere { centre: [5.0, 0.0, 2.0], radius: 1.8 };
        let c = burning(Fire::new("Bin", on, HrrCurve::Table { points: vec![[0.0, 0.0], [0.1, 5e7]] }));
        let run = || {
            let o = TunnelOpts { cells: 8, ..c.in_lab().tunnel_opts() };
            TunnelCase::new(read_for_run(&o, false, None).unwrap().mesh(), &o, false).unwrap()
        };
        let mut a = run();
        a.advance(20);
        let saved = fluidcraft_case::checkpoint::Reader::new(state_bytes(&mut a)).unwrap();
        let mut b = run();
        read_state(&mut b, &saved).unwrap();
        let goes_on = |c: &mut TunnelCase| {
            let force = c.advance(10).force;
            let s = c.sim.levels_cached().finest();
            (force, s.all_amounts(), s.steady_strain())
        };
        let ((push, has, mean), other) = (goes_on(&mut a), goes_on(&mut b));
        assert!(has.iter().any(|v| *v > 1.0) && mean.iter().any(|v| *v != 0.0), "nothing burns");
        assert!(push == other.0 && has == other.1 && mean == other.2, "{push:?} and {:?}", other.0);
    }

    /// What no run can be made of says so, and so does a plume that is too thin for the cells.
    #[test]
    fn a_fire_that_cannot_burn_says_why() {
        let mut cold = burning(ball("Bin", HrrCurve::Constant { hrr: 1e6 }));
        physics(&mut cold).energy = None;
        assert!(cold.tunnel_opts().carries.wrong.unwrap().contains("heat is off"));
        let mut one = burning(ball("Bin", HrrCurve::Constant { hrr: 1e6 }));
        physics(&mut one).density = fluidcraft_case::species::DensityModel::Boussinesq;
        assert!(one.tunnel_opts().carries.wrong.unwrap().contains("density of an ideal gas"));
        let ground = Fire::new("Grass", FireShape::Burner { boundary: "Ground".into(), flame_height: None }, HrrCurve::Constant { hrr: 1e6 });
        let mut c = burning(ground);
        super::super::tests::boundary(&mut c, TOP).name = "Ground".into();
        super::super::tests::boundary(&mut c, "Ground").surfaces = vec!["domain/z-".into()];
        assert!(c.tunnel_opts().carries.wrong.unwrap().contains("a side of the tunnel"));
        // 20 kW has a D* of 0.2 m, one cell
        let (_, notes) = sources(&burning(ball("Bin", HrrCurve::Constant { hrr: 2e4 })).tunnel_opts(), 0);
        assert!(notes.len() == 1 && notes[0].contains("1.0 cells across"), "{notes:?}");
        // and one in no cell
        let carries = burning(ball("Bin", HrrCurve::Constant { hrr: 1e6 })).tunnel_opts().carries;
        assert!(carries.placed(&[super::super::Whose::Fire(0)], &[None], 0.2).unwrap_err().contains("fire Bin holds no cell"));
    }
}
