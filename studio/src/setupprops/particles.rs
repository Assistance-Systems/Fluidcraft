// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of particles (Lagrangian particle tracking): a physics' particle model (with wall
//! erosion, droplet breakup and evaporation, and the DEM: colliding spheres with their contact
//! materials), the injectors (and their droplets' liquid, boxes filled with a packed bed, their
//! particles' own contact material), and what each boundary does with particles that reach it
//! (and its own erosion settings and DEM wall material; on a liquid film's wall, joining the
//! film, with the impingement regimes of the model). Each change is a `particles.set`,
//! `injector.set`, `boundary.particles`, `boundary.erosion` or `boundary.dem` command.

use super::{text, Panel};
use eframe::egui;
use fluidcraft_case::dem::{Dem, DemMaterial};
use fluidcraft_case::droplets::{BreakupModel, Liquid};
use fluidcraft_case::erosion::{Erosion, ErosionLaw, Restitution, WallErosion, WallMaterial, MATERIALS};
use fluidcraft_case::particles::{InjectorShape, ParticleBc, ParticleModel, SizeDistribution};
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Setup};
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

fn opts(v: &[(&str, &str)]) -> Vec<(String, String, Option<String>)> {
    v.iter().map(|(k, l)| (k.to_string(), l.to_string(), None)).collect()
}

/// The settings of a particle model that the panel changes.
const MODEL_KEYS: [&str; 10] = ["coupling", "drag", "dispersion", "pressure_gradient", "virtual_mass", "saffman_lift", "step", "max_time", "max_steps", "tracks_kept"];

/// The id of a serialised enum value ("one_way", "point", "rebound").
fn id_of(j: Value) -> String {
    j.as_str().or_else(|| j["type"].as_str()).unwrap_or_default().to_string()
}

/// The wall material preset with a Vickers hardness, taken when a law that needs one (Oka,
/// Finnie) is picked for a material without it.
const HARD_PRESET: &str = "stainless_steel_316";

/// The erosion laws, for a drop-down.
fn law_options() -> Vec<(String, String, Option<String>)> {
    opts(&[("dnv", "DNV-RP-O501 (sand in pipes)"), ("oka", "Oka (from the wall's hardness)"), ("finnie", "Finnie (ductile cutting)")])
}

/// The wall material presets, for a drop-down, with the material `m` when it is the user's own.
fn material_options(m: &WallMaterial) -> (String, Vec<(String, String, Option<String>)>) {
    let mut o: Vec<(String, String, Option<String>)> = MATERIALS.iter().map(|(k, l, _)| (k.to_string(), l.to_string(), None)).collect();
    let current = match m.source() {
        Some((k, _)) => k.to_string(),
        None => {
            o.push(("custom".into(), format!("Own: {}", m.name), None));
            "custom".into()
        }
    };
    (current, o)
}

/// The DEM contact material presets, for a drop-down: first `default` (an entry for "as the
/// physics", when given), then the presets, then the material `m` when it is the user's own.
fn dem_options(m: Option<&DemMaterial>, default: Option<String>) -> (String, Vec<(String, String, Option<String>)>) {
    let mut o: Vec<(String, String, Option<String>)> = default.into_iter().map(|l| ("default".to_string(), l, None)).collect();
    o.extend(fluidcraft_case::dem::MATERIALS.iter().map(|(k, l, _)| (k.to_string(), l.to_string(), None)));
    let current = match m.map(|m| (m, m.source())) {
        None => "default".to_string(),
        Some((_, Some((k, _)))) => k.to_string(),
        Some((m, None)) => {
            o.push(("custom".into(), format!("Own: {}", m.name), None));
            "custom".into()
        }
    };
    (current, o)
}

/// The values of a DEM contact material that its rows change.
const DEM_MATERIAL_KEYS: [&str; 5] = ["young", "poisson", "restitution", "friction", "rolling"];

/// `m` (a DEM material as JSON) with value `field` set to `new`: a preset with a value changed is
/// the user's own material.
fn dem_material_edit(m: &Value, field: &str, new: &Value) -> Option<Value> {
    if !DEM_MATERIAL_KEYS.contains(&field) {
        return None;
    }
    let mut d: DemMaterial = serde_json::from_value(m.clone()).ok()?;
    if d.source().is_some() {
        d.name = format!("{} (own values)", d.name);
    }
    let mut j = serde_json::to_value(d).ok()?;
    j[field] = json!(new.as_f64().filter(|x| x.is_finite())?);
    Some(j)
}

impl Panel<'_> {
    /// The particle model of physics `c`: on the physics node and on its Particles node.
    pub(super) fn particles(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let vof = c.free_surface().then_some("particles are not tracked in a free-surface flow yet");
        self.check(ui, "particles", "Particles", c.particles.is_some(), if c.particles.is_some() { None } else { vof });
        let Some(m) = &c.particles else { return };
        self.pick(
            ui,
            "particles.coupling",
            "Coupling",
            &id_of(json!(m.coupling)),
            &opts(&[("one_way", "One-way (the flow moves the particles)"), ("two_way", "Two-way (their drag pushes the flow)")]),
        );
        self.pick(
            ui,
            "particles.drag",
            "Drag law",
            &id_of(json!(m.drag)),
            &opts(&[("schiller_naumann", "Schiller–Naumann"), ("morsi_alexander", "Morsi–Alexander"), ("stokes", "Stokes (creeping flow)")]),
        );
        self.check(ui, "particles.dispersion", "Random walk", m.dispersion, None);
        self.check(ui, "particles.pressure_gradient", "Pressure-gradient force", m.pressure_gradient, None);
        self.check(ui, "particles.virtual_mass", "Virtual mass", m.virtual_mass, None);
        self.check(ui, "particles.saffman_lift", "Saffman lift", m.saffman_lift, None);
        self.num(ui, "particles.step", "Step, part of a cell (0: 0.3)", m.step, "", Dim::NONE);
        self.num(ui, "particles.max_time", "Longest time followed (0: no limit)", m.max_time, "s", Dim::TIME);
        self.num(ui, "particles.max_steps", "Most steps per parcel (0: 50 000)", f64::from(m.max_steps), "", Dim::NONE);
        self.num(ui, "particles.tracks_kept", "Tracks kept (0: 500)", f64::from(m.tracks_kept), "", Dim::NONE);
        self.spray(ui, c, m);
        // what droplets do at the walls of a liquid film
        if c.film.is_some() || m.impingement.is_some() {
            let current = if m.impingement.is_some() { "bai_gosman" } else { "off" };
            let o = opts(&[("off", "Off: every droplet joins the film"), ("bai_gosman", "Bai–Gosman: stick, rebound, spread or splash")]);
            self.pick(ui, "particles.impingement", "Impingement regimes (Bai-Gosman)", current, &o);
        }
        self.dem(ui, m);
        if let Some(p) = m.problem() {
            text(ui, "", egui::RichText::new(p).color(crate::preflight::ERR));
        }
    }

    /// Wall erosion, droplet breakup and evaporation of the particle model `m` of physics `c`.
    fn spray(&mut self, ui: &mut egui::Ui, c: &Continuum, m: &ParticleModel) {
        self.check(ui, "particles.erosion", "Erosion", m.erosion.is_some(), None);
        if let Some(e) = &m.erosion {
            self.pick(ui, "particles.erosion.law", "Erosion law", &id_of(json!(e.law)), &law_options());
            let (current, o) = material_options(&e.material);
            self.pick(ui, "particles.erosion.material", "Wall material", &current, &o);
            self.num(ui, "particles.erosion.material.density", "Wall density", e.material.density, "kg/m³", Dim::DENSITY);
            match e.law {
                ErosionLaw::Dnv => {
                    self.num(ui, "particles.erosion.material.k", "DNV constant K", e.material.k, "", Dim::NONE);
                    self.num(ui, "particles.erosion.material.n", "DNV speed exponent n", e.material.n, "", Dim::NONE);
                }
                ErosionLaw::Oka => {
                    self.num(ui, "particles.erosion.material.hardness", "Vickers hardness", e.material.hardness, "GPa", Dim::NONE);
                    // K is in mm³/kg: shown as a plain number (the unit parser would scale mm³)
                    self.num(ui, "particles.erosion.oka_k", "Oka's K, mm³/kg (0: 65, sand)", e.oka_k, "", Dim::NONE);
                }
                ErosionLaw::Finnie => {
                    self.num(ui, "particles.erosion.material.hardness", "Vickers hardness", e.material.hardness, "GPa", Dim::NONE);
                    self.num(ui, "particles.erosion.finnie_share", "Share cutting ideally (0: 0.5)", e.finnie_share, "", Dim::NONE);
                }
            }
            let o = opts(&[("boundary", "The boundary's restitution"), ("grant_tabakoff", "Grant–Tabakoff (sand on aluminium)")]);
            self.pick(ui, "particles.erosion.restitution", "Rebound on eroding walls", &id_of(json!(e.restitution)), &o);
        }
        let breakup = m.breakup.as_ref().map_or("off".to_string(), |b| id_of(json!(b.model)));
        let o = opts(&[("off", "Off"), ("tab", "TAB (moderate Weber numbers)"), ("kh_rt", "KH-RT (high-speed injection)")]);
        self.pick(ui, "particles.breakup", "Droplet breakup", &breakup, &o);
        if let Some(b) = &m.breakup {
            if b.model == BreakupModel::KhRt {
                self.num(ui, "particles.breakup.b1", "Breakup time constant B1 (0: 40)", b.b1, "", Dim::NONE);
                self.num(ui, "particles.breakup.c_rt", "Rayleigh–Taylor size constant (0: 0.1)", b.c_rt, "", Dim::NONE);
            }
            self.num(ui, "particles.breakup.max_parcels", "Most parcels (0: 10 × released, ≥ 1000)", f64::from(b.max_parcels), "", Dim::NONE);
        }
        self.check(ui, "particles.evaporation", "Evaporation", m.evaporation.is_some(), None);
        if let Some(e) = &m.evaporation {
            self.check(ui, "particles.evaporation.film", "Film model (Abramzon–Sirignano)", e.film, None);
            if c.energy.is_none() {
                self.num(ui, "particles.evaporation.gas_temperature", "Gas temperature (energy off)", e.gas_temperature_value(), "°C", Dim::TEMPERATURE);
            }
            self.num(ui, "particles.evaporation.pressure", "Gas pressure", e.pressure_value(), "Pa", Dim::PRESSURE);
            let mut o = vec![(String::new(), "Not followed".to_string(), None)];
            o.extend(c.scalars.iter().map(|x| (x.name.clone(), format!("Passive scalar {}", x.name), None)));
            self.pick(ui, "particles.evaporation.vapour_scalar", "Vapour carried by", &e.vapour_scalar, &o);
            if e.vapour_scalar.is_empty() {
                self.num(ui, "particles.evaporation.humidity", "Relative humidity of the gas", e.humidity, "%", Dim::NONE);
            }
        }
    }

    /// The DEM of particle model `m`: on or off, the contact materials of the particles and the
    /// walls, the DEM step, and whether the flow acts on the particles.
    fn dem(&mut self, ui: &mut egui::Ui, m: &ParticleModel) {
        self.check(ui, "particles.dem", "DEM (colliding spheres)", m.dem.is_some(), None);
        let Some(d) = &m.dem else { return };
        self.dem_material(ui, "particles.dem.particles", "Particle contact material", &d.particles);
        self.dem_material(ui, "particles.dem.wall", "Wall contact material", &d.wall);
        self.num(ui, "particles.dem.time_step", "DEM step (0: automatic)", d.time_step, "s", Dim::TIME);
        if d.time_step <= 0.0 {
            self.num(ui, "particles.dem.rayleigh_fraction", "Share of the Rayleigh time (0: 0.2)", d.rayleigh_fraction, "", Dim::NONE);
        }
        self.check(ui, "particles.dem.dry", "Dry (no drag or buoyancy)", d.dry, None);
        if !d.dry {
            self.check(ui, "particles.dem.voidage", "Voidage correction of drag", d.voidage, None);
        }
        if let Some(p) = d.problem() {
            text(ui, "", egui::RichText::new(p).color(crate::preflight::ERR));
        }
    }

    /// The rows of DEM contact material `mat` under `key`: a preset (or the user's own) and its
    /// values.
    fn dem_material(&mut self, ui: &mut egui::Ui, key: &str, label: &str, mat: &DemMaterial) {
        let (current, o) = dem_options(Some(mat), None);
        self.pick(ui, key, label, &current, &o);
        self.dem_values(ui, key, mat);
    }

    /// The values of DEM contact material `mat`, rows `<key>.young` and so on.
    fn dem_values(&mut self, ui: &mut egui::Ui, key: &str, mat: &DemMaterial) {
        self.num(ui, &format!("{key}.young"), "Young's modulus E", mat.young, "GPa", Dim::PRESSURE);
        self.num(ui, &format!("{key}.poisson"), "Poisson's ratio ν", mat.poisson, "", Dim::NONE);
        self.num(ui, &format!("{key}.restitution"), "Restitution e", mat.restitution, "", Dim::NONE);
        self.num(ui, &format!("{key}.friction"), "Sliding friction μ", mat.friction, "", Dim::NONE);
        self.num(ui, &format!("{key}.rolling"), "Rolling friction μr", mat.rolling, "", Dim::NONE);
    }

    /// Injector `name`.
    pub(super) fn injector(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(inj) = self.s.injectors.by_name(name).cloned() else { return };
        let boundaries: Vec<(String, String, Option<String>)> = self.s.regions.iter().flat_map(|r| r.boundaries.iter().map(|b| (b.name.clone(), b.name.clone(), None))).collect();
        // the DEM of the physics with the particle model, when it is on
        let dem = self.s.physics.iter().find_map(|c| c.particles.as_ref()?.dem.clone());
        let fill = matches!(inj.shape, InjectorShape::Fill { .. });
        self.grid(ui, "injector", |me, ui| {
            me.name(ui);
            let mut shapes = opts(&[("point", "Point"), ("cone", "Cone (spray)"), ("surface", "Surface")]);
            if dem.is_some() || fill {
                shapes.push(("fill".into(), InjectorShape::Fill { min: [0.0; 3], max: [0.0; 3], settle: true }.label().into(), None));
            }
            me.pick(ui, "shape.type", "Shape", &id_of(json!(&inj.shape)), &shapes);
            match &inj.shape {
                InjectorShape::Point { position, velocity } => {
                    me.vec3(ui, "shape.position", "Position", *position, "m", Dim::LENGTH);
                    me.vec3(ui, "shape.velocity", "Starting velocity", *velocity, "m/s", Dim::VELOCITY);
                }
                InjectorShape::Cone { position, direction, half_angle, speed, radius } => {
                    me.vec3(ui, "shape.position", "Nozzle position", *position, "m", Dim::LENGTH);
                    me.vec3(ui, "shape.direction", "Spray direction", *direction, "", Dim::NONE);
                    me.num(ui, "shape.half_angle", "Half cone angle", *half_angle, "°", Dim::ANGLE);
                    me.num(ui, "shape.speed", "Speed", *speed, "m/s", Dim::VELOCITY);
                    me.num(ui, "shape.radius", "Nozzle radius", *radius, "mm", Dim::LENGTH);
                }
                InjectorShape::Surface { boundary, speed } => {
                    me.pick(ui, "shape.boundary", "Boundary", boundary, &boundaries);
                    me.num(ui, "shape.speed", "Speed into the flow (0: the flow's)", speed.unwrap_or(0.0), "m/s", Dim::VELOCITY);
                }
                InjectorShape::Fill { min, max, settle } => {
                    me.vec3(ui, "shape.min", "Box from", *min, "m", Dim::LENGTH);
                    me.vec3(ui, "shape.max", "Box to", *max, "m", Dim::LENGTH);
                    me.check(ui, "shape.settle", "Settle under gravity first", *settle, None);
                }
            }
            me.num(ui, "density", "Particle density", inj.density, "kg/m³", Dim::DENSITY);
            let liquid = match &inj.liquid {
                None => "solid",
                Some(l) if l.name == "Water" => "water",
                Some(_) => "custom",
            };
            let mut o = opts(&[("solid", "Solid particles"), ("water", "Water droplets")]);
            if let Some(l) = inj.liquid.as_ref().filter(|_| liquid == "custom") {
                o.push(("custom".into(), format!("Droplets of {}", l.name), None));
            }
            me.pick(ui, "liquid", "Particles are", liquid, &o);
            if let Some(l) = &inj.liquid {
                me.num(ui, "liquid.temperature", "Droplet temperature", l.temperature, "°C", Dim::TEMPERATURE);
                me.num(ui, "liquid.surface_tension", "Surface tension", l.surface_tension, "N/m", Dim::NONE);
                me.num(ui, "liquid.viscosity", "Liquid viscosity", l.viscosity, "Pa·s", Dim::DYNAMIC_VISCOSITY);
                me.num(ui, "liquid.specific_heat", "Liquid specific heat", l.specific_heat, "J/(kg K)", Dim::NONE);
                me.num(ui, "liquid.latent_heat", "Latent heat at the boiling point", l.latent_heat, "J/kg", Dim::NONE);
                me.num(ui, "liquid.boiling_point", "Boiling point", l.boiling_point, "°C", Dim::TEMPERATURE);
                me.num(ui, "liquid.diffusivity", "Vapour diffusivity in the gas (25 °C)", l.diffusivity, "m²/s", Dim::KINEMATIC_VISCOSITY);
            }
            me.pick(ui, "diameter.type", "Sizes", &id_of(json!(&inj.diameter)), &opts(&[("fixed", "One size"), ("uniform", "Uniform"), ("rosin_rammler", "Rosin–Rammler")]));
            match inj.diameter {
                SizeDistribution::Fixed { diameter } => me.num(ui, "diameter.diameter", "Diameter", diameter, "µm", Dim::LENGTH),
                SizeDistribution::Uniform { min, max } => {
                    me.num(ui, "diameter.min", "Smallest diameter", min, "µm", Dim::LENGTH);
                    me.num(ui, "diameter.max", "Largest diameter", max, "µm", Dim::LENGTH);
                }
                SizeDistribution::RosinRammler { size, spread, min, max } => {
                    me.num(ui, "diameter.size", "Size (36.8 % of the mass above)", size, "µm", Dim::LENGTH);
                    me.num(ui, "diameter.spread", "Spread", spread, "", Dim::NONE);
                    me.num(ui, "diameter.min", "Cut below (0: none)", min, "µm", Dim::LENGTH);
                    me.num(ui, "diameter.max", "Cut above (0: none)", max, "µm", Dim::LENGTH);
                }
            }
            if fill {
                // a box is filled once, with this many particles
                me.num(ui, "parcels", "Particles in the box", f64::from(inj.parcels), "", Dim::NONE);
                me.num(ui, "start", "Filled at", inj.start, "s", Dim::TIME);
            } else {
                me.num(ui, "mass_flow", "Mass flow", inj.mass_flow, "kg/s", Dim::MASS_FLOW);
                // with the DEM every particle is one sphere, released as the mass flow asks
                if dem.is_none() {
                    me.num(ui, "parcels", "Parcels", f64::from(inj.parcels), "", Dim::NONE);
                }
                me.num(ui, "start", "Starts at", inj.start, "s", Dim::TIME);
                me.num(ui, "stop", "Stops at (0: never)", inj.stop, "s", Dim::TIME);
            }
            if let Some(d) = &dem {
                let (current, o) = dem_options(inj.material.as_ref(), Some(format!("As the physics: {}", d.particles.name)));
                me.pick(ui, "material", "Contact material", &current, &o);
                if let Some(m) = &inj.material {
                    me.dem_values(ui, "material", m);
                }
            }
            let names: Vec<String> = boundaries.iter().map(|b| b.0.clone()).collect();
            if let Some(p) = inj.problem(&names) {
                text(ui, "", egui::RichText::new(p).color(crate::preflight::ERR));
            }
        });
    }

    /// What boundary `b` does with particles, when its region's physics has them.
    pub(super) fn boundary_particles(&mut self, ui: &mut egui::Ui, region: &str, b: &Boundary) {
        let s = self.s;
        let on = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)).is_some_and(|c| c.particles.is_some());
        if !on {
            return;
        }
        // on a wall the liquid film is solved on, droplets join the film unless told otherwise
        let film = s.regions.by_name(region).and_then(|r| fluidcraft_case::film::particle_default(s, r, &b.name));
        let auto = film.unwrap_or_else(|| ParticleBc::default_for(&b.kind));
        let bc = b.particles.unwrap_or(auto);
        let current = if b.particles.is_none() { "default".to_string() } else { id_of(json!(bc)) };
        let reason = if film.is_some() { "automatic: droplets join the liquid film solved on this wall" } else { ParticleBc::default_reason(&b.kind) };
        let default = format!("Automatic: {} ({})", auto.label().to_lowercase(), reason);
        let mut o = vec![
            ("default".to_string(), default, None),
            ("rebound".to_string(), "Rebound".to_string(), None),
            ("stick".to_string(), "Stick".to_string(), None),
            ("escape".to_string(), "Escape".to_string(), None),
        ];
        if matches!(b.kind, BoundaryKind::Wall { .. }) || b.particles == Some(ParticleBc::Film) {
            o.push(("film".to_string(), "Film (join the wall's liquid film)".to_string(), None));
        }
        self.pick(ui, "particles", "Particles", &current, &o);
        if let (Some(ParticleBc::Rebound { normal, tangential }), Some(_)) = (Some(bc), b.particles) {
            self.num(ui, "particles.normal", "Restitution across the wall", normal, "", Dim::NONE);
            self.num(ui, "particles.tangential", "Restitution along the wall", tangential, "", Dim::NONE);
        }
        self.boundary_dem(ui, region, b);
        // a wall's own erosion settings, when the physics has erosion on
        let erosion = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)).and_then(|c| c.particles.as_ref()).and_then(|m| m.erosion.as_ref());
        let Some(e) = erosion.filter(|_| matches!(b.kind, BoundaryKind::Wall { .. })) else { return };
        let own = e.walls.iter().find(|w| w.boundary == b.name);
        let current = match own {
            None => "default",
            Some(w) if w.off => "off",
            Some(_) => "own",
        };
        let o = vec![
            ("default".to_string(), format!("As the physics: {}, {}", e.law.label(), e.material.name), None),
            ("off".to_string(), "Off on this wall".to_string(), None),
            ("own".to_string(), "Its own law or material".to_string(), None),
        ];
        self.pick(ui, "particles.erosion", "Erosion", current, &o);
        if let Some(w) = own.filter(|w| !w.off) {
            self.pick(ui, "particles.erosion.law", "Erosion law", &id_of(json!(w.law.unwrap_or(e.law))), &law_options());
            let (current, o) = material_options(w.material.as_ref().unwrap_or(&e.material));
            self.pick(ui, "particles.erosion.material", "Wall material", &current, &o);
        }
    }

    /// A wall's own DEM contact material, when its region's physics has the DEM on.
    fn boundary_dem(&mut self, ui: &mut egui::Ui, region: &str, b: &Boundary) {
        let s = self.s;
        let dem = s.regions.by_name(region).and_then(|r| s.physics.by_name(&r.physics)).and_then(|c| c.particles.as_ref()).and_then(|m| m.dem.as_ref());
        let Some(d) = dem.filter(|_| matches!(b.kind, BoundaryKind::Wall { .. })) else { return };
        let own = d.walls.iter().find(|w| w.boundary == b.name).map(|w| &w.material);
        let (current, o) = dem_options(own, Some(format!("As the physics: {}", d.wall.name)));
        self.pick(ui, "particles.dem", "Wall contact material", &current, &o);
        if let Some(m) = own {
            self.dem_values(ui, "particles.dem", m);
        }
    }
}

/// Changes `key` (below "particles.erosion", "particles.breakup" or "particles.evaporation") of
/// the particle model `j` (as JSON) to `new`; `None` when the key is not one of them.
fn spray_edit(j: &mut Value, key: &str, new: Value) -> Option<()> {
    let num = |v: &Value| v.as_f64().filter(|x| x.is_finite());
    match key {
        "particles.erosion" => j["erosion"] = if new.as_bool()? { serde_json::to_value(Erosion::default()).ok()? } else { Value::Null },
        "particles.breakup" => match new.as_str()? {
            "off" => j["breakup"] = Value::Null,
            id => {
                serde_json::from_value::<BreakupModel>(json!(id)).ok()?;
                if !j["breakup"].is_object() {
                    j["breakup"] = json!({});
                }
                j["breakup"]["model"] = json!(id);
            }
        },
        "particles.evaporation" => j["evaporation"] = if new.as_bool()? { serde_json::to_value(fluidcraft_case::droplets::Evaporation::default()).ok()? } else { Value::Null },
        k => {
            let (part, field) = k.strip_prefix("particles.")?.split_once('.')?;
            if !matches!(part, "erosion" | "breakup" | "evaporation") || !j[part].is_object() {
                return None;
            }
            let e = &mut j[part];
            match (part, field) {
                ("erosion", "law") => {
                    let law = serde_json::from_value::<ErosionLaw>(new).ok()?;
                    e["law"] = json!(law);
                    // a law that needs the wall's hardness, on a material without one: the preset that has it
                    if law.needs_hardness() && serde_json::from_value::<WallMaterial>(e["material"].clone()).ok()?.hardness <= 0.0 {
                        e["material"] = serde_json::to_value(WallMaterial::preset(HARD_PRESET)?).ok()?;
                    }
                }
                ("erosion", "restitution") => e["restitution"] = json!(serde_json::from_value::<Restitution>(new).ok()?),
                ("erosion", "material") => e["material"] = serde_json::to_value(WallMaterial::preset(new.as_str()?)?).ok()?,
                ("erosion", f) if f.starts_with("material.") => {
                    let f = f.strip_prefix("material.")?;
                    if !matches!(f, "density" | "k" | "n" | "hardness") {
                        return None;
                    }
                    let mut m: WallMaterial = serde_json::from_value(e["material"].clone()).ok()?;
                    // a preset with a value changed is the user's own material
                    if m.source().is_some() {
                        m.name = format!("{} (own values)", m.name);
                    }
                    let mut mj = serde_json::to_value(m).ok()?;
                    mj[f] = json!(num(&new)?);
                    e["material"] = mj;
                }
                ("erosion", "oka_k" | "finnie_share") | ("breakup", "b1" | "c_rt") | ("evaporation", "gas_temperature" | "pressure") => e[field] = json!(num(&new)?),
                ("evaporation", "humidity") => e["humidity"] = json!(num(&new)?.clamp(0.0, 1.0)),
                ("breakup", "max_parcels") => e["max_parcels"] = json!(num(&new)?.round().max(0.0) as u64),
                ("evaporation", "film") => e["film"] = json!(new.as_bool()?),
                ("evaporation", "vapour_scalar") => e["vapour_scalar"] = json!(new.as_str()?),
                _ => return None,
            }
        }
    }
    Some(())
}

/// Changes `key` ("particles.dem" on or off, "particles.dem.<setting>", "particles.dem.particles"
/// or "particles.dem.wall": a preset, "particles.dem.particles.<value>") of the particle model `j`
/// (as JSON) to `new`; `None` when the key is not one of them.
fn dem_edit(j: &mut Value, key: &str, new: Value) -> Option<()> {
    if key == "particles.dem" {
        j["dem"] = if new.as_bool()? { serde_json::to_value(Dem::default()).ok()? } else { Value::Null };
        return Some(());
    }
    if !j["dem"].is_object() {
        return None;
    }
    let d = &mut j["dem"];
    match key.strip_prefix("particles.dem.")? {
        "time_step" | "rayleigh_fraction" => {
            let k = key.rsplit('.').next()?;
            d[k] = json!(new.as_f64().filter(|x| x.is_finite())?.max(0.0));
        }
        "dry" | "voidage" => {
            let k = key.rsplit('.').next()?;
            d[k] = json!(new.as_bool()?);
        }
        m @ ("particles" | "wall") => d[m] = serde_json::to_value(DemMaterial::preset(new.as_str()?)?).ok()?,
        k => {
            let (m, field) = k.split_once('.')?;
            if !matches!(m, "particles" | "wall") {
                return None;
            }
            d[m] = dem_material_edit(&d[m], field, &new)?;
        }
    }
    Some(())
}

/// The `particles.set` command that sets `key` ("particles" on or off, "particles.<setting>")
/// of physics `name` to `new`.
pub(super) fn particles_edit(s: &Setup, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let c = s.physics.by_name(name)?;
    let m = if key == "particles" {
        if new.as_bool()? {
            serde_json::to_value(c.particles.clone().unwrap_or_default()).ok()?
        } else {
            Value::Null
        }
    } else if ["particles.erosion", "particles.breakup", "particles.evaporation"].iter().any(|p| key.starts_with(p)) {
        let mut j = serde_json::to_value(c.particles.as_ref()?).ok()?;
        spray_edit(&mut j, key, new)?;
        j
    } else if key == "particles.dem" || key.starts_with("particles.dem.") {
        let mut j = serde_json::to_value(c.particles.as_ref()?).ok()?;
        dem_edit(&mut j, key, new)?;
        j
    } else if key == "particles.impingement" {
        let mut j = serde_json::to_value(c.particles.as_ref()?).ok()?;
        j["impingement"] = match new.as_str()? {
            "off" => Value::Null,
            "bai_gosman" => serde_json::to_value(fluidcraft_case::film::Impingement::default()).ok()?,
            _ => return None,
        };
        j
    } else {
        let k = key.strip_prefix("particles.").filter(|k| MODEL_KEYS.contains(k))?;
        let mut j = serde_json::to_value(c.particles.as_ref()?).ok()?;
        let v = if matches!(k, "max_steps" | "tracks_kept") { json!(new.as_f64()?.round().max(0.0) as u64) } else { new };
        j.as_object_mut()?.insert(k.into(), v);
        j
    };
    Some(("particles.set", json!({"physics": name, "particles": m})))
}

/// `shape` as a shape of kind `kind`, at the same place.
fn reshaped(shape: &InjectorShape, kind: &str, boundary: Option<&str>) -> Option<InjectorShape> {
    let at = match shape {
        InjectorShape::Point { position, .. } | InjectorShape::Cone { position, .. } => *position,
        InjectorShape::Surface { .. } => [0.0; 3],
        InjectorShape::Fill { min, max, .. } => std::array::from_fn(|k| 0.5 * (min[k] + max[k])),
    };
    Some(match kind {
        "point" => InjectorShape::Point { position: at, velocity: [0.0; 3] },
        "cone" => InjectorShape::Cone { position: at, direction: [1.0, 0.0, 0.0], half_angle: 15f64.to_radians(), speed: 10.0, radius: 0.0 },
        "surface" => InjectorShape::Surface { boundary: boundary?.to_string(), speed: None },
        // a 0.1 m box round the injector's place, to be sized to the bed
        "fill" => InjectorShape::Fill { min: at.map(|x| x - 0.05), max: at.map(|x| x + 0.05), settle: true },
        _ => return None,
    })
}

/// `d` as a distribution of kind `kind` with the same mean size.
fn resized(d: &SizeDistribution, kind: &str) -> Option<SizeDistribution> {
    let m = d.mean();
    Some(match kind {
        "fixed" => SizeDistribution::Fixed { diameter: m },
        "uniform" => SizeDistribution::Uniform { min: 0.5 * m, max: 1.5 * m },
        "rosin_rammler" => SizeDistribution::RosinRammler { size: m, spread: 3.5, min: 0.0, max: 0.0 },
        _ => return None,
    })
}

/// The `injector.set` command that sets `key` ("shape.type", "shape.<field>", "diameter.type",
/// "diameter.<field>", "density", "mass_flow", "parcels", "start", "stop", "liquid": "solid" or
/// "water", "liquid.<property>", "material": "default" or a DEM preset, "material.<value>") of
/// injector `name`.
pub(super) fn injector_edit(s: &Setup, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let inj = s.injectors.by_name(name)?;
    let mut j = serde_json::to_value(inj).ok()?;
    j.as_object_mut()?.remove("provenance");
    match key {
        "shape.type" => {
            let first = s.regions.iter().flat_map(|r| r.boundaries.iter()).next().map(|b| b.name.clone());
            j["shape"] = serde_json::to_value(reshaped(&inj.shape, new.as_str()?, first.as_deref())?).ok()?;
        }
        "diameter.type" => j["diameter"] = serde_json::to_value(resized(&inj.diameter, new.as_str()?)?).ok()?,
        "shape.speed" if matches!(inj.shape, InjectorShape::Surface { .. }) => {
            j["shape"]["speed"] = if new.as_f64()? > 0.0 { new } else { Value::Null };
        }
        "parcels" => j["parcels"] = json!(new.as_f64()?.round().max(1.0) as u64),
        "density" | "mass_flow" | "start" | "stop" => j[key] = new,
        // DEM: the physics' particle material, or a preset of its own
        "material" => {
            j["material"] = match new.as_str()? {
                "default" => Value::Null,
                k => serde_json::to_value(DemMaterial::preset(k)?).ok()?,
            }
        }
        k if k.starts_with("material.") => {
            if !j["material"].is_object() {
                return None;
            }
            j["material"] = dem_material_edit(&j["material"], k.strip_prefix("material.")?, &new)?;
        }
        "liquid" => match new.as_str()? {
            "solid" => j["liquid"] = Value::Null,
            // water droplets: water's properties at 20 °C and its density
            "water" => {
                j["liquid"] = serde_json::to_value(Liquid::water()).ok()?;
                j["density"] = json!(998.0);
            }
            _ => return None,
        },
        k if k.starts_with("liquid.") => {
            let field = k.strip_prefix("liquid.")?;
            let known = ["temperature", "surface_tension", "viscosity", "specific_heat", "latent_heat", "boiling_point", "diffusivity"];
            if !known.contains(&field) || !j["liquid"].is_object() {
                return None;
            }
            j["liquid"][field] = json!(new.as_f64().filter(|x| x.is_finite())?);
        }
        k => {
            let (part, field) = k.split_once('.')?;
            if !matches!(part, "shape" | "diameter") {
                return None;
            }
            // a field the shape or distribution has (cut-offs and the nozzle radius may be left out at 0)
            let known = j[part].get(field).is_some() || matches!(field, "min" | "max" | "radius");
            if !known || field == "type" {
                return None;
            }
            j[part][field] = new;
        }
    }
    Some(("injector.set", json!({ "injector": j })))
}

/// The `boundary.erosion` command for `key` ("particles.erosion": "default", "off" or "own";
/// "particles.erosion.law"; "particles.erosion.material": a preset) of wall `name` of `region`.
fn boundary_erosion_edit(s: &Setup, region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let r = s.regions.by_name(region)?;
    let e = s.physics.by_name(&r.physics)?.particles.as_ref()?.erosion.as_ref()?;
    let own = e.walls.iter().find(|w| w.boundary == name).cloned();
    let w = match key {
        "particles.erosion" => match new.as_str()? {
            "default" => None,
            "off" => Some(WallErosion { boundary: name.into(), off: true, ..WallErosion::default() }),
            // its own settings start as the physics' law and material
            "own" => Some(own.filter(|w| !w.off).unwrap_or(WallErosion { boundary: name.into(), off: false, law: Some(e.law), material: Some(e.material.clone()) })),
            _ => return None,
        },
        "particles.erosion.law" => {
            let law: ErosionLaw = serde_json::from_value(new).ok()?;
            let mut w = own?;
            if law.needs_hardness() && w.material.as_ref().unwrap_or(&e.material).hardness <= 0.0 {
                w.material = Some(WallMaterial::preset(HARD_PRESET)?);
            }
            w.law = Some(law);
            Some(w)
        }
        "particles.erosion.material" => Some(WallErosion { material: Some(WallMaterial::preset(new.as_str()?)?), ..own? }),
        _ => return None,
    };
    Some(("boundary.erosion", json!({"region": region, "name": name, "erosion": w})))
}

/// The `boundary.dem` command for `key` ("particles.dem": "default" or a preset;
/// "particles.dem.<value>" of its own material) of wall `name` of `region`.
fn boundary_dem_edit(s: &Setup, region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let r = s.regions.by_name(region)?;
    let d = s.physics.by_name(&r.physics)?.particles.as_ref()?.dem.as_ref()?;
    let material = match key {
        "particles.dem" => match new.as_str()? {
            "default" => None,
            k => Some(DemMaterial::preset(k)?),
        },
        k => {
            let own = d.walls.iter().find(|w| w.boundary == name)?;
            let j = dem_material_edit(&serde_json::to_value(&own.material).ok()?, k.strip_prefix("particles.dem.")?, &new)?;
            Some(serde_json::from_value::<DemMaterial>(j).ok()?)
        }
    };
    Some(("boundary.dem", json!({"region": region, "name": name, "material": material})))
}

/// The `boundary.particles` command for `key` ("particles": "default", "rebound", "stick",
/// "escape" or "film"; "particles.normal" or "particles.tangential") of boundary `name` of `region`, the
/// `boundary.erosion` command for its erosion rows ("particles.erosion…"), or the
/// `boundary.dem` command for its DEM wall material ("particles.dem…").
pub(super) fn boundary_edit(s: &Setup, region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    if key.starts_with("particles.erosion") {
        return boundary_erosion_edit(s, region, name, key, new);
    }
    if key == "particles.dem" || key.starts_with("particles.dem.") {
        return boundary_dem_edit(s, region, name, key, new);
    }
    let b = s.regions.by_name(region)?.boundaries.by_name(name)?;
    let bc = match key {
        "particles" => match new.as_str()? {
            "default" => None,
            "rebound" => Some(match b.particles {
                Some(r @ ParticleBc::Rebound { .. }) => r,
                _ => ParticleBc::ELASTIC,
            }),
            "stick" => Some(ParticleBc::Stick),
            "escape" => Some(ParticleBc::Escape),
            "film" => Some(ParticleBc::Film),
            _ => return None,
        },
        "particles.normal" | "particles.tangential" => {
            let Some(ParticleBc::Rebound { mut normal, mut tangential }) = b.particles else { return None };
            if key.ends_with("normal") {
                normal = new.as_f64()?;
            } else {
                tangential = new.as_f64()?;
            }
            Some(ParticleBc::Rebound { normal, tangential })
        }
        _ => return None,
    };
    Some(("boundary.particles", json!({"region": region, "name": name, "particles": bc})))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::particles::{Injector, ParticleModel};
    use fluidcraft_case::setup::SetupEdit;

    fn setup() -> Setup {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut s = fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        s.physics.0[0].particles = Some(ParticleModel::default());
        s.injectors.add(Injector::point("Dust", [0.1, 0.0, 0.0], 50e-6, 2500.0));
        s
    }

    fn apply(s: &mut Setup, f: impl FnOnce(&Setup) -> Option<(&'static str, Value)>) {
        let (id, mut p) = f(s).expect("a command");
        p["command"] = json!(id);
        let e: SetupEdit = serde_json::from_value(p).unwrap_or_else(|e| panic!("{id}: {e}"));
        s.apply(e).unwrap();
    }

    #[test]
    fn particle_settings_become_commands_the_setup_takes() {
        let mut s = setup();
        let c = s.physics.0[0].name.clone();
        apply(&mut s, |s| particles_edit(s, &c, "particles.coupling", json!("two_way")));
        apply(&mut s, |s| particles_edit(s, &c, "particles.virtual_mass", json!(true)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.tracks_kept", json!(120.0)));
        let m = s.physics.0[0].particles.clone().unwrap();
        assert!(m.coupling == fluidcraft_case::particles::Coupling::TwoWay && m.virtual_mass && m.tracks_kept == 120);
        assert!(particles_edit(&s, &c, "particles.nonsense", json!(1)).is_none());
        apply(&mut s, |s| particles_edit(s, &c, "particles", json!(false)));
        assert!(s.physics.0[0].particles.is_none());

        apply(&mut s, |s| injector_edit(s, "Dust", "shape.type", json!("cone")));
        apply(&mut s, |s| injector_edit(s, "Dust", "shape.half_angle", json!(0.3)));
        apply(&mut s, |s| injector_edit(s, "Dust", "shape.radius", json!(0.002)));
        apply(&mut s, |s| injector_edit(s, "Dust", "diameter.type", json!("rosin_rammler")));
        apply(&mut s, |s| injector_edit(s, "Dust", "diameter.max", json!(200e-6)));
        apply(&mut s, |s| injector_edit(s, "Dust", "parcels", json!(57.4)));
        let inj = s.injectors.by_name("Dust").unwrap();
        assert!(matches!(inj.shape, InjectorShape::Cone { half_angle, radius, .. } if half_angle == 0.3 && radius == 0.002));
        assert!(matches!(inj.diameter, SizeDistribution::RosinRammler { max, .. } if max == 200e-6));
        assert_eq!(inj.parcels, 57);
        apply(&mut s, |s| injector_edit(s, "Dust", "shape.type", json!("surface")));
        apply(&mut s, |s| injector_edit(s, "Dust", "shape.speed", json!(3.0)));
        assert!(matches!(s.injectors.by_name("Dust").unwrap().shape, InjectorShape::Surface { speed: Some(3.0), .. }));

        let r = s.regions.0[0].name.clone();
        let b = s.regions.0[0].boundaries.0[0].name.clone();
        apply(&mut s, |s| boundary_edit(s, &r, &b, "particles", json!("rebound")));
        apply(&mut s, |s| boundary_edit(s, &r, &b, "particles.normal", json!(0.5)));
        assert_eq!(s.regions.0[0].boundaries.0[0].particles, Some(ParticleBc::Rebound { normal: 0.5, tangential: 1.0 }));
        apply(&mut s, |s| boundary_edit(s, &r, &b, "particles", json!("default")));
        assert_eq!(s.regions.0[0].boundaries.0[0].particles, None);
        // droplets that join a liquid film, with the impingement regimes
        apply(&mut s, |s| boundary_edit(s, &r, &b, "particles", json!("film")));
        assert_eq!(s.regions.0[0].boundaries.0[0].particles, Some(ParticleBc::Film));
        apply(&mut s, |s| particles_edit(s, &c, "particles", json!(true)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.impingement", json!("bai_gosman")));
        assert!(s.physics.0[0].particles.as_ref().unwrap().impingement.is_some());
        apply(&mut s, |s| particles_edit(s, &c, "particles.impingement", json!("off")));
        assert!(s.physics.0[0].particles.as_ref().unwrap().impingement.is_none());
    }

    #[test]
    fn erosion_breakup_and_evaporation_rows_become_commands_the_setup_takes() {
        let mut s = setup();
        let c = s.physics.0[0].name.clone();
        let model = |s: &Setup| s.physics.0[0].particles.clone().unwrap();
        apply(&mut s, |s| particles_edit(s, &c, "particles.erosion", json!(true)));
        // Oka needs a hardness, which steel has not here: the preset with one is taken
        apply(&mut s, |s| particles_edit(s, &c, "particles.erosion.law", json!("oka")));
        assert_eq!(model(&s).erosion.unwrap().material, WallMaterial::preset("stainless_steel_316").unwrap());
        apply(&mut s, |s| particles_edit(s, &c, "particles.erosion.restitution", json!("grant_tabakoff")));
        apply(&mut s, |s| particles_edit(s, &c, "particles.erosion.material.hardness", json!(2.0)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.erosion.oka_k", json!(60.0)));
        let e = model(&s).erosion.unwrap();
        assert!(e.law == ErosionLaw::Oka && e.restitution == Restitution::GrantTabakoff && e.oka_k == 60.0);
        assert!(e.material.hardness == 2.0 && e.material.name == "Stainless steel 316 (own values)" && e.material.source().is_none());
        apply(&mut s, |s| particles_edit(s, &c, "particles.erosion.law", json!("dnv")));
        apply(&mut s, |s| particles_edit(s, &c, "particles.erosion.material", json!("steel")));
        assert!(particles_edit(&s, &c, "particles.erosion.material.colour", json!(1.0)).is_none());

        apply(&mut s, |s| particles_edit(s, &c, "particles.breakup", json!("kh_rt")));
        apply(&mut s, |s| particles_edit(s, &c, "particles.breakup.b1", json!(20.0)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.breakup.max_parcels", json!(5000.4)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.evaporation", json!(true)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.evaporation.humidity", json!(0.5)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.evaporation.film", json!(false)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.evaporation.gas_temperature", json!(330.0)));
        let m = model(&s);
        let b = m.breakup.unwrap();
        assert!(b.model == BreakupModel::KhRt && b.b1 == 20.0 && b.max_parcels == 5000);
        let ev = m.evaporation.unwrap();
        assert!(ev.humidity == 0.5 && !ev.film && ev.gas_temperature == 330.0);
        assert!(particles_edit(&s, &c, "particles.breakup", json!("nonsense")).is_none());
        apply(&mut s, |s| particles_edit(s, &c, "particles.breakup", json!("off")));
        assert!(model(&s).breakup.is_none());

        // the injector's droplets
        apply(&mut s, |s| injector_edit(s, "Dust", "liquid", json!("water")));
        apply(&mut s, |s| injector_edit(s, "Dust", "liquid.temperature", json!(300.0)));
        let inj = s.injectors.by_name("Dust").unwrap();
        assert!(inj.density == 998.0 && inj.liquid.as_ref().unwrap().temperature == 300.0);
        assert!(injector_edit(&s, "Dust", "liquid.colour", json!(1.0)).is_none());
        apply(&mut s, |s| injector_edit(s, "Dust", "liquid", json!("solid")));
        assert!(s.injectors.by_name("Dust").unwrap().liquid.is_none());

        // a wall's own erosion settings
        let r = s.regions.0[0].name.clone();
        let wall = s.regions.0[0].boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::Wall { .. })).unwrap().name.clone();
        let erosion = |s: &Setup| s.physics.0[0].particles.clone().unwrap().erosion.unwrap();
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "particles.erosion", json!("own")));
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "particles.erosion.material", json!("titanium")));
        let e = erosion(&s);
        let (law, mat) = e.for_boundary(&wall).unwrap();
        assert!(law == ErosionLaw::Dnv && mat.name == "Titanium");
        // Finnie needs a hardness, which titanium has not here
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "particles.erosion.law", json!("finnie")));
        assert_eq!(erosion(&s).for_boundary(&wall).unwrap().1.name, "Stainless steel 316");
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "particles.erosion", json!("off")));
        assert!(erosion(&s).for_boundary(&wall).is_none());
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "particles.erosion", json!("default")));
        assert!(erosion(&s).walls.is_empty());
    }

    #[test]
    fn dem_rows_become_commands_the_setup_takes() {
        let mut s = setup();
        let c = s.physics.0[0].name.clone();
        let dem = |s: &Setup| s.physics.0[0].particles.clone().unwrap().dem;
        assert!(particles_edit(&s, &c, "particles.dem.dry", json!(true)).is_none(), "DEM is off");
        apply(&mut s, |s| particles_edit(s, &c, "particles.dem", json!(true)));
        assert_eq!(dem(&s), Some(Dem::default()));
        apply(&mut s, |s| particles_edit(s, &c, "particles.dem.particles", json!("soft")));
        apply(&mut s, |s| particles_edit(s, &c, "particles.dem.wall.friction", json!(0.5)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.dem.rayleigh_fraction", json!(0.1)));
        apply(&mut s, |s| particles_edit(s, &c, "particles.dem.dry", json!(true)));
        let d = dem(&s).unwrap();
        assert_eq!(d.particles, DemMaterial::preset("soft").unwrap());
        assert!(d.wall.friction == 0.5 && d.wall.name == "Steel (own values)" && d.wall.source().is_none());
        assert!(d.rayleigh_fraction == 0.1 && d.dry);
        assert!(particles_edit(&s, &c, "particles.dem.wall.colour", json!(1.0)).is_none());
        assert!(particles_edit(&s, &c, "particles.dem.particles", json!("cheese")).is_none());

        // a box filled with a packed bed, of an injector with its own material
        apply(&mut s, |s| injector_edit(s, "Dust", "shape.type", json!("fill")));
        apply(&mut s, |s| injector_edit(s, "Dust", "shape.max", json!([0.3, 0.2, 0.2])));
        apply(&mut s, |s| injector_edit(s, "Dust", "shape.settle", json!(false)));
        apply(&mut s, |s| injector_edit(s, "Dust", "material", json!("alumina")));
        apply(&mut s, |s| injector_edit(s, "Dust", "material.rolling", json!(0.02)));
        let inj = s.injectors.by_name("Dust").unwrap();
        assert!(matches!(inj.shape, InjectorShape::Fill { min, max, settle: false } if min == [0.05, -0.05, -0.05] && max == [0.3, 0.2, 0.2]), "{:?}", inj.shape);
        assert!(inj.material.as_ref().is_some_and(|m| m.rolling == 0.02 && m.young == 3.8e11));
        apply(&mut s, |s| injector_edit(s, "Dust", "material", json!("default")));
        assert!(s.injectors.by_name("Dust").unwrap().material.is_none());
        // back to a point at the box's centre
        apply(&mut s, |s| injector_edit(s, "Dust", "shape.type", json!("point")));
        let InjectorShape::Point { position, .. } = s.injectors.by_name("Dust").unwrap().shape else { panic!("not a point") };
        assert!(position.iter().zip([0.175, 0.075, 0.075]).all(|(a, b)| (a - b).abs() < 1e-12), "{position:?}");

        // a wall's own DEM material
        let r = s.regions.0[0].name.clone();
        let wall = s.regions.0[0].boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::Wall { .. })).unwrap().name.clone();
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "particles.dem", json!("aluminium")));
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "particles.dem.restitution", json!(0.6)));
        let d = dem(&s).unwrap();
        assert_eq!(d.wall_material(&wall).restitution, 0.6);
        assert_eq!(d.wall_material(&wall).name, "Aluminium alloy (own values)");
        apply(&mut s, |s| boundary_edit(s, &r, &wall, "particles.dem", json!("default")));
        assert!(dem(&s).unwrap().walls.is_empty());
        apply(&mut s, |s| particles_edit(s, &c, "particles.dem", json!(false)));
        assert!(dem(&s).is_none());
    }
}
