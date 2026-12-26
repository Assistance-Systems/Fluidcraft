// SPDX-License-Identifier: AGPL-3.0-or-later
//! Particles in finite-volume runs (Lagrangian particle tracking; STAR-CCM+ "Lagrangian
//! multiphase", Fluent "discrete phase model"): the cloud built from the case, tracked with the
//! run, and the results kept with the run.
//!
//! * A steady run tracks the parcels through the converged flow when it ends. With two-way
//!   coupling it also tracks them every `coupling_every` iterations and hands the force they put
//!   on the fluid to the momentum equations as a source (relaxed by half each time), the
//!   particle-source-in-cell method of Crowe, Sharma and Stock (1977), J. Fluids Eng. 99,
//!   325–332.
//! * A transient run releases and moves the parcels with every time step.
//! * `particles.track` tracks through the saved or current fields afterwards (steady).
//!
//! The results go into the run folder ([`FILE`]; a post file's own copy beside it, so the
//! solution history keeps the parcels of each saved moment), into the fields that scenes draw
//! ([`fluidcraft_post::FieldSet::particles`]) and, as the fates, into the run's notes.
//!
//! Wall erosion: the walls that particles rebound from or stick to erode with the law and
//! material of the physics' erosion settings, or of the boundary's own (`boundary.erosion`).
//! DEM (`particles.dem`): every particle is a sphere that touches the others and the walls,
//! with the walls' contact material (`boundary.dem`); symmetry planes are frictionless mirrors.
//! The contacts, kinetic energy and wall forces go into the run's notes and, one row per time
//! step, into [`DEM_FILE`].
//! Liquid films (`film.set`, `boundary.film`): droplets that reach a wall the film is solved on
//! join its film ([`ParticleRun::set_film`]): at once in a transient run, as steady rates for
//! the film to settle with at the end of a steady run; with the impingement regimes the cloud
//! sees which film faces are wet.
//! Droplets: evaporating droplets read the gas temperature from the energy equation (or the
//! evaporation settings when it is off) and the vapour from the passive scalar the settings
//! name; their heat goes back into the energy equation and their vapour into that scalar, as
//! sources relaxed like the drag (the gas density does not change with the vapour until a
//! species model comes).

use crate::commands::{ApiError, Output};
use crate::session::Session;
use fluidcraft::case::Case;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
use fluidcraft_case::particles::{ParticleBc, ParticleModel, ParticleResults};
use fluidcraft_case::setup::{BoundaryKind, Continuum, Phases, Region, Setup, Time};
use fluidcraft_fv::sources::{MomentumSource, SourceContext};
use fluidcraft_mesh::PolyMesh;
use fluidcraft_particles::droplet::GasField;
use fluidcraft_particles::erosion::WallWear;
use fluidcraft_particles::{CarrierFlow, Cloud, CloudSetup, Fluid, PatchRule};
use fluidcraft_post::{FieldSet, ZoneMesh};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};
use std::borrow::Cow;
use std::path::Path;
use std::sync::{Arc, RwLock};

/// The particle results of a run, in its folder.
pub const FILE: &str = "particles.json";
/// The DEM's history of a run (one row per time step), in its folder.
pub const DEM_FILE: &str = "dem.csv";

/// The case's first region, its physics and the physics' particle model, when it has one.
pub fn region_model(setup: &Setup) -> Option<(&Region, &Continuum, &ParticleModel)> {
    let r = setup.regions.get(0)?;
    let c = setup.physics.by_name(&r.physics)?;
    Some((r, c, c.particles.as_ref()?))
}

/// The carrier fluid of physics `c`.
fn fluid(setup: &Setup, c: &Continuum) -> Result<Fluid, String> {
    let name = match &c.phases {
        Phases::Single { material } => material,
        Phases::FreeSurface { .. } => return Err("particles are not tracked in a free-surface (two-phase) flow yet: switch particles off in the physics".into()),
    };
    let m = setup.material(name).ok_or_else(|| format!("unknown material {name}"))?;
    Ok(Fluid { density: m.density, viscosity: m.viscosity })
}

/// What each patch of `mesh` does with particles, which patches are no-slip walls, and the
/// patches of each surface injector's boundary. Patches bind to boundaries as the flow solver
/// binds them: the boundary named after the patch or listing it among its surfaces; a part's
/// surface no boundary takes is a wall.
pub fn cloud_setup(setup: &Setup, region: &Region, model: &ParticleModel, mesh: &PolyMesh) -> Result<(CloudSetup, Vec<bool>), String> {
    // a side of the domain no boundary takes is a wall too, as for the flow
    let part_surfaces: Vec<String> = setup.surfaces();
    let mut patches = Vec::with_capacity(mesh.patches().len());
    let mut walls = Vec::with_capacity(mesh.patches().len());
    for p in mesh.patches() {
        let default_wall = part_surfaces.contains(&p.name).then(|| fluidcraft_case::setup::Boundary::default_wall(&p.name));
        let b = region.boundaries.iter().find(|b| b.name == p.name || b.surfaces.contains(&p.name)).or(default_wall.as_ref());
        walls.push(b.is_some_and(|b| matches!(b.kind, BoundaryKind::Wall { slip: false })));
        // a wall with a liquid film takes the droplets into it unless the case says otherwise
        let bc = |b: &fluidcraft_case::setup::Boundary| b.particles.or_else(|| fluidcraft_case::film::particle_default(setup, region, &b.name)).unwrap_or_else(|| ParticleBc::default_for(&b.kind));
        patches.push(b.map(|b| PatchRule { boundary: b.name.clone(), bc: bc(b) }));
    }
    let mut injector_patches = vec![];
    for inj in setup.injectors.iter() {
        let mut v = vec![];
        if let fluidcraft_case::particles::InjectorShape::Surface { boundary, .. } = &inj.shape {
            v = (0..patches.len()).filter(|&k| patches[k].as_ref().is_some_and(|r| r.boundary == *boundary) || mesh.patches()[k].name == *boundary).collect();
            if v.is_empty() {
                return Err(format!("injector {}: no mesh surface belongs to boundary \"{boundary}\"", inj.name));
            }
        }
        injector_patches.push(v);
    }
    Ok((CloudSetup { model: model.clone(), injectors: setup.injectors.iter().cloned().collect(), injector_patches, patches }, walls))
}

/// The erosion settings of each patch of `mesh` (None: it does not erode), bound as in
/// [`cloud_setup`]: walls that particles rebound from or stick to erode with their boundary's
/// law and material. None when the model has erosion off.
pub fn wear_patches(setup: &Setup, region: &Region, model: &ParticleModel, mesh: &PolyMesh) -> Option<(Vec<Option<WallWear>>, fluidcraft_case::erosion::Restitution, String)> {
    let e = model.erosion.as_ref()?;
    let part_surfaces: Vec<String> = setup.surfaces();
    let patches = mesh
        .patches()
        .iter()
        .map(|p| {
            let default_wall = part_surfaces.contains(&p.name).then(|| fluidcraft_case::setup::Boundary::default_wall(&p.name));
            let b = region.boundaries.iter().find(|b| b.name == p.name || b.surfaces.contains(&p.name)).or(default_wall.as_ref())?;
            let bc = b.particles.unwrap_or_else(|| ParticleBc::default_for(&b.kind));
            if !matches!(b.kind, BoundaryKind::Wall { .. }) || bc == ParticleBc::Escape || p.kind == fluidcraft_mesh::PatchKind::Empty {
                return None;
            }
            let (law, material) = e.for_boundary(&b.name)?;
            Some(WallWear { law, material: material.clone(), oka_k: e.oka_constant(), finnie_share: e.finnie_constant() })
        })
        .collect();
    Some((patches, e.restitution, e.describe()))
}

/// The gas evaporating droplets see in the fields `fields`: the temperature of the energy
/// equation (or the evaporation settings' when it is off), the vapour of the settings' passive
/// scalar (or their humidity), and the carrier's specific heat and conductivity (air's when its
/// material has none). None when the model has evaporation off.
fn gas_field(setup: &Setup, c: &Continuum, fields: Option<&dyn FieldSource>) -> Option<GasField> {
    let e = c.particles.as_ref()?.evaporation.as_ref()?;
    let mut g = GasField { pressure: e.pressure_value(), ..GasField::air(e.gas_temperature_value(), e.humidity) };
    if let Phases::Single { material } = &c.phases {
        if let Some(th) = setup.material(material).and_then(|m| m.thermal) {
            if th.specific_heat > 0.0 && th.conductivity > 0.0 {
                (g.specific_heat, g.conductivity) = (th.specific_heat, th.conductivity);
            }
        }
    }
    if let Some(f) = fields {
        if c.energy.is_some() {
            g.temperatures = f.cell_values(0, "Temperature").map(|v| v.into_owned());
        }
        if !e.vapour_scalar.is_empty() {
            g.vapour = f.cell_values(0, &e.vapour_scalar).map(|v| v.into_owned());
        }
    }
    Some(g)
}

/// The heat the droplets take from the gas (W/m³) and the vapour they give it (kg/(m³ s)) in
/// each cell, shared between the tracking, which writes them, and the energy and vapour
/// equations, which read them as sources.
#[derive(Clone, Default)]
pub struct SharedDroplets(Arc<RwLock<(Vec<f64>, Vec<f64>)>>);

/// The force the particles put on the fluid in each cell, per unit volume over the fluid's
/// density (m/s²; the reference density of a variable-density run), shared between the tracking,
/// which writes it, and the flow solver, which reads it as a momentum source.
/// It acts through the faces ([`MomentumSource::face_force`]): it jumps at the edges of a bed
/// or a spray, and taken cell by cell it would drive false velocities there.
#[derive(Clone, Default)]
pub struct SharedSource(Arc<RwLock<Vec<[f64; 3]>>>);

impl MomentumSource for SharedSource {
    fn name(&self) -> &str {
        "particles"
    }

    fn add(&self, _ctx: &SourceContext, _i: usize, _su: &mut [f64], _sp: &mut [f64]) {}

    fn face_force(&self, _ctx: &SourceContext, cells: &mut [[f64; 3]]) -> bool {
        let s = self.0.read().unwrap_or_else(|e| e.into_inner());
        for (a, f) in cells.iter_mut().zip(s.iter()) {
            (0..3).for_each(|i| a[i] += f[i]);
        }
        true
    }
}

/// A particle cloud that runs with a finite-volume run.
pub struct ParticleRun {
    cloud: Cloud,
    walls: Vec<bool>,
    fluid: Fluid,
    gravity: [f64; 3],
    transient: bool,
    /// Speed and length for the Stokes numbers.
    reference: (f64, f64),
    /// The previous time step's cell velocities (transient), for the fluid's acceleration.
    previous: Option<Vec<[f64; 3]>>,
    /// Two-way coupling: the source the solver reads.
    shared: Option<SharedSource>,
    /// Evaporating droplets with the energy equation on or a vapour scalar: their heat and
    /// vapour sources, and ρ c_p and ρ of the gas to make them kinematic.
    droplets: Option<SharedDroplets>,
    rho_cp: f64,
    /// The case and physics, for the gas the droplets see.
    gas: Option<(Setup, Continuum)>,
    /// Steady iterations since the last tracking.
    since: u32,
    latest: Option<Arc<ParticleResults>>,
    told: usize,
    /// The liquid film the droplets on film walls join, and the film cell of each boundary face
    /// of the particles' mesh (index face − internal faces; `u32::MAX`: none).
    film: Option<(fluidcraft_fv::film::FilmLink, Vec<u32>)>,
}

impl ParticleRun {
    /// The particles of `case` on `mesh` (the mesh the run solves on), or None when the case has
    /// no particle model.
    pub fn for_case(case: &Case, mesh: &PolyMesh, reference: (f64, f64)) -> Option<Result<ParticleRun, String>> {
        let (region, phys, model) = region_model(&case.setup)?;
        let build = || -> Result<ParticleRun, String> {
            let fluid = fluid(&case.setup, phys)?;
            let (setup, walls) = cloud_setup(&case.setup, region, model, mesh)?;
            let two_way = setup.model.coupling == fluidcraft_case::particles::Coupling::TwoWay;
            let mut cloud = Cloud::new(Arc::new(mesh.clone()), setup);
            // a 2D mesh: the parcels move in its plane
            cloud.tracker.plane_normal = plane_normal(mesh);
            if let Some((w, r, m)) = wear_patches(&case.setup, region, model, mesh) {
                cloud.set_wear(w, r, m);
            }
            if model.dem.is_some() {
                cloud.set_dem_mirrors(&mirrors(&case.setup, region, mesh));
            }
            let evaporation = model.evaporation.as_ref().filter(|_| case.setup.injectors.iter().any(|i| i.liquid.is_some()));
            let exchange = evaporation.is_some_and(|e| phys.energy.is_some() || !e.vapour_scalar.is_empty());
            let rho_cp = match &phys.phases {
                Phases::Single { material } => case.setup.material(material).and_then(|m| m.thermal.map(|t| m.density * t.specific_heat)).unwrap_or(0.0),
                _ => 0.0,
            };
            Ok(ParticleRun {
                cloud,
                walls,
                fluid,
                gravity: phys.gravity.unwrap_or_default(),
                transient: phys.time == Time::Transient,
                reference,
                previous: None,
                shared: two_way.then(SharedSource::default),
                droplets: exchange.then(SharedDroplets::default),
                rho_cp,
                gas: evaporation.map(|_| (case.setup.clone(), phys.clone())),
                since: 0,
                latest: None,
                told: 0,
                film: None,
            })
        };
        Some(build())
    }

    /// The momentum source to give the flow solver (two-way coupling only).
    pub fn source(&self) -> Option<SharedSource> {
        self.shared.clone()
    }

    /// Give the droplets' heat to the energy equation and their vapour to the vapour scalar of
    /// the solver's transported `scalars`, on the cells whose centres are `centres` (the mesh
    /// the particles move on). The sources are found by cell centre, so a solver mesh that is
    /// not the particles' gets none (noted).
    pub fn attach_scalars(&self, scalars: &mut [fluidcraft_fv::scalar::Transported], centres: &[[f64; 3]], notes: &mut Vec<String>) {
        let Some(shared) = self.droplets.clone() else { return };
        let mine = self.cloud.tracker.mesh().cell_centres();
        if mine.len() != centres.len() {
            notes.push("particles: the droplets' heat and vapour do not reach the flow, as it runs on another mesh than the particles".into());
            return;
        }
        let key = |x: &[f64; 3]| x.map(f64::to_bits);
        let index: Arc<std::collections::HashMap<[u64; 3], usize>> = Arc::new(mine.iter().enumerate().map(|(i, c)| (key(c), i)).collect());
        let vapour = self.gas.as_ref().and_then(|(_, c)| c.particles.as_ref()?.evaporation.as_ref()).map(|e| e.vapour_scalar.clone()).unwrap_or_default();
        let (rho, rho_cp) = (self.fluid.density, self.rho_cp);
        for s in scalars.iter_mut() {
            let temperature = s.spec.kind == fluidcraft_fv::scalar::ScalarKind::Temperature;
            if !(temperature && rho_cp > 0.0) && (vapour.is_empty() || s.spec.name != vapour) {
                continue;
            }
            let (shared, index) = (shared.clone(), index.clone());
            let old = s.spec.source.take();
            s.spec.source = Some(Arc::new(move |x: [f64; 3]| {
                let mine = index.get(&key(&x)).map_or(0.0, |&c| {
                    let d = shared.0.read().unwrap_or_else(|e| e.into_inner());
                    // heat taken from the gas cools it (K/s); vapour adds to its mass fraction (1/s)
                    if temperature {
                        -d.0.get(c).copied().unwrap_or(0.0) / rho_cp
                    } else {
                        d.1.get(c).copied().unwrap_or(0.0) / rho
                    }
                });
                old.as_ref().map_or(0.0, |f| f(x)) + mine
            }));
        }
    }

    /// Hand the droplets that reach film walls to `film`, the flow solver's liquid film. Its
    /// faces are found by their centres, so a film on another mesh than the particles' gets
    /// none of them (noted).
    pub fn set_film(&mut self, film: fluidcraft_fv::film::FilmLink, notes: &mut Vec<String>) {
        let mesh = self.cloud.tracker.mesh();
        let (ni, fc) = (mesh.n_internal_faces(), mesh.face_centres());
        let key = |x: &[f64; 3]| x.map(f64::to_bits);
        let (index, n): (std::collections::HashMap<[u64; 3], u32>, usize) = {
            let f = film.lock();
            (f.mesh.centre.iter().enumerate().map(|(c, x)| (key(x), c as u32)).collect(), f.n_cells())
        };
        let cells: Vec<u32> = (ni..mesh.n_faces()).map(|f| index.get(&key(&fc[f])).copied().unwrap_or(u32::MAX)).collect();
        let found = cells.iter().filter(|c| **c != u32::MAX).count();
        if found < n {
            notes.push(format!("particles: {} of the liquid film's {n} wall faces are not in the particles' mesh: droplets do not join the film there", n - found));
        }
        self.film = Some((film, cells));
    }

    /// With the impingement regimes: tell the cloud which film faces are wet now.
    fn mark_wet(&mut self) {
        let Some((film, cells)) = &self.film else { return };
        if self.cloud.setup().model.impingement.is_none() {
            return;
        }
        let h = film.lock().thickness();
        let wet = cells.iter().map(|&c| h.get(c as usize).is_some_and(|h| *h >= fluidcraft_case::film::WET_THICKNESS)).collect();
        self.cloud.set_wet(wet);
    }

    /// The droplets that joined film walls in the last tracking: into the film now (transient)
    /// or as its steady rates.
    fn feed_film(&mut self) {
        let Some((film, cells)) = &self.film else { return };
        let ni = self.cloud.tracker.mesh().n_internal_faces();
        let cell = |face: u32| (face as usize).checked_sub(ni).and_then(|b| cells.get(b)).copied().filter(|c| *c != u32::MAX).map(|c| c as usize);
        let mut f = film.lock();
        if self.transient {
            for h in &self.cloud.film_hits {
                if let Some(c) = cell(h.face) {
                    f.deposit(c, h.mass, h.momentum, h.temperature);
                }
            }
        } else {
            let hits: Vec<(usize, f64, [f64; 3], f64)> = self.cloud.film_hits.iter().filter_map(|h| Some((cell(h.face)?, h.mass, h.momentum, h.temperature))).collect();
            f.set_rates(&hits);
        }
    }

    /// The latest results (None until the parcels were first tracked).
    pub fn latest(&self) -> Option<Arc<ParticleResults>> {
        self.latest.clone()
    }

    fn flow(&self, fields: &dyn FieldSource, dt: Option<f64>) -> Result<CarrierFlow, String> {
        let mut flow = CarrierFlow::from_source(fields, 0, &self.walls, self.fluid, self.gravity)?;
        if let Some(g) = self.gas.as_ref().and_then(|(s, c)| gas_field(s, c, Some(fields))) {
            flow = flow.with_gas(g);
        }
        Ok(match (dt, &self.previous) {
            (Some(dt), Some(old)) => flow.with_previous(old, dt),
            _ => flow,
        })
    }

    /// Hand the cloud's force on the fluid to the solver: all of it (transient) or relaxed by
    /// half towards the new one (steady).
    fn pass_source(&self, relax: f64) {
        if let Some(d) = &self.droplets {
            let mut s = d.0.write().unwrap_or_else(|e| e.into_inner());
            let n = self.cloud.heat.len();
            if s.0.len() != n || s.1.len() != n {
                *s = (vec![0.0; n], vec![0.0; n]);
            }
            for (a, f) in s.0.iter_mut().zip(&self.cloud.heat) {
                *a += relax * (f - *a);
            }
            for (a, f) in s.1.iter_mut().zip(&self.cloud.vapour) {
                *a += relax * (f - *a);
            }
        }
        let Some(shared) = &self.shared else { return };
        let mut s = shared.0.write().unwrap_or_else(|e| e.into_inner());
        if s.len() != self.cloud.source.len() {
            *s = vec![[0.0; 3]; self.cloud.source.len()];
        }
        for (a, f) in s.iter_mut().zip(&self.cloud.source) {
            for k in 0..3 {
                a[k] += relax * (f[k] / self.fluid.density - a[k]);
            }
        }
    }

    /// After a step of the flow: a transient run releases and moves the parcels by the step
    /// `dt` that ended at `time`; a steady two-way coupled run tracks them again every few
    /// iterations. Returns whether the results changed.
    pub fn after_step(&mut self, fields: &dyn FieldSource, dt: f64, time: f64) -> Result<bool, String> {
        if self.transient {
            let flow = self.flow(fields, Some(dt))?;
            self.cloud.release(&flow, time - dt, Some(dt));
            self.mark_wet();
            self.cloud.advance(&flow, dt);
            self.feed_film();
            self.previous = Some(flow.velocity.clone());
            self.pass_source(1.0);
            self.latest = Some(Arc::new(self.cloud.results(time, Some(&flow), self.reference)));
            return Ok(true);
        }
        if self.shared.is_none() && self.droplets.is_none() {
            return Ok(false);
        }
        self.since += 1;
        if self.since < self.cloud.setup().model.coupling_interval() {
            return Ok(false);
        }
        self.since = 0;
        let flow = self.flow(fields, None)?;
        self.mark_wet();
        self.cloud.track_steady(&flow);
        self.feed_film();
        self.pass_source(0.5);
        self.latest = Some(Arc::new(self.cloud.results(time, Some(&flow), self.reference)));
        Ok(true)
    }

    /// At the end of the run: a steady run tracks the parcels through the final flow.
    pub fn finish(&mut self, fields: &dyn FieldSource, time: f64) -> Result<Arc<ParticleResults>, String> {
        if !self.transient || self.latest.is_none() {
            let flow = self.flow(fields, None)?;
            if !self.transient {
                self.mark_wet();
                self.cloud.track_steady(&flow);
                self.feed_film();
            }
            self.latest = Some(Arc::new(self.cloud.results(time, Some(&flow), self.reference)));
        }
        Ok(self.latest.clone().expect("set above"))
    }

    /// The particles' part of a restart file: those that a run in time has in the flow, and the force, the heat and
    /// the vapour that the flow gets from them until they are tracked again.
    pub fn save(&self, w: &mut Writer) {
        w.scope("particles", |w| {
            if self.transient {
                self.cloud.save(w);
            }
            if let Some(u) = &self.previous {
                w.f64s("previous_velocity", u.as_flattened());
            }
            if let Some(s) = &self.shared {
                w.f64s("force", s.0.read().unwrap_or_else(|e| e.into_inner()).as_flattened());
            }
            if let Some(d) = &self.droplets {
                let d = d.0.read().unwrap_or_else(|e| e.into_inner());
                w.f64s("heat", &d.0);
                w.f64s("vapour", &d.1);
            }
            w.u64("since", self.since.into());
        });
    }

    /// Go on from what [`ParticleRun::save`] wrote. Returns what the run's notes should say when the file has no
    /// particles, or some that have no place in this case.
    pub fn load(&mut self, r: &mut Reader) -> Result<Option<String>, CheckpointError> {
        let n = self.cloud.tracker.mesh().n_cells();
        r.scope("particles", |r| {
            let note = if self.transient { self.cloud.load(r)? } else { None };
            // (nothing yet, or a value for every cell)
            let read = |r: &Reader, name: &str, each: usize| match r.has(name).then(|| r.f64s(name)).transpose()? {
                Some(v) if v.len() == each * n => Ok(Some(v)),
                Some(v) if !v.is_empty() => Err(CheckpointError::Mismatch("its particles are in another mesh".into())),
                _ => Ok(None),
            };
            self.previous = read(r, "previous_velocity", 3)?.map(|v| v.as_chunks::<3>().0.to_vec());
            if let (Some(s), Some(v)) = (&self.shared, read(r, "force", 3)?) {
                *s.0.write().unwrap_or_else(|e| e.into_inner()) = v.as_chunks::<3>().0.to_vec();
            }
            if let (Some(d), Some(heat), Some(vapour)) = (&self.droplets, read(r, "heat", 1)?, read(r, "vapour", 1)?) {
                *d.0.write().unwrap_or_else(|e| e.into_inner()) = (heat, vapour);
            }
            if r.has("since") {
                self.since = r.u64("since")? as u32;
            }
            Ok(note)
        })
    }

    /// The DEM's history so far as CSV (None without the DEM).
    pub fn dem_csv(&self) -> Option<String> {
        self.cloud.dem.as_ref().map(|d| d.csv())
    }

    /// Notes not told yet (injectors that released nothing, tracking fallbacks).
    pub fn new_notes(&mut self) -> Vec<String> {
        let v = self.cloud.notes.get(self.told..).unwrap_or_default().iter().map(|n| format!("particles: {n}")).collect();
        self.told = self.cloud.notes.len();
        v
    }
}

/// The patches of `mesh` that are symmetry planes the particles bounce off: mirrors for the
/// DEM's spheres.
fn mirrors(setup: &Setup, region: &Region, mesh: &PolyMesh) -> Vec<bool> {
    let part_surfaces: Vec<String> = setup.surfaces().into_iter().filter(|s| !s.starts_with("domain/")).collect();
    mesh.patches()
        .iter()
        .map(|p| {
            let default_wall = part_surfaces.contains(&p.name).then(|| fluidcraft_case::setup::Boundary::default_wall(&p.name));
            let b = region.boundaries.iter().find(|b| b.name == p.name || b.surfaces.contains(&p.name)).or(default_wall.as_ref());
            b.is_some_and(|b| matches!(b.kind, BoundaryKind::Symmetry) && matches!(b.particles.unwrap_or_else(|| ParticleBc::default_for(&b.kind)), ParticleBc::Rebound { .. }))
        })
        .collect()
}

/// The normal of a 2D mesh's plane (front and back patches empty), None for a 3D mesh.
fn plane_normal(mesh: &PolyMesh) -> Option<[f64; 3]> {
    let p = mesh.patches().iter().find(|p| p.kind == fluidcraft_mesh::PatchKind::Empty)?;
    let f = p.faces().next()?;
    let a = mesh.face_areas()[f];
    let n = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    (n > 0.0).then(|| a.map(|v| v / n))
}

/// The one-line outcome of a tracking for the run's notes.
pub fn note(r: &ParticleResults) -> String {
    let mut s = format!("particles: {}", r.fates.summary());
    if r.fates.lost > 0 {
        s.push_str(&format!("; {} lost by the tracking", r.fates.lost));
    }
    if let Some(e) = &r.erosion {
        s.push_str(&format!("; {}", e.summary()));
    }
    if let Some(d) = &r.droplets {
        s.push_str(&format!("; {}", d.summary()));
    }
    if let Some(d) = &r.dem {
        s.push_str(&format!("; {}", d.summary()));
    }
    if let Some(i) = &r.fates.impacts {
        s.push_str(&format!("; {}", i.summary()));
    }
    s
}

/// Write `r` as `file` (JSON).
pub fn save(file: &Path, r: &ParticleResults) -> Result<(), String> {
    let text = serde_json::to_vec(r).map_err(|e| e.to_string())?;
    std::fs::write(file, text).map_err(|e| format!("writing {}: {e}", file.display()))
}

/// Read particle results written by [`save`].
pub fn read(file: &Path) -> Result<ParticleResults, String> {
    let text = std::fs::read(file).map_err(|e| format!("reading {}: {e}", file.display()))?;
    serde_json::from_slice(&text).map_err(|e| format!("{}: {e}", file.display()))
}

/// The particle file kept beside post file `post` (`post/12.fcpf` → `post/12.particles.json`).
pub fn beside(post: &Path) -> std::path::PathBuf {
    post.with_extension("particles.json")
}

/// Zone 0 of a saved or live snapshot, read as a solver's fields.
pub(crate) struct SetSource<'a>(pub(crate) &'a FieldSet);

impl FieldSource for SetSource<'_> {
    fn zones(&self) -> Vec<ZoneInfo> {
        self.0.zones.iter().map(|z| ZoneInfo { name: z.name.clone(), cells: z.mask.len() }).collect()
    }
    fn names(&self, zone: usize) -> Vec<FieldInfo> {
        self.0.zones.get(zone).map_or(vec![], |z| z.fields.iter().map(|f| FieldInfo { name: f.name.clone(), unit: f.unit.clone(), components: f.kind.components() }).collect())
    }
    fn cell_values(&self, zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        self.0.zones.get(zone)?.field(name).map(|f| Cow::Borrowed(f.values.as_slice()))
    }
    fn cell_mask(&self, zone: usize) -> Cow<'_, [CellType]> {
        self.0.zones.get(zone).map_or(Cow::Owned(vec![]), |z| Cow::Borrowed(z.mask.as_slice()))
    }
    fn mesh_view(&self, zone: usize) -> MeshView<'_> {
        let z = &self.0.zones[zone];
        match &z.mesh {
            ZoneMesh::Poly(m) => MeshView::Poly { mesh: m, transform: z.transform },
            ZoneMesh::Lattice { dims, origin, spacing } => MeshView::Lattice { dims: *dims, origin: *origin, spacing: *spacing, transform: z.transform },
        }
    }
}

/// Track the particles of `case` through the flow of `set` as a steady flow (one-way: the flow
/// stays as it is), with `reference` (speed, length) for the Stokes numbers. Also returns the
/// tracking's notes.
pub fn track_set(case: &Case, set: &FieldSet, reference: (f64, f64)) -> Result<(ParticleResults, Vec<String>), String> {
    let Some(zone) = set.zones.first() else { return Err("the solution has no zones".into()) };
    let ZoneMesh::Poly(mesh) = &zone.mesh else {
        return Err("particles are tracked through finite-volume (polyhedral) solutions only".into());
    };
    let Some((region, phys, model)) = region_model(&case.setup) else {
        return Err("no physics has the particle model on: switch it on with particles.set first".into());
    };
    if case.setup.injectors.is_empty() {
        return Err("there is no injector: add one with injector.add first".into());
    }
    let fluid = fluid(&case.setup, phys)?;
    let (setup, walls) = cloud_setup(&case.setup, region, model, mesh)?;
    let mut flow = CarrierFlow::from_source(&SetSource(set), 0, &walls, fluid, phys.gravity.unwrap_or_default())?;
    if let Some(g) = gas_field(&case.setup, phys, Some(&SetSource(set))) {
        flow = flow.with_gas(g);
    }
    let mut cloud = Cloud::new(mesh.clone(), setup);
    cloud.tracker.plane_normal = plane_normal(mesh);
    if let Some((w, r, m)) = wear_patches(&case.setup, region, model, mesh) {
        cloud.set_wear(w, r, m);
    }
    cloud.track_steady(&flow);
    let mut r = cloud.results(set.time, Some(&flow), reference);
    if phys.time == Time::Transient {
        r.method.push_str("; tracked afterwards through one saved moment of a transient flow, as if it were steady");
    }
    Ok((r, cloud.notes.clone()))
}

// ---------------------------------------------------------------- advice

/// What the advisor needs about the particles of physics `c`: per injector the parcels, the
/// Stokes relaxation time and the largest particle Reynolds number to expect, and the particles'
/// volume fraction estimated as their volume flow over the carrier's (`speed` times the
/// domain's `cross_section`). None when the physics has no particle model.
pub fn advice_facts(setup: &Setup, c: &Continuum, speed: f64, cross_section: Option<f64>) -> Option<fluidcraft_advisor::ParticleFacts> {
    use fluidcraft_case::particles::InjectorShape;
    let model = c.particles.clone()?;
    let fluid = fluid(setup, c).ok()?;
    let g = c.gravity.map_or(0.0, |g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt());
    let injectors = setup
        .injectors
        .iter()
        .map(|i| {
            let d = i.diameter.mean();
            let settling = fluidcraft_particles::physics::terminal_speed(fluidcraft_case::particles::DragLaw::SchillerNaumann, &fluid, i.density, d, g).abs();
            let start = match &i.shape {
                InjectorShape::Point { velocity, .. } => (velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2]).sqrt(),
                InjectorShape::Cone { speed, .. } => *speed,
                InjectorShape::Surface { speed: s, .. } => s.unwrap_or(speed),
                InjectorShape::Fill { .. } => 0.0,
            };
            let slip = settling.max((start - speed).abs());
            fluidcraft_advisor::InjectorFacts {
                name: i.name.clone(),
                parcels: i.parcels,
                relaxation_time: fluidcraft_particles::physics::relaxation_time(i.density, d, fluid.viscosity, 1.0),
                reynolds: fluidcraft_particles::physics::reynolds(&fluid, d, slip),
            }
        })
        .collect();
    let volume_flow: f64 = setup.injectors.iter().filter(|i| i.density > 0.0).map(|i| i.mass_flow / i.density).sum();
    let carrier = cross_section.map(|a| a * speed).filter(|q| *q > 0.0);
    Some(fluidcraft_advisor::ParticleFacts {
        physics: c.name.clone(),
        model,
        turbulent: c.turbulence.is_rans(),
        injectors,
        volume_fraction: carrier.map(|q| volume_flow / q),
        time_step: (c.time == Time::Transient && c.time_step.value > 0.0).then_some(c.time_step.value),
    })
}

/// What the advisor needs about the erosion and droplets of physics `c` (None when its particle
/// model has neither): the largest particle, and per droplet injector the Weber number at the
/// slip between its injection speed and the flow's `speed`, its breakup time (Pilch and Erdman
/// 1987) and its heating time ρ_l c_l d² / (6 k_g Nu) with the Ranz–Marshall Nusselt number.
pub fn spray_facts(setup: &Setup, c: &Continuum, speed: f64, cross_section: Option<f64>) -> Option<fluidcraft_advisor::SprayFacts> {
    use fluidcraft_case::particles::InjectorShape;
    let model = c.particles.clone()?;
    if model.erosion.is_none() && model.breakup.is_none() && model.evaporation.is_none() {
        return None;
    }
    let fluid = fluid(setup, c).ok()?;
    let injectors: Vec<fluidcraft_case::particles::Injector> = setup.injectors.iter().cloned().collect();
    let largest = injectors.iter().map(|i| i.diameter.range().1).fold(0.0, f64::max);
    let volume_flow: f64 = injectors.iter().filter(|i| i.density > 0.0).map(|i| i.mass_flow / i.density).sum();
    let thermal = match &c.phases {
        Phases::Single { material } => setup.material(material).and_then(|m| m.thermal),
        _ => None,
    };
    let (cp, k) = thermal.filter(|t| t.specific_heat > 0.0 && t.conductivity > 0.0).map_or((1007.0, 0.0263), |t| (t.specific_heat, t.conductivity));
    let droplets = injectors
        .iter()
        .filter_map(|i| {
            let l = i.liquid.as_ref()?;
            let d = i.diameter.range().1;
            let start = match &i.shape {
                InjectorShape::Point { velocity, .. } => (velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2]).sqrt(),
                InjectorShape::Cone { speed, .. } => *speed,
                InjectorShape::Surface { speed: s, .. } => s.unwrap_or(speed),
                InjectorShape::Fill { .. } => 0.0,
            };
            let slip = (start - speed).abs();
            let weber = fluid.density * slip * slip * d / l.surface_tension;
            let breakup_time = fluidcraft_advisor::breakup_time_scale(weber).map_or(f64::INFINITY, |t| t * d / slip.max(1e-12) * (i.density / fluid.density).sqrt());
            let re = fluid.density * slip * d / fluid.viscosity;
            let nu = 2.0 + 0.6 * re.sqrt() * (fluid.viscosity * cp / k).cbrt();
            let heating_time = i.density * l.specific_heat * d * d / (6.0 * k * nu);
            // its lifetime by the d² law, from the vapour at its injection temperature (a cold
            // droplet warms and evaporates faster: an upper estimate)
            let evaporation_time = model.evaporation.as_ref().map_or(0.0, |e| {
                use fluidcraft_case::droplets::{vapour_mass_fraction, AIR_MOLAR_MASS};
                let t_gas = c.energy.as_ref().map_or(e.gas_temperature_value(), |en| en.initial_temperature);
                let p = e.pressure_value();
                let ys = vapour_mass_fraction(l.vapour_pressure.at(l.temperature), p, l.molar_mass, AIR_MOLAR_MASS).min(0.999);
                let y_gas = vapour_mass_fraction(e.humidity * l.vapour_pressure.at(t_gas), p, l.molar_mass, AIR_MOLAR_MASS);
                let bm = (ys - y_gas) / (1.0 - ys);
                let dv = l.diffusivity_at(l.temperature + (t_gas - l.temperature) / 3.0, p);
                let sh = 2.0 + 0.6 * re.sqrt() * (fluid.viscosity / (fluid.density * dv)).cbrt();
                if bm > 0.0 && dv > 0.0 {
                    i.density * d * d / (4.0 * fluid.density * dv * sh * (1.0 + bm).ln())
                } else {
                    0.0
                }
            });
            Some(fluidcraft_advisor::DropletFacts { injector: i.name.clone(), weber, breakup_time, heating_time, evaporation_time })
        })
        .collect();
    Some(fluidcraft_advisor::SprayFacts {
        physics: c.name.clone(),
        model,
        turbulent: c.turbulence.is_rans(),
        injectors,
        largest_diameter: largest,
        volume_fraction: cross_section.map(|a| a * speed).filter(|q| *q > 0.0).map(|q| volume_flow / q),
        time_step: (c.time == Time::Transient && c.time_step.value > 0.0).then_some(c.time_step.value),
        energy: c.energy.is_some(),
        erosion_run: None,
        droplets,
    })
}

/// The erosion map of the latest run in output folder `out`, for the advisor.
pub fn erosion_run_facts(out: &Path) -> Option<fluidcraft_advisor::ErosionRunFacts> {
    let n = fluidcraft_case::results::list(out).last()?.0;
    let dir = crate::fields::run_folder(out, n).ok()?;
    let e = read(&dir.join(FILE)).ok()?.erosion?;
    let (fewest_impacts, sparse_share) = e.sparse_faces(fluidcraft_advisor::IMPACTS_PER_FACE);
    Some(fluidcraft_advisor::ErosionRunFacts { fewest_impacts, sparse_share, min_wall_cell: e.min_wall_cell })
}

/// What the advisor needs about the DEM of physics `c` (None without it): the Rayleigh time of
/// its smallest, softest particles, the DEM step that follows, the flow's time step, the
/// injectors that fill boxes, whose particles roll freely, or that have their own material.
pub fn dem_facts(setup: &Setup, c: &Continuum) -> Option<fluidcraft_advisor::DemFacts> {
    use fluidcraft_case::particles::InjectorShape;
    let model = c.particles.clone()?;
    let dem = model.dem.as_ref()?;
    let material = |i: &fluidcraft_case::particles::Injector| i.material.clone().unwrap_or_else(|| dem.particles.clone());
    let rayleigh = setup
        .injectors
        .iter()
        .map(|i| {
            let m = material(i);
            fluidcraft_case::dem::rayleigh_time(0.5 * i.diameter.range().0, i.density, m.shear_modulus(), m.poisson)
        })
        .filter(|t| t.is_finite() && *t > 0.0)
        .fold(f64::INFINITY, f64::min);
    let rayleigh = if rayleigh.is_finite() { rayleigh } else { 0.0 };
    let names = |keep: &dyn Fn(&fluidcraft_case::particles::Injector) -> bool| setup.injectors.iter().filter(|i| keep(i)).map(|i| i.name.clone()).collect::<Vec<_>>();
    Some(fluidcraft_advisor::DemFacts {
        physics: c.name.clone(),
        time_step: (c.time == Time::Transient && c.time_step.value > 0.0).then_some(c.time_step.value),
        rayleigh_time: rayleigh,
        dem_step: if dem.time_step > 0.0 { dem.time_step } else { dem.rayleigh_share() * rayleigh },
        rolling_free: names(&|i| material(i).rolling <= 0.0),
        own_materials: names(&|i| i.material.is_some()),
        fills: names(&|i| matches!(i.shape, InjectorShape::Fill { .. })),
        run: None,
        model: model.clone(),
    })
}

/// What the DEM of the latest run in `out` gave: the largest overlap, the spheres that reached
/// a wall, and the cells against the particle size.
pub fn dem_run_facts(out: &Path) -> Option<fluidcraft_advisor::DemRunFacts> {
    let n = fluidcraft_case::results::list(out).last()?.0;
    let dir = crate::fields::run_folder(out, n).ok()?;
    let d = read(&dir.join(FILE)).ok()?.dem?;
    Some(fluidcraft_advisor::DemRunFacts { max_overlap: d.max_overlap, wall_passes: d.wall_passes, cell_diameters: d.cell_diameters })
}

// ---------------------------------------------------------------- commands

fn err(code: &'static str, m: impl Into<String>) -> ApiError {
    ApiError { code, message: m.into() }
}

/// What a tracking gave, for a command's answer: the fates per boundary as shares of the
/// injected mass, the injectors' relaxation times and Stokes numbers, and up to `tracks` tracks
/// (thinned to 50 points each).
fn answer(r: &ParticleResults, tracks: usize) -> Value {
    let (escaped, stuck) = r.fates.shares();
    let total = r.fates.injected.mass.max(1e-300);
    let boundaries: Vec<Value> = r
        .fates
        .boundaries
        .iter()
        .map(|b| {
            json!({
                "boundary": b.boundary,
                "escaped_share": b.escaped.mass / total,
                "stuck_share": b.stuck.mass / total,
                "escaped_parcels": b.escaped.parcels,
                "stuck_parcels": b.stuck.parcels,
                "rebounds": b.rebounds,
                "mean_residence_time_s": if b.escaped.parcels + b.stuck.parcels > 0 {
                    (b.escaped.mean_time * b.escaped.parcels as f64 + b.stuck.mean_time * b.stuck.parcels as f64) / (b.escaped.parcels + b.stuck.parcels) as f64
                } else { 0.0 },
            })
        })
        .collect();
    let mut v = json!({
        "summary": note(r),
        "time_s": r.time,
        "method": r.method,
        "injected_parcels": r.fates.injected.parcels,
        "escaped_share": escaped,
        "stuck_share": stuck,
        "still_in_flow_share": r.fates.in_flow.mass / total,
        "lost_parcels": r.fates.lost,
        "boundaries": boundaries,
        "injectors": r.summaries,
        "mean_volume_fraction": r.volume_fraction,
        "tracks_kept": r.tracks.len(),
        "parcels_in_flight": r.parcels.len(),
    });
    if let Some(e) = &r.erosion {
        let walls: Vec<Value> = e
            .boundaries
            .iter()
            .map(|b| {
                json!({
                    "boundary": b.boundary,
                    "law": b.law,
                    "material": b.material,
                    "impacts": b.impacts,
                    "faces_hit": b.faces.len(),
                    "fewest_impacts_on_a_hit_face": b.faces.iter().map(|f| f.impacts).min(),
                    "mass_loss_kg_s": b.mass_rate,
                    "max_erosion_rate_kg_m2_s": b.max_rate,
                    "max_thinning_mm_per_year": b.max_thinning,
                    "mean_impact_speed_m_s": b.mean_speed,
                    "mean_impact_angle_deg": b.mean_angle,
                })
            })
            .collect();
        v["erosion"] = json!({"summary": e.summary(), "method": e.method, "boundaries": walls, "smallest_wall_cell_m": e.min_wall_cell});
    }
    if let Some(d) = &r.droplets {
        v["droplets"] = json!({
            "summary": d.summary(),
            "method": d.method,
            "breakups": d.breakups,
            "child_parcels": d.children,
            "evaporated": d.evaporated,
            "evaporated_share": r.fates.evaporated.mass / total,
            "evaporated_parcels": r.fates.evaporated.parcels,
            "injected_d32_m": d.injected_d32,
            "final_d32_m": d.final_d32,
        });
    }
    if let Some(d) = &r.dem {
        let walls: Vec<Value> = d.walls.iter().map(|w| json!({"boundary": w.boundary, "force_n": w.force, "contacts": w.contacts})).collect();
        v["dem"] = json!({
            "summary": d.summary(),
            "method": d.method,
            "particles": d.particles,
            "contacts": d.contacts,
            "wall_contacts": d.wall_contacts,
            "coordination_number": d.coordination,
            "kinetic_energy_j": d.kinetic_energy,
            "rotational_energy_j": d.rotational_energy,
            "dem_time_step_s": d.time_step,
            "rayleigh_time_s": d.rayleigh_time,
            "dem_steps_per_time_step": d.substeps,
            "max_overlap_share_of_radius": d.max_overlap,
            "wall_passes": d.wall_passes,
            "waiting_at_injectors": d.waiting,
            "walls": walls,
            "history": DEM_FILE,
        });
    }
    if tracks > 0 {
        let thin = |t: &fluidcraft_case::particles::Track| -> Value {
            let n = t.points.len();
            let idx: Vec<usize> = if n <= 50 { (0..n).collect() } else { (0..50).map(|i| i * (n - 1) / 49).collect() };
            json!({
                "injector": r.injectors.get(t.injector as usize),
                "diameter_m": t.diameter,
                "fate": t.fate,
                "points": idx.iter().map(|&i| t.points[i]).collect::<Vec<_>>(),
                "time_s": idx.iter().map(|&i| t.time[i]).collect::<Vec<_>>(),
                "speed_m_s": idx.iter().map(|&i| t.speed[i]).collect::<Vec<_>>(),
            })
        };
        v["tracks"] = r.tracks.iter().take(tracks).map(thin).collect();
    }
    v
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Track {
    /// Run number (results.list) whose saved fields to track through; default the current run,
    /// or the latest saved run when nothing runs.
    pub run: Option<u32>,
    /// With run: the saved time step (default its latest saved fields).
    pub step: Option<u64>,
    /// Include up to this many tracks (thinned to 50 points each) in the answer; default none.
    #[serde(default)]
    pub tracks: usize,
}

/// `particles.track`: track the case's injectors through a solution now, as a steady flow.
pub fn track(s: &mut Session, p: Track) -> Result<Output, ApiError> {
    let out = s.output_dir();
    let saved = match p.run {
        Some(n) => Some(n),
        None if p.step.is_some() => return Err(err("bad_params", "step needs run: the number of the run whose saved fields to track through (results.list)")),
        None if s.run.is_some() => None,
        None => Some(fluidcraft_case::results::list(&out).last().map(|r| r.0).ok_or_else(|| err("state", "nothing to track through: run the case first"))?),
    };
    let set = match saved {
        Some(n) => s.load_fields(n, p.step).map_err(|e| err("state", e))?,
        None => s.fields().map_err(|e| err("state", e))?,
    };
    let ctx = crate::fv::context(&s.case, s.part_box());
    let (r, notes) = track_set(&s.case, &set, (ctx.speed, ctx.length)).map_err(|e| err("state", e))?;
    let mut v = answer(&r, p.tracks);
    v["notes"] = json!(notes);
    // kept with the saved run, so its scenes draw the tracks and particles.fates finds them
    if let Some(n) = saved {
        let dir = crate::fields::run_folder(&out, n).map_err(|e| err("bad_params", e))?;
        let m = fluidcraft_case::results::read_manifest(&dir).map_err(|e| err("io", e.to_string()))?;
        save(&dir.join(FILE), &r).map_err(|e| err("io", e))?;
        if let Some(h) = m.post_file(p.step) {
            save(&beside(&dir.join(&h.file)), &r).map_err(|e| err("io", e))?;
        }
        v["run"] = json!(n);
        v["saved"] = json!(dir.join(FILE));
    }
    Ok(v.into())
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Fates {
    /// Run number (results.list); default the latest.
    pub run: Option<u32>,
    /// Include up to this many tracks (thinned to 50 points each); default none.
    #[serde(default)]
    pub tracks: usize,
}

/// `particles.fates`: where the particles of a run ended up.
pub fn fates(s: &mut Session, p: Fates) -> Result<Output, ApiError> {
    let out = s.output_dir();
    let n = match p.run {
        Some(n) => n,
        None => fluidcraft_case::results::list(&out).last().map(|r| r.0).ok_or_else(|| err("state", format!("no runs in {} yet", out.display())))?,
    };
    let dir = crate::fields::run_folder(&out, n).map_err(|e| err("bad_params", e))?;
    let file = dir.join(FILE);
    if !file.is_file() {
        return Err(err(
            "state",
            format!("run {n} has no particle results: give the physics the particle model and an injector and run again, or track through its fields with particles.track"),
        ));
    }
    let r = read(&file).map_err(|e| err("io", e))?;
    let mut v = answer(&r, p.tracks);
    v["run"] = json!(n);
    Ok(v.into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::particles::{Injector, InjectorShape};
    use fluidcraft_mesh::block::BlockMesh;

    /// A channel case with an inlet at xmin, an outlet at xmax and walls elsewhere, with
    /// particles on and one injector.
    fn case() -> (Case, PolyMesh) {
        let mut case = Case::default();
        let s = &mut case.setup;
        let r = s.regions.get(0).map(|r| r.physics.clone()).unwrap();
        let p = s.physics.0.iter_mut().find(|c| c.name == r).unwrap();
        p.particles = Some(ParticleModel { dispersion: false, ..Default::default() });
        p.gravity = None;
        p.time = Time::Steady;
        s.injectors.0.push(Injector {
            shape: InjectorShape::Point { position: [0.05, 0.25, 0.25], velocity: [1.0, 0.0, 0.0] },
            parcels: 20,
            ..Injector::point("Dust", [0.0; 3], 10e-6, 2000.0)
        });
        let mut b = BlockMesh::new([6, 3, 3], [0.0; 3], [1.0, 0.5, 0.5]);
        for (k, name) in fluidcraft_case::setup::DOMAIN_SURFACES.iter().enumerate() {
            b = b.side(k, name, if k < 2 { fluidcraft_mesh::PatchKind::Patch } else { fluidcraft_mesh::PatchKind::Wall });
        }
        (case, b.build().unwrap())
    }

    #[test]
    fn boundaries_bind_and_defaults_apply() {
        let (case, mesh) = case();
        let (region, _, model) = region_model(&case.setup).unwrap();
        let (setup, walls) = cloud_setup(&case.setup, region, model, &mesh).unwrap();
        assert_eq!(setup.patches.len(), mesh.patches().len());
        assert_eq!(walls.len(), mesh.patches().len());
        // every patch is bound; the tunnel's slip sides rebound, inlet and outlet let particles out
        for (p, r) in mesh.patches().iter().zip(&setup.patches) {
            let r = r.as_ref().unwrap_or_else(|| panic!("{} unbound", p.name));
            let b = region.boundaries.iter().find(|b| b.name == r.boundary).unwrap();
            assert_eq!(r.bc, ParticleBc::default_for(&b.kind), "{}", p.name);
            let want = if p.name == "domain/x-" || p.name == "domain/x+" { ParticleBc::Escape } else { ParticleBc::ELASTIC };
            assert_eq!(r.bc, want, "{}", p.name);
        }
        // slip walls are not no-slip walls for the velocity gradient
        assert!(walls.iter().all(|w| !w));
    }

    #[test]
    fn tracking_a_saved_solution() {
        let (case, mesh) = case();
        let n = mesh.n_cells();
        let mesh = Arc::new(mesh);
        let zone = fluidcraft_post::Zone {
            name: "Fluid".into(),
            mesh: ZoneMesh::Poly(mesh),
            transform: Default::default(),
            mask: Arc::new(vec![CellType::Active; n]),
            fields: vec![fluidcraft_post::Field::new("Velocity", "m/s", fluidcraft_post::FieldKind::Vector, [1.0, 0.0, 0.0].repeat(n))],
        };
        let set = FieldSet { zones: vec![zone], ..Default::default() };
        let (r, _) = track_set(&case, &set, (1.0, 1.0)).unwrap();
        assert_eq!(r.fates.injected.parcels, 20);
        let gone: u64 = r.fates.boundaries.iter().map(|b| b.escaped.parcels + b.stuck.parcels).sum::<u64>() + r.fates.in_flow.parcels + r.fates.lost;
        assert_eq!(gone, 20);
        assert!(!r.tracks.is_empty());
        // the results survive a round trip through the run folder's file
        let dir = std::env::temp_dir().join(format!("fc-particles-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        save(&dir.join(FILE), &r).unwrap();
        assert_eq!(read(&dir.join(FILE)).unwrap(), r);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Spray onto a plate with a liquid film, in time: every droplet that reaches the plate
    /// joins its film (its default particle condition), so the liquid the film got is the
    /// droplets' mass that ended there, and the film holds it less what ran off its edges.
    #[test]
    fn spray_feeds_the_film() {
        use fluidcraft_case::droplets::Liquid;
        use fluidcraft_case::particles::SizeDistribution;
        let (mut case, mesh) = case();
        let s = &mut case.setup;
        let rn = s.regions.get(0).unwrap().name.clone();
        let region = s.regions.0.iter_mut().find(|r| r.name == rn).unwrap();
        for b in region.boundaries.0.iter_mut() {
            b.surfaces.retain(|x| x != "domain/z-");
        }
        region.boundaries.0.push(fluidcraft_case::setup::Boundary { name: "Plate".into(), ..fluidcraft_case::setup::Boundary::default_wall("domain/z-") });
        let p = s.physics.0.iter_mut().find(|c| c.name == region.physics).unwrap();
        p.time = Time::Transient;
        p.gravity = Some([0.0, 0.0, -9.81]);
        p.film = Some(fluidcraft_case::film::LiquidFilm::water_on(&["Plate"]));
        s.injectors.0[0] = Injector {
            shape: InjectorShape::Cone { position: [0.5, 0.25, 0.4], direction: [0.0, 0.0, -1.0], half_angle: 0.3, speed: 4.0, radius: 0.01 },
            diameter: SizeDistribution::Fixed { diameter: 300e-6 },
            parcels: 50,
            mass_flow: 0.02,
            liquid: Some(Liquid::water()),
            ..Injector::point("Spray", [0.0; 3], 300e-6, 998.2)
        };
        let solver = fluidcraft_fv::solver::FvSolver::new(&case.setup, &rn, mesh.clone()).unwrap();
        let film = solver.film().expect("the plate's film").clone();
        let (region, _, model) = region_model(&case.setup).unwrap();
        let (cs, _) = cloud_setup(&case.setup, region, model, &mesh).unwrap();
        let plate = mesh.patches().iter().position(|p| p.name == "domain/z-").unwrap();
        assert_eq!(cs.patches[plate].as_ref().unwrap().bc, ParticleBc::Film, "a film wall takes the droplets by default");
        let n = mesh.n_cells();
        let zone = fluidcraft_post::Zone {
            name: "Fluid".into(),
            mesh: ZoneMesh::Poly(Arc::new(mesh.clone())),
            transform: Default::default(),
            mask: Arc::new(vec![CellType::Active; n]),
            fields: vec![fluidcraft_post::Field::new("Velocity", "m/s", fluidcraft_post::FieldKind::Vector, [0.0; 3].repeat(n))],
        };
        let set = FieldSet { zones: vec![zone], ..Default::default() };
        let mut run = ParticleRun::for_case(&case, &mesh, (1.0, 1.0)).unwrap().unwrap();
        let mut notes = vec![];
        run.set_film(film.clone(), &mut notes);
        assert!(notes.is_empty(), "{notes:?}");
        let dt = 0.02;
        for k in 1..=15 {
            // the flow's step moves the film on, then the droplets of the step join it
            film.lock().advance(dt);
            run.after_step(&SetSource(&set), dt, f64::from(k) * dt).unwrap();
        }
        let r = run.latest().unwrap();
        let landed: f64 = r.fates.boundaries.iter().map(|b| b.film.mass).sum();
        assert!(landed > 0.0, "{:?}", r.fates);
        let f = film.lock();
        assert!((f.budget.deposited - landed).abs() <= 1e-12 * landed, "film got {} of {landed}", f.budget.deposited);
        let left: f64 = f.budget.left.iter().sum();
        assert!((f.mass() + left - landed).abs() <= 1e-12 * landed, "film holds {} + {left} left, of {landed}", f.mass());
        assert!(note(&r).contains("into liquid films (Plate"), "{}", note(&r));
    }

    /// The DEM in a run: a box of spheres dropped on the floor of the channel; the run's note,
    /// answer and history (CSV) carry the DEM, and the advisor's facts follow the setup.
    #[test]
    fn dem_in_a_run() {
        use fluidcraft_case::dem::{Dem, DemMaterial};
        let (mut case, mesh) = case();
        let soft = DemMaterial { name: "Soft".into(), young: 5e6, poisson: 0.25, restitution: 0.5, friction: 0.5, rolling: 0.0 };
        let s = &mut case.setup;
        let r = s.regions.get(0).map(|r| r.physics.clone()).unwrap();
        let p = s.physics.0.iter_mut().find(|c| c.name == r).unwrap();
        p.time = Time::Transient;
        p.gravity = Some([0.0, 0.0, -9.81]);
        p.particles = Some(ParticleModel { dispersion: false, dem: Some(Dem { particles: soft.clone(), wall: soft, dry: true, ..Dem::default() }), ..Default::default() });
        s.injectors.0[0] =
            Injector { parcels: 30, shape: InjectorShape::Fill { min: [0.3, 0.1, 0.0], max: [0.5, 0.3, 0.2], settle: false }, ..Injector::point("Bed", [0.0; 3], 0.02, 2500.0) };
        let n = mesh.n_cells();
        let zone = fluidcraft_post::Zone {
            name: "Fluid".into(),
            mesh: ZoneMesh::Poly(Arc::new(mesh.clone())),
            transform: Default::default(),
            mask: Arc::new(vec![CellType::Active; n]),
            fields: vec![fluidcraft_post::Field::new("Velocity", "m/s", fluidcraft_post::FieldKind::Vector, [0.0; 3].repeat(n))],
        };
        let set = FieldSet { zones: vec![zone], ..Default::default() };
        let mut run = ParticleRun::for_case(&case, &mesh, (1.0, 1.0)).unwrap().unwrap();
        let dt = 0.01;
        for k in 1..=3 {
            assert!(run.after_step(&SetSource(&set), dt, f64::from(k) * dt).unwrap());
        }
        let r = run.latest().unwrap();
        let d = r.dem.as_ref().unwrap();
        assert_eq!(d.particles, 30);
        assert!(d.substeps > 1 && d.time_step > 0.0 && d.rayleigh_time > d.time_step, "{d:?}");
        assert!(note(&r).contains("DEM: 30 particles"), "{}", note(&r));
        // the cells are 0.17 m, the spheres 0.02 m
        assert!((d.cell_diameters - 0.5 / 3.0 / 0.02).abs() < 1e-9, "{}", d.cell_diameters);
        let csv = run.dem_csv().unwrap();
        assert_eq!(csv.lines().count(), 4, "{csv}");
        assert!(csv.lines().next().unwrap().ends_with("Tunnel sides Fx [N],Tunnel sides Fy [N],Tunnel sides Fz [N]"), "{csv}");
        let a = answer(&r, 0);
        assert_eq!(a["dem"]["particles"], 30);
        assert_eq!(a["dem"]["history"], DEM_FILE);
        // the advisor: the Rayleigh time of the spheres, the box, and spheres that roll freely
        let phys = case.setup.physics.0.iter().find(|c| c.particles.is_some()).unwrap();
        let f = dem_facts(&case.setup, phys).unwrap();
        assert!((f.rayleigh_time - d.rayleigh_time).abs() < 1e-15 && (f.dem_step - 0.2 * f.rayleigh_time).abs() < 1e-15);
        assert_eq!((f.fills.as_slice(), f.rolling_free.as_slice()), (&["Bed".to_string()][..], &["Bed".to_string()][..]));
        let rules: Vec<String> = fluidcraft_advisor::advise(&fluidcraft_advisor::Facts { dem: Some(f), ..Default::default() }).into_iter().map(|i| i.rule).collect();
        assert_eq!(rules, ["bp.dem.rolling"]);
    }
}
