// SPDX-License-Identifier: AGPL-3.0-or-later
//! Ventilation and indoor climate in the finite-volume solver: what
//! [`crate::solver::FvSolver`] builds from a physics' ventilation settings
//! ([`fluidcraft_case::ventilation`]).
//!
//! * **Age of air**: a transported scalar ("Age of air", s) with a source of one second per
//!   second (ρ/ρ_ref with variable density, so that the mass, not the volume, ages), zero at the
//!   inlets and in the air that comes back in through outlets (fresh air through an opening),
//!   zero flux through walls; its diffusivity is a gas's in air plus ν_t/Sc_t with the
//!   mixture's turbulent Schmidt number (0.7). A steady run starts it at the nominal time
//!   constant, a transient one at zero (the age then counts from the start of the run and
//!   settles after a few time constants). Fields: the age and the local air change index
//!   τ_n/τ.
//! * **Humidity** (with heat): the water vapour pressure is the mole fraction of the mixture's
//!   water vapour times the reference pressure, or without it one value, the room air's
//!   relative humidity at its starting temperature. Fields: relative humidity, and with water
//!   vapour the dew point and the humidity ratio; on walls the **dew point margin**, the wall's
//!   temperature minus the dew point of the air next to it (below zero: water condenses).
//! * **Comfort** (with heat): mean radiant temperature, operative temperature, PMV, PPD and
//!   draught rate in every cell ([`fluidcraft_case::comfort`]), worked out the first time they
//!   are asked for after a step (scenes, saved fields, reports), as PMV takes an iteration per
//!   cell. The air speed is the local mean speed (the person is still); the turbulence intensity
//!   of the draught rate comes from k where the run has a RANS model. The mean radiant
//!   temperature comes from the radiation model's incident radiation G, as (G/4σ)^¼ (discrete
//!   ordinates, P-1), or else from the boundary faces seen from each cell weighted by solid
//!   angle ([`radiant`]) at their temperature (or, with surface-to-surface radiation, their
//!   radiosity).
//! * **Contaminant**: the local air quality index (c_e − c_s)/(c_p − c_s) of the chosen gas.
//! * **Notes** at the end of the run: nominal time constant and air changes per hour, mean age
//!   in the room, the occupied zone and at the outlets, air change effectiveness and air
//!   exchange efficiency, contaminant removal effectiveness, PMV, PPD, draught rate and
//!   operative temperature in the occupied zone with where PMV is used outside its range,
//!   relative humidity, and the walls where water would condense.

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

pub mod radiant;

use crate::scalar::{ScalarBc, ScalarSpec};
use crate::simple::Simple;
use fluidcraft_case::comfort::{self, ComfortInput, SIGMA, ZERO_CELSIUS};
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Time};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::species::{DensityModel, SCHMIDT_T, STANDARD_PRESSURE};
use fluidcraft_case::ventilation::{OccupiedZone, RadiantTemperature, Ventilation};
use fluidcraft_case::NodePath;
use fluidcraft_mesh::geom::{dot, norm};
use rayon::prelude::*;
use std::sync::OnceLock;

/// The name of the age-of-air scalar and its field.
pub const AGE: &str = "Age of air";
/// Molecular diffusivity of the age, m²/s: a gas's in air, as FluidCraft's gas scalars take it
/// ([`fluidcraft_case::thermal::PassiveScalar::gas`]). In turbulent flow ν_t/Sc_t outweighs it.
pub const AGE_DIFFUSIVITY: f64 = 2e-5;

/// The comfort fields (name, unit), worked out when first asked for after a step.
pub const COMFORT_FIELDS: [(&str, &str); 5] = [
    ("Mean radiant temperature", "K"),
    ("Operative temperature", "K"),
    ("PMV", ""),
    ("PPD", "%"),
    ("Draught rate", "%"),
];

/// Where the mean radiant temperature comes from in this run.
#[derive(Clone, Debug)]
enum Radiant {
    Air,
    Fixed(f64),
    /// The radiation model's incident radiation in the cells.
    Incident,
    /// The boundary faces seen from each cell.
    View(radiant::SurfaceView),
}

/// Where the water vapour pressure comes from.
#[derive(Clone, Debug)]
enum Moisture {
    /// One value everywhere, Pa.
    Fixed(f64),
    /// The mixture's water vapour: the scalars of its gases, their molar masses and then the
    /// carrier's, and which gas is water.
    Mixture {
        scalars: Vec<usize>,
        molar_masses: Vec<f64>,
        water: usize,
    },
}

/// The ventilation and comfort results of a run.
#[derive(Debug)]
pub struct VentilationRun {
    settings: Ventilation,
    age: Option<usize>,
    temperature: Option<usize>,
    /// The contaminant's scalar and label.
    contaminant: Option<(usize, String)>,
    moisture: Moisture,
    /// Thermodynamic pressure, Pa.
    pressure: f64,
    /// Whether each cell is in the occupied zone.
    occupied: Vec<bool>,
    /// Set when comfort is worked out.
    radiant: Option<Radiant>,
    /// The wall patches, by index, for the condensation risk.
    walls: Vec<usize>,
    /// The comfort fields since the last step, in the order of [`COMFORT_FIELDS`].
    comfort: OnceLock<Vec<Vec<f64>>>,
}

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError {
        node: Some(NodePath(node.into())),
        hint: Some(hint.into()),
        ..SolverError::new(message)
    }
}

/// "812 s (13.5 min)".
fn duration(s: f64) -> String {
    if s >= 5400.0 {
        format!("{s:.0} s ({:.2} h)", s / 3600.0)
    } else if s >= 90.0 {
        format!("{s:.0} s ({:.1} min)", s / 60.0)
    } else {
        format!("{s:.3} s")
    }
}

/// A mass fraction for the notes: "1.63e-4", "0".
fn fraction(y: f64) -> String {
    if y == 0.0 {
        "0".into()
    } else {
        format!("{y:.3e}")
    }
}

/// Weighted mean of `v` over the cells with `pick`, None when they weigh nothing.
fn mean(v: &[f64], w: &[f64], pick: impl Fn(usize) -> bool) -> Option<f64> {
    let (mut s, mut t) = (0.0, 0.0);
    for c in 0..v.len() {
        if pick(c) && v[c].is_finite() {
            s += v[c] * w[c];
            t += w[c];
        }
    }
    (t > 0.0).then(|| s / t)
}

/// Smallest and largest of `v` over the cells with `pick`.
fn range(v: &[f64], pick: impl Fn(usize) -> bool) -> (f64, f64) {
    (0..v.len())
        .filter(|&c| pick(c) && v[c].is_finite())
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| {
            (lo.min(v[c]), hi.max(v[c]))
        })
}

/// Build the ventilation results of physics `phys` into `flow`, after its temperature and gases
/// (`boundaries`: the case boundary of every mesh patch; `walls`: the no-slip wall patches).
/// None when the physics has none.
pub fn build(
    flow: &mut Simple,
    phys: &Continuum,
    boundaries: &[(String, Boundary)],
    walls: &[String],
    pnode: &str,
) -> Result<Option<VentilationRun>, SolverError> {
    let Some(settings) = phys.ventilation.clone() else {
        return Ok(None);
    };
    let vnode = format!("{pnode}/ventilation");
    if let Some(p) = settings.problem() {
        return Err(err(p, &vnode, "fix the ventilation settings"));
    }
    let temperature = phys.energy.as_ref().and_then(|_| flow.scalar_index("T"));
    if settings.comfort.is_some() && temperature.is_none() {
        return Err(err(
            "thermal comfort needs the air temperature, and heat is off",
            &format!("{vnode}/comfort"),
            "switch heat on (energy.set), or switch comfort off",
        ));
    }
    let n = flow.m.n_cells();
    let ni = flow.m.n_internal();
    let inlets: Vec<&str> = boundaries
        .iter()
        .filter(|(_, b)| matches!(b.kind, BoundaryKind::Inlet { .. }))
        .map(|(p, _)| p.as_str())
        .collect();
    let outlets: Vec<&str> = boundaries
        .iter()
        .filter(|(_, b)| matches!(b.kind, BoundaryKind::Outlet { .. }))
        .map(|(p, _)| p.as_str())
        .collect();
    // the age of air, starting at the nominal time constant of the inlets' flow in a steady run
    let age = if settings.age_of_air {
        let sf = flow.m.mesh.face_areas();
        let mut q = 0.0;
        for p in inlets.iter().filter_map(|p| flow.m.mesh.patch(p)) {
            for f in p.faces() {
                let u = [0, 1, 2].map(|i| flow.u[i].boundary[f - ni]);
                q += (-dot(u, sf[f])).max(0.0);
            }
        }
        let volume: f64 = flow.m.mesh.cell_volumes().iter().sum();
        let start = if phys.time != Time::Transient && q > 0.0 {
            volume / q
        } else {
            0.0
        };
        let mut spec = ScalarSpec::passive(AGE, AGE_DIFFUSIVITY, start);
        spec.turbulent_number = phys
            .species
            .as_ref()
            .map_or(SCHMIDT_T, |s| s.turbulent_schmidt);
        spec.bounds = Some((0.0, f64::INFINITY));
        for p in &inlets {
            spec = spec.bc(p, ScalarBc::Value(0.0));
        }
        let i = flow.add_scalar(spec).map_err(|e| err(e, &vnode, "rename the passive scalar called \"Age of air\": the ventilation results use that name"))?;
        for p in &outlets {
            flow.set_scalar_backflow(i, p, 0.0)
                .map_err(|e| err(e, &vnode, "check the boundaries"))?;
        }
        flow.scalars[i].cell_source = Some(vec![1.0; n]);
        Some(i)
    } else {
        None
    };
    // the gas whose removal is reported
    let contaminant = match &settings.contaminant {
        None => None,
        Some(g) => {
            let hint = "add the gas to the mixture, or leave the contaminant out";
            let c = phys
                .species
                .as_ref()
                .and_then(|s| s.component(g))
                .ok_or_else(|| {
                    err(
                        format!("the contaminant {g} is not a gas of the mixture"),
                        &vnode,
                        hint,
                    )
                })?;
            let label = c.label();
            let i = flow
                .scalar_index(&format!("{label} mass fraction"))
                .ok_or_else(|| {
                    err(
                        format!("the contaminant {g} has no mass fraction in this run"),
                        &vnode,
                        hint,
                    )
                })?;
            Some((i, label))
        }
    };
    // water vapour
    let pressure = match phys.density {
        DensityModel::IdealGas { reference_pressure } => reference_pressure,
        _ => STANDARD_PRESSURE,
    };
    let water = phys
        .species
        .as_ref()
        .and_then(|s| s.components.iter().position(|c| c.is("h2o")));
    let moisture = match (phys.species.as_ref(), water) {
        (Some(s), Some(w)) => {
            let scalars: Option<Vec<usize>> = s
                .components
                .iter()
                .map(|c| flow.scalar_index(&format!("{} mass fraction", c.label())))
                .collect();
            let hint = "give every gas of the mixture its properties";
            let scalars = scalars.ok_or_else(|| {
                err(
                    "a gas of the mixture has no mass fraction in this run",
                    &vnode,
                    hint,
                )
            })?;
            let molar_masses = s
                .molar_masses()
                .ok_or_else(|| err("a gas of the mixture has no molar mass", &vnode, hint))?;
            Moisture::Mixture {
                scalars,
                molar_masses,
                water: w,
            }
        }
        _ => {
            let t0 = phys
                .energy
                .as_ref()
                .map_or(293.15, |e| e.initial_temperature)
                - ZERO_CELSIUS;
            Moisture::Fixed(comfort::vapour_pressure(settings.relative_humidity, t0))
        }
    };
    let occupied = occupied_cells(flow, phys, &settings.occupied_zone, &vnode)?;
    let radiant = match settings.comfort.as_ref().map(|c| c.radiant_temperature) {
        None => None,
        Some(RadiantTemperature::AirTemperature) => Some(Radiant::Air),
        Some(RadiantTemperature::Fixed { value }) => Some(Radiant::Fixed(value)),
        Some(RadiantTemperature::Automatic) => {
            let incident = flow.radiation.as_ref().is_some_and(|r| {
                !matches!(
                    r.radiation.model,
                    crate::radiation::Model::SurfaceToSurface { .. }
                )
            });
            if incident {
                Some(Radiant::Incident)
            } else {
                // walls and openings radiate; symmetry planes mirror, and the front and back of
                // a 2D mesh are no surfaces
                let faces: Vec<usize> = boundaries
                    .iter()
                    .filter(|(_, b)| !matches!(b.kind, BoundaryKind::Symmetry))
                    .filter_map(|(p, _)| flow.m.mesh.patch(p))
                    .flat_map(|p| p.faces())
                    .map(|f| f - ni)
                    .collect();
                Some(
                    radiant::SurfaceView::new(&flow.m, &faces, flow.dims == 2)
                        .map_or(Radiant::Air, Radiant::View),
                )
            }
        }
    };
    let walls = walls
        .iter()
        .filter_map(|w| flow.m.mesh.patches().iter().position(|p| &p.name == w))
        .collect();
    Ok(Some(VentilationRun {
        settings,
        age,
        temperature,
        contaminant,
        moisture,
        pressure,
        occupied,
        radiant,
        walls,
        comfort: OnceLock::new(),
    }))
}

/// Which cells of `flow` lie in the occupied zone `zone`.
fn occupied_cells(
    flow: &Simple,
    phys: &Continuum,
    zone: &OccupiedZone,
    vnode: &str,
) -> Result<Vec<bool>, SolverError> {
    let m = &flow.m.mesh;
    let cc = m.cell_centres();
    let znode = format!("{vnode}/occupied_zone");
    let cells: Vec<bool> = match *zone {
        OccupiedZone::WholeRegion => vec![true; cc.len()],
        OccupiedZone::Box { min, max } => cc
            .iter()
            .map(|x| (0..3).all(|a| x[a] >= min[a] && x[a] <= max[a]))
            .collect(),
        OccupiedZone::Room { height, clearance } => {
            let g = phys.gravity.filter(|g| norm(*g) > 0.0).ok_or_else(|| {
                err("the occupied zone of a room starts at the floor, which gravity points to, and gravity is off", &znode, "switch gravity on, or take the whole region or a box")
            })?;
            let up = g.map(|x| -x / norm(g));
            let floor = m
                .points()
                .iter()
                .map(|p| dot(*p, up))
                .fold(f64::INFINITY, f64::min);
            let (lo, hi) = m.bounds();
            // the sides across gravity, but not the front and back of a 2D mesh nor sides closer
            // together than twice the clearance
            let trim: Vec<(usize, f64, f64)> = (0..3)
                .filter(|&a| {
                    up[a].abs() < 0.5
                        && !(flow.dims == 2 && a == 2)
                        && hi[a] - lo[a] > 2.0 * clearance
                })
                .map(|a| (a, lo[a] + clearance, hi[a] - clearance))
                .collect();
            cc.iter()
                .map(|x| {
                    dot(*x, up) - floor <= height
                        && trim.iter().all(|&(a, l, h)| x[a] >= l && x[a] <= h)
                })
                .collect()
        }
    };
    if !cells.contains(&true) {
        return Err(err(
            format!("the occupied zone ({}) holds no cell centre", zone.label()),
            &znode,
            "make the occupied zone larger, or check that it lies inside the region",
        ));
    }
    Ok(cells)
}

impl VentilationRun {
    /// The units of the scalars this adds, for the solver's field list.
    pub fn units(&self) -> Vec<(String, String)> {
        self.age
            .map(|_| (AGE.to_string(), "s".to_string()))
            .into_iter()
            .collect()
    }

    /// The age's source for the next iteration: ρ/ρ_ref in every cell with variable density
    /// (one without, set when built).
    pub fn update_source(&self, flow: &mut Simple) {
        let (Some(i), Some(d)) = (self.age, flow.density.as_ref()) else {
            return;
        };
        let r = d.cells.clone();
        flow.scalars[i].cell_source = Some(r);
    }

    /// Whether the cells are in the occupied zone.
    pub fn occupied(&self) -> &[bool] {
        &self.occupied
    }

    /// Flux through face `f` that carries the mass (the volume flux, or with variable density
    /// the mass flux over the reference density), m³/s.
    fn carried(flow: &Simple, f: usize) -> f64 {
        flow.density
            .as_ref()
            .map_or(flow.flux[f], |d| d.mass_flux[f])
    }

    /// The mass of each cell over the reference density, m³ (its volume without variable
    /// density).
    fn weights(flow: &Simple) -> Vec<f64> {
        let vol = flow.m.mesh.cell_volumes();
        match &flow.density {
            Some(d) => vol.iter().zip(&d.cells).map(|(v, r)| v * r).collect(),
            None => vol.to_vec(),
        }
    }

    /// The boundary faces that carry flow (not the front and back of a 2D mesh).
    fn open_faces(flow: &Simple) -> impl Iterator<Item = usize> + '_ {
        flow.m
            .mesh
            .patches()
            .iter()
            .filter(|p| p.kind != fluidcraft_mesh::PatchKind::Empty)
            .flat_map(|p| p.faces())
    }

    /// The nominal time constant now, s: the room's mass over what flows in per second
    /// (V/Q without variable density), with the volume (m³) and the supply's volume flow
    /// (m³/s). None when nothing flows in.
    pub fn nominal(&self, flow: &Simple) -> Option<(f64, f64, f64)> {
        let mass: f64 = Self::weights(flow).iter().sum();
        let volume: f64 = flow.m.mesh.cell_volumes().iter().sum();
        let (mut m_in, mut q_in) = (0.0, 0.0);
        for f in Self::open_faces(flow) {
            m_in += (-Self::carried(flow, f)).max(0.0);
            q_in += (-flow.flux[f]).max(0.0);
        }
        (m_in > 0.0).then(|| (mass / m_in, volume, q_in))
    }

    /// Mean value of scalar `i` in what flows out (`out`) or in through the boundary, weighted
    /// by the flow. None where nothing flows that way.
    fn boundary_mean(&self, flow: &Simple, i: usize, out: bool) -> Option<f64> {
        let ni = flow.m.n_internal();
        let b = &flow.scalars[i].field.boundary;
        let (mut s, mut t) = (0.0, 0.0);
        for f in Self::open_faces(flow) {
            let q = Self::carried(flow, f);
            let q = if out { q.max(0.0) } else { (-q).max(0.0) };
            s += q * b[f - ni];
            t += q;
        }
        (t > 0.0).then(|| s / t)
    }

    /// The partial pressure of water vapour in cell `c`, Pa.
    fn vapour_pressure(&self, flow: &Simple, c: usize) -> f64 {
        match &self.moisture {
            Moisture::Fixed(p) => *p,
            Moisture::Mixture {
                scalars,
                molar_masses,
                water,
            } => {
                // x_w = (Y_w / M_w) / Σ_k (Y_k / M_k), the carrier last
                let (mut inv, mut rest) = (0.0, 1.0);
                for (k, &s) in scalars.iter().enumerate() {
                    let y = flow.scalars[s].field.cells[c].clamp(0.0, 1.0);
                    inv += y / molar_masses[k];
                    rest -= y;
                }
                inv += rest.max(0.0) / molar_masses[scalars.len()];
                let yw = flow.scalars[scalars[*water]].field.cells[c].clamp(0.0, 1.0);
                if inv > 0.0 {
                    yw / molar_masses[*water] / inv * self.pressure
                } else {
                    0.0
                }
            }
        }
    }

    /// The water vapour's mass fraction in cell `c`, with water vapour in the mixture.
    fn water_fraction(&self, flow: &Simple, c: usize) -> Option<f64> {
        match &self.moisture {
            Moisture::Mixture { scalars, water, .. } => {
                Some(flow.scalars[scalars[*water]].field.cells[c].clamp(0.0, 1.0))
            }
            Moisture::Fixed(_) => None,
        }
    }

    /// Wall temperature minus the dew point of the air in the cell next to it, K, on every
    /// wall face (NaN elsewhere); `pv` is the vapour pressure of every cell.
    fn dew_point_margin(&self, flow: &Simple, pv: &[f64]) -> Vec<f64> {
        let m = &flow.m;
        let ni = m.n_internal();
        let mut out = vec![f64::NAN; m.mesh.n_faces() - ni];
        let Some(t) = self.temperature else {
            return out;
        };
        let tb = &flow.scalars[t].field.boundary;
        let own = m.mesh.owner();
        for &k in &self.walls {
            for f in m.mesh.patches()[k].faces() {
                out[f - ni] = tb[f - ni] - (comfort::dew_point(pv[own[f]]) + ZERO_CELSIUS);
            }
        }
        out
    }

    /// Bring the fields up to date after a step: the comfort fields are worked out again when
    /// next asked for, the cheap ones go into `cells` and (on walls) `faces`.
    pub fn refresh(
        &mut self,
        flow: &Simple,
        cells: &mut Vec<(FieldInfo, Vec<f64>)>,
        faces: &mut Vec<(FieldInfo, Vec<f64>)>,
    ) {
        self.comfort = OnceLock::new();
        let info = |name: &str, unit: &str| FieldInfo {
            name: name.into(),
            unit: unit.into(),
            components: 1,
        };
        let n = flow.m.n_cells();
        if let (Some(i), Some((tau_n, ..))) = (self.age, self.nominal(flow)) {
            let tau = &flow.scalars[i].field.cells;
            cells.push((
                info("Local air change index", ""),
                tau.iter()
                    .map(|t| if *t > 0.0 { tau_n / t } else { f64::NAN })
                    .collect(),
            ));
        }
        if let Some((i, _)) = &self.contaminant {
            if let (Some(cs), Some(ce)) = (
                self.boundary_mean(flow, *i, false),
                self.boundary_mean(flow, *i, true),
            ) {
                let c = &flow.scalars[*i].field.cells;
                let q = |cp: f64| {
                    if (cp - cs).abs() > 1e-12 {
                        (ce - cs) / (cp - cs)
                    } else {
                        f64::NAN
                    }
                };
                cells.push((
                    info("Local air quality index", ""),
                    c.iter().map(|cp| q(*cp)).collect(),
                ));
            }
        }
        if let Some(t) = self.temperature {
            let tc = &flow.scalars[t].field.cells;
            let pv: Vec<f64> = (0..n).map(|c| self.vapour_pressure(flow, c)).collect();
            cells.push((
                info("Relative humidity", "%"),
                (0..n)
                    .map(|c| comfort::relative_humidity(pv[c], tc[c] - ZERO_CELSIUS))
                    .collect(),
            ));
            if let Moisture::Mixture { .. } = self.moisture {
                cells.push((
                    info("Dew point", "K"),
                    pv.iter()
                        .map(|p| comfort::dew_point(*p) + ZERO_CELSIUS)
                        .collect(),
                ));
                cells.push((
                    info("Humidity ratio", "kg/kg"),
                    (0..n)
                        .map(|c| {
                            self.water_fraction(flow, c)
                                .map_or(f64::NAN, |y| y / (1.0 - y).max(1e-12))
                        })
                        .collect(),
                ));
            }
            if !self.walls.is_empty() {
                faces.push((
                    info("Dew point margin", "K"),
                    self.dew_point_margin(flow, &pv),
                ));
            }
        }
    }

    /// The comfort fields this run has (worked out when asked for).
    pub fn lazy_names(&self) -> Vec<FieldInfo> {
        if self.radiant.is_none() {
            return vec![];
        }
        COMFORT_FIELDS
            .iter()
            .map(|(name, unit)| FieldInfo {
                name: (*name).into(),
                unit: (*unit).into(),
                components: 1,
            })
            .collect()
    }

    /// The unit of comfort field `name`.
    pub fn lazy_unit(&self, name: &str) -> Option<&'static str> {
        self.radiant.as_ref()?;
        COMFORT_FIELDS
            .iter()
            .find(|(n, _)| *n == name)
            .map(|(_, u)| *u)
    }

    /// Comfort field `name` now, worked out on the first request after a step.
    pub fn lazy(&self, flow: &Simple, name: &str) -> Option<&[f64]> {
        let k = COMFORT_FIELDS.iter().position(|(n, _)| *n == name)?;
        self.radiant.as_ref()?;
        Some(&self.comfort.get_or_init(|| self.comfort_fields(flow))[k])
    }

    /// The mean radiant temperature of every cell, K, from the cells' air temperatures `t`.
    fn radiant_temperature(&self, flow: &Simple, t: &[f64]) -> Vec<f64> {
        let n = flow.m.n_cells();
        match self.radiant.as_ref() {
            None | Some(Radiant::Air) => t.to_vec(),
            Some(Radiant::Fixed(v)) => vec![*v; n],
            Some(Radiant::Incident) => match flow.radiation.as_ref() {
                Some(r) => r
                    .radiation
                    .g
                    .iter()
                    .map(|g| comfort::radiant_temperature_from_incident(*g))
                    .collect(),
                None => t.to_vec(),
            },
            Some(Radiant::View(view)) => {
                let ni = flow.m.n_internal();
                let nb = flow.m.mesh.n_faces() - ni;
                let tb = self.temperature.map(|i| &flow.scalars[i].field.boundary);
                // what each face sends: σT⁴, or its radiosity with surface-to-surface radiation
                let mut j = vec![f64::NAN; nb];
                if let Some(s) = flow
                    .radiation
                    .as_ref()
                    .and_then(|r| r.radiation.surface_exchange())
                {
                    for (k, &b) in s.faces.iter().enumerate() {
                        j[b] = s.j[k];
                    }
                }
                let e: Vec<f64> = view
                    .faces
                    .iter()
                    .map(|&b| {
                        if j[b].is_finite() {
                            j[b]
                        } else {
                            tb.map_or(0.0, |tb| SIGMA * tb[b].powi(4))
                        }
                    })
                    .collect();
                let sums = view.sums(&e);
                let cc = flow.m.mesh.cell_centres();
                (0..n)
                    .into_par_iter()
                    .map_init(Vec::new, |stack, c| {
                        view.mean(cc[c], &e, &sums, stack)
                            .map_or(t[c], |m| (m.max(0.0) / SIGMA).powf(0.25))
                    })
                    .collect()
            }
        }
    }

    /// Mean radiant temperature, operative temperature (K), PMV, PPD and draught rate (%) of
    /// every cell.
    fn comfort_fields(&self, flow: &Simple) -> Vec<Vec<f64>> {
        let n = flow.m.n_cells();
        let Some(ti) = self.temperature else {
            return vec![vec![f64::NAN; n]; COMFORT_FIELDS.len()];
        };
        let cs = self.settings.comfort.clone().unwrap_or_default();
        let t = &flow.scalars[ti].field.cells;
        let mrt = self.radiant_temperature(flow, t);
        let k = flow.turbulence.as_ref().and_then(|t| t.model.k());
        let speed: Vec<f64> = (0..n)
            .map(|c| norm([0, 1, 2].map(|i| flow.u[i].cells[c])))
            .collect();
        let pv: Vec<f64> = (0..n).map(|c| self.vapour_pressure(flow, c)).collect();
        let cs = &cs;
        let rows: Vec<[f64; 5]> = (0..n)
            .into_par_iter()
            .map(|c| {
                let v = speed[c];
                let (ta, tr) = (t[c] - ZERO_CELSIUS, mrt[c] - ZERO_CELSIUS);
                let input = ComfortInput {
                    air_temperature: ta,
                    radiant_temperature: tr,
                    air_speed: v,
                    vapour_pressure: pv[c],
                    metabolic_rate: cs.metabolic_rate,
                    external_work: cs.external_work,
                    clothing: cs.clothing,
                };
                let pmv = comfort::pmv(&input);
                let tu = cs.turbulence_intensity.unwrap_or_else(|| {
                    k.map_or(comfort::DEFAULT_TURBULENCE_INTENSITY, |k| {
                        comfort::turbulence_intensity(k[c], v)
                    })
                });
                [
                    mrt[c],
                    comfort::operative_temperature(ta, tr, v) + ZERO_CELSIUS,
                    pmv,
                    comfort::ppd(pmv),
                    comfort::draught_rate(ta, v, tu),
                ]
            })
            .collect();
        (0..COMFORT_FIELDS.len())
            .map(|j| rows.iter().map(|r| r[j]).collect())
            .collect()
    }

    /// How the mean radiant temperature was found, for the notes.
    fn radiant_label(&self, flow: &Simple) -> String {
        match &self.radiant {
            None | Some(Radiant::Air) => "the air temperature".into(),
            Some(Radiant::Fixed(v)) => format!("{:.1} °C", v - ZERO_CELSIUS),
            Some(Radiant::Incident) => "from the radiation model's incident radiation".into(),
            Some(Radiant::View(_)) if flow.radiation.is_some() => "from the walls' radiosity, each weighted by the solid angle it fills seen from the point".into(),
            Some(Radiant::View(_)) => "from the surface temperatures, each weighted by the solid angle it fills seen from the point".into(),
        }
    }

    /// The notes at the end of a run: what the ventilation achieves, comfort and humidity in the
    /// occupied zone, condensation.
    pub fn report(&self, flow: &Simple) -> Vec<String> {
        let mut lines = Vec::new();
        let w = Self::weights(flow);
        let zone = |c: usize| self.occupied[c];
        let whole = self.settings.occupied_zone == OccupiedZone::WholeRegion;
        let place = if whole {
            "the room"
        } else {
            "the occupied zone"
        };
        let transient = flow.transient.is_some();
        let nominal = self.nominal(flow);
        if let Some((tau_n, volume, q)) = nominal {
            lines.push(format!("ventilation: nominal time constant τn = V/Q = {}, {:.2} air changes per hour (V {volume:.4} m³, Q {q:.5} m³/s)", duration(tau_n), 3600.0 / tau_n));
        }
        if !whole {
            let total: f64 = w.iter().sum();
            let inside: f64 = (0..w.len()).filter(|&c| zone(c)).map(|c| w[c]).sum();
            lines.push(format!(
                "occupied zone: {}, {} of {} cells, {:.0} % of the room",
                self.settings.occupied_zone.label(),
                self.occupied.iter().filter(|&&o| o).count(),
                self.occupied.len(),
                100.0 * inside / total.max(1e-300)
            ));
        }
        if let Some(i) = self.age {
            let tau = &flow.scalars[i].field.cells;
            match (nominal, mean(tau, &w, |_| true), mean(tau, &w, zone), self.boundary_mean(flow, i, true)) {
                (Some((tau_n, ..)), Some(room), Some(oz), exhaust) => {
                    let mut line = format!("age of air: mean {} in the room", duration(room));
                    if !whole {
                        line.push_str(&format!(", {} in {place}", duration(oz)));
                    }
                    if let Some(e) = exhaust {
                        let off = (e / tau_n - 1.0).abs();
                        line.push_str(&format!(", {} in the air leaving (τn {}", duration(e), duration(tau_n)));
                        line.push_str(if off < 0.02 {
                            ": they agree, as they must once the flow and the age have settled)"
                        } else if transient {
                            "; in a transient run the age counts from the start and settles after a few τn)"
                        } else {
                            "; they agree once the flow and the age have settled: run on)"
                        });
                    }
                    lines.push(line);
                    lines.push(format!(
                        "air change effectiveness τn/⟨τ⟩ {:.2} in {place} (ASHRAE 129: 1 for full mixing, above 1 where fresh air reaches the occupants first); air exchange efficiency τn/(2⟨τ⟩) of the room {:.0} % (Sandberg 1981: 50 % for full mixing, 100 % for piston flow)",
                        tau_n / oz,
                        50.0 * tau_n / room
                    ));
                }
                _ => lines.push("age of air: no air comes in, so it has no nominal time constant to be compared with".into()),
            }
        }
        if let Some((i, label)) = &self.contaminant {
            let c = &flow.scalars[*i].field.cells;
            match (self.boundary_mean(flow, *i, false), self.boundary_mean(flow, *i, true), mean(c, &w, zone), mean(c, &w, |_| true)) {
                (Some(cs), Some(ce), Some(oz), Some(room)) if (oz - cs).abs() > 1e-15 && (room - cs).abs() > 1e-15 => lines.push(format!(
                    "contaminant {label}: removal effectiveness {:.2} in {place}{} (1 for full mixing, above 1 where it leaves before it reaches the occupants); mass fraction {} in the air leaving, {} in the air coming in, {} on average in {place}",
                    (ce - cs) / (oz - cs),
                    if whole { String::new() } else { format!(", {:.2} in the room", (ce - cs) / (room - cs)) },
                    fraction(ce),
                    fraction(cs),
                    fraction(oz)
                )),
                _ => lines.push(format!("contaminant {label}: none of it is in the room above what comes in, so there is no removal effectiveness")),
            }
        }
        if self.radiant.is_some() {
            let f = self.comfort.get_or_init(|| self.comfort_fields(flow));
            let cs = self.settings.comfort.clone().unwrap_or_default();
            let (pmv, ppd, dr, top) = (&f[2], &f[3], &f[4], &f[1]);
            let (pmv_lo, pmv_hi) = range(pmv, zone);
            let share = |pick: &dyn Fn(usize) -> bool| {
                let total: f64 = (0..w.len()).filter(|&c| zone(c)).map(|c| w[c]).sum();
                100.0
                    * (0..w.len())
                        .filter(|&c| zone(c) && pick(c))
                        .map(|c| w[c])
                        .sum::<f64>()
                    / total.max(1e-300)
            };
            lines.push(format!(
                "thermal comfort in {place} ({}; mean radiant temperature {}): PMV {:+.2} on average, from {pmv_lo:+.2} to {pmv_hi:+.2}; PPD {:.0} % on average, at most {:.0} %; draught rate {:.0} % on average, at most {:.0} %; PMV within ±0.5 (ISO 7730 category B) in {:.0} % of it",
                cs.label(),
                self.radiant_label(flow),
                mean(pmv, &w, zone).unwrap_or(f64::NAN),
                mean(ppd, &w, zone).unwrap_or(f64::NAN),
                range(ppd, zone).1,
                mean(dr, &w, zone).unwrap_or(f64::NAN),
                range(dr, zone).1,
                share(&|c| pmv[c].abs() <= 0.5) + 0.0,
            ));
            let (lo, hi) = range(top, zone);
            lines.push(format!(
                "operative temperature in {place}: {:.1} °C on average, from {:.1} to {:.1} °C",
                mean(top, &w, zone).unwrap_or(f64::NAN) - ZERO_CELSIUS,
                lo - ZERO_CELSIUS,
                hi - ZERO_CELSIUS
            ));
            // where the inputs leave the ranges PMV was made for
            if let Some(ti) = self.temperature {
                let t = &flow.scalars[ti].field.cells;
                let mrt = &f[0];
                let inside = |x: f64, r: (f64, f64)| x >= r.0 && x <= r.1;
                let outside = share(&|c| {
                    let v = norm([0, 1, 2].map(|i| flow.u[i].cells[c]));
                    !(inside(t[c] - ZERO_CELSIUS, comfort::range::AIR_TEMPERATURE)
                        && inside(mrt[c] - ZERO_CELSIUS, comfort::range::RADIANT_TEMPERATURE)
                        && inside(v, comfort::range::AIR_SPEED)
                        && inside(pmv[c], comfort::range::PMV))
                });
                if outside > 0.0 {
                    lines.push(format!(
                        "PMV is used outside the ranges ISO 7730 gives it (air 10 to 30 °C, mean radiant temperature 10 to 40 °C, air speed below 1 m/s, PMV within ±2) in {outside:.0} % of {place}: there it is an extrapolation"
                    ));
                }
            }
        }
        if let Some(ti) = self.temperature {
            let n = flow.m.n_cells();
            let t = &flow.scalars[ti].field.cells;
            let pv: Vec<f64> = (0..n).map(|c| self.vapour_pressure(flow, c)).collect();
            let rh: Vec<f64> = (0..n)
                .map(|c| comfort::relative_humidity(pv[c], t[c] - ZERO_CELSIUS))
                .collect();
            let (lo, hi) = range(&rh, zone);
            let source = match &self.moisture {
                Moisture::Fixed(p) => format!(
                    "from {:.0} % at the starting temperature: water vapour pressure {p:.0} Pa, dew point {:.1} °C",
                    self.settings.relative_humidity,
                    comfort::dew_point(*p)
                ),
                Moisture::Mixture { .. } => {
                    let dp: Vec<f64> = pv.iter().map(|p| comfort::dew_point(*p)).collect();
                    let (a, b) = range(&dp, zone);
                    format!("from the water vapour of the mixture: dew point {a:.1} to {b:.1} °C")
                }
            };
            let rh = if (hi - lo).abs() < 0.5 {
                format!("{:.0} %", 0.5 * (lo + hi))
            } else {
                format!("{lo:.0} to {hi:.0} %")
            };
            lines.push(format!(
                "humidity: relative humidity {rh} in {place} ({source})"
            ));
            // walls colder than the dew point of the air next to them
            let margin = self.dew_point_margin(flow, &pv);
            let ni = flow.m.n_internal();
            let sf = flow.m.mesh.face_areas();
            let mut risky = Vec::new();
            let mut closest: Option<(f64, &str)> = None;
            for &k in &self.walls {
                let p = &flow.m.mesh.patches()[k];
                let (mut wet, mut all, mut low) = (0.0, 0.0, f64::INFINITY);
                for f in p.faces() {
                    let a = norm(sf[f]);
                    all += a;
                    let d = margin[f - ni];
                    low = low.min(d);
                    if d < 0.0 {
                        wet += a;
                    }
                }
                if wet > 0.0 {
                    risky.push(format!(
                        "{} on {wet:.3} m² ({:.0} % of it; down to {:.1} K below the dew point)",
                        p.name,
                        100.0 * wet / all.max(1e-300),
                        -low
                    ));
                } else if low.is_finite() && closest.is_none_or(|(m, _)| low < m) {
                    closest = Some((low, &p.name));
                }
            }
            if !risky.is_empty() {
                lines.push(format!("condensation risk: walls colder than the dew point of the air next to them: {}", risky.join("; ")));
            } else if let Some((m, name)) = closest {
                lines.push(format!("condensation risk: none, every wall is warmer than the dew point of the air next to it (by {m:.1} K at least, on {name})"));
            }
        }
        lines
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn durations_read_well() {
        assert_eq!(duration(12.3456), "12.346 s");
        assert_eq!(duration(812.0), "812 s (13.5 min)");
        assert_eq!(duration(7200.0), "7200 s (2.00 h)");
    }

    #[test]
    fn means_and_ranges_skip_cells_outside() {
        let v = [1.0, 2.0, f64::NAN, 10.0];
        let w = [1.0, 3.0, 1.0, 1.0];
        assert_eq!(mean(&v, &w, |c| c < 3), Some(1.75));
        assert_eq!(range(&v, |c| c != 0), (2.0, 10.0));
        assert_eq!(mean(&v, &w, |_| false), None);
    }
}
