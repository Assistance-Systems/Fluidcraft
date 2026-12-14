// SPDX-License-Identifier: AGPL-3.0-or-later
//! Gas mixtures and the density model in the finite-volume solver: what
//! [`crate::solver::FvSolver`] builds from a physics' species and density settings
//! ([`fluidcraft_case::species`]).
//!
//! * One transported mass fraction per gas besides the carrier ("CO2 mass fraction"), kept
//!   between 0 and 1, with the gas's diffusivity in the carrier and the turbulent part ν_t/Sc_t.
//!   The carrier takes what the others leave.
//! * Boundaries: an inlet brings the composition its gas conditions give (the gases' starting
//!   fractions where it gives none), a wall with a condition holds that composition (an
//!   evaporating surface), other walls let nothing through, and an outlet lets its composition
//!   (by default the starting one: the surroundings) flow back in where the flow turns inwards.
//!   An inlet with a mass flow gets the speed that carries that many kg/s at its own density.
//! * Density: constant; Boussinesq, where the gases and the temperature act only through
//!   gravity, each with its expansion coefficient (a gas's from its molar mass); or variable at
//!   low Mach number ([`crate::density`]): an ideal-gas mixture at the reference pressure, or a
//!   liquid's polynomial of temperature.
//! * Release zones: the released gas's mass spread over the zone's cells while it releases (in a
//!   steady run all the time), a mass source in the continuity equation with variable density
//!   and a source of that gas's mass fraction.
//! * Fields: mole fractions, ppm and vol-%, the density, the mixture's specific heat and
//!   viscosity, and for flammable gases the fraction of the lower flammability limit (Le
//!   Chatelier's rule) and a flammable-cloud indicator (1 between the limits), whose volume
//!   integral is the flammable cloud volume.
//!
//! The energy equation keeps one specific heat (the surroundings' mixture's): the mixture's own
//! c_p is shown but does not enter it, and the gases' enthalpy diffusion is left out.

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

use crate::density::{Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use crate::scalar::{Buoyancy, BuoyancyTerm, ScalarBc, ScalarSpec};
use crate::simple::Simple;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Material, ThermalProperties, Time};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::species::{self as mix, DensityModel, GasProperties, ReleaseZone, Species, STANDARD_PRESSURE, STANDARD_TEMPERATURE};
use fluidcraft_case::NodePath;
use fluidcraft_mesh::geom::dot;

/// Under-relaxation of the density between the iterations of a steady run.
pub const STEADY_DENSITY_RELAX: f64 = 0.5;

/// One gas of the mixture besides the carrier, as the run solves it.
#[derive(Clone, Debug)]
struct RunGas {
    scalar: usize,
    label: String,
    props: GasProperties,
}

/// A release zone with its cells.
#[derive(Clone, Debug)]
struct Release {
    scalar: usize,
    cells: Vec<usize>,
    /// Σ V of the cells, m³.
    volume: f64,
    zone: ReleaseZone,
}

/// The gas mixture and density model of a run.
#[derive(Clone, Debug)]
pub struct GasRun {
    gases: Vec<RunGas>,
    carrier: Option<GasProperties>,
    releases: Vec<Release>,
    /// The surroundings' density, kg/m³.
    rho_ref: f64,
    steady: bool,
}

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// The temperature at which the surroundings have the reference density: the energy
/// equation's reference, or 15 °C without it.
pub fn reference_temperature(phys: &Continuum) -> f64 {
    phys.energy.as_ref().map_or(STANDARD_TEMPERATURE, |e| e.reference())
}

/// The thermodynamic pressure of the gas laws, Pa.
fn reference_pressure(phys: &Continuum) -> f64 {
    match phys.density {
        DensityModel::IdealGas { reference_pressure } => reference_pressure,
        _ => STANDARD_PRESSURE,
    }
}

/// The mixture with its automatic diffusivities worked out at the run's temperature and
/// pressure.
fn mixture(phys: &Continuum) -> Option<Species> {
    let mut s = phys.species.clone()?;
    s.refresh(reference_temperature(phys), reference_pressure(phys));
    Some(s)
}

/// Mass fractions, molar masses and properties of the surroundings' mixture (the components'
/// starting fractions, the carrier last).
fn surroundings(s: &Species) -> Option<(Vec<f64>, Vec<f64>, Vec<GasProperties>)> {
    let mut props: Vec<GasProperties> = s.components.iter().map(|c| c.props()).collect::<Option<_>>()?;
    props.push(s.carrier_props()?);
    let mut y: Vec<f64> = s.components.iter().map(|c| c.initial.clamp(0.0, 1.0)).collect();
    y.push((1.0 - y.iter().sum::<f64>()).max(0.0));
    let m = props.iter().map(|p| p.molar_mass).collect();
    Some((y, m, props))
}

/// The material of a run with variable density: the surroundings' density (and, for a gas
/// mixture, its viscosity and specific heat) at the reference temperature, which become the
/// reference density of the pressure and the buoyancy. Other density models keep the material.
pub fn reference_material(phys: &Continuum, mat: Material) -> Result<Material, String> {
    let t = reference_temperature(phys);
    match &phys.density {
        DensityModel::IdealGas { reference_pressure } => {
            let Some(s) = &phys.species else { return Ok(mat) };
            if let Some(p) = s.problem() {
                return Err(p);
            }
            let (y, m, props) = surroundings(s).ok_or("a gas of the mixture has no properties")?;
            let rho = mix::ideal_gas_density(*reference_pressure, mix::mixture_molar_mass(&y, &m), t);
            let mu: Vec<f64> = props.iter().map(|p| p.viscosity_at(t)).collect();
            let viscosity = mix::wilke_viscosity(&mix::mole_fractions(&y, &m), &mu, &m);
            let cp: f64 = y.iter().zip(&props).map(|(y, p)| y * p.specific_heat).sum();
            if !(rho.is_finite() && rho > 0.0 && viscosity.is_finite() && viscosity > 0.0) {
                return Err(format!("the surroundings' gas has density {rho} kg/m³ at {t} K: check the reference pressure and temperature"));
            }
            Ok(Material { density: rho, viscosity, thermal: mat.thermal.map(|th| ThermalProperties { specific_heat: cp, ..th }), sutherland: None, ..mat })
        }
        DensityModel::Polynomial { coefficients } => {
            let rho = DensityModel::polynomial(coefficients, t);
            if !(rho.is_finite() && rho > 0.0) {
                return Err(format!("the density polynomial gives {rho} kg/m³ at the reference temperature {t} K"));
            }
            Ok(Material { density: rho, ..mat })
        }
        DensityModel::Constant | DensityModel::Boussinesq => Ok(mat),
    }
}

/// Build the gases, the density model, the release zones and the inlets' mass flows of
/// physics `phys` into `flow`, after its temperature and passive scalars
/// (`boundaries`: the case boundary of every mesh patch; `mat` from [`reference_material`]).
/// `overset`: the run is on overset meshes. Returns the mixture's run state, or None for a
/// single fluid of constant (or Boussinesq) density.
pub fn build(flow: &mut Simple, phys: &Continuum, mat: &Material, boundaries: &[(String, Boundary)], pnode: &str, overset: bool) -> Result<Option<GasRun>, SolverError> {
    let snode = format!("{pnode}/species");
    let dnode = format!("{pnode}/density");
    let species = mixture(phys);
    if let Some(p) = species.as_ref().and_then(|s| s.problem()) {
        return Err(err(p, &snode, "fix the gases of the physics"));
    }
    if let Some(p) = phys.density.problem() {
        return Err(err(p, &dnode, "fix the density model"));
    }
    let temperature = phys.energy.as_ref().and_then(|_| flow.scalar_index("T"));
    let t_ref = reference_temperature(phys);
    // one mass fraction per gas besides the carrier
    let mut gases = Vec::new();
    for c in species.iter().flat_map(|s| s.components.iter()) {
        let props = c.props().ok_or_else(|| err(format!("gas {} has no properties", c.gas), &snode, "give the gas its properties"))?;
        let label = c.label();
        let mut spec = ScalarSpec::passive(&format!("{label} mass fraction"), c.diffusivity.value, c.initial);
        spec.turbulent_number = species.as_ref().map_or(mix::SCHMIDT_T, |s| s.turbulent_schmidt);
        spec.bounds = Some((0.0, 1.0));
        let mut backflow = Vec::new();
        for (patch, b) in boundaries {
            let given = b.species.iter().find(|g| c.is(&g.gas)).map(|g| g.mass_fraction);
            match (&b.kind, given) {
                (BoundaryKind::Outlet { .. }, y) => backflow.push((patch.clone(), y.unwrap_or(c.initial))),
                (_, Some(y)) => spec = spec.bc(patch, ScalarBc::Value(y)),
                (_, None) => {}
            }
        }
        let i = flow.add_scalar(spec).map_err(|e| err(e, &snode, "check the gases' names"))?;
        for (patch, y) in backflow {
            flow.set_scalar_backflow(i, &patch, y).map_err(|e| err(e, &snode, "check the boundaries"))?;
        }
        gases.push(RunGas { scalar: i, label, props });
    }
    // release zones
    let mut releases = Vec::new();
    for z in species.iter().flat_map(|s| s.releases.iter()) {
        let rnode = format!("{snode}/releases/{}", z.name);
        let scalar = gases
            .iter()
            .zip(species.as_ref().map(|s| &s.components[..]).unwrap_or(&[]))
            .find(|(_, c)| c.is(&z.gas))
            .map(|(g, _)| g.scalar)
            .ok_or_else(|| err(format!("release {} releases {}, which is not in the mixture", z.name, z.gas), &rnode, "add the gas to the mixture"))?;
        let cells = crate::sources::cells_in(&flow.m, &z.shape);
        if cells.is_empty() {
            return Err(err(format!("release zone {} holds no cell centre", z.name), &rnode, "make the zone larger or refine the mesh in it"));
        }
        let vol = flow.m.mesh.cell_volumes();
        let volume = cells.iter().map(|&c| vol[c]).sum();
        releases.push(Release { scalar, cells, volume, zone: z.clone() });
    }
    // the density model
    let gravity = phys.gravity;
    let mut density = None;
    match &phys.density {
        // a material whose density follows its law of the temperature
        DensityModel::Constant => density = crate::properties::density_law(&flow.m, phys, mat, temperature, overset),
        DensityModel::Boussinesq => {
            if let Some(g) = gravity {
                let mut terms = flow.buoyancy.take().map(|b| b.terms).unwrap_or_default();
                // the temperature's buoyancy, even when the energy equation does not ask for it
                if let (Some(t), Some(th)) = (temperature, mat.thermal) {
                    if !terms.iter().any(|b| b.scalar == t) {
                        terms.push(BuoyancyTerm { scalar: t, beta: th.expansion, reference: t_ref });
                    }
                }
                // each gas's, from its molar mass against the surroundings'
                if let Some(s) = &species {
                    let y0: Vec<f64> = s.components.iter().map(|c| c.initial).collect();
                    let beta = s.expansion(&y0).ok_or_else(|| err("a gas of the mixture has no molar mass", &snode, "give the gas its properties"))?;
                    for ((g, c), b) in gases.iter().zip(&s.components).zip(beta) {
                        terms.push(BuoyancyTerm { scalar: g.scalar, beta: b, reference: c.initial });
                    }
                }
                if !terms.is_empty() {
                    flow.set_buoyancy(Buoyancy { gravity: g, terms }).map_err(|e| err(e, &dnode, "check the physics"))?;
                }
            }
        }
        DensityModel::IdealGas { reference_pressure } => {
            let temperature = temperature.map_or(Temperature::Constant(t_ref), Temperature::Scalar);
            let (law_gases, viscosity) = match &species {
                Some(s) => {
                    let mut v: Vec<Gas> = gases.iter().map(|g| Gas { scalar: Some(g.scalar), props: g.props }).collect();
                    v.push(Gas { scalar: None, props: s.carrier_props().ok_or_else(|| err("the carrier gas has no properties", &snode, "give the carrier gas its properties"))? });
                    (v, ViscosityLaw::Wilke)
                }
                // one gas, with the molar mass that gives the material's density at the reference
                // temperature
                None => {
                    let m = mat.density * fluidcraft_case::gas::R_UNIVERSAL * t_ref / reference_pressure;
                    let props = GasProperties {
                        molar_mass: m,
                        specific_heat: mat.thermal.map_or(1005.0, |t| t.specific_heat),
                        viscosity: mat.viscosity,
                        diffusion_volume: 0.0,
                        flammability: None,
                    };
                    (vec![Gas { scalar: None, props }], ViscosityLaw::Gas(mat.viscosity_law()))
                }
            };
            let law = Law::IdealGas { pressure: *reference_pressure, temperature, gases: law_gases };
            density = Some(VariableDensity::new(&flow.m, law, viscosity, mat.density, gravity));
        }
        DensityModel::Polynomial { coefficients } => {
            let t = temperature.ok_or_else(|| err("the density polynomial follows the temperature: switch the energy equation on", &dnode, "switch heat on in the physics"))?;
            let law = Law::Polynomial { temperature: t, coefficients: coefficients.clone() };
            density = Some(VariableDensity::new(&flow.m, law, ViscosityLaw::Constant(mat.viscosity), mat.density, gravity));
        }
    }
    if let Some(d) = density.as_mut() {
        if overset {
            return Err(err("variable density does not work on overset meshes yet", &dnode, "use constant or Boussinesq density"));
        }
        // the variable density carries the buoyancy of the temperature and the gases itself
        flow.buoyancy = None;
        d.relax = if phys.time == Time::Transient { 1.0 } else { STEADY_DENSITY_RELAX };
        d.update(&flow.m, &flow.scalars, 1.0);
    }
    set_mass_flows(flow, boundaries, density.as_ref(), mat.density, pnode)?;
    if let Some(d) = density {
        flow.enable_variable_density(d).map_err(|e| err(e, &dnode, "check the temperatures and the gases"))?;
    }
    if species.is_none() && !phys.density.is_variable() {
        return Ok(None);
    }
    let run = GasRun { gases, carrier: species.as_ref().and_then(|s| s.carrier_props()), releases, rho_ref: mat.density, steady: phys.time != Time::Transient };
    run.set_releases(flow, 0.0, 0.0);
    Ok(Some(run))
}

/// Give every inlet with a mass flow the speed that carries it: its velocity (direction and
/// profile as set) scaled so that Σ ρ_b u·n A over its faces is the mass flow, with the
/// boundary density of `density` (the reference density `rho_ref` everywhere without it).
fn set_mass_flows(flow: &mut Simple, boundaries: &[(String, Boundary)], density: Option<&VariableDensity>, rho_ref: f64, pnode: &str) -> Result<(), SolverError> {
    let ni = flow.m.n_internal();
    for (patch, b) in boundaries {
        let (Some(mdot), BoundaryKind::Inlet { .. }) = (b.mass_flow, &b.kind) else { continue };
        let Some(p) = flow.m.mesh.patch(patch) else { continue };
        let faces: Vec<usize> = p.faces().collect();
        let sf = flow.m.mesh.face_areas().to_vec();
        let u = |flow: &Simple, f: usize| [0, 1, 2].map(|i| flow.u[i].boundary[f - ni]);
        // the mass flow over the reference density that the velocity carries now, m³/s
        let r = |f: usize| density.map_or(1.0, |d| d.boundary[f - ni]);
        let now: f64 = faces.iter().map(|&f| -r(f) * dot(u(flow, f), sf[f])).sum();
        if now.is_nan() || now <= 0.0 {
            return Err(err(
                format!("inlet {}: its velocity does not point into the domain, so it cannot carry a mass flow", b.name),
                &format!("{pnode}/boundaries/{}", b.name),
                "give the inlet a direction into the domain",
            ));
        }
        let k = mdot / (rho_ref * now);
        for &f in &faces {
            for c in flow.u.iter_mut() {
                c.boundary[f - ni] *= k;
            }
            flow.flux[f] = dot(u(flow, f), sf[f]);
        }
    }
    Ok(())
}

impl GasRun {
    /// The units of the gases' mass fractions, for the solver's field list.
    pub fn units(&self) -> Vec<(String, String)> {
        self.gases.iter().map(|g| (format!("{} mass fraction", g.label), "kg/kg".to_string())).collect()
    }

    /// Switch the release zones on and off for a time step from `t0` to `t1` s (a steady run:
    /// all on): each releases its mass flow times the share of the step it is active in.
    pub fn set_releases(&self, flow: &mut Simple, t0: f64, t1: f64) {
        let n = flow.m.n_cells();
        let mut mass = vec![0.0; n];
        let mut gas: Vec<Option<Vec<f64>>> = vec![None; flow.scalars.len()];
        for r in &self.releases {
            let share = if self.steady {
                1.0
            } else {
                let end = r.zone.duration.map_or(f64::INFINITY, |d| r.zone.start + d);
                ((t1.min(end) - t0.max(r.zone.start)) / (t1 - t0)).clamp(0.0, 1.0)
            };
            if share <= 0.0 || !share.is_finite() {
                continue;
            }
            // kg/(m³ s) over the reference density
            let s = share * r.zone.mass_flow / (self.rho_ref * r.volume);
            let src = gas[r.scalar].get_or_insert_with(|| vec![0.0; n]);
            for &c in &r.cells {
                mass[c] += s;
                src[c] += s;
            }
        }
        if let Some(d) = flow.density.as_mut() {
            d.mass_source = mass;
        }
        for g in &self.gases {
            flow.scalars[g.scalar].cell_source = gas[g.scalar].take();
        }
    }

    /// Mass fractions of the gases and then the carrier in cell `c`.
    fn mass_fractions(&self, flow: &Simple, c: usize) -> Vec<f64> {
        let mut y: Vec<f64> = self.gases.iter().map(|g| flow.scalars[g.scalar].field.cells[c].clamp(0.0, 1.0)).collect();
        y.push((1.0 - y.iter().sum::<f64>()).max(0.0));
        y
    }

    /// Fields for scenes and reports: each gas's mole fraction, ppm and vol-%; the density;
    /// the mixture's specific heat and viscosity; and with flammable gases the fraction of the
    /// lower flammability limit and the flammable cloud (1 inside, 0 outside).
    pub fn fields(&self, flow: &Simple) -> Vec<(FieldInfo, Vec<f64>)> {
        let info = |name: String, unit: &str| FieldInfo { name, unit: unit.into(), components: 1 };
        let n = flow.m.n_cells();
        let mut out = Vec::new();
        if let (Some(carrier), false) = (self.carrier, self.gases.is_empty()) {
            let mut props: Vec<GasProperties> = self.gases.iter().map(|g| g.props).collect();
            props.push(carrier);
            let m: Vec<f64> = props.iter().map(|p| p.molar_mass).collect();
            let x: Vec<Vec<f64>> = (0..n).map(|c| mix::mole_fractions(&self.mass_fractions(flow, c), &m)).collect();
            for (k, g) in self.gases.iter().enumerate() {
                out.push((info(format!("{} mole fraction", g.label), "mol/mol"), x.iter().map(|x| x[k]).collect()));
                out.push((info(format!("{} concentration", g.label), "ppm"), x.iter().map(|x| x[k] * 1e6).collect()));
                out.push((info(format!("{} volume percent", g.label), "vol-%"), x.iter().map(|x| x[k] * 100.0).collect()));
            }
            out.push((info("Specific heat".into(), "J/(kg·K)"), (0..n).map(|c| self.mass_fractions(flow, c).iter().zip(&props).map(|(y, p)| y * p.specific_heat).sum()).collect()));
            let fuels: Vec<(usize, [f64; 2])> = self.gases.iter().enumerate().filter_map(|(k, g)| g.props.flammability.map(|l| (k, l))).collect();
            if !fuels.is_empty() {
                let fuel = |c: usize| fuels.iter().map(|&(k, l)| (x[c][k], l)).collect::<Vec<_>>();
                out.push((info("Fraction of LFL".into(), ""), (0..n).map(|c| mix::fraction_of_lfl(&fuel(c))).collect()));
                out.push((info("Flammable cloud".into(), ""), (0..n).map(|c| if mix::flammable(&fuel(c)) { 1.0 } else { 0.0 }).collect()));
            }
        }
        if let Some(d) = &flow.density {
            out.push((info("Density".into(), "kg/m³"), d.density()));
            if !matches!(d.viscosity, ViscosityLaw::Constant(_)) {
                out.push((info("Viscosity".into(), "Pa·s"), d.mu.iter().map(|m| m * d.rho_ref).collect()));
            }
        }
        out
    }

    /// Write the density state (the cells' density, its old levels and the mass fluxes).
    pub fn save(&self, flow: &Simple, w: &mut Writer) {
        let Some(d) = &flow.density else { return };
        w.f64s("density.r", &d.cells);
        w.f64s("density.mass_flux", &d.mass_flux);
        if let Some(o) = &d.old {
            w.f64s("density.old", o);
        }
        if let Some(o) = &d.old_old {
            w.f64s("density.old_old", o);
        }
    }

    /// Read what [`GasRun::save`] wrote, after the scalars and fluxes are back (a checkpoint
    /// without it starts the density from the scalars).
    pub fn load(&self, flow: &mut Simple, r: &mut Reader) -> Result<(), CheckpointError> {
        let (m, scalars, flux) = (&flow.m, &flow.scalars, &flow.flux);
        let Some(d) = flow.density.as_mut() else { return Ok(()) };
        d.update(m, scalars, 1.0);
        if r.has("density.r") {
            r.f64s_into("density.r", &mut d.cells)?;
            r.f64s_into("density.mass_flux", &mut d.mass_flux)?;
            d.old = if r.has("density.old") { Some(r.f64s("density.old")?) } else { None };
            d.old_old = if r.has("density.old_old") { Some(r.f64s("density.old_old")?) } else { None };
            // the faces follow the cells as in the run
            let ni = m.n_internal();
            let mut faces = crate::ops::interpolate(m, &d.cells);
            faces[ni..].copy_from_slice(&d.boundary);
            d.faces = faces;
        } else {
            d.reset_mass_flux(flux);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simple::{FlowBc, Settings};
    use fluidcraft_case::setup::ZoneShape;
    use fluidcraft_mesh::{block::BlockMesh, PatchKind};

    /// A release that starts and stops between the ends of the time steps releases its mass
    /// flow times its duration in all.
    #[test]
    fn release_shares_follow_the_steps() {
        let mesh = BlockMesh::new_2d(4, 4, [0.0, 0.0], [1.0, 1.0], 0.1).side(2, "floor", PatchKind::Wall).build().unwrap();
        let names = ["xmin", "xmax", "floor", "ymax"];
        let bcs: Vec<(&str, FlowBc)> = names.iter().map(|n| (*n, FlowBc::Wall([0.0; 3]))).collect();
        let mut flow = Simple::new(crate::FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
        let i = flow.add_scalar(ScalarSpec::passive("CO2 mass fraction", 1e-5, 0.0)).unwrap();
        let zone =
            ReleaseZone { name: "Puff".into(), gas: "co2".into(), mass_flow: 0.5, shape: ZoneShape::Box { min: [0.0; 3], max: [0.5, 0.5, 1.0] }, start: 0.1, duration: Some(0.2) };
        let cells = crate::sources::cells_in(&flow.m, &zone.shape);
        let vol = flow.m.mesh.cell_volumes().to_vec();
        let volume: f64 = cells.iter().map(|&c| vol[c]).sum();
        assert_eq!(cells.len(), 4);
        let props = fluidcraft_case::species::library_gas("co2").unwrap().properties;
        let run = GasRun {
            gases: vec![RunGas { scalar: i, label: "CO2".into(), props }],
            carrier: None,
            releases: vec![Release { scalar: i, cells, volume, zone }],
            rho_ref: 1.2,
            steady: false,
        };
        let mut total = 0.0;
        for k in 0..6 {
            let (t0, t1) = (0.08 * k as f64, 0.08 * (k + 1) as f64);
            run.set_releases(&mut flow, t0, t1);
            let src = flow.scalars[i].cell_source.clone().unwrap_or_default();
            total += src.iter().zip(&vol).map(|(s, v)| s * v).sum::<f64>() * 1.2 * (t1 - t0);
        }
        assert!((total - 0.1).abs() < 1e-12, "{total}");
    }
}
