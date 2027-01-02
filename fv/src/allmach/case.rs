// SPDX-License-Identifier: AGPL-3.0-or-later
//! The compressible gas of the pressure-based solver, as the case describes it: an ideal gas
//! ([`EquationOfState::IdealGas`](fluidcraft_case::setup::EquationOfState)) on the finite-volume
//! solver [`crate::solver::FvSolver`], for flow from Mach 0 to about 0.8.
//!
//! What the case gives and what the solver makes of it:
//!
//! * **The gas.** R from the molar mass, c_p from the material, γ = c_p/(c_p − R) (air: 1.4), the
//!   viscosity from the material's law of the temperature (Sutherland's law for air), the
//!   conduction from it at a constant Prandtl number.
//! * **The reference state.** The pressures of the case (boundaries, initial pressure, the
//!   Pressure field) are relative to the physics' reference pressure P_ref (sea-level air:
//!   101 325 Pa), so the absolute pressure is P_ref + gauge. The solver's pressure is the gauge
//!   pressure over a reference density ρ_ref = P_ref M/(R_u T_ref), the gas at P_ref and the
//!   starting temperature: that is the scale its equations are written in ([`crate::density`]).
//!   The density of every cell follows from its absolute pressure and its temperature.
//! * **Heat.** The energy equation is on with the gas (the case switches it on itself): the
//!   temperature is a transported field with the pressure work and the viscous heating of the
//!   gas ([`crate::allmach`]). Inlets bring the starting temperature unless their thermal
//!   condition sets another; walls are adiabatic unless they hold a temperature or a heat flux.
//! * **Turbulence.** Laminar, or k-ω SST on a mesh that resolves the wall layer (the wall
//!   treatment of the physics decides); the model transports k and ω without the density
//!   (kinematically), and takes the molecular viscosity of every cell and wall face from the gas
//!   ([`crate::local_viscosity`]).
//! * **Relaxation.** A steady run takes SIMPLEC with the velocity's under-relaxation of any other flow
//!   (0.6) and the pressure as it is (1.0 on hexahedra). The gas settles at Mach 0.8 with it because
//!   the pressure takes the velocity's step in pseudo-time and the inlets do not feed the sound waves
//!   ([`crate::density`]).
//!
//! Shock waves are not captured: the energy equation is not the conservative one a shock needs (the
//! advisor warns from Mach 0.7, and the density-based solver captures them). What else this version
//! does not do yet is refused with the reason and the way out ([`fluidcraft_case::left_out`], which
//! the check of the case says before the run, and [`check_boundary`]):
//! total-pressure and flow-rate inlets, the far-field condition, gravity, mixtures and the other
//! physics that need a variable density of their own, conducting solids, zones, periodic pairs and
//! mesh interfaces, and the turbulence models other than k-ω SST.

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

use crate::density::{Compressible, Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use crate::field::ScalarField;
use crate::simple::Simple;
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::gas::{total_pressure_ratio, Viscosity, R_UNIVERSAL};
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Material, Region, Setup};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::species::GasProperties;
use fluidcraft_case::NodePath;

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// The gas of a physics, with what the solver's equations need of it.
#[derive(Clone, Debug)]
pub struct GasPlan {
    /// The molar mass M, kg/mol.
    pub molar_mass: f64,
    /// The gas constant R = R_u/M, J/(kg K).
    pub gas_constant: f64,
    /// The specific heat at constant pressure, J/(kg K).
    pub specific_heat: f64,
    /// The Prandtl number of the laminar conduction.
    pub prandtl: f64,
    /// The absolute pressure the case's pressures are relative to, Pa.
    pub reference_pressure: f64,
    /// The temperature the reference density belongs to (the physics' starting temperature), K.
    pub reference_temperature: f64,
    /// The law of the laminar viscosity.
    pub viscosity: Viscosity,
    /// The reference density P_ref M/(R_u T_ref), kg/m³.
    pub rho_ref: f64,
}

impl GasPlan {
    /// The ratio of specific heats c_p/(c_p − R).
    pub fn gamma(&self) -> f64 {
        self.specific_heat / (self.specific_heat - self.gas_constant)
    }

    /// The material of the run: the gas at the reference state (its density, its viscosity at the
    /// reference temperature), which become the scale of the pressure and the reference of the
    /// turbulence models' start.
    pub fn reference_material(&self, mat: Material) -> Material {
        Material { density: self.rho_ref, viscosity: self.viscosity.at(self.reference_temperature), ..mat }
    }
}

/// The ideal gas of physics `phys` for the pressure-based solver, with the reasons it cannot be
/// run laid out for what this version leaves out. `None` for a physics of constant density.
/// `mat` is the physics' material as the case has it; `region` the region the run solves.
pub fn plan(setup: &Setup, phys: &Continuum, mat: &Material, region: &Region, pnode: &str) -> Result<Option<GasPlan>, SolverError> {
    let Some(gas) = setup.gas(phys) else { return Ok(None) };
    let gas = gas.map_err(|e| err(e, pnode, "check the molar mass of the ideal gas and the material's heat properties"))?;
    // what the gas does not run together with yet: the check of the case names all of it, the run stops at the first
    if let Some(i) = fluidcraft_case::left_out::gas_refusals(setup, phys, region).into_iter().next() {
        return Err(SolverError { node: Some(i.node), hint: i.hint, fix: i.fix, ..SolverError::new(i.message) });
    }
    let Some(energy) = &phys.energy else {
        return Err(err(
            format!("physics {} is an ideal gas, whose density follows its temperature, so the energy equation must be on", phys.name),
            pnode,
            "switch heat on in the physics",
        ));
    };
    let cp = mat.thermal.map(|t| t.specific_heat).unwrap_or(gas.gas_constant * gas.gamma / (gas.gamma - 1.0));
    let reference_pressure = phys.equation_of_state.reference_pressure();
    let reference_temperature = energy.initial_temperature;
    let molar_mass = R_UNIVERSAL / gas.gas_constant;
    let rho_ref = reference_pressure / (gas.gas_constant * reference_temperature);
    if !(rho_ref.is_finite() && rho_ref > 0.0) {
        return Err(err(
            format!("the gas has the density {rho_ref} kg/m³ at {reference_pressure} Pa and {reference_temperature} K"),
            pnode,
            "check the reference pressure and the starting temperature of the physics (kelvin, above zero)",
        ));
    }
    let viscosity = mat.viscosity_law();
    let mu = viscosity.at(reference_temperature);
    if !(mu.is_finite() && mu > 0.0) {
        return Err(err(
            format!("the viscosity of {} at {reference_temperature} K is {mu} Pa·s", mat.name),
            pnode,
            "check the material's viscosity and its law of the temperature",
        ));
    }
    Ok(Some(GasPlan {
        molar_mass,
        gas_constant: gas.gas_constant,
        specific_heat: cp,
        prandtl: mat.prandtl().filter(|p| p.is_finite() && *p > 0.0).unwrap_or(0.71),
        reference_pressure,
        reference_temperature,
        viscosity,
        rho_ref,
    }))
}

/// Refuse a boundary the gas does not take in this version, with the way out.
pub fn check_boundary(b: &Boundary, bnode: &str) -> Result<(), SolverError> {
    let kind = |what: &str, way_out: &str| err(format!("boundary {}: {what}", b.name), bnode, way_out);
    match &b.kind {
        BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } => Err(kind(
            "a flow-rate inlet takes the density as it is at the reference state, and the density of a gas changes with its pressure and temperature",
            "use a velocity inlet (the speed is the mass flow over the gas's density and the area)",
        )),
        BoundaryKind::TotalPressureInlet { .. } => Err(kind(
            "a total-pressure inlet is the incompressible Bernoulli relation, which a gas at these speeds does not follow",
            "use a velocity inlet with the gas's speed and temperature, and a pressure outlet",
        )),
        BoundaryKind::FreeStream { .. } => Err(kind(
            "the far-field (free-stream) condition of a gas is for the density-based solver",
            "use a velocity inlet and a pressure outlet, or choose the density-based solver",
        )),
        BoundaryKind::Outflow { .. } => Err(kind("an outflow boundary splits the flow by its volume, and a gas needs its mass", "use a pressure outlet")),
        BoundaryKind::Inlet { .. } if b.mass_flow.is_some() => {
            Err(kind("an inlet with a mass flow takes the density at the reference state", "use the speed of the inlet and its temperature"))
        }
        BoundaryKind::Outlet { .. } if b.target_mass_flow.is_some() => {
            Err(kind("a target mass flow at the outlet takes the density at the reference state", "set the outlet's pressure"))
        }
        _ => Ok(()),
    }
}

/// Build the compressible gas into `flow`, after its temperature scalar and its starting
/// pressure: the density from the absolute pressure and the temperature, the pressure
/// equation's compressibility, the pressure work and the viscous heating of the energy equation.
///
/// The relaxation is that of any other flow. A steady gas had 0.9 for the velocity until 2026-12-26, whatever the mesh. It had
/// been tried on boxes: in a straight duct and a nozzle of tetrahedra or prisms the flow was lost.
pub fn build(flow: &mut Simple, plan: &GasPlan, pnode: &str) -> Result<(), SolverError> {
    let t = flow.scalar_index("T").ok_or_else(|| err("an ideal gas needs its temperature: the energy equation is off", pnode, "switch heat on in the physics"))?;
    let props = GasProperties {
        molar_mass: plan.molar_mass,
        specific_heat: plan.specific_heat,
        viscosity: plan.viscosity.at(plan.reference_temperature),
        diffusion_volume: 0.0,
        flammability: None,
    };
    let law = Law::IdealGas { pressure: plan.reference_pressure, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props }] };
    let density = VariableDensity::new(&flow.m, law, ViscosityLaw::Gas(plan.viscosity), plan.rho_ref, None);
    flow.enable_variable_density(density).map_err(|e| err(e, pnode, "check the temperatures of the boundaries and the starting temperature"))?;
    flow.enable_compressible(Compressible::new(plan.specific_heat, plan.prandtl)).map_err(|e| err(e, pnode, "check the gas's heat properties"))?;
    Ok(())
}

/// The fields of the gas for the field list: the density, what its state makes ([`state`]) and the viscosity. Empty without a
/// compressible gas.
pub fn fields(flow: &Simple) -> Vec<(FieldInfo, Vec<f64>)> {
    let (Some(d), Some(made)) = (&flow.density, state(flow, |f| &f.cells)) else { return vec![] };
    let mut v = vec![(info("Density", "kg/m³"), d.cells.iter().map(|r| r * d.rho_ref).collect())];
    v.extend(made);
    v.push((info("Viscosity", "Pa·s"), d.mu.iter().map(|m| m * d.rho_ref).collect()));
    v
}

/// The same on the boundary faces, for the reports there: what the gas's state makes of the values on them. Empty without a
/// compressible gas.
pub fn face_fields(flow: &Simple) -> Vec<(FieldInfo, Vec<f64>)> {
    state(flow, |f| &f.boundary).unwrap_or_default()
}

fn info(name: &str, unit: &str) -> FieldInfo {
    FieldInfo { name: name.into(), unit: unit.into(), components: 1 }
}

/// What the pressure, the temperature and the speed of the gas make together where `at` reads them (in the cells, or on the
/// boundary faces): the absolute pressure, the Mach number, the total temperature, and the total pressure. That one is measured
/// from the reference pressure, as the pressure is, so that a coefficient of it and a loss between two sections are those of the
/// other solvers; the absolute total pressure is measured from vacuum. `None` without a compressible gas.
fn state(flow: &Simple, at: fn(&ScalarField) -> &[f64]) -> Option<Vec<(FieldInfo, Vec<f64>)>> {
    let d = flow.density.as_ref()?;
    let (Law::IdealGas { pressure: p_ref, temperature: Temperature::Scalar(ti), gases }, Some(c)) = (&d.law, d.compressible) else { return None };
    let r = R_UNIVERSAL / gases.first().map_or(0.028_964_7, |g| g.props.molar_mass);
    let gamma = c.cp / (c.cp - r);
    let (p, temp, u) = (at(&flow.p), at(&flow.scalars[*ti].field), [0, 1, 2].map(|k| at(&flow.u[k])));
    let speed2 = |i: usize| u.iter().map(|u| u[i].powi(2)).sum::<f64>();
    let absolute: Vec<f64> = p.iter().map(|p| p_ref + d.rho_ref * p).collect();
    let mach: Vec<f64> = (0..p.len()).map(|i| (speed2(i) / (gamma * r * temp[i].max(1.0))).sqrt()).collect();
    let total_t: Vec<f64> = (0..p.len()).map(|i| temp[i] + speed2(i) / (2.0 * c.cp)).collect();
    let total_p: Vec<f64> = absolute.iter().zip(&mach).map(|(p, m)| p * total_pressure_ratio(gamma, *m)).collect();
    Some(vec![
        (info("Absolute pressure", "Pa"), absolute),
        (info("Mach number", ""), mach),
        (info("Total temperature", "K"), total_t),
        (info("Total pressure", "Pa"), total_p.iter().map(|p| p - p_ref).collect()),
        (info("Absolute total pressure", "Pa"), total_p),
    ])
}
