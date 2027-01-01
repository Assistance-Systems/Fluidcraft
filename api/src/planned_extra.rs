// SPDX-License-Identifier: AGPL-3.0-or-later
//! The fields a run gives that the case itself names or switches on, before it has run: the
//! passive scalars, the gas mixtures and the compressible gas of the pressure-based solver, the
//! cavitation fields of the free-surface solver, and what the fluid of a lattice Boltzmann run
//! carries. [`crate::scenes::planned_fields`] lists what a solver always writes by its own names;
//! these names come from the case ("Dye", "H2 mass fraction"), so they are owned strings, and
//! [`crate::scenes::catalog`] joins the two lists. The pickers of scenes and exports, field
//! functions and the checks of reports (`report.add`, `object.set`, `report.probe_set`) read
//! the catalog, so a report on one of these fields is accepted before the first run.
//!
//! Each list follows the gate of the solver that writes the field: `fluidcraft_fv::solver`
//! (passive scalars), `fluidcraft_fv::species` (gases), `fluidcraft_fv::allmach` (a gas that is
//! compressed) and `fluidcraft_fv::vof::run` (cavitation), which `api::fv` picks by the first
//! region's physics. A name listed here that a
//! run does not write would be a field a picker offers and a report then cannot read, so
//! `tests/planned_scalars.rs` runs each case and compares the lists with the run's own fields,
//! names and units.

use fluidcraft::case::{Case, SolverMethod};
use fluidcraft_case::setup::{Continuum, Phases};
use fluidcraft_case::species::DensityModel;
use fluidcraft_post::FieldKind;

/// A field a run will give: its name, unit and kind.
pub type PlannedField = (String, String, FieldKind);

fn scalar(name: impl Into<String>, unit: &str) -> PlannedField {
    (name.into(), unit.to_string(), FieldKind::Scalar)
}

/// The fields of a run of `case` that depend on what its first region's physics holds (the run
/// solves the first region), besides [`crate::scenes::planned_fields`]. None for what the solver
/// does not carry: the density-based solver has no scalars or gases, the Eulerian solver takes
/// neither, and a free surface takes no gases or scalars.
pub fn extra_fields(case: &Case) -> Vec<PlannedField> {
    let Some(p) = case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics)) else { return vec![] };
    match case.solver.method {
        SolverMethod::FvRans { .. } => match p.phases {
            Phases::FreeSurface { .. } => cavitation_fields(p),
            Phases::Single { .. } if p.eulerian.is_none() => {
                let mut v = scalar_and_gas_fields(p);
                v.extend(compressible_fields(case, p));
                v
            }
            Phases::Single { .. } => vec![],
        },
        // every density-based run writes it (a free surface runs on the two-phase solver whatever the method says)
        SolverMethod::FvDensity { .. } if !p.free_surface() => vec![scalar("Absolute total pressure", "Pa")],
        SolverMethod::Lbm { .. } => case.carried_on_lattice().shown().into_iter().map(|(_, name, unit)| scalar(name, unit)).collect(),
        _ => vec![],
    }
}

/// The fields of a gas that lets itself be compressed on the pressure-based solver (`fluidcraft_fv::allmach`): its density
/// and viscosity, and what its pressure, temperature and speed make.
fn compressible_fields(case: &Case, p: &Continuum) -> Vec<PlannedField> {
    if !case.setup.gas(p).is_some_and(|g| g.is_ok()) {
        return vec![];
    }
    vec![
        scalar("Density", "kg/m³"),
        scalar("Absolute pressure", "Pa"),
        scalar("Mach number", ""),
        scalar("Total temperature", "K"),
        scalar("Total pressure", "Pa"),
        scalar("Absolute total pressure", "Pa"),
        scalar("Viscosity", "Pa·s"),
    ]
}

/// The fields of cavitation, which the two-phase solver writes with the model: the vapour (1 − α)
/// and the rate it forms at, and the absolute pressure the model works with.
fn cavitation_fields(p: &Continuum) -> Vec<PlannedField> {
    if p.cavitation.is_none() {
        return vec![];
    }
    vec![scalar("Vapour fraction", ""), scalar("Mass transfer rate", "kg/(m³·s)"), scalar("Absolute pressure", "Pa")]
}

/// The pressure-based solver's passive scalars, the gases of a mixture and the density that
/// follows temperature and composition, in the order the solver writes them.
fn scalar_and_gas_fields(p: &Continuum) -> Vec<PlannedField> {
    let mut v: Vec<PlannedField> = p.scalars.iter().filter(|s| !s.name.is_empty()).map(|s| scalar(s.name.clone(), &s.unit)).collect();
    // a gas of the mixture is a transported mass fraction; a gas without properties stops the run
    let gases: Vec<_> = p.species.iter().flat_map(|s| s.components.iter()).filter_map(|c| Some((c.label(), c.props()?))).collect();
    v.extend(gases.iter().map(|(label, _)| scalar(format!("{label} mass fraction"), "kg/kg")));
    // the gas fields need a carrier whose properties are known and a gas besides it
    if p.species.as_ref().is_some_and(|s| s.carrier_props().is_some()) && !gases.is_empty() {
        for (label, _) in &gases {
            v.extend([scalar(format!("{label} mole fraction"), "mol/mol"), scalar(format!("{label} concentration"), "ppm"), scalar(format!("{label} volume percent"), "vol-%")]);
        }
        v.push(scalar("Specific heat", "J/(kg·K)"));
        if gases.iter().any(|(_, g)| g.flammability.is_some()) {
            v.extend([scalar("Fraction of LFL", ""), scalar("Flammable cloud", "")]);
        }
    }
    // a density that varies is a field of the run; an ideal gas's viscosity varies with it
    match &p.density {
        DensityModel::IdealGas { .. } => v.extend([scalar("Density", "kg/m³"), scalar("Viscosity", "Pa·s")]),
        // (the polynomial follows the temperature: without heat the run does not start)
        DensityModel::Polynomial { .. } if p.energy.is_some() => v.push(scalar("Density", "kg/m³")),
        _ => {}
    }
    v
}
