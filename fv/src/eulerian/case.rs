// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Eulerian multiphase model of a case's physics as a run: [`eulerian_run`] builds the
//! [`TwoFluid`] solver from the case ([`fluidcraft_case::eulerian`]) and [`EulerianRun`] drives it
//! through the shared solver contract, so the run engine, Studio, the MCP server, reports and
//! checkpoints work with it as with the other solvers.
//!
//! * Boundaries bind by name as for the other finite-volume solvers (a mesh patch takes the case
//!   boundary that lists it among its surfaces, or has its name; a part's surface that no
//!   boundary takes is a no-slip wall). Inlets bring the continuous phase at their velocity and
//!   each dispersed phase at the fraction and velocity of their phase condition (unlisted: the
//!   phase's starting fraction at the continuous phase's velocity); outlets hold the pressure,
//!   and what flows back carries the starting fraction (or the outlet's phase condition);
//!   no-slip walls hold the continuous phase and let the dispersed phase slide (as the model
//!   says); slip walls and symmetry planes hold neither; a wall or symmetry plane with a
//!   degassing condition lets the dispersed phase out.
//! * Fields: each phase's volume fraction and velocity ("Volume fraction of Air", "Velocity of
//!   Water"), "Velocity" (the continuous phase's), "Pressure" (static, with the continuous
//!   phase's hydrostatic pressure from the top of the domain), "Slip velocity", "Interphase drag
//!   force", "Mixture density", and the turbulence's.
//! * Run notes: each phase's mass balance and the hold-up (the volume-averaged dispersed
//!   fraction).

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

use super::{PatchBc, Settings, StepStats, TwoFluid};
use crate::field::ScalarField;
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Checkpointable, Reader, Writer};
use fluidcraft_case::eulerian::{DispersedWall, PairKind, PhaseBc};
use fluidcraft_case::field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
use fluidcraft_case::mixture::Dispersed;
use fluidcraft_case::motion::{RigidBodyState, Transform};
use fluidcraft_case::multiphase::StartRegion;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Initial, InletGiven, InletTurbulence, Phases, Setup, Time, WallTreatment};
use fluidcraft_case::solver::{BodyLoads, OuterInfo, ReportQuantity, ReportSpec, Residual, Sample, Solver, SolverError, StepInfo};
use fluidcraft_case::NodePath;
use fluidcraft_mesh::geom::{cross, dot, norm, scale, sub};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::borrow::Cow;

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// An Eulerian multiphase run of one region.
pub struct EulerianRun {
    pub solver: TwoFluid,
    pub region: String,
    /// The dispersed phase's name and the continuous phase's (its material), as the fields
    /// name them.
    pub dispersed: String,
    pub continuous: String,
    /// What the phases are.
    pub kind: PairKind,
    dt: f64,
    stepped: bool,
    pending: Option<StepStats>,
    steps: usize,
    /// The wall patches of each body, and its centre of gravity.
    body_patches: Vec<Vec<usize>>,
    body_cg: Vec<V3>,
    /// What building the run chose, for the output.
    pub notes: Vec<String>,
}

/// The Eulerian run of region `region` of `setup` on `mesh` (patch names: the case's surface
/// names or boundary names), with notes on what it chose.
pub fn eulerian_run(setup: &Setup, region: &str, mesh: PolyMesh) -> Result<(EulerianRun, Vec<String>), SolverError> {
    let reg = setup.regions.by_name(region).ok_or_else(|| SolverError::new(format!("there is no region called {region}")))?;
    let node = format!("regions/{region}");
    let phys = setup
        .physics
        .by_name(&reg.physics)
        .ok_or_else(|| err(format!("region {region} uses physics {}, which does not exist", reg.physics), &node, "pick a physics for the region"))?;
    let pnode = format!("physics/{}", phys.name);
    let enode = format!("{pnode}/eulerian");
    let Some(model) = &phys.eulerian else {
        return Err(err(format!("physics {} has no Eulerian multiphase model", phys.name), &pnode, "switch it on (eulerian.set)"));
    };
    let material = match &phys.phases {
        Phases::Single { material } => material.clone(),
        Phases::FreeSurface { .. } => {
            return Err(err(
                "the Eulerian model works with one continuous fluid; with a free surface it is not available yet",
                &enode,
                "set the phases to one fluid, or switch the Eulerian model off",
            ))
        }
    };
    let mat = setup.material(&material).ok_or_else(|| err(format!("unknown material {material}"), &pnode, "add the material or pick a built-in one"))?;
    // what the solver does not take yet, each with what to do
    let refuse = |cond: bool, what: &str, hint: &str| if cond { Err(err(what, &enode, hint)) } else { Ok(()) };
    refuse(phys.mixture.is_some(), "this physics has both the mixture and the Eulerian model", "switch one of them off (mixture.set or eulerian.set with null)")?;
    refuse(phys.time != Time::Transient, "the Eulerian model runs in time (transient) only", "set the physics' time to transient")?;
    refuse(!phys.equation_of_state.is_constant_density(), "the Eulerian model runs on the pressure-based solver", "set the density constant")?;
    refuse(!phys.density.is_constant(), "each phase of the Eulerian model has a constant density", "set the density model constant (density.set)")?;
    if let Some(en) = &phys.energy {
        refuse(en.buoyancy, "temperature-driven buoyancy of the continuous phase is not carried with the Eulerian model yet", "switch the buoyancy off (energy.set)")?;
        refuse(en.radiation.is_some(), "thermal radiation is not carried with the Eulerian model", "switch radiation off (energy.set)")?;
    }
    refuse(phys.species.is_some(), "gas mixtures and the Eulerian model together are not available yet", "remove the gases (species.set with null)")?;
    refuse(phys.particles.is_some(), "Lagrangian particles do not ride on the Eulerian model's flow yet", "switch the particles off (particles.set with null)")?;
    refuse(
        !phys.fires.is_empty() || phys.film.is_some() || phys.solar.is_some() || phys.cavitation.is_some() || phys.multiphase.is_some() || !phys.scalars.is_empty(),
        "fires, liquid films, solar loads, cavitation, more free-surface fluids and passive scalars are not available with the Eulerian model yet",
        "remove them, or switch the Eulerian model off",
    )?;
    refuse(mat.non_newtonian.is_some(), "the Eulerian model's continuous phase is a Newtonian fluid", "pick a Newtonian continuous fluid")?;
    refuse(!reg.periodic.is_empty() || !reg.interfaces.is_empty(), "periodic pairs and mesh interfaces are not joined with the Eulerian model yet", "delete them (setup.delete)")?;
    refuse(!reg.zones.is_empty(), "physics zones (porous media, propeller disks, rotating frames) are not available with the Eulerian model yet", "delete the zones")?;
    if setup.bodies.iter().any(|b| matches!(b.motion, fluidcraft_case::setup::BodyMotion::Free { .. })) {
        return Err(err("bodies that move are not coupled to the Eulerian model yet", "bodies", "fix the bodies (motion fixed)"));
    }
    let turbulence_model = match phys.turbulence {
        fluidcraft_case::setup::Turbulence::Laminar => None,
        t if fluidcraft_case::eulerian::turbulence_supported(t) => crate::turbulence::Model::of(t),
        t => return Err(err(format!("the Eulerian model runs laminar, with k-ε or with k-ω, not with {}", t.id()), &pnode, "choose k-ω SST or laminar")),
    };
    // the automatic interaction models as they are for this case
    let mut model = model.clone();
    model.refresh(setup, phys);
    if let Some(p) = model.problem() {
        return Err(err(p, &enode, "fix the Eulerian model's settings (eulerian.set, eulerian.phase, eulerian.interaction)"));
    }
    let phase = model.phases[0].clone();
    let pair = phase.pair(setup, phys).map_err(|e| err(e, &format!("{enode}/{}", phase.name), "check the dispersed phase and the fluid"))?;
    if pair.kind == PairKind::GasInGas {
        return Err(err(format!("{} are bubbles of a gas in a gas, which is not a dispersed flow", phase.name), &enode, "pick a liquid continuous fluid, or drops or particles"));
    }
    let gravity = phys.gravity.unwrap_or([0.0; 3]);
    let mut notes = vec![];
    // heat between the phases: each phase's heat properties
    let heat_props = match &phys.energy {
        None => None,
        Some(en) => {
            let need = |ok: Option<fluidcraft_case::setup::ThermalProperties>, what: &str| {
                ok.ok_or_else(|| {
                    err(
                        format!("heat between the phases needs the specific heat and the conductivity of {what}"),
                        &enode,
                        "give the material heat properties, or set them on the dispersed phase (eulerian.phase with thermal)",
                    )
                })
            };
            let tc = need(mat.thermal, &material)?;
            let td = match &phase.material {
                Dispersed::Bubbles { gas } => {
                    let g = fluidcraft_case::species::library_gas(gas).expect("checked");
                    let mu = g.properties.viscosity_at(en.initial_temperature);
                    phase.thermal.or(Some(fluidcraft_case::setup::ThermalProperties {
                        specific_heat: g.properties.specific_heat,
                        conductivity: mu * g.properties.specific_heat / fluidcraft_case::eulerian_pop::GAS_PRANDTL,
                        expansion: 1.0 / en.initial_temperature,
                    }))
                }
                Dispersed::Material { material: dm } => phase.thermal.or(setup.material(dm).and_then(|m| m.thermal)),
                Dispersed::Particles { .. } => phase.thermal,
            };
            let td = need(td, &phase.name)?;
            Some((en.clone(), tc, td))
        }
    };
    let i = &phase.interaction;
    notes.push(format!(
        "Eulerian multiphase: {} ({}) in {}, {}: drag {}, lift {}, virtual mass {}, turbulent dispersion {}, wall lubrication {}{}",
        phase.name,
        phase.material.label(),
        material,
        pair.kind.label(),
        i.drag.value.label(),
        i.lift.value.label(),
        i.virtual_mass.value,
        i.turbulent_dispersion.value.label(),
        i.wall_lubrication.value.label(),
        if pair.gravity > 0.0 {
            format!(
                "; single {} slip {:.4} m/s, relaxation time {:.3e} s",
                if pair.kind == PairKind::BubblesInLiquid { "bubble" } else { "particle" },
                pair.terminal(),
                pair.relaxation_time()
            )
        } else {
            String::new()
        }
    ));
    // the boundaries of the mesh patches
    let part_surfaces = setup.surfaces();
    let mut bcs: Vec<(String, PatchBc)> = Vec::new();
    let mut inlets: Vec<(String, f64)> = Vec::new();
    let mut thermal_by_patch: Vec<(String, super::thermo::ThermalPatch)> = Vec::new();
    let mut inlet_diameters: Vec<(String, f64)> = Vec::new();
    for patch in mesh.patches() {
        if patch.kind == PatchKind::Empty {
            continue;
        }
        let default_wall = part_surfaces.contains(&patch.name).then(|| Boundary::default_wall(&patch.name));
        let b = reg
            .boundaries
            .iter()
            .find(|b| b.name == patch.name || b.surfaces.contains(&patch.name))
            .or(default_wall.as_ref())
            .ok_or_else(|| err(format!("mesh surface {} has no boundary condition", patch.name), &format!("{node}/boundaries"), "add a boundary that lists this surface"))?;
        let bnode = format!("{node}/{}", b.name);
        if b.motion.is_some() {
            return Err(err(format!("boundary {}: walls that move are not available with the Eulerian model yet", b.name), &bnode, "remove the wall's motion"));
        }
        let inflow = |uc: V3| -> Result<(f64, V3), SolverError> {
            match &b.eulerian {
                Some(PhaseBc::Inflow { phases }) => match phases.iter().find(|p| p.phase == phase.name) {
                    Some(p) => Ok((p.fraction, p.velocity.unwrap_or(uc))),
                    None => Ok((phase.initial, uc)),
                },
                Some(PhaseBc::Degassing) => {
                    Err(err(format!("boundary {} degasses but is not a wall or a symmetry plane", b.name), &bnode, "remove the degassing condition (boundary.eulerian with null)"))
                }
                None => Ok((phase.initial, uc)),
            }
        };
        let degassing = matches!(b.eulerian, Some(PhaseBc::Degassing));
        let bc = match &b.kind {
            BoundaryKind::Inlet { speed, direction, given } => {
                let e = if *given == InletGiven::Normal { crate::solver::inward_normals(&mesh, patch).1 } else { fluidcraft_case::setup::unit(*direction) };
                let Some(e) = e else {
                    return Err(err("the inlet direction is zero", &bnode, "give the inlet a flow direction"));
                };
                let uc = scale(e, *speed);
                let (alpha, ud) = inflow(uc)?;
                inlets.push((patch.name.clone(), speed.abs().max(norm(ud))));
                PatchBc::Inlet { uc, ud, alpha }
            }
            BoundaryKind::Outlet { pressure } => {
                let (alpha, _) = inflow([0.0; 3])?;
                PatchBc::Outlet { pressure: *pressure, alpha }
            }
            BoundaryKind::Wall { slip: false } if degassing => PatchBc::Degassing,
            BoundaryKind::Wall { slip: false } => PatchBc::Wall,
            BoundaryKind::Wall { slip: true } | BoundaryKind::Symmetry if degassing => PatchBc::Degassing,
            BoundaryKind::Wall { slip: true } | BoundaryKind::Symmetry => PatchBc::Slip,
            BoundaryKind::CalmSea { .. } | BoundaryKind::WaveInlet => {
                return Err(err(
                    format!("boundary {}: calm-sea and wave inlet boundaries need the free-surface solver", b.name),
                    &bnode,
                    "use a wall with a degassing condition at the liquid's surface, or an outlet",
                ))
            }
            BoundaryKind::FreeStream { .. } => {
                return Err(err(format!("boundary {}: a free stream needs the density-based solver", b.name), &bnode, "use an inlet and an outlet"));
            }
            BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } | BoundaryKind::TotalPressureInlet { .. } => {
                return Err(err(
                    format!("boundary {}: mass-flow, volume-flow and total-pressure inlets are not available with the Eulerian model yet", b.name),
                    &bnode,
                    "use a velocity inlet with each phase's fraction and velocity",
                ))
            }
            BoundaryKind::Outflow { .. } => {
                return Err(err(format!("boundary {}: a flow-split outlet is for single-phase flow", b.name), &bnode, "use a pressure outlet"));
            }
        };
        if let Some((en, _, _)) = &heat_props {
            use super::thermo::ThermalPatch as Tp;
            let td0 = phase.temperature.unwrap_or(en.initial_temperature);
            let th = match (&bc, b.thermal) {
                (PatchBc::Inlet { .. }, th) => {
                    let tc = match th {
                        Some(fluidcraft_case::setup::ThermalBc::Temperature { value }) => value,
                        _ => en.initial_temperature,
                    };
                    let td = match &b.eulerian {
                        Some(PhaseBc::Inflow { phases }) => phases.iter().find(|p| p.phase == phase.name).and_then(|p| p.temperature),
                        _ => None,
                    };
                    Tp::Inlet { tc, td: td.unwrap_or(td0) }
                }
                (PatchBc::Wall, Some(fluidcraft_case::setup::ThermalBc::Temperature { value })) => Tp::Temperature(value),
                (PatchBc::Wall, Some(fluidcraft_case::setup::ThermalBc::HeatFlux { value })) => Tp::Flux(value),
                (PatchBc::Wall, Some(fluidcraft_case::setup::ThermalBc::Convection { htc, ambient })) => Tp::Convection { htc, ambient },
                _ => Tp::Adiabatic,
            };
            thermal_by_patch.push((patch.name.clone(), th));
        }
        if let (PatchBc::Inlet { .. }, Some(PhaseBc::Inflow { phases })) = (&bc, &b.eulerian) {
            if let Some(d) = phases.iter().find(|p| p.phase == phase.name).and_then(|p| p.diameter) {
                inlet_diameters.push((patch.name.clone(), d));
            }
        }
        bcs.push((patch.name.clone(), bc));
    }
    // the dispersed phase's fraction at the start, a later start region over an earlier one
    let up = super::up_of(gravity);
    let cc = mesh.cell_centres().to_vec();
    let mut alpha = vec![phase.initial; mesh.n_cells()];
    for st in &phase.start {
        for (c, x) in cc.iter().enumerate() {
            let inside = match st.region {
                StartRegion::Layer { from, to } => (from..=to).contains(&dot(up, *x)),
                StartRegion::Box { min, max } => (0..3).all(|k| (min[k]..=max[k]).contains(&x[k])),
            };
            if inside {
                alpha[c] = st.fraction;
            }
        }
    }
    // the continuous phase's velocity at the start
    let initial = reg.initial.as_ref().unwrap_or(&phys.initial);
    let first_inlet = bcs.iter().find_map(|(_, b)| match b {
        PatchBc::Inlet { uc, .. } => Some(*uc),
        _ => None,
    });
    let start: Box<dyn Fn(V3) -> V3> = match initial {
        Initial::Uniform { velocity } => {
            let v = *velocity;
            Box::new(move |_| v)
        }
        Initial::FromInlets => {
            let v = first_inlet.unwrap_or([0.0; 3]);
            Box::new(move |_| v)
        }
        Initial::Field { velocity } => {
            let f = fluidcraft_case::initial::StartField::new(velocity).map_err(|e| err(e, &pnode, fluidcraft_case::initial::HINT))?;
            Box::new(move |x| f.at(x))
        }
        Initial::CalmWater { .. } => return Err(err("calm water needs a free surface", &pnode, "start from a uniform velocity")),
    };
    let m = FvMesh::new(mesh);
    // the continuous phase's turbulence, from the first inlet's (1 % and ν_t/ν = 10 without one)
    let nu = mat.nu();
    let turbulence = match turbulence_model {
        None => None,
        Some(tm) => {
            let inlet_speed = inlets.iter().map(|(_, s)| *s).fold(0.0, f64::max);
            let speed = inlet_speed.max(pair.terminal()).max(1e-3);
            let start_t = match phys.initial_turbulence {
                Some(t) => crate::turbulence::Inflow::from_intensity(speed, t.intensity, t.viscosity_ratio, nu),
                None => crate::turbulence::Inflow::from_intensity(speed, InletTurbulence::INTENSITY, InletTurbulence::VISCOSITY_RATIO, nu),
            };
            let kinds: Vec<crate::turbulence::TurbBc> = m
                .mesh
                .patches()
                .iter()
                .map(|p| match bcs.iter().find(|(n, _)| *n == p.name).map(|(_, b)| b) {
                    _ if p.kind == PatchKind::Empty => crate::turbulence::TurbBc::Empty,
                    Some(PatchBc::Wall) => crate::turbulence::TurbBc::Wall,
                    Some(PatchBc::Inlet { uc, .. }) => {
                        let b = reg.boundaries.iter().find(|b| b.name == p.name || b.surfaces.contains(&p.name));
                        let s = norm(*uc).max(1e-6);
                        let t = b.and_then(|b| b.turbulence.clone()).unwrap_or_else(|| InletTurbulence::auto(s, nu));
                        let (k, omega) = t.k_omega(s, nu);
                        crate::turbulence::TurbBc::Inlet(crate::turbulence::Inflow { k, omega })
                    }
                    _ => crate::turbulence::TurbBc::ZeroGradient,
                })
                .collect();
            let treatment = match phys.wall_treatment {
                WallTreatment::AllYPlus => crate::turbulence::WallTreatment::AllYPlus,
                WallTreatment::LowYPlus => crate::turbulence::WallTreatment::LowYPlus,
                WallTreatment::WallFunctions => crate::turbulence::WallTreatment::WallFunctions,
            };
            Some(crate::turbulence::Turbulence::new(&m, tm, treatment, &kinds, start_t, nu).map_err(|e| err(e, &pnode, "choose k-ω SST or laminar"))?)
        }
    };
    let mut settings = Settings::new(pair, gravity);
    settings.bit = match model.bubble_induced_turbulence.value {
        fluidcraft_case::eulerian::BubbleInducedTurbulence::Sato { coefficient } => coefficient,
        fluidcraft_case::eulerian::BubbleInducedTurbulence::None => 0.0,
    };
    settings.dispersed_turbulent = model.dispersed_turbulence == fluidcraft_case::eulerian::DispersedTurbulence::FollowContinuous;
    settings.dispersed_no_slip = model.dispersed_at_walls == DispersedWall::NoSlip;
    if let Some(pop) = &model.population {
        settings.population = Some(super::popbal::PopSettings {
            diameters: pop.diameters(phase.diameter),
            breakup: pop.breakup,
            coalescence: pop.coalescence,
            eps_floor: pop.dissipation_floor,
            diameter: phase.diameter,
        });
        settings.inlet_diameters = inlet_diameters;
        notes.push(format!(
            "Population balance of {}: {} size classes from {:.3} to {:.3} mm (volumes in a geometric progression, fixed pivots{}); {}; {}{}",
            phase.name,
            pop.classes,
            pop.d_min(phase.diameter).value * 1e3,
            pop.d_max(phase.diameter).value * 1e3,
            if pop.smallest.is_none() && pop.largest.is_none() { "; range automatic: a quarter to four times the phase's diameter" } else { "" },
            pop.breakup.label(),
            pop.coalescence.label(),
            if turbulence_model.is_none() && pop.dissipation_floor <= 0.0 && pop.needs_dissipation() {
                "; laminar flow with no dissipation-rate floor: no break-up or coalescence"
            } else {
                ""
            }
        ));
    }
    if let Some((en, tc, td)) = &heat_props {
        let patches: Vec<super::thermo::ThermalPatch> =
            m.mesh.patches().iter().map(|p| thermal_by_patch.iter().find(|(n, _)| *n == p.name).map(|(_, t)| *t).unwrap_or(super::thermo::ThermalPatch::Adiabatic)).collect();
        settings.heat = Some(super::thermo::HeatSettings {
            model: model.heat,
            cp_c: tc.specific_heat,
            k_c: tc.conductivity,
            cp_d: td.specific_heat,
            k_d: td.conductivity,
            prandtl_t: en.turbulent_prandtl,
            t_c0: en.initial_temperature,
            t_d0: phase.temperature.unwrap_or(en.initial_temperature),
            patches,
        });
        notes.push(format!(
            "Heat between the phases: {} (Nu = 2 + 0.6 Re^1/2 Pr^1/3 for Ranz–Marshall); {} at {:.2} K and {} at {:.2} K at the start; the continuous phase's c_p {:.0} J/(kg·K), k {:.3} W/(m·K); {}'s c_p {:.0}, k {:.4}",
            model.heat.label(),
            material,
            en.initial_temperature,
            phase.name,
            phase.temperature.unwrap_or(en.initial_temperature),
            tc.specific_heat,
            tc.conductivity,
            phase.name,
            td.specific_heat,
            td.conductivity
        ));
    }
    if model.gas_expansion {
        let Dispersed::Bubbles { gas } = &phase.material else { unreachable!("checked by the model's problem()") };
        let g = fluidcraft_case::species::library_gas(gas).expect("checked");
        let t = phys.energy.as_ref().map_or(fluidcraft_case::species::STANDARD_TEMPERATURE, |e| e.reference());
        settings.gas = Some(super::thermo::GasSettings { molar_mass: g.properties.molar_mass, p_ref: phys.reference_pressure.value, temperature: t });
        notes.push(format!(
            "Expanding gas: {} is an ideal gas at the local pressure{} (reference pressure {:.0} Pa); the diameter {} mm is at {:.0} Pa and {:.1} K, and bubbles follow the density as d ∝ ρ^-1/3",
            phase.name,
            if phys.energy.is_some() { " and its own temperature" } else { "" },
            phys.reference_pressure.value,
            phase.diameter * 1e3,
            fluidcraft_case::species::STANDARD_PRESSURE,
            t
        ));
    }
    let mut solver = TwoFluid::new(m, &bcs, settings, alpha, &*start, turbulence).map_err(|e| err(e, &node, "check the mesh patches and the boundaries"))?;
    if phys.initial_pressure != 0.0 {
        solver.p.cells.iter_mut().for_each(|p| *p = phys.initial_pressure);
    }
    let dispersed_name = phase.name.clone();
    let continuous_name = if material == dispersed_name { format!("{material} (continuous)") } else { material.clone() };
    let body_patches = setup.bodies.iter().map(|b| solver.m.mesh.patches().iter().enumerate().filter(|(_, p)| b.surfaces.contains(&p.name)).map(|(k, _)| k).collect()).collect();
    let body_cg = setup.bodies.iter().map(|b| b.cg).collect();
    if matches!(phase.material, Dispersed::Particles { .. }) && phase.packing_limit.value < 1.0 {
        notes.push(format!(
            "{}: the drag grows without bound over the last {} below the packing limit {}, so a settled bed moves with its fluid",
            phase.name,
            fluidcraft_case::eulerian::PACKING_RAMP,
            phase.packing_limit.value
        ));
    }
    let run = EulerianRun {
        solver,
        region: region.to_string(),
        dispersed: dispersed_name,
        continuous: continuous_name,
        kind: pair.kind,
        dt: 0.0,
        stepped: false,
        pending: None,
        steps: 0,
        body_patches,
        body_cg,
        notes: notes.clone(),
    };
    Ok((run, notes))
}

impl EulerianRun {
    fn fraction_name(&self, phase: &str) -> String {
        format!("Volume fraction of {phase}")
    }

    fn velocity_name(&self, phase: &str) -> String {
        format!("Velocity of {phase}")
    }

    /// Pressure force and its moment about `origin` on the wall faces of `patches` (all no-slip
    /// walls when empty), N and N·m, from the static pressure.
    pub fn wall_force(&self, patches: &[usize], origin: V3) -> (V3, V3) {
        let s = &self.solver;
        let m = &s.m;
        let ni = m.n_internal();
        let (sf, fc) = (m.mesh.face_areas(), m.mesh.face_centres());
        let g = s.settings.gravity;
        let up = super::up_of(g);
        let (rho, gn) = (s.settings.pair.rho_c, norm(g));
        let (mut f, mut mo) = ([0.0; 3], [0.0; 3]);
        for (k, p) in m.mesh.patches().iter().enumerate() {
            let take = if patches.is_empty() { s.bcs[k] == PatchBc::Wall } else { patches.contains(&k) };
            if !take {
                continue;
            }
            for face in p.faces() {
                let ps = s.p.boundary[face - ni] + rho * gn * (s.top - dot(fc[face], up));
                let df = scale(sf[face], ps);
                f = [0, 1, 2].map(|i| f[i] + df[i]);
                let r = sub(fc[face], origin);
                let dm = cross(r, df);
                mo = [0, 1, 2].map(|i| mo[i] + dm[i]);
            }
        }
        (f, mo)
    }

    fn vector(&self, u: &[ScalarField; 3]) -> Vec<f64> {
        (0..self.solver.m.n_cells()).flat_map(|c| [u[0].cells[c], u[1].cells[c], u[2].cells[c]]).collect()
    }
}

impl FieldSource for EulerianRun {
    fn zones(&self) -> Vec<ZoneInfo> {
        vec![ZoneInfo { name: self.region.clone(), cells: self.solver.m.n_cells() }]
    }

    fn names(&self, _zone: usize) -> Vec<FieldInfo> {
        let f = |name: &str, unit: &str, components: usize| FieldInfo { name: name.into(), unit: unit.into(), components };
        let mut v = vec![
            f("Velocity", "m/s", 3),
            f("Pressure", "Pa", 1),
            f(&self.fraction_name(&self.dispersed), "", 1),
            f(&self.fraction_name(&self.continuous), "", 1),
            f(&self.velocity_name(&self.dispersed), "m/s", 3),
            f(&self.velocity_name(&self.continuous), "m/s", 3),
            f("Slip velocity", "m/s", 3),
            f("Interphase drag force", "N/m³", 3),
            f("Mixture density", "kg/m³", 1),
        ];
        if let Some(t) = &self.solver.turbulence {
            v.push(f("Turbulent viscosity", "m²/s", 1));
            if t.k().is_some() {
                v.push(f("Turbulent kinetic energy", "m²/s²", 1));
            }
        }
        if self.solver.settings.bit > 0.0 {
            v.push(f("Bubble-induced viscosity", "m²/s", 1));
        }
        if self.solver.pop.is_some() || self.solver.gas.is_some() {
            v.push(f("Sauter mean diameter", "m", 1));
            v.push(f("Interfacial area density", "1/m", 1));
        }
        if self.solver.gas.is_some() {
            v.push(f(&format!("Density of {}", self.dispersed), "kg/m³", 1));
        }
        if self.solver.heat.is_some() {
            v.push(f(&format!("Temperature of {}", self.dispersed), "K", 1));
            v.push(f(&format!("Temperature of {}", self.continuous), "K", 1));
            v.push(f("Interphase heat transfer", "W/m³", 1));
        }
        v
    }

    fn cell_values(&self, _zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        let s = &self.solver;
        let n = s.m.n_cells();
        let pr = &s.settings.pair;
        if name == self.fraction_name(&self.dispersed) {
            return Some(Cow::Borrowed(&s.alpha[..]));
        }
        if name == self.fraction_name(&self.continuous) {
            return Some(Cow::Owned(s.alpha.iter().map(|a| 1.0 - a).collect()));
        }
        if name == self.velocity_name(&self.dispersed) {
            return Some(Cow::Owned(self.vector(&s.ud)));
        }
        if name == self.velocity_name(&self.continuous) || name == "Velocity" {
            return Some(Cow::Owned(self.vector(&s.uc)));
        }
        if let Some(h) = &s.heat {
            if name == format!("Temperature of {}", self.dispersed) {
                return Some(Cow::Borrowed(&h.td[..]));
            }
            if name == format!("Temperature of {}", self.continuous) {
                return Some(Cow::Borrowed(&h.tc[..]));
            }
            if name == "Interphase heat transfer" {
                return Some(Cow::Borrowed(&h.q[..]));
            }
        }
        if name == format!("Density of {}", self.dispersed) {
            return s.gas.as_ref().map(|g| Cow::Borrowed(&g.rho[..]));
        }
        if name == "Sauter mean diameter" || name == "Interfacial area density" {
            if s.pop.is_none() && s.gas.is_none() {
                return None;
            }
            let d: Vec<f64> = (0..n).map(|c| s.pair_at(c).diameter).collect();
            return Some(Cow::Owned(if name == "Sauter mean diameter" { d } else { (0..n).map(|c| 6.0 * s.alpha[c] / d[c]).collect() }));
        }
        let v: Vec<f64> = match name {
            "Pressure" => s.static_pressure(),
            "Slip velocity" => (0..n).flat_map(|c| sub(s.ud_at(c), s.uc_at(c))).collect(),
            "Interphase drag force" => s.drag.iter().flatten().copied().collect(),
            "Mixture density" => (0..n).map(|c| s.alpha[c] * s.pair_at(c).rho_d + (1.0 - s.alpha[c]) * pr.rho_c).collect(),
            "Turbulent viscosity" => return s.turbulence.as_ref().map(|t| Cow::Borrowed(t.nut())),
            "Turbulent kinetic energy" => return s.turbulence.as_ref().and_then(|t| t.k()).map(Cow::Borrowed),
            "Bubble-induced viscosity" => return Some(Cow::Borrowed(&s.nu_bit[..])),
            _ => return None,
        };
        Some(Cow::Owned(v))
    }

    /// On every boundary face, for the reports there: the mass (kg/s) and the volume (m³/s) of both phases together that left
    /// through it in the last time step.
    fn boundary_names(&self, _zone: usize) -> Vec<FieldInfo> {
        [("Mass flux", "kg/s"), ("Volume flux", "m³/s")].map(|(name, unit)| FieldInfo { name: name.into(), unit: unit.into(), components: 1 }).to_vec()
    }

    fn boundary_values(&self, _zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        let s = &self.solver;
        let faces = s.m.n_internal()..s.m.mesh.n_faces();
        let v = match name {
            "Mass flux" => faces.map(|f| s.settings.pair.rho_c * s.gc[f] + s.dispersed_density_through(f) * s.gd[f]).collect(),
            "Volume flux" => faces.map(|f| s.gc[f] + s.gd[f]).collect(),
            _ => return None,
        };
        Some(Cow::Owned(v))
    }

    fn cell_mask(&self, _zone: usize) -> Cow<'_, [CellType]> {
        Cow::Owned(vec![CellType::Active; self.solver.m.n_cells()])
    }

    fn mesh_view(&self, _zone: usize) -> MeshView<'_> {
        MeshView::Poly { mesh: &self.solver.m.mesh, transform: Transform::default() }
    }
}

impl Solver for EulerianRun {
    fn name(&self) -> String {
        let model = match &self.solver.turbulence {
            Some(t) => t.model.model().label(),
            None => "laminar",
        };
        format!("Finite volume, Eulerian multiphase (two-fluid, {} in {}), {model}, transient", self.dispersed, self.continuous)
    }

    fn time(&self) -> f64 {
        self.solver.time
    }

    fn max_dt(&self) -> Option<f64> {
        Some(self.solver.max_dt())
    }

    fn courant(&self, dt: f64) -> Option<(f64, f64)> {
        let max = self.solver.courant(dt);
        Some((max, max))
    }

    fn begin_step(&mut self, dt: f64) -> Result<(), SolverError> {
        if !(dt.is_finite() && dt > 0.0) {
            return Err(err("the time step must be above zero", "solvers/solver", "set a time step"));
        }
        self.dt = dt;
        self.stepped = false;
        self.pending = None;
        Ok(())
    }

    fn outer_iter(&mut self, _bodies: &[RigidBodyState]) -> Result<OuterInfo, SolverError> {
        // the corrections of a step are its outer iterations: one call does the step
        if !self.stepped {
            let st = self
                .solver
                .step(self.dt)
                .map_err(|e| SolverError { hint: Some("lower the time step, or check the boundaries and the phases' properties".into()), ..SolverError::new(e) })?;
            self.stepped = true;
            self.pending = Some(st);
        }
        let st = self.pending.unwrap_or_default();
        Ok(OuterInfo { residuals: vec![Residual { field: "Pressure".into(), value: st.pressure_initial }], converged: true })
    }

    fn end_step(&mut self) -> Result<StepInfo, SolverError> {
        if !self.stepped {
            self.outer_iter(&[])?;
        }
        self.steps += 1;
        let st = self.pending.unwrap_or_default();
        let mut residuals = vec![Residual { field: "Pressure".into(), value: st.pressure_initial }, Residual { field: "Continuity".into(), value: st.continuity }];
        if let Some(t) = &self.solver.turbulence {
            residuals.extend(t.equation_residuals().into_iter().map(|(n, v)| Residual { field: n.to_string(), value: v }));
        }
        Ok(StepInfo { time: self.solver.time, cfl_flow: Some(st.courant), cfl_iface: None, residuals, outer_iters: 1 })
    }

    fn fields(&self) -> &dyn FieldSource {
        self
    }

    fn sample(&self, reports: &[ReportSpec]) -> Vec<Sample> {
        let s = &self.solver;
        let vol = s.m.mesh.cell_volumes();
        let t = s.time;
        let comps = |field: &str| self.names(0).into_iter().find(|f| f.name == field).map_or(1, |f| f.components);
        reports
            .iter()
            .filter_map(|r| {
                let (value, unit) = match &r.quantity {
                    ReportQuantity::Force { body, direction } => {
                        let patches: Vec<usize> = match body {
                            Some(name) => {
                                s.m.mesh.patches().iter().enumerate().filter(|(_, p)| p.name == *name || p.name.starts_with(&format!("{name}/"))).map(|(k, _)| k).collect()
                            }
                            None => vec![],
                        };
                        let (f, _) = self.wall_force(&patches, [0.0; 3]);
                        (dot(f, *direction), "N")
                    }
                    ReportQuantity::VolumeIntegral { field, zone: None, component } => {
                        let v = self.cell_values(0, field)?;
                        let n = comps(field);
                        let unit = if field.starts_with("Volume fraction of ") { "m³" } else { "" };
                        (v.chunks(n).zip(vol).map(|(x, w)| x[(*component).min(n - 1)] * w).sum(), unit)
                    }
                    ReportQuantity::VolumeAverage { field, zone: None, component } => {
                        let v = self.cell_values(0, field)?;
                        let n = comps(field);
                        let total: f64 = vol.iter().sum();
                        (v.chunks(n).zip(vol).map(|(x, w)| x[(*component).min(n - 1)] * w).sum::<f64>() / total, "")
                    }
                    ReportQuantity::FieldAt { field, point, component } => {
                        let cc = s.m.mesh.cell_centres();
                        let d2 = |c: usize| (0..3).map(|i| (cc[c][i] - point[i]).powi(2)).sum::<f64>();
                        let c = (0..s.m.n_cells()).min_by(|&a, &b| d2(a).total_cmp(&d2(b)))?;
                        let v = self.cell_values(0, field)?;
                        let n = comps(field);
                        (v[c * n + (*component).min(n - 1)], "")
                    }
                    ReportQuantity::SurfaceAverage { field, surface, component } => {
                        let v = self.cell_values(0, field)?;
                        let n = comps(field);
                        let own = s.m.mesh.owner();
                        let sf = s.m.mesh.face_areas();
                        let (mut sum, mut area) = (0.0, 0.0);
                        for p in s.m.mesh.patches().iter().filter(|p| p.name == *surface) {
                            for f in p.faces() {
                                let a = norm(sf[f]);
                                sum += a * v[own[f] * n + (*component).min(n - 1)];
                                area += a;
                            }
                        }
                        if area == 0.0 {
                            return None;
                        }
                        (sum / area, "")
                    }
                    _ => return None,
                };
                Some(Sample { id: r.id.clone(), t, value, unit: unit.into() })
            })
            .collect()
    }

    fn body_loads(&self) -> Vec<BodyLoads> {
        self.body_patches
            .iter()
            .zip(&self.body_cg)
            .map(|(p, cg)| {
                let (force, moment) = self.wall_force(p, *cg);
                BodyLoads { force, moment }
            })
            .collect()
    }

    fn warnings(&self) -> Vec<String> {
        let s = &self.solver;
        let mut w = vec![];
        let (d, _) = s.volumes();
        if s.ledger.clipped.abs() > 1e-9 * (d + s.ledger.dispersed_in).max(1e-300) {
            w.push(format!(
                "the volume fraction of {} went past 0 or 1 and was held there: {:.3e} m³ of it was {} (lower the time step)",
                self.dispersed,
                s.ledger.clipped.abs(),
                if s.ledger.clipped > 0.0 { "added" } else { "removed" }
            ));
        }
        let pk = s.settings.pair.packing;
        if pk < 1.0 && s.alpha.iter().any(|&a| a > pk - fluidcraft_case::eulerian::PACKING_RAMP) {
            w.push(format!("{} reached its packing limit ({pk}) somewhere: a settled bed, which the model holds with drag, not with the particles' contacts", self.dispersed));
        }
        w
    }

    fn report_lines(&self) -> Vec<String> {
        let s = &self.solver;
        let pr = &s.settings.pair;
        let l = &s.ledger;
        let (d, c) = s.volumes();
        let (ed, ec) = s.imbalance();
        let mut v = vec![];
        let holdup = s.holdup();
        v.push(if self.kind == PairKind::BubblesInLiquid {
            format!("Gas hold-up (volume-averaged volume fraction of {}): {:.5}", self.dispersed, holdup)
        } else {
            format!("Mean volume fraction of {}: {:.5}", self.dispersed, holdup)
        });
        if s.gas.is_none() {
            v.push(format!(
                "Mass balance of {} (kg): in the domain {:.6e} (at the start {:.6e}), in {:.6e}, out {:.6e}, imbalance {:.3e}",
                self.dispersed,
                d * pr.rho_d,
                l.dispersed0 * pr.rho_d,
                l.dispersed_in * pr.rho_d,
                l.dispersed_out * pr.rho_d,
                ed * pr.rho_d
            ));
        }
        let mut line = format!(
            "Mass balance of {} (kg): in the domain {:.6e} (at the start {:.6e}), in {:.6e}, out {:.6e}",
            self.continuous,
            c * pr.rho_c,
            l.continuous0 * pr.rho_c,
            l.continuous_in * pr.rho_c,
            l.continuous_out * pr.rho_c
        );
        if l.level_in > 0.0 || l.level_out > 0.0 {
            line.push_str(&format!(", through the degassing surface as the column settled {:.6e} and swelled {:.6e}", l.level_in * pr.rho_c, l.level_out * pr.rho_c));
        }
        line.push_str(&format!(", imbalance {:.3e}", ec * pr.rho_c));
        v.push(line);
        if let (Some(mass), Some(imb)) = (s.gas_mass(), s.gas_mass_imbalance()) {
            let g = s.gas.as_ref().expect("gas");
            v.push(format!(
                "Gas mass of {} (kg, expanding gas): in the domain {:.6e} (at the start {:.6e}), in {:.6e}, out {:.6e}, imbalance {:.3e}",
                self.dispersed, mass, g.mass0, g.mass_in, g.mass_out, imb
            ));
        }
        if s.pop.is_some() || s.gas.is_some() {
            let vol = s.m.mesh.cell_volumes();
            let (mut num, mut den, mut lo, mut hi) = (0.0, 0.0, f64::INFINITY, 0.0f64);
            #[allow(clippy::needless_range_loop)]
            for c in 0..s.m.n_cells() {
                let d = s.pair_at(c).diameter;
                num += s.alpha[c] * vol[c];
                den += s.alpha[c] * vol[c] / d;
                if s.alpha[c] > 1e-6 {
                    lo = lo.min(d);
                    hi = hi.max(d);
                }
            }
            if den > 0.0 {
                v.push(format!(
                    "Sauter mean diameter of {} (volume-averaged): {:.3} mm; from {:.3} mm to {:.3} mm where there is dispersed phase",
                    self.dispersed,
                    num / den * 1e3,
                    lo * 1e3,
                    hi * 1e3
                ));
            }
        }
        if let Some(h) = &s.heat {
            let vol = s.m.mesh.cell_volumes();
            let (mut tc, mut td, mut wc, mut wd, mut q) = (0.0, 0.0, 0.0, 0.0, 0.0);
            #[allow(clippy::needless_range_loop)]
            for c in 0..s.m.n_cells() {
                let (ac, ad) = (1.0 - s.alpha[c], s.alpha[c]);
                tc += ac * vol[c] * h.tc[c];
                wc += ac * vol[c];
                td += ad * vol[c] * h.td[c];
                wd += ad * vol[c];
                q += h.q[c] * vol[c];
            }
            v.push(format!(
                "Heat between the phases: mean temperature of {} {:.3} K, of {} {:.3} K; heat from {} to {} over the last step {:.4e} W",
                self.continuous,
                tc / wc.max(1e-300),
                self.dispersed,
                td / wd.max(1e-300),
                self.continuous,
                self.dispersed,
                q
            ));
        }
        v
    }
}

/// Write a field's cell and boundary values under `name`.
fn save_field(w: &mut Writer, name: &str, f: &ScalarField) {
    w.f64s(name, &f.cells);
    w.f64s(&format!("{name}.boundary"), &f.boundary);
}

fn load_field(r: &Reader, name: &str, f: &mut ScalarField) -> Result<(), CheckpointError> {
    r.f64s_into(name, &mut f.cells)?;
    let b = format!("{name}.boundary");
    if r.has(&b) {
        r.f64s_into(&b, &mut f.boundary)?;
    }
    Ok(())
}

/// Everything the run needs to continue as if it had not stopped: the volume fraction, both
/// velocities and the pressure with their boundary values, the face fluxes, the mass ledger
/// and the turbulence.
impl Checkpointable for EulerianRun {
    fn save(&self, w: &mut Writer) {
        let s = &self.solver;
        w.u64("cells", s.m.n_cells() as u64);
        w.f64("time", s.time);
        w.u64("steps", self.steps as u64);
        w.f64s("alpha", &s.alpha);
        for i in 0..3 {
            save_field(w, &format!("uc{i}"), &s.uc[i]);
            save_field(w, &format!("ud{i}"), &s.ud[i]);
        }
        save_field(w, "p", &s.p);
        w.f64s("phi_c", &s.phi_c);
        w.f64s("phi_d", &s.phi_d);
        w.f64s("flux", &s.flux);
        w.f64s("gc", &s.gc);
        w.f64s("gd", &s.gd);
        w.f64s("level", &s.level);
        let l = &s.ledger;
        w.f64s("ledger", &[l.dispersed0, l.continuous0, l.dispersed_in, l.dispersed_out, l.continuous_in, l.continuous_out, l.level_in, l.level_out, l.clipped]);
        if let Some(pop) = &s.pop {
            for (i, f) in pop.frac.iter().enumerate() {
                w.f64s(&format!("pop.frac{i}"), f);
            }
        }
        if let Some(h) = &s.heat {
            w.f64s("heat.tc", &h.tc);
            w.f64s("heat.td", &h.td);
            w.f64s("heat.q", &h.q);
        }
        if let Some(g) = &s.gas {
            w.f64s("gas.rho", &g.rho);
            w.f64s("gas.mass", &g.mass);
            w.f64s("gas.dilatation", &g.dilatation);
            w.f64s("gas.ledger", &[g.mass0, g.mass_in, g.mass_out]);
        }
        if let Some(t) = &s.turbulence {
            for f in t.model.fields() {
                save_field(w, &format!("turbulence.{}", f.name), f);
            }
            w.f64s("turbulence.nut", t.nut());
            for (name, v) in t.model.state() {
                w.f64s(&format!("turbulence.state.{name}"), v);
            }
            t.save(w);
        }
    }

    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        let s = &mut self.solver;
        if r.u64("cells")? as usize != s.m.n_cells() {
            return Err(CheckpointError::Mismatch(format!("the checkpoint is for a mesh of {} cells, this one has {}", r.u64("cells")?, s.m.n_cells())));
        }
        s.time = r.f64("time")?;
        self.steps = r.u64("steps")? as usize;
        r.f64s_into("alpha", &mut s.alpha)?;
        for i in 0..3 {
            load_field(r, &format!("uc{i}"), &mut s.uc[i])?;
            load_field(r, &format!("ud{i}"), &mut s.ud[i])?;
        }
        load_field(r, "p", &mut s.p)?;
        r.f64s_into("phi_c", &mut s.phi_c)?;
        r.f64s_into("phi_d", &mut s.phi_d)?;
        r.f64s_into("flux", &mut s.flux)?;
        r.f64s_into("gc", &mut s.gc)?;
        r.f64s_into("gd", &mut s.gd)?;
        r.f64s_into("level", &mut s.level)?;
        let l = r.f64s("ledger")?;
        if l.len() == 9 {
            s.ledger = super::Ledger {
                dispersed0: l[0],
                continuous0: l[1],
                dispersed_in: l[2],
                dispersed_out: l[3],
                continuous_in: l[4],
                continuous_out: l[5],
                level_in: l[6],
                level_out: l[7],
                clipped: l[8],
            };
        }
        if let Some(pop) = s.pop.as_mut() {
            for i in 0..pop.frac.len() {
                let key = format!("pop.frac{i}");
                if r.has(&key) {
                    r.f64s_into(&key, &mut pop.frac[i])?;
                }
            }
            pop.update_d32();
        }
        if let Some(h) = s.heat.as_mut() {
            if r.has("heat.tc") {
                r.f64s_into("heat.tc", &mut h.tc)?;
                r.f64s_into("heat.td", &mut h.td)?;
                r.f64s_into("heat.q", &mut h.q)?;
            }
        }
        if let Some(g) = s.gas.as_mut() {
            if r.has("gas.rho") {
                r.f64s_into("gas.rho", &mut g.rho)?;
                r.f64s_into("gas.mass", &mut g.mass)?;
                r.f64s_into("gas.dilatation", &mut g.dilatation)?;
                let l = r.f64s("gas.ledger")?;
                if l.len() == 3 {
                    (g.mass0, g.mass_in, g.mass_out) = (l[0], l[1], l[2]);
                }
                g.started = true;
            }
        }
        s.projected = true;
        let nu = s.settings.pair.mu_c / s.settings.pair.rho_c;
        if let Some(t) = s.turbulence.as_mut() {
            for f in t.model.fields_mut() {
                let key = format!("turbulence.{}", f.name);
                if r.has(&key) {
                    load_field(r, &key, f)?;
                }
                f.old = None;
                f.old_old = None;
            }
            if r.has("turbulence.nut") {
                r.f64s_into("turbulence.nut", t.model.nut_mut())?;
            }
            for (name, v) in t.model.state_mut() {
                let key = format!("turbulence.state.{name}");
                if r.has(&key) {
                    r.f64s_into(&key, v)?;
                }
            }
            t.refresh_wall(&s.m, &s.uc, nu);
            t.load(r)?;
        }
        Ok(())
    }
}
