// SPDX-License-Identifier: AGPL-3.0-or-later
//! Whole iterations on the device against the processor's, on small meshes of every shape and from a flow without order, where a rule that one of the
//! two lacks shows at once.

use super::super::testing::{as_thin_as_paper, device, device_of, flow, flow_at, flow_through, meshes, noise, same};
use super::*;
use crate::density::{Compressible, Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use crate::ops::{Convection, TimeScheme};
use crate::periodic::{DriveTarget, FlowDriver};
use crate::scalar::{ScalarBc, ScalarSpec};
use crate::simple::{FlowBc, Settings};
use crate::solve::Controls;
use crate::turbulence::{des, les, with_transport_controls, Inflow, Model, WallTreatment};
use crate::FvMesh;
use fluidcraft_case::gas::Viscosity;
use fluidcraft_case::species::{ideal_gas_density, library_gas};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::periodic::{couple, Joined, PeriodicKind, PeriodicSpec};
use std::sync::Arc;

/// The case after `n` more iterations on the processor and on the device, which must have come to the same: within `within` in 64-bit
/// numbers. 32-bit ones have seven digits, and lose two to four of them in the solves of a flow that starts as noise: half a per cent, and two where the layers
/// are as thin as paper.
fn both(s: &mut Simple, ctx: &Arc<GpuContext>, prec: Precision, n: usize, within: f64, what: &str) {
    let exact = Controls { tolerance: 1e-15, rel_tol: 1e-14, max_iter: 2000 };
    (s.linear.momentum, s.linear.pressure, s.linear.scalar) = (exact, exact, exact);
    let mut g = GpuSimple::from_device(device_of(ctx, &s.m, prec), s).unwrap();
    let (c, within) = match prec {
        Precision::F64 => (exact, within),
        Precision::F32 => (Controls { tolerance: 1e-6, rel_tol: 0.0, max_iter: 2000 }, if as_thin_as_paper(what.split(',').next().unwrap_or(what)) { 2e-2 } else { 5e-3 }),
    };
    (g.linear.momentum, g.linear.pressure, g.linear.scalar) = (c, c, c);
    // ω in a thin layer is up to a million times that in the wide cells over it, which then have next to no part in the residual of its solve: the model's
    // solves go further
    let further = Controls { tolerance: 1e-18, rel_tol: 1e-17, max_iter: 2000 };
    let of_the_model = [g.turb.as_mut().map(|t| &mut t.controls), g.sa.as_mut().map(|t| &mut t.controls), g.ke.as_mut().map(|t| &mut t.controls)];
    for controls in of_the_model.into_iter().flatten() {
        *controls = if prec == Precision::F64 { further } else { c };
    }
    if s.transient.is_some() {
        s.begin_step();
        g.begin_step().unwrap();
    }
    for k in 0..n {
        with_transport_controls(further, || s.iterate());
        g.try_iterate().unwrap();
        let of = |field: &str| format!("{what}, {prec:?}: {field} after {}", k + 1);
        same(&g.velocity().unwrap()[..s.dims].concat(), &[0, 1, 2].map(|i| s.u[i].cells.clone())[..s.dims].concat(), within, &of("velocity"));
        if let Some(t) = &s.turbulence {
            let nut = [g.turb.as_ref().map(|t| &t.nut), g.sa.as_ref().map(|t| &t.nut), g.ke.as_ref().map(|t| &t.nut), g.les.as_ref().map(|t| &t.nut)];
            same(&nut.into_iter().flatten().next().unwrap().download().unwrap(), t.nut(), within, &of("eddy viscosity"));
        }
        same(&g.pressure().unwrap(), &s.p.cells, within, &of("pressure"));
        same(&g.face_flux().unwrap(), &s.flux, within, &of("flux"));
        if let (Some(d), Some(gas)) = (&s.density, &g.gas) {
            same(&gas.t.cells.download().unwrap(), &s.scalars[0].field.cells, within, &of("temperature"));
            same(&gas.r.download().unwrap(), &d.cells, within, &of("density"));
            same(&gas.mass.download().unwrap(), &d.mass_flux, within, &of("mass flux"));
        }
        same(&g.force.walls.download().unwrap(), &s.walls, 100.0 * within, &of("pressure of the closed sides"));
    }
}

/// `go` with the device in every precision it has.
fn in_all_precisions(go: impl Fn(&Arc<GpuContext>, Precision)) {
    if let Some((ctx, precisions)) = device() {
        precisions.into_iter().for_each(|prec| go(&ctx, prec));
    }
}

#[test]
fn a_steady_flow_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        let mut held = [0, 0];
        for (name, m) in meshes() {
            let settings = Settings { nu: 1e-2, alpha_u: 0.7, alpha_p: 0.8, convection: Convection::LinearUpwind, ..Default::default() };
            let mut s = flow(m, settings);
            held[0] += usize::from(s.m.kept_along_openings().is_some());
            held[1] += usize::from(s.m.beside_mirrors().is_some());
            both(&mut s, ctx, prec, 3, 1e-9, name);
        }
        assert!(held[0] >= 4 && held[1] >= 8, "cells stretched along the outlet in {} meshes, and with few sides beside the mirror in {}", held[0], held[1]);
    });
}

/// (Beside a mirror a part of what is kept goes to the faces in another way at the first of these relaxations, and all of it at the second: `simple::parts`.)
#[test]
fn a_flow_that_keeps_much_of_its_velocity_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        for alpha_u in [0.55, 0.3] {
            for (name, m) in meshes() {
                let settings = Settings { nu: 1e-2, alpha_u, alpha_p: 0.8, ..Default::default() };
                let mut s = flow(m, settings);
                if s.m.beside_mirrors().is_some() && !as_thin_as_paper(name) {
                    both(&mut s, ctx, prec, 2, 1e-9, name);
                }
            }
        }
    });
}

#[test]
fn a_flow_with_limited_slopes_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        for (name, m) in meshes() {
            let settings = Settings { nu: 1e-3, alpha_u: 0.6, alpha_p: 0.7, convection: Convection::LinearUpwind, ..Default::default() };
            let mut s = flow(m, settings);
            s.limit_convection = true;
            both(&mut s, ctx, prec, 2, 1e-9, name);
        }
    });
}

/// Cells of every shape, high and flat, uneven but for both ends, which are joined.
fn periods() -> Vec<(String, Joined)> {
    let mut all = vec![];
    for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly] {
        for height in [1.0, 0.08] {
            let mut mesh = BlockMesh::new([6, 5, 4], [0.0; 3], [1.0, 1.0, height]).shape(shape).build().unwrap();
            let within = |x: f64| x * (1.0 - x);
            let points = mesh.points().iter().map(|&[x, y, z]| {
                let (a, up) = ((std::f64::consts::TAU * x).sin(), z / height);
                [x + 0.02 * a * (9.0 * y + 5.0 * up).sin(), y + 0.25 * a * within(y) * (7.0 * up).cos(), height * (up + 0.25 * a * within(up) * (8.0 * y).sin())]
            });
            let points = points.collect();
            mesh.set_points(points);
            let ends = PeriodicSpec { name: "period".into(), side_a: vec!["xmin".into()], side_b: vec!["xmax".into()], kind: PeriodicKind::Translation { offset: None } };
            all.push((format!("{shape:?}, {height} high"), couple(&mesh, &[ends]).unwrap()));
        }
    }
    all
}

#[test]
fn a_driven_flow_through_a_period_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        for (name, joined) in periods() {
            let settings = Settings { nu: 1e-2, alpha_u: 0.7, convection: Convection::LimitedLinear, ..Default::default() };
            let mut s = flow(FvMesh::new(joined.mesh), settings);
            s.add_momentum_source(Box::new(FlowDriver::new(&joined.pairs[0], DriveTarget::Gradient(0.5), 0.5).unwrap()));
            both(&mut s, ctx, prec, 3, 1e-9, &name);
        }
    });
}

#[test]
fn a_flow_in_time_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        for (name, m) in meshes() {
            let settings = Settings { nu: 1e-3, alpha_u: 0.8, convection: Convection::LimitedLinear, ..Default::default() };
            let mut s = flow(m, settings);
            s.start_transient(0.02, TimeScheme::Bdf2);
            for step in 0..3 {
                both(&mut s, ctx, prec, 2, 1e-9, &format!("{name}, step {}", step + 1));
                s.end_step();
            }
        }
    });
}

/// Where a mesh lies over another nothing is given at its ends, neither the speed nor the pressure.
#[test]
fn a_flow_through_open_ends_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        for (name, m) in meshes() {
            let settings = Settings { nu: 1e-3, alpha_u: 0.8, convection: Convection::LimitedLinear, ..Default::default() };
            let mut s = flow_through([FlowBc::Overset, FlowBc::Overset], 1.0, m, settings);
            s.start_transient(0.02, TimeScheme::Bdf2);
            for step in 0..3 {
                both(&mut s, ctx, prec, 2, 1e-9, &format!("{name}, step {}", step + 1));
                s.end_step();
            }
        }
    });
}

/// Whether numbers of the precision `prec` hold a turbulence model on the mesh `name`. 32-bit ones do not where the layers are as thin as paper: they have
/// seven digits, and ω there is a million times that in the wide cells, whose eddy viscosity comes 0.1 to 30 % off.
fn has_room_for_a_model(prec: Precision, name: &str) -> bool {
    prec == Precision::F64 || !as_thin_as_paper(name)
}

/// The models on every mesh of `all`, steady but for eddies that are resolved, which go in time.
fn turbulent(models: &[(&str, Model, WallTreatment)], all: impl Fn(&str) -> bool) {
    in_all_precisions(|ctx, prec| {
        for (model_name, model, walls) in models {
            for (name, m) in meshes().into_iter().filter(|(name, _)| all(name) && has_room_for_a_model(prec, name)) {
                let (resolves, convection) = match model {
                    Model::Les(_) => (true, Convection::BoundedCentral),
                    Model::SstDes(_) => (true, Convection::Hybrid),
                    _ => (false, Convection::LimitedLinear),
                };
                let mut s = flow(m, Settings { nu: 1e-4, alpha_u: 0.7, convection, ..Default::default() });
                s.enable_turbulence(*model, *walls, Inflow::from_intensity(1.0, 0.1, 20.0, 1e-4), &[]).unwrap();
                if resolves {
                    s.start_transient(0.02, TimeScheme::Bdf2);
                }
                both(&mut s, ctx, prec, 3, 1e-8, &format!("{name}, {model_name}"));
            }
        }
    });
}

#[test]
fn a_turbulent_flow_goes_as_on_the_processor() {
    turbulent(&[("k-omega SST", Model::KOmegaSst, WallTreatment::AllYPlus)], |_| true);
}

#[test]
fn every_turbulence_model_goes_as_on_the_processor() {
    let models = [
        ("Spalart-Allmaras", Model::SpalartAllmaras, WallTreatment::AllYPlus),
        ("realizable k-epsilon", Model::RealizableKEpsilon, WallTreatment::AllYPlus),
        ("WALE", Model::Les(les::Subgrid::Wale), WallTreatment::LowYPlus),
        ("detached eddies", Model::SstDes(des::Variant::Ddes), WallTreatment::AllYPlus),
    ];
    turbulent(&models, |name| ["tetrahedra", "flat prisms", "a hill of prisms", "in a plane"].contains(&name));
}

/// How fast a gas goes on the mesh `name`, in m/s: about half the speed of sound, and a tenth of that over layers as thin as paper. There noise as strong as
/// the first squeezes it to hundreds of times its density, on the processor and the device alike, and 32-bit numbers cannot follow that.
fn speed_of_gas(name: &str) -> f64 {
    if as_thin_as_paper(name) {
        15.0
    } else {
        150.0
    }
}

/// Air that goes at [`speed_of_gas`], thick enough for the friction to be felt, warmer and colder from cell to cell.
fn gas(name: &str, m: FvMesh, settings: Settings, model: Option<Model>) -> Simple {
    gas_of(flow_at(speed_of_gas(name), m, settings), &[("xmin", 0.0), ("ymin", 20.0)], model)
}

/// The flow `s` as that of a gas, with sides that much warmer than 300 K and others that let no heat through.
fn gas_of(mut s: Simple, warmer: &[(&str, f64)], model: Option<Model>) -> Simple {
    const T0: f64 = 300.0;
    const P0: f64 = 1e5;
    let settings = s.settings;
    let air = library_gas("air").unwrap().properties;
    let rho = ideal_gas_density(P0, air.molar_mass, T0);
    let mu = settings.nu * rho;
    let mut spec = warmer.iter().fold(ScalarSpec::temperature(settings.nu, 0.7, T0), |spec, (side, by)| spec.bc(side, ScalarBc::Value(T0 + by)));
    spec.source = Some(Arc::new(|x: [f64; 3]| 1e4 * x[0]));
    let t = s.add_scalar(spec).unwrap();
    for (v, x) in s.scalars[t].field.cells.iter_mut().zip(noise(s.m.n_cells(), 41)) {
        *v += 10.0 * x;
    }
    if let Some(model) = model {
        s.enable_turbulence(model, WallTreatment::AllYPlus, Inflow::from_intensity(150.0, 0.1, 5.0, settings.nu), &[]).unwrap();
    }
    let law = Law::IdealGas { pressure: P0, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air }] };
    let viscosity = ViscosityLaw::Gas(Viscosity::PowerLaw { mu_ref: mu, t_ref: T0, n: 0.7 });
    let d = VariableDensity::new(&s.m, law, viscosity, rho, None);
    s.enable_variable_density(d).unwrap();
    s.enable_compressible(Compressible::new(air.specific_heat, 0.7)).unwrap();
    s
}

#[test]
fn a_steady_gas_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        for (name, m) in meshes() {
            let settings = Settings { nu: 1.0, alpha_u: 0.6, alpha_p: 0.7, convection: Convection::LinearUpwind, ..Default::default() };
            both(&mut gas(name, m, settings, None), ctx, prec, 3, 1e-8, name);
        }
    });
}

/// Nothing says how warm a gas is that walls shut in which let no heat through, but what it starts from.
#[test]
fn a_gas_that_is_shut_in_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        for (name, m) in meshes() {
            let settings = Settings { nu: 1.0, alpha_u: 0.6, alpha_p: 0.7, convection: Convection::LinearUpwind, ..Default::default() };
            let shut = flow_through([FlowBc::Wall([0.0; 3]), FlowBc::Wall([0.0; 3])], speed_of_gas(name), m, settings);
            both(&mut gas_of(shut, &[], None), ctx, prec, 3, 1e-8, name);
        }
    });
}

#[test]
fn a_gas_in_time_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        for (name, m) in meshes() {
            let settings = Settings { nu: 0.1, alpha_u: 0.8, convection: Convection::LimitedLinear, ..Default::default() };
            let mut s = gas(name, m, settings, None);
            // (the noise goes 4 mm in a tenth of a millisecond: through forty layers as thin as paper, where it leaves all bounds on both)
            s.start_transient(if as_thin_as_paper(name) { 1e-6 } else { 1e-4 }, TimeScheme::Bdf2);
            for step in 0..3 {
                both(&mut s, ctx, prec, 2, 1e-8, &format!("{name}, step {}", step + 1));
                s.end_step();
            }
        }
    });
}

#[test]
fn a_turbulent_gas_goes_as_on_the_processor() {
    in_all_precisions(|ctx, prec| {
        for (name, m) in meshes().into_iter().filter(|(name, _)| has_room_for_a_model(prec, name)) {
            let settings = Settings { nu: 1e-2, alpha_u: 0.6, alpha_p: 0.7, convection: Convection::LimitedLinear, ..Default::default() };
            both(&mut gas(name, m, settings, Some(Model::KOmegaSst)), ctx, prec, 3, 1e-8, name);
        }
    });
}
