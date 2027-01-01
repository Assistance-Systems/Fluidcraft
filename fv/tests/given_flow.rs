// SPDX-License-Identifier: AGPL-3.0-or-later
//! Sides whose flow is given: a duct that breathes through both ends, and outlets that take a share of what comes in, with fluid that gets
//! lighter on its way and with fluid that comes back.

use fluidcraft_case::species::library_gas;
use fluidcraft_fv::density::{Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::ops::{Convection, TimeScheme};
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::{PatchKind, PolyMesh};

const SHAPES: [CellShape; 4] = [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly];

/// The program's own settings for the shape, but for the relaxation of the velocity and the convection.
fn settings(shape: CellShape, nu: f64, alpha_u: f64, convection: Convection) -> Settings {
    let (alpha_p, non_orth_correctors) = match shape {
        CellShape::Tet => (0.7, 1),
        CellShape::Poly => (0.7, 0),
        _ => (1.0, 1),
    };
    Settings { nu, alpha_u, alpha_p, non_orth_correctors, convection, ..Default::default() }
}

/// A box of uneven cells from the origin to `size`, open at both ends of x, with `sides` along it.
fn box_of(shape: CellShape, cells: [usize; 3], size: V3, sides: [(&'static str, PatchKind); 4]) -> PolyMesh {
    let mut b = BlockMesh::new(cells, [0.0; 3], size).shape(shape).distort(0.2);
    for (i, (name, kind)) in sides.into_iter().enumerate() {
        b = b.side(i + 2, name, kind);
    }
    b.build().unwrap()
}

fn speed(s: &Simple, c: usize) -> f64 {
    (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt()
}

/// What goes out through `patch`, of the mass (over the reference density) if the density varies and of the volume.
fn out_through(s: &Simple, patch: &str) -> [f64; 2] {
    let faces = s.m.mesh.patches().iter().find(|p| p.name == patch).unwrap().faces();
    let mass = s.density.as_ref().map_or(&s.flux, |d| &d.mass_flux);
    faces.fold([0.0; 2], |[m, v], f| [m + mass[f], v + s.flux[f]])
}

/// The velocity at both ends goes as a sine between 1 m/s in and 1 m/s out, with smoke outside the one and none outside the other. All of
/// the air goes as the ends do, and no part of it has more smoke than what came in or less than none.
#[test]
fn a_duct_that_breathes_goes_as_its_ends_do() {
    for shape in SHAPES {
        for turbulent in [false, true] {
            let sides = ["s2", "s3", "s4", "s5"].map(|name| (name, PatchKind::Symmetry));
            let mesh = box_of(shape, [8, 4, 4], [1.0, 0.5, 0.5], sides);
            let ends = ["xmin", "xmax"].map(|end| (end, FlowBc::inlet(|_| [0.0; 3])));
            let nu = 1.5e-5;
            let mut s = Simple::new(FvMesh::new(mesh), &ends, settings(shape, nu, 0.9, Convection::LimitedLinear)).unwrap();
            if turbulent {
                s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.05, 20.0, nu), &[]).unwrap();
            }
            let smoke = ScalarSpec::passive("smoke", nu, 0.5).bc("xmin", ScalarBc::Value(1.0)).bc("xmax", ScalarBc::Value(0.0));
            let smoke = s.add_scalar(smoke).unwrap();
            let (dt, period) = (0.02, 2.0);
            let at = move |t: f64| (2.0 * std::f64::consts::PI * t / period).sin();
            s.start_transient(dt, TimeScheme::Bdf2);
            ends.iter().for_each(|(end, _)| s.follow_time(end, move |t, _| [at(t), 0.0, 0.0]).unwrap());
            let (mut worst, mut least, mut most) = (0.0f64, 1.0f64, 0.0f64);
            for step in 1..=100 {
                s.step(20, 1e-6);
                let u = at(step as f64 * dt);
                for c in 0..s.m.n_cells() {
                    worst = worst.max(((s.u[0].cells[c] - u).powi(2) + s.u[1].cells[c].powi(2) + s.u[2].cells[c].powi(2)).sqrt());
                    (least, most) = (least.min(s.scalars[smoke].field.cells[c]), most.max(s.scalars[smoke].field.cells[c]));
                }
            }
            println!("{shape:?}, turbulent {turbulent}: {worst:.1e} m/s off, smoke {least:.4} to {most:.4}");
            assert!(worst < 0.01, "{shape:?}, turbulent {turbulent}: {worst} m/s off");
            // (the time scheme lets the front of the smoke swing over: with steps of 0.05 s by 0.05 on tetrahedra, and with 0.01 s by nothing)
            assert!(least > -0.03 && most < 1.03, "{shape:?}, turbulent {turbulent}: smoke from {least} to {most}");
        }
    }
}

/// Air that a warm side heats by 200 K on its way through a duct takes up 5/3 of the room it had. An outlet that takes all of the flow lets
/// all of its mass out, and the pressure comes to rest.
#[test]
fn all_the_mass_leaves_through_an_outlet_that_takes_all_of_a_flow_that_is_heated() {
    for shape in SHAPES {
        let sides = [("warm", PatchKind::Wall), ("s3", PatchKind::Symmetry), ("s4", PatchKind::Symmetry), ("s5", PatchKind::Symmetry)];
        let mesh = box_of(shape, [16, 4, 4], [2.0, 0.5, 0.5], sides);
        let bcs = [("xmin", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("xmax", FlowBc::Outflow(1.0)), ("warm", FlowBc::Wall([1.0, 0.0, 0.0]))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings(shape, 1e-3, 0.6, Convection::LimitedLinear)).unwrap();
        s.set_velocity(|_| [1.0, 0.0, 0.0]);
        let (cold, rho, air) = (300.0, 1.2, library_gas("air").unwrap().properties);
        // 50 K·m/s through 1 m² into 0.25 m³/s
        let t = s.add_scalar(ScalarSpec::temperature(1e-3, 0.71, cold).bc("xmin", ScalarBc::Value(cold)).bc("warm", ScalarBc::Flux(50.0))).unwrap();
        let pressure = rho * 8.31446261815324 / air.molar_mass * cold;
        let law = Law::IdealGas { pressure, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air }] };
        s.enable_variable_density(VariableDensity::new(&s.m, law, ViscosityLaw::Constant(1e-3 * rho), rho, None)).unwrap();
        let mut last = 0.0;
        for it in 0..200usize {
            last = if it.is_multiple_of(20) { s.p.cells.iter().sum::<f64>() / s.m.n_cells() as f64 } else { last };
            s.iterate();
        }
        let ([came, room], [left, takes]) = (out_through(&s, "xmin"), out_through(&s, "xmax"));
        let rises = s.p.cells.iter().sum::<f64>() / s.m.n_cells() as f64 - last;
        println!("{shape:?}: mass out for 1 in {:.6}, volume {:.4}, the pressure moved by {rises:.1e} m²/s² in 20 iterations", -left / came, -takes / room);
        assert!((left + came).abs() < 1e-5 * came.abs(), "{shape:?}: {came} kg/s in and {left} out");
        assert!((takes / room + 5.0 / 3.0).abs() < 0.01, "{shape:?}: takes up {} times the room", -takes / room);
        assert!(rises.abs() < 0.01, "{shape:?}: the pressure rises by {rises} m²/s²");
    }
}

/// A T: air comes up through the middle of the floor of a duct at 5 m/s and leaves by its ends, 3 parts by the one and 7 by the other. Eddies as
/// long as the duct reach both ends, and air comes back in there. It must not bring the speed of the air it meets, or that grows.
#[test]
fn air_that_comes_back_through_an_outlet_that_takes_a_share_does_not_feed_itself() {
    for shape in SHAPES {
        let sides = [("floor", PatchKind::Wall), ("roof", PatchKind::Wall), ("s4", PatchKind::Symmetry), ("s5", PatchKind::Symmetry)];
        let mesh = box_of(shape, [24, 6, 4], [6.0, 1.0, 1.0], sides).split_patch("floor", "in", |x: V3| (x[0] - 3.0).abs() < 0.5).unwrap();
        let wall = FlowBc::Wall([0.0; 3]);
        let bcs = [("in", FlowBc::inlet(|_| [0.0, 5.0, 0.0])), ("floor", wall.clone()), ("roof", wall), ("xmin", FlowBc::Outflow(0.3)), ("xmax", FlowBc::Outflow(0.7))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings(shape, 1.5e-5, 0.6, Convection::LinearUpwind)).unwrap();
        s.limit_convection = shape == CellShape::Tet;
        let (mut fastest, mut back) = (0.0f64, 0.0f64);
        for it in 0..300 {
            s.iterate();
            if it >= 100 {
                fastest = (0..s.m.n_cells()).map(|c| speed(&s, c)).fold(fastest, f64::max);
                let ends = ["xmin", "xmax"].map(|end| s.m.mesh.patches().iter().find(|p| p.name == end).unwrap().faces());
                back = ends.into_iter().flatten().map(|f| (-s.flux[f]).max(0.0)).sum::<f64>().max(back);
            }
        }
        let [came, slow, fast] = ["in", "xmin", "xmax"].map(|p| out_through(&s, p)[1]);
        println!("{shape:?}: at most {fastest:.2} m/s, up to {back:.2} m³/s came back for {:.2} in", -came);
        assert!((slow + 0.3 * came).abs() < 1e-9 * came.abs() && (fast + 0.7 * came).abs() < 1e-9 * came.abs(), "{shape:?}: {slow} and {fast} m³/s out for {came}");
        assert!(back > 0.01, "{shape:?}: nothing came back, so this shows nothing");
        assert!(fastest < 12.0, "{shape:?}: {fastest} m/s");
    }
}
