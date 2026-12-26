// SPDX-License-Identifier: AGPL-3.0-or-later
//! An outlet that prevents backflow: where the fluid would come in it is a wall that the flow slides along, whatever
//! the pressure outside is, and it opens when the fluid would go out against that pressure.

use fluidcraft_case::species::library_gas;
use fluidcraft_fv::density::{Compressible, Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

const P0: f64 = 101_325.0;
const T0: f64 = 300.0;

fn fastest(s: &Simple) -> f64 {
    (0..s.m.n_cells()).map(|c| [0, 1, 2].iter().map(|&i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt()).fold(0.0, |a, v| if v.is_nan() || v > a { v } else { a })
}

/// A channel 2 m long and 0.2 m high with an opening in its roof over the last half metre.
fn channel(opening: FlowBc) -> Simple {
    let mesh = BlockMesh::new_2d(80, 16, [0.0, 0.0], [2.0, 0.2], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "end", PatchKind::Patch)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "roof", PatchKind::Wall)
        .build()
        .unwrap()
        .split_patch("roof", "opening", |x| x[0] > 1.5)
        .unwrap();
    let still = || FlowBc::Wall([0.0; 3]);
    let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("end", FlowBc::Outlet(0.0)), ("floor", still()), ("roof", still()), ("opening", opening)];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.01, ..Default::default() }).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s
}

/// With a higher pressure outside, the closed opening is a wall the flow slides along, the same one whatever that
/// pressure is. The pressure outside pushed the fluid under the opening down all the same, though none came in after it.
///
/// What is left between the two is at the corner where the roof stops holding the fluid back: the outlet leaves the
/// velocity towards the wall in the cells next to it alone, which a slip wall slows by friction. It gets smaller with the
/// cells (0.061, 0.051 and 0.042 m/s with 80, 160 and 320 cells along the channel).
#[test]
fn a_closed_outlet_is_a_wall_that_the_flow_slides_along() {
    let settled = |mut s: Simple| {
        for _ in 0..1500 {
            s.iterate();
        }
        s
    };
    let far = |a: &Simple, b: &Simple| (0..a.m.n_cells()).map(|c| (0..2).map(|i| (a.u[i].cells[c] - b.u[i].cells[c]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
    let slip = settled(channel(FlowBc::Symmetry));
    let closed = [2.0, 50.0].map(|outside| {
        let mut s = channel(FlowBc::Outlet(outside));
        s.prevent_backflow("opening").unwrap();
        let s = settled(s);
        let r = s.outlet_reports().into_iter().find(|r| r.patch == "opening").unwrap();
        assert_eq!((r.closed_faces, r.faces, r.volume_flow), (20, 20, 0.0));
        assert!((r.pressure - outside).abs() < 1e-12, "the report has the pressure outside: {}", r.pressure);
        let n = s.m.n_cells();
        let (off, mean) = (far(&s, &slip), (0..n).map(|c| (s.u[0].cells[c] - slip.u[0].cells[c]).abs()).sum::<f64>() / n as f64);
        println!("{outside} m²/s² outside: {off:.2e} m/s from a slip wall in the worst cell, {mean:.2e} m/s in the mean, fastest {:.4} and {:.4} m/s", fastest(&s), fastest(&slip));
        assert!(off < 0.08 && mean < 1e-3, "{off} m/s from the flow along a slip wall in the worst cell, {mean} m/s in the mean");
        s
    });
    let off = far(&closed[0], &closed[1]);
    assert!(off < 1e-9, "the pressure outside a wall changes the flow by {off} m/s");
}

/// A tube of air, closed but for an inlet and an outlet.
fn tube(speed: f64, outside: f64) -> Simple {
    let mesh = BlockMesh::new_2d(50, 1, [0.0, 0.0], [1.0, 0.02], 0.02)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let air = library_gas("air").unwrap().properties;
    let rho = P0 / (air.gas_constant() * T0);
    let bcs = [("inlet", FlowBc::inlet(move |_| [speed, 0.0, 0.0])), ("outlet", FlowBc::Outlet(outside / rho)), ("bottom", FlowBc::Symmetry), ("top", FlowBc::Symmetry)];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1.8e-5 / rho, alpha_u: 0.8, alpha_p: 1.0, ..Default::default() }).unwrap();
    let t = s.add_scalar(ScalarSpec::temperature(1.8e-5 / rho, 0.71, T0).bc("inlet", ScalarBc::Value(T0))).unwrap();
    let law = Law::IdealGas { pressure: P0, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air.clone() }] };
    s.enable_variable_density(VariableDensity::new(&s.m, law, ViscosityLaw::Constant(1.8e-5), rho, None)).unwrap();
    s.enable_compressible(Compressible::new(air.specific_heat, 0.71)).unwrap();
    s.prevent_backflow("outlet").unwrap();
    s
}

#[test]
fn a_gas_at_rest_stays_at_rest_behind_a_closed_outlet() {
    let mut s = tube(0.0, 0.6 * P0);
    s.start_transient(1e-3, TimeScheme::Bdf2);
    for _ in 0..20 {
        s.step(20, 1e-10);
    }
    let dp = s.p.cells.iter().map(|p| (p * 1.177).abs()).fold(0.0, f64::max);
    println!("fastest {:.2e} m/s, pressure moved {dp:.2e} Pa", fastest(&s));
    assert!(fastest(&s) < 1e-6 && dp < 1e-3 * P0, "{} m/s, {dp} Pa", fastest(&s));
}

/// Air is blown into the tube at 5 m/s and 300 K, and the outlet holds 0.6 bar over what the tube starts with. Its
/// pressure rises as dp/dt = γ p u/L (the enthalpy that comes in, all of it kept): p = p₀ exp(γ u t/L), and passes that
/// outside after 67 ms. The outlet opens then, and what comes in goes out, but for what the tube takes more of as the
/// air that was heated by the filling leaves.
#[test]
fn a_tube_of_gas_fills_up_until_its_outlet_opens() {
    let (u, over) = (5.0, 0.6 * P0);
    let mut s = tube(u, over);
    let air = library_gas("air").unwrap().properties;
    let (r, cp) = (air.gas_constant(), air.specific_heat);
    let (gamma, rho) = (cp / (cp - r), P0 / (r * T0));
    let opens = (1.6f64).ln() / (gamma * u);
    let dt = 5e-4;
    s.start_transient(dt, TimeScheme::Bdf2);
    let held = |s: &Simple| s.density.as_ref().unwrap().cells.iter().zip(s.m.mesh.cell_volumes()).map(|(r, v)| r * v).sum::<f64>();
    let (mut top, mut opened, mut inflow, mut outflow, mut before) = (0.0f64, None, 0.0, 0.0, 0.0);
    let steps = (4.0 * opens / dt) as usize;
    for k in 1..=steps {
        s.step(20, 1e-8);
        let t = k as f64 * dt;
        let p = P0 + rho * s.p.cells.iter().sum::<f64>() / 50.0;
        top = top.max(fastest(&s));
        let report = s.outlet_reports().into_iter().find(|r| r.patch == "outlet").unwrap();
        if t < 0.9 * opens {
            let exact = P0 * (gamma * u * t / 1.0).exp();
            assert!((p - exact).abs() < 0.03 * P0, "after {t} s: {p} Pa against {exact}");
            assert_eq!(report.volume_flow, 0.0, "after {t} s");
        }
        if report.volume_flow > 0.0 && opened.is_none() {
            opened = Some(t);
        }
        // (sound runs to and fro in the tube once the outlet has opened, so the flows are those of the whole last half)
        if 2 * k <= steps {
            before = held(&s);
        } else {
            let d = s.density.as_ref().unwrap();
            let at = |patch: &str| s.m.mesh.patches().iter().find(|p| p.name == patch).unwrap().faces().map(|f| d.mass_flux[f]).sum::<f64>();
            inflow -= at("inlet") * dt;
            outflow += at("outlet") * dt;
        }
    }
    let more = held(&s) - before;
    println!("opened after {opened:?} s (theory {opens}), fastest {top} m/s; in the last half {inflow} came in, {outflow} went out and {more} stayed");
    assert!((opened.unwrap() - opens).abs() < 0.1 * opens, "{opened:?} against {opens}");
    // (the second-order scheme closes the balance to within half a step's change)
    assert!((inflow - outflow - more).abs() < 5e-3 * inflow && outflow > 0.8 * inflow, "{outflow} went out of the {inflow} that came in, and {more} stayed");
    assert!(top < 4.0 * u, "the fastest it ever was: {top} m/s");
}

/// A chimney 1 m high full of air at 600 K, open below. Its draught is (1 − 300/600) g · 1 m = 4.905 m²/s²: against a
/// little less pressure at the top it flows, against a little more it stands still behind the closed top.
#[test]
fn a_closed_outlet_opens_as_soon_as_the_draught_is_stronger_than_the_pressure_outside() {
    let run = |outside: f64| {
        let mesh = BlockMesh::new_2d(4, 10, [0.0, 0.0], [0.2, 1.0], 0.1)
            .side(0, "left", PatchKind::Symmetry)
            .side(1, "right", PatchKind::Symmetry)
            .side(2, "bottom", PatchKind::Patch)
            .side(3, "top", PatchKind::Patch)
            .build()
            .unwrap();
        let bcs = [("left", FlowBc::Symmetry), ("right", FlowBc::Symmetry), ("bottom", FlowBc::Outlet(0.0)), ("top", FlowBc::Outlet(outside))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.05, ..Default::default() }).unwrap();
        let t = s.add_scalar(ScalarSpec::temperature(0.05, 0.71, 600.0)).unwrap();
        s.set_scalar_backflow(t, "bottom", 600.0).unwrap();
        let air = library_gas("air").unwrap().properties;
        let rho = P0 / (air.gas_constant() * T0);
        let law = Law::IdealGas { pressure: P0, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air }] };
        s.enable_variable_density(VariableDensity::new(&s.m, law, ViscosityLaw::Constant(0.05 * rho), rho, Some([0.0, -9.81, 0.0]))).unwrap();
        s.prevent_backflow("top").unwrap();
        for _ in 0..600 {
            s.iterate();
        }
        let r = s.outlet_reports().into_iter().find(|r| r.patch == "top").unwrap();
        println!("{outside} m²/s² outside: {r:?}, fastest {:.4} m/s", fastest(&s));
        (r, fastest(&s))
    };
    let (closed, still) = run(5.0);
    assert!(closed.closed_faces == closed.faces && still < 1e-6, "{closed:?}, {still} m/s");
    let (open, flows) = run(4.8);
    assert!(open.closed_faces == 0 && open.volume_flow > 0.0 && flows > 0.05, "{open:?}, {flows} m/s");
}
