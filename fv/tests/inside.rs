// SPDX-License-Identifier: AGPL-3.0-or-later
//! The automated mesh of the fluid inside parts ([`fluidcraft_fv::auto_mesh::inside`]), and the
//! flow on it, for pipes at any angle to the axes: the cells of the octree meet their walls and
//! openings in every way there is.

use fluidcraft_case::setup::{AutoMeshControls, MeshLevel};
use fluidcraft_fv::auto_mesh::inside::{plan, Bound, Fluid, Side};
use fluidcraft_fv::auto_mesh::{generate, AutoMesh, Flow};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::{FvMesh, V3};
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale};
use std::f64::consts::PI;

const SIDES: usize = 48;

/// A direction `deg` from the x axis, in no plane of the axes.
fn tilted(deg: f64) -> V3 {
    let (s, c) = deg.to_radians().sin_cos();
    let v = [c, s, 0.4 * s];
    scale(v, 1.0 / norm(v))
}

/// The three sides of a round pipe from `from` along `along`, their normals into the fluid.
fn pipe(name: &str, from: V3, along: V3, length: f64, r: f64) -> [Side; 3] {
    let a = {
        let c = cross(along, [0.0, 0.0, 1.0]);
        scale(c, 1.0 / norm(c))
    };
    let b = cross(along, a);
    let at = |x: f64, k: usize| {
        let (s, c) = (2.0 * PI * (k % SIDES) as f64 / SIDES as f64).sin_cos();
        add(add(from, scale(along, x)), add(scale(a, r * c), scale(b, r * s)))
    };
    let wall = (0..SIDES).flat_map(|k| [[at(0.0, k), at(length, k + 1), at(0.0, k + 1)], [at(0.0, k), at(length, k), at(length, k + 1)]]).collect();
    let lid = |x: f64| -> Vec<[V3; 3]> {
        let c = add(from, scale(along, x));
        (0..SIDES).map(|k| if x > 0.0 { [c, at(x, k + 1), at(x, k)] } else { [c, at(x, k), at(x, k + 1)] }).collect()
    };
    let side = |what: &str, tris, bound| Side { name: format!("{name}{what}"), tris, bound };
    [side("wall", wall, Bound::Wall), side("inlet", lid(0.0), Bound::Opening), side("outlet", lid(length), Bound::Opening)]
}

fn section(r: f64) -> f64 {
    0.5 * SIDES as f64 * r * r * (2.0 * PI / SIDES as f64).sin()
}

/// Water at `speed` through a pipe 100 mm wide and `long` diameters long.
fn meshed(deg: f64, long: f64, speed: f64, nu: f64) -> AutoMesh {
    let d = 0.1;
    let [wall, inlet, outlet] = pipe("", [0.0; 3], tilted(deg), long * d, 0.5 * d);
    let fluid = Fluid { sides: vec![wall, inlet, outlet], volumes: vec![vec![0, 1, 2]], solids: vec![], volume: section(0.5 * d) * long * d, diameter: d, throat: d };
    let flow = Flow { speed, nu, y_plus: 1.0, resolve_wall: false, inviscid: false };
    generate(&plan(&fluid, 0.0, 0, &AutoMeshControls::default(), flow).unwrap()).unwrap()
}

/// At any angle the layers stand on every wall face, no face is beyond what the solver's full
/// schemes take, and a cell has one face on an opening, unless it has nothing else to that side.
#[test]
fn a_pipe_at_any_angle_gets_a_mesh_the_full_schemes_run_on() {
    let whole = section(0.05) * 0.2;
    for deg in [0.0, 5.0, 12.5, 25.0, 45.0] {
        let made = meshed(deg, 2.0, 1.0, 1e-6);
        let m = &made.mesh;
        assert_eq!((made.quality.bad_cells, made.layers.layers, made.layers.unlayered_faces), (0, 12, 0), "{deg}°: {:?}", made.warnings);
        assert!((made.quality.detail.as_ref().unwrap().volume / whole - 1.0).abs() < 0.01, "{deg}°");
        let names: Vec<&str> = m.patches().iter().map(|p| p.name.as_str()).collect();
        assert_eq!(names, ["wall", "inlet", "outlet"]);
        let shared = ["inlet", "outlet"]
            .iter()
            .flat_map(|p| m.patch(p).unwrap().faces())
            .fold(std::collections::HashMap::<usize, usize>::new(), |mut n, f| {
                *n.entry(m.owner()[f]).or_default() += 1;
                n
            })
            .values()
            .filter(|n| **n > 1)
            .count();
        assert!(shared < 50, "{deg}°: {shared} cells have more than one face on an opening");
        let fv = FvMesh::new(made.mesh.clone());
        assert!(!fv.poor, "{deg}°: {} rough cells", fv.rough.iter().filter(|r| **r).count());
    }
}

/// A tank 0.4 m across with a pipe of 40 mm into it.
fn tank() -> Fluid {
    let (tank, feed) = (pipe("tank ", [0.0; 3], [1.0, 0.0, 0.0], 0.4, 0.2), pipe("feed ", [-0.2, 0.0, 0.0], [1.0, 0.0, 0.0], 0.25, 0.02));
    let mut sides = [tank, feed].concat();
    // the tank's own near end is wall, and the feed ends inside it
    sides[1].bound = Bound::Wall;
    sides[5].bound = Bound::Hidden;
    Fluid { sides, volumes: vec![vec![0, 1, 2], vec![3, 4, 5]], solids: vec![], volume: section(0.2) * 0.4, diameter: 0.3, throat: 0.04 }
}

/// The pipe has eight cells across, the tank the cells of its own width.
#[test]
fn a_small_opening_into_a_wide_space_gets_cells_of_its_own() {
    // (the first layer at this speed fills what a stack may take of the tank's cells, and that is too much for the pipe's)
    let flow = Flow { speed: 0.5, nu: 1e-6, y_plus: 100.0, resolve_wall: false, inviscid: false };
    let plan = plan(&tank(), 0.0, 2, &AutoMeshControls::default(), flow).unwrap();
    assert!((plan.base_size.value - 0.3 / 16.0).abs() < 1e-12);
    let made = generate(&plan).unwrap();
    assert_eq!(made.quality.bad_cells, 0, "{:?}", made.warnings);
    // the layers take their share of the pipe's finer cells, which is no fault to tell of
    let finer = made.layers.thin_widths.len();
    assert!(finer > 100 && made.layers.thin_faces * 20 < finer, "{finer} {:?}", made.layers.thin_faces);
    assert!(!made.warnings.iter().any(|w| w.contains("under half their planned thickness")), "{:?}", made.warnings);
    let m = &made.mesh;
    let across = |name: &str, d: f64| (section(0.5 * d) / m.patch(name).unwrap().len as f64).sqrt();
    // (the prisms at the rim are thinner than the rest)
    assert!(across("feed inlet", 0.04) < 0.04 / 8.0 * 1.1, "{}", across("feed inlet", 0.04));
    assert!(across("tank outlet", 0.4) > 0.3 / 16.0 * 0.6, "{}", across("tank outlet", 0.4));
    assert_eq!(m.patch("feed outlet").map_or(0, |p| p.len), 0);
}

/// All cells halve from one fidelity to the next, those of the narrow passages and the openings too: two runs that differ in
/// their fidelity then tell what the cells do to the answer. With eight across at every fidelity a box with a gap in it had
/// 1.64 million cells at Draft and 1.73 million at Standard.
#[test]
fn a_narrow_passage_gets_twice_the_cells_at_the_next_fidelity() {
    let flow = Flow { speed: 1.0, nu: 1e-6, y_plus: 100.0, resolve_wall: false, inviscid: false };
    let at = |level, proximity| plan(&tank(), 0.0, 2, &AutoMeshControls { level, proximity, ..AutoMeshControls::default() }, flow).unwrap();
    let all = [MeshLevel::Draft, MeshLevel::Standard, MeshLevel::Final].map(|level| at(level, None));
    // the hydraulic diameter of the pipe's end, which has corners
    let end = 0.04 * (PI / SIDES as f64).cos();
    for (p, across) in all.iter().zip([4.0, 8.0, 16.0]) {
        assert_eq!(p.proximity.value, Some(across));
        let (size, tank) = (p.surfaces[4].size, p.surfaces[2].size);
        assert!((size - end / across).abs() < 1e-12 && (tank - 0.3 / 2.0 / across).abs() < 1e-12, "{size} {tank}");
        // the passages that are refined are the same ones: those half as wide as the fluid and narrower
        assert!((p.base_size.value * across - 0.15).abs() < 1e-12);
    }
    // a number of yours is the same at all of them
    assert_eq!(at(MeshLevel::Draft, Some(3.0)).proximity.value, Some(3.0));
}

/// Laminar flow through a pipe at 45°, where the cells behind the openings are cut most askew, keeps
/// its size from the start. With the pressure's boundary values left from before each solve it
/// grew a hundredfold in twelve iterations.
#[test]
fn flow_through_a_pipe_at_45_degrees_does_not_grow() {
    let along = tilted(45.0);
    let (speed, nu) = (1.0, 1.0 * 0.1 / 50.0);
    let made = meshed(45.0, 2.0, speed, nu);
    let bcs = [("wall", FlowBc::Wall([0.0; 3])), ("inlet", FlowBc::inlet(move |_| scale(along, speed))), ("outlet", FlowBc::Outlet(0.0))];
    let settings = Settings { nu, alpha_p: 0.7, fresh_boundary: true, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(made.mesh), &bcs, settings).unwrap();
    s.set_velocity(|_| scale(along, speed));
    s.potential_start();
    let fastest = |s: &Simple| (0..s.m.n_cells()).map(|c| norm([0, 1, 2].map(|k| s.u[k].cells[c]))).fold(0.0, f64::max);
    assert!(fastest(&s) < 1.5, "{} m/s at the start", fastest(&s));
    let mut most = 0.0_f64;
    for _ in 0..12 {
        s.iterate();
        most = most.max(fastest(&s));
    }
    // on its way from 1 m/s everywhere to 2 m/s on the axis
    assert!((1.2..2.0).contains(&most), "{most} m/s");
    let out: f64 = s.m.mesh.patch("outlet").unwrap().faces().map(|f| s.flux[f]).sum();
    let into: f64 = s.m.mesh.patch("inlet").unwrap().faces().map(|f| s.flux[f]).sum();
    assert!((out / -into - 1.0).abs() < 1e-3 && dot(along, along) > 0.0, "{into} in, {out} out");
}
