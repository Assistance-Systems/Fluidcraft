//! A wind tunnel's physics, fluid, region and domain are setup objects, as in STAR-CCM+: the
//! fluid is the material of the tunnel's physics, its size the domain of its region and its
//! inflow the velocity its inlet is given, changed through the command layer that Studio and an
//! agent both use, undone, saved and read again, and both solvers take them from there.

use fluidcraft::case::Case;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::{BoundaryKind, Domain, DomainUnit, InletGiven};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

/// The kinematic viscosity and density the lattice Boltzmann solver runs with.
fn lattice_fluid(c: &Case) -> (f64, f64) {
    let o = c.tunnel_opts();
    (o.nu, o.rho)
}

fn library(name: &str) -> fluidcraft_case::setup::Material {
    fluidcraft_case::setup::material(name).unwrap()
}

#[test]
fn the_tunnels_fluid_is_its_physics_material() {
    let mut s = Session::default();
    // a new case flows with the library's air
    let air = library("Air");
    assert_eq!(s.case.tunnel_material().map(|m| (m.name, m.density, m.viscosity)), Some(("Air".into(), 1.225, 1.789e-5)));
    assert_eq!(lattice_fluid(&s.case), (air.nu(), air.density));
    assert_eq!(ok(&mut s, "case.get", json!({}))["tunnel"]["fluid"], "Air");

    // change the material: the lattice takes its values, and the reply says so
    ok(&mut s, "material.set", json!({"material": {"name": "Air", "density": 1.3, "viscosity": 2.0e-5}}));
    assert_eq!(lattice_fluid(&s.case), (2.0e-5 / 1.3, 1.3));
    let t = &ok(&mut s, "case.get", json!({}))["tunnel"];
    assert_eq!((t["fluid"].as_str(), t["rho_kg_m3"].as_f64()), (Some("Air"), Some(1.3)));

    // pick another material for the physics: the tunnel's fluid is that one
    ok(&mut s, "physics.set", json!({"name": "Fluid", "phases": {"type": "single", "material": "Water"}}));
    let water = library("Water");
    assert_eq!(lattice_fluid(&s.case), (water.nu(), water.density));
    assert_eq!(s.case.tunnel.rho, water.density, "the tunnel's own numbers follow");
    // the finite-volume solver reads the same material
    assert_eq!(fluidcraft_api::fields::fv_reference(&s.case, None).density, water.density);

    // undo one step at a time
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(lattice_fluid(&s.case), (2.0e-5 / 1.3, 1.3));
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(lattice_fluid(&s.case), (air.nu(), air.density));
    ok(&mut s, "case.redo", json!({}));
    assert_eq!(lattice_fluid(&s.case), (2.0e-5 / 1.3, 1.3));

    // case.set's fluid picks the library's material, its nu and rho go to the material
    ok(&mut s, "case.set", json!({"fluid": "sea_water"}));
    assert_eq!(s.case.tunnel_material().map(|m| m.name), Some("Sea water".into()));
    assert_eq!(lattice_fluid(&s.case).1, library("Sea water").density);
    ok(&mut s, "case.set", json!({"rho": 1000.0}));
    let m = s.case.tunnel_material().unwrap();
    assert_eq!((m.name.as_str(), m.density), ("Sea water", 1000.0));
    assert!(s.case.setup.materials.by_name("Sea water").is_some(), "the case has its own copy now");

    // the case file keeps it
    let back = Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
    assert_eq!(back.tunnel_material(), s.case.tunnel_material());
    assert_eq!(lattice_fluid(&back), lattice_fluid(&s.case));
}

/// A case saved before the fluid came from the material opens with the fluid it had: its
/// tunnel's viscosity and density, which the lattice Boltzmann solver ran with.
#[test]
fn an_older_case_keeps_its_fluid() {
    // the tunnel and the template's material as FluidCraft wrote them before (air of 1.2 kg/m³)
    let mut old = Case::from_tunnel(fluidcraft::tunnel::TunnelOpts { nu: 1.5e-5, rho: 1.2, ..Default::default() });
    let text = old.to_toml().unwrap();
    assert!(text.contains("rho = 1.2"), "{text}");
    let c = Case::from_toml(&text).unwrap();
    let m = c.tunnel_material().unwrap();
    assert_eq!((m.name.as_str(), m.density, m.viscosity), ("Air", 1.2, 1.8e-5));
    assert_eq!(lattice_fluid(&c), (1.5e-5, 1.2));

    // a material changed on its own (the finite-volume solver took it, the lattice the tunnel's)
    old.setup.materials.0[0].density = 1.25;
    let text = old.to_toml().unwrap().replace("rho = 1.25", "rho = 1.2");
    let c = Case::from_toml(&text).unwrap();
    assert_eq!(c.tunnel_material().unwrap().density, 1.2, "the lattice Boltzmann case keeps the tunnel's fluid");
    assert_eq!(lattice_fluid(&c).1, 1.2);

    // a file without the fluid in its tunnel table and without a setup: the air of then
    let v2 = "fluidcraft_case = 2\n[tunnel]\nstl = \"part.stl\"\nspeed = 12.0\n";
    let c = Case::from_toml(v2).unwrap();
    assert_eq!(lattice_fluid(&c), (1.5e-5, 1.2));
    assert_eq!(c.tunnel_material().map(|m| m.name), Some("Air".into()));
}

/// A binding of the tunnel's density made before still works: the material follows it.
#[test]
fn a_binding_of_the_tunnels_density_moves_the_material() {
    let mut s = Session::default();
    ok(&mut s, "parameter.add", json!({"name": "rho", "value": "1.1 kg/m^3"}));
    ok(&mut s, "value.bind", json!({"node": "tunnel", "field": "rho", "expression": "${rho}"}));
    assert_eq!(s.case.tunnel_material().unwrap().density, 1.1);
    assert_eq!(lattice_fluid(&s.case).1, 1.1);
    // the material's density shows that it follows the binding
    let fields: Vec<String> = fluidcraft_api::parameters::bound_fields(&s.case, "materials/Air").into_iter().map(|(f, _)| f).collect();
    assert_eq!(fields, ["density"]);
    ok(&mut s, "value.unbind", json!({"node": "materials/Air", "field": "density"}));
    assert!(s.case.bindings.is_empty());
    // a new binding goes on the material itself, also its viscosity
    ok(&mut s, "value.bind", json!({"node": "materials/Air", "field": "viscosity", "expression": "2e-5 Pa*s"}));
    assert_eq!(lattice_fluid(&s.case).0, 2e-5 / 1.1);
}

/// The tunnel's size is its region's domain: six free lengths named by axis, in part lengths or
/// metres, set through region.set, undone and saved. Both solvers take a domain you set; an
/// automatic one is each solver's own.
#[test]
fn the_tunnels_size_is_its_regions_domain() {
    let mut s = Session::default();
    // a box 4 m along X, 1 m along Y and 2 m along Z: a part length of 4 m, a frontal size of 2 m
    ok(&mut s, "parts.add", json!({"name": "Box", "source": {"type": "box", "size": [4.0, 1.0, 2.0]}}));
    let size = [4.0, 1.0, 2.0];
    let domain = |s: &Session| s.case.setup.regions.get(0).unwrap().domain.clone();
    let lattice = |s: &Session| fluidcraft::tunnel::extents(size, s.case.tunnel_opts().domain.as_ref());
    let fv = |s: &Session| {
        let p = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
        (p.min, p.max)
    };
    // a new tunnel's domain is automatic: the lattice's own tunnel in frontal sizes (2, 5, 1.5),
    // the finite-volume mesh's 2, 6 and 2 part lengths
    assert_eq!(domain(&s), Domain::automatic());
    assert_eq!(s.case.tunnel_opts().domain, None);
    assert_eq!(lattice(&s), [[4.0, 10.0], [3.0, 3.0], [3.0, 3.0]]);
    assert_eq!(fv(&s), ([-10.0, -8.5, -9.0], [26.0, 8.5, 9.0]));

    // lengths of your own, the floor at the box's lowest point: both solvers take them
    let mine = json!({"x_min": 3.0, "x_max": 8.0, "y_min": 2.0, "y_max": 1.0, "z_min": 0.0, "z_max": 2.0});
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": mine}));
    let d = domain(&s);
    assert_eq!((d.sides(), d.unit, d.automatic), ([3.0, 8.0, 2.0, 1.0, 0.0, 2.0], DomainUnit::PartLengths, false));
    assert_eq!(s.case.tunnel_opts().domain.as_ref(), Some(&d));
    assert_eq!(lattice(&s), [[12.0, 32.0], [8.0, 4.0], [0.0, 8.0]]);
    assert_eq!(fv(&s), ([-14.0, -8.5, -1.0], [34.0, 4.5, 9.0]));
    // the lattice spans it: 16 cells of 0.125 m across the 2 m front, and a layer outside the inlet and the outlet
    let o = s.case.tunnel_opts();
    assert_eq!(fluidcraft::tunnel::layout(size, 16, o.domain.as_ref(), o.faces.as_ref()), ([48 * 8 + 2, 13 * 8, 10 * 8], 0.125));

    // in metres
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"x_min": 5.0, "x_max": 20.0, "y_min": 3.0, "y_max": 3.0, "z_min": 0.0, "z_max": 4.0, "unit": "metres"}}));
    assert_eq!(lattice(&s), [[5.0, 20.0], [3.0, 3.0], [0.0, 4.0]]);
    assert_eq!(fv(&s), ([-7.0, -3.5, -1.0], [22.0, 3.5, 5.0]));
    // undone and done again
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(domain(&s), d);
    ok(&mut s, "case.redo", json!({}));
    assert_eq!(domain(&s).unit, DomainUnit::Metres);
    // the case file keeps it
    let back = Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
    assert_eq!(back.setup.regions.get(0).unwrap().domain, domain(&s));
    assert_eq!(back.tunnel_opts().domain, s.case.tunnel_opts().domain);

    // a length below zero is refused; automatic again is each solver's own
    let bad = json!({"name": "Tunnel", "domain": {"x_min": -1.0, "x_max": 5.0, "y_min": 2.0, "y_max": 2.0, "z_min": 2.0, "z_max": 2.0}});
    assert!(execute(&mut s, "region.set", bad).is_err());
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"automatic": true}}));
    assert_eq!((domain(&s), s.case.tunnel_opts().domain), (Domain::automatic(), None));
}

/// A domain written with the names it had (upstream, downstream, sides for both Y, above,
/// below) reads with its sides by axis; the template's own is automatic, as the lattice
/// Boltzmann solver ran it.
#[test]
fn an_older_domain_reads_by_axis() {
    let old: Domain = serde_json::from_value(json!({"upstream": 1.0, "downstream": 4.0, "sides": 1.5, "above": 2.0, "below": 0.0})).unwrap();
    assert_eq!((old.sides(), old.automatic), ([1.0, 4.0, 1.5, 1.5, 0.0, 2.0], false));
    let template: Domain = serde_json::from_value(json!({"upstream": 2.0, "downstream": 6.0, "sides": 2.0, "above": 2.0, "below": 2.0})).unwrap();
    assert_eq!(template, Domain::automatic());
    // the same lengths given by axis are yours
    let mine: Domain = serde_json::from_value(json!({"x_min": 2.0, "x_max": 6.0, "y_min": 2.0, "y_max": 2.0, "z_min": 2.0, "z_max": 2.0})).unwrap();
    assert!(!mine.automatic);
    // a side left out is an error
    assert!(serde_json::from_value::<Domain>(json!({"x_min": 2.0})).is_err());
    // a case file with the old names: the lattice's own tunnel, as it ran
    let text = Case::default().to_toml().unwrap();
    let new = "x_min = 2.0\nx_max = 6.0\ny_min = 2.0\ny_max = 2.0\nz_min = 2.0\nz_max = 2.0\nunit = \"part_lengths\"\nautomatic = true\n";
    assert!(text.contains(new), "{text}");
    let c = Case::from_toml(&text.replace(new, "upstream = 2.0\ndownstream = 6.0\nsides = 2.0\nabove = 2.0\nbelow = 2.0\n")).unwrap();
    assert_eq!(c.setup.regions.get(0).unwrap().domain, Domain::automatic());
    assert_eq!(c.tunnel_opts().domain, None);
}

/// An inlet's velocity is given as its speed and direction, its components, or normal to the
/// boundary: set through boundary.set, undone, saved and read again. The lattice Boltzmann
/// tunnel takes each face's velocity, and the check reports an inlet that points out of the
/// domain or has no direction, with the fix.
#[test]
fn an_inlets_velocity_is_given_three_ways() {
    let mut s = Session::default();
    let speed = s.case.tunnel.speed;
    let inlet = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind.clone();
    let set = |s: &mut Session, kind: Value| ok(s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": kind}));
    let lattice_inflow = |s: &Session| s.case.tunnel_opts().faces.unwrap().velocity[0][0];
    let issue = |s: &Session, rule: &str| s.case.issues().into_iter().find(|i| i.rule == rule);
    // a new tunnel's inlet: its speed and direction, +X, saved as before
    assert_eq!(inlet(&s), BoundaryKind::inlet(speed, [1.0, 0.0, 0.0]));
    assert!(!s.case.to_toml().unwrap().contains("given"));

    // pointing out of the tunnel through its −X side: the check says so and lets it in normal
    set(&mut s, json!({"type": "inlet", "speed": speed, "direction": [-1.0, 0.0, 0.0]}));
    let i = issue(&s, "boundary.inlet_outward").expect("an inlet that points out");
    assert!(i.message.contains("\u{2212}X"), "{}", i.message);
    let fix = i.fix.unwrap();
    ok(&mut s, &fix.command, fix.params);
    assert_eq!(inlet(&s), BoundaryKind::Inlet { speed, direction: [-1.0, 0.0, 0.0], given: InletGiven::Normal });
    assert!(issue(&s, "boundary.inlet_outward").is_none());
    // the lattice's −X face lets the flow in along +X, normal to it
    assert_eq!(lattice_inflow(&s), [speed, 0.0, 0.0]);
    // saved and read again
    let back = Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
    assert_eq!(back.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind, inlet(&s));
    // undone: it points out again
    ok(&mut s, "case.undo", json!({}));
    assert!(matches!(inlet(&s), BoundaryKind::Inlet { given: InletGiven::SpeedAndDirection, .. }));
    assert_eq!(lattice_inflow(&s), [-speed, 0.0, 0.0]);

    // its components, 3 m/s along X and 4 along Y: the tunnel runs at 5 m/s, yawed towards +Y
    set(&mut s, json!({"type": "inlet", "speed": 5.0, "direction": [0.6, 0.8, 0.0], "given": "components"}));
    assert_eq!(s.case.tunnel.speed, 5.0);
    let v = lattice_inflow(&s);
    assert!((v[0] - 3.0).abs() < 1e-12 && (v[1] - 4.0).abs() < 1e-12 && v[2] == 0.0, "{v:?}");
    assert!(issue(&s, "boundary.inlet_outward").is_none());

    // no direction: an error, and the same fix
    set(&mut s, json!({"type": "inlet", "speed": 5.0, "direction": [0.0, 0.0, 0.0]}));
    let i = issue(&s, "boundary.inlet_direction").expect("an inlet without a direction");
    assert!(i.is_error());
    let fix = i.fix.unwrap();
    ok(&mut s, &fix.command, fix.params);
    assert!(issue(&s, "boundary.inlet_direction").is_none());
    assert_eq!(lattice_inflow(&s), [5.0, 0.0, 0.0]);
}

/// The boundary types a region's physics can use, as Studio's type picker greys them out: a
/// wind tunnel of air has no calm sea, wave inlet or free stream; a gas has a free stream.
#[test]
fn a_boundary_takes_the_types_its_physics_can_use() {
    let mut s = Session::default();
    let allowed = |s: &mut Session| -> Vec<(String, bool)> {
        let out = ok(s, "boundary.choices", json!({"region": "Tunnel"}));
        out["choices"].as_array().unwrap().iter().map(|c| (c["value"].as_str().unwrap().to_string(), c["allowed"].as_bool().unwrap())).collect()
    };
    let is = |v: &[(String, bool)], key: &str| v.iter().find(|(k, _)| k == key).unwrap().1;
    let v = allowed(&mut s);
    assert_eq!(v.iter().map(|(k, _)| k.as_str()).take(8).collect::<Vec<_>>(), ["wall", "slip_wall", "inlet", "outlet", "symmetry", "calm_sea", "wave_inlet", "free_stream"]);
    assert!(["wall", "slip_wall", "inlet", "outlet", "symmetry"].iter().all(|k| is(&v, k)));
    assert!(!is(&v, "calm_sea") && !is(&v, "wave_inlet") && !is(&v, "free_stream"));
    let c = s.case.setup.boundary_choices("Tunnel");
    assert!(c.iter().find(|c| c.value == "free_stream").unwrap().why_not.as_deref().unwrap().contains("ideal gas"));
    // an ideal gas: a free stream
    ok(&mut s, "physics.set", json!({"name": "Fluid", "equation_of_state": {"type": "ideal_gas"}}));
    assert!(is(&allowed(&mut s), "free_stream"));
    assert!(execute(&mut s, "boundary.choices", json!({"region": "Nowhere"})).is_err());
}

/// A generated block mesh is the box of the region's domain: once the domain changes it is out
/// of date, and says so.
#[test]
fn a_generated_block_mesh_is_out_of_date_once_the_domain_changes() {
    let mut s = Session::default();
    ok(&mut s, "parts.add", json!({"name": "Box", "source": {"type": "box", "size": [4.0, 1.0, 2.0]}}));
    ok(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}}));
    let status = |s: &mut Session| ok(s, "mesh.status", json!({"mesh": "Block"}));
    ok(&mut s, "mesh.make", json!({"mesh": "Block"}));
    assert_eq!(status(&mut s)["up_to_date"], true);
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"x_min": 3.0, "x_max": 8.0, "y_min": 2.0, "y_max": 1.0, "z_min": 0.0, "z_max": 2.0}}));
    let st = status(&mut s);
    assert_eq!(st["up_to_date"], false, "{st}");
    assert_eq!(st["why"][0], "domain changed: automatic → −X 3, +X 8, −Y 2, +Y 1, −Z 0, +Z 2 part lengths", "{st}");
    // made again, it spans the domain: 3 part lengths of 4 m towards −X, 8 towards +X
    ok(&mut s, "mesh.make", json!({"mesh": "Block"}));
    assert_eq!(status(&mut s)["up_to_date"], true);
    let r = fluidcraft_api::mesh::recipe(&s.case, "Block", None).unwrap();
    let made = r.make().unwrap();
    let (lo, hi) = made.mesh.bounds();
    assert!((lo[0] + 14.0).abs() < 1e-9 && (hi[0] - 34.0).abs() < 1e-9, "{lo:?} {hi:?}");
}

/// A box of `size` (m) as one ASCII solid, in `dir`.
fn box_stl(dir: &std::path::Path, size: [f64; 3]) -> std::path::PathBuf {
    use std::io::Write;
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("box.stl");
    let q = |a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]| [[a, b, c], [a, c, d]];
    let faces = [
        q([0., 0., 0.], [0., 1., 0.], [1., 1., 0.], [1., 0., 0.]),
        q([0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]),
        q([0., 0., 0.], [1., 0., 0.], [1., 0., 1.], [0., 0., 1.]),
        q([0., 1., 0.], [0., 1., 1.], [1., 1., 1.], [1., 1., 0.]),
        q([0., 0., 0.], [0., 0., 1.], [0., 1., 1.], [0., 1., 0.]),
        q([1., 0., 0.], [1., 1., 0.], [1., 1., 1.], [1., 0., 1.]),
    ];
    let mut f = std::fs::File::create(&stl).unwrap();
    writeln!(f, "solid box").unwrap();
    for t in faces.iter().flatten() {
        writeln!(f, "facet normal 0 0 0\nouter loop").unwrap();
        for v in t {
            writeln!(f, "vertex {} {} {}", v[0] * size[0], v[1] * size[1], v[2] * size[2]).unwrap();
        }
        writeln!(f, "endloop\nendfacet").unwrap();
    }
    writeln!(f, "endsolid box").unwrap();
    stl
}

/// A part that stands on the ground (a car, a building) is a choice of the new case: the floor
/// of the tunnel touches its lowest point, with the other sides as the solver gives them.
#[test]
fn a_part_on_the_ground_has_the_floor_at_its_lowest_point() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-ground-{}", std::process::id()));
    let stl = box_stl(&dir, [4.0, 1.0, 2.0]);
    let domain = |s: &Session| s.case.setup.regions.get(0).unwrap().domain.clone();
    // left out, the part floats in the middle of the tunnel
    let mut s = Session::default();
    ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": stl, "scale": 1.0}}));
    assert_eq!(domain(&s), Domain::automatic());
    // the case of a command runs until its answer stands still, as one that Studio makes
    assert!(s.case.stopping.iter().any(|c| c.enabled && c.name == "Drag coefficient converged"), "{:?}", s.case.stopping);
    // on: the domain stays automatic, each solver's own but for the floor, which is at the part
    let mut s = Session::default();
    let r = ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": stl, "scale": 1.0, "ground": true}}));
    assert_eq!(domain(&s), Domain::automatic_on_ground());
    // it says how the part stands in the stream, and nothing else
    assert_eq!(r["notes"], json!(["Part is 4 m along the flow, 1 m across it and 2 m high"]));
    // its floor row says why it is 0, the others stay automatic
    let all = ok(&mut s, "value.list", json!({}));
    let rows: Vec<&serde_json::Value> = all["values"].as_array().unwrap().iter().filter(|r| r["node"] == "regions/Tunnel").collect();
    let floor = rows.iter().find(|r| r["field"] == "domain.z_min").unwrap();
    assert_eq!((floor["value"].clone(), floor["auto"].clone()), (json!(0.0), json!(true)), "{floor}");
    assert!(floor["explain"].as_str().unwrap().contains("floor is at the part's lowest point"), "{floor}");
    assert!(rows.iter().filter(|r| r["field"] != "domain.z_min").all(|r| r["auto"] == true && r["explain"].as_str().unwrap().contains("automatic")), "{rows:?}");
    // the lattice Boltzmann tunnel keeps its 2, 5 and 1.5 frontal sizes (2 m) but for the floor
    assert_eq!(fluidcraft::tunnel::extents([4.0, 1.0, 2.0], s.case.tunnel_opts().domain.as_ref()), [[4.0, 10.0], [3.0, 3.0], [0.0, 3.0]]);
    // and the finite-volume solver its own 6 part lengths (4 m) behind it and 2 to the sides, with the floor at the
    // part, and an inlet as far out as its front of 2 m² asks for on the ground: 12 m before the middle of the part
    ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    assert_eq!(domain(&s).metres([4.0, 1.0, 2.0]), [[10.0, 24.0], [8.0, 8.0], [0.0, 8.0]]);
    // the floor survives saving and opening the case
    let again = fluidcraft::case::Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
    assert_eq!(again.setup.regions.get(0).unwrap().domain, Domain::automatic_on_ground());
    // a part in millimetres: no size is read, the same domain
    let mm = box_stl(&dir.join("mm"), [4000.0, 1000.0, 2000.0]);
    let mut s = Session::default();
    ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": mm, "ground": true}}));
    assert_eq!(domain(&s), Domain::automatic_on_ground());
    // no part yet: nothing to read, and nothing to say: the floor is at the part once it is there
    let mut s = Session::default();
    let r = ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "ground": true}}));
    assert_eq!(domain(&s), Domain::automatic_on_ground());
    assert!(r.get("notes").is_none(), "{r}");
    // the form asks for it
    let forms = ok(&mut s, "template.list", json!({}));
    let tunnel = forms["templates"].as_array().unwrap().iter().find(|t| t["template"] == "wind_tunnel").unwrap().clone();
    assert!(tunnel["inputs"].as_array().unwrap().iter().any(|i| i["name"] == "ground" && i["kind"] == "bool"), "{tunnel}");
    std::fs::remove_dir_all(&dir).ok();
}
