// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solar loads in the finite-volume solver: a flat roof takes exactly α (E_bn cos θ + E_dh), a
//! box shades the ground behind it, the sun through a window lights a patch of the floor, the
//! sun warms a closed room by what its walls absorb, and the sun moves on with a transient
//! run's time.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solar::{SolarLoad, SunPosition};
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{Patch, PatchKind, PolyMesh, V3};
use serde_json::{json, Value};

/// `mesh` without the cells whose centres lie inside the box from `lo` to `hi`: their faces
/// with the cells kept become patch `name`, a wall.
fn carve(mesh: &PolyMesh, lo: V3, hi: V3, name: &str) -> PolyMesh {
    let cc = mesh.cell_centres();
    let inside = |c: usize| (0..3).all(|k| cc[c][k] > lo[k] && cc[c][k] < hi[k]);
    let mut id = vec![usize::MAX; mesh.n_cells()];
    let mut n = 0;
    for (c, v) in id.iter_mut().enumerate() {
        if !inside(c) {
            *v = n;
            n += 1;
        }
    }
    let (own, nei) = (mesh.owner(), mesh.neighbour());
    let (mut faces, mut owner, mut neighbour, mut cut) = (vec![], vec![], vec![], vec![]);
    for f in 0..mesh.n_internal_faces() {
        let (o, b) = (own[f], nei[f]);
        match (inside(o), inside(b)) {
            (false, false) => {
                faces.push(mesh.face(f).to_vec());
                owner.push(id[o]);
                neighbour.push(id[b]);
            }
            (false, true) => cut.push((mesh.face(f).to_vec(), id[o])),
            (true, false) => {
                let mut p = mesh.face(f).to_vec();
                p.reverse();
                cut.push((p, id[b]));
            }
            (true, true) => {}
        }
    }
    let mut patches = vec![];
    for p in mesh.patches() {
        let start = faces.len();
        for f in p.faces().filter(|&f| !inside(own[f])) {
            faces.push(mesh.face(f).to_vec());
            owner.push(id[own[f]]);
        }
        patches.push(Patch {
            name: p.name.clone(),
            kind: p.kind,
            start,
            len: faces.len() - start,
        });
    }
    let start = faces.len();
    for (p, o) in cut {
        faces.push(p);
        owner.push(o);
    }
    patches.push(Patch {
        name: name.into(),
        kind: PatchKind::Wall,
        start,
        len: faces.len() - start,
    });
    PolyMesh::new(mesh.points().to_vec(), faces, owner, neighbour, patches).unwrap()
}

fn setup(gravity: [f64; 3], boundaries: Value, solar: Value, time: &str) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": time, "turbulence": "laminar",
                     "gravity": gravity, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "energy": {"initial_temperature": 293.15}, "solar": solar}],
        "regions": [{"name": "Site", "physics": "Air", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

/// The absorbed flux and the sunlit flag of every wall face, with the face centres.
fn faces(s: &FvSolver) -> Vec<(V3, f64, bool, String)> {
    let m = &s.flow.m.mesh;
    let run = s.solar().unwrap();
    run.faces()
        .map(|(f, q, lit)| {
            let p = m.patch_of_face(f).unwrap();
            (m.face_centres()[f], q, lit, m.patches()[p].name.clone())
        })
        .collect()
}

/// A flat roof open to the whole sky, in 3D, under Oslo's midsummer sun with the ASHRAE clear
/// sky: every face takes α (E_bn sin β + E_dh), to the last digits; in a transient run the sun
/// moves on with the run's time.
#[test]
fn a_flat_roof_takes_exactly_the_direct_sun_and_the_sky() {
    let mesh = BlockMesh::new([4, 4, 2], [0.0, 0.0, 0.0], [4.0, 4.0, 2.0])
        .side(4, "roof", PatchKind::Wall)
        .build()
        .unwrap();
    let open = ["xmin", "xmax", "ymin", "ymax", "zmax"];
    let sun = json!({"sun": {"type": "calendar", "year": 2026, "month": 6, "day": 21, "hour": 13.5, "utc_offset": 2.0,
                             "latitude": 59.913, "longitude": 10.739, "city": "Oslo"}});
    let s = setup(
        [0.0, 0.0, -9.81],
        json!([{"name": "Roof", "surfaces": ["roof"], "type": "wall", "solar": {"absorptivity": 0.6}},
               {"name": "Open", "surfaces": open, "type": "outlet", "pressure": 0.0}]),
        sun.clone(),
        "transient",
    );
    let mut fv = FvSolver::new(&s, "Site", mesh).unwrap();
    let load: SolarLoad = serde_json::from_value(sun).unwrap();
    let expect = |seconds: f64| {
        let st = load.state([0.0, 0.0, 1.0], seconds).unwrap();
        0.6 * (st.direct_normal * st.elevation.to_radians().sin() + st.diffuse_horizontal)
    };
    let q0 = expect(0.0);
    assert!(q0 > 400.0, "{q0}");
    let all = faces(&fv);
    assert_eq!(all.len(), 16);
    for (x, q, lit, _) in &all {
        assert!((q - q0).abs() <= 1e-9 * q0, "{x:?}: {q} against {q0}");
        assert!(lit);
    }
    // all of it goes into the air next to the roof: ρ c_p Σ (heat V) = q A
    let run = fv.solar().unwrap();
    let vol = fv.flow.m.mesh.cell_volumes();
    let rho_cp = 1.225 * 1005.0;
    let into: f64 = run.heat().iter().zip(vol).map(|(h, v)| h * v).sum::<f64>();
    let t = run.totals(&fv.flow);
    assert!((t.absorbed - 16.0 * q0).abs() < 1e-6 * q0, "{t:?}");
    assert!(
        (into * rho_cp / t.to_fluid - 1.0).abs() < 0.05,
        "{into} K·m³/s for {} W",
        t.to_fluid
    );
    // the report of the roof's mean flux and its heat flow
    let reports = [
        ReportSpec {
            id: "q".into(),
            quantity: ReportQuantity::SurfaceAverage {
                field: "Solar heat flux".into(),
                surface: "Roof".into(),
                component: 0,
            },
        },
        ReportSpec {
            id: "Q".into(),
            quantity: ReportQuantity::SurfaceAverage {
                field: "Solar heat flow".into(),
                surface: "roof".into(),
                component: 0,
            },
        },
    ];
    let got = fv.sample(&reports);
    assert!(
        (got[0].value - q0).abs() < 1e-9 * q0 && got[0].unit == "W/m²",
        "{got:?}"
    );
    assert!(
        (got[1].value - 16.0 * q0).abs() < 1e-6 * q0 && got[1].unit == "W",
        "{got:?}"
    );
    let notes = fv.report_lines().join("\n");
    assert!(
        notes.contains("21 June 2026 at 13:30 (UTC+2), Oslo"),
        "{notes}"
    );
    // two minutes on, the sun has moved west and the roof takes the sunshine of then
    let az0 = fv.solar().unwrap().state.azimuth;
    for _ in 0..2 {
        step_coupled(&mut fv, &mut [], 60.0, 2, 0.0).unwrap();
    }
    let run = fv.solar().unwrap();
    assert!(
        run.state.azimuth > az0 + 0.3,
        "{} after {az0}",
        run.state.azimuth
    );
    assert!(
        run.state.when.as_deref().unwrap().contains("13:32"),
        "{:?}",
        run.state.when
    );
    let q2 = expect(120.0);
    assert!(run.flux.iter().all(|q| (q - q2).abs() <= 1e-9 * q2));
}

/// The sun where the worked examples published with the algorithms put it: NREL's Solar
/// Position Algorithm (Reda & Andreas 2004, NREL/TP-560-34302: Golden, Colorado, 17 October
/// 2003 at 12:30:30 local time, UTC−7: zenith 50.11162°, azimuth 194.34024°, declination
/// −9.31434°) and Meeus (1998), Example 25.a (1992 October 13.0: apparent right ascension
/// 198.38083°, declination −7.78507°). Validation case `solar-position-noaa`.
#[test]
fn the_sun_stands_where_the_published_examples_put_it() {
    use fluidcraft_case::solar::{julian_day, solar_coordinates, sun_at};
    let s = sun_at(2003, 10, 17, 12.0 + 30.5 / 60.0, -7.0, 39.742476, -105.1786);
    for (got, want, what) in [
        (90.0 - s.elevation, 50.11162, "zenith"),
        (s.azimuth, 194.34024, "azimuth"),
        (s.declination, -9.31434, "declination"),
    ] {
        println!("NREL SPA example: {what} {got:.5}° (published {want}°)");
        // within the Almanac algorithm's 0.01° (NREL's example has its own refraction, for
        // 820 mbar and 11 °C)
        assert!((got - want).abs() < 0.01, "{what}: {got} against {want}");
    }
    let jd = julian_day(1992, 10, 13, 0.0);
    assert_eq!(jd, 2_448_908.5);
    let (ra, dec, _) = solar_coordinates(jd);
    for (got, want, what) in [
        (ra, 198.38083, "right ascension"),
        (dec, -7.78507, "declination"),
    ] {
        println!("Meeus Example 25.a: {what} {got:.5}° (published {want}°)");
        assert!((got - want).abs() < 0.01, "{what}: {got} against {want}");
    }
}

/// A flat roof open to the whole sky: at solar noon on 21 July in Atlanta under the ASHRAE
/// clear sky of the 2021 Handbook's table (τ_b = 0.515, τ_d = 2.065), a black roof takes
/// E_bn sin β + E_dh with the table's E_bn = 248 and E_dh = 53 Btu/(h·ft²), within its
/// rounding; with a sun 30° up and the irradiance given (800 and 100 W/m²), a roof of
/// absorptivity 0.6 takes 0.6 (800 sin 30° + 100) = 300 W/m². Validation case
/// `solar-flat-roof-flux`.
#[test]
fn a_flat_roof_takes_the_ashrae_sunshine_and_the_irradiance_given() {
    use fluidcraft_case::solar::{sun_at, sun_times, W_PER_BTU_H_FT2};
    let roof = |solar: Value, alpha: f64| {
        let mesh = BlockMesh::new([4, 4, 2], [0.0, 0.0, 0.0], [4.0, 4.0, 2.0])
            .side(4, "roof", PatchKind::Wall)
            .build()
            .unwrap();
        let open = ["xmin", "xmax", "ymin", "ymax", "zmax"];
        let s = setup(
            [0.0, 0.0, -9.81],
            json!([{"name": "Roof", "surfaces": ["roof"], "type": "wall", "solar": {"absorptivity": alpha}},
                   {"name": "Open", "surfaces": open, "type": "outlet", "pressure": 0.0}]),
            solar,
            "steady",
        );
        let fv = FvSolver::new(&s, "Site", mesh).unwrap();
        let q: Vec<f64> = faces(&fv).iter().map(|f| f.1).collect();
        assert_eq!(q.len(), 16);
        q
    };
    // Atlanta (WMO 722190), 21 July 2021, solar noon
    let (lat, lon, utc) = (33.630, -84.442, -5.0);
    let (noon, _) = sun_times(2021, 7, 21, utc, lat, lon);
    let sun = sun_at(2021, 7, 21, noon, utc, lat, lon);
    let sin_b = sun.elevation.to_radians().sin();
    let q = roof(
        json!({"sun": {"type": "calendar", "year": 2021, "month": 7, "day": 21, "hour": noon, "utc_offset": utc,
                       "latitude": lat, "longitude": lon, "city": "Atlanta"}}),
        1.0,
    );
    let table = W_PER_BTU_H_FT2 * (248.0 * sin_b + 53.0);
    let rounding = W_PER_BTU_H_FT2 * 0.5 * (sin_b + 1.0);
    println!(
        "Atlanta, 21 July, solar noon ({:.2}° up): roof {:.1} W/m², ASHRAE table {table:.1} ± {rounding:.1} W/m²",
        sun.elevation, q[0]
    );
    for x in &q {
        assert!(
            (x - table).abs() <= rounding,
            "{x} against {table} ± {rounding}"
        );
        assert!((x - q[0]).abs() <= 1e-9 * q[0]);
    }
    // the irradiance given, the sun 30° up in the south (+Y north, +Z up)
    let q = roof(
        json!({"sun": {"type": "direction", "towards_sun": [0.0, -(3f64.sqrt()), 1.0]},
               "irradiance": {"type": "fixed", "direct_normal": 800.0, "diffuse_horizontal": 100.0}}),
        0.6,
    );
    println!(
        "Irradiance given, the sun 30° up: roof {:.9} W/m² (exact 300)",
        q[0]
    );
    for x in &q {
        assert!((x - 300.0).abs() < 1e-9, "{x}");
    }
}

/// A 2D site (x east, y up) with a box 1 m wide and 1 m high on the ground; the sun in the west
/// 45° up. The ground east of the box is in its shadow for 1 m, and takes only part of the sky's
/// light; the box's top takes all of it.
#[test]
fn a_box_shades_the_ground_behind_it() {
    let mesh = BlockMesh::new_2d(24, 12, [0.0, 0.0], [6.0, 3.0], 0.1)
        .side(0, "west", PatchKind::Patch)
        .side(1, "east", PatchKind::Patch)
        .side(2, "ground", PatchKind::Wall)
        .side(3, "sky", PatchKind::Patch)
        .build()
        .unwrap();
    let mesh = carve(&mesh, [2.0, -1.0, -1.0], [3.0, 1.0, 1.0], "box");
    let s = setup(
        [0.0, -9.81, 0.0],
        json!([{"name": "Ground", "surfaces": ["ground"], "type": "wall"},
               {"name": "Box", "surfaces": ["box"], "type": "wall"},
               {"name": "Open", "surfaces": ["west", "east", "sky"], "type": "outlet", "pressure": 0.0}]),
        json!({"sun": {"type": "direction", "towards_sun": [-1.0, 1.0, 0.0]}, "north": [0.0, 0.0, -1.0],
               "irradiance": {"type": "fixed", "direct_normal": 800.0, "diffuse_horizontal": 100.0}}),
        "steady",
    );
    let fv = FvSolver::new(&s, "Site", mesh).unwrap();
    let run = fv.solar().unwrap();
    // the sun 45° up in the west
    assert!(
        (run.state.elevation - 45.0).abs() < 1e-9 && (run.state.azimuth - 270.0).abs() < 1e-9,
        "{:?}",
        run.state
    );
    let direct = 800.0 * 45f64.to_radians().sin();
    let (mut shade, mut far, mut top) = (0, 0, 0);
    for (x, q, lit, patch) in faces(&fv) {
        match patch.as_str() {
            "ground" if x[0] > 3.0 && x[0] < 4.0 => {
                shade += 1;
                assert!(!lit && q < 100.0, "the shadow at x = {}: {q} W/m²", x[0]);
            }
            "ground" if x[0] > 4.1 || x[0] < 1.9 => {
                far += 1;
                assert!(
                    lit && q > direct && q < direct + 100.0 + 1e-9,
                    "the sun at x = {}: {q} W/m²",
                    x[0]
                );
            }
            "box" if (x[1] - 1.0).abs() < 1e-9 => {
                top += 1;
                assert!(
                    lit && (q - (direct + 100.0)).abs() < 1e-9,
                    "the box's top: {q} W/m²"
                );
            }
            "box" if (x[0] - 3.0).abs() < 1e-9 => {
                assert!(!lit, "the box's east side is in its own shade")
            }
            "box" if (x[0] - 2.0).abs() < 1e-9 => {
                assert!(lit && q > direct, "the box's west side faces the sun")
            }
            _ => {}
        }
    }
    assert_eq!((shade, top), (4, 4));
    assert!(far > 10);
    // without shading every face facing the sun gets it
    let mut s2 = s.clone();
    let mut l = s2.physics.get(0).unwrap().solar.clone().unwrap();
    l.shading = false;
    fluidcraft_case::solar::set(&mut s2, "Air", Some(l)).unwrap();
    let mesh = BlockMesh::new_2d(24, 12, [0.0, 0.0], [6.0, 3.0], 0.1)
        .side(0, "west", PatchKind::Patch)
        .side(1, "east", PatchKind::Patch)
        .side(2, "ground", PatchKind::Wall)
        .side(3, "sky", PatchKind::Patch)
        .build()
        .unwrap();
    let fv = FvSolver::new(
        &s2,
        "Site",
        carve(&mesh, [2.0, -1.0, -1.0], [3.0, 1.0, 1.0], "box"),
    )
    .unwrap();
    for (x, q, lit, patch) in faces(&fv) {
        if patch == "ground" {
            assert!(
                lit && (q - (direct + 100.0)).abs() < 1e-9,
                "x = {}: {q}",
                x[0]
            );
        }
    }
}

fn room_mesh() -> PolyMesh {
    BlockMesh::new_2d(12, 10, [0.0, 0.0], [3.0, 2.5], 0.1)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "ceiling", PatchKind::Wall)
        .build()
        .unwrap()
        .split_patch("right", "window", |x| x[1] > 1.0)
        .unwrap()
}

/// A closed 2D room 3 m wide and 2.5 m high (x east, y up) with a window in its east wall from
/// 1 m up to the ceiling; the sun in the east 30° up. The window (glass that lets 80 % through
/// and absorbs 10 %) lights the floor up to 3 − 1/tan 30° = 1.27 m from the west wall, at
/// 0.8 E_bn sin 30°; the window takes 10 % of the sun and sky on its outer side.
fn window_room(time: &str) -> Setup {
    setup(
        [0.0, -9.81, 0.0],
        json!([{"name": "Window", "surfaces": ["window"], "type": "wall", "solar": {"absorptivity": 0.1, "transmissivity": 0.8}},
               {"name": "Walls", "surfaces": ["left", "right", "floor", "ceiling"], "type": "wall"}]),
        json!({"sun": {"type": "direction", "towards_sun": [3f64.sqrt(), 1.0, 0.0]}, "north": [0.0, 0.0, -1.0],
               "irradiance": {"type": "fixed", "direct_normal": 800.0, "diffuse_horizontal": 100.0}}),
        time,
    )
}

#[test]
fn the_sun_through_a_window_lights_a_patch_of_the_floor() {
    let fv = FvSolver::new(&window_room("steady"), "Site", room_mesh()).unwrap();
    let run = fv.solar().unwrap();
    assert!((run.state.elevation - 30.0).abs() < 1e-9 && (run.state.azimuth - 90.0).abs() < 1e-9);
    let through = 0.8 * 800.0 * 0.5;
    let mut lit_floor = 0;
    for (x, q, lit, patch) in faces(&fv) {
        match patch.as_str() {
            "floor" if x[0] < 1.2 => {
                lit_floor += 1;
                assert!(
                    lit && q >= through && q < through + 100.0,
                    "x = {}: {q}",
                    x[0]
                );
            }
            "floor" if x[0] > 1.3 => assert!(!lit && q < 100.0, "x = {}: {q}", x[0]),
            "ceiling" => assert!(!lit),
            "window" => {
                // outside: E_bn cos 30° + E_dh/2 + ρ_g (E_bn sin 30° + E_dh)/2, nothing in the way
                let outer = 800.0 * 30f64.to_radians().cos() + 50.0 + 0.2 * 500.0 * 0.5;
                assert!(
                    lit && (q - 0.1 * outer).abs() < 1e-9,
                    "window: {q} against {}",
                    0.1 * outer
                );
            }
            _ => {}
        }
    }
    assert_eq!(lit_floor, 5);
    let notes = fv.report_lines().join("\n");
    assert!(notes.contains("Solar load by wall:"), "{notes}");
}

/// The sun warms the closed room by what its walls absorb (they are adiabatic, so it all stays):
/// three seconds of a transient run raise the room's heat content by three seconds of it.
#[test]
fn the_sun_warms_a_closed_room_by_what_its_walls_absorb() {
    let mut fv = FvSolver::new(&window_room("transient"), "Site", room_mesh()).unwrap();
    let q = fv.solar().unwrap().totals(&fv.flow).to_fluid;
    assert!(q > 0.0);
    let t = fv.flow.scalar_index("T").unwrap();
    let vol = fv.flow.m.mesh.cell_volumes().to_vec();
    let heat = |fv: &FvSolver| {
        fv.flow.scalars[t]
            .field
            .cells
            .iter()
            .zip(&vol)
            .map(|(t, v)| t * v)
            .sum::<f64>()
    };
    let h0 = heat(&fv);
    for _ in 0..3 {
        step_coupled(&mut fv, &mut [], 1.0, 10, 0.0).unwrap();
    }
    let rho_cp = 1.225 * 1005.0;
    let gained = (heat(&fv) - h0) * rho_cp;
    assert!(
        (gained / (3.0 * q) - 1.0).abs() < 0.05,
        "{gained} J for {} J",
        3.0 * q
    );
    // a sun given as a direction stays where it is
    assert!((fv.solar().unwrap().state.elevation - 30.0).abs() < 1e-9);
    let load: SolarLoad = fv.solar().unwrap().load.clone();
    assert!(matches!(load.sun, SunPosition::Direction { .. }));
}
