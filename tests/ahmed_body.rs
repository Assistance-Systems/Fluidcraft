// SPDX-License-Identifier: AGPL-3.0-or-later
//! The body of Ahmed, Ramm & Faltin (1984), a car made simple, on cells far too large to see the layer of slow air on it: the
//! drag and the lift with walls that take the friction of the law of the wall, and with walls that hold the air (validation
//! case `lbm-ahmed`).
use fluidcraft::case::{LoadKind, SurfaceLoadSpec};
use fluidcraft::geometry::{TriMesh, V3};
use fluidcraft::solver::{Collision, Face};
use fluidcraft::tunnel::{RefineMode, RefineOpts, TunnelCase, TunnelFaces, TunnelOpts};
use fluidcraft_case::setup::{Domain, DomainUnit, FluidSide, WallTreatment};

/// How long, wide and high it is, the radius of the edges of its nose, the length of the slant at its back, and how far over
/// the ground it stands, m.
const LENGTH: f64 = 1.044;
const WIDTH: f64 = 0.389;
const HEIGHT: f64 = 0.288;
const RADIUS: f64 = 0.1;
const SLANT: f64 = 0.222;
const CLEARANCE: f64 = 0.05;

/// The surfaces that the body is made of, in the order of its triangles' groups.
const SURFACES: [&str; 6] = ["Nose", "Underside", "Sides", "Roof", "Slant", "Base"];

/// The body with a slant of `angle` degrees, its nose at x = 0, without its four legs.
fn body(angle: f64) -> TriMesh {
    // sections along it: where they are, how far in from the sides their edges are, and how high they reach
    const NOSE: usize = 40;
    let mut at: Vec<[f64; 3]> = (0..=NOSE)
        .map(|k| {
            let (sin, cos) = (std::f64::consts::FRAC_PI_2 * k as f64 / NOSE as f64).sin_cos();
            [RADIUS * (1.0 - cos), RADIUS * (1.0 - sin), HEIGHT - RADIUS * (1.0 - sin)]
        })
        .collect();
    let (sin, cos) = angle.to_radians().sin_cos();
    at.extend([[LENGTH - SLANT * cos, 0.0, HEIGHT], [LENGTH, 0.0, HEIGHT - SLANT * sin]]);
    let corners = |[x, off, top]: [f64; 3]| -> [V3; 4] {
        let (y, lo, hi) = (0.5 * WIDTH - off, CLEARANCE + off, CLEARANCE + top);
        [[x, -y, lo], [x, y, lo], [x, y, hi], [x, -y, hi]]
    };
    let (mut tris, mut surface) = (vec![], vec![]);
    for (n, w) in at.windows(2).enumerate() {
        let (a, b) = (corners(w[0]), corners(w[1]));
        for k in 0..4 {
            let l = (k + 1) % 4;
            tris.extend([[a[k], a[l], b[l]], [a[k], b[l], b[k]]]);
            let of = match k {
                _ if n < NOSE => 0,
                0 => 1,
                2 if n > NOSE => 4,
                2 => 3,
                _ => 2,
            };
            surface.extend([of; 2]);
        }
    }
    let ([a, b, c, d], [e, f, g, h]) = (corners(at[0]), corners(at[at.len() - 1]));
    tris.extend([[a, c, b], [a, d, c], [e, f, g], [e, g, h]]);
    surface.extend([0, 0, 5, 5]);
    TriMesh::new(tris).with_groups(surface, SURFACES.map(String::from).to_vec())
}

/// The drag and the lift coefficient of the body with a slant of `angle` degrees in air at 40 m/s, on `cells` cells across it, in
/// a tunnel as wide and as high as the one of Lienhart & Becker (2003): the means over the last half of `passes` ways through it.
fn coefficients(angle: f64, cells: usize, passes: f64, wall_treatment: WallTreatment, gpu: bool) -> [f64; 2] {
    let speed = 40.0;
    let mut faces = TunnelFaces::legacy(speed);
    faces.kinds[1] = [Face::Symmetry; 2];
    faces.kinds[2] = [Face::Wall, Face::Symmetry];
    let (side, over) = (0.5 * (1.87 - WIDTH), 1.4 - HEIGHT - CLEARANCE);
    let o = TunnelOpts {
        speed,
        nu: speed * LENGTH / 2.78e6,
        cells,
        flow_throughs: passes,
        collision: Collision::Cumulant,
        wall_treatment,
        domain: Some(Domain { x_min: 1.5, x_max: 3.0, y_min: side, y_max: side, z_min: CLEARANCE, z_max: over, unit: DomainUnit::Metres, automatic: false, fluid: FluidSide::Around }),
        faces: Some(faces),
        refinement: RefineOpts { mode: RefineMode::Fixed, levels: 2, margin: 0.4, wake: 1.0, ..Default::default() },
        ..Default::default()
    };
    let mut c = TunnelCase::new(body(angle), &o, gpu).unwrap();
    assert_eq!(c.sim.is_gpu(), gpu);
    let q = 0.5 * o.rho * speed * speed * WIDTH * HEIGHT;
    let on = |surface: usize, up: bool| SurfaceLoadSpec { surfaces: vec![SURFACES[surface].into()], load: LoadKind::Force { direction: if up { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] } } };
    let parts = [(0, false), (4, false), (5, false), (0, true), (1, true), (3, true), (4, true)].map(|(s, up)| on(s, up));
    c.set_surface_reports(parts.to_vec());
    let (mut force, mut on, mut taken) = ([0.0; 2], [0.0; 7], 0.0);
    while !c.done() {
        let before = c.step;
        let s = c.advance((c.total_steps / 40).max(1));
        println!("    step {} of {}: C_D {:.4}, C_L {:.4}", s.step, c.total_steps, s.force[0] / q, s.force[2] / q);
        if before >= c.total_steps / 2 {
            force = [force[0] + s.force[0] / q, force[1] + s.force[2] / q];
            on = std::array::from_fn(|k| on[k] + s.load(parts[k].key()) / q);
            taken += 1.0;
        }
    }
    let ([drag, lift], on) = (force.map(|f| f / taken), on.map(|f| f / taken));
    println!("lbm-ahmed {angle} degrees, {cells} cells across, {wall_treatment:?}, {:.2} M cells, {} steps: C_D {drag:.3}, C_L {lift:.3}", c.total_cells() as f64 / 1e6, c.total_steps);
    let [nose, slant, base, up_nose, under, roof, up_slant] = on;
    println!("    of the drag: nose {nose:.3}, slant {slant:.3}, base {base:.3}, the friction on the rest {:.3}", drag - nose - slant - base);
    println!("    of the lift: nose {up_nose:.3}, underside {under:.3}, roof {roof:.3}, slant {up_slant:.3}");
    [drag, lift]
}

/// The triangles close a body of the size that it has.
#[test]
fn the_body_is_the_one_of_the_paper() {
    for angle in [25.0f64, 35.0] {
        let volume: f64 = body(angle).tris.iter().map(|[a, b, c]| (a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6.0).sum();
        // a box, less what the slant cuts off and what is off all round the nose: off by R (1 - sin t) at x = R (1 - cos t)
        let (sin, cos) = angle.to_radians().sin_cos();
        let slant = 0.5 * SLANT * SLANT * sin * cos * WIDTH;
        let nose = 2.0 * (WIDTH + HEIGHT) * RADIUS.powi(2) * (1.0 - std::f64::consts::FRAC_PI_4) - 4.0 * RADIUS.powi(3) * (5.0 / 3.0 - std::f64::consts::FRAC_PI_2);
        let exact = LENGTH * WIDTH * HEIGHT - slant - nose;
        assert!((volume / exact - 1.0).abs() < 1e-3, "{angle} degrees: {volume} against {exact}");
    }
}

/// What was measured at this Reynolds number with a slant of 25 degrees: the drag and the lift coefficient (Meile et al. 2011).
const MEASURED: [f64; 2] = [0.299, 0.345];

fn near_the_measured_drag(cells: usize, gpu: bool) {
    let [drag, _] = coefficients(25.0, cells, 2.0, WallTreatment::WallFunctions, gpu);
    assert!((drag / MEASURED[0] - 1.0).abs() < 0.15, "a drag coefficient of {drag} where {} is measured", MEASURED[0]);
}

/// On 32 cells across it the body has nearly the drag that was measured when its walls take the friction of the law of the wall.
#[test]
#[ignore = "half an hour on four cores: the standard tier of lbm-ahmed"]
fn the_drag_is_near_the_measured_one_with_the_law_of_the_wall() {
    near_the_measured_drag(32, false);
}

/// Walls that hold the air give about twice the drag that was measured.
#[test]
#[ignore = "half an hour on four cores: the full tier of lbm-ahmed"]
fn walls_that_hold_the_air_give_twice_the_drag() {
    let [drag, _] = coefficients(25.0, 32, 2.0, WallTreatment::LowYPlus, false);
    assert!(drag > 1.5 * MEASURED[0], "{drag}");
}

/// On 64 cells, sixteen times the work: for a graphics card.
#[cfg(feature = "gpu")]
#[test]
#[ignore = "minutes on a graphics card: the full tier of lbm-ahmed"]
fn the_drag_is_near_the_measured_one_on_64_cells_too() {
    near_the_measured_drag(64, true);
}
