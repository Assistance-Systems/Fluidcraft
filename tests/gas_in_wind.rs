// SPDX-License-Identifier: AGPL-3.0-or-later
//! Gas that is let out close to flat land in a wind with gusts, in a lattice Boltzmann tunnel as a case makes it, against what
//! was measured 100 m down the wind in Project Prairie Grass (validation case `lbm-prairie-grass`).

use fluidcraft::carried::{Carries, Is, Release, Thing};
use fluidcraft::geometry::{TriMesh, V3};
use fluidcraft::solver::{Collision, Face};
use fluidcraft::tunnel::{RefineMode, RefineOpts, TunnelCase, TunnelFaces, TunnelOpts};
use fluidcraft_case::gusts::Gusts;
use fluidcraft_case::setup::{Domain, DomainUnit, FluidSide, ZoneShape};
use fluidcraft_case::wind::WindProfile;

/// The roughness length of the land, m, and the friction velocity of the wind over it, m/s.
const ROUGHNESS: f64 = 0.0058;
const FRICTION: f64 = 0.5;
/// How high over it the gas came out, and how far down the wind the masts stood, m.
const NOZZLE: f64 = 0.46;
const MASTS: f64 = 100.0;

/// The heights at the masts, m, and u* χ/Q there, 1/m: χ is what the gas adds up to across the wind, and Q how much of it is let
/// out.
fn measured() -> Vec<[f64; 2]> {
    let rows = include_str!("../validation/lbm-prairie-grass/reference.csv").lines().filter(|l| !l.starts_with('#')).skip(1);
    rows.map(|l| l.split_once(',').map(|(z, v)| [z, v].map(|v| v.parse().unwrap())).unwrap()).collect()
}

fn wind() -> WindProfile {
    WindProfile { reference_height: 10.0, roughness_length: ROUGHNESS, ground: None, gusts: Some(Gusts::default()) }
}

/// The twelve triangles of a box from `lo` to `hi`, outwards.
fn block(lo: V3, hi: V3) -> TriMesh {
    let v = |i: usize| [0, 1, 2].map(|a| if i & (1 << a) == 0 { lo[a] } else { hi[a] });
    let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    TriMesh::new(quads.iter().flat_map(|q| [[v(q[0]), v(q[1]), v(q[2])], [v(q[0]), v(q[2]), v(q[3])]]).collect())
}

/// How much gas comes out of the nozzle, m³/s: too little to push the air.
const LET_OUT: f64 = 0.05;

/// The lattice's spacing, how long, wide and high the tunnel is, how far from its inlet the nozzle is, m, and how many times the
/// wind goes through it.
struct Field {
    cell: f64,
    room: V3,
    from: f64,
    passes: f64,
}

/// The land in a tunnel with the nozzle on it. A tunnel needs a part: a wall one cell high and eight wide, behind the masts.
fn tunnel(f: &Field, collision: Collision, gpu: bool) -> TunnelCase {
    let (wind, [long, across, high]) = (wind(), f.room);
    let speed = FRICTION / wind.friction_velocity(1.0);
    let mut faces = TunnelFaces::legacy(speed);
    faces.kinds = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]];
    (faces.wind[0][0], faces.free_wind) = (Some(wind), Some(wind));
    faces.rough_ground = Some(ROUGHNESS);
    let (thin, wide, at) = (f.cell, 8.0 * f.cell, long - 14.0 * f.cell);
    let mesh = block([at, -0.5 * wide, 0.0], [at + thin, 0.5 * wide, thin]);
    let side = 0.5 * (across - wide);
    let domain = Domain { x_min: at, x_max: long - at - thin, y_min: side, y_max: side, z_min: 0.0, z_max: high - thin, unit: DomainUnit::Metres, automatic: false, fluid: FluidSide::Around };
    // the gas comes out of the four cells round the nozzle
    let layer = (NOZZLE / f.cell).floor() * f.cell;
    let shape = ZoneShape::Box { min: [f.from - f.cell, -f.cell, layer], max: [f.from + f.cell, f.cell, layer + f.cell] };
    let gas = Thing { is: Is::Scalar { name: "SO2".into(), unit: "1".into() }, diffusivity: 1.5e-5, schmidt: 0.7, start: 0.0, lift: [0.0; 3], level: 0.0, lighter: 0.0, range: [0.0, 1.0] };
    let nozzle = Release { name: "Nozzle".into(), shape, during: [0.0, f64::INFINITY], flow: LET_OUT, has: vec![Some(1.0)] };
    let carries = Carries { things: vec![gas], releases: vec![nozzle], ..Default::default() };
    let refinement = RefineOpts { mode: RefineMode::Off, ..Default::default() };
    let o = TunnelOpts { cells: 8, collision, flow_throughs: f.passes, speed, domain: Some(domain), faces: Some(faces), carries, refinement, ..Default::default() };
    TunnelCase::new(mesh, &o, gpu).unwrap()
}

/// What a run gives at the masts, as a mean over the time from when the gas has long been there.
struct AtMasts {
    /// u* χ/Q in each layer of cells from the ground up, 1/m, and the middle of the layer, m.
    dose: Vec<[f64; 2]>,
    /// How much of what is let out goes past.
    past: f64,
}

impl AtMasts {
    /// u* χ/Q at the height `z`, on straight lines between the layers.
    fn at(&self, z: f64) -> f64 {
        let i = self.dose.iter().position(|d| d[0] >= z).unwrap_or(self.dose.len() - 1).max(1);
        let ([low, a], [high, b]) = (self.dose[i - 1], self.dose[i]);
        a + (b - a) * ((z - low) / (high - low)).max(0.0)
    }
}

/// Run it for `f.passes` passes of the wind and look at the masts in the last part of them, from `from` of the run on.
fn run(f: &Field, collision: Collision, gpu: bool, from: f64) -> AtMasts {
    let mut c = tunnel(f, collision, gpu);
    let (dims, to_speed) = (c.dims, FRICTION / wind().friction_velocity(1.0) / c.u_lat);
    let (mut sums, mut looks) = (vec![[0.0; 2]; dims[2]], 0.0);
    while !c.done() {
        c.advance(10);
        if (c.step as f64) < from * c.total_steps as f64 {
            continue;
        }
        looks += 1.0;
        let s = &c.sim.levels().levels[0].solver;
        let x = ((f.from + MASTS - s.grid.origin[0]) / s.grid.dx).round() as usize;
        for (z, sum) in sums.iter_mut().enumerate() {
            for cell in (0..dims[1]).map(|y| s.grid.idx(x, y, z)) {
                let has = s.amount(0, cell);
                *sum = [sum[0] + has, sum[1] + has * s.moments64(cell).1[0] * to_speed];
            }
        }
    }
    let [over, past] = [0, 1].map(|k| sums.iter().map(move |s| s[k] / looks * f.cell).collect::<Vec<f64>>());
    let dose = over.iter().enumerate().map(|(z, v)| [(z as f64 + 0.5) * f.cell, FRICTION * v / LET_OUT]).collect();
    AtMasts { dose, past: past.iter().sum::<f64>() * f.cell / LET_OUT }
}

/// What was measured adds up: as much gas goes past the masts as is let out, but for a tenth that the grass takes up.
#[test]
fn what_was_measured_adds_up() {
    let (m, wind) = (measured(), wind());
    assert_eq!((m.len(), m[0], m[8]), (9, [0.5, 1.17e-2], [17.5, 1.1e-4]));
    // between two heights its logarithm goes on a straight line, and so it does on above the highest
    let dose = |z: f64| {
        let i = m.iter().position(|v| v[0] >= z).unwrap_or(m.len() - 1).max(1);
        let ([low, a], [high, b]) = (m[i - 1], m[i]);
        if z < m[0][0] { m[0][1] } else { a * (b / a).powf((z - low) / (high - low)) }
    };
    let speed = |z: f64| wind.speed(1.0, z) / wind.friction_velocity(1.0);
    let past: f64 = (0..3000).map(|i| 0.01 * (f64::from(i) + 0.5)).map(|z| dose(z) * speed(z) * 0.01).sum();
    assert!((past - 0.884).abs() < 0.005, "{past}");
}

/// The gas 100 m down the wind, on cells of 1 m, against the masts' readings: how much there is at each height, and that all that is
/// let out goes by.
#[test]
#[ignore = "0.18 million cells for 23 000 steps: about an hour; `cargo xtask validate lbm-prairie-grass --tier full` runs it"]
fn gas_is_at_the_masts_as_it_was_measured() {
    // (the gas is at the masts after a sixth of the time)
    let field = Field { cell: 1.0, room: [142.0, 36.0, 36.0], from: 20.0, passes: 8.0 };
    let run = run(&field, Collision::Cumulant, false, 0.25);
    println!("lbm-prairie-grass: {:.3} of the gas goes past the masts", run.past);
    for [z, was] in measured() {
        println!("lbm-prairie-grass at {z:.1} m: {:.2e} 1/m, measured {was:.2e}, {:.2} of it", run.at(z), run.at(z) / was);
    }
    assert!((run.past - 1.0).abs() < 0.1, "{} of the gas goes past the masts", run.past);
    for [z, was] in measured() {
        // (the grass took up a tenth of what was measured; higher up there is little gas, and much luck in how much)
        let (least, most) = if z < 12.0 { (0.8, 1.7) } else { (0.33, 3.0) };
        let part = run.at(z) / was;
        assert!(least < part && part < most, "{part:.2} of the measured at {z} m");
    }
}
