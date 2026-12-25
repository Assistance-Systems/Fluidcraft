// SPDX-License-Identifier: AGPL-3.0-or-later
//! A wind with gusts over rough ground in a lattice Boltzmann tunnel, as a case makes it (`TunnelFaces`): with nothing
//! in its way it stays as it came in (validation case `lbm-wind-over-land`).

use fluidcraft::geometry::{TriMesh, V3};
use fluidcraft::solver::{Collision, Face};
use fluidcraft::tunnel::{RefineMode, RefineOpts, TunnelCase, TunnelFaces, TunnelOpts};
use fluidcraft_case::gusts::Gusts;
use fluidcraft_case::setup::{Domain, DomainUnit, FluidSide};
use fluidcraft_case::wind::WindProfile;

/// Wind at 10 m, m/s.
const WIND: f64 = 8.0;

/// Land with a tunnel over it.
#[derive(Clone, Copy)]
struct Land {
    /// The roughness length, m.
    roughness: f64,
    /// The length, the width and the height of the tunnel, m.
    room: V3,
    /// The spacing of the lattice, m.
    cell: f64,
}

/// Fields with hedges and scattered houses.
const FIELDS: Land = Land { roughness: 0.3, room: [250.0, 150.0, 120.0], cell: 5.0 };

impl Land {
    fn wind(&self, gusts: Gusts) -> WindProfile {
        WindProfile { reference_height: 10.0, roughness_length: self.roughness, ground: None, gusts: Some(gusts) }
    }
}

/// The twelve triangles of a box from `lo` to `hi`, outwards.
fn block(lo: V3, hi: V3) -> TriMesh {
    let v = |i: usize| [0, 1, 2].map(|a| if i & (1 << a) == 0 { lo[a] } else { hi[a] });
    let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    TriMesh::new(quads.iter().flat_map(|q| [[v(q[0]), v(q[1]), v(q[2])], [v(q[0]), v(q[2]), v(q[3])]]).collect())
}

/// The wind through the tunnel over `land` as many times as `passes`. A tunnel needs a part: a wall one cell high and
/// eight wide, after 85 % of its length.
fn tunnel(land: &Land, gusts: Gusts, passes: f64, collision: Collision) -> TunnelCase {
    let cell = land.cell;
    past_a_wall(land, gusts, [0.85 * land.room[0], 8.0 * cell, cell], TunnelOpts { cells: 8, collision, flow_throughs: passes, ..Default::default() }, false)
}

/// The wind over `land` through a tunnel as `o` says, with a wall in it that is `from` m down the tunnel, `wide` m across
/// the wind, and as high and as thick as `thin` m; on the graphics card if `gpu`.
fn past_a_wall(land: &Land, gusts: Gusts, [from, wide, thin]: V3, o: TunnelOpts, gpu: bool) -> TunnelCase {
    let wind = land.wind(gusts);
    let mut faces = TunnelFaces::legacy(WIND);
    faces.kinds = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]];
    (faces.wind[0][0], faces.free_wind) = (Some(wind), Some(wind));
    faces.rough_ground = Some(land.roughness);
    let [long, across, high] = land.room;
    let mesh = block([from, -0.5 * wide, 0.0], [from + thin, 0.5 * wide, thin]);
    let side = 0.5 * (across - wide);
    let domain = Domain { x_min: from, x_max: long - from - thin, y_min: side, y_max: side, z_min: 0.0, z_max: high - thin, unit: DomainUnit::Metres, automatic: false, fluid: FluidSide::Around };
    TunnelCase::new(mesh, &TunnelOpts { speed: WIND, domain: Some(domain), faces: Some(faces), ..o }, gpu).unwrap()
}

/// The wind over `land` with a box of cells half as large as the others on the ground round a wall as low as one of them:
/// from 45 to 170 m down the tunnel, 60 m to either side and half as high.
fn with_finer_cells(land: &Land, passes: f64, collision: Collision, gpu: bool) -> TunnelCase {
    let refinement = RefineOpts { mode: RefineMode::Fixed, levels: 1, wake: 1.0, ..Default::default() };
    let o = TunnelOpts { cells: 24, collision, flow_throughs: passes, refinement, ..Default::default() };
    past_a_wall(land, Gusts::default(), [75.0, 60.0, 2.5], o, gpu)
}

/// The wind at a height and a way down the tunnel, over the last half of a run and across the tunnel.
#[derive(Clone, Copy, Debug, Default)]
struct Wind {
    /// The mean over that of the land.
    mean: f64,
    /// The standard deviations along it, across it, and up and down, over the friction velocity of the land.
    swings: V3,
    /// −u'w' over the friction velocity squared.
    stress: f64,
}

/// The wind at one height, added up over cells and times: u, v, w, their squares, and uw.
#[derive(Clone, Copy, Default)]
struct Sums {
    of: [f64; 7],
    taken: f64,
}

impl Sums {
    fn add(&mut self, [u, v, w]: V3) {
        for (sum, value) in self.of.iter_mut().zip([u, v, w, u * u, v * v, w * w, u * w]) {
            *sum += value;
        }
        self.taken += 1.0;
    }

    /// What that is beside the wind over `land` at the height `z`.
    fn over(&self, land: &Land, z: f64) -> Wind {
        let wind = land.wind(Gusts::default());
        let (m, friction) = (self.of.map(|s| s / self.taken), wind.friction_velocity(WIND));
        Wind {
            mean: m[0] / wind.speed(WIND, z),
            swings: [0, 1, 2].map(|a| (m[3 + a] - m[a] * m[a]).max(0.0).sqrt() / friction),
            stress: (m[0] * m[2] - m[6]) / (friction * friction),
        }
    }
}

/// The wind over `land` at shares of the length of the tunnel, a row of layers of cells from the ground up at each.
fn measure(land: &Land, passes: f64, collision: Collision) -> Vec<Vec<Wind>> {
    let mut c = tunnel(land, Gusts::default(), passes, collision);
    let (d, to_speed) = (c.dims, WIND / c.u_lat);
    let places = [0.0, 0.05, 0.12, 0.25, 0.45, 0.7].map(|s| 1 + (s * d[0] as f64) as usize);
    let mut sums = vec![vec![Sums::default(); d[2]]; places.len()];
    while !c.done() {
        c.advance(20);
        if c.step < c.total_steps / 2 {
            continue;
        }
        let s = &c.sim.levels().levels[0].solver;
        for (x, sums) in places.iter().zip(&mut sums) {
            for (z, sum) in sums.iter_mut().enumerate() {
                // not beside the sides, which are mirrors
                for y in 3..d[1] - 3 {
                    sum.add(s.moments64(s.grid.idx(*x, y, z)).1.map(|u| u * to_speed));
                }
            }
        }
    }
    let winds: Vec<Vec<Wind>> = sums.iter().map(|layers| layers.iter().enumerate().map(|(z, s)| s.over(land, (z as f64 + 0.5) * land.cell)).collect()).collect();
    println!("{collision:?}: the wind over that of the land {:?} m down the tunnel (swings and stress halfway)", places.map(|x| (x as f64 * land.cell).round()));
    for z in 0..d[2].min(12) {
        let row: Vec<String> = winds.iter().map(|w| format!("{:.3}", w[z].mean)).collect();
        let Wind { swings: [u, v, w], stress, .. } = winds[4][z];
        println!("{:6.1} m up: {}   {u:.2} {v:.2} {w:.2}  {stress:.2}", (z as f64 + 0.5) * land.cell, row.join(" "));
    }
    winds
}

/// Whether the mean of the wind is that of the land everywhere down the tunnel: within `lowest` in the lowest layers of
/// cells, one by one, and within `above` higher up. And whether it swings as the wind over land does from the third layer
/// up, where there are cells for its eddies.
fn stays(winds: &[Vec<Wind>], lowest: &[f64], above: f64) {
    for (i, layers) in winds.iter().enumerate() {
        for (z, w) in layers.iter().enumerate() {
            let off = lowest.get(z).copied().unwrap_or(above);
            assert!((w.mean - 1.0).abs() < off, "place {i}, layer {z}: {w:?}");
        }
        // the upper half has the ceiling over it, which is a mirror
        for (z, w) in layers.iter().enumerate().take(layers.len() / 2).skip(lowest.len().max(2)) {
            let [u, v, up] = w.swings;
            let as_land = (1.3..2.8).contains(&u) && (1.1..2.3).contains(&v) && (0.9..1.7).contains(&up) && (0.4..1.6).contains(&w.stress);
            assert!(as_land, "place {i}, layer {z}: {w:?}");
        }
    }
}

/// Over flat land with nothing on it the wind goes on as it came in: the ground takes off it what the gusts bring down.
#[test]
fn a_wind_over_land_stays_as_it_came_in() {
    for collision in [Collision::Trt, Collision::Cumulant] {
        stays(&measure(&FIELDS, 5.0, collision), &[0.08, 0.05, 0.05], 0.05);
    }
}

/// The wind over `land` beside the wall, where it goes into a box of finer cells on the ground, through it and on behind it:
/// how far down the tunnel, on which level of cells, and a row of their layers from the ground up.
fn through_finer_cells(land: &Land, collision: Collision) -> Vec<(f64, usize, Vec<Wind>)> {
    let mut c = with_finer_cells(land, 5.0, collision, false);
    let to_speed = WIND / c.u_lat;
    let grids: Vec<_> = c.sim.levels().levels.iter().map(|l| l.solver.grid).collect();
    assert_eq!(grids.iter().map(|g| g.dx).collect::<Vec<_>>(), [5.0, 2.5]);
    let [first, last] = [0, grids[1].nx - 1].map(|x| grids[1].center(x, 0, 0)[0]);
    println!("{collision:?}: finer cells from {first} to {last} m, {:?}", grids[1].dims());
    let places = [(25.0, 0), (55.0, 1), (80.0, 1), (115.0, 1), (155.0, 1), (185.0, 0), (205.0, 0)];
    let mut sums = places.map(|(_, l)| vec![Sums::default(); grids[l].nz.min(12)]);
    while !c.done() {
        c.advance(20);
        if c.step < c.total_steps / 2 {
            continue;
        }
        let levels = &c.sim.levels().levels;
        for ((x, l), sums) in places.iter().zip(&mut sums) {
            let (s, g) = (&levels[*l].solver, grids[*l]);
            let x = ((x - g.origin[0]) / g.dx).round() as usize;
            // clear of the wall and of the box's own edge
            for y in (0..g.ny).filter(|&y| (35.0..55.0).contains(&g.center(0, y, 0)[1].abs())) {
                for (z, sum) in sums.iter_mut().enumerate() {
                    sum.add(s.moments64(g.idx(x, y, z)).1.map(|u| u * to_speed));
                }
            }
        }
    }
    let wind = |((x, l), sums): (&(f64, usize), &Vec<Sums>)| {
        let winds: Vec<Wind> = sums.iter().enumerate().map(|(z, s)| s.over(land, (z as f64 + 0.5) * grids[*l].dx)).collect();
        println!("{x} m down, level {l}: {:?}", winds.iter().map(|w| format!("{:.3}", w.mean)).collect::<Vec<_>>());
        println!("   swings and stress {:?}", winds.iter().map(|w| format!("{:.2} {:.2} {:.2} {:.2}", w.swings[0], w.swings[1], w.swings[2], w.stress)).collect::<Vec<_>>());
        (*x, *l, winds)
    };
    places.iter().zip(&sums).map(wind).collect()
}

/// Whether the wind stays that of the land in the box, on its way out of it and behind it: within `lowest` in the lowest
/// layer of cells, and within `above` higher up. The lowest layer gets the wind of the middle of a larger cell, twice as far
/// up, and that is 1.36 times as fast over [`FIELDS`]. From the fourth layer on it swings as the wind over land does.
fn goes_through(places: &[(f64, usize, Vec<Wind>)], lowest: f64, above: f64) {
    for (x, level, layers) in places {
        for (z, w) in layers.iter().enumerate() {
            let off = if z == 0 { lowest } else { above };
            assert!((w.mean - 1.0).abs() < off, "{x} m down, layer {z} of level {level}: {w:?}");
            let [u, v, up] = w.swings;
            let as_land = (1.3..2.8).contains(&u) && (1.1..2.3).contains(&v) && (0.9..1.7).contains(&up) && (0.4..1.6).contains(&w.stress);
            assert!(z < 3 || as_land, "{x} m down, layer {z} of level {level}: {w:?}");
        }
    }
}

/// Into a box of finer cells on the ground, through it and out of it the wind goes on as it came in.
#[test]
fn it_goes_through_finer_cells_on_the_ground_as_it_came_in() {
    goes_through(&through_finer_cells(&FIELDS, Collision::Trt), 0.45, 0.1);
}

#[test]
fn it_does_so_with_the_cumulant_collision() {
    goes_through(&through_finer_cells(&FIELDS, Collision::Cumulant), 0.45, 0.1);
}

/// Cells that see the wind where a low building is, over a suburb.
#[test]
#[ignore = "minutes: the standard tier of lbm-wind-over-land"]
fn it_does_so_over_a_suburb() {
    stays(&measure(&Land { roughness: 0.5, room: [160.0, 80.0, 80.0], cell: 2.0 }, 5.0, Collision::Trt), &[0.1, 0.1, 0.08], 0.06);
}

/// Cells that see the wind where people walk. The lowest two are among the hedges and houses that make a suburb rough,
/// and lower than those the wind is what they make it: here it is too weak.
#[test]
#[ignore = "a quarter of an hour: the full tier of lbm-wind-over-land"]
fn it_does_so_on_cells_as_high_as_a_step() {
    stays(&measure(&Land { roughness: 0.5, room: [90.0, 24.0, 24.0], cell: 0.6 }, 4.0, Collision::Trt), &[0.35, 0.2, 0.12, 0.12], 0.08);
}

/// The speed along the wind at 12.5 m above the ground in the cells across the tunnel, 60 m from the inlet, m/s.
fn across(c: &mut TunnelCase) -> Vec<f64> {
    let to_speed = WIND / c.u_lat;
    let s = &c.sim.levels().levels[0].solver;
    (0..s.grid.dims()[1]).map(|y| s.moments64(s.grid.idx(12, y, 2)).1[0] * to_speed).collect()
}

/// A run that is saved and taken up again blows the gusts it would have had.
#[test]
fn a_run_taken_up_again_has_the_same_gusts() {
    let gusts = Gusts::default();
    let mut a = tunnel(&FIELDS, gusts, 1.0, Collision::Trt);
    a.advance(150);
    let kept = fluidcraft::lbm::state_bytes(&mut a);
    a.advance(150);
    let mut b = tunnel(&FIELDS, gusts, 1.0, Collision::Trt);
    fluidcraft::lbm::read_state(&mut b, &fluidcraft_case::checkpoint::Reader::new(kept).unwrap()).unwrap();
    b.advance(150);
    assert_eq!((a.step, across(&mut a)), (b.step, across(&mut b)));
    // others of the same kind with another number
    let mut c = tunnel(&FIELDS, Gusts { seed: 1, ..gusts }, 1.0, Collision::Trt);
    c.advance(300);
    assert_ne!(across(&mut a), across(&mut c));
}

/// The graphics card lets the same gusts into the finer cells and out of them, and has the same friction on the ground.
#[cfg(feature = "gpu")]
#[test]
fn the_graphics_card_has_them_go_through_finer_cells_too() {
    for collision in [Collision::Trt, Collision::Cumulant] {
        let [mut cpu, mut gpu] = [false, true].map(|gpu| {
            let mut c = with_finer_cells(&FIELDS, 1.0, collision, gpu);
            c.advance(80);
            c
        });
        let peak = cpu.u_lat;
        for (l, (a, b)) in cpu.sim.levels().levels.iter().zip(&gpu.sim.levels().levels).enumerate() {
            let far = |i: usize| {
                let (a, b) = (a.solver.moments64(i).1, b.solver.moments64(i).1);
                (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max)
            };
            let off = (0..a.solver.grid.n()).filter(|&i| !fluidcraft::solver::is_solid(a.solver.flags[i])).map(far).fold(0.0, f64::max) / peak;
            println!("{collision:?}, level {l}: {off:.1e} of the wind at 10 m");
            assert!(off < 2e-4, "{collision:?}, level {l}: {off}");
        }
    }
}
