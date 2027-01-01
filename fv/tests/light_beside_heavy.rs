// SPDX-License-Identifier: AGPL-3.0-or-later
//! Light fluid and heavy fluid side by side, on cells of every shape: how fast a push makes each of them go, and whether a little noise in them dies
//! out (`grad/jumps.rs`).
//!
//! The cells hold fluid of a given density that stays where it is, and the fluids keep their volume, as they do in a mixture. So the right answer is known, and
//! a run takes less than a second. A cloud of dust in air, whose density goes with the flow, starts to fall in `mixture.rs`.

use fluidcraft_case::{MeshUpdate, RigidBodyState, Transform};
use fluidcraft_fv::density::{Law, VariableDensity, ViscosityLaw, VolumeBalance};
use fluidcraft_fv::ops::{Convection, TimeScheme};
use fluidcraft_fv::scalar::ScalarSpec;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape, SIDE_NAMES};
use fluidcraft_mesh::{PatchKind, PolyMesh};

const SHAPES: [CellShape; 4] = [CellShape::Hex, CellShape::Prism, CellShape::Poly, CellShape::Tet];

/// The flow on `mesh` with the density `of(x, k)` of the fluid in the cell `k` with its centre in `x`, and the same viscosity (μ over the density 1) in all of it.
fn fluids(mesh: PolyMesh, bcs: &[(&str, FlowBc)], settings: Settings, of: impl Fn([f64; 3], usize) -> f64) -> Simple {
    let mut s = Simple::new(FvMesh::new(mesh), bcs, settings).unwrap();
    let density = s.m.mesh.cell_centres().iter().enumerate().map(|(k, x)| of(*x, k)).collect();
    let t = s.add_scalar(ScalarSpec::passive("density", 0.0, 1.0)).unwrap();
    s.scalars[t].field.cells = density;
    s.freeze.energy = true;
    let law = Law::Polynomial { temperature: t, coefficients: vec![0.0, 1.0] };
    let mut d = VariableDensity::new(&s.m, law, ViscosityLaw::Constant(s.settings.nu), 1.0, None);
    let (nf, n) = (s.m.mesh.n_faces(), s.m.n_cells());
    d.volume = Some(VolumeBalance { carried: vec![1.0; nf], besides: vec![0.0; nf], source: vec![0.0; n] });
    s.enable_variable_density(d).unwrap();
    s
}

/// Layers of a light fluid and of one 100 times as heavy between two openings with 2 and 0 m²/s², 2 m apart. Pushed along the layers each fluid
/// goes as fast as its own mass lets it: after a millisecond the light one has 1 mm/s and the heavy one 0.01. Pushed across them all of it goes as one
/// body, by the mean of the densities.
#[test]
fn layers_that_are_pushed_go_each_by_their_own_mass_and_as_one_body_across() {
    const HEAVY: f64 = 100.0;
    for shape in SHAPES {
        for across in [false, true] {
            if across && shape == CellShape::Poly {
                // (bricks have no straight edge across the flow for the layers to end at)
                continue;
            }
            let open = |k: usize| k < 2;
            let block = SIDE_NAMES
                .iter()
                .enumerate()
                .fold(BlockMesh::new([8, 8, 4], [-1.0; 3], [1.0; 3]).shape(shape), |b, (k, name)| b.side(k, name, if open(k) { PatchKind::Patch } else { PatchKind::Symmetry }));
            let bcs: Vec<(&str, FlowBc)> =
                SIDE_NAMES.iter().enumerate().map(|(k, name)| (*name, if open(k) { FlowBc::Outlet(2.0 * (1 - k) as f64) } else { FlowBc::Symmetry })).collect();
            let of = |x: [f64; 3], _| if (2.0 * (x[usize::from(!across)] + 1.0)) as i64 % 2 == 0 { HEAVY } else { 1.0 };
            let mut s = fluids(block.build().unwrap(), &bcs, Settings { nu: 1e-9, alpha_u: 0.9, ..Default::default() }, of);
            let dt = 1e-3;
            s.start_transient(dt, TimeScheme::Euler);
            s.begin_step();
            (0..60).for_each(|_| {
                s.iterate();
            });
            let density = &s.density.as_ref().unwrap().cells;
            let mut most = [0.0f64; 2];
            for (c, r) in density.iter().enumerate() {
                let right = dt / if across { 0.5 * (1.0 + HEAVY) } else { *r };
                let off = ((s.u[0].cells[c] - right).powi(2) + s.u[1].cells[c].powi(2) + s.u[2].cells[c].powi(2)).sqrt() / right;
                let fluid = usize::from(*r > 1.0);
                most[fluid] = most[fluid].max(off);
            }
            let what = format!(
                "{shape:?}, pushed {} the layers: the light fluid is off by {:.1e} of its speed at most, the heavy one by {:.1e}",
                if across { "across" } else { "along" },
                most[0],
                most[1]
            );
            println!("{what}");
            assert!(most.iter().all(|m| *m < if across { 1e-6 } else { 0.02 }), "{what}");
        }
    }
}

/// A row of numbers between −1 and 1, the same in every run.
struct Chance(u64);

impl Chance {
    /// The `k`th of these rows.
    fn row(k: u64) -> Chance {
        Chance(12345 + 7919 * k)
    }

    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 33) as f64 / (1u64 << 31) as f64 * 2.0 - 1.0
    }
}

/// A closed box of fluids at rest, 2 m wide and deep.
#[derive(Debug, Clone, Copy)]
struct AtRest {
    shape: CellShape,
    /// How many cells it has each way: in a plane where there are none in the third.
    cells: [usize; 3],
    /// How high it is (m).
    high: f64,
    /// How far the corners of the cells are moved, as a part of their size.
    crooked: f64,
    /// How many times as heavy as the others the heavy cells are.
    heavy: f64,
    nu: f64,
    /// The step of a run in time (s).
    dt: Option<f64>,
}

impl AtRest {
    /// How much moves in it after 1, 10 and 40 steps, or iterations of a steady run, that begin with noise of a micrometre per second: the root of twice its
    /// energy. Every cell is light or heavy by chance, and `k` picks how.
    fn left(&self, k: u64) -> [f64; 3] {
        let AtRest { shape, cells: [nx, ny, nz], high, crooked, heavy, nu, dt } = *self;
        let (sides, half) = (if nz > 0 { 6 } else { 4 }, 0.5 * high);
        let block = if nz > 0 { BlockMesh::new([nx, ny, nz], [-1.0, -1.0, -half], [1.0, 1.0, half]) } else { BlockMesh::new_2d(nx, ny, [-1.0; 2], [1.0; 2], 0.1) };
        let block = SIDE_NAMES.iter().enumerate().take(sides).fold(block, |b, (k, name)| b.side(k, name, PatchKind::Wall));
        let bcs: Vec<(&str, FlowBc)> = SIDE_NAMES.iter().take(sides).map(|name| (*name, FlowBc::Wall([0.0; 3]))).collect();
        let settings = Settings { nu, alpha_u: 0.9, convection: Convection::LinearUpwind, ..Default::default() };
        let mesh = block.shape(shape).distort(crooked).build().unwrap();
        let mut chance = Chance::row(k);
        let density: Vec<f64> = mesh.cell_centres().iter().map(|_| if chance.next() > 0.0 { heavy } else { 1.0 }).collect();
        let mut s = fluids(mesh, &bcs, settings, |_, c| density[c]);
        for c in 0..s.m.n_cells() {
            (0..s.dims).for_each(|i| s.u[i].cells[c] = 1e-6 * chance.next());
        }
        if let Some(dt) = dt {
            s.start_transient(dt, TimeScheme::Bdf2);
        }
        let mut left = [0.0; 3];
        for step in 1..=40 {
            if dt.is_some() {
                s.begin_step();
                (0..5).for_each(|_| {
                    s.iterate();
                });
                s.end_step();
            } else {
                s.iterate();
            }
            if let Some(k) = [1, 10, 40].iter().position(|k| *k == step) {
                let vol = s.m.mesh.cell_volumes();
                left[k] = (0..s.m.n_cells()).map(|c| density[c] * vol[c] * s.u.iter().map(|u| u.cells[c].powi(2)).sum::<f64>()).sum::<f64>().sqrt();
            }
        }
        left
    }
}

/// `left` in words.
fn said(left: [f64; 3]) -> String {
    format!("{:.1e} after one, {:.1e} after 10, {:.1e} after 40", left[0], left[1], left[2])
}

/// In time, on even cells and on crooked ones with much friction; and in a steady run, where it dies out fast. (Crooked tetrahedra get little friction: with as much as the
/// others noise still grows in them, as `docs/known-limits.md` says.)
#[test]
fn noise_in_light_and_heavy_cells_side_by_side_does_not_grow() {
    let even = AtRest { shape: CellShape::Hex, cells: [12, 12, 0], high: 2.0, crooked: 0.0, heavy: 100.0, nu: 1e-3, dt: Some(0.1) };
    for case in [even, AtRest { dt: Some(1.0), ..even }, AtRest { crooked: 0.3, heavy: 1000.0, nu: 0.03, dt: Some(1.0), ..even }, AtRest { dt: None, ..even }] {
        for shape in SHAPES {
            // (tetrahedra fill a room, the others lie in a plane)
            let case = if shape == CellShape::Tet { AtRest { shape, cells: [6, 6, 4], nu: 1e-3, ..case } } else { AtRest { shape, ..case } };
            let left = case.left(0);
            println!("{case:?}: {}", said(left));
            let most = if case.dt.is_some() { 1.1 } else { 0.02 };
            assert!(left[1] < 1.1 * left[0] && left[2] < most * left[0], "{case:?}: {}", said(left));
        }
    }
}

/// Tetrahedra that are two and three times as long as wide, with few cells from wall to wall. What a wall pushes them with comes to them through their other faces
/// too, and it took many mixtures to see that it came back larger from round to round: in 5 to 10 of 12 noise grew from step to step.
#[test]
fn noise_in_long_tetrahedra_of_light_and_heavy_fluid_between_walls_does_not_grow() {
    let few = AtRest { shape: CellShape::Tet, cells: [3, 3, 1], high: 2.0, crooked: 0.0, heavy: 100.0, nu: 1e-3, dt: Some(0.1) };
    for (case, mixtures) in [(few, 12), (AtRest { cells: [6, 6, 2], dt: Some(1.0), ..few }, 6), (AtRest { cells: [6, 6, 3], dt: Some(0.01), ..few }, 6)] {
        let all: Vec<[f64; 3]> = (0..mixtures).map(|k| case.left(k)).collect();
        let worst = all.iter().max_by(|a, b| (a[2] / a[0]).total_cmp(&(b[2] / b[0]))).unwrap();
        println!("{case:?}, the worst of {mixtures}: {}", said(*worst));
        assert!(worst[2] < 1.2 * worst[0], "{case:?}: {}", said(*worst));
    }
}

/// Flat bricks five times as wide as high, and ten times as long. Along its narrow sides such a brick leans on the ones over and under it, and the pressure on a
/// wall there answered itself (`LEANS` in `simple/walls.rs`): noise grew in six mixtures of six, and a hundredfold to a millionfold in 30 steps in four of them.
#[test]
fn noise_in_flat_bricks_of_light_and_heavy_fluid_between_walls_does_not_grow() {
    let case = AtRest { shape: CellShape::Poly, cells: [6, 6, 6], high: 0.4, crooked: 0.0, heavy: 100.0, nu: 1e-3, dt: Some(0.1) };
    for k in 0..6 {
        let left = case.left(k);
        println!("{case:?}, mixture {k}: {}", said(left));
        assert!(left[2] < 1.2 * left[0], "{case:?}, mixture {k}: {}", said(left));
    }
}

/// A closed box of light and heavy layers that is pushed across them, faster and faster, takes all that is in it along.
#[test]
fn layers_in_a_closed_box_that_is_pushed_go_with_the_box() {
    for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet] {
        let block = SIDE_NAMES.iter().enumerate().fold(BlockMesh::new([6, 6, 4], [0.0; 3], [1.0; 3]).shape(shape), |b, (k, name)| b.side(k, name, PatchKind::Wall));
        let settings = Settings { nu: 1e-9, alpha_u: 0.9, ..Default::default() };
        let of = |x: [f64; 3], _| if (6.0 * x[0]) as i64 % 2 == 0 { 1.0 } else { 100.0 };
        let mut s = fluids(block.build().unwrap(), &SIDE_NAMES.map(|side| (side, FlowBc::MovingWall)), settings, of);
        let dt = 0.01;
        let place = |k: usize| 1.5 * (k as f64 * dt).powi(2);
        s.start_transient(dt, TimeScheme::Euler);
        for k in 1..=10 {
            s.begin_step();
            let pose = RigidBodyState { pos: [place(k), 0.0, 0.0], ..Default::default() };
            s.apply(&MeshUpdate::Rigid { zone: 0, transform: Transform::between(&RigidBodyState::default(), &pose) });
            (0..20).for_each(|_| {
                s.iterate();
            });
            s.end_step();
        }
        let speed = (place(10) - place(9)) / dt;
        let off = (0..s.m.n_cells()).map(|c| ((s.u[0].cells[c] - speed).powi(2) + s.u[1].cells[c].powi(2) + s.u[2].cells[c].powi(2)).sqrt()).fold(0.0, f64::max);
        println!("{shape:?}: off by {off:.1e} m/s at most, where the box goes at {speed:.3}");
        assert!(off < 1e-9 * speed, "{shape:?}: {off:e} of {speed}");
    }
}
