// SPDX-License-Identifier: AGPL-3.0-or-later
//! Forces per named surface on the lattice: every wall link of a measured body is placed on the
//! surface it crosses, the surfaces add up to the force on the whole body, and a run that names
//! no surfaces computes exactly as before.
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Grid, Shape, Sphere, TriMesh, V3};
use fluidcraft::refine::{Adapt, Criterion, Refined, Region};
use fluidcraft::sim::Sim;
use fluidcraft::solver::{Collision, Face, MovingWalls, Obstacle, Pops, Setup, Solver, BODY, FLUID};

const U: f64 = 0.05;
/// `SurfLink::k2` of a link that bounces back without a second population.
const NO_SECOND: u8 = u8::MAX;
const FACES: [[Face; 2]; 3] = [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]];
const DX: f64 = 0.25;
/// Centre of the off-centre sphere: off the grid's middle and off the cell centres (as in tests/moments.rs).
const C: V3 = [0.3, 0.2, -0.1];
/// What one wall link's force may differ by between the step's sum and the surfaces' in single precision:
/// the step adds `gd + v` in f32 and the surfaces in f64, far closer than this for populations of a slow flow.
const LINK32: f64 = 1e-8;
/// Longest lever in cells the grid allows, for moment tolerances.
const LEVER: f64 = 36.0;

/// A sphere with two named surfaces: where y is at or above its centre, and below.
struct SplitSphere {
    s: Sphere,
    names: Vec<String>,
}

impl SplitSphere {
    fn new(c: V3) -> SplitSphere {
        SplitSphere { s: Sphere { c, r: 0.5 }, names: vec!["Ball/top".into(), "Ball/bottom".into()] }
    }
}

impl Shape for SplitSphere {
    fn inside(&self, p: V3) -> bool {
        self.s.inside(p)
    }
    fn hit(&self, a: V3, b: V3) -> Option<f64> {
        self.s.hit(a, b)
    }
    fn bounds(&self) -> (V3, V3) {
        self.s.bounds()
    }
    fn surface_names(&self) -> &[String] {
        &self.names
    }
    fn hit_surface(&self, a: V3, b: V3) -> Option<u32> {
        self.s.hit(a, b).map(|t| u32::from(a[1] + t * (b[1] - a[1]) < self.s.c[1]))
    }
}

const BOX_FACES: [&str; 6] = ["Box/XMin", "Box/XMax", "Box/YMin", "Box/YMax", "Box/ZMin", "Box/ZMax"];

/// The 12 triangles of a box about the origin, two per face, in the order of [`BOX_FACES`].
fn box_tris(half: V3) -> Vec<[V3; 3]> {
    let mut tris = vec![];
    for a in 0..3 {
        let (b, c) = ((a + 1) % 3, (a + 2) % 3);
        for side in [-1.0, 1.0] {
            let corner = |u: f64, v: f64| {
                let mut p = [0.0; 3];
                p[a] = side * half[a];
                p[b] = u * half[b];
                p[c] = v * half[c];
                p
            };
            tris.push([corner(-1.0, -1.0), corner(1.0, -1.0), corner(1.0, 1.0)]);
            tris.push([corner(-1.0, -1.0), corner(1.0, 1.0), corner(-1.0, 1.0)]);
        }
    }
    tris
}

/// A box about the origin with one named surface per face.
fn box_mesh(half: V3) -> TriMesh {
    let tris = box_tris(half);
    let groups = (0..tris.len() as u32).map(|i| i / 2).collect();
    TriMesh::new(tris).with_groups(groups, BOX_FACES.iter().map(|n| n.to_string()).collect())
}

/// One measured body in the box [-3, 6] × [-3, 3]² at 4 cells per metre (36 × 24 × 24 cells), in a stream of
/// speed `u` along x.
fn setup(shape: Box<dyn Shape>, collision: Collision, precision: Precision, u: f64) -> Setup {
    let dims = [(9.0 / DX).round() as usize, (6.0 / DX).round() as usize, (6.0 / DX).round() as usize];
    Setup {
        collision,
        grid: Grid::new(dims, [-3.0 + 0.5 * DX; 3], DX),
        faces: FACES,
        nu: 0.01,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape, measure: true }],
        velocity: Box::new(move |_| [u, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: Some((3, 0.15)),
        precision,
    }
}

/// The flow of [`setup`] round a sphere with two surfaces, or one so fast that its walls take the friction of the law of the
/// wall.
fn halves(collision: Collision, precision: Precision, law: bool) -> Solver {
    let mut s = setup(Box::new(SplitSphere::new(C)), collision, precision, U);
    if law {
        (s.nu, s.smagorinsky) = (1e-6, Some(0.14));
    }
    Solver::with_moving_walls(s, &MovingWalls { law, ..Default::default() })
}

fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

/// All rows of a load table added up.
fn total(rows: &[[f64; 6]]) -> [f64; 6] {
    let mut t = [0.0; 6];
    for r in rows {
        for k in 0..6 {
            t[k] += r[k];
        }
    }
    t
}

/// A link is on the box face it enters through: one tagged XMin runs towards +x, one tagged XMax towards −x,
/// and so on. The table holds exactly the fluid → body links of the grid, in cell order.
#[test]
fn link_tags_follow_the_faces() {
    for collision in [Collision::Trt, Collision::Cumulant] {
        let s = Solver::new(setup(Box::new(box_mesh([0.7, 0.55, 0.45])), collision, Precision::Single, U));
        assert_eq!(s.surface_names(), BOX_FACES.map(String::from));
        let (links, lat) = (s.surface_links(), s.lat);
        assert_eq!(s.unassigned_links(), 0, "{collision:?}: every link crosses a face");
        let mut per_face = [0usize; 6];
        for l in links {
            let g = l.group as usize;
            assert!(g < 6, "{collision:?}: {l:?} is on no face");
            per_face[g] += 1;
            let (axis, towards) = (g / 2, if g.is_multiple_of(2) { 1 } else { -1 });
            assert_eq!(lat.c[l.d as usize][axis], towards, "{collision:?}: {l:?} is tagged {}", BOX_FACES[g]);
            assert_eq!(s.flags[l.cell as usize], FLUID);
        }
        assert!(per_face.iter().all(|&n| n > 0), "{collision:?}: links per face {per_face:?}");
        // opposite faces of a box that is symmetric on the grid carry the same number of links
        assert!((0..3).all(|a| per_face[2 * a] == per_face[2 * a + 1]), "{collision:?}: links per face {per_face:?}");

        // every (fluid cell, incoming direction) whose upstream neighbour is in the body, counted from the flags
        let g = s.grid;
        let mut want = vec![];
        for cell in 0..g.n() {
            if s.flags[cell] != FLUID {
                continue;
            }
            let p = g.coords3(cell);
            for i in 1..lat.q {
                let n = [0, 1, 2].map(|k| p[k] as i64 - lat.c[i][k] as i64);
                let inside = n[0] >= 0 && n[1] >= 0 && n[2] >= 0 && (n[0] as usize) < g.nx && (n[1] as usize) < g.ny && (n[2] as usize) < g.nz;
                if inside && s.flags[g.idx(n[0] as usize, n[1] as usize, n[2] as usize)] == BODY {
                    want.push((cell as u32, lat.opp[i] as u8));
                }
            }
        }
        let got: Vec<(u32, u8)> = links.iter().map(|l| (l.cell, l.d)).collect();
        assert!(!want.is_empty());
        assert_eq!(got, want, "{collision:?}: the links of the table against the links of the flags");
    }
}

fn surfaces_add_up(collision: Collision, precision: Precision, law: bool) {
    let mut s = halves(collision, precision, law);
    let n_links = s.surface_links().len();
    assert!(n_links > 100, "{n_links} links");
    assert_eq!(s.unassigned_links(), 0);
    assert!(s.surface_loads().is_empty(), "no loads before the first step");
    let (tol_f, tol_t) = match precision {
        Precision::Single => (LINK32 * n_links as f64, LINK32 * n_links as f64 * LEVER),
        Precision::Double => (1e-9, 1e-9 * LEVER),
    };
    let mut worst = [0.0f64; 2];
    for step in 0..200 {
        s.step();
        let rows = s.surface_loads();
        assert_eq!(rows.len(), 3, "two surfaces and the row for links on none");
        assert_eq!(rows[2], [0.0; 6], "step {step}: no link is on no surface");
        let t = total(rows);
        for a in 0..3 {
            let (df, dt) = ((t[a] - s.force[a]).abs(), (t[3 + a] - s.torque[a]).abs());
            worst = [worst[0].max(df), worst[1].max(dt)];
            assert!(df <= tol_f, "{collision:?} {precision:?} step {step}: surfaces give force {:?}, the body has {:?}", &t[..3], s.force);
            assert!(dt <= tol_t, "{collision:?} {precision:?} step {step}: surfaces give moment {:?}, the body has {:?}", &t[3..], s.torque);
        }
    }
    let rows = s.surface_loads();
    let drag = s.force[0];
    assert!(drag > 0.0, "drag {drag}");
    println!(
        "surface_loads {collision:?} {precision:?}{}: {n_links} links, drag {drag:.6e} = top {:.6e} + bottom {:.6e}, worst difference force {:.1e} (allowed {tol_f:.1e}), moment {:.1e} (allowed {tol_t:.1e})",
        if law { ", law of the wall" } else { "" }, rows[0][0], rows[1][0], worst[0], worst[1]
    );
    // with the law the drag is small, a difference between what pushes on the front and on the back
    let halves = if law { 0.25..=0.75 } else { 0.35..=0.65 };
    for (r, name) in rows.iter().zip(s.surface_names()) {
        let share = r[0] / drag;
        assert!(halves.contains(&share), "{collision:?} {precision:?}: {name} carries {share} of the drag");
    }
}

/// The surfaces' forces and moments add up to the body's, at every step. In double precision this is sharp:
/// one link missing, doubled or interpolated differently shows as about 1e-4.
#[test]
fn surfaces_add_up_to_the_whole_force() {
    for law in [false, true] {
        surfaces_add_up(Collision::Trt, Precision::Single, law);
        surfaces_add_up(Collision::Cumulant, Precision::Single, law);
        surfaces_add_up(Collision::Trt, Precision::Double, law);
        surfaces_add_up(Collision::Cumulant, Precision::Double, law);
    }
}

/// Two solvers that differ only in whether the body names surfaces: the same populations, bit for bit, and
/// the same force.
fn same_run(plain: Box<dyn Shape>, named: Box<dyn Shape>, collision: Collision, precision: Precision, what: &str) {
    let mut a = Solver::new(setup(plain, collision, precision, U));
    let mut b = Solver::new(setup(named, collision, precision, U));
    assert!(a.surface_names().is_empty() && a.surface_links().is_empty() && a.unassigned_links() == 0, "{what}: the plain body has no table");
    assert!(!b.surface_links().is_empty(), "{what}: the named body has one");
    for step in 0..100 {
        a.step();
        b.step();
        assert!(a.surface_loads().is_empty(), "{what}: the plain body has no loads");
        for k in 0..3 {
            let scale = norm(a.force).max(1e-30);
            assert!((a.force[k] - b.force[k]).abs() <= 1e-12 * scale, "{what} step {step}: force {:?} against {:?}", a.force, b.force);
            assert!((a.torque[k] - b.torque[k]).abs() <= 1e-12 * scale * LEVER, "{what} step {step}: moment {:?} against {:?}", a.torque, b.torque);
        }
    }
    assert!(a.populations() == b.populations(), "{what}: the populations differ after 100 steps");
    assert_eq!(a.time, b.time);
    assert!(norm(a.force) > 0.0);
}

#[test]
fn asking_changes_nothing() {
    for (collision, precision) in [(Collision::Trt, Precision::Single), (Collision::Cumulant, Precision::Double)] {
        let what = format!("sphere {collision:?} {precision:?}");
        same_run(Box::new(Sphere { c: C, r: 0.5 }), Box::new(SplitSphere::new(C)), collision, precision, &what);
    }
    let half = [0.7, 0.55, 0.45];
    same_run(Box::new(TriMesh::new(box_tris(half))), Box::new(box_mesh(half)), Collision::Trt, Precision::Single, "box mesh");
}

/// Grid, sphere and stream are symmetric about the plane y = 0, so the two halves carry each other's
/// mirror image: the same force with y turned, the same moment with x and z turned.
#[test]
fn mirrored_halves_carry_mirrored_loads() {
    let mut s = Solver::new(setup(Box::new(SplitSphere::new([0.0; 3])), Collision::Trt, Precision::Double, U));
    assert_eq!(s.moment_ref, [0.0; 3]);
    let links = s.surface_links();
    assert_eq!(links.iter().filter(|l| l.group == 0).count(), links.iter().filter(|l| l.group == 1).count(), "links per half");
    for _ in 0..300 {
        s.step();
    }
    let rows = s.surface_loads();
    let (top, bottom) = (rows[0], rows[1]);
    let f = norm(s.force);
    assert!(f > 0.0 && top[0] > 0.0);
    let mirror = [1.0, -1.0, 1.0, -1.0, 1.0, -1.0];
    let worst = (0..6).map(|k| (top[k] - mirror[k] * bottom[k]).abs() / if k < 3 { f } else { 8.0 * f }).fold(0.0, f64::max);
    println!("surface_loads mirror: top {top:?}, bottom {bottom:?}, worst difference {worst:.1e} of |F|");
    assert!(worst <= 1e-9, "top {top:?} is not the mirror image of bottom {bottom:?}: {worst:e}");
    // each half is pushed away from the other by the pressure on it, far more than the halves differ
    assert!(top[1].abs() > 1e-3 * f, "top {top:?}");
}

/// The loads use gauge pressure: a fluid at rest pushes on no surface.
#[test]
fn fluid_at_rest_gives_zero_on_every_surface() {
    for precision in [Precision::Single, Precision::Double] {
        let mut s = Solver::new(setup(Box::new(SplitSphere::new(C)), Collision::Trt, precision, 0.0));
        for step in 0..10 {
            s.step();
            let rows = s.surface_loads();
            assert_eq!(rows.len(), 3);
            assert!(rows.iter().flatten().all(|&v| v == 0.0), "{precision:?} step {step}: {rows:?}");
        }
    }
}

/// A body cut by a face of the domain (a model on a floor, a section of a long cylinder) has no wall
/// links on that side. Fluid at rest still pushes on it with no force and no moment: the step counts
/// gauge pressure, as the surfaces and the GPU do.
#[test]
fn fluid_at_rest_gives_zero_on_a_body_the_domain_cuts() {
    for precision in [Precision::Single, Precision::Double] {
        // the box reaches through the face at z = -3
        let cut = box_mesh([0.7, 0.55, 0.45]).transformed(1.0, [0.0, 0.0, -2.8]);
        let mut s = Solver::new(setup(Box::new(cut), Collision::Trt, precision, 0.0));
        for step in 0..10 {
            s.step();
            assert_eq!((s.force, s.torque), ([0.0; 3], [0.0; 3]), "{precision:?} step {step}");
        }
    }
}

/// Centre of the sphere in the refined tunnel: inside the finest box with room to spare, off the middle of its
/// halves' plane.
const C_REFINED: V3 = [0.0, 0.1, 0.0];

/// A body of `shape` in the sponged tunnel with one or two refinement boxes, as tests/refine.rs has them.
fn refined_with(shape: Box<dyn Shape>, levels: usize) -> Result<Refined, String> {
    let mut base = setup(shape, Collision::Trt, Precision::Single, U);
    base.nu = 0.004;
    // level 1: [-1.75, 3.25] × [-1.5, 1.5]², level 2 inside it: [-1, 0.75] × [-0.875, 0.875]²
    let mut regions = vec![Region { lo: [5, 6, 6], hi: [25, 18, 18] }];
    if levels > 2 {
        regions.push(Region { lo: [6, 5, 5], hi: [20, 19, 19] });
    }
    Refined::new(base, &regions, || Box::new(|_| [U, 0.0, 0.0]))
}

/// The sphere of tests/refine.rs with two named halves, in the refined tunnel.
fn refined(levels: usize) -> Refined {
    refined_with(Box::new(SplitSphere::new(C_REFINED)), levels).expect("levels")
}

/// The same sphere moved so that its pole towards −x is `reach` cells of the finest level in from the centre of
/// that level's first cell: with 0 < `reach` < 1 the first cell is fluid and the second is in the body.
/// `Refined::new` makes the first layer of cells at the edge of the finest level ghosts, and it has no way
/// to tell them from fluid cells before that, so the links of the wall that start in the layer are in the table.
fn refined_at_edge(levels: usize, reach: f64) -> Result<Refined, String> {
    let g = finest(&refined(levels)).grid;
    let c = [g.origin[0] + reach * g.dx + 0.5, C_REFINED[1], C_REFINED[2]];
    refined_with(Box::new(SplitSphere::new(c)), levels)
}

/// How many links of the finest level's table start in a cell the step skips (a ghost cell).
fn ghost_links(r: &Refined) -> usize {
    let s = finest(r);
    s.surface_links().iter().filter(|l| s.flags[l.cell as usize] != FLUID).count()
}

/// The finest level of a refined grid.
fn finest(r: &Refined) -> &Solver {
    &r.levels.last().expect("a level").solver
}

/// Rows added up against the force and moment they must make: `tol` is the allowance per component.
fn check_sum(rows: &[[f64; 6]], force: [f64; 3], torque: [f64; 3], tol: f64, what: &str) {
    assert_eq!(rows.len(), 3, "{what}: two surfaces and the row for links on none");
    assert_eq!(rows[2], [0.0; 6], "{what}: no link is on no surface");
    let t = total(rows);
    for a in 0..3 {
        assert!((t[a] - force[a]).abs() <= tol, "{what}: surfaces give force {:?}, the bodies have {force:?} (allowed {tol:e})", &t[..3]);
        assert!((t[3 + a] - torque[a]).abs() <= tol * LEVER, "{what}: surfaces give moment {:?}, the bodies have {torque:?} (allowed {:e})", &t[3..], tol * LEVER);
    }
}

/// On a refined grid only the finest level has links, and its rows are averaged over the coarse step like the
/// force: they add up to `Refined::force` after every coarse step. A chunk sums them over its steps.
#[test]
fn refined_surfaces_add_up() {
    for levels in [2, 3] {
        let mut r = refined(levels);
        for lv in &r.levels[..levels - 1] {
            assert!(lv.solver.surface_links().is_empty() && lv.solver.surface_names().is_empty(), "a coarser level has links");
        }
        let n_links = finest(&r).surface_links().len();
        assert!(n_links > 400, "{n_links} links");
        assert_eq!(finest(&r).unassigned_links(), 0);
        assert!(r.surf.is_empty(), "no loads before the first step");
        let tol = LINK32 * n_links as f64;
        for step in 0..20 {
            r.step();
            check_sum(&r.surf, r.force, r.torque, tol, &format!("{levels} levels, step {step}"));
        }
        assert!(r.surf[0][0] > 0.0 && r.surf[1][0] > 0.0, "{levels} levels: both halves have drag: {:?}", r.surf);

        // a chunk of ten coarse steps: the rows of each step added up, as the force is
        let mut sim = Sim::with_levels(refined(levels), false).expect("CPU");
        sim.submit(10);
        let c = sim.collect().expect("the chunk");
        assert_eq!(c.steps, 10);
        check_sum(&c.surf, c.force, c.torque, tol * c.steps as f64, &format!("{levels} levels, a chunk of {} steps", c.steps));
        let mut twin = refined(levels);
        let mut want = vec![[0.0; 6]; 3];
        for _ in 0..c.steps {
            twin.step();
            for (w, r) in want.iter_mut().zip(&twin.surf) {
                for k in 0..6 {
                    w[k] += r[k];
                }
            }
        }
        assert_eq!(c.surf, want, "{levels} levels: the chunk's rows are the rows of its steps added up");
    }

    // bodies that name nothing: no rows in the chunk
    let mut sim = Sim::with_backend(Solver::new(setup(Box::new(Sphere { c: C, r: 0.5 }), Collision::Trt, Precision::Single, U)), false).expect("CPU");
    sim.submit(5);
    assert!(sim.collect().expect("the chunk").surf.is_empty());
    // and a named one on one level
    let mut sim = Sim::with_backend(Solver::new(setup(Box::new(SplitSphere::new(C)), Collision::Trt, Precision::Single, U)), false).expect("CPU");
    let n_links = sim.setup().surface_links().len();
    sim.submit(5);
    let c = sim.collect().expect("the chunk");
    check_sum(&c.surf, c.force, c.torque, LINK32 * n_links as f64 * 5.0, "one level, a chunk of 5 steps");
}

/// The force the links of the table that start in a ghost cell would add to the rows if the surface pass kept them:
/// their gauge exchange `gd + v` along each link, from the populations the finest level's next step reads. The
/// expression of the kernel's `surface_m`, written out again and without its test for a cell the step skips.
fn ghost_exchange(s: &Solver) -> [f64; 3] {
    let at = |i: usize| match s.populations() {
        Pops::Single(p) => p[i] as f64,
        Pops::Double(p) => p[i],
    };
    let mut f = [0.0; 3];
    for l in s.surface_links().iter().filter(|l| s.flags[l.cell as usize] != FLUID) {
        let gd = at(l.cell as usize * s.lat.q + l.d as usize);
        let v = if l.k2 == NO_SECOND {
            gd
        } else {
            let x = at(l.other as usize * s.lat.q + l.k2 as usize);
            let q = l.q as f64;
            if q < 0.5 {
                2.0 * q * gd + (1.0 - 2.0 * q) * x
            } else {
                let a = 0.5 / q;
                a * gd + (1.0 - a) * x
            }
        };
        for a in 0..3 {
            f[a] += s.lat.c[l.d as usize][a] as f64 * (gd + v);
        }
    }
    f
}

/// A body that reaches the edge of the finest level has wall links that start in the ghost layer. The table holds
/// them, because the layer is made after the table, but the step skips ghost cells: they exchange no momentum with
/// the body, and the rows must leave them out too. The body's force is then the rows' sum: were a ghost link in the
/// rows, the two would differ by its gauge exchange ([`ghost_exchange`]), which the test requires to be far above
/// what it allows.
#[test]
fn links_in_the_ghost_layer_are_left_out() {
    for levels in [2, 3] {
        // the ordinary sphere has room to spare: no link starts in a ghost cell
        assert_eq!(ghost_links(&refined(levels)), 0, "{levels} levels: the sphere in the middle");

        // one layer further out, the body would be in the edge cells themselves, which `Refined::new` refuses
        let e = refined_at_edge(levels, -0.2).err().expect("a body in the ghost layer");
        assert!(e.contains("reaches the edge"), "{levels} levels: {e}");

        let mut r = refined_at_edge(levels, 0.4).expect("a body next to the ghost layer");
        let (n_links, n_ghost) = (finest(&r).surface_links().len(), ghost_links(&r));
        assert!(n_ghost > 0, "{levels} levels: no link of the table starts in a ghost cell");
        assert!(n_ghost < n_links / 2, "{levels} levels: {n_ghost} of {n_links} links");
        assert_eq!(finest(&r).unassigned_links(), 0);
        // the table lists the ghost cells' links, and nothing else is wrong with them: they cross the body's faces
        assert!(finest(&r).surface_links().iter().all(|l| (l.group as usize) < 2), "every link is on a surface");
        let tol = LINK32 * n_links as f64;
        let mut worst = 0.0f64;
        for step in 0..20 {
            r.step();
            check_sum(&r.surf, r.force, r.torque, tol, &format!("{levels} levels, step {step}"));
            worst = (0..3).fold(worst, |w, a| w.max((total(&r.surf)[a] - r.force[a]).abs()));
        }
        assert!(r.surf[0][0] > 0.0 && r.surf[1][0] > 0.0, "{levels} levels: both halves have drag: {:?}", r.surf);
        // a pass that kept the ghost links would add their own exchange to the rows, and the sums above would
        // fail by it: it is far above the allowance (taken from the populations the next step reads)
        let kept = ghost_exchange(finest(&r));
        let kept_size = kept.iter().map(|v| v * v).sum::<f64>().sqrt();
        assert!(kept_size > 100.0 * tol, "{levels} levels: the ghost links' exchange {kept:?} is not far above the allowance {tol:e}");
        println!(
            "surface_loads ghost layer: {levels} levels, {n_ghost} of {n_links} links start in ghost cells (their exchange {kept_size:.3}), drag of the body {:.6e}, of the rows {:.6e}, worst difference {worst:.1e} (allowed {tol:.1e})",
            r.force[0],
            total(&r.surf)[0]
        );

        // a chunk: the rows of its steps added up, as the force is
        let mut sim = Sim::with_levels(refined_at_edge(levels, 0.4).expect("a body next to the ghost layer"), false).expect("CPU");
        sim.submit(10);
        let c = sim.collect().expect("the chunk");
        check_sum(&c.surf, c.force, c.torque, tol * c.steps as f64, &format!("{levels} levels, a chunk of {} steps", c.steps));
    }
}

/// Every refinement box keeps a small box around the sphere; the flow decides the rest (as in tests/refine.rs).
fn adapt() -> Adapt {
    Adapt {
        criterion: Criterion::Vorticity,
        threshold: 0.05,
        u_ref: U,
        max_cells: 0,
        keep: vec![([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]), ([-0.75, -0.75, -0.75], [0.75, 0.75, 0.75])],
        clear: 5,
    }
}

/// The finest level is rebuilt when the boxes move, and with it its table of links: the rows go on adding up.
#[test]
#[cfg_attr(debug_assertions, ignore = "release only: cargo xtask validate lbm-surface-forces")]
fn refined_surfaces_add_up_across_regrids() {
    let a = adapt();
    let mut sim = Sim::with_levels(refined(3), false).expect("CPU");
    let mut moved = 0;
    for round in 0..4 {
        sim.submit(25);
        let c = sim.collect().expect("the chunk");
        let n_links = finest(sim.levels_cached()).surface_links().len();
        assert!(n_links > 400, "round {round}: {n_links} links");
        check_sum(&c.surf, c.force, c.torque, LINK32 * n_links as f64 * c.steps as f64, &format!("round {round}, before the regrid"));
        let rep = sim.regrid(&a).expect("regrid");
        moved += rep.any() as usize;
        // right after, with nothing to change, the identity
        assert!(!sim.regrid(&a).expect("regrid").any(), "round {round}: a second regrid moved the boxes again");
        let n_links = finest(sim.levels_cached()).surface_links().len();
        assert!(n_links > 400, "round {round}: {n_links} links after the regrid");
        assert_eq!(finest(sim.levels_cached()).unassigned_links(), 0);
        sim.submit(10);
        let c = sim.collect().expect("the chunk");
        check_sum(&c.surf, c.force, c.torque, LINK32 * n_links as f64 * c.steps as f64, &format!("round {round}, after the regrid"));
    }
    assert!(moved > 0, "the boxes never moved");
}

/// Several measured bodies: the names of each body that names its surfaces, in order, one row for the links on
/// none, and the links of a body that names nothing go to that row. The rows add up to the force on all of them.
#[test]
fn multiple_obstacles_keep_their_rows() {
    let plain = Sphere { c: [3.0, 0.6, -0.4], r: 0.5 };
    let mut st = setup(Box::new(SplitSphere::new([-1.5, 0.5, 0.2])), Collision::Trt, Precision::Double, U);
    st.obstacles.push(Obstacle { shape: Box::new(box_mesh([0.7, 0.55, 0.45]).transformed(1.0, [0.8, -0.4, 0.2])), measure: true });
    st.obstacles.push(Obstacle { shape: Box::new(Sphere { c: plain.c, r: plain.r }), measure: true });
    let mut s = Solver::new(st);
    let names: Vec<String> = ["Ball/top", "Ball/bottom"].into_iter().chain(BOX_FACES).map(String::from).collect();
    assert_eq!(s.surface_names(), names, "the first body's names, then the second's");
    let none = names.len();

    // the links of the plain sphere are those whose body cell lies inside it; they are the unplaced ones
    let (g, lat) = (s.grid, s.lat);
    let on_plain = |l: &fluidcraft::solver::SurfLink| {
        let p = g.coords3(l.cell as usize);
        let c = lat.c[l.d as usize];
        plain.inside(g.center((p[0] as i64 + c[0] as i64) as usize, (p[1] as i64 + c[1] as i64) as usize, (p[2] as i64 + c[2] as i64) as usize))
    };
    let n_plain = s.surface_links().iter().filter(|l| on_plain(l)).count();
    assert!(n_plain > 100, "{n_plain} links on the plain sphere");
    assert_eq!(s.unassigned_links(), n_plain, "the plain sphere's links, and only those, are on no surface");
    assert!(s.surface_links().iter().all(|l| (l.group as usize == none) == on_plain(l)), "a link is on no surface exactly when it points at the plain sphere");
    // every named surface of both bodies has links
    let mut per_row = vec![0usize; none + 1];
    for l in s.surface_links() {
        per_row[l.group as usize] += 1;
    }
    assert!(per_row.iter().all(|&n| n > 0), "links per row {per_row:?}");

    let mut worst = [0.0f64; 2];
    for step in 0..200 {
        s.step();
        let rows = s.surface_loads();
        assert_eq!(rows.len(), none + 1);
        let t = total(rows);
        for a in 0..3 {
            let (df, dt) = ((t[a] - s.force[a]).abs(), (t[3 + a] - s.torque[a]).abs());
            worst = [worst[0].max(df), worst[1].max(dt)];
            assert!(df <= 1e-9, "step {step}: the rows give force {:?}, the bodies have {:?}", &t[..3], s.force);
            assert!(dt <= 1e-9 * LEVER, "step {step}: the rows give moment {:?}, the bodies have {:?}", &t[3..], s.torque);
        }
    }
    let rows = s.surface_loads();
    println!("surface_loads three bodies: {} links ({n_plain} on the plain sphere), force {:?}, worst difference force {:.1e}, moment {:.1e}", s.surface_links().len(), s.force, worst[0], worst[1]);
    assert!(rows[none][..3].iter().any(|&v| v != 0.0), "the plain sphere carries a force on no surface: {:?}", rows[none]);
    // each body that names its surfaces is loaded on every one of them
    for (r, name) in rows.iter().zip(&names) {
        assert!(norm([r[0], r[1], r[2]]) > 0.0, "{name} carries no force: {r:?}");
    }
    for (what, rows) in [("the split sphere", &rows[..2]), ("the box", &rows[2..none])] {
        let t = total(rows);
        assert!(norm([t[0], t[1], t[2]]) > 0.0, "{what} carries no force");
    }
}

/// The same loads from the GPU: `surface.wgsl` against the CPU's pass over the same wall links. These run only
/// in a build with the `gpu` feature on a machine with an adapter; without one they print "skipped".
#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::gpu::GpuSolver;
    use std::sync::{Mutex, MutexGuard};

    /// The GPU tests run one at a time. Each used to open and drop its own wgpu instances, and with all of
    /// wgpu's backends that includes an OpenGL one that makes a hidden window on a helper thread. On Windows
    /// with an NVIDIA driver, several test threads creating and dropping instances together sometimes locked
    /// up for good: a debugger showed the threads waiting inside the NVIDIA OpenGL, Direct3D and Vulkan
    /// drivers while devices were opened. This file locked up in about 4 runs of 10 that way, and in none of
    /// 45 with the guard. The tests now share `fluidcraft::gpu::shared_instance`, which is never dropped, but
    /// they keep running one at a time until that has been checked with the parallel experiment (the guard
    /// removed) on Windows with an NVIDIA driver.
    static ONE_AT_A_TIME: Mutex<()> = Mutex::new(());

    /// Is there an adapter? Says which, once per test, or that the test is skipped. A test that gets one
    /// holds the guard until it ends.
    fn gpu() -> Option<MutexGuard<'static, ()>> {
        // a test that failed while it held the guard poisoned the lock; the next one can still use the GPU
        let guard = ONE_AT_A_TIME.lock().unwrap_or_else(|e| e.into_inner());
        match fluidcraft::preflight::gpu_info() {
            Ok(g) => {
                println!("surface_loads gpu: adapter {}, 64-bit floats in shaders: {}", g.name, g.f64);
                Some(guard)
            }
            Err(e) => {
                eprintln!("skipped: no GPU adapter ({e})");
                None
            }
        }
    }

    /// Can the adapter run in double precision?
    fn gpu_f64() -> bool {
        let ok = fluidcraft::preflight::gpu_info().is_ok_and(|g| g.f64);
        if !ok {
            eprintln!("skipped: the GPU adapter has no 64-bit floats in shaders");
        }
        ok
    }

    /// `rows` against `want`, row by row: forces within `tol`, moments within `tol` times `lever` cells.
    /// Returns the largest difference of a force and of a moment.
    fn check_rows(rows: &[[f64; 6]], want: &[[f64; 6]], tol: f64, lever: f64, what: &str) -> [f64; 2] {
        assert_eq!(rows.len(), want.len(), "{what}: rows");
        let mut worst = [0.0f64; 2];
        for (g, (r, w)) in rows.iter().zip(want).enumerate() {
            for k in 0..6 {
                let (d, allowed) = ((r[k] - w[k]).abs(), if k < 3 { tol } else { tol * lever });
                worst[k / 3] = worst[k / 3].max(d);
                assert!(d <= allowed, "{what}: row {g} is {r:?} on the GPU, {w:?} on the CPU (component {k} off by {d:e}, allowed {allowed:e})");
            }
        }
        worst
    }

    /// Chunks of these lengths are all in flight before the first is read: more than the read-back ring
    /// holds, so the oldest are read while later ones are queued, and each must come back with its own rows.
    const CHUNKS: [usize; 5] = [90, 40, 30, 25, 15];

    fn match_cpu(collision: Collision, precision: Precision, soa: bool, law: bool) {
        let what = format!("{collision:?} {precision:?} {}{}", if soa { "SoA" } else { "AoS" }, if law { ", law of the wall" } else { "" });
        // the CPU's rows, summed over the steps of each chunk
        let mut cpu = halves(collision, precision, law);
        let n_links = cpu.surface_links().len();
        let mut want = vec![];
        for steps in CHUNKS {
            let mut rows = vec![[0.0; 6]; 3];
            for _ in 0..steps {
                cpu.step();
                for (w, r) in rows.iter_mut().zip(cpu.surface_loads()) {
                    for k in 0..6 {
                        w[k] += r[k];
                    }
                }
            }
            want.push(rows);
        }
        let host = halves(collision, precision, law);
        let mut g = GpuSolver::with_layout(&host, soa).expect("GPU");
        for steps in CHUNKS {
            g.submit(steps);
        }
        let (mut all, mut all_want, mut worst) = (vec![[0.0; 6]; 3], vec![[0.0; 6]; 3], [0.0f64; 4]);
        for (i, steps) in CHUNKS.into_iter().enumerate() {
            let c = g.collect().expect("a chunk");
            assert_eq!(c.steps, steps, "{what}: chunk {i}");
            let t = total(&want[i]);
            let f = norm([t[0], t[1], t[2]]);
            assert!(f > 0.0);
            // every row against the CPU's
            let w = check_rows(&c.surf, &want[i], 1e-4 * f, 1.0 / DX, &format!("{what}, chunk {i} of {steps} steps"));
            worst[0] = worst[0].max(w[0] / f);
            worst[1] = worst[1].max(w[1] / f);
            assert_eq!(c.surf[2], [0.0; 6], "{what}: no link is on no surface");
            // the rows add up to the GPU's own force and moment on the body
            let s = total(&c.surf);
            for a in 0..3 {
                let (df, dt) = ((s[a] - c.force[a]).abs(), (s[3 + a] - c.torque[a]).abs());
                worst[2] = worst[2].max(df / f);
                worst[3] = worst[3].max(dt / f);
                assert!(df <= 1e-4 * f, "{what}, chunk {i}: the surfaces give force {:?}, the body has {:?}", &s[..3], c.force);
                assert!(dt <= 1e-4 * f / DX, "{what}, chunk {i}: the surfaces give moment {:?}, the body has {:?}", &s[3..], c.torque);
            }
            for (r, (a, (w, b))) in c.surf.iter().zip(all.iter_mut().zip(want[i].iter().zip(all_want.iter_mut()))) {
                for k in 0..6 {
                    a[k] += r[k];
                    b[k] += w[k];
                }
            }
        }
        assert!(g.collect().is_none());
        let t = total(&all_want);
        let f = norm([t[0], t[1], t[2]]);
        check_rows(&all, &all_want, 1e-4 * f, 1.0 / DX, &format!("{what}, all 200 steps"));
        println!(
            "surface_loads gpu {what}: {n_links} links, drag top {:.6e} bottom {:.6e} (CPU {:.6e} {:.6e}); worst of |F| per chunk: rows against the CPU force {:.1e} moment {:.1e}, rows against the GPU's body force {:.1e} moment {:.1e}",
            all[0][0], all[1][0], all_want[0][0], all_want[1][0], worst[0], worst[1], worst[2], worst[3]
        );
        for r in &all[..2] {
            let share = r[0] / t[0];
            assert!((0.35..=0.65).contains(&share), "{what}: a half carries {share} of the drag");
        }
    }

    /// One level: the GPU's rows are the CPU's to single-precision round-off, chunk by chunk, in both memory
    /// layouts, and they add up to the GPU's own force on the body. A body that names nothing gives no rows.
    #[test]
    fn surfaces_match_cpu() {
        let Some(_gpu) = gpu() else {
            return;
        };
        for soa in [true, false] {
            for law in [false, true] {
                match_cpu(Collision::Trt, Precision::Single, soa, law);
                match_cpu(Collision::Cumulant, Precision::Single, soa, law);
            }
        }
        let plain = Solver::new(setup(Box::new(Sphere { c: C, r: 0.5 }), Collision::Trt, Precision::Single, U));
        let mut g = GpuSolver::new(&plain).expect("GPU");
        g.submit(20);
        let c = g.collect().expect("a chunk");
        assert!(c.surf.is_empty(), "a body that names no surfaces has rows: {:?}", c.surf);
        assert!(norm(c.force) > 0.0);
    }

    /// The same in double precision (the per-link sums stay f32, so the tolerance does too).
    #[test]
    fn surfaces_match_cpu_double() {
        let Some(_gpu) = gpu() else {
            return;
        };
        if !gpu_f64() {
            return;
        }
        for soa in [true, false] {
            for law in [false, true] {
                match_cpu(Collision::Trt, Precision::Double, soa, law);
                match_cpu(Collision::Cumulant, Precision::Double, soa, law);
            }
        }
    }

    /// One chunk of `steps` coarse steps on both backends: the same rows, adding up to the GPU's force.
    fn same_chunk(cpu: &mut Sim, gpu: &mut Sim, steps: usize, what: &str) -> [f64; 2] {
        cpu.submit(steps);
        gpu.submit(steps);
        let (c, g) = (cpu.collect().expect("the CPU's chunk"), gpu.collect().expect("the GPU's chunk"));
        assert_eq!((c.steps, g.steps), (steps, steps));
        // the scale is the rows' own
        let t = total(&c.surf);
        let f = norm([t[0], t[1], t[2]]);
        assert!(f > 0.0 && c.surf.len() == 3, "{what}: CPU force {:?}, rows {:?}", c.force, c.surf);
        assert!(c.surf[0][0] > 0.0 && c.surf[1][0] > 0.0, "{what}: both halves have drag on the CPU: {:?}", c.surf);
        // the finest level's cells are a quarter or less of the coarse ones the moment tests use as lever
        let worst = check_rows(&g.surf, &c.surf, 1e-4 * f, 8.0, what);
        check_sum(&g.surf, g.force, g.torque, 1e-4 * f, what);
        [worst[0] / f, worst[1] / f]
    }

    /// Refined grids on the GPU: the finest level's rows, averaged over the coarse step like the force, are the
    /// CPU's, before and after the boxes move (the levels and their link tables are rebuilt and uploaded again).
    #[test]
    fn refined_surfaces_match_cpu() {
        let Some(_gpu) = gpu() else {
            return;
        };
        for levels in [2, 3] {
            let mut cpu = Sim::with_levels(refined(levels), false).expect("CPU");
            let mut gpu = Sim::with_levels(refined(levels), true).expect("GPU");
            assert!(gpu.is_gpu() && gpu.device_name().starts_with("GPU"), "{}", gpu.device_name());
            let w = same_chunk(&mut cpu, &mut gpu, 20, &format!("{levels} levels, 20 coarse steps"));
            println!("surface_loads gpu refined: {levels} levels, {} links, worst difference of |F|: force {:.1e}, moment {:.1e}", finest(cpu.levels_cached()).surface_links().len(), w[0], w[1]);
            // one box to keep around the sphere per refinement level
            let mut a = adapt();
            a.keep.truncate(levels - 1);
            let mut moved = 0;
            for round in 0..3 {
                let (rc, rg) = (cpu.regrid(&a).expect("CPU regrid"), gpu.regrid(&a).expect("GPU regrid"));
                assert_eq!(rc.changed, rg.changed, "{levels} levels, round {round}: the boxes moved differently");
                assert_eq!(rc.cells_after, rg.cells_after, "{levels} levels, round {round}");
                moved += rc.any() as usize;
                let n_links = finest(gpu.levels_cached()).surface_links().len();
                assert_eq!(n_links, finest(cpu.levels_cached()).surface_links().len());
                // two chunks, so one is read from a slot the rebuilt levels have used before
                let w1 = same_chunk(&mut cpu, &mut gpu, 15, &format!("{levels} levels, round {round} after the regrid, first chunk"));
                let w2 = same_chunk(&mut cpu, &mut gpu, 10, &format!("{levels} levels, round {round} after the regrid, second chunk"));
                println!(
                    "surface_loads gpu refined: {levels} levels, round {round}, boxes moved {:?}, {n_links} links, worst difference of |F|: force {:.1e}, moment {:.1e}",
                    rc.changed,
                    w1[0].max(w2[0]),
                    w1[1].max(w2[1])
                );
            }
            assert!(moved > 0, "{levels} levels: the boxes never moved, so the GPU levels were never rebuilt");
        }
    }

    /// Links that start in the ghost layer of the finest level are marked in the GPU's table, and the surface kernel
    /// skips them as the step does: the rows are the CPU's, and add up to the GPU's force.
    #[test]
    fn links_in_the_ghost_layer_match_cpu() {
        let Some(_gpu) = gpu() else {
            return;
        };
        for levels in [2, 3] {
            let mut cpu = Sim::with_levels(refined_at_edge(levels, 0.4).expect("a body next to the ghost layer"), false).expect("CPU");
            let mut gpu = Sim::with_levels(refined_at_edge(levels, 0.4).expect("a body next to the ghost layer"), true).expect("GPU");
            assert!(gpu.is_gpu() && gpu.device_name().starts_with("GPU"), "{}", gpu.device_name());
            let (n_links, n_ghost) = (finest(cpu.levels_cached()).surface_links().len(), ghost_links(cpu.levels_cached()));
            assert!(n_ghost > 0, "{levels} levels: no link of the table starts in a ghost cell");
            assert_eq!((n_links, n_ghost), (finest(gpu.levels_cached()).surface_links().len(), ghost_links(gpu.levels_cached())));
            let w = same_chunk(&mut cpu, &mut gpu, 20, &format!("{levels} levels, a body at the edge, 20 coarse steps"));
            println!("surface_loads gpu ghost layer: {levels} levels, {n_ghost} of {n_links} links start in ghost cells, worst difference of |F|: force {:.1e}, moment {:.1e}", w[0], w[1]);
        }
    }

    /// Gauge pressure on the GPU too: a fluid at rest pushes on no surface, exactly, on one level and on two.
    #[test]
    fn at_rest_zero() {
        let Some(_gpu) = gpu() else {
            return;
        };
        for soa in [true, false] {
            let host = Solver::new(setup(Box::new(SplitSphere::new(C)), Collision::Trt, Precision::Single, 0.0));
            let mut g = GpuSolver::with_layout(&host, soa).expect("GPU");
            g.submit(50);
            let c = g.collect().expect("a chunk");
            assert_eq!(c.surf.len(), 3);
            assert!(c.surf.iter().flatten().all(|&v| v == 0.0), "one level, SoA {soa}: {:?}", c.surf);
        }
        let mut base = setup(Box::new(SplitSphere::new(C_REFINED)), Collision::Trt, Precision::Single, 0.0);
        base.nu = 0.004;
        let r = Refined::new(base, &[Region { lo: [5, 6, 6], hi: [25, 18, 18] }], || Box::new(|_| [0.0; 3])).expect("levels");
        let mut sim = Sim::with_levels(r, true).expect("GPU");
        sim.submit(50);
        let c = sim.collect().expect("a chunk");
        assert_eq!(c.surf.len(), 3);
        assert!(c.surf.iter().flatten().all(|&v| v == 0.0), "two levels: {:?}", c.surf);
    }

    /// Asking for the surfaces changes nothing else the GPU gives back: the force, the moment and the
    /// residuals of a chunk are those of the same body without names, and its populations too.
    #[test]
    fn residuals_unchanged() {
        let Some(_gpu) = gpu() else {
            return;
        };
        let run = |shape: Box<dyn Shape>| {
            let mut host = Solver::new(setup(shape, Collision::Trt, Precision::Single, U));
            let mut g = GpuSolver::new(&host).expect("GPU");
            g.submit(64);
            let c = g.collect().expect("a chunk");
            g.download(&mut host);
            (c, host)
        };
        let (plain, plain_state) = run(Box::new(Sphere { c: C, r: 0.5 }));
        let (named, named_state) = run(Box::new(SplitSphere::new(C)));
        assert!(plain.surf.is_empty() && named.surf.len() == 3);
        assert!(plain.residual.is_some(), "64 steps measure the residuals");
        assert_eq!(plain.residual, named.residual, "residuals");
        assert_eq!(plain.force, named.force, "force");
        assert_eq!(plain.torque, named.torque, "moment");
        assert!(norm(plain.force) > 0.0);
        assert!(plain_state.populations() == named_state.populations(), "the populations differ after 64 steps");
    }
}
