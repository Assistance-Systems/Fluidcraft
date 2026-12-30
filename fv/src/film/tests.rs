// SPDX-License-Identifier: AGPL-3.0-or-later
//! The film against exact solutions of the thin-film equations: Nusselt's falling film, the
//! Couette film under a constant gas shear, the self-similar spreading of a gravity current
//! (Huppert 1982) and Jeffreys's draining film; its liquid conserved to round-off.

use super::*;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};

const SIDES: [&str; 4] = ["xmin", "xmax", "ymin", "ymax"];

/// The film on the patches named in `film` of `mesh`; the sides xmin, xmax, ymin, ymax open
/// where `open` says so (the others closed).
fn film_on(mesh: &PolyMesh, film: &[&str], open: [bool; 4]) -> FilmMesh {
    let marks: Vec<Option<u16>> = mesh.patches().iter().map(|p| film.iter().position(|f| *f == p.name).map(|w| w as u16)).collect();
    let beyond: Vec<Beyond> = mesh
        .patches()
        .iter()
        .map(|p| match SIDES.iter().position(|s| *s == p.name) {
            Some(k) if open[k] => Beyond::Open(k as u16),
            _ => Beyond::Closed,
        })
        .collect();
    FilmMesh::new(mesh, &marks, film.iter().map(|s| s.to_string()).collect(), &beyond, SIDES.iter().map(|s| s.to_string()).collect())
}

/// A plate of `nx` × `ny` cells over [0, l] × [0, w]: the floor (zmin) of a box one cell high.
fn plate(nx: usize, ny: usize, x: [f64; 2], w: f64, open: [bool; 4]) -> FilmMesh {
    let mesh = BlockMesh::new([nx, ny, 1], [x[0], 0.0, 0.0], [x[1], w, 0.01]).side(4, "plate", PatchKind::Wall).build().unwrap();
    film_on(&mesh, &["plate"], open)
}

/// Gravity of 9.81 m/s² on a plate tilted by `theta` (radians) about y: along x down the slope,
/// and into the plate.
fn tilted(theta: f64) -> V3 {
    [9.81 * theta.sin(), 0.0, -9.81 * theta.cos()]
}

#[test]
fn surface_mesh_of_a_plate() {
    let m = plate(4, 3, [0.0, 0.4], 0.3, [true, false, false, false]);
    assert_eq!(m.n_cells(), 12);
    // inner edges (nx−1) ny + nx (ny−1), rims around 2 (nx + ny)
    assert_eq!(m.edges.len(), 3 * 3 + 4 * 2);
    assert_eq!(m.rims.len(), 2 * (4 + 3));
    assert!((m.total_area() - 0.12).abs() < 1e-14);
    for n in m.normal.iter().take(m.n_cells()) {
        assert!((n[2] - 1.0).abs() < 1e-14, "the normal points into the gas");
    }
    for e in &m.edges {
        assert!((e.dp - 0.05).abs() < 1e-12 && (e.dn - 0.05).abs() < 1e-12, "{e:?}");
        assert!((dot(e.normal, sub(m.centre[e.n as usize], m.centre[e.p as usize])) - (e.dp + e.dn)).abs() < 1e-12);
        assert!((e.weight() - 0.5).abs() < 1e-12);
    }
    // the rims at xmin are open (side 0), the others closed
    for r in &m.rims {
        let at_xmin = r.normal[0] < -0.5;
        assert_eq!(r.beyond == Beyond::Open(0), at_xmin, "{r:?}");
    }
}

#[test]
fn godunov_flux_takes_the_upwind_side() {
    // a flow towards +: the left state's flux, whichever side is thicker
    assert_eq!(godunov(2.0, 1.0, 1.0, 0.0), 8.0);
    assert_eq!(godunov(1.0, 2.0, 1.0, 0.0), 1.0);
    // towards −: the right state's
    assert_eq!(godunov(2.0, 1.0, -1.0, 0.0), -1.0);
    assert_eq!(godunov(1.0, 2.0, -1.0, 0.0), -8.0);
    // a dry side gives nothing and takes the other's outflow
    assert_eq!(godunov(0.0, 1.0, 1.0, 0.0), 0.0);
    assert_eq!(godunov(1.0, 0.0, 1.0, 0.0), 1.0);
    // gravity down one way and the shear the other: the flux turns at h = −2b/3a inside
    let (a, b) = (1.0, -1.5);
    let hs = -2.0 * b / (3.0 * a);
    assert_eq!(godunov(2.0, 0.5, a, b), flux(2.0, a, b).max(flux(0.5, a, b)).max(flux(hs, a, b)));
    assert_eq!(godunov(0.5, 2.0, a, b), flux(2.0, a, b).min(flux(0.5, a, b)).min(flux(hs, a, b)));
}

/// Nusselt (1916): a film fed with q per width down a plane inclined at θ settles at
/// h = (3 μ q / (ρ g sin θ))^⅓ with the mean velocity q/h and the surface velocity 3/2 of it.
#[test]
fn falling_film_settles_at_the_nusselt_thickness() {
    let (theta, q, w) = (30f64.to_radians(), 1e-5, 0.02);
    let liquid = FilmLiquid::water();
    let (rho, mu) = (liquid.density, liquid.viscosity);
    let mut run = FilmRun::new(plate(20, 2, [0.0, 0.1], w, [true, true, false, false]), liquid, tilted(theta));
    assert!(run.add_feed(0, rho * q * w));
    assert!(run.settle(), "{:?}", run.notes);
    let g = 9.81 * theta.sin();
    let h_n = (3.0 * mu * q / (rho * g)).cbrt();
    let (u, us) = (run.velocity(), run.surface_velocity());
    for (c, h) in run.thickness().iter().enumerate() {
        assert!((h / h_n - 1.0).abs() < 1e-5, "cell {c}: h = {h}, Nusselt {h_n}");
        assert!((u[c][0] / (q / h_n) - 1.0).abs() < 1e-5, "cell {c}: mean velocity {:?}", u[c]);
        assert!((us[c][0] / (rho * g * h_n * h_n / (2.0 * mu)) - 1.0).abs() < 1e-5, "cell {c}: surface velocity {:?}", us[c]);
        assert!((us[c][0] / u[c][0] - 1.5).abs() < 1e-9);
        assert!(u[c][1].abs() < 1e-12 && u[c][2].abs() < 1e-12);
    }
    // what is fed in at the top leaves at the bottom
    let r = run.results(0.0);
    assert!(r.steady && r.settled);
    assert!((r.fed - rho * q * w).abs() < 1e-15);
    assert!((r.left[1].1 / r.fed - 1.0).abs() < 1e-5, "{:?}", r.left);
    assert_eq!(r.left[0].1, 0.0);
}

/// A film driven by a constant gas shear τ over a level wall (Couette): q = τ h² / (2μ), so
/// h = (2 μ q / τ)^½, the mean velocity τ h / (2μ) and the surface velocity τ h / μ.
#[test]
fn shear_driven_film_is_the_couette_film() {
    let (tau, q, w) = (0.5, 2e-6, 0.01);
    let liquid = FilmLiquid::water();
    let (rho, mu) = (liquid.density, liquid.viscosity);
    let mut run = FilmRun::new(plate(25, 1, [0.0, 0.05], w, [true, true, false, false]), liquid, [0.0; 3]);
    let n = run.n_cells();
    run.set_gas(&vec![[tau, 0.0, 0.0]; n], &vec![1e5; n]);
    assert!(run.add_feed(0, rho * q * w));
    assert!(run.settle(), "{:?}", run.notes);
    let h_c = (2.0 * mu * q / tau).sqrt();
    let (u, us) = (run.velocity(), run.surface_velocity());
    for (c, h) in run.thickness().iter().enumerate() {
        assert!((h / h_c - 1.0).abs() < 1e-5, "cell {c}: h = {h}, Couette {h_c}");
        assert!((u[c][0] / (tau * h_c / (2.0 * mu)) - 1.0).abs() < 1e-5);
        assert!((us[c][0] / (tau * h_c / mu) - 1.0).abs() < 1e-5);
    }
    // a shear across the wall's normal does nothing
    let mut run2 = FilmRun::new(plate(5, 1, [0.0, 0.05], w, [true, true, false, false]), FilmLiquid::water(), [0.0; 3]);
    run2.set_thickness(|_| 1e-4);
    run2.set_gas(&[[0.0, 0.0, 3.0]; 5], &[]);
    assert!(run2.velocity().iter().all(|v| v.iter().all(|x| x.abs() < 1e-15)));
}

/// A mound of liquid on a level wall spreads under its own weight as the self-similar gravity
/// current of Huppert (1982, "The propagation of two-dimensional and axisymmetric viscous
/// gravity currents over a rigid horizontal surface", J. Fluid Mech. 121, 43–58): with
/// h_t = (ρg/3μ) (h³ h_x)_x and D = ρg/(12μ), h = (Dt)^−⅕ (C − 3/40 x² (Dt)^−⅖)^⅓, so its
/// height falls as t^−⅕ and its front moves as t^⅕. Its liquid is conserved to round-off.
#[test]
fn spreading_film_follows_the_similarity_solution_and_conserves_its_liquid() {
    let liquid = FilmLiquid::water();
    let (rho, mu) = (liquid.density, liquid.viscosity);
    let d = rho * 9.81 / (12.0 * mu);
    let c0 = 7.5e-8;
    let exact = |x: f64, t: f64| {
        let s = (d * t).powf(0.2);
        (c0 - 3.0 / 40.0 * x * x / (s * s)).max(0.0).cbrt() / s
    };
    let front = |t: f64| (40.0 * c0 / 3.0).sqrt() * (d * t).powf(0.2);
    let (t0, t1) = (1e5 / d, 32.0 * 1e5 / d);
    let n = 120;
    let dx = 0.06 / n as f64;
    let mut run = FilmRun::new(plate(n, 1, [-0.03, 0.03], 0.005, [false; 4]), liquid, [0.0, 0.0, -9.81]);
    run.set_thickness(|x| exact(x[0], t0));
    let m0 = run.mass();
    let h_max0 = run.thickness().iter().copied().fold(0.0, f64::max);
    // in steps of the flow, each sub-cycled
    let mut h_min = f64::INFINITY;
    for k in 0..31 {
        run.advance((t1 - t0) / 31.0);
        h_min = h_min.min(run.thickness().iter().copied().fold(f64::INFINITY, f64::min));
        assert!((run.mass() - m0).abs() <= 1e-13 * m0, "step {k}: mass {} against {m0}", run.mass());
    }
    assert!(h_min >= 0.0, "the film stays positive");
    let h = run.thickness();
    let h_max = h.iter().copied().fold(0.0, f64::max);
    // the height halves from t0 to 32 t0
    assert!((h_max / h_max0 - 0.5).abs() < 0.02, "height ratio {}", h_max / h_max0);
    assert!((h_max / exact(0.5 * dx, t1) - 1.0).abs() < 0.03, "height {h_max} against {}", exact(0.5 * dx, t1));
    // and the front has moved out to the similarity solution's, within three cells
    let wet = |c: &usize| h[*c] > 1e-3 * h_max;
    let edge = (0..n).filter(wet).map(|c| run.mesh.centre[c][0].abs()).fold(0.0, f64::max);
    assert!((edge - front(t1)).abs() < 3.0 * dx, "front at {edge}, similarity {}", front(t1));
    // nothing left the closed plate, nothing was rounded away
    assert_eq!(run.budget.left.iter().sum::<f64>(), 0.0);
    assert!(run.budget.removed.abs() <= 1e-15 * m0);
}

/// A film on a vertical wall with an open lower edge drains: behind its first front its
/// thickness is Jeffreys's (1930) h = (μ x / (ρ g t))^½ (x from the upper edge), the scheme
/// converging to it at first order (an upwind scheme); it stays positive, and the liquid that
/// left plus what is on the wall is what was there.
#[test]
fn draining_film_thins_as_jeffreys_and_its_budget_closes() {
    let liquid = FilmLiquid::water();
    let (rho, mu) = (liquid.density, liquid.viscosity);
    // the error against Jeffreys at x = 2, 5 and 8 cm on 50 and on 100 cells
    let mut errors = vec![];
    for n in [50, 100] {
        let mut run = FilmRun::new(plate(n, 1, [0.0, 0.1], 0.01, [false, true, false, false]), liquid, tilted(90f64.to_radians()));
        run.set_thickness(|_| 5e-4);
        let m0 = run.mass();
        for _ in 0..20 {
            run.advance(0.05);
            assert!(run.thickness().iter().all(|h| *h >= 0.0));
            let b = &run.budget;
            assert!((b.expected() - run.mass()).abs() <= 1e-12 * m0, "{b:?} against {}", run.mass());
        }
        let t = run.time;
        assert!((t - 1.0).abs() < 1e-12);
        let h = run.thickness();
        let e: Vec<f64> = [0.02, 0.05, 0.08]
            .iter()
            .map(|x| {
                let c = (0..n).min_by(|a, b| (run.mesh.centre[*a][0] - x).abs().total_cmp(&(run.mesh.centre[*b][0] - x).abs())).unwrap();
                let x = run.mesh.centre[c][0];
                h[c] / (mu * x / (rho * 9.81 * t)).sqrt() - 1.0
            })
            .collect();
        errors.push(e);
        // most of it has left at the lower edge
        assert!(run.budget.left[1] > 0.8 * m0);
        let r = run.results(t);
        assert!(!r.steady);
        assert!((r.initial - r.left_total() - r.mass()).abs() <= 1e-12 * m0);
    }
    for k in 0..3 {
        assert!(errors[0][k].abs() < 0.08 && errors[1][k].abs() < 0.04, "{errors:?}");
        // first order: twice the cells, about half the error
        assert!(errors[1][k].abs() < 0.6 * errors[0][k].abs(), "{errors:?}");
    }
}

/// Droplets that join the film add to it exactly, and liquid taken out (splashing) leaves a
/// dry wall at zero; the budget closes to round-off throughout.
#[test]
fn deposits_and_takes_close_the_budget() {
    let mut run = FilmRun::new(plate(6, 6, [0.0, 0.06], 0.06, [true, true, true, true]), FilmLiquid::water(), tilted(0.3));
    for c in 0..run.n_cells() {
        run.deposit(c, 1e-6 * (1 + c % 5) as f64, [1e-6, 0.0, -2e-6], 0.0);
    }
    let deposited = run.budget.deposited;
    assert!((run.mass() - deposited).abs() <= 1e-15);
    run.advance(0.01);
    let m = run.mass();
    assert!((run.budget.expected() - m).abs() <= 1e-12 * deposited);
    // the droplets' momentum along the wall pushed the film for that step only
    assert!(run.impulse.iter().all(|j| *j == [0.0; 3]));
    // take more than a cell holds: it dries to zero exactly
    let have = run.thickness()[7] * run.mesh.area[7] * run.liquid.density;
    let taken = run.take(7, 2.0 * have + 1.0);
    assert!((taken - have).abs() <= 1e-18 && run.thickness()[7] == 0.0);
    assert!((run.budget.expected() - run.mass()).abs() <= 1e-12 * deposited);
    // nonsense is ignored
    run.deposit(run.n_cells(), 1.0, [0.0; 3], 0.0);
    run.deposit(0, f64::NAN, [0.0; 3], 0.0);
    assert_eq!(run.take(0, -1.0), 0.0);
    assert!((run.budget.expected() - run.mass()).abs() <= 1e-12 * deposited);
}

/// A film on a vertical wall runs down over the fold onto the floor it meets (the inside
/// corner of a box): the finite-area edges join the two walls, and nothing is lost there.
#[test]
fn film_runs_over_a_fold_onto_the_floor() {
    let mesh = BlockMesh::new([6, 1, 6], [0.0, 0.0, 0.0], [0.06, 0.01, 0.06]).side(0, "wall", PatchKind::Wall).side(4, "floor", PatchKind::Wall).build().unwrap();
    let m = film_on(&mesh, &["wall", "floor"], [false, false, false, false]);
    assert_eq!(m.n_cells(), 12);
    // the five inner edges of each wall and the fold between them
    assert_eq!(m.edges.len(), 11);
    let fold = m.edges.iter().find(|e| m.wall[e.p as usize] != m.wall[e.n as usize]).expect("a fold");
    // across the fold each side's vector lies in its own wall
    assert!(dot(fold.mp, m.normal[fold.p as usize]).abs() < 1e-12 && dot(fold.mn, m.normal[fold.n as usize]).abs() < 1e-12);
    let mut run = FilmRun::new(m, FilmLiquid::water(), [0.0, 0.0, -9.81]);
    run.set_thickness(|x| if x[0] < 0.001 { 3e-4 } else { 0.0 });
    let m0 = run.mass();
    run.advance(0.5);
    let floor: f64 = (0..run.n_cells()).filter(|&c| run.mesh.wall[c] == 1).map(|c| run.thickness()[c] * run.mesh.area[c]).sum::<f64>() * run.liquid.density;
    assert!(floor > 0.3 * m0, "{floor} of {m0} on the floor");
    assert!((run.mass() - m0).abs() <= 1e-13 * m0);
    assert!(run.thickness().iter().all(|h| *h >= 0.0));
}

#[test]
fn checkpoint_keeps_the_film() {
    let mut a = FilmRun::new(plate(4, 2, [0.0, 0.04], 0.02, [false, true, false, false]), FilmLiquid::water(), tilted(0.5));
    a.set_thickness(|x| 1e-4 * (1.0 + x[0] * 10.0));
    a.advance(0.02);
    let mut w = Writer::new();
    a.save(&mut w);
    let mut r = Reader::new(w.finish()).unwrap();
    let mut b = FilmRun::new(plate(4, 2, [0.0, 0.04], 0.02, [false, true, false, false]), FilmLiquid::water(), tilted(0.5));
    b.load(&mut r).unwrap();
    assert_eq!(a.thickness(), b.thickness());
    assert_eq!(a.budget, b.budget);
    assert_eq!(a.time, b.time);
    a.advance(0.02);
    b.advance(0.02);
    assert_eq!(a.thickness(), b.thickness());
    // droplets that land after the film's last step push it over the next one, and a steady run's go on landing
    let on = |run: &FilmRun| {
        let mut w = Writer::new();
        run.save(&mut w);
        let mut c = FilmRun::new(plate(4, 2, [0.0, 0.04], 0.02, [false, true, false, false]), FilmLiquid::water(), tilted(0.5));
        c.load(&mut Reader::new(w.finish()).unwrap()).unwrap();
        c
    };
    a.deposit(3, 1e-6, [2e-5, 0.0, -4e-5], 300.0);
    a.set_rates(&[(1, 1e-4, [1e-3, 0.0, 0.0], 0.0)]);
    let mut b = on(&a);
    a.advance(0.02);
    b.advance(0.02);
    assert_eq!((a.thickness(), a.temperature(), &a.deposition), (b.thickness(), b.temperature(), &b.deposition));
    assert_eq!(a.budget, b.budget);
    // a checkpoint of another mesh is refused
    let mut w = Writer::new();
    a.save(&mut w);
    let mut r = Reader::new(w.finish()).unwrap();
    let mut c = FilmRun::new(plate(3, 2, [0.0, 0.04], 0.02, [false, true, false, false]), FilmLiquid::water(), tilted(0.5));
    assert!(c.load(&mut r).is_err());
}

#[test]
fn fields_sit_on_the_film_faces() {
    let mesh = BlockMesh::new([3, 1, 1], [0.0; 3], [0.03, 0.01, 0.01]).side(4, "plate", PatchKind::Wall).build().unwrap();
    let nb = mesh.n_faces() - mesh.n_internal_faces();
    let mut run = FilmRun::new(film_on(&mesh, &["plate"], [false; 4]), FilmLiquid::water(), [0.0, 0.0, -9.81]);
    run.set_thickness(|_| 2e-4);
    let fields = run.fields(nb);
    let th = &fields.iter().find(|f| f.0 == "Film thickness").unwrap().3;
    assert_eq!(th.len(), nb);
    assert_eq!(th.iter().filter(|v| !v.is_nan()).count(), 3);
    for &f in &run.mesh.faces {
        assert!((th[f - run.mesh.n_internal] - 2e-4).abs() < 1e-18);
    }
    let m = &fields.iter().find(|f| f.0 == "Film mass per area").unwrap().3;
    assert!(m.iter().filter(|v| !v.is_nan()).all(|v| (v - 2e-4 * run.liquid.density).abs() < 1e-12));
    assert_eq!(fields.iter().find(|f| f.0 == "Film velocity").unwrap().3.len(), 3 * nb);
    assert!(fields.iter().all(|f| f.0 != "Film temperature"));
    run.with_heat = true;
    assert!(run.fields(nb).iter().any(|f| f.0 == "Film temperature"));
}
