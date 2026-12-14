// SPDX-License-Identifier: AGPL-3.0-or-later
//! Unit tests of the radiation models on small meshes: equilibrium of an isothermal enclosure,
//! the isothermal gray slab against its exact solution (Modest, *Radiative Heat Transfer*,
//! exact solutions for one-dimensional gray media), P-1's optically thick limit (Rosseland),
//! view factors of a cube, and parallel plates.

use super::*;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use std::f64::consts::PI;

/// Exponential integral E_3(τ) = ∫₀¹ μ e^{−τ/μ} dμ (Simpson's rule; the integrand is smooth).
fn e3(tau: f64) -> f64 {
    let n = 20_000;
    let h = 1.0 / n as f64;
    let f = |mu: f64| if mu <= 0.0 { 0.0 } else { mu * (-tau / mu).exp() };
    let mut s = f(0.0) + f(1.0);
    for k in 1..n {
        s += f(k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// Surfaces by patch name.
fn surfaces(m: &FvMesh, of: impl Fn(&str) -> Surface) -> Vec<Surface> {
    m.mesh.patches().iter().map(|p| if p.kind == PatchKind::Empty { Surface::Empty } else { of(&p.name) }).collect()
}

/// A slab 0 < x < 1 between walls `xmin` and `xmax`, infinite in y (symmetry) and z (2D).
fn slab(n: usize) -> FvMesh {
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [1.0, 0.1], 0.1)
        .side(0, "xmin", PatchKind::Wall)
        .side(1, "xmax", PatchKind::Wall)
        .side(2, "sides", PatchKind::Symmetry)
        .side(3, "sides", PatchKind::Symmetry)
        .build()
        .unwrap();
    FvMesh::new(mesh)
}

fn slab_surfaces(m: &FvMesh, e_left: f64, e_right: f64) -> Vec<Surface> {
    surfaces(m, |n| match n {
        "xmin" => Surface::Wall { emissivity: e_left },
        "xmax" => Surface::Wall { emissivity: e_right },
        _ => Surface::Symmetry,
    })
}

/// Mean net radiative flux into the fluid through patch `name`, W/m².
fn patch_flux(m: &FvMesh, r: &Radiation, name: &str) -> f64 {
    let ni = m.n_internal();
    let sf = m.mesh.face_areas();
    let p = m.mesh.patch(name).unwrap();
    let (mut q, mut a) = (0.0, 0.0);
    for f in p.faces() {
        let af = norm(sf[f]);
        q += r.q[f - ni] * af;
        a += af;
    }
    q / a
}

fn all_models() -> Vec<Model> {
    vec![Model::P1, Model::DiscreteOrdinates { order: 4 }, Model::DiscreteOrdinates { order: 8 }, Model::SurfaceToSurface { rays: 256 }]
}

#[test]
fn an_isothermal_enclosure_is_in_radiative_equilibrium() {
    let t0: f64 = 500.0;
    let eb = SIGMA * t0.powi(4);
    let boxes = [
        // a 3D box with a symmetry plane
        FvMesh::new(BlockMesh::new([4, 3, 3], [0.0; 3], [1.0, 0.6, 0.5]).side(5, "top", PatchKind::Symmetry).build().unwrap()),
        // a 2D cavity with an opening at the enclosure's temperature
        FvMesh::new(BlockMesh::new_2d(5, 4, [0.0, 0.0], [1.0, 0.8], 0.2).side(1, "open", PatchKind::Patch).build().unwrap()),
    ];
    for m in &boxes {
        for model in all_models() {
            let medium = if matches!(model, Model::SurfaceToSurface { .. }) { Medium::TRANSPARENT } else { Medium { absorption: 0.5, scattering: 0.3, refractive_index: 1.0 } };
            let surf = surfaces(m, |n| match n {
                "top" => Surface::Symmetry,
                "open" => Surface::Open { temperature: t0 },
                "xmin" => Surface::Wall { emissivity: 0.8 },
                _ => Surface::Wall { emissivity: 0.3 },
            });
            let mut r = Radiation::new(m, model, medium, surf, 300.0).unwrap();
            let nb = m.mesh.n_faces() - m.n_internal();
            let t = vec![t0; m.n_cells()];
            r.solve(m, &t, &vec![t0; nb]);
            // twice: the second solve starts from the first's solution
            r.solve(m, &t, &vec![t0; nb]);
            let worst_q = r.q.iter().fold(0.0f64, |a, q| a.max(q.abs()));
            assert!(worst_q < 1e-8 * eb, "{model:?}: net wall flux {worst_q} W/m² in equilibrium");
            if r.participating() {
                let worst_g = r.g.iter().fold(0.0f64, |a, g| a.max((g / (4.0 * eb) - 1.0).abs()));
                assert!(worst_g < 1e-8, "{model:?}: G off 4σT⁴ by {worst_g}");
                let worst_s = r.heat_source(&t).iter().fold(0.0f64, |a, s| a.max(s.abs()));
                assert!(worst_s < 1e-6 * eb, "{model:?}: heat source {worst_s} W/m³ in equilibrium");
            }
        }
    }
}

#[test]
fn gray_slab_wall_flux_is_close_to_the_exact_solution() {
    // an isothermal gray gas at 1000 K, κ L = 1, between cold black walls: the exact wall flux
    // is σ T⁴ (1 − 2 E_3(κ L)) (Modest, exact 1D solutions: the isothermal slab)
    let tg: f64 = 1000.0;
    let eb = SIGMA * tg.powi(4);
    let exact = 1.0 - 2.0 * e3(1.0);
    assert!((exact - 0.7806).abs() < 1e-3, "{exact}");
    let m = slab(50);
    let nb = m.mesh.n_faces() - m.n_internal();
    let t = vec![tg; m.n_cells()];
    let cold = vec![0.0; nb];
    // discrete ordinates: S8 on 50 cells
    let mut r = Radiation::new(&m, Model::DiscreteOrdinates { order: 8 }, Medium::absorbing(1.0), slab_surfaces(&m, 1.0, 1.0), tg).unwrap();
    let info = r.solve(&m, &t, &cold);
    let q = -patch_flux(&m, &r, "xmax") / eb;
    println!("S8, 50 cells: wall flux {q:.4} σT⁴, exact {exact:.4} ({:+.2} %), {} iterations", 100.0 * (q / exact - 1.0), info.iterations);
    assert!((q / exact - 1.0).abs() < 0.02, "S8 wall flux {q} against {exact}");
    // energy: what the walls take is what the gas emits net
    let into_walls = -(patch_flux(&m, &r, "xmin") + patch_flux(&m, &r, "xmax")) * 0.1 * 0.1;
    let vol = m.mesh.cell_volumes();
    let emitted: f64 = r.heat_source(&t).iter().zip(vol).map(|(s, v)| -s * v).sum();
    assert!((into_walls / emitted - 1.0).abs() < 1e-5, "energy: walls {into_walls} W, gas {emitted} W");
    // P-1 against its own analytic solution, G = 4σT⁴ (1 − C cosh(√3 κ x)) from the slab's
    // middle with Marshak's condition: q/σT⁴ = (4C/√3) sinh(a), C = 1/((2/√3) sinh a + cosh a),
    // a = √3 κ L/2 (0.894 against the exact 0.781: P-1 overshoots at intermediate thickness)
    let a = 3f64.sqrt() / 2.0;
    let c = 1.0 / (2.0 / 3f64.sqrt() * a.sinh() + a.cosh());
    let p1_exact = 4.0 * c / 3f64.sqrt() * a.sinh();
    let mut p = Radiation::new(&m, Model::P1, Medium::absorbing(1.0), slab_surfaces(&m, 1.0, 1.0), tg).unwrap();
    p.solve(&m, &t, &cold);
    let q = -patch_flux(&m, &p, "xmax") / eb;
    println!("P-1, 50 cells: wall flux {q:.4} σT⁴, analytic P-1 {p1_exact:.4}, exact {exact:.4}");
    assert!((q / p1_exact - 1.0).abs() < 0.01, "P-1 wall flux {q} against its analytic {p1_exact}");
}

#[test]
fn p1_in_the_optically_thick_limit_is_rosseland_diffusion() {
    // τ = 200, temperature rising linearly from 1000 K to 1200 K: in the interior
    // q = −(16 σ T³ / 3β) dT/dx
    let n = 200;
    let m = slab(n);
    let beta = 200.0;
    let cc = m.mesh.cell_centres();
    let t: Vec<f64> = cc.iter().map(|x| 1000.0 + 200.0 * x[0]).collect();
    let nb = m.mesh.n_faces() - m.n_internal();
    let mut tw = vec![0.0; nb];
    let ni = m.n_internal();
    for (b, v) in tw.iter_mut().enumerate() {
        *v = 1000.0 + 200.0 * m.mesh.face_centres()[b + ni][0];
    }
    let mut r = Radiation::new(&m, Model::P1, Medium::absorbing(beta), slab_surfaces(&m, 1.0, 1.0), 1100.0).unwrap();
    r.solve(&m, &t, &tw);
    // the face between the two middle cells
    let (own, nbr) = (m.mesh.owner(), m.mesh.neighbour());
    let f = (0..ni).find(|&f| (cc[own[f]][0] - 0.5).abs() < 1.0 / n as f64 && cc[nbr[f]][0] > cc[own[f]][0] && cc[own[f]][0] < 0.5).unwrap();
    let dx = cc[nbr[f]][0] - cc[own[f]][0];
    let q = -(r.g[nbr[f]] - r.g[own[f]]) / dx / (3.0 * beta);
    let tf = 0.5 * (t[own[f]] + t[nbr[f]]);
    // heat flows down the temperature gradient, towards −x
    let rosseland = -16.0 * SIGMA * tf.powi(3) / (3.0 * beta) * 200.0;
    println!("P-1 interior flux {q:.2} W/m², Rosseland {rosseland:.2} W/m²");
    assert!((q / rosseland - 1.0).abs() < 0.01, "{q} against {rosseland}");
}

#[test]
fn parallel_plates_exchange_the_textbook_flux() {
    // infinite gray plates through a transparent gas: q = σ (T1⁴ − T2⁴)/(1/ε1 + 1/ε2 − 1)
    let (t1, t2, e1, e2): (f64, f64, f64, f64) = (1000.0, 500.0, 0.8, 0.5);
    let exact = SIGMA * (t1.powi(4) - t2.powi(4)) / (1.0 / e1 + 1.0 / e2 - 1.0);
    let m = slab(10);
    let ni = m.n_internal();
    let nb = m.mesh.n_faces() - ni;
    let mut tw = vec![0.0; nb];
    for (b, v) in tw.iter_mut().enumerate() {
        *v = if m.mesh.face_centres()[b + ni][0] < 0.5 { t1 } else { t2 };
    }
    let t = vec![700.0; m.n_cells()];
    for model in [Model::DiscreteOrdinates { order: 4 }, Model::DiscreteOrdinates { order: 8 }, Model::SurfaceToSurface { rays: 256 }] {
        let mut r = Radiation::new(&m, model, Medium::TRANSPARENT, slab_surfaces(&m, e1, e2), 700.0).unwrap();
        r.solve(&m, &t, &tw);
        let (q1, q2) = (patch_flux(&m, &r, "xmin"), patch_flux(&m, &r, "xmax"));
        println!("{model:?}: hot plate {q1:.1} W/m², cold plate {q2:.1} W/m², exact {exact:.1}");
        assert!((q1 / exact - 1.0).abs() < 0.01 && (q2 / exact + 1.0).abs() < 0.01, "{model:?}: {q1} {q2} against {exact}");
    }
}

#[test]
fn view_factors_of_a_cube() {
    // between opposite faces of a cube 0.1998, between adjacent ones 0.2000 (Modest, view
    // factor catalogue: parallel and perpendicular squares)
    let m = FvMesh::new(BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).build().unwrap());
    let surf = surfaces(&m, |_| Surface::Wall { emissivity: 1.0 });
    let r = Radiation::new(&m, Model::SurfaceToSurface { rays: 512 }, Medium::TRANSPARENT, surf, 300.0).unwrap();
    let s = r.surface_exchange().unwrap();
    let ni = m.n_internal();
    let patch_of = |i: usize| m.face_patch[s.faces[i]];
    let names: Vec<&str> = m.mesh.patches().iter().map(|p| p.name.as_str()).collect();
    let xmin = names.iter().position(|n| *n == "xmin").unwrap();
    let mut to = vec![0.0; names.len()];
    let mut area = 0.0;
    for i in 0..s.faces.len() {
        if patch_of(i) != xmin {
            continue;
        }
        area += s.area[i];
        for &(j, f) in &s.view[i] {
            to[patch_of(j as usize)] += s.area[i] * f;
        }
        // reciprocity and closure
        let sum: f64 = s.view[i].iter().map(|x| x.1).sum();
        assert!((sum - 1.0).abs() < 1e-9, "row sum {sum}");
        for &(j, f) in &s.view[i] {
            assert!((s.area[i] * f - s.area[j as usize] * s.factor(j as usize, i)).abs() < 1e-12);
        }
    }
    let _ = ni;
    for (k, name) in names.iter().enumerate() {
        let f = to[k] / area;
        let reference = match *name {
            "xmin" => 0.0,
            "xmax" => 0.19982,
            _ => 0.20004,
        };
        println!("F(xmin → {name}) = {f:.4}, reference {reference:.4}");
        assert!((f - reference).abs() < 0.01, "{name}: {f}");
    }
}

#[test]
fn walls_balance_conduction_and_radiation() {
    // an adiabatic wall in front of black surroundings at 0 K: conduction from the fluid at
    // 400 K brings what it radiates, k (T_P − T_w) = ε σ T_w⁴
    let (kw, tp) = (10.0, 400.0);
    let (tw, qr) = wall_balance(0.0, kw, tp, 1.0, 0.0);
    assert!((kw * (tp - tw) - SIGMA * tw.powi(4)).abs() < 1e-9, "{tw}");
    assert!((qr - SIGMA * tw.powi(4)).abs() < 1e-9 && tw < tp);
    // no radiation: T_w = T_P + q/k
    let (tw, qr) = wall_balance(500.0, kw, tp, 0.0, 0.0);
    assert!((tw - 450.0).abs() < 1e-9 && qr == 0.0);
    // q given and radiation absorbed from the surroundings
    let (tw, qr) = wall_balance(-200.0, kw, tp, 0.5, 300.0);
    assert!((kw * (tw - tp) + qr + 200.0).abs() < 1e-9 && (qr - (0.5 * SIGMA * tw.powi(4) - 300.0)).abs() < 1e-9);
}

#[test]
fn discrete_ordinates_scatter_conserve_energy() {
    // a scattering, absorbing box with a hot wall: what the walls give is what the gas takes
    let m = FvMesh::new(BlockMesh::new([5, 4, 3], [0.0; 3], [1.0, 0.8, 0.6]).build().unwrap());
    let surf = surfaces(&m, |n| if n == "xmin" { Surface::Wall { emissivity: 0.9 } } else { Surface::Wall { emissivity: 0.4 } });
    let ni = m.n_internal();
    let nb = m.mesh.n_faces() - ni;
    let mut tw = vec![300.0; nb];
    for (b, v) in tw.iter_mut().enumerate() {
        if m.mesh.face_centres()[b + ni][0] < 1e-9 {
            *v = 1200.0;
        }
    }
    let t = vec![500.0; m.n_cells()];
    let mut r = Radiation::new(&m, Model::DiscreteOrdinates { order: 6 }, Medium { absorption: 0.5, scattering: 1.0, refractive_index: 1.0 }, surf, 500.0).unwrap();
    let info = r.solve(&m, &t, &tw);
    assert!(info.change < 1e-6, "{info:?}");
    let vol = m.mesh.cell_volumes();
    let absorbed: f64 = r.heat_source(&t).iter().zip(vol).map(|(s, v)| s * v).sum();
    let given = r.boundary_power(&m);
    println!("walls give {given:.2} W, gas takes {absorbed:.2} W in {} iterations", info.iterations);
    assert!(given > 0.0 && (given / absorbed - 1.0).abs() < 1e-4, "{given} {absorbed}");
    // the intensity is positive everywhere
    let d = r.ordinates().unwrap();
    assert!(d.intensity.iter().flatten().all(|i| *i >= 0.0));
    assert!(d.dirs.iter().map(|x| x.w).sum::<f64>() - 4.0 * PI < 1e-12);
}
