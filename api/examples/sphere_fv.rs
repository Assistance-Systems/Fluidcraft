//! The default sphere on the finite-volume solver: automated mesh, quality, and the first
//! iterations of a steady run. `cargo run --release -p fluidcraft-api --example sphere_fv -- [laminar|sst|gamma] [iters]`
//! (gamma: k-ω SST with the γ transition model).
use fluidcraft_api::{execute, Session};
use fluidcraft_case::solver::Solver;
use serde_json::json;

#[allow(clippy::needless_range_loop)]
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let model = match args.get(1).map(String::as_str) {
        Some("laminar") => "laminar",
        Some("gamma") => "k_omega_sst_gamma",
        _ => "k_omega_sst",
    };
    let iters: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(40);
    let dir = std::env::temp_dir().join("fluidcraft-sphere-fv");
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 4)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    let speed: f64 = std::env::var("SPEED").ok().and_then(|v| v.parse().ok()).unwrap_or(10.0);
    execute(&mut s, "case.set", json!({"speed": speed, "out": dir.join("out")})).unwrap();
    execute(
        &mut s,
        "solver.set",
        json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": model}}),
    )
    .unwrap();
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "time": "steady", "turbulence": model}),
    )
    .unwrap();
    if std::env::var("BASE").is_ok() || std::env::var("LAYERS").is_ok() {
        let b0 = std::env::var("BASE").ok().and_then(|v| v.parse::<f64>().ok());
        let name = s.case.solver.mesh.clone();
        for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
            if let fluidcraft::case::MeshKind::Polyhedral {
                source: fluidcraft::case::PolySource::Automated { base_size, prism_layers, .. },
            } = &mut m.kind
            {
                if let Some(b) = b0 {
                    *base_size = b;
                }
                if let Some(n) = std::env::var("LAYERS").ok().and_then(|v| v.parse().ok()) {
                    *prism_layers = n;
                }
            }
        }
    }
    let t = std::time::Instant::now();
    let (plan, auto) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    println!(
        "mesh {:.1} s: {:?}\n{:?}\nlayers {} ratio {:.3} y+ {}",
        t.elapsed().as_secs_f64(),
        auto.quality,
        auto.layers,
        plan.prism_layers.value,
        plan.prism_ratio.value,
        plan.y_plus.value
    );
    for w in &auto.warnings {
        println!("  warning: {w}");
    }
    // stage: castellated | snapped | layers (default: the automated mesh as is)
    let stage = args.get(3).cloned().unwrap_or_default();
    let mut mesh = auto.mesh;
    if stage == "castellated" || stage == "snapped" {
        mesh = fluidcraft_mesh::octree::generate(&plan.spec()).unwrap().mesh;
        if stage == "snapped" {
            let surfaces: Vec<(&str, &[[f64; 3]; 3])> = vec![];
            let _ = surfaces;
            let tris = plan.parts[0].1.clone();
            let r = fluidcraft_mesh::snap::snap(&mut mesh, &[(plan.parts[0].0.as_str(), tris.as_slice())], 3);
            println!("{r:?}");
            if std::env::var("FLUIDCRAFT_NO_MERGE").is_err() {
                let (m, rep) = fluidcraft_mesh::merge::merge_wall_faces(&mesh, &[plan.parts[0].0.as_str()]).unwrap();
                println!("{rep:?}");
                let q = fluidcraft_mesh::quality::check(&m);
                println!("merged: ok {} open {:.2e} nonorth {:.1}", q.ok(), q.max_open_ratio, q.max_non_orthogonality);
                let q = fluidcraft_mesh::quality::check(&mesh);
                println!("unmerged: ok {} open {:.2e} nonorth {:.1}", q.ok(), q.max_open_ratio, q.max_non_orthogonality);
                mesh = m;
            }
        }
        println!("{stage}: {:?}", fluidcraft_fv::auto_mesh::summary(&mesh));
        boundary_angles(&mesh);
    }
    if stage == "layers" || stage == "diag" {
        boundary_angles(&mesh);
    }
    if stage == "diag" {
        worst_faces(&mesh, mesh.n_cells());
        return;
    }
    let mut case = s.case.clone();
    case.sync_setup();
    let region = case.setup.regions.get(0).unwrap().name.clone();
    let mut solver = fluidcraft_fv::solver::FvSolver::new(&case.setup, &region, mesh).unwrap();
    println!("rough cells {} poor {}", solver.flow.m.rough.iter().filter(|&&r| r).count(), solver.flow.m.poor);
    if let Ok(a) = std::env::var("ALPHA_U") {
        solver.flow.settings.alpha_u = a.parse().unwrap();
    }
    if let Ok(a) = std::env::var("ALPHA_P") {
        solver.flow.settings.alpha_p = a.parse().unwrap();
    }
    if std::env::var("LL").is_ok() {
        solver.flow.settings.convection = fluidcraft_fv::ops::Convection::LimitedLinear;
    }
    if std::env::var("UPWIND").is_ok() {
        solver.flow.settings.convection = fluidcraft_fv::ops::Convection::Upwind;
    }
    if let Ok(a) = std::env::var("NONORTH") {
        solver.flow.settings.non_orth_correctors = a.parse().unwrap();
    }
    let t_run = std::time::Instant::now();
    for i in 0..iters {
        if i == iters - 1 {
            println!("iterations took {:.2} s ({:.3} s each)", t_run.elapsed().as_secs_f64(), t_run.elapsed().as_secs_f64() / i.max(1) as f64);
        }
        solver.begin_step(1.0).unwrap();
        let r = solver.outer_iter(&[]);
        let info = solver.end_step().ok();
        let u = &solver.flow.u;
        let (mut umax, mut at) = (0.0f64, 0);
        for c in 0..u[0].cells.len() {
            let m = (u[0].cells[c].powi(2) + u[1].cells[c].powi(2) + u[2].cells[c].powi(2)).sqrt();
            if m > umax {
                umax = m;
                at = c;
            }
        }
        if (i + 1) % 25 == 0 {
            // the wake: the most negative streamwise velocity behind the sphere, and where
            let cc = solver.flow.m.mesh.cell_centres();
            let (mut umin, mut at) = (f64::MAX, [0.0; 3]);
            for c in 0..cc.len() {
                let x = cc[c];
                if x[0] > 0.5 && x[0] < 2.0 && x[1].abs() < 0.4 && x[2].abs() < 0.4 && u[0].cells[c] < umin {
                    umin = u[0].cells[c];
                    at = x;
                }
            }
            println!("    wake min u_x {umin:.3} at {at:?}");
        }
        let f = solver.flow.force(&["Part/surface"]);
        let cd = 2.0 * f[0] / (speed * speed * std::f64::consts::PI * 0.25);
        let nut_max = solver
            .flow
            .turbulence
            .as_ref()
            .map_or(0.0, |t| t.nut().iter().fold(0.0f64, |a, &b| a.max(b)) / 1.5e-5);
        let (pmin, pmax) = solver
            .flow
            .p
            .cells
            .iter()
            .fold((f64::MAX, f64::MIN), |(a, b), &v| (a.min(v), b.max(v)));
        let res: Vec<String> = info
            .map(|i| i.residuals.iter().map(|r| format!("{:.1e}", r.value)).collect())
            .unwrap_or_default();
        let res = res.join(" ");
        println!("{i:3} Cd {cd:.4} nut/nu {nut_max:.0} p {pmin:.3e}..{pmax:.3e} res {res} {:?} |u|max {umax:.3e} at cell {at} {:?} vol {:.2e}", r.as_ref().ok().map(|_| ()), solver.flow.m.mesh.cell_centres()[at], solver.flow.m.mesh.cell_volumes()[at]);
        if r.is_err() {
            println!("{r:?}");
            break;
        }
    }
}

#[allow(dead_code)]
pub fn worst_faces(m: &fluidcraft_mesh::PolyMesh, n_old: usize) {
    use fluidcraft_mesh::geom::{dot, norm, sub};
    let (fc, fa, cc) = (m.face_centres(), m.face_areas(), m.cell_centres());
    let (own, nb) = (m.owner(), m.neighbour());
    let mut v: Vec<(f64, f64, usize)> = (0..m.n_internal_faces())
        .map(|f| {
            let d = sub(cc[nb[f]], cc[own[f]]);
            let s = fa[f];
            let t = dot(sub(fc[f], cc[own[f]]), s) / dot(d, s);
            let x = [
                cc[own[f]][0] + t * d[0],
                cc[own[f]][1] + t * d[1],
                cc[own[f]][2] + t * d[2],
            ];
            let ang = (dot(d, s) / (norm(d) * norm(s))).clamp(-1.0, 1.0).acos().to_degrees();
            (norm(sub(fc[f], x)) / norm(d), ang, f)
        })
        .collect();
    let mut kinds = std::collections::HashMap::new();
    for &(_, ang, f) in &v {
        if ang > 70.0 {
            let k = (own[f] >= n_old, nb[f] >= n_old, m.face(f).len());
            *kinds.entry(k).or_insert(0usize) += 1;
        }
    }
    println!("bad faces by (owner is prism, neighbour is prism, points): {kinds:?}");
    v.sort_by(|a, b| b.1.total_cmp(&a.1));
    for &(sk, ang, f) in v.iter().take(5).chain(v.iter().skip(3000).take(2)) {
        println!("skew {sk:.1} angle {ang:.1} face {f} pts {} own {} ({}) nb {} ({}) |d| {:.2e} area {:.2e} vol {:.2e} {:.2e} at {:?}",
            m.face(f).len(), own[f], own[f] >= n_old, nb[f], nb[f] >= n_old, norm(sub(cc[nb[f]], cc[own[f]])), norm(fa[f]), m.cell_volumes()[own[f]], m.cell_volumes()[nb[f]], fc[f]);
    }
}

#[allow(dead_code)]
pub fn boundary_angles(m: &fluidcraft_mesh::PolyMesh) {
    use fluidcraft_mesh::geom::{dot, norm, sub};
    let (fc, fa, cc, own) = (m.face_centres(), m.face_areas(), m.cell_centres(), m.owner());
    let mut worst = (0.0f64, 0usize);
    let mut over = [0usize; 3];
    for f in m.n_internal_faces()..m.n_faces() {
        let d = sub(fc[f], cc[own[f]]);
        let a = (dot(d, fa[f]) / (norm(d) * norm(fa[f])))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        if a > worst.0 {
            worst = (a, f);
        }
        for (i, t) in [70.0, 80.0, 89.0].iter().enumerate() {
            if a > *t {
                over[i] += 1;
            }
        }
    }
    // the owners of the tilted boundary faces, by how many boundary faces they have
    let mut by_count = std::collections::BTreeMap::new();
    for f in m.n_internal_faces()..m.n_faces() {
        let d = sub(fc[f], cc[own[f]]);
        let a = (dot(d, fa[f]) / (norm(d) * norm(fa[f]))).clamp(-1.0, 1.0).acos().to_degrees();
        let nb = m.cell_faces(own[f]).iter().filter(|&&g| g >= m.n_internal_faces()).count();
        let e = by_count.entry(nb).or_insert([0usize; 2]);
        e[0] += 1;
        if a > 70.0 {
            e[1] += 1;
        }
    }
    if std::env::var("DUMP").is_ok() {
        let mut worst = (0.0f64, 0usize);
        for f in m.n_internal_faces()..m.n_faces() {
            let d = sub(fc[f], cc[own[f]]);
            let a = (dot(d, fa[f]) / (norm(d) * norm(fa[f]))).clamp(-1.0, 1.0).acos().to_degrees();
            if a > worst.0 { worst = (a, f); }
        }
        let c = own[worst.1];
        println!("worst {:.1} face {} cell {c} centre {:?}", worst.0, worst.1, cc[c]);
        for &g in m.cell_faces(c) {
            let d = sub(fc[g], cc[c]);
            let s = if own[g] == c { fa[g] } else { [-fa[g][0], -fa[g][1], -fa[g][2]] };
            let a = (dot(d, s) / (norm(d) * norm(s))).clamp(-1.0, 1.0).acos().to_degrees();
            println!("  face {g} boundary {} angle(fc-cc, S) {a:.1} |S| {:.2e} pts {:?}", g >= m.n_internal_faces(), norm(fa[g]), m.face(g).iter().map(|&p| m.points()[p].map(|v| (v * 1e4).round() / 1e4)).collect::<Vec<_>>());
        }
    }
    println!("boundary faces by owner's boundary-face count: [all, over 70°] {by_count:?}");
    println!(
        "boundary non-orthogonality max {:.1}° at face {} ({:?}), faces over 70/80/89°: {over:?}",
        worst.0, worst.1, fc[worst.1]
    );
}
