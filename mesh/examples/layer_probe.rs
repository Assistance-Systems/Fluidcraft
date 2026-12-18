//! Grow prism layers on a mesh saved by the automated mesher (FC_DBG_DUMP=dir) and report what
//! happens: `layer_probe <polyMesh dir> <patch,patch> <first> <ratio> <layers> [fraction] [max non-orthogonality]`.
//! `FC_DBG_SKEW=1` also counts the faces by skewness and lists the worst.
use fluidcraft_mesh::layers::{add_layers, LayerSpec};
use fluidcraft_mesh::{foam, quality};
use std::path::Path;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 6 {
        eprintln!("usage: layer_probe <polyMesh dir> <patch,patch> <first> <ratio> <layers> [fraction] [max non-orthogonality]");
        std::process::exit(2);
    }
    let t = std::time::Instant::now();
    let m = foam::read(Path::new(&a[1])).expect("read mesh");
    eprintln!("read {} cells in {:.1}s", m.n_cells(), t.elapsed().as_secs_f64());
    let q = quality::check(&m);
    eprintln!("before: bad cells {}, max non-orthogonality {:.1}", q.n_bad_cells, q.max_non_orthogonality);
    let spec = LayerSpec {
        patches: a[2].split(',').map(String::from).collect(),
        first: a[3].parse().unwrap(),
        ratio: a[4].parse().unwrap(),
        layers: a[5].parse().unwrap(),
        max_fraction: a.get(6).map_or(0.5, |v| v.parse().unwrap()),
        max_lean_deg: 90.0,
        max_non_orthogonality: a.get(7).map_or(70.0, |v| v.parse().unwrap()),
    };
    let t = std::time::Instant::now();
    match add_layers(&m, &spec) {
        Ok((g, r)) => {
            let n_wall: usize = m.patches().iter().filter(|p| spec.patches.contains(&p.name)).map(|p| p.len).sum();
            let q = quality::check(&g);
            println!(
                "layers {} prism cells {} unlayered {} of {} wall faces ({:.1}%), thinned points {}, min share {:.3}, faces under half the plan {}",
                r.layers, r.prism_cells, r.unlayered_faces, n_wall, 100.0 * r.unlayered_faces as f64 / n_wall.max(1) as f64, r.thinned_points, r.min_share, r.thin_faces
            );
            println!("after: cells {} bad cells {} max non-orthogonality {:.1} max skewness {:.1}", g.n_cells(), q.n_bad_cells, q.max_non_orthogonality, q.max_skewness);
            if std::env::var("FC_DBG_SKEW").is_ok() {
                let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
                let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
                let norm = |a: [f64; 3]| dot(a, a).sqrt();
                let (fc, fa, cc, vol) = (g.face_centres(), g.face_areas(), g.cell_centres(), g.cell_volumes());
                let (own, nb) = (g.owner(), g.neighbour());
                let thin = |c: usize| -> f64 {
                    let w = g.cell_faces(c).iter().map(|&f| norm(fa[f])).fold(0.0, f64::max);
                    vol[c] / (w * w.sqrt()).max(1e-300)
                };
                let mut rows = Vec::new();
                for f in 0..g.n_internal_faces() {
                    let d = sub(cc[nb[f]], cc[own[f]]);
                    let s = fa[f];
                    let denom = dot(d, s);
                    let skew = if denom.abs() > 1e-300 {
                        let t = dot(sub(fc[f], cc[own[f]]), s) / denom;
                        let x = [cc[own[f]][0] + t * d[0], cc[own[f]][1] + t * d[1], cc[own[f]][2] + t * d[2]];
                        norm(sub(fc[f], x)) / norm(d).max(1e-300)
                    } else {
                        0.0
                    };
                    rows.push((skew, f));
                }
                for lim in [1.0, 10.0, 100.0, 1e3, 1e4] {
                    println!("faces with skewness above {lim}: {}", rows.iter().filter(|r| r.0 > lim).count());
                }
                rows.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
                for &(skew, f) in rows.iter().take(15) {
                    let (o, n) = (own[f], nb[f]);
                    println!(
                        "skew {skew:.1} face {f} ({} points, area {:e}) at {:?}: owner {o} thin {:.4} vol {:e} faces {}; nbr {n} thin {:.4} vol {:e} faces {}; |d| {:e}",
                        g.face(f).len(), norm(fa[f]), fc[f], thin(o), vol[o], g.cell_faces(o).len(), thin(n), vol[n], g.cell_faces(n).len(), norm(sub(cc[n], cc[o]))
                    );
                }
            }
            // where the bad cells are: prisms (a point added by the layers), or core cells that
            // the layers pushed (a point moved), or cells the layers never touched
            let np0 = m.n_points();
            let (mut prism, mut pushed, mut untouched) = (0, 0, 0);
            let (own, nb) = (g.owner(), g.neighbour());
            let (fa, cc) = (g.face_areas(), g.cell_centres());
            let cos70 = 70f64.to_radians().cos();
            let mut bad = vec![false; g.n_cells()];
            for f in 0..g.n_internal_faces() {
                let d = fluidcraft_mesh::geom::sub(cc[nb[f]], cc[own[f]]);
                let (dd, ss) = (fluidcraft_mesh::geom::dot(d, d), fluidcraft_mesh::geom::dot(fa[f], fa[f]));
                if fluidcraft_mesh::geom::dot(d, fa[f]) < cos70 * (dd * ss).sqrt() {
                    bad[own[f]] = true;
                    bad[nb[f]] = true;
                }
            }
            for (c, &is_bad) in bad.iter().enumerate() {
                if !is_bad {
                    continue;
                }
                let pts = g.cell_points(c);
                if pts.iter().any(|&p| p >= np0) {
                    prism += 1;
                } else if pts.iter().any(|&p| g.points()[p] != m.points()[p]) {
                    pushed += 1;
                } else {
                    untouched += 1;
                }
            }
            println!("cells above 70°: {prism} with layer points, {pushed} pushed, {untouched} untouched");
            // FC_PROBE_OUT=dir keeps the layered mesh, to cut slices through it
            if let Ok(dir) = std::env::var("FC_PROBE_OUT") {
                foam::write(Path::new(&dir), &g).expect("write mesh");
            }
        }
        Err(e) => println!("NO LAYERS: {e}"),
    }
    eprintln!("layers took {:.1}s", t.elapsed().as_secs_f64());
}
