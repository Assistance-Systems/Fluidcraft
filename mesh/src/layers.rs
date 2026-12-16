//! Prism layers: thin cells stacked on a wall, for the steep velocity profile near it.
//!
//! Every face of the chosen wall patches is extruded into the fluid along the wall's point
//! normals: the wall points move out by the stack's thickness (shrinking the first fluid cells)
//! and `layers` cells fill the gap, the first `first` thick and each next one `ratio` times
//! thicker. Where the stack would take more than `max_fraction` of the wall cell it sits in, it
//! is thinned there (all layers in proportion), so the shrunk cell keeps its shape. If the
//! result has an invalid cell the whole stack is thinned again (up to three times); a mesh is
//! never handed back with an invalid cell.

use crate::build::{build, PatchSpec};
use crate::geom::{add, dot, norm, scale, sub};
use crate::progress::{Progress, Stage};
use crate::{MeshError, PatchKind, PolyMesh};
use crate::V3;
use std::collections::{HashMap, HashSet};

/// Which walls get layers and how thick.
#[derive(Clone, Debug, PartialEq)]
pub struct LayerSpec {
    pub patches: Vec<String>,
    pub layers: usize,
    /// Thickness of the layer on the wall, m.
    pub first: f64,
    /// Each layer this many times the one below it.
    pub ratio: f64,
    /// Largest share of a wall cell the stack may take (0.5 by default).
    pub max_fraction: f64,
    /// Largest lean of a wall prism, degrees: the angle between its wall face's normal and the
    /// line from the prism's centre to that face (0 = upright). Where the stack leans more (the
    /// extrusion direction averaged over a sharp corner or a twisted snapped face) the layers
    /// are retracted from those wall faces, as other meshers do: such prisms carry a large
    /// non-orthogonal wall term and can grow a runaway velocity in a free-surface run.
    /// 90 keeps every prism that is not folded (the automatic mesher's choice: at the edges of
    /// a box, leaning prisms are expected); [`DEFAULT_MAX_LEAN`] suits a snapped curved hull.
    pub max_lean_deg: f64,
    /// Cut every wall face that is not a triangle into triangles before growing the stack, so
    /// each prism stands on a flat base. A snapped quad is rarely flat: over a wall face with a
    /// sag of a millimetre a stack whose first layer is a micrometre thick folds over itself
    /// (the face centre ends up beyond the cell centre). Triangles are flat by construction,
    /// as in the prism layers grown from a surface mesh in other meshers. The core cell above
    /// keeps the two triangles as faces of its own.
    pub triangulate_walls: bool,
}

/// Largest share of the wall faces whose layers may be retracted for leaning.
fn lean_cap() -> f64 {
    std::env::var("FC_LEAN_CAP").ok().and_then(|v| v.parse().ok()).unwrap_or(0.25)
}

/// Cells over which the core mesh is pushed back from the wall to make room for the stack
/// (0: the stack takes its room from the wall cell alone). FC_LAYER_PUSH overrides it.
fn push_cells() -> usize {
    std::env::var("FC_LAYER_PUSH").ok().and_then(|v| v.parse().ok()).unwrap_or(3)
}

/// Push the core mesh back from the wall: each moved wall point (its new position in `points`
/// minus its old one) passes its displacement to the points `push` edges deep, falling off
/// linearly, so every cell along the way gives up a share of the stack's room instead of the
/// wall cell alone. Points on other boundaries slide along them; points of other walls stay.
fn push_core(mesh: &PolyMesh, points: &mut [V3], np: usize, is_wall: &[bool], walls: &[usize], push: usize) {
    let old = mesh.points();
    let mut disp: Vec<V3> = (0..np).map(|p| if is_wall[p] { sub(points[p], old[p]) } else { [0.0; 3] }).collect();
    // points that must not move (other walls), and the boundary planes the rest slide on
    let mut fixed = vec![false; np];
    let mut planes: HashMap<usize, Vec<V3>> = HashMap::new();
    let fa = mesh.face_areas();
    for (pi, p) in mesh.patches().iter().enumerate() {
        let wall = p.kind == PatchKind::Wall || walls.contains(&pi);
        for f in p.faces() {
            let a = norm(fa[f]);
            for &q in mesh.face(f) {
                if is_wall[q] {
                    continue;
                }
                if wall {
                    fixed[q] = true;
                } else if a > 0.0 {
                    planes.entry(q).or_default().push(scale(fa[f], 1.0 / a));
                }
            }
        }
    }
    // point neighbours along face edges, for the points near the wall only
    let mut ring = vec![usize::MAX; np];
    let mut front: Vec<usize> = (0..np).filter(|&p| is_wall[p]).collect();
    for &p in &front {
        ring[p] = 0;
    }
    let mut nbrs: HashMap<usize, Vec<usize>> = HashMap::new();
    let (pf_start, pf) = point_faces(mesh);
    let mut touched: HashSet<usize> = front.iter().copied().collect();
    for h in 1..=push {
        // the faces around the current front give its edges
        let fs: HashSet<usize> = front.iter().flat_map(|&p| pf[pf_start[p]..pf_start[p + 1]].iter().copied()).collect();
        for &f in &fs {
            let pts = mesh.face(f);
            for i in 0..pts.len() {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                nbrs.entry(a).or_default().push(b);
                nbrs.entry(b).or_default().push(a);
            }
        }
        let mut next = Vec::new();
        for &p in &front {
            for &q in nbrs.get(&p).map(|v| v.as_slice()).unwrap_or(&[]) {
                if ring[q] == usize::MAX && !fixed[q] {
                    ring[q] = h;
                    next.push(q);
                }
            }
        }
        // each new point: the mean displacement of its neighbours one ring nearer the wall,
        // scaled down so it reaches zero one ring past the last
        let f = (push + 1 - h) as f64 / (push + 2 - h) as f64;
        for &q in &next {
            let near: Vec<usize> = nbrs[&q].iter().copied().filter(|&r| ring[r] == h - 1).collect();
            let mut d = [0.0; 3];
            for &r in &near {
                d = add(d, disp[r]);
            }
            d = scale(d, f / near.len().max(1) as f64);
            if let Some(ns) = planes.get(&q) {
                for u in ns {
                    d = sub(d, scale(*u, dot(d, *u)));
                }
            }
            disp[q] = d;
        }
        touched.extend(next.iter().copied());
        front = next;
    }
    for &q in &touched {
        if !is_wall[q] {
            points[q] = add(old[q], disp[q]);
        }
    }
}

/// The faces around each point, as offsets into one list (point p's are `list[start[p]..start[p + 1]]`).
fn point_faces(mesh: &PolyMesh) -> (Vec<usize>, Vec<usize>) {
    let np = mesh.n_points();
    let mut start = vec![0usize; np + 1];
    for f in 0..mesh.n_faces() {
        for &p in mesh.face(f) {
            start[p + 1] += 1;
        }
    }
    for p in 0..np {
        start[p + 1] += start[p];
    }
    let mut at = start.clone();
    let mut list = vec![0usize; start[np]];
    for f in 0..mesh.n_faces() {
        for &p in mesh.face(f) {
            list[at[p]] = f;
            at[p] += 1;
        }
    }
    (start, list)
}

/// Default for [`LayerSpec::max_lean_deg`].
pub const DEFAULT_MAX_LEAN: f64 = 55.0;

/// What layering did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LayerReport {
    pub layers: usize,
    pub prism_cells: usize,
    /// The stack's planned thickness, m.
    pub thickness: f64,
    /// Wall points where the stack was thinned to fit its wall cell.
    pub thinned_points: usize,
    /// Smallest share of the planned thickness used anywhere.
    pub min_share: f64,
    /// Thickness of the last layer over the height of the cell above it, the smallest anywhere
    /// (near 1 is a smooth hand-over; small values mean a jump in size).
    pub min_last_to_cell: f64,
    /// Wall faces left without layers because their prisms folded or leaned too far.
    pub unlayered_faces: usize,
}

/// Add prism layers. Returns the new mesh, or the mesh unchanged when there is nothing to do.
pub fn add_layers(mesh: &PolyMesh, spec: &LayerSpec) -> Result<(PolyMesh, LayerReport), MeshError> {
    add_layers_with(mesh, spec, &Progress::NONE)
}

/// [`add_layers`], reporting the prism layer stage to `progress` and stopping when it is
/// cancelled.
pub fn add_layers_with(mesh: &PolyMesh, spec: &LayerSpec, progress: &Progress) -> Result<(PolyMesh, LayerReport), MeshError> {
    let mut fraction = spec.max_fraction;
    let n_wall: usize = mesh.patches().iter().filter(|p| spec.patches.contains(&p.name)).map(|p| p.len).sum();
    // wall faces left without layers because their prisms folded
    let mut skip: HashSet<usize> = HashSet::new();
    // Wall edges shared by more than two wall faces (snapping can pinch two wall cells against
    // each other where the refinement level changes): their prism sides would be shared by
    // three stacks. Those faces go without layers from the start.
    {
        let mut count: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for p in mesh.patches().iter().filter(|p| spec.patches.contains(&p.name)) {
            for f in p.faces() {
                let pts = mesh.face(f);
                for i in 0..pts.len() {
                    let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                    count.entry((a.min(b), a.max(b))).or_default().push(f);
                }
            }
        }
        for fs in count.values().filter(|fs| fs.len() > 2) {
            skip.extend(fs.iter().copied());
        }
        if std::env::var("FC_DBG_LEAN").is_ok() {
            eprintln!("layers: {} wall faces at pinched edges", skip.len());
        }
    }
    // the last valid mesh before a retraction of leaning prisms: kept when retracting more
    // would need a thinner stack (thin prisms over warped faces lean the most)
    let mut good: Option<(PolyMesh, LayerReport)> = None;
    let skip_blocked = false;
    // triangular bases matter only where a wall face is not flat: flat walls keep their quads
    // and the checks they always had
    let strict = spec.triangulate_walls
        && mesh.patches().iter().filter(|p| spec.patches.contains(&p.name)).any(|p| p.faces().any(|f| mesh.face(f).len() > 3 && !is_flat(mesh, f, spec.first)));
    let mut k = 0;
    while k < 4 {
        // each thinner try takes half the share of the stage the one before took
        let (from, span) = (1.0 - 0.5f64.powi(k), 0.5f64.powi(k + 1));
        progress.check()?;
        progress.at(Stage::Layers, from);
        let (m, mut r, origin) = layer(mesh, spec, fraction, &skip, progress)?;
        progress.check()?;
        progress.at(Stage::Layers, from + 0.7 * span);
        // valid for the solver: positive volumes, closed cells, and every internal face crossed
        // forwards by the line between its cell centres (the top prism and the shrunk cell above
        // it inherit the snapped wall face's tilt, which the quality summary reports). Thin
        // layers over a warped wall face may have concave face-centre tetrahedra; the volumes
        // and fluxes stay well defined, as they do in other finite-volume codes.
        let q = crate::quality::check(&m);
        // the quality check measures internal faces; a boundary face whose cell centre lies on
        // its outer side (a folded prism at a thinned stack) is just as fatal
        let folded: Vec<usize> = {
            let (fa, fc, cc, own) = (m.face_areas(), m.face_centres(), m.cell_centres(), m.owner());
            (m.n_internal_faces()..m.n_faces()).filter(|&f| dot(sub(fc[f], cc[own[f]]), fa[f]) <= 0.0).collect()
        };
        // With triangular bases every cell the stacks touch must stay under 70° and have a
        // volume: the pairs of wall points (as in the mesh before the stacks) of the faces that
        // do not. Layers are retracted from the wall faces between such pairs, a few faces
        // instead of the whole stack.
        let strict_pairs: HashSet<(usize, usize)> = if strict {
            let np0 = mesh.n_points();
            let (fa, cc, vol, own, nb) = (m.face_areas(), m.cell_centres(), m.cell_volumes(), m.owner(), m.neighbour());
            let prism = |c: usize| m.cell_points(c).iter().any(|&p| p >= np0 && origin[p] != p);
            let limit: f64 = std::env::var("FC_LAYER_NONORTHO").ok().and_then(|v| v.parse().ok()).unwrap_or(70.0);
            let cos70 = limit.to_radians().cos();
            let mut pairs = HashSet::new();
            let mut add_pairs = |pts: Vec<usize>| {
                let mut o: Vec<usize> = pts.iter().map(|&p| origin[p]).collect();
                o.sort_unstable();
                o.dedup();
                for i in 0..o.len() {
                    for j in i + 1..o.len() {
                        pairs.insert((o[i], o[j]));
                    }
                }
            };
            for f in 0..m.n_internal_faces() {
                if !(prism(own[f]) || prism(nb[f])) {
                    continue;
                }
                let d = sub(cc[nb[f]], cc[own[f]]);
                if dot(d, fa[f]) < cos70 * norm(d) * norm(fa[f]) {
                    add_pairs(m.face(f).to_vec());
                }
            }
            for c in 0..m.n_cells() {
                if vol[c] <= 0.0 && prism(c) {
                    add_pairs(m.cell_points(c));
                }
            }
            pairs
        } else {
            HashSet::new()
        };
        let cells_ok = q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 89.0 && strict_pairs.is_empty();
        // the points of the invalid cells (inverted, or a face at 89° or more), to retract the
        // layers at them as at folded faces
        let bad_points: HashSet<usize> = if cells_ok {
            HashSet::new()
        } else {
            let (fa, cc, vol, own, nb) = (m.face_areas(), m.cell_centres(), m.cell_volumes(), m.owner(), m.neighbour());
            let cos89 = 89f64.to_radians().cos();
            let mut bad: Vec<usize> = (0..m.n_cells()).filter(|&c| vol[c] <= 0.0).collect();
            for f in 0..m.n_internal_faces() {
                let d = sub(cc[nb[f]], cc[own[f]]);
                if dot(d, fa[f]) <= cos89 * norm(d) * norm(fa[f]) {
                    bad.push(own[f]);
                    bad.push(nb[f]);
                }
            }
            bad.iter().flat_map(|&c| m.cell_faces(c).iter().flat_map(|&f| m.face(f).iter().map(|&p| origin[p]))).collect()
        };
        // prisms that lean more than the limit, retracted like folded ones while few
        let leaning: Vec<usize> = if cells_ok && folded.is_empty() && spec.max_lean_deg < 90.0 {
            let (fa, fc, cc, own, nb) = (m.face_areas(), m.face_centres(), m.cell_centres(), m.owner(), m.neighbour());
            let ni = m.n_internal_faces();
            let cos_max = spec.max_lean_deg.to_radians().cos();
            let wall: HashSet<&str> = spec.patches.iter().map(|s| s.as_str()).collect();
            m.patches()
                .iter()
                .filter(|p| wall.contains(p.name.as_str()))
                .flat_map(|p| p.faces())
                .filter(|&f| {
                    let c = own[f];
                    let d = sub(fc[f], cc[c]);
                    if dot(d, fa[f]) / (norm(d) * norm(fa[f])).max(1e-300) < cos_max {
                        return true;
                    }
                    // a sheared stack: the bottom prism's faces to its neighbours (the layer
                    // above) at the same limit
                    m.cell_faces(c).iter().any(|&g| {
                        if g >= ni {
                            return false;
                        }
                        let d = sub(cc[nb[g]], cc[own[g]]);
                        dot(d, fa[g]) / (norm(d) * norm(fa[g])).max(1e-300) < cos_max
                    })
                })
                .collect()
        } else {
            Vec::new()
        };
        if std::env::var("FC_DBG_LEAN").is_ok() {
            eprintln!("layers try k={k}: cells_ok {cells_ok} folded {} leaning {} skip {}", folded.len(), leaning.len(), skip.len());
        }
        if !strict_pairs.is_empty() && !skip_blocked {
            let before = skip.len();
            for p in mesh.patches().iter().filter(|p| spec.patches.contains(&p.name)) {
                for f in p.faces() {
                    let pts = mesh.face(f);
                    let hit = (0..pts.len()).any(|i| (i + 1..pts.len()).any(|j| strict_pairs.contains(&(pts[i].min(pts[j]), pts[i].max(pts[j])))));
                    if hit {
                        skip.insert(f);
                    }
                }
            }
            if std::env::var("FC_DBG_LEAN").is_ok() {
                eprintln!("layers: {} wall faces retracted at cells above 70° (n={} fraction {fraction:.3})", skip.len() - before, spec.layers);
            }
            if skip.len() > before && skip.len() * 4 <= n_wall {
                continue;
            }
            // too many to retract: thinner stacks next
        }
        if !(cells_ok && folded.is_empty()) {
            if let Some(g) = good.take() {
                return Ok(g);
            }
        }
        // invalid cells at a few places: retract the layers there and try again at the same
        // thickness, like folded faces
        if !cells_ok && !bad_points.is_empty() {
            let before = skip.len();
            let fpts: HashSet<usize> = folded.iter().flat_map(|&f| m.face(f).iter().map(|&p| origin[p])).collect();
            for p in mesh.patches().iter().filter(|p| spec.patches.contains(&p.name)) {
                for f in p.faces() {
                    if mesh.face(f).iter().any(|q| bad_points.contains(q) || fpts.contains(q)) {
                        skip.insert(f);
                    }
                }
            }
            if std::env::var("FC_DBG_LEAN").is_ok() {
                eprintln!("layers: {} wall faces retracted at invalid cells", skip.len() - before);
            }
            if skip.len() > before && skip.len() * 20 <= n_wall {
                continue;
            }
        }
        if cells_ok && folded.is_empty() && !leaning.is_empty() {
            // the original wall face under each leaning one: the same points, back on the wall
            let key = |pts: &mut Vec<usize>| {
                pts.sort_unstable();
                pts.clone()
            };
            let lean: Vec<Vec<usize>> = leaning.iter().map(|&f| key(&mut m.face(f).iter().map(|&p| origin[p]).collect())).collect();
            let exact: HashSet<&Vec<usize>> = lean.iter().collect();
            let mut more = skip.clone();
            for p in mesh.patches().iter().filter(|p| spec.patches.contains(&p.name)) {
                for f in p.faces() {
                    if exact.contains(&key(&mut mesh.face(f).to_vec())) {
                        more.insert(f);
                    } else if spec.triangulate_walls && lean.iter().any(|t| t.iter().all(|q| mesh.face(f).contains(q))) {
                        // a triangle cut from this face leans
                        more.insert(f);
                    }
                }
            }
            if more.len() > skip.len() && (more.len() as f64) <= lean_cap() * n_wall as f64 {
                r.unlayered_faces = skip.len();
                good = Some((m, r));
                skip = more;
                continue;
            }
        }
        if cells_ok && folded.is_empty() {
            r.unlayered_faces = skip.len();
            return Ok((m, r));
        }
        // A few folded wall faces (a wall meeting a symmetry plane edge-on, a sharp corner):
        // leave the wall faces at their points without layers, as other meshers do, and try
        // again at the same thickness. Thinning would not help there: the thinner the prism
        // over a warped face, the sooner its centre falls behind the face.
        if cells_ok && !folded.is_empty() {
            let pts: HashSet<usize> = folded.iter().flat_map(|&f| m.face(f).iter().map(|&p| origin[p])).collect();
            let before = skip.len();
            for p in mesh.patches().iter().filter(|p| spec.patches.contains(&p.name)) {
                for f in p.faces() {
                    if mesh.face(f).iter().any(|q| pts.contains(q)) {
                        skip.insert(f);
                    }
                }
            }
            if skip.len() > before && skip.len() * 20 <= n_wall {
                continue;
            }
        }
        fraction *= 0.5;
        k += 1;
    }
    Err(MeshError::Topology(
        "prism layers: no thickness gave valid cells".into(),
    ))
}

/// Is wall face `f` flat enough for a stack whose first layer is `first` thick: no corner
/// further than a tenth of it from the face's plane?
fn is_flat(mesh: &PolyMesh, f: usize, first: f64) -> bool {
    let pts = mesh.face(f);
    let c = scale(pts.iter().fold([0.0; 3], |a, &p| add(a, mesh.points()[p])), 1.0 / pts.len() as f64);
    let fa = mesh.face_areas()[f];
    let n = scale(fa, 1.0 / norm(fa).max(1e-300));
    pts.iter().map(|&p| dot(sub(mesh.points()[p], c), n).abs()).fold(0.0, f64::max) <= 0.1 * first
}

/// Cut the wall face with corner points `pts` into triangles (corner indices into the face),
/// as flat as it can be: a quad along its shorter diagonal, a longer polygon as a fan from the
/// corner whose triangles lean least from the face's mean normal.
fn triangulate(points: &[V3], pts: &[usize]) -> Vec<[usize; 3]> {
    let k = pts.len();
    if k <= 3 {
        return vec![[pts[0], pts[1], pts[2.min(k - 1)]]];
    }
    if k == 4 {
        // the diagonal that keeps the two triangles' centres on a line square to it (the least
        // non-orthogonal pair), and then the two flattest against each other
        let c3 = |a: usize, b: usize, c: usize| scale(add(add(points[a], points[b]), points[c]), 1.0 / 3.0);
        let tn = |a: usize, b: usize, c: usize| {
            let n = crate::geom::cross(sub(points[b], points[a]), sub(points[c], points[a]));
            scale(n, 1.0 / norm(n).max(1e-300))
        };
        let split = |a: usize, b: usize, c: usize, d: usize| {
            // diagonal a-c; triangles (a,b,c) and (a,c,d)
            let (n1, n2) = (tn(pts[a], pts[b], pts[c]), tn(pts[a], pts[c], pts[d]));
            let nm = add(n1, n2);
            let diag = sub(points[pts[c]], points[pts[a]]);
            let across = crate::geom::cross(diag, nm);
            let g = sub(c3(pts[a], pts[c], pts[d]), c3(pts[a], pts[b], pts[c]));
            let orth = dot(g, across).abs() / (norm(g) * norm(across)).max(1e-300);
            (orth, dot(n1, n2))
        };
        let (o1, f1) = split(0, 1, 2, 3);
        let (o2, f2) = split(1, 2, 3, 0);
        let first = o1 > o2 + 0.02 || ((o1 - o2).abs() <= 0.02 && f1 >= f2);
        return if first {
            vec![[pts[0], pts[1], pts[2]], [pts[0], pts[2], pts[3]]]
        } else {
            vec![[pts[1], pts[2], pts[3]], [pts[1], pts[3], pts[0]]]
        };
    }
    let tri_n = |a: usize, b: usize, c: usize| {
        let (pa, pb, pc) = (points[a], points[b], points[c]);
        crate::geom::cross(sub(pb, pa), sub(pc, pa))
    };
    let mut mean = [0.0; 3];
    for i in 1..k - 1 {
        mean = add(mean, tri_n(pts[0], pts[i], pts[i + 1]));
    }
    let mean = scale(mean, 1.0 / norm(mean).max(1e-300));
    let mut best = (f64::NEG_INFINITY, 0);
    for s in 0..k {
        let mut worst = f64::INFINITY;
        for i in 1..k - 1 {
            let n = tri_n(pts[s], pts[(s + i) % k], pts[(s + i + 1) % k]);
            worst = worst.min(dot(n, mean) / norm(n).max(1e-300));
        }
        if worst > best.0 {
            best = (worst, s);
        }
    }
    let s = best.1;
    (1..k - 1).map(|i| [pts[s], pts[(s + i) % k], pts[(s + i + 1) % k]]).collect()
}

fn layer(
    mesh: &PolyMesh,
    spec: &LayerSpec,
    max_fraction: f64,
    skip: &HashSet<usize>,
    progress: &Progress,
) -> Result<(PolyMesh, LayerReport, Vec<usize>), MeshError> {
    let n = spec.layers;
    let walls: Vec<usize> = mesh
        .patches()
        .iter()
        .enumerate()
        .filter(|(_, p)| spec.patches.contains(&p.name))
        .map(|(i, _)| i)
        .collect();
    let wall_faces: Vec<(usize, usize)> = walls
        .iter()
        .flat_map(|&i| mesh.patches()[i].faces().map(move |f| (f, i)))
        .filter(|(f, _)| !skip.contains(f))
        .collect();
    if n == 0 || wall_faces.is_empty() {
        return Ok((mesh.clone(), LayerReport::default(), (0..mesh.n_points()).collect()));
    }
    let np = mesh.n_points();
    let (fa, fc, cc, own) = (
        mesh.face_areas(),
        mesh.face_centres(),
        mesh.cell_centres(),
        mesh.owner(),
    );
    // point normals into the fluid (face areas point out of the fluid cell) and wall cell heights
    let mut normal = vec![[0.0; 3]; np];
    let mut height = vec![f64::INFINITY; np];
    let mut is_wall = vec![false; np];
    for &(f, _) in &wall_faces {
        // twice the wall-normal distance from the face to its cell's centre
        let a = norm(fa[f]);
        let h = 2.0 * (dot(sub(cc[own[f]], fc[f]), fa[f]) / a.max(1e-300)).abs();
        for &p in mesh.face(f) {
            normal[p] = add(normal[p], scale(fa[f], -1.0));
            height[p] = height[p].min(h);
            is_wall[p] = true;
        }
    }
    // a wall point that also lies on another boundary (a symmetry plane the hull crosses, the
    // side of a domain) must stay on it: its normal loses the part across that boundary
    let wall_set: std::collections::HashSet<usize> = walls.iter().copied().collect();
    for (pi, p) in mesh.patches().iter().enumerate() {
        // other walls (an unlayered part of the same body) are where the stack ends, not a
        // plane to stay on
        if wall_set.contains(&pi) || p.kind == PatchKind::Wall {
            continue;
        }
        for f in p.faces() {
            let a = norm(fa[f]);
            if a <= 0.0 {
                continue;
            }
            let u = scale(fa[f], 1.0 / a);
            for &q in mesh.face(f) {
                if is_wall[q] {
                    normal[q] = sub(normal[q], scale(u, dot(normal[q], u)));
                }
            }
        }
    }
    let mut t = vec![0.0; n + 1];
    for k in 0..n {
        t[k + 1] = t[k] + spec.first * spec.ratio.powi(k as i32);
    }
    let total = t[n];
    let mut report = LayerReport {
        layers: n,
        thickness: total,
        min_share: 1.0,
        min_last_to_cell: f64::INFINITY,
        ..Default::default()
    };
    // each point's share of the planned stack, then smoothed along the wall so neighbours
    // differ by at most 30 %: an abrupt change makes wedge-shaped prisms whose centres sit far
    // off their faces' normals
    // with the core pushed back over `push` cells, the first cell gives up only 1/(push+1) of
    // the stack, so the room it leaves grows by that factor
    let push = push_cells();
    let room = (push + 1) as f64;
    let mut share: Vec<f64> = (0..np).map(|p| if is_wall[p] { (room * max_fraction * height[p] / total).min(1.0) } else { 1.0 }).collect();
    for _ in 0..50 {
        let mut changed = false;
        for &(f, _) in &wall_faces {
            let pts = mesh.face(f);
            for i in 0..pts.len() {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                for (x, y) in [(a, b), (b, a)] {
                    if share[x] > 1.3 * share[y] {
                        share[x] = 1.3 * share[y];
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    // new points: layer k = 0..n-1 of wall point p; the old point becomes the top of the stack
    let mut points = mesh.points().to_vec();
    let mut lay: Vec<Vec<usize>> = vec![Vec::new(); np];
    let mut origin: Vec<usize> = (0..np).collect();
    for p in 0..np {
        if !is_wall[p] {
            continue;
        }
        let l = norm(normal[p]);
        if l <= 0.0 {
            return Err(MeshError::Topology("prism layers: a wall point has no normal".into()));
        }
        let nrm = scale(normal[p], 1.0 / l);
        let share = share[p];
        if share < 1.0 {
            report.thinned_points += 1;
        }
        report.min_share = report.min_share.min(share);
        let last = share * (t[n] - t[n - 1]);
        report.min_last_to_cell = report
            .min_last_to_cell
            .min(last / (height[p] - share * total / room).max(1e-300));
        let x = points[p];
        for tk in &t[..n] {
            lay[p].push(points.len());
            origin.push(p);
            points.push(add(x, scale(nrm, share * tk)));
        }
        points[p] = add(x, scale(nrm, share * total));
    }
    if push > 0 {
        push_core(mesh, &mut points, np, &is_wall, &walls, push);
    }
    let at = |p: usize, k: usize| if k == n { p } else { lay[p][k] };
    // the old cells keep their faces; the wall faces become the tops of their stacks
    // wall faces cut into triangles: the pieces of each (the face of the core cell above is
    // replaced by them too)
    let mut pieces: HashMap<usize, Vec<Vec<usize>>> = HashMap::new();
    if spec.triangulate_walls {
        for &(f, _) in &wall_faces {
            let flat = is_flat(mesh, f, spec.first);
            if mesh.face(f).len() > 3 && !flat {
                pieces.insert(f, triangulate(mesh.points(), mesh.face(f)).iter().map(|t| t.to_vec()).collect());
            }
        }
    }
    let cells: Vec<Vec<Vec<usize>>> = (0..mesh.n_cells())
        .map(|c| {
            mesh.cell_faces(c)
                .iter()
                .flat_map(|&f| match pieces.get(&f) {
                    Some(ts) => ts.clone(),
                    None => vec![mesh.face(f).to_vec()],
                })
                .collect()
        })
        .collect();
    let mut bottom_patch: HashMap<Vec<usize>, usize> = HashMap::new();
    // each stack goes right after the wall cell it grows into, its top layer first, so the
    // cells that couple most strongly are numbered together (the linear solvers' block
    // preconditioners factorise runs of consecutive cells)
    let mut stacks: Vec<Vec<Vec<Vec<usize>>>> = vec![Vec::new(); mesh.n_cells()];
    for &(f, pi) in &wall_faces {
        let whole = vec![mesh.face(f).to_vec()];
        for pts in pieces.get(&f).unwrap_or(&whole) {
        let stack = &mut stacks[own[f]];
        for k in (0..n).rev() {
            let mut faces = vec![
                pts.iter().map(|&p| at(p, k)).collect::<Vec<_>>(),
                pts.iter().map(|&p| at(p, k + 1)).collect(),
            ];
            for i in 0..pts.len() {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                faces.push(vec![at(a, k), at(b, k), at(b, k + 1), at(a, k + 1)]);
            }
            if k == 0 {
                let mut key = faces[0].clone();
                key.sort_unstable();
                bottom_patch.insert(key, pi);
            }
            stack.push(faces);
            report.prism_cells += 1;
        }
        }
    }
    let cells: Vec<Vec<Vec<usize>>> = cells
        .into_iter()
        .zip(stacks)
        .flat_map(|(cell, stack)| std::iter::once(cell).chain(stack))
        .collect();
    // boundary faces keep their patch; prism sides at a wall's edge take the patch of the old
    // boundary face along that edge (the front and back of a 2D mesh)
    let mut old_patch: HashMap<Vec<usize>, usize> = HashMap::new();
    let mut edge_patch: HashMap<(usize, usize), usize> = HashMap::new();
    for (pi, p) in mesh.patches().iter().enumerate() {
        for f in p.faces() {
            let pts = mesh.face(f);
            let mut key = pts.to_vec();
            key.sort_unstable();
            old_patch.insert(key, pi);
            // a wall face left without layers is where its neighbours' stacks end, like another wall
            if !walls.contains(&pi) || skip.contains(&f) {
                for i in 0..pts.len() {
                    let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                    edge_patch.insert((a.min(b), a.max(b)), pi);
                }
            }
        }
    }
    progress.check()?;
    let specs: Vec<PatchSpec> = mesh
        .patches()
        .iter()
        .map(|p| PatchSpec::new(p.name.clone(), p.kind))
        .collect();
    let fallback = mesh
        .patches()
        .iter()
        .position(|p| p.kind == PatchKind::Patch)
        .unwrap_or(0);
    let m = build(points, &cells, &specs, |f, _| {
        let mut key = f.to_vec();
        key.sort_unstable();
        if let Some(&pi) = bottom_patch.get(&key).or_else(|| old_patch.get(&key)) {
            return pi;
        }
        let o: Vec<usize> = f.iter().map(|&p| origin[p]).collect();
        for i in 0..o.len() {
            let (a, b) = (o[i], o[(i + 1) % o.len()]);
            if a != b {
                if let Some(&pi) = edge_patch.get(&(a.min(b), a.max(b))) {
                    return pi;
                }
            }
        }
        fallback
    })?;
    Ok((m, report, origin))
}
