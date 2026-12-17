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
use crate::search::{Aabb, Bvh};
use crate::{MeshError, PatchKind, PolyMesh};
use crate::V3;
use std::collections::{HashMap, HashSet};

/// What is wrong with the cells next to the stacks: the pairs of wall points between which prisms
/// stand on a face above the limit, the wall faces under the faces across a stack, and the core
/// cells (centre, size) the layers pushed out of shape.
type Offenders = (HashSet<(usize, usize)>, HashSet<usize>, Vec<(V3, f64)>);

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
    /// Largest non-orthogonality, degrees, a cell next to a stack may have. Where a stack would
    /// make a face above it (a wall face too skewed for prisms to stand on) the layers are
    /// retracted from the wall faces there and thinned out over a few faces around them, a few
    /// faces instead of the whole stack. 89 only retracts where a cell would be folded.
    pub max_non_orthogonality: f64,
}

/// The share of its height a stack keeps at its very end: a stack thinned to nothing would
/// leave tetrahedra of collapsed prisms (skewness in the hundreds), and at a tenth of it the wall
/// points shared with the bare face are lifted off the surface by 10 % of the stack at most.
const TAPER_FLOOR: f64 = 0.12;

/// A stack's end is thinned out only where the stack is at least this share of the size of the
/// wall faces under it.
const TAPER_MIN_RATIO: f64 = 0.02;

/// The thinnest a stack gets, as a share of its planned height: below it the layer on the wall
/// would have to thin too (see [`stack_offsets`]).
const MIN_SHARE: f64 = 0.06;

/// Largest factor between the heights of neighbouring stacks: a thin layer whose thickness
/// changes across it has its centre moved sideways (see [`stack_offsets`]), and an abrupt change
/// makes wedge-shaped prisms whose centres sit far off their faces' normals.
const SMOOTHING_RATIO: f64 = 1.4;

/// With at most this many percent of the wall faces left bare the first way of thinning the
/// stacks is kept without trying the other.
const HARDLY_ANY_BARE_PERCENT: usize = 3;

/// How a stack that must be thinned loses its height (see [`stack_offsets`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Profile {
    /// Every layer thinned in the same proportion: the stack keeps its shape, and the layers
    /// of neighbouring stacks sit on the same levels.
    Alike,
    /// The layer on the wall keeps its thickness and each layer above it is thinned more than
    /// the one below, so the thin stacks are not too thin at the wall.
    Graded,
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
    let dbg = std::env::var("FC_DBG_LEAN").is_ok();
    let wall_faces: Vec<usize> = mesh.patches().iter().filter(|p| spec.patches.contains(&p.name)).flat_map(|p| p.faces()).collect();
    let n_wall = wall_faces.len();
    // the wall face a face of a layered mesh stands on, by the points it had before the layers
    let by_points: HashMap<Vec<usize>, usize> = wall_faces
        .iter()
        .map(|&f| {
            let mut key = mesh.face(f).to_vec();
            key.sort_unstable();
            (key, f)
        })
        .collect();
    // the wall faces by position, to find those near a core cell the layers pushed out of shape
    let wall_bvh = Bvh::new(wall_faces.iter().map(|&f| Aabb::of_points(mesh.face(f).iter().map(|&p| &mesh.points()[p]))).collect());
    let base_face = |pts: &[usize], origin: &[usize]| -> Option<usize> {
        let mut key: Vec<usize> = pts.iter().map(|&p| origin[p]).collect();
        key.sort_unstable();
        by_points.get(&key).copied()
    };
    // Wall edges shared by more than two wall faces (snapping can pinch two wall cells against
    // each other where the refinement level changes): their prism sides would be shared by
    // three stacks. Those faces go without layers from the start.
    let pinched: HashSet<usize> = {
        let mut count: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for &f in &wall_faces {
            let pts = mesh.face(f);
            for i in 0..pts.len() {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                count.entry((a.min(b), a.max(b))).or_default().push(f);
            }
        }
        count.values().filter(|fs| fs.len() > 2).flat_map(|fs| fs.iter().copied()).collect()
    };
    if dbg {
        eprintln!("layers: {} wall faces at pinched edges", pinched.len());
    }
    // the faces of the mesh above the limit before the layers, by their points: they are not the
    // layers' doing, and only a face made worse than it was counts
    let base_bad: HashMap<Vec<usize>, f64> = if spec.max_non_orthogonality < 89.0 {
        let (fa, cc, own, nb) = (mesh.face_areas(), mesh.cell_centres(), mesh.owner(), mesh.neighbour());
        let cos_lim = spec.max_non_orthogonality.to_radians().cos();
        (0..mesh.n_internal_faces())
            .filter_map(|f| {
                let d = sub(cc[nb[f]], cc[own[f]]);
                let c = dot(d, fa[f]) / (norm(d) * norm(fa[f])).max(1e-300);
                (c < cos_lim).then(|| {
                    let mut key = mesh.face(f).to_vec();
                    key.sort_unstable();
                    (key, c)
                })
            })
            .collect()
    } else {
        HashMap::new()
    };
    // faces above this make the layers there retract
    let strict = spec.max_non_orthogonality < 89.0;
    // One run of the retraction with one way of thinning the stacks, in the part `base..base + part`
    // of the stage: grow the stacks on the faces not yet retracted, find the wall faces whose prisms
    // are no good, take their layers off, and grow again until nothing is left to retract.
    let retract = |profile: Profile, base: f64, part: f64| -> Result<(PolyMesh, LayerReport), MeshError> {
        let mut fraction = spec.max_fraction;
        // the last valid mesh before a retraction of leaning prisms: kept when retracting more
        // would need a thinner stack (thin prisms over warped faces lean the most)
        let mut good: Option<(PolyMesh, LayerReport)> = None;
        for k in 0..4 {
            // each thinner try takes half the share of the stage the one before took
            let (from, span) = (base + part * (1.0 - 0.5f64.powi(k)), part * 0.5f64.powi(k + 1));
            // Wall faces left without layers. Each try grows the stacks on the rest, finds the wall
            // faces whose prisms fold, lean past the limit or make an invalid cell beside them, and
            // takes the layers off those faces too; thinning the stacks is for when that never ends.
            let mut skip = pinched.clone();
            for it in 0..40 {
                progress.check()?;
                progress.at(Stage::Layers, from + span * 0.7 * (1.0 - 0.85f64.powi(it)));
                let (m, mut r, origin) = layer(mesh, spec, fraction, &skip, profile, progress)?;
                progress.check()?;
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
                let (strict_pairs, strict_faces, core_bad): Offenders = if strict {
                    let np0 = mesh.n_points();
                    let (fa, fc, cc, vol, own, nb) = (m.face_areas(), m.face_centres(), m.cell_centres(), m.cell_volumes(), m.owner(), m.neighbour());
                    // prisms (cells with a point the layers added), and the cells whose points moved:
                    // the core pushed back over the stacks takes the skew of any wall point's move
                    let moved: Vec<bool> = (0..m.n_points()).map(|p| p >= np0 || m.points()[p] != mesh.points()[p]).collect();
                    let mut prism = vec![false; m.n_cells()];
                    let mut touched = vec![false; m.n_cells()];
                    for c in 0..m.n_cells() {
                        let pts = m.cell_points(c);
                        prism[c] = pts.iter().any(|&p| p >= np0 && origin[p] != p);
                        touched[c] = pts.iter().any(|&p| moved[p]);
                    }
                    let cos70 = spec.max_non_orthogonality.to_radians().cos();
                    let mut pairs = HashSet::new();
                    let mut faces = HashSet::new();
                    let mut core = Vec::new();
                    let mut add_pairs = |pts: Vec<usize>| {
                        let mut o: Vec<usize> = pts.iter().map(|&p| origin[p]).collect();
                        o.sort_unstable();
                        o.dedup();
                        // a face across a stack (between two layers, or the top of the stack) stands on
                        // one wall face, and that one loses its layers; a side face between two stacks
                        // is the edge between their wall faces, and both lose theirs
                        if o.len() >= 3 {
                            if let Some(&f) = by_points.get(&o) {
                                faces.insert(f);
                                return;
                            }
                        }
                        for i in 0..o.len() {
                            for j in i + 1..o.len() {
                                pairs.insert((o[i], o[j]));
                            }
                        }
                    };
                    for f in 0..m.n_internal_faces() {
                        if !(touched[own[f]] || touched[nb[f]]) {
                            continue;
                        }
                        let d = sub(cc[nb[f]], cc[own[f]]);
                        let c = dot(d, fa[f]) / (norm(d) * norm(fa[f])).max(1e-300);
                        if c < cos70 {
                            if prism[own[f]] || prism[nb[f]] {
                                add_pairs(m.face(f).to_vec());
                            } else {
                                // a face that was above the limit already counts only if worse
                                let mut key = m.face(f).to_vec();
                                key.sort_unstable();
                                if base_bad.get(&key).is_some_and(|&c0| c >= c0 - 0.005) {
                                    continue;
                                }
                                core.push((fc[f], norm(fa[f]).sqrt()));
                            }
                        }
                    }
                    for c in 0..m.n_cells() {
                        if vol[c] <= 0.0 && touched[c] {
                            if prism[c] {
                                add_pairs(m.cell_points(c));
                            } else {
                                core.push((cc[c], vol[c].abs().cbrt()));
                            }
                        }
                    }
                    (pairs, faces, core)
                } else {
                    (HashSet::new(), HashSet::new(), Vec::new())
                };
                if dbg && strict {
                    // which faces are above the limit: between two prisms, a prism and the core
                    let np0 = mesh.n_points();
                    let (fa, cc, own, nb) = (m.face_areas(), m.cell_centres(), m.owner(), m.neighbour());
                    let prism = |c: usize| m.cell_points(c).iter().any(|&p| p >= np0 && origin[p] != p);
                    let cos70 = spec.max_non_orthogonality.to_radians().cos();
                    let (mut pp, mut pc, mut big) = (0, 0, 0);
                    let mut worst = 0.0f64;
                    for f in 0..m.n_internal_faces() {
                        let (a, b) = (prism(own[f]), prism(nb[f]));
                        if !(a || b) {
                            continue;
                        }
                        let d = sub(cc[nb[f]], cc[own[f]]);
                        let c = dot(d, fa[f]) / (norm(d) * norm(fa[f])).max(1e-300);
                        if c < cos70 {
                            if a && b {
                                pp += 1;
                            } else {
                                pc += 1;
                            }
                            if c < 0.0 {
                                big += 1;
                            }
                            worst = worst.max(c.clamp(-1.0, 1.0).acos().to_degrees());
                        }
                    }
                    eprintln!("layers: faces above the limit: {pp} between prisms, {pc} between a prism and the core, {big} beyond 90°, worst {worst:.1}°");
                }
                let cells_ok = q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 89.0 && strict_pairs.is_empty() && strict_faces.is_empty() && core_bad.is_empty();
                // the points of the invalid cells (inverted, or a face at 89° or more), to retract the
                // layers at them as at folded faces
                let bad_points: HashSet<usize> = if q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 89.0 {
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
                if dbg {
                    eprintln!(
                        "layers try {k}.{it}: cells_ok {cells_ok} (quality ok {}, negative volumes {}, max {:.1}°, {} pairs, {} core cells) folded {} leaning {} skip {} (of {n_wall} wall faces)",
                        q.ok(),
                        q.n_negative_volumes,
                        q.max_non_orthogonality,
                        strict_pairs.len(),
                        core_bad.len(),
                        folded.len(),
                        leaning.len(),
                        skip.len()
                    );
                }
                if cells_ok && folded.is_empty() {
                    if !leaning.is_empty() {
                        // the original wall face under each leaning one: the same points, back on the wall
                        let mut more = skip.clone();
                        more.extend(leaning.iter().filter_map(|&f| base_face(m.face(f), &origin)));
                        if more.len() > skip.len() && (more.len() as f64) <= lean_cap() * n_wall as f64 {
                            r.unlayered_faces = skip.len();
                            good = Some((m, r));
                            skip = more;
                            continue;
                        }
                    }
                    r.unlayered_faces = skip.len();
                    if let Ok(path) = std::env::var("FC_DBG_BARE") {
                        // where the wall faces without layers are (FC_DBG_BARE=path writes path_<profile>.csv)
                        let (fc, fa) = (mesh.face_centres(), mesh.face_areas());
                        let mut csv = String::from("x,y,z,size\n");
                        for &f in &skip {
                            csv += &format!("{},{},{},{}\n", fc[f][0], fc[f][1], fc[f][2], norm(fa[f]).sqrt());
                        }
                        let _ = std::fs::write(format!("{path}_{profile:?}.csv"), csv);
                    }
                    return Ok((m, r));
                }
                if let Some(g) = good.take() {
                    return Ok(g);
                }
                // the wall faces to take the layers off: the face under each folded one, the faces
                // between the pairs of wall points of the faces above the limit, and the faces at
                // the points of invalid cells
                let mut more: HashSet<usize> = strict_faces.clone();
                let mut loose: HashSet<usize> = HashSet::new();
                for &f in &folded {
                    match base_face(m.face(f), &origin) {
                        // a bare face that folds: its neighbours' stacks lean over it
                        Some(b) if skip.contains(&b) => loose.extend(mesh.face(b).iter().copied()),
                        Some(b) => {
                            more.insert(b);
                        }
                        // a boundary that is not a wall (a symmetry plane the wall meets)
                        None => loose.extend(m.face(f).iter().map(|&p| origin[p])),
                    }
                }
                if dbg && folded.len() <= 12 {
                    for &f in &folded {
                        let (fa, fc, cc, own, vol) = (m.face_areas(), m.face_centres(), m.cell_centres(), m.owner(), m.cell_volumes());
                        let a = norm(fa[f]);
                        let patch = m.patches().iter().find(|p| p.faces().contains(&f)).map(|p| p.name.clone()).unwrap_or_default();
                        eprintln!(
                            "layers: folded face {f} on {patch} at {:.4?}: size {:.4}, height {:.3e}, centre {:.3e} behind, base face {:?}",
                            fc[f],
                            a.sqrt(),
                            vol[own[f]] / a,
                            dot(sub(fc[f], cc[own[f]]), fa[f]) / a,
                            base_face(m.face(f), &origin)
                        );
                    }
                }
                // the wall faces near each core cell that the push left above the limit
                for &(c, size) in &core_bad {
                    let q = Aabb { lo: [c[0] - 3.0 * size, c[1] - 3.0 * size, c[2] - 3.0 * size], hi: [c[0] + 3.0 * size, c[1] + 3.0 * size, c[2] + 3.0 * size] };
                    wall_bvh.query_box(&q, |i| {
                        more.insert(wall_faces[i]);
                    });
                }
                let mut pair_faces = 0;
                let mut bad_faces = 0;
                for &f in &wall_faces {
                    let pts = mesh.face(f);
                    let hit = !strict_pairs.is_empty()
                        && (0..pts.len()).any(|i| (i + 1..pts.len()).any(|j| strict_pairs.contains(&(pts[i].min(pts[j]), pts[i].max(pts[j])))));
                    if hit && more.insert(f) {
                        pair_faces += 1;
                    }
                    if pts.iter().any(|p| bad_points.contains(p) || loose.contains(p)) && more.insert(f) {
                        bad_faces += 1;
                    }
                }
                // after a few tries the retraction has settled into a creep of a few faces a try:
                // the faces around each take their layers off too
                if it >= 3 && !more.is_empty() {
                    let pts: HashSet<usize> = more.iter().flat_map(|&f| mesh.face(f).iter().copied()).collect();
                    for &f in &wall_faces {
                        if mesh.face(f).iter().any(|p| pts.contains(p)) {
                            more.insert(f);
                        }
                    }
                }
                let before = skip.len();
                skip.extend(more);
                if dbg {
                    eprintln!("layers: {} more wall faces retracted ({pair_faces} above {}°, {bad_faces} at invalid cells, {} folded)", skip.len() - before, spec.max_non_orthogonality, folded.len());
                }
                if skip.len() == before || skip.len() * 2 > n_wall {
                    break;
                }
            }
            fraction *= 0.5;
        }
        Err(MeshError::Topology("prism layers: no thickness gave valid cells".into()))
    };
    // The two profiles leave different faces bare (see [`Profile`]): keep the one with fewer, and
    // do not try the second when the first leaves hardly any.
    let mut best: Option<(PolyMesh, LayerReport)> = None;
    let mut failed = None;
    for (i, profile) in [Profile::Alike, Profile::Graded].into_iter().enumerate() {
        match retract(profile, 0.5 * i as f64, 0.5) {
            Ok((m, r)) => {
                if dbg {
                    eprintln!("layers: {profile:?} profile: {} of {n_wall} wall faces left bare", r.unlayered_faces);
                }
                // no stack thinned: the other profile would grow the same stacks
                let hardly_any = r.unlayered_faces * 100 <= HARDLY_ANY_BARE_PERCENT * n_wall || r.thinned_points == 0;
                if best.as_ref().is_none_or(|(_, b)| r.unlayered_faces < b.unlayered_faces) {
                    best = Some((m, r));
                }
                if hardly_any {
                    break;
                }
            }
            Err(MeshError::Cancelled) => return Err(MeshError::Cancelled),
            Err(e) => failed = Some(e),
        }
    }
    match best {
        Some(b) => Ok(b),
        None => Err(failed.unwrap_or_else(|| MeshError::Topology("prism layers: no thickness gave valid cells".into()))),
    }
}

/// Distances from the wall of the points of a stack thinned to `share` of its planned height.
///
/// A thin cell whose thickness changes across it has its centre moved sideways by about a
/// twelfth of the change times its size, and that must stay below the thickness of the cell.
/// With [`Profile::Alike`] every layer is scaled by the share, so the layers of neighbouring
/// stacks stay level with each other but the layer on a warped wall face can get so thin that
/// its centre ends up behind the face. With [`Profile::Graded`] every layer above the first is
/// scaled by σ raised to a power that grows from 0 on the first layer to 1 on the last, σ chosen
/// for the height: the layer on the wall keeps its planned thickness, and the thinning between
/// neighbouring stacks (which ends at a stack's end, where the next face has none) grows
/// smoothly with the height. Keeping the first layer with a changed growth ratio instead shifts
/// the centres of each layer from the one below it by far more than the thin layers are thick.
fn stack_offsets(t: &[f64], share: f64, profile: Profile) -> Vec<f64> {
    let n = t.len() - 1;
    if share >= 1.0 - 1e-12 || n < 2 || profile == Profile::Alike {
        return t.iter().map(|v| v * share).collect();
    }
    let w: Vec<f64> = (0..n).map(|k| (k as f64 / (n - 1) as f64).powi(2)).collect();
    let height = share * t[n];
    let sum = |sigma: f64| -> f64 { (0..n).map(|k| (t[k + 1] - t[k]) * sigma.powf(w[k])).sum() };
    // the first layer stays, the others cannot be thinner than a thousandth of themselves
    let (mut lo, mut hi) = (1e-3f64, 1.0f64);
    if height <= sum(lo) {
        return t.iter().map(|v| v * share).collect();
    }
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if sum(mid) < height {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let sigma = 0.5 * (lo + hi);
    let mut out = vec![0.0; n + 1];
    for k in 0..n {
        out[k + 1] = out[k] + (t[k + 1] - t[k]) * sigma.powf(w[k]);
    }
    let fix = height / out[n];
    out.iter_mut().for_each(|v| *v *= fix);
    out
}

fn layer(
    mesh: &PolyMesh,
    spec: &LayerSpec,
    max_fraction: f64,
    skip: &HashSet<usize>,
    profile: Profile,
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
    // the mean size of the wall faces around each point, to tell where a stack's end matters
    let mut size_sum = vec![0.0; np];
    let mut size_n = vec![0.0f64; np];
    for &(f, _) in &wall_faces {
        // twice the wall-normal distance from the face to its cell's centre
        let a = norm(fa[f]);
        for &p in mesh.face(f) {
            size_sum[p] += a.sqrt();
            size_n[p] += 1.0;
        }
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
    // each point's share of the planned stack, then smoothed along the wall (below)
    // with the core pushed back over `push` cells, the first cell gives up only 1/(push+1) of
    // the stack, so the room it leaves grows by that factor
    let push = push_cells();
    let room = (push + 1) as f64;
    let mut share: Vec<f64> = (0..np).map(|p| if is_wall[p] { (room * max_fraction * height[p] / total).min(1.0) } else { 1.0 }).collect();
    // Where the stacks end (at wall faces left without layers, at another wall) the wall points
    // shared with the bare face keep only a small share of the height: a stack that stops abruptly
    // lifts those points off the surface (a wedge of missing fluid) and leaves a prism side
    // facing the bare wall. The smoothing below then thins the stacks out over the faces before.
    // A stack much thinner than its faces leaves no wedge worth the name, and thinning it would
    // only skew its prisms (see [`stack_offsets`]), so it ends as it is.
    let end = |p: usize, share: &mut [f64]| {
        let size = size_sum[p] / size_n[p].max(1.0);
        if share[p] * total > TAPER_MIN_RATIO * size {
            share[p] = share[p].min(TAPER_FLOOR);
        }
    };
    for &pi in &walls {
        for f in mesh.patches()[pi].faces().filter(|f| skip.contains(f)) {
            for &p in mesh.face(f) {
                end(p, &mut share);
            }
        }
    }
    for (pi, pt) in mesh.patches().iter().enumerate() {
        if !walls.contains(&pi) && pt.kind == PatchKind::Wall {
            for f in pt.faces() {
                for &p in mesh.face(f) {
                    if is_wall[p] {
                        end(p, &mut share);
                    }
                }
            }
        }
    }
    // neighbouring stacks differ by at most SMOOTHING_RATIO in height
    for _ in 0..200 {
        let mut changed = false;
        for &(f, _) in &wall_faces {
            let pts = mesh.face(f);
            for i in 0..pts.len() {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                for (x, y) in [(a, b), (b, a)] {
                    if share[x] > SMOOTHING_RATIO * share[y] {
                        share[x] = SMOOTHING_RATIO * share[y];
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    // a stack is never thinner than this share of its planned height: below it the layer on the
    // wall would have to thin too (see [`stack_offsets`])
    for p in 0..np {
        if is_wall[p] {
            share[p] = share[p].max(MIN_SHARE);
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
        let offs = stack_offsets(&t, share, profile);
        let last = offs[n] - offs[n - 1];
        report.min_last_to_cell = report
            .min_last_to_cell
            .min(last / (height[p] - share * total / room).max(1e-300));
        let x = points[p];
        for tk in &offs[..n] {
            lay[p].push(points.len());
            origin.push(p);
            points.push(add(x, scale(nrm, *tk)));
        }
        points[p] = add(x, scale(nrm, offs[n]));
    }
    if push > 0 {
        push_core(mesh, &mut points, np, &is_wall, &walls, push);
    }
    let at = |p: usize, k: usize| if k == n { p } else { lay[p][k] };
    // the old cells keep their faces; the wall faces become the tops of their stacks
    let cells: Vec<Vec<Vec<usize>>> = (0..mesh.n_cells())
        .map(|c| mesh.cell_faces(c).iter().map(|&f| mesh.face(f).to_vec()).collect())
        .collect();
    let mut bottom_patch: HashMap<Vec<usize>, usize> = HashMap::new();
    // each stack goes right after the wall cell it grows into, its top layer first, so the
    // cells that couple most strongly are numbered together (the linear solvers' block
    // preconditioners factorise runs of consecutive cells)
    let mut stacks: Vec<Vec<Vec<Vec<usize>>>> = vec![Vec::new(); mesh.n_cells()];
    for &(f, pi) in &wall_faces {
        let pts = mesh.face(f);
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
