//! Prism layers: thin cells stacked on a wall, for the steep velocity profile near it.
//!
//! Every face of the chosen wall patches is extruded into the fluid along the growth directions of
//! its points (the area-weighted normal, turned toward the middle of the cone of the normals
//! around a sharp edge): the wall points move out by the stack's thickness (shrinking the first
//! fluid cells) and `layers` cells fill the gap, the first `first` thick and each next one `ratio`
//! times thicker. Where the stack would take more than `max_fraction` of the wall cell it sits in,
//! it is thinned there (all layers in proportion), so the shrunk cell keeps its shape.
//!
//! Where the prisms of a stack would fold, or leave a cell beside them above
//! [`LayerSpec::max_non_orthogonality`], the stacks at those wall faces are thinned (down to a
//! 128th of their height) and everything is grown again. Only a wall face whose stacks are
//! already that thin and still make trouble goes without layers, and its neighbours' stacks end
//! at it. That leaves the faces at knife-sharp wedges, where the size of the wall faces jumps
//! across the edge and no prism of any thickness stands, and faces the surface left too skewed.
//! A mesh is never handed back with an invalid cell. Stacks that ended far lower than the cell over
//! them can be left out of the finished mesh ([`crushed`]).

pub mod crushed;

use crate::build::{build, PatchSpec};
use crate::geom::{add, dot, norm, scale, sub};
use crate::progress::{Progress, Stage};
use crate::search::{Aabb, Bvh};
use crate::{MeshError, PatchKind, PolyMesh};
use crate::V3;
use std::collections::{HashMap, HashSet};

/// What is wrong with the cells next to the stacks: the pairs of wall points between which prisms
/// stand on a face above the limit, the wall faces under the faces across a stack, and the core
/// cells (centre, size) the layers pushed out of shape. The first two have the worst angle there,
/// degrees (infinite for a cell without a volume).
type Offenders = (HashMap<(usize, usize), f64>, HashMap<usize, f64>, Vec<(V3, f64)>);

/// Note `angle` at `key`, unless a larger one is there.
fn largest<K: Eq + std::hash::Hash>(of: &mut HashMap<K, f64>, key: K, angle: f64) {
    let there = of.entry(key).or_insert(angle);
    *there = there.max(angle);
}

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
    /// make a face above it the stacks at the wall faces there are thinned, face by face, and a
    /// wall face that still makes one with its stacks at their thinnest (a wall face too skewed
    /// for prisms to stand on) goes without layers. 89 only thins where a cell would be folded.
    pub max_non_orthogonality: f64,
}

impl LayerSpec {
    /// `layers` prisms on `patches`, the first `first` thick and each `ratio` times the one below
    /// it, with the automated mesher's other settings: a stack may take half a wall cell, no prism
    /// is retracted for leaning, and no cell next to a stack passes 70° (the wall faces where that
    /// cannot be kept go bare). A caller that sets every field by hand stops compiling when one
    /// is added; this one does not.
    pub fn new(patches: Vec<String>, layers: usize, first: f64, ratio: f64) -> Self {
        LayerSpec { patches, layers, first, ratio, max_fraction: 0.5, max_lean_deg: 90.0, max_non_orthogonality: 70.0 }
    }
}

/// The share of its height a stack keeps at its very end: a stack thinned to nothing would
/// leave tetrahedra of collapsed prisms (skewness in the hundreds), and at a tenth of it the wall
/// points shared with the bare face are lifted off the surface by 10 % of the stack at most.
const TAPER_FLOOR: f64 = 0.12;

/// A stack's end is thinned out only where the stack is at least this share of the size of the
/// wall faces under it.
const TAPER_MIN_RATIO: f64 = 0.02;

/// The thinnest the smoothing of neighbouring stacks makes a stack, as a share of the height its
/// point may have: below it the layer on the wall would have to thin too (see [`stack_offsets`]).
const MIN_SHARE: f64 = 0.06;

/// Largest factor between the heights of neighbouring stacks: a thin layer whose thickness
/// changes across it has its centre moved sideways (see [`stack_offsets`]), and an abrupt change
/// makes wedge-shaped prisms whose centres sit far off their faces' normals.
const SMOOTHING_RATIO: f64 = 1.4;

/// A wall point's growth direction starts to turn from the area-weighted one when the faces'
/// normals around it spread wider than this angle from it, degrees.
const SPREAD_FROM: f64 = 25.0;

/// ... and has turned all the way to the middle of the cone of the normals at this spread.
const SPREAD_FULL: f64 = 50.0;

/// Each try thins the stacks at the faces that make trouble to this share of what they had.
const THIN_STEP: f64 = 0.3;

/// The thinnest a stack gets by those tries, as a share of what it would have been.
const LIMIT_FLOOR: f64 = 1.0 / 128.0;

/// With at most this many percent of the wall faces left bare the first way of thinning the
/// stacks is kept without trying the other.
const HARDLY_ANY_BARE_PERCENT: usize = 3;

/// Thinning a stack helps where the worst angle beside it gets better by at least this much, degrees. Most of what makes a
/// stack lean is in proportion to its height, so what is left after the first step comes from the wall under it.
const THINNING_HELPS: f64 = 0.5;

/// After so many tries the search for stacks within the limit takes the best mesh it has seen whose worst angle beside them
/// is at most this, degrees. Where thinning the stacks helps, or leaving a few faces of the wall bare, it is done in ten
/// tries. Else the trouble moves along an edge from face to face, one in each try.
const SETTLE_FOR: [(usize, f64); 3] = [(12, 75.0), (18, 80.0), (24, 85.0)];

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

/// A push of the core under this share of the length of the edge it moves along is dropped.
const PUSH_DUST: f64 = 3e-3;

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
            let mut near: Vec<usize> = nbrs[&q].iter().copied().filter(|&r| ring[r] == h - 1).collect();
            // fs is a HashSet. Fix the order of both floating-point sums
            // without changing the multiplicity (and weight) of each edge.
            near.sort_unstable();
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
            // A push of a sliver of the cell's size gives the stack no room worth having, but a
            // face the snapping left right at the angle limit crosses it for any push at all, and
            // no thinning can then cure it: the tail of a stack thinned to the floor is dropped,
            // so that such a stack leaves the core alone.
            let h = near.iter().map(|&r| norm(sub(old[q], old[r]))).sum::<f64>() / near.len().max(1) as f64;
            if norm(d) < PUSH_DUST * h {
                d = [0.0; 3];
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

/// Split the points where two parts of the wall touch with no face between them: two cells whose
/// wall faces meet along an edge (the corners of two snapped wall cells pressed against each
/// other), or at a point. Each group of cells around such a point that share faces gets a copy of
/// it, so the stacks of each group grow in their own direction and every wall edge belongs to two
/// wall faces at most. The copies sit where the point does and the groups stay as unconnected as
/// they were. `None` when there is nothing to split.
fn unpinch(mesh: &PolyMesh, walls: &[String]) -> Result<Option<PolyMesh>, MeshError> {
    let wall_faces: Vec<usize> = mesh.patches().iter().filter(|p| walls.contains(&p.name)).flat_map(|p| p.faces()).collect();
    let mut count: HashMap<(usize, usize), usize> = HashMap::new();
    for &f in &wall_faces {
        let pts = mesh.face(f);
        for i in 0..pts.len() {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            *count.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let mut candidates: Vec<usize> = count.iter().filter(|(_, &n)| n > 2).flat_map(|(&(a, b), _)| [a, b]).collect();
    candidates.sort_unstable();
    candidates.dedup();
    split_points(mesh, candidates)
}

/// Give the two sides of a wall points of their own wherever they touch, along an edge or at a point, for a wall
/// that is still to be snapped. Round a part thinner than the cells the steps of its two sides do, and a point
/// that both have can go to one side of the part only. `None` when they touch nowhere.
pub fn part_sides(mesh: &PolyMesh, walls: &[String]) -> Result<Option<PolyMesh>, MeshError> {
    let mut faces: HashMap<usize, usize> = HashMap::new();
    for &p in mesh.patches().iter().filter(|p| walls.contains(&p.name)).flat_map(|p| p.faces()).flat_map(|f| mesh.face(f)) {
        *faces.entry(p).or_default() += 1;
    }
    // each side has two faces or more there
    let mut candidates: Vec<usize> = faces.into_iter().filter(|(_, n)| *n > 3).map(|(p, _)| p).collect();
    candidates.sort_unstable();
    split_points(mesh, candidates)
}

/// Give each group of cells round one of the points `candidates` that share faces there a copy of it (see
/// [`unpinch`]). `None` when none of them has more than one group.
fn split_points(mesh: &PolyMesh, candidates: Vec<usize>) -> Result<Option<PolyMesh>, MeshError> {
    if candidates.is_empty() {
        return Ok(None);
    }
    let (start, list) = point_faces(mesh);
    let (own, nb, ni) = (mesh.owner(), mesh.neighbour(), mesh.n_internal_faces());
    let mut points = mesh.points().to_vec();
    // the copy of a point that a cell uses, where it is not the point itself
    let mut copy: HashMap<(usize, usize), usize> = HashMap::new();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            group[i] = group[group[i]];
            i = group[i];
        }
        i
    }
    for p in candidates {
        let faces = &list[start[p]..start[p + 1]];
        let mut cells: Vec<usize> = faces.iter().flat_map(|&f| if f < ni { vec![own[f], nb[f]] } else { vec![own[f]] }).collect();
        cells.sort_unstable();
        cells.dedup();
        // the cells around the point, joined by the faces that hold it
        let mut group: Vec<usize> = (0..cells.len()).collect();
        for &f in faces.iter().filter(|&&f| f < ni) {
            if let (Ok(a), Ok(b)) = (cells.binary_search(&own[f]), cells.binary_search(&nb[f])) {
                let (ra, rb) = (root(&mut group, a), root(&mut group, b));
                group[ra.max(rb)] = ra.min(rb);
            }
        }
        let roots: Vec<usize> = (0..cells.len()).map(|i| root(&mut group, i)).collect();
        let mut distinct = roots.clone();
        distinct.sort_unstable();
        distinct.dedup();
        // the first group keeps the point, each other one gets a copy
        for &r in distinct.iter().skip(1) {
            let id = points.len();
            points.push(mesh.points()[p]);
            for (i, &c) in cells.iter().enumerate() {
                if roots[i] == r {
                    copy.insert((c, p), id);
                }
            }
        }
    }
    if copy.is_empty() {
        return Ok(None);
    }
    let touched: HashSet<usize> = copy.keys().map(|&(c, _)| c).collect();
    let cells: Vec<Vec<Vec<usize>>> = (0..mesh.n_cells())
        .map(|c| {
            let swap = touched.contains(&c);
            mesh.cell_faces(c)
                .iter()
                .map(|&f| mesh.face(f).iter().map(|&q| if swap { copy.get(&(c, q)).copied().unwrap_or(q) } else { q }).collect())
                .collect()
        })
        .collect();
    // the boundary faces keep their patch, found by their points
    let mut patch_of: HashMap<Vec<usize>, usize> = HashMap::new();
    for (pi, pt) in mesh.patches().iter().enumerate() {
        for f in pt.faces() {
            let mut key: Vec<usize> = mesh.face(f).iter().map(|&q| copy.get(&(own[f], q)).copied().unwrap_or(q)).collect();
            key.sort_unstable();
            patch_of.insert(key, pi);
        }
    }
    let specs: Vec<PatchSpec> = mesh.patches().iter().map(|p| PatchSpec::new(p.name.clone(), p.kind)).collect();
    let missed = std::cell::Cell::new(0usize);
    let m = build(points, &cells, &specs, |f, _| {
        let mut key = f.to_vec();
        key.sort_unstable();
        patch_of.get(&key).copied().unwrap_or_else(|| {
            missed.set(missed.get() + 1);
            0
        })
    })?;
    if missed.get() > 0 {
        return Err(MeshError::Topology("prism layers: a boundary face lost its patch when the pinched points were split".into()));
    }
    Ok(Some(m))
}

/// Default for [`LayerSpec::max_lean_deg`].
pub const DEFAULT_MAX_LEAN: f64 = 55.0;

/// Normal spacing at the caps of complete, finished prism columns.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Handoff {
    pub columns: usize,
    pub below_target: usize,
    pub min_ratio: f64,
    pub worst_wall: usize,
    /// Projected distance between the two faces of the last prism, m.
    pub last_height: f64,
    /// Twice the normal distance from its outer cap to the next cell centre, m.
    pub core_height: f64,
}

/// What layering did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LayerReport {
    pub layers: usize,
    pub prism_cells: usize,
    /// The stack's planned thickness, m.
    pub thickness: f64,
    /// Wall points where the stack is thinner than planned (thinned to fit a thin wall cell, or
    /// where the prisms of the full stack would not stand).
    pub thinned_points: usize,
    /// Smallest share of the planned thickness used anywhere.
    pub min_share: f64,
    /// Layered wall faces whose stacks are on average under half the planned thickness.
    pub thin_faces: usize,
    /// Builder estimate. For trimmed cells this precedes the core displacement.
    pub min_last_to_cell: f64,
    /// Measured on the final mesh when all requested columns can be traced.
    pub handoff: Option<Handoff>,
    /// Wall faces left without layers because their prisms would fold, lean too far or leave a
    /// cell above the limit beside them even in the thinnest stack.
    pub unlayered_faces: usize,
    /// How many of those had a stack that was left out of the finished mesh because it was too low for the cell over it
    /// ([`crushed::leave_out_lowest`]).
    pub left_out: usize,
    /// Worst angle beside the stacks, degrees, where the search found none within the limit and
    /// kept the best it had seen.
    pub past_limit: Option<f64>,
}

/// Add prism layers. Returns the new mesh, or the mesh unchanged when there is nothing to do.
pub fn add_layers(mesh: &PolyMesh, spec: &LayerSpec) -> Result<(PolyMesh, LayerReport), MeshError> {
    add_layers_with(mesh, spec, &Progress::NONE)
}

/// [`add_layers`], reporting the prism layer stage to `progress` and stopping when it is
/// cancelled.
pub fn add_layers_with(mesh: &PolyMesh, spec: &LayerSpec, progress: &Progress) -> Result<(PolyMesh, LayerReport), MeshError> {
    let mut tries = usize::MAX;
    add_layers_within(mesh, spec, progress, &mut tries)
}

/// [`add_layers_with`], growing the stacks at most `tries` times. The number is counted down, so
/// one can hold for several searches.
pub fn add_layers_within(mesh: &PolyMesh, spec: &LayerSpec, progress: &Progress, tries: &mut usize) -> Result<(PolyMesh, LayerReport), MeshError> {
    add_layers_impl(mesh, spec, progress, Growth::Standard, tries)
}

/// Start with the ordinary layer search, then try to recover the requested
/// first spacing along compressed columns. The wall, outermost prism layer
/// and core remain fixed. This preserves the wall coverage and the measured
/// hand-over to the core in [`LayerReport`]. The spacing is a geometric
/// target. Actual y+ still depends on the flow and wall shear.
pub fn add_layers_preserving_first(
    mesh: &PolyMesh,
    spec: &LayerSpec,
    progress: &Progress,
) -> Result<(PolyMesh, LayerReport), MeshError> {
    let mut tries = usize::MAX;
    add_layers_impl(mesh, spec, progress, Growth::PreserveFirst, &mut tries)
}

/// Retry after excessive skewness in a complete stack. At a sharp edge
/// grow towards the intersection of offset planes. As with the other
/// builders, check coverage and the finished mesh before accepting it.
pub fn add_layers_at_features(
    mesh: &PolyMesh,
    spec: &LayerSpec,
    progress: &Progress,
) -> Result<(PolyMesh, LayerReport), MeshError> {
    let mut tries = usize::MAX;
    add_layers_impl(mesh, spec, progress, Growth::OffsetPlanes, &mut tries)
}

#[derive(Clone, Copy, PartialEq)]
enum Growth {
    Standard,
    PreserveFirst,
    OffsetPlanes,
}

/// What a try of the search grew its stacks with, to grow them once more.
struct Try {
    /// Cosine of the worst angle beside its stacks.
    cos: f64,
    fraction: f64,
    skip: HashSet<usize>,
    limit: Vec<f64>,
}

fn add_layers_impl(mesh: &PolyMesh, spec: &LayerSpec, progress: &Progress, growth: Growth, left: &mut usize) -> Result<(PolyMesh, LayerReport), MeshError> {
    let preserve_first = growth != Growth::Standard;
    let dbg = std::env::var("FC_DBG_LEAN").is_ok();
    let unpinched = unpinch(mesh, &spec.patches)?;
    if dbg {
        if let Some(u) = &unpinched {
            eprintln!("layers: split {} points where wall parts touch", u.n_points() - mesh.n_points());
        }
    }
    let mesh = unpinched.as_ref().unwrap_or(mesh);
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
    // the wall faces on each wall edge, and their areas
    let edge_faces: HashMap<(usize, usize), Vec<usize>> = {
        let mut edges: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for &f in &wall_faces {
            let pts = mesh.face(f);
            for i in 0..pts.len() {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                edges.entry((a.min(b), a.max(b))).or_default().push(f);
            }
        }
        edges
    };
    let base_area: Vec<f64> = mesh.face_areas().iter().map(|&a| norm(a)).collect();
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
    // faces above this thin the stacks there (and take them off a face in trouble at the thinnest)
    let strict = spec.max_non_orthogonality < 89.0;
    // One run with one way of thinning the stacks, in the part `base..base + part` of the stage:
    // grow the stacks on the wall faces that are not bare, find the wall faces whose prisms are no
    // good, thin the stacks there (and take the layers off a face whose stacks are as thin as they
    // get), and grow again until nothing is left to fix.
    let mut retract = |profile: Profile, base: f64, part: f64| -> Result<(PolyMesh, LayerReport), MeshError> {
        let mut fraction = spec.max_fraction;
        // the last valid mesh before a retraction of leaning prisms: kept when retracting more
        // would need a thinner stack (thin prisms over warped faces lean the most)
        let mut good: Option<(PolyMesh, LayerReport)> = None;
        // for each angle of [`SETTLE_FOR`] the first try within it with the fewest bare faces: the later have thinner stacks
        let mut nearly: [Option<Try>; SETTLE_FOR.len()] = Default::default();
        let mut tries = 0;
        for k in 0..4 {
            // each thinner try takes half the share of the stage the one before took
            let (from, span) = (base + part * (1.0 - 0.5f64.powi(k)), part * 0.5f64.powi(k + 1));
            // Wall faces left without layers. Each try grows the stacks on the rest, finds the wall
            // faces whose prisms fold, lean past the limit or make an invalid cell beside them, and
            // thins the stacks there; only a face still in trouble at the thinnest goes bare.
            let mut skip = pinched.clone();
            let mut why: HashMap<usize, u8> = pinched.iter().map(|&f| (f, 1u8)).collect();
            // how much of its share each wall point's stack keeps (thinned where it makes trouble)
            let mut limit = vec![1.0f64; mesh.n_points()];
            // the worst angle beside each face that was in trouble in the try before, where that was its trouble
            let mut leaned: HashMap<usize, f64> = HashMap::new();
            for it in 0..60 {
                progress.check()?;
                let settled = SETTLE_FOR.iter().zip(&nearly).find_map(|((after, _), best)| best.as_ref().filter(|_| tries >= *after || *left == 0));
                if let Some(best) = settled {
                    let (m, mut r, _) = layer(mesh, spec, best.fraction, &best.skip, &best.limit, profile, growth, progress)?;
                    r.unlayered_faces = best.skip.len();
                    r.past_limit = Some(best.cos.acos().to_degrees());
                    return Ok((m, r));
                }
                if *left == 0 {
                    return Err(MeshError::Topology("prism layers: no stack was good in the tries there were".into()));
                }
                (tries, *left) = (tries + 1, *left - 1);
                progress.at(Stage::Layers, from + span * 0.7 * (1.0 - 0.85f64.powi(it)));
                let (m, mut r, origin) = layer(mesh, spec, fraction, &skip, &limit, profile, growth, progress)?;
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
                // Every cell the stacks touch must stay under the limit and have a volume: the wall
                // faces under the faces that do not (the pairs of wall points, as in the mesh before the
                // stacks, for those between two stacks) are where the stacks are thinned.
                let mut worst = 1.0f64;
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
                    let mut pairs = HashMap::new();
                    let mut faces = HashMap::new();
                    let mut core = Vec::new();
                    let mut add_pairs = |pts: Vec<usize>, angle: f64| {
                        let mut o: Vec<usize> = pts.iter().map(|&p| origin[p]).collect();
                        o.sort_unstable();
                        o.dedup();
                        // a face across a stack (between two layers, or the top of the stack) stands on
                        // one wall face, and that one loses its layers; a side face between two stacks
                        // is the edge between their wall faces, and both lose theirs
                        if o.len() >= 3 {
                            if let Some(&f) = by_points.get(&o) {
                                largest(&mut faces, f, angle);
                                return;
                            }
                        }
                        for i in 0..o.len() {
                            for j in i + 1..o.len() {
                                largest(&mut pairs, (o[i], o[j]), angle);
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
                                add_pairs(m.face(f).to_vec(), c.clamp(-1.0, 1.0).acos().to_degrees());
                            } else {
                                // a face that was above the limit already counts only if worse
                                let mut key = m.face(f).to_vec();
                                key.sort_unstable();
                                if base_bad.get(&key).is_some_and(|&c0| c >= c0 - 0.005) {
                                    continue;
                                }
                                core.push((fc[f], norm(fa[f]).sqrt()));
                            }
                            worst = worst.min(c);
                        }
                    }
                    for c in 0..m.n_cells() {
                        if vol[c] <= 0.0 && touched[c] {
                            if prism[c] {
                                add_pairs(m.cell_points(c), f64::INFINITY);
                            } else {
                                core.push((cc[c], vol[c].abs().cbrt()));
                            }
                        }
                    }
                    (pairs, faces, core)
                } else {
                    (HashMap::new(), HashMap::new(), Vec::new())
                };
                if dbg && strict {
                    // which faces are above the limit: inside a stack, between two stacks, between
                    // the top of a stack and the core; by how far (70-80, 80-90, beyond 90 degrees)
                    let np0 = mesh.n_points();
                    let (fa, cc, own, nb) = (m.face_areas(), m.cell_centres(), m.owner(), m.neighbour());
                    let prism = |c: usize| m.cell_points(c).iter().any(|&p| p >= np0 && origin[p] != p);
                    let base = |c: usize| {
                        let mut o: Vec<usize> = m.cell_points(c).iter().map(|&p| origin[p]).collect();
                        o.sort_unstable();
                        o.dedup();
                        o
                    };
                    let cos70 = spec.max_non_orthogonality.to_radians().cos();
                    let mut kinds = [[0usize; 3]; 3];
                    let mut worst = 0.0f64;
                    for f in 0..m.n_internal_faces() {
                        let (a, b) = (prism(own[f]), prism(nb[f]));
                        if !(a || b) {
                            continue;
                        }
                        let d = sub(cc[nb[f]], cc[own[f]]);
                        let c = dot(d, fa[f]) / (norm(d) * norm(fa[f])).max(1e-300);
                        if c < cos70 {
                            let kind = if !(a && b) { 2 } else if base(own[f]) == base(nb[f]) { 0 } else { 1 };
                            let deg = c.clamp(-1.0, 1.0).acos().to_degrees();
                            kinds[kind][if deg < 80.0 { 0 } else if deg < 90.0 { 1 } else { 2 }] += 1;
                            worst = worst.max(deg);
                        }
                    }
                    eprintln!("layers: faces above the limit (70-80, 80-90, beyond 90°): inside stacks {:?}, between stacks {:?}, stack to core {:?}, worst {worst:.1}°", kinds[0], kinds[1], kinds[2]);
                }
                let cells_ok = q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 89.0 && strict_pairs.is_empty() && strict_faces.is_empty() && core_bad.is_empty();
                // the points of the invalid cells (inverted, or a face at 89° or more), to retract the
                // layers at them as at folded faces
                let bad_points: HashSet<usize> = if strict || (q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 89.0) {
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
                    if preserve_first && profile == Profile::Graded && !graded_growth_ok(&m, mesh.n_points(), &origin, spec) {
                        return Err(MeshError::Topology("graded prism layers exceed the local growth limits".into()));
                    }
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
                        let mut csv = String::from("x,y,z,size,why\n");
                        for &f in &skip {
                            csv += &format!("{},{},{},{},{}\n", fc[f][0], fc[f][1], fc[f][2], norm(fa[f]).sqrt(), why.get(&f).copied().unwrap_or(0));
                        }
                        let _ = std::fs::write(format!("{path}_{profile:?}.csv"), csv);
                    }
                    return Ok((m, r));
                }
                if let Some(g) = good.take() {
                    return Ok(g);
                }
                if strict && !preserve_first && q.ok() && q.n_negative_volumes == 0 && q.max_non_orthogonality < 89.0 && folded.is_empty() {
                    for ((_, deg), best) in SETTLE_FOR.iter().zip(&mut nearly) {
                        if worst >= deg.to_radians().cos() && best.as_ref().is_none_or(|b| skip.len() < b.skip.len()) {
                            *best = Some(Try { cos: worst, fraction, skip: skip.clone(), limit: limit.clone() });
                        }
                    }
                }
                // Where the trouble is: the wall faces whose stacks the offenders belong to. Most of
                // what goes wrong depends on how thick the stacks are (a core cell squeezed by them, a
                // layer that folds, a prism sheared by the stack next to it), so the stacks at those
                // faces are thinned and grown again. Only a face whose stacks are already as thin as
                // they get and still make trouble, or lean as they did before they were thinned, has a
                // shape layers cannot stand on, and goes bare.
                // `trouble` are the faces whose stacks are thinned, `culprits` those among them that go
                // bare when thinning does not help, with the angle the stacks lean by, where that is
                // what is wrong (else infinite)
                let mut trouble: HashMap<usize, u8> = HashMap::new();
                let mut culprits: HashMap<usize, f64> = HashMap::new();
                for (&f, &angle) in &strict_faces {
                    trouble.entry(f).or_insert(2);
                    largest(&mut culprits, f, angle);
                }
                let mut loose: HashSet<usize> = HashSet::new();
                for &f in &folded {
                    match base_face(m.face(f), &origin) {
                        // a bare face that folds: its neighbours' stacks lean over it
                        Some(b) if skip.contains(&b) => loose.extend(mesh.face(b).iter().copied()),
                        Some(b) => {
                            trouble.entry(b).or_insert(6);
                            largest(&mut culprits, b, f64::INFINITY);
                        }
                        // the end of a stack at a bare face or another boundary, folded: the wall face
                        // the stack stands on
                        None => {
                            let mut o: Vec<usize> = m.cell_points(m.owner()[f]).iter().map(|&p| origin[p]).collect();
                            o.sort_unstable();
                            o.dedup();
                            match by_points.get(&o) {
                                Some(&w) if !skip.contains(&w) => {
                                    trouble.entry(w).or_insert(6);
                                    largest(&mut culprits, w, f64::INFINITY);
                                }
                                _ => loose.extend(m.face(f).iter().map(|&p| origin[p])),
                            }
                        }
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
                        trouble.entry(wall_faces[i]).or_insert(5);
                        largest(&mut culprits, wall_faces[i], f64::INFINITY);
                    });
                }
                // a side face between two stacks above the limit: both stacks are thinned, and the
                // smaller of the two faces goes bare if that is not enough (its neighbour's stack then
                // ends there, and the side face is gone)
                for (&(a, b), &angle) in &strict_pairs {
                    let live: Vec<usize> = edge_faces.get(&(a.min(b), a.max(b))).map(|v| v.iter().copied().filter(|f| !skip.contains(f)).collect()).unwrap_or_default();
                    for &f in &live {
                        trouble.entry(f).or_insert(3);
                    }
                    if let Some(&small) = live.iter().min_by(|&&x, &&y| base_area[x].total_cmp(&base_area[y])) {
                        largest(&mut culprits, small, angle);
                    }
                }
                for &f in &wall_faces {
                    if mesh.face(f).iter().any(|p| bad_points.contains(p) || loose.contains(p)) {
                        trouble.entry(f).or_insert(4);
                        largest(&mut culprits, f, f64::INFINITY);
                    }
                }
                trouble.retain(|f, _| !skip.contains(f));
                // the faces whose stacks are all at their thinnest go bare; the stacks at the points
                // of the others are thinned
                let at_floor = |l: f64| l <= LIMIT_FLOOR * 1.000_001;
                culprits.retain(|f, _| trouble.contains_key(f));
                // those that lean as they did in the try before, with stacks more than three times as high
                let in_vain: HashSet<usize> = culprits
                    .iter()
                    .filter(|(f, angle)| growth == Growth::Standard && angle.is_finite() && leaned.get(f).is_some_and(|before| **angle > before - THINNING_HELPS))
                    .map(|(&f, _)| f)
                    .collect();
                let bare: Vec<usize> = culprits.keys().copied().filter(|f| in_vain.contains(f) || mesh.face(*f).iter().all(|&p| at_floor(limit[p]))).collect();
                let points: HashSet<usize> = trouble.keys().flat_map(|&f| mesh.face(f).iter().copied()).collect();
                let mut thinned = 0;
                for &p in &points {
                    if !at_floor(limit[p]) {
                        limit[p] = (limit[p] * THIN_STEP).max(LIMIT_FLOOR);
                        thinned += 1;
                    }
                }
                // The stacks beside those get their height back: thinning them was for nothing, and it makes trouble of its
                // own. A low stack leans towards the higher ones round it, one face after another along an edge, and where the
                // layers are squeezed flat the flow has next to no friction, for fourteen faces to each side of one at the floor.
                let ends: HashSet<usize> = in_vain.iter().flat_map(|&f| mesh.face(f).iter().copied()).collect();
                let beside: HashSet<usize> = wall_faces.iter().filter(|&&f| mesh.face(f).iter().any(|p| ends.contains(p))).flat_map(|&f| mesh.face(f).iter().copied()).collect();
                for &p in &beside {
                    limit[p] = 1.0;
                }
                let before = skip.len();
                for &f in &bare {
                    skip.insert(f);
                    why.entry(f).or_insert(trouble[&f]);
                }
                leaned = culprits.into_iter().filter(|(f, _)| !skip.contains(f) && !mesh.face(*f).iter().any(|p| beside.contains(p))).collect();
                if dbg {
                    eprintln!("layers: {} wall faces in trouble, {thinned} stack points thinned, {} faces bare ({} in all)", trouble.len(), bare.len(), skip.len());
                }
                if (thinned == 0 && skip.len() == before) || skip.len() * 2 > n_wall {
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
    let mut selected = Profile::Alike;
    let mut retry_jump = false;
    let mut failed = None;
    for (i, profile) in [Profile::Alike, Profile::Graded].into_iter().enumerate() {
        match retract(profile, 0.5 * i as f64, 0.5) {
            Ok((m, r)) => {
                if dbg {
                    eprintln!("layers: {profile:?} profile: {} of {n_wall} wall faces left bare", r.unlayered_faces);
                }
                // no stack thinned: the other profile would grow the same stacks
                let hardly_any = r.unlayered_faces * 100 <= HARDLY_ANY_BARE_PERCENT * n_wall || r.thinned_points == 0;
                // With adaptive quality, full coverage alone cannot end the
                // search if a compressed stack still leaves a volume jump.
                let jump = preserve_first && (r.thinned_points > 0 || retry_jump) && (0..m.n_internal_faces())
                    .any(|f| crate::quality::audit::jump(&m, m.cell_volumes(), f).is_some());
                let clears_jump = retry_jump && r.unlayered_faces == 0 && !jump
                    && safe_redistribution(&m, spec, m.cell_volumes());
                if best.as_ref().is_none_or(|(_, b)| r.unlayered_faces < b.unlayered_faces) || clears_jump {
                    selected = profile;
                    retry_jump = jump && r.thinned_points > 0;
                    best = Some((m, r));
                }
                let done = if preserve_first {
                    !retry_jump && best.as_ref().is_some_and(|(_, b)| b.unlayered_faces == 0 || b.thinned_points == 0)
                } else {
                    hardly_any
                };
                if done {
                    break;
                }
            }
            Err(MeshError::Cancelled) => return Err(MeshError::Cancelled),
            Err(e) => failed = Some(e),
        }
    }
    match best {
        Some((mut layered, report)) => {
            if preserve_first && selected == Profile::Alike && report.thinned_points > 0 {
                recover_first(&mut layered, mesh.n_points(), spec, progress)?;
            }
            Ok((layered, report))
        }
        None => Err(failed.unwrap_or_else(|| MeshError::Topology("prism layers: no thickness gave valid cells".into()))),
    }
}

// A full graded fallback may thin the outer layers so much that growth
// reverses. Measure all intervals including the one to the original point.
fn graded_growth_ok(mesh: &PolyMesh, np: usize, origin: &[usize], spec: &LayerSpec) -> bool {
    let n = spec.layers;
    if n < 2 {
        return true;
    }
    mesh.points()[np..].chunks_exact(n).enumerate().all(|(i, column)| {
        let cap = mesh.points()[origin[np + i * n]];
        let mut previous = norm(sub(column[1], column[0]));
        for k in 1..n {
            let end = column.get(k + 1).copied().unwrap_or(cap);
            let h = norm(sub(end, column[k]));
            if !(previous > 0.0 && h >= previous * (1.0 - 1e-9) && h <= previous * (1.1 * spec.ratio + 1e-9)) {
                return false;
            }
            previous = h;
        }
        true
    })
}

/// The original points include the tops of the columns. In layer() each
/// wall vertex appends n points, starting at the wall. The last appended
/// point is the bottom of the outermost prism. Both its faces stay fixed,
/// including when neighbouring columns have different total thicknesses.
fn recover_first(
    mesh: &mut PolyMesh,
    np: usize,
    spec: &LayerSpec,
    progress: &Progress,
) -> Result<(), MeshError> {
    let n = spec.layers;
    if n < 3 || spec.ratio <= 1.0 || spec.first <= 0.0 {
        return Ok(());
    }
    progress.check()?;
    let mut t = vec![0.0; n + 1];
    for k in 0..n {
        t[k + 1] = t[k] + spec.first * spec.ratio.powi(k as i32);
    }
    // At the edge of a patch, a prism side can itself be an unlayered
    // wall. Protect those columns too, including their intermediate points.
    let mut fixed = vec![false; (mesh.n_points() - np) / n];
    for patch in mesh.patches().iter().filter(|p| {
        p.kind == PatchKind::Wall || spec.patches.contains(&p.name)
    }) {
        for f in patch.faces() {
            for &p in mesh.face(f) {
                if p >= np && !(p - np).is_multiple_of(n) {
                    fixed[(p - np) / n] = true;
                }
            }
        }
    }
    let original = mesh.points()[np..].to_vec();
    let mut target = original.clone();
    for (i, column) in target.chunks_exact_mut(n).enumerate() {
        if i % 1024 == 0 {
            progress.check()?;
        }
        if !fixed[i] {
            grade_column(column, &t, spec.ratio);
        }
    }
    if original == target {
        return Ok(());
    }

    // Backtrack together to avoid large differences across adjacent stacks.
    // Only the appended points and the reference volumes need a backup.
    let volumes = mesh.cell_volumes().to_vec();
    for step in [1.0, 0.5, 0.25, 0.125] {
        progress.check()?;
        for ((p, &x), &y) in mesh.points[np..].iter_mut().zip(&original).zip(&target) {
            *p = if x == y { x } else { add(x, scale(sub(y, x), step)) };
        }
        mesh.update_geometry();
        let safe = safe_redistribution(mesh, spec, &volumes);
        progress.check()?;
        if safe {
            return Ok(());
        }
    }
    mesh.points[np..].copy_from_slice(&original);
    mesh.update_geometry();
    Ok(())
}

/// Keep the outer prism fixed. Working backwards from its height, each
/// preceding layer must be at least the following height divided by the
/// growth limit. A floor on the first height applies to all inner layers
/// because growth is nonnegative. The sum of these lower bounds determines
/// whether the target fits. Find the mildest growth that fits, or the
/// largest feasible first height if even the allowed growth is insufficient.
fn grade_column(column: &mut [V3], t: &[f64], ratio: f64) {
    let n = column.len();
    let x = column[0];
    let axis = sub(column[n - 1], x);
    let span = norm(axis);
    let share = span / t[n - 1];
    if !(share > 0.0 && share < 1.0 - 1e-10) {
        return;
    }
    let last = share * (t[n] - t[n - 1]);
    let required = |floor: f64, growth: f64| {
        let (mut h, mut sum) = (last, 0.0);
        for _ in 1..n {
            h = (h / growth).max(floor);
            sum += h;
        }
        sum
    };
    let cap = 1.1 * ratio;
    let target = t[1].min(last);
    let (floor, growth) = if required(target, cap) <= span {
        let (mut lo, mut hi) = (ratio, cap);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if required(target, mid) > span {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        (target, hi)
    } else {
        let (mut lo, mut hi) = (share * t[1], target);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if required(mid, cap) > span {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        (lo, cap)
    };
    if floor <= norm(sub(column[1], x)) {
        return;
    }
    let (mut h, mut offset) = (last, span);
    for k in (1..n - 1).rev() {
        h = (h / growth).max(floor);
        offset -= h;
        column[k] = add(x, scale(axis, offset / span));
    }
}

fn safe_redistribution(mesh: &PolyMesh, spec: &LayerSpec, old_volumes: &[f64]) -> bool {
    use crate::quality::{audit, face_angle};

    let a = audit::inspect(mesh);
    if !a.valid()
        || a.severe_boundary > 0
        || a.max_boundary_angle > spec.max_lean_deg
        || a.skew_faces > 0
        || a.stretched_cells > 0
    {
        return false;
    }
    // Test the actual pair at each face, including the smaller cell's
    // identity. Improving one stack must not hide a new jump at another.
    if a.jumps.iter().any(|j| {
        audit::jump(mesh, old_volumes, j.face)
            .is_none_or(|old| old.small != j.small || old.ratio > j.ratio)
    }) {
        return false;
    }
    let limit = spec.max_non_orthogonality.min(spec.max_lean_deg).min(60.0);
    (0..mesh.n_internal_faces()).all(|f| face_angle(mesh, f) < limit)
}

/// Distances from the wall of the points of a stack thinned to `share` of its planned height.
///
/// A thin cell whose thickness changes across it has the centre of its volume to the side by about a
/// twelfth of the change times its size, and that must stay below the thickness of the cell. (The
/// centre that the solvers use lies in the middle of a thin cell's faces since, and stays over
/// the wall face: `geom::cell_centre_volume`.)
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

/// The direction the stack at a wall point grows in, given the sum of the area vectors of the
/// faces around it (into the fluid) and their unit normals.
///
/// The area-weighted direction suits a smooth wall, but at a sharp edge between a large face and
/// a small one it leans so close to the large face that the prism over the small one stands
/// almost flat or upside down, whatever its thickness. Where the normals around the point spread
/// wide the direction turns toward the middle of the smallest cone that holds them all, the more
/// the wider they spread (fully from [`SPREAD_FULL`] degrees).
fn growth_direction(area_sum: V3, normals: &[V3]) -> V3 {
    let l = norm(area_sum);
    if l <= 0.0 || normals.len() < 2 {
        return area_sum;
    }
    let n0 = scale(area_sum, 1.0 / l);
    let spread = |n: V3| normals.iter().map(|u| dot(n, *u)).fold(1.0f64, f64::min).clamp(-1.0, 1.0).acos().to_degrees();
    let wide = spread(n0);
    if wide <= SPREAD_FROM {
        return area_sum;
    }
    // the middle of the cone: step toward the farthest normal, in smaller steps each time
    let unit = |v: V3| scale(v, 1.0 / norm(v).max(1e-300));
    let mut c = n0;
    for i in 0..64 {
        let far = normals.iter().copied().min_by(|a, b| dot(c, *a).total_cmp(&dot(c, *b))).unwrap_or(c);
        let w = 1.0 / (i as f64 + 2.0);
        c = unit(add(scale(c, 1.0 - w), scale(far, w)));
    }
    let t = ((wide - SPREAD_FROM) / (SPREAD_FULL - SPREAD_FROM)).clamp(0.0, 1.0);
    scale(unit(add(scale(n0, 1.0 - t), scale(c, t))), l)
}

// A unit bisector at a right angle projects only 1/sqrt(2) of the
// requested height onto either wall. For two or three orthogonal
// planes, the reciprocal projection gives their offset intersection.
// Stay slightly inside it (a full offset can bring concave faces to
// exactly the skew limit), only in uncompressed, well-resolved corners.
fn corner_offset(direction: V3, normals: &[V3]) -> V3 {
    // Each plane counts once, independent of tessellation and face areas.
    let mut planes = [[0.0; 3]; 3];
    let mut count = 0;
    for &n in normals {
        if planes[..count].iter().any(|&a| norm(sub(n, a)) < 1e-8) {
            continue;
        }
        if count == 3 || planes[..count].iter().any(|&a| dot(a, n).abs() > 1e-8) {
            return direction;
        }
        planes[count] = n;
        count += 1;
    }
    if count < 2 {
        return direction;
    }
    let intersection = add(add(planes[0], planes[1]), planes[2]);
    let bisector = scale(intersection, 1.0 / norm(intersection));
    if dot(direction, bisector) < 0.999 {
        return direction;
    }
    add(scale(intersection, 0.975), scale(bisector, 0.025))
}

fn layer(
    mesh: &PolyMesh,
    spec: &LayerSpec,
    max_fraction: f64,
    skip: &HashSet<usize>,
    limit: &[f64],
    profile: Profile,
    growth: Growth,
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
    // the unit normals of the wall faces around each wall point
    let mut around: HashMap<usize, Vec<V3>> = HashMap::new();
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
            if a > 0.0 {
                around.entry(p).or_default().push(scale(fa[f], -1.0 / a));
            }
            height[p] = height[p].min(h);
            is_wall[p] = true;
        }
    }
    for (p, normals) in &around {
        normal[*p] = growth_direction(normal[*p], normals);
    }
    // a wall face left bare lifts at the points it shares with stacks, and the cell above it
    // must not be squeezed more than any other: its height counts too
    for &wi in &walls {
        for f in mesh.patches()[wi].faces().filter(|f| skip.contains(f)) {
            let h = 2.0 * (dot(sub(cc[own[f]], fc[f]), fa[f]) / norm(fa[f]).max(1e-300)).abs();
            for &p in mesh.face(f) {
                height[p] = height[p].min(h);
            }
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
                    // Never replace a constrained direction with a free bisector.
                    if growth == Growth::OffsetPlanes {
                        around.remove(&q);
                    }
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
    let mut share: Vec<f64> = (0..np).map(|p| if is_wall[p] { (room * max_fraction * height[p] / total).min(1.0) * limit[p] } else { 1.0 }).collect();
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
            share[p] = share[p].max(MIN_SHARE * limit[p]);
        }
    }
    for &(f, _) in &wall_faces {
        let pts = mesh.face(f);
        if pts.iter().map(|&p| share[p]).sum::<f64>() < 0.5 * pts.len() as f64 {
            report.thin_faces += 1;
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
        let mut nrm = scale(normal[p], 1.0 / l);
        let share = share[p];
        if growth == Growth::OffsetPlanes && share == 1.0 {
            if let Some(normals) = around.get(&p) {
                let offset = corner_offset(nrm, normals);
                if norm(offset) * total <= room * max_fraction * height[p] {
                    nrm = offset;
                }
            }
        }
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::{hex_faces, BlockMesh};

    fn unit(v: V3) -> V3 {
        scale(v, 1.0 / norm(v))
    }

    #[test]
    fn asymmetric_right_corner_never_overshoots_a_wall() {
        let planes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let direction = unit(growth_direction([1.0, 20.0, 1.85], &planes));
        let offset = corner_offset(direction, &planes);
        for n in planes {
            assert!((0.989..=1.0).contains(&dot(n, offset)));
        }
        assert_eq!(corner_offset(planes[0], &planes[..1]), planes[0]);
        let duplicates = [planes[0], planes[1], planes[1], planes[2]];
        assert_eq!(corner_offset(direction, &duplicates), offset);
    }

    fn angle(a: V3, b: V3) -> f64 {
        dot(unit(a), unit(b)).clamp(-1.0, 1.0).acos().to_degrees()
    }

    /// The unit normal in the x-z plane that stands `deg` degrees from +z toward +x.
    fn tilted(deg: f64) -> V3 {
        [deg.to_radians().sin(), 0.0, deg.to_radians().cos()]
    }

    #[test]
    fn a_spec_made_with_new_has_the_automated_meshers_settings() {
        let s = LayerSpec::new(vec!["wall".into()], 12, 1e-4, 1.3);
        assert_eq!((s.patches.as_slice(), s.layers, s.first, s.ratio), (&["wall".to_string()][..], 12, 1e-4, 1.3));
        assert_eq!((s.max_fraction, s.max_lean_deg, s.max_non_orthogonality), (0.5, 90.0, 70.0));
    }

    #[test]
    fn a_smooth_wall_grows_along_the_area_weighted_normal() {
        let n = [tilted(-10.0), tilted(0.0), tilted(10.0)];
        let sum = add(add(scale(n[0], 2.0), scale(n[1], 5.0)), scale(n[2], 1.0));
        assert_eq!(growth_direction(sum, &n), sum);
    }

    #[test]
    fn a_symmetric_ridge_grows_along_the_middle_of_its_normals() {
        let n = [tilted(-60.0), tilted(60.0)];
        let sum = add(scale(n[0], 3.0), scale(n[1], 3.0));
        let g = growth_direction(sum, &n);
        assert!(angle(g, sum) < 0.5, "{g:?} against {sum:?}");
        assert!((norm(g) - norm(sum)).abs() < 1e-12, "the weight is kept");
    }

    #[test]
    fn a_ridge_of_a_large_and_a_small_face_grows_between_their_normals() {
        // normals 100° apart, twenty times the area on one side: the area-weighted direction stands
        // 5° from the large face's normal, so the small face's prism would stand on its side
        let (big, small) = (tilted(0.0), tilted(100.0));
        let sum = add(scale(big, 20.0), small);
        assert!(angle(sum, small) > 90.0);
        let g = growth_direction(sum, &[big, small]);
        assert!((angle(g, big) - 50.0).abs() < 3.0 && (angle(g, small) - 50.0).abs() < 3.0, "{:.1}° and {:.1}°", angle(g, big), angle(g, small));
        assert!((norm(g) - norm(sum)).abs() < 1e-12 * norm(sum), "the weight is kept");
    }

    /// Two unit cubes that meet along one vertical edge, as two snapped wall cells pressed against each
    /// other do, with every boundary face on one wall patch.
    fn two_cubes_on_an_edge() -> PolyMesh {
        let mut points: Vec<V3> = Vec::new();
        for z in [0.0, 1.0] {
            for (x, y) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0)] {
                points.push([x, y, z]);
            }
        }
        // 0..7 are the bottom points, 7..14 the top ones, in the order above
        let (a, b) = ([0, 1, 2, 3, 7, 8, 9, 10], [2, 4, 5, 6, 9, 11, 12, 13]);
        build(points, &[hex_faces(&a), hex_faces(&b)], &[PatchSpec::new("wall", PatchKind::Wall)], |_, _| 0).unwrap()
    }

    #[test]
    fn two_wall_cells_that_touch_along_an_edge_get_a_point_each() {
        let m = two_cubes_on_an_edge();
        assert_eq!(m.n_internal_faces(), 0);
        let walls = vec!["wall".to_string()];
        let split = unpinch(&m, &walls).unwrap().expect("the edge is shared by four wall faces");
        // the two points of the edge are copied for the second cube, and nothing else changes
        assert_eq!(split.n_points(), m.n_points() + 2);
        assert_eq!((split.n_cells(), split.n_faces()), (m.n_cells(), m.n_faces()));
        assert_eq!(split.patch("wall").unwrap().len, m.patch("wall").unwrap().len);
        assert!((split.volume() - m.volume()).abs() < 1e-12);
        let mut edges: HashMap<(usize, usize), usize> = HashMap::new();
        for f in split.patch("wall").unwrap().faces() {
            let pts = split.face(f);
            for i in 0..pts.len() {
                let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
                *edges.entry((p.min(q), p.max(q))).or_default() += 1;
            }
        }
        assert!(edges.values().all(|&n| n <= 2), "every wall edge now has at most two wall faces");
        // nothing left to split
        assert!(unpinch(&split, &walls).unwrap().is_none());
    }

    #[test]
    fn a_wall_without_pinched_edges_is_left_alone() {
        let m = BlockMesh::new([3, 3, 3], [0.0; 3], [1.0; 3]).side(4, "wall", PatchKind::Wall).build().unwrap();
        assert!(unpinch(&m, &["wall".to_string()]).unwrap().is_none());
    }

    /// A 6 x 6 x 6 block with a wall at the bottom: the wall points moved up by `share` of a cell
    /// edge, pushed three cells into the core.
    fn pushed_by(share: f64) -> (PolyMesh, Vec<V3>, Vec<bool>) {
        let m = BlockMesh::new([6, 6, 6], [0.0; 3], [1.0; 3]).side(4, "wall", PatchKind::Wall).build().unwrap();
        let np = m.n_points();
        let mut is_wall = vec![false; np];
        for f in m.patch("wall").unwrap().faces() {
            for &p in m.face(f) {
                is_wall[p] = true;
            }
        }
        let mut points = m.points().to_vec();
        for p in (0..np).filter(|&p| is_wall[p]) {
            points[p][2] += share / 6.0;
        }
        push_core(&m, &mut points, np, &is_wall, &[], 3);
        (m, points, is_wall)
    }

    #[test]
    fn a_push_of_a_sliver_of_a_cell_leaves_the_core_exactly_where_it_was() {
        // the tail of a stack thinned to a hundredth of its height: on a cell this size every
        // ring of the push is far under the dust, so no core point moves, not even by rounding
        let (m, points, is_wall) = pushed_by(0.01 * 0.25);
        assert!((0..m.n_points()).filter(|&p| !is_wall[p]).all(|p| points[p] == m.points()[p]));
        // a push of a third of a cell moves the first rings
        let (m, points, is_wall) = pushed_by(0.3);
        let moved = (0..m.n_points()).filter(|&p| !is_wall[p] && points[p] != m.points()[p]).count();
        assert_eq!(moved, 3 * 7 * 7, "the three rings of the push, 7 x 7 points each");
        // and the point next to the wall by three quarters of what the wall moved
        let p = (0..m.n_points()).find(|&p| !is_wall[p] && (m.points()[p][2] - 1.0 / 6.0).abs() < 1e-12 && m.points()[p][0] == 0.5 && m.points()[p][1] == 0.5);
        if let Some(p) = p {
            assert!((points[p][2] - m.points()[p][2] - 0.75 * 0.3 / 6.0).abs() < 1e-12, "{:?}", points[p]);
        }
    }

    #[test]
    fn the_report_counts_the_wall_faces_whose_stacks_are_under_half_the_plan() {
        let wall = BlockMesh::new([4, 4, 8], [0.0; 3], [1.0; 3]).side(4, "wall", PatchKind::Wall).build().unwrap();
        let spec = |first: f64| LayerSpec { patches: vec!["wall".into()], layers: 5, first, ratio: 1.3, max_fraction: 0.5, max_lean_deg: 90.0, max_non_orthogonality: 70.0 };
        // a stack that fits the wall cells (0.125 tall) is not thinned anywhere
        let (_, r) = add_layers(&wall, &spec(1e-3)).unwrap();
        assert_eq!((r.prism_cells, r.unlayered_faces, r.thinned_points, r.thin_faces), (16 * 5, 0, 0, 0), "{r:?}");
        // a thicker one is thinned to fit them, to under half of the plan on every face
        let (_, r) = add_layers(&wall, &spec(0.06)).unwrap();
        assert_eq!((r.prism_cells, r.unlayered_faces, r.thinned_points, r.thin_faces), (16 * 5, 0, 25, 16), "{r:?}");
        assert!(r.min_share < 0.5 && r.min_share > 0.4, "{r:?}");
    }

    /// The stacks beside a bare face lean more than the others. Where those are near the limit the trouble goes from face to
    /// face and no try ends it, so the search keeps the best mesh it has seen.
    #[test]
    fn a_search_that_only_moves_the_trouble_along_keeps_the_best_it_has_seen() {
        // columns of cells that lean just under the limit, and one wall point a twentieth of a cell too high
        let mut wall = BlockMesh::new([60, 3, 6], [0.0; 3], [60.0, 3.0, 6.0]).side(4, "wall", PatchKind::Wall).build().unwrap();
        let lean = 69.99f64.to_radians().tan();
        let points = wall.points().iter().map(|&[x, y, z]| [x, y + lean * z, if (x, y, z) == (3.0, 1.0, 0.0) { 0.05 } else { z }]).collect();
        wall.set_points(points);
        let spec = LayerSpec::new(vec!["wall".into()], 4, 0.02, 1.3);
        let mut tries = 100;
        let (m, r) = add_layers_within(&wall, &spec, &Progress::NONE, &mut tries).unwrap();
        // before, 48 tries and then no layers at all
        assert_eq!((100 - tries, r.prism_cells, r.unlayered_faces), (12, 180 * 4, 0), "{r:?}");
        let worst = crate::quality::check(&m).max_non_orthogonality;
        assert!((70.0..75.0).contains(&worst) && (r.past_limit.unwrap() - worst).abs() < 0.01, "{worst}: {r:?}");
        // with three tries it is the best of those, and with none there is nothing to keep
        let mut tries = 3;
        let (_, r) = add_layers_within(&wall, &spec, &Progress::NONE, &mut tries).unwrap();
        assert_eq!((tries, r.unlayered_faces, r.past_limit.is_some()), (0, 0, true), "{r:?}");
        assert!(add_layers_within(&wall, &spec, &Progress::NONE, &mut tries).is_err());
    }

    #[test]
    fn compressed_columns_retain_the_target_or_the_largest_feasible_height() {
        let ratio = 1.224f64;
        let n = 9;
        let mut t = vec![0.0; n + 1];
        for k in 0..n {
            t[k + 1] = t[k] + ratio.powi(k as i32);
        }
        for share in [0.2, 0.659, 0.91] {
            let mut column: Vec<_> = t[..n].iter().map(|&d| [0.0, 0.0, share * d]).collect();
            let last = column[n - 1];
            grade_column(&mut column, &t, ratio);
            assert_eq!(column[0], [0.0; 3]);
            assert_eq!(column[n - 1], last);
            let first = column[1][2];
            if share < 0.5 {
                assert!(first > share && first < 1.0);
                // Raising this floor further would violate the growth cap.
                let mut h = share * (t[n] - t[n - 1]);
                let mut span = 0.0;
                for _ in 1..n {
                    h = (h / (1.1 * ratio)).max(first + 1e-8);
                    span += h;
                }
                assert!(span > last[2]);
            } else {
                assert!((first - 1.0).abs() < 1e-10);
            }
            column.push([0.0, 0.0, share * t[n]]);
            for w in column.windows(3) {
                let a = w[1][2] - w[0][2];
                let b = w[2][2] - w[1][2];
                assert!(a > 0.0 && b >= a - 1e-10 && b <= 1.1 * ratio * a + 1e-10);
            }
        }
    }

    #[test]
    fn opposing_walls_recover_the_first_spacing_without_squeezing_the_gap() {
        let gap = BlockMesh::new([4, 4, 8], [0.0; 3], [0.08; 3])
            .side(4, "wall", PatchKind::Wall)
            .side(5, "wall", PatchKind::Wall)
            .build()
            .unwrap();
        let spec = LayerSpec::new(vec!["wall".into()], 5, 0.00232, 1.3);
        let (old, before) = add_layers(&gap, &spec).unwrap();
        let (new, after) = add_layers_preserving_first(&gap, &spec, &Progress::NONE).unwrap();
        assert_eq!(before, after);
        assert_eq!(after.prism_cells, 2 * 16 * spec.layers);
        assert_eq!(after.thinned_points, 50);
        assert_eq!(old.owner(), new.owner());
        assert_eq!(old.neighbour(), new.neighbour());
        assert_eq!(old.patches(), new.patches());
        let np = gap.n_points();
        assert_eq!(old.points()[..np], new.points()[..np]);
        for i in (np..new.n_points()).step_by(spec.layers) {
            let n = spec.layers;
            let a = &old.points()[i..i + n];
            let b = &new.points()[i..i + n];
            assert_eq!((a[0], a[n - 1]), (b[0], b[n - 1]));
            assert!(norm(sub(a[1], a[0])) < spec.first);
            assert!((norm(sub(b[1], b[0])) - spec.first).abs() < 1e-12);
            let mut prev = spec.first;
            for k in 1..n {
                let h = if k + 1 == n {
                    spec.first * after.min_share * spec.ratio.powi(k as i32)
                } else {
                    norm(sub(b[k + 1], b[k]))
                };
                assert!(h >= prev - 1e-12 && h <= 1.1 * spec.ratio * prev + 1e-12);
                prev = h;
            }
        }
        assert!(safe_redistribution(&new, &spec, old.cell_volumes()));
        assert!((new.volume() - gap.volume()).abs() < 1e-12);
    }

    #[test]
    fn concave_wall_keeps_coverage_and_rejected_steps_restore_the_mesh() {
        let mut trough = BlockMesh::new([4, 4, 8], [0.0; 3], [1.0; 3])
            .side(4, "wall", PatchKind::Wall)
            .build()
            .unwrap();
        // Two slopes meeting at an inward corner on the fluid side.
        for p in &mut trough.points {
            p[2] += 0.1 * (p[0] - 0.5).abs() * (1.0 - p[2]);
        }
        trough.update_geometry();
        let mut spec = LayerSpec::new(vec!["wall".into()], 5, 0.031, 1.3);
        let (mut old, before) = add_layers(&trough, &spec).unwrap();
        let (new, after) = add_layers_preserving_first(&trough, &spec, &Progress::NONE).unwrap();
        assert!(before.thinned_points > 0 && before.prism_cells > 0);
        assert_eq!(before, after);
        assert!(crate::quality::audit::inspect(&new).valid());
        assert_eq!(old.points()[..trough.n_points()], new.points()[..trough.n_points()]);
        let points = old.points().to_vec();
        let volumes = old.cell_volumes().to_vec();
        spec.max_non_orthogonality = 0.0;
        recover_first(&mut old, trough.n_points(), &spec, &Progress::NONE).unwrap();
        assert_eq!(old.points(), points);
        assert_eq!(old.cell_volumes(), volumes);
    }

    #[test]
    fn a_jump_cannot_be_traded_for_one_on_a_different_face() {
        let mut m = BlockMesh::new([3, 1, 1], [0.0; 3], [3.0, 1.0, 1.0]).build().unwrap();
        for p in &mut m.points {
            if p[0] == 1.0 {
                p[0] = 0.005;
            }
        }
        m.update_geometry();
        let spec = LayerSpec::new(vec!["wall".into()], 5, 0.03, 1.3);
        assert_eq!(crate::quality::audit::inspect(&m).jumps.len(), 1);
        assert!(safe_redistribution(&m, &spec, m.cell_volumes()));
        let mut previous = m.cell_volumes().to_vec();
        previous.reverse();
        assert!(!safe_redistribution(&m, &spec, &previous));
    }
}
