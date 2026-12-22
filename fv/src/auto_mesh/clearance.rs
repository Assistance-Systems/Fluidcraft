// SPDX-License-Identifier: AGPL-3.0-or-later
//! A bounded alternative to snapping steps into a narrow planar slot.
//! The two solids share a rectangular footprint. The inner planes can
//! slope along either footprint axis, the backs are flat. Offset sheets
//! continue into the exterior so there are no hanging faces at a lip.
//! Intersections of two exterior sheets are core cells, not two prisms.
use super::{
    adaptive, mesh_error, summary, Adaptation, AutoMesh, LayerReport, MeshPlan, PolyMesh, Progress,
    SnapReport, Stage, V3,
};
use fluidcraft_mesh::{
    block::hex_faces,
    build::{build, PatchSpec},
    geom::{dot, norm, sub},
    optimise::transition::handoff,
    snap::closest_on_triangle,
    PatchKind,
};
use std::ops::Range;

// This topology propagates the fine spacing beyond the two panels.
// Bound work *before* allocating a tensor product or calling build.
const MAX_INTERVALS: usize = 4096;
const MAX_CELLS: usize = 350_000;
const BUDGET: &str = "panel grid exceeds its cell budget, increase spacing or reduce the domain";
const DOMAIN: [&str; 6] = [
    "domain/x-",
    "domain/x+",
    "domain/y-",
    "domain/y+",
    "domain/z-",
    "domain/z+",
];

struct Slot {
    axes: [usize; 3], // along slope, normal, span
    lo: V3,
    hi: V3,
    floor: [f64; 2],
    roof: [f64; 2],
    lower: usize,
}

// Reject everything except a complete triangulation of the six planes.
// A bounding box alone would silently fill recesses or bridge openings.
// Encode corners by three bits. On each plane, its two triangles must
// omit opposite corners, hence have the same interior diagonal.
fn panel(tris: &[[V3; 3]], [u, y, v]: [usize; 3], lo: V3, hi: V3) -> Option<[[f64; 2]; 2]> {
    let mut p = Vec::new();
    for &q in tris.iter().flatten() {
        if !p.contains(&q) {
            p.push(q);
        }
    }
    if p.len() != 8 {
        return None;
    }
    let mut corners = [[0.0; 3]; 8];
    let mut ends = [[0.0; 2]; 2];
    for (i, x) in [lo[u], hi[u]].into_iter().enumerate() {
        for (k, z) in [lo[v], hi[v]].into_iter().enumerate() {
            let mut side = p.iter().filter(|a| a[u] == x && a[v] == z);
            let (mut a, mut b) = (*side.next()?, *side.next()?);
            if a[y] > b[y] {
                std::mem::swap(&mut a, &mut b);
            }
            if a[y] >= b[y] || (k == 1 && ends[i] != [a[y], b[y]]) {
                return None;
            }
            ends[i] = [a[y], b[y]];
            corners[i + 4 * k] = a;
            corners[i + 4 * k + 2] = b;
        }
    }
    let mut diagonal = [None; 6];
    for tri in tris {
        let id = |q: V3| corners.iter().position(|&c| c == q);
        let (a, b, c) = (id(tri[0])?, id(tri[1])?, id(tri[2])?);
        let fixed = 7 & !((a ^ b) | (b ^ c));
        if a == b || b == c || c == a || !fixed.is_power_of_two() {
            return None;
        }
        let side = 2 * fixed.trailing_zeros() as usize + usize::from(a & fixed != 0);
        let omitted = a ^ b ^ c;
        diagonal[side] = match diagonal[side] {
            None => Some(omitted),
            Some(other) if other < 8 && (other ^ omitted) == (7 ^ fixed) => Some(8),
            _ => return None,
        };
    }
    (diagonal == [Some(8); 6]).then_some(ends)
}

fn detect(plan: &MeshPlan) -> Result<Slot, String> {
    if plan.parts.len() != 2
        || plan.parts.iter().any(|(name, t)| {
            name.is_empty()
                || name.starts_with("domain/")
                || t.len() != 12
                || t.iter().flatten().flatten().any(|v| !v.is_finite())
        })
        || plan.parts[0].0.split('/').next() == plan.parts[1].0.split('/').next()
    {
        return Err(
            "expected two distinct closed panel parts, each one patch with twelve triangles".into(),
        );
    }
    let (lo, hi) = plan.part_bounds();
    if (0..3).any(|a| {
        !(plan.min[a].is_finite()
            && plan.max[a].is_finite()
            && plan.min[a] < lo[a]
            && lo[a] < hi[a]
            && hi[a] < plan.max[a])
    }) {
        return Err("both panels must be strictly inside a finite domain".into());
    }
    for axes @ [u, y, _] in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let (Some(a), Some(b)) = (
            panel(&plan.parts[0].1, axes, lo, hi),
            panel(&plan.parts[1].1, axes, lo, hi),
        ) else {
            continue;
        };
        let lower = usize::from(a[0][0] > b[0][0]);
        let (a, b) = if lower == 0 { (a, b) } else { (b, a) };
        let floor = a.map(|p| p[1]);
        let roof = b.map(|p| p[0]);
        let length = hi[u] - lo[u];
        if (0..2).all(|i| {
            a[i][0] == lo[y]
                && b[i][1] == hi[y]
                && floor[i] < roof[i]
                && roof[i] - floor[i] <= 0.5 * length
        }) && [floor, roof]
            .iter()
            .all(|e| (e[0] - e[1]).abs() <= 0.25 * length)
        {
            return Ok(Slot {
                axes,
                lo,
                hi,
                floor,
                roof,
                lower,
            });
        }
    }
    Err("expected matching rectangular footprints, flat backs and a narrow linear clearance along one axis".into())
}

fn count(n: f64) -> Result<usize, String> {
    if !n.is_finite() || n <= 0.0 || n > MAX_INTERVALS as f64 {
        return Err(BUDGET.into());
    }
    Ok(n.ceil() as usize)
}

fn segment(line: &mut Vec<f64>, end: f64, n: usize) {
    let start = line[line.len() - 1];
    line.extend((1..n).map(|j| start + (end - start) * (j as f64 / n as f64)));
    line.push(end);
}

// Generate from the wall out. Rescale the exterior widths together so
// the last interval cannot degenerate into a thin sliver at the domain.
fn exterior(
    wall: f64,
    end: f64,
    offsets: &[f64],
    growth: f64,
    size: f64,
) -> Result<Vec<f64>, String> {
    let sign = (end - wall).signum();
    let mut x: Vec<_> = offsets.iter().map(|d| wall + sign * d).collect();
    let cap = x[x.len() - 1];
    let room = (end - cap) * sign;
    if room <= 0.0 {
        return Err("domain is too close for complete panel layers and a core cell".into());
    }
    let last = offsets[offsets.len() - 1] - offsets[offsets.len() - 2];
    let mut width = (2.0 * last).min(size);
    let mut sum = 0.0;
    let mut steps = Vec::new();
    while sum < room {
        if steps.len() >= MAX_INTERVALS {
            return Err(BUDGET.into());
        }
        sum += width;
        steps.push(sum);
        width = (growth * width).min(size);
    }
    steps.pop();
    x.extend(steps.into_iter().map(|d| cap + (end - cap) * (d / sum)));
    x.push(end);
    Ok(x)
}

struct Grid {
    x: Vec<f64>,
    z: Vec<f64>,
    y: [Vec<f64>; 2],
    span_x: Range<usize>,
    span_z: Range<usize>,
    solids: [Range<usize>; 2],
    gap: Range<usize>,
}

fn grid(plan: &MeshPlan, s: &Slot, offsets: &[f64]) -> Result<Grid, String> {
    let [u, y, v] = s.axes;
    let mut limit = plan.base_size.value;
    if plan.wake.on.value {
        // A tensor grid extends the wake pitch across each entire sheet.
        limit = limit.min(plan.wake_size.value);
    }
    let h = plan.surfaces.iter().map(|p| p.size).fold(limit, f64::min);
    let growth = plan.growth.value;
    let left = |axis: usize| {
        let mut line = exterior(s.lo[axis], plan.min[axis], offsets, growth, limit)?;
        line.reverse();
        Ok::<_, String>(line)
    };
    let right = |axis: usize| exterior(s.hi[axis], plan.max[axis], offsets, growth, limit);
    let tangent = |axis: usize, factor: f64| {
        let mut line = left(axis)?;
        let start = line.len() - 1;
        segment(
            &mut line,
            s.hi[axis],
            count((s.hi[axis] - s.lo[axis]) * factor / h)?,
        );
        let span = start..line.len() - 1;
        line.extend(right(axis)?.into_iter().skip(1));
        Ok::<_, String>((line, span))
    };
    let length = s.hi[u] - s.lo[u];
    // A vertical increment on a sloped panel is longer than its normal
    // projection. Use the exact projection for every requested layer.
    let factor = |e: [f64; 2]| ((e[1] - e[0]) / length).hypot(1.0);
    let (a, b) = (factor(s.floor), factor(s.roof));
    let (x, span_x) = tangent(u, a.max(b))?;
    let (z, span_z) = tangent(v, 1.0)?;
    let t = offsets[offsets.len() - 1];
    let last = t - offsets[offsets.len() - 2];
    let core = [0, 1].map(|i| (s.roof[i] - s.floor[i]) - (a + b) * t);
    if core.iter().any(|&d| d <= 0.0) {
        return Err("opposing prism stacks leave no open core at the narrow end".into());
    }
    let lower = count((s.floor[0].max(s.floor[1]) - s.lo[y]) / h)?;
    let upper = count((s.hi[y] - s.roof[0].min(s.roof[1])) / h)?;
    // Use the largest opening to bound the terminal pitch and the
    // smallest to guard against collision. A positive affine width at
    // each end implies a continuous fluid passage throughout the slot.
    let across = count(plan.proximity.value.unwrap_or(1.0))?
        .max(count(core[0].max(core[1]) / h.min(4.0 * last))?);
    let mut lines = [left(y)?, left(y)?];
    let back = right(y)?;
    let start = lines[0].len() - 1;
    let gap_start = start + lower + offsets.len() - 1;
    let gap = gap_start..gap_start + across;
    let next = gap.end + offsets.len() - 1;
    for (i, line) in lines.iter_mut().enumerate() {
        segment(line, s.floor[i], lower);
        line.extend(offsets.iter().skip(1).map(|d| s.floor[i] + a * d));
        segment(line, s.roof[i] - b * t, across);
        line.extend(offsets.iter().rev().skip(1).map(|d| s.roof[i] - b * d));
        segment(line, s.hi[y], upper);
        line.extend(back.iter().skip(1).copied());
    }
    if [&x, &z, &lines[0], &lines[1]]
        .iter()
        .any(|line| line.windows(2).any(|p| p[0].partial_cmp(&p[1]) != Some(std::cmp::Ordering::Less)))
    {
        return Err("requested panel spacing is below coordinate precision".into());
    }
    let cells = (x.len() - 1)
        .checked_mul(z.len() - 1)
        .and_then(|n| n.checked_mul(lines[0].len() - 1));
    if cells.is_none_or(|n| n > MAX_CELLS) {
        return Err(BUDGET.into());
    }
    Ok(Grid {
        x,
        z,
        y: lines,
        span_x,
        span_z,
        solids: [start..start + lower, next..next + upper],
        gap,
    })
}

fn assemble(plan: &MeshPlan, s: &Slot, g: Grid, progress: &Progress) -> Result<PolyMesh, String> {
    let [u, y, v] = s.axes;
    let (nx, ny, nz) = (g.x.len(), g.y[0].len(), g.z.len());
    let mut ids = vec![usize::MAX; nx * ny * nz];
    let mut points = Vec::new();
    // Create only points incident to fluid cells. Extend the endpoint
    // heights unchanged outside the slot to keep both end walls planar.
    let mut id = |i: usize, j: usize, k: usize| {
        let key = (k * ny + j) * nx + i;
        if ids[key] == usize::MAX {
            let mut p = [0.0; 3];
            p[u] = g.x[i];
            p[v] = g.z[k];
            let (a, b) = (g.y[0][j], g.y[1][j]);
            p[y] = if i <= g.span_x.start {
                a
            } else if i >= g.span_x.end {
                b
            } else {
                a + (b - a) * ((p[u] - s.lo[u]) / (s.hi[u] - s.lo[u]))
            };
            ids[key] = points.len();
            points.push(p);
        }
        ids[key]
    };
    let mut cells = Vec::with_capacity((nx - 1) * (ny - 1) * (nz - 1));
    for k in 0..nz - 1 {
        progress.check().map_err(mesh_error)?;
        progress.at(Stage::Layers, k as f64 / nz as f64);
        for j in 0..ny - 1 {
            for i in 0..nx - 1 {
                if g.span_x.contains(&i)
                    && g.span_z.contains(&k)
                    && g.solids.iter().any(|r| r.contains(&j))
                {
                    continue;
                }
                cells.push(hex_faces(&[
                    id(i, j, k),
                    id(i + 1, j, k),
                    id(i + 1, j + 1, k),
                    id(i, j + 1, k),
                    id(i, j, k + 1),
                    id(i + 1, j, k + 1),
                    id(i + 1, j + 1, k + 1),
                    id(i, j + 1, k + 1),
                ]));
            }
        }
    }
    let mut patches: Vec<_> = DOMAIN
        .iter()
        .map(|&n| PatchSpec::new(n, PatchKind::Patch))
        .collect();
    patches.extend(
        plan.parts
            .iter()
            .map(|(n, _)| PatchSpec::new(n.clone(), PatchKind::Wall)),
    );
    // Classify by logical sheet, avoiding any absolute distance tolerance
    // or a mid-height test that could switch parts in a varying clearance.
    let mut lower = vec![false; points.len()];
    for (q, &p) in ids.iter().enumerate() {
        if p != usize::MAX {
            lower[p] = (q / nx) % ny <= g.gap.start;
        }
    }
    let mesh = build(points, &cells, &patches, |face, pts| {
        for axis in 0..3 {
            if pts.iter().all(|p| p[axis] == plan.min[axis]) {
                return axis * 2;
            }
            if pts.iter().all(|p| p[axis] == plan.max[axis]) {
                return axis * 2 + 1;
            }
        }
        6 + if lower[face[0]] { s.lower } else { 1 - s.lower }
    })
    .map_err(mesh_error)?;
    progress.at(Stage::Layers, 1.0);
    Ok(mesh)
}

// Check the actual CAD and all projected layer heights on the built
// mesh. One well-resolved face cannot compensate for another thin one.
fn verify(
    plan: &MeshPlan,
    mesh: &PolyMesh,
    offsets: &[f64],
) -> Result<(SnapReport, LayerReport), String> {
    let n = offsets.len() - 1;
    let mut snap = SnapReport::default();
    let mut walls = 0;
    for (name, tris) in &plan.parts {
        let patch = mesh.patch(name).ok_or("missing panel wall")?;
        walls += patch.len;
        for wall in patch.faces() {
            let size = norm(mesh.face_areas()[wall]).sqrt();
            let samples = mesh
                .face(wall)
                .iter()
                .map(|&p| mesh.points()[p])
                .chain(std::iter::once(mesh.face_centres()[wall]));
            for p in samples {
                let d = tris
                    .iter()
                    .map(|tri| norm(sub(p, closest_on_triangle(p, tri))))
                    .fold(f64::INFINITY, f64::min);
                if !d.is_finite() || d > 1e-8 * size {
                    return Err(format!(
                        "panel wall {name} face {wall} misses its CAD surface"
                    ));
                }
                snap.max_gap = snap.max_gap.max(d);
                snap.max_gap_ratio = snap.max_gap_ratio.max(d / size);
            }
            let area = mesh.face_areas()[wall];
            let (mut f, mut c) = (wall, mesh.owner()[wall]);
            for pair in offsets.windows(2) {
                let cap = mesh
                    .cell_faces(c)
                    .iter()
                    .copied()
                    .find(|&g| mesh.face(g).iter().all(|p| !mesh.face(f).contains(p)))
                    .filter(|&g| g < mesh.n_internal_faces())
                    .ok_or("missing internal panel cap")?;
                let d =
                    dot(sub(mesh.face_centres()[f], mesh.face_centres()[cap]), area) / norm(area);
                let wanted = pair[1] - pair[0];
                if !d.is_finite() || (d - wanted).abs() > 1e-7 * wanted {
                    return Err(format!("lost requested layer height on panel face {wall}"));
                }
                c = if mesh.owner()[cap] == c {
                    mesh.neighbour()[cap]
                } else {
                    mesh.owner()[cap]
                };
                f = cap;
            }
        }
    }
    let mut layers = LayerReport {
        layers: n,
        prism_cells: walls * n,
        thickness: offsets[n],
        min_share: 1.0,
        ..Default::default()
    };
    let names: Vec<_> = plan.parts.iter().map(|(name, _)| name.clone()).collect();
    let measured =
        handoff::measure(mesh, &names, &layers).ok_or("panel stacks overlap or leave no core")?;
    if measured.below_target != 0 {
        return Err(format!(
            "{} panel columns below the 0.2 cap/core target",
            measured.below_target
        ));
    }
    layers.handoff = Some(measured);
    layers.min_last_to_cell = measured.min_ratio;
    Ok((snap, layers))
}

pub(super) fn eligible(plan: &MeshPlan) -> bool {
    plan.prism_layers.value > 0 && detect(plan).is_ok()
}

/// Explicit opt-in. Unsupported parts and incompatible controls are errors.
/// No snapping or thinning is performed, and no controls are changed.
pub fn generate(plan: &MeshPlan, progress: &Progress) -> Result<AutoMesh, String> {
    progress.check().map_err(mesh_error)?;
    let slot = detect(plan)?;
    if plan.surfaces.len() != 2
        || plan
            .surfaces
            .iter()
            .any(|p| !p.layers || !p.size.is_finite() || p.size <= 0.0)
        || !plan.zones.is_empty()
        || !plan.physics_zones.is_empty()
        || plan.curvature.value.is_some()
    {
        return Err("panel grid requires two layered surfaces without refinement zones or curvature controls".into());
    }
    let n = plan.prism_layers.value;
    if !(1..=MAX_INTERVALS).contains(&n)
        || plan.prism_ratio.value < 1.0
        || plan.growth.value < 1.0
        || [
            plan.first_layer.value,
            plan.prism_ratio.value,
            plan.growth.value,
            plan.base_size.value,
            plan.wake_size.value,
        ]
        .iter()
        .any(|&v| !v.is_finite() || v <= 0.0)
    {
        return Err(
            "panel grid needs finite positive spacings, complete layers and nondecreasing growth"
                .into(),
        );
    }
    let mut offsets = vec![0.0];
    let mut height = plan.first_layer.value;
    for i in 0..n {
        let t = offsets[i] + height;
        if !t.is_finite() || t <= offsets[i] {
            return Err("invalid cumulative panel thickness".into());
        }
        offsets.push(t);
        height *= plan.prism_ratio.value;
    }
    progress.at(Stage::Refine, 0.0);
    let g = grid(plan, &slot, &offsets)?;
    progress.at(Stage::Refine, 1.0);
    let mesh = assemble(plan, &slot, g, progress)?;
    progress.check().map_err(mesh_error)?;
    progress.at(Stage::Check, 0.0);
    let (snap, layers) = verify(plan, &mesh, &offsets)?;
    let quality = summary(&mesh);
    let [u, y, v] = slot.axes;
    let open = ((slot.roof[0] - slot.floor[0]) + (slot.roof[1] - slot.floor[1])) / 2.0;
    let solid =
        (slot.hi[u] - slot.lo[u]) * (slot.hi[v] - slot.lo[v]) * (slot.hi[y] - slot.lo[y] - open);
    let fluid = (0..3).map(|i| plan.max[i] - plan.min[i]).product::<f64>() - solid;
    if !quality
        .detail
        .as_ref()
        .is_some_and(|q| q.ok() && (q.volume - fluid).abs() <= 1e-8 * fluid)
    {
        return Err("panel mesh failed closure or analytic fluid volume check".into());
    }
    let mut warnings = plan.warnings();
    warnings.push("A conformal panel grid extends fine wall spacing outside the slot. Corner fill cells are counted as core.".into());
    let candidate = AutoMesh {
        mesh,
        quality,
        snap,
        layers,
        warnings,
        adaptation: Some(Adaptation {
            attempts: 1,
            split_wall_cells: 0,
            relaxation_passes: 0,
        }),
    };
    adaptive::accept(&candidate)?;
    progress.check().map_err(mesh_error)?;
    progress.at(Stage::Check, 1.0);
    Ok(candidate)
}
