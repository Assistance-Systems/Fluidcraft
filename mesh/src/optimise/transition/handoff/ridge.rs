// SPDX-License-Identifier: AGPL-3.0-or-later
//! Offset planar columns around a partitioned convex ridge. Only the
//! diagonal retry calls this. The wall can slide in its incident planes,
//! never leave them. Each cap must be traceable along the original edges.
use super::{add, dot, norm, scale, sub, Columns, PolyMesh, V3};
use crate::layers::{LayerReport, LayerSpec};
use std::collections::BTreeMap;

// Bounded candidates calibrated on the extruded wedge. These are
// dimensionless trial values, never a substitute for post-checking.
// Set anew when every thin cell got its centre by one rule (geom.rs):
// 0.29, 0.42 and 1.14 leave a skewness of 0.508 there, over the 0.5
// that is allowed. With these the ridge is no longer the worst place.
const SLIDE: f64 = 0.27;
const LEAN: f64 = 0.72;
const GROW: f64 = 1.25;

#[derive(Default)]
struct Root {
    normals: Vec<V3>,
    slide: Option<V3>,
    lean: Option<V3>,
}

fn set_once(field: &mut Option<V3>, v: V3) -> Result<(), &'static str> {
    if field.is_some_and(|a| norm(sub(a, v)) > 1e-8 * norm(v)) {
        return Err("conflicting ridge directions");
    }
    *field = Some(v);
    Ok(())
}

type Edge = (usize, usize);
fn edges(v: &[usize]) -> impl Iterator<Item = Edge> + '_ {
    v.iter()
        .copied()
        .zip(v.iter().copied().cycle().skip(1))
        .take(v.len())
}

// Shared edge of two quads at the convex tip. The wider strip can
// borrow some of the next panel in its own plane. The narrow strip's
// outer edge leans back towards the ridge as the offset planes diverge.
fn roots(m: &PolyMesh, walls: &[String]) -> Result<BTreeMap<usize, Root>, &'static str> {
    let mut roots = BTreeMap::<usize, Root>::new();
    let mut pair = BTreeMap::new();
    let mut found = false;
    for name in walls {
        for f in m.patch(name).ok_or("missing wall")?.faces() {
            let face = m.face(f);
            let af = m.face_areas()[f];
            let n = scale(af, -1. / norm(af));
            for &p in face {
                let ns = &mut roots.entry(p).or_default().normals;
                if ns.iter().all(|&a| dot(n, a) < 1. - 1e-10) {
                    ns.push(n);
                }
            }
            if face.len() != 4 {
                continue;
            }
            for (i, (p, q)) in edges(face).enumerate() {
                let Some((g, j)) = pair.insert((p.min(q), p.max(q)), (f, i)) else {
                    continue;
                };
                let ag = m.face_areas()[g];
                if dot(af, ag) >= -0.5 * norm(af) * norm(ag) {
                    continue;
                }
                if dot(af, sub(m.face_centres()[g], m.face_centres()[f])) <= 0. {
                    return Err("concave ridge");
                }
                found = true;
                for (u, j, wide) in [(f, i, norm(af) > norm(ag)), (g, j, norm(ag) > norm(af))] {
                    let v = m.face(u);
                    for (a, b) in [(v[j], v[(j + 3) % 4]), (v[(j + 1) % 4], v[(j + 2) % 4])] {
                        let d = sub(m.points()[b], m.points()[a]);
                        let r = roots.get_mut(&b).ok_or("missing column")?;
                        if wide {
                            set_once(&mut r.slide, scale(d, SLIDE))?;
                        } else {
                            set_once(&mut r.lean, scale(d, -LEAN / norm(d)))?;
                        }
                    }
                }
            }
        }
    }
    if !found {
        roots.clear();
    }
    Ok(roots)
}

fn offsets(root: &Root, t: f64, sharp: f64) -> Result<V3, &'static str> {
    let mut d = scale(root.lean.unwrap_or_default(), t);
    for &n in &root.normals {
        if dot(root.slide.unwrap_or_default(), n).abs() > 1e-9 * t
            || root.lean.is_some_and(|v| dot(v, n).abs() > 1e-9)
        {
            return Err("ridge motion would leave a wall plane");
        }
        let mut h = t;
        for &other in &root.normals {
            let cos = dot(n, other);
            if cos < -0.5 && cos > -0.9 && h == t {
                // d·n = d·other = sharp for d parallel to n + other.
                h = sharp / (1. + cos);
            } else if cos.abs() > 1e-9 && cos < 1. - 1e-10 {
                return Err("unsupported plane intersection");
            }
        }
        d = add(d, scale(n, h));
    }
    Ok(d)
}

/// Refit a candidate only. No modified coordinates are installed on error.
pub fn fit(m: &mut PolyMesh, r: &mut LayerReport, spec: &LayerSpec) -> Result<(), &'static str> {
    let roots = roots(m, &spec.patches)?;
    if roots.is_empty() {
        return Ok(());
    }
    if !(spec.first.is_finite()
        && spec.first > 0.
        && spec.ratio.is_finite()
        && spec.ratio >= 1.
        && r.thickness.is_finite()
        && r.thickness > 0.)
        || r.layers != spec.layers
        || r.thinned_points > 0
        || !m.cell_zones.is_empty()
        || !m.face_zones.is_empty()
    {
        return Err("expected full unzoned stack");
    }
    let cols = Columns::trace(m, &spec.patches, r).ok_or("invalid input columns")?;
    let mut xyz = m.points().to_vec();
    for (&p, root) in &roots {
        xyz[p] = add(xyz[p], root.slide.unwrap_or_default());
    }
    let mut assigned = BTreeMap::new();
    for cap in &cols.caps {
        let base = m.face(cap.wall);
        let mut ids = base.to_vec();
        let (mut c, mut f) = (m.owner()[cap.wall], cap.wall);
        let (mut t, mut sharp, mut height) = (0., 0., spec.first);
        for k in 0..spec.layers {
            let top = m
                .cell_faces(c)
                .iter()
                .copied()
                .find(|&g| m.face(g).iter().all(|p| !m.face(f).contains(p)))
                .ok_or("missing ridge cap")?;
            t += height;
            // On the narrow strip, one end follows the regular offset
            // and one the ridge. Target their mean projection while
            // keeping a positive increment on both offset planes.
            sharp += if k == 0 {
                spec.first
            } else {
                (2. * GROW * spec.first - height).clamp(0.1 * spec.first, height)
            };
            for (j, id) in ids.iter_mut().enumerate() {
                let next = m
                    .cell_faces(c)
                    .iter()
                    .flat_map(|&g| edges(m.face(g)))
                    .find_map(|(a, b)| {
                        if a == *id && m.face(top).contains(&b) {
                            Some(b)
                        } else if b == *id && m.face(top).contains(&a) {
                            Some(a)
                        } else {
                            None
                        }
                    })
                    .ok_or("missing ridge edge")?;
                let p = base[j];
                if roots.contains_key(&next)
                    || assigned.insert(next, (p, k)).is_some_and(|a| a != (p, k))
                {
                    return Err("overlapping columns");
                }
                xyz[next] = add(xyz[p], offsets(&roots[&p], t, sharp)?);
                *id = next;
            }
            height *= spec.ratio;
            c = if m.owner()[top] == c {
                m.neighbour()[top]
            } else {
                m.owner()[top]
            };
            f = top;
        }
    }
    let mut trial = m.clone();
    trial.set_points(xyz);
    // Tangential slides can redistribute a patch but may not trim it,
    // spill onto a neighbouring patch or move an external boundary.
    for patch in m.patches() {
        if !spec.patches.contains(&patch.name) {
            if patch.faces().any(|f| {
                m.face(f)
                    .iter()
                    .any(|&p| trial.points()[p] != m.points()[p])
            }) {
                return Err("ridge touched an unselected boundary");
            }
        } else {
            let area = |mesh: &PolyMesh| {
                patch
                    .faces()
                    .map(|f| norm(mesh.face_areas()[f]))
                    .sum::<f64>()
            };
            if (area(&trial) - area(m)).abs() > 1e-9 * area(m) {
                return Err("changed wall area at ridge");
            }
        }
    }
    let mut min_share = 1.0_f64;
    let mut thin_widths = vec![];
    let mut reduced = std::collections::BTreeSet::new();
    for (&id, &(p, k)) in &assigned {
        if k + 1 != spec.layers {
            continue;
        }
        for &n in &roots[&p].normals {
            let share = dot(n, sub(trial.points()[id], trial.points()[p])) / r.thickness;
            if !share.is_finite() || share <= 0. {
                return Err("invalid projected ridge thickness");
            }
            if share < 1.0 - 1e-8 {
                reduced.insert(p);
            }
            min_share = min_share.min(share);
        }
    }
    for cap in &cols.caps {
        let mut f = cap.wall;
        let mut c = trial.owner()[f];
        let mut distance = 0.;
        let n = scale(m.face_areas()[f], -1. / norm(m.face_areas()[f]));
        for k in 0..spec.layers {
            let top = trial
                .cell_faces(c)
                .iter()
                .copied()
                .find(|&g| trial.face(g).iter().all(|p| !trial.face(f).contains(p)))
                .ok_or("missing fitted cap")?;
            let h = dot(n, sub(trial.face_centres()[top], trial.face_centres()[f]));
            if !h.is_finite()
                || (k == 0 && (h / spec.first - 1.).abs() > 1e-6)
                || h < spec.first * (1. - 1e-6)
            {
                return Err("lost projected height at ridge");
            }
            distance += h;
            c = if trial.owner()[top] == c {
                trial.neighbour()[top]
            } else {
                trial.owner()[top]
            };
            f = top;
        }
        if distance < 0.5 * r.thickness {
            thin_widths.push(norm(m.face_areas()[cap.wall]).sqrt());
        }
    }
    for c in 0..trial.n_cells() {
        if trial
            .cell_face_points(c)
            .any(|p| trial.points()[p] != m.points()[p])
            && !super::super::safe_geometry(
                &trial,
                c,
                trial.points(),
                trial.face_centres(),
                trial.face_areas(),
                trial.cell_centres(),
                trial.cell_volumes(),
            )
        {
            return Err("invalid signed pyramid at ridge");
        }
    }
    let handoff = super::measure(&trial, &spec.patches, r).ok_or("invalid fitted columns")?;
    let audit = super::inspect(&trial);
    if !audit.valid()
        || !audit.jumps.is_empty()
        || audit.severe_boundary > 0
        || audit.severe_internal > 0
        || audit.skew_faces > 0
        || audit.stretched_cells > 0
    {
        return Err("ridge failed final mesh quality checks");
    }
    r.handoff = Some(handoff);
    r.min_share = min_share;
    r.thinned_points = reduced.len();
    r.thin_faces = thin_widths.len();
    r.thin_widths = thin_widths;
    *m = trial;
    Ok(())
}
