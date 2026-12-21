// SPDX-License-Identifier: AGPL-3.0-or-later
//! Experimental one-row refinement. Split only extrudable core hexes.
//! Original labels denote the near daughter. New cells are appended in
//! wall order and no edge on a prism or a boundary is subdivided.
use super::super::safe_geometry;
use super::{
    add, inspect, protected, scale, sub, Cap, Columns, LayerReport, Local, PolyMesh, TARGET,
};
use std::collections::{HashMap, HashSet};

#[derive(Clone, Debug, Default)]
pub struct Refinement {
    pub proposed: usize,
    pub accepted: usize,
    pub trials: usize,
}

type Edge = (usize, usize);
fn edge(a: usize, b: usize) -> Edge {
    (a.min(b), a.max(b))
}
fn edges(v: &[usize]) -> impl Iterator<Item = Edge> + '_ {
    v.iter()
        .copied()
        .zip(v.iter().copied().cycle().skip(1))
        .take(v.len())
}

struct Split {
    near: usize,
    far: usize,
    cell: usize,
    rails: [Edge; 4],
    fraction: f64,
}

fn proposal(m: &PolyMesh, cap: &Cap, fixed: &[bool]) -> Option<Split> {
    let cell = cap.core;
    let fs = m.cell_faces(cell);
    if fs.len() != 6
        || fs
            .iter()
            .any(|&f| f >= m.n_internal_faces() || m.face(f).len() != 4)
    {
        return None;
    }
    let near = cap.face;
    let base = m.face(near);
    let far = fs
        .iter()
        .copied()
        .find(|&f| m.face(f).iter().all(|&p| !fixed[p]))?;
    let end = m.face(far);
    let mut rails = [(0, 0); 4];
    for (i, &a) in base.iter().enumerate() {
        let mut dest = None;
        for &f in fs {
            for (u, v) in edges(m.face(f)) {
                let b = if u == a {
                    v
                } else if v == a {
                    u
                } else {
                    continue;
                };
                if end.contains(&b) && dest.replace(b).is_some_and(|old| old != b) {
                    return None;
                }
            }
        }
        let b = dest?;
        if rails[..i].iter().any(|&(_, q)| q == b) {
            return None;
        }
        rails[i] = (a, b);
    }
    for &f in fs {
        if f == far || f == near {
            continue;
        }
        if edges(m.face(f))
            .filter(|&(a, b)| rails.contains(&(a, b)) || rails.contains(&(b, a)))
            .count()
            != 2
        {
            return None;
        }
    }
    // A mid-edge split keeps the fan centre on a warped side.
    // Allow a shorter first daughter only where the measured deficit
    // requires it. Bound the imbalance between the two daughters.
    let fraction = (cap.ratio(m.cell_centres()) / (TARGET * 1.08)).clamp(0.45, 0.50);
    Some(Split {
        near,
        far,
        cell,
        rails,
        fraction,
    })
}

fn rebuild(m: &PolyMesh, active: &[Split]) -> Result<PolyMesh, &'static str> {
    let mut points = m.points().to_vec();
    // Only key lookups, never hash traversal, choose point/cell IDs.
    let mut inserts = HashMap::new();
    let mut split = HashMap::new();
    for (i, s) in active.iter().enumerate() {
        split.insert(s.cell, (s, m.n_cells() + i));
        for &(a, b) in &s.rails {
            // Neighbours share a single cut at the smaller requested fraction.
            let (id, t) = inserts.entry(edge(a, b)).or_insert_with(|| {
                points.push([0.; 3]);
                (points.len() - 1, 1.0_f64)
            });
            if s.fraction < *t {
                *t = s.fraction;
                points[*id] = add(points[a], scale(sub(points[b], points[a]), *t));
            }
        }
    }
    let mut faces = Vec::with_capacity(m.n_faces() + active.len() * 5);
    let mut owner = Vec::with_capacity(faces.capacity());
    let mut neighbour = Vec::with_capacity(faces.capacity());
    let mut push = |mut poly: Vec<usize>, a: usize, b: usize| {
        if a > b {
            poly.reverse();
        }
        faces.push(poly);
        owner.push(a.min(b));
        neighbour.push(a.max(b));
    };
    for f in 0..m.n_internal_faces() {
        let (a, b) = (m.owner()[f], m.neighbour()[f]);
        let mut v = Vec::with_capacity(m.face(f).len() + 2);
        let mut cuts = [0; 2];
        let mut n = 0;
        for (p, q) in edges(m.face(f)) {
            v.push(p);
            if let Some(&(id, _)) = inserts.get(&edge(p, q)) {
                if n < 2 {
                    cuts[n] = v.len();
                }
                n += 1;
                v.push(id);
            }
        }
        let side = [a, b]
            .into_iter()
            .filter_map(|c| split.get(&c))
            .find(|(s, _)| s.near != f && s.far != f);
        if let Some((s, _)) = side {
            if n != 2 {
                return Err("incompatible side subdivision");
            }
            let [u, w] = cuts;
            let inside = m.face(s.near).contains(&v[u + 1]);
            let child = |c, first| {
                split
                    .get(&c)
                    .map_or(c, |&(_, d)| if inside == first { c } else { d })
            };
            push(v[u..=w].to_vec(), child(a, true), child(b, true));
            v.drain(u + 1..w);
            push(v, child(a, false), child(b, false));
        } else {
            let child = |c| {
                split
                    .get(&c)
                    .map_or(c, |&(s, d)| if s.far == f { d } else { c })
            };
            push(v, child(a), child(b));
        }
    }
    for (i, s) in active.iter().enumerate() {
        let mut ring = s.rails.map(|(p, q)| inserts[&edge(p, q)].0).to_vec();
        if m.owner()[s.near] == s.cell {
            ring.reverse();
        }
        push(ring, s.cell, m.n_cells() + i);
    }
    let mut patches = m.patches().to_vec();
    for patch in &mut patches {
        patch.start += neighbour.len() - m.n_internal_faces();
    }
    for f in m.n_internal_faces()..m.n_faces() {
        faces.push(m.face(f).to_vec());
        owner.push(m.owner()[f]);
    }
    PolyMesh::new(points, faces, owner, neighbour, patches).map_err(|_| "invalid core subdivision")
}

/// Transactional. Every retained cut must improve its own spacing and
/// every affected cell must pass a signed fan test. No solver fields,
/// coupled transforms or zone indices are interpolated.
pub fn refine(
    m: &mut PolyMesh,
    patches: &[String],
    r: &mut LayerReport,
) -> Result<Refinement, &'static str> {
    if !m.cell_zones.is_empty() || !m.face_zones.is_empty() {
        return Err("core sizing requires an unzoned mesh");
    }
    let cols = Columns::trace(m, patches, r).ok_or("expected complete uncoupled prism columns")?;
    let audit = inspect(m);
    if !audit.valid() || !audit.jumps.is_empty() || audit.severe_boundary > 0 {
        return Err("repair geometry and volume jumps before sizing");
    }
    let q = crate::quality::check(m);
    if q.max_non_orthogonality >= 60. || q.max_skewness >= 0.5 || audit.stretched_cells > 0 {
        return Err("core sizing requires a quality-checked input");
    }
    let fixed = protected(m, &cols.locked);
    let mut seen = HashSet::new();
    let mut repeated = HashSet::new();
    for cap in &cols.caps {
        if !seen.insert(cap.core) {
            repeated.insert(cap.core);
        }
    }
    let mut active: Vec<_> = cols
        .caps
        .iter()
        .filter(|cap| !repeated.contains(&cap.core) && cap.ratio(m.cell_centres()) < TARGET)
        .filter_map(|cap| proposal(m, cap, &fixed))
        .collect();
    let mut stats = Refinement {
        proposed: active.len(),
        ..Default::default()
    };
    let before = cols.summary(m.cell_centres());
    for _ in 0..8 {
        if active.is_empty() {
            break;
        }
        stats.trials += 1;
        let trial = rebuild(m, &active)?;
        let near: HashSet<_> = active.iter().map(|s| s.cell).collect();
        let parent = |c: usize| {
            if c < m.n_cells() {
                c
            } else {
                active[c - m.n_cells()].cell
            }
        };
        let mut reject = HashSet::new();
        let mut fringe = HashSet::new();
        let mut mark = |c: usize| {
            let p = parent(c);
            if near.contains(&p) {
                reject.insert(p);
            } else {
                fringe.insert(p);
            }
        };

        for c in 0..trial.n_cells() {
            if c < m.n_cells() && cols.locked[c] {
                if trial.cell_volumes()[c] != m.cell_volumes()[c]
                    || trial.cell_centres()[c] != m.cell_centres()[c]
                {
                    return Err("prism moved");
                }
            } else if near.contains(&parent(c))
                || trial.cell_face_points(c).any(|p| p >= m.n_points())
            {
                if !safe_geometry(
                    &trial,
                    c,
                    trial.points(),
                    trial.face_centres(),
                    trial.face_areas(),
                    trial.cell_centres(),
                    trial.cell_volumes(),
                ) {
                    mark(c);
                }
            }
        }
        for f in 0..trial.n_internal_faces() {
            let (a, b) = (trial.owner()[f], trial.neighbour()[f]);
            let (va, vb) = (trial.cell_volumes()[a], trial.cell_volumes()[b]);
            let (angle, skew) = Local::metrics(
                trial.face_centres()[f],
                trial.face_areas()[f],
                trial.cell_centres()[a],
                trial.cell_centres()[b],
            );
            if !(angle < 60.0
                && skew < 0.5
                && angle <= q.max_non_orthogonality + 1e-9
                && skew <= q.max_skewness + 1e-12
                && va.min(vb) / va.max(vb) >= q.min_volume_change - 1e-12)
            {
                mark(a);
                mark(b);
            }
        }
        for cap in &cols.caps {
            let (old, new) = (cap.ratio(m.cell_centres()), cap.ratio(trial.cell_centres()));
            if !(new.is_finite() && new + 1e-12 >= old.min(TARGET) && new <= old.max(1.0) + 1e-12)
                || (near.contains(&cap.core) && new <= old + 1e-8)
            {
                mark(cap.core);
            }
        }
        // A hanging point also changes the adjacent uncut polygon's
        // face fan. Trace failures back only to cuts touching that point.
        if !reject.is_empty() || !fringe.is_empty() {
            if reject.is_empty() {
                let mut bad_point = vec![false; trial.n_points() - m.n_points()];
                for &c in &fringe {
                    for p in trial.cell_face_points(c).filter(|p| *p >= m.n_points()) {
                        bad_point[p - m.n_points()] = true;
                    }
                }
                for s in &active {
                    if trial
                        .cell_face_points(s.cell)
                        .any(|p| p >= m.n_points() && bad_point[p - m.n_points()])
                    {
                        reject.insert(s.cell);
                    }
                }
            }
            if reject.is_empty() {
                break;
            }
            active.retain(|s| !reject.contains(&s.cell));
            continue;
        }
        let after = super::measure(&trial, patches, r).ok_or("column connectivity changed")?;
        let a = inspect(&trial);
        if !a.valid()
            || !a.jumps.is_empty()
            || a.stretched_cells > 0
            || a.severe_boundary > 0
            || (trial.volume() - m.volume()).abs() > 1e-10 * m.volume()
            || after.below_target >= before.below_target
            || after.min_ratio + 1e-12 < before.min_ratio
        {
            break;
        }
        stats.accepted = active.len();
        r.handoff = Some(after);
        *m = trial;
        return Ok(stats);
    }
    r.handoff = Some(before);
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;
    fn fixture(shear: f64) -> (PolyMesh, LayerReport) {
        let mut m = BlockMesh::new([5, 3, 3], [0.; 3], [5., 3., 3.])
            .build()
            .unwrap();
        let mut pts = m.points().to_vec();
        for p in &mut pts {
            if p[0] == 4. {
                p[1] += shear;
            }
            if p[0] > 0. {
                p[0] -= 0.875;
            }
        }
        m.set_points(pts);
        (
            m,
            LayerReport {
                layers: 1,
                prism_cells: 9,
                ..Default::default()
            },
        )
    }
    #[test]
    fn one_split_keeps_shared_edges_closed_and_prisms_fixed() {
        let (mut m, mut r) = fixture(0.8);
        let before = m.clone();
        let stats = refine(&mut m, &["xmin".into()], &mut r).unwrap();
        assert_eq!((stats.proposed, stats.accepted), (1, 1));
        assert_eq!(r.handoff.unwrap().below_target, 8);
        assert_eq!(m.n_cells(), before.n_cells() + 1);
        assert_eq!(m.n_points(), before.n_points() + 4);
        assert_eq!(m.n_internal_faces(), before.n_internal_faces() + 5);
        assert_eq!(&m.points()[..before.n_points()], before.points());
        for c in 0..m.n_cells() {
            let mut balance = HashMap::new();
            for &f in m.cell_faces(c) {
                for (a, b) in edges(m.face(f)) {
                    let dir = if (a < b) == (m.owner()[f] == c) {
                        1
                    } else {
                        -1
                    };
                    let pair = balance.entry(edge(a, b)).or_insert((0, 0));
                    pair.0 += 1;
                    pair.1 += dir;
                }
            }
            assert!(balance.values().all(|&e| e == (2, 0)));
        }
        assert!(inspect(&m).valid());
    }
    #[test]
    fn coarse_fine_skew_on_a_cartesian_grid_rolls_back() {
        let (mut m, mut r) = fixture(0.);
        let before = m.clone();
        let patches = ["xmin".into()];
        let stats = refine(&mut m, &patches, &mut r).unwrap();
        assert_eq!((stats.proposed, stats.accepted), (1, 0));
        assert_eq!(m.points(), before.points());
        assert!(m.faces().eq(before.faces()));
        assert_eq!(m.owner(), before.owner());
        assert_eq!(m.neighbour(), before.neighbour());
        m.cell_zones.push(crate::Zone {
            name: "keep".into(),
            items: vec![1],
        });
        assert!(refine(&mut m, &patches, &mut r).is_err());
        assert_eq!(m.cell_zones[0].items, [1]);
    }
}
