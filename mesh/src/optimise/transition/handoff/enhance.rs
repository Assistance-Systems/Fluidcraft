// SPDX-License-Identifier: AGPL-3.0-or-later
//! Opt-in correction of the last prism row after core balancing.
//! No cell is removed, and every point at or below the first cap stays put.
use super::{
    add, allowed, dot, face, inspect, norm, row, safe_cell, scale, sub, Cap, Columns, LayerReport,
    Local, PolyMesh, TetCentre, TARGET, V3,
};
use crate::quality::{self, shape};

#[derive(Debug, Default)]
pub struct Changes {
    /// Displaced prism points. The second core pass is counted separately.
    pub moved: usize,
    pub core_moves: usize,
    pub trials: usize,
    pub rejected_faces: usize,
    pub rejected_columns: usize,
    pub rejected_cells: usize,
    pub rejected_meshes: usize,
    pub recovered_area: f64,
}

// Connect each outer vertex to its unique preceding vertex through
// the edges of the last prism. Shared edges are moved once, even when
// the local extrusion is oblique to both incident walls. Ambiguous
// rails or points on another boundary are left in place.
fn proposal(m: &PolyMesh, cols: &Columns, fixed: &[bool], layers: usize) -> Vec<V3> {
    let mut rails = vec![None; m.n_points()];
    let mut ends = vec![None; m.n_points()];
    let mut weak = vec![false; m.n_points()];
    let record = |entry: &mut Option<usize>, p| {
        let saved = entry.get_or_insert(p);
        if *saved != p {
            *saved = usize::MAX;
        }
    };
    for a in &cols.caps {
        let c = if m.owner()[a.face] == a.core {
            m.neighbour()[a.face]
        } else {
            m.owner()[a.face]
        };
        for &p in m.face(a.face) {
            weak[p] |= a.ratio(m.cell_centres()) < TARGET;
            for &f in m.cell_faces(c) {
                if f == a.face || f == a.base {
                    continue;
                }
                let v = m.face(f);
                let Some(i) = v.iter().position(|&q| q == p) else {
                    continue;
                };
                for q in [v[(i + 1) % v.len()], v[(i + v.len() - 1) % v.len()]] {
                    if m.face(a.base).contains(&q) {
                        record(&mut rails[p], q);
                        record(&mut ends[q], p);
                    }
                }
            }
        }
    }
    let mut d = vec![[0.; 3]; m.n_points()];
    for (p, q) in rails.iter().enumerate() {
        let Some(q) = *q else {
            continue;
        };
        if q == usize::MAX
            || ends[q] != Some(p)
            || rails[q].is_some()
            || ends[p].is_some()
            || fixed[p]
            || !weak[p]
        {
            continue;
        }
        // Bounded trial fractions calibrated on the plate and ridge fixtures.
        // With only two layers the inner cap is the protected first layer.
        let rail = sub(m.points()[p], m.points()[q]);
        let step = scale(rail, 0.24);
        if layers >= 3 && !fixed[q] {
            d[p] = scale(step, 0.45);
            d[q] = scale(step, 0.45 - 1.);
        } else {
            d[p] = step;
        }
    }
    d
}

// Re-evaluate the moved cap, including the normal and last increment.
// Both opposing caps see the same updated core centre.
fn column_ok(l: &Local<'_>, a: &Cap) -> bool {
    let f = a.face;
    let v = l.fa[f];
    let sign = if l.m.owner()[f] == a.core { -1. } else { 1. };
    let n = scale(v, sign / norm(v));
    let last = dot(n, sub(l.fc[f], l.fc[a.base]));
    let core = 2. * dot(n, sub(l.cc[a.core], l.fc[f]));
    let old = a.ratio(l.m.cell_centres());
    let ratio = last / core;
    let wall = l.m.face_areas()[a.wall];
    let advance = dot(sub(l.fc[f], a.centre), scale(wall, -1. / norm(wall)));
    // Do not buy a better last increment by collapsing the preceding
    // prism. Measure relative to its original outward normal.
    let c = if l.m.owner()[f] == a.core {
        l.m.neighbour()[f]
    } else {
        l.m.owner()[f]
    };
    let b = a.base;
    let prev = if l.m.owner()[b] == c {
        l.m.neighbour()[b]
    } else {
        l.m.owner()[b]
    };
    let Some(&lower) =
        l.m.cell_faces(prev)
            .iter()
            .find(|&&g| l.m.face(g).iter().all(|p| !l.m.face(b).contains(p)))
    else {
        return false;
    };
    let sign = if l.m.owner()[b] == prev { 1. } else { -1. };
    let normal = scale(l.m.face_areas()[b], sign);
    let old_step = dot(
        normal,
        sub(l.m.face_centres()[b], l.m.face_centres()[lower]),
    );
    let step = dot(normal, sub(l.fc[b], l.fc[lower]));
    old_step.is_finite()
        && old_step > 0.
        && step >= 0.8 * old_step
        && advance >= -1e-10 * a.last
        && last >= 0.99 * a.last
        && last <= 1.25 * a.last
        && core >= 0.8 * a.height(l.m.cell_centres())
        && ratio >= old.min(TARGET)
        && ratio <= old.max(1.)
}

fn shape_ok(old: shape::Shape, new: shape::Shape) -> bool {
    // Avoid creating deeply folded faces even when centre metrics look good.
    new.warpage_deg <= old.warpage_deg.max(12.) + 1e-9
        && new.concavity <= old.concavity.max(0.01) + 1e-12
        && new.non_ortho_deg <= old.non_ortho_deg.max(60.) + 1e-9
}

// Balancing can move points outside the prism proposal. Check their
// incident cells against the original mesh and keep the unsmoothed
// candidate if the second pass spends too much of the available gap.
fn core_ok(l: &Local<'_>, balanced: &PolyMesh, cols: &Columns, new: &Columns) -> bool {
    let m = l.m;
    if (balanced.volume() - m.volume()).abs() > 1e-10 * m.volume()
        || !cols
            .caps
            .iter()
            .zip(&new.caps)
            .all(|(a, b)| b.height(balanced.cell_centres()) >= 0.8 * a.height(m.cell_centres()))
    {
        return false;
    }
    let mut checked = vec![false; m.n_cells()];
    for (p, (&a, &b)) in l.pts.iter().zip(balanced.points()).enumerate() {
        if a == b {
            continue;
        }
        for &c in row(&l.pc, p) {
            if !checked[c] && !shape_ok(shape::cell(m, c), shape::cell(balanced, c)) {
                return false;
            }
            checked[c] = true;
        }
    }
    true
}

/// Apply to a valid, complete uncoupled mesh before allocating fields.
/// The layer report's construction estimates refer to original extrusion.
/// Use profile::examine to measure the final thickness at each face.
pub fn extend(
    m: &mut PolyMesh,
    patches: &[String],
    r: &mut LayerReport,
) -> Result<Changes, &'static str> {
    let mut fixed = vec![false; m.n_points()];
    for f in m.n_internal_faces()..m.n_faces() {
        for &p in m.face(f) {
            fixed[p] = true;
        }
    }
    let cols = Columns::visit(m, patches, r, |_, k, _, top| {
        if k == 0 || k + 2 < r.layers {
            for &p in m.face(top) {
                fixed[p] = true;
            }
        }
    })
    .ok_or("expected complete uncoupled prism columns")?;
    let mut stats = Changes::default();
    let before = cols.summary(m.cell_centres());
    if before.below_target == 0 || r.layers < 2 {
        r.handoff = Some(before);
        return Ok(stats);
    }
    let audit = inspect(m);
    let q = quality::check(m);
    if !audit.valid()
        || !audit.jumps.is_empty()
        || audit.stretched_cells > 0
        || audit.severe_boundary > 0
        || q.max_non_orthogonality >= 60.
        || q.max_skewness >= 0.5
    {
        return Err("repair mesh quality before adjusting the outer prisms");
    }
    let d = proposal(m, &cols, &fixed, r.layers);
    let points: Vec<_> = (0..d.len()).filter(|&p| norm(d[p]) > 0.).collect();
    if points.is_empty() {
        r.handoff = Some(before);
        return Ok(stats);
    }
    let mut l = Local::with(m, TetCentre::Mesh);
    let mut cells: Vec<_> = points
        .iter()
        .flat_map(|&p| row(&l.pc, p).iter().copied())
        .collect();
    cells.sort_unstable();
    cells.dedup();
    let mut faces: Vec<_> = cells
        .iter()
        .flat_map(|&c| m.cell_faces(c).iter().copied())
        .collect();
    faces.sort_unstable();
    faces.dedup();
    let initial: Vec<_> = faces.iter().map(|&f| face(&l, f)).collect();
    let shapes: Vec<_> = cells.iter().map(|&c| shape::cell(m, c)).collect();
    let mut best = None;
    for factor in [0.5, 0.75, 1.] {
        stats.trials += 1;
        for &p in &points {
            l.apply(p, add(m.points()[p], scale(d[p], factor)));
        }
        // A local refusal must not discard independent changes elsewhere.
        // Recheck neighbours after each rollback, including unchanged faces.
        let mut trial = m.clone();
        let mut clean = false;
        for _ in 0..10 {
            let mut blocked = Vec::new();
            for a in &cols.caps {
                if !column_ok(&l, a) {
                    stats.rejected_columns += 1;
                    blocked.extend(m.neighbour().get(a.face).copied());
                    blocked.push(m.owner()[a.face]);
                }
            }
            for (&f, &old) in faces.iter().zip(&initial) {
                let b = face(&l, f);
                let o = m.owner()[f];
                let other = m.neighbour().get(f);
                if !allowed(old, b)
                    || !other.is_none_or(|&n| {
                        let (u, v) = (l.cv[o], l.cv[n]);
                        b.skew <= q.max_skewness + 1e-12
                            && b.angle <= q.max_non_orthogonality + 1e-9
                            && u.min(v) + 1e-13 * u.max(v) >= q.min_volume_change * u.max(v)
                    })
                {
                    stats.rejected_faces += 1;
                    blocked.push(o);
                    blocked.extend(other.copied());
                }
            }
            for &c in &cells {
                if !safe_cell(&l, c) {
                    stats.rejected_cells += 1;
                    blocked.push(c);
                }
            }
            if blocked.is_empty() {
                trial.set_points(l.pts.clone());
                for (&c, &a) in cells.iter().zip(&shapes) {
                    if !shape_ok(a, shape::cell(&trial, c)) {
                        stats.rejected_cells += 1;
                        blocked.push(c);
                    }
                }
            }
            if blocked.is_empty() {
                clean = true;
                break;
            }
            let mut changed = false;
            for c in blocked {
                for p in m.cell_face_points(c) {
                    if l.pts[p] != m.points()[p] {
                        l.apply(p, m.points()[p]);
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        if !clean {
            stats.rejected_meshes += 1;
            continue;
        }
        let moved = points
            .iter()
            .filter(|&&p| l.pts[p] != m.points()[p])
            .count();
        if moved == 0 {
            continue;
        }

        if trial.cell_centres() != l.cc || trial.cell_volumes() != l.cv {
            return Err("outer prism geometry disagrees after rebuild");
        }
        let check = inspect(&trial);
        if !check.valid()
            || !check.jumps.is_empty()
            || check.severe_boundary > 0
            || check.stretched_cells > 0
            || (trial.volume() - q.volume).abs() > 1e-10 * q.volume
        {
            stats.rejected_meshes += 1;
            continue;
        }
        let new = Columns::trace(&trial, patches, r).ok_or("lost complete columns")?;
        // Compare complete trials. Prefer the smallest prism change when
        // an additional free-core pass can close the remaining gaps.
        let mut core_moves = 0;
        if new.summary(trial.cell_centres()).below_target > 0 {
            let mut balanced = trial.clone();
            if let Ok(core) = super::balance(&mut balanced, patches, &mut r.clone(), 5) {
                if core.moves > 0 {
                    if core_ok(&l, &balanced, &cols, &new) {
                        core_moves = core.moves;
                        trial = balanced;
                    } else {
                        stats.rejected_meshes += 1;
                    }
                }
            } else {
                stats.rejected_meshes += 1;
            }
        }
        let after = new.summary(trial.cell_centres());
        if after.below_target >= before.below_target || after.min_ratio < before.min_ratio {
            continue;
        }
        let area: f64 = cols
            .caps
            .iter()
            .zip(&new.caps)
            .filter(|(a, b)| {
                a.ratio(m.cell_centres()) < TARGET && b.ratio(trial.cell_centres()) >= TARGET
            })
            .map(|(a, _)| norm(m.face_areas()[a.wall]))
            .sum();
        if area > stats.recovered_area && moved > 0 {
            stats.recovered_area = area;
            stats.moved = moved;
            stats.core_moves = core_moves;
            best = Some((trial, after));
            if after.below_target == 0 {
                break;
            }
        }
    }
    if let Some((trial, after)) = best {
        *m = trial;
        r.handoff = Some(after);
    } else {
        r.handoff = Some(before);
    }
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::super::{measure, profile::examine};
    use super::*;
    use crate::block::BlockMesh;

    // Two uniform stacks share one core across the gap. The far end
    // of the inlet is skewed to leave some angular margin for grading.
    fn slot() -> (PolyMesh, LayerReport, [String; 2]) {
        let mut m = BlockMesh::new([5, 8, 8], [0.; 3], [5., 8., 8.])
            .build()
            .unwrap();
        let mut pts = m.points().to_vec();
        for p in &mut pts {
            p[0] = [0., 0.14, 0.32, 1.32, 1.5, 1.64][p[0].round() as usize];
            if p[1] > 7.5 && p[0] < 0.01 {
                p[1] += 0.05;
            }
        }
        m.set_points(pts);
        let r = LayerReport {
            layers: 2,
            prism_cells: 256,
            thickness: 0.32,
            ..Default::default()
        };
        (m, r, ["xmin".into(), "xmax".into()])
    }

    #[test]
    fn a_later_core_pass_cannot_exceed_the_height_budget() {
        let m = BlockMesh::new([4, 1, 1], [0.; 3], [4., 1., 1.])
            .build()
            .unwrap();
        let r = LayerReport {
            layers: 2,
            prism_cells: 2,
            ..Default::default()
        };
        let cols = Columns::trace(&m, &["xmin".into()], &r).unwrap();
        let mut candidate = m.clone();
        let mut pts = m.points().to_vec();
        for p in &mut pts {
            if p[0] == 3. {
                p[0] = 2.6;
            }
        }
        candidate.set_points(pts);
        let local = Local::with(&m, TetCentre::Mesh);
        assert!(core_ok(&local, &m, &cols, &cols));
        assert!(!core_ok(&local, &candidate, &cols, &cols));
    }

    #[test]
    fn extends_both_sides_of_a_locked_gap() {
        let (mut m, mut r, walls) = slot();
        let before = examine(&m, &walls, &r).unwrap();
        assert!(before.iter().all(|a| a.locked && a.weak()));
        let old = m.clone();
        let stats = extend(&mut m, &walls, &mut r).unwrap();
        assert!(stats.moved > 0 && stats.recovered_area > 0., "{stats:?}");
        for (&a, &b) in old.points().iter().zip(m.points()) {
            if a[0] != 0.32 && a[0] != 1.32 || a[1] == 0. || a[1] >= 8. || a[2] == 0. || a[2] == 8.
            {
                assert_eq!(a, b);
            }
        }
        assert_eq!(r.handoff, measure(&m, &walls, &r));
        let after = examine(&m, &walls, &r).unwrap();
        for (a, b) in before.iter().zip(&after) {
            assert_eq!((a.wall, a.first), (b.wall, b.first));
            assert!(b.ratio >= a.ratio && b.thickness + 1e-12 >= a.thickness);
        }
        for patch in &walls {
            let range = m.patch(patch).unwrap().faces();
            assert!(after.iter().any(|a| range.contains(&a.wall) && !a.weak()));
        }
    }

    #[test]
    fn incomplete_input_is_atomic_and_a_single_layer_never_moves() {
        let (mut m, mut r, walls) = slot();
        let old = m.points().to_vec();
        let saved = r.clone();
        assert!(extend(&mut m, &walls[..1], &mut r).is_err());
        assert_eq!(r, saved);
        r.layers = 1;
        r.prism_cells /= 2;
        assert_eq!(extend(&mut m, &walls, &mut r).unwrap().moved, 0);
        assert_eq!(m.points(), old);
    }
}
