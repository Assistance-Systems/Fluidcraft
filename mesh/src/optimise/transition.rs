// SPDX-License-Identifier: AGPL-3.0-or-later
//! Experimental local volume grading. Separate from angle optimisation and
//! never called by the default generator. Only for uncoupled meshes.
//!
//! Quality-gated local moves follow the general principle of L. Freitag,
//! "On combining Laplacian and optimization-based mesh smoothing" (1997).
//! The normal and radial trials below target a specific FV volume jump.
pub mod handoff;

use super::{row, Local, TetCentre};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::quality::audit::{inspect, jump, Jump};
use crate::quality::{MAX_ASPECT_RATIO, MAX_SKEWNESS};
use crate::PolyMesh;

#[derive(Debug, Default)]
pub struct Report {
    pub moves: usize,
    pub trials: usize,
    pub sweeps: usize,
    pub locked_pairs: usize,
}

/// Protect global boundaries and every vertex of every frozen cell, including
/// the interface with the core. The caller supplies the complete prism mask.
fn protected(m: &PolyMesh, frozen: &[bool]) -> Vec<bool> {
    let mut fixed = vec![false; m.n_points()];
    for f in m.n_internal_faces()..m.n_faces() {
        for &p in m.face(f) {
            fixed[p] = true;
        }
    }
    for (c, &lock) in frozen.iter().enumerate() {
        if lock {
            for p in m.cell_face_points(c) {
                fixed[p] = true;
            }
        }
    }
    fixed
}

// Conservative on concavities. Require positive signed pyramids down to
// individual triangles of the mesh's face fan for each changed cell.
fn safe_cell(l: &Local<'_>, c: usize) -> bool {
    safe_geometry(l.m, c, &l.pts, &l.fc, &l.fa, &l.cc, &l.cv)
}

// Full topology trials already have rebuilt geometry and need no move
// cache or point-to-cell adjacency tables.
fn safe_geometry(
    m: &PolyMesh,
    c: usize,
    pts: &[crate::V3],
    fc: &[crate::V3],
    fa: &[crate::V3],
    cc: &[crate::V3],
    cv: &[f64],
) -> bool {
    if !cv[c].is_finite() || cv[c] <= 0.0 || !cc[c].iter().all(|x| x.is_finite()) {
        return false;
    }
    let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
    let mut sum = [0.0; 3];
    let mut total = 0.0;
    for &f in m.cell_faces(c) {
        let outward = if m.owner()[f] == c { 1.0 } else { -1.0 };
        let s = scale(fa[f], outward);
        let a = norm(s);
        let h = dot(s, sub(fc[f], cc[c])) / a;
        if !h.is_finite() || h <= 0.0 {
            return false;
        }
        sum = add(sum, s);
        total += a;
        lo = lo.min(h);
        hi = hi.max(h);
        let ring = m.face(f);
        let mid = scale(
            ring.iter().fold([0.0; 3], |x, &p| add(x, pts[p])),
            1.0 / ring.len() as f64,
        );
        for (i, &p) in ring.iter().enumerate() {
            let q = ring[(i + 1) % ring.len()];
            let t = cross(sub(pts[p], mid), sub(pts[q], mid));
            let v = outward * dot(t, sub(mid, cc[c]));
            let alignment = dot(t, fa[f]);
            if !v.is_finite() || v <= 0.0 || !alignment.is_finite() || alignment <= 0.0 {
                return false;
            }
            let d = norm(sub(pts[p], cc[c]));
            lo = lo.min(d);
            hi = hi.max(d);
        }
    }
    norm(sum) < 1e-6 * total && lo > 0.0 && hi / lo <= MAX_ASPECT_RATIO
}

#[derive(Clone, Copy)]
struct Face {
    angle: f64,
    skew: f64,
    jump: Option<Jump>,
}

fn face(l: &Local<'_>, f: usize) -> Face {
    let o = l.cc[l.m.owner()[f]];
    let n = l.m.neighbour().get(f).map(|&c| l.cc[c]);
    let (angle, skew) = Local::metrics(l.fc[f], l.fa[f], o, n.unwrap_or(l.fc[f]));
    Face {
        angle,
        skew,
        jump: n.and_then(|_| jump(l.m, &l.cv, f)),
    }
}

// The 60 degree trial removed the jumps but raised the sphere's peak
// angle. Keep some margin, without worsening faces already above it.
const MOVE_ANGLE: f64 = 50.0;

fn allowed(old: Face, new: Face) -> bool {
    if !new.angle.is_finite()
        || new.angle >= 90.0
        || new.angle > old.angle.max(MOVE_ANGLE)
        || !new.skew.is_finite()
        || new.skew > old.skew.max(MAX_SKEWNESS)
    {
        return false;
    }
    match (old.jump, new.jump) {
        (_, None) => true,
        (Some(a), Some(b)) => a.small == b.small && b.ratio >= a.ratio,
        (None, Some(_)) => false,
    }
}

fn try_point(l: &mut Local<'_>, p: usize, j: Jump, report: &mut Report) -> bool {
    let x = l.pts[p];
    let faces = l.faces_around(p);
    let old: Vec<_> = faces.iter().map(|&f| face(l, f)).collect();
    let centre = l.fc[j.face];
    let s = l.fa[j.face];
    let normal = scale(s, 1.0 / norm(s));
    let on_face = l.m.face(j.face).contains(&p);
    // Move an interface into the large cell, or contract that cell from
    // its far side. A small cell's back points should move away instead.
    let into_large = if l.m.owner()[j.face] == j.small {
        1.0
    } else {
        -1.0
    };
    let in_large = row(&l.pc, p).contains(&j.large);
    let sign = if on_face || in_large { 1.0 } else { -1.0 };
    let radial = if on_face {
        scale(normal, into_large * l.cv[j.large].cbrt())
    } else {
        scale(sub(centre, x), sign)
    };
    let axial = scale(normal, dot(radial, normal));
    let mut best = x;
    let mut score = j.ratio;
    for direction in [axial, radial] {
        if norm(direction) == 0.0 {
            continue;
        }
        for factor in [0.35, 0.175, 0.0875, 0.04375, 0.021875, 0.0109375] {
            let trial = add(x, scale(direction, factor));
            report.trials += 1;
            l.apply(p, trial);
            let ratio = l.cv[j.small] / l.cv[j.large];
            if ratio <= score || ratio > 1.0 || !ratio.is_finite() {
                continue;
            }
            // Check all faces of all changed cells, even faces with no
            // moved vertex. Their centre-to-centre vectors have changed.
            if row(&l.pc, p).iter().all(|&c| safe_cell(l, c))
                && faces
                    .iter()
                    .zip(&old)
                    .all(|(&f, &before)| allowed(before, face(l, f)))
            {
                best = trial;
                score = ratio;
                break;
            }
        }
        if axial == radial {
            break;
        }
    }
    l.apply(p, best);
    best != x
}

/// Check every violating pair, worst first. A trial must improve its pair
/// without creating a new jump or worsening any other failing pair.
pub fn smooth(
    m: &PolyMesh,
    frozen: &[bool],
    sweeps: usize,
) -> Result<(PolyMesh, Report), &'static str> {
    if m.coupled().is_some() || frozen.len() != m.n_cells() {
        return Err("expected an uncoupled mesh and one lock flag per cell");
    }
    let a = inspect(m);
    if !a.valid() {
        return Err("invalid mesh geometry before smoothing");
    }
    let mut report = Report::default();
    if a.jumps.is_empty() || sweeps == 0 {
        return Ok((m.clone(), report));
    }
    let fixed = protected(m, frozen);
    let mut pairs = a.jumps;
    let mut l = Local::with(m, TetCentre::Mesh);
    for sweep in 0..sweeps {
        pairs.sort_unstable_by(|a, b| a.ratio.total_cmp(&b.ratio).then(a.face.cmp(&b.face)));
        let prior = report.moves;
        report.sweeps += 1;
        for pair in &mut pairs {
            let f = pair.face;
            let Some(j) = jump(m, &l.cv, f) else { continue };
            let mut points: Vec<_> = m
                .cell_face_points(j.large)
                .chain(m.cell_face_points(j.small))
                .filter(|&p| !fixed[p])
                .collect();
            points.sort_unstable();
            points.dedup();
            if points.is_empty() && sweep == 0 {
                report.locked_pairs += 1;
            }
            for p in points {
                let Some(current) = jump(m, &l.cv, f) else {
                    break;
                };
                if try_point(&mut l, p, current, &mut report) {
                    report.moves += 1;
                }
            }
            pair.ratio = l.cv[j.small] / l.cv[j.large];
        }
        if prior == report.moves || pairs.iter().all(|j| jump(m, &l.cv, j.face).is_none()) {
            break;
        }
    }
    let mut result = m.clone();
    result.set_points(l.pts);
    if result.cell_volumes() != l.cv || result.cell_centres() != l.cc || !inspect(&result).valid() {
        return Err("full geometry check disagrees with local trials");
    }
    Ok((result, report))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;

    fn graded() -> (PolyMesh, Vec<bool>) {
        let mut m = BlockMesh::new([3, 2, 2], [0.0; 3], [3.0, 2.0, 2.0])
            .build()
            .unwrap();
        let mut pts = m.points().to_vec();
        for p in &mut pts {
            p[0] = [0.0, 0.0099, 1.0099, 2.0099][p[0].round() as usize];
        }
        m.set_points(pts);
        let frozen = m.cell_centres().iter().map(|p| p[0] < 0.0099).collect();
        (m, frozen)
    }

    #[test]
    fn fixed_slab_and_boundaries_survive_core_grading() {
        let (m, frozen) = graded();
        assert_eq!(inspect(&m).jumps.len(), 4);
        let (out, r) = smooth(&m, &frozen, 3).unwrap();
        assert!(r.moves > 0 && inspect(&out).jumps.is_empty(), "{r:?}");
        assert!(inspect(&out).valid());
        assert!(out.faces().eq(m.faces()));
        for (p, locked) in protected(&m, &frozen).into_iter().enumerate() {
            if locked {
                assert_eq!(m.points()[p], out.points()[p]);
            }
        }
    }

    #[test]
    fn fully_frozen_or_invalid_is_never_moved() {
        let (mut m, frozen) = graded();
        let (out, r) = smooth(&m, &vec![true; m.n_cells()], 5).unwrap();
        assert_eq!(r.locked_pairs, 4);
        assert_eq!(out.points(), m.points());
        assert!(smooth(&m, &[], 5).is_err());
        let mut pts = m.points().to_vec();
        for p in &mut pts {
            p[0] = 0.0;
        }
        m.set_points(pts);
        assert!(smooth(&m, &frozen, 5).is_err());
    }

    #[test]
    fn a_better_pair_cannot_pay_for_a_new_failure() {
        let good = Face {
            angle: 30.0,
            skew: 0.1,
            jump: None,
        };
        let bad = Face {
            jump: Some(Jump {
                face: 0,
                small: 1,
                large: 0,
                ratio: 0.009,
            }),
            ..good
        };
        assert!(allowed(bad, good));
        assert!(!allowed(good, bad));
        assert!(!allowed(
            bad,
            Face {
                angle: 61.0,
                ..good
            }
        ));
        assert!(!allowed(
            bad,
            Face {
                skew: 0.501,
                ..good
            }
        ));
        assert!(!allowed(
            bad,
            Face {
                angle: f64::NAN,
                ..good
            }
        ));
        assert!(!allowed(
            bad,
            Face {
                angle: 175.0,
                ..good
            }
        ));
    }
}
