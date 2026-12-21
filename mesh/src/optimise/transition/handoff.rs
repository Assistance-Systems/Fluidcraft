// SPDX-License-Identifier: AGPL-3.0-or-later
//! Measure the actual last-prism/core spacing after extrusion. No assumptions
//! about cell numbering, face orientation or a uniform push of the core.
use super::{allowed, face, protected, row, safe_cell, Local, Report, TetCentre};
use crate::geom::{add, dot, norm, scale, sub};
use crate::layers::{Handoff, LayerReport};
use crate::quality::audit::inspect;
use crate::{PolyMesh, V3};

mod balance;
pub use balance::{balance, balance_selected};
pub mod enhance;
pub mod profile;
pub mod ridge;
pub mod sizing;

const TARGET: f64 = 0.2;

struct Cap {
    face: usize,
    base: usize,
    wall: usize,
    core: usize,
    centre: V3,
    normal: V3,
    last: f64,
}

impl Cap {
    fn height(&self, centres: &[V3]) -> f64 {
        2.0 * dot(self.normal, sub(centres[self.core], self.centre))
    }
    fn ratio(&self, centres: &[V3]) -> f64 {
        self.last / self.height(centres)
    }
}

struct Columns {
    locked: Vec<bool>,
    caps: Vec<Cap>,
}

impl Columns {
    fn trace(m: &PolyMesh, patches: &[String], r: &LayerReport) -> Option<Self> {
        Self::visit(m, patches, r, |_, _, _, _| {})
    }

    fn visit(
        m: &PolyMesh,
        patches: &[String],
        r: &LayerReport,
        mut visit: impl FnMut(usize, usize, usize, usize),
    ) -> Option<Self> {
        if m.coupled().is_some()
            || r.layers == 0
            || r.unlayered_faces != 0
            || r.prism_cells == 0
            || r.prism_cells > m.n_cells()
        {
            return None;
        }
        let mut locked = vec![false; m.n_cells()];
        let mut caps = Vec::with_capacity(r.prism_cells / r.layers);
        for patch in patches {
            let patch = m.patch(patch)?;
            if patch.len == 0 {
                return None;
            }
            for wall in patch.faces() {
                let (mut bottom, mut c) = (wall, m.owner()[wall]);
                for k in 0..r.layers {
                    if locked[c] {
                        return None;
                    }
                    locked[c] = true;
                    let mut opposite = m
                        .cell_faces(c)
                        .iter()
                        .copied()
                        .filter(|&g| m.face(g).iter().all(|p| !m.face(bottom).contains(p)));
                    let top = opposite.next()?;
                    if opposite.next().is_some()
                        || m.face(top).len() != m.face(bottom).len()
                        || top >= m.n_internal_faces()
                    {
                        return None;
                    }
                    let (next, sign) = if m.owner()[top] == c {
                        (m.neighbour()[top], 1.0)
                    } else {
                        (m.owner()[top], -1.0)
                    };
                    visit(wall, k, c, top);
                    if k + 1 == r.layers {
                        let area = m.face_areas()[top];
                        let normal = scale(area, sign / norm(area));
                        let centre = m.face_centres()[top];
                        let last = dot(normal, sub(centre, m.face_centres()[bottom]));
                        let cap = Cap {
                            face: top,
                            base: bottom,
                            wall,
                            core: next,
                            normal,
                            centre,
                            last,
                        };
                        let ratio = cap.ratio(m.cell_centres());
                        if !(last > 0.0 && ratio.is_finite() && ratio > 0.0) {
                            return None;
                        }
                        caps.push(cap);
                    }
                    c = next;
                    bottom = top;
                }
            }
        }
        if caps.len().checked_mul(r.layers)? != r.prism_cells
            || caps.iter().any(|cap| locked[cap.core])
        {
            return None;
        }
        Some(Self { locked, caps })
    }

    fn summary(&self, centres: &[V3]) -> Handoff {
        let mut a = Handoff {
            columns: self.caps.len(),
            below_target: 0,
            min_ratio: f64::INFINITY,
            worst_wall: 0,
            last_height: 0.0,
            core_height: 0.0,
        };
        for cap in &self.caps {
            let ratio = cap.ratio(centres);
            a.below_target += usize::from(ratio < TARGET);
            if ratio < a.min_ratio {
                a.min_ratio = ratio;
                a.worst_wall = cap.wall;
                a.last_height = cap.last;
                a.core_height = cap.height(centres);
            }
        }
        a
    }
}

/// Only measure complete stacks. Never label a convenient subset as full coverage.
pub fn measure(m: &PolyMesh, patches: &[String], r: &LayerReport) -> Option<Handoff> {
    Some(Columns::trace(m, patches, r)?.summary(m.cell_centres()))
}

/// Contract the first row of core cells from their free side. A core can
/// touch several caps. Check each affected cap, not just the global minimum.
pub fn grade(
    m: &mut PolyMesh,
    patches: &[String],
    r: &mut LayerReport,
    sweeps: usize,
) -> Result<Report, &'static str> {
    let cols = Columns::trace(m, patches, r).ok_or("expected complete uncoupled prism columns")?;
    let audit = inspect(m);
    if !audit.valid() || !audit.jumps.is_empty() {
        return Err("repair geometry and volume jumps before grading");
    }
    // Do not spend the margin above the volume-jump threshold on a
    // smoother cap. Retain the original mesh's minimum internal ratio.
    let ratio = |f: usize, v: &[f64]| {
        let (a, b) = (v[m.owner()[f]], v[m.neighbour()[f]]);
        a.min(b) / a.max(b)
    };
    let floor = (0..m.n_internal_faces())
        .map(|f| ratio(f, m.cell_volumes()))
        .fold(1.0, f64::min);
    let mut report = Report::default();
    let before = cols.summary(m.cell_centres());
    if sweeps == 0 || before.below_target == 0 {
        r.handoff = Some(before);
        return Ok(report);
    }
    let fixed = protected(m, &cols.locked);
    let mut points = Vec::new();
    for cap in &cols.caps {
        if cap.ratio(m.cell_centres()) >= TARGET {
            continue;
        }
        let n = points.len();
        points.extend(m.cell_face_points(cap.core).filter(|&p| !fixed[p]));
        report.locked_pairs += usize::from(points.len() == n);
    }
    points.sort_unstable();
    points.dedup();
    let mut caps = cols.caps.iter().collect::<Vec<_>>();
    caps.sort_unstable_by_key(|a| (a.core, a.wall));
    let mut local = Local::with(m, TetCentre::Mesh);
    for _ in 0..sweeps {
        report.sweeps += 1;
        let prior = report.moves;
        for &p in &points {
            let cells = row(&local.pc, p);
            let affected: Vec<_> = cells
                .iter()
                .flat_map(|&c| {
                    let start = caps.partition_point(|a| a.core < c);
                    caps[start..]
                        .iter()
                        .copied()
                        .take_while(move |a| a.core == c)
                })
                .collect();
            let mut count = 0;
            let mut delta = [0.0; 3];
            for cap in &affected {
                let h = cap.height(&local.cc);
                if h > cap.last / TARGET {
                    // Aim a little past the threshold to avoid asymptotic misses.
                    let distance = (h - cap.last / 0.205).min(0.35 * h);
                    delta = add(delta, scale(cap.normal, -distance));
                    count += 1;
                }
            }
            if count == 0 {
                continue;
            }
            let old_ratios: Vec<_> = affected.iter().map(|c| c.ratio(&local.cc)).collect();
            let x = local.pts[p];
            let faces = local.faces_around(p);
            let old: Vec<_> = faces.iter().map(|&f| face(&local, f)).collect();
            let mut moved = false;
            for t in [1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125] {
                report.trials += 1;
                local.apply(p, add(x, scale(delta, t / count as f64)));
                let mut improved = false;
                if affected.iter().zip(&old_ratios).all(|(c, &a)| {
                    let b = c.ratio(&local.cc);
                    improved |= a < TARGET && b > a + 1e-10;
                    b.is_finite() && b >= a.min(TARGET) && b <= a.max(1.0)
                }) && improved
                    && faces.iter().zip(&old).all(|(&f, &a)| {
                        let b = face(&local, f);
                        b.skew <= a.skew.max(0.49)
                            && allowed(a, b)
                            && (f >= m.n_internal_faces() || ratio(f, &local.cv) >= floor)
                    })
                    && row(&local.pc, p).iter().all(|&c| safe_cell(&local, c))
                {
                    report.moves += 1;
                    moved = true;
                    break;
                }
            }
            if !moved {
                local.apply(p, x);
            }
        }
        if report.moves == prior {
            break;
        }
    }
    if report.moves == 0 {
        r.handoff = Some(before);
        return Ok(report);
    }
    let mut result = m.clone();
    result.set_points(local.pts);
    if result.cell_volumes() != local.cv || result.cell_centres() != local.cc {
        return Err("local and rebuilt core geometry disagree");
    }
    let check = inspect(&result);
    if !check.valid()
        || !check.jumps.is_empty()
        || cols
            .caps
            .iter()
            .any(|a| a.ratio(result.cell_centres()) < a.ratio(m.cell_centres()).min(TARGET))
    {
        return Err("failed final handoff check");
    }
    r.handoff = Some(cols.summary(result.cell_centres()));
    *m = result;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;

    // A structured fixture also checks cap orientation when walking from xmax.
    fn fixture(nx: usize) -> (PolyMesh, LayerReport) {
        let mut m = BlockMesh::new([nx, 2, 2], [0.0; 3], [nx as f64, 2.0, 2.0])
            .build()
            .unwrap();
        let mut pts = m.points().to_vec();
        for x in &mut pts {
            if x[0] == 1.0 {
                x[0] = 0.125;
            }
            if x[0] == 2.0 {
                x[0] = 1.125;
            }
            if x[0] == 3.0 {
                x[0] = 2.125;
            }
        }
        m.set_points(pts);
        (
            m,
            LayerReport {
                layers: 1,
                prism_cells: 4,
                ..Default::default()
            },
        )
    }

    #[test]
    fn cap_normal_spacing_and_fixed_walls() {
        let (mut m, mut r) = fixture(3);
        let patches = ["xmin".to_string()];
        let a = measure(&m, &patches, &r).unwrap();
        assert_eq!((a.columns, a.below_target), (4, 4));
        assert!((a.min_ratio - 0.125).abs() < 1e-12);
        let old = m.points().to_vec();
        let report = grade(&mut m, &patches, &mut r, 3).unwrap();
        assert!(report.moves > 0 && r.handoff.unwrap().min_ratio > a.min_ratio);
        for (p, &x) in old.iter().enumerate() {
            if x != [1.125, 1.0, 1.0] {
                assert_eq!(m.points()[p], x);
            }
        }
        let back = measure(&m, &["xmax".into()], &r).unwrap();
        assert!(back.min_ratio > 0.9);
    }

    #[test]
    fn incomplete_overlapping_and_missing_columns_are_not_measured() {
        let (mut m, mut r) = fixture(3);
        let original = m.points().to_vec();
        let patch = ["xmin".into()];
        assert!(measure(&m, &["missing".into()], &r).is_none());
        r.unlayered_faces = 1;
        assert!(grade(&mut m, &patch, &mut r, 1).is_err());
        r.unlayered_faces = 0;
        r.prism_cells = 8;
        assert!(measure(&m, &patch, &r).is_none());
        assert!(measure(&m, &["xmin".into(), "xmin".into()], &r).is_none());
        r.layers = 2;
        r.prism_cells = 16;
        assert!(measure(&m, &["xmin".into(), "xmax".into()], &r).is_none());
        assert_eq!(m.points(), original);
    }

    #[test]
    fn opposing_stacks_share_a_locked_core_cell() {
        let (mut m, mut r) = fixture(3);
        let patches = ["xmin".into(), "xmax".into()];
        r.prism_cells = 8;
        let old = m.points().to_vec();
        let report = grade(&mut m, &patches, &mut r, 3).unwrap();
        assert_eq!(report.moves, 0);
        assert_eq!(report.locked_pairs, 4);
        assert_eq!(m.points(), old);
    }

    #[test]
    fn balance_leaves_a_blocked_or_incomplete_stack_alone() {
        let (mut m, mut r) = fixture(3);
        let walls = ["xmin".into(), "xmax".into()];
        let before = m.clone();
        assert!(balance(&mut m, &walls, &mut r, 4).is_err());
        assert!(r.handoff.is_none());
        r.prism_cells = 8;
        let s = balance(&mut m, &walls, &mut r, 4).unwrap();
        assert_eq!((s.moves, s.locked_pairs), (0, 4));
        assert_eq!(m.points(), before.points());
        assert_eq!(r.handoff, measure(&before, &walls, &r));
    }

    #[test]
    fn balance_rejects_moves_that_would_spoil_an_orthogonal_grid() {
        let (mut m, mut r) = fixture(3);
        let before = m.clone();
        let walls = ["xmin".into()];
        let zero = balance(&mut m, &walls, &mut r, 0).unwrap();
        assert_eq!((zero.moves, zero.trials), (0, 0));
        let s = balance(&mut m, &walls, &mut r, 5).unwrap();
        assert!(s.trials > 0);
        assert_eq!(s.moves, 0);
        assert_eq!(m.points(), before.points());
        assert_eq!(m.cell_volumes(), before.cell_volumes());
        assert_eq!(r.handoff, measure(&before, &walls, &r));
    }

    #[test]
    fn selected_walls_are_targets_and_neighbours_remain_protected() {
        let (mut m, mut r) = fixture(4);
        let walls = ["xmin".into()];
        let mut pts = m.points().to_vec();
        for p in &mut pts {
            if p[0] == 0.125 {
                p[0] = 0.18;
            } else if p[0] == 4.0 {
                p[1] += 0.8;
            }
        }
        m.set_points(pts);
        let old = m.clone();
        let original = r.clone();
        let mut mask = vec![false; m.n_faces()];
        assert!(balance_selected(&mut m, &walls, &mut r, 5, &mask[1..]).is_err());
        mask[0] = true;
        assert!(balance_selected(&mut m, &walls, &mut r, 5, &mask).is_err());
        assert_eq!(r, original);
        mask[0] = false;
        let empty = balance_selected(&mut m, &walls, &mut r, 5, &mask).unwrap();
        assert_eq!((empty.moves, empty.trials), (0, 0));
        assert_eq!(m.points(), old.points());
        let wall = m.patch("xmin").unwrap().faces().next().unwrap();
        mask[wall] = true;
        let one = balance_selected(&mut m, &walls, &mut r, 5, &mask).unwrap();
        assert_eq!(one.moves, 1);
        assert_eq!(r.handoff, measure(&m, &walls, &r));
        assert_eq!(r.handoff.unwrap().columns, 4);
        for (i, &p) in old.points().iter().enumerate() {
            if p != [1.125, 1., 1.] {
                assert_eq!(m.points()[i], p);
            }
        }
        for f in old.patch("xmin").unwrap().faces() {
            mask[f] = true;
        }
        let mut all = old.clone();
        let mut reference = old;
        let mut baseline = original.clone();
        balance_selected(&mut all, &walls, &mut r, 5, &mask).unwrap();
        balance(&mut reference, &walls, &mut baseline, 5).unwrap();
        assert_eq!(all.points(), reference.points());
        assert_eq!(r, baseline);
    }

    #[test]
    fn balance_closes_a_deficit_without_moving_a_prism_or_the_boundary() {
        let (mut m, mut r) = fixture(4);
        let mut pts = m.points().to_vec();
        for p in &mut pts {
            if p[0] == 0.125 {
                p[0] = 0.18;
            } else if p[0] == 4.0 {
                // Allow nonzero peak angle and skew away from the wall.
                p[1] += 0.8;
            }
        }
        m.set_points(pts.clone());
        let walls = ["xmin".into()];
        assert_eq!(measure(&m, &walls, &r).unwrap().below_target, 4);
        let stats = balance(&mut m, &walls, &mut r, 5).unwrap();
        assert_eq!(stats.moves, 1);
        assert_eq!(r.handoff.unwrap().below_target, 0);
        for (p, &x) in pts.iter().enumerate() {
            if x != [1.125, 1.0, 1.0] {
                assert_eq!(m.points()[p], x);
            }
        }
    }
}
