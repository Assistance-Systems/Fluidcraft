// SPDX-License-Identifier: AGPL-3.0-or-later
//! Simultaneous grading of the free side of complete prism columns.
//! Two neighbours can block each other's single-point moves at the angle
//! limit. Project a joint displacement onto linearised spacing and quality
//! constraints, then check the actual mesh independently of that model.
use super::{
    add, allowed, dot, face, inspect, norm, protected, row, safe_cell, scale, sub, Cap, Columns,
    LayerReport, Local, PolyMesh, Report, TetCentre, TARGET, V3,
};
use crate::quality;

// Residual + gradient · displacement <= 0. A row only touches free points
// of the two incident cells. The number of projections is independent of
// mesh size. They propose a step, never decide whether it is safe.
struct Constraint {
    residual: f64,
    terms: Vec<(usize, V3)>,
}

impl Constraint {
    fn new(residual: f64) -> Self {
        Self {
            residual,
            terms: Vec::new(),
        }
    }

    fn project(&self, delta: &mut [V3]) {
        let mut excess = self.residual;
        let mut length2 = 0.;
        for &(i, g) in &self.terms {
            excess += dot(delta[i], g);
            length2 += dot(g, g);
        }
        if excess > 0. && length2 > 0. {
            for &(i, g) in &self.terms {
                delta[i] = sub(delta[i], scale(g, excess / length2));
            }
        }
    }
}

// Leave some room for curvature and the damping of a trial step. These
// are search targets. The input mesh and TARGET define the acceptance tests.
struct Limits {
    angle: f64,
    skew: f64,
    volume: f64,
    protect_height: bool,
}

const ROWS: usize = 5;

fn residuals(l: &Local<'_>, f: usize, cap: Option<&Cap>, limits: &Limits) -> [f64; ROWS] {
    let spacing = cap.map_or(0., |c| c.height(&l.cc) - c.last / 0.205);
    // A second search can limit compression of the good neighbours.
    let squeeze = if limits.protect_height {
        cap.map_or(0., |c| {
            c.height(l.m.cell_centres()).min(c.last / (2. * TARGET)) - c.height(&l.cc)
        })
    } else {
        0.
    };
    let a = face(l, f);
    let volume = l.m.neighbour().get(f).map_or(0., |&n| {
        let (u, v) = (l.cv[l.m.owner()[f]], l.cv[n]);
        limits.volume * u.max(v) - u.min(v)
    });
    [
        spacing,
        squeeze,
        a.angle - limits.angle,
        a.skew - limits.skew,
        volume,
    ]
}

struct Stencil<'a> {
    points: Vec<usize>,
    cells: Vec<usize>,
    faces: Vec<usize>,
    // Incident face indices in the compact stencil for each point.
    around: Vec<Vec<usize>>,
    caps: Vec<Option<&'a Cap>>,
}

impl<'a> Stencil<'a> {
    fn new(
        l: &Local<'_>,
        cols: &'a Columns,
        report: &mut Report,
        selected: Option<&[bool]>,
    ) -> Self {
        let fixed = protected(l.m, &cols.locked);
        let mut points = Vec::new();
        for cap in &cols.caps {
            if selected.is_none_or(|s| s[cap.wall]) && cap.ratio(&l.cc) < TARGET {
                let start = points.len();
                points.extend(l.m.cell_face_points(cap.core).filter(|&p| !fixed[p]));
                report.locked_pairs += usize::from(points.len() == start);
            }
        }
        points.sort_unstable();
        points.dedup();
        let mut cells: Vec<_> = points
            .iter()
            .flat_map(|&p| row(&l.pc, p).iter().copied())
            .collect();
        cells.sort_unstable();
        cells.dedup();
        // A face need not contain a moving point to see a changed centre.
        let mut faces: Vec<_> = cells
            .iter()
            .flat_map(|&c| l.m.cell_faces(c).iter().copied())
            .collect();
        faces.sort_unstable();
        faces.dedup();
        let mut index = vec![usize::MAX; l.m.n_faces()];
        for (i, &f) in faces.iter().enumerate() {
            index[f] = i;
        }
        let mut caps = vec![None; faces.len()];
        for cap in &cols.caps {
            if selected.is_some_and(|s| !s[cap.wall]) {
                continue;
            }
            if let Some(slot) = caps.get_mut(index[cap.face]) {
                *slot = Some(cap);
            }
        }
        let around = points
            .iter()
            .map(|&p| l.faces_around(p).into_iter().map(|f| index[f]).collect())
            .collect();
        Self {
            points,
            cells,
            faces,
            around,
            caps,
        }
    }

    fn displacement(&self, l: &mut Local<'_>, limits: &Limits) -> Vec<V3> {
        let mut constraints: Vec<_> = self
            .faces
            .iter()
            .enumerate()
            .map(|(i, &f)| residuals(l, f, self.caps[i], limits).map(Constraint::new))
            .collect();

        // Differentiate the same warped-face and thin-cell geometry as the
        // solver uses. Restore each point before perturbing the next one.
        for (i, &p) in self.points.iter().enumerate() {
            let x = l.pts[p];
            let h = row(&l.pc, p)
                .iter()
                .map(|&c| l.cv[c])
                .fold(f64::INFINITY, f64::min)
                .cbrt()
                * 1e-5;
            let mut grad = vec![[[0.; 3]; ROWS]; self.around[i].len()];
            for axis in 0..3 {
                let mut y = x;
                y[axis] += h;
                l.apply(p, y);
                for (&j, g) in self.around[i].iter().zip(&mut grad) {
                    let value = residuals(l, self.faces[j], self.caps[j], limits);
                    for k in 0..ROWS {
                        g[k][axis] = (value[k] - constraints[j][k].residual) / h;
                    }
                }
            }
            l.apply(p, x);
            for (&j, g) in self.around[i].iter().zip(grad) {
                for (constraint, derivative) in constraints[j].iter_mut().zip(g) {
                    if derivative != [0.; 3] {
                        constraint.terms.push((i, derivative));
                    }
                }
            }
        }
        let mut delta = vec![[0.; 3]; self.points.len()];
        // Fit heights first, then resolve the resulting face constraints.
        for _ in 0..8 {
            for k in 0..ROWS {
                for rows in &constraints {
                    rows[k].project(&mut delta);
                }
            }
        }
        delta
    }
}

/// Try simultaneous point moves without changing connectivity. Supply every
/// layered patch. A failed trial leaves the mesh and its layer geometry intact.
/// The move count is the number of distinct displaced points in the result.
pub fn balance(
    m: &mut PolyMesh,
    patches: &[String],
    r: &mut LayerReport,
    sweeps: usize,
) -> Result<Report, &'static str> {
    run(m, patches, r, sweeps, None)
}

/// Target only marked wall faces. Supply all layered patches. Free core
/// vertices can be shared with neighbours, which keep all quality checks.
pub fn balance_selected(
    m: &mut PolyMesh,
    patches: &[String],
    r: &mut LayerReport,
    sweeps: usize,
    selected: &[bool],
) -> Result<Report, &'static str> {
    run(m, patches, r, sweeps, Some(selected))
}

fn run(
    m: &mut PolyMesh,
    patches: &[String],
    r: &mut LayerReport,
    sweeps: usize,
    selected: Option<&[bool]>,
) -> Result<Report, &'static str> {
    let cols = Columns::trace(m, patches, r).ok_or("expected complete uncoupled prism columns")?;
    if let Some(mask) = selected {
        if mask.len() != m.n_faces()
            || mask.iter().filter(|&&v| v).count() != cols.caps.iter().filter(|c| mask[c.wall]).count()
        {
            return Err("expected a face mask selecting only layered walls");
        }
    }
    let remaining = |cc: &[V3], total: usize| {
        selected.map_or(total, |mask| {
            cols.caps.iter().filter(|cap| mask[cap.wall] && cap.ratio(cc) < TARGET).count()
        })
    };
    let audit = inspect(m);
    let q = quality::check(m);
    if !audit.valid()
        || !audit.jumps.is_empty()
        || audit.stretched_cells > 0
        || audit.severe_boundary > 0
        || q.max_non_orthogonality >= 60.
        || q.max_skewness >= 0.5
    {
        return Err("repair geometry and volume jumps before balancing");
    }
    let mut report = Report::default();
    let before = cols.summary(m.cell_centres());
    let mut best_selected = remaining(m.cell_centres(), before.below_target);
    if sweeps == 0 || best_selected == 0 {
        r.handoff = Some(before);
        return Ok(report);
    }
    let mut limits = Limits {
        protect_height: false,
        angle: 49f64.min(0.98 * q.max_non_orthogonality),
        skew: 0.48f64.min(0.98 * q.max_skewness),
        volume: (1.05 * q.min_volume_change).min(1.),
    };
    let mut l = Local::with(m, TetCentre::Mesh);
    let stencil = Stencil::new(&l, &cols, &mut report, selected);
    if stencil.points.is_empty() {
        r.handoff = Some(before);
        return Ok(report);
    }
    let old: Vec<_> = stencil.faces.iter().map(|&f| face(&l, f)).collect();
    // Check the actual face geometry and every cap against the original
    // mesh. A gain in one column cannot compensate for a loss in another.
    let blocked = |l: &Local<'_>| {
        let mut cells = Vec::new();
        for cap in &cols.caps {
            let a = cap.ratio(m.cell_centres());
            let b = cap.ratio(&l.cc);
            if !(b.is_finite() && b >= a.min(TARGET) && b <= a.max(1.)) {
                cells.push(cap.core);
            }
        }
        for (&f, &a) in stencil.faces.iter().zip(&old) {
            let b = face(l, f);
            let neighbour = m.neighbour().get(f);
            let ok = allowed(a, b)
                && b.skew <= a.skew.max(0.49)
                && b.skew <= q.max_skewness + 1e-12
                && neighbour.is_none_or(|&n| {
                    let (u, v) = (l.cv[m.owner()[f]], l.cv[n]);
                    b.angle <= q.max_non_orthogonality + 1e-9
                        && u.min(v) >= q.min_volume_change * u.max(v)
                });
            if !ok {
                cells.push(m.owner()[f]);
                cells.extend(neighbour.copied());
            }
        }
        cells
    };
    let mut best = before;
    let mut saved = None;
    for _ in 0..sweeps {
        report.sweeps += 1;
        let delta = stencil.displacement(&mut l, &limits);
        if delta.iter().any(|&d| !norm(d).is_finite()) {
            break;
        }
        report.trials += 1;
        for (&p, d) in stencil.points.iter().zip(delta) {
            l.apply(p, add(l.pts[p], scale(d, 0.8)));
        }
        let mut rejected = blocked(&l);
        if report.sweeps == sweeps {
            // Preserve improvements outside a tight gap or ridge. Rolling
            // back one point can affect the next ring, so recheck each
            // time and discard the trial if the cascade does not settle.
            for _ in 0..8 {
                if rejected.is_empty() {
                    break;
                }
                for c in rejected {
                    for p in m.cell_face_points(c) {
                        if l.pts[p] != m.points()[p] {
                            l.apply(p, m.points()[p]);
                        }
                    }
                }
                rejected = blocked(&l);
            }
        }
        if !stencil.cells.iter().all(|&c| safe_cell(&l, c)) {
            break;
        }
        // Near the thin-cell threshold the FV geometry can switch its
        // treatment of warped faces. Retry from the input with less
        // compression, within the same budget and volume tolerance.
        if (l.cv.iter().sum::<f64>() - q.volume).abs() > 1e-10 * q.volume {
            if !limits.protect_height {
                limits.protect_height = true;
                for &p in &stencil.points {
                    l.apply(p, m.points()[p]);
                }
            }
            continue;
        }
        let after = cols.summary(&l.cc);
        let active = remaining(&l.cc, after.below_target);
        if !rejected.is_empty() || after.below_target >= best.below_target || active >= best_selected {
            continue;
        }
        saved = Some(stencil.points.iter().map(|&p| l.pts[p]).collect::<Vec<_>>());
        best = after;
        best_selected = active;
        if best_selected == 0 {
            break;
        }
    }
    let Some(positions) = saved else {
        r.handoff = Some(before);
        return Ok(report);
    };
    for (&p, x) in stencil.points.iter().zip(positions) {
        report.moves += usize::from(x != m.points()[p]);
        l.apply(p, x);
    }
    let mut trial = m.clone();
    trial.set_points(l.pts);
    if trial.cell_volumes() != l.cv || trial.cell_centres() != l.cc {
        return Err("local and rebuilt balanced geometry disagree");
    }
    let audit = inspect(&trial);
    if !audit.valid()
        || !audit.jumps.is_empty()
        || audit.severe_boundary > 0
        || audit.stretched_cells > 0
    {
        return Err("failed final balanced mesh check");
    }
    r.handoff = Some(best);
    *m = trial;
    Ok(report)
}
