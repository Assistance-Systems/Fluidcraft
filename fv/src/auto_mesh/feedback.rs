// SPDX-License-Identifier: AGPL-3.0-or-later
//! Optional, offline feedback from two transient runs of the same fixed mesh.
//! The reference mesh stays immutable. Solve a proposed mesh from a fresh
//! initial condition before deciding whether to use it.
use super::{adaptive, summary, AutoMesh};
use crate::simple::Simple;
use fluidcraft_mesh::optimise::transition::handoff::{balance_selected, profile};
use fluidcraft_mesh::PolyMesh;

#[derive(Clone, Copy, Debug)]
pub struct Target {
    pub wall: usize,
    pub cell: usize,
    /// Ux, Uy, Uz or p.
    pub equation: &'static str,
    pub hits: usize,
    /// Mean matched defect, including zero on missed samples.
    pub score: f64,
}

/// A cell must be exceptional in the same equation at the same physical
/// instant at both time steps. Use the lower signal as the score.
#[derive(Clone, Copy, Default)]
struct Count {
    hits: usize,
    sum: f64,
}

impl Count {
    fn observe(&mut self, a: f64, b: f64, cut_a: f64, cut_b: f64) {
        if a >= cut_a && b >= cut_b && a.min(b) >= 0.25 * a.max(b) {
            self.hits += 1;
            self.sum += a.min(b);
        }
    }

    fn persistent(self, samples: usize) -> bool {
        samples >= 3 && self.hits >= samples.div_ceil(2)
    }
}

// A uniform residual, even a large one, does not locate a local fault.
// A dimensionless floor keeps numerical noise out of silent components.
fn cutoff(values: &mut [f64]) -> f64 {
    let mean = values.iter().sum::<f64>() / values.len() as f64;
    let index = values.len() - values.len().div_ceil(100);
    let (_, p99, _) = values.select_nth_unstable_by(index, f64::total_cmp);
    (*p99).max(4.0 * mean).max(1e-10)
}

fn matched(a: f64, b: f64) -> bool {
    a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-9 * a.abs().max(b.abs())
}

fn same_grid(a: &PolyMesh, b: &PolyMesh) -> bool {
    a.coupled().is_none() && b.coupled().is_none()
        && a.patches() == b.patches()
        && a.points() == b.points()
        && a.owner() == b.owner()
        && a.neighbour() == b.neighbour()
        && a.cell_centres() == b.cell_centres()
        && a.cell_volumes() == b.cell_volumes()
        && (0..a.n_faces()).all(|f| a.face(f) == b.face(f))
}

pub struct Study<'a> {
    base: &'a AutoMesh,
    walls: Vec<String>,
    columns: Vec<profile::Column>,
    counts: Vec<[Count; 4]>,
    previous: Option<(f64, f64)>,
    samples: usize,
    scales: [f64; 4],
}

impl<'a> Study<'a> {
    /// Supply all layered patches and positive reference length and speed.
    /// Requires constant-density flow, fixed geometry and identical setup
    /// in both solvers. The caller controls the initial and boundary data.
    pub fn new(base: &'a AutoMesh, walls: &[String], length: f64, speed: f64) -> Result<Self, String> {
        let time = length / speed;
        let scales = [time / speed, time / speed, time / speed, time];
        if speed <= 0. || scales.iter().any(|x| !x.is_finite() || *x <= 0.) {
            return Err("invalid feedback scales".into());
        }
        if base.mesh.n_cells() == 0 {
            return Err("expected at least one cell".into());
        }
        adaptive::accept(base)?;
        let columns = profile::examine(&base.mesh, walls, &base.layers)?;
        Ok(Self {
            base,
            walls: walls.to_vec(),
            columns,
            counts: vec![[Count::default(); 4]; base.mesh.n_cells()],
            previous: None,
            samples: 0,
            scales,
        })
    }

    /// Call after end_step. Advance the second solver twice per first step.
    /// Request a fresh observation on the last outer iteration of each.
    pub fn observe(&mut self, full: &Simple, half: &Simple) -> Result<(), &'static str> {
        let a = full.transient.as_ref().ok_or("expected transient flow")?;
        let b = half.transient.as_ref().ok_or("expected transient flow")?;
        let order = |s: &Simple, scheme| crate::ops::ddt_coefficients(scheme, s.u[0].old_old.is_some());
        if a.scheme != b.scheme || order(full, a.scheme) != order(half, b.scheme) {
            return Err("different time discretisation, skip BDF2 startup");
        }
        if !(a.dt > 0. && a.time > 0. && matched(a.time, b.time) && matched(a.dt, 2. * b.dt))
            || self.previous.is_some_and(|(t, dt)| !matched(a.dt, dt) || !matched(t + dt, a.time))
        {
            return Err("expected consecutive matched times at a fixed 2:1 step ratio");
        }
        let m = &self.base.mesh;
        if !same_grid(m, &full.m.mesh) || !same_grid(m, &half.m.mesh)
            || full.dims != half.dims || !(1..=3).contains(&full.dims)
        {
            return Err("pilot cell numbering or geometry changed");
        }
        let x = full.cell_defects().ok_or("missing full-step CPU observation")?;
        let y = half.cell_defects().ok_or("missing half-step CPU observation")?;
        let mut signals = Vec::new();
        for k in (0..full.dims).chain([3]) {
            let (u, v) = if k == 3 {
                (&x.pressure, &y.pressure)
            } else {
                (&x.momentum[k], &y.momentum[k])
            };
            let scale = |r: &[f64]| -> Result<Vec<f64>, &'static str> {
                if r.len() != m.n_cells() {
                    return Err("incomplete defect sample");
                }
                let values: Vec<_> = r.iter().zip(m.cell_volumes())
                    .map(|(&e, &vol)| e.abs() * self.scales[k] / vol).collect();
                if values.iter().any(|v| !v.is_finite()) {
                    return Err("invalid defect sample");
                }
                Ok(values)
            };
            signals.push((k, scale(u)?, scale(v)?));
        }
        // Update only after validating the entire pair.
        for (k, u, v) in signals {
            let mut work = u.clone();
            let cut_a = cutoff(&mut work);
            work.copy_from_slice(&v);
            let cut_b = cutoff(&mut work);
            for ((counts, a), b) in self.counts.iter_mut().zip(u).zip(v) {
                counts[k].observe(a, b, cut_a, cut_b);
            }
        }
        self.previous = Some((a.time, a.dt));
        self.samples += 1;
        Ok(())
    }

    /// Strongest persistent cell and equation per movable weak column.
    pub fn targets(&self) -> Vec<Target> {
        let mut targets = Vec::new();
        for col in self.columns.iter().filter(|c| c.weak() && !c.locked) {
            let mut best: Option<Target> = None;
            for &cell in col.cells.iter().chain([&col.core]) {
                for (k, count) in self.counts[cell].iter().enumerate() {
                    if count.persistent(self.samples) {
                        let score = count.sum / self.samples as f64;
                        if best.as_ref().is_none_or(|t| score > t.score) {
                            best = Some(Target {
                                wall: col.wall,
                                cell,
                                equation: ["Ux", "Uy", "Uz", "p"][k],
                                hits: count.hits,
                                score,
                            });
                        }
                    }
                }
            }
            targets.extend(best);
        }
        targets.sort_by(|a,b| b.score.total_cmp(&a.score).then(a.wall.cmp(&b.wall)));
        targets
    }

    /// Create a fixed-connectivity candidate, never alter either live solver.
    /// The budget bounds the number of wall targets, not the number of
    /// neighbours sharing their free core vertices.
    pub fn trial(&self, budget: usize, sweeps: usize) -> Result<Option<AutoMesh>, String> {
        let targets = self.targets();
        if targets.is_empty() || budget == 0 || sweeps == 0 {
            return Ok(None);
        }
        let mut mask = vec![false; self.base.mesh.n_faces()];
        for t in targets.iter().take(budget) {
            mask[t.wall] = true;
        }
        let mut candidate = self.base.clone();
        let r = balance_selected(&mut candidate.mesh, &self.walls, &mut candidate.layers, sweeps, &mask)?;
        if r.moves == 0 {
            return Ok(None);
        }
        candidate.quality = summary(&candidate.mesh);
        adaptive::accept(&candidate)?;
        Ok(Some(candidate))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> AutoMesh {
        use fluidcraft_mesh::{block::BlockMesh, layers::LayerReport};
        let mut mesh = BlockMesh::new([4, 2, 2], [0.; 3], [4., 2., 2.]).build().unwrap();
        let mut p = mesh.points().to_vec();
        for x in &mut p {
            x[0] = [0., 0.18, 1.125, 2.125, 4.][x[0] as usize];
            if x[0] == 4. {
                x[1] += 0.8;
            }
        }
        mesh.set_points(p);
        AutoMesh {
            quality: summary(&mesh),
            mesh,
            layers: LayerReport { layers: 1, prism_cells: 4, ..Default::default() },
            snap: Default::default(),
            adaptation: None,
            warnings: Vec::new(),
        }
    }

    #[test]
    fn trial_preserves_the_reference_mesh_and_layer_reports() {
        let base = fixture();
        let old = base.mesh.points().to_vec();
        let walls = ["xmin".to_string()];
        let mut study = Study::new(&base, &walls, 1., 1.).unwrap();
        assert!(study.trial(4, 5).unwrap().is_none());
        let cell = study.columns[0].cells[0];
        for _ in 0..3 {
            study.counts[cell][3].observe(1., 0.8, 0.5, 0.5);
            study.samples += 1;
        }
        let targets = study.targets();
        assert_eq!(targets.len(), 1);
        assert_eq!((targets[0].cell, targets[0].equation), (cell, "p"));
        assert!(study.trial(0, 5).unwrap().is_none());
        let new = study.trial(1, 5).unwrap().unwrap();
        assert_eq!(base.mesh.points(), old);
        assert!(base.layers.handoff.is_none());
        assert_ne!(base.mesh.points(), new.mesh.points());
        assert_eq!(new.quality, summary(&new.mesh));
        assert_eq!(new.layers.handoff.unwrap().below_target, 0);
    }

    #[test]
    fn rejects_different_orders_duplicate_times_and_missing_observations() {
        use crate::ops::TimeScheme;
        use crate::simple::{FlowBc, Settings};
        use crate::FvMesh;

        let base = fixture();
        let mut study = Study::new(&base, &["xmin".into()], 1., 1.).unwrap();
        let make = |dt| {
            let mut f = Simple::new(
                FvMesh::new(base.mesh.clone()),
                &[
                    ("xmin", FlowBc::Wall([0.; 3])),
                    ("xmax", FlowBc::Outlet(0.)),
                    // The fixture shifts the outlet in y. These sides bend
                    // in the last row, so only the z planes admit symmetry.
                    ("ymin", FlowBc::Wall([0.; 3])),
                    ("ymax", FlowBc::Wall([0.; 3])),
                    ("zmin", FlowBc::Symmetry),
                    ("zmax", FlowBc::Symmetry),
                ],
                Settings::default(),
            ).unwrap();
            f.start_transient(dt, TimeScheme::Bdf2);
            f
        };
        let (mut a, mut b) = (make(0.02), make(0.01));
        let step = |s: &mut Simple| {
            s.begin_step();
            s.request_cell_defects();
            s.iterate();
            s.end_step();
        };
        step(&mut a);
        step(&mut b);
        step(&mut b);
        assert_eq!(
            study.observe(&a, &b),
            Err("different time discretisation, skip BDF2 startup")
        );
        step(&mut a);
        step(&mut b);
        step(&mut b);
        study.observe(&a, &b).unwrap();
        assert_eq!(
            study.observe(&a, &b),
            Err("expected consecutive matched times at a fixed 2:1 step ratio")
        );
        a.begin_step();
        a.end_step();
        step(&mut b);
        step(&mut b);
        assert_eq!(
            study.observe(&a, &b),
            Err("missing full-step CPU observation")
        );
        assert_eq!(study.samples, 1);
        assert!(study.targets().is_empty());
    }

    #[test]
    fn suppresses_single_spikes_and_time_sensitive_signals() {
        let mut x = Count::default();
        x.observe(10., 7., 1., 1.);
        x.observe(10., 1., 1., 1.);
        x.observe(0., 8., 1., 1.);
        assert!(!x.persistent(3));
        x.observe(8., 6., 1., 1.);
        assert!(x.persistent(4));
        assert_eq!((x.hits, x.sum), (2, 13.));
    }

    #[test]
    fn noise_and_spatially_uniform_errors_do_not_locate_a_fault() {
        for v in [0., 1e-20, 1.] {
            assert!(cutoff(&mut [v; 200]) > v);
        }
        let mut signal = [1.; 200];
        signal[0] = 55.;
        signal[199] = 27.;
        assert_eq!(cutoff(&mut signal), 27.);
        assert!(matched(0.1 + 0.2, 0.3));
        assert!(!matched(0.1, 0.2));
    }
}
