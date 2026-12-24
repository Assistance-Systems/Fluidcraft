// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mean wind at many points of a run ([`crate::run::RunRequest::MeasureWind`]), for a study of the wind round
//! buildings: which part of the run it is the mean of, and how a finite-volume run looks at it. The lattice reads
//! its own cells ([`fluidcraft::tunnel::TunnelCase::measure_wind`]).

use crate::fields::Snapshots;
use fluidcraft::mean_wind::{MeanWind, WindMean};
use fluidcraft_case::field::FieldSource;
use fluidcraft_post::geom::norm;
use fluidcraft_post::interp::Sampler;
use rayon::prelude::*;
use std::sync::Arc;

/// The last part of a run the wind is the mean of: half of a run in time, whose eddies come and go, and a tenth
/// of a steady one, whose iterations lead to one flow.
pub fn share(steady: bool) -> f64 {
    if steady {
        0.1
    } else {
        0.5
    }
}

/// The wind at the points of a finite-volume run as it goes.
pub(crate) struct FvWind {
    mean: MeanWind,
    steady: bool,
    /// Steps from one look at the flow to the next.
    every: usize,
    /// The step and the time of the latest look.
    seen: (usize, f64),
}

impl FvWind {
    /// From step `step` at time `time` on, in a run that ends at step `total` when that is known.
    pub fn new(points: Arc<Vec<[f64; 3]>>, steady: bool, total: Option<usize>, step: usize, time: f64) -> FvWind {
        let steps = total.unwrap_or(0).saturating_sub(step);
        // a look costs a small part of a step: twenty in the tenth of a steady run that counts, 500 in half of a run in time
        let every = if steady { (steps / 200).max(5) } else { (steps / 1000).max(1) };
        FvWind { mean: MeanWind::new(points), steady, every, seen: (step, time) }
    }

    /// Look at the flow after step `step` when it is time to, or at the end of a stretch (`end`).
    pub fn follow(&mut self, snaps: &mut Snapshots, src: &dyn FieldSource, step: usize, time: f64, end: bool) {
        let steps = step - self.seen.0;
        if steps == 0 || (steps < self.every && !end) {
            return;
        }
        let weight = if self.steady { steps as f64 } else { time - self.seen.1 };
        self.seen = (step, time);
        let set = snaps.velocity(src, time, step as u64);
        let Ok(at) = Sampler::<3>::vector(&set, &set, VELOCITY) else { return };
        let speeds: Vec<f64> = self.mean.points().par_iter().map(|p| at.at(*p).map_or(f64::NAN, norm)).collect();
        self.mean.add(weight, speeds.into_iter());
    }

    pub fn mean(&self) -> Option<WindMean> {
        self.mean.over_last(share(self.steady))
    }
}

/// The name every solver gives its velocity.
pub(crate) const VELOCITY: &str = "Velocity";
