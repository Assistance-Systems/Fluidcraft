// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mean wind at many points of a run ([`crate::run::RunRequest::MeasureWind`]), for a study of the wind round
//! buildings: which part of the run it is the mean of, how a finite-volume run looks at it, and how much further a
//! steady one goes for it. The lattice reads its own cells ([`fluidcraft::tunnel::TunnelCase::measure_wind`]).
//!
//! A steady run looks for one flow, but behind a tall building it seldom finds it: the wake swings from side to side
//! for as long as the run lasts, over 150 to 200 iterations behind the tower of the wind tunnel case `fv-wind-tower`,
//! and the drag of the whole quarter settles well before. One iteration is then a poor measure of the wind, and so is
//! the mean over a few. So the wind is the mean over the last half of the run, and a run whose mean still changes when
//! its criteria end it goes on: until the two halves of that part agree, or for half as many iterations again.

use crate::fields::Snapshots;
use fluidcraft::mean_wind::{MeanWind, WindMean};
use fluidcraft_case::field::FieldSource;
use fluidcraft_post::geom::norm;
use fluidcraft_post::interp::Sampler;
use rayon::prelude::*;
use std::sync::Arc;

/// The last part of a run the wind is the mean of.
pub const LAST: f64 = 0.5;

/// The mean of a steady run holds still when its two halves are this close ([`WindMean::drift`]).
const STILL: f64 = 0.02;

/// The iteration a steady run that measures the wind ends at, at the latest, when its criteria end it after `steps`.
pub fn latest_end(steps: usize) -> usize {
    steps + steps / 2
}

/// The wind at the points of a finite-volume run as it goes.
pub(crate) struct FvWind {
    mean: MeanWind,
    steady: bool,
    /// Steps from one look at the flow to the next.
    every: usize,
    /// The step and the time of the latest look.
    seen: (usize, f64),
    /// A steady run that goes on for the mean although its criteria ended it: the step they did, and why.
    ended: Option<(usize, String)>,
}

impl FvWind {
    /// From step `step` at time `time` on, in a run that ends at step `total` when that is known.
    pub fn new(points: Arc<Vec<[f64; 3]>>, steady: bool, total: Option<usize>, step: usize, time: f64) -> FvWind {
        let steps = total.unwrap_or(0).saturating_sub(step);
        // a look costs a small part of a step: 500 in the half of a run in time that counts, 50 in that of a steady one
        let every = if steady { (steps / 100).max(5) } else { (steps / 1000).max(1) };
        let mean = if steady { MeanWind::of_velocity(points) } else { MeanWind::new(points) };
        FvWind { mean, steady, every, seen: (step, time), ended: None }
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
        let wind: Vec<[f64; 3]> = self.mean.points().par_iter().map(|p| at.at(*p).unwrap_or([f64::NAN; 3])).collect();
        if self.steady {
            self.mean.add(weight, wind.into_iter().flatten());
        } else {
            self.mean.add(weight, wind.into_iter().map(norm));
        }
    }

    /// Why the criteria ended the run that goes on for the mean.
    pub fn ended(&self) -> Option<String> {
        self.ended.as_ref().map(|e| e.1.clone())
    }

    /// The criteria end the run after step `step`, or have done so before, for the reason `why`: the reason the run ends
    /// for now, or None when it goes on for the mean.
    pub fn over(&mut self, step: usize, why: String) -> Option<String> {
        if !self.steady {
            return Some(why);
        }
        let (at, why) = self.ended.get_or_insert((step, why)).clone();
        let still = || self.mean.over_last(LAST).and_then(|m| m.drift).is_some_and(|d| d <= STILL);
        // the mean only changes when the flow is looked at
        if step < latest_end(at) && !(self.seen.0 == step && still()) {
            return None;
        }
        Some(if step > at { format!("{why}, then {} more iterations for the mean wind", step - at) } else { why })
    }

    /// The step the run ends at, at the latest, when its criteria end it at `total`.
    pub fn end(&self, total: Option<usize>) -> Option<usize> {
        match &self.ended {
            Some((at, _)) => Some(latest_end(*at)),
            None if self.steady => total.map(latest_end),
            None => total,
        }
    }

    /// The run waits at step `step`: when it is taken further, its criteria end it anew.
    pub fn rest(&mut self) {
        self.ended = None;
    }

    pub fn mean(&self) -> Option<WindMean> {
        self.mean.over_last(LAST)
    }
}

/// The name every solver gives its velocity.
pub(crate) const VELOCITY: &str = "Velocity";

#[cfg(test)]
mod tests {
    use super::*;

    /// A steady run whose one point has the velocity `at(step)`, looked at every fifth step from the first on.
    fn run(at: impl Fn(usize) -> [f64; 3], ends: usize) -> (usize, String, WindMean) {
        let mut w = FvWind::new(Arc::new(vec![[0.0; 3]]), true, Some(500), 0, 0.0);
        assert_eq!((w.every, w.end(Some(500)), w.end(None)), (5, Some(750), None));
        for step in 1.. {
            if step % w.every == 0 {
                w.seen = (step, step as f64);
                w.mean.add(w.every as f64, at(step).into_iter());
            }
            if step >= ends {
                assert_eq!(w.ended().is_some(), step > ends);
                if let Some(why) = w.over(step, "\"Settled\"".into()) {
                    let m = w.mean().unwrap();
                    w.rest();
                    assert!(w.ended().is_none() && w.end(Some(500)) == Some(750));
                    return (step, why, m);
                }
                assert_eq!(w.end(Some(500)), Some(ends + ends / 2));
            }
        }
        unreachable!()
    }

    /// A run that has found its flow ends where its criteria end it, or at the next look; one that still changes goes
    /// on until it has, and one that swings for as many iterations as it gets.
    #[test]
    fn a_steady_run_goes_on_until_the_mean_wind_holds_still() {
        let still = |_: usize| [3.0, 0.0, 1.0];
        let (n, why, m) = run(still, 200);
        assert_eq!((n, why.as_str(), m.drift), (200, "\"Settled\"", Some(0.0)));
        assert!((m.speed[0] - 10f32.sqrt()).abs() < 1e-6 && (m.samples as i64 - 20).abs() <= 1, "{m:?}");
        let (n, why, _) = run(still, 203);
        assert_eq!((n, why.as_str()), (205, "\"Settled\", then 2 more iterations for the mean wind"));

        // on its way to 3 m/s, with half of what is left after every 30 iterations
        let near = |step: usize| [3.0 + 3.0 * 0.5f64.powf(step as f64 / 30.0), 0.0, 0.0];
        let (n, _, m) = run(near, 200);
        assert!(n > 240 && n < 280, "{n}");
        assert!(m.drift.unwrap() <= STILL && (m.speed[0] - 3.0).abs() < 0.06, "{m:?}");

        // a wake that swings 2 m/s to each side over 170 iterations: the mean of 375 of them is near 3 m/s, the speed is never below it
        let swings = |step: usize| [3.0, 2.0 * (step as f64 * std::f64::consts::TAU / 170.0).sin(), 0.0];
        let (n, why, m) = run(swings, 500);
        assert!(n > 500 && n <= 750, "{n}");
        assert!((m.speed[0] - 3.0).abs() < 0.06, "{why}: {m:?}");
    }

    /// A run in time ends where its criteria end it.
    #[test]
    fn a_run_in_time_ends_as_it_would() {
        let mut w = FvWind::new(Arc::new(vec![[0.0; 3]]), false, Some(4000), 0, 0.0);
        assert_eq!((w.every, w.end(Some(4000)), w.over(1000, "x".into())), (4, Some(4000), Some("x".into())));
        assert!(w.ended().is_none());
    }
}
