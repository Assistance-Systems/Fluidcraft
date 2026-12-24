// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mean speed of the wind at many points over the last part of a run: what a study of the wind around
//! buildings asks of each direction ([`fluidcraft_case::wind_comfort`]).
//!
//! How long a run gets is not known before it ends, so the speeds are summed in blocks of equally many samples.
//! When there are many blocks, two and two become one. At the end the blocks of the last part are added up, and
//! the first half of them against the second says how much the mean still changed.

use crate::geometry::V3;
use std::sync::Arc;

/// The most blocks kept.
const BLOCKS: usize = 64;

/// The speeds at a set of points, summed as a run goes.
pub struct MeanWind {
    points: Arc<Vec<V3>>,
    blocks: Vec<Block>,
    /// Samples a block takes before the next one starts.
    size: usize,
}

struct Block {
    samples: usize,
    /// The steps or the time its samples stand for.
    weight: f64,
    /// Speed times weight, for each point.
    sum: Vec<f32>,
}

impl Block {
    fn join(&mut self, next: &Block) {
        self.samples += next.samples;
        self.weight += next.weight;
        self.sum.iter_mut().zip(&next.sum).for_each(|(a, b)| *a += b);
    }
}

/// The mean speed at each point over the last part of a run.
#[derive(Clone, Debug, PartialEq)]
pub struct WindMean {
    /// m/s; NaN at a point in a solid or outside the domain.
    pub speed: Vec<f32>,
    /// How far the mean over the second half of that part is from the mean over its first half, as a share of
    /// the speed (the root of the mean square over the points). None when it is of one sample only.
    pub drift: Option<f64>,
    /// How many times the flow was looked at.
    pub samples: usize,
}

impl MeanWind {
    pub fn new(points: Arc<Vec<V3>>) -> MeanWind {
        MeanWind { points, blocks: vec![], size: 1 }
    }

    pub fn points(&self) -> &Arc<Vec<V3>> {
        &self.points
    }

    /// Add the speeds of the flow now, m/s, one for each point, which stand for `weight` (steps, or seconds).
    pub fn add(&mut self, weight: f64, speeds: impl Iterator<Item = f64>) {
        if !(weight > 0.0 && weight.is_finite()) {
            return;
        }
        let new = Block { samples: 1, weight, sum: speeds.map(|u| (u * weight) as f32).collect() };
        debug_assert_eq!(new.sum.len(), self.points.len());
        match self.blocks.last_mut().filter(|b| b.samples < self.size) {
            Some(b) => b.join(&new),
            None => {
                if self.blocks.len() == BLOCKS {
                    let old = std::mem::take(&mut self.blocks);
                    let mut old = old.into_iter();
                    while let Some(mut b) = old.next() {
                        if let Some(next) = old.next() {
                            b.join(&next);
                        }
                        self.blocks.push(b);
                    }
                    self.size *= 2;
                }
                self.blocks.push(new);
            }
        }
    }

    /// The mean over the last `share` of the run (0.5: its second half); None before the first sample.
    pub fn over_last(&self, share: f64) -> Option<WindMean> {
        let all: f64 = self.blocks.iter().map(|b| b.weight).sum();
        let mut first = self.blocks.len().checked_sub(1)?;
        let mut weight = self.blocks[first].weight;
        while first > 0 && weight + 0.5 * self.blocks[first - 1].weight <= share * all {
            first -= 1;
            weight += self.blocks[first].weight;
        }
        let last = &self.blocks[first..];
        let mean = |blocks: &[Block]| -> Vec<f64> {
            let weight: f64 = blocks.iter().map(|b| b.weight).sum();
            (0..self.points.len()).map(|i| blocks.iter().map(|b| b.sum[i] as f64).sum::<f64>() / weight).collect()
        };
        let speed = mean(last);
        let drift = (last.len() > 1).then(|| {
            let (a, b) = last.split_at(last.len() / 2);
            let (mut off, mut size) = (0.0, 0.0);
            for ((a, b), u) in mean(a).into_iter().zip(mean(b)).zip(&speed).filter(|(_, u)| u.is_finite()) {
                off += (b - a) * (b - a);
                size += u * u;
            }
            if size > 0.0 { (off / size).sqrt() } else { 0.0 }
        });
        Some(WindMean { speed: speed.into_iter().map(|u| u as f32).collect(), drift, samples: last.iter().map(|b| b.samples).sum() })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn three() -> MeanWind {
        MeanWind::new(Arc::new(vec![[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]))
    }

    #[test]
    fn the_mean_is_of_the_last_part_however_long_the_run_gets() {
        for n in [1usize, 2, 3, 10, 64, 65, 200, 1000, 5000] {
            let mut m = three();
            // the first half of the run is at 9 m/s and does not count; the second swings about 3 m/s
            for i in 0..n {
                let late = 2 * i + 1 >= n;
                let u = if late { 3.0 + if i % 2 == 0 { 0.5 } else { -0.5 } } else { 9.0 };
                m.add(2.0, [u, 2.0 * u, f64::NAN].into_iter());
            }
            assert!(m.blocks.len() <= BLOCKS);
            assert_eq!(m.blocks.iter().map(|b| b.samples).sum::<usize>(), n);
            // a little less than half, so that no block of the first half is in it
            let w = m.over_last(0.45).unwrap();
            let few = 0.5 / w.samples as f64 + 1e-3;
            assert!((w.speed[0] as f64 - 3.0).abs() <= few && (w.speed[1] as f64 - 6.0).abs() <= 2.0 * few, "{n}: {:?} of {}", w.speed, w.samples);
            assert!(w.speed[2].is_nan());
            assert!(w.samples as f64 >= 0.42 * n as f64 - 1.0 && w.samples as f64 <= 0.5 * n as f64 + 1.0, "{n}: {}", w.samples);
            assert_eq!(w.drift.is_some(), w.samples > 1);
            assert!(w.drift.unwrap_or(0.0) < 1.0 / w.samples as f64 + 0.03, "{n}: {:?}", w.drift);
        }
        assert_eq!(three().over_last(0.5), None);
    }

    #[test]
    fn a_wind_that_still_rises_says_so() {
        let mut m = three();
        for i in 0..100 {
            m.add(1.0, [1.0 + 0.01 * i as f64; 3].into_iter());
        }
        // over the second half from 1.5 to 2 m/s: its own halves are 0.25 apart
        let w = m.over_last(0.5).unwrap();
        assert!((w.speed[0] - 1.745).abs() < 0.02 && (w.drift.unwrap() - 0.25 / 1.745).abs() < 0.01, "{w:?}");
        // samples that stand for more time count for more
        let mut m = three();
        m.add(1.0, [1.0; 3].into_iter());
        m.add(3.0, [2.0; 3].into_iter());
        m.add(0.0, [100.0; 3].into_iter());
        assert_eq!(m.over_last(1.0).unwrap().speed, [1.75; 3]);
    }
}
