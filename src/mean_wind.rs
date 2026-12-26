// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mean speed of the wind at many points over the last part of a run: what a study of the wind around
//! buildings asks of each direction ([`fluidcraft_case::wind_comfort`]).
//!
//! A run in time shows the gusts it resolves come and go, and the mean of their speed is what an anemometer reads.
//! The iterations of a steady run are not moments in time: they look for one flow, and swing about it in the wake
//! of a tall building. The velocity is averaged there, and the speed is that of the mean.
//!
//! How much the wind swings about its mean is what the run shows of it, and what a turbulence model has of it: with the
//! energy k in the model, the standard deviation of a wind that swings as much in all directions is √(2k/3).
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
    /// Numbers for each point that say how fast the air goes: its speed, or the three components of its velocity.
    each: usize,
    /// Whether the energy of the turbulence in a model comes after them.
    energy: bool,
    blocks: Vec<Block>,
    /// Samples a block takes before the next one starts.
    size: usize,
}

struct Block {
    samples: usize,
    /// The steps or the time its samples stand for.
    weight: f64,
    /// The numbers of each point times the weight.
    sum: Vec<f32>,
    /// The square of its speed times the weight, where that is what is summed.
    squares: Vec<f32>,
}

impl Block {
    fn join(&mut self, next: &Block) {
        self.samples += next.samples;
        self.weight += next.weight;
        self.sum.iter_mut().zip(&next.sum).for_each(|(a, b)| *a += b);
        self.squares.iter_mut().zip(&next.squares).for_each(|(a, b)| *a += b);
    }
}

/// The mean speed at each point over the last part of a run.
#[derive(Clone, Debug, PartialEq)]
pub struct WindMean {
    /// m/s; NaN at a point in a solid or outside the domain.
    pub speed: Vec<f32>,
    /// The standard deviation of the wind, m/s: how gusty it is there. None for a steady run whose turbulence model has no
    /// energy to tell it by.
    pub deviation: Option<Vec<f32>>,
    /// How far the mean over the second half of that part is from the mean over its first half, as a share of the
    /// speed (the root of the mean square over the points; of the velocity, where that is averaged). None when it
    /// is of one sample only.
    pub drift: Option<f64>,
    /// How many times the flow was looked at.
    pub samples: usize,
}

impl MeanWind {
    /// Of the speed at the points: for the pictures of a run in time.
    pub fn new(points: Arc<Vec<V3>>) -> MeanWind {
        MeanWind { points, each: 1, energy: false, blocks: vec![], size: 1 }
    }

    /// Of the velocity at the points, whose mean has the speed asked for: for the iterations of a steady run.
    pub fn of_velocity(points: Arc<Vec<V3>>) -> MeanWind {
        MeanWind { each: 3, ..MeanWind::new(points) }
    }

    /// The same with the energy of the turbulence in a model, m²/s², after the numbers of each point.
    pub fn with_energy(self) -> MeanWind {
        MeanWind { energy: true, ..self }
    }

    /// Numbers for each point.
    fn numbers(&self) -> usize {
        self.each + usize::from(self.energy)
    }

    pub fn points(&self) -> &Arc<Vec<V3>> {
        &self.points
    }

    /// Add the flow now, m/s, which stands for `weight` (steps, or seconds): one speed for each point, or the three
    /// components of the velocity of the first, of the second and so on, each with the energy of the turbulence there
    /// after it when that counts ([`MeanWind::with_energy`]).
    pub fn add(&mut self, weight: f64, numbers: impl Iterator<Item = f64>) {
        if !(weight > 0.0 && weight.is_finite()) {
            return;
        }
        let sum: Vec<f32> = numbers.map(|u| (u * weight) as f32).collect();
        debug_assert_eq!(sum.len(), self.numbers() * self.points.len());
        let squares = if self.each == 1 { sum.iter().step_by(self.numbers()).map(|s| s * (*s / weight as f32)).collect() } else { vec![] };
        let new = Block { samples: 1, weight, sum, squares };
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
        let (each, numbers) = (self.each, self.numbers());
        let mean = |blocks: &[Block]| -> Vec<f64> {
            let weight: f64 = blocks.iter().map(|b| b.weight).sum();
            (0..numbers * self.points.len()).map(|i| blocks.iter().map(|b| b.sum[i] as f64).sum::<f64>() / weight).collect()
        };
        let all = mean(last);
        let drift = (last.len() > 1).then(|| {
            let (a, b) = last.split_at(last.len() / 2);
            let (mut off, mut size) = (0.0, 0.0);
            for (i, ((a, b), u)) in mean(a).into_iter().zip(mean(b)).zip(&all).enumerate() {
                if i % numbers < each && u.is_finite() {
                    off += (b - a) * (b - a);
                    size += u * u;
                }
            }
            if size > 0.0 { (off / size).sqrt() } else { 0.0 }
        });
        let speed = all.chunks_exact(numbers).map(|u| u[..each].iter().map(|c| c * c).sum::<f64>().sqrt() as f32).collect();
        let deviation = (each == 1 || self.energy).then(|| {
            let weight: f64 = last.iter().map(|b| b.weight).sum();
            let square = |i: usize| last.iter().map(|b| b.squares[i] as f64).sum::<f64>() / weight;
            let of = |(i, u): (usize, &[f64])| {
                let seen = if each == 1 { square(i) - u[0] * u[0] } else { 0.0 };
                let modelled = if self.energy { 2.0 / 3.0 * u[each] } else { 0.0 };
                // (rounding; where there is no wind it stays NaN)
                let variance = if seen < 0.0 { modelled } else { seen + modelled };
                if variance < 0.0 { 0.0 } else { variance.sqrt() as f32 }
            };
            all.chunks_exact(numbers).enumerate().map(of).collect()
        });
        Some(WindMean { speed, deviation, drift, samples: last.iter().map(|b| b.samples).sum() })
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
            // half a metre a second to either side of the mean, and a whole one
            let gusty = w.deviation.unwrap();
            let some = if w.samples > 1 { 0.5 } else { 0.0 };
            assert!((gusty[0] as f64 - some).abs() < 0.1 / w.samples as f64 + 1e-3 && (gusty[1] as f64 - 2.0 * some).abs() < 0.2 / w.samples as f64 + 2e-3, "{n}: {gusty:?}");
            assert!(w.speed[2].is_nan() && gusty[2].is_nan());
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

    #[test]
    fn a_wake_that_swings_has_the_speed_of_its_mean() {
        // 4 m/s along the wind and 3 m/s to one side and the other; a point that stands in a wall; one with no swing
        let one = |side: f64| [4.0, side, 0.0, f64::NAN, f64::NAN, f64::NAN, 0.0, 0.0, -2.0];
        let mut m = MeanWind::of_velocity(three().points);
        for i in 0..200 {
            m.add(1.0, one(if i % 2 == 0 { 3.0 } else { -3.0 }).into_iter());
        }
        let w = m.over_last(0.5).unwrap();
        assert!((w.speed[0] - 4.0).abs() < 1e-5 && w.speed[1].is_nan() && (w.speed[2] - 2.0).abs() < 1e-5, "{w:?}");
        assert!(w.drift.unwrap() < 1e-6 && w.deviation.is_none(), "{w:?}");
        // a swing so slow that the two halves are to either side of the mean: 6 m/s apart where the speeds are 4 and 2
        let mut m = MeanWind::of_velocity(three().points);
        for i in 0..64 {
            m.add(1.0, one(if i < 32 { 3.0 } else { -3.0 }).into_iter());
        }
        let w = m.over_last(1.0).unwrap();
        assert!((w.speed[0] - 4.0).abs() < 1e-5 && (w.drift.unwrap() - (36.0f64 / 20.0).sqrt()).abs() < 1e-6, "{w:?}");
    }

    /// The swings that a turbulence model has count with those the run shows, and are no part of the mean or its drift.
    #[test]
    fn the_energy_of_a_turbulence_model_is_a_part_of_the_swings() {
        let points = || Arc::new(vec![[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
        // a steady run: 3 m/s to one side and 4 to the other, with k = 6 m²/s², in a calm, and outside the flow
        let mut steady = MeanWind::of_velocity(points()).with_energy();
        // one in time that swings by 1 m/s about 5, with as much again in the model (k = 1.5 m²/s²)
        let mut in_time = MeanWind::new(points()).with_energy();
        for i in 0..40 {
            steady.add(1.0, [3.0, 4.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, f64::NAN, f64::NAN, f64::NAN, f64::NAN].into_iter());
            in_time.add(1.0, [if i % 2 == 0 { 4.0 } else { 6.0 }, 1.5, 2.0, i as f64, f64::NAN, f64::NAN].into_iter());
        }
        let near = |a: f32, b: f64| (f64::from(a) - b).abs() < 1e-3;
        let w = steady.over_last(0.5).unwrap();
        let d = w.deviation.unwrap();
        assert!(near(w.speed[0], 5.0) && near(d[0], 2.0) && w.speed[1] == 0.0 && d[1] == 0.0 && w.speed[2].is_nan() && d[2].is_nan(), "{:?} {d:?}", w.speed);
        let w = in_time.over_last(0.5).unwrap();
        let d = w.deviation.unwrap();
        assert!(near(w.speed[0], 5.0) && near(d[0], 2f64.sqrt()) && near(w.speed[1], 2.0), "{:?} {d:?}", w.speed);
        // (the energy at the second point grew all the time)
        assert!(w.drift.unwrap() < 1e-6 && d[1] > 4.0 && d[2].is_nan(), "{:?} {d:?}", w.drift);
    }
}
