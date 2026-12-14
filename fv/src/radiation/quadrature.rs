// SPDX-License-Identifier: AGPL-3.0-or-later
//! Level-symmetric S_N quadrature sets for the discrete ordinates method.
//!
//! An S_N set puts N/2 direction cosines μ_1 < … < μ_{N/2} on each axis; the directions of one
//! octant are (μ_i, μ_j, μ_k) with i + j + k = N/2 + 2, which makes them unit vectors, and the
//! set is the same under any swap of the axes and any change of sign. That gives N(N+2)
//! directions over the sphere: 24 for S4, 48 for S6, 80 for S8. Directions that are
//! permutations of each other share a weight, and the weights are fitted so that the set
//! integrates the zeroth, first and second moments exactly: Σ w = 4π, Σ w s = 0,
//! Σ_{s_x>0} w s_x = π (the half-range flux, which makes a black wall emit σ T⁴), and
//! Σ w s_x² = 4π/3.
//!
//! The values are the classic level-symmetric sets (Lathrop & Carlson 1965, Los Alamos report
//! LA-3186) as used for radiative transfer by Fiveland (1984), J. Heat Transfer 106, 699–706,
//! and tabulated in Modest, *Radiative Heat Transfer* (3rd ed., 2013), the chapter on the
//! discrete ordinates method, with the weights normalised to 4π. The seven digits of the tables
//! are rounded here to exact moments: the weights are scaled to sum to 4π and the directions to
//! unit length.

use crate::V3;
use std::f64::consts::PI;

/// One direction of a quadrature set.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Direction {
    /// Unit vector.
    pub s: V3,
    /// Solid-angle weight, sr.
    pub w: f64,
}

/// Direction cosines of the levels and the weight of each point class (the sorted level
/// indices, from 1, of one point of the class).
#[allow(clippy::type_complexity)]
fn table(order: usize) -> Option<(&'static [f64], &'static [([usize; 3], f64)])> {
    Some(match order {
        4 => (&[0.295_875_9, 0.908_248_3], &[([1, 1, 2], std::f64::consts::FRAC_PI_6)]),
        6 => (&[0.183_867_0, 0.695_051_4, 0.965_601_3], &[([1, 1, 3], 0.160_951_7), ([1, 2, 2], 0.362_646_9)]),
        8 => (&[0.142_255_5, 0.577_350_3, 0.804_008_7, 0.979_554_3], &[([1, 1, 4], 0.171_235_9), ([1, 2, 3], 0.099_228_4), ([2, 2, 2], 0.461_717_9)]),
        _ => return None,
    })
}

/// The level-symmetric S_N set of `order` (4, 6 or 8) over the whole sphere. With `half_z`, only
/// the directions with s_z > 0, at twice their weight: the set for a 2D domain in the xy plane,
/// whose solution is the same for s_z and −s_z.
pub fn level_symmetric(order: usize, half_z: bool) -> Option<Vec<Direction>> {
    let (mu, classes) = table(order)?;
    let levels = order / 2;
    let mut octant = vec![];
    for i in 1..=levels {
        for j in 1..=levels {
            for k in 1..=levels {
                if i + j + k != levels + 2 {
                    continue;
                }
                let mut key = [i, j, k];
                key.sort_unstable();
                let w = classes.iter().find(|c| c.0 == key)?.1;
                octant.push(([mu[i - 1], mu[j - 1], mu[k - 1]], w));
            }
        }
    }
    let mut dirs = vec![];
    for sx in [1.0, -1.0] {
        for sy in [1.0, -1.0] {
            for sz in [1.0, -1.0] {
                if half_z && sz < 0.0 {
                    continue;
                }
                for (s, w) in &octant {
                    let v = [sx * s[0], sy * s[1], sz * s[2]];
                    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                    dirs.push(Direction { s: [v[0] / n, v[1] / n, v[2] / n], w: if half_z { 2.0 * w } else { *w } });
                }
            }
        }
    }
    let total: f64 = dirs.iter().map(|d| d.w).sum();
    for d in &mut dirs {
        d.w *= 4.0 * PI / total;
    }
    Some(dirs)
}

/// The direction of `dirs` closest to `s` (the mirror image of a direction in a plane normal to
/// an axis is in the set itself).
pub fn nearest(dirs: &[Direction], s: V3) -> usize {
    let dot = |a: V3| a[0] * s[0] + a[1] * s[1] + a[2] * s[2];
    (0..dirs.len()).max_by(|&a, &b| dot(dirs[a].s).total_cmp(&dot(dirs[b].s))).unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn level_symmetric_sets_integrate_the_moments() {
        for (order, count) in [(4, 24), (6, 48), (8, 80)] {
            for half in [false, true] {
                let d = level_symmetric(order, half).unwrap();
                assert_eq!(d.len(), if half { count / 2 } else { count }, "S{order}");
                let w: f64 = d.iter().map(|x| x.w).sum();
                assert!((w - 4.0 * PI).abs() < 1e-12, "S{order}: Σw = {w}");
                for a in 0..3 {
                    // first moments vanish in the plane; out of it the half set is one-sided
                    let first: f64 = d.iter().map(|x| x.w * x.s[a]).sum();
                    if !(half && a == 2) {
                        assert!(first.abs() < 1e-12, "S{order} axis {a}: Σ w s = {first}");
                    }
                    // half-range flux π (a black wall emits σT⁴) and second moment 4π/3
                    let half_range: f64 = d.iter().filter(|x| x.s[a] > 0.0).map(|x| x.w * x.s[a]).sum();
                    if !(half && a == 2) {
                        assert!((half_range - PI).abs() < 2e-6, "S{order} axis {a}: half-range {half_range}");
                    }
                    let second: f64 = d.iter().map(|x| x.w * x.s[a] * x.s[a]).sum();
                    assert!((second - 4.0 * PI / 3.0).abs() < 2e-6, "S{order} axis {a}: second moment {second}");
                }
                for x in &d {
                    assert!((x.s[0].powi(2) + x.s[1].powi(2) + x.s[2].powi(2) - 1.0).abs() < 1e-12);
                }
            }
        }
        assert!(level_symmetric(5, false).is_none());
    }

    #[test]
    fn mirror_images_are_in_the_set() {
        let d = level_symmetric(6, false).unwrap();
        for (m, x) in d.iter().enumerate() {
            let r = nearest(&d, [-x.s[0], x.s[1], x.s[2]]);
            assert!(r != m && (d[r].s[0] + x.s[0]).abs() < 1e-12 && (d[r].s[1] - x.s[1]).abs() < 1e-12);
        }
    }
}
