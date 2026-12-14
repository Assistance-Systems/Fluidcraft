// SPDX-License-Identifier: AGPL-3.0-or-later
//! The broad phase of the particle contacts: a uniform grid of cubic bins one largest diameter
//! wide, so two spheres that touch sit in the same or neighbouring bins, and finding every
//! contact costs O(N) (the "cell list" or linked-cell method of molecular dynamics: Allen and
//! Tildesley 1987, "Computer Simulation of Liquids", Oxford University Press, §5.3).
//!
//! The bins are not stored over the whole domain: each occupied bin is hashed into a table
//! twice as long as the particle count (Teschner, Heidelberger, Müller, Pomeranets and Gross
//! 2003, "Optimized spatial hashing for collision detection of deformable objects", Proc.
//! Vision, Modeling, Visualization, 47–54), so a few particles flying far from the others cost
//! nothing. Bins that share a slot are told apart by their coordinates.

use fluidcraft_mesh::geom::V3;

/// Particles sorted into hashed bins.
#[derive(Clone, Debug, Default)]
pub struct Grid {
    inv_h: f64,
    mask: usize,
    /// Where each slot's particles start in `items` (one more entry than slots).
    start: Vec<u32>,
    items: Vec<u32>,
    bins: Vec<[i64; 3]>,
    fill: Vec<u32>,
}

fn slot(b: [i64; 3], mask: usize) -> usize {
    let h = (b[0].wrapping_mul(73_856_093)) ^ (b[1].wrapping_mul(19_349_663)) ^ (b[2].wrapping_mul(83_492_791));
    (h as u64 as usize) & mask
}

impl Grid {
    /// Sort the points `xs` into bins of width `h` (> 0).
    pub fn build(xs: &[V3], h: f64) -> Grid {
        let mut g = Grid::default();
        g.rebuild(xs, h);
        g
    }

    /// Sort again, reusing the storage.
    pub fn rebuild(&mut self, xs: &[V3], h: f64) {
        let n = xs.len();
        let slots = (2 * n).next_power_of_two().max(16);
        self.inv_h = 1.0 / h;
        self.mask = slots - 1;
        let inv_h = self.inv_h;
        self.bins.clear();
        self.bins.extend(xs.iter().map(|x| x.map(|c| (c * inv_h).floor() as i64)));
        self.start.clear();
        self.start.resize(slots + 1, 0);
        for b in &self.bins {
            self.start[slot(*b, self.mask) + 1] += 1;
        }
        for k in 0..slots {
            self.start[k + 1] += self.start[k];
        }
        self.items.clear();
        self.items.resize(n, 0);
        self.fill.clear();
        self.fill.extend_from_slice(&self.start);
        for (i, b) in self.bins.iter().enumerate() {
            let s = slot(*b, self.mask);
            self.items[self.fill[s] as usize] = i as u32;
            self.fill[s] += 1;
        }
    }

    /// The bin of point `x`.
    pub fn bin(&self, x: V3) -> [i64; 3] {
        x.map(|c| (c * self.inv_h).floor() as i64)
    }

    /// Every particle in the 27 bins round point `x`'s bin, each once.
    pub fn around(&self, x: V3, mut visit: impl FnMut(usize)) {
        if self.items.is_empty() {
            return;
        }
        let b = self.bin(x);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let nb = [b[0] + dx, b[1] + dy, b[2] + dz];
                    let s = slot(nb, self.mask);
                    for &j in &self.items[self.start[s] as usize..self.start[s + 1] as usize] {
                        if self.bins[j as usize] == nb {
                            visit(j as usize);
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;
    use fluidcraft_mesh::geom::{norm, sub};

    /// The grid finds exactly the pairs a search of all pairs finds.
    #[test]
    fn finds_every_close_pair() {
        let mut r = Rng::new(5, 0);
        let xs: Vec<V3> = (0..600).map(|_| [r.uniform() * 0.3, r.uniform() * 0.2, r.uniform() * 0.1 - 5.0]).collect();
        let h = 0.02;
        let g = Grid::build(&xs, h);
        let mut found = 0;
        for i in 0..xs.len() {
            let mut near = vec![];
            g.around(xs[i], |j| {
                if j != i && norm(sub(xs[i], xs[j])) < h {
                    near.push(j)
                }
            });
            let all: Vec<usize> = (0..xs.len()).filter(|&j| j != i && norm(sub(xs[i], xs[j])) < h).collect();
            near.sort();
            assert_eq!(near, all);
            found += all.len();
        }
        assert!(found > 100, "{found}");
    }
}
