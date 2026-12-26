// SPDX-License-Identifier: AGPL-3.0-or-later
//! Gusts: the turbulence that a wind carries with it over land or sea.
//!
//! The wind is its mean ([`WindProfile`]) and a sum of waves that it carries along at the speed U it has at the
//! profile's reference height (Taylor's frozen turbulence; Kraichnan 1970). There are two kinds of them (Townsend 1976).
//!
//! **Eddies of the ground** bring fast air down and slow air up: they have the whole stress −u'w' = u*² of the wind. At
//! the height z they are about as large as z, so near the ground there are only small ones, and right at it none that go
//! up or down. Each is the curl of a potential that grows with the height,
//!
//! ```text
//! u' = ∇ × (f(z) b sin θ) = f a cos θ + f′ (e_z × b) sin θ,     θ = k · (x − U t) + φ,  a = k × b,
//! ```
//!
//! where f² is what von Kármán's spectrum for eddies 0.7 z long holds at the wave number of the wave. A linear map of the
//! place and of the velocity gives them their stresses (Smirnov, Shi & Celik 2001).
//!
//! **Swirls** about the vertical are the large, slow swings of the wind and its direction. They reach down to the ground
//! and carry no stress: u' = f(z) a cos θ with a level and across k. They have what the eddies leave of the variances of
//! the wind, and make the gusts as long as EN 1991-1-4, annex B, has them, L = 300 m (z/200 m)^(0.67 + 0.05 ln z₀) at the
//! profile's reference height.
//!
//! Both are free of divergence, so they come in through the face of a tunnel without a push on the air in there.
//!
//! # How strong
//!
//! Over even land the standard deviations of the wind near the ground are 2.4, 1.9 and 1.25 times the friction velocity
//! along the wind, across it and up and down, at every height (Panofsky & Dutton 1984): an intensity of some 10 % over
//! open sea, 17 % over grass and 32 % in a suburb, 10 m up. Among the trees and houses that make land rough the mean wind
//! is so slow that it would be more than one, and there it is not: the wind swings along itself by 0.6 of its speed at
//! most, as it does at their tops (Katul et al. 1998 over two forests, with those of Raupach et al. 1996).
//!
//! # The mean stays the land's
//!
//! Some of the waves take minutes to pass, and over a run that is no longer than that, a sum of random ones does not come
//! to nothing: by chance alone, the wind near the ground came out up to a third too strong. So every wave passes a whole
//! number of times over the wind whose mean is taken ([`Turbulence::repeat`]). The gusts come again after it, and at every
//! place they come in the mean of the wind is that of the land.
//!
//! Waves that pass as many times as each other swing in step, so they could add to each other at one height and take from
//! each other at the next, time after time. Each gets the phase where they do so least, and what is left is made up for by
//! their strength: every height has the stress and the swings that it should.
//!
//! # What the cells can carry
//!
//! Waves shorter than a few cells are left out. The ones that are left get the stress of the others too, so that all the
//! wind has its stress but for the lowest few cells, where the eddies are smaller than the cells
//! ([`Turbulence::carried`]).
//!
//! * R. H. Kraichnan (1970), Diffusion by a random velocity field. *Phys. Fluids* 13, 22–31.
//! * A. A. Townsend (1976), *The Structure of Turbulent Shear Flow*, 2nd ed. Cambridge University Press.
//! * A. Smirnov, S. Shi & I. Celik (2001), Random flow generation technique for large eddy simulations and
//!   particle-dynamics modeling. *J. Fluids Eng.* 123, 359–371.
//! * T. von Kármán (1948), Progress in the statistical theory of turbulence. *Proc. Natl Acad. Sci.* 34, 530–539.
//! * J. C. Kaimal, J. C. Wyngaard, Y. Izumi & O. R. Coté (1972), Spectral characteristics of surface-layer turbulence.
//!   *Q. J. R. Meteorol. Soc.* 98, 563–589.
//! * H. A. Panofsky & J. A. Dutton (1984), *Atmospheric Turbulence*. Wiley.
//! * M. R. Raupach, J. J. Finnigan & Y. Brunet (1996), Coherent eddies and turbulence in vegetation canopies: the
//!   mixing-layer analogy. *Boundary-Layer Meteorol.* 78, 351–382.
//! * G. G. Katul, C. D. Geron, C.-I. Hsieh, B. Vidakovic & A. B. Guenther (1998), Active turbulence and scalar transport
//!   near the forest–atmosphere interface. *J. Appl. Meteorol.* 37, 1533–1546.

use crate::wind::{WindProfile, KAPPA};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::f64::consts::TAU;

type V3 = [f64; 3];

/// Gusts in the wind of an inlet.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Gusts {
    /// The standard deviation of the wind along itself, as a share of its mean speed at the reference height (0.2 =
    /// 20 %). None: what the land gives, 2.4 times the friction velocity.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub intensity: Option<f64>,
    /// The length of the gusts along the wind, m (the integral length of u'). None: that of EN 1991-1-4 at the
    /// reference height.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    /// Another number gives other gusts of the same kind.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub seed: u32,
}

fn is_zero(n: &u32) -> bool {
    *n == 0
}

/// Standard deviations over the friction velocity along the wind, across it, and up and down.
const NEAR_THE_GROUND: V3 = [2.4, 1.9, 1.25];
/// The means of u'u', v'v', w'w' and u'w' of the eddies of the ground, over the friction velocity squared: all that goes
/// up and down, the whole stress, and about as much along the wind and across it as in eddies that are round.
const EDDIES: [f64; 4] = [2.6, 2.0, 1.5625, -1.0];
/// The length of the eddies of the ground over their height above it (von Kármán's, along the wind): that gives w' the
/// length of 0.34 times the height it has over land (Kaimal et al. 1972).
const EDDY: f64 = 0.7;
/// The most that the wind swings along itself, over its mean speed at the same height.
const INTENSITY: f64 = 0.6;
/// The height over which what makes a land rough takes the friction of the ground, over its roughness length. Houses and
/// trees are some ten times as tall as that, and take the most of it further down than their tops.
const TALL: f64 = 6.0;
/// The stress that the model of the eddies smaller than the cells brings down between two layers of cells, over the square
/// of how much faster the upper one is: that of Smagorinsky's with 0.14 in a wind with its gusts, as measured over land of
/// five kinds.
const SMALLER: f64 = 0.055;

/// The share of the stress of the wind that eddies the cells can hold carry at the height `z`, over cells of the size
/// `cell`: little of it below the second layer, where the air has no room to go up and down.
fn resolved(z: f64, cell: f64) -> f64 {
    1.0 - (-(z.max(0.0) / (1.15 * cell)).powi(2)).exp()
}

impl Gusts {
    /// The gusts of the wind `w` whose speed is `u_ref` at the reference height.
    pub fn of(&self, w: &WindProfile, u_ref: f64) -> Turbulence {
        let friction = w.friction_velocity(u_ref).abs();
        let along = self.intensity.map_or(NEAR_THE_GROUND[0] * friction, |i| i * u_ref.abs());
        let length = self.length.unwrap_or_else(|| w.gust_length());
        Turbulence {
            friction,
            along,
            length,
            height: w.reference_height,
            roughness: w.roughness_length,
            largest: f64::INFINITY,
            repeat: 1e3 * length,
            across: [-5.0 * length, 5.0 * length],
        }
    }

    /// What is wrong with them, in words; None when they are usable.
    pub fn problem(&self) -> Option<String> {
        if self.intensity.is_some_and(|i| !(i > 0.0 && i <= 1.0)) {
            return Some("the intensity of the gusts must be above zero and at most 1 (0.2 = 20 % of the wind)".into());
        }
        if self.length.is_some_and(|l| !(l > 0.0 && l.is_finite())) {
            return Some("the length of the gusts must be above zero".into());
        }
        None
    }
}

impl WindProfile {
    /// The length of the gusts along the wind at the reference height, m (EN 1991-1-4, B.1).
    pub fn gust_length(&self) -> f64 {
        300.0 * (self.reference_height / 200.0).powf(0.67 + 0.05 * self.roughness_length.ln())
    }
}

/// What the gusts of a wind over land are like.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Turbulence {
    /// The friction velocity, m/s: its square is the stress −u'w' at every height.
    pub friction: f64,
    /// The standard deviation of the wind along itself, m/s, the same at every height but right above the ground.
    pub along: f64,
    /// The integral length of u' along the wind, m, at the height `height` above the ground, m.
    pub length: f64,
    pub height: f64,
    /// The roughness length of the land, m.
    pub roughness: f64,
    /// No eddy and no swirl is longer than this, m: where they come in there is no room for larger ones.
    pub largest: f64,
    /// The gusts come again after this length of wind, m. Over that the wind has the mean of the land at every place: what
    /// changes more slowly is no gust, but another wind.
    pub repeat: f64,
    /// From where to where the wind comes in, m to the left of the origin as one stands with the wind in the back.
    pub across: [f64; 2],
}

/// One of the waves the gusts are the sum of, in the axes of the wind: x along it, z up.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wave {
    /// What goes with the cosine of its phase, m/s, where the strength of the wave is one.
    pub a: V3,
    /// What goes with the sine of its phase, m²/s, where its strength grows by one per m upwards.
    pub b: V3,
    /// Wave number, rad/m.
    pub k: V3,
    /// Phase at the origin at time zero, rad.
    pub phase: f64,
}

/// The gusts as layers of cells over each other have them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Field {
    pub waves: Vec<Wave>,
    /// The strength of each wave and how much it grows per m upwards: all waves of the first layer, then those of the next.
    pub layers: Vec<[f64; 2]>,
    /// The means of u'u', v'v', w'w' and u'w' in each layer, m²/s².
    pub stress: Vec<[f64; 4]>,
}

/// The least wave number, over that of the eddies: longer waves hold less than a thousandth of the energy.
const LONGEST: f64 = 0.3;
/// Shells of wave numbers.
const SHELLS: usize = 40;
/// ∫ s⁴ (1 + s²)^(−17/6) ds from zero up: the energy of von Kármán's spectrum before it is scaled, ½ B(5/2, 1/3).
const WHOLE: f64 = 1.032_515_914;
/// The length of von Kármán's eddies over one over their wave number.
const LENGTH: f64 = 1.339;

/// The share of the energy of von Kármán's spectrum at wave numbers below `x` times that of the eddies.
fn energy_below(x: f64) -> f64 {
    // an incomplete beta function of s²/(1 + s²), by its series from the end that is nearer
    let series = |t: f64, c: f64, d: f64| {
        let (mut sum, mut term) = (0.0, 1.0);
        for k in 0..60 {
            sum += term / (d + k as f64);
            term *= t * (c + k as f64) / (k as f64 + 1.0);
            if term.abs() < 1e-14 {
                break;
            }
        }
        0.5 * t.powf(d) * sum / WHOLE
    };
    let u = 1.0 / (1.0 + x * x);
    if x < 1.0 { series(1.0 - u, 2.0 / 3.0, 2.5) } else { 1.0 - series(u, -1.5, 1.0 / 3.0) }
}

/// Random numbers that are the same on every computer for the same seed (splitmix64, Steele et al. 2014).
struct Random(u64);

impl Random {
    /// At least 0 and below 1.
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Three directions at right angles to each other, turned any way with the same chance (Shoemake 1992).
    fn axes(&mut self) -> [V3; 3] {
        let (r, a, b) = (self.next(), TAU * self.next(), TAU * self.next());
        let (p, q) = ((1.0 - r).sqrt(), r.sqrt());
        let [x, y, z, w] = [p * a.sin(), p * a.cos(), q * b.sin(), q * b.cos()];
        [
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y + z * w), 2.0 * (x * z - y * w)],
            [2.0 * (x * y - z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z + x * w)],
            [2.0 * (x * z + y * w), 2.0 * (y * z - x * w), 1.0 - 2.0 * (x * x + y * y)],
        ]
    }
}

/// A map M of the place and the velocity: an even field of waves whose velocities have the variance `mean` in each
/// direction gets other stresses from it, and stays free of divergence.
struct Map {
    mean: f64,
    xx: f64,
    yy: f64,
    zz: f64,
    xz: f64,
}

impl Map {
    /// The one that gives the stresses u'u', v'v', w'w' and u'w': M M = stress / mean.
    fn to([uu, vv, ww, uw]: [f64; 4]) -> Map {
        let mean = (uu + vv + ww) / 3.0;
        // the root of a 2 × 2 matrix for u and w, and v by itself
        let (a, b, c) = (uu / mean, uw / mean, ww / mean);
        let root = (a * c - b * b).max(0.0).sqrt();
        let t = (a + c + 2.0 * root).sqrt();
        Map { mean, xx: (a + root) / t, yy: (vv / mean).sqrt(), zz: (c + root) / t, xz: b / t }
    }

    /// Velocities go this way,
    fn ahead(&self, v: V3) -> V3 {
        [self.xx * v[0] + self.xz * v[2], self.yy * v[1], self.xz * v[0] + self.zz * v[2]]
    }

    /// and wave numbers against it,
    fn back(&self, v: V3) -> V3 {
        let det = self.xx * self.zz - self.xz * self.xz;
        [(self.zz * v[0] - self.xz * v[2]) / det, v[1] / self.yy, (self.xx * v[2] - self.xz * v[0]) / det]
    }

    /// which makes a wave this many times as long at most.
    fn longest(&self) -> f64 {
        let (mean, half) = (0.5 * (self.xx + self.zz), 0.5 * (self.xx - self.zz));
        self.yy.max(mean + half.hypot(self.xz))
    }
}

/// Wave numbers from the longest waves of eddies of the length `long` to the shortest that a grid carries, in shells.
struct Shells {
    first: f64,
    step: f64,
}

impl Shells {
    fn new(long: f64, highest: f64) -> Shells {
        let first = LONGEST / (LENGTH * long);
        Shells { first, step: (highest / first).max(2.0).ln() / SHELLS as f64 }
    }

    /// The wave number where shell `i` begins.
    fn edge(&self, i: usize) -> f64 {
        self.first * (self.step * i as f64).exp()
    }

    /// The share of their energy that eddies of the length `l` have in each shell. The first has all below it, too.
    fn shares(&self, l: f64) -> Vec<f64> {
        let below: Vec<f64> = (0..=SHELLS).map(|i| if i == 0 { 0.0 } else { energy_below(LENGTH * l * self.edge(i)) }).collect();
        below.windows(2).map(|w| w[1] - w[0]).collect()
    }
}

/// The waves get at most this many times their energy, to make up for the ones that are too short.
const MOST: f64 = 10.0;
/// At how many places across the wind it is found what the waves are together, how many phases are tried for each, and how
/// many times their strengths are mended after that.
const PLACES: usize = 24;
const TURNS: usize = 16;
const ROUNDS: usize = 2;

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(v: V3) -> V3 {
    let long = dot(v, v).sqrt();
    v.map(|c| c / long)
}

/// The eddies of the ground, as waves whose strength grows with the height.
struct Eddies {
    waves: Vec<Wave>,
    /// How strong each of them is halfway down from each layer to the next, in the middle of the layer, and halfway up.
    strengths: Vec<[Vec<f64>; 3]>,
    cell: f64,
}

impl Eddies {
    /// In each shell of wave numbers three directions at right angles, turned any way, with two waves each, one along each
    /// of the other two. Together they give every component the same energy however the three are turned.
    fn new(t: &Turbulence, heights: &[f64], cell: f64, highest: f64, random: &mut Random) -> Eddies {
        let map = Map::to(EDDIES);
        let top = heights.iter().copied().fold(0.0, f64::max);
        let shells = Shells::new((EDDY * top).min(t.largest), map.longest() * highest);
        // the shell of each wave, and the part each shell would have of the stress with all the energy
        let (mut waves, mut of, mut part) = (vec![], vec![], [0.0; SHELLS]);
        for (i, part) in part.iter_mut().enumerate() {
            let axes = random.axes();
            for d in 0..3 {
                let number = shells.edge(i) * (shells.step * random.next()).exp();
                let k = t.whole_times(map.back(axes[d].map(|c| c * number)));
                // (that has turned it a little, and with it the two at right angles to it)
                let ahead = unit(map.ahead(k));
                let other = [axes[(d + 1) % 3], axes[(d + 2) % 3]].into_iter().min_by(|a, b| dot(*a, ahead).abs().total_cmp(&dot(*b, ahead).abs())).unwrap_or(axes[d]);
                let side = unit(cross(ahead, other));
                // the two are a quarter of a turn apart, so that they never swing in step
                let (phase, quarter) = (TAU * random.next(), if random.next() < 0.5 { -0.25 } else { 0.25 });
                for (side, phase) in [(side, phase), (cross(side, ahead), phase + quarter * TAU)] {
                    let a = map.ahead(side.map(|c| c * map.mean.sqrt()));
                    let k2 = dot(k, k);
                    if k2 > highest * highest {
                        continue;
                    }
                    // u' is the curl of f p sin θ with a = k × p, and that has f′ (e_z × p) sin θ, too
                    let p = cross(a, k).map(|c| c / k2);
                    waves.push(Wave { a, b: [-p[1], p[0], 0.0], k, phase });
                    of.push(i);
                    *part += 0.5 * a[0] * a[2] / EDDIES[3];
                }
            }
        }
        let strength = |z: f64| -> Vec<f64> {
            if z <= 0.0 {
                return vec![0.0; of.len()];
            }
            let shares = shells.shares((EDDY * z).min(t.largest));
            let whole: f64 = shares.iter().zip(&part).map(|(s, p)| s * p).sum();
            let more = if whole > 0.0 { (t.carried(z, cell) / whole).min(MOST) } else { 0.0 };
            of.iter().map(|i| (shares[*i] * more).sqrt()).collect()
        };
        let strengths = heights.iter().map(|z| [z - 0.5 * cell, *z, z + 0.5 * cell].map(strength)).collect();
        Eddies { waves, strengths, cell }
    }

    /// The strength of each wave in each layer and how much it grows upwards, where they are `more` times as strong.
    fn layers(&self, more: &[f64]) -> Vec<Vec<[f64; 2]>> {
        let at = |i: usize| more[i.min(more.len() - 1)];
        let layer = |(i, [below, here, above]): (usize, &[Vec<f64>; 3])| {
            let (down, up) = (0.5 * (at(i.saturating_sub(1)) + at(i)), 0.5 * (at(i) + at(i + 1)));
            (0..self.waves.len()).map(|w| [at(i) * here[w], (up * above[w] - down * below[w]) / self.cell]).collect()
        };
        self.strengths.iter().enumerate().map(layer).collect()
    }

    /// The means of u'u', v'v' and −u'w' in each layer that each wave by itself adds up to, `more` times as strong.
    fn alone(&self, more: &[f64]) -> Vec<[f64; 3]> {
        let of = |(w, [f, s]): (&Wave, &[f64; 2])| [(f * w.a[0]).powi(2) + (s * w.b[0]).powi(2), (f * w.a[1]).powi(2) + (s * w.b[1]).powi(2), -f * f * w.a[0] * w.a[2]];
        let layer = |l: &Vec<[f64; 2]>| self.waves.iter().zip(l).map(of).fold([0.0; 3], |sum, x| [0, 1, 2].map(|c| sum[c] + 0.5 * x[c]));
        self.layers(more).iter().map(layer).collect()
    }
}

/// `x` in layers whose middles are at `heights`, without what changes over less than half the height.
fn smooth(x: &[f64], heights: &[f64], cell: f64) -> Vec<f64> {
    let at = |z: &f64| {
        let near = |y: &f64| (1.0 - (y - z).abs() / (0.5 * z.abs()).max(0.1 * cell)).max(0.0);
        let [sum, all] = x.iter().zip(heights).fold([0.0; 2], |s, (x, y)| [s[0] + near(y) * x, s[1] + near(y)]);
        sum / all
    };
    heights.iter().map(at).collect()
}

/// The wind of waves that pass as many times as each other, layer by layer and place by place across the wind.
type Swing = Vec<Here>;

/// That wind in one place: what goes with the cosine of the way along it, and what goes with its sine, in each direction.
type Here = [[f64; 2]; 3];

fn add(all: &mut Swing, more: &Swing) {
    for (all, more) in all.iter_mut().flatten().zip(more.iter().flatten()) {
        *all = [all[0] + more[0], all[1] + more[1]];
    }
}

/// The mean of the product of two of them over the wind that passes, and what it is with the first a quarter of a turn on.
fn mean([a, b]: [f64; 2], [c, d]: [f64; 2]) -> [f64; 2] {
    [0.5 * (a * c + b * d), 0.5 * (b * c - a * d)]
}

impl Turbulence {
    /// The largest variance of the wind along itself at the height `z` (m), over the square of the friction velocity.
    fn most(&self, z: f64) -> f64 {
        let mean = ((z.max(0.0) + self.roughness) / self.roughness).ln() / KAPPA;
        (INTENSITY * mean).powi(2)
    }

    /// The standard deviation of the wind along itself at the height `z` (m), m/s.
    pub fn along_at(&self, z: f64) -> f64 {
        self.along.min(self.most(z).sqrt() * self.friction)
    }

    /// The share of the stress of the wind that has not reached the ground yet at the height `z` (m): all of it, but for the
    /// height of what makes the land rough, which takes the most of it where it is low.
    pub fn above_ground(&self, z: f64) -> f64 {
        let up = (z.max(0.0) / (TALL * self.roughness)).min(1.0);
        (self.most(z) / EDDIES[0]).min(1.0 - (1.0 - up).powi(2))
    }

    /// The share of the friction of the ground that the air feels below the height `z` (m), over cells of the size `cell`.
    /// What makes the land rough takes it where it is, but no lower than it can be brought down to: the eddies that the
    /// cells can hold bring what [`Turbulence::carried`] says, and the model of the smaller ones some more, which grows with
    /// how much faster the wind is in one layer of cells than in the one below it.
    pub fn held_back(&self, z: f64, cell: f64) -> f64 {
        if z <= 0.0 {
            return 0.0;
        }
        let u = |z: f64| (1.0 + z.max(0.0) / self.roughness).ln() / KAPPA;
        let faster = u(z + 0.5 * cell) - u(z - 0.5 * cell);
        (resolved(z, cell) + SMALLER * faster * faster).min(self.above_ground(z))
    }

    /// The share of the stress of the wind that the gusts carry at the height `z` (m) over cells of the size `cell`: less
    /// of it in the lowest two, where the air has no room to go up and down. So it is far down an empty tunnel too, where
    /// the lattice has made its own.
    pub fn carried(&self, z: f64, cell: f64) -> f64 {
        resolved(z, cell).min(self.above_ground(z))
    }

    /// The gusts in layers of cells of the size `cell` (m) whose middles are `heights` (m) above the ground, by waves that
    /// are at least `shortest` long (m). The same `seed` gives the same gusts.
    pub fn on(&self, heights: &[f64], cell: f64, shortest: f64, seed: u32) -> Field {
        let top = heights.iter().copied().fold(0.0, f64::max);
        if [self.friction, self.along, self.length, self.roughness, self.largest, self.repeat, cell, shortest, top].iter().any(|x| x.is_nan() || *x <= 0.0) {
            return Field { waves: vec![], layers: vec![], stress: vec![[0.0; 4]; heights.len()] };
        }
        let (mut random, highest) = (Random(seed as u64), TAU / shortest);
        // (up to the end, velocities are over the friction velocity and stresses over its square)
        let eddies = Eddies::new(self, heights, cell, highest, &mut random);
        // where the wind swings less than they alone would have it, they are weaker too
        let whole = (self.along / self.friction).powi(2);
        let along: Vec<f64> = heights.iter().map(|z| whole.min(self.most(*z))).collect();
        let mut more = vec![1.0; heights.len()];
        for _ in 0..4 {
            let now = eddies.alone(&more);
            for ((more, [uu, ..]), along) in more.iter_mut().zip(now).zip(&along) {
                if uu > *along {
                    *more *= (along / uu).sqrt();
                }
            }
        }
        let even = eddies.alone(&more);

        // the swirls have what the eddies leave of the variances of the wind, as it is on average over the layers. They are
        // as strong at each height as the wind along itself needs there
        let across = (NEAR_THE_GROUND[1] / NEAR_THE_GROUND[0]).powi(2);
        let left: Vec<[f64; 2]> = even.iter().zip(&along).map(|([u, v, _], along)| [(along - u).max(0.0), (across * along - v).max(0.0)]).collect();
        let over_ground = || (0..heights.len()).filter(|i| heights[*i] > 0.0);
        let [u, v] = over_ground().map(|i| left[i]).fold([0.0; 2], |sum, l| [sum[0] + l[0], sum[1] + l[1]]).map(|s| s / over_ground().count() as f64);
        let swirls = if u > 1e-3 * whole {
            // u' of the eddies is about as long as the height. Both together have the length asked where the wind is given
            let given = over_ground().min_by(|i, j| (heights[*i] - self.height).abs().total_cmp(&(heights[*j] - self.height).abs())).unwrap_or(0);
            let length = (whole * self.length - even[given][0] * self.height) / left[given][0].max(0.1 * u);
            self.swirls([u, v.max(0.05 * u)], length, highest, &mut random)
        } else {
            vec![]
        };
        let kept = if u > 0.0 { swirls.iter().map(|w| 0.5 * w.a[0] * w.a[0]).sum::<f64>() / u } else { 0.0 };

        let mut level: Vec<f64> = (0..heights.len()).map(|i| if u > 0.0 && heights[i] > 0.0 { left[i][0] / u } else { 0.0 }).collect();
        let layers = |more: &[f64], level: &[f64]| {
            let mut layers = eddies.layers(more);
            for (layer, level) in layers.iter_mut().zip(level) {
                layer.extend(std::iter::repeat_n([level.sqrt(), 0.0], swirls.len()));
            }
            layers
        };
        let mut waves: Vec<Wave> = eddies.waves.iter().chain(&swirls).copied().collect();
        self.turn(&mut waves, &layers(&more, &level), heights);
        // that leaves some heights with a little more or less than they should have, time after time
        let (more0, level0) = (more.clone(), level.clone());
        for _ in 0..ROUNDS {
            let stress = self.together(&waves, &layers(&more, &level), heights);
            for i in over_ground() {
                let ([uu, _, _, uw], [own, _, need]) = (stress[i], even[i]);
                // (in the lowest cells the stress is a small rest of large swings, and says nothing of how strong they are)
                if need > 0.3 {
                    more[i] = (more[i] * (need / (-uw).max(0.25 * need)).sqrt().clamp(0.7, 1.4)).clamp(0.5 * more0[i], 2.0 * more0[i]);
                }
                level[i] = (level[i] + (own + kept * left[i][0] - uu) / (kept * u).max(0.1 * whole)).clamp(0.0, 3.0 * level0[i]);
            }
            (more, level) = (smooth(&more, heights, cell), smooth(&level, heights, cell));
        }
        let layers = layers(&more, &level);
        let stress = self.together(&waves, &layers, heights);
        let u = self.friction;
        let waves = waves.into_iter().map(|w| Wave { a: w.a.map(|a| a * u), b: w.b.map(|b| b * u), ..w }).collect();
        Field { waves, layers: layers.concat(), stress: stress.into_iter().map(|s| s.map(|s| s * u * u)).collect() }
    }

    /// The wave number `k`, but for a wave that passes a whole number of times until the gusts come again, and once at
    /// least: one that takes longer would be a part of the mean of the wind at every place it comes in.
    fn whole_times(&self, k: V3) -> V3 {
        // (the same wave runs along k and against it)
        let k = if k[0] < 0.0 { k.map(|c| -c) } else { k };
        let once = TAU / self.repeat;
        [(k[0] / once).round().max(1.0) * once, k[1], k[2]]
    }

    /// Swirls whose variances along the wind and across it are `u` and `v`, and whose wind along itself is `length` m long:
    /// four level directions in each shell of wave numbers.
    fn swirls(&self, [u, v]: [f64; 2], length: f64, highest: f64, random: &mut Random) -> Vec<Wave> {
        let map = Map::to([u, v, 0.5 * (u + v), 0.0]);
        // u' is 4/3 as long in them as in eddies that turn about any axis, and the map draws it out
        let long = (length / (4.0 / 3.0 * map.xx)).max(0.1 * self.length).min(self.largest);
        let shells = Shells::new(long, map.longest() * highest);
        let mut waves = vec![];
        for (i, share) in shells.shares(long).into_iter().enumerate() {
            let turn = TAU * random.next();
            for d in 0..4 {
                let (angle, up) = (turn + 0.125 * TAU * d as f64, 2.0 * random.next() - 1.0);
                let (level, number) = ((1.0 - up * up).sqrt(), shells.edge(i) * (shells.step * random.next()).exp());
                let k = self.whole_times(map.back([angle.cos() * level, angle.sin() * level, up].map(|c| c * number)));
                let ahead = unit(map.ahead([k[0], k[1], 0.0]));
                let a = map.ahead([-ahead[1], ahead[0], 0.0].map(|c| c * (map.mean * share).sqrt()));
                let phase = TAU * random.next();
                if dot(k, k) <= highest * highest {
                    waves.push(Wave { a, b: [0.0; 3], k, phase });
                }
            }
        }
        waves
    }

    /// The waves that pass as many times as each other until the gusts come again: they swing in step at every place, time
    /// after time, and others do not.
    fn in_step(&self, waves: &[Wave]) -> Vec<Vec<usize>> {
        let mut times: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
        for (i, w) in waves.iter().enumerate() {
            times.entry((w.k[0] * self.repeat / TAU).round() as u64).or_default().push(i);
        }
        times.into_values().collect()
    }

    /// The wind of the wave `w`, which is number `i` in `layers`.
    fn swing(&self, w: &Wave, i: usize, layers: &[Vec<[f64; 2]>], heights: &[f64]) -> Swing {
        let [from, to] = self.across;
        let place = |p: usize| w.k[1] * (from + (to - from) * (p as f64 + 0.5) / PLACES as f64);
        let there: Vec<(f64, f64)> = (0..PLACES).map(|p| place(p).sin_cos()).collect();
        let mut wind = Vec::with_capacity(PLACES * layers.len());
        for (l, z) in layers.iter().zip(heights) {
            let ([f, slope], (sin, cos)) = (l[i], (w.k[2] * z + w.phase).sin_cos());
            let here = [0, 1, 2].map(|c| (f * w.a[c], slope * w.b[c])).map(|(a, b)| [a * cos + b * sin, b * cos - a * sin]);
            wind.extend(there.iter().map(|(sin, cos)| here.map(|[a, b]| [a * cos + b * sin, b * cos - a * sin])));
        }
        wind
    }

    /// Turns the waves that swing in step so that together they are as nearly as can be what each is by itself, at every
    /// height: one direction after the other, each to the best of `TURNS` phases.
    fn turn(&self, waves: &mut [Wave], layers: &[Vec<[f64; 2]>], heights: &[f64]) {
        for of in self.in_step(waves) {
            if of.iter().all(|i| waves[*i].k == waves[of[0]].k) {
                continue;
            }
            let mut wind = vec![[[0.0; 2]; 3]; PLACES * layers.len()];
            // how far off the means of u'u', v'v' and u'w' are in each layer
            let mut off = vec![[0.0; 3]; layers.len()];
            let mut left = &of[..];
            while let Some(first) = left.first() {
                // (the two along the same direction stay a quarter of a turn apart)
                let (these, others) = left.split_at(left.iter().take_while(|i| waves[**i].k == waves[*first].k).count());
                let mut own = vec![[[0.0; 2]; 3]; wind.len()];
                for i in these {
                    add(&mut own, &self.swing(&waves[*i], *i, layers, heights));
                }
                // what it adds to those means with the ones before it, as it is and a quarter of a turn on
                let with = |(own, wind): (&[Here], &[Here])| {
                    [(0, 0), (1, 1), (0, 2)].map(|(i, j)| {
                        let both = |(o, u): (&Here, &Here)| [mean(o[i], u[j]), mean(o[j], u[i])];
                        own.iter().zip(wind).flat_map(both).fold([0.0; 2], |s, m| [s[0] + m[0] / PLACES as f64, s[1] + m[1] / PLACES as f64])
                    })
                };
                let with: Vec<Here> = own.chunks(PLACES).zip(wind.chunks(PLACES)).map(with).collect();
                let after = |turn: f64| -> Vec<[f64; 3]> {
                    let (sin, cos) = turn.sin_cos();
                    off.iter().zip(&with).map(|(off, with)| [0, 1, 2].map(|c| off[c] + with[c][0] * cos + with[c][1] * sin)).collect()
                };
                // the stress counts more than the variances, and every doubling of the height as much as any other
                let cost = |off: &[[f64; 3]]| -> f64 {
                    let over_ground = off.iter().zip(heights).filter(|(_, z)| **z > 0.0);
                    over_ground.map(|([uu, vv, uw], z)| (0.1 * (uu * uu + vv * vv) + uw * uw) / z).sum()
                };
                let turns = |t: usize| t as f64 * TAU / TURNS as f64;
                let costs: Vec<f64> = (0..TURNS).map(|t| cost(&after(turns(t)))).collect();
                // the first of the best: half a turn on is often as good, and then the last digit must not choose
                let least = costs.iter().copied().fold(f64::INFINITY, f64::min);
                let best = costs.iter().position(|c| *c <= least * (1.0 + 1e-9)).map_or(0.0, turns);
                off = after(best);
                let (sin, cos) = best.sin_cos();
                own.iter_mut().flatten().for_each(|u| *u = [u[0] * cos + u[1] * sin, u[1] * cos - u[0] * sin]);
                add(&mut wind, &own);
                for i in these {
                    waves[*i].phase += best;
                }
                left = others;
            }
        }
    }

    /// The means of u'u', v'v', w'w' and u'w' of the waves together in each layer, over all the wind that passes until they
    /// come again and over the width it comes in on. The flow through all of it is held.
    fn together(&self, waves: &[Wave], layers: &[Vec<[f64; 2]>], heights: &[f64]) -> Vec<[f64; 4]> {
        let mut stress = vec![[0.0; 4]; layers.len()];
        for of in self.in_step(waves) {
            let mut wind = vec![[[0.0; 2]; 3]; PLACES * layers.len()];
            for i in of {
                add(&mut wind, &self.swing(&waves[i], i, layers, heights));
            }
            let through = wind.iter().fold([0.0; 2], |s, u| [s[0] + u[0][0], s[1] + u[0][1]]).map(|s| s / wind.len() as f64);
            for (s, row) in stress.iter_mut().zip(wind.chunks_mut(PLACES)) {
                for u in row {
                    u[0] = [u[0][0] - through[0], u[0][1] - through[1]];
                    for (s, (i, j)) in s.iter_mut().zip([(0, 0), (1, 1), (2, 2), (0, 2)]) {
                        *s += mean(u[i], u[j])[0] / PLACES as f64;
                    }
                }
            }
        }
        stress
    }
}

/// How much harder a gusty wind of the mean speed `u` rubs on the ground than a steady one, where its variances along
/// itself and across it are `uu` and `vv`: the mean of |u| u over u², for swings that are normally distributed.
pub fn gusty_friction(u: f64, uu: f64, vv: f64) -> f64 {
    let (along, across) = (uu.max(0.0).sqrt() / u, vv.max(0.0).sqrt() / u);
    // the middle of 40 slices of four deviations to each side
    let at = |i: usize| -4.0 + 0.2 * (i as f64 + 0.5);
    let weight = |x: f64| (-0.5 * x * x).exp() * 0.2 / TAU.sqrt();
    let mut sum = 0.0;
    for (x, y) in (0..40).flat_map(|i| (0..40).map(move |j| (at(i), at(j)))) {
        let (a, b) = (1.0 + along * x, across * y);
        sum += weight(x) * weight(y) * a.hypot(b) * a;
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    fn suburb() -> WindProfile {
        WindProfile { roughness_length: 0.5, ..WindProfile::default() }
    }

    /// The middles of `n` layers of cells of the size `cell`.
    fn layers(cell: f64, n: usize) -> Vec<f64> {
        (0..n).map(|i| (i as f64 + 0.5) * cell).collect()
    }

    /// The part of the energy below a wave number goes as its fifth power at first, and what is left beyond one as its
    /// power of −2/3 in the end.
    #[test]
    fn the_spectrum_of_von_karman() {
        assert!((energy_below(0.02) / (0.02f64.powi(5) / 5.0 / WHOLE) - 1.0).abs() < 2e-3);
        for x in [200.0f64, 1e3, 1e5] {
            let left = 1.0 - energy_below(x);
            assert!((left / (1.5 * x.powf(-2.0 / 3.0) / WHOLE) - 1.0).abs() < 1e-3, "{x}: {left}");
        }
        assert!(energy_below(LONGEST) < 1e-3);
        // the two series meet, and by Simpson's rule 0.35060870 of it lies below 3
        assert!((energy_below(1.0) - energy_below(1.0 - 1e-9)).abs() < 1e-8 && (energy_below(3.0) - 0.350_608_70).abs() < 1e-8);
    }

    /// The air feels all of the friction of the ground: over cells larger than what makes the land rough in the lowest two of
    /// them, the more of it in the first the larger they are, and over smaller ones where that is.
    #[test]
    fn the_friction_of_the_ground_is_near_it() {
        // (over a suburb, whose roughness length is 0.5 m)
        let t = Gusts::default().of(&suburb(), 10.0);
        for (cell, first) in [(2.0, 0.765), (5.0, 0.845), (16.5, 0.898)] {
            let all = [0.0, cell, 2.0 * cell, 9.0 * cell].map(|z| t.held_back(z, cell));
            assert!(all[0] == 0.0 && (all[1] - first).abs() < 0.002 && all[2..] == [1.0; 2], "{cell}: {all:?}");
        }
        for cell in [0.05, 0.2, 0.5] {
            let at: Vec<f64> = (0..100).map(|i| f64::from(i) * cell).collect();
            let all: Vec<f64> = at.iter().map(|z| t.held_back(*z, cell)).collect();
            assert!(all.windows(2).all(|w| w[0] <= w[1]) && all[0] == 0.0, "{cell}: {all:?}");
            let gone = at.iter().zip(&all).all(|(z, a)| if *z < 2.999 { *a < 1.0 } else { *a == 1.0 });
            assert!(gone && at.iter().zip(&all).all(|(z, a)| *a <= t.above_ground(*z)), "{cell}: {all:?}");
        }
    }

    /// Whatever the seed and the cells, the gusts are free of divergence, the wind has all its stress but for the lowest
    /// cells, and what goes up and down in it falls to nothing at the ground.
    #[test]
    fn the_wind_has_its_stresses_at_every_height() {
        let t = Gusts::default().of(&suburb(), 10.0);
        let u = suburb().friction_velocity(10.0);
        assert!((t.along / 10.0 - 0.323).abs() < 0.001 && t.friction == u, "{t:?}");
        // 2.4 times the friction velocity high up, and no more than 0.6 of the mean wind near the ground
        assert!((t.along_at(10.0) - t.along).abs() < 1e-12 && (t.along_at(0.5) - 0.6 * suburb().speed(10.0, 0.5)).abs() < 1e-12 && t.along_at(0.0) == 0.0);
        // cells, layers, and the share of the variances along the wind and across it that waves of six cells and longer hold,
        // more or less
        for (cell, n, held, off) in [(2.0, 60, [0.94, 0.97], 0.05), (0.5, 160, [0.98, 0.99], 0.05), (8.0, 12, [0.815, 0.90], 0.16)] {
            let heights = layers(cell, n);
            for seed in 0..3 {
                let f = t.on(&heights, cell, 6.0 * cell, seed);
                assert_eq!(f, t.on(&heights, cell, 6.0 * cell, seed));
                assert_ne!(f, t.on(&heights, cell, 6.0 * cell, seed + 1));
                let long = |v: V3| dot(v, v).sqrt();
                for w in &f.waves {
                    let (along, up) = (dot(w.a, w.k) / (long(w.a) * long(w.k)), (w.a[2] + dot(w.b, w.k)) / long(w.a));
                    assert!(along.abs() < 1e-12 && up.abs() < 1e-12 && w.b[2] == 0.0, "{w:?}: {along:e} {up:e}");
                    assert!(long(w.k) * 6.0 * cell <= TAU * 1.000001);
                }
                let mut below = 0.0;
                for (i, s) in f.stress.iter().enumerate() {
                    let [along, across, up, stress] = s.map(|s| s / (u * u));
                    let at = format!("{} m over cells of {cell} m, seed {seed}: {along:.3} {across:.3} {up:.3} {stress:.3}", heights[i]);
                    let asked = t.carried(heights[i], cell);
                    // the stress grows from the ground up, less than asked where the waves are too long for the height
                    assert!(-stress < asked + 0.07 && -stress > below - 0.07 && (i < 4 || -stress > asked - 0.07), "{at}");
                    below = -stress;
                    // up and down by 1.25 times the friction velocity, and by nothing at the ground
                    assert!(if i == 0 { up < 0.1 } else { up < 2.4 } && (i < 8 || (up - 1.5625).abs() < 0.4), "{at}");
                    // along the wind by not much more than the land lets it: the flow that is held adds a little
                    let mean = suburb().speed(10.0, heights[i]) / u;
                    assert!(along.sqrt() < 1.4 * INTENSITY * mean, "{at}, and the wind {mean:.2}");
                    if i >= 8 {
                        assert!((along / 5.76 - held[0]).abs() < off && (across / 3.61 - held[1]).abs() < 0.08 + 2.0 * off, "{at}");
                    }
                }
            }
        }
        // in a wind that is twice as calm all of it is
        let calm = Gusts { intensity: Some(0.1), ..Gusts::default() }.of(&suburb(), 10.0);
        let f = calm.on(&layers(2.0, 60), 2.0, 12.0, 0);
        assert!(f.stress.iter().all(|s| s[0] <= 1.1 && -s[3] < 0.5 * u * u), "{:?}", f.stress);
        // no wind, no gusts
        assert!(Gusts::default().of(&suburb(), 0.0).on(&layers(2.0, 5), 2.0, 12.0, 0).waves.is_empty());
    }

    /// Where the gusts come again after a few of the largest, the wind has the mean of the land at every place, and no
    /// height much more or less of the stress than it should: found by adding all waves up wherever they pass.
    #[test]
    fn the_mean_of_the_wind_stays_the_lands() {
        let (cell, width) = (4.0, 80.0);
        let mut t = Gusts::default().of(&suburb(), 10.0);
        (t.largest, t.repeat, t.across) = (40.0, 400.0, [-10.0, width - 10.0]);
        let (heights, u) = (layers(cell, 20), t.friction);
        for seed in 0..3 {
            let f = t.on(&heights, cell, 6.0 * cell, seed);
            // (the shortest wave passes 16 times, so the products of two of them are summed up exactly)
            let steps = 40;
            let mut mean = vec![[0.0; 3]; PLACES * heights.len()];
            let mut stress = vec![[0.0; 4]; heights.len()];
            for s in 0..steps {
                let x = t.repeat * s as f64 / steps as f64;
                let mut wind = vec![[0.0; 3]; mean.len()];
                for (i, wind) in wind.iter_mut().enumerate() {
                    let (layer, y) = (i / PLACES, t.across[0] + width * ((i % PLACES) as f64 + 0.5) / PLACES as f64);
                    for (w, [strength, slope]) in f.waves.iter().zip(&f.layers[layer * f.waves.len()..]) {
                        let (sin, cos) = (dot(w.k, [x, y, heights[layer]]) + w.phase).sin_cos();
                        *wind = [0, 1, 2].map(|c| wind[c] + strength * w.a[c] * cos + slope * w.b[c] * sin);
                    }
                }
                let through = wind.iter().map(|w| w[0]).sum::<f64>() / wind.len() as f64;
                for (i, w) in wind.iter().enumerate() {
                    mean[i] = [0, 1, 2].map(|c| mean[i][c] + w[c] / steps as f64);
                    let w = [w[0] - through, w[1], w[2]];
                    for (s, (a, b)) in stress[i / PLACES].iter_mut().zip([(0, 0), (1, 1), (2, 2), (0, 2)]) {
                        *s += w[a] * w[b] / (steps * PLACES) as f64;
                    }
                }
            }
            assert!(mean.iter().flatten().all(|m| m.abs() < 1e-9), "seed {seed}");
            for (i, (got, said)) in stress.iter().zip(&f.stress).enumerate() {
                assert!(got.iter().zip(said).all(|(g, s)| (g - s).abs() < 1e-9), "{got:?} {said:?}");
                let (along, stress) = (got[0] / (u * u), -got[3] / (u * u));
                assert!(along < 1.4 * 5.76 && (i < 4 || (stress - 1.0).abs() < 0.3), "{} m, seed {seed}: {along:.3} {stress:.3}", heights[i]);
            }
        }
    }

    /// The wind that passes a point is the field along a line (Taylor), and its correlation along the line sums up to the
    /// length: that of EN 1991-1-4 for the wind along itself, and a third of the height for the air that goes up and down.
    #[test]
    fn the_gusts_are_as_long_as_asked() {
        let t = Gusts::default().of(&suburb(), 10.0);
        let (cell, seeds) = (1.0, 100);
        let heights = layers(cell, 40);
        let fields: Vec<Field> = (0..seeds).map(|seed| t.on(&heights, cell, 2.0, seed)).collect();
        // the correlation is summed up to `end`, where next to nothing is left of it, with a window (1 − x/end) that lets the
        // longest waves out softly
        let length = |c: usize, layer: usize, end: f64| {
            let (mut sum, mut whole) = (0.0, 0.0);
            for f in &fields {
                for (w, [s, slope]) in f.waves.iter().zip(&f.layers[layer * f.waves.len()..]) {
                    let part = 0.5 * ((s * w.a[c]).powi(2) + (slope * w.b[c]).powi(2));
                    sum += part * (1.0 - (w.k[0] * end).cos()) / (w.k[0] * w.k[0] * end).max(1e-12);
                    whole += part;
                }
            }
            sum / whole
        };
        // (the window takes a tenth: some of the swirls go on far along the wind)
        let (along, across) = (length(0, 10, 2000.0), length(1, 10, 2000.0));
        assert!((t.length - 44.7).abs() < 0.1 && (along / t.length - 0.9).abs() < 0.12 && across < 0.4 * along, "{along} {across}");
        for layer in [10, 30] {
            let up = length(2, layer, 6.0 * heights[layer]) / heights[layer];
            assert!((up - 0.37).abs() < 0.05, "{up} at {} m", heights[layer]);
        }
    }

    /// EN 1991-1-4, B.1, and what a user can get wrong.
    #[test]
    fn the_length_over_land_and_sea() {
        let at = |z0: f64, z: f64| WindProfile { roughness_length: z0, reference_height: z, ..WindProfile::default() }.gust_length();
        assert!((at(0.05, 200.0) - 300.0).abs() < 1e-9);
        // category II (0.05 m): α = 0.52, so 63 m at 10 m; category IV (1 m): 0.67
        assert!((at(0.05, 10.0) - 63.1).abs() < 0.5 && (at(1.0, 10.0) - 40.3).abs() < 0.3, "{} {}", at(0.05, 10.0), at(1.0, 10.0));
        assert!(Gusts::default().problem().is_none());
        assert!(Gusts { intensity: Some(20.0), ..Gusts::default() }.problem().unwrap().contains("20 % of the wind"));
        assert!(Gusts { length: Some(0.0), ..Gusts::default() }.problem().unwrap().contains("length"));
        assert_eq!(serde_json::to_string(&Gusts::default()).unwrap(), "{}");
        assert!(serde_json::from_str::<Gusts>("{\"lenght\": 3}").is_err());
    }

    /// For swings along the wind only, the mean of |u| u over u² is (1 + s²) erf(1/(s√2)) + s √(2/π) exp(−1/(2 s²)).
    #[test]
    fn a_gusty_wind_rubs_harder() {
        assert!((gusty_friction(5.0, 0.0, 0.0) - 1.0).abs() < 1e-3);
        // erf(√2) and erf(1/√2) for s = 0.5 and s = 1
        for (s, erf) in [(0.5f64, 0.954_499_736), (1.0, 0.682_689_492)] {
            let want = (1.0 + s * s) * erf + s * (2.0 / std::f64::consts::PI).sqrt() * (-0.5 / (s * s)).exp();
            let got = gusty_friction(3.0, (3.0 * s).powi(2), 0.0);
            assert!((got / want - 1.0).abs() < 2e-3, "{s}: {got} {want}");
        }
        // and swings across it add to that
        assert!((gusty_friction(2.68, 4.81, 2.24) - 1.711).abs() < 0.002);
    }
}
