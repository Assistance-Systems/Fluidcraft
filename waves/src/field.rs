// SPDX-License-Identifier: AGPL-3.0-or-later
//! A wave placed in a simulation: still water level, up direction, heading, phase origin and a
//! smooth start.

use crate::irregular::{IrregularSpec, IrregularWave};
use crate::regular::{CurrentCriterion, RegularWave, Theory};
use crate::Wave;
use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// What the user asks for: stored in case files.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum WaveSpec {
    /// A regular wave of height H (m) and period T (s).
    Regular {
        height: f64,
        period: f64,
        /// None: the simplest theory within 2 % of the exact (stream-function) wave.
        #[serde(default)]
        theory: Option<Theory>,
        #[serde(default)]
        current: CurrentCriterion,
    },
    /// An irregular sea from a spectrum.
    Irregular(IrregularSpec),
}

/// Tolerance of the automatic theory choice.
pub const AUTO_TOLERANCE: f64 = 0.02;

impl WaveSpec {
    /// Build the wave in water of depth `depth` with gravity `g`. Returns the wave and, for an
    /// automatic theory, the reason it was chosen.
    pub fn build(&self, depth: f64, g: f64) -> Result<(Arc<dyn Wave>, Option<String>), String> {
        match self {
            WaveSpec::Regular { height, period, theory, current } => {
                let (th, why) = match theory {
                    Some(t) => (*t, None),
                    None => {
                        let r = crate::choose::recommend(*height, *period, depth, *current, AUTO_TOLERANCE, g)?;
                        (r.theory, Some(format!("{}: {}", r.theory.label(), r.reason)))
                    }
                };
                Ok((Arc::new(RegularWave::with_gravity(th, *height, *period, depth, *current, g)?), why))
            }
            WaveSpec::Irregular(spec) => Ok((Arc::new(IrregularWave::with_gravity(spec.clone(), depth, g)?), None)),
        }
    }
}

/// Smooth start: the wave grows from calm water over `duration` seconds with a half-cosine,
/// so the solver is not hit by a sudden full wave.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Ramp {
    pub duration: f64,
}

impl Ramp {
    pub fn factor(&self, t: f64) -> f64 {
        if self.duration <= 0.0 || t >= self.duration {
            1.0
        } else if t <= 0.0 {
            0.0
        } else {
            0.5 * (1.0 - (std::f64::consts::PI * t / self.duration).cos())
        }
    }
}

/// A wave in the coordinates of a simulation.
#[derive(Clone, Debug)]
pub struct WaveField {
    pub wave: Arc<dyn Wave>,
    /// Still water level: height along `up` of the calm surface, m.
    pub level: f64,
    /// Unit vector against gravity.
    pub up: [f64; 3],
    /// Unit horizontal vector the waves travel along.
    pub heading: [f64; 3],
    /// A point where the wave phase is zero at t = 0 (a crest there for regular waves).
    pub origin: [f64; 3],
    pub ramp: Ramp,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = dot(a, a).sqrt();
    if n < 1e-300 {
        a
    } else {
        [a[0] / n, a[1] / n, a[2] / n]
    }
}

impl WaveField {
    /// `heading` is made horizontal (perpendicular to `up`) and unit length.
    pub fn new(wave: Arc<dyn Wave>, level: f64, up: [f64; 3], heading: [f64; 3], origin: [f64; 3], ramp: Ramp) -> Result<WaveField, String> {
        let up = unit(up);
        let h = dot(heading, up);
        let heading = [heading[0] - h * up[0], heading[1] - h * up[1], heading[2] - h * up[2]];
        if dot(heading, heading) < 1e-20 {
            return Err("the wave heading must not point up or down".into());
        }
        Ok(WaveField { wave, level, up, heading: unit(heading), origin, ramp })
    }

    /// Horizontal direction across the waves (right-handed: heading, side, up).
    pub fn side(&self) -> [f64; 3] {
        cross(self.up, self.heading)
    }

    /// Position in the wave's frame: (along, across, height above still water).
    pub fn local(&self, p: [f64; 3]) -> [f64; 3] {
        let r = [p[0] - self.origin[0], p[1] - self.origin[1], p[2] - self.origin[2]];
        let z = dot(p, self.up) - self.level;
        [dot(r, self.heading), dot(r, self.side()), z]
    }

    /// Height of the surface along `up` above the horizontal position of `p`, at time t.
    pub fn surface(&self, p: [f64; 3], t: f64) -> f64 {
        let l = self.local(p);
        self.level + self.ramp.factor(t) * self.wave.elevation(l[0], l[1], t)
    }

    /// Water velocity at `p`, time t, in simulation coordinates (above the surface: the surface
    /// velocity).
    pub fn velocity(&self, p: [f64; 3], t: f64) -> [f64; 3] {
        let r = self.ramp.factor(t);
        let mut l = self.local(p);
        // Under a ramped surface: evaluate at the same relative depth of the full wave.
        if r < 1.0 {
            let eta_full = self.wave.elevation(l[0], l[1], t);
            let d = self.wave.depth();
            let eta = r * eta_full;
            if l[2] > -d {
                let s = (l[2] + d) / (eta + d).max(1e-12);
                l[2] = -d + s * (eta_full + d);
            }
        }
        let v = self.wave.velocity(l, t);
        let (h, s) = (self.heading, self.side());
        let mut out = [0.0; 3];
        for i in 0..3 {
            out[i] = r * (v[0] * h[i] + v[1] * s[i] + v[2] * self.up[i]);
        }
        out
    }

    /// Water fraction of a cell spanning heights [lo, hi] (along `up`) at horizontal position
    /// of `p`: the share of the span below the surface.
    pub fn fraction(&self, p: [f64; 3], lo: f64, hi: f64, t: f64) -> f64 {
        let s = self.surface(p, t);
        if hi <= lo {
            return if dot(p, self.up) <= s { 1.0 } else { 0.0 };
        }
        ((s - lo) / (hi - lo)).clamp(0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::regular::Theory;

    #[test]
    fn frame_and_ramp() {
        let w = Arc::new(RegularWave::new(Theory::Airy, 1.0, 5.0, 10.0, CurrentCriterion::Eulerian(0.0)).unwrap());
        // y up, waves along −x.
        let f = WaveField::new(w, 2.0, [0.0, 1.0, 0.0], [-1.0, 0.3, 0.0], [0.0; 3], Ramp { duration: 10.0 }).unwrap();
        assert_eq!(f.heading, [-1.0, 0.0, 0.0]);
        assert!((f.surface([0.0, 0.0, 0.0], 20.0) - 2.5).abs() < 1e-12);
        assert!((f.surface([0.0, 0.0, 0.0], 0.0) - 2.0).abs() < 1e-12);
        // Velocity under the crest points along the heading.
        let v = f.velocity([0.0, 1.0, 0.0], 20.0);
        assert!(v[0] < 0.0 && v[1].abs() < 1e-12);
        assert_eq!(f.fraction([0.0, 2.0, 0.0], 2.0, 3.0, 20.0), 0.5);
    }

    #[test]
    fn spec_round_trip_and_auto_theory() {
        let spec = WaveSpec::Regular { height: 0.1, period: 2.0, theory: None, current: CurrentCriterion::default() };
        let json = serde_json::to_string(&spec).unwrap();
        assert_eq!(serde_json::from_str::<WaveSpec>(&json).unwrap(), spec);
        let (_, why) = spec.build(5.0, crate::G).unwrap();
        assert!(why.unwrap().starts_with("Linear"));
    }
}
