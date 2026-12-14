// SPDX-License-Identifier: AGPL-3.0-or-later
//! Particle tracks for scenes ("Particle tracks"): the paths of a run's particles as lines,
//! and the parcels in the flow now (transient runs) as small crosses, with the values to colour
//! them by: a particle quantity ([`TRACK_QUANTITIES`]) or a flow field sampled along them.

use crate::geom::{Valued, V3};
use crate::interp::Sampler;
use crate::prim::LineSet;
use fluidcraft_case::particles::{ParticleResults, TRACK_QUANTITIES};

/// The particle quantity a colour field names, as an index into [`TRACK_QUANTITIES`].
pub fn quantity(name: &str) -> Option<usize> {
    TRACK_QUANTITIES.iter().position(|q| q.0 == name)
}

/// A per-point column of a track, or NaN (not drawn in colour) where the track has none.
fn column(v: &[f32], n: usize) -> Vec<f64> {
    if v.len() == n {
        v.iter().map(|x| f64::from(*x)).collect()
    } else {
        vec![f64::NAN; n]
    }
}

/// How to colour tracks: by a particle quantity or by a flow field.
pub enum Colour<'a> {
    None,
    Quantity(usize),
    Field(&'a Sampler<1>),
}

/// The tracks (when `tracks`) and the parcels in the flow (when `parcels`, as crosses `size`
/// wide) of the injectors named in `only` (all when empty), with a value per point for
/// `colour`.
pub fn lines(r: &ParticleResults, only: &[String], tracks: bool, parcels: bool, colour: Colour, size: f64) -> Valued<LineSet> {
    let keep = |i: u32| only.is_empty() || r.injectors.get(i as usize).is_some_and(|n| only.contains(n));
    let mut out = Valued::<LineSet>::default();
    let sample = |s: &Sampler<1>, pts: &[V3]| -> Vec<f64> {
        let mut hint = None;
        pts.iter()
            .map(|x| {
                hint = s.locate(*x, hint);
                hint.map_or(f64::NAN, |h| s.value(h, *x)[0])
            })
            .collect()
    };
    if tracks {
        for t in r.tracks.iter().filter(|t| keep(t.injector)) {
            let pts: Vec<V3> = t.points.iter().map(|p| p.map(f64::from)).collect();
            let vals: Option<Vec<f64>> = match colour {
                Colour::None => None,
                Colour::Quantity(0) => Some(t.speed.iter().map(|v| f64::from(*v)).collect()),
                // droplets that break up or evaporate change size along the track
                Colour::Quantity(1) if t.diameters.len() == pts.len() => Some(t.diameters.iter().map(|v| f64::from(*v)).collect()),
                Colour::Quantity(1) => Some(vec![t.diameter; pts.len()]),
                Colour::Quantity(3) => Some(column(&t.temperature, pts.len())),
                Colour::Quantity(4) => Some(column(&t.weber, pts.len())),
                Colour::Quantity(_) => Some(t.time.iter().map(|v| f64::from(*v)).collect()),
                Colour::Field(s) => Some(sample(s, &pts)),
            };
            out.push(&pts, vals.as_deref());
        }
    }
    if parcels {
        let h = 0.5 * size;
        for p in r.parcels.iter().filter(|p| keep(p.injector)) {
            let x = p.position.map(f64::from);
            let v = match colour {
                Colour::None => None,
                Colour::Quantity(0) => Some(p.velocity.iter().map(|v| f64::from(*v) * f64::from(*v)).sum::<f64>().sqrt()),
                Colour::Quantity(1) => Some(f64::from(p.diameter)),
                Colour::Quantity(3) => Some(if p.temperature > 0.0 { f64::from(p.temperature) } else { f64::NAN }),
                Colour::Quantity(4) => Some(if p.weber > 0.0 { f64::from(p.weber) } else { f64::NAN }),
                Colour::Quantity(_) => Some(f64::from(p.age)),
                Colour::Field(s) => Some(sample(s, &[x])[0]),
            };
            for k in 0..3 {
                let (mut a, mut b) = (x, x);
                a[k] -= h;
                b[k] += h;
                out.push(&[a, b], v.map(|v| [v, v]).as_ref().map(|v| &v[..]));
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::particles::{ParcelState, Track};

    #[test]
    fn tracks_and_parcels_become_lines() {
        let r = ParticleResults {
            injectors: vec!["A".into(), "B".into()],
            tracks: vec![
                Track {
                    injector: 0,
                    diameter: 1e-4,
                    fate: "escaped: Outlet".into(),
                    points: vec![[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
                    time: vec![0.0, 0.5, 1.0],
                    speed: vec![2.0; 3],
                    ..Default::default()
                },
                Track {
                    injector: 1,
                    diameter: 2e-4,
                    fate: "in flow".into(),
                    points: vec![[0.0; 3], [0.0, 1.0, 0.0]],
                    time: vec![0.0, 0.1],
                    speed: vec![1.0; 2],
                    diameters: vec![2e-4, 1e-4],
                    temperature: vec![293.0, 300.0],
                    ..Default::default()
                },
            ],
            parcels: vec![ParcelState { injector: 1, position: [0.5; 3], velocity: [3.0, 4.0, 0.0], diameter: 2e-4, age: 0.3, count: 1.0, ..Default::default() }],
            ..Default::default()
        };
        let all = lines(&r, &[], true, true, Colour::Quantity(2), 0.1);
        // two tracks and one cross of three strokes
        assert_eq!(all.lines(), 5);
        assert_eq!(all.values.len(), all.prim.positions.len());
        assert_eq!(all.values[..3], [0.0, 0.5, 1.0]);
        assert_eq!(*all.values.last().unwrap(), 0.3f32 as f64);
        // by injector, by speed
        let a = lines(&r, &["B".into()], true, true, Colour::Quantity(0), 0.1);
        assert_eq!(a.lines(), 4);
        assert_eq!(*a.values.last().unwrap(), 5.0);
        let none = lines(&r, &[], true, false, Colour::None, 0.1);
        assert_eq!(none.lines(), 2);
        assert!(none.values.is_empty());
        assert_eq!(quantity("Residence time"), Some(2));
        // droplets: the diameter along the track, the temperature where it is known
        let d = lines(&r, &["B".into()], true, false, Colour::Quantity(1), 0.1);
        assert_eq!(d.values, vec![2e-4f32 as f64, 1e-4f32 as f64]);
        let t = lines(&r, &[], true, false, Colour::Quantity(quantity("Droplet temperature").unwrap()), 0.1);
        assert!(t.values[..3].iter().all(|v| v.is_nan()) && t.values[3] == 293.0);
        assert_eq!(quantity("Velocity"), None);
    }
}
