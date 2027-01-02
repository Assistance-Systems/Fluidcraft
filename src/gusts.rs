// SPDX-License-Identifier: AGPL-3.0-or-later
//! The gusts of a case's wind ([`fluidcraft_case::gusts`]) in its lattice Boltzmann tunnel.
//!
//! They come in with the wind and are carried through the tunnel, where the lattice follows them round the parts. Ground
//! that takes friction ([`TunnelFaces::rough_ground`]) and gusts that bring down faster air belong together: they keep
//! each other in balance, as over the land upstream, and one of them alone would change the wind on its way to the parts.
//!
//! # The friction of the ground
//!
//! What makes the land rough (grass, hedges, houses) takes the stress ρ u*² out of the wind over some height of its own
//! ([`Turbulence::above_ground`]). The ground of the tunnel has nothing on it, so the air in the lowest cells feels a drag
//! instead, as high up as that: a canopy stress (Brown, Hobson & Wood 2001). It adds up to ρ u*² under the wind of the
//! land, on every level of the grid that is on the ground, and grows with the square of the wind of the moment.
//!
//! In cells that are larger than what makes the land rough the lowest two share it ([`Turbulence::held_back`]). All of it in
//! the first is more than the eddies of a lattice bring down so close to the ground, and the wind there gets a tenth too
//! weak and more; half of it in the second leaves it too strong. What comes down is known: the gusts have the share of the
//! stress that they came in with, and the model of the smaller eddies has that of the wind's own shear.
//!
//! * A. R. Brown, J. M. Hobson & N. Wood (2001), Large-eddy simulation of neutral turbulent flow over rough sinusoidal
//!   ridges. *Boundary-Layer Meteorol.* 98, 411–441.

use crate::geometry::{Grid, V3};
use crate::solver::{Act, Action, ForceZone, Gusts};
use crate::tunnel::TunnelFaces;
use fluidcraft_case::gusts::{gusty_friction, Turbulence, Wave};
use fluidcraft_case::setup::ZoneShape;
use fluidcraft_case::units::In;
use fluidcraft_case::wind::WindProfile;

/// The shortest waves that come in, in cells: a lattice wears shorter ones down at once.
const SHORTEST: f64 = 6.0;
/// The longest gusts, over the smaller of the tunnel's width and its height: larger ones would find no room to turn.
const LONGEST: f64 = 0.5;
/// The least that the air next to a rough ground swings along the wind and across it, over the friction velocity.
const SWINGS: [f64; 2] = [0.9, 1.0];
/// The share of their energy below which it is said how little of the gusts comes in.
const LITTLE: f64 = 0.6;
/// The gusts come again after this many of their lengths at most, however long the run is.
const AGAIN: f64 = 100.0;

/// The turbulence of a wind over land, as the lattice of a tunnel has it.
pub(crate) struct Turbulent {
    pub gusts: Gusts,
    /// The ground under it, where it takes friction.
    pub ground: Option<ForceZone>,
    /// What the user has to know of them.
    pub notes: Vec<String>,
}

/// What comes into the tunnel on `grid` with the wind of `faces`, in steps of `dt` (s), where the mean of the flow is taken
/// while `averaged` m of wind go by. None: the wind is steady.
pub(crate) fn of(faces: &TunnelFaces, grid: &Grid, dt: f64, averaged: f64) -> Option<Turbulent> {
    let wind = faces.free_wind?;
    let gusts = wind.gusts?;
    let [x, y, _] = faces.free_stream;
    let speed = x.hypot(y);
    if speed <= 0.0 {
        return None;
    }
    let (along, across) = (x / speed, y / speed);
    let (dx, dims) = (grid.dx, grid.dims());
    let size = dims.map(|n| n as f64 * dx);
    let width = (size[1] / along.abs()).min(size[0] / across.abs());
    let mut t = gusts.of(&wind, speed);
    t.largest = LONGEST * width.min(size[2]);
    // they come again while the mean is taken, so that this is the wind of the land; in a long run more than once
    let passing = averaged.max(size[0].max(size[1]));
    t.repeat = passing / (passing / (AGAIN * t.length)).ceil();
    // from the corner furthest to the right to the one furthest to the left, with the wind in the back
    let first = grid.center(0, 0, 0);
    let left = [[0, 0], [1, 0], [0, 1], [1, 1]].map(|c| {
        let [x, y] = [0, 1].map(|a| first[a] - 0.5 * dx + c[a] as f64 * size[a]);
        along * y - across * x
    });
    t.across = [left.into_iter().fold(f64::INFINITY, f64::min), left.into_iter().fold(f64::NEG_INFINITY, f64::max)];
    let floor = faces.floor(grid);
    let ground = wind.over(floor).ground.unwrap_or(floor);
    let heights: Vec<f64> = (0..dims[2]).map(|i| grid.center(0, 0, i)[2] - ground).collect();
    let field = t.on(&heights, dx, SHORTEST * dx, gusts.seed);

    let turn = |v: V3| [along * v[0] - across * v[1], across * v[0] + along * v[1], v[2]];
    // (their phases are counted from the ground, those of the lattice from height zero)
    let waves = field.waves.iter().map(|w| Wave { a: turn(w.a).map(|a| a * dt / dx), b: turn(w.b).map(|b| b * dt / dx), k: turn(w.k), phase: w.phase - w.k[2] * ground });
    let gusts = Gusts { waves: waves.collect(), layers: field.layers.iter().map(|f| f.map(|f| f as f32)).collect(), carried: [x * dt, y * dt, 0.0] };
    let mut notes = vec![];
    if t.length > 1.5 * t.largest {
        notes.push(format!(
            "the gusts of this wind are {:.0} long, and the tunnel has room for {:.0}: make it wider and higher to have them whole",
            In(t.length, "m"),
            In(t.largest, "m")
        ));
    }
    // how much of the variance along the wind comes in where the wind is given
    let given = heights.iter().zip(&field.stress).min_by(|a, b| (a.0 - t.height).abs().total_cmp(&(b.0 - t.height).abs()));
    let held = given.map_or(0.0, |(_, s)| s[0]) / t.along.powi(2);
    if held < LITTLE {
        notes.push(format!(
            "the cells of {dx:.2} at the inlet let in {:.0} % of the energy of the gusts: the wind is calmer than over the land. Give the tunnel smaller cells",
            100.0 * held,
            dx = In(dx, "m")
        ));
    }
    let rough = || {
        // (over land as rough as the cells are large, few of the gusts come in so low, but the air there swings as much soon)
        let least = SWINGS.map(|s| (s * wind.friction_velocity(speed)).powi(2));
        let gusts = field.stress.iter().map(|[a, b, up, down]| [a.max(least[0]), b.max(least[1]), *up, *down]).collect();
        Friction { wind: WindProfile { ground: None, ..wind }, speed, turbulence: t, ground, heights, cell: dx, gusts }
    };
    let ground = faces.rough_ground.is_some().then(|| rough().zone());
    Some(Turbulent { gusts, ground, notes })
}

/// The friction of the ground under a wind.
struct Friction {
    wind: WindProfile,
    /// Its speed at its reference height, m/s.
    speed: f64,
    turbulence: Turbulence,
    /// The height of the ground, m.
    ground: f64,
    /// The heights over it of the layers of cells of the coarsest level, their size, and what the gusts that come in have
    /// of [`Field::stress`] in each.
    heights: Vec<f64>,
    cell: f64,
    gusts: Vec<[f64; 4]>,
}

impl Friction {
    /// The share of it that is taken off the air in a cell of the size `cell` at the height `z` over the ground.
    fn share(&self, z: f64, cell: f64) -> f64 {
        if z <= 0.0 {
            return 0.0;
        }
        self.turbulence.held_back(z + 0.5 * cell, cell) - self.turbulence.held_back(z - 0.5 * cell, cell)
    }

    /// The drag of that cell over ρ u² for the speed u there.
    fn drag(&self, z: f64, cell: f64) -> f64 {
        let share = self.share(z, cell);
        if share <= 0.0 {
            return 0.0;
        }
        let u = self.wind.speed(self.speed, z);
        // (the coarsest level's layer that the cell is in)
        let layer = ((z - self.heights[0]) / self.cell).round().max(0.0) as usize;
        let [along, across, ..] = self.gusts[layer.min(self.gusts.len() - 1)];
        share * self.wind.friction_velocity(self.speed).powi(2) / (u * u) / gusty_friction(u, along, across)
    }

    /// The ground as a zone on the lattice, whose law is in the units of the coarsest level.
    fn zone(self) -> ForceZone {
        let far = 1e9;
        let top = self.heights.iter().rfind(|z| self.share(**z, self.cell) > 0.0).map_or(0.0, |z| z + 0.5 * self.cell);
        let shape = ZoneShape::Box { min: [-far, -far, self.ground - far], max: [far, far, self.ground + top] };
        // (the same in all of a cell, whichever points of it are looked at: the ground lies between two layers of them)
        let law = move |p: V3, cell: f64| {
            let z = (((p[2] - self.ground) / cell).floor() + 0.5) * cell;
            let d = self.drag(z, cell) * self.cell / cell;
            Act { quadratic: [d, d, 0.0, 0.0, 0.0, 0.0], ..Act::default() }
        };
        ForceZone { name: "Rough ground".into(), shape, action: Action::Law(Box::new(law)), through: false }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solver::zones::{ends, ZoneTable};
    use crate::solver::FLUID;
    use fluidcraft_case::gusts::Gusts as Asked;
    use std::sync::Arc;

    const SPEED: f64 = 10.0;

    fn windy(direction: V3, gusts: Option<Asked>) -> TunnelFaces {
        let wind = WindProfile { roughness_length: 0.5, gusts, ..WindProfile::default() };
        TunnelFaces { free_stream: direction.map(|d| SPEED * d), free_wind: Some(wind), rough_ground: Some(0.5), ..TunnelFaces::legacy(SPEED) }
    }

    /// A tunnel of `size` (m) around the origin, on cells of `dx`, whose ground is at height 0.
    fn tunnel(size: V3, dx: f64, faces: &TunnelFaces) -> Grid {
        let dims = size.map(|s| (s / dx).round() as usize);
        let mut g = Grid::new(dims, [-0.5 * (size[0] - dx), -0.5 * (size[1] - dx), 0.0], dx);
        g.origin[2] -= faces.floor(&g);
        g
    }

    /// Far more wind than the gusts are long.
    const LONG: f64 = 1e5;

    /// The gusts follow the wind round, are in the lattice's units, and have the deviations of the wind over the land.
    #[test]
    fn the_gusts_turn_with_the_wind() {
        let (size, dx, dt) = ([400.0, 400.0, 200.0], 2.0, 0.01);
        let blow = |direction: V3, gusts: Option<Asked>| {
            let faces = windy(direction, gusts);
            of(&faces, &tunnel(size, dx, &faces), dt, LONG)
        };
        assert!(blow([1.0, 0.0, 0.0], None).is_none());
        let some = Some(Asked::default());
        let Turbulent { gusts: along, notes, .. } = blow([1.0, 0.0, 0.0], some).unwrap();
        assert!(notes.is_empty(), "{notes:?}");
        assert_eq!(along.carried, [0.1, 0.0, 0.0]);
        // 1.35 m/s of friction velocity: 3.23 m/s along the wind and 2.56 across it 30 m up, near enough (this adds the waves
        // up one by one, but some of them go together)
        let up = along.waves.len() * 15;
        let deviation = |g: &Gusts, a: usize| {
            let of = |(w, f): (&Wave, &[f32; 2])| 0.5 * ((w.a[a] * f[0] as f64).powi(2) + (w.b[a] * f[1] as f64).powi(2));
            g.waves.iter().zip(&g.layers[up..]).map(of).sum::<f64>().sqrt() * dx / dt
        };
        let (u, v) = (deviation(&along, 0), deviation(&along, 1));
        assert!((u / 3.23 - 1.0).abs() < 0.05 && (v / 2.56 - 1.0).abs() < 0.07, "{u} {v}");
        let north = blow([0.0, 1.0, 0.0], some).unwrap().gusts;
        assert_eq!((north.carried, &north.layers), ([0.0, 0.1, 0.0], &along.layers));
        for (n, a) in north.waves.iter().zip(&along.waves) {
            for (n, a) in [(n.a, a.a), (n.b, a.b), (n.k, a.k)] {
                assert!((n[0] + a[1]).abs() < 1e-12 && (n[1] - a[0]).abs() < 1e-12 && n[2] == a[2], "{n:?} {a:?}");
            }
        }
    }

    /// The gusts come again while the mean of the wind is taken, in a long run more than once, so no wave of them is a part
    /// of that mean. Theirs counts from the ground, wherever that is.
    #[test]
    fn the_gusts_come_again_over_the_wind_that_is_averaged() {
        let (size, dx) = ([400.0, 200.0, 100.0], 2.0);
        let faces = windy([1.0, 0.0, 0.0], Some(Asked::default()));
        let grid = tunnel(size, dx, &faces);
        let waves = |averaged: f64, grid: &Grid| of(&faces, grid, 0.01, averaged).unwrap().gusts.waves;
        // (one that is shorter than the tunnel would leave out too many of the long ones)
        for (averaged, again) in [(1000.0, 1000.0), (50.0, 400.0), (LONG, LONG / 23.0)] {
            for w in waves(averaged, &grid) {
                let times = w.k[0] * again / std::f64::consts::TAU;
                assert!((times - times.round()).abs() < 1e-6 && times > 0.5, "{averaged} m: {times}");
            }
        }
        let mut higher = grid;
        higher.origin[2] += 30.0;
        for (low, high) in waves(1000.0, &grid).iter().zip(&waves(1000.0, &higher)) {
            assert!(low.k == high.k && (low.phase - high.phase - 30.0 * low.k[2]).abs() < 1e-9, "{low:?} {high:?}");
        }
    }

    /// The ground takes ρ u*² off the wind of the land, whatever the size of the cells.
    #[test]
    fn the_friction_is_that_of_the_land() {
        let wind = WindProfile { roughness_length: 0.5, ..WindProfile::default() };
        let (stress, t) = (wind.friction_velocity(SPEED).powi(2), Asked::default().of(&wind, SPEED));
        // up to six times the roughness length, and in the lowest two layers of cells where they are larger than half of that
        for (dx, layers) in [(0.1, 30), (0.5, 6), (2.0, 2), (8.0, 2)] {
            // (the first two are under the ground, and take none)
            let heights: Vec<f64> = (0..40).map(|i| (i as f64 - 1.5) * dx).collect();
            let rough = |gusts: Vec<[f64; 4]>| Friction { wind, speed: SPEED, turbulence: t, ground: 50.0, heights: heights.clone(), cell: dx, gusts };
            let drag = |f: &Friction| heights.iter().map(|z| f.drag(*z, dx)).collect::<Vec<f64>>();
            let took = |drag: &[f64]| drag.iter().zip(&heights).map(|(d, z)| d * wind.speed(SPEED, *z).powi(2)).sum::<f64>() / stress;
            let calm = rough(vec![[0.0; 4]; 40]);
            let most = drag(&calm);
            assert!((took(&most) - 1.0).abs() < 1e-3 && most[..2] == [0.0; 2] && most.iter().filter(|d| **d > 0.0).count() == layers, "{dx}: {most:?}");
            // gusts rub harder than their mean, so the drag is less for the same friction
            let less = drag(&rough(t.on(&heights, dx, 6.0 * dx, 0).stress));
            assert!(most.iter().zip(&less).skip(2).take(layers).all(|(d, l)| l < d) && took(&less) > 0.65, "{dx}: {less:?}");
            // so do the cells of a lattice, and those of half and a quarter of the size
            let zone = calm.zone();
            assert!((zone.shape.bounds().1[2] - 50.0 - layers as f64 * dx).abs() < 1e-9, "{dx}: {:?}", zone.shape.bounds());
            let zones = Arc::new(vec![zone]);
            for level in 0..3 {
                let cell = dx / f64::from(1 << level);
                let grid = Grid::new([2, 2, 38 << level], [0.0, 0.0, 50.0 + 0.5 * cell], cell);
                let table = ZoneTable::new(&grid, &vec![FLUID; grid.n()], zones.clone(), level, ends(&grid), None);
                let force = |k: usize, along: V3| {
                    let u = wind.speed(SPEED, (k as f64 + 0.5) * cell);
                    table.at(grid.idx(1, 0, k)).map_or([0.0; 3], |law| law.force(along.map(|a| a * u)))
                };
                let taken: Vec<f64> = (0..grid.nz).map(|k| -force(k, [1.0, 0.0, 0.0])[0]).collect();
                assert!((taken.iter().sum::<f64>() / stress - 1.0).abs() < 1e-3, "{dx} over {}: {taken:?} of {stress}", 1 << level);
                // across the wind as along it, and nothing up and down
                assert_eq!((force(0, [0.0, 1.0, 0.0]), force(0, [0.0, 0.0, 1.0])), ([0.0, -taken[0], 0.0], [0.0; 3]));
                if level == 0 {
                    let as_said = |k: usize| most[2 + k] * wind.speed(SPEED, heights[2 + k]).powi(2);
                    assert!(taken.iter().enumerate().all(|(k, f)| (f - as_said(k)).abs() < 1e-6 * stress), "{dx}: {taken:?} for {most:?}");
                }
            }
        }
    }

    /// A tunnel that is too small for them, or cells too large, say so.
    #[test]
    fn gusts_that_do_not_fit_say_so() {
        let faces = windy([1.0, 0.0, 0.0], Some(Asked::default()));
        let notes = |size: V3, dx: f64| of(&faces, &tunnel(size, dx, &faces), 0.01, LONG).unwrap().notes;
        // 45 m long at 10 m over a suburb
        let n = notes([400.0, 300.0, 40.0], 1.0);
        assert!(n.len() == 1 && n[0].contains("45 m long") && n[0].contains("room for 20 m"), "{n:?}");
        let n = notes([400.0, 300.0, 200.0], 16.0);
        assert!(n.len() == 1 && n[0].contains("cells of 16.00 m"), "{n:?}");
    }
}
