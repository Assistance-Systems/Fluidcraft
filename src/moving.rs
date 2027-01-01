// SPDX-License-Identifier: AGPL-3.0-or-later
//! The walls of a lattice Boltzmann run that move (a ground that goes along with the wind, a belt, a wheel, a rotating
//! cylinder), and those that are rough. They come from the setup's boundaries (*Wall moves*, *Wall roughness*), and
//! [`crate::solver::MovingWalls`] is what the solver takes of them.
//!
//! A wall may slide along itself, also when it turns: a wheel, a shaft or a disk about its own axis. What a motion has
//! through the wall is left out, as in the finite-volume solver, and a wall for which that is much is told of. A wall that
//! turns with a rotating zone needs the finite volumes, which have such zones.
//!
//! How rough a wall is comes into the friction that the law of the wall gives (`solver/wall_law.rs`). Where the walls hold the
//! air, at lower Reynolds numbers and in a flow that the cells resolve, they are smooth.

use crate::case::Case;
use crate::geometry::{cross, dot, sub, TriMesh, V3};
use crate::reference::part_geometry;
use crate::solver::{Face, Motion, MovingSurface, MovingWalls, RoughSurface};
use crate::tunnel::{extents, TunnelOpts, U_LAT, WIND_PEAK_LAT};
use fluidcraft_case::rotation::{Spin, WallMotion};
use fluidcraft_case::roughness::WallRoughness;
use fluidcraft_case::setup::{Boundary, BoundaryKind};

/// A wall of the tunnel or a surface of a part that moves.
#[derive(Clone, Debug, PartialEq)]
pub struct MovingWall {
    /// The surface: `domain/z-` or `Car/Wheel`.
    pub surface: String,
    /// How it moves: m/s, and round the axis rad/s.
    pub motion: Motion,
    /// The highest speed anywhere on it, m/s.
    pub peak: f64,
}

/// A wall of the tunnel or a surface of a part that is rough.
#[derive(Clone, Debug, PartialEq)]
pub struct RoughWall {
    /// As in [`MovingWall`].
    pub surface: String,
    pub roughness: WallRoughness,
}

/// The sides of the tunnel by their names, as `(axis, side)`.
pub(crate) fn side(surface: &str) -> Option<(usize, usize)> {
    fluidcraft_case::setup::DOMAIN_SURFACES.iter().position(|s| *s == surface).map(|i| (i / 2, i % 2))
}

/// The boundaries of the wind tunnel's region that are walls with friction.
fn with_friction(case: &Case) -> impl Iterator<Item = &Boundary> {
    let region = case.setup.regions.get(0).filter(|_| case.is_tunnel_region());
    region.into_iter().flat_map(|r| r.boundaries.iter()).filter(|b| matches!(b.kind, BoundaryKind::Wall { slip: false }))
}

/// The walls of the wind tunnel's region that are rough.
pub(crate) fn rough(case: &Case) -> Vec<RoughWall> {
    let walls = with_friction(case).filter_map(|b| Some((b, b.roughness.filter(|r| r.problem().is_none())?)));
    walls.flat_map(|(b, roughness)| b.surfaces.iter().map(move |surface| RoughWall { surface: surface.clone(), roughness })).collect()
}

/// The walls of the wind tunnel's region that move, for the run with the settings `o`.
pub(crate) fn walls(case: &Case, o: &TunnelOpts) -> Vec<MovingWall> {
    let mut v = vec![];
    for b in with_friction(case) {
        let motion = match &b.motion {
            Some(WallMotion::Slides { velocity }) => Motion { slide: *velocity, ..Default::default() },
            Some(WallMotion::Rotating { rpm, origin, axis }) => {
                let Some(s) = Spin::from_rpm(*rpm, *origin, *axis) else { continue };
                Motion { turn: s.vector(), about: s.origin, ..Default::default() }
            }
            // (a lattice has no rotating zones: an issue of the case)
            Some(WallMotion::WithZone { .. }) | None => continue,
        };
        v.extend(b.surfaces.iter().map(|surface| MovingWall { surface: surface.clone(), motion, peak: peak(case, o, surface, &motion) }));
    }
    v
}

/// The highest speed of the surface `surface` that moves as `m`, m/s.
fn peak(case: &Case, o: &TunnelOpts, surface: &str, m: &Motion) -> f64 {
    let slide = dot(m.slide, m.slide).sqrt();
    let rate = dot(m.turn, m.turn).sqrt();
    if rate == 0.0 {
        return slide;
    }
    let plain = case.plain_part();
    let o = &TunnelOpts { parts: case.parts_in_lab().into_owned(), ..o.clone() };
    // (a part that cannot be read stops the run)
    let Ok(part) = part_geometry(o, plain.as_ref().map(|(n, s)| (n.as_str(), s.as_slice()))) else { return slide };
    let axis = m.turn.map(|x| x / rate);
    let reach = match side(surface) {
        None => part.reach(surface, m.about, axis),
        Some((a, s)) => {
            // the corners of that side of the tunnel
            let e = extents(sub(part.hi, part.lo), o.domain.as_ref());
            let ends: [[f64; 2]; 3] = std::array::from_fn(|a| [part.lo[a] - e[a][0], part.hi[a] + e[a][1]]);
            let corner = |k: usize| std::array::from_fn(|b| if b == a { ends[b][s] } else { ends[b][k >> b & 1] });
            (0..8).map(|k| from_axis(corner(k), m.about, axis)).fold(0.0, f64::max)
        }
    };
    slide + rate * reach
}

/// How far `x` is from the axis through `about` along the unit vector `axis`.
pub(crate) fn from_axis(x: V3, about: V3, axis: V3) -> f64 {
    let c = cross(axis, sub(x, about));
    dot(c, c).sqrt()
}

/// The lattice speed that stands for the tunnel's speed where a wall moves: [`U_LAT`], or less when a wall would go
/// faster than [`WIND_PEAK_LAT`].
pub(crate) fn lattice_speed(o: &TunnelOpts) -> f64 {
    let peak = o.moving.iter().map(|w| w.peak).fold(0.0, f64::max);
    if o.speed > 0.0 && peak * U_LAT > WIND_PEAK_LAT * o.speed {
        WIND_PEAK_LAT * o.speed / peak
    } else {
        U_LAT
    }
}

/// The part of a wall's motion that goes through it, as a share of it: 0 for one that slides along itself.
fn through(mesh: &TriMesh, group: usize, m: &Motion) -> f64 {
    let (mut across, mut all) = (0.0, 0.0);
    for (t, _) in mesh.tris.iter().zip(mesh.groups()).filter(|(_, g)| **g as usize == group) {
        let normal = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let area = dot(normal, normal).sqrt();
        if area > 0.0 {
            let u = m.at(std::array::from_fn(|a| (t[0][a] + t[1][a] + t[2][a]) / 3.0));
            across += dot(u, normal).powi(2) / area;
            all += dot(u, u) * area;
        }
    }
    if all > 0.0 { (across / all).sqrt() } else { 0.0 }
}

/// The walls `o` has that move or are rough, for the solver of a tunnel with the sides `kinds` round `mesh`: `scale` turns m/s
/// into its units, and `law` says whether they take the friction of the law of the wall. With them, what to tell of them.
pub(crate) fn on_lattice(o: &TunnelOpts, kinds: &[[Face; 2]; 3], mesh: &TriMesh, scale: f64, law: bool) -> (MovingWalls, Vec<String>) {
    let names = crate::geometry::Shape::surface_names(mesh);
    let (mut walls, mut notes) = (MovingWalls { law, ..Default::default() }, vec![]);
    for w in &o.rough {
        if let Some((a, s)) = side(&w.surface) {
            // (the ground under a wind is a mirror, with a friction of its own)
            if kinds[a][s] == Face::Wall {
                walls.rough_sides[a][s] = Some(w.roughness);
            }
        } else if let Some(k) = names.iter().position(|n| *n == w.surface) {
            walls.rough.push(RoughSurface { obstacle: 0, surface: Some(k as u32), roughness: w.roughness });
        } else {
            notes.push(format!("the wall {} is rough, and the part has no surface of that name: it is smooth", w.surface));
        }
    }
    if !law && !(walls.rough.is_empty() && walls.rough_sides == [[None; 2]; 3]) {
        (walls.rough, walls.rough_sides) = (vec![], Default::default());
        notes.push("the rough walls are run as smooth ones: the walls of the lattice hold the fluid here, and feel how rough they are only where they take the friction of the law of the wall (at any Reynolds number with the wall treatment Wall functions)".into());
    }
    for w in &o.moving {
        let motion = w.motion.scaled(scale);
        if let Some((a, s)) = side(&w.surface) {
            // (a side that holds nothing back takes nothing along)
            if kinds[a][s] == Face::Wall {
                walls.sides[a][s] = Some(motion);
            }
            continue;
        }
        let Some(k) = names.iter().position(|n| *n == w.surface) else {
            notes.push(format!("the wall {} moves, and the part has no surface of that name: it stands still", w.surface));
            continue;
        };
        walls.surfaces.push(MovingSurface { obstacle: 0, surface: Some(k as u32), motion });
        let share = through(mesh, k, &w.motion);
        if w.motion.turn != [0.0; 3] && share > 0.1 {
            notes.push(format!(
                "wall {} turns on its own but is not a surface of revolution about its axis (its faces move through the fluid at {:.0} % of their speed): only the part of the motion along the wall is kept. The finite-volume solver can turn it in a rotating zone",
                w.surface,
                100.0 * share
            ));
        }
    }
    (walls, notes)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::inside::tests::part;
    use crate::parts::{Axis, PartSource};
    use fluidcraft_case::setup::SetupEdit;

    const GROUND: &str = "Tunnel sides \u{2212}Z";
    const SPEED: f64 = 20.0;

    fn wall(name: &str) -> SetupEdit {
        SetupEdit::SetBoundary { region: "Tunnel".into(), name: name.into(), kind: Some(BoundaryKind::Wall { slip: false }), surfaces: None, damping: None }
    }

    fn moves(c: &mut Case, name: &str, motion: WallMotion) {
        c.setup.apply(SetupEdit::SetBoundaryMotion { region: "Tunnel".into(), name: name.into(), motion: Some(motion) }).unwrap();
    }

    /// One part in a stream of 20 m/s, over a ground of its own that is a wall.
    fn over_a_ground(source: PartSource) -> Case {
        let mut c = Case::default();
        c.tunnel.speed = SPEED;
        c.tunnel.parts = vec![part("Body", source)];
        c.sync_setup();
        c.setup.apply(SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Tunnel sides".into() }).unwrap();
        c.setup.apply(wall(GROUND)).unwrap();
        c
    }

    fn mesh(c: &Case) -> TriMesh {
        crate::parts::surface(&c.tunnel.parts, std::path::Path::new(".")).unwrap().mesh()
    }

    fn wheel() -> PartSource {
        PartSource::Cylinder { radius: 0.3, length: 0.2, axis: Axis::Y }
    }

    /// A wheel's turning, with the stream along x: its lowest point goes along with the ground.
    fn turning(rim: f64) -> WallMotion {
        WallMotion::Rotating { rpm: -rim / 0.3 * 60.0 / std::f64::consts::TAU, origin: [0.0; 3], axis: [0.0, 1.0, 0.0] }
    }

    #[test]
    fn the_ground_and_a_wheel_come_from_the_setup() {
        let mut c = over_a_ground(wheel());
        assert_eq!(c.tunnel_opts().moving, [], "nothing moves unless you say so");
        moves(&mut c, GROUND, WallMotion::Slides { velocity: [SPEED, 0.0, 0.0] });
        moves(&mut c, "Part surface", turning(SPEED));
        let o = c.tunnel_opts();
        let named: Vec<_> = o.moving.iter().map(|w| w.surface.as_str()).collect();
        assert_eq!(named, ["domain/z-", "Body/Side", "Body/Bottom", "Body/Top"], "{:?}", o.moving);
        let ground = &o.moving[0];
        assert_eq!((ground.motion.slide, ground.motion.turn, ground.peak), ([SPEED, 0.0, 0.0], [0.0; 3], SPEED));
        for w in &o.moving[1..] {
            assert!((w.peak / SPEED - 1.0).abs() < 1e-3 && w.motion.slide == [0.0; 3], "{w:?}");
            // where it touches the ground it does not slip on it
            let low = w.motion.at([0.0, 0.0, -0.3]);
            assert!((low[0] / SPEED - 1.0).abs() < 1e-9 && low[1].abs() + low[2].abs() < 1e-9, "{low:?}");
        }
        assert_eq!(lattice_speed(&o), U_LAT);
        assert!(c.issues().iter().all(|i| !i.is_error()), "{:?}", c.issues());

        // in the solver's units, on the surfaces of the part's mesh
        let (walls, notes) = on_lattice(&o, &c.tunnel_faces().kinds, &mesh(&c), U_LAT / SPEED, false);
        assert_eq!(walls.sides[2][0], Some(Motion { slide: [U_LAT, 0.0, 0.0], ..Default::default() }));
        assert_eq!(walls.sides.iter().flatten().filter(|m| m.is_some()).count(), 1);
        assert_eq!(walls.surfaces.iter().map(|s| (s.obstacle, s.surface)).collect::<Vec<_>>(), [(0, Some(0)), (0, Some(1)), (0, Some(2))]);
        assert!((walls.surfaces[0].motion.at([0.0, 0.0, -0.3])[0] / U_LAT - 1.0).abs() < 1e-9);
        assert_eq!(notes, Vec::<String>::new(), "a wheel slides along itself");

        // the finite volumes have walls that move of their own
        c.solver.method = crate::case::SolverMethod::FvRans { time: crate::case::TimeScheme::Steady, turbulence: crate::case::RansModel::KOmegaSst };
        assert_eq!(c.tunnel_opts().moving, []);
    }

    /// A wall is as rough as its boundary says, where the walls take the friction of the law of the wall.
    #[test]
    fn rough_walls_come_from_the_setup() {
        let mut c = over_a_ground(wheel());
        assert_eq!(c.tunnel_opts().rough, [], "walls are smooth unless you say so");
        let (land, sand) = (WallRoughness::roughness_length(0.03), WallRoughness::sand_grain(2e-4));
        for (name, roughness) in [(GROUND, land), ("Part surface", sand)] {
            c.setup.apply(SetupEdit::SetBoundaryRoughness { region: "Tunnel".into(), name: name.into(), roughness: Some(roughness) }).unwrap();
        }
        let o = c.tunnel_opts();
        let named: Vec<_> = o.rough.iter().map(|w| (w.surface.as_str(), w.roughness)).collect();
        assert_eq!(named, [("domain/z-", land), ("Body/Side", sand), ("Body/Bottom", sand), ("Body/Top", sand)]);
        let kinds = c.tunnel_faces().kinds;
        let (walls, notes) = on_lattice(&o, &kinds, &mesh(&c), 1.0, true);
        assert_eq!((walls.rough_sides[2], walls.rough_sides.iter().flatten().flatten().count()), ([Some(land), None], 1));
        assert_eq!(walls.rough.iter().map(|r| (r.obstacle, r.surface, r.roughness)).collect::<Vec<_>>(), [0, 1, 2].map(|k| (0, Some(k), sand)));
        assert!(walls.law && notes.is_empty(), "{notes:?}");
        // walls that hold the air are smooth, which is said, and so is one that the part does not have
        let (walls, notes) = on_lattice(&o, &kinds, &mesh(&c), 1.0, false);
        assert!(!walls.law && walls.rough.is_empty() && walls.rough_sides == [[None; 2]; 3], "{walls:?}");
        assert!(notes.len() == 1 && notes[0].contains("run as smooth ones"), "{notes:?}");
        let other = TunnelOpts { rough: vec![RoughWall { surface: "Body/Hub".into(), roughness: sand }], ..o };
        let (walls, notes) = on_lattice(&other, &kinds, &mesh(&c), 1.0, true);
        assert!(walls.rough.is_empty() && notes.len() == 1 && notes[0].contains("Body/Hub"), "{notes:?}");
    }

    /// No wall goes faster than a tenth of a cell in a step.
    #[test]
    fn a_fast_wall_shortens_the_step() {
        let mut c = over_a_ground(wheel());
        for (rim, want) in [(1.9 * SPEED, U_LAT), (4.0 * SPEED, 0.5 * U_LAT), (10.0 * SPEED, 0.2 * U_LAT)] {
            moves(&mut c, "Part surface", turning(rim));
            let u = crate::tunnel::lattice_speed(&c.tunnel_opts(), [0.6, 0.2, 0.6]);
            assert!((u / want - 1.0).abs() < 1e-3, "{rim}: {u}, not {want}");
        }
    }

    #[test]
    fn what_a_wall_cannot_do_is_told() {
        // a box that turns stirs the air with its faces: the solver only keeps what goes along them
        let mut c = over_a_ground(PartSource::Box { size: [0.4, 0.4, 0.4] });
        moves(&mut c, "Part surface", turning(SPEED));
        let (walls, notes) = on_lattice(&c.tunnel_opts(), &c.tunnel_faces().kinds, &mesh(&c), 1.0, false);
        assert_eq!(walls.surfaces.len(), 6);
        assert_eq!(notes.len(), 4, "its two ends turn along themselves: {notes:?}");
        assert!(notes[0].contains("not a surface of revolution"), "{notes:?}");

        // a surface the part does not have
        let mut o = c.tunnel_opts();
        o.moving.truncate(1);
        o.moving[0].surface = "Body/Hub".into();
        let (walls, notes) = on_lattice(&o, &c.tunnel_faces().kinds, &mesh(&c), 1.0, false);
        assert!(walls.surfaces.is_empty() && notes.len() == 1 && notes[0].contains("Body/Hub"), "{notes:?}");

        // a wall that turns with a rotating zone: the lattice has none
        c.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Part surface").unwrap().motion = Some(WallMotion::WithZone { zone: "Rotor".into() });
        assert_eq!(c.tunnel_opts().moving, []);
        let i = c.issues().into_iter().find(|i| i.rule == "lbm.boundary_unsupported").expect("told of");
        assert!(i.is_error() && i.message.contains("rotating zones"), "{i:?}");
    }
}
