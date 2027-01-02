// SPDX-License-Identifier: AGPL-3.0-or-later
//! Makes a wind tunnel ready for a study of the wind round buildings: the ground they stand on, the wind over the land
//! round them, how much room there is, and how fine the cells are where people walk.
//!
//! The room and the cells follow the guidelines of the Architectural Institute of Japan (Y. Tominaga et al. 2008, *J.
//! Wind Eng. Ind. Aerodyn.* 96, 1749) and of COST Action 732 (J. Franke et al. 2007). With H the height of the tallest
//! building:
//!
//! * 5 H from the buildings to the inlet, to the sides and to the top, 15 H to the outlet, and more to the sides and
//!   the top where the buildings would fill over 3 % of the tunnel's cross-section, seen from the direction they fill
//!   most of it from.
//! * The height people are at in the third cell above the ground or higher, and about 10 cells along a building.
//! * The ground has the roughness of the wind that comes in, so that the wind over open land stays as it is.

use crate::case::{Case, Edit, MeshKind, MeshSpec, PolySource, RansModel, SolverMethod, TimeScheme};
use crate::geometry::V3;
use crate::preflight::Level;
use crate::solver::{Collision, Face};
use crate::tunnel::{level_cells, level_grids, RefineMode, RefineOpts, TunnelFaces, TunnelOpts};
use crate::turntable::Turntable;
use fluidcraft_case::roughness::WallRoughness;
use fluidcraft_case::setup::{turned_by, BoundaryType, Domain, DomainUnit, FluidSide, Initial, MeshLength, MeshZone, SetupEdit, ZoneShape};
use fluidcraft_case::units::In;
use fluidcraft_case::wind::{Land, WindProfile};
use fluidcraft_case::wind_comfort::WindStandard;

/// The most of the tunnel's cross-section that buildings may fill before its sides push the wind up.
pub const BLOCKAGE: f64 = 0.03;
/// The cells people walk among at Standard, m: 1.75 m up is in the third of them.
const CELL: f64 = 0.6;
/// The cells one layer of the ground may have at Standard, round the buildings and on the land. A large quarter gets
/// larger cells.
const IN_A_LAYER: f64 = 250_000.0;
/// The cells the air far from everything may have, at any fidelity.
const FAR: f64 = 300_000.0;
/// The boxes of finer cells inside each other that a lattice has round the buildings, at most. With one more the wind
/// would come to them over cells as high as a house.
const BOXES: usize = 2;
/// The innermost of them reaches half as far from the buildings as the tallest is high, and so far at least, m.
const CLOSE: f64 = 10.0;
/// Buildings are at least this high, m. Anything lower is a model, or was read in another unit.
const LOWEST: f64 = 2.0;
/// The bottom of the domain, as a boundary names it.
const FLOOR: &str = "domain/z-";
/// The names of the finer cells.
pub const ZONES: [&str; 3] = ["Where people walk", "Between the buildings", "The land round them"];

/// What a wind tunnel is made ready for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wish {
    /// The roughness length of the land the wind comes in over, m. None: that of the wind the inlet has, or else that
    /// of a suburb.
    pub roughness_length: Option<f64>,
    /// None: the fidelity the case has, or else Standard.
    pub level: Option<Level>,
    /// The size of the cells people walk among, m. None: by the fidelity and by how large the place is.
    pub cell: Option<f64>,
    /// Run it on a lattice instead of with finite volumes.
    pub lattice: bool,
}

/// The room and the cells for the buildings of a case, whichever direction the wind comes from.
#[derive(Clone, Debug, PartialEq)]
pub struct Site {
    pub level: Level,
    /// The height of the tallest building, m.
    pub tall: f64,
    /// From the buildings to the inlet, to the outlet, to each side and to the top, m.
    pub upstream: f64,
    pub downstream: f64,
    pub sides: f64,
    pub above: f64,
    /// The most of the cross-section the buildings fill, over the directions.
    pub blockage: f64,
    /// The cells where people walk, on the walls of the buildings, on the land round them and far from everything, m.
    pub cell: f64,
    pub wall_cell: f64,
    pub land_cell: f64,
    pub far_cell: f64,
    /// The finer cells: [`ZONES`].
    pub zones: Vec<MeshZone>,
    /// The cells of a lattice where people walk, m: round the buildings, in the innermost of so many boxes. Those round
    /// each box are twice as large as the ones in it.
    pub lattice_cell: f64,
    pub lattice_boxes: usize,
    /// The roughness length of the land, m.
    pub roughness_length: f64,
}

/// `v` to two digits.
fn two_digits(v: f64) -> f64 {
    let k = 10f64.powi(1 - v.abs().log10().floor() as i32);
    (v * k).round() / k
}

/// The room of a tunnel with so much of it in front of the buildings, behind them, and to each side and above, m. The
/// ground is at their feet.
fn room(upstream: f64, downstream: f64, sides: f64) -> Domain {
    Domain {
        x_min: upstream,
        x_max: downstream,
        y_min: sides,
        y_max: sides,
        z_min: 0.0,
        z_max: sides,
        unit: DomainUnit::Metres,
        automatic: false,
        fluid: FluidSide::Around,
    }
}

/// The first of 1, 2, 4, 8, … that is at least `v`.
fn doublings(v: f64) -> f64 {
    2f64.powi(v.max(1.0).log2().ceil() as i32)
}

/// What the cells of a lattice are counted across: buildings of `size` seen from where the wind comes.
fn breadth(size: V3) -> f64 {
    size[1].max(size[2])
}

/// The refinement of a lattice that has `boxes` of finer cells round buildings of `size`, and no further behind them: the
/// wake goes another way for each direction of the wind.
fn refinement(size: V3, boxes: usize) -> RefineOpts {
    let mode = if boxes == 0 { RefineMode::Off } else { RefineMode::Fixed };
    RefineOpts { mode, levels: boxes.max(1), margin: (0.5 * size[2]).max(CLOSE) / breadth(size), wake: 0.0, ..Default::default() }
}

/// The cells of `cell` m across buildings of `size`, as many as `boxes` of finer cells inside each other can halve.
fn across(size: V3, cell: f64, boxes: usize) -> usize {
    let whole = 1 << boxes;
    ((breadth(size) / (cell * whole as f64)).round() as usize).max(1) * whole
}

/// The cells of a lattice round buildings that take up `sizes`, one for each way the wind comes from: how large they are
/// where people walk, no smaller than `wanted` and no more of them in all than `most`, and in how many boxes. Of those
/// with the same cells the one with the least work.
fn lattice(sizes: &[V3], room: Domain, wanted: f64, most: f64) -> (f64, usize) {
    let mut faces = TunnelFaces::legacy(1.0);
    faces.kinds = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]];
    let mut o = TunnelOpts { domain: Some(room), faces: Some(faces), ..Default::default() };
    // the cells of all levels, and their steps in the time of one in the innermost box: the most of any direction
    let mut takes = |boxes: usize, cell: f64| {
        sizes.iter().fold([0.0f64; 2], |[cells, work], size| {
            (o.cells, o.refinement) = (across(*size, cell, boxes), refinement(*size, boxes));
            let (n, steps) = level_grids(*size, &o).map_or((f64::INFINITY, f64::INFINITY), |g| {
                let (n, steps) = level_cells(&g);
                (n as f64, steps as f64 / (1 << (g.len() - 1)) as f64)
            });
            [cells.max(n), work.max(steps)]
        })
    };
    let smallest = |boxes: usize| {
        let larger = (1..200).map(|k| two_digits(wanted * 1.05f64.powi(k)));
        let (cell, [_, work]) = std::iter::once(wanted).chain(larger).map(|cell| (cell, takes(boxes, cell))).find(|(_, [cells, _])| *cells <= most)?;
        Some((cell, work, boxes))
    };
    let best = (0..=BOXES).filter_map(smallest).min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    best.map_or((wanted, 0), |(cell, _, boxes)| (cell, boxes))
}

impl Site {
    /// The room between the buildings and the sides of the tunnel.
    fn room(&self) -> Domain {
        room(self.upstream, self.downstream, self.sides)
    }

    /// The room and the cells for the buildings of `case`.
    fn of(case: &Case, wish: &Wish) -> Result<Site, String> {
        let table = Turntable::new(case)?;
        let case = table.case();
        let level = wish.level.or_else(|| crate::preflight::steady_level(case)).or_else(|| crate::preflight::level_of(case)).unwrap_or(Level::Standard);
        let roughness_length = wish.roughness_length.or(case.tunnel_faces().free_wind.map(|w| w.roughness_length)).unwrap_or(Land::default().roughness_length());
        let tris = crate::parts::surface(&case.tunnel.parts, std::path::Path::new("."))?.mesh().tris;
        let (lo, hi) = table.bounds(0.0);
        let tall = hi[2] - lo[2];
        if tall.is_nan() || tall < LOWEST {
            return Err(format!(
                "the tallest part is {} high, which is no building: the study is of the wind round people, at full size. Check the unit the parts were read in",
                In(two_digits(tall.max(1e-9)), "m")
            ));
        }

        // how large the buildings are, and how much of the wind's way they fill, seen from each direction
        let turns = || (0..12).map(|i| 15.0 * f64::from(i));
        let sizes: Vec<V3> = turns().map(|turn| table.bounds(turn)).map(|(a, b)| std::array::from_fn(|k| b[k] - a[k])).collect();
        let areas: Vec<f64> = turns().map(|turn| crate::reference::projected_area(&tris, turned_by([1.0, 0.0, 0.0], -turn))).collect();
        let widest = sizes.iter().map(|s| s[1]).fold(0.0, f64::max);
        let fills = |room: f64| sizes.iter().zip(&areas).map(|(s, area)| area / ((s[1] + 2.0 * room) * (tall + room))).fold(0.0, f64::max);
        let (upstream, downstream) = ((5.0 * tall).ceil(), (15.0 * tall).ceil());
        let mut sides = upstream;
        while fills(sides) > BLOCKAGE && sides < 20.0 * tall {
            sides = (1.05 * sides).ceil();
        }
        let volume = (upstream + downstream + widest) * (widest + 2.0 * sides) * (tall + sides);

        // the ground the map is of when nothing else is said reaches as far from the buildings as the tallest is high
        let (finer, held) = match level {
            Level::Draft => (2.0, 6e6),
            Level::Standard => (1.0, 20e6),
            Level::Final => (0.5, 45e6),
        };
        let ground = (hi[0] - lo[0] + 2.0 * tall) * (hi[1] - lo[1] + 2.0 * tall);
        let cell = match wish.cell {
            Some(c) if c > 0.0 && c <= 0.5 * tall => c,
            Some(c) => {
                return Err(format!(
                    "cells of {c} where people walk: give a size above zero and at most half the height of the buildings, which is {}",
                    In(two_digits(tall), "m"),
                    c = In(c, "m")
                ))
            }
            None => two_digits(finer * CELL.max((ground / IN_A_LAYER).sqrt()).min(0.2 * tall)),
        };
        // the land has cells that bring the wind to the buildings as it came in, over a disk that is the same whichever
        // way they are turned
        let centre = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
        let out = 0.5 * (hi[0] - lo[0]).hypot(hi[1] - lo[1]) + upstream;
        let coarser = |least: f64, wanted: f64| cell * least.max(doublings(wanted / cell));
        let land_cell = coarser(4.0, finer * out * (std::f64::consts::PI / IN_A_LAYER).sqrt());
        let far_cell = coarser(8.0, (volume / FAR).cbrt());
        // a lattice has the cells a graphics card has room for, or those that were asked for
        let (lattice_cell, lattice_boxes) = lattice(&sizes, room(upstream, downstream, sides), cell, if wish.cell.is_some() { f64::INFINITY } else { held });

        let highest = WindStandard::ALL.iter().map(|s| s.height()).fold(0.0, f64::max);
        let round = |out: f64, up: f64| ZoneShape::Box { min: [lo[0] - out, lo[1] - out, lo[2] - cell], max: [hi[0] + out, hi[1] + out, lo[2] + up] };
        let shapes = [
            // (a cell more than the map, whose edge is then among them too)
            (round(tall + cell, (5.0 * cell).max(1.5 * highest)), cell),
            (round(0.5 * tall, 1.1 * tall), 4.0 * cell),
            (ZoneShape::Cylinder { centre: [centre[0], centre[1], lo[2]], axis: [0.0, 0.0, 1.0], radius: out, length: 4.0 * land_cell }, land_cell),
        ];
        Ok(Site {
            level,
            tall,
            upstream,
            downstream,
            sides,
            above: sides,
            blockage: fills(sides),
            cell,
            wall_cell: 2.0 * cell,
            land_cell,
            far_cell,
            zones: ZONES.iter().zip(shapes).map(|(name, (shape, size))| MeshZone { name: name.to_string(), shape, size }).collect(),
            lattice_cell,
            lattice_boxes,
            roughness_length,
        })
    }
}

/// Make the wind tunnel of `case` ready for a study of the wind round its buildings. The speed of the wind, the
/// buildings, and everything else in the case stay as they are. Err leaves the case as it was.
pub fn prepare(case: &mut Case, wish: &Wish) -> Result<Site, String> {
    let site = Site::of(case, wish)?;
    let mut c = case.clone();
    solver(&mut c, wish.lattice)?;
    ground(&mut c, &site)?;
    let region = c.setup.regions.get(0).ok_or("the case has no region")?;
    let (name, inlet) = (region.name.clone(), region.main_inlet().ok_or("the case has no velocity inlet the wind comes in through")?);
    let mut wind = WindProfile { roughness_length: site.roughness_length, ground: None, ..inlet.wind.unwrap_or(WindProfile { reference_height: 10.0, ..WindProfile::default() }) };
    // the lattice follows the gusts, and the finite volumes have them in their turbulence model
    wind.gusts = wish.lattice.then(|| wind.gusts.unwrap_or_default());
    let inlet = inlet.name.clone();
    c.setup.apply(SetupEdit::SetRegion { name: name.clone(), physics: None, domain: Some(site.room()) })?;
    c.setup.apply(SetupEdit::SetBoundaryWind { region: name.clone(), name: inlet, wind: Some(wind) })?;
    if !wish.lattice {
        // from the inlet's wind: one that starts the same at every height takes long to slow down near the ground
        c.setup.apply(SetupEdit::SetRegionInitial { region: name, initial: Some(Initial::FromInlets) })?;
    }
    crate::preflight::set_level(&mut c, site.level)?;
    cells(&mut c, &site)?;
    c.wind_comfort.get_or_insert_default();
    c.sync_setup();
    *case = c;
    Ok(site)
}

/// Whether the mesh of `case` has the cells [`prepare`] gives it: they follow the buildings, and the fidelity.
pub fn sized(case: &Case) -> bool {
    case.wind_comfort.is_some()
        && match case.active_mesh().map(|m| &m.kind) {
            // more than any fidelity gives across a part
            Some(MeshKind::Lattice { cells }) => Level::of(*cells, None).is_none(),
            Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, .. } }) => {
                let halvings = zones.iter().find(|z| z.name == ZONES[0]).map_or(f64::NAN, |z| (base_size / z.size).log2());
                halvings > 0.0 && (halvings - halvings.round()).abs() < 1e-9
            }
            _ => false,
        }
}

/// Whether the finite volumes of `case` are those [`prepare`] makes, with fine cells where people walk and no layers on
/// the walls: the case of a study has them, and that of each of its directions, which has no study of its own.
pub fn for_people(case: &Case) -> bool {
    let automated = |m: &MeshSpec| matches!(&m.kind, MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } if zones.iter().any(|z| z.name == ZONES[0]));
    case.active_mesh().is_some_and(automated)
}

/// Give a mesh with the cells of [`prepare`] those of another fidelity, and say how fine they are. None when the
/// buildings are not there to size them by.
pub(crate) fn resize(case: &mut Case, level: Level) -> Option<String> {
    let lattice = !case.solver.method.is_fv();
    let site = Site::of(case, &Wish { roughness_length: None, level: Some(level), cell: None, lattice }).ok()?;
    cells(case, &site).ok()?;
    Some(match lattice {
        true => format!("cells of {} where people walk", In(site.lattice_cell, "m")),
        false => format!("cells of {} where people walk", In(site.cell, "m")),
    })
}

/// The solver of the study: a steady flow with a turbulence model, or a lattice. One that the case has already stays.
fn solver(c: &mut Case, lattice: bool) -> Result<(), String> {
    let fits = match c.solver.method {
        SolverMethod::Lbm { .. } => lattice,
        SolverMethod::FvRans { time: TimeScheme::Steady, turbulence } => !lattice && turbulence != RansModel::Laminar,
        _ => false,
    };
    if !fits {
        let method = match lattice {
            true => SolverMethod::Lbm { collision: Collision::Cumulant, gpu: true },
            false => SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst },
        };
        c.apply(Edit::SetSolver { method })?;
    }
    Ok(())
}

/// The bottom of the domain as a boundary of its own, which slows the wind down as the land does.
fn ground(c: &mut Case, site: &Site) -> Result<(), String> {
    let floor = |c: &Case| {
        let r = c.setup.regions.get(0)?;
        let b = r.boundaries.iter().find(|b| b.surfaces.iter().any(|s| s == FLOOR))?;
        Some((r.name.clone(), b.name.clone(), b.surfaces.len()))
    };
    let none = "no boundary of the case is at the bottom of its domain, where the ground is";
    let (region, mut name, faces) = floor(c).ok_or(none)?;
    if faces > 1 {
        c.setup.apply(SetupEdit::SplitBoundary { region: region.clone(), name })?;
        name = floor(c).ok_or(none)?.1;
    }
    c.setup.apply(SetupEdit::SetBoundaryType { region: region.clone(), name: name.clone(), surface: None, to: BoundaryType::Wall, case_speed: None, brings: None })?;
    c.setup.apply(SetupEdit::SetBoundaryRoughness { region, name, roughness: Some(WallRoughness::RoughnessLength { length: site.roughness_length }) })?;
    Ok(())
}

/// The cells of `site` in the mesh the case runs on.
fn cells(c: &mut Case, site: &Site) -> Result<(), String> {
    let (lo, hi) = Turntable::new(c)?.bounds(0.0);
    let i = c.meshes.find(&c.solver.mesh).ok_or("the case has no mesh")?;
    let mesh = c.meshes.get_mut(i).ok_or("the case has no mesh")?;
    match &mut mesh.kind {
        MeshKind::Lattice { cells } => {
            let size = [0, 1, 2].map(|k| hi[k] - lo[k]);
            let n = across(size, site.lattice_cell, site.lattice_boxes);
            // (never a number that a fidelity gives across a part: it tells these cells from those, see `sized`)
            *cells = if Level::of(n, None).is_some() { n + (1 << site.lattice_boxes) } else { n };
            (c.tunnel.cells, c.tunnel.refinement) = (*cells, refinement(size, site.lattice_boxes));
        }
        MeshKind::Polyhedral { source: PolySource::Automated { base_size, prism_layers, zones, controls } } => {
            *base_size = site.far_cell;
            // the law of the wall is for cells of this size: thin ones on the walls would only make bad ones between
            // buildings that touch
            (*prism_layers, controls.no_prism_layers) = (0, true);
            controls.level = site.level.into();
            controls.surface_size = Some(MeshLength::Metres(site.wall_cell));
            // the finer cells are where the map is, whichever way the wake goes
            controls.wake.off = true;
            zones.retain(|z| !ZONES.contains(&z.name.as_str()));
            zones.extend(site.zones.iter().cloned());
        }
        MeshKind::Polyhedral { .. } => return Err(format!("the case runs on \"{}\", whose cells are given: use an automated mesh (solver.use_mesh)", mesh.name)),
    }
    mesh.generated = None;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parts::{Part, PartSource, Placement};
    use crate::wind_comfort::{turn, WindPlan};
    use fluidcraft_case::setup::Frame;

    fn house(name: &str, size: [f64; 3], at: [f64; 2]) -> Part {
        let placement = Placement { translate: [at[0], at[1], 0.5 * size[2]], ..Placement::default() };
        Part { name: name.into(), source: PartSource::Box { size }, placement, surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() }
    }

    /// A tower of 45 m and two long blocks, as they come from an import: in the tunnel of a new case.
    fn quarter() -> Case {
        let mut c = Case::default();
        c.tunnel.parts = vec![house("Tower", [18.0, 24.0, 45.0], [0.0, 0.0]), house("Block 1", [12.0, 90.0, 15.0], [40.0, 10.0]), house("Block 2", [70.0, 12.0, 12.0], [-50.0, 60.0])];
        c.sync_setup();
        c
    }

    const STANDARD: Wish = Wish { roughness_length: None, level: Some(Level::Standard), cell: None, lattice: false };

    /// The box of the domain when the wind comes from `from`, and the part of its cross-section the buildings fill.
    fn tunnel(c: &Case, p: &WindPlan, from: f64) -> ([f64; 3], [f64; 3], f64) {
        let t = p.case(from);
        let (lo, hi) = p.bounds(from);
        let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
        let e = t.shown_domain(&t.setup.regions.0[0], Some(size)).metres(size);
        let (low, high) = ([0, 1, 2].map(|a| lo[a] - e[a][0]), [0, 1, 2].map(|a| hi[a] + e[a][1]));
        let tris = crate::parts::surface(&t.tunnel.parts, std::path::Path::new(".")).unwrap().mesh().tris;
        assert!(c.tunnel.parts.len() == t.tunnel.parts.len());
        let area = crate::reference::projected_area(&tris, [1.0, 0.0, 0.0]);
        (low, high, area / ((high[1] - low[1]) * (high[2] - low[2])))
    }

    #[test]
    fn buildings_get_the_room_the_guidelines_ask_for_from_every_direction() {
        let mut c = quarter();
        let speed = c.tunnel.speed;
        let site = prepare(&mut c, &STANDARD).unwrap();
        assert_eq!(site.tall, 45.0);
        assert_eq!(c.tunnel.speed, speed);
        let p = WindPlan::new(&c, c.wind_comfort.as_ref().unwrap()).unwrap();
        assert_eq!((p.wind.reference_height, p.wind.roughness_length, p.ground), (10.0, 0.5, 0.0));
        let mut fullest: f64 = 0.0;
        for from in &p.bearings {
            let ((lo, hi), (low, high, full)) = (p.bounds(*from), tunnel(&c, &p, *from));
            let h = 45.0 - 1e-9;
            assert!(lo[0] - low[0] >= 5.0 * h && high[0] - hi[0] >= 15.0 * h, "{from}: {low:?} {high:?}");
            assert!(lo[1] - low[1] >= 5.0 * h && high[1] - hi[1] >= 5.0 * h && high[2] - hi[2] >= 5.0 * h, "{from}: {low:?} {high:?}");
            assert_eq!(low[2], 0.0, "the buildings stand on the ground");
            fullest = fullest.max(full);
        }
        assert!(fullest <= BLOCKAGE && (fullest / site.blockage - 1.0).abs() < 0.05, "{fullest} {}", site.blockage);
        // nothing stands in the way of a run
        for from in [0.0, 30.0] {
            let wrong: Vec<String> = p.case(from).check().into_iter().filter(|i| i.error).map(|i| i.message).collect();
            assert!(wrong.is_empty(), "{wrong:?}");
        }
    }

    #[test]
    fn a_quarter_in_a_frame_gets_the_room_it_needs_where_it_stands() {
        let mut c = quarter();
        c.setup.frames.0.push(Frame { name: "Site".into(), origin: [300.0, 0.0, 2.0], x: [1.0, 3.0, 0.0], ..Frame::lab() });
        c.tunnel.parts.iter_mut().for_each(|p| p.placement.frame = Some("Site".into()));
        let mut placed = c.clone();
        assert!(placed.resolve_frames().is_empty());
        let (site, same) = (prepare(&mut c, &STANDARD).unwrap(), prepare(&mut placed, &STANDARD).unwrap());
        assert_eq!(site, same);
        assert!(c.tunnel.parts.iter().all(|p| p.placement.frame.is_some()), "the case keeps its frames");
    }

    #[test]
    fn people_walk_in_the_third_cell_and_the_map_is_inside_the_finest_ones() {
        let mut c = quarter();
        let site = prepare(&mut c, &STANDARD).unwrap();
        for s in WindStandard::ALL {
            assert_eq!((s.height() / site.cell).floor(), 2.0, "{s:?}");
        }
        for coarse in [site.wall_cell, site.land_cell, site.far_cell] {
            let halvings = (coarse / site.cell).log2();
            assert_eq!(halvings, halvings.round(), "a cell cut in halves gets to the finest size");
        }
        let p = WindPlan::new(&c, c.wind_comfort.as_ref().unwrap()).unwrap();
        for from in [0.0, 30.0, 90.0, 210.0] {
            let t = p.case(from);
            let Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, controls, .. } }) = t.active_mesh().map(|m| &m.kind) else { panic!() };
            assert_eq!((*base_size, controls.no_prism_layers), (site.far_cell, true));
            let finest = zones.iter().find(|z| z.name == ZONES[0]).unwrap();
            assert_eq!(finest.size, site.cell);
            assert!(p.points(from).iter().all(|q| finest.shape.contains(*q)), "{from}");
            // the disk of land reaches the inlet in front of the buildings
            let land = zones.iter().find(|z| z.name == ZONES[2]).unwrap();
            let (low, _, _) = tunnel(&c, &p, from);
            let (lo, hi) = p.bounds(from);
            assert!(land.shape.contains([low[0] + 0.1, 0.5 * (lo[1] + hi[1]), 0.1]), "{from}: {low:?} {:?}", land.shape);
        }
        // once more, coarser: the zones it made are taken for new ones, those of your own stay
        let mesh = c.solver.mesh.clone();
        for m in c.meshes.0.iter_mut().filter(|m| m.name == mesh) {
            let MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } = &mut m.kind else { panic!() };
            zones.push(MeshZone { name: "The square".into(), shape: ZoneShape::Sphere { centre: [0.0; 3], radius: 5.0 }, size: 0.3 });
        }
        let draft = prepare(&mut c, &Wish { level: Some(Level::Draft), ..STANDARD }).unwrap();
        assert_eq!(draft.cell, 2.0 * site.cell);
        // and it stays a Draft until another fidelity is asked for, here or where every case has it
        assert_eq!(prepare(&mut c, &Wish { level: None, ..STANDARD }).unwrap(), draft);
        use crate::preflight::{level_of, set_level};
        assert_eq!(level_of(&c), Some(Level::Draft));
        let was = c.meshes.clone();
        assert!(set_level(&mut c, Level::Standard).unwrap().contains(&format!("{} m where people walk", site.cell)));
        assert_eq!(level_of(&c), Some(Level::Standard));
        let Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, .. } }) = c.active_mesh().map(|m| &m.kind) else { panic!() };
        assert_eq!((*base_size, zones.len(), zones[1].size), (site.far_cell, 4, site.cell));
        set_level(&mut c, Level::Draft).unwrap();
        assert_eq!(c.meshes, was);
        // a size of your own is no fidelity's
        for m in c.meshes.0.iter_mut().filter(|m| m.name == mesh) {
            let MeshKind::Polyhedral { source: PolySource::Automated { base_size, .. } } = &mut m.kind else { panic!() };
            *base_size *= 1.3;
        }
        assert_eq!(level_of(&c), None);
        let Some(MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } }) = c.active_mesh().map(|m| &m.kind) else { panic!() };
        let names: Vec<&str> = zones.iter().map(|z| z.name.as_str()).collect();
        assert_eq!(names, ["The square", ZONES[0], ZONES[1], ZONES[2]]);
    }

    #[test]
    fn a_wide_quarter_gets_a_wider_tunnel_and_larger_cells() {
        let mut c = Case::default();
        c.tunnel.parts = (0..6).map(|i| house(&format!("Row {i}"), [14.0, 700.0, 18.0], [120.0 * f64::from(i), 0.0])).collect();
        c.sync_setup();
        let site = prepare(&mut c, &STANDARD).unwrap();
        assert!(site.sides > 5.0 * 18.0 && site.above == site.sides && site.blockage <= BLOCKAGE + 0.02, "{site:?}");
        let across = 700.0 + 2.0 * 18.0;
        assert!(site.cell > CELL && across * (614.0 + 36.0) / site.cell.powi(2) < 1.1 * IN_A_LAYER, "{}", site.cell);
        assert_eq!(turn(0.0, 0.0), 90.0);
    }

    #[test]
    fn a_lattice_gets_the_cells_a_card_has_room_for() {
        let mut c = quarter();
        let site = prepare(&mut c, &Wish { lattice: true, roughness_length: Some(0.03), ..STANDARD }).unwrap();
        assert!(matches!(c.solver.method, SolverMethod::Lbm { .. }));
        assert_eq!(site.roughness_length, 0.03);
        let p = WindPlan::new(&c, c.wind_comfort.as_ref().unwrap()).unwrap();
        // the lattice follows the gusts of the wind, and each direction has its own copy of them
        assert_eq!((p.wind.roughness_length, p.wind.gusts), (0.03, Some(Default::default())));
        for from in [0.0, 60.0] {
            let t = p.case(from);
            let wrong: Vec<String> = t.check().into_iter().filter(|i| i.error).map(|i| i.message).collect();
            assert!(wrong.is_empty(), "{wrong:?}");
            let (lo, hi) = p.bounds(from);
            let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
            let grids = level_grids(size, &t.tunnel_opts()).unwrap();
            let (cells, finest) = (level_cells(&grids).0, grids.last().unwrap());
            println!("{from}: {} M cells, {:?}", cells as f64 / 1e6, grids.iter().map(|g| (g.dims(), g.dx)).collect::<Vec<_>>());
            // two boxes of finer cells inside each other, both on the ground
            assert!(site.lattice_boxes == 2 && grids.len() == 3 && grids.iter().all(|g| (g.origin[2] - 0.5 * g.dx).abs() < 1e-9), "{grids:?}");
            assert!((finest.dx / site.lattice_cell - 1.0).abs() < 0.03 && (10_000_000..21_000_000).contains(&cells), "{cells} of {} m", finest.dx);
            // the inner one has the buildings with room round them, whichever way they are turned, and people walk among its
            // cells: the height they are judged at is in the third
            let last: V3 = std::array::from_fn(|k| finest.origin[k] + (finest.dims()[k] - 1) as f64 * finest.dx - size[k]);
            assert!([-finest.origin[0], -finest.origin[1], last[0], last[1], last[2]].iter().all(|r| (20.0..26.0).contains(r)), "{:?} {last:?}", finest.origin);
            assert!(site.lattice_cell <= 0.5 * 1.75);
        }
        // cells of your own are what the innermost box has, however many that takes
        let own = prepare(&mut c.clone(), &Wish { lattice: true, cell: Some(0.55), ..STANDARD }).unwrap();
        assert_eq!((own.lattice_cell, own.lattice_boxes), (0.55, 2));
        // the fidelity it has, and another
        use crate::preflight::{level_of, set_level};
        assert_eq!(level_of(&c), Some(Level::Standard));
        let was = c.tunnel.cells;
        set_level(&mut c, Level::Draft).unwrap();
        assert_eq!(level_of(&c), Some(Level::Draft));
        assert!(c.tunnel.cells < was && c.tunnel.cells > 32, "{} {was}", c.tunnel.cells);
        // gusts that were set stay with the lattice, and go when the finite volumes take over
        let wind = |c: &Case| c.setup.regions.get(0).unwrap().main_inlet().unwrap().wind.unwrap();
        let (region, name) = (c.setup.regions.get(0).unwrap().name.clone(), c.setup.regions.get(0).unwrap().main_inlet().unwrap().name.clone());
        let long = fluidcraft_case::gusts::Gusts { length: Some(40.0), ..Default::default() };
        c.setup.apply(SetupEdit::SetBoundaryWind { region, name, wind: Some(WindProfile { gusts: Some(long), ..wind(&c) }) }).unwrap();
        prepare(&mut c, &Wish { lattice: true, ..STANDARD }).unwrap();
        assert_eq!(wind(&c).gusts, Some(long));
        prepare(&mut c, &STANDARD).unwrap();
        assert_eq!(wind(&c).gusts, None);
    }

    #[test]
    fn what_is_no_building_is_told_and_leaves_the_case_as_it_was() {
        let mut c = Case::default();
        c.tunnel.parts = vec![house("Model", [0.018, 0.024, 0.045], [0.0, 0.0])];
        c.sync_setup();
        let was = c.clone();
        let e = prepare(&mut c, &STANDARD).unwrap_err();
        assert!(e.contains("0.045 m high") && e.contains("unit"), "{e}");
        assert_eq!(c, was);
        c.tunnel.parts.clear();
        assert!(prepare(&mut c, &STANDARD).unwrap_err().contains("no parts"));
        let mut c = quarter();
        let e = prepare(&mut c, &Wish { cell: Some(40.0), ..STANDARD }).unwrap_err();
        assert!(e.contains("40 m"), "{e}");
        assert_eq!(prepare(&mut c, &Wish { cell: Some(1.0), ..STANDARD }).unwrap().cell, 1.0);
    }
}
