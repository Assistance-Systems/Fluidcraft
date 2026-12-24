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

use crate::case::{Case, Edit, MeshKind, PolySource, RansModel, SolverMethod, TimeScheme};
use crate::preflight::Level;
use crate::solver::Collision;
use crate::turntable::Turntable;
use fluidcraft_case::roughness::WallRoughness;
use fluidcraft_case::setup::{turned_by, BoundaryType, Domain, DomainUnit, FluidSide, Initial, MeshLength, MeshZone, SetupEdit, ZoneShape};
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
    /// The cell of a lattice, the same everywhere, m.
    pub lattice_cell: f64,
    /// The roughness length of the land, m.
    pub roughness_length: f64,
}

/// `v` to two digits.
fn two_digits(v: f64) -> f64 {
    let k = 10f64.powi(1 - v.abs().log10().floor() as i32);
    (v * k).round() / k
}

/// The first of 1, 2, 4, 8, … that is at least `v`.
fn doublings(v: f64) -> f64 {
    2f64.powi(v.max(1.0).log2().ceil() as i32)
}

impl Site {
    /// The room and the cells for the buildings of `case`.
    fn of(case: &Case, wish: &Wish) -> Result<Site, String> {
        let level = wish.level.or_else(|| crate::preflight::steady_level(case)).or_else(|| crate::preflight::level_of(case)).unwrap_or(Level::Standard);
        let roughness_length = wish.roughness_length.or(case.tunnel_faces().free_wind.map(|w| w.roughness_length)).unwrap_or(Land::default().roughness_length());
        let table = Turntable::new(case)?;
        let tris = crate::parts::surface(&case.tunnel.parts, std::path::Path::new("."))?.mesh().tris;
        let (lo, hi) = table.bounds(0.0);
        let tall = hi[2] - lo[2];
        if tall.is_nan() || tall < LOWEST {
            return Err(format!("the tallest part is {} m high, which is no building: the study is of the wind round people, at full size. Check the unit the parts were read in", two_digits(tall.max(1e-9))));
        }

        // how wide the buildings are, and how much of the wind's way they fill, seen from each direction
        let seen: Vec<(f64, f64)> = (0..12)
            .map(|i| {
                let turn = 15.0 * f64::from(i);
                let (a, b) = table.bounds(turn);
                (b[1] - a[1], crate::reference::projected_area(&tris, turned_by([1.0, 0.0, 0.0], -turn)))
            })
            .collect();
        let widest = seen.iter().map(|s| s.0).fold(0.0, f64::max);
        let fills = |room: f64| seen.iter().map(|(wide, area)| area / ((wide + 2.0 * room) * (tall + room))).fold(0.0, f64::max);
        let (upstream, downstream) = ((5.0 * tall).ceil(), (15.0 * tall).ceil());
        let mut room = upstream;
        while fills(room) > BLOCKAGE && room < 20.0 * tall {
            room = (1.05 * room).ceil();
        }
        let volume = (upstream + downstream + widest) * (widest + 2.0 * room) * (tall + room);

        // the ground the map is of when nothing else is said reaches as far from the buildings as the tallest is high
        let (finer, lattice) = match level {
            Level::Draft => (2.0, 6e6),
            Level::Standard => (1.0, 20e6),
            Level::Final => (0.5, 45e6),
        };
        let ground = (hi[0] - lo[0] + 2.0 * tall) * (hi[1] - lo[1] + 2.0 * tall);
        let cell = match wish.cell {
            Some(c) if c > 0.0 && c <= 0.5 * tall => c,
            Some(c) => return Err(format!("cells of {c} m where people walk: give a size above zero and at most half the height of the buildings, which is {} m", two_digits(tall))),
            None => two_digits(finer * CELL.max((ground / IN_A_LAYER).sqrt()).min(0.2 * tall)),
        };
        // the land has cells that bring the wind to the buildings as it came in, over a disk that is the same whichever
        // way they are turned
        let centre = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
        let out = 0.5 * (hi[0] - lo[0]).hypot(hi[1] - lo[1]) + upstream;
        let coarser = |least: f64, wanted: f64| cell * least.max(doublings(wanted / cell));
        let land_cell = coarser(4.0, finer * out * (std::f64::consts::PI / IN_A_LAYER).sqrt());
        let far_cell = coarser(8.0, (volume / FAR).cbrt());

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
            sides: room,
            above: room,
            blockage: fills(room),
            cell,
            wall_cell: 2.0 * cell,
            land_cell,
            far_cell,
            zones: ZONES.iter().zip(shapes).map(|(name, (shape, size))| MeshZone { name: name.to_string(), shape, size }).collect(),
            lattice_cell: two_digits((volume / lattice).cbrt()),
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
    let wind = WindProfile { roughness_length: site.roughness_length, ground: None, ..inlet.wind.unwrap_or(WindProfile { reference_height: 10.0, ..WindProfile::default() }) };
    let inlet = inlet.name.clone();
    let room = Domain {
        x_min: site.upstream,
        x_max: site.downstream,
        y_min: site.sides,
        y_max: site.sides,
        z_min: 0.0,
        z_max: site.above,
        unit: DomainUnit::Metres,
        automatic: false,
        fluid: FluidSide::Around,
    };
    c.setup.apply(SetupEdit::SetRegion { name: name.clone(), physics: None, domain: Some(room) })?;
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
pub(crate) fn sized(case: &Case) -> bool {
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

/// Give a mesh with the cells of [`prepare`] those of another fidelity, and say how fine they are. None when the
/// buildings are not there to size them by.
pub(crate) fn resize(case: &mut Case, level: Level) -> Option<String> {
    let lattice = !case.solver.method.is_fv();
    let site = Site::of(case, &Wish { roughness_length: None, level: Some(level), cell: None, lattice }).ok()?;
    cells(case, &site).ok()?;
    Some(match lattice {
        true => format!("cells of {} m", site.lattice_cell),
        false => format!("cells of {} m where people walk", site.cell),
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
    c.setup.apply(SetupEdit::SetBoundaryType { region: region.clone(), name: name.clone(), to: BoundaryType::Wall, case_speed: None })?;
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
            let n = (((hi[1] - lo[1]).max(hi[2] - lo[2]) / site.lattice_cell).round() as usize).max(1);
            // (never a number that a fidelity gives across a part: it tells these cells from those, see `sized`)
            *cells = n + usize::from(Level::of(n, None).is_some());
            c.tunnel.cells = *cells;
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
        assert_eq!(p.wind.roughness_length, 0.03);
        for from in [0.0, 60.0] {
            let t = p.case(from);
            let wrong: Vec<String> = t.check().into_iter().filter(|i| i.error).map(|i| i.message).collect();
            assert!(wrong.is_empty(), "{wrong:?}");
            let (lo, hi) = p.bounds(from);
            let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
            let (n, dx) = crate::tunnel::layout(size, t.tunnel_opts().cells, t.tunnel_opts().domain.as_ref());
            let cells = n.iter().product::<usize>();
            assert!((dx / site.lattice_cell - 1.0).abs() < 0.03 && (12_000_000..24_000_000).contains(&cells), "{cells} of {dx} m");
        }
        // the fidelity it has, and another
        use crate::preflight::{level_of, set_level};
        assert_eq!(level_of(&c), Some(Level::Standard));
        let was = c.tunnel.cells;
        set_level(&mut c, Level::Draft).unwrap();
        assert_eq!(level_of(&c), Some(Level::Draft));
        assert!(c.tunnel.cells < was && c.tunnel.cells > 32, "{} {was}", c.tunnel.cells);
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
