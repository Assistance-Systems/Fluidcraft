// SPDX-License-Identifier: AGPL-3.0-or-later
//! Still air: a case without a wind, for what makes its own flow (a fire, a warm body, a gas that rises
//! or sinks, a fan). A new case is a wind tunnel, and a wind of 0 m/s is no still air: its inlet would be
//! a wall, its sides mirrors, and its run as long as so many passes of a wind that does not blow.
//! `case.still_air` makes all of it over in one step: the sides of the domain that the wind came in
//! through or slid along are open to the air around them, the fluid starts at rest, and the run lasts a
//! time in seconds. A domain that sizes itself for a wake gets lengths for a plume, as far to each side
//! and with room for the flames above. A side that the part stands on, or reaches, stays what it is: the
//! ground, and the middle plane of half a model. Over a fire it measures how warm it is and how fast the
//! air rises, and the answer of the run starts with that: the force on the part says nothing there.
//!
//! What comes in through an open side has been at rest. The lattice has a rule of its own for that at its
//! outlets (docs/models/lattice-gas.md, "Still air and open sides"). In the finite volumes it takes a
//! total pressure, and a top that lets nothing back in ([`from_rest`]) but for a gas that sinks
//! ([`sinks`]).

use crate::commands::{bad, cmd, issues, ApiError, CommandSpec, Output};
use crate::session::Session;
use fluidcraft::case::{Case, Monitor, Report, ReportKind, RunKind, SolverMethod, StopCriterion, StopKind};
use fluidcraft::reports::Window;
use fluidcraft_case::fire::{characteristic_diameter_in_air, Fire, FireShape};
use fluidcraft_case::scene::{Component, FieldRef};
use fluidcraft_case::left_out::Runner;
use fluidcraft_case::outlet::Backflow;
use fluidcraft_case::setup::{part_length, surface_label, surface_matches, unit, Boundary, BoundaryKind, Change, Continuum, Domain, DomainUnit, Initial, Phases, Region, SetupEdit, DOMAIN_SURFACES};
use fluidcraft_case::thermal::ThermalBc;
use fluidcraft_case::units::{point, In};
use fluidcraft_case::ObjectList;
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::json;

/// How many times what rises has gone the height of the domain when the run ends: a plume has settled after a few of them, and the rest is
/// for a mean of it.
const CROSSINGS: f64 = 20.0;

/// How long a run is when nothing in the case says how fast the fluid gets, s.
const WITHOUT_A_PLUME: f64 = 10.0;

/// The wind that stands for the plume in the numbers of a lattice run, as a share of how fast that rises. The plume alone decides how long a
/// time step is from half of it down.
const REFERENCE: f64 = 0.25;

/// How far it is from a fire to an open side at the least, in the fire's characteristic diameters D*: the plume of McCaffrey's burner has as
/// much in the validation case `lbm-fire-mccaffrey-plume`.
const ASIDE: f64 = 2.5;

/// How high the domain goes over the foot of the flames, in the height of the flames.
pub(crate) const FLAMES: f64 = 2.5;

/// How far over the tip of the flames the run measures what rises, in the height of the flames: the plume is no flame there any more.
const OVER_THE_TIP: f64 = 0.5;

/// The surface that the ground is.
const GROUND: &str = DOMAIN_SURFACES[4];

pub fn commands() -> Vec<CommandSpec> {
    vec![cmd(
        "case.still_air",
        false,
        "Take the wind out of the case, for what makes its own flow (a fire, a warm body, a gas that rises or sinks): the sides of the domain that the wind came in through or slid along become open to the surroundings (outlets at 0 Pa; for the finite volumes with one fluid a total pressure of 0 Pa, so that what comes in comes from rest, and a top that lets nothing back in, unless a gas heavier than the air is all that moves it), the fluid starts at rest, and the run lasts a time in seconds in place of passes of the wind. A side that the part stands on or reaches stays, and so do walls with friction and symmetry planes. Over a fire it adds two reports, how warm it is and how fast the air rises there, and a plot of them, when the case has no report of the flow yet: the answer of the run starts with them. Returns what it changed and why.",
        still_air,
    )]
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct StillAir {
    /// How long the run lasts, s. Left out: until the fires burn at their highest and what rises from them has gone the height of the domain
    /// twenty times.
    seconds: Option<f64>,
    /// Whether the parts stand on the ground: true lets the domain end at their lowest point, with a floor there; false leaves air under
    /// them. Left out: as the domain has it.
    ground: Option<bool>,
    /// The region (the case's first when left out).
    region: Option<String>,
}

/// What becomes of a boundary when the air stands still.
#[derive(Clone, Debug, PartialEq)]
enum Becomes {
    Open,
    /// Some of its surfaces only, those that the part does not reach.
    OpenInPart,
}

/// Whether a wind comes in through `b`, a boundary on the domain's sides.
fn let_wind_in(b: &Boundary) -> bool {
    b.kind.lets_flow_in() && !b.kind.draws_from_rest()
}

/// Whether the open sides of the case are those of [`Region::open`], where what comes in comes from rest: in the finite volumes. Through an
/// outlet it comes in there at the outlet's own pressure and gets its speed for nothing, so that a draught grows by itself and takes the heat
/// away. The lattice has that rule at its outlets. The other solvers of the finite volumes have no total pressure, and keep outlets.
fn from_rest(case: &Case) -> bool {
    case.runner() == Some(Runner::OneFluid)
}

/// Whether `b` is on the domain's sides alone.
fn on_the_domain(b: &Boundary) -> bool {
    !b.surfaces.is_empty() && b.surfaces.iter().all(|s| DOMAIN_SURFACES.contains(&s.as_str()))
}

/// The sides of the domain of `r` that the part (of `size`, m) stands on or reaches. Without a part, the one that gravity points at.
fn reached(case: &Case, r: &Region, p: &Continuum, size: Option<[f64; 3]>) -> Vec<&'static str> {
    let free = size.map(|z| if on_the_lattice(case, r) { fluidcraft::tunnel::extents(z, case.tunnel_domain().as_ref()) } else { r.domain.metres(z) });
    let down = p.gravity.and_then(unit);
    let touches = |i: usize| {
        let (a, side) = (i / 2, i % 2);
        match (free, down) {
            // (an automatic domain of the finite volumes has no lengths but where its floor is)
            (Some(_), _) if r.domain.automatic => i == 4 && r.domain.z_min == 0.0,
            (Some(e), _) => e[a][side].abs() <= 1e-9 * size.map_or(1.0, |z| z.iter().copied().fold(0.0, f64::max)),
            (None, Some(g)) => g[a] * if side == 0 { -1.0 } else { 1.0 } > 0.9,
            (None, None) => false,
        }
    };
    (0..6).filter(|&i| touches(i)).map(|i| DOMAIN_SURFACES[i]).collect()
}

/// Whether up is along +Z in physics `p`, as it is where gravity is off.
pub(crate) fn z_is_up(p: &Continuum) -> bool {
    p.gravity.and_then(unit).is_none_or(|g| g[2] < -0.9)
}

/// The flames of a fire: their middle seen from above, and their foot and their tip as heights along Z, m.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Flames {
    pub fire: String,
    pub middle: [f64; 2],
    pub foot: f64,
    pub tip: f64,
}

/// The flames of the fires of physics `p`: a volume that burns is as high as it is, and the flames over a surface of the part are as high as
/// Heskestad's. A fire over anything else is left out.
pub(crate) fn flames(case: &Case, r: &Region, p: &Continuum) -> Vec<Flames> {
    let part = crate::session::case_part_geometry(case);
    // the area of a surface that burns, its middle and how high it lies
    let over = |boundary: &str| {
        let (part, b) = (part.as_ref()?, r.boundaries.by_name(boundary)?);
        let burns: Vec<bool> = part.groups.iter().map(|g| b.surfaces.iter().any(|s| surface_matches(s, g))).collect();
        let (mut area, mut middle, mut high) = (0.0, [0.0; 2], f64::NEG_INFINITY);
        for (t, _) in part.tris.iter().zip(&part.tri_group).filter(|(_, g)| burns.get(**g as usize) == Some(&true)) {
            let [a, b] = [1, 2].map(|k| [0, 1, 2].map(|i| t[k][i] - t[0][i]));
            let n = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
            let of_it = 0.5 * n.iter().map(|v| v * v).sum::<f64>().sqrt();
            area += of_it;
            middle = [0, 1].map(|i| middle[i] + of_it * (t[0][i] + t[1][i] + t[2][i]) / 3.0);
            high = t.iter().fold(high, |h, x| h.max(x[2]));
        }
        (area > 0.0).then_some((area, middle.map(|x| x / area), high))
    };
    let of = |f: &Fire| match &f.shape {
        FireShape::Burner { boundary, .. } => over(boundary).map(|(area, middle, foot)| Flames { fire: f.name.clone(), middle, foot, tip: foot + f.flame_height(area) }),
        s => s.zone().map(|z| z.bounds()).map(|(lo, hi)| Flames { fire: f.name.clone(), middle: [0, 1].map(|i| 0.5 * (lo[i] + hi[i])), foot: lo[2], tip: hi[2] }),
    };
    p.fires.iter().filter_map(of).collect()
}

/// Where the line that goes straight up through `at` crosses the triangle `t`, m. `None`: beside it.
fn crosses(t: &[[f64; 3]; 3], at: [f64; 2]) -> Option<f64> {
    let side = |a: [f64; 3], b: [f64; 3]| (b[0] - a[0]) * (at[1] - a[1]) - (b[1] - a[1]) * (at[0] - a[0]);
    let (a, b, c) = (side(t[1], t[2]), side(t[2], t[0]), side(t[0], t[1]));
    let all = a + b + c;
    let in_it = (a >= 0.0 && b >= 0.0 && c >= 0.0) || (a <= 0.0 && b <= 0.0 && c <= 0.0);
    (in_it && all != 0.0).then(|| (a * t[0][2] + b * t[1][2] + c * t[2][2]) / all)
}

/// Where to measure what rises from the largest fire of physics `p`, with that fire's name: over its middle, half as high over the tip of the
/// flames as they are high, or halfway up to a roof over them or to the top of the domain (`top`, m) where that is nearer. `None`: the flames
/// reach that far.
fn over_the_fire(case: &Case, r: &Region, p: &Continuum, top: f64) -> Option<(String, [f64; 3])> {
    let mut largest: Option<&Fire> = None;
    for f in p.fires.iter() {
        if largest.is_none_or(|l| f.hrr.peak() > l.hrr.peak()) {
            largest = Some(f);
        }
    }
    let f = flames(case, r, p).into_iter().find(|f| Some(&f.fire) == largest.map(|l| &l.name))?;
    let part = crate::session::case_part_geometry(case);
    let roof = part.iter().flat_map(|g| &g.tris).filter_map(|t| crosses(t, f.middle)).filter(|z| *z > f.tip).fold(top, f64::min);
    let z = (f.tip + OVER_THE_TIP * (f.tip - f.foot)).min(0.5 * (f.tip + roof));
    // to about a hundredth of the flames' height, so that it is easy to read
    let fine = 10f64.powf((0.01 * (f.tip - f.foot)).log10().floor());
    let read = |x: f64| ((x / fine).round() * fine * 1e9).round() / 1e9;
    (z > f.tip && fine.is_finite()).then(|| (f.fire.clone(), [read(f.middle[0]), read(f.middle[1]), read(z)]))
}

/// Whether the report `r` is of the flow itself (how warm it is at a point, how much goes through a surface), or made from one that is: not a
/// force, nothing of the grid's or the run's own.
fn of_the_flow(reports: &ObjectList<Report>, r: &Report, depth: usize) -> bool {
    match r.kind {
        ReportKind::Probe { .. } | ReportKind::Surface { .. } | ReportKind::PressureDrop { .. } | ReportKind::Volume { .. } => true,
        // (a loop of reports ends here too: the check of the case says what is wrong with it)
        _ => depth < 8 && fluidcraft::reports::needs(r).iter().filter_map(|n| reports.by_name(n)).any(|o| of_the_flow(reports, o, depth + 1)),
    }
}

/// What the run of a fire in still air is read by: the case's reports of the flow, in their order. The forces on the part are small there and
/// never rest, and their coefficients have no wind to be measured by. Empty for every other case, and for one without such reports: there the
/// forces are the answer.
pub(crate) fn measured(case: &Case) -> Vec<&Report> {
    let burns = |r: &&Region| case.setup.physics.by_name(&r.physics).is_some_and(|p| !p.fires.is_empty()) && nothing_blows(case, r);
    if case.setup.regions.get(0).filter(burns).is_none() {
        return vec![];
    }
    case.reports.iter().filter(|r| r.needs_run() && of_the_flow(&case.reports, r, 0)).collect()
}

/// The domain for what rises in still air from a part of `size` whose highest point is at `top`, in place of one that sizes itself for a
/// wind (short before the part, long behind it and low over it): as far to each side as an automatic one has it across the wind, and as
/// far from the fires as their plumes need, with twice that above the part and room for the flames. `on_ground`: it ends at the part's
/// lowest point.
fn room(case: &Case, r: &Region, p: &Continuum, size: [f64; 3], top: f64, on_ground: bool) -> Domain {
    let own = if on_the_lattice(case, r) { 1.5 * size[1].max(size[2]) } else { 2.0 * part_length(size) };
    let burns: f64 = p.fires.iter().map(|f| f.hrr.peak()).sum();
    let aside = round_up(own.max(ASIDE * characteristic_diameter_in_air(burns)));
    let tip = flames(case, r, p).into_iter().map(|f| f.foot + FLAMES * (f.tip - f.foot) - top).fold(0.0, f64::max);
    let above = round_up(tip.max(2.0 * aside));
    let below = if on_ground { 0.0 } else { aside };
    Domain { unit: DomainUnit::Metres, ..Domain::part_lengths([aside, aside, aside, aside, below, above]) }
}

/// Whether the lattice Boltzmann solver runs region `r`.
pub(crate) fn on_the_lattice(case: &Case, r: &Region) -> bool {
    matches!(case.solver.method, SolverMethod::Lbm { .. }) && case.is_tunnel_region() && case.setup.regions.get(0).is_some_and(|x| x.name == r.name)
}

/// What still air makes of `b` where its sides are outlets ([`from_rest`]), when the part reaches the sides `stays`. `None`: it stays as it
/// is.
fn becomes(b: &Boundary, stays: &[&str]) -> Option<Becomes> {
    if !on_the_domain(b) {
        return None;
    }
    match b.kind {
        BoundaryKind::Wall { slip: true } => match b.surfaces.iter().filter(|s| stays.contains(&s.as_str())).count() {
            0 => Some(Becomes::Open),
            n if n < b.surfaces.len() => Some(Becomes::OpenInPart),
            _ => None,
        },
        // one that is held at another pressure than the surroundings blows, and one that lets nothing back in is open halfway
        BoundaryKind::Outlet { pressure } => (pressure != 0.0 || !b.backflow.is_default()).then_some(Becomes::Open),
        _ => b.kind.lets_flow_in().then_some(Becomes::Open),
    }
}

/// Whether nothing comes in through the sides that region `r` has around the parts, and no body moves in it.
pub fn nothing_blows(case: &Case, r: &Region) -> bool {
    let sides = r.boundaries.iter().filter(|b| on_the_domain(b)).collect::<Vec<_>>();
    !(sides.is_empty() || r.domain.is_inside() || r.sea_mesh.is_some()) && case.setup.bodies.is_empty() && !sides.into_iter().any(let_wind_in)
}

/// What a case that nothing blows through still has of a wind tunnel, for the advisor: the sides of `r` that are walls without friction, and
/// the passes of the wind that its run counts. `None`: something blows, the fluid is inside the parts, or nothing is left of one. `size` is
/// that of the part, m.
pub(crate) fn left_of_a_wind(case: &Case, r: &Region, p: &Continuum, size: Option<[f64; 3]>) -> Option<fluidcraft_advisor::StillAir> {
    if !matches!(p.phases, Phases::Single { .. }) || !nothing_blows(case, r) {
        return None;
    }
    let stays = reached(case, r, p, size);
    let closed: Vec<String> = r.boundaries.iter().filter(|b| matches!(b.kind, BoundaryKind::Wall { slip: true }) && becomes(b, &stays).is_some()).map(|b| b.name.clone()).collect();
    let in_time = case.solver.method.run_kind() != RunKind::Steady;
    let passes = case.stopping.iter().filter(|c| c.enabled && in_time).find_map(|c| match c.kind {
        StopKind::FlowThroughs { passes } => crate::run::timing(case, size).map(|t| (passes, passes * t.1)),
        _ => None,
    });
    (!closed.is_empty() || passes.is_some()).then(|| fluidcraft_advisor::StillAir { region: r.name.clone(), closed, passes })
}

/// `t` rounded up to a number that is easy to read.
pub(crate) fn round_up(t: f64) -> f64 {
    let ten = 10f64.powf(t.log10().floor());
    [1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0].into_iter().map(|k| k * ten).find(|x| *x >= t * (1.0 - 1e-9)).map_or(t, |x| (x * 1e6).round() / 1e6)
}

/// A number with two digits.
fn two_digits(x: f64) -> f64 {
    let ten = 10f64.powf(x.log10().floor() - 1.0);
    ((x / ten).round() * ten * 1e9).round() / 1e9
}

/// How fast what rises in the case goes, m/s: as the lattice finds it, as the flames of a fire rise (McCaffrey, B.J., *Purely Buoyant
/// Diffusion Flames: Some Experimental Results*, NBSIR 79-1910, 1979: 1.9 Q^(1/5) m/s with Q in kW), or as the heat of the parts makes it
/// ([`crate::warmth`]). `None`: nothing in it does, as far as is known.
fn rises(case: &Case, r: &Region, p: &Continuum) -> Option<f64> {
    let u = if on_the_lattice(case, r) {
        case.in_lab().tunnel_opts().carries.peak
    } else {
        let most = p.fires.iter().map(|f| f.hrr.peak()).fold(0.0, f64::max);
        if most > 0.0 { 1.9 * (most / 1e3).powf(0.2) } else { crate::warmth::in_still_fluid(case).map_or(0.0, |r| r.speed) }
    };
    (u.is_finite() && u > 0.0).then_some(u)
}

/// Whether what moves the fluid is a gas heavier than it, with nothing warm beside it: it spreads along the ground, and draws the air over it
/// down after it.
fn sinks(case: &Case, r: &Region, p: &Continuum) -> bool {
    let start = p.energy.as_ref().map(|e| e.initial_temperature);
    let warm = |b: &Boundary| match b.heat_condition() {
        Some(ThermalBc::Temperature { value }) => start.is_some_and(|t| value > t),
        Some(ThermalBc::HeatFlux { value }) => start.is_some() && value > 0.0,
        _ => false,
    };
    let burns = !p.fires.is_empty() || p.species.as_ref().is_some_and(|s| s.reactions.is_some());
    let gases = crate::advice::source_densities(p, Some(r));
    !gases.is_empty() && gases.iter().all(|(_, over_air)| *over_air > 1.0) && !burns && !r.boundaries.iter().any(warm) && !case.setup.solids.iter().any(|b| b.makes_heat())
}

fn still_air(s: &mut Session, q: StillAir) -> Result<Output, ApiError> {
    if let Some(t) = q.seconds.filter(|t| !(t.is_finite() && *t > 0.0)) {
        return Err(bad(format!("seconds must be above zero, got {t}")));
    }
    let mut r = match &q.region {
        Some(n) => s.case.setup.regions.by_name(n).cloned().ok_or_else(|| bad(format!("no region named \"{n}\"")))?,
        None => s.case.setup.regions.get(0).cloned().ok_or_else(|| bad("the case has no region: add one first (region.add)"))?,
    };
    let p = s.case.setup.physics.by_name(&r.physics).cloned().ok_or_else(|| bad(format!("region \"{}\" has no physics", r.name)))?;
    if r.domain.is_inside() {
        return Err(bad(format!("the fluid of region \"{}\" is inside the parts, and nothing comes in there but through their openings: make an inlet an outlet (boundary.type) and it stands still", r.name)));
    }
    if !matches!(p.phases, Phases::Single { .. }) {
        return Err(bad(format!("physics \"{}\" has two fluids: still air is for one. Still water is a start of its own (initial.set with calm_water)", p.name)));
    }
    let steady = s.case.solver.method.run_kind() == RunKind::Steady;
    if steady && q.seconds.is_some() {
        return Err(bad(format!("physics \"{}\" runs steady, and a steady run ends by its iterations: make it run in time first (physics.set with time \"transient\"), or leave seconds out", p.name)));
    }
    if q.ground.is_some() && !z_is_up(&p) {
        return Err(bad(format!("the ground is at −Z, and the gravity of physics \"{}\" does not point there: give the domain its lengths (region.set) and leave ground out", p.name)));
    }
    let place = s.part_box();
    let size = place.map(|(lo, hi)| [0, 1, 2].map(|k| hi[k] - lo[k]));
    let mut changes: Vec<Change> = vec![];
    let mut change = |field: String, value: String, reason: String| changes.push(Change { field, value, reason });
    let mut notes: Vec<String> = vec![];
    let edit = |s: &mut Session, e: SetupEdit| s.case.setup.apply(e).map_err(bad);

    // the domain
    let mut d = r.domain.clone();
    let on_ground = q.ground.unwrap_or(d.z_min == 0.0);
    if on_ground != (d.z_min == 0.0) {
        d.z_min = if on_ground { 0.0 } else { d.z_max };
    }
    let own = place.zip(size).filter(|_| d.automatic).map(|((_, hi), size)| room(&s.case, &r, &p, size, hi[2], on_ground));
    if let Some(own) = &own {
        d = own.clone();
    }
    if d != r.domain {
        let under = if on_ground { "the ground at the part's lowest point".to_string() } else { format!("{} below the part", length(&d, d.z_min)) };
        let (value, reason) = match &own {
            Some(d) => (
                format!("{} to each side, {} above the part and {under}", length(d, d.x_min), length(d, d.z_max)),
                "it was a wind tunnel's, short before the part, long behind it and low over it".to_string(),
            ),
            None => (under, format!("the part {}", if on_ground { "stands on the ground" } else { "hangs in the air" })),
        };
        edit(s, SetupEdit::SetRegion { name: r.name.clone(), physics: None, domain: Some(d.clone()) })?;
        change(format!("the domain of region \"{}\"", r.name), value, reason);
        r.domain = d;
    }

    // its sides
    let stays = reached(&s.case, &r, &p, size);
    let open = |name: &str| SetupEdit::SetBoundary { region: r.name.clone(), name: name.into(), kind: Some(BoundaryKind::Outlet { pressure: 0.0 }), surfaces: None, damping: None };
    let mut opened = vec![];
    let whole = "open, at the pressure of the surroundings";
    let in_from_rest = from_rest(&s.case);
    if in_from_rest {
        // (a wall with friction is one of the room that the air stands still in)
        let walls = r.boundaries.iter().filter(|b| b.kind == BoundaryKind::Wall { slip: false }).flat_map(|b| b.surfaces.iter().cloned());
        let except: Vec<String> = stays.iter().map(|x| x.to_string()).chain(walls).collect();
        if r.has_sides_to_open(&except) {
            let from_above = sinks(&s.case, &r, &p);
            for c in edit(s, SetupEdit::OpenRegion { region: r.name.clone(), except, from_above })?.changes {
                change(format!("boundary \"{}\"", c.value), whole.into(), c.reason);
                opened.push(c.value);
            }
        }
    }
    for b in r.boundaries.iter().filter(|_| !in_from_rest) {
        let Some(what) = becomes(b, &stays) else { continue };
        let was = with_article(b.kind.type_of().words());
        let pieces: Vec<String> = match what {
            Becomes::Open => vec![b.name.clone()],
            Becomes::OpenInPart => {
                edit(s, SetupEdit::SplitBoundary { region: r.name.clone(), name: b.name.clone() })?;
                let now = s.case.setup.regions.by_name(&r.name).map(|r| r.boundaries.iter().cloned().collect::<Vec<_>>()).unwrap_or_default();
                now.into_iter().filter(|x| x.surfaces.len() == 1 && b.surfaces.contains(&x.surfaces[0]) && !stays.contains(&x.surfaces[0].as_str())).map(|x| x.name).collect()
            }
        };
        for name in pieces {
            edit(s, open(&name))?;
            if !b.backflow.is_default() {
                edit(s, SetupEdit::SetBoundaryBackflow { region: r.name.clone(), name: name.clone(), backflow: Backflow::Normal })?;
            }
            change(format!("boundary \"{name}\""), whole.into(), format!("it was {was}, and air comes in and goes out there now"));
            opened.push(name);
        }
    }
    let of = |s: &Session, side: &str| {
        let r = s.case.setup.regions.by_name(&r.name)?;
        r.boundaries.iter().find(|b| b.surfaces.iter().any(|x| x == side)).cloned()
    };
    // (a floor that you ask for is one, whatever that side was)
    let floor = of(s, GROUND).filter(|b| q.ground == Some(true) && on_the_domain(b) && b.kind != BoundaryKind::Wall { slip: false });
    if let Some(mut b) = floor {
        let was = with_article(b.kind.type_of().words());
        if b.surfaces.len() > 1 {
            edit(s, SetupEdit::SplitBoundary { region: r.name.clone(), name: b.name.clone() })?;
            b = of(s, GROUND).unwrap_or(b);
        }
        edit(s, SetupEdit::SetBoundary { region: r.name.clone(), name: b.name.clone(), kind: Some(BoundaryKind::Wall { slip: false }), surfaces: None, damping: None })?;
        change(format!("boundary \"{}\"", b.name), "a wall".into(), format!("it was {was}, and it is the ground that the part stands on"));
    }
    let shut = |b: &Boundary| b.kind != BoundaryKind::Outlet { pressure: 0.0 } && !b.kind.draws_from_rest();
    for side in stays.iter().filter(|x| !(q.ground == Some(true) && **x == GROUND) && of(s, x).is_some_and(|b| shut(&b))) {
        notes.push(format!("the {} side stays as it is: the part stands on it or reaches it", surface_label(side)));
    }
    if q.ground.is_none() && size.is_some() && z_is_up(&p) && of(s, GROUND).is_some_and(|b| opened.contains(&b.name)) {
        notes.push("the part hangs in the air, and air comes in from below it too. If it stands on the ground: Let the air stand still > On the ground, on the region's menu (case.still_air with ground true)".into());
    }

    // the start
    let still = Initial::Uniform { velocity: [0.0; 3] };
    let goes = |i: &Initial| matches!(i, Initial::Uniform { velocity } if *velocity != [0.0; 3]);
    if goes(&p.initial) {
        edit(s, SetupEdit::SetInitial { physics: p.name.clone(), initial: Some(still.clone()), pressure: None, turbulence: None, turbulence_from_inlet: false })?;
        change(format!("the start of physics \"{}\"", p.name), "at rest".into(), "there is no wind to start with".into());
    }
    if r.initial.as_ref().is_some_and(goes) {
        edit(s, SetupEdit::SetRegionInitial { region: r.name.clone(), initial: Some(still) })?;
        change(format!("the start of region \"{}\"", r.name), "at rest".into(), "there is no wind to start with".into());
    }

    // the speed that the lattice's numbers go by
    let u = rises(&s.case, &r, &p);
    if on_the_lattice(&s.case, &r) {
        if let Some(v) = u.map(|u| two_digits(REFERENCE * u)).filter(|v| *v != s.case.tunnel.speed && s.case.tunnel.speed > 0.5 * v / REFERENCE) {
            s.case.set_free_stream_speed(v);
            let rises = In(two_digits(v / REFERENCE), "m/s");
            change("the case's speed".into(), In(v, "m/s").to_string(), format!("for reference only: nothing blows, and what rises goes at about {rises}, so the time steps can be longer"));
        }
    }

    // how long it runs
    let grown = p.fires.iter().map(|f| f.hrr.time_to_peak()).fold(0.0, f64::max);
    let high = size.map(|z| {
        let e = if on_the_lattice(&s.case, &r) || r.domain.automatic { fluidcraft::tunnel::extents(z, s.case.tunnel_domain().as_ref()) } else { r.domain.metres(z) };
        let up = p.gravity.and_then(unit).map_or(2, |g| (0..3).max_by(|&a, &b| g[a].abs().total_cmp(&g[b].abs())).unwrap_or(2));
        z[up] + e[up][0] + e[up][1]
    });
    let runs = |c: &StopCriterion| c.enabled && matches!(c.kind, StopKind::FlowThroughs { .. });
    let timed = s.case.stopping.iter().any(|c| c.enabled && matches!(c.kind, StopKind::PhysicalTime { .. }));
    let (seconds, why) = match (q.seconds, u, high) {
        (Some(t), ..) => (t, "as you gave it".to_string()),
        (None, Some(u), Some(h)) => {
            let grows = if grown > 0.0 { format!("the fire is at its highest after {} s, and then ", two_digits(grown)) } else { String::new() };
            (round_up(grown + CROSSINGS * h / u), format!("{grows}what rises goes the {} of the domain's height {CROSSINGS} times, at about {}", In(two_digits(h), "m"), In(two_digits(u), "m/s")))
        }
        _ => {
            if !timed && !steady {
                notes.push(format!("nothing in the case says how fast the fluid gets, so the run lasts {WITHOUT_A_PLUME} s: give `seconds` for another time"));
            }
            (WITHOUT_A_PLUME, "nothing in the case says how fast the fluid gets".to_string())
        }
    };
    // (a time that you gave before is yours, and a steady run has none)
    if q.seconds.is_some() || !timed && !steady {
        let kind = StopKind::PhysicalTime { seconds };
        let at = s.case.stopping.0.iter().position(|c| c.enabled && matches!(c.kind, StopKind::PhysicalTime { .. })).or_else(|| s.case.stopping.0.iter().position(runs));
        let same = at.is_some_and(|i| s.case.stopping.0[i].kind == kind);
        match at {
            Some(i) => {
                let c = &mut s.case.stopping.0[i];
                // one that has the name of its kind gets the name of its new one
                let named = c.name == c.kind.default_name();
                c.kind = kind;
                let name = c.kind.default_name();
                if named && s.case.stopping.find(&name).is_none() {
                    s.case.stopping.0[i].name = name;
                }
            }
            None => {
                s.case.stopping.add(StopCriterion::new(kind));
            }
        }
        if !same {
            change("the run's length".into(), format!("{seconds} s"), why);
        }
    }
    for c in s.case.stopping.0.iter_mut().filter(|c| !steady && runs(c)) {
        c.enabled = false;
        change(format!("stopping criterion \"{}\"", c.name), "off".into(), "it counts passes of a wind that does not blow".into());
    }

    // what it is read by: how warm it is over the fire and how fast the air rises there, where nothing in the case measures the flow yet
    let lasts = s.case.stopping.iter().filter(|c| c.enabled).find_map(|c| if let StopKind::PhysicalTime { seconds } = c.kind { Some(seconds) } else { None });
    let measures = s.case.reports.iter().any(|x| of_the_flow(&s.case.reports, x, 0));
    let top = place.zip(size).filter(|_| z_is_up(&p)).map(|((_, hi), z)| {
        let e = if on_the_lattice(&s.case, &r) || r.domain.automatic { fluidcraft::tunnel::extents(z, s.case.tunnel_domain().as_ref()) } else { r.domain.metres(z) };
        hi[2] + e[2][1]
    });
    if let Some((fire, at)) = top.filter(|_| !measures).and_then(|top| over_the_fire(&s.case, &r, &p, top)) {
        let over = if p.fires.len() > 1 { fire } else { "the fire".into() };
        // the flames puff, so a value at one moment says little: means over half of the run once the fire is at its highest
        let last = lasts.filter(|_| !steady).map(|t| two_digits((0.5 * (t - grown)).max(0.1 * t)));
        let at_it = |name: String, field: FieldRef, unit: &str| Report {
            average_over: last.map(Window::LastTime),
            ..Report::new(&s.case.reports.unique_name(&name), ReportKind::Probe { at, quantity: Default::default(), field: Some(field), at_part: None, field_unit: unit.into() })
        };
        let new = [
            at_it(format!("Temperature over {over}"), FieldRef::new("Temperature"), "K"),
            at_it(format!("Upward speed over {over}"), FieldRef { name: "Velocity".into(), component: Component::Z }, "m/s"),
        ];
        let [warm, fast] = [0, 1].map(|k| new[k].name.clone());
        let mean = last.map_or(String::new(), |t| format!(", each a mean over the last {t} s"));
        change("the reports".into(), format!("\"{warm}\" and \"{fast}\" at {}{mean}", point(at, "m", |x| x.to_string())), "what the run says starts with them: the force on the part tells nothing about a fire in still air".into());
        let plot = Monitor::of(&s.case.monitors.unique_name(&format!("Over {over}")), &[warm.as_str(), fast.as_str()]);
        s.case.reports.0.splice(0..0, new);
        s.case.monitors.0.insert(0, plot);
    }

    s.case.sync_setup();
    s.case.sync_solver_from_physics();
    s.push_criteria();
    if changes.is_empty() {
        notes.push("the air stands still already: nothing was changed".into());
    } else if u.is_none() && p.fires.is_empty() {
        notes.push("nothing blows now: the fluid moves by what is warm or light in it, or by what turns or blows in the case".into());
    }
    let mut out = json!({"node": format!("regions/{}", r.name), "opened": opened, "changes": changes, "notes": notes});
    out["issues"] = issues(s);
    Ok(out.into())
}

/// `x`, a length of the domain `d`, with its unit.
fn length(d: &Domain, x: f64) -> String {
    if d.unit == DomainUnit::Metres { In(x, "m").to_string() } else { format!("{x} part lengths") }
}

/// "an inlet", "a wall without friction".
fn with_article(word: &str) -> String {
    format!("{} {word}", if word.starts_with(['a', 'e', 'i', 'o', 'u']) { "an" } else { "a" })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::execute;
    use serde_json::Value;

    fn ok(s: &mut Session, id: &str, p: Value) -> Value {
        execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
    }

    /// A wind tunnel with a box of 1 m in it, that has `below` m of air under it.
    fn tunnel(below: f64) -> Session {
        let mut s = Session::default();
        ok(&mut s, "parts.add", json!({"name": "Bin", "source": {"type": "box", "size": [1.0, 1.0, 1.0]}}));
        ok(&mut s, "case.set", json!({"cells": 8, "speed": 10.0}));
        ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 1.5, "x_max": 1.5, "y_min": 1.5, "y_max": 1.5, "z_min": below, "z_max": 4.0}}));
        s
    }

    /// 100 kW over the box.
    fn burns(s: &mut Session, hrr: Value) {
        let shape = json!({"type": "box", "min": [-0.3, -0.3, 1.1], "max": [0.3, 0.3, 1.9]});
        ok(s, "fire.set", json!({"physics": "Fluid", "fire": {"name": "Bin", "shape": shape, "hrr": hrr}}));
    }

    fn kinds(s: &Session) -> Vec<(String, BoundaryKind)> {
        s.case.setup.regions.0[0].boundaries.iter().flat_map(|b| b.surfaces.iter().map(|x| (x.clone(), b.kind.clone()))).filter(|(x, _)| DOMAIN_SURFACES.contains(&x.as_str())).collect()
    }

    fn found(r: &Value, rule: &str) -> usize {
        r["issues"].as_array().unwrap().iter().filter(|i| i["rule"] == rule).count()
    }

    fn ends(s: &Session) -> Vec<StopKind> {
        s.case.stopping.iter().filter(|c| c.enabled).map(|c| c.kind.clone()).collect()
    }

    const OPEN: BoundaryKind = BoundaryKind::Outlet { pressure: 0.0 };

    /// A fire in a wind tunnel without a wind: the advisor finds what is left of the tunnel, one command puts it right, and one undo
    /// takes that back.
    #[test]
    fn a_tunnel_with_a_fire_becomes_a_room_that_is_open_all_round() {
        let mut s = tunnel(0.5);
        burns(&mut s, json!({"type": "constant", "hrr": 1e5}));
        let before = s.case.clone();
        let r = ok(&mut s, "case.still_air", json!({}));
        assert!(kinds(&s).len() == 6 && kinds(&s).iter().all(|(_, k)| *k == OPEN), "{:?}", kinds(&s));
        let walls = |c: &Case| c.setup.regions.0[0].boundaries.iter().filter(|b| b.kind == BoundaryKind::Wall { slip: false }).cloned().collect::<Vec<_>>();
        assert_eq!(walls(&s.case), walls(&before), "the part is as it was");
        assert_eq!(s.case.setup.physics.0[0].initial, Initial::Uniform { velocity: [0.0; 3] });
        // McCaffrey's 1.9 Q^(1/5) is 4.8 m/s, and the domain is 5.5 m high: twenty times through it in some 23 s
        let peak = s.case.tunnel_opts().carries.peak;
        assert!((3.5..6.5).contains(&peak), "{peak}");
        assert!(matches!(ends(&s)[..], [StopKind::PhysicalTime { seconds }] if (20.0..=40.0).contains(&seconds)), "{:?}", ends(&s));
        assert!((s.case.tunnel.speed / peak - 0.25).abs() < 0.02, "{} for {peak}", s.case.tunnel.speed);
        assert!(s.case.tunnel_faces().free_stream == [0.0; 3]);
        // nothing is wrong with it now, and each change is told with why
        assert_eq!((found(&r, "bp.fire.still_air"), found(&r, "boundary.inlet_speed")), (0, 0), "{:#}", r["issues"]);
        assert!(r["issues"].as_array().unwrap().iter().all(|i| i["error"] == false), "{:#}", r["issues"]);
        let told = r["changes"].as_array().unwrap();
        assert!(told.len() == 6 && told.iter().all(|c| ["field", "value", "reason"].iter().all(|k| c[*k].as_str().is_some_and(|t| !t.is_empty()))), "{told:#?}");
        // again: there is nothing left to do
        let still = s.case.clone();
        let again = ok(&mut s, "case.still_air", json!({}));
        assert!(again["changes"].as_array().unwrap().is_empty() && s.case == still, "{:#}", again["changes"]);
        assert!(again["notes"][0].as_str().unwrap().contains("already"), "{}", again["notes"]);
        ok(&mut s, "case.undo", json!({}));
        assert_eq!(s.case, before);
    }

    /// What the run is read by: how warm it is and how fast the air rises, half as high over the tip of the flames as they are high. The
    /// forces on the part, which come first in a wind, are no answer there.
    #[test]
    fn a_fire_in_still_air_is_measured_right_over_it() {
        let names = |v: Vec<&Report>| v.into_iter().map(|r| r.name.clone()).collect::<Vec<_>>();
        let first = |s: &Session| s.case.reports.iter().take(2).map(|r| (r.name.clone(), r.kind.clone(), r.average_over)).collect::<Vec<_>>();
        let probe = |at: [f64; 3], field: FieldRef, unit: &str| ReportKind::Probe { at, quantity: Default::default(), field: Some(field), at_part: None, field_unit: unit.into() };
        let over = |at: [f64; 3]| (probe(at, FieldRef::new("Temperature"), "K"), probe(at, FieldRef { name: "Velocity".into(), component: Component::Z }, "m/s"));

        // (the flames are 0.8 m high)
        let mut s = tunnel(0.5);
        burns(&mut s, json!({"type": "constant", "hrr": 1e5}));
        assert!(measured(&s.case).is_empty());
        ok(&mut s, "case.still_air", json!({"seconds": 20.0}));
        let (warm, fast) = over([0.0, 0.0, 2.3]);
        let last = Some(Window::LastTime(10.0));
        assert_eq!(first(&s), [("Temperature over the fire".to_string(), warm, last), ("Upward speed over the fire".to_string(), fast, last)]);
        assert_eq!(names(measured(&s.case)), ["Temperature over the fire", "Upward speed over the fire"]);
        assert_eq!((s.case.monitors.0[0].name.as_str(), &s.case.monitors.0[0].reports), ("Over the fire", &names(measured(&s.case))));
        // in a wind the forces are what a run is for
        ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": 2.0, "direction": [1.0, 0.0, 0.0]}}));
        assert!(measured(&s.case).is_empty());

        // a report of your own is what you want to know: no other is put before it
        let mut s = tunnel(0.5);
        burns(&mut s, json!({"type": "constant", "hrr": 1e5}));
        ok(&mut s, "report.add", json!({"report": {"name": "At the door", "type": "probe", "at": [1.0, 0.0, 0.0], "field": {"name": "Temperature"}}}));
        ok(&mut s, "report.add", json!({"report": {"name": "Drag, mean", "type": "statistic", "of": "Drag force", "statistic": "mean"}}));
        ok(&mut s, "report.add", json!({"report": {"name": "Door, highest", "type": "statistic", "of": "At the door", "statistic": "maximum"}}));
        let before = s.case.reports.clone();
        ok(&mut s, "case.still_air", json!({}));
        assert_eq!((&s.case.reports, names(measured(&s.case))), (&before, vec!["At the door".to_string(), "Door, highest".into()]));

        // the larger of two fires, by its name, which stands under a roof: halfway up to that, and once it burns at its highest
        let mut s = tunnel(0.5);
        ok(&mut s, "parts.add", json!({"name": "Roof", "source": {"type": "box", "size": [1.0, 1.0, 0.2]}, "placement": {"translate": [0.0, 0.0, 2.2]}}));
        burns(&mut s, json!({"type": "table", "points": [[0.0, 0.0], [10.0, 1e5]]}));
        let small = json!({"type": "sphere", "centre": [1.2, 0.0, 0.0], "radius": 0.2});
        ok(&mut s, "fire.set", json!({"physics": "Fluid", "fire": {"name": "Rag", "shape": small, "hrr": {"type": "constant", "hrr": 2e4}}}));
        ok(&mut s, "case.still_air", json!({"seconds": 30.0}));
        let (warm, _) = over([0.0, 0.0, 2.0]);
        assert_eq!(first(&s)[0], ("Temperature over Bin".to_string(), warm, Some(Window::LastTime(10.0))));

        // flames that reach the top of the domain leave no room over them
        let mut s = tunnel(0.5);
        let tall = json!({"type": "box", "min": [-0.3, -0.3, 1.1], "max": [0.3, 0.3, 4.5]});
        ok(&mut s, "fire.set", json!({"physics": "Fluid", "fire": {"name": "Bin", "shape": tall, "hrr": {"type": "constant", "hrr": 1e5}}}));
        let before = s.case.reports.clone();
        ok(&mut s, "case.still_air", json!({}));
        assert_eq!(s.case.reports, before);
    }

    /// The line that goes straight up through a point, against a triangle that leans.
    #[test]
    fn a_line_straight_up_meets_what_is_over_it() {
        let t = [[0.0, 0.0, 1.0], [2.0, 0.0, 3.0], [0.0, 2.0, 1.0]];
        assert_eq!(crosses(&t, [0.5, 0.5]), Some(1.5));
        assert_eq!(crosses(&[t[1], t[0], t[2]], [0.5, 0.5]), Some(1.5), "whichever way it faces");
        assert_eq!((crosses(&t, [1.5, 1.5]), crosses(&[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 5.0]], [1.0, 0.0])), (None, None));
    }

    /// The side that the part stands on stays what it is, and so does the middle plane of half a model and a wall with friction.
    #[test]
    fn what_the_part_stands_on_stays() {
        let mut s = tunnel(0.0);
        burns(&mut s, json!({"type": "constant", "hrr": 1e5}));
        let r = ok(&mut s, "case.still_air", json!({}));
        let slides = BoundaryKind::Wall { slip: true };
        let shut = |s: &Session| kinds(s).into_iter().filter(|(_, k)| *k != OPEN).collect::<Vec<_>>();
        assert_eq!(shut(&s), [("domain/z-".to_string(), slides.clone())]);
        assert!(r["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("−Z")), "{}", r["notes"]);
        assert_eq!(found(&r, "bp.fire.still_air"), 0, "{:#}", r["issues"]);

        let mut half = tunnel(0.0);
        ok(&mut half, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 1.5, "x_max": 1.5, "y_min": 0.0, "y_max": 1.5, "z_min": 0.0, "z_max": 4.0}}));
        ok(&mut half, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
        ok(&mut half, "boundary.type", json!({"region": "Tunnel", "name": "Tunnel sides −Z", "type": "wall"}));
        ok(&mut half, "case.still_air", json!({"seconds": 3.0}));
        assert_eq!(shut(&half), [("domain/y-".to_string(), slides), ("domain/z-".to_string(), BoundaryKind::Wall { slip: false })]);
        assert_eq!(ends(&half), [StopKind::PhysicalTime { seconds: 3.0 }]);
    }

    /// The domain of a new case is a wind tunnel's, and too low for the flames of 1 MW on a box of 1 m, which the check says with a way out.
    /// In still air it gets room for them by itself, as much on each side, and a floor when the box stands on the ground.
    #[test]
    fn a_domain_that_sizes_itself_gets_room_for_the_plume() {
        let fresh = || {
            let mut s = Session::default();
            ok(&mut s, "parts.add", json!({"name": "Bin", "source": {"type": "box", "size": [1.0, 1.0, 1.0]}}));
            ok(&mut s, "case.set", json!({"cells": 8, "speed": 2.0}));
            ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Part surface"}));
            let shape = json!({"type": "burner", "boundary": "Part surface ZMax"});
            ok(&mut s, "fire.set", json!({"physics": "Fluid", "fire": {"name": "Bin", "shape": shape, "hrr": {"type": "constant", "hrr": 1e6}}}));
            s
        };
        let lengths = |s: &Session| {
            let d = &s.case.setup.regions.0[0].domain;
            assert!(!d.automatic && d.unit == DomainUnit::Metres, "{d:?}");
            d.sides()
        };
        let mut s = fresh();
        let r = ok(&mut s, "case.check", json!({}));
        let issue = r["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "bp.fire.room").unwrap_or_else(|| panic!("{:#}", r["issues"]));
        let says = issue["message"].as_str().unwrap();
        assert!(says.contains("2.57 m high") && says.contains("ends 1.5 m over"), "{says}");
        ok(&mut s, issue["fix"]["command"].as_str().unwrap(), issue["fix"]["params"].clone());
        assert_eq!((found(&ok(&mut s, "case.check", json!({})), "bp.fire.room"), lengths(&s)), (0, [2.0, 5.0, 1.5, 1.5, 1.5, 8.0]));

        let mut s = fresh();
        let r = ok(&mut s, "case.still_air", json!({"ground": true}));
        assert_eq!((found(&r, "bp.fire.room"), lengths(&s)), (0, [2.5, 2.5, 2.5, 2.5, 0.0, 8.0]), "{:#}", r["changes"]);
        let shut = |s: &Session| kinds(s).into_iter().filter(|(_, k)| *k != OPEN).collect::<Vec<_>>();
        assert_eq!((kinds(&s).len(), shut(&s)), (6, vec![("domain/z-".to_string(), BoundaryKind::Wall { slip: false })]));
        let again = ok(&mut s, "case.still_air", json!({"ground": true}));
        assert!(again["changes"].as_array().unwrap().is_empty(), "{:#}", again["changes"]);

        // without a word on the ground the box hangs where it was, and a note says so. It can be put on the ground after that
        let mut s = fresh();
        let r = ok(&mut s, "case.still_air", json!({}));
        assert_eq!((lengths(&s), shut(&s)), ([2.5, 2.5, 2.5, 2.5, 2.5, 8.0], vec![]));
        assert!(r["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("hangs in the air")), "{}", r["notes"]);
        ok(&mut s, "case.still_air", json!({"ground": true}));
        assert_eq!((lengths(&s)[4], shut(&s)), (0.0, vec![("domain/z-".to_string(), BoundaryKind::Wall { slip: false })]));
        ok(&mut s, "physics.set", json!({"name": "Fluid", "gravity": [0.0, 9.81, 0.0]}));
        let e = execute(&mut s, "case.still_air", json!({"ground": true})).unwrap_err();
        assert!(e.message.contains("gravity"), "{e}");
    }

    /// A wind of 0 m/s leads there: the message on it names the command, and the issue on an inlet without a speed has it as its fix.
    #[test]
    fn a_wind_of_nothing_leads_to_still_air() {
        let mut s = tunnel(0.5);
        let e = execute(&mut s, "case.set", json!({"speed": 0.0})).unwrap_err();
        assert!(e.message.contains("case.still_air"), "{e}");
        let still = json!({"type": "inlet", "speed": 0.0, "direction": [1.0, 0.0, 0.0]});
        let r = ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": still}));
        let issue = r["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "boundary.inlet_speed").cloned().unwrap();
        let fix = &issue["fix"];
        assert_eq!(fix["command"], "case.still_air", "{issue:#}");
        let r = ok(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone());
        assert_eq!(found(&r, "boundary.inlet_speed"), 0);
        // (without a fire nothing says how long it should run)
        assert_eq!(ends(&s), [StopKind::PhysicalTime { seconds: WITHOUT_A_PLUME }]);
        assert!(r["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("give `seconds`")), "{}", r["notes"]);
    }

    /// A time that you gave stays, one that you give now takes its place, and a fire that grows is given the time to.
    #[test]
    fn the_run_counts_seconds() {
        let mut s = tunnel(0.5);
        burns(&mut s, json!({"type": "table", "points": [[0.0, 0.0], [60.0, 1e5]]}));
        ok(&mut s, "case.still_air", json!({}));
        assert!(matches!(ends(&s)[..], [StopKind::PhysicalTime { seconds }] if seconds >= 80.0), "{:?}", ends(&s));
        ok(&mut s, "case.still_air", json!({"seconds": 12.0}));
        assert_eq!(ends(&s), [StopKind::PhysicalTime { seconds: 12.0 }]);
        let again = ok(&mut s, "case.still_air", json!({}));
        assert_eq!((ends(&s), again["changes"].as_array().map(Vec::len)), (vec![StopKind::PhysicalTime { seconds: 12.0 }], Some(0)));
        assert!(execute(&mut s, "case.still_air", json!({"seconds": 0.0})).is_err() && execute(&mut s, "case.still_air", json!({"region": "Sea"})).is_err());
    }

    /// In the finite volumes what comes in through the sides comes from rest, and their fire rises as McCaffrey's; a steady run has no seconds
    /// to count.
    #[test]
    fn the_finite_volumes_too() {
        let mut s = tunnel(0.0);
        ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
        burns(&mut s, json!({"type": "constant", "hrr": 1e5}));
        let e = execute(&mut s, "case.still_air", json!({"seconds": 5.0})).unwrap_err();
        assert!(e.message.contains("transient"), "{e}");
        let steady = ends(&s);
        ok(&mut s, "case.still_air", json!({}));
        assert_eq!(ends(&s), steady);
        ok(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient"}));
        let r = ok(&mut s, "case.still_air", json!({"seconds": 5.0}));
        assert!(ends(&s).contains(&StopKind::PhysicalTime { seconds: 5.0 }) && found(&r, "bp.fire.still_air") == 0, "{:?}, {:#}", ends(&s), r["issues"]);
        let rest = BoundaryKind::TotalPressureInlet { total_pressure: 0.0, direction: None, temperature: None };
        let named = |s: &Session| s.case.setup.regions.0[0].boundaries.iter().map(|b| (b.name.clone(), b.kind.clone(), b.surfaces.len())).collect::<Vec<_>>();
        let open = [("Open sides".to_string(), rest.clone(), 4), ("Open top".into(), OPEN, 1)];
        assert!(open.iter().all(|b| named(&s).contains(b)), "{:?}", named(&s));
        assert!(nothing_blows(&s.case, &s.case.setup.regions.0[0]) && s.case.setup.regions.0[0].boundaries.by_name("Open top").unwrap().backflow == Backflow::Prevent);
        // the advice no longer goes by the speed that the tunnel had
        let by_the_wind = ["bp.physics.transitional", "bp.physics.laminar_at_high_re", "bp.time.step"];
        assert!(s.issues().iter().all(|i| !by_the_wind.contains(&i.rule.as_str())), "{:?}", s.issues());
        // (the part stands on the floor, which slides as it did)
        assert_eq!(kinds(&s).iter().find(|(x, _)| x == GROUND).unwrap().1, BoundaryKind::Wall { slip: true });
        let again = ok(&mut s, "case.still_air", json!({}));
        assert!(again["changes"].as_array().unwrap().is_empty(), "{:#}", again["changes"]);

        // the lattice has outlets that do as much, and has them again when it runs the case: one command each way
        ok(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "cumulant", "gpu": false}}));
        ok(&mut s, "case.still_air", json!({}));
        let of = |s: &Session| s.case.setup.regions.0[0].boundaries.iter().filter(|b| b.name.starts_with("Open")).map(|b| (b.kind.clone(), b.backflow)).collect::<Vec<_>>();
        assert_eq!(of(&s), vec![(OPEN, Backflow::Normal); 2]);
        ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "k_omega_sst"}}));
        ok(&mut s, "case.still_air", json!({}));
        assert_eq!(of(&s), [(rest.clone(), Backflow::Normal), (OPEN, Backflow::Prevent)]);

        // a gas heavier than the air draws it down after it, so that the top lets it in from rest like the sides; beside a fire it rises
        let mut g = tunnel(0.0);
        ok(&mut g, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "k_omega_sst"}}));
        ok(&mut g, "species.add", json!({"physics": "Fluid", "component": {"gas": "co2"}}));
        let leak = json!({"name": "Leak", "gas": "co2", "mass_flow": 0.05, "shape": {"type": "box", "min": [0.8, -0.3, 0.0], "max": [1.2, 0.3, 0.3]}});
        ok(&mut g, "release.set", json!({"physics": "Fluid", "release": leak}));
        let r = ok(&mut g, "case.still_air", json!({"seconds": 5.0}));
        assert!(named(&g).contains(&("Open sides".to_string(), rest.clone(), 5)) && g.case.setup.regions.0[0].boundaries.by_name("Open top").is_none(), "{:?}", named(&g));
        assert!(r["changes"].as_array().unwrap().iter().any(|c| c["reason"] == "\u{2212}X, +X, \u{2212}Y, +Y, +Z: what comes in comes from rest"), "{:#}", r["changes"]);
        let again = ok(&mut g, "case.still_air", json!({}));
        assert!(again["changes"].as_array().unwrap().is_empty(), "{:#}", again["changes"]);
        burns(&mut g, json!({"type": "constant", "hrr": 1e5}));
        ok(&mut g, "case.still_air", json!({}));
        assert!(open.iter().all(|b| named(&g).contains(b)), "{:?}", named(&g));

        // a room with walls round it that is open above has its one opening for both: the fire may run
        ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Open sides", "type": "wall"}));
        ok(&mut s, "case.still_air", json!({}));
        assert!(named(&s).contains(&("Open top".to_string(), rest, 1)), "{:?}", named(&s));
        assert!(!s.issues().iter().any(|i| i.rule == "fire.no_opening"));

        // a room with walls all round is not opened: no wind blows there
        ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Open top", "type": "wall"}));
        ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Tunnel sides", "type": "wall"}));
        let room = kinds(&s);
        ok(&mut s, "case.still_air", json!({}));
        assert_eq!(kinds(&s), room);
    }

    #[test]
    fn numbers_are_easy_to_read() {
        for (t, up) in [(16.3, 20.0), (20.0, 20.0), (21.0, 25.0), (0.63, 0.8), (99.0, 100.0), (101.0, 120.0), (4.01, 5.0)] {
            assert_eq!(round_up(t), up, "{t}");
        }
        assert_eq!((two_digits(1.2345), two_digits(0.0987), two_digits(47.6)), (1.2, 0.099, 48.0));
    }
}
