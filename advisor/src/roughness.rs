// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rough walls ([`fluidcraft_case::roughness`]): the sand-grain height or roughness length of a
//! no-slip wall, the ground under a wind, and ship hulls. The facts come from the setup; how far
//! the cells next to each rough wall reach comes from the latest run, which the command layer
//! fills in ([`RoughWall::first_cells`]).
//!
//! The rules:
//!
//! * `bp.physics.roughness_solver`: rough walls that are run as smooth ones (on the lattice
//!   Boltzmann method where its walls hold the fluid, and on the density-based, the free-surface
//!   and the two-fluid solvers).
//! * `bp.physics.roughness_low_y_plus`: rough walls where the physics resolves the viscous
//!   sublayer: what works (the rough law of the wall at any y+) and what does not (a transition
//!   model, which has no roughness-induced transition).
//! * `bp.mesh.roughness_first_cell`: cell centres next to a rough wall below its sand-grain
//!   height (Blocken, Stathopoulos & Carmeliet 2007).
//! * `bp.boundary.ground_roughness`: ground of another roughness than the wind profile at the
//!   inlet assumes (Richards & Hoxey 1993; Blocken et al. 2007).
//! * `bp.physics.gusts_solver`: gusts in a wind that the finite volumes run, which have them in
//!   their turbulence model.
//! * `bp.physics.hull_roughness`: a ship hull and the ITTC 1978 roughness allowance ΔC_F
//!   (Townsin's formula, 17th ITTC 1984; Schultz 2007).

use crate::{Facts, SolverKind};
use fluidcraft_case::gusts::Gusts;
use fluidcraft_case::roughness::{
    ittc_roughness_allowance, length_text, WallRoughness, HULL_SURFACES, ITTC_HULL_ROUGHNESS,
    KS_PLUS_SMOOTH,
};
use fluidcraft_case::setup::{Boundary, BoundaryKind, Phases, Setup, Turbulence, WallTreatment};
use fluidcraft_case::units::written;
use fluidcraft_case::wind::WindProfile;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The rough walls of a setup, the wind over its ground, and its ship hulls.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RoughnessFacts {
    /// Every no-slip wall with a roughness.
    #[serde(default)]
    pub walls: Vec<RoughWall>,
    /// Every inlet with a wind profile, and the ground the wind blows over.
    #[serde(default)]
    pub winds: Vec<WindOverGround>,
    /// The parts' no-slip walls in a liquid: hulls, with their roughness.
    #[serde(default)]
    pub hulls: Vec<HullWall>,
}

/// A no-slip wall with a roughness, and the physics of its region.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RoughWall {
    /// The region and boundary (tree node `regions/<region>/<boundary>`).
    pub region: String,
    pub boundary: String,
    /// The surfaces the boundary covers (its mesh patches carry these names, or its own).
    #[serde(default)]
    pub surfaces: Vec<String>,
    pub roughness: WallRoughness,
    /// The region's physics, its turbulence model and wall treatment.
    pub physics: String,
    pub turbulence: Turbulence,
    pub wall_treatment: WallTreatment,
    /// The cells next to the wall in the latest run (None: no run, or it is not current).
    #[serde(default)]
    pub first_cells: Option<FirstCells>,
}

/// How far the centres of the cells next to a wall lie from it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FirstCells {
    /// Distance of the cell centres from the wall, m.
    pub min: f64,
    pub median: f64,
    pub max: f64,
    /// Share of the cells (0–1) whose centre lies below the wall's sand-grain height.
    pub below_roughness: f64,
}

impl FirstCells {
    /// Statistics of the centre distances `d` (m) of the cells next to a wall of sand-grain
    /// height `k_s`; None without finite distances above zero.
    pub fn of(d: &[f64], k_s: f64) -> Option<FirstCells> {
        let mut v: Vec<f64> = d
            .iter()
            .copied()
            .filter(|x| x.is_finite() && *x > 0.0)
            .collect();
        if v.is_empty() {
            return None;
        }
        v.sort_by(f64::total_cmp);
        let below = v.iter().filter(|x| **x < k_s).count() as f64 / v.len() as f64;
        Some(FirstCells {
            min: v[0],
            median: v[v.len() / 2],
            max: v[v.len() - 1],
            below_roughness: below,
        })
    }
}

/// An inlet with a wind profile and the ground of its region.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindOverGround {
    pub region: String,
    /// The inlet the wind comes in through.
    pub inlet: String,
    /// It is the region's main inlet, whose wind the lattice solver's ground goes by.
    #[serde(default)]
    pub main: bool,
    /// The roughness length z₀ the profile is for, m.
    pub roughness_length: f64,
    /// The whole profile, with the gusts that a lattice Boltzmann run follows.
    #[serde(default)]
    pub wind: WindProfile,
    /// The region's ground: the walls and symmetry planes on the bottom of the domain, or
    /// named ground, terrain or floor.
    pub ground: Vec<GroundWall>,
}

/// A boundary that the ground is made of.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct GroundWall {
    pub boundary: String,
    /// The boundary covers other sides of the domain as well (the tunnel's sides and top).
    #[serde(default)]
    pub shared: bool,
    /// The boundary covers the bottom of the domain.
    #[serde(default)]
    pub bottom: bool,
    /// A no-slip wall (false: a slip wall or symmetry plane, which has no friction).
    pub no_slip: bool,
    /// None: smooth.
    pub roughness: Option<WallRoughness>,
}

/// A no-slip wall of a part in a liquid.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct HullWall {
    pub region: String,
    pub boundary: String,
    /// None: smooth.
    pub roughness: Option<WallRoughness>,
}

/// Liquids are at least this dense, kg/m³ (gases at most a few).
const LIQUID_DENSITY: f64 = 500.0;
/// A hull is at least this many times longer than it is wide or high.
const SLENDER: f64 = 3.0;
/// And runs at a Reynolds number of a towing-tank model or more.
const SHIP_REYNOLDS: f64 = 1e6;
/// Cells below k_s on more than this share of a wall are worth a word.
const BELOW_SHARE: f64 = 0.1;
/// Ground and wind roughness lengths further apart than this factor disagree.
const Z0_FACTOR: f64 = 1.15;

impl RoughnessFacts {
    /// The rough walls, winds and hulls of `setup`; None without any.
    pub fn of(setup: &Setup) -> Option<RoughnessFacts> {
        let mut f = RoughnessFacts::default();
        for r in setup.regions.iter() {
            let Some(p) = setup.physics.by_name(&r.physics) else {
                continue;
            };
            let no_slip = |b: &Boundary| matches!(b.kind, BoundaryKind::Wall { slip: false });
            for b in r.boundaries.iter().filter(|b| no_slip(b)) {
                let Some(roughness) = b.roughness else {
                    continue;
                };
                f.walls.push(RoughWall {
                    region: r.name.clone(),
                    boundary: b.name.clone(),
                    surfaces: b.surfaces.clone(),
                    roughness,
                    physics: p.name.clone(),
                    turbulence: p.turbulence,
                    wall_treatment: p.wall_treatment,
                    first_cells: None,
                });
            }
            for b in r.boundaries.iter() {
                let (BoundaryKind::Inlet { .. }, Some(w)) = (&b.kind, &b.wind) else {
                    continue;
                };
                let ground = r
                    .boundaries
                    .iter()
                    .filter(|g| {
                        matches!(g.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry)
                            && is_ground(g)
                    })
                    .map(|g| GroundWall {
                        boundary: g.name.clone(),
                        shared: g
                            .surfaces
                            .iter()
                            .any(|s| s.starts_with("domain/") && s != "domain/z-"),
                        bottom: g.surfaces.iter().any(|s| s == "domain/z-"),
                        no_slip: no_slip(g),
                        roughness: g.roughness,
                    })
                    .collect();
                f.winds.push(WindOverGround {
                    region: r.name.clone(),
                    inlet: b.name.clone(),
                    main: r.main_inlet().is_some_and(|m| m.name == b.name),
                    roughness_length: w.roughness_length,
                    wind: *w,
                    ground,
                });
            }
            let liquid = match &p.phases {
                Phases::FreeSurface { .. } => true,
                Phases::Single { material } => setup
                    .material(material)
                    .is_some_and(|m| m.density >= LIQUID_DENSITY),
            };
            if liquid {
                // a part's surface is "<part>/<surface>"; the domain's are "domain/…"
                let on_part = |b: &Boundary| {
                    b.surfaces
                        .iter()
                        .any(|s| s.contains('/') && !s.starts_with("domain/"))
                };
                for b in r.boundaries.iter().filter(|b| no_slip(b) && on_part(b)) {
                    f.hulls.push(HullWall {
                        region: r.name.clone(),
                        boundary: b.name.clone(),
                        roughness: b.roughness,
                    });
                }
            }
        }
        (!f.walls.is_empty() || !f.winds.is_empty() || !f.hulls.is_empty()).then_some(f)
    }
}

/// A boundary on the bottom of the domain (z is up, as for the wind profile), or named as
/// ground.
fn is_ground(b: &Boundary) -> bool {
    let named = |s: &str| {
        let s = s.to_lowercase();
        ["ground", "terrain", "floor"].iter().any(|w| s.contains(w))
    };
    b.surfaces.iter().any(|s| s == "domain/z-" || named(s)) || named(&b.name)
}

/// The rough-wall rules' findings.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(r) = &f.roughness else { return };
    let applied = solver(f, r, v);
    if applied && f.solver == SolverKind::Fv {
        low_y_plus(r, v);
        for w in &r.walls {
            first_cells(w, r, v);
        }
    }
    for w in &r.winds {
        ground(w, f.solver == SolverKind::Lbm, v);
        if f.solver == SolverKind::Fv && w.wind.gusts.is_some() {
            let text = format!("the gusts of the wind at inlet \"{}\" are for the lattice Boltzmann solver, which follows each of them; the finite volumes have them in their turbulence model, and run the same without", w.inlet);
            let steady = WindProfile { gusts: None, ..w.wind };
            let i = Issue::info(node(&w.region, &w.inlet), text).rule("bp.physics.gusts_solver");
            v.push(i.fix("Take the gusts off", "boundary.wind", json!({"region": w.region, "name": w.inlet, "wind": steady})));
        }
    }
    hulls(f, r, applied, v);
}

fn node(region: &str, boundary: &str) -> NodePath {
    NodePath::new(&["regions", region, boundary])
}

/// A list of boundary names in quotes, "a", "b" and "c".
fn names<'a>(n: impl Iterator<Item = &'a str>) -> String {
    let v: Vec<String> = n.map(|s| format!("\"{s}\"")).collect();
    match v.len() {
        0 | 1 => v.concat(),
        k => format!("{} and {}", v[..k - 1].join(", "), v[k - 1]),
    }
}

/// A roughness length or sand-grain height in metres, to three digits.
fn metres(x: f64) -> String {
    if !(x.is_finite() && x > 0.0) {
        return format!("{x} m");
    }
    written(x, "m", |x| {
        let decimals = (2 - x.log10().floor() as i32).max(0) as usize;
        let s = format!("{x:.decimals$}");
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    })
}

/// The command that sets a boundary's roughness.
fn set_roughness(region: &str, boundary: &str, r: WallRoughness) -> serde_json::Value {
    json!({"region": region, "name": boundary, "roughness": r})
}

/// Rough walls that are run as smooth ones: on the lattice Boltzmann method where its walls hold the
/// fluid (fix: the friction of the law of the wall, or the finite-volume method), the density-based,
/// the free-surface and the two-fluid solvers. False there (the roughness is not applied), true
/// where it is. The lattice solver takes no friction off a rough ground under a wind, which is said
/// as it is instead.
fn solver(f: &Facts, r: &RoughnessFacts, v: &mut Vec<Issue>) -> bool {
    let density_based = f.stream.as_ref().is_some_and(|s| s.mach.is_some());
    let free_surface = f.physics.as_ref().is_some_and(|p| p.free_surface);
    let lbm = f.solver == SolverKind::Lbm;
    if !(lbm || density_based || free_surface || f.eulerian.is_some()) {
        return true;
    }
    let wind_over = |w: &RoughWall| {
        let ground = lbm && w.surfaces.iter().any(|s| s == "domain/z-");
        r.winds.iter().find(|g| ground && g.main && g.region == w.region)
    };
    // (where gusts come in with the wind the ground takes its friction)
    for (w, wind) in r.walls.iter().filter_map(|w| Some((w, wind_over(w)?))).filter(|(_, g)| g.wind.gusts.is_none()) {
        let text = format!(
            "the lattice Boltzmann method has no rough walls: under the steady wind of inlet \"{}\" it takes no friction off the rough ground \"{}\", so the wind reaches the body as it came in, whatever the ground's z₀. Gusts bring down what the ground takes: with them the ground has its friction, and the body meets the turbulent wind it stands in",
            wind.inlet, w.boundary
        );
        let gusty = WindProfile { gusts: Some(Gusts::default()), ..wind.wind };
        let i = Issue::info(node(&w.region, &w.boundary), text).rule("bp.physics.roughness_solver");
        v.push(i.fix("Let gusts come in with the wind", "boundary.wind", json!({"region": w.region, "name": wind.inlet, "wind": gusty})));
    }
    // the other walls, and the other sides of a boundary that covers the bottom and more
    let beyond = |w: &RoughWall| w.surfaces.iter().any(|s| s != "domain/z-");
    let smooth: Vec<&RoughWall> = r.walls.iter().filter(|w| wind_over(w).is_none() || beyond(w)).collect();
    let Some(first) = smooth.first() else {
        return false;
    };
    let lattice = f.lattice.as_ref().filter(|l| lbm && l.les_at_reynolds.is_some());
    if lattice.is_some_and(|l| l.wall_law) {
        return true;
    }
    let which = if lbm {
        "the lattice Boltzmann method"
    } else if density_based {
        "the density-based solver"
    } else if free_surface {
        "the free-surface solver"
    } else {
        "the two-fluid (Eulerian) solver"
    };
    let walls = names(smooth.iter().map(|w| w.boundary.as_str()));
    if lattice.is_some() {
        let i = Issue::warning(
            node(&first.region, &first.boundary),
            format!("the walls of the lattice Boltzmann method hold the fluid here, so it takes {walls} as smooth. They feel their roughness where they take the friction of the law of the wall: by themselves from a Reynolds number of 500 000 on, and below that with the wall treatment Wall functions"),
        );
        let law = json!({"name": first.physics, "wall_treatment": WallTreatment::WallFunctions});
        v.push(i.rule("bp.physics.roughness_solver").fix("Take the friction of the law of the wall", "physics.set", law));
        return false;
    }
    let i = Issue::warning(
        node(&first.region, &first.boundary),
        format!("{which} has no rough walls: it takes {walls} as smooth; the pressure-based finite-volume solver (one fluid, RANS or DES) takes their roughness"),
    )
    .rule("bp.physics.roughness_solver");
    v.push(if lbm {
        i.fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": "steady"}}))
    } else {
        i.hint("for the friction of rough walls, run single-phase on the pressure-based finite-volume solver; otherwise remove the roughness, or add its effect to the results afterwards")
    });
    false
}

/// Rough walls where the physics resolves the viscous sublayer (low y+), physics by physics:
/// what works, and the transition model, which has no roughness-induced transition.
fn low_y_plus(r: &RoughnessFacts, v: &mut Vec<Issue>) {
    let mut done: Vec<&str> = vec![];
    for w in &r.walls {
        // the elliptic-blending k-ε model has no rough-wall form: its own advice
        // (`bp.physics.ebke_rough_wall`, crate::elliptic_blending)
        if done.contains(&w.physics.as_str())
            || !w.turbulence.uses_wall_treatment()
            || w.turbulence == Turbulence::EllipticBlendingKEpsilon
        {
            continue;
        }
        let transition = w.turbulence.resolves_transition();
        if !transition && w.wall_treatment != WallTreatment::LowYPlus {
            continue;
        }
        done.push(&w.physics);
        let mine: Vec<&RoughWall> = r.walls.iter().filter(|x| x.physics == w.physics).collect();
        let walls = names(mine.iter().map(|x| x.boundary.as_str()));
        let (is, they) = if mine.len() == 1 {
            ("is", "it")
        } else {
            ("are", "they")
        };
        let at = NodePath::new(&["physics", &w.physics]);
        if transition {
            v.push(
                Issue::warning(
                    at,
                    format!(
                        "{walls} {is} rough, but the transition model of physics \"{}\" has no roughness-induced transition: FluidCraft gives rough walls the fully turbulent rough law of the wall, while the model decides by itself where the boundary layer next to {they} turns turbulent. Roughness trips boundary layers early; k-ω SST without transition takes them as turbulent throughout",
                        w.physics
                    ),
                )
                .rule("bp.physics.roughness_low_y_plus")
                .fix("Use k-ω SST", "physics.set", json!({"name": w.physics, "turbulence": Turbulence::KOmegaSst.id()})),
            );
        } else {
            v.push(
                Issue::info(
                    at,
                    format!(
                        "physics \"{}\" resolves the viscous sublayer (low y+), and {walls} {is} rough: FluidCraft takes rough walls through the rough law of the wall at any y+ (it moves the wall's origin down by the roughness), so the fine mesh works for {they}. Where k_s+ is above about 5 the grains reach out of the viscous sublayer, and cells next to the wall at y+ ≈ 1 resolve nothing the law does not already give: cells up to y+ ≈ 30–300 there cost less for the same friction",
                        w.physics
                    ),
                )
                .rule("bp.physics.roughness_low_y_plus"),
            );
        }
    }
}

/// Cell centres next to a sand-grain wall below its sand-grain height, from the latest run.
fn first_cells(w: &RoughWall, r: &RoughnessFacts, v: &mut Vec<Issue>) {
    let Some(c) = w.first_cells else { return };
    // a roughness length holds at any height (it is the wind profile itself)
    if matches!(w.roughness, WallRoughness::RoughnessLength { .. })
        || c.below_roughness <= BELOW_SHARE
    {
        return;
    }
    let k_s = w.roughness.sand_grain_height();
    let i = Issue::info(
        node(&w.region, &w.boundary),
        format!(
            "the centres of {:.0} % of the cells next to \"{}\" lie below its sand-grain height k_s = {} ({} to {} from the wall): those cells sit among the grains, where no law of the wall describes the flow. FluidCraft's rough law does not break down there (it moves the wall's origin down instead of needing cells above k_s), so friction and loads stay right; for the flow close to the wall, make the cells next to it at least k_s high",
            100.0 * c.below_roughness,
            w.boundary,
            length_text(k_s),
            length_text(c.min),
            length_text(c.max)
        ),
    )
    .rule("bp.mesh.roughness_first_cell");
    // the ground under a wind: its roughness length holds at every height
    let ground = r
        .winds
        .iter()
        .any(|g| g.region == w.region && g.ground.iter().any(|b| b.boundary == w.boundary));
    v.push(if ground {
        let z0 = w.roughness.length();
        i.fix(
            format!("Give the ground its roughness length z₀ = {}", metres(z0)),
            "boundary.roughness",
            set_roughness(&w.region, &w.boundary, WallRoughness::roughness_length(z0)),
        )
    } else {
        i
    });
}

/// The ground under a wind: as rough as the profile at the inlet assumes, so that the wind
/// reaches the body as it came in. The lattice solver takes no friction off a slip ground or a
/// rough one, so there only a smooth no-slip ground changes the wind.
fn ground(w: &WindOverGround, lbm: bool, v: &mut Vec<Issue>) {
    let z0 = w.roughness_length;
    if !(z0.is_finite() && z0 > 0.0) {
        return;
    }
    let why = "so the wind changes on its way to the body: over smoother ground it speeds up near the ground and its turbulence fades, over rougher ground the opposite (the profile only holds over ground of its own roughness)";
    for g in &w.ground {
        if lbm && g.bottom && (!g.no_slip || (w.main && g.roughness.is_some())) {
            continue;
        }
        let text = match g.roughness {
            None if lbm => format!("the wind at inlet \"{}\" comes over ground of roughness length z₀ = {}, but the ground \"{}\" is smooth, and the lattice Boltzmann solver slows the wind near a smooth ground on its way to the body", w.inlet, metres(z0), g.boundary),
            _ if !g.no_slip => format!("the wind at inlet \"{}\" blows over \"{}\", which has no friction (a slip wall or symmetry plane), {why}", w.inlet, g.boundary),
            None => format!("the wind at inlet \"{}\" comes over ground of roughness length z₀ = {}, but the ground \"{}\" is smooth, {why}", w.inlet, metres(z0), g.boundary),
            Some(rough) => {
                let zg = rough.length();
                if (zg / z0).ln().abs() <= Z0_FACTOR.ln() {
                    continue;
                }
                let what = match rough {
                    WallRoughness::RoughnessLength { .. } => format!("roughness length z₀ = {}", metres(zg)),
                    _ => format!(
                        "{}, which FluidCraft's rough law of the wall takes as z₀ = {} (k_s ≈ 32.6 z₀; the k_s = 9.793 z₀/C_s of Blocken et al. 2007 is for the wall functions of other programs)",
                        rough.summary(),
                        metres(zg)
                    ),
                };
                format!("the ground \"{}\" has {what}, but the wind at inlet \"{}\" is for z₀ = {}, {why}", g.boundary, w.inlet, metres(z0))
            }
        };
        let i =
            Issue::warning(node(&w.region, &g.boundary), text).rule("bp.boundary.ground_roughness");
        let (region, name) = (&w.region, &g.boundary);
        // one step at a time: the ground on its own, a no-slip wall, the wind's z₀
        v.push(if g.shared {
            i.fix(
                "Split the ground off the other sides",
                "boundary.split",
                json!({"region": region, "name": name}),
            )
        } else if !g.no_slip {
            i.fix(
                "Make the ground a no-slip wall",
                "boundary.set",
                json!({"region": region, "name": name, "kind": {"type": "wall", "slip": false}}),
            )
        } else {
            i.fix(
                format!("Give the ground z₀ = {}", metres(z0)),
                "boundary.roughness",
                set_roughness(region, name, WallRoughness::roughness_length(z0)),
            )
        });
    }
}

/// A ship hull: smooth at a scale where new paint is felt (add the ITTC 1978 roughness
/// allowance, or give the hull its roughness), or rough (do not add it again). `applied`:
/// the solver takes the roughness.
fn hulls(f: &Facts, r: &RoughnessFacts, applied: bool, v: &mut Vec<Issue>) {
    let Some(flow) = &f.flow else { return };
    let (u, l, nu) = (flow.speed.abs(), flow.length, flow.nu);
    if r.hulls.is_empty() || !(u > 0.0 && l > 0.0 && nu > 0.0) || l < SLENDER * flow.frontal {
        return;
    }
    let re = u * l / nu;
    if re < SHIP_REYNOLDS {
        return;
    }
    // the hull's friction velocity from the ITTC 1957 line, C_F = 0.075/(log₁₀ Re − 2)²
    let cf = 0.075 / (re.log10() - 2.0).powi(2);
    let u_tau = u * (cf / 2.0).sqrt();
    let ks_plus = |k_s: f64| k_s * u_tau / nu;
    let allowance = ittc_roughness_allowance(ITTC_HULL_ROUGHNESS, l, re);
    // a freshly applied antifouling coating (Schultz 2007): AHR 150 μm, k_s 30 μm
    let (paint, paint_ahr, paint_ks) = HULL_SURFACES[1];
    let paint_ks = paint_ks / 1e6;
    for h in &r.hulls {
        let at = node(&h.region, &h.boundary);
        match h.roughness {
            None => {
                let kp = ks_plus(paint_ks);
                if kp < KS_PLUS_SMOOTH {
                    // a towing-tank model: smooth, like the model it compares with
                    continue;
                }
                let i = Issue::info(
                    at,
                    format!(
                        "hull \"{}\" is smooth, but at this size and speed (Re = {re:.2e}) a new ship's paint is felt: {} (AHR {paint_ahr:.0} μm, k_s ≈ {} μm) has k_s+ ≈ {kp:.0}. The ITTC 1978 method adds ΔC_F = {allowance:.2e} for it to a smooth hull's friction coefficient: add that to the result, or give the hull its roughness and add nothing",
                        h.boundary,
                        paint.to_lowercase(),
                        paint_ks * 1e6
                    ),
                )
                .rule("bp.physics.hull_roughness");
                v.push(if applied {
                    i.fix(
                        "Give the hull new paint (k_s = 30 μm)",
                        "boundary.roughness",
                        set_roughness(&h.region, &h.boundary, WallRoughness::sand_grain(paint_ks)),
                    )
                } else {
                    i
                });
            }
            // the solver's own rule says it leaves the roughness out
            Some(_) if !applied => {}
            Some(rough) => {
                let kp = ks_plus(rough.sand_grain_height());
                let text = if kp < KS_PLUS_SMOOTH {
                    format!(
                        "hull \"{}\" has {}, but at this size and speed (Re = {re:.2e}) it hides in the viscous sublayer (k_s+ ≈ {kp:.1}, below 2.25) and changes nothing; towing-tank models are smooth, and the ITTC 1978 method adds the roughness of the full-size ship afterwards (ΔC_F)",
                        h.boundary,
                        rough.summary()
                    )
                } else {
                    format!(
                        "hull \"{}\" has {} (k_s+ ≈ {kp:.0}, {}): the computed resistance already includes the roughness, so do not add the ITTC 1978 roughness allowance on top (ΔC_F = {allowance:.2e} for a new hull of AHR 150 μm)",
                        h.boundary,
                        rough.summary(),
                        WallRoughness::regime(kp)
                    )
                };
                v.push(Issue::info(at, text).rule("bp.physics.hull_roughness"));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, Flow, Lattice, Physics, Severity, StreamFacts};
    use fluidcraft_case::setup::{material, templates::wind_tunnel, Setup, Time};

    const MINE: [&str; 6] = [
        "bp.physics.roughness_solver",
        "bp.physics.roughness_low_y_plus",
        "bp.mesh.roughness_first_cell",
        "bp.boundary.ground_roughness",
        "bp.physics.gusts_solver",
        "bp.physics.hull_roughness",
    ];

    /// A part in air in a wind tunnel (region "Tunnel", physics "Fluid", k-ω SST at all y+),
    /// with `edit` applied.
    fn setup(edit: impl FnOnce(&mut Setup)) -> Setup {
        let mut s = wind_tunnel("car.stl".into(), 1.0, 20.0, material("Air").unwrap());
        s.physics.0[0].turbulence = Turbulence::KOmegaSst;
        s.physics.0[0].wall_treatment = WallTreatment::AllYPlus;
        edit(&mut s);
        s
    }

    fn boundary<'a>(s: &'a mut Setup, name: &str) -> &'a mut Boundary {
        s.regions.0[0]
            .boundaries
            .0
            .iter_mut()
            .find(|b| b.name == name)
            .unwrap()
    }

    fn facts(s: &Setup, treatment: WallTreatment, turbulence: Turbulence) -> Facts {
        Facts {
            solver: SolverKind::Fv,
            physics: Some(Physics {
                name: "Fluid".into(),
                time: Time::Steady,
                turbulence,
                wall_treatment: treatment,
                free_surface: false,
                moving_body: false,
            }),
            roughness: RoughnessFacts::of(s),
            ..Default::default()
        }
    }

    /// A lattice whose cells cannot resolve the Reynolds number `re`.
    fn coarse(re: f64, wall_law: bool) -> Lattice {
        Lattice { mesh: "Mesh".into(), cells_across: 32, upstream: 3.0, downstream: 6.0, sides: 3.0, cross_section: 42.0, on_ground: false, les_at_reynolds: Some(re), wall_law }
    }

    /// The findings of the rough-wall rules, each checked to be in the catalog.
    fn mine(f: &Facts) -> Vec<Issue> {
        let v: Vec<Issue> = advise(f)
            .into_iter()
            .filter(|i| MINE.contains(&i.rule.as_str()))
            .collect();
        assert!(v.iter().all(|i| rule(&i.rule).is_some()), "{v:?}");
        v
    }

    fn rough_part(s: &mut Setup, r: WallRoughness) {
        boundary(s, "Part surface").roughness = Some(r);
    }

    #[test]
    fn the_rules_are_in_the_catalog_with_sources() {
        for id in MINE {
            let r = rule(id).unwrap_or_else(|| panic!("{id} is not in the catalog"));
            assert!(!r.source.is_empty() && !r.why.is_empty());
        }
    }

    #[test]
    fn a_smooth_case_has_no_roughness_facts() {
        assert!(RoughnessFacts::of(&Setup::default()).is_none());
        let s = setup(|s| rough_part(s, WallRoughness::sand_grain(1e-4)));
        let r = RoughnessFacts::of(&s).unwrap();
        assert_eq!(r.walls.len(), 1);
        assert_eq!(r.walls[0].boundary, "Part surface");
        assert!(
            r.winds.is_empty() && r.hulls.is_empty(),
            "air is no liquid: {r:?}"
        );
        // all y+ on the finite-volume solver: nothing to say before a run
        assert!(mine(&facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst)).is_empty());
    }

    #[test]
    fn solvers_without_rough_walls_say_so() {
        let s = setup(|s| rough_part(s, WallRoughness::sand_grain(1e-4)));
        let mut f = facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst);
        f.solver = SolverKind::Lbm;
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(v[0].rule, "bp.physics.roughness_solver");
        assert_eq!(v[0].fix.as_ref().unwrap().command, "solver.set");
        assert!(
            v[0].message.contains("\"Part surface\""),
            "{}",
            v[0].message
        );
        // where its grid cannot resolve the flow, its walls can take the law's friction, and then they feel it
        for (wall_law, says) in [(false, 1), (true, 0)] {
            f.lattice = Some(coarse(1e5, wall_law));
            let v = mine(&f);
            assert_eq!(v.len(), says, "{v:?}");
            if let Some(i) = v.first() {
                let fix = i.fix.as_ref().unwrap();
                assert_eq!((fix.command.as_str(), &fix.params), ("physics.set", &json!({"name": "Fluid", "wall_treatment": "wall_functions"})));
                assert!(i.message.contains("\"Part surface\" as smooth") && i.message.contains("500 000"), "{}", i.message);
            }
        }
        // density based: a hint, no fix
        let mut f = facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst);
        f.stream = Some(StreamFacts {
            physics: "Fluid".into(),
            fluid: "Air".into(),
            speed: 300.0,
            density: 1.2,
            mach: Some(0.9),
            reflecting_sides: vec![],
            free_stream: None,
            constant_viscosity: None,
            laminar_flux: None,
        });
        let v = mine(&f);
        assert_eq!(v.len(), 1);
        assert!(v[0].fix.is_none() && v[0].message.contains("density-based"));
        // two fluids in each other
        let mut f = facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst);
        f.eulerian = Some(
            serde_json::from_value(json!({
                "physics": "Fluid", "model": fluidcraft_case::eulerian::Eulerian::air_bubbles(), "what": "bubbles", "bubbles": true, "in_gas": false,
                "turbulent": true, "fractions": [], "no_slip_walls": true
            }))
            .unwrap(),
        );
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert!(v[0].fix.is_none() && v[0].message.contains("two-fluid"), "{v:?}");
    }

    #[test]
    fn low_y_plus_says_what_works_and_the_transition_model_what_does_not() {
        let s = setup(|s| {
            rough_part(s, WallRoughness::sand_grain(1e-4));
            s.physics.0[0].wall_treatment = WallTreatment::LowYPlus;
        });
        let v = mine(&facts(&s, WallTreatment::LowYPlus, Turbulence::KOmegaSst));
        // (the facts' wall treatment is the physics' own: RoughnessFacts reads the setup)
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(
            (v[0].rule.as_str(), v[0].severity),
            ("bp.physics.roughness_low_y_plus", Severity::Info)
        );
        assert!(v[0].message.contains("works") && v[0].fix.is_none());
        assert_eq!(v[0].node, NodePath::new(&["physics", "Fluid"]));
        // a transition model: a warning with a one-click way out
        let s = setup(|s| {
            rough_part(s, WallRoughness::sand_grain(1e-4));
            s.physics.0[0].turbulence = Turbulence::KOmegaSstGamma;
        });
        let v = mine(&facts(
            &s,
            WallTreatment::LowYPlus,
            Turbulence::KOmegaSstGamma,
        ));
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(v[0].severity, Severity::Warning);
        let fix = v[0].fix.as_ref().unwrap();
        assert_eq!(
            (fix.command.as_str(), fix.params["turbulence"].as_str()),
            ("physics.set", Some("k_omega_sst"))
        );
    }

    #[test]
    fn cells_below_the_sand_grain_are_a_tip_and_a_roughness_length_never() {
        let s = setup(|s| rough_part(s, WallRoughness::sand_grain(0.01)));
        let mut f = facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst);
        let walls = &mut f.roughness.as_mut().unwrap().walls;
        walls[0].first_cells = FirstCells::of(&[0.002, 0.004, 0.02, 0.03], 0.01);
        assert_eq!(walls[0].first_cells.unwrap().below_roughness, 0.5);
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(
            (v[0].rule.as_str(), v[0].severity),
            ("bp.mesh.roughness_first_cell", Severity::Info)
        );
        assert!(
            v[0].message.contains("50 %") && v[0].message.contains("k_s = 10 mm"),
            "{}",
            v[0].message
        );
        assert!(v[0].fix.is_none(), "a part is not the ground");
        // all above k_s: nothing
        f.roughness.as_mut().unwrap().walls[0].first_cells = FirstCells::of(&[0.02, 0.03], 0.01);
        assert!(mine(&f).is_empty());
        // a roughness length holds at any height
        let s = setup(|s| rough_part(s, WallRoughness::roughness_length(0.1)));
        let mut f = facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst);
        f.roughness.as_mut().unwrap().walls[0].first_cells = FirstCells::of(&[0.5, 1.0], 3.26);
        assert!(mine(&f).is_empty());
        assert!(FirstCells::of(&[f64::NAN, 0.0], 1.0).is_none());
    }

    /// The default setup with a wind at the inlet and the bottom of the domain as its own
    /// no-slip wall "Ground" of roughness `ground`.
    fn windy(z0: f64, ground: Option<WallRoughness>) -> Setup {
        setup(|s| {
            boundary(s, "Inlet").wind = Some(WindProfile {
                roughness_length: z0,
                ..WindProfile::default()
            });
            let sides = boundary(s, "Tunnel sides");
            sides.surfaces.retain(|x| x != "domain/z-");
            let mut g = sides.clone();
            g.name = "Ground".into();
            g.surfaces = vec!["domain/z-".into()];
            g.kind = BoundaryKind::Wall { slip: false };
            g.roughness = ground;
            s.regions.0[0].boundaries.0.push(g);
        })
    }

    /// The lattice solver has no rough walls, but under a steady wind it takes no friction off a
    /// rough or slip ground, so the wind arrives as it came in: only a smooth ground changes it.
    /// Gusts let the ground have its friction.
    #[test]
    fn under_a_wind_the_lattice_only_minds_a_smooth_ground() {
        let lbm = |s: &Setup| {
            let mut f = facts(s, WallTreatment::AllYPlus, Turbulence::KOmegaSst);
            f.solver = SolverKind::Lbm;
            mine(&f)
        };
        // another z₀ than the wind's makes no difference there
        let v = lbm(&windy(0.03, Some(WallRoughness::roughness_length(0.3))));
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(
            (v[0].rule.as_str(), v[0].severity),
            ("bp.physics.roughness_solver", Severity::Info)
        );
        assert!(v[0].message.contains("no friction"), "{v:?}");
        let fix = v[0].fix.clone().unwrap();
        assert_eq!((fix.command.as_str(), &fix.params["name"]), ("boundary.wind", &json!("Inlet")));
        assert_eq!((&fix.params["wind"]["gusts"], &fix.params["wind"]["roughness_length"]), (&json!({}), &json!(0.03)));
        let mut gusty = windy(0.03, Some(WallRoughness::roughness_length(0.03)));
        boundary(&mut gusty, "Inlet").wind = serde_json::from_value(fix.params["wind"].clone()).unwrap();
        assert!(lbm(&gusty).is_empty());
        // the finite volumes have the gusts in their turbulence model
        let v = mine(&facts(&gusty, WallTreatment::AllYPlus, Turbulence::KOmegaSst));
        assert_eq!(v.iter().map(|i| i.rule.as_str()).collect::<Vec<_>>(), ["bp.physics.gusts_solver"]);
        assert!(v[0].fix.as_ref().unwrap().params["wind"].get("gusts").is_none());
        let v = lbm(&windy(0.03, None));
        assert_eq!(v.len(), 1, "{v:?}");
        assert!(v[0].message.contains("lattice"), "{}", v[0].message);
        assert_eq!(v[0].fix.as_ref().unwrap().command, "boundary.roughness");
        // the default tunnel's ground is a mirror: nothing to say
        let v = lbm(&setup(|s| boundary(s, "Inlet").wind = Some(WindProfile::default())));
        assert!(v.is_empty(), "{v:?}");
    }

    /// Only what the solver does: the −Z face under the main inlet's wind is what loses its
    /// friction, not a ground elsewhere, nor under another inlet's wind.
    #[test]
    fn the_lattice_frees_only_the_bottom_under_the_main_inlets_wind() {
        let lbm = |s: &Setup| {
            let mut f = facts(s, WallTreatment::AllYPlus, Turbulence::KOmegaSst);
            f.solver = SolverKind::Lbm;
            mine(&f)
        };
        let rough = Some(WallRoughness::roughness_length(0.03));
        // a wind on a side inlet, none on the main one: the ground stays a wall
        let mut s = windy(0.03, rough);
        let wind = boundary(&mut s, "Inlet").wind.take();
        let mut side = boundary(&mut s, "Inlet").clone();
        side.name = "Side wind".into();
        side.surfaces = vec!["domain/y-".into()];
        side.wind = wind;
        s.regions.0[0].boundaries.0.push(side);
        let v = lbm(&s);
        assert!(v.iter().all(|i| !i.message.contains("no friction")), "{v:?}");
        assert!(v.iter().any(|i| i.message.contains("\"Ground\" as smooth")), "{v:?}");
        // a terrain part is a wall the lattice has no roughness for, whatever the −Z face does
        let mut s = windy(0.03, rough);
        let mut terrain = boundary(&mut s, "Ground").clone();
        terrain.name = "Terrain".into();
        terrain.surfaces = vec!["terrain/surface".into()];
        terrain.roughness = None;
        s.regions.0[0].boundaries.0.push(terrain);
        let v = lbm(&s);
        assert!(v.iter().any(|i| i.rule == "bp.boundary.ground_roughness" && i.message.contains("\"Terrain\"")), "{v:?}");
        boundary(&mut s, "Terrain").roughness = rough;
        let v = lbm(&s);
        assert!(v.iter().any(|i| i.message.contains("\"Terrain\" as smooth")), "{v:?}");
        // but where the lattice's walls take the friction of the law, it does
        let mut f = facts(&s, WallTreatment::AllYPlus, Turbulence::Laminar);
        f.solver = SolverKind::Lbm;
        f.lattice = Some(coarse(1e7, true));
        let v = mine(&f);
        assert!(v.iter().all(|i| !i.message.contains("as smooth")) && v.iter().any(|i| i.message.contains("no friction")), "{v:?}");
    }

    #[test]
    fn the_ground_has_the_roughness_of_the_wind() {
        // the same roughness length, or a sand grain of about 32.6 z₀: consistent
        assert!(mine(&facts(
            &windy(0.03, Some(WallRoughness::roughness_length(0.03))),
            WallTreatment::AllYPlus,
            Turbulence::KOmegaSst
        ))
        .is_empty());
        assert!(mine(&facts(
            &windy(0.03, Some(WallRoughness::sand_grain(30.0 * 0.03))),
            WallTreatment::AllYPlus,
            Turbulence::KOmegaSst
        ))
        .is_empty());
        // smooth ground: a warning, and the fix gives it the wind's z₀
        let v = mine(&facts(
            &windy(0.03, None),
            WallTreatment::AllYPlus,
            Turbulence::KOmegaSst,
        ));
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(
            (v[0].rule.as_str(), v[0].severity),
            ("bp.boundary.ground_roughness", Severity::Warning)
        );
        assert_eq!(v[0].node, NodePath::new(&["regions", "Tunnel", "Ground"]));
        let fix = v[0].fix.as_ref().unwrap();
        assert_eq!(fix.command, "boundary.roughness");
        assert_eq!(
            fix.params["roughness"],
            json!({"type": "roughness_length", "length": 0.03})
        );
        assert!(v[0].message.contains("z₀ = 0.03 m"), "{}", v[0].message);
        // Blocken et al.'s k_s = 9.793 z₀/C_s (C_s = 0.5) is another z₀ in FluidCraft's law
        let v = mine(&facts(
            &windy(0.03, Some(WallRoughness::sand_grain(9.793 * 0.03 / 0.5))),
            WallTreatment::AllYPlus,
            Turbulence::KOmegaSst,
        ));
        assert_eq!(v.len(), 1, "{v:?}");
        assert!(v[0].message.contains("9.793"), "{}", v[0].message);
        // a ground of another roughness length
        let v = mine(&facts(
            &windy(0.03, Some(WallRoughness::roughness_length(0.3))),
            WallTreatment::AllYPlus,
            Turbulence::KOmegaSst,
        ));
        assert_eq!(v.len(), 1);
        // the default tunnel: the ground is part of the slip sides; split it off, then make it
        // a no-slip wall
        let s = setup(|s| boundary(s, "Inlet").wind = Some(WindProfile::default()));
        let v = mine(&facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst));
        assert_eq!(v.len(), 1, "{v:?}");
        assert!(v[0].message.contains("no friction"), "{}", v[0].message);
        assert_eq!(v[0].fix.as_ref().unwrap().command, "boundary.split");
        let mut s = windy(0.0002, None);
        boundary(&mut s, "Ground").kind = BoundaryKind::Symmetry;
        let v = mine(&facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst));
        assert_eq!(
            v[0].fix.as_ref().unwrap().params["kind"],
            json!({"type": "wall", "slip": false})
        );
    }

    #[test]
    fn a_sand_grain_ground_below_the_cells_can_take_its_roughness_length() {
        let s = windy(0.1, Some(WallRoughness::sand_grain(3.26)));
        let mut f = facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst);
        f.roughness.as_mut().unwrap().walls[0].first_cells = FirstCells::of(&[0.5, 1.0, 2.0], 3.26);
        let v = mine(&f);
        let first = v
            .iter()
            .find(|i| i.rule == "bp.mesh.roughness_first_cell")
            .unwrap();
        let fix = first.fix.as_ref().unwrap();
        let z0 = fix.params["roughness"]["length"].as_f64().unwrap();
        assert!((z0 - 0.1).abs() < 1e-3, "{z0}");
    }

    /// A water setup with a slender hull of length `l` at `speed`.
    fn ship(l: f64, speed: f64, hull: Option<WallRoughness>) -> Facts {
        let s = setup(|s| {
            s.physics.0[0].phases = Phases::Single {
                material: "Water".into(),
            };
            boundary(s, "Part surface").roughness = hull;
        });
        let mut f = facts(&s, WallTreatment::AllYPlus, Turbulence::KOmegaSst);
        f.flow = Some(Flow {
            speed,
            nu: 1.19e-6,
            length: l,
            frontal: l / 8.0,
            frontal_area: l * l / 64.0,
        });
        f
    }

    #[test]
    fn a_ship_hull_and_the_ittc_roughness_allowance() {
        assert_eq!(
            RoughnessFacts::of(&setup(|s| s.physics.0[0].phases = Phases::Single {
                material: "Water".into()
            }))
            .unwrap()
            .hulls
            .len(),
            1
        );
        // KCS at model scale (7.3 m, 2.2 m/s): new paint is hydraulically smooth, nothing to say
        assert!(mine(&ship(7.2786, 2.196, None)).is_empty());
        // full scale (230 m, 24 knots): a smooth hull gets the ITTC allowance or new paint
        let v = mine(&ship(230.0, 12.35, None));
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(
            (v[0].rule.as_str(), v[0].severity),
            ("bp.physics.hull_roughness", Severity::Info)
        );
        assert!(v[0].message.contains("ΔC_F"), "{}", v[0].message);
        let fix = v[0].fix.as_ref().unwrap();
        assert_eq!(
            fix.params["roughness"],
            json!({"type": "sand_grain", "height": 3e-5})
        );
        // a rough full-size hull: do not add ΔC_F again
        let v = mine(&ship(230.0, 12.35, Some(WallRoughness::sand_grain(3e-5))));
        assert_eq!(v.len(), 1);
        assert!(
            v[0].message.contains("do not add") && v[0].fix.is_none(),
            "{}",
            v[0].message
        );
        // a rough model: hydraulically smooth at that scale
        let v = mine(&ship(7.2786, 2.196, Some(WallRoughness::sand_grain(3e-5))));
        assert_eq!(v.len(), 1);
        assert!(v[0].message.contains("changes nothing"), "{}", v[0].message);
        // a stubby body is no hull
        let mut f = ship(230.0, 12.35, None);
        f.flow.as_mut().unwrap().frontal = 100.0;
        assert!(mine(&f).is_empty());
    }
}
