//! The automated mesh of an external-flow case (a part in a box of fluid): one function from
//! the case's parts, domain and flow to an octree mesh and its quality.
//!
//! [`plan`] chooses every size and says why (each is a [`Resolved`] value the user can lock):
//!
//! * **Base size**: the far-field cell, a fifth of the body length unless given ([`MeshLevel::base_size`]).
//! * **Surface size**: the cell on the parts, a sixteenth of the base size (four halvings).
//! * **Wake refinement**: behind the parts along the flow, two body lengths long and a little
//!   wider than the part, at a quarter of the base size, so the wake is not smeared by the
//!   growing far-field cells. Its direction, length and spread angle can be set, or it can be
//!   switched off ([`WakePlan`]).
//! * **Growth**: 1.2 per layer, as cells of each size before the size doubles.
//! * **Prism layers**: count, first-layer thickness for the target y⁺ from a flat-plate
//!   skin-friction estimate, and the layer ratio, built on the snapped wall
//!   ([`fluidcraft_mesh::layers`]).
//!
//! [`generate`] meshes the plan (castellated, then the stepped wall snapped onto the part
//! surface, [`fluidcraft_mesh::snap`]) and summarises the quality the solver cares about. Studio's
//! "Generate mesh" and the run engine both mesh through these two functions.

use crate::sea_mesh::buffer_layers;
use fluidcraft_case::setup::{AutoMeshControls, AxisDirection, Domain, MeshLevel, MeshZone, Mesher, SurfaceLayers, ZoneRefine, ZoneShape};
use fluidcraft_case::zones::PhysicsZone;
use fluidcraft_case::{Input, Resolved, Source};
use fluidcraft_mesh::geom::{cross, norm, sub};
use fluidcraft_mesh::layers::crushed::{leave_out_lowest, LOWEST};
use fluidcraft_mesh::layers::{add_layers_within, LayerReport, LayerSpec};
use fluidcraft_mesh::progress::{Progress, Stage};
use fluidcraft_mesh::MeshError;
use fluidcraft_mesh::octree::{OctreeSpec, RefinementBox, RefinementCylinder, RefinementSphere, RefinementTurnedBox, Surface};
use fluidcraft_mesh::offset_layers::{extrude, inflate, Cap, Extruded, Stack};
use fluidcraft_mesh::snap::SnapReport;
use fluidcraft_mesh::{PolyMesh, V3};

/// The flow the mesh is made for: free-stream speed (m/s), kinematic viscosity (m²/s) and the
/// y⁺ the wall treatment wants at the first cell (1 resolves the wall, about 30 for wall functions).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Flow {
    pub speed: f64,
    pub nu: f64,
    pub y_plus: f64,
    /// The physics cannot use wall functions (the transition model, which resolves the laminar
    /// boundary layer, or the low-y⁺ wall treatment): when the layers cannot grow from y⁺ to
    /// the wall cell, more layers keep it (up to 20) instead of moving the first layer to y⁺ = 30.
    pub resolve_wall: bool,
    /// The flow is inviscid (the density-based solver so far): it has no boundary layer, so
    /// FluidCraft makes no prism layers, whose thin cells would only slow the run down.
    pub inviscid: bool,
}

/// Everything the automated mesher will do, with the reason for each number.
#[derive(Clone, Debug)]
pub struct MeshPlan {
    /// The parts' surfaces by patch name ("Part/surface"), in metres. The named faces of one
    /// part ("Part/Top", "Part/Sides") are meshed as one solid, each face its own patch.
    pub parts: Vec<(String, Vec<[V3; 3]>)>,
    /// The fluid box.
    pub min: V3,
    pub max: V3,
    /// Largest extent of the parts, m.
    pub body_length: f64,
    /// Set for parts that are thin for their length, which have finer cells.
    pub thin: Option<thin::Thin>,
    pub base_size: Resolved<f64>,
    pub surface_size: Resolved<f64>,
    /// Points per circle of the curvature refinement: `None` is off (the automatic value, but for thin parts).
    pub curvature: Resolved<Option<f64>>,
    /// Cells across a gap of the gap refinement: `None` is off (the automatic value).
    pub proximity: Resolved<Option<f64>>,
    /// The finest surface cell curvature and gap refinement make, m.
    pub min_surface_size: Resolved<f64>,
    /// Where the wake refinement goes ([`MeshPlan::wake_boxes`] are the boxes it is made of).
    pub wake: WakePlan,
    pub wake_size: Resolved<f64>,
    pub growth: Resolved<f64>,
    pub prism_layers: Resolved<usize>,
    /// The y⁺ the first layer is sized for (the flow's, or 30 for wall functions when the
    /// layers cannot grow from it to the wall cell).
    pub y_plus: Resolved<f64>,
    /// First prism layer thickness, m.
    pub first_layer: Resolved<f64>,
    pub prism_ratio: Resolved<f64>,
    /// The prism layers' thickness added up, m (0 without layers).
    pub total_thickness: Resolved<f64>,
    pub flow: Flow,
    /// The user's zones with cells of their own size (volumetric controls), in metres.
    pub zones: Vec<MeshZone>,
    /// The refinements the physics zones ask for ("Refine the mesh here" on each zone), each in
    /// the zone's own shape ([`MeshPlan::refine_physics_zones`]).
    pub physics_zones: Vec<LinkedZone>,
    /// The settings beyond the base size and layer count as you made them (a size may be a
    /// share of the base size), for saying how a value was set.
    pub controls: AutoMeshControls,
    /// What each part surface gets, in the order of `parts`: the surface controls applied.
    pub surfaces: Vec<SurfacePlan>,
    /// Set when the fluid is inside the parts ([`inside::plan`]): `parts` are then the surfaces
    /// that bound it, and `min` and `max` the box around it.
    pub inside: Option<inside::Within>,
}

/// A refinement a physics zone asks for ("Refine the mesh here" on the zone): the zone's shape
/// with cells of their own size, chosen by the zone's model or as you set it.
#[derive(Clone, Debug, PartialEq)]
pub struct LinkedZone {
    /// The refinement as a zone of the mesh: the physics zone's name and shape, and the cell size
    /// asked for (m, `size.value`).
    pub zone: MeshZone,
    /// The physics zone's model, as it is shown ("Propeller disk").
    pub model: &'static str,
    /// The cell size asked for, with whether FluidCraft chose it and why.
    pub size: Resolved<f64>,
}

/// The wake refinement of a plan: whether there is one, along which axis, how far past the
/// parts (part lengths) and how much it widens on each side (degrees).
#[derive(Clone, Debug)]
pub struct WakePlan {
    pub on: Resolved<bool>,
    pub direction: Resolved<AxisDirection>,
    pub length: Resolved<f64>,
    pub spread_angle: Resolved<f64>,
}

/// Most boxes a widening wake is made of.
const WAKE_STEPS: usize = 12;

/// The cell size and prism layers of one part surface.
#[derive(Clone, Debug, PartialEq)]
pub struct SurfacePlan {
    /// Cell size on it, m.
    pub size: f64,
    /// Whether it gets the prism layers.
    pub layers: bool,
    /// The surface controls that set its size or its layers.
    pub controls: Vec<String>,
}

/// The mesh checks a finite-volume solver cares about.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct QualitySummary {
    pub cells: usize,
    /// Degrees.
    pub max_non_orthogonality: f64,
    pub max_skewness: f64,
    /// m³.
    pub min_volume: f64,
    /// Cells with a face above 70° non-orthogonality or a non-positive volume.
    pub bad_cells: usize,
    /// Every number of the check (extents, volume change, aspect ratio, patches…), when it was
    /// made with the mesh; `None` for a summary read back from a mesh kept by an older version.
    pub detail: Option<fluidcraft_mesh::quality::Quality>,
}

impl QualitySummary {
    /// The summary of a whole check.
    pub fn of(q: fluidcraft_mesh::quality::Quality) -> QualitySummary {
        QualitySummary { cells: q.n_cells, max_non_orthogonality: q.max_non_orthogonality, max_skewness: q.max_skewness, min_volume: q.min_volume, bad_cells: q.n_bad_cells, detail: Some(q) }
    }
}

mod adaptive;
mod advancing;
pub mod clearance;
mod diagonal;
pub mod inside;
pub mod thin;
pub use adaptive::Adaptation;

#[derive(Clone, Debug)]
pub struct AutoMesh {
    pub mesh: PolyMesh,
    pub quality: QualitySummary,
    /// How well the wall reached the part surface.
    pub snap: SnapReport,
    /// The prism layers built on the parts.
    pub layers: LayerReport,
    /// Present only when the user selected adaptive trimmed meshing.
    pub adaptation: Option<Adaptation>,
    pub warnings: Vec<String>,
}

fn bounds(parts: &[(String, Vec<[V3; 3]>)]) -> Option<(V3, V3)> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in parts.iter().flat_map(|(_, t)| t.iter().flatten()) {
        for a in 0..3 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    (lo[0] <= hi[0]).then_some((lo, hi))
}

fn m(v: f64) -> String {
    if v >= 0.1 {
        format!("{v:.3} m")
    } else {
        format!("{:.2} mm", v * 1e3)
    }
}

/// Flat-plate turbulent skin friction at the body length's Reynolds number (Schlichting's
/// power law, 0.026 Re^(−1/7)).
fn skin_friction(flow: Flow, length: f64) -> f64 {
    let re = (flow.speed.abs() * length / flow.nu.max(1e-12)).max(1e3);
    0.026 * re.powf(-1.0 / 7.0)
}

/// Wall distance (m) of y⁺ = `y_plus` for the flow over a body of `length`.
pub fn wall_distance(flow: Flow, length: f64, y_plus: f64) -> f64 {
    let u_tau = flow.speed.abs() * (skin_friction(flow, length) / 2.0).sqrt();
    y_plus * flow.nu / u_tau.max(1e-12)
}

/// What the wall shear stress is estimated from, for the first prism layer's y⁺.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Shear {
    /// A flat plate as long as the body, m.
    Plate(f64),
    /// A pipe as wide as the passage, its hydraulic diameter, m.
    Pipe(f64),
}

impl Shear {
    fn wall_distance(self, flow: Flow, y_plus: f64) -> f64 {
        match self {
            Shear::Plate(length) => wall_distance(flow, length, y_plus),
            Shear::Pipe(diameter) => inside::wall_distance(flow, diameter, y_plus),
        }
    }

    fn input(self) -> Input {
        match self {
            Shear::Plate(length) => Input::new("body length", m(length)),
            Shear::Pipe(diameter) => Input::new("hydraulic diameter", m(diameter)),
        }
    }

    fn words(self) -> &'static str {
        match self {
            Shear::Plate(_) => "with u_τ from a flat plate's turbulent skin friction 0.026 Re^(−1/7) at the body length",
            Shear::Pipe(_) => "with u_τ = U √(f / 8) from the friction factor f of a smooth pipe of the hydraulic diameter (Petukhov's (0.79 ln Re − 1.64)⁻², or 64 / Re when the flow is laminar)",
        }
    }
}

/// Plan the mesh of `parts` (patch name, triangles in metres) in `domain` (the free lengths
/// around the parts, [`Domain::metres`]). `base_size` 0 and `prism_layers` 0 let FluidCraft
/// choose them.
pub fn plan(
    parts: &[(String, Vec<[V3; 3]>)],
    domain: &Domain,
    base_size: f64,
    prism_layers: usize,
    flow: Flow,
) -> Result<MeshPlan, String> {
    plan_with(parts, domain, base_size, prism_layers, &AutoMeshControls::default(), flow)
}

/// [`plan`] with the other sizes and the prism layers' shape as `controls` asks: what it
/// leaves automatic FluidCraft chooses, around what it sets.
pub fn plan_with(
    parts: &[(String, Vec<[V3; 3]>)],
    domain: &Domain,
    base_size: f64,
    prism_layers: usize,
    controls: &AutoMeshControls,
    flow: Flow,
) -> Result<MeshPlan, String> {
    if let Some(e) = controls.problem() {
        return Err(e);
    }
    if prism_layers > MOST_LAYERS {
        return Err(format!("the automated mesh makes at most {MOST_LAYERS} prism layers, not {prism_layers}: 5 to 30 are usual"));
    }
    let (lo, hi) = bounds(parts).ok_or("the automated mesh is made around the part: import the part first")?;
    let ext = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let l = ext[0].max(ext[1]).max(ext[2]);
    if l.is_nan() || l <= 0.0 {
        return Err("the part has no size".into());
    }
    let e = domain.metres(ext);
    let min = [lo[0] - e[0][0], lo[1] - e[1][0], lo[2] - e[2][0]];
    let max = [hi[0] + e[0][1], hi[1] + e[1][1], hi[2] + e[2][1]];
    Ok(plan_in(parts.to_vec(), &Room { min, max, length: l, within: None }, base_size, prism_layers, controls, flow))
}

/// What the fluid of a plan is in.
struct Room<'a> {
    min: V3,
    max: V3,
    /// The length the automatic sizes are shares of: the body's, or the hydraulic diameter of the
    /// fluid inside the parts.
    length: f64,
    /// The fluid inside the parts.
    within: Option<&'a inside::Within>,
}

/// The plan of the mesh in `room`: every size as `controls` sets it or chosen around what they set.
fn plan_in(parts: Vec<(String, Vec<[V3; 3]>)>, room: &Room, base_size: f64, prism_layers: usize, controls: &AutoMeshControls, flow: Flow) -> MeshPlan {
    let (min, max, l, within) = (room.min, room.max, room.length, room.within);
    let base = if base_size > 0.0 {
        Resolved::user(base_size)
    } else if within.is_some() {
        Resolved::auto(
            l / inside::ACROSS * controls.level.cell_factor(),
            "automesh.base_inside",
            match controls.level {
                MeshLevel::Draft => "an eighth of the hydraulic diameter of the fluid (four times its volume over the area of its walls), for the Draft fidelity (twice the Standard size): 8 cells across a round pipe, 4 between two plates",
                MeshLevel::Standard => "a sixteenth of the hydraulic diameter of the fluid (four times its volume over the area of its walls): 16 cells across a round pipe, 8 between two plates",
                MeshLevel::Final => "a thirty-second of the hydraulic diameter of the fluid (four times its volume over the area of its walls), for the Final fidelity (half the Standard size): 32 cells across a round pipe, 16 between two plates",
            },
            vec![Input::new("hydraulic diameter", m(l))],
        )
    } else {
        // the fidelity makes every automatic size larger or smaller, through the base size
        Resolved::auto(
            controls.level.base_size(l),
            "automesh.base",
            match controls.level {
                MeshLevel::Draft => "two fifths of the body length, for the Draft fidelity (twice the Standard size)",
                MeshLevel::Standard => "a fifth of the body length",
                MeshLevel::Final => "a tenth of the body length, for the Final fidelity (half the Standard size)",
            },
            vec![Input::new("body length", m(l))],
        )
    };
    let b = base.value;
    let groups: Vec<&[[V3; 3]]> = parts.iter().map(|(_, t)| t.as_slice()).collect();
    let thin = if within.is_none() { thin::Thin::of(&groups, l) } else { None };
    let mean_thickness = |t: &thin::Thin| Input::new("mean thickness", m(t.thickness));
    let surface_size = match (controls.surface_size, &thin) {
        (Some(s), _) => Resolved::user(s.metres(b)),
        (None, _) if within.is_some() => Resolved::auto(
            b,
            "automesh.surface_inside",
            "the base size: the cells are alike from wall to wall, and finer in the passages that need it (gap refinement)",
            vec![Input::new("base size", m(b))],
        ),
        (None, Some(t)) if t.halved_more > 0 => Resolved::auto(
            t.surface_size(b),
            "automesh.surface_thin",
            format!(
                "the base size halved {} times, where a part that is not as thin for its length has it halved four times",
                ["five", "six", "seven", "eight"].get(t.halved_more as usize - 1).map_or_else(|| (4 + t.halved_more).to_string(), |w| w.to_string())
            ),
            vec![Input::new("base size", m(b)), mean_thickness(t)],
        ),
        (None, _) => Resolved::auto(b / 16.0, "automesh.surface", "the base size halved four times", vec![Input::new("base size", m(b))]),
    };
    let curvature = match (controls.curvature, &thin) {
        (Some(v), _) => Resolved::user((v > 0.0).then_some(v)),
        (None, Some(t)) => Resolved::auto(
            Some(thin::POINTS),
            "automesh.curvature_thin",
            "12 points per circle: the parts are thin for their length, and the flow that turns round a curved edge of them needs finer cells there",
            vec![mean_thickness(t)],
        ),
        (None, None) => Resolved::auto(None, "automesh.curvature", "off: small radii get the surface cell size, as anywhere else", vec![]),
    };
    let proximity = match controls.proximity {
        Some(v) => Resolved::user((v > 0.0).then_some(v)),
        None if within.is_some() => Resolved::auto(
            Some(inside::PER_GAP),
            "automesh.proximity_inside",
            "8 cells across: a passage of the fluid narrower than 8 base cells gets finer ones",
            vec![Input::new("base size", m(b))],
        ),
        None => Resolved::auto(None, "automesh.proximity", "off: narrow gaps get the surface cell size, as anywhere else", vec![]),
    };
    let min_surface_size = match controls.min_surface_size {
        Some(s) => Resolved::user(s.metres(b)),
        None if thin.is_some() && curvature.is_auto() && proximity.value.is_none() => Resolved::auto(
            surface_size.value * thin::FLOOR,
            "automesh.min_surface_thin",
            "a quarter of the surface cell size: the finest cells the curves of thin parts get by themselves",
            vec![Input::new("surface cell size", m(surface_size.value))],
        ),
        None => Resolved::auto(
            surface_size.value / 8.0,
            "automesh.min_surface",
            "an eighth of the surface cell size: the finest cells curvature and gap refinement make",
            vec![Input::new("surface cell size", m(surface_size.value))],
        ),
    };
    let wake_size = match controls.wake_size {
        Some(s) => Resolved::user(s.metres(b)),
        None => Resolved::auto(
            b / 4.0,
            "automesh.wake",
            "the base size halved twice",
            vec![Input::new("base size", m(b))],
        ),
    };
    // the wake: from the middle of the parts two body lengths past them along the flow (+X
    // until the case says otherwise, MeshPlan::flow_along), as you set it or switched it off
    let w = controls.wake;
    let wake = WakePlan {
        on: if w.off {
            Resolved::user(false)
        } else if within.is_some() {
            Resolved::auto(false, "automesh.wake_inside", "the fluid is inside the parts, which leave no wake behind them", vec![])
        } else {
            Resolved::auto(true, "automesh.wake_on", "the wake behind the parts gets finer cells", vec![])
        },
        direction: match w.direction {
            Some(d) => Resolved::user(d),
            None => Resolved::auto(AxisDirection::PlusX, "automesh.wake_direction", "the flow direction: the wind tunnel's, +X", vec![]),
        },
        length: match w.length {
            Some(v) => Resolved::user(v),
            None => Resolved::auto(2.0, "automesh.wake_length", "two part lengths past the parts", vec![Input::new("part length", m(l))]),
        },
        spread_angle: match w.spread_angle {
            Some(v) => Resolved::user(v),
            None => Resolved::auto(0.0, "automesh.wake_spread", "0°: as wide as the parts all the way, a box", vec![]),
        },
    };
    let growth = match controls.growth {
        Some(g) => Resolved::user(g),
        None => Resolved::auto(
            1.2,
            "automesh.growth",
            "1.2 per layer, a smooth change of cell size",
            vec![],
        ),
    };
    let ask = LayerAsk {
        count: prism_layers,
        off: controls.no_prism_layers,
        y_plus: controls.y_plus,
        first: controls.first_layer,
        ratio: controls.prism_ratio,
        total: controls.total_thickness.map(|t| t.metres(b)),
    };
    let shear = within.map_or(Shear::Plate(l), |w| Shear::Pipe(w.throat));
    let Layers { count: prism_layers, y_plus, first: first_layer, ratio: prism_ratio, total: total_thickness } =
        layers(&ask, surface_size.value, flow, shear);
    // each surface: the size and layers of the last control that covers it and sets them
    let surfaces = parts
        .iter()
        .enumerate()
        .map(|(i, (name, _))| {
            let covering: Vec<_> = controls.surfaces.iter().filter(|c| c.covers(name)).collect();
            let sized = covering.iter().rev().find(|c| c.size.is_some());
            let layered = covering.iter().rev().find(|c| !c.prism_layers.is_same());
            let mut by: Vec<String> = sized.iter().chain(layered.iter()).map(|c| c.name.clone()).collect();
            by.dedup();
            // of the fluid inside the parts only the walls get layers, and an opening narrower than
            // the passages has cells across it
            let (most, wall) = within.map_or((surface_size.value, true), |w| (w.largest(i, surface_size.value, min_surface_size.value), w.sticks(i)));
            SurfacePlan {
                size: sized.and_then(|c| c.size).map_or(most, |s| s.metres(b)),
                layers: wall && layered.is_none_or(|c| c.prism_layers == SurfaceLayers::Same),
                controls: by,
            }
        })
        .collect();
    MeshPlan {
        parts,
        min,
        max,
        body_length: l,
        thin,
        base_size: base,
        surface_size,
        curvature,
        proximity,
        min_surface_size,
        wake,
        wake_size,
        growth,
        prism_layers,
        y_plus,
        first_layer,
        prism_ratio,
        total_thickness,
        flow,
        zones: vec![],
        physics_zones: vec![],
        controls: controls.clone(),
        surfaces,
        inside: within.cloned(),
    }
}

/// Most prism layers there can be: far more than a boundary layer takes.
const MOST_LAYERS: usize = 200;
/// Most prism layers chosen automatically, and the layer ratios allowed.
const MAX_LAYERS: usize = 12;
/// Most prism layers chosen automatically when the wall must stay resolved ([`Flow::resolve_wall`]).
const MAX_RESOLVED_LAYERS: usize = 20;
const MIN_RATIO: f64 = 1.05;
const MAX_RATIO: f64 = 1.5;
/// The stack fills this share of the wall cell: the layers take the steep part of the profile
/// and the shrunk cell above keeps the rest, so the last layer hands over at a modest jump.
const STACK_SHARE: f64 = 0.45;
/// How often the stacks are grown to find those that fit, over all the layer counts tried. Most meshes take one to ten.
const LAYER_TRIES: usize = 120;

/// Thickness of `n` layers from `first` at `ratio`.
fn stack(first: f64, ratio: f64, n: usize) -> f64 {
    (0..n).map(|k| first * ratio.powi(k as i32)).sum()
}

/// The ratio (MIN_RATIO to MAX_RATIO) at which `n` layers from `first` fill `total`.
fn ratio_to_fill(first: f64, n: usize, total: f64) -> f64 {
    let (mut lo, mut hi) = (MIN_RATIO, MAX_RATIO);
    if stack(first, lo, n) >= total {
        return lo;
    }
    if stack(first, hi, n) <= total {
        return hi;
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if stack(first, mid, n) < total {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// What was asked of the prism layers: `count` 0 and `None` let FluidCraft choose.
struct LayerAsk {
    count: usize,
    /// No layers at all.
    off: bool,
    y_plus: Option<f64>,
    /// First layer thickness, m; used instead of `y_plus` when both are given.
    first: Option<f64>,
    ratio: Option<f64>,
    /// Total thickness, m.
    total: Option<f64>,
}

/// The planned prism layers.
struct Layers {
    count: Resolved<usize>,
    y_plus: Resolved<f64>,
    first: Resolved<f64>,
    ratio: Resolved<f64>,
    total: Resolved<f64>,
}

/// The prism layers on wall cells of `wall_cell`: count, y⁺, first layer, ratio and total
/// thickness, each as asked or chosen.
///
/// By default the stack fills 0.45 of the wall cell from the y⁺ the wall treatment wants: the
/// fewest layers (at most 12) that fill it at a ratio of at most 1.25, then the ratio that fills
/// it exactly; when 12 layers at ratio 1.5 cannot fill it from that y⁺, the first layer moves to
/// y⁺ = 30 for wall functions, or, when the physics needs a resolved wall (or you set the y⁺ or
/// the first layer), up to 20 layers keep it. A given count gets the ratio that fills the stack
/// (1.05 to 1.5); where it cannot from that y⁺, the first layer moves out likewise, to where the count
/// fills the stack at ratio 1.5, for a y⁺ of 30 to 300 ([`y_plus_for_a_count`]). A given ratio gets the
/// fewest layers that fill it. A first layer
/// that would make the stack thicker than its share is thinned to fit, or, when you set the
/// total thickness, sized to make it.
fn layers(ask: &LayerAsk, wall_cell: f64, flow: Flow, shear: Shear) -> Layers {
    let share = STACK_SHARE * wall_cell;
    let total = ask.total.unwrap_or(share);
    let fill_what = if ask.total.is_some() { "the total thickness you set" } else { "0.45 of the wall cell" };
    // what the layers fill, as an input of the rules
    let room = || match ask.total {
        Some(t) => Input::new("total thickness", m(t)),
        None => Input::new("wall cell", m(wall_cell)),
    };
    let ratio_rule = |n: usize, y: f64| {
        Resolved::auto(
            ratio_to_fill(y, n, total),
            "automesh.prism_ratio",
            format!("the ratio at which the layers fill {fill_what} from the first layer (1.05 to 1.5)"),
            vec![Input::new("layers", n), Input::new("first layer", m(y)), room()],
        )
    };
    let flow_inputs = || {
        vec![
            Input::new("speed", format!("{} m/s", flow.speed)),
            Input::new("ν", format!("{:.3e} m²/s", flow.nu)),
            shear.input(),
        ]
    };
    // the y⁺ the first layer is sized for: yours, the one of the first layer you set, or the
    // wall treatment's
    let fixed = ask.first.is_some() || ask.y_plus.is_some();
    let mut y_plus = match (ask.first, ask.y_plus) {
        (Some(f), _) => {
            let mut inputs = vec![Input::new("first layer", m(f))];
            inputs.extend(flow_inputs());
            Resolved::auto(
                f / shear.wall_distance(flow, 1.0),
                "automesh.y_plus_of_first_layer",
                format!("the y⁺ of the first layer you set, y⁺ = y u_τ / ν, {}", shear.words()),
                inputs,
            )
        }
        (None, Some(y)) => Resolved::user(y),
        (None, None) => Resolved::auto(
            flow.y_plus,
            "automesh.y_plus",
            "the wall treatment's target at the first cell",
            vec![],
        ),
    };
    let mut y = ask.first.unwrap_or_else(|| shear.wall_distance(flow, y_plus.value));
    let (count, ratio) = if ask.count > 0 {
        if !fixed && ask.total.is_none() && !flow.resolve_wall {
            if let Some(moved) = y_plus_for_a_count(ask.count, ask.ratio.unwrap_or(MAX_RATIO), wall_cell, flow, shear) {
                y = shear.wall_distance(flow, moved.value);
                y_plus = moved;
            }
        }
        (Resolved::user(ask.count), ask.ratio.map_or_else(|| ratio_rule(ask.count, y), Resolved::user))
    } else if ask.off || flow.inviscid {
        let none = if ask.off {
            Resolved::user(0)
        } else {
            Resolved::auto(
                0,
                "automesh.prism_layers_inviscid",
                "an inviscid flow has no boundary layer to resolve: no prism layers, whose thin cells would only slow the run down",
                vec![],
            )
        };
        (none, ask.ratio.map_or_else(|| ratio_rule(1, y), Resolved::user))
    } else if let Some(r) = ask.ratio {
        // your stretching: the fewest layers that fill the stack at it (the first layer then
        // follows to fill it exactly), or, from your first layer to your total, the count
        // that comes nearest
        let most = if fixed || flow.resolve_wall { MAX_RESOLVED_LAYERS } else { MAX_LAYERS };
        let off = |n: usize| (stack(y, r, n) - total).abs();
        let (n, why) = if ask.first.is_some() && ask.total.is_some() {
            let n = (1..=most).min_by(|a, b| off(*a).total_cmp(&off(*b))).unwrap_or(1);
            (n, format!("the count (at most {most}) whose layers come nearest the total thickness you set, from the first layer and at the stretching you set"))
        } else {
            let n = (1..=most).find(|&n| stack(y, r, n) >= total).unwrap_or(most);
            (n, format!("the fewest layers (at most {most}) that fill {fill_what} at the stretching you set"))
        };
        let count = Resolved::auto(n, "automesh.prism_layers_stretching", why, vec![Input::new("first layer", m(y)), Input::new("stretching", r)]);
        (count, Resolved::user(r))
    } else {
        let short = stack(y, MAX_RATIO, MAX_LAYERS) < total && y_plus.value < 30.0;
        if short && (flow.resolve_wall || fixed) {
            // the wall must stay resolved, or you placed the first layer: the fewest layers (up
            // to 20) that fill the stack at a ratio of at most 1.5, finer than the target where
            // even 20 cannot
            let n = (MAX_LAYERS + 1..=MAX_RESOLVED_LAYERS)
                .find(|&n| stack(y, MAX_RATIO, n) >= total)
                .unwrap_or(MAX_RESOLVED_LAYERS);
            let why = if flow.resolve_wall {
                format!("the physics needs the first cell at its y⁺ (no wall functions) and 12 layers at ratio 1.5 cannot grow from there to fill {fill_what}: the fewest layers (at most 20) that do")
            } else {
                format!("12 layers at ratio 1.5 cannot grow from the first layer you set to fill {fill_what}: the fewest layers (at most 20) that do")
            };
            let count = Resolved::auto(
                n,
                "automesh.prism_layers_resolved",
                why,
                vec![Input::new("first layer", m(y)), room()],
            );
            (count, ratio_rule(n, y))
        } else {
            if short {
                y = shear.wall_distance(flow, 30.0);
                y_plus = Resolved::auto(
                    30.0,
                    "automesh.y_plus_wall_functions",
                    format!("y⁺ = 30 for wall functions: 12 layers at ratio 1.5 cannot grow from the wall treatment's y⁺ to fill {fill_what}"),
                    vec![Input::new("wanted y⁺", flow.y_plus), Input::new("wall cell", m(wall_cell))],
                );
            }
            let n = (2..=MAX_LAYERS)
                .find(|&n| stack(y, 1.25, n) >= total)
                .unwrap_or(MAX_LAYERS);
            let count = Resolved::auto(
                n,
                "automesh.prism_layers",
                format!("the fewest layers (at most 12) that fill {fill_what} at a ratio of at most 1.25"),
                vec![Input::new("first layer", m(y)), room()],
            );
            (count, ratio_rule(n, y))
        }
    };
    let mut first = match ask.first {
        Some(f) => Resolved::user(f),
        None => {
            let mut inputs = vec![Input::new("y⁺", y_plus.value)];
            inputs.extend(flow_inputs());
            Resolved::auto(
                shear.wall_distance(flow, y_plus.value),
                "automesh.first_layer",
                format!("y = y⁺ ν / u_τ, {}", shear.words()),
                inputs,
            )
        }
    };
    let n = count.value.max(1);
    if ask.first.is_none() {
        let made = stack(first.value, ratio.value, n);
        match ask.total {
            // the total you set: the first layer follows to make it
            Some(t) if (made - t).abs() > 1e-3 * t => {
                first = Resolved::auto(
                    t / stack(1.0, ratio.value, n),
                    "automesh.first_layer_total",
                    "the total thickness you set over the layers at their ratio",
                    vec![Input::new("total thickness", m(t)), Input::new("layers", n), Input::new("ratio", ratio.value)],
                );
            }
            // a slow or small flow puts y⁺ = 1 beyond what the layers may take of the wall
            // cell: the layers then share that thickness (finer than the target, which a
            // resolved wall allows)
            None if made > 1.001 * share => {
                let whose = if ask.y_plus.is_some() { "the y⁺ you set" } else { "the wall treatment's y⁺" };
                first = Resolved::auto(
                    share / stack(1.0, ratio.value, n),
                    "automesh.first_layer_fit",
                    format!("the layers' share of the wall cell (0.45) over the layers: {whose} lies farther from the wall than that"),
                    vec![Input::new("wanted first layer", m(first.value)), Input::new("wall cell", m(wall_cell))],
                );
            }
            _ => {}
        }
    }
    let total = match ask.total {
        Some(t) => Resolved::user(t),
        None if count.value == 0 => Resolved::auto(0.0, "automesh.no_prism_layers", "no prism layers", vec![]),
        None => Resolved::auto(
            stack(first.value, ratio.value, count.value),
            "automesh.total_thickness",
            "the layers added up, each the ratio times as thick as the one below it, filling up to 0.45 of the wall cell",
            vec![
                Input::new("layers", count.value),
                Input::new("first layer", m(first.value)),
                Input::new("ratio", ratio.value),
                Input::new("wall cell", m(wall_cell)),
            ],
        ),
    };
    Layers { count, y_plus, first, ratio, total }
}

/// The y⁺ of the first of `count` layers on wall cells of `wall_cell`, where they cannot fill their share of the cell (0.45) from the
/// wall treatment's y⁺ at the steepest `ratio`. Such a stack is far lower than the cell over it (five layers from y⁺ = 1 on a car:
/// 0.2 mm under 73 mm), and the wall gets a third of its friction in a turbulent flow
/// ([`crushed`](fluidcraft_mesh::layers::crushed)). So the first layer goes out to where the count fills the share, for wall
/// functions: to y⁺ = 30 at least and 300 at most.
fn y_plus_for_a_count(count: usize, ratio: f64, wall_cell: f64, flow: Flow, shear: Shear) -> Option<Resolved<f64>> {
    let one = shear.wall_distance(flow, 1.0);
    let share = STACK_SHARE * wall_cell;
    if one.is_nan() || one <= 0.0 || stack(flow.y_plus * one, ratio, count) >= share {
        return None;
    }
    let fills = share / stack(one, ratio, count);
    let y_plus = fills.clamp(flow.y_plus.max(30.0), flow.y_plus.max(300.0));
    let why = if fills > y_plus {
        format!("the most for wall functions: {count} layers cannot grow from there either to fill 0.45 of the wall cell, so the cell above them stays much thicker than they are")
    } else {
        "wall functions: the count you set cannot grow from the wall treatment's y⁺ to fill 0.45 of the wall cell, and from here it does".to_string()
    };
    let inputs = vec![Input::new("wanted y⁺", flow.y_plus), Input::new("layers", count), Input::new("wall cell", m(wall_cell)), Input::new("steepest ratio", ratio)];
    Some(Resolved::auto(y_plus, "automesh.y_plus_for_the_count", why, inputs))
}

impl MeshPlan {
    fn shear(&self) -> Shear {
        self.inside.as_ref().map_or(Shear::Plate(self.body_length), |w| Shear::Pipe(w.throat))
    }

    /// The distance from the wall (m) at which the plan's flow has the given y⁺, as estimated for
    /// its first layer.
    pub fn wall_distance(&self, y_plus: f64) -> f64 {
        self.shear().wall_distance(self.flow, y_plus)
    }

    /// The surfaces the mesh is made of, by number in `parts` and name: every one around the parts,
    /// and of those around the fluid inside them the ones that bound it, each name once.
    pub fn named(&self) -> Vec<(usize, &str)> {
        let mut out: Vec<(usize, &str)> = vec![];
        for (i, (name, _)) in self.parts.iter().enumerate() {
            let inside = self.inside.as_ref();
            if inside.is_none_or(|w| w.bounds_the_fluid(i) && out.iter().all(|(_, n)| n != name)) {
                out.push((i, name));
            }
        }
        out
    }

    /// The surface cell size of the parts, m, on average where some of their surfaces have one of their own.
    pub fn size_on_the_parts(&self) -> f64 {
        let area = |tris: &[[V3; 3]]| tris.iter().map(|t| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum::<f64>();
        let sizes: Vec<(f64, f64)> = self.parts.iter().zip(&self.surfaces).map(|((_, t), s)| (area(t), s.size)).collect();
        let all: f64 = sizes.iter().map(|(a, _)| a).sum();
        if all > 0.0 {
            sizes.iter().map(|(a, h)| a * h).sum::<f64>() / all
        } else {
            self.surface_size.value
        }
    }

    /// The box around the parts, m.
    pub fn part_bounds(&self) -> (V3, V3) {
        bounds(&self.parts).unwrap_or((self.min, self.max))
    }

    /// This plan at the fidelity `level`, as picking it sizes the mesh: the base size is automatic
    /// again, and every size that is not yours follows from it. The parts are handed over, not
    /// copied, so one plan can be asked for one level after another.
    pub fn at(self, level: MeshLevel) -> MeshPlan {
        let controls = AutoMeshControls { level, ..self.controls };
        let layers = if self.prism_layers.is_auto() { 0 } else { self.prism_layers.value };
        let room = Room { min: self.min, max: self.max, length: self.body_length, within: self.inside.as_ref() };
        let mut p = plan_in(self.parts, &room, 0.0, layers, &controls, self.flow);
        p.wake = self.wake;
        p.zones = self.zones;
        // an automatic size of a physics zone is a share of the base size
        let (b, was) = (p.base_size.value, self.base_size.value);
        p.physics_zones = self.physics_zones;
        for z in &mut p.physics_zones {
            if let Source::Auto { formula, .. } = &z.size.source {
                z.size = Resolved::auto(z.size.value * b / was, "automesh.physics_zone", formula.clone(), vec![Input::new("base size", m(b)), Input::new("model", z.model)]);
                z.zone.size = z.size.value;
            }
        }
        p
    }

    /// The flow comes along `direction`: a wake refinement whose direction is automatic goes
    /// along the axis nearest to it.
    pub fn flow_along(&mut self, direction: V3) {
        if let (true, Some(d)) = (self.wake.direction.is_auto(), AxisDirection::nearest(direction)) {
            let v = direction.map(|c| format!("{c:.3}")).join(", ");
            self.wake.direction = Resolved::auto(d, "automesh.wake_direction", "the flow direction, along the axis nearest to it", vec![Input::new("flow direction", format!("({v})"))]);
        }
    }

    /// The boxes the wake refinement is made of, inside the fluid box (none when it is off).
    /// Along its direction it reaches from the middle of the parts to its length past their far
    /// side; across, it is the parts' cross-section grown by a tenth of the body length all round
    /// and, with a spread angle, by the angle's tangent times the distance past the parts: a stack
    /// of boxes, each as wide as the wake at its far end, so the widening is covered.
    pub fn wake_boxes(&self) -> Vec<(V3, V3)> {
        if !self.wake.on.value {
            return vec![];
        }
        let (lo, hi) = self.part_bounds();
        let l = self.body_length;
        let (a, sign) = (self.wake.direction.value.axis(), self.wake.direction.value.sign());
        let pad = 0.1 * l;
        let reach = self.wake.length.value * l;
        let mid = lo[a] + 0.5 * (hi[a] - lo[a]);
        let back = if sign > 0.0 { hi[a] } else { lo[a] };
        let tan = self.wake.spread_angle.value.to_radians().tan();
        // a step of about two wake cells in width per box
        let steps = if tan > 0.0 { ((reach * tan) / (2.0 * self.wake_size.value.max(1e-12))).ceil().clamp(2.0, WAKE_STEPS as f64) as usize } else { 1 };
        let mut out = vec![];
        for k in 0..steps {
            let (t0, t1) = (reach * k as f64 / steps as f64, reach * (k + 1) as f64 / steps as f64);
            let from = if k == 0 { mid } else { back + sign * t0 };
            let to = back + sign * t1;
            let grow = pad + t1 * tan;
            let (mut bmin, mut bmax) = ([0.0; 3], [0.0; 3]);
            for b in 0..3 {
                (bmin[b], bmax[b]) = if b == a { (from.min(to), from.max(to)) } else { (lo[b] - grow, hi[b] + grow) };
                (bmin[b], bmax[b]) = (bmin[b].max(self.min[b]), bmax[b].min(self.max[b]));
            }
            if (0..3).all(|b| bmax[b] > bmin[b]) {
                out.push((bmin, bmax));
            }
        }
        out
    }

    /// Refine where the physics zones `zones` (those of the region meshed) ask for it ("Refine the
    /// mesh here"): a zone with a size gets it, one left automatic the share of the base size its
    /// model asks for ([`ZoneRefine::auto_rule`]); one switched off, or whose shape encloses
    /// nothing, gets none.
    pub fn refine_physics_zones(&mut self, zones: &[PhysicsZone]) {
        let b = self.base_size.value;
        self.physics_zones = zones
            .iter()
            .filter(|z| z.shape.problem().is_none() && z.refine.refines(&z.model))
            .filter_map(|z| {
                let size = match z.refine {
                    ZoneRefine::Size(h) => Resolved::user(h),
                    _ => {
                        let (share, why) = ZoneRefine::auto_rule(&z.model);
                        Resolved::auto(share? * b, "automesh.physics_zone", why, vec![Input::new("base size", m(b)), Input::new("model", z.model.label())])
                    }
                };
                Some(LinkedZone { zone: MeshZone { name: z.name.clone(), shape: z.shape.clone(), size: size.value }, model: z.model.label(), size })
            })
            .collect();
    }

    /// Every refinement zone of the plan: yours, then those the physics zones ask for.
    pub fn all_zones(&self) -> impl Iterator<Item = &MeshZone> {
        self.zones.iter().chain(self.physics_zones.iter().map(|l| &l.zone))
    }

    /// The box around the wake refinement, when there is one.
    pub fn wake_box(&self) -> Option<(V3, V3)> {
        self.wake_boxes().into_iter().reduce(|(a, b), (c, d)| ([0, 1, 2].map(|i| a[i].min(c[i])), [0, 1, 2].map(|i| b[i].max(d[i]))))
    }

    /// The triangles of each part that curvature and gap refinement give finer cells than the
    /// part's surface cell size, grouped by the size they get: `(size m, triangle indices)`, per
    /// part in the order of `parts`. Empty when both are off.
    pub fn local_refinement(&self) -> Vec<Vec<(f64, Vec<usize>)>> {
        let (points, cells) = (self.curvature.value, self.proximity.value);
        if points.is_none() && cells.is_none() {
            return vec![vec![]; self.parts.len()];
        }
        let floor = self.min_surface_size.value;
        // each part against its own surface cell size (a surface control may have changed it)
        let coarse = |i: usize| self.surfaces.get(i).map_or(self.surface_size.value, |p| p.size);
        let top = (0..self.parts.len()).map(coarse).fold(0.0, f64::max);
        let faces = self.inside.as_ref().map_or(std::borrow::Cow::Borrowed(&self.parts[..]), |w| w.in_the_fluid(&self.parts));
        let ask = crate::surface_size::LocalAsk { points, cells, coarse: top, floor, wound: self.inside.is_some() };
        let sizes = crate::surface_size::local_sizes(&faces, &ask);
        sizes.iter().enumerate().map(|(i, s)| crate::surface_size::bins(s, coarse(i), floor)).collect()
    }

    /// The octree's grid of root cells: the base size, or a little smaller where the domain is no
    /// whole number of base sizes long. Root cells a little larger would be halved once more than
    /// the base size itself wherever finer cells are asked for, and so double their number.
    pub fn grid(&self) -> OctreeSpec {
        let base = self.base_size.value;
        let mut s = OctreeSpec::new(self.min, self.max, base);
        s.root = Some([0, 1, 2].map(|a| ((self.max[a] - self.min[a]) / base - 1e-6).ceil().max(1.0) as usize));
        s
    }

    /// The octree mesh spec of this plan.
    pub fn spec(&self) -> OctreeSpec {
        let mut s = self.grid();
        s.buffer_layers = buffer_layers(self.growth.value);
        for (i, (name, tris)) in self.parts.iter().enumerate() {
            s.surfaces.push(Surface {
                name: self.inside.as_ref().map_or_else(|| name.clone(), |w| w.patch_name(&self.parts, i)),
                triangles: tris.clone(),
                size: Some(self.surfaces.get(i).map_or(self.surface_size.value, |p| p.size)),
                remove_inside: true,
            });
        }
        // curvature and gap refinement: the triangles that ask for finer cells than their surface
        // gets are refined as surfaces of their own (they take no part in cutting the body out)
        for (i, bins) in self.local_refinement().into_iter().enumerate() {
            for (size, tris) in bins {
                let (name, all) = &self.parts[i];
                s.surfaces.push(Surface {
                    name: format!("{name} (local refinement {:.3e} m)", size),
                    triangles: tris.into_iter().map(|t| all[t]).collect(),
                    size: Some(size),
                    remove_inside: false,
                });
            }
        }
        // the named faces of one part ("Hull/Deck", "Hull/Sides") close its solid together
        let part = |n: &str| n.split_once('/').map_or(n, |(p, _)| p).to_string();
        let mut joined: Vec<(String, Vec<usize>)> = vec![];
        for (i, (name, _)) in self.parts.iter().enumerate() {
            match joined.iter_mut().find(|(p, _)| *p == part(name)) {
                Some((_, g)) => g.push(i),
                None => joined.push((part(name), vec![i])),
            }
        }
        s.joined = joined.into_iter().map(|(_, g)| g).filter(|g| g.len() > 1).collect();
        for (min, max) in self.wake_boxes() {
            s.boxes.push(RefinementBox { min, max, size: self.wake_size.value });
        }
        for z in self.all_zones() {
            match z.shape {
                ZoneShape::Sphere { centre, radius } => s.spheres.push(RefinementSphere { centre, radius, size: z.size }),
                ZoneShape::Box { min, max } => s.boxes.push(RefinementBox { min, max, size: z.size }),
                // as a cylinder, not its bounding box: a long tilted one gets no more cells than it needs
                ZoneShape::Cylinder { centre, axis, radius, length } => s.cylinders.push(RefinementCylinder { centre, axis, radius, length, size: z.size }),
                ZoneShape::TurnedBox { centre, size, turn } => s.turned_boxes.push(RefinementTurnedBox { centre, extent: size, turn, size: z.size }),
            }
        }
        if let Some(w) = &self.inside {
            w.fill(&mut s, self.base_size.value);
        }
        s
    }

    /// What y⁺ the wall cells of the castellated mesh give, and other things to know before meshing.
    pub fn warnings(&self) -> Vec<String> {
        let mut w = Vec::new();
        let rule = |r: &Resolved<f64>| match &r.source {
            Source::Auto { rule, .. } => rule.clone(),
            Source::User => String::new(),
        };
        if rule(&self.y_plus) == "automesh.y_plus_wall_functions" {
            w.push(format!(
                "the first prism layer is sized for y⁺ = {:.0}, not {}: the wall cells ({}) are too coarse to grow layers from there, so the wall uses wall functions; a smaller surface size keeps y⁺ = {}",
                self.y_plus.value,
                self.flow.y_plus,
                m(self.surface_size.value),
                self.flow.y_plus
            ));
        }
        if rule(&self.y_plus) == "automesh.y_plus_for_the_count" {
            let n = self.prism_layers.value;
            w.push(format!(
                "the first prism layer is sized for y⁺ = {:.0}, not {}: {n} {} cannot grow from there to the wall cells ({}), so the wall uses wall functions; let FluidCraft choose the layer count (0), or set a smaller surface size",
                self.y_plus.value,
                self.flow.y_plus,
                if n == 1 { "layer" } else { "layers" },
                m(self.surface_size.value)
            ));
        }
        if !self.y_plus.is_auto() && self.prism_layers.value > 0 {
            let (got, wanted) = (self.first_layer.value, self.shear().wall_distance(self.flow, self.y_plus.value));
            match rule(&self.first_layer).as_str() {
                "automesh.first_layer_fit" => w.push(format!(
                    "the first prism layer ({}) is thinner than y⁺ = {} asks for ({}): the layers must fit in 0.45 of the surface cell ({}); a larger surface cell size or fewer layers makes room",
                    m(got),
                    self.y_plus.value,
                    m(wanted),
                    m(self.surface_size.value)
                )),
                "automesh.first_layer_total" => w.push(format!(
                    "the first prism layer ({}) is not the {} that y⁺ = {} asks for: it follows the total thickness you set; let FluidCraft choose the layer count, or reset the total thickness",
                    m(got),
                    m(wanted),
                    self.y_plus.value
                )),
                _ => {}
            }
        }
        if let Some((t, across)) = self.thin.map(|t| (t, t.thickness / self.size_on_the_parts())).filter(|(_, n)| *n < thin::TOO_FEW) {
            w.push(format!(
                "the parts are thin for their length: {} on average, with {across:.1} surface cells across, which are too few for the lift and the drag. Cells of {} give two or three",
                m(t.thickness),
                m(t.needs)
            ));
        }
        let b = self.base_size.value;
        if !self.surface_size.is_auto() && self.surface_size.value >= b {
            w.push(format!("the surface cell size ({}) is not below the base size ({}): the parts get cells of the base size", m(self.surface_size.value), m(b)));
        }
        if !self.wake_size.is_auto() && self.wake_size.value >= b && self.wake.on.value {
            w.push(format!("the wake cell size ({}) is not below the base size ({}): it refines nothing", m(self.wake_size.value), m(b)));
        }
        if self.wake.on.value && self.wake_boxes().is_empty() {
            w.push(format!("the wake refinement along {} leaves the fluid box at once: the parts are at its side, so it refines nothing", self.wake.direction.value));
        }
        let n = self.prism_layers.value;
        if n > 0 {
            let made = stack(self.first_layer.value, self.prism_ratio.value, n);
            let t = self.total_thickness.value;
            if !self.total_thickness.is_auto() && (made - t).abs() > 0.01 * t {
                w.push(format!(
                    "the prism layers come to {}, not the total thickness you set ({}): {n} layers from a first layer of {} at a ratio of {:.3} make that; let FluidCraft choose the layer count or the stretching",
                    m(made),
                    m(t),
                    m(self.first_layer.value),
                    self.prism_ratio.value
                ));
            }
            let h = self.surface_size.value;
            if !self.total_thickness.is_auto() && t > 0.5 * h {
                w.push(format!(
                    "the total thickness you set ({}) is more than half the surface cell ({}): the layers are thinned where the wall cells cannot take them; a total of at most {} or a larger surface cell size keeps them whole",
                    m(t),
                    m(h),
                    m(STACK_SHARE * h)
                ));
            } else if made > 0.5 * h {
                w.push(format!(
                    "the prism layers ({}) are thicker than half the surface cell ({}): they are thinned where the wall cells cannot take them; a thinner stack or a larger surface cell size keeps them whole",
                    m(made),
                    m(h)
                ));
            } else if made < LOWEST * (h - made) {
                w.push(format!(
                    "the prism layers ({}) are under {:.0}% as thick as the surface cell over them ({}): in turbulent flow the friction on the wall comes out wrong by up to a factor of four; let FluidCraft choose the layer count and the first layer, or set a smaller surface size",
                    m(made),
                    100.0 * LOWEST,
                    m(h)
                ));
            }
        }
        for c in &self.controls.surfaces {
            let mine: Vec<&SurfacePlan> = self.surfaces.iter().filter(|s| s.controls.contains(&c.name)).collect();
            if c.surfaces.is_empty() {
                w.push(format!("surface control \"{}\" covers no surfaces yet: name the part surfaces it is for", c.name));
                continue;
            }
            if !self.parts.iter().any(|(n, _)| c.covers(n)) {
                let some: Vec<&str> = self.parts.iter().take(3).map(|(n, _)| n.as_str()).collect();
                w.push(format!("surface control \"{}\" covers none of the parts' surfaces (they are named like {})", c.name, some.join(", ")));
                continue;
            }
            let Some(h) = c.size.map(|s| s.metres(b)) else { continue };
            if !mine.iter().any(|s| s.size == h) {
                continue;
            }
            if h >= b {
                w.push(format!("surface control \"{}\" asks for {} cells, not below the base size ({}): its surfaces get cells of the base size", c.name, m(h), m(b)));
            }
            let made = stack(self.first_layer.value, self.prism_ratio.value, n);
            if n > 0 && mine.iter().any(|s| s.size == h && s.layers) && made > 0.5 * h {
                w.push(format!(
                    "surface control \"{}\": its cells ({}) are less than twice as thick as the prism layers ({}), which are planned for the surface cell size: they are thinned there to fit; a larger cell size, or no prism layers on its surfaces, keeps them whole",
                    c.name,
                    m(h),
                    m(made)
                ));
            }
        }
        // yours, then the physics zones' (said as such)
        let linked = self.physics_zones.iter().map(|l| (&l.zone, "physics zone"));
        for (z, what) in self.zones.iter().map(|z| (z, "zone")).chain(linked) {
            let (lo, hi) = z.bounds();
            let h = z.cell_size(self.base_size.value);
            if (0..3).any(|a| hi[a] <= self.min[a] || lo[a] >= self.max[a]) {
                w.push(format!("{what} \"{}\" lies outside the fluid box, so it refines nothing", z.name));
            } else if h >= self.base_size.value {
                w.push(format!(
                    "{what} \"{}\" asks for {} cells, which the base size ({}) already is: it refines nothing",
                    z.name,
                    m(z.size),
                    m(self.base_size.value)
                ));
            } else if z.volume() / h.powi(3) > 2e6 {
                w.push(format!(
                    "{what} \"{}\" alone makes about {:.1} million cells of {}: a smaller zone or larger cells keep the run quick",
                    z.name,
                    z.volume() / h.powi(3) / 1e6,
                    m(h)
                ));
            }
        }
        w
    }
}

/// Mesh a plan and check it.
pub fn generate(plan: &MeshPlan) -> Result<AutoMesh, String> {
    generate_with(plan, &Progress::NONE)
}

/// What a mesher's error says: "meshing was cancelled" as it is, others as the automated mesh's.
fn mesh_error(e: MeshError) -> String {
    match e {
        MeshError::Cancelled => e.to_string(),
        e => format!("automated mesh: {e}"),
    }
}

/// [`generate`], reporting each stage (refine, snap, prism layers, check) to `progress` and
/// stopping with "meshing was cancelled" when it is cancelled.
pub fn generate_with(plan: &MeshPlan, progress: &Progress) -> Result<AutoMesh, String> {
    generate_observed(plan, progress, |_, _| {})
}

/// Stable checkpoints on the trimmed mesher. The layer stage includes retries.
/// A retry can use the snapped wall directly if the merged wall did not work.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimmedStage {
    Octree,
    Snap,
    Merge,
    Layers { from_snapped: bool },
}

/// Run the same generator, borrowing intermediate meshes without copying them.
/// Cut meshers take their normal path and do not emit trimmed checkpoints.
/// With adaptive quality enabled, a rejected attempt may be followed by a
/// new Octree checkpoint. Only a complete, accepted attempt is returned.
pub fn generate_observed(
    plan: &MeshPlan,
    progress: &Progress,
    mut observe: impl FnMut(TrimmedStage, &PolyMesh),
) -> Result<AutoMesh, String> {
    let spec = plan.spec();
    if plan.inside.is_some() {
        if plan.controls.mesher != Mesher::Trimmed {
            return Err(inside::TRIMMED_ONLY.into());
        }
        if plan.controls.adaptive_quality {
            return Err(inside::NOT_ADAPTIVE.into());
        }
    }
    let mut made = if plan.controls.mesher == Mesher::AdvancingLayers {
        advancing::generate(plan, &spec, progress)?
    } else if plan.controls.mesher != Mesher::Trimmed {
        generate_cut(plan, &spec, progress)?
    } else if plan.controls.adaptive_quality {
        adaptive::generate(plan, &spec, progress, &mut observe)?
    } else {
        // a flat wall just past the side of a cell takes the fine cells that hold it into the part with it: the coarse
        // ones beside them, its wall then, are halved too
        let (out, _) = fluidcraft_mesh::octree::generate_wall_resolved(&spec, progress).map_err(mesh_error)?;
        let relax = std::env::var("FC_RELAX").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
        trimmed(plan, out, relax, &mut adaptive::Trial::default(), progress, &mut observe)?
    };
    // first, since it changes the forces
    made.warnings.splice(0..0, thin_parts(plan, &made.mesh)?);
    Ok(made)
}

/// What the mesh lost of the solids because they are thinner than its cells, in words. An error
/// when it lost all of them: a run would go on without the part.
fn thin_parts(plan: &MeshPlan, mesh: &PolyMesh) -> Result<Vec<String>, String> {
    use fluidcraft_mesh::coverage::{in_cells, Coverage};
    let part = |i: usize| plan.parts[i].0.split('/').next().unwrap_or_default();
    // the solid each surface closes, by the number of its first surface: the surfaces of a part
    // together, or those of a solid in or around the fluid inside the parts (what only bounds that
    // fluid closes none)
    let solid: Vec<Option<usize>> = (0..plan.parts.len())
        .map(|i| match &plan.inside {
            Some(w) => w.solids.iter().find(|g| g.contains(&i)).map(|g| g[0]),
            None => (0..i).find(|&k| part(k) == part(i)).or(Some(i)),
        })
        .collect();
    let closing = || (0..plan.parts.len()).filter_map(|i| Some((i, solid[i]?)));
    let tris: Vec<[V3; 3]> = closing().flat_map(|(i, _)| plan.parts[i].1.iter().copied()).collect();
    let surface: Vec<(usize, usize)> = closing().flat_map(|of| std::iter::repeat_n(of, plan.parts[of.0].1.len())).collect();
    let cover = Coverage::new(&tris, |t| plan.surfaces.get(surface[t].0).map_or(plan.surface_size.value, |s| s.size));
    let lost = cover.lost(&in_cells(mesh, &cover.within()), |t| surface[t].1);
    // cells as large as it is thick leave holes in a plate that is not along the grid: two across
    let fix = |thickness: f64| format!("A surface size of {} or less on it (a surface control) puts it in the mesh", m(0.5 * thickness));
    let mut words: Vec<String> = lost.iter().map(|l| l.say(part(l.group), fix)).collect();
    // where a surface is the outline of the fluid alone, the solid is on its other side
    if let Some(w) = &plan.inside {
        let outline = |i: usize| solid[i].is_none() && w.bounds.get(i) == Some(&inside::Bound::Wall);
        for v in w.volumes.iter().filter(|v| v.iter().any(|&i| outline(i))) {
            let tris: Vec<[V3; 3]> = v.iter().flat_map(|&i| plan.parts[i].1.iter().copied()).collect();
            let of: Vec<usize> = v.iter().flat_map(|&i| std::iter::repeat_n(i, plan.parts[i].1.len())).collect();
            let size = |t: usize| plan.surfaces.get(of[t]).map_or(plan.surface_size.value, |s| s.size);
            let cover = Coverage::round_the_fluid(&tris, |t| if outline(of[t]) { size(t) } else { 0.0 });
            words.extend(cover.lost(&in_cells(mesh, &cover.within()), |t| of[t]).iter().map(|l| l.say(&plan.parts[l.group].0, fix)));
        }
    }
    if !lost.is_empty() && lost.iter().all(|l| l.whole()) && closing().all(|(_, s)| lost.iter().any(|l| l.group == s)) {
        return Err(format!("automated mesh: {}", words.join("; ")));
    }
    Ok(words)
}

fn trimmed(
    plan: &MeshPlan,
    mut out: fluidcraft_mesh::octree::OctreeMesh,
    relax: usize,
    trial: &mut adaptive::Trial,
    progress: &Progress,
    observe: &mut impl FnMut(TrimmedStage, &PolyMesh),
) -> Result<AutoMesh, String> {
    let adaptive = plan.controls.adaptive_quality;
    observe(TrimmedStage::Octree, &out.mesh);
    let mut warnings = plan.warnings();
    warnings.extend(out.warnings);
    // the patch each surface makes: named after it, but where two sides of the fluid have one name
    let patches: Vec<String> = match &plan.inside {
        Some(w) => (0..plan.parts.len()).map(|i| w.patch_name(&plan.parts, i)).collect(),
        None => plan.parts.iter().map(|(n, _)| n.clone()).collect(),
    };
    if let Some(w) = &plan.inside {
        w.slide(&plan.parts, &mut out.mesh);
    }
    let surfaces: Vec<(&str, &[[V3; 3]])> = patches.iter().zip(&plan.parts).map(|(n, (_, t))| (n.as_str(), t.as_slice())).collect();
    // where a part is thinner than the cells the steps of its two sides can touch: each gets points of its own, which
    // go to its own side
    if !trial.exact_diagonal {
        if let Some(m) = fluidcraft_mesh::layers::part_sides(&out.mesh, &patches).map_err(mesh_error)? {
            out.mesh = m;
        }
    }
    // the snapped wall's points then slide along the surface until its faces are even (no
    // slivers where a step of the staircase met a shallow surface)
    let snap = if trial.exact_diagonal {
        // The cut surface was verified against the CAD before this step.
        SnapReport::default()
    } else if let Some(w) = &plan.inside {
        fluidcraft_mesh::snap::snap_inside(&mut out.mesh, &surfaces, &w.standing(), 3, relax, progress).map_err(mesh_error)?
    } else {
        let snapper = if adaptive { fluidcraft_mesh::snap::snap_guarded } else { fluidcraft_mesh::snap::snap_relaxed };
        snapper(&mut out.mesh, &surfaces, 3, relax, progress).map_err(mesh_error)?
    };
    observe(TrimmedStage::Snap, &out.mesh);
    if adaptive {
        adaptive::check_geometry("snapping", &out.mesh)?;
        if !snap.max_gap_ratio.is_finite() || snap.max_gap_ratio > 0.25 {
            return Err(format!("wall gap {:.1}% of a wall cell after snapping", snap.max_gap_ratio * 100.0));
        }
    }
    if snap.max_gap_ratio > 0.25 {
        warnings.push(format!(
            "the wall could not reach the part surface everywhere without spoiling cells: {} points stay up to {:.0}% of a wall cell off it; a finer surface size helps",
            snap.held_back,
            100.0 * snap.max_gap_ratio
        ));
    }
    // staircase cells touching the wall on two or three sides: one wall face each (the openings of
    // the fluid inside the parts, once the layers have grown: `inside::Within::one_face_each`)
    let names: Vec<&str> = patches.iter().enumerate().filter(|(i, _)| plan.inside.as_ref().is_none_or(|w| w.sticks(*i))).map(|(_, n)| n.as_str()).collect();
    progress.check().map_err(mesh_error)?;
    let (merged, merge_report) = if trial.exact_diagonal {
        (diagonal::partition(plan, &out.mesh, progress)?, fluidcraft_mesh::merge::MergeReport::default())
    } else {
        fluidcraft_mesh::merge::merge_wall_faces(&out.mesh, &names).map_err(mesh_error)?
    };
    // a merged corner face is slightly warped; a first layer much thinner than that warp folds
    // over it, so layers that fail on the merged wall are tried again on the snapped one
    let snapped: &PolyMesh = trial.snapped.insert(std::mem::replace(&mut out.mesh, merged));
    observe(TrimmedStage::Merge, &out.mesh);
    if adaptive {
        adaptive::check_geometry("merging wall faces", &out.mesh)?;
    }
    let mut from_snapped = false;
    if let Ok(dir) = std::env::var("FC_DBG_DUMP") {
        // the meshes before the layers, to try the layers on alone (mesh/examples/layer_probe.rs)
        let dir = std::path::Path::new(&dir);
        let _ = fluidcraft_mesh::foam::write(&dir.join("merged"), &out.mesh);
        let _ = fluidcraft_mesh::foam::write(&dir.join("snapped"), snapped);
    }
    let mut layers = LayerReport::default();
    // the surfaces that get layers: all but those a surface control keeps them off
    let layered: Vec<String> = patches.iter().enumerate().filter(|(i, _)| plan.surfaces.get(*i).is_none_or(|s| s.layers)).map(|(_, n)| n.clone()).collect();
    if plan.prism_layers.value > 0 && !layered.is_empty() {
        let spec = LayerSpec {
            patches: layered,
            layers: plan.prism_layers.value,
            first: plan.first_layer.value,
            ratio: plan.prism_ratio.value,
            max_fraction: 0.5,
            max_lean_deg: 90.0,
            // the stacks thin (and at worst end) where a cell next to them would pass 70°
            max_non_orthogonality: 70.0,
        };
        let (grown, kept) = if adaptive {
            // Count and coverage are constraints. A missing stack must never
            // be rewarded for eliminating the jump above it.
            let unmerged = (merge_report.cells > 0).then_some(snapped);
            let (mut g, retry) = adaptive::grow(&out.mesh, unmerged, &spec, trial.feature_retry, progress)?;
            if trial.exact_diagonal {
                fluidcraft_mesh::optimise::transition::handoff::ridge::fit(&mut g.0, &mut g.1, &spec)?;
                if g.1.thinned_points > 0 {
                    warnings.push(format!("The diagonal cut kept the first layer normal to the wall. Outer spacing was reduced at {} ridge points.", g.1.thinned_points));
                }
            }
            from_snapped = retry;
            (Ok(g), spec.layers)
        } else {
            // layers that fail even thinned (a stack folding over warped snapped faces) are tried
            // again with fewer layers, a thinner stack, before the wall is left without
            let mut counts = vec![spec.layers];
            let mut n = spec.layers;
            while n > 2 {
                n = (n * 2 / 3).max(2);
                counts.push(n);
            }
            // a stack is kept only when it adds no bad cell to the wall it grows from: layers over a
            // wall snapping could not reach turn into cells above 70° non-orthogonality
            let merged = &out.mesh;
            let bad_merged = summary(merged).bad_cells;
            let bad_snapped = summary(snapped).bad_cells;
            let mut grown: Result<(PolyMesh, LayerReport), MeshError> = Err(MeshError::Topology("no layer count gave a mesh without bad cells".into()));
            let mut kept = spec.layers;
            let mut worse = 0;
            let mut tries = LAYER_TRIES;
            for &n in &counts {
                let try_spec = LayerSpec { layers: n, ..spec.clone() };
                let mut r = add_layers_within(merged, &try_spec, progress, &mut tries).map(|g| (g, bad_merged));
                let retry = r.is_err();
                if let Err(e) = &r {
                    if matches!(e, MeshError::Cancelled) {
                        return Err(MeshError::Cancelled.to_string());
                    }
                    r = add_layers_within(snapped, &try_spec, progress, &mut tries).map(|g| (g, bad_snapped));
                }
                match r {
                    Ok((g, bad_before)) => {
                        if g.1.past_limit.is_some() || summary(&g.0).bad_cells <= bad_before {
                            grown = Ok(g);
                            from_snapped = retry;
                            kept = n;
                            break;
                        }
                        worse = n;
                    }
                    Err(MeshError::Cancelled) => return Err(MeshError::Cancelled.to_string()),
                    Err(e) => grown = Err(e),
                }
            }
            if grown.is_err() && worse > 0 {
                warnings.push(format!("prism layers with up to {} layers left cells above 70° non-orthogonality where the wall does not reach the surface, so they were left out", counts[0]));
            }
            if grown.is_ok() && kept < spec.layers {
                warnings.push(format!(
                    "the prism layers failed with {} layers (they folded over the snapped wall) and were made with {kept}: a smaller surface size or fewer layers gives a stack that fits",
                    spec.layers
                ));
            }
            (grown, kept)
        };
        let spec = LayerSpec { layers: kept, ..spec };
        match grown {
            Ok((mesh, mut r)) => {
                out.mesh = match &plan.inside {
                    Some(w) => w.one_face_each(&plan.parts, mesh).map_err(mesh_error)?,
                    None => mesh,
                };
                if !adaptive {
                    r.handoff = fluidcraft_mesh::optimise::transition::handoff::measure(&out.mesh, &spec.patches, &r);
                    if r.prism_cells > 0 && r.unlayered_faces == 0 && r.handoff.is_none() {
                        warnings.push("Could not verify complete prism columns with positive cap and core heights. Inspect the wall mesh before solving.".into());
                    }
                    out.mesh = leave_out_lowest(out.mesh, &spec.patches, &mut r).map_err(mesh_error)?;
                }
                // every layered wall face carries `layers` prism cells
                let layered = r.prism_cells / r.layers.max(1);
                if r.thin_faces * 10 > layered {
                    // a surface control's finer cells thin them too (its own warning says so)
                    let finer = plan.surfaces.iter().any(|s| s.layers && s.size < plan.surface_size.value);
                    warnings.push(format!(
                        "the prism layers are under half their planned thickness on {} of {} wall faces ({:.0}%): {} left the wall cells thin there, or the full stack's prisms would not stand on the wall's shape; a smaller surface size or a thinner stack (fewer layers) fits",
                        r.thin_faces,
                        layered,
                        100.0 * r.thin_faces as f64 / layered.max(1) as f64,
                        if finer { "snapping or a surface control's finer cells" } else { "snapping" }
                    ));
                }
                // the size jump from the last layer to the (shrunk) wall cell above it
                let h = plan.surface_size.value;
                let ratio = plan.prism_ratio.value;
                let last = plan.first_layer.value * ratio.powi(spec.layers as i32 - 1);
                let above = h - stack(plan.first_layer.value, ratio, spec.layers).min(0.5 * h);
                if let Some(h) = r.handoff {
                    if h.below_target > 0 {
                        warnings.push(format!(
                            "At {} of {} wall faces the last prism is less than 20% as thick as the wall cell above it. The worst ratio is {:.4} at wall face {} ({} / {}). Refine the core near the wall and check first-layer spacing before changing the stack.",
                            h.below_target, h.columns, h.min_ratio, h.worst_wall, m(h.last_height), m(h.core_height)
                        ));
                    }
                } else if last < 0.2 * above {
                    // letting FluidCraft choose the count only helps when it was set by hand
                    let fix = if plan.prism_layers.is_auto() {
                        "use a smaller base size"
                    } else {
                        "let FluidCraft choose the layer count (0)"
                    };
                    warnings.push(format!(
                        "the last prism layer ({}) is {:.0} times thinner than the wall cell above it ({}): {fix}, or use a larger target y⁺ with wall functions",
                        m(last),
                        above / last,
                        m(above)
                    ));
                }
                warnings.extend(bare_told(&r, "sharp edges, thin parts, a skewed wall"));
                layers = r;
            }
            Err(MeshError::Cancelled) => return Err(MeshError::Cancelled.to_string()),
            Err(e) => warnings.push(format!("NO PRISM LAYERS were made, the wall has none: {e}; a smaller surface size or fewer layers may fit")),
        }
    }
    if let Some(w) = &plan.inside {
        if layers.layers == 0 {
            out.mesh = w.one_face_each(&plan.parts, out.mesh).map_err(mesh_error)?;
        }
        w.name(&mut out.mesh);
    }
    observe(TrimmedStage::Layers { from_snapped }, &out.mesh);
    progress.check().map_err(mesh_error)?;
    progress.at(Stage::Check, 0.0);
    let quality = summary(&out.mesh);
    progress.at(Stage::Check, 1.0);
    if quality.bad_cells > 0 {
        warnings.push(bad_cells_told(quality.bad_cells, layers.past_limit));
    }
    Ok(AutoMesh {
        mesh: out.mesh,
        quality,
        snap,
        layers,
        adaptation: None,
        warnings,
    })
}

/// What a mesh with `n` bad cells says of them. `past` is the worst angle beside the wall layers where no stack stayed within
/// the limit ([`LayerReport::past_limit`]).
pub fn bad_cells_told(n: usize, past: Option<f64>) -> String {
    let layers = past.map_or(String::new(), |deg| format!(": the prism layers stand at up to {deg:.0}° there, the best of the stacks tried"));
    let cells = if n == 1 { "1 cell has".to_string() } else { format!("{n} cells have") };
    format!("{cells} a face above 70° non-orthogonality or no volume{layers}")
}

/// What a mesh says of the faces of its walls that have no prism layers, if there are any; `places` is where they do not stand.
fn bare_told(r: &LayerReport, places: &str) -> Option<String> {
    let bare = r.unlayered_faces;
    // every layered wall face carries `layers` prism cells
    let walls = bare + r.prism_cells / r.layers.max(1);
    let low = format!("under {:.0}% of the cell above them", 100.0 * LOWEST);
    let why = match (bare.saturating_sub(r.left_out), r.left_out) {
        (0, 0) => return None,
        (_, 0) => format!("their prisms would fold or leave a cell beside them above 70° non-orthogonality ({places})"),
        (0, _) => format!("only layers {low} would stand there ({places}), and those give the wall far too little friction"),
        (folded, left) => format!(
            "at {folded} their prisms would fold or leave a cell beside them above 70° non-orthogonality, at {left} only layers {low} would stand, which give the wall far too little friction ({places})"
        ),
    };
    Some(format!("{bare} of {walls} wall faces ({}) have no prism layers: {why}; a smaller surface size gives more even wall faces", share(bare, walls)))
}

/// The share `n` of `of` is, in words: "12%", and "under 1%" where the whole number would say none.
fn share(n: usize, of: usize) -> String {
    let p = 100.0 * n as f64 / of.max(1) as f64;
    if n > 0 && p < 1.0 {
        "under 1%".into()
    } else {
        format!("{p:.0}%")
    }
}

/// How many cells a mesher makes to a cube of the octree, about, as measured on a sphere and on
/// the sleigh: one for the trimmed mesh, 2.3 for the dual of the tetrahedra (a cell at the centre
/// of every cube and one at a corner), 12 and a bit for the tetrahedra (the cut and the parts
/// take some away, and the finer cells next to the parts some more).
pub fn cells_per_cube(mesher: Mesher) -> f64 {
    match mesher {
        Mesher::Trimmed => 1.0,
        Mesher::Polyhedral | Mesher::AdvancingLayers => 2.3,
        Mesher::Tet => 12.5,
    }
}

/// Tetrahedra to a cube of the octree the cap on the tetrahedra is made for: a cube makes 12.5, and
/// 13 leaves room.
const CUT_TETS_PER_CUBE: usize = 13;

/// The most cubes of the octree a mesher cuts up. Both the tetrahedral and the polyhedral mesher
/// make the tetrahedra first and hold a few hundred bytes for each while they do (the dual is
/// made from them), so one cap on the tetrahedra holds for both: the polyhedral mesher's limit
/// in cells is then the lower one.
pub fn cube_limit(mesher: Mesher) -> usize {
    match mesher {
        Mesher::Trimmed => fluidcraft_mesh::octree::MAX_CELLS,
        Mesher::Polyhedral | Mesher::AdvancingLayers | Mesher::Tet => (fluidcraft_mesh::octree::MAX_CELLS / CUT_TETS_PER_CUBE).max(1),
    }
}

/// The most cells a mesher makes: above it meshing stops with an error (20 million for the
/// trimmed mesh, 19 million tetrahedra, 3.5 million polyhedra).
pub fn cell_limit(mesher: Mesher) -> usize {
    (cube_limit(mesher) as f64 * cells_per_cube(mesher)).round() as usize
}

/// The tetrahedral or polyhedral mesh of a plan ([`Mesher`]): the octree's lattice of
/// tetrahedra cut along the parts ([`fluidcraft_mesh::tetmesh`]), and for polyhedral cells its
/// dual, with prism layers on its walls. The cut puts nodes on the part surface, so there is no
/// snapping. The layers come the way STAR-CCM+ makes them ([`fluidcraft_mesh::offset_layers`]): the core is cut
/// against the part's surface inflated by the stack, and the stack is extruded from the core back
/// to the part, so it has its whole thickness wherever the surface can be inflated by it. Where
/// that cannot be done (a part that is not closed, or touches another part or a side of the
/// domain) the layers are grown into the cut mesh instead ([`grow_layers_on_cut`]), where the
/// stack thins to fit the wall cell.
fn generate_cut(plan: &MeshPlan, spec: &OctreeSpec, progress: &Progress) -> Result<AutoMesh, String> {
    let mut warnings = plan.warnings();
    // The cap counts the octree's cubes ([`cube_limit`]); the words of its error and the progress
    // of refining speak of the cells of the mesh made.
    let spec = &{
        let mut s = spec.clone();
        s.max_cells = s.max_cells.min(cube_limit(plan.controls.mesher));
        s.cells_per_cube = cells_per_cube(plan.controls.mesher);
        s
    };
    // FC_NO_OFFSET: grow the layers into the cut mesh, to compare the two ways
    let offset = if std::env::var("FC_NO_OFFSET").is_ok() { Offset::Not(String::new()) } else { offset_layers(plan, spec, progress)? };
    let (mesh, layers) = match offset {
        Offset::Made(mesh, layers, made) => {
            warnings.extend(made);
            (*mesh, layers)
        }
        Offset::Not(why) => {
            let (mesh, cut) = cut_core(plan, spec, progress).map_err(mesh_error)?;
            warnings.extend(cut);
            grow_layers_on_cut(plan, mesh, progress, &mut warnings, &why)?
        }
    };
    progress.check().map_err(mesh_error)?;
    progress.at(Stage::Check, 0.5);
    let quality = summary(&mesh);
    if quality.bad_cells > 0 {
        warnings.push(bad_cells_told(quality.bad_cells, layers.past_limit));
    }
    if let Some(q) = quality.detail.as_ref().filter(|q| !q.ok()) {
        warnings.push(format!(
            "the mesh has cells that are not closed (the faces of a cell leave a gap of up to {:.0e} of their area): the solver cannot use it; try the other mesher or another base size",
            q.max_open_ratio
        ));
    }
    progress.at(Stage::Check, 1.0);
    Ok(AutoMesh { mesh, quality, snap: SnapReport::default(), layers, adaptation: None, warnings })
}

/// The cut of `spec`: the lattice of tetrahedra cut along the parts, or for the polyhedral mesher
/// its dual; and what the cut warns of.
fn cut_core(plan: &MeshPlan, spec: &OctreeSpec, progress: &Progress) -> Result<(PolyMesh, Vec<String>), MeshError> {
    // a polyhedral mesh has its points at the tetrahedra's centroids: the smoothing takes them there
    let centres = if plan.controls.mesher == Mesher::Polyhedral { fluidcraft_mesh::optimise::TetCentre::Centroid } else { fluidcraft_mesh::optimise::TetCentre::Mesh };
    let tm = fluidcraft_mesh::tetmesh::generate_with(spec, &fluidcraft_mesh::tetmesh::TetOptions { centres, ..Default::default() }, progress)?;
    let mesh = if plan.controls.mesher == Mesher::Polyhedral {
        progress.at(Stage::Check, 0.0);
        fluidcraft_mesh::polyhedral::dual(&tm.mesh)?
    } else {
        tm.mesh
    };
    Ok((mesh, tm.warnings))
}

/// How many times the core is cut again with the inflation capped round the wall faces no stack
/// could stand under ([`offset_layers`]).
const CAP_ROUNDS: usize = 2;

/// How many times the stacks are built again for the cells they made bad ([`stand_stacks`]).
const MAX_PASSES: usize = 6;

/// What the prism layers made the STAR way came to ([`offset_layers`]).
enum Offset {
    /// The mesh with the stacks on its walls, the report of the layers and the warnings of the cut.
    Made(Box<PolyMesh>, LayerReport, Vec<String>),
    /// Not made this way, and why ("" when there was nothing to make or the way was switched off).
    Not(String),
}

/// The triangles of the six sides of the box `min`..`max`.
fn box_sides(min: V3, max: V3) -> Vec<[V3; 3]> {
    // the corners by bits: x, y, z (0 for min, 1 for max)
    let c = |i: usize| [if i & 1 == 0 { min[0] } else { max[0] }, if i & 2 == 0 { min[1] } else { max[1] }, if i & 4 == 0 { min[2] } else { max[2] }];
    const SIDES: [[usize; 4]; 6] = [[0, 2, 6, 4], [1, 3, 7, 5], [0, 1, 5, 4], [2, 3, 7, 6], [0, 1, 3, 2], [4, 5, 7, 6]];
    SIDES.iter().flat_map(|q| [[c(q[0]), c(q[1]), c(q[2])], [c(q[0]), c(q[2]), c(q[3])]]).collect()
}

/// The plan's prism layers the way STAR-CCM+ makes them: every layered part's surface is inflated
/// by the thickness of the stack (less where another surface stands close ahead of it), the core
/// is cut against the inflated surfaces, and the stack is extruded from the core's wall faces
/// back to the parts. The stack has its whole thickness wherever the surface could be inflated
/// by it, and no cell of the core is rebuilt to make room for it. A mesh whose stacks leave a
/// cell above 70° that the core did not have is not taken either ([`Offset::Not`]).
fn offset_layers(plan: &MeshPlan, spec: &OctreeSpec, progress: &Progress) -> Result<Offset, String> {
    let dbg = std::env::var("FC_DBG_LEAN").is_ok();
    let nothing = || Ok(Offset::Not(String::new()));
    let not = |why: String| {
        if dbg {
            eprintln!("offset layers not used: {why}");
        }
        Ok(Offset::Not(why))
    };
    if plan.prism_layers.value == 0 || plan.first_layer.value.is_nan() || plan.first_layer.value <= 0.0 {
        return nothing();
    }
    // the parts that get layers: all but those a surface control keeps them off
    let layered: Vec<bool> = (0..plan.parts.len()).map(|i| plan.surfaces.get(i).is_none_or(|s| s.layers)).collect();
    if !layered.contains(&true) {
        return nothing();
    }
    // the parts that close one solid together (the named faces of a part), and the rest alone
    let mut groups: Vec<Vec<usize>> = spec.joined.clone();
    let joined: Vec<usize> = groups.iter().flatten().copied().collect();
    groups.extend((0..plan.parts.len()).filter(|i| !joined.contains(i)).map(|i| vec![i]));
    let (mut surfaces, mut solids, mut at, mut obstacles) = (vec![], vec![], vec![], vec![]);
    for g in &groups {
        if g.iter().all(|&i| layered[i]) {
            solids.push(
                g.iter()
                    .map(|&i| {
                        surfaces.push(plan.parts[i].1.clone());
                        at.push(i);
                        surfaces.len() - 1
                    })
                    .collect::<Vec<usize>>(),
            );
        } else if g.iter().all(|&i| !layered[i]) {
            obstacles.extend(g.iter().flat_map(|&i| plan.parts[i].1.iter().copied()));
        } else {
            return not("a part has surfaces with prism layers and without".to_string());
        }
    }
    // the stack may not reach the sides of the domain either
    obstacles.extend(box_sides(spec.min, spec.max));
    let stack = Stack { layers: plan.prism_layers.value, first: plan.first_layer.value, ratio: plan.prism_ratio.value };
    let names: Vec<String> = at.iter().map(|&i| plan.parts[i].0.clone()).collect();
    // The surface is inflated by the stack and the core cut against it. A wall face no stack can
    // stand under (a sharp edge the cut chamfered, a feature thinner than a cell) is left bare; the
    // inflation is capped round it and the core cut again, so that the bare faces lie on the part
    // and the stacks next to them end gently.
    let cell = at.iter().map(|&i| spec.surfaces[i].size.unwrap_or(plan.surface_size.value)).fold(0.0, f64::max);
    let mut caps: Vec<Cap> = vec![];
    let mut round = 0;
    let (core, cut_warnings, done) = loop {
        let inflation = match inflate(&surfaces, &solids, &obstacles, &caps, stack.total()) {
            Ok(i) => i,
            Err(MeshError::Cancelled) => return Err(MeshError::Cancelled.to_string()),
            Err(e) => return not(e.to_string()),
        };
        if dbg {
            eprintln!("offset layers: round {round}: stack {} m, {} caps, inflated {:?}", stack.total(), caps.len(), inflation.report);
        }
        // the cut against the inflated surfaces: the parts' triangles of the spec swapped for them
        let mut cut_spec = spec.clone();
        for (k, &i) in at.iter().enumerate() {
            cut_spec.surfaces[i].triangles = inflation.inflated[k].clone();
        }
        let (core, cut_warnings) = match cut_core(plan, &cut_spec, progress) {
            Ok(c) => c,
            Err(MeshError::Cancelled) => return Err(MeshError::Cancelled.to_string()),
            // the other way makes its own cut and says what is wrong with it
            Err(e) => return not(format!("the cut against the inflated surface failed ({e})")),
        };
        progress.at(Stage::Layers, 0.0);
        let done = match stand_stacks(&core, &inflation, &names, &stack, round, dbg) {
            Ok(d) => d,
            Err(MeshError::Cancelled) => return Err(MeshError::Cancelled.to_string()),
            Err(e) => return not(format!("the stacks did not stand on the core ({e})")),
        };
        if done.bare.is_empty() || round == CAP_ROUNDS {
            break (core, cut_warnings, done);
        }
        for &c in &done.bare {
            if caps.iter().all(|k| fluidcraft_mesh::geom::norm(fluidcraft_mesh::geom::sub(k.centre, c)) > 0.5 * cell) {
                caps.push(Cap { centre: c, radius: 2.0 * cell, share: 0.05 });
            }
        }
        round += 1;
    };
    progress.at(Stage::Layers, 1.0);
    let Extruded { mesh, mut report, .. } = done;
    // every wall face of the layered parts, with a stack or without
    let walls = report.prism_cells / report.layers.max(1) + report.unlayered_faces;
    if report.unlayered_faces * 33 > walls {
        return not(format!("{} of {walls} wall faces have no stack standing under them", report.unlayered_faces));
    }
    let (bad_core, bad) = (summary(&core).bad_cells, summary(&mesh).bad_cells);
    if dbg {
        eprintln!("offset layers: {bad} bad cells with the stacks, {bad_core} in the core; {report:?}");
    }
    if bad > bad_core {
        return not(format!("its stacks left {} cells above 70° non-orthogonality that the core does not have", bad - bad_core));
    }
    let mesh = leave_out_lowest(mesh, &names, &mut report).map_err(mesh_error)?;
    let mut warnings = cut_warnings;
    // every layered wall face carries `layers` prism cells
    let faces = report.prism_cells / report.layers.max(1);
    if report.thin_faces * 10 > faces {
        warnings.push(format!(
            "the prism layers are under half their planned thickness on {} of {faces} wall faces ({:.0}%): another surface (or the other side of a thin part) stands closer ahead of the wall than the stack is thick; a smaller surface size or a thinner stack (fewer layers) fits",
            report.thin_faces,
            100.0 * report.thin_faces as f64 / faces.max(1) as f64
        ));
    }
    warnings.extend(bare_told(&report, "sharp edges, thin parts"));
    // the size jump from the last layer to the core's cell above it: the median over the wall
    let mut above: Vec<f64> = core
        .patches()
        .iter()
        .filter(|p| names.contains(&p.name))
        .flat_map(|p| p.faces())
        .map(|f| core.cell_volumes()[core.owner()[f]] / fluidcraft_mesh::geom::norm(core.face_areas()[f]).max(1e-300))
        .collect();
    above.sort_by(f64::total_cmp);
    if let Some(&above) = above.get(above.len() / 2) {
        let last = stack.first * stack.ratio.powi(stack.layers as i32 - 1);
        if last < 0.2 * above {
            let fix = if plan.prism_layers.is_auto() { "use a smaller base size" } else { "let FluidCraft choose the layer count (0)" };
            warnings.push(format!("the last prism layer ({}) is {:.0} times thinner than the wall cell above it ({}): {fix}, or use a larger target y⁺ with wall functions", m(last), above / last, m(above)));
        }
    }
    Ok(Offset::Made(Box::new(mesh), report, warnings))
}

/// The stacks of `stack` extruded onto the walls of `core` ([`extrude`]), and the cells they make
/// bad taken out again. The stacks are built; a wall face whose prisms came out above 70°
/// non-orthogonality (a wall face that is a poor triangle for its neighbours), or that stands
/// next to a cell of the core that the stacks made bad (its wall points were moved onto the
/// inflated surface, or a stack ends next to it), first has its wall points left where the cut put
/// them (the stack a little thinner where the core's wall lies inside the surface), and if that
/// was done already is left bare; and the stacks are built again, until no cell is bad that the
/// core did not have, or nothing more can be done. `round` and `dbg` are for the debugging
/// output (`FC_DBG_LEAN`).
fn stand_stacks(core: &PolyMesh, inflation: &fluidcraft_mesh::offset_layers::Inflation, names: &[String], stack: &Stack, round: usize, dbg: bool) -> Result<Extruded, MeshError> {
    use std::collections::HashSet;
    let (mut skip, mut keep): (HashSet<usize>, HashSet<usize>) = Default::default();
    let core_bad = fluidcraft_mesh::quality::bad_cells(core);
    let is_wall: HashSet<usize> = core.patches().iter().filter(|p| names.contains(&p.name)).flat_map(|p| p.faces()).collect();
    let nc = core.n_cells();
    for pass in 0.. {
        let done = extrude(core, inflation, names, stack, &skip, &keep)?;
        let flags = fluidcraft_mesh::quality::bad_cells(&done.mesh);
        let mut worse: Vec<usize> = (nc..flags.len()).filter(|&c| flags[c]).map(|c| done.stacked[(c - nc) / stack.layers]).collect();
        let n_prisms = worse.len();
        let mut n_core = 0;
        for c in (0..nc).filter(|&c| flags[c] && !core_bad[c]) {
            n_core += 1;
            worse.extend(core.cell_faces(c).iter().copied().filter(|f| is_wall.contains(f)));
        }
        worse.sort_unstable();
        worse.dedup();
        let stood: HashSet<usize> = done.stacked.iter().copied().collect();
        let (mut kept, mut bare_now) = (0, vec![]);
        for &f in &worse {
            let before = keep.len();
            keep.extend(core.face(f).iter().copied());
            if keep.len() > before {
                kept += 1;
            } else if stood.contains(&f) {
                bare_now.push(f);
            }
        }
        if dbg {
            eprintln!(
                "offset layers: round {round}, pass {pass}: {} wall faces without a stack; {n_prisms} bad prisms and {n_core} cells of the core made bad: {kept} wall faces keep their points, {} go bare",
                done.bare.len(),
                bare_now.len()
            );
        }
        if (kept == 0 && bare_now.is_empty()) || pass == MAX_PASSES {
            return Ok(done);
        }
        skip.extend(bare_now);
    }
    unreachable!("the passes end by returning")
}

/// The prism layers of the plan on the walls of a tetrahedral or polyhedral mesh: its stack
/// (first layer, stretching, count) on every part surface a surface control leaves them on,
/// grown over the triangles of a tetrahedral wall or the polygons of a polyhedral one. A stack
/// that adds a cell above 70° non-orthogonality to the wall it grows from is tried again with
/// fewer layers, as for the trimmed mesh; the mesh is handed back without layers, and says so,
/// when none fits.
fn grow_layers_on_cut(plan: &MeshPlan, mesh: PolyMesh, progress: &Progress, warnings: &mut Vec<String>, why_not_offset: &str) -> Result<(PolyMesh, LayerReport), String> {
    let layered: Vec<String> = plan.parts.iter().enumerate().filter(|(i, _)| plan.surfaces.get(*i).is_none_or(|s| s.layers)).map(|(_, (n, _))| n.clone()).collect();
    if plan.prism_layers.value == 0 || layered.is_empty() {
        return Ok((mesh, LayerReport::default()));
    }
    // the automated mesher's settings: a stack may take half a wall cell, no prism is retracted
    // for leaning, and the stacks thin where a cell next to them would pass 70°
    let spec = LayerSpec::new(layered, plan.prism_layers.value, plan.first_layer.value, plan.prism_ratio.value);
    // fewer layers, a thinner stack, where the stack does not fit the wall
    let mut counts = vec![spec.layers];
    let mut n = spec.layers;
    while n > 2 {
        n = (n * 2 / 3).max(2);
        counts.push(n);
    }
    let bad_before = summary(&mesh).bad_cells;
    let (mut grown, mut worse, mut failed) = (None, 0, None);
    let mut tries = LAYER_TRIES;
    // FC_DBG_LEAN, as in the layers module: say what each stack tried came to
    let dbg = std::env::var("FC_DBG_LEAN").is_ok();
    for &n in &counts {
        match add_layers_within(&mesh, &LayerSpec { layers: n, ..spec.clone() }, progress, &mut tries) {
            Ok((g, r)) if r.past_limit.is_some() || summary(&g).bad_cells <= bad_before => {
                if dbg {
                    eprintln!("layers on the cut mesh: {n} layers fit ({} bad cells against {bad_before} without them); {r:?}", summary(&g).bad_cells);
                }
                grown = Some((g, r, n));
                break;
            }
            Ok((g, r)) => {
                if dbg {
                    eprintln!("layers on the cut mesh: {n} layers leave {} bad cells against {bad_before} without them; {r:?}", summary(&g).bad_cells);
                }
                worse = n;
            }
            Err(MeshError::Cancelled) => return Err(MeshError::Cancelled.to_string()),
            Err(e) => failed = Some(e),
        }
    }
    let Some((grown, mut r, kept)) = grown else {
        warnings.push(match (worse, failed) {
            (n, _) if n > 0 => format!("prism layers with up to {} layers left cells above 70° non-orthogonality, so they were left out", counts[0]),
            (_, Some(e)) => format!("NO PRISM LAYERS were made, the wall has none: {e}; a smaller surface size or fewer layers may fit"),
            _ => "NO PRISM LAYERS were made, the wall has none".to_string(),
        });
        return Ok((mesh, LayerReport::default()));
    };
    if kept < spec.layers {
        warnings.push(format!("the prism layers failed with {} layers and were made with {kept}: a smaller surface size or fewer layers gives a stack that fits", spec.layers));
    }
    let grown = leave_out_lowest(grown, &spec.patches, &mut r).map_err(mesh_error)?;
    // every layered wall face carries `kept` prism cells
    let layered = r.prism_cells / r.layers.max(1);
    if r.thin_faces * 10 > layered {
        warnings.push(format!(
            "the prism layers are under half their planned thickness on {} of {layered} wall faces ({:.0}%): the wall cells of the {} are thin there, so the stack was thinned to fit and its first layer is thinner than planned{}",
            r.thin_faces,
            100.0 * r.thin_faces as f64 / layered.max(1) as f64,
            if plan.controls.mesher == Mesher::Polyhedral { "polyhedra" } else { "tetrahedra" },
            // the way that gives the stack its room could not be used
            if why_not_offset.is_empty() { String::new() } else { format!(" (the layers could not be made from an inflated surface: {why_not_offset})") }
        ));
    }
    // the size jump from the last layer to the (shrunk) wall cell above it
    let (h, ratio, first) = (plan.surface_size.value, plan.prism_ratio.value, plan.first_layer.value);
    let last = first * ratio.powi(kept as i32 - 1);
    let above = h - stack(first, ratio, kept).min(0.5 * h);
    if last < 0.2 * above {
        let fix = if plan.prism_layers.is_auto() { "use a smaller base size" } else { "let FluidCraft choose the layer count (0)" };
        warnings.push(format!("the last prism layer ({}) is {:.0} times thinner than the wall cell above it ({}): {fix}, or use a larger target y⁺ with wall functions", m(last), above / last, m(above)));
    }
    warnings.extend(bare_told(&r, "sharp edges, thin parts"));
    Ok((grown, r))
}

/// The quality summary of any polyhedral mesh.
pub fn summary(mesh: &PolyMesh) -> QualitySummary {
    QualitySummary::of(fluidcraft_mesh::quality::check(mesh))
}

/// Opt-in spacing correction before allocating fields. Supply all layered
/// patches. Works directly on adaptive meshes or after `refine_core`.
/// Coordinates and both reports change together, without renumbering cells.
pub fn balance_core(
    mesh: &mut AutoMesh,
    walls: &[String],
    sweeps: usize,
) -> Result<fluidcraft_mesh::optimise::transition::Report, String> {
    let stats = fluidcraft_mesh::optimise::transition::handoff::balance(
        &mut mesh.mesh, walls, &mut mesh.layers, sweeps,
    )?;
    if stats.moves > 0 {
        mesh.quality = summary(&mesh.mesh);
    }
    Ok(stats)
}

/// Experimental post-process before field allocation. Supply all layered
/// patch names. The normal generator and its defaults never invoke this.
/// Commit both stages and their updated report together or keep the input.
pub fn refine_core(
    mesh: &mut AutoMesh,
    walls: &[String],
    sweeps: usize,
) -> Result<fluidcraft_mesh::optimise::transition::handoff::sizing::Refinement, String> {
    use fluidcraft_mesh::optimise::transition::handoff::{grade, sizing};
    let mut trial = mesh.mesh.clone();
    let mut layers = mesh.layers.clone();
    let stats = sizing::refine(&mut trial, walls, &mut layers)?;
    if stats.accepted == 0 {
        return Ok(stats);
    }
    grade(&mut trial, walls, &mut layers, sweeps)?;
    let quality = summary(&trial);
    let before = fluidcraft_mesh::quality::check(&mesh.mesh);
    // The sum of the cell volumes is no test here: a cell with warped faces gets its volume by another rule once it is thin
    // (see `handoff/balance.rs`), while the space the cells fill stays the same.
    if quality.max_non_orthogonality > before.max_non_orthogonality + 1e-9
        || quality.max_skewness > before.max_skewness + 1e-12
    {
        return Err("core sizing would worsen peak quality".into());
    }
    let candidate = AutoMesh {
        mesh: trial,
        layers,
        quality,
        warnings: mesh.warnings.clone(),
        snap: mesh.snap.clone(),
        adaptation: mesh.adaptation,
    };
    adaptive::accept(&candidate)?;
    *mesh = candidate;
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::setup::{MeshLength, WakeRefinement};
    use fluidcraft_mesh::geom::{norm, sub};

    #[test]
    fn a_few_faces_of_many_are_not_told_as_none() {
        assert_eq!([share(1, 2667), share(27, 2667), share(320, 2667), share(0, 2667), share(5, 5)], ["under 1%", "1%", "12%", "0%", "100%"]);
        assert_eq!(bad_cells_told(1, None), "1 cell has a face above 70° non-orthogonality or no volume");
        assert!(bad_cells_told(29, Some(78.4)).starts_with("29 cells have a face above 70°") && bad_cells_told(29, Some(78.4)).contains("up to 78° there"));
    }

    fn cube(lo: V3, hi: V3) -> Vec<[V3; 3]> {
        let c = |i: usize| {
            [
                if i & 1 > 0 { hi[0] } else { lo[0] },
                if i & 2 > 0 { hi[1] } else { lo[1] },
                if i & 4 > 0 { hi[2] } else { lo[2] },
            ]
        };
        let quads = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        quads
            .iter()
            .flat_map(|q| [[c(q[0]), c(q[1]), c(q[2])], [c(q[0]), c(q[2]), c(q[3])]])
            .collect()
    }

    fn domain() -> Domain {
        Domain::automatic()
    }

    /// Whatever count of layers is asked for, the stack is a fair part of the wall cell. Five of them from y⁺ = 1 were 0.2 mm high under
    /// the 50 mm cells of a car, and the wall had a third of its friction. What the user or the physics hold stays, with a warning.
    #[test]
    fn a_count_of_layers_does_not_lie_flat_under_the_wall_cells() {
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [4.0, 1.8, 1.4]))];
        let flow = Flow { speed: 30.0, nu: 1.46e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        let auto = AutoMeshControls::default();
        let made = |count: usize, controls: &AutoMeshControls, flow: Flow| {
            let p = plan_with(&parts, &domain(), 0.8, count, controls, flow).unwrap();
            let stack = stack(p.first_layer.value, p.prism_ratio.value, p.prism_layers.value);
            (p.y_plus.value, stack / (p.surface_size.value - stack), p.warnings().join("\n"))
        };
        for count in 1..=20 {
            let (y_plus, share, told) = made(count, &auto, flow);
            assert!((30.0..=300.0).contains(&y_plus) || (count > 15 && y_plus == 1.0), "{count} layers: y⁺ = {y_plus}");
            assert!(share > if count < 4 { 0.08 } else { 0.8 }, "{count} layers fill {share} of the cell over them");
            assert!(told.contains("wall functions") == (y_plus > 1.0) && !told.contains("friction"), "{count}: {told}");
        }
        // more than one count fills the cell from y⁺ = 30: at a ratio below the steepest, as the automatic count does
        assert_eq!(made(12, &auto, flow).0, 30.0);
        // the target of wall functions is where they begin
        assert_eq!((made(12, &auto, Flow { y_plus: 50.0, ..flow }).0, made(1, &auto, Flow { y_plus: 50.0, ..flow }).0), (50.0, 300.0));
        for (controls, flow) in [
            (AutoMeshControls { y_plus: Some(1.0), ..auto.clone() }, flow),
            (AutoMeshControls { first_layer: Some(1.3e-5), ..auto.clone() }, flow),
            (auto.clone(), Flow { resolve_wall: true, ..flow }),
        ] {
            let (y_plus, share, told) = made(5, &controls, flow);
            assert!((y_plus - 1.0).abs() < 0.03 && share < 0.005 && told.contains("a factor of four"), "{y_plus}, {share}: {told}");
        }
    }

    /// The domain is rarely a whole number of base sizes long. Its cells are a little smaller than
    /// asked for then, not half of it, and hardly change from one version of a part to the next.
    #[test]
    fn cells_are_hardly_smaller_than_asked_for() {
        let flow = Flow { speed: 30.0, nu: 1.46e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        for width in [0.2, 1.0, 1.4, 1.8, 2.2, 2.6, 4.0] {
            let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [4.0, width, 1.4]))];
            let p = plan(&parts, &domain(), 0.0, 5, flow).unwrap();
            for asked in [p.base_size.value, p.wake_size.value, p.surface_size.value] {
                let cell = p.grid().cell_size(asked);
                assert!(cell.iter().all(|c| *c <= asked * (1.0 + 1e-9) && *c > 0.9 * asked), "{width} m wide: {cell:?} for {asked}");
            }
        }
    }

    #[test]
    fn plan_explains_its_sizes() {
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [4.0, 1.8, 1.4]))];
        let p = plan(
            &parts,
            &domain(),
            0.0,
            5,
            Flow {
                speed: 30.0,
                nu: 1.46e-5,
                y_plus: 1.0,
                resolve_wall: false,
                inviscid: false,
            },
        )
        .unwrap();
        assert_eq!(p.body_length, 4.0);
        assert!((p.base_size.value - 0.8).abs() < 1e-12 && p.base_size.is_auto());
        assert!((p.surface_size.value - 0.8 / 16.0).abs() < 1e-12);
        assert_eq!(p.min, [-8.0, -8.0, -8.0]);
        assert_eq!(p.max, [28.0, 9.8, 9.4]);
        // Re = 8.2e6: Cf = 2.68e-3, u_tau = 1.10 m/s, y = 13 µm
        let y = p.wall_distance(1.0);
        assert!(y > 1.0e-5 && y < 1.6e-5, "{y}");
        assert!((p.first_layer.value - y * p.y_plus.value).abs() < 1e-9 * p.first_layer.value);
        assert!(p.first_layer.explain("first layer").contains("y⁺ = 12"), "{}", p.first_layer.explain("first layer"));
        let user = plan(
            &parts,
            &domain(),
            0.5,
            0,
            Flow {
                speed: 30.0,
                nu: 1.46e-5,
                y_plus: 1.0,
                resolve_wall: false,
                inviscid: false,
            },
        )
        .unwrap();
        assert!(!user.base_size.is_auto());
        // layers chosen: 13 µm cannot grow to fill 0.45 of a 31 mm wall cell in 12 layers, so the
        // first layer moves to y⁺ = 30 (0.40 mm), and 11 layers fill the 14 mm exactly
        assert!(
            user.prism_layers.is_auto() && user.prism_layers.value == 11,
            "{:?}",
            user.prism_layers
        );
        assert_eq!(user.y_plus.value, 30.0);
        let filled = stack(user.first_layer.value, user.prism_ratio.value, 11);
        assert!((filled - 0.45 * 0.03125).abs() < 1e-6, "{filled}");
        assert!(
            user.warnings().iter().any(|w| w.contains("wall functions")),
            "{:?}",
            user.warnings()
        );
        // the transition model cannot use wall functions: y⁺ = 1 stays, and 16 layers (at a
        // ratio just under 1.5) fill the stack instead
        let resolved = plan(
            &parts,
            &domain(),
            0.5,
            0,
            Flow {
                speed: 30.0,
                nu: 1.46e-5,
                y_plus: 1.0,
                resolve_wall: true,
                inviscid: false,
            },
        )
        .unwrap();
        assert_eq!((resolved.y_plus.value, resolved.first_layer.value), (1.0, resolved.wall_distance(1.0)));
        assert_eq!(resolved.prism_layers.value, 16, "{:?}", resolved.prism_layers);
        assert!(resolved.prism_layers.explain("layers").contains("no wall functions"));
        let filled = stack(resolved.first_layer.value, resolved.prism_ratio.value, 16);
        assert!((filled - 0.45 * 0.03125).abs() < 1e-6, "{filled}");
        assert!(resolved.prism_ratio.value <= 1.5 && resolved.warnings().is_empty());
        // a given count fills the wall cell too: 5 layers at the largest ratio do from y⁺ = 128
        let filled = stack(p.first_layer.value, p.prism_ratio.value, 5);
        assert!((filled - 0.45 * 0.05).abs() < 1e-6, "{filled}");
        assert_eq!((p.prism_layers.value, p.y_plus.value.round(), (1e6 * p.prism_ratio.value).round()), (5, 128.0, 1.5e6));
        // a slow 1 m part: y⁺ = 1 is 0.29 mm, and the layers fill 0.45 of the 12.5 mm wall cell
        let ball = vec![("Part/surface".to_string(), cube([0.0; 3], [1.0, 1.0, 1.0]))];
        let slow = plan(
            &ball,
            &domain(),
            0.0,
            0,
            Flow {
                speed: 1.0,
                nu: 1.5e-5,
                y_plus: 1.0,
                resolve_wall: false,
                inviscid: false,
            },
        )
        .unwrap();
        assert_eq!(slow.y_plus.value, 1.0);
        let n = slow.prism_layers.value;
        assert!(
            (2..=12).contains(&n) && slow.prism_ratio.value <= 1.25,
            "{n} {}",
            slow.prism_ratio.value
        );
        assert!((stack(slow.first_layer.value, slow.prism_ratio.value, n) - 0.45 * 0.0125).abs() < 1e-6);
        assert!(slow.warnings().is_empty(), "{:?}", slow.warnings());
    }

    fn air() -> Flow {
        Flow {
            speed: 30.0,
            nu: 1.46e-5,
            y_plus: 1.0,
            resolve_wall: false,
            inviscid: false,
        }
    }

    #[test]
    fn the_automatic_wake_refinement_is_the_box_it_always_was() {
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [4.0, 1.8, 1.4]))];
        let p = plan(&parts, &domain(), 0.0, 5, air()).unwrap();
        let w = &p.wake;
        assert!(w.on.is_auto() && w.direction.is_auto() && w.length.is_auto() && w.spread_angle.is_auto());
        assert_eq!((w.on.value, w.direction.value, w.length.value, w.spread_angle.value), (true, AxisDirection::PlusX, 2.0, 0.0));
        // from the middle of the part to two body lengths past its +X end, the cross-section
        // grown by a tenth of the body length all round: the old box, to the last bit
        let (lo, hi, l) = ([0.0f64; 3], [4.0f64, 1.8, 1.4], p.body_length);
        let pad = 0.1 * l;
        let old = (
            [lo[0] + 0.5 * 4.0, (lo[1] - pad).max(p.min[1]), (lo[2] - pad).max(p.min[2])],
            [(hi[0] + 2.0 * l).min(p.max[0]), (hi[1] + pad).min(p.max[1]), (hi[2] + pad).min(p.max[2])],
        );
        assert_eq!(p.wake_boxes(), vec![old]);
        assert_eq!(p.wake_box(), Some(old));
        let s = p.spec();
        assert_eq!(s.boxes.iter().filter(|b| b.min == old.0 && b.max == old.1 && b.size == p.wake_size.value).count(), 1);
        // a flow along −Z turns an automatic wake that way; one you set stays
        let mut down = p.clone();
        down.flow_along([0.1, 0.0, -2.0]);
        assert_eq!(down.wake.direction.value, AxisDirection::MinusZ);
        assert!(down.wake.direction.is_auto() && down.wake.direction.explain("wake direction").contains("flow direction"));
        let (a, b) = down.wake_boxes()[0];
        assert_eq!((a[2], b[2]), ((lo[2] - 2.0 * l).max(p.min[2]), 0.7));
    }

    #[test]
    fn a_wake_refinement_can_be_switched_off_turned_lengthened_and_widened() {
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [4.0, 1.8, 1.4]))];
        let with = |wake: WakeRefinement| {
            let c = AutoMeshControls { wake, ..Default::default() };
            plan_with(&parts, &domain(), 0.0, 5, &c, air()).unwrap()
        };
        let auto = with(WakeRefinement::default());
        // off: no boxes, and a wake cell size of yours warns of nothing
        let off = with(WakeRefinement { off: true, ..Default::default() });
        assert!(!off.wake.on.value && !off.wake.on.is_auto());
        assert!(off.wake_boxes().is_empty() && off.wake_box().is_none());
        assert_eq!(off.spec().boxes.len() + 1, auto.spec().boxes.len());
        let mut coarse = off.clone();
        coarse.wake_size = Resolved::user(5.0);
        assert!(!coarse.warnings().iter().any(|w| w.contains("wake")), "{:?}", coarse.warnings());
        let mut on = auto.clone();
        on.wake_size = Resolved::user(5.0);
        assert!(on.warnings().iter().any(|w| w.contains("wake cell size")), "{:?}", on.warnings());
        // along −Y for three part lengths: from the middle of the part to its −Y side and 12 m
        // past it, as far as the fluid box goes
        let y = with(WakeRefinement { direction: Some(AxisDirection::MinusY), length: Some(3.0), ..Default::default() });
        assert!(!y.wake.direction.is_auto());
        let mut turned = y.clone();
        turned.flow_along([1.0, 0.0, 0.0]);
        assert_eq!(turned.wake.direction.value, AxisDirection::MinusY, "a direction you set stays");
        let b = y.wake_boxes();
        assert_eq!(b.len(), 1);
        let pad = 0.1 * y.body_length;
        assert_eq!(b[0].0, [-pad, (0.0f64 - 12.0).max(y.min[1]), -pad]);
        assert_eq!(b[0].1, [4.0 + pad, 0.9, 1.4 + pad]);
        // a spread angle: a stack of boxes along the wake, each wider than the one before and
        // joined to it, the last as wide as the wake at its far end
        let wide = with(WakeRefinement { spread_angle: Some(10.0), ..Default::default() });
        let b = wide.wake_boxes();
        assert!(b.len() >= 2 && b.len() <= 12, "{b:?}");
        assert_eq!(b[0].0[0], 2.0);
        assert!((b[b.len() - 1].1[0] - 12.0).abs() < 1e-12);
        for k in 1..b.len() {
            assert_eq!(b[k].0[0], b[k - 1].1[0], "joined");
            assert!(b[k].0[1] < b[k - 1].0[1] && b[k].1[2] > b[k - 1].1[2], "wider: {b:?}");
        }
        let grow = pad + 8.0 * 10f64.to_radians().tan();
        assert!((b[b.len() - 1].1[1] - (1.8 + grow)).abs() < 1e-9);
        for (lo, hi) in &b {
            assert!((0..3).all(|a| lo[a] >= wide.min[a] && hi[a] <= wide.max[a]));
        }
        assert_eq!(wide.spec().boxes.len(), auto.spec().boxes.len() - 1 + b.len());
    }

    #[test]
    fn adaptive_box_keeps_its_wall_without_requesting_layers_and_honours_cancellation() {
        use std::sync::atomic::AtomicBool;
        let parts = vec![("Box/surface".to_string(), cube([0.0; 3], [1.0; 3]))];
        let controls = AutoMeshControls {
            adaptive_quality: true,
            no_prism_layers: true,
            surface_size: Some(fluidcraft_case::setup::MeshLength::Metres(0.125)),
            ..Default::default()
        };
        let p = plan_with(&parts, &domain(), 0.5, 0, &controls, air()).unwrap();
        let a = generate(&p).unwrap();
        assert!(a.adaptation.is_some());
        assert!(a.mesh.patch("Box/surface").is_some_and(|p| p.len > 0));
        assert_eq!(a.layers.prism_cells, 0);
        assert!(fluidcraft_mesh::quality::audit::inspect(&a.mesh).valid());
        let stop = AtomicBool::new(true);
        let cancelled = Progress::new(&|_, _| {}, &stop);
        assert_eq!(generate_with(&p, &cancelled).unwrap_err(), MeshError::Cancelled.to_string());
    }

    #[test]
    fn adaptive_rejects_a_volume_jump_without_dropping_the_requested_stack() {
        let parts = vec![("Box/surface".to_string(), cube([0.0; 3], [1.0; 3]))];
        let controls = AutoMeshControls {
            adaptive_quality: true,
            first_layer: Some(0.0001),
            surface_size: Some(fluidcraft_case::setup::MeshLength::Metres(0.125)),
            ..Default::default()
        };
        let p = plan_with(&parts, &domain(), 0.5, 1, &controls, air()).unwrap();
        let mut attempts = 0;
        let mut tree: Option<PolyMesh> = None;
        let err = generate_observed(&p, &Progress::NONE, |stage, m| {
            if stage == TrimmedStage::Octree {
                attempts += 1;
                if let Some(old) = &tree {
                    assert_eq!(old.points(), m.points());
                    assert_eq!(old.cell_centres(), m.cell_centres());
                    assert_eq!(old.cell_volumes(), m.cell_volumes());
                    assert!(old.faces().eq(m.faces()) && old.patches() == m.patches());
                } else {
                    tree = Some(m.clone());
                }
            }
        }).unwrap_err();
        assert_eq!(attempts, 3);
        assert!(err.contains("volume jumps"), "{err}");
    }

    #[test]
    fn box_part_meshes_cleanly() {
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [1.0, 0.4, 0.4]))];
        let p = plan(
            &parts,
            &domain(),
            0.0,
            5,
            Flow {
                speed: 10.0,
                nu: 1.5e-5,
                y_plus: 1.0,
                resolve_wall: false,
                inviscid: false,
            },
        )
        .unwrap();
        let a = generate(&p).unwrap();
        let q = &a.quality;
        assert!(q.cells > 5_000 && q.cells < 400_000, "{q:?}");
        assert!(q.min_volume > 0.0 && q.bad_cells == 0, "{q:?}");
        assert!(a.mesh.patch("Part/surface").is_some_and(|p| p.len > 0));
        for s in fluidcraft_case::setup::DOMAIN_SURFACES {
            assert!(a.mesh.patch(s).is_some(), "{s}");
        }
        // five prism layers on every wall face; at y⁺ = 1 the last is far thinner than the cell
        let wall = a.mesh.patch("Part/surface").unwrap().len;
        assert_eq!(a.layers.prism_cells, 5 * wall, "{:?}", a.layers);
        assert!(
            a.warnings.iter().any(|w| w.contains("less than 20% as thick as the wall cell")),
            "{:?}",
            a.warnings
        );
        assert!(a.snap.snapped > 0, "{:?}", a.snap);
        // the cube is cut out
        let fluid = (p.max[0] - p.min[0]) * (p.max[1] - p.min[1]) * (p.max[2] - p.min[2]) - 0.16;
        assert!((a.mesh.volume() - fluid).abs() < 0.05, "{} vs {fluid}", a.mesh.volume());
    }

    /// What is thinner than the cells both ways, as a mast is, is not in the mesh, and the flow goes
    /// through it: an error when that is all there is, else a warning that names it and the size that
    /// has it in. A plate as thin is in the mesh.
    #[test]
    fn a_part_thinner_than_the_cells_is_told() {
        let flow = Flow { speed: 10.0, nu: 1.5e-5, y_plus: 30.0, resolve_wall: false, inviscid: true };
        // (the cells are given: by themselves they are smaller on a mast that stands alone)
        let controls = AutoMeshControls { surface_size: Some(fluidcraft_case::setup::MeshLength::Metres(0.0625)), curvature: Some(0.0), ..Default::default() };
        let made = |parts: &[(String, Vec<[V3; 3]>)]| generate(&plan_with(parts, &domain(), 0.5, 0, &controls, flow).unwrap());
        let told = |m: &AutoMesh| m.warnings.iter().any(|w| w.contains("the mesh ("));
        let mast = |half: f64| ("Mast".to_string(), cube([0.5 - half, 0.5 - half, 1.0], [0.5 + half, 0.5 + half, 2.0]));
        let e = made(&[mast(0.0015)]).err().unwrap_or_default();
        assert!(e.contains("Mast is not in the mesh") && e.contains("3.00 mm thick") && e.contains("size of 1.50 mm or less"), "{e}");

        // 3 mm in cells of 62 mm: both its sides and its edges are there, and nothing else is taken out
        let plate = made(&[("Plate/front".to_string(), cube([0.1; 3], [0.103, 1.1, 1.1]))]).unwrap();
        assert!(!told(&plate), "{:?}", plate.warnings);
        let area: f64 = plate.mesh.patch("Plate/front").unwrap().faces().map(|f| norm(plate.mesh.face_areas()[f])).sum();
        assert!((area - 2.0).abs() < 0.05, "{area} m² for the two sides of a square metre");

        let body = ("Box".to_string(), cube([0.0; 3], [1.0; 3]));
        let thin = made(&[body.clone(), mast(0.005)]).unwrap();
        assert!(thin.warnings[0].contains("Mast is not in the mesh"), "{:?}", thin.warnings);
        assert!(told(&thin), "{:?}", thin.warnings);
        // four cells across it: nothing to say, nor for a box alone
        for parts in [vec![body.clone(), mast(0.0625)], vec![body]] {
            let whole = made(&parts).unwrap();
            assert!(!told(&whole), "{:?}", whole.warnings);
        }
    }

    #[test]
    fn far_too_many_prism_layers_are_refused() {
        let flow = Flow { speed: 10.0, nu: 1.5e-5, y_plus: 30.0, resolve_wall: false, inviscid: false };
        let parts = [("Box".to_string(), cube([0.0; 3], [1.0; 3]))];
        assert_eq!(plan(&parts, &domain(), 0.5, 200, flow).unwrap().prism_layers.value, 200);
        let e = plan(&parts, &domain(), 0.5, usize::MAX, flow).err().unwrap_or_default();
        assert!(e.contains("at most 200 prism layers"), "{e}");
    }

    #[test]
    fn the_cell_limits_follow_what_each_mesher_makes_of_a_cube() {
        assert_eq!(cell_limit(Mesher::Trimmed), 20_000_000);
        let (tet, poly) = (cell_limit(Mesher::Tet), cell_limit(Mesher::Polyhedral));
        assert!((19_000_000..20_000_000).contains(&tet) && (3_400_000..3_700_000).contains(&poly), "{tet} {poly}");
        // the dual is made of the tetrahedra: one cap on the cubes holds for both
        assert_eq!(cube_limit(Mesher::Tet), cube_limit(Mesher::Polyhedral));
        assert_eq!(cube_limit(Mesher::Trimmed), 20_000_000);
    }

    #[test]
    fn tetrahedral_and_polyhedral_meshers_cut_the_part_out_of_the_same_octree() {
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [1.0, 0.4, 0.4]))];
        let flow = Flow { speed: 10.0, nu: 1.5e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        let make = |m: Mesher, layers: usize| {
            let c = AutoMeshControls { mesher: m, ..Default::default() };
            let p = plan_with(&parts, &domain(), 1.0, layers, &c, flow).unwrap();
            let fluid = (p.max[0] - p.min[0]) * (p.max[1] - p.min[1]) * (p.max[2] - p.min[2]) - 0.16;
            (generate(&p).unwrap(), fluid)
        };
        let (trimmed, _) = make(Mesher::Trimmed, 0);
        let (poly, fluid) = make(Mesher::Polyhedral, 3);
        let (tet, _) = make(Mesher::Tet, 3);
        for (name, a) in [("polyhedral", &poly), ("tet", &tet)] {
            assert!((a.mesh.volume() - fluid).abs() < 0.05, "{name}: {} vs {fluid}", a.mesh.volume());
            assert!(a.quality.min_volume > 0.0, "{name}: {:?}", a.quality);
            assert!(a.mesh.patch("Part/surface").is_some_and(|p| p.len > 0), "{name}");
            for s in fluidcraft_case::setup::DOMAIN_SURFACES {
                assert!(a.mesh.patch(s).is_some(), "{name} {s}");
            }
        }
        // the same octree: a polyhedral mesh has two cells where the trimmed one has one (the dual
        // has a cell at the centre of every cube and one at a corner), and a tetrahedral one 12
        let ratio = poly.quality.cells as f64 / trimmed.quality.cells as f64;
        assert!(ratio > 1.3 && ratio < 3.5, "{ratio}: {} polyhedra against {} hexahedra", poly.quality.cells, trimmed.quality.cells);
        let faces = |a: &AutoMesh| {
            let h = a.mesh.face_count_histogram();
            h.iter().map(|x| x.0 * x.1).sum::<usize>() as f64 / h.iter().map(|x| x.1).sum::<usize>() as f64
        };
        // tetrahedra with prisms (three-sided, five faces) on the wall
        assert!(faces(&poly) > 10.0, "{}", faces(&poly));
        let hist = tet.mesh.face_count_histogram();
        assert!(hist.iter().all(|&(f, _)| f == 4 || f == 5), "{hist:?}");
        // the solver's rule for a mesh of polyhedra (no extra pressure pass) takes the dual and nothing else
        let per_cell = |a: &AutoMesh| crate::FvMesh::new(a.mesh.clone()).faces_per_cell();
        assert!(
            per_cell(&poly) > 8.0 && per_cell(&trimmed) < 8.0 && per_cell(&tet) < 8.0,
            "{} {} {}",
            per_cell(&poly),
            per_cell(&trimmed),
            per_cell(&tet)
        );
        // prism layers stand on the walls of both: a stack of three on nearly every wall face (not
        // where a prism would fold, at the box's edges), the mesh's volume unchanged
        for (name, a) in [("polyhedral", &poly), ("tet", &tet)] {
            let walls = a.layers.unlayered_faces + a.layers.prism_cells / a.layers.layers.max(1);
            assert!(a.layers.layers == 3 && a.layers.prism_cells > 0 && a.layers.unlayered_faces * 4 < walls, "{name}: {:?}", a.layers);
            assert!(!a.warnings.iter().any(|w| w.contains("NO PRISM LAYERS") || w.contains("not made")), "{name}: {:?}", a.warnings);
        }
    }

    /// A ball has no sharp edge, so both cut meshers stand a whole stack under every wall face of
    /// it. The stack fills 0.45 of the wall cell, more than the cut's own wall cell has room for
    /// (a polyhedral wall cell is the dual of one wall point), so a whole stack means the layers
    /// were extruded from an inflated surface and not squeezed into the cut mesh.
    #[test]
    fn a_ball_gets_whole_prism_layers_under_the_cut_meshers() {
        let (c, r) = ([0.5; 3], 0.5);
        let ball = fluidcraft_mesh::implicit::triangulate(&|p| norm(sub(p, c)) - r, c.map(|v| v - 1.2 * r), c.map(|v| v + 1.2 * r), 0.04);
        let parts = vec![("Part/surface".to_string(), ball)];
        let flow = Flow { speed: 10.0, nu: 1.5e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        for (name, mesher) in [("tet", Mesher::Tet), ("polyhedral", Mesher::Polyhedral)] {
            let controls = AutoMeshControls { mesher, ..Default::default() };
            let p = plan_with(&parts, &domain(), 1.0, 0, &controls, flow).unwrap();
            let fluid = (p.max[0] - p.min[0]) * (p.max[1] - p.min[1]) * (p.max[2] - p.min[2]) - 4.0 / 3.0 * std::f64::consts::PI * r * r * r;
            let a = generate(&p).unwrap();
            println!("{name}: stack {} m of {} layers (first {}, ratio {}), wall cell {} m; {} cells, bad {}; {:?}; {:?}", p.total_thickness.value, p.prism_layers.value, p.first_layer.value, p.prism_ratio.value, p.surface_size.value, a.quality.cells, a.quality.bad_cells, a.layers, a.warnings);
            let walls = a.mesh.patch("Part/surface").map_or(0, |w| w.len);
            assert!(walls > 0 && a.layers.layers == p.prism_layers.value, "{name}: {:?}", a.layers);
            // a stack under every wall face of the ball (the bottom faces of the first layer), none thinned
            assert_eq!(a.layers.prism_cells, a.layers.layers * walls, "{name}: {:?}", a.layers);
            assert_eq!((a.layers.unlayered_faces, a.layers.thin_faces, a.layers.thinned_points), (0, 0, 0), "{name}: {:?}", a.layers);
            assert!(a.layers.min_share > 0.9, "{name}: {:?}", a.layers);
            assert_eq!(a.quality.bad_cells, 0, "{name}: {:?}", a.quality);
            assert!((a.mesh.volume() - fluid).abs() < 0.01 * fluid, "{name}: {} vs {fluid}", a.mesh.volume());
            assert!(!a.warnings.iter().any(|w| w.contains("NO PRISM LAYERS") || w.contains("not made") || w.contains("no prism layers")), "{name}: {:?}", a.warnings);
        }
    }

    /// A part whose layers are switched off gets none, and it is an obstacle to the stack of the
    /// part next to it: two balls with a gap between them less than twice as wide as the stack is thick.
    #[test]
    fn a_part_without_layers_is_an_obstacle_to_the_stack_of_the_part_next_to_it() {
        use fluidcraft_case::setup::{SurfaceControl, SurfaceLayers};
        let ball = |c: V3| fluidcraft_mesh::implicit::triangulate(&|p| norm(sub(p, c)) - 0.5, c.map(|v| v - 0.6), c.map(|v| v + 0.6), 0.04);
        let (gap, metres) = (0.2, |x: f64| Some(fluidcraft_case::setup::MeshLength::Metres(x)));
        let parts = vec![("A/surface".to_string(), ball([0.5; 3])), ("B/surface".to_string(), ball([1.5 + gap, 0.5, 0.5]))];
        let flow = Flow { speed: 10.0, nu: 1.5e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        let off = SurfaceControl { name: "B".into(), surfaces: vec!["B/*".into()], size: None, prism_layers: SurfaceLayers::Off };
        // (two cells between the stack and B: where the cut closes a gap narrower than a cell, no stack stands on an inflated
        // surface, and the layers are fitted into the cells there are)
        let controls = AutoMeshControls { mesher: Mesher::Tet, surfaces: vec![off], surface_size: metres(0.0625), total_thickness: metres(0.1125), ..Default::default() };
        let room = Domain::part_lengths([2.0, 6.0, 2.0, 2.0, 2.0, 2.0]);
        let made = |parts: &[(String, Vec<[V3; 3]>)]| {
            let p = plan_with(parts, &room, 2.0, 0, &controls, flow).unwrap();
            let a = generate(&p).unwrap();
            (p, a)
        };
        let (p, a) = made(&parts);
        let (walls_a, walls_b) = (a.mesh.patch("A/surface").unwrap().len, a.mesh.patch("B/surface").unwrap().len);
        println!("stack {} m of {} layers; wall faces A {walls_a}, B {walls_b}; {} cells, bad {}; {:?}; {:?}", p.total_thickness.value, p.prism_layers.value, a.quality.cells, a.quality.bad_cells, a.layers, a.warnings);
        // every prism stands under a wall face of A: none under B's
        assert!(!p.surfaces[1].layers && a.layers.layers == p.prism_layers.value, "{:?}", a.layers);
        let stacks = a.layers.prism_cells / a.layers.layers;
        assert!(stacks > 0 && stacks + a.layers.unlayered_faces <= walls_a, "{stacks} stacks and {} bare faces under {walls_a} wall faces of A", a.layers.unlayered_faces);
        assert!(a.layers.unlayered_faces * 33 <= walls_a, "{:?}", a.layers);
        assert_eq!(a.quality.bad_cells, 0, "{:?}", a.quality);
        // where the balls face each other the stack takes 0.4 of the way to B's wall; without B it is whole
        let share = 0.4 * gap / p.total_thickness.value;
        assert!(a.layers.thinned_points > 0 && (a.layers.min_share - share).abs() < 0.02, "{share}: {:?}", a.layers);
        let (_, alone) = made(&parts[..1]);
        assert!(alone.layers.min_share > 0.9, "{:?}", alone.layers);
    }

    #[test]
    fn inviscid_flow_gets_no_prism_layers() {
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [1.0, 0.4, 0.4]))];
        let flow = Flow {
            speed: 1000.0,
            nu: 1.5e-5,
            y_plus: 1.0,
            resolve_wall: false,
            inviscid: true,
        };
        let p = plan(&parts, &domain(), 0.0, 0, flow).unwrap();
        assert!(p.prism_layers.is_auto() && p.prism_layers.value == 0, "{:?}", p.prism_layers);
        assert!(p.prism_layers.explain("layers").contains("inviscid"), "{}", p.prism_layers.explain("layers"));
        let a = generate(&p).unwrap();
        assert_eq!(a.layers.prism_cells, 0, "{:?}", a.layers);
        assert!(a.quality.min_volume > 0.0, "{:?}", a.quality);
        // layers you ask for are made all the same
        let asked = plan(&parts, &domain(), 0.0, 3, flow).unwrap();
        assert!(!asked.prism_layers.is_auto() && asked.prism_layers.value == 3, "{:?}", asked.prism_layers);
    }

    #[test]
    fn the_fidelity_scales_every_automatic_size_and_leaves_yours() {
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [5.0, 1.8, 1.4]))];
        let flow = Flow { speed: 30.0, nu: 1.46e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        let at = |level: MeshLevel, base: f64| plan_with(&parts, &domain(), base, 0, &AutoMeshControls { level, ..Default::default() }, flow).unwrap();
        let (draft, standard, fine) = (at(MeshLevel::Draft, 0.0), at(MeshLevel::Standard, 0.0), at(MeshLevel::Final, 0.0));
        assert_eq!((draft.base_size.value, standard.base_size.value, fine.base_size.value), (2.0, 1.0, 0.5));
        assert_eq!((draft.surface_size.value, standard.surface_size.value, fine.surface_size.value), (0.125, 0.0625, 0.03125));
        assert_eq!((draft.wake_size.value, fine.wake_size.value), (0.5, 0.125));
        // the first layer is the wall treatment's, whatever the fidelity; the plan says why the base size is what it is
        assert_eq!((draft.y_plus.value, draft.first_layer.value), (fine.y_plus.value, fine.first_layer.value));
        assert!(draft.base_size.is_auto() && draft.base_size.explain("base size").contains("Draft"), "{}", draft.base_size.explain("base size"));
        // a base size you set is yours at any fidelity
        assert_eq!(at(MeshLevel::Final, 0.7).base_size, at(MeshLevel::Standard, 0.7).base_size);
        // the same plan asked for at another fidelity is the plan of that fidelity, from a base size you set too
        for from in [at(MeshLevel::Draft, 0.0), at(MeshLevel::Standard, 0.7)] {
            let p = from.at(MeshLevel::Final);
            assert_eq!(
                (&p.base_size, &p.surface_size, &p.wake_size, &p.first_layer, &p.prism_layers),
                (&fine.base_size, &fine.surface_size, &fine.wake_size, &fine.first_layer, &fine.prism_layers)
            );
        }
    }

    /// The cells of a long plate go by its thickness and not by its length alone, as far as they do not become more than on
    /// a cube of that length, and the plan says when they are too few.
    #[test]
    fn parts_that_are_thin_for_their_length_get_finer_cells() {
        use fluidcraft_case::setup::{MeshLength, SurfaceControl};
        let flow = Flow { speed: 30.0, nu: 1.46e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        let with = |size: V3, c: AutoMeshControls| plan_with(&[("Part/surface".to_string(), cube([0.0; 3], size))], &domain(), 0.0, 0, &c, flow).unwrap();
        let at = |level: MeshLevel| AutoMeshControls { level, ..Default::default() };
        let long = [1.0, 6.0, 0.08];
        let told = |p: &MeshPlan| p.warnings().iter().any(|w| w.contains("thin for their length"));

        // 73 mm thick on average: one of the usual cells of 75 mm, so they are halved once more at every fidelity
        let p = with(long, at(MeshLevel::Standard));
        let t = p.thin.unwrap();
        assert!((t.thickness - 0.96 / 13.12).abs() < 1e-12 && t.halved_more == 1 && t.needs == 0.0375, "{t:?}");
        assert_eq!((p.surface_size.value, p.curvature.value, p.min_surface_size.value), (0.0375, Some(12.0), 0.0375 / 4.0));
        let why = p.surface_size.explain("surface cell size");
        assert!(p.surface_size.is_auto() && why.contains("halved five times") && why.contains("mean thickness"), "{why}");
        assert!(!told(&p), "{:?}", p.warnings());
        assert_eq!(p.clone().at(MeshLevel::Final).surface_size.value, 0.01875);
        let draft = p.at(MeshLevel::Draft);
        assert!(draft.surface_size.value == 0.075 && told(&draft), "a Draft has one across: {:?}", draft.warnings());

        // a size you set is yours, and so is the refinement of curves: with 0 it is off
        let set = |c: AutoMeshControls| with(long, c);
        let coarse = set(AutoMeshControls { surface_size: Some(MeshLength::Metres(0.075)), curvature: Some(0.0), ..Default::default() });
        assert_eq!((coarse.surface_size.value, coarse.curvature.value, coarse.min_surface_size.value), (0.075, None, 0.075 / 8.0));
        assert!(told(&coarse) && !coarse.curvature.is_auto(), "{:?}", coarse.warnings());
        assert_eq!(set(AutoMeshControls { curvature: Some(20.0), ..Default::default() }).min_surface_size.value, 0.0375 / 8.0);
        // and cells of their own on the part's surfaces count
        let mine = SurfaceControl { name: "Wing".into(), surfaces: vec!["Part/*".into()], size: Some(MeshLength::Metres(0.02)), ..Default::default() };
        let fine = set(AutoMeshControls { surface_size: Some(MeshLength::Metres(0.075)), surfaces: vec![mine], ..Default::default() });
        assert!(fine.size_on_the_parts() == 0.02 && !told(&fine), "{:?}", fine.warnings());

        // a square plate has so much surface that finer cells are more than a cube has: it keeps its cells, and says so
        let p = with([1.0, 1.0, 0.01], at(MeshLevel::Standard));
        assert_eq!((p.surface_size.value, p.thin.unwrap().halved_more, p.thin.unwrap().needs), (0.0125, 0, 0.003125));
        assert!(told(&p), "{:?}", p.warnings());
        // a thick part is as it was
        let p = with([4.0, 1.8, 1.4], at(MeshLevel::Standard));
        assert_eq!((p.thin, p.surface_size.value, p.curvature.value, p.min_surface_size.value), (None, 0.05, None, 0.05 / 8.0));
    }

    #[test]
    fn controls_set_sizes_and_the_rest_follows() {
        use fluidcraft_case::setup::MeshLength;
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [4.0, 1.8, 1.4]))];
        let flow = Flow { speed: 30.0, nu: 1.46e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        let with = |c: &AutoMeshControls, base: f64, layers: usize| plan_with(&parts, &domain(), base, layers, c, flow);
        // nothing set: the plan of old cases, to the bit
        let auto = with(&AutoMeshControls::default(), 0.5, 0).unwrap();
        let old = plan(&parts, &domain(), 0.5, 0, flow).unwrap();
        assert_eq!(
            (auto.surface_size.clone(), auto.prism_layers.clone(), auto.first_layer.clone(), auto.prism_ratio.clone(), auto.y_plus.clone()),
            (old.surface_size, old.prism_layers, old.first_layer, old.prism_ratio, old.y_plus)
        );
        let t = auto.total_thickness.value;
        assert!(auto.total_thickness.is_auto() && (t - 0.45 * 0.03125).abs() < 1e-6, "{t}");
        // sizes as a share of the base size follow it; metres stay
        let c = AutoMeshControls { surface_size: Some(MeshLength::PercentOfBase(5.0)), wake_size: Some(MeshLength::Metres(0.1)), growth: Some(1.4), ..Default::default() };
        let p = with(&c, 0.5, 0).unwrap();
        assert_eq!((p.surface_size.value, p.wake_size.value, p.growth.value), (0.025, 0.1, 1.4));
        assert!(!p.surface_size.is_auto() && !p.wake_size.is_auto() && !p.growth.is_auto());
        assert_eq!(p.spec().buffer_layers, 2);
        let q = with(&c, 0.4, 0).unwrap();
        assert!((q.surface_size.value - 0.02).abs() < 1e-12 && q.wake_size.value == 0.1);
        // your stretching: the fewest layers that fill the stack at it, from a first layer that
        // makes it exactly
        let c = AutoMeshControls { prism_ratio: Some(1.3), y_plus: Some(30.0), ..Default::default() };
        let p = with(&c, 0.5, 0).unwrap();
        assert_eq!((p.prism_ratio.value, p.y_plus.value), (1.3, 30.0));
        assert!(p.prism_layers.is_auto() && p.prism_layers.explain("layers").contains("stretching you set"), "{:?}", p.prism_layers);
        let made = stack(p.first_layer.value, 1.3, p.prism_layers.value);
        assert!((made - 0.45 * 0.03125).abs() < 1e-6 * 0.45 && (p.total_thickness.value - made).abs() < 1e-12, "{made}");
        // a total thickness: the ratio follows, then the first layer when the ratio cannot
        let c = AutoMeshControls { total_thickness: Some(MeshLength::Metres(0.01)), ..Default::default() };
        let p = with(&c, 0.5, 6).unwrap();
        let made = stack(p.first_layer.value, p.prism_ratio.value, 6);
        assert!((made - 0.01).abs() < 1e-5 && !p.total_thickness.is_auto(), "{made} {:?}", p.first_layer);
        assert!(p.prism_ratio.is_auto() && p.prism_ratio.explain("ratio").contains("total thickness you set"));
        assert!(p.warnings().iter().all(|w| !w.contains("total thickness")), "{:?}", p.warnings());
        // a first layer of your own sets the y⁺; set it all and the total cannot be made
        let c = AutoMeshControls { first_layer: Some(1e-4), prism_ratio: Some(1.2), total_thickness: Some(MeshLength::PercentOfBase(10.0)), ..Default::default() };
        let p = with(&c, 0.5, 4).unwrap();
        assert_eq!(p.first_layer.value, 1e-4);
        assert!(p.y_plus.is_auto() && p.y_plus.value > 5.0 && p.y_plus.value < 10.0, "{:?}", p.y_plus);
        assert!(p.warnings().iter().any(|w| w.contains("not the total thickness you set (50.00 mm)")), "{:?}", p.warnings());
        assert!(p.warnings().iter().any(|w| w.contains("more than half the surface cell")), "{:?}", p.warnings());
        let c = AutoMeshControls { first_layer: Some(2e-3), prism_ratio: Some(1.5), ..Default::default() };
        let p = with(&c, 0.5, 6).unwrap();
        assert!(p.warnings().iter().any(|w| w.contains("(41.56 mm) are thicker than half the surface cell")), "{:?}", p.warnings());
        // no layers at all
        let c = AutoMeshControls { no_prism_layers: true, ..Default::default() };
        let p = with(&c, 0.5, 0).unwrap();
        assert!(!p.prism_layers.is_auto() && p.prism_layers.value == 0 && p.total_thickness.value == 0.0);
        // what cannot be made is refused with a reason
        let c = AutoMeshControls { growth: Some(3.0), ..Default::default() };
        assert!(with(&c, 0.5, 0).unwrap_err().contains("growth rate"));
        let c = AutoMeshControls { surface_size: Some(MeshLength::PercentOfBase(0.0)), ..Default::default() };
        assert!(with(&c, 0.5, 0).unwrap_err().contains("surface cell size"));
    }

    #[test]
    fn surface_controls_give_surfaces_their_own_size_and_layers() {
        use fluidcraft_case::setup::{MeshLength, SurfaceControl, SurfaceLayers};
        let parts = vec![("Box/surface".to_string(), cube([0.0; 3], [1.0, 0.4, 0.4])), ("Fin/surface".to_string(), cube([1.2, 0.1, 0.1], [1.4, 0.3, 0.3]))];
        let flow = Flow { speed: 10.0, nu: 1.5e-5, y_plus: 1.0, resolve_wall: false, inviscid: false };
        let control = |name: &str, surfaces: &[&str], size, prism_layers| SurfaceControl { name: name.into(), surfaces: surfaces.iter().map(|s| s.to_string()).collect(), size, prism_layers };
        let with = |surfaces: Vec<SurfaceControl>| plan_with(&parts, &domain(), 0.25, 2, &AutoMeshControls { surfaces, ..Default::default() }, flow);
        // the fin: coarser cells (a share of the base size) and no layers; a later control counts
        let p = with(vec![
            control("Fine", &["*"], Some(MeshLength::Metres(0.01)), SurfaceLayers::Same),
            control("Fin", &["Fin/*"], Some(MeshLength::PercentOfBase(12.5)), SurfaceLayers::Off),
        ])
        .unwrap();
        assert_eq!(p.surface_size.value, 0.015625);
        assert_eq!(p.surfaces, [SurfacePlan { size: 0.01, layers: true, controls: vec!["Fine".into()] }, SurfacePlan { size: 0.03125, layers: false, controls: vec!["Fin".into()] }]);
        assert_eq!(p.spec().surfaces.iter().map(|s| s.size).collect::<Vec<_>>(), [Some(0.01), Some(0.03125)]);
        // two layers from y⁺ = 1 would lie flat under the wall cells, so they start further out; the finer cells have less room for them
        let w = p.warnings();
        assert!(w.len() == 2 && w[0].contains("sized for y⁺ = 80, not 1: 2 layers") && w[1].contains("surface control \"Fine\": its cells (10.00 mm)"), "{w:?}");
        let a = generate(&p).unwrap();
        let (walls, fins) = (a.mesh.patch("Box/surface").unwrap().len, a.mesh.patch("Fin/surface").unwrap().len);
        // every wall face has its two layers, but the few at the box's edges that a flat triangular base cannot hold within 70°
        assert!(fins > 0 && a.layers.prism_cells * 50 >= 2 * walls * 49 && a.layers.unlayered_faces * 50 <= walls, "{walls} {fins} {:?}", a.layers);
        // what a control does not do: cover a surface, refine below the base size, keep layers whole
        let p = with(vec![
            control("Wing", &["Wing/*"], Some(MeshLength::Metres(0.01)), SurfaceLayers::Same),
            control("Empty", &[], None, SurfaceLayers::Off),
            control("Coarse", &["Fin/surface"], Some(MeshLength::Metres(0.5)), SurfaceLayers::Same),
        ])
        .unwrap();
        let w = p.warnings().join("\n");
        assert!(w.contains("\"Wing\" covers none of the parts' surfaces (they are named like Box/surface, Fin/surface)"), "{w}");
        assert!(w.contains("\"Empty\" covers no surfaces yet"), "{w}");
        assert!(w.contains("\"Coarse\" asks for 0.500 m cells, not below the base size (0.250 m)"), "{w}");
        let c = AutoMeshControls { first_layer: Some(2e-3), prism_ratio: Some(1.5), surfaces: vec![control("Tiny", &["Box/*"], Some(MeshLength::Metres(0.004)), SurfaceLayers::Same)], ..Default::default() };
        let w = plan_with(&parts, &domain(), 0.25, 2, &c, flow).unwrap().warnings().join("\n");
        assert!(w.contains("surface control \"Tiny\": its cells (4.00 mm) are less than twice as thick as the prism layers (5.00 mm)"), "{w}");
        // two controls of one name, or one with a size that is no size, cannot make a mesh
        let e = with(vec![control("A", &["*"], None, SurfaceLayers::Off), control("A", &["*"], None, SurfaceLayers::Off)]).unwrap_err();
        assert_eq!(e, "two surface controls are named \"A\"");
        let e = with(vec![control("A", &["*"], Some(MeshLength::Metres(-1.0)), SurfaceLayers::Same)]).unwrap_err();
        assert_eq!(e, "surface control \"A\": cell size: it must be above 0");
    }

    #[test]
    fn refinement_zones_make_cells_of_their_own_size() {
        // a ball ahead of the part and a box above it, where the surface and wake leave coarse cells
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [1.0, 0.4, 0.4]))];
        let flow = Flow {
            speed: 1000.0,
            nu: 1.5e-5,
            y_plus: 1.0,
            resolve_wall: false,
            inviscid: true,
        };
        let mut p = plan(&parts, &domain(), 0.25, 0, flow).unwrap();
        let ahead = [-1.2, 0.2, 0.2];
        let (lo, hi) = ([0.2, 0.0, 1.4], [0.8, 0.4, 1.8]);
        let in_ball = |c: V3| norm(sub(c, ahead)) < 0.2;
        let in_box = |c: V3| (0..3).all(|a| c[a] > lo[a] + 0.05 && c[a] < hi[a] - 0.05);
        // the largest cell (edge of a cube of its volume) whose centre lies in a zone
        let largest = |a: &AutoMesh, inside: &dyn Fn(V3) -> bool| {
            let m = &a.mesh;
            m.cell_centres().iter().zip(m.cell_volumes()).filter(|(c, _)| inside(**c)).map(|(_, v)| v.cbrt()).fold(0.0, f64::max)
        };
        let without = generate(&p).unwrap();
        assert!(largest(&without, &in_ball) > 0.1 && largest(&without, &in_box) > 0.1);
        p.zones = vec![
            MeshZone { name: "Ahead".into(), shape: ZoneShape::Sphere { centre: ahead, radius: 0.25 }, size: 0.04 },
            MeshZone { name: "Above".into(), shape: ZoneShape::Box { min: lo, max: hi }, size: 0.07 },
        ];
        // the base size halved until at most the size asked
        assert_eq!(p.zones[0].cell_size(0.25), 0.03125);
        assert_eq!(p.zones[1].cell_size(0.25), 0.0625);
        assert!(p.warnings().is_empty(), "{:?}", p.warnings());
        let with = generate(&p).unwrap();
        let (ball, slab) = (largest(&with, &in_ball), largest(&with, &in_box));
        assert!(ball > 0.0 && ball < 0.03125 * 1.001, "{ball}");
        assert!(slab > 0.0 && slab < 0.0625 * 1.001, "{slab}");
        assert!(with.quality.cells > without.quality.cells);
        // a cylinder is refined as one, not as its bounding box
        let disk = ZoneShape::Cylinder { centre: [-0.8, 0.2, 0.2], axis: [1.0, 1.0, 0.0], radius: 0.3, length: 0.1 };
        p.zones = vec![MeshZone { name: "Disk".into(), shape: disk, size: 0.04 }];
        let s = p.spec();
        assert_eq!(s.cylinders.len(), 1);
        assert_eq!((s.cylinders[0].radius, s.cylinders[0].length, s.cylinders[0].size), (0.3, 0.1, 0.04));
        assert!(s.boxes.iter().all(|b| b.size != 0.04), "no box for it");
        // a zone out of the fluid box, or one asking for cells no finer than the base size,
        // refines nothing and says so
        p.zones = vec![
            MeshZone { name: "Lost".into(), shape: ZoneShape::Sphere { centre: [50.0, 0.0, 0.0], radius: 1.0 }, size: 0.01 },
            MeshZone { name: "Coarse".into(), shape: ZoneShape::Box { min: lo, max: hi }, size: 0.5 },
        ];
        let w = p.warnings();
        assert!(w.iter().any(|w| w.contains("\"Lost\" lies outside the fluid box")), "{w:?}");
        assert!(w.iter().any(|w| w.contains("\"Coarse\" asks for")), "{w:?}");
    }

    #[test]
    fn physics_zones_ask_for_their_own_refinement() {
        use fluidcraft_case::setup::ZoneRefine;
        use fluidcraft_case::zones::PhysicsZone;
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [1.0, 0.4, 0.4]))];
        let flow = Flow { speed: 10.0, nu: 1.5e-5, y_plus: 1.0, resolve_wall: false, inviscid: true };
        let mut p = plan(&parts, &domain(), 0.25, 0, flow).unwrap();
        let zone = |name: &str, model: serde_json::Value, refine: ZoneRefine| -> PhysicsZone {
            let mut z: PhysicsZone = serde_json::from_value(serde_json::json!({"name": name, "shape": {"type": "cylinder", "centre": [-0.6, 0.2, 0.2], "axis": [1.0, 0.0, 0.0], "radius": 0.3, "length": 0.1}, "model": model})).unwrap();
            z.refine = refine;
            z
        };
        let disk = serde_json::json!({"type": "actuator_disk", "thrust": 10.0, "torque": 1.0});
        let porous = serde_json::json!({"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [10.0, 10.0, 10.0]});
        let rotor = serde_json::json!({"type": "rotating", "rpm": 300.0});
        let before = p.spec().cylinders.len();
        p.refine_physics_zones(&[
            zone("Prop", disk.clone(), ZoneRefine::Auto),
            zone("Filter", porous.clone(), ZoneRefine::Auto),
            zone("Rotor", rotor, ZoneRefine::Auto),
            zone("Off", disk.clone(), ZoneRefine::Off),
            zone("Bed", porous, ZoneRefine::Size(0.05)),
        ]);
        // a disk an eighth of the base size, a rotating frame a quarter, a porous medium only
        // when you give it a size; off is off
        let got: Vec<(&str, f64, bool)> = p.physics_zones.iter().map(|l| (l.zone.name.as_str(), l.size.value, l.size.is_auto())).collect();
        assert_eq!(got, [("Prop", 0.03125, true), ("Rotor", 0.0625, true), ("Bed", 0.05, false)]);
        assert_eq!(p.physics_zones[0].model, "Propeller disk");
        assert!(matches!(&p.physics_zones[0].size.source, Source::Auto { formula, .. } if formula.starts_with("an eighth of the base size")));
        // they are refined like your zones, after them
        assert_eq!(p.spec().cylinders.len(), before + 3);
        assert_eq!(p.all_zones().count(), p.zones.len() + 3);
        assert_eq!(p.physics_zones[2].zone.cell_size(0.25), 0.03125);
        // one out of the fluid box says so as a physics zone
        let mut far = zone("Far", disk, ZoneRefine::Auto);
        far.shape = ZoneShape::Sphere { centre: [90.0, 0.0, 0.0], radius: 1.0 };
        p.refine_physics_zones(&[far]);
        assert!(p.warnings().iter().any(|w| w.starts_with("physics zone \"Far\" lies outside the fluid box")), "{:?}", p.warnings());
    }

    #[test]
    fn automatic_layers_meet_the_plan_but_warn_about_the_displaced_core() {
        let parts = vec![("Part/surface".to_string(), cube([0.0; 3], [1.0, 0.4, 0.4]))];
        let p = plan(&parts, &domain(), 0.25, 0, Flow { speed: 10.0, nu: 1.5e-5, y_plus: 1.0, resolve_wall: false, inviscid: false }).unwrap();
        let a = generate(&p).unwrap();
        let wall = a.mesh.patch("Part/surface").unwrap().len;
        assert_eq!(a.layers.prism_cells, p.prism_layers.value * wall, "{:?}", a.layers);
        // The planner's nominal height used to suppress the warning.
        // It assumes the whole stack is subtracted from this cell, even
        // when its displacement is actually spread across the core.
        let h = p.surface_size.value;
        let first = p.first_layer.value;
        let ratio = p.prism_ratio.value;
        let n = p.prism_layers.value;
        let last = first * ratio.powi(n as i32 - 1);
        let above = h - stack(first, ratio, n).min(0.5 * h);
        assert!(last >= 0.2 * above);
        let measured = a.layers.handoff.unwrap();
        assert_eq!((measured.columns, measured.below_target), (wall, wall));
        assert!((measured.min_ratio - 0.1296).abs() < 1e-4);
        assert!(a.warnings.iter().any(|w| w.contains("less than 20% as thick as the wall cell")
            && w.contains(&format!("{wall} of {wall}"))), "{:?}", a.warnings);
        assert!(
            a.quality.min_volume > 0.0 && a.quality.max_non_orthogonality < 89.0,
            "{:?}",
            a.quality
        );
        println!(
            "{:?} {:?} y+ {} ratio {} {:?}",
            p.prism_layers.value, a.layers, p.y_plus.value, p.prism_ratio.value, a.quality
        );
    }

    /// A cylinder along Z (radius `r`, from z = 0 to `h`) as `n` strips with end caps.
    fn cylinder(r: f64, h: f64, n: usize) -> Vec<[V3; 3]> {
        let p = |k: usize, z: f64| {
            let a = std::f64::consts::TAU * k as f64 / n as f64;
            [r * a.cos(), r * a.sin(), z]
        };
        let mut t = vec![];
        for k in 0..n {
            let (a, b) = (p(k, 0.0), p(k + 1, 0.0));
            let (c, d) = (p(k + 1, h), p(k, h));
            t.extend([[a, b, c], [a, c, d], [[0.0, 0.0, 0.0], b, a], [[0.0, 0.0, h], d, c]]);
        }
        t
    }

    /// The finest cell edge of the castellated mesh of `plan`, m, and its cell count.
    fn finest(plan: &MeshPlan) -> (f64, usize) {
        let m = fluidcraft_mesh::octree::generate(&plan.spec()).unwrap();
        (m.sizes[0].0.iter().cloned().fold(f64::INFINITY, f64::min), m.mesh.n_cells())
    }

    #[test]
    fn curvature_refinement_gives_a_small_cylinder_finer_cells() {
        let flow = air();
        let parts = vec![("Pin/surface".to_string(), cylinder(0.05, 0.5, 24))];
        let plan = |c: AutoMeshControls| plan_with(&parts, &domain(), 0.5, 0, &c, flow).unwrap();
        // (a pin this long gets some by itself)
        let base = AutoMeshControls { surface_size: Some(MeshLength::Metres(0.04)), curvature: Some(0.0), ..Default::default() };
        let off = plan(base.clone());
        // off: the surface is one piece
        assert!(off.curvature.value.is_none() && off.spec().surfaces.len() == 1);
        let on = plan(AutoMeshControls { curvature: Some(36.0), ..base.clone() });
        assert_eq!(on.curvature.value, Some(36.0));
        assert!(!on.curvature.is_auto());
        let (h_off, n_off) = finest(&off);
        let (h_on, n_on) = finest(&on);
        assert!(h_off > 0.025 && h_on < 0.6 * h_off && n_on > n_off, "{h_off} {h_on} {n_off} {n_on}");
        // the minimum surface size bounds it
        let floor = plan(AutoMeshControls { curvature: Some(36.0), min_surface_size: Some(MeshLength::Metres(0.02)), ..base });
        let f = finest(&floor).0;
        assert!(f > 0.0125 && f > 2.0 * h_on, "{f}");
        assert!(AutoMeshControls { curvature: Some(2.0), ..Default::default() }.problem().unwrap().contains("points per circle"));
    }

    #[test]
    fn gap_refinement_gives_a_thin_gap_finer_cells() {
        let flow = air();
        // two plates 0.04 m apart
        let parts = vec![
            ("A/surface".to_string(), cube([-0.5, -0.5, 0.0], [0.5, 0.5, 0.05])),
            ("B/surface".to_string(), cube([-0.5, -0.5, 0.09], [0.5, 0.5, 0.14])),
        ];
        let base = AutoMeshControls { surface_size: Some(MeshLength::Metres(0.08)), ..Default::default() };
        let plan = |c: AutoMeshControls| plan_with(&parts, &domain(), 0.5, 0, &c, flow).unwrap();
        let (h_off, _) = finest(&plan(base.clone()));
        let on = plan(AutoMeshControls { proximity: Some(4.0), ..base.clone() });
        let (h_on, _) = finest(&on);
        assert!(h_off > 0.05 && h_on < 0.5 * h_off, "{h_off} {h_on}");
        // the cells across the gap are about its width over the cells asked for
        assert!(h_on <= 0.0126, "{h_on}");
        // flat plates alone have no curvature to refine
        assert_eq!(finest(&plan(AutoMeshControls { curvature: Some(36.0), ..base })).0, h_off);
    }
}
