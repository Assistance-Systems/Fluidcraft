// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on melting and solidification (the enthalpy–porosity method): the time step against
//! the melt front's speed, the mesh across the front and the melt's boundary layer, the
//! mushy-zone constant, buoyancy where a heated or cooled wall drives the melting, a pure
//! substance's melting range and a turbulence model in a melting run. The catalog entries are
//! in `rules.rs` (`bp.phase_change.*`).
//!
//! The estimates are scale estimates, meant to say whether a setting is far off:
//!
//! * The front's speed follows Neumann's solution of the one-dimensional problem (Carslaw &
//!   Jaeger 1959, §11.2): s = 2λ√(αt) with λ² ≈ Ste/2 at small Stefan numbers Ste = c ΔT / L,
//!   so a front one cell in crosses the next cell, Δx, in about Δx² / (α Ste) (an upper bound
//!   on the time, as Ste over-estimates 2λ² at large Ste and convection only speeds the front
//!   up). A wall heat flux q melts a cell in about ρ L Δx / q.
//! * The melt's natural convection moves at about u = √(g β ΔT H) / √max(Pr, 1), and its
//!   thermal boundary layer along the heated wall is about δ = H (Ra · min(Pr, 1))^(−1/4) thick
//!   (Bejan, Convection Heat Transfer, 4th ed. 2013, ch. 4: scale analysis, for Pr > 1 and
//!   Pr < 1).

use crate::{Facts, SolverKind};
use fluidcraft_case::phase_change::{
    PhaseChange, AUTO_MELTING_RANGE, AUTO_MUSHY_CONSTANT, USUAL_MUSHY_CONSTANTS,
};
use fluidcraft_case::setup::{Energy, Material, Turbulence, STANDARD_GRAVITY};
use fluidcraft_case::thermal::ThermalProperties;
use fluidcraft_case::units::In;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// A fluid that melts and solidifies, in the physics the body (or the region) is in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PhaseChangeFacts {
    /// Physics name (tree node `physics/<name>`).
    pub physics: String,
    /// The material with its phase change (tree node `materials/<name>`).
    pub material: Material,
    /// The energy equation as set (None: no heat; the case's own check asks for it).
    pub energy: Option<Energy>,
    /// Gravity's magnitude, m/s² (None: gravity off).
    pub g: Option<f64>,
    pub turbulence: Turbulence,
    pub transient: bool,
    /// The time step a transient run takes, s, and whether it is the automatic one (the
    /// physics sets none; the finite-volume run then takes 1 ms).
    pub time_step: f64,
    pub automatic_time_step: bool,
    /// Walls that heat or cool the material.
    pub walls: Vec<PhaseChangeWall>,
    /// The domain's height along gravity (or its largest size without gravity), m, when the
    /// case knows the domain's size.
    pub height: Option<f64>,
    /// The mesh (tree node `meshes/<name>`), its coarsest cell size (m) and the fewest cells
    /// across the domain, when the case knows them before meshing.
    pub mesh: Option<String>,
    pub cell: Option<f64>,
    pub cells_across: Option<f64>,
}

/// A wall held at a temperature or given a heat flux.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PhaseChangeWall {
    /// Region and boundary (tree node `regions/<region>/<boundary>`).
    pub region: String,
    pub boundary: String,
    /// The temperature it is held at, K, or the heat flux into the fluid, W/m².
    pub temperature: Option<f64>,
    pub heat_flux: Option<f64>,
}

/// Cells the region needs across it at least: the front is smeared over about one cell, so
/// this places it to about 5 % of the region.
pub const MIN_CELLS_ACROSS: f64 = 20.0;

/// Cells across the thermal boundary layer along a heated wall that FluidCraft asks for.
pub const MIN_CELLS_BOUNDARY_LAYER: f64 = 3.0;

/// Below this Prandtl number (liquid metals) natural convection in a side-heated melt forms
/// several rolls whose number depends on the mesh (Hannoun, Alexiades & Mai 2003).
const LIQUID_METAL_PRANDTL: f64 = 0.1;

fn sci(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.2e}")
    } else {
        format!("{}", (x * 1000.0).round() / 1000.0)
    }
}

fn seconds(t: f64) -> String {
    if t >= 0.1 {
        format!("{} s", (t * 100.0).round() / 100.0)
    } else {
        format!("{t:.2e} s")
    }
}

fn metres(x: f64) -> String {
    if x >= 0.1 {
        format!("{:.2}", In(x, "m"))
    } else {
        format!("{:.2}", In(x * 1000.0, "mm"))
    }
}

/// The largest of 1, 2 and 5 times a power of ten that is at most `x`.
pub fn nice_below(x: f64) -> f64 {
    let e = x.log10().floor();
    let m = x / 10f64.powf(e);
    let n = if m >= 5.0 {
        5
    } else if m >= 2.0 {
        2
    } else {
        1
    };
    format!("{n}e{e}").parse().unwrap_or(x)
}

/// The liquid's and the solid's thermal properties: density, specific heat, conductivity.
struct Phases {
    liquid: (f64, f64, f64),
    solid: (f64, f64, f64),
}

impl Phases {
    fn of(m: &Material, pc: &PhaseChange, th: &ThermalProperties) -> Phases {
        Phases {
            liquid: (m.density, th.specific_heat, th.conductivity),
            solid: (
                pc.solid_density(m.density),
                pc.solid_specific_heat(th),
                pc.solid_conductivity(th),
            ),
        }
    }

    fn alpha((rho, c, k): (f64, f64, f64)) -> f64 {
        k / (rho * c)
    }
}

/// What drives the front fastest: the wall, the time the front takes to cross one cell of size
/// `cell` there (s), and the Stefan number (None for a heat flux).
fn front_time<'a>(
    p: &'a PhaseChangeFacts,
    pc: &PhaseChange,
    ph: &Phases,
    cell: f64,
) -> Option<(&'a PhaseChangeWall, f64, Option<f64>)> {
    let (ts, tl) = pc.melting_range();
    let l = pc.latent_heat;
    p.walls
        .iter()
        .filter_map(|w| {
            let (time, ste) = match (w.temperature, w.heat_flux) {
                (Some(t), _) if t > tl => {
                    let ste = ph.liquid.1 * (t - tl) / l;
                    (cell * cell / (Phases::alpha(ph.liquid) * ste), Some(ste))
                }
                (Some(t), _) if t < ts => {
                    let ste = ph.solid.1 * (ts - t) / l;
                    (cell * cell / (Phases::alpha(ph.solid) * ste), Some(ste))
                }
                (None, Some(q)) if q != 0.0 => {
                    let rho = if q > 0.0 { ph.liquid.0 } else { ph.solid.0 };
                    (rho * l * cell / q.abs(), None)
                }
                _ => return None,
            };
            (time.is_finite() && time > 0.0).then_some((w, time, ste))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
}

/// The largest temperature difference between a wall and the melting point, K.
fn wall_drive(p: &PhaseChangeFacts, pc: &PhaseChange) -> Option<f64> {
    let tm = pc.melting_temperature();
    p.walls
        .iter()
        .filter_map(|w| w.temperature)
        .map(|t| (t - tm).abs())
        .filter(|d| *d > 0.0)
        .max_by(|a, b| a.total_cmp(b))
}

/// The melt's natural convection: its Rayleigh and Prandtl numbers over the height and the
/// wall's drive, its velocity scale (m/s) and its thermal boundary layer's thickness (m).
struct Convection {
    ra: f64,
    pr: f64,
    speed: f64,
    layer: f64,
}

fn convection(
    p: &PhaseChangeFacts,
    pc: &PhaseChange,
    th: &ThermalProperties,
    ph: &Phases,
) -> Option<Convection> {
    let e = p.energy.as_ref()?;
    let (g, h, dt) = (p.g?, p.height?, wall_drive(p, pc)?);
    if !e.buoyancy || !(g > 0.0 && h > 0.0 && th.expansion > 0.0) {
        return None;
    }
    let (nu, alpha) = (p.material.nu(), Phases::alpha(ph.liquid));
    if !(nu > 0.0 && alpha > 0.0) {
        return None;
    }
    let pr = nu / alpha;
    let ra = fluidcraft_case::thermal::rayleigh(g, th.expansion, dt, h, nu, alpha);
    let speed = (g * th.expansion * dt * h).sqrt() / pr.max(1.0).sqrt();
    let layer = (h * (ra * pr.min(1.0)).powf(-0.25)).min(h);
    Some(Convection {
        ra,
        pr,
        speed,
        layer,
    })
}

/// Every melting and solidification finding.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(p) = &f.phase_change else { return };
    let Some(pc) = p.material.phase_change else {
        return;
    };
    // the case's own checks speak for wrong numbers and the lattice Boltzmann solver
    if f.solver == SolverKind::Lbm || pc.problem().is_some() {
        return;
    }
    mushy_constant(p, &pc, v);
    pure_substance(p, &pc, v);
    let (Some(e), Some(th)) = (&p.energy, p.material.thermal) else {
        return;
    };
    buoyancy(p, &pc, e, v);
    turbulence(p, v);
    if !p.transient {
        return;
    }
    let ph = Phases::of(&p.material, &pc, &th);
    let flow = convection(p, &pc, &th, &ph);
    time_step(p, &pc, &ph, flow.as_ref(), v);
    mesh(p, flow.as_ref(), v);
}

fn material_node(p: &PhaseChangeFacts) -> NodePath {
    NodePath::new(&["materials", &p.material.name])
}

fn mushy_constant(p: &PhaseChangeFacts, pc: &PhaseChange, v: &mut Vec<Issue>) {
    let a = pc.mushy_constant();
    let (lo, hi) = USUAL_MUSHY_CONSTANTS;
    if (lo..=hi).contains(&a) {
        return;
    }
    let what = if a < lo {
        "the solid creeps and the mushy zone flows almost freely"
    } else {
        "the flow stops already where a little of the material has solidified"
    };
    let auto = PhaseChange {
        mushy_constant: None,
        ..*pc
    };
    v.push(
        Issue::warning(
            material_node(p),
            format!(
                "the mushy-zone constant of \"{}\" is {} kg/(m³·s), outside the {} to {} most published values lie in: {what}, and the front's shape and the melting rate depend on it",
                p.material.name,
                sci(a),
                sci(lo),
                sci(hi)
            ),
        )
        .rule("bp.phase_change.mushy_constant")
        .fix(format!("Use the automatic value ({})", sci(AUTO_MUSHY_CONSTANT)), "material.phase_change", json!({"material": p.material.name, "phase_change": auto}))
        .hint("Check the value against an experiment of the same material. For an alloy, the Carman–Kozeny form gives about 180 μ / d², d the dendrite arm spacing."),
    );
}

fn pure_substance(p: &PhaseChangeFacts, pc: &PhaseChange, v: &mut Vec<Issue>) {
    if !pc.is_pure() {
        return;
    }
    v.push(
        Issue::info(
            material_node(p),
            format!(
                "\"{}\" melts at one temperature ({}): FluidCraft melts it over {AUTO_MELTING_RANGE} K above that, as the enthalpy–porosity method needs a range, so the front is about one cell thick. For an alloy or a mixture, give its solidus and liquidus instead",
                p.material.name,
                In(pc.solidus, "K")
            ),
        )
        .rule("bp.phase_change.pure_substance"),
    );
}

fn buoyancy(p: &PhaseChangeFacts, pc: &PhaseChange, e: &Energy, v: &mut Vec<Issue>) {
    if e.buoyancy && p.g.is_some() {
        return;
    }
    let (ts, tl) = pc.melting_range();
    let Some(w) = p.walls.iter().find(|w| {
        w.temperature.is_some_and(|t| t > tl || t < ts) || w.heat_flux.is_some_and(|q| q != 0.0)
    }) else {
        return;
    };
    let text = format!(
        "\"{}\" melts or solidifies at heated or cooled walls (\"{}\"), but {}: the melt's natural convection carries the wall's heat to the front, so without it the front stays straight and melts at the wrong rate",
        p.material.name,
        w.boundary,
        if p.g.is_none() { "gravity is off" } else { "buoyancy is off" }
    );
    let i = Issue::warning(NodePath::new(&["physics", &p.physics, "energy"]), text)
        .rule("bp.phase_change.buoyancy");
    v.push(match p.g {
        Some(_) => {
            let mut on = e.clone();
            on.buoyancy = true;
            i.fix("Switch buoyancy on", "energy.set", json!({"physics": p.physics, "energy": on}))
        }
        None => i
            .fix("Switch gravity on", "physics.set", json!({"name": p.physics, "gravity": STANDARD_GRAVITY}))
            .hint("Gravity points down the z axis; then switch buoyancy on in the physics' heat settings."),
    });
}

fn turbulence(p: &PhaseChangeFacts, v: &mut Vec<Issue>) {
    if p.turbulence == Turbulence::Laminar || p.turbulence == Turbulence::Inviscid {
        return;
    }
    v.push(
        Issue::info(
            NodePath::new(&["physics", &p.physics]),
            format!(
                "\"{}\" melts and solidifies in a run with a turbulence model: the mushy-zone drag stops the flow in the solid and its turbulent heat flux is off there, but the turbulence equations get no sink of their own, so the turbulent viscosity near the front may be too high. Melting in cavities and heat stores is usually laminar",
                p.material.name
            ),
        )
        .rule("bp.phase_change.turbulence")
        .fix("Run laminar", "physics.set", json!({"name": p.physics, "turbulence": "laminar"})),
    );
}

fn time_step(
    p: &PhaseChangeFacts,
    pc: &PhaseChange,
    ph: &Phases,
    flow: Option<&Convection>,
    v: &mut Vec<Issue>,
) {
    let Some(cell) = p.cell.filter(|c| *c > 0.0) else {
        return;
    };
    let Some((wall, front, ste)) = front_time(p, pc, ph, cell) else {
        return;
    };
    // the time step that keeps the front, and the buoyant flow, within about a cell per step
    let flow_time = flow.filter(|c| c.speed > 0.0).map(|c| cell / c.speed);
    let want = nice_below(flow_time.map_or(front, |t| t.min(front)));
    let node = NodePath::new(&["physics", &p.physics]);
    let fix =
        json!({"node": format!("physics/{}", p.physics), "field": "time_step", "value": want});
    let drive = match ste {
        Some(s) => format!("Ste = {}", sci(s)),
        None => "its heat flux".to_string(),
    };
    let dt = p.time_step;
    if dt > front {
        v.push(
            Issue::warning(
                node,
                format!(
                    "the melt front can cross about {:.1} cells in a time step of {}: next to \"{}\" ({drive}) it takes about {} to cross a cell of {}. Keep it to about one cell per step, or whole cells switch between solid and liquid within a step and the melt's flow lags behind",
                    dt / front,
                    seconds(dt),
                    wall.boundary,
                    seconds(front),
                    metres(cell)
                ),
            )
            .rule("bp.phase_change.time_step")
            .fix(format!("Set the time step to {}", seconds(want)), "value.set", fix),
        );
    } else if p.automatic_time_step && want >= 10.0 * dt {
        let flow_part = flow_time
            .map(|t| format!(", the melt's flow about {}", seconds(t)))
            .unwrap_or_default();
        v.push(
            Issue::info(
                node,
                format!(
                    "the time step is automatic, {} for this run, far shorter than the melting needs: next to \"{}\" the front takes about {} to cross a cell{flow_part}. A time step of {} keeps both within about a cell per step and takes {:.0} times fewer steps",
                    seconds(dt),
                    wall.boundary,
                    seconds(front),
                    seconds(want),
                    want / dt
                ),
            )
            .rule("bp.phase_change.time_step")
            .fix(format!("Set the time step to {}", seconds(want)), "value.set", fix),
        );
    }
}

fn mesh(p: &PhaseChangeFacts, flow: Option<&Convection>, v: &mut Vec<Issue>) {
    let node = match &p.mesh {
        Some(m) => NodePath::new(&["meshes", m]),
        None => NodePath::new(&["physics", &p.physics]),
    };
    if let Some(n) = p.cells_across.filter(|n| *n < MIN_CELLS_ACROSS) {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "the mesh has about {n:.0} cells across the region: the melt front is smeared over about a cell, so it is placed only to about {:.0} % of the region; give it at least {MIN_CELLS_ACROSS:.0} cells across",
                    100.0 / n.max(1.0)
                ),
            )
            .rule("bp.phase_change.mesh"),
        );
    } else if let (Some(c), Some(cell)) = (flow, p.cell.filter(|c| *c > 0.0)) {
        let n = c.layer / cell;
        if n < MIN_CELLS_BOUNDARY_LAYER {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "the thermal boundary layer along the heated wall is about {} thick (Ra = {}, Pr = {}), {n:.1} cells of {}: give it at least {MIN_CELLS_BOUNDARY_LAYER:.0} (finer cells near the walls), or the heat that reaches the front, and the melting rate with it, comes out wrong",
                        metres(c.layer),
                        sci(c.ra),
                        sci(c.pr),
                        metres(cell)
                    ),
                )
                .rule("bp.phase_change.mesh"),
            );
        }
    }
    if let Some(c) = flow.filter(|c| c.pr < LIQUID_METAL_PRANDTL && c.ra > 1e4) {
        v.push(
            Issue::info(
                node,
                format!(
                    "\"{}\" is a liquid metal (Pr = {}): melting from a side wall at Ra = {} forms several convection rolls whose number changes with the mesh, and published grid studies needed hundreds of cells across the cavity; compare the front on two meshes before trusting its shape",
                    p.material.name,
                    sci(c.pr),
                    sci(c.ra)
                ),
            )
            .rule("bp.phase_change.mesh"),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, Facts, SolverKind};
    use fluidcraft_case::Severity;

    /// Gallium in the cavity of Gau & Viskanta (88.9 × 63.5 mm), the hot wall 8.37 K above its
    /// melting point and the cold one 1.33 K below, on 42 × 32 cells.
    fn gallium(dt: Option<f64>) -> Facts {
        let material = fluidcraft_case::phase_change::gallium();
        let mut e = Energy::at(301.45);
        e.buoyancy = true;
        let wall = |b: &str, t: f64| PhaseChangeWall {
            region: "Cavity".into(),
            boundary: b.into(),
            temperature: Some(t),
            heat_flux: None,
        };
        let cell = 0.0889 / 42.0;
        Facts {
            solver: SolverKind::Fv,
            phase_change: Some(PhaseChangeFacts {
                physics: "Melt".into(),
                material,
                energy: Some(e),
                g: Some(9.81),
                turbulence: Turbulence::Laminar,
                transient: true,
                time_step: dt.unwrap_or(1e-3),
                automatic_time_step: dt.is_none(),
                walls: vec![wall("Hot wall", 311.15), wall("Cold wall", 301.45)],
                height: Some(0.0635),
                mesh: Some("Cavity mesh".into()),
                cell: Some(cell),
                cells_across: Some(32.0),
            }),
            ..Default::default()
        }
    }

    fn raised(f: &Facts) -> Vec<Issue> {
        advise(f)
            .into_iter()
            .filter(|i| i.rule.starts_with("bp.phase_change."))
            .collect()
    }

    fn pc(f: &mut Facts) -> &mut PhaseChangeFacts {
        f.phase_change.as_mut().unwrap()
    }

    #[test]
    fn every_finding_is_in_the_catalog_with_a_source() {
        for id in [
            "time_step",
            "mesh",
            "mushy_constant",
            "buoyancy",
            "pure_substance",
            "turbulence",
        ] {
            let r = rule(&format!("bp.phase_change.{id}"))
                .unwrap_or_else(|| panic!("bp.phase_change.{id} is not in the catalog"));
            assert!(!r.source.is_empty() && !r.why.is_empty());
        }
    }

    #[test]
    fn the_front_sets_the_time_step() {
        // gallium: Ste = 381.5 × 8.37 / 80 160 = 0.040, α = 1.38e-5 m²/s, Δx = 2.1 mm: the front
        // takes about 8 s per cell; the buoyant flow (√(g β ΔT H) = 2.5 cm/s) about 0.08 s
        let ok = raised(&gallium(Some(0.05)));
        assert!(
            !ok.iter().any(|i| i.rule == "bp.phase_change.time_step"),
            "{ok:?}"
        );
        let i = raised(&gallium(Some(20.0)))
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.time_step")
            .expect("20 s steps outrun the front");
        assert_eq!(i.severity, Severity::Warning);
        assert!(i.message.contains("\"Hot wall\""), "{}", i.message);
        let fix = i.fix.unwrap();
        assert_eq!(
            (fix.command.as_str(), fix.params["field"].as_str()),
            ("value.set", Some("time_step"))
        );
        let want = fix.params["value"].as_f64().unwrap();
        assert!(
            (0.01..=0.1).contains(&want),
            "the flow sets the suggestion: {want}"
        );
        // the automatic 1 ms is far shorter than melting needs: say so, with the same value
        let i = raised(&gallium(None))
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.time_step")
            .expect("1 ms steps");
        assert_eq!(i.severity, Severity::Info);
        assert_eq!(i.fix.unwrap().params["value"].as_f64(), Some(want));
        // without buoyancy only the front limits the step
        let mut f = gallium(Some(20.0));
        pc(&mut f).energy.as_mut().unwrap().buoyancy = false;
        let fix = raised(&f)
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.time_step")
            .unwrap()
            .fix
            .unwrap();
        let front = fix.params["value"].as_f64().unwrap();
        assert!((2.0..=7.0).contains(&front), "{front}");
        // a heat flux melts a cell in ρ L Δx / q
        let mut f = gallium(Some(5.0));
        pc(&mut f).walls = vec![PhaseChangeWall {
            region: "Cavity".into(),
            boundary: "Heater".into(),
            temperature: None,
            heat_flux: Some(1e6),
        }];
        pc(&mut f).energy.as_mut().unwrap().buoyancy = false;
        let i = raised(&f)
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.time_step")
            .expect("a megawatt per m² melts a cell in about 1 s");
        assert!(i.message.contains("heat flux"), "{}", i.message);
    }

    #[test]
    fn the_mesh_places_the_front_and_resolves_the_boundary_layer() {
        let f = gallium(Some(0.05));
        let mesh: Vec<Issue> = raised(&f)
            .into_iter()
            .filter(|i| i.rule == "bp.phase_change.mesh")
            .collect();
        // 42 × 32 cells: enough across, about 2.8 cells in the 5.9 mm boundary layer, and gallium is a liquid metal
        assert!(
            mesh.iter()
                .any(|i| i.severity == Severity::Warning && i.message.contains("boundary layer")),
            "{mesh:?}"
        );
        assert!(
            mesh.iter()
                .any(|i| i.severity == Severity::Info && i.message.contains("liquid metal")),
            "{mesh:?}"
        );
        assert!(mesh.iter().all(|i| i.node.0 == "meshes/Cavity mesh"));
        // ten cells across: the front is placed to a tenth of the region
        let mut f = gallium(Some(0.05));
        pc(&mut f).cells_across = Some(10.0);
        pc(&mut f).cell = Some(0.0089);
        let i = raised(&f)
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.mesh" && i.severity == Severity::Warning)
            .unwrap();
        assert!(
            i.message.contains("10 cells across") && i.message.contains("10 %"),
            "{}",
            i.message
        );
        // fine cells near the wall: no warning
        let mut f = gallium(Some(0.05));
        pc(&mut f).cell = Some(0.5e-3);
        pc(&mut f).cells_across = Some(127.0);
        assert!(!raised(&f)
            .iter()
            .any(|i| i.rule == "bp.phase_change.mesh" && i.severity == Severity::Warning));
    }

    #[test]
    fn the_mushy_constant_stays_in_the_published_range() {
        let mut f = gallium(Some(0.05));
        assert!(
            !raised(&f)
                .iter()
                .any(|i| i.rule == "bp.phase_change.mushy_constant"),
            "automatic is 1.6e6"
        );
        pc(&mut f)
            .material
            .phase_change
            .as_mut()
            .unwrap()
            .mushy_constant = Some(1e10);
        let i = raised(&f)
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.mushy_constant")
            .unwrap();
        assert_eq!(i.node.0, "materials/Gallium");
        let fix = i.fix.unwrap();
        assert_eq!(fix.command, "material.phase_change");
        let back: PhaseChange = serde_json::from_value(fix.params["phase_change"].clone()).unwrap();
        assert_eq!(back.mushy_constant, None);
        assert_eq!(back.latent_heat, 80160.0);
    }

    #[test]
    fn a_heated_wall_wants_buoyancy() {
        let mut f = gallium(Some(0.05));
        assert!(!raised(&f)
            .iter()
            .any(|i| i.rule == "bp.phase_change.buoyancy"));
        pc(&mut f).energy.as_mut().unwrap().buoyancy = false;
        let i = raised(&f)
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.buoyancy")
            .unwrap();
        let fix = i.fix.unwrap();
        assert_eq!(fix.command, "energy.set");
        assert_eq!(fix.params["energy"]["buoyancy"], true);
        pc(&mut f).g = None;
        let fix = raised(&f)
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.buoyancy")
            .unwrap()
            .fix
            .unwrap();
        assert_eq!(fix.command, "physics.set");
        // a wall at the melting point drives nothing
        pc(&mut f).walls = vec![PhaseChangeWall {
            region: "Cavity".into(),
            boundary: "Wall".into(),
            temperature: Some(302.78),
            heat_flux: None,
        }];
        assert!(!raised(&f)
            .iter()
            .any(|i| i.rule == "bp.phase_change.buoyancy"));
    }

    #[test]
    fn a_pure_substance_and_a_turbulence_model_are_explained() {
        let mut f = gallium(Some(0.05));
        let i = raised(&f)
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.pure_substance")
            .expect("gallium is pure");
        assert!(
            i.message.contains("302.78 K") && i.message.contains("0.01 K"),
            "{}",
            i.message
        );
        pc(&mut f).material.phase_change.as_mut().unwrap().liquidus = 305.0;
        assert!(!raised(&f)
            .iter()
            .any(|i| i.rule == "bp.phase_change.pure_substance"));
        assert!(!raised(&f)
            .iter()
            .any(|i| i.rule == "bp.phase_change.turbulence"));
        pc(&mut f).turbulence = Turbulence::KOmegaSst;
        let fix = raised(&f)
            .into_iter()
            .find(|i| i.rule == "bp.phase_change.turbulence")
            .unwrap()
            .fix
            .unwrap();
        assert_eq!(fix.params["turbulence"], "laminar");
    }

    #[test]
    fn nothing_is_said_for_the_lattice_boltzmann_solver_or_wrong_numbers() {
        let mut f = gallium(Some(20.0));
        f.solver = SolverKind::Lbm;
        assert!(raised(&f).is_empty());
        let mut f = gallium(Some(20.0));
        pc(&mut f)
            .material
            .phase_change
            .as_mut()
            .unwrap()
            .latent_heat = -1.0;
        assert!(raised(&f).is_empty());
        assert_eq!(nice_below(0.0789), 0.05);
        assert_eq!(nice_below(7.0), 5.0);
        assert_eq!(nice_below(0.3), 0.2);
        assert_eq!(nice_below(1.0), 1.0);
    }
}
