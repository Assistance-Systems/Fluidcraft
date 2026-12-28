// SPDX-License-Identifier: AGPL-3.0-or-later
//! Plain-language help for the free-surface model, for Studio (tooltips, glossary panel,
//! command palette) and the MCP server, and the preflight rules that catch the usual mistakes
//! before a run starts. Plain words first; the STAR-CCM+/Fluent names are in `synonyms`.

use super::inter::TwoPhase;
use fluidcraft_case::{Issue, NodePath, Severity};
use fluidcraft_mesh::geom::{cross, dot, norm, sub};
use serde::Serialize;
use serde_json::json;

#[derive(Clone, Copy, Debug, Serialize)]
pub struct GlossaryEntry {
    pub term: &'static str,
    /// Norwegian UI word.
    pub term_nb: &'static str,
    pub explanation: &'static str,
    pub synonyms: &'static str,
}

pub const GLOSSARY: &[GlossaryEntry] = &[
    GlossaryEntry {
        term: "Free surface (VOF)",
        term_nb: "Fri overflate (VOF)",
        explanation: "Water and air are computed together on one mesh. Each cell stores how much of it is water (the water fraction), and the surface is where that fraction is one half. Splashes, jets and air pockets follow from the flow without any surface mesh.",
        synonyms: "Volume of Fluid; STAR-CCM+: VOF multiphase; Fluent: VOF model; interFoam",
    },
    GlossaryEntry {
        term: "Water fraction",
        term_nb: "Vannandel",
        explanation: "Share of a cell's volume filled with water: 1 in water, 0 in air, in between at the surface. Shown as a colour field; the surface drawn in 3D is the 0.5 contour.",
        synonyms: "Volume fraction, alpha, alpha.water, phase fraction",
    },
    GlossaryEntry {
        term: "Pressure without hydrostatics",
        term_nb: "Trykk uten hydrostatikk",
        explanation: "The pressure minus the weight of the fluid column (p − ρ g·x). FluidCraft solves for this part because it is small and smooth even where the real pressure grows by 10 kPa per metre of depth; the real pressure is shown as Pressure.",
        synonyms: "p_rgh, modified pressure, piezometric pressure",
    },
    GlossaryEntry {
        term: "Free-surface Courant number",
        term_nb: "Courant-tall ved overflaten",
        explanation: "How many cells the water surface moves per time step. Above about 0.25 during an impact the surface smears and slamming pressures come out too low, so the automatic time step keeps it at or below 0.25.",
        synonyms: "Interface Courant number, CFL at the interface; STAR-CCM+: 'Convective Courant number' on the VOF interface",
    },
    GlossaryEntry {
        term: "Interface scheme",
        term_nb: "Overflateskjema",
        explanation: "How the water fraction is moved between cells. CICSAM (the default) keeps the surface within one to two cells; HRIC is the scheme STAR-CCM+ uses and smears a little more; Upwind is only for tests.",
        synonyms: "STAR-CCM+: HRIC; Fluent: Compressive / CICSAM / Geo-Reconstruct",
    },
    GlossaryEntry {
        term: "Water volume error",
        term_nb: "Vannvolumfeil",
        explanation: "How much water the computation has gained or lost, after subtracting what flowed in or out through the boundaries, relative to the starting volume. FluidCraft's scheme conserves water to rounding error, so anything above 1e-6 points to a problem; it is written in every report.",
        synonyms: "VOF mass conservation error, mass imbalance",
    },
    GlossaryEntry {
        term: "Atmosphere boundary",
        term_nb: "Åpen mot luft",
        explanation: "An open boundary at a given air pressure: water may leave through it and air flows in where needed. Use it for the top of the domain.",
        synonyms: "Pressure outlet / inlet-outlet; STAR-CCM+: pressure outlet with backflow air; Fluent: pressure-outlet",
    },
    GlossaryEntry {
        term: "Open to calm sea",
        term_nb: "Åpen mot stille sjø",
        explanation: "A side of the domain that opens onto calm water outside at a given water level: the pressure there is the weight of that water, so water flows in or out until the level inside matches. Put a damping zone in front of it, because waves bounce back from it.",
        synonyms: "Hydrostatic pressure outlet; STAR-CCM+: pressure outlet with VOF hydrostatic pressure; Fluent: pressure-outlet with open channel; OpenFOAM-style: outletPhaseMeanVelocity / variableHeightFlowRate",
    },
    GlossaryEntry {
        term: "Damping zone",
        term_nb: "Dempesone",
        explanation: "A layer near a side of the domain where waves and currents are slowed down gradually, so they fade out instead of bouncing back from the boundary into the area you are studying. It should be at least as long as the longest waves (about one wavelength).",
        synonyms: "Numerical beach, sponge layer, wave damping; STAR-CCM+: VOF wave damping; Fluent: numerical beach",
    },
    GlossaryEntry {
        term: "More fluids",
        term_nb: "Flere fluider",
        explanation: "Fluids between the water and the air, each with its own volume fraction and none mixing with another: oil on water, two liquids released together. In every cell the fractions add up to one and the cell holds their mixture. The heaviest fluid stays the free surface's liquid and the lightest its gas.",
        synonyms: "N-phase VOF, three-phase flow, volume fraction of each phase; STAR-CCM+: VOF multiphase with three or more phases; Fluent: VOF model with more than two phases",
    },
    GlossaryEntry {
        term: "Surface tension",
        term_nb: "Overflatespenning",
        explanation: "The free surface pulls itself together like a stretched skin, with a force per metre of surface line: 0.0728 N/m for water against air at 20 °C. It makes drops round, holds a meniscus up at a wall and raises the pressure inside a drop by σ/R (2σ/R in a sphere). It matters for drops, bubbles and thin jets of millimetres, hardly for a ship's waves.",
        synonyms: "Continuum surface force (CSF), capillary force; STAR-CCM+: Surface Tension Force; Fluent: surface tension coefficient",
    },
    GlossaryEntry {
        term: "Contact angle",
        term_nb: "Kontaktvinkel",
        explanation: "The angle, measured through the water, at which the free surface meets a wall. Below 90° the water wets the wall and climbs it (clean glass: a few degrees); above 90° it beads up (wax, PTFE: about 110°); at 90°, the default, the wall neither pulls nor pushes the surface.",
        synonyms: "Wetting angle, wall adhesion; STAR-CCM+: Contact Angle; Fluent: wall adhesion",
    },
];

/// Field help for the free-surface settings, keyed by the setting's id.
pub const FIELD_HELP: &[(&str, &str)] = &[
    ("vof.phases.rho_water", "Density of the water in kg/m³. Sea water is about 1025, fresh water 998."),
    ("vof.phases.rho_air", "Density of the air in kg/m³; 1.2 at sea level."),
    ("vof.gravity", "Gravity in m/s², pointing down. Must be on for a free surface: without it the water floats."),
    ("vof.dt.max_interface_courant", "Largest movement of the water surface per time step, in cells. 0.25 is the safe value for water impact; 0.5 is fine for slow sloshing."),
    ("vof.dt.max_alpha_substeps", "Most sub-steps the water surface may take within one flow step. Above 1 the flow Courant limit sets the time step and the surface Courant limit is met per sub-step; 1 keeps the surface limit on the time step."),
    ("vof.dt.max_courant", "Largest movement of the flow per time step, in cells, anywhere in the domain."),
    ("vof.outlet.level", "Still water level outside an open side, as a height in metres. Water flows in below it and out above it until the inside matches."),
    ("vof.outlet.pressure", "Air pressure at the top of the domain in Pa (gauge); 0 for open air. The same value as the top boundary."),
    ("vof.damping.length", "Length of the damping zone in metres, measured inwards from the side it protects. About one wavelength of the waves that reach it."),
    ("vof.damping.strength", "How hard the flow is slowed at the outer end of the zone, in 1/s. Around 2π divided by the wave period; much stronger values make the start of the zone reflect waves."),
    ("vof.scheme", "How the water surface is moved between cells. Keep CICSAM unless you want to compare with STAR-CCM+ (HRIC)."),
];

/// What the solver sees on the mesh at hand when a free-surface case is set up, for the notes of the
/// run ([`super::case::check`]). Each issue explains the problem in plain words and, where possible,
/// carries a one-click fix as a command of the shared command layer. `physics` is the name of the
/// physics object in the case (its node is `physics/<name>`).
pub fn check(s: &TwoPhase, dt: Option<f64>, physics: &str) -> Vec<Issue> {
    let mut out = Vec::new();
    let node = NodePath::from(format!("physics/{physics}"));
    let g = s.gravity();
    let ph = s.settings.phases;
    // a cavitating liquid fills the domain, and surface tension holds a drop together: they
    // need no gravity
    if norm(g) < 1e-9 && s.cavitation.is_none() && s.surface_tension.is_none() {
        out.push(
            Issue::error(
                node.clone(),
                "Gravity is off, so the water has no weight and will not stay in the tank or fall.",
            )
            .rule("vof.gravity.missing")
            .fix(
                "Turn gravity on (9.81 m/s² downwards)",
                "physics.set",
                json!({ "name": physics, "gravity": [0.0, 0.0, -9.80665] }),
            ),
        );
    }
    if ph.rho_water <= ph.rho_air {
        out.push(
            Issue::error(
                node.clone(),
                format!(
                    "The water density ({} kg/m³) is not larger than the air density ({} kg/m³).",
                    ph.rho_water, ph.rho_air
                ),
            )
            .rule("vof.phases.density_order"),
        );
    }
    if s.water_volume() <= 0.0 {
        out.push(
            Issue::warning(node.clone(), "There is no water in the domain at the start.")
                .rule("vof.water.none")
                .fix(
                    "Fill with calm water up to z = 0",
                    "physics.set",
                    json!({ "name": physics, "initial": { "type": "calm_water", "level": 0.0 } }),
                ),
        );
    }
    if let Some(dt) = dt {
        let (_, ico) = s.courant(dt);
        if ico > 0.5 {
            out.push(
                Issue::warning(
                    NodePath::from("solver/time step"),
                    format!("The water surface moves {ico:.2} cells per time step; above 0.5 it smears and impact pressures come out too low."),
                )
                .rule("vof.dt.interface_courant")
                .fix(
                    "Let FluidCraft choose the time step",
                    "value.reset",
                    json!({ "node": format!("physics/{physics}"), "field": "time_step" }),
                ),
            );
        }
    }
    out.extend(open_boundary_checks(s));
    out.extend(super::cavitation::preflight(s, physics));
    out.extend(super::multi::preflight(s, physics));
    out.extend(super::surface_tension::preflight(s, dt, physics));
    let (irregular, band, worst) = surface_band_quality(s);
    if band > 0 && irregular as f64 > 0.05 * band as f64 {
        let mut issue =
            Issue::new(
                Severity::Info,
                NodePath::from("mesh"),
                format!(
                    "{irregular} of the {band} cell faces at the water surface are skewed or not at right angles. Waves lose height about twice as fast on such cells."
                ),
            )
            .rule("vof.mesh.surface_band")
            .hint("Refine the mesh at the water line with regular, flat layers of cells (a free-surface refinement band).");
        if let Some(p) = worst {
            issue = issue.at(p);
        }
        out.push(issue);
    }
    out
}

/// Number of internal faces in the free-surface band that are irregular (more than 2°
/// between the face normal and the line between the cell centres, or the face centre more than
/// 2 % of that distance off the line), and the number of faces in the band. On rows and columns
/// that wave a standing wave falls to 0.942 of its height in half a period, on straight ones to
/// 0.97 (VALIDATION.md, "Cells that slant").
pub fn surface_band_quality(s: &TwoPhase) -> (usize, usize, Option<[f64; 3]>) {
    let m = &s.m;
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sf = m.mesh.face_areas();
    let fc = m.mesh.face_centres();
    let cc = m.mesh.cell_centres();
    let a = &s.alpha.cells;
    let surface = |c: usize| a[c] > 1e-3 && a[c] < 1.0 - 1e-3;
    let (mut bad, mut band) = (0, 0);
    let mut worst: Option<([f64; 3], f64)> = None;
    for f in 0..m.n_internal() {
        let (p, n) = (own[f], nb[f]);
        if !(surface(p) || surface(n) || (a[p] - a[n]).abs() > 0.5) {
            continue;
        }
        band += 1;
        let d = m.delta[f];
        let cos = dot(d, sf[f]) / (norm(d) * norm(sf[f]));
        let off = norm(cross(sub(fc[f], cc[p]), d)) / (norm(d) * norm(d));
        if cos < 2f64.to_radians().cos() || off > 0.02 {
            bad += 1;
            let score = (1.0 - cos) + off;
            if worst.is_none_or(|(_, w)| score > w) {
                worst = Some((fc[f], score));
            }
        }
    }
    (bad, band, worst.map(|w| w.0))
}

/// The lowest and the highest point of patch `k`, as heights against gravity.
pub(super) fn heights(s: &TwoPhase, k: usize) -> (f64, f64) {
    let mesh = &s.m.mesh;
    let points = mesh.patches()[k].faces().flat_map(|f| mesh.face(f)).map(|&i| s.height(mesh.points()[i]));
    points.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), h| (a.min(h), b.max(h)))
}

/// Checks of the "open to calm sea" sides and the damping zones.
fn open_boundary_checks(s: &TwoPhase) -> Vec<Issue> {
    let mut out = Vec::new();
    let m = &s.m;
    let cc = m.mesh.cell_centres();
    for &(k, _, level) in &s.atmosphere {
        let Some(l) = level else { continue };
        let patch = &m.mesh.patches()[k];
        let (lo, hi) = heights(s, k);
        let node = NodePath::from(format!("boundaries/{}", patch.name));
        if l <= lo || l >= hi {
            out.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "The water level outside '{}' ({l} m) is {} the whole boundary ({lo:.3} to {hi:.3} m), so only {} can flow through it.",
                        patch.name,
                        if l <= lo { "below" } else { "above" },
                        if l <= lo { "air" } else { "water" }
                    ),
                )
                .rule("vof.outlet.level_outside")
                .hint("Set the outside water level to the still water level of the sea, which normally lies between the bottom and the top of this side."),
            );
        }
        // Is there a damping zone reaching this patch, or with waves one that takes them in?
        let fc = m.mesh.face_centres();
        let covered = s
            .damping_zones
            .iter()
            .any(|z| patch.faces().any(|f| z.rate(fc[f]) > 0.0));
        if !covered && !s.forcing_zones.iter().any(|z| patch.faces().any(|f| z.rate(fc[f]) > 0.0)) {
            out.push(
                Issue::warning(
                    node,
                    format!(
                        "Waves reflect from the open side '{}' back into the domain.",
                        patch.name
                    ),
                )
                .rule("vof.outlet.no_damping")
                .hint("Add a damping zone in front of it, about one wavelength long."),
            );
        }
    }
    for (i, z) in s.damping_zones.iter().enumerate() {
        let cells = (0..m.n_cells()).filter(|&c| z.rate(cc[c]) > 0.0).count();
        let span = norm(z.direction).max(1e-300);
        let along: Vec<f64> = (0..m.n_cells())
            .filter(|&c| z.rate(cc[c]) > 0.0)
            .map(|c| dot(sub(cc[c], z.start), z.direction) / span)
            .collect();
        // Cell layers along the zone: extent of the cell centres over the smallest spacing.
        let layers = if along.len() < 2 {
            along.len() as f64
        } else {
            let (a, b) = along
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
            (b - a) / min_spacing(&along) + 1.0
        };
        if cells == 0 || layers < 10.0 {
            out.push(
                Issue::warning(
                    NodePath::from(format!("physics/damping zone {}", i + 1)),
                    format!("Damping zone {} spans only about {:.0} cells, too few to slow waves gradually; they reflect from it instead.", i + 1, layers),
                )
                .rule("vof.damping.too_short")
                .hint("Make the zone longer (about one wavelength) or the mesh finer there, so it spans at least 10 cells."),
            );
        }
        if z.strength <= 0.0 {
            out.push(
                Issue::warning(
                    NodePath::from(format!("physics/damping zone {}", i + 1)),
                    format!("Damping zone {} has no strength, so it does nothing.", i + 1),
                )
                .rule("vof.damping.no_strength")
                .hint("A strength of about 2π divided by the wave period is a good start."),
            );
        }
    }
    out
}

/// Smallest gap between distinct sorted values (cell spacing along a zone).
fn min_spacing(x: &[f64]) -> f64 {
    let mut v = x.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    v.windows(2)
        .map(|w| w[1] - w[0])
        .filter(|d| *d > 1e-9)
        .fold(f64::INFINITY, f64::min)
}
