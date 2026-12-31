// SPDX-License-Identifier: AGPL-3.0-or-later
//! Makes the case's wind tunnel ready for a study of the wind comfort round its buildings
//! ([`fluidcraft::wind_site`]), in one step.

use super::{bad, busy, state, tidy};
use crate::commands::{run_inside, ApiError, NoParams, Output};
use crate::session::Session;
use fluidcraft::case::SolverMethod;
use fluidcraft::model::WindRoundBuildings;
use fluidcraft::preflight::Level;
use fluidcraft::wind_site::{Site, Wish};
use fluidcraft_case::units::In;
use fluidcraft_case::wind::Land;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

/// What runs a study.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum StudySolver {
    /// The steady flow with a turbulence model on a mesh with fine cells where people walk.
    #[default]
    FiniteVolume,
    /// The lattice Boltzmann method on the graphics card: the flow in time, with the gusts that a wind over that land
    /// carries with it.
    Lattice,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct Prepare {
    /// The land round the buildings, which the wind comes in over: `sea` (a roughness length of 0.0002 m), `open` (flat
    /// land with grass, 0.03 m), `farmland` (0.1 m), `suburb` (also a village or a wood, 0.5 m) or `city` (1 m).
    /// Default: that of the wind the inlet has already, or else a suburb.
    pub land: Option<Land>,
    /// The roughness length of the land, m, in place of `land`.
    pub roughness_length: Option<f64>,
    /// `draft` (a first look), `standard` or `final`. Default: the case's fidelity.
    pub level: Option<Level>,
    /// The size of the cells people walk among, m. Default: 0.6 m at Standard, so that the height the wind is judged at
    /// is in the third cell, twice that at Draft and half at Final; larger where the buildings cover much ground, and on a
    /// lattice where a graphics card has no room for that many.
    pub cell_size: Option<f64>,
    /// `finite_volume` or `lattice`. Default: finite volumes.
    #[serde(default)]
    pub solver: StudySolver,
}

/// What was done to the case, in sentences.
fn done(s: &Session, site: &Site) -> Vec<String> {
    let m = |v: f64| format!("{}", In(tidy(v, if v < 10.0 { 2 } else { 0 }), "m"));
    let region = s.case.setup.regions.get(0);
    let ground = region.and_then(|r| r.boundaries.iter().find(|b| b.surfaces.iter().any(|f| f == "domain/z-"))).map(|b| b.name.clone()).unwrap_or_default();
    let wind = region.and_then(|r| r.main_inlet()).and_then(|b| b.wind);
    let land = Land::nearest(site.roughness_length);
    let like = if land.roughness_length() == site.roughness_length { format!(" ({})", land.label().to_lowercase()) } else { String::new() };
    let mut v = vec![
        format!("The ground is \"{ground}\", at the foot of the buildings, with a roughness length of {}{like}.", In(site.roughness_length, "m")),
        format!(
            "The wind comes in over that land: {} {} above the ground, less below. The study scales it to the wind of the place.",
            In(tidy(s.case.tunnel.speed, 2), "m/s"),
            m(wind.map_or(10.0, |w| w.reference_height))
        ),
        format!(
            "The tunnel has {} in front of the buildings, {} behind them and {} to each side and above. The tallest is {} high, and they fill at most {} % of its cross-section.",
            m(site.upstream),
            m(site.downstream),
            m(site.sides),
            m(site.tall),
            tidy(100.0 * site.blockage, 1)
        ),
    ];
    v.push(match s.case.solver.method {
        SolverMethod::Lbm { .. } => {
            let gusts = wind.and_then(|w| Some(w.gusts?.of(&w, 1.0)));
            let swings = gusts.map_or(String::new(), |g| {
                format!(" Gusts come in with the wind: {} above the ground it swings by {} % of its speed, in gusts {} long.", m(g.height), tidy(100.0 * g.along, 0), m(g.length))
            });
            let far = site.lattice_cell * f64::from(1 << site.lattice_boxes);
            let cells = match site.lattice_boxes {
                0 => format!("The lattice has cells of {} everywhere.", m(site.lattice_cell)),
                _ => format!("The lattice has cells of {} where people walk and round the buildings, and of {} far from them.", m(site.lattice_cell), m(far)),
            };
            format!("{cells}{swings}")
        }
        _ => format!(
            "The cells are {} where people walk, {} on the buildings, {} on the land round them and up to {} in the air far from everything.",
            m(site.cell),
            m(site.wall_cell),
            m(site.land_cell),
            m(site.far_cell)
        ),
    });
    v
}

pub(super) fn prepare(s: &mut Session, p: Prepare) -> Result<Output, ApiError> {
    busy(s)?;
    if s.running() {
        return Err(state("a run is going; stop it first (run.stop)"));
    }
    let roughness_length = match (p.land, p.roughness_length) {
        (Some(_), Some(_)) => return Err(bad("give land or roughness_length, not both")),
        (Some(l), None) => Some(l.roughness_length()),
        (None, Some(z)) if !(1e-6..=5.0).contains(&z) => {
            return Err(bad(format!("a roughness length of {z}: the sea has 0.0002 m and the middle of a large town 2 m", z = In(z, "m"))))
        }
        (None, z) => z,
    };
    let wish = Wish { roughness_length, level: p.level, cell: p.cell_size, lattice: p.solver == StudySolver::Lattice };
    // the buildings of a file read straight into the tunnel are a part first, which can be turned
    let was = (s.case.clone(), s.part.clone());
    let kept = crate::commands::keep_stl_part(s)?;
    let site = match fluidcraft::wind_site::prepare(&mut s.case, &wish) {
        Ok(site) => site,
        Err(e) => {
            (s.case, s.part) = was;
            return Err(state(e));
        }
    };
    let mut r = super::plan(s, NoParams {})?;
    if let Some(note) = kept {
        r.json["note"] = json!(note);
    }
    r.json["did"] = json!(done(s, &site));
    r.json["level"] = json!(site.level);
    Ok(r)
}

/// The rest of a new case of the template for the wind comfort round buildings: those of a map, the tunnel made ready
/// for them, and the wind of the place. `not_read` is why the buildings could not be read, if they could not. Returns
/// what was done and what was not.
pub(crate) fn of_template(s: &mut Session, w: &WindRoundBuildings, not_read: &mut Option<String>) -> Vec<String> {
    let mut notes = vec![];
    if w.from_a_map() {
        match run_inside(s, "geometry.import_buildings", json!({"path": w.buildings})) {
            Ok(r) => notes.extend(r.json["credit"].as_str().map(str::to_string)),
            Err(e) => *not_read = Some(e.message),
        }
    }
    let texts = |v: &Value| v.as_array().into_iter().flatten().filter_map(Value::as_str).map(str::to_string).collect::<Vec<_>>();
    if not_read.is_some() {
        notes.push("the tunnel is not ready yet: wind_comfort.prepare makes it so when the buildings are there".into());
    } else {
        match run_inside(s, "wind_comfort.prepare", json!({"land": w.land, "level": w.level.unwrap_or(Level::Draft)})) {
            Ok(r) => notes.extend(texts(&r.json["did"])),
            Err(e) => notes.push(format!("the tunnel could not be made ready for the buildings: {}", e.message)),
        }
    }
    if let Some(path) = &w.weather {
        if let Err(e) = run_inside(s, "wind_comfort.climate", json!({"path": path})) {
            notes.push(format!("the wind of the place could not be read: {}", e.message));
        }
    }
    notes
}
