// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on the wind round buildings: a steady run under a wind that starts the same at every height, and for a study of
//! the wind comfort the room round the buildings, the cells where people walk, and a lattice whose wind has no gusts. The
//! catalog entries are in `rules.rs` (`bp.wind_comfort.*`, `bp.convergence.wind_start`).

use crate::rules::blockage_text;
use crate::{Facts, SolverKind};
use fluidcraft_case::setup::Time;
use fluidcraft_case::units::{written, In};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The wind over land or sea that comes into the case's region.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindFacts {
    pub region: String,
    /// The flow starts with the wind of the inlet at every height, or from another run.
    pub starts_from_it: bool,
    /// It carries gusts, which a lattice Boltzmann run follows.
    #[serde(default)]
    pub gusts: bool,
    /// The case's study of the wind comfort round its buildings.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub study: Option<WindStudyFacts>,
    /// The mesh has the cells of such a study: the case may be that of one of its directions, which has no study.
    #[serde(default)]
    pub for_people: bool,
}

/// A study of the wind comfort round buildings (`[wind_comfort]` of a case).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindStudyFacts {
    /// The height of the tallest building, m.
    pub tall: f64,
    /// The free length in front of the buildings, behind them, to the nearer side and above, m.
    pub room: [f64; 4],
    /// The share of the tunnel's cross-section that they fill as they stand in the case.
    pub blockage: f64,
    /// The height the wind is judged at, m, and the largest cells there close to the buildings (None: not known).
    pub height: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell: Option<f64>,
    /// The case has the fidelity Draft.
    pub draft: bool,
}

/// The least room in front of the buildings, behind them, to each side and above, in heights of the tallest (Tominaga et
/// al. 2008; COST 732 asks for 15 behind).
pub const ROOM: [f64; 4] = [5.0, 10.0, 5.0, 5.0];

impl Facts {
    /// The case is a study of the wind people on foot meet round buildings, or one of its directions: the forces on these
    /// are not what it asks, and the wind leaves their sharp corners at the same places whatever the first cell at the
    /// walls is.
    pub(crate) fn wind_study(&self) -> bool {
        self.wind.as_ref().is_some_and(|w| w.study.is_some() || w.for_people)
    }
}

fn short(x: f64) -> String {
    let k = 10f64.powi(1 - x.abs().max(1e-9).log10().floor() as i32);
    format!("{}", (x * k).round() / k)
}

/// Every finding on the wind round buildings.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(w) = &f.wind else { return };
    let region = NodePath::new(&["regions", &w.region]);
    let steady = f.solver == SolverKind::Fv && f.physics.as_ref().is_some_and(|p| p.time == Time::Steady);
    if steady && !w.starts_from_it {
        v.push(
            Issue::info(
                region.clone(),
                "the run starts with the same wind at every height, far too strong near the ground: it takes hundreds of iterations before the wind there has slowed down to the inlet's",
            )
            .rule("bp.convergence.wind_start")
            .fix("Start from the wind of the inlet", "region.initial", json!({"region": w.region, "initial": {"type": "from_inlets"}})),
        );
    }
    let Some(s) = &w.study else { return };
    let (solver, mesh) = match f.solver {
        SolverKind::Lbm => ("lattice", f.lattice.as_ref().map(|l| &l.mesh)),
        _ => ("finite_volume", f.fv_mesh.as_ref().map(|m| &m.mesh)),
    };
    let prepare = |i: Issue| i.fix("Make the tunnel ready for the buildings", "wind_comfort.prepare", json!({"solver": solver}));
    let names = ["in front of the buildings", "behind them", "beside them", "above them"];
    let little: Vec<String> = (0..4)
        .filter(|i| s.room[*i] < (ROOM[*i] - 0.01) * s.tall)
        .map(|i| format!("{} {} (at least {})", written(s.room[i], "m", short), names[i], written(ROOM[i] * s.tall, "m", short)))
        .collect();
    if !little.is_empty() {
        let text = format!("the tunnel is small for buildings {} high: {}", written(s.tall, "m", short), little.join(", "));
        v.push(prepare(Issue::warning(region.clone(), text).rule("bp.wind_comfort.room")));
    } else if s.blockage > 0.032 {
        let i = if s.blockage > 0.05 { Issue::warning(region.clone(), blockage_text(s.blockage)) } else { Issue::info(region.clone(), blockage_text(s.blockage)) };
        v.push(prepare(i.rule("bp.wind_comfort.room")));
    }
    // after the room: making the tunnel ready lets gusts in too
    if f.solver == SolverKind::Lbm && !w.gusts {
        v.push(
            Issue::warning(
                NodePath::new(&["solver"]),
                "the study of the wind comfort runs on a lattice under a wind without gusts: the ground takes no speed off it, so it blows too hard in the open, and the calm behind the buildings reaches too far",
            )
            .rule("bp.wind_comfort.lattice")
            .fix("Let gusts come in with the wind", "wind_comfort.prepare", json!({"solver": "lattice"})),
        );
    }
    if let Some(c) = s.cell.filter(|c| *c > 0.5 * s.height) {
        let mesh = mesh.map_or(region, |m| NodePath::new(&["meshes", m]));
        let cells = format!(
            "the cells are {} where people walk, so the wind {} up is taken from the {} cell above the ground",
            written(c, "m", short),
            In(s.height, "m"),
            if c > s.height { "first" } else { "second" }
        );
        let i = if c > s.height { Issue::warning(mesh, cells) } else { Issue::info(mesh, cells) }.rule("bp.wind_comfort.cells");
        v.push(match s.draft {
            true => i.fix("Set the fidelity to Standard", "case.level", json!({"level": "standard"})),
            false => i.fix("Make the cells there smaller", "wind_comfort.prepare", json!({"solver": solver, "cell_size": (100.0 * 0.48 * s.height).floor() / 100.0})),
        });
    }
}
