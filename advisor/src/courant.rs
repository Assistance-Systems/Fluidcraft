// SPDX-License-Identifier: AGPL-3.0-or-later
//! Courant number advice for transient finite-volume runs, free surface included: before a run
//! (`bp.time.courant`: your own time step on the smallest cell; `bp.time.courant_limit`: Courant
//! limits you raised above what the scheme tolerates) and after it (`bp.run.courant`: the
//! Courant number the run reached, and where; a run that failed with a high one). The
//! lattice Boltzmann solver has no time step to set: its lattice speed is the solver's own.
//! The LES and DES rule is `bp.les.courant`, the sliding-mesh one `bp.time.sliding_courant`;
//! the catalog entries are in `rules.rs`.

use crate::{Facts, SolverKind};
use fluidcraft_case::setup::Time;
use fluidcraft_case::units::{point, written};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The flow Courant number above which a pressure-based scheme with one or two inner
/// iterations a step gets inaccurate and the run risks diverging (Ferziger and Perić 2002;
/// the STAR-CCM+ and Fluent guides keep the implicit-unsteady Courant number near 1).
pub const FLOW_LIMIT: f64 = 1.0;
/// With this many inner iterations a step or more, a time step may take a larger Courant
/// number: the limit then is [`FLOW_LIMIT_ITERATED`].
pub const ITERATED_FROM: usize = 5;
pub const FLOW_LIMIT_ITERATED: f64 = 5.0;
/// The Courant number at the free surface above which the explicit transport of the volume
/// fraction is unstable (Ubbink and Issa 1999; the VOF guides: 0.5 at most, 0.25 for a sharp
/// interface).
pub const INTERFACE_LIMIT: f64 = 0.5;

/// What the setup says about the Courant number of a run in time before it runs.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CourantPlanFacts {
    /// Physics name (tree node `physics/<name>`).
    pub physics: String,
    /// The physics has a free surface (VOF).
    pub free_surface: bool,
    /// The fastest speed the flow is expected to have, m/s: the fastest inlet, the free stream,
    /// the starting velocity or a moving body's speed.
    pub speed: f64,
    /// The smallest cell of the mesh along the flow, m, when it is known before meshing (the
    /// planned sizes of an automated or sea mesh).
    pub cell: Option<f64>,
    /// The cells at the free surface, m (None: not known before meshing).
    pub interface_cell: Option<f64>,
    /// Sub-steps the volume fraction takes within a time step (None: 1). The interface Courant
    /// number of each is the full step's divided by this.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alpha_substeps: Option<u32>,
    /// The most inner iterations a time step takes.
    pub max_inner_iterations: usize,
    /// The largest Courant number of adaptive time steps you set yourself (None: automatic).
    pub target_max: Option<f64>,
}

impl CourantPlanFacts {
    /// The Courant number a fixed time step `dt` gives on the smallest cell, and at the free
    /// surface (each sub-step's).
    pub fn flow_courant(&self, dt: f64) -> Option<f64> {
        self.cell.map(|h| self.speed * dt / h)
    }

    pub fn interface_courant(&self, dt: f64) -> Option<f64> {
        self.interface_cell.map(|h| self.speed * dt / h / f64::from(self.alpha_substeps.unwrap_or(1).max(1)))
    }

    /// The largest flow Courant number the scheme tolerates with this many inner iterations.
    pub fn flow_limit(&self) -> f64 {
        if self.max_inner_iterations >= ITERATED_FROM {
            FLOW_LIMIT_ITERATED
        } else {
            FLOW_LIMIT
        }
    }
}

/// How the Courant number of the latest run in time went.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CourantRunFacts {
    /// The largest flow Courant number any step had, and the last step's.
    pub max_flow: f64,
    pub last_flow: f64,
    /// The same at the free surface (VOF), for the full time step.
    pub max_interface: Option<f64>,
    pub last_interface: Option<f64>,
    /// Where the Courant number was largest at the end of the run, m, and the share of the
    /// cells above 1 there (0 to 1).
    pub flow_at: Option<[f64; 3]>,
    pub interface_at: Option<[f64; 3]>,
    pub above_one: Option<f64>,
    /// The flow Courant numbers here are those of the cells that limit a time step. The thin cells along
    /// walls are left out: they have Courant numbers in the hundreds at the time step FluidCraft
    /// chooses, and the flow goes along them.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub away_from_walls: bool,
    /// The time step of the last step, s.
    pub last_dt: Option<f64>,
    /// Sub-steps of the volume fraction (None: 1): the interface limit applies to each.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alpha_substeps: Option<u32>,
}

impl CourantRunFacts {
    fn substeps(&self) -> f64 {
        f64::from(self.alpha_substeps.unwrap_or(1).max(1))
    }

    /// The interface Courant number of one alpha sub-step: the largest of the run, or the last.
    fn interface(&self, last: bool) -> Option<f64> {
        let c = if last { self.last_interface } else { self.max_interface };
        c.map(|c| c / self.substeps())
    }
}

/// `x` with three significant digits, in plain words.
pub(crate) fn short(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    if x.abs() >= 1e4 || x.abs() < 1e-3 {
        return format!("{x:.2e}");
    }
    let decimals = (2 - x.abs().log10().floor() as i32).max(0) as usize;
    let t = format!("{x:.decimals$}");
    if t.contains('.') { t.trim_end_matches('0').trim_end_matches('.').to_string() } else { t }
}

pub(crate) fn place(at: Option<[f64; 3]>) -> String {
    at.map_or(String::new(), |p| format!(" near {}", point(p, "m", short)))
}

/// Why a high Courant number matters, for the issue texts.
const WHY: &str = "information then jumps more than a cell in a step: explicit parts (the free surface's transport, explicit sources) turn unstable and implicit ones inaccurate, which is a common cause of divergence";

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    if f.solver != SolverKind::Fv || !f.physics.as_ref().is_some_and(|p| p.time == Time::Transient) {
        return;
    }
    if let Some(p) = &f.courant {
        before(f, p, v);
    }
    after(f, v);
}

/// Your own time step on the smallest cell, and the Courant limits you raised.
fn before(f: &Facts, p: &CourantPlanFacts, v: &mut Vec<Issue>) {
    let node = NodePath::new(&["physics", p.physics.as_str()]);
    let reset_dt = |i: Issue| i.fix("Let FluidCraft choose the time step", "value.reset", json!({"node": format!("physics/{}", p.physics), "field": "time_step"}));
    if let Some(dt) = f.time.user_dt.filter(|dt| *dt > 0.0 && p.speed > 0.0) {
        let flow = p.flow_courant(dt).filter(|c| *c > FLOW_LIMIT);
        let iface = p.interface_courant(dt).filter(|c| p.free_surface && *c > INTERFACE_LIMIT);
        if flow.is_some() || iface.is_some() {
            let mut what = vec![];
            if let Some(c) = flow {
                what.push(format!("{} in the smallest cell (flow {}, cell {})", short(c), written(p.speed, "m/s", short), written(p.cell.unwrap_or(0.0), "m", short)));
            }
            if let Some(c) = iface {
                what.push(format!("{} at the free surface{}, where the explicit transport of the volume fraction needs 0.5 at most, 0.25 for a sharp interface", short(c), if p.alpha_substeps.is_some_and(|n| n > 1) { " (each sub-step)" } else { "" }));
            }
            // a step that keeps the worse of them at its limit
            let wanted = [flow.map(|c| FLOW_LIMIT / c), iface.map(|c| 0.25 / c)].into_iter().flatten().fold(1.0, f64::min);
            let suggested = fluidcraft_case::solver::two_digits(dt * wanted);
            v.push(reset_dt(
                Issue::warning(node.clone(), format!("your time step of {} s gives a Courant number of about {}: {WHY}", short(dt), what.join(" and ")))
                    .rule("bp.time.courant")
                    .hint(format!("let FluidCraft choose the time step, or use {} s or shorter (an estimate from the planned mesh; the run shows the Courant number as it goes)", short(suggested))),
            ));
        }
    }
    if let Some(co) = p.target_max.filter(|c| *c > p.flow_limit()) {
        let limit = p.flow_limit();
        v.push(
            Issue::warning(
                node,
                format!(
                    "adaptive time steps are allowed a largest Courant number of {} but with {} inner iteration{} a step the scheme tolerates about {}: {WHY}",
                    short(co),
                    p.max_inner_iterations,
                    if p.max_inner_iterations == 1 { "" } else { "s" },
                    short(limit)
                ),
            )
            .rule("bp.time.courant_limit")
            .fix("Lower the largest Courant number", "value.set", json!({"node": format!("physics/{}", p.physics), "field": "time_stepping", "value": {"target_max_courant": limit.min(if p.free_surface { 0.5 } else { 1.0 })}}))
            .hint("or reset the time stepping to its automatic choice; raise the inner iterations of a time step (Stopping criteria) to take a larger Courant number"),
        );
    }
}

/// What the latest run reached, and a run that failed with a high Courant number.
fn after(f: &Facts, v: &mut Vec<Issue>) {
    let (Some(run), Some(c)) = (f.run.as_ref(), f.run.as_ref().and_then(|r| r.courant.as_ref())) else { return };
    let Some(p) = f.physics.as_ref() else { return };
    let failed = run.failed.is_some();
    // a run that ended is judged by what its inner iterations tolerate, one that failed by 1
    let limit = if failed { FLOW_LIMIT } else { f.courant.as_ref().map_or(FLOW_LIMIT, |x| x.flow_limit()) };
    let node = NodePath::new(&["physics", p.name.as_str()]);
    let (flow, flow_last) = (c.max_flow, c.last_flow);
    let high_flow = |x: f64| x.is_finite() && x > limit;
    let high_iface = |x: Option<f64>| x.is_some_and(|x| x > INTERFACE_LIMIT);
    let diverged_at_high = failed && (high_flow(flow_last) || high_iface(c.interface(true)) || high_flow(flow) || high_iface(c.interface(false)));
    if !(diverged_at_high || (!failed && (high_flow(flow) || high_iface(c.interface(false))))) {
        return;
    }
    let mut what = vec![];
    if high_flow(flow) {
        what.push(format!(
            "the Courant number{} reached {}{}{}",
            if c.away_from_walls { " away from walls" } else { "" },
            short(flow),
            place(c.flow_at),
            c.above_one.filter(|a| *a > 0.0).map_or(String::new(), |a| format!(", with {:.0} % of the cells above 1 at the end", 100.0 * a))
        ));
    }
    if let Some(i) = c.interface(false).filter(|i| *i > INTERFACE_LIMIT) {
        what.push(format!("the Courant number at the free surface reached {}{}{}", short(i), place(c.interface_at), if c.alpha_substeps.is_some_and(|n| n > 1) { " per volume-fraction sub-step" } else { "" }));
    }
    let text = what.join(", and ");
    // halved: the largest Courant number and time step the run was taking
    let dt = c.last_dt.filter(|d| *d > 0.0 && d.is_finite());
    let half_dt = dt.map(|d| fluidcraft_case::solver::two_digits(d / 2.0));
    let mut i = if failed {
        Issue::warning(node.clone(), format!("the run failed after {}: a Courant number this high is the likely cause: {WHY}", text))
    } else {
        Issue::warning(node.clone(), format!("{text}: {WHY}"))
    }
    .rule("bp.run.courant");
    let reset_dt = json!({"node": format!("physics/{}", p.name), "field": "time_step"});
    i = if f.time.user_dt.is_some() {
        match half_dt {
            Some(h) => i.fix(format!("Halve the time step to {} s", short(h)), "value.set", json!({"node": format!("physics/{}", p.name), "field": "time_step", "value": h})),
            None => i.fix("Let FluidCraft choose the time step", "value.reset", reset_dt),
        }
    } else {
        // adaptive time steps: half the Courant limit and half the largest step
        let co = f.courant.as_ref().and_then(|x| x.target_max).or(Some(if p.free_surface { 0.5 } else { FLOW_LIMIT }));
        match (co, half_dt) {
            (Some(co), Some(h)) => {
                let co = fluidcraft_case::solver::two_digits(co / 2.0);
                i.fix(format!("Lower the largest Courant number to {co} and the largest time step to {} s", short(h)), "value.set", json!({"node": format!("physics/{}", p.name), "field": "time_stepping", "value": {"target_max_courant": co, "max_dt": h}}))
            }
            _ => i.hint("use a shorter time step, or lower the largest Courant number of the time stepping (physics > Time stepping)"),
        }
    };
    v.push(i.hint(format!("look at the mesh{}: a few very small or stretched cells, or a fast jet through a fine cell, set the Courant number; the Courant number is in the status bar and a report (Maximum Courant number) while the run goes", place(c.flow_at.or(c.interface_at)))));
}
