// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules for rotors on their blade elements (`bp.blade.*`, `bp.line.*`): propeller disks
//! whose force comes from their blade sections, and actuator lines. They check the cells an
//! automated mesh gives the rotor, an actuator line's time step, Gaussian width and points, the
//! thin-aerofoil default, and after a run whether the angle of attack left the polars. The
//! solver checks the mesh it actually gets when it builds a rotor.

use crate::{Facts, SolverKind};
use fluidcraft_case::blades::{LEAST_POINTS, THIN_AEROFOIL_CD, WIDTH_CELLS};
use fluidcraft_case::units::{range, In};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::f64::consts::PI;

/// Fewer cells than this along a blade-element disk's radius and the tip loss's fall falls in
/// too few of them.
pub const DISK_CELLS_ALONG_RADIUS: f64 = 20.0;
/// Fewer cells than this along an actuator line rotor's radius (30 across the rotor) and the
/// rotor is too coarse; Troldborg (2008) resolved it with 30.
pub const LINE_CELLS_ALONG_RADIUS: f64 = 15.0;
/// Fewer points than this along an actuator line and the tip loss's fall (the outer fifth of
/// the blade) holds fewer than five of them.
pub const LINE_POINTS: u32 = 25;
/// Wider than this many cells and an actuator line's Gaussian smears more than it needs to.
pub const MOST_WIDTH_CELLS: f64 = 4.0;

/// A rotor on its blade elements: a propeller disk in mode `blade_element` or an actuator line.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct BladeFacts {
    /// Region and zone (tree node `regions/<region>/zones/<zone>`).
    pub region: String,
    pub zone: String,
    /// An actuator line (true) or a propeller disk on its blade elements.
    pub line: bool,
    /// Tip and hub radius, m, and rotation rate, rev/s.
    pub radius: f64,
    pub hub: f64,
    pub rps: f64,
    /// The automated mesh and the cell size it gives the rotor: its base size, halved down to
    /// the finest refinement zone that holds the rotor's centre, m. None for other meshes.
    pub mesh: Option<(String, f64)>,
    /// An actuator line's points along each blade and Gaussian width ε (m), when set (None:
    /// FluidCraft's: one point per cell along the blade, at least 20, and two cells).
    pub points: Option<u32>,
    pub width: Option<f64>,
    /// The blade's chord at 70 % of the radius, m.
    pub chord: f64,
    /// The blade has no polars, so its sections take the thin-aerofoil default.
    pub default_polar: bool,
    /// The latest run's warning that the angle of attack left the polars, when it gave one.
    pub beyond_polars: Option<String>,
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    if f.solver != SolverKind::Fv {
        return;
    }
    for b in &f.blades {
        let node = NodePath::new(&["regions", &b.region, "zones", &b.zone]);
        let what = if b.line { format!("actuator line \"{}\"", b.zone) } else { format!("blade-element disk \"{}\"", b.zone) };
        if b.line {
            line_cells(b, &node, &what, v);
            time_step(f, b, &node, &what, v);
            width(b, &node, &what, v);
            points(b, &node, &what, v);
        } else {
            disk_cells(b, &node, &what, v);
        }
        if b.default_polar {
            v.push(
                Issue::info(
                    node.clone(),
                    format!(
                        "{what}'s blade has no polars, so its sections take thin-aerofoil theory: C_L = 2π α with a fixed C_D = {THIN_AEROFOIL_CD}, no camber and no stall; its loads are a first estimate"
                    ),
                )
                .rule("bp.blade.polar_default")
                .hint("give the sections' polars (lift and drag against the angle of attack, at the rotor's Reynolds number), or start from a published rotor (zone.blade_preset)"),
            );
        }
        if let Some(note) = &b.beyond_polars {
            v.push(
                Issue::warning(node.clone(), format!("the latest run found: {note}"))
                    .rule("bp.blade.polar_range")
                    .hint("extend the polars past stall (measured data, or the extrapolation of Viterna & Corrigan 1982), or check the pitch, the rotation rate and its sense"),
            );
        }
    }
}

/// The cell size (m) and mesh name the automated mesh gives a rotor, when it does.
fn cell(b: &BladeFacts) -> Option<(&str, f64)> {
    b.mesh.as_ref().filter(|(_, h)| *h > 0.0 && b.radius > 0.0).map(|(m, h)| (m.as_str(), *h))
}

/// A blade-element disk with fewer than [`DISK_CELLS_ALONG_RADIUS`] cells along its radius (fewer
/// than 10 is `bp.disk.cells`'s).
fn disk_cells(b: &BladeFacts, node: &NodePath, what: &str, v: &mut Vec<Issue>) {
    let Some((mesh, h)) = cell(b) else { return };
    let radial = b.radius / h;
    if !(fluidcraft_case::zones::CELLS_ALONG_RADIUS..DISK_CELLS_ALONG_RADIUS).contains(&radial) {
        return;
    }
    v.push(
        Issue::info(
            node.clone(),
            format!(
                "{what} gets cells of {h:.3} from mesh \"{mesh}\", about {radial:.0} along its radius: the tip loss takes the blades' load from nearly full to zero over about the outer fifth of the radius, which then falls in {:.0} cells",
                radial / 5.0,
                h = In(h, "m")
            ),
        )
        .rule("bp.blade.cells")
        .hint(format!(
            "give mesh \"{mesh}\" a refinement zone around the disk (a cylinder a little larger than it) with cells of at most {:.3}, 20 along the radius",
            In(b.radius / DISK_CELLS_ALONG_RADIUS, "m")
        )),
    );
}

/// An actuator line rotor with fewer than [`LINE_CELLS_ALONG_RADIUS`] cells along its radius.
fn line_cells(b: &BladeFacts, node: &NodePath, what: &str, v: &mut Vec<Issue>) {
    let Some((mesh, h)) = cell(b) else { return };
    let radial = b.radius / h;
    if radial >= LINE_CELLS_ALONG_RADIUS {
        return;
    }
    v.push(
        Issue::warning(
            node.clone(),
            format!("{what} gets cells of {h:.3} from mesh \"{mesh}\", about {radial:.0} along its radius: too few to carry the blades' loading and their tip vortices", h = In(h, "m")),
        )
        .rule("bp.line.cells")
        .hint(format!(
            "give mesh \"{mesh}\" a refinement zone around the rotor and its near wake with cells of at most {:.3} (30 along the radius, as Troldborg 2008 used; at least {LINE_CELLS_ALONG_RADIUS:.0})",
            In(b.radius / 30.0, "m")
        )),
    );
}

/// An actuator line whose blade tips move more than a cell per time step.
fn time_step(f: &Facts, b: &BladeFacts, node: &NodePath, what: &str, v: &mut Vec<Issue>) {
    let (Some((mesh, h)), Some(dt)) = (cell(b), f.time.user_dt) else { return };
    let tip = 2.0 * PI * b.rps * b.radius;
    if tip.is_nan() || tip <= 0.0 {
        return;
    }
    let cells = tip * dt / h;
    if cells <= 1.01 {
        return;
    }
    let want = h / tip;
    let mut i = Issue::warning(
        node.clone(),
        format!("{what}'s blade tips move {cells:.1} cells of mesh \"{mesh}\" ({h:.3}) per time step of {dt:.3e} s, so its lines jump over cells as they turn", h = In(h, "m")),
    )
    .rule("bp.line.time_step")
    .hint(format!(
        "take a time step of at most {want:.3e} s, one cell over the tip speed Ω R ({tip:.3}), or leave the time step to FluidCraft, which takes that",
        tip = In(tip, "m/s")
    ));
    if let Some(p) = &f.physics {
        i = i.fix(format!("Set the time step to {want:.3e} s"), "value.set", json!({"node": format!("physics/{}", p.name), "field": "time_step", "value": want}));
    }
    v.push(i);
}

/// The Gaussian width ε of an actuator line (m): its own, or two cells.
fn epsilon(b: &BladeFacts, h: f64) -> f64 {
    b.width.unwrap_or(WIDTH_CELLS * h)
}

/// An actuator line's Gaussian narrower than two cells, or wider than [`MOST_WIDTH_CELLS`].
fn width(b: &BladeFacts, node: &NodePath, what: &str, v: &mut Vec<Issue>) {
    let Some((mesh, h)) = cell(b) else { return };
    let eps = epsilon(b, h);
    let n = eps / h;
    let chord = if b.chord > 0.0 {
        format!(
            ". The best ε for the blade alone is 0.14 to 0.25 of its chord (Martínez-Tossas et al. 2017), here {}, which would take cells half that size",
            range(0.14 * b.chord, "to", 0.25 * b.chord, "m", |x| format!("{x:.3}"))
        )
    } else {
        String::new()
    };
    if n < 0.95 * WIDTH_CELLS {
        v.push(
            Issue::warning(
                node.clone(),
                format!("{what}'s Gaussian width ε = {eps:.3e} is {n:.1} cells of mesh \"{mesh}\": below 2 cells the loading along the blade oscillates", eps = In(eps, "m")),
            )
            .rule("bp.line.width")
            .hint(format!("widen ε to at least {:.3e} (2 cells), or leave it to FluidCraft{chord}", In(WIDTH_CELLS * h, "m"))),
        );
    } else if n > MOST_WIDTH_CELLS * 1.05 {
        v.push(
            Issue::info(node.clone(), format!("{what}'s Gaussian width ε = {eps:.3e} is {n:.1} cells of mesh \"{mesh}\": its force is smeared wider than the mesh needs, which smooths the blade's loading and thickens its wake", eps = In(eps, "m")))
                .rule("bp.line.width")
                .hint(format!("narrow ε towards 2 cells ({:.3e}), or leave it to FluidCraft{chord}", In(WIDTH_CELLS * h, "m"))),
        );
    }
}

/// An actuator line's points farther apart than its Gaussian is wide, or fewer than
/// [`LINE_POINTS`].
fn points(b: &BladeFacts, node: &NodePath, what: &str, v: &mut Vec<Issue>) {
    let span = b.radius - b.hub;
    if span.is_nan() || span <= 0.0 {
        return;
    }
    let h = cell(b).map(|(_, h)| h);
    let n = match (b.points, h) {
        (Some(n), _) => n,
        (None, Some(h)) => ((span / h).round() as u32).max(LEAST_POINTS),
        (None, None) => return,
    };
    let dr = span / n.max(1) as f64;
    let eps = b.width.or(h.map(|h| WIDTH_CELLS * h));
    if let Some(eps) = eps.filter(|e| dr > *e) {
        let ripple = 2.0 * (-(PI * eps / dr).powi(2)).exp();
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "{what}'s {n} points are {dr:.3e} apart, more than its Gaussian width ε = {eps:.3e}: its force ripples along the blade between them, by about {:.0} %",
                    100.0 * ripple,
                    dr = In(dr, "m"),
                    eps = In(eps, "m")
                ),
            )
            .rule("bp.line.points")
            .hint(format!("use at least {} points, or leave them to FluidCraft (one per cell along the blade)", (span / eps).ceil())),
        );
    } else if n < LINE_POINTS {
        v.push(
            Issue::info(
                node.clone(),
                format!("{what} has {n} points along each blade: the tip loss takes the load to zero over about the outer fifth of the blade, which then holds {} of them", n / 5),
            )
            .rule("bp.line.points")
            .hint(format!("use {LINE_POINTS} or more points, with cells to match (30 along the radius, as Troldborg 2008 used)")),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, Physics, TimeFacts};
    use fluidcraft_case::setup::{Time, Turbulence, WallTreatment};
    use fluidcraft_case::Severity;

    fn line() -> BladeFacts {
        BladeFacts { region: "Tunnel".into(), zone: "Rotor".into(), line: true, radius: 0.45, hub: 0.045, rps: 21.4, chord: 0.04, ..Default::default() }
    }

    fn found(b: BladeFacts, dt: Option<f64>) -> Vec<Issue> {
        let physics = Some(Physics {
            name: "Air".into(),
            time: Time::Transient,
            turbulence: Turbulence::Laminar,
            wall_treatment: WallTreatment::AllYPlus,
            free_surface: false,
            moving_body: false,
        });
        let f = Facts { solver: SolverKind::Fv, blades: vec![b], physics, time: TimeFacts { user_dt: dt, ..Default::default() }, ..Default::default() };
        let v = advise(&f);
        for i in &v {
            assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
        }
        v.into_iter().filter(|i| i.rule.starts_with("bp.blade.") || i.rule.starts_with("bp.line.")).collect()
    }

    fn rules_of(v: &[Issue]) -> Vec<&str> {
        v.iter().map(|i| i.rule.as_str()).collect()
    }

    #[test]
    fn a_well_set_actuator_line_raises_nothing() {
        // 30 cells along the radius, the tips (60.5 m/s) moving 0.9 cells per step
        let mut b = line();
        b.mesh = Some(("Auto".into(), 0.015));
        assert!(found(b, Some(2.2e-4)).is_empty());
    }

    #[test]
    fn a_coarse_actuator_line_is_found() {
        // 0.05 m cells: 9 along the radius, the automatic 20 points 0.02 m apart within ε = 0.1 m
        let mut b = line();
        b.mesh = Some(("Auto".into(), 0.05));
        let v = found(b, None);
        assert_eq!(rules_of(&v), ["bp.line.cells", "bp.line.points"], "{v:?}");
        assert!(v[0].severity == Severity::Warning && v[0].message.contains("about 9 along its radius"), "{v:?}");
        assert!(v[0].hint.as_deref().is_some_and(|h| h.contains("at most 0.015 m")), "{v:?}");
        assert!(v[1].severity == Severity::Info && v[1].message.contains("20 points"), "{v:?}");
    }

    #[test]
    fn a_time_step_that_lets_the_tips_jump_cells_is_found() {
        // tip speed 2π · 21.4 · 0.45 = 60.5 m/s: 1e-3 s takes the tip 4 cells of 0.015 m
        let mut b = line();
        b.mesh = Some(("Auto".into(), 0.015));
        let v = found(b, Some(1e-3));
        assert_eq!(rules_of(&v), ["bp.line.time_step"], "{v:?}");
        assert!(v[0].message.contains("4.0 cells"), "{v:?}");
        let fix = v[0].fix.as_ref().unwrap();
        assert_eq!(fix.command, "value.set");
        assert!((fix.params["value"].as_f64().unwrap() - 0.015 / (2.0 * PI * 21.4 * 0.45)).abs() < 1e-12, "{fix:?}");
    }

    #[test]
    fn a_gaussian_too_narrow_or_too_wide_and_points_too_far_apart_are_found() {
        let mut b = line();
        b.mesh = Some(("Auto".into(), 0.015));
        b.width = Some(0.02);
        let v = found(b.clone(), None);
        assert!(v.len() == 1 && v[0].rule == "bp.line.width" && v[0].severity == Severity::Warning && v[0].message.contains("1.3 cells"), "{v:?}");
        assert!(v[0].hint.as_deref().is_some_and(|h| h.contains("0.006 to 0.010 m")), "{v:?}");
        b.width = Some(0.1);
        let v = found(b.clone(), None);
        assert!(v.len() == 1 && v[0].rule == "bp.line.width" && v[0].severity == Severity::Info, "{v:?}");
        // 10 points 0.04 m apart under a Gaussian 0.03 m wide
        b.width = Some(0.03);
        b.points = Some(10);
        let v = found(b, None);
        assert!(v.len() == 1 && v[0].rule == "bp.line.points" && v[0].severity == Severity::Warning, "{v:?}");
        assert!(v[0].hint.as_deref().is_some_and(|h| h.contains("at least 14 points")), "{v:?}");
    }

    #[test]
    fn a_blade_element_disk_gets_its_cells_and_polars_checked() {
        let mut b = BladeFacts { line: false, rps: 10.0, ..line() };
        // 15 cells along the radius: info; 30: nothing; fewer than 10 is bp.disk.cells's
        b.mesh = Some(("Auto".into(), 0.03));
        let v = found(b.clone(), None);
        assert!(v.len() == 1 && v[0].rule == "bp.blade.cells" && v[0].message.contains("about 15 along"), "{v:?}");
        b.mesh = Some(("Auto".into(), 0.015));
        assert!(found(b.clone(), None).is_empty());
        b.mesh = Some(("Auto".into(), 0.09));
        assert!(found(b.clone(), None).is_empty());
        // the thin-aerofoil default, and after a run the angle of attack beyond the polars
        b.mesh = None;
        b.default_polar = true;
        b.beyond_polars = Some("blade-element disk \"Rotor\": at r/R = 0.30 the angle of attack (-7.7°) lies beyond the blade's polars".into());
        let v = found(b, None);
        assert_eq!(rules_of(&v), ["bp.blade.polar_default", "bp.blade.polar_range"], "{v:?}");
        assert!(v[1].severity == Severity::Warning && v[1].message.contains("r/R = 0.30"), "{v:?}");
    }

    #[test]
    fn the_lattice_boltzmann_solver_is_not_advised_on_blades() {
        let mut b = line();
        b.mesh = Some(("Auto".into(), 0.05));
        let f = Facts { solver: SolverKind::Lbm, blades: vec![b], ..Default::default() };
        assert!(advise(&f).iter().all(|i| !i.rule.starts_with("bp.line.")));
    }
}
