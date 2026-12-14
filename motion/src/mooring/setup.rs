// SPDX-License-Identifier: AGPL-3.0-or-later
//! From the case's mooring lines (`fluidcraft_case::mooring`) to a run's [`MooringSystem`], and
//! what Studio and the advisor show of a body's lines without a run ([`summary`]): each line's
//! pretension at the start, the offset–tension curves in surge, sway and heave, the mooring's
//! stiffness and the periods of the body on its lines.

use super::catenary::CatenaryLine;
use super::{natural_periods, Line, LineKind, MooringSystem, OffsetPoint};
use crate::math::Vec3;
use crate::state::Kinematics;
use fluidcraft_case::mooring::{LineType, MooringLine, Sea};
use fluidcraft_case::setup::{Body, Setup};
use serde::Serialize;

/// A case line as a run uses it, in the water and gravity of `sea`. Err says why it cannot be
/// used (the case checks report the same problems with their fixes).
pub fn line(l: &MooringLine, sea: &Sea) -> Result<Line, String> {
    let what = format!("mooring line \"{}\"", l.name);
    if let Some(p) = l.problem() {
        return Err(p);
    }
    if !(l.length > 0.0) && !(l.kind == LineType::Spring && l.length == 0.0) {
        return Err(format!("{what}: its length must be above zero"));
    }
    let kind = match l.kind {
        LineType::Catenary => {
            let w = l.weight_in_water(sea.density, sea.g()).ok_or_else(|| format!("{what}: give its weight in water, or its diameter and density"))?;
            if !(w > 0.0) {
                return Err(format!("{what}: its weight in water is {w:.1} N/m; a catenary needs a line that sinks"));
            }
            if sea.gravity.is_none() {
                return Err(format!("{what}: a catenary hangs by its weight, but the physics has no gravity"));
            }
            if !(l.ea > 0.0) {
                return Err(format!("{what}: its axial stiffness EA must be above zero"));
            }
            LineKind::Catenary { line: CatenaryLine { length: l.length, weight: w, ea: l.ea, seabed_friction: l.seabed_friction.max(0.0), seabed: true }, last: None }
        }
        LineType::Spring => {
            if !(l.stiffness > 0.0) {
                return Err(format!("{what}: its stiffness must be above zero"));
            }
            LineKind::Spring { stiffness: l.stiffness, rest: l.length, damping: l.damping.max(0.0), tension_only: l.tension_only }
        }
        LineType::Taut => {
            if !(l.ea > 0.0) {
                return Err(format!("{what}: its axial stiffness EA must be above zero"));
            }
            LineKind::Taut { ea: l.ea, length: l.length, damping: l.damping.max(0.0) }
        }
    };
    Ok(Line { name: l.name.clone(), anchor: l.anchor.into(), fairlead: l.fairlead.into(), kind, mbl: l.mbl.filter(|m| *m > 0.0) })
}

/// The lines of a case body as a run uses them; None when it has none. Err names every line
/// that cannot be used.
pub fn system(setup: &Setup, body: &Body) -> Result<Option<MooringSystem>, String> {
    if body.mooring.is_empty() {
        return Ok(None);
    }
    let sea = Sea::of(setup);
    let (mut lines, mut errors) = (vec![], vec![]);
    for l in body.mooring.iter() {
        match line(l, &sea) {
            Ok(x) => lines.push(x),
            Err(e) => errors.push(e),
        }
    }
    if !errors.is_empty() {
        return Err(format!("body \"{}\": {}", body.name, errors.join("; ")));
    }
    Ok(Some(MooringSystem::new(lines, body.cg.into(), sea.up().into())))
}

/// One line at the start, without a run.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct LineSummary {
    pub name: String,
    /// catenary line, spring or taut line.
    pub kind: String,
    /// Tension at the fairlead with the body where it starts, N.
    pub pretension: f64,
    /// Tension at the anchor, N.
    pub anchor_tension: f64,
    /// Length resting on the seabed, m (catenary).
    pub laid: f64,
    pub slack: bool,
    pub taut: bool,
    /// The anchor would be pulled up (no part of a catenary on the seabed).
    pub uplift: bool,
    /// Minimum breaking load, N.
    pub mbl: Option<f64>,
    /// Pretension as a share of the breaking load.
    pub share: Option<f64>,
}

/// What a body's lines do without a run: at its start position (where it is drawn, at rest),
/// and as it is moved from there along the world axes.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Summary {
    pub body: String,
    pub lines: Vec<LineSummary>,
    /// Total force of the lines on the body at the start, N (world axes).
    pub force: [f64; 3],
    /// Their moment about the centre of gravity, N·m.
    pub moment: [f64; 3],
    /// Stiffness K_ij = −∂F_i/∂x_j at the start, N/m (world axes).
    pub stiffness: [[f64; 3]; 3],
    /// Periods along x, y, z of the body's mass on the lines alone, s (no added mass, no
    /// hydrostatics: the heave period of a floating body is set by its water plane instead).
    pub periods: [Option<f64>; 3],
    /// The largest offset of the curves, m, and how it was chosen.
    pub max_offset: f64,
    pub max_offset_source: String,
    /// Offset–tension curves: the body moved along x (surge), y (sway) and up (heave).
    pub surge: Vec<OffsetPoint>,
    pub sway: Vec<OffsetPoint>,
    pub heave: Vec<OffsetPoint>,
    /// Lines the solver could not represent at the start.
    pub notes: Vec<String>,
}

/// A round number at or below `x` (1, 2 or 5 times a power of ten).
fn round_down(x: f64) -> f64 {
    if !(x > 0.0) || !x.is_finite() {
        return 1.0;
    }
    let p = 10f64.powf(x.log10().floor());
    [5.0, 2.0, 1.0].into_iter().map(|m| m * p).find(|v| *v <= x * (1.0 + 1e-12)).unwrap_or(p)
}

/// The default largest offset of the curves: a tenth of the lines' mean vertical span for
/// catenaries (about the water depth), or of their length for springs and taut lines, rounded
/// down to 1, 2 or 5 times a power of ten.
pub fn default_offset(m: &MooringSystem) -> (f64, String) {
    let spans: Vec<f64> = m
        .lines
        .iter()
        .map(|l| match &l.kind {
            LineKind::Catenary { .. } => (l.fairlead - l.anchor).dot(m.up).abs(),
            LineKind::Spring { rest, .. } => rest.max((l.fairlead - l.anchor).norm()),
            LineKind::Taut { length, .. } => *length,
        })
        .filter(|s| *s > 0.0)
        .collect();
    if spans.is_empty() {
        return (1.0, "1 m (the lines have no length)".into());
    }
    let mean = spans.iter().sum::<f64>() / spans.len() as f64;
    let o = round_down(0.1 * mean);
    (o, format!("a tenth of the lines' mean depth or length ({mean:.1} m), rounded"))
}

/// What a body's lines do without a run, in the setup's water: pretensions at the start,
/// stiffness, periods and offset curves to ±`max_offset` (m; None: [`default_offset`]) in
/// `points` steps each side. None when the body has no lines.
pub fn summary(setup: &Setup, body: &Body, max_offset: Option<f64>, points: usize) -> Result<Option<Summary>, String> {
    let Some(mut m) = system(setup, body)? else { return Ok(None) };
    let k0 = Kinematics { pos: body.cg.into(), ..Default::default() };
    let (max_offset, source) = match max_offset.filter(|o| *o > 0.0 && o.is_finite()) {
        Some(o) => (o, "as asked".to_string()),
        None => default_offset(&m),
    };
    let n = points.clamp(1, 50);
    let offsets: Vec<f64> = (-(n as i64)..=n as i64).map(|i| max_offset * i as f64 / n as f64).collect();
    let start = m.pretensions(&k0);
    let l0 = m.static_loads(&k0);
    let kk = m.stiffness(&k0, (max_offset * 1e-3).max(1e-6));
    let up = m.up;
    let surge = m.offset_curve(&k0, Vec3::X, &offsets);
    let sway = m.offset_curve(&k0, Vec3::Y, &offsets);
    let heave = m.offset_curve(&k0, up, &offsets);
    let lines = m
        .lines
        .iter()
        .zip(&start)
        .map(|(l, s)| LineSummary {
            name: l.name.clone(),
            kind: l.kind.label().into(),
            pretension: s.tension,
            anchor_tension: s.anchor_tension,
            laid: s.laid,
            slack: s.slack,
            taut: s.taut,
            uplift: s.uplift,
            mbl: l.mbl,
            share: l.mbl.map(|b| s.tension / b),
        })
        .collect();
    Ok(Some(Summary {
        body: body.name.clone(),
        lines,
        force: l0.force,
        moment: l0.moment,
        stiffness: kk.0,
        periods: natural_periods(body.mass, &kk),
        max_offset,
        max_offset_source: source,
        surge,
        sway,
        heave,
        notes: m.take_notes(),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::mooring::MooringLine;
    use fluidcraft_case::setup::{Body, Setup};

    fn moored() -> Setup {
        use fluidcraft_case::setup::templates::{free_fall_lifeboat, Lifeboat};
        use fluidcraft_case::setup::BodyMotion;
        let mut s = free_fall_lifeboat(&Lifeboat {
            hull: "hull.stl".into(),
            scale: 1.0,
            mass: 14000.0,
            cg: [4.0, 0.0, 1.2],
            inertia: [2e4, 1e5, 1e5],
            drop_height: 32.0,
            ramp_angle: 35f64.to_radians(),
            slide_length: 6.0,
            water: "Sea water".into(),
            hull_length: None,
        });
        // a floating buoy without a launch, held by two opposite catenaries of chain from
        // 50 m below its CG, 200 m out
        s.bodies.0.clear();
        s.bodies.add(Body {
            name: "Buoy".into(),
            surfaces: vec![],
            mass: 2.0e4,
            cg: [0.0, 0.0, -0.5],
            inertia: [1e5, 1e5, 1e5],
            motion: BodyMotion::Free { dofs: [true; 6] },
            initial_velocity: [0.0; 3],
            launch: None,
            mooring: Default::default(),
            provenance: Default::default(),
        });
        let cg = [0.0, 0.0, -0.5];
        for (name, sx) in [("East", 1.0), ("West", -1.0)] {
            let anchor = [cg[0] + sx * 200.0, cg[1], cg[2] - 50.0];
            let l = MooringLine::catenary(name, anchor, cg, 230.0, 1065.0, 7.536e8);
            fluidcraft_case::mooring::add(&mut s, "Buoy", l).unwrap();
        }
        s
    }

    #[test]
    fn case_lines_become_a_run_and_a_summary() {
        let s = moored();
        let b = s.bodies.iter().next().unwrap();
        let m = system(&s, b).unwrap().unwrap();
        assert_eq!(m.lines.len(), 2);
        assert!((m.up - Vec3::Z).norm() < 1e-12);
        let sum = summary(&s, b, None, 5).unwrap().unwrap();
        // balanced at the start, both lines with the same pretension
        assert!(sum.force[0].abs() < 1e-6 * sum.lines[0].pretension, "{:?}", sum.force);
        assert!((sum.lines[0].pretension - sum.lines[1].pretension).abs() < 1e-6 * sum.lines[0].pretension);
        assert!(sum.lines.iter().all(|l| l.laid > 0.0 && !l.slack && !l.taut));
        // a tenth of 50 m depth: 5 m
        assert_eq!(sum.max_offset, 5.0);
        assert_eq!(sum.surge.len(), 11);
        assert!(sum.surge[10].force[0] < 0.0 && sum.surge[0].force[0] > 0.0, "restoring");
        // no stiffness across the lines' plane (y) beyond the pendulum effect, stiff along x
        assert!(sum.stiffness[0][0] > 10.0 * sum.stiffness[1][1].abs());
        assert!(sum.periods[0].unwrap() > 0.0);
        // a line without weight cannot be used, and says which
        let mut s2 = s.clone();
        let mut bad = s2.bodies.iter().next().unwrap().mooring.iter().next().unwrap().clone();
        bad.weight = None;
        let bn = s2.bodies.iter().next().unwrap().name.clone();
        fluidcraft_case::mooring::set(&mut s2, &bn, bad).unwrap();
        let e = system(&s2, s2.bodies.iter().next().unwrap()).unwrap_err();
        assert!(e.contains("East") && e.contains("weight"), "{e}");
    }

    #[test]
    fn round_numbers() {
        assert_eq!(round_down(18.6), 10.0);
        assert_eq!(round_down(26.0), 20.0);
        assert_eq!(round_down(5.0), 5.0);
        assert_eq!(round_down(0.07), 0.05);
    }
}
