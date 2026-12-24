// SPDX-License-Identifier: AGPL-3.0-or-later
//! How a propeller disk and a fan work in the flow they meet, the figures a run reports of its
//! zones, and what it says of a disk its mesh does not suit. Every solver takes them from here, so
//! that a zone means the same in each.

use super::{ActuatorDisk, DiskMode, Distribution, Fan, CELLS_ALONG_RADIUS, CELLS_THROUGH_THICKNESS, CLEAR_DIAMETERS, FEW_CELLS, LEAST_FILLED};
use std::f64::consts::PI;

/// A figure a zone reports: what it is, its value and the value's unit (empty without one).
pub type Figure = (String, f64, &'static str);

/// The axial and tangential force per unit volume of `distribution` at radius `r` of a disk of
/// radius `big_r` with hub radius `hub`, each up to a constant factor: the same everywhere, or
/// the optimum-type distribution of Hough & Ordway (1965) that Stern et al. (1988) use for ship
/// propellers,
///
/// ```text
/// φ_x = r* √(1 − r*),   φ_θ = r* √(1 − r*) / (r* (1 − r'_h) + r'_h),
/// r* = (r' − r'_h)/(1 − r'_h),   r' = r/R,   r'_h = R_H/R
/// ```
pub fn radial_shape(distribution: Distribution, r: f64, hub: f64, big_r: f64) -> (f64, f64) {
    match distribution {
        Distribution::Uniform => (1.0, 1.0),
        Distribution::Optimum => {
            let rh = hub / big_r;
            let rs = (((r / big_r) - rh) / (1.0 - rh)).clamp(0.0, 1.0);
            let fx = rs * (1.0 - rs).sqrt();
            // r* (1 − r'_h) + r'_h is r' = r/R
            let rp = rs * (1.0 - rh) + rh;
            (fx, if rp > 0.0 { fx / rp } else { 0.0 })
        }
    }
}

/// The advance speed of a disk whose cells average `v_disk` along its axis while it pushes with
/// `thrust` (N) on fluid of density `rho` over `area` (m²): `v_disk` less the speed the disk adds
/// by momentum theory, w = T/(2ρA·v_disk). A propeller's is at least zero; reverse flow
/// through the disk (v_disk ≤ 0) is taken as it is.
pub fn advance_speed(v_disk: f64, thrust: f64, rho: f64, area: f64) -> f64 {
    if v_disk <= 0.0 || area <= 0.0 {
        return v_disk;
    }
    let w = thrust / (2.0 * rho * area * v_disk);
    if thrust > 0.0 {
        (v_disk - w).max(0.0)
    } else {
        v_disk - w
    }
}

/// Where a propeller disk works: its thrust and torque, the speeds it sees and, with a rotation
/// rate, its advance ratio and coefficients.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct OperatingPoint {
    /// Thrust on the fluid along the axis (N) and torque in the sense the propeller turns (N·m).
    pub thrust: f64,
    pub torque: f64,
    /// The axial velocity averaged over the disk's cells, m/s.
    pub disk_velocity: f64,
    /// The advance speed V_A, m/s.
    pub advance_speed: f64,
    /// J, KT and KQ, with a rotation rate.
    pub coefficients: Option<(f64, f64, f64)>,
    /// J lay beyond the open-water curve, which was held at its end.
    pub beyond_curve: bool,
}

impl OperatingPoint {
    /// Open-water efficiency J KT / (2π KQ).
    pub fn efficiency(&self) -> Option<f64> {
        let (j, kt, kq) = self.coefficients?;
        (kq.abs() > 1e-12).then(|| j * kt / (2.0 * PI * kq))
    }

    /// What a run reports of a disk that turns `rps` times a second.
    pub fn figures(&self, rps: f64) -> Vec<Figure> {
        let mut v = vec![
            ("Thrust".to_string(), self.thrust, "N"),
            ("Torque".to_string(), self.torque, "N·m"),
            ("Axial velocity at the disk".to_string(), self.disk_velocity, "m/s"),
            ("Advance speed".to_string(), self.advance_speed, "m/s"),
        ];
        if let Some((j, kt, kq)) = self.coefficients {
            v.push(("Advance ratio J".into(), j, ""));
            v.push(("Thrust coefficient KT".into(), kt, ""));
            v.push(("Torque coefficient KQ".into(), kq, ""));
            if let Some(e) = self.efficiency() {
                v.push(("Open-water efficiency".into(), e, ""));
            }
            v.push(("Power".into(), 2.0 * PI * rps * self.torque, "W"));
        }
        v
    }
}

/// The operating point of propeller `disk` of diameter `diameter` (m) in fluid of density `rho`
/// at advance speed `v_a` (m/s), the disk's cells averaging `v_disk`: the given thrust and
/// torque, or those of the open-water curve at J = V_A/(nD).
pub fn operating_point(disk: &ActuatorDisk, diameter: f64, rho: f64, v_disk: f64, v_a: f64) -> OperatingPoint {
    let n = disk.rps();
    let mut p = OperatingPoint { thrust: disk.thrust, torque: disk.torque, disk_velocity: v_disk, advance_speed: v_a, ..Default::default() };
    if n <= 0.0 {
        return p;
    }
    let j = v_a / (n * diameter);
    let (t_unit, q_unit) = (rho * n * n * diameter.powi(4), rho * n * n * diameter.powi(5));
    match disk.mode {
        DiskMode::Given => p.coefficients = Some((j, disk.thrust / t_unit, disk.torque / q_unit)),
        // a disk on its blade elements finds its forces blade by blade (crate::blades)
        DiskMode::BladeElement => {}
        DiskMode::OpenWater => {
            let (kt, kq, inside) = disk.coefficients(j).unwrap_or((0.0, 0.0, false));
            p.thrust = kt * t_unit;
            p.torque = kq * q_unit;
            p.coefficients = Some((j, kt, kq));
            p.beyond_curve = !inside;
        }
    }
    p
}

/// The operating point of `disk` on its open-water curve from the velocity at the disk alone: the
/// thrust whose own push, by momentum theory, leaves the advance speed at which the curve gives
/// that thrust. `area` is the disk's between hub and tip, m².
pub fn settled_point(disk: &ActuatorDisk, diameter: f64, area: f64, rho: f64, v_disk: f64) -> OperatingPoint {
    let at = |thrust: f64| operating_point(disk, diameter, rho, v_disk, advance_speed(v_disk, thrust, rho, area));
    let unit = rho * disk.rps().powi(2) * diameter.powi(4);
    let kt = || disk.open_water.iter().map(|p| p.kt * unit);
    // the curve gives no thrust outside these two, so the one looked for lies between them
    let (mut lo, mut hi) = (kt().fold(f64::INFINITY, f64::min), kt().fold(f64::NEG_INFINITY, f64::max));
    if !(lo <= hi) {
        return at(disk.thrust);
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if at(mid).thrust > mid {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    at(0.5 * (lo + hi))
}

impl ActuatorDisk {
    /// What to say when the disk works at advance ratio `j`, beyond its open-water curve.
    pub fn beyond_curve(&self, name: &str, j: f64) -> Option<String> {
        let (lo, hi) = self.j_range()?;
        Some(format!(
            "propeller disk \"{name}\" works at J = {j:.3}, beyond its open-water curve (J {lo} to {hi}): KT and KQ are held at the curve's end; extend the curve or check the rotation rate"
        ))
    }
}

impl Fan {
    /// The straight piece of the curve that volume flow `q` (m³/s) lies on, as the a and b of
    /// Δp = a − b q (Pa, Pa·s/m³). Beyond the curve's ends the pressure rise is the end row's.
    pub fn piece(&self, q: f64) -> (f64, f64) {
        let on = |w: &[super::FanPoint]| w[0].flow <= q && q <= w[1].flow;
        match self.curve.windows(2).find(|w| on(w)) {
            Some(w) => {
                let b = (w[0].pressure_rise - w[1].pressure_rise) / (w[1].flow - w[0].flow);
                (w[0].pressure_rise + b * w[0].flow, b)
            }
            None => (self.pressure_rise(q).0, 0.0),
        }
    }

    /// What a run reports of a fan of `area` (m²) that raises the pressure of `flow` (m³/s) by
    /// `rise` (Pa).
    pub fn figures(flow: f64, rise: f64, area: f64) -> Vec<Figure> {
        vec![
            ("Volume flow".into(), flow, "m³/s"),
            ("Pressure rise".into(), rise, "Pa"),
            ("Thrust".into(), rise * area, "N"),
            ("Air power".into(), rise * flow, "W"),
        ]
    }

    /// What to say of the fan when it runs at `flow` (m³/s), beyond its curve. None within it,
    /// and for a curve of one row, which holds at every flow.
    pub fn beyond_curve(&self, name: &str, flow: f64) -> Option<String> {
        if self.curve.len() < 2 || self.pressure_rise(flow).1 {
            return None;
        }
        let (lo, hi) = (self.curve[0].flow, self.curve[self.curve.len() - 1].flow);
        Some(format!("fan \"{name}\" runs at {flow:.4} m³/s, beyond its fan curve ({lo} to {hi} m³/s): the pressure rise is held at the curve's end; extend the curve"))
    }
}

/// How a propeller disk or a fan lies on a mesh.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DiskOnMesh {
    /// The cells its force acts on, between hub and tip.
    pub cells: usize,
    /// Cells along its radius, and through its thickness. None on a lattice, whose cells share the
    /// disk's volume: it pushes as hard and draws in as much however thin it is.
    pub along_radius: f64,
    pub through: Option<f64>,
    /// The share of its cylinder outside the hub that holds fluid cells.
    pub filled: f64,
}

impl DiskOnMesh {
    /// What to say of `what` (`propeller disk "Stern"`; a fan unless it is a `propeller`) on this
    /// mesh, where `refine` says how its cells become finer.
    pub fn warnings(&self, what: &str, propeller: bool, refine: &str) -> Vec<String> {
        let mut v = vec![];
        if self.cells < FEW_CELLS {
            v.push(format!(
                "{what} holds only {} cells, so its force sits in a handful of cells and the flow through it is poorly resolved: {refine} to at least 10 cells along its radius",
                self.cells
            ));
        } else {
            if self.along_radius < CELLS_ALONG_RADIUS {
                v.push(format!("{what} has about {:.0} cells along its radius, and ITTC 7.5-03-03-01 asks for at least 10: {refine}", self.along_radius));
            }
            if let Some(through) = self.through.filter(|t| *t < CELLS_THROUGH_THICKNESS) {
                v.push(format!(
                    "{what} is about {through:.1} cells thick, so its pressure jump sits in one or two cell layers: make it at least 3 cells thick (ITTC 7.5-03-03-01 asks for 10 through a propeller's axial extent), with a thicker zone or finer cells"
                ));
            }
        }
        if self.filled < LEAST_FILLED {
            v.push(format!(
                "only {:.0} % of {what}'s cylinder (outside its hub) holds fluid cells: the zone is partly in a solid or larger than the duct it sits in, so its force crowds into the cells inside and its area (π (R² − R_H²)) is larger than the flow's; make the cylinder fit the {}",
                100.0 * self.filled,
                if propeller { "propeller" } else { "duct" }
            ));
        }
        v
    }
}

/// What to say of propeller disk `what` with its centre `diameters` of its own from an inlet (or
/// else an outlet) `place` (`the inlet "Inlet"`). None when that is far enough.
pub fn too_close(what: &str, place: &str, inlet: bool, diameters: f64) -> Option<String> {
    let at = || format!("{place} is {diameters:.1} diameters from {what}");
    (diameters < CLEAR_DIAMETERS).then(|| {
        if inlet {
            format!("{}: it holds back the speed-up the disk draws in front of it (3 % of it is still there two diameters upstream), so move it at least two diameters upstream", at())
        } else {
            format!("{}: the slipstream has not settled there (it reaches 98 % of its final speed two diameters behind the disk), so move it at least two diameters downstream", at())
        }
    })
}

/// The figures the zones of a run report, each with its zone's name, as one line per zone in SI
/// units: the kinematic ones (per unit density) times the fluid's density `rho` (m²/s² → Pa,
/// m⁴/s² → N, m⁵/s² → N·m).
pub fn report_lines(report: &[(String, String, f64, &'static str)], rho: f64) -> Vec<String> {
    let mut lines: Vec<(String, Vec<String>)> = vec![];
    for (source, label, value, unit) in report {
        let (v, u) = match *unit {
            "m²/s²" => (value * rho, "Pa"),
            "m⁴/s²" => (value * rho, "N"),
            "m⁵/s²" => (value * rho, "N·m"),
            u => (*value, u),
        };
        let item = if u.is_empty() {
            format!("{label} {}", sig4(v))
        } else if u == "%" {
            format!("{label} {:.1} %", v)
        } else {
            format!("{label} {} {u}", sig4(v))
        };
        match lines.iter_mut().find(|l| l.0 == *source) {
            Some(l) => l.1.push(item),
            None => lines.push((source.clone(), vec![item])),
        }
    }
    lines.into_iter().map(|(s, items)| format!("Zone {s}: {}", items.join(", "))).collect()
}

/// `x` to four significant digits.
fn sig4(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    let digits = (3 - x.abs().log10().floor() as i32).max(0) as usize;
    if x.abs() >= 1e6 || x.abs() < 1e-3 {
        format!("{x:.3e}")
    } else {
        format!("{x:.digits$}")
    }
}

#[cfg(test)]
mod tests {
    use super::super::{FanPoint, OpenWaterPoint};
    use super::*;

    #[test]
    fn a_disk_settles_where_its_curve_and_momentum_theory_meet() {
        let row = |j, kt, kq| OpenWaterPoint { j, kt, kq };
        let d = ActuatorDisk { mode: DiskMode::OpenWater, rpm: 300.0, open_water: vec![row(0.0, 0.45, 0.06), row(0.6, 0.2, 0.035), row(0.95, 0.0, 0.01)], ..Default::default() };
        let (diameter, rho) = (0.5, 1000.0);
        let area = 0.25 * PI * diameter * diameter;
        for u in [0.0, 0.3, 1.0, 1.6, 2.3] {
            // the propeller at speed u in open water, and the velocity momentum theory gives at its disk
            let free = operating_point(&d, diameter, rho, 0.0, u);
            let w = -0.5 * u + (0.25 * u * u + free.thrust / (2.0 * rho * area)).sqrt();
            let p = settled_point(&d, diameter, area, rho, u + w);
            assert!((p.advance_speed - u).abs() < 1e-6 && (p.thrust / free.thrust - 1.0).abs() < 1e-6, "at {u} m/s: {p:?}, not {free:?}");
        }
        // flow the wrong way through it: the curve's first row
        let back = settled_point(&d, diameter, area, rho, -0.4);
        assert!(back.advance_speed == -0.4 && back.beyond_curve && (back.thrust / (0.45 * rho * 25.0 * 0.0625) - 1.0).abs() < 1e-9, "{back:?}");
    }

    #[test]
    fn a_fan_s_piece_is_its_curve() {
        let curve = [(0.0, 90.0), (1.0, 100.0), (2.0, 60.0), (2.5, 0.0)].map(|(flow, pressure_rise)| FanPoint { flow, pressure_rise });
        let f = Fan { curve: curve.to_vec(), hub_radius: 0.0 };
        for q in [-0.5, 0.0, 0.4, 1.0, 1.3, 2.0, 2.4, 2.5, 3.0] {
            let (a, b) = f.piece(q);
            assert!((a - b * q - f.pressure_rise(q).0).abs() < 1e-12, "at {q}: {a} − {b} q");
        }
        assert_eq!((f.piece(0.4).1, f.piece(1.3).1, f.piece(3.0)), (-10.0, 40.0, (0.0, 0.0)));
        assert!(f.beyond_curve("Supply", 2.4).is_none());
        assert!(f.beyond_curve("Supply", 2.6).unwrap().contains("fan \"Supply\" runs at 2.6000 m³/s, beyond its fan curve (0 to 2.5 m³/s)"));
        // one row holds at every flow
        assert!(Fan { curve: curve[..1].to_vec(), hub_radius: 0.0 }.beyond_curve("Supply", 9.0).is_none());
    }
}
