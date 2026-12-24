// SPDX-License-Identifier: AGPL-3.0-or-later
//! Propeller disks and fans as body forces ([`fluidcraft_case::zones::ActuatorDisk`],
//! [`fluidcraft_case::zones::Fan`]): the blades are not meshed; their thrust and torque act on
//! the fluid in the cells of a cylinder ("Virtual disk" in STAR-CCM+, "fan zone" or "actuator
//! disk" in Fluent, a "body-force propeller" in ship hydrodynamics).
//!
//! # The force
//!
//! A disk of radius R (the zone's), hub radius R_H and thickness Δ, with unit axis **a** (the
//! direction it pushes the fluid), puts the force per unit volume
//!
//! ```text
//! f = T · φ_x(r) / Σ_c φ_x(r_c) V_c · a  +  s · Q · φ_θ(r) / Σ_c φ_θ(r_c) r_c V_c · e_θ
//! ```
//!
//! on each of its cells c (radius r_c from the axis, volume V_c), with **e_θ** = **a** × **e_r**
//! the tangential direction and s = ±1 the sense the propeller turns (+1: right-handed about
//! the axis, anticlockwise seen from behind). The sums run over the cells actually inside, so
//! the discrete volume integrals are the thrust and the torque exactly: Σ f·a V = T and
//! Σ r (f·e_θ) V = s Q, whatever the mesh.
//!
//! The radial shapes are uniform (φ_x = φ_θ = 1 between hub and tip: momentum theory's
//! loading), or the optimum-type distribution of Hough & Ordway (1965) that Stern et al. (1988)
//! use for ship propellers:
//!
//! ```text
//! φ_x = r* √(1 − r*),   φ_θ = r* √(1 − r*) / (r* (1 − r'_h) + r'_h),
//! r* = (r' − r'_h)/(1 − r'_h),   r' = r/R,   r'_h = R_H/R
//! ```
//!
//! zero at the hub and the tip, largest at r* = 2/3; the torque per unit area, r φ_θ, has the
//! thrust's shape. Written out with the closed-form constants A_x = (105/8) T / (π Δ (3R_H +
//! 4R)(R − R_H)) and A_θ = (105/8) Q / (π Δ R (3R_H + 4R)(R − R_H)), as Shang, Zhan & Liu (2021,
//! eqs. 3–8) give it; the constants follow from ∫₀¹ x√(1−x) dx = 4/15 and ∫₀¹ x²√(1−x) dx =
//! 16/105, and the discrete normalisation here tends to them as the mesh is refined (tested).
//!
//! # Where the thrust comes from
//!
//! Given, or from the propeller's open-water curve: at the advance ratio J = V_A/(nD) (n in
//! revolutions per second, D = 2R) the curve gives KT and KQ, and T = ρ n² D⁴ KT,
//! Q = ρ n² D⁵ KQ, updated at the start of every outer iteration ([`MomentumSource::prepare`]).
//! The advance speed V_A is measured
//!
//! * at the disk (default): the axial velocity averaged over its cells, less the speed the disk
//!   itself adds there, w = T/(2ρA V_disk) by Rankine–Froude momentum theory (the disk sees
//!   V_A + w, the far wake V_A + 2w, and T = ρ A (V_A + w) · 2w). Exact for a uniformly loaded
//!   disk in momentum theory; with the Hough–Ordway loading, swirl and a smeared disk it is an
//!   approximation (its bias is what the open-water verification case measures). It is the
//!   choice behind a hull, where no plane upstream is free of the hull, and gives the
//!   effective inflow the open-water curve wants there.
//! * on a plane upstream (`upstream_diameters` diameters before the centre, a disk-sized slab
//!   as thick as the disk): for open water and ducts. Known bias: the disk's own induced speed
//!   has not died out there, 1 + x/√(x² + R²) of the speed it adds at the disk on its axis (a
//!   semi-infinite vortex cylinder: 11 % one diameter upstream, 3 % at two), so J comes out a
//!   little high.
//!
//! In a duct the disk fills, momentum theory's correction does not hold (the slipstream cannot
//! contract): measure the advance speed on a plane upstream there.
//!
//! # On the mesh
//!
//! The force is uniform through the disk's thickness, so it steps at the disk's faces. The face
//! fluxes and the pressure jump take the step exactly; the cell velocities next to the faces
//! wiggle a little (a step in a body force on a collocated grid, as next to a porous zone): a
//! few per cent of the flow speed at C_T ≈ 1 with four cells through the disk, more with fewer
//! cells or a heavier load (tested).
//!
//! # Fans
//!
//! A fan pushes uniformly along its axis with the force Δp A, A = π (R² − R_H²), where Δp is
//! the pressure rise of its fan curve at the volume flow through it, Q = A V̄ (V̄ the axial
//! velocity averaged over its cells), updated every outer iteration.
//!
//! # Checks
//!
//! When the source is built it warns, for the run's output window, about fewer than 10 cells
//! along the radius (ITTC 7.5-03-03-01, 2024, §2.1.2: "discretize the propeller radius in at
//! least 10 elements"), fewer than 3 through the thickness (ITTC asks for 10 through the
//! propeller's axial extent; three is the least that holds the pressure jump inside the disk),
//! fewer than 20 cells in all, a cylinder less than half filled with fluid cells (partly in a
//! solid, or larger than its duct: the force is still the whole thrust, in fewer cells, and a
//! fan's area is the cylinder's), and an inlet or outlet within two diameters of a propeller
//! disk.
//!
//! # Sources
//!
//! * Hough, G. R. & Ordway, D. E. (1965), The generalized actuator disk, Developments in
//!   Theoretical and Applied Mechanics 2, 317–336 (also TAR report, DTIC AD0433976, 1964).
//! * Stern, F., Kim, H. T., Patel, V. C. & Chen, H. C. (1988), A viscous-flow approach to the
//!   computation of propeller–hull interaction, Journal of Ship Research 32(4), 246–262.
//! * Shang, H., Zhan, C. & Liu, Z. (2021), Numerical simulation of ship maneuvers through
//!   self-propulsion, Journal of Marine Science and Engineering 9(9), 1017 (eqs. 3–9).
//! * Glauert, H. (1947), The Elements of Aerofoil and Airscrew Theory, 2nd ed., Cambridge
//!   University Press (momentum theory of the actuator disk).
//! * Branlard, E. & Gaunaa, M. (2015), Cylindrical vortex wake model: right cylinder, Wind
//!   Energy 18(11), 1973–1987 (the induced velocity of a uniformly loaded disk).
//! * ITTC (2024), Practical guidelines for ship self-propulsion CFD, Recommended procedure
//!   7.5-03-03-01, rev. 01.

use crate::field::ScalarField;
use crate::sources::{MomentumSource, SourceContext};
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::setup::{unit, BoundaryKind, Region, ZoneShape};
use fluidcraft_case::zones::{ActuatorDisk, DiskMode, Distribution, Fan, Inflow};
use fluidcraft_mesh::geom::{cross, dot, norm, scale, sub};
use std::f64::consts::PI;

pub use fluidcraft_case::zones::{CELLS_ALONG_RADIUS, CELLS_THROUGH_THICKNESS, CLEAR_DIAMETERS, FEW_CELLS};
/// A zone whose cells (outside the hub) fill less than this fraction of its cylinder is
/// partly outside the fluid (in a hull or a wall, or larger than the duct it sits in).
pub const LEAST_FILLED: f64 = 0.5;

/// Why a disk or fan cannot be built: what is wrong and what to do.
#[derive(Clone, Debug, PartialEq)]
pub struct BuildError {
    pub message: String,
    pub hint: String,
}

fn fail<T>(message: impl Into<String>, hint: &str) -> Result<T, BuildError> {
    Err(BuildError { message: message.into(), hint: hint.into() })
}

/// The cells of a disk-shaped zone outside its hub, and where each lies relative to the axis.
#[derive(Clone, Debug)]
pub struct DiskCells {
    /// Unit axis: the direction the disk pushes the fluid.
    pub axis: V3,
    pub centre: V3,
    /// Radius of the disk (the zone's cylinder) and of its hub, m.
    pub radius: f64,
    pub hub: f64,
    /// Length of the cylinder along its axis, m.
    pub thickness: f64,
    pub cells: Vec<usize>,
    /// Distance of each cell centre from the axis, m.
    pub r: Vec<f64>,
    /// Unit tangential direction at each cell, right-handed about the axis (zero on it).
    pub tangent: Vec<V3>,
    /// Cell volumes, m³.
    pub vol: Vec<f64>,
}

impl DiskCells {
    /// The cells of `cells` (inside the cylinder `shape`) that lie outside the hub.
    pub fn new(m: &FvMesh, shape: &ZoneShape, hub: f64, cells: &[usize]) -> Result<DiskCells, BuildError> {
        let ZoneShape::Cylinder { centre, axis, radius, length } = shape else {
            return fail("a propeller disk or fan needs a cylinder (its axis is the direction it pushes)", "make the zone's shape a cylinder");
        };
        let Some(a) = unit(*axis) else { return fail("the zone's axis is zero", "give the cylinder an axis direction") };
        let (cc, vols) = (m.mesh.cell_centres(), m.mesh.cell_volumes());
        let mut d = DiskCells { axis: a, centre: *centre, radius: *radius, hub, thickness: *length, cells: vec![], r: vec![], tangent: vec![], vol: vec![] };
        for &c in cells {
            let x = sub(cc[c], *centre);
            let radial = sub(x, scale(a, dot(x, a)));
            let r = norm(radial);
            if r < hub {
                continue;
            }
            d.tangent.push(if r > 1e-12 * radius { scale(cross(a, radial), 1.0 / r) } else { [0.0; 3] });
            d.cells.push(c);
            d.r.push(r);
            d.vol.push(vols[c]);
        }
        if d.cells.is_empty() {
            return fail("every cell of the zone lies inside the hub", "make the hub smaller than the zone's radius, or refine the mesh in the disk");
        }
        Ok(d)
    }

    /// The cells' volume, m³.
    pub fn volume(&self) -> f64 {
        self.vol.iter().sum()
    }

    /// The area the force acts on, between the hub and the tip, m².
    pub fn area(&self) -> f64 {
        PI * (self.radius * self.radius - self.hub * self.hub)
    }

    /// The velocity along the axis averaged over the cells (by volume), m/s.
    pub fn axial_velocity(&self, u: &[ScalarField; 3]) -> f64 {
        let (mut s, mut v) = (0.0, 0.0);
        for (k, &c) in self.cells.iter().enumerate() {
            s += self.vol[k] * (0..3).map(|i| u[i].cells[c] * self.axis[i]).sum::<f64>();
            v += self.vol[k];
        }
        s / v.max(1e-300)
    }

    /// The cells' mean size along the axis and across it, m: each cell's extent along the axis
    /// (from its points), and the side of the square of its volume over that extent.
    pub fn cell_sizes(&self, m: &FvMesh) -> (f64, f64) {
        let pts = m.mesh.points();
        let (mut along, mut across) = (0.0, 0.0);
        for (k, &c) in self.cells.iter().enumerate() {
            let (lo, hi) = m.mesh.cell_points(c).iter().map(|&p| dot(pts[p], self.axis)).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
            let h = (hi - lo).max(1e-300);
            along += h;
            across += (self.vol[k] / h).sqrt();
        }
        let n = self.cells.len().max(1) as f64;
        (along / n, across / n)
    }
}

/// The axial and tangential force per unit volume of `distribution` at radius `r` of a disk of
/// radius `big_r` with hub radius `hub`, each up to a constant factor (see the module
/// documentation).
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

/// The kinematic force (m/s²) per newton of thrust and per newton-metre of torque in each cell
/// of `d`, for fluid of density `rho`, spread by `distribution`, the torque turning by `sense`
/// (+1 right-handed about the axis).
fn unit_loads(d: &DiskCells, distribution: Distribution, sense: f64, rho: f64) -> Result<(Vec<V3>, Vec<V3>), BuildError> {
    let w: Vec<(f64, f64)> = d.r.iter().map(|&r| radial_shape(distribution, r, d.hub, d.radius)).collect();
    let sx: f64 = w.iter().zip(&d.vol).map(|(w, v)| w.0 * v).sum();
    let st: f64 = w.iter().zip(d.r.iter().zip(&d.vol)).map(|(w, (r, v))| w.1 * r * v).sum();
    if !(sx > 0.0 && st > 0.0) {
        return fail(
            "no cell of the disk lies between its hub and its tip, where the force acts",
            "refine the mesh in the disk (ITTC asks for at least 10 cells along the radius), or make the zone larger",
        );
    }
    let thrust = w.iter().map(|w| scale(d.axis, w.0 / (sx * rho))).collect();
    let torque = w.iter().zip(&d.tangent).map(|(w, t)| scale(*t, sense * w.1 / (st * rho))).collect();
    Ok((thrust, torque))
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
        // a disk on its blade elements is its own source (crate::blade_element)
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

/// The warnings about a disk or fan's cells, and for a propeller disk (`clear` set) about the
/// inlets and outlets of `region` within [`CLEAR_DIAMETERS`] of it.
pub(crate) fn mesh_warnings(what: &str, d: &DiskCells, m: &FvMesh, region: Option<&Region>, clear: bool) -> Vec<String> {
    let mut v = vec![];
    let n = d.cells.len();
    let (along, across) = d.cell_sizes(m);
    let (radial, axial) = (d.radius / across, d.thickness / along);
    if n < FEW_CELLS {
        v.push(format!(
            "{what} holds only {n} cells, so its force sits in a handful of cells and the flow through it is poorly resolved: refine the mesh in it (a refinement zone around it) to at least 10 cells along its radius"
        ));
    } else {
        if radial < CELLS_ALONG_RADIUS {
            v.push(format!("{what} has about {radial:.0} cells along its radius, and ITTC 7.5-03-03-01 asks for at least 10: refine the mesh in it (a refinement zone around it)"));
        }
        if axial < CELLS_THROUGH_THICKNESS {
            v.push(format!(
                "{what} is about {axial:.1} cells thick, so its pressure jump sits in one or two cell layers: make it at least 3 cells thick (ITTC 7.5-03-03-01 asks for 10 through a propeller's axial extent), with a thicker zone or finer cells"
            ));
        }
    }
    let filled = d.volume() / (d.area() * d.thickness);
    if filled < LEAST_FILLED {
        v.push(format!(
            "only {:.0} % of {what}'s cylinder (outside its hub) holds fluid cells: the zone is partly in a solid or larger than the duct it sits in, so its force crowds into the cells inside and its area (π (R² − R_H²)) is larger than the flow's; make the cylinder fit the {}",
            100.0 * filled,
            if clear { "propeller" } else { "duct" }
        ));
    }
    let (Some(r), true) = (region, clear) else { return v };
    let diameter = 2.0 * d.radius;
    let fc = m.mesh.face_centres();
    for b in r.boundaries.iter() {
        let inlet = match b.kind {
            BoundaryKind::Inlet { .. } => true,
            BoundaryKind::Outlet { .. } => false,
            _ => continue,
        };
        let gap = m
            .mesh
            .patches()
            .iter()
            .filter(|p| p.name == b.name || b.surfaces.contains(&p.name))
            .flat_map(|p| p.faces())
            .map(|f| norm(sub(fc[f], d.centre)))
            .fold(f64::INFINITY, f64::min);
        if gap / diameter >= CLEAR_DIAMETERS {
            continue;
        }
        let at = format!("{} \"{}\" is {:.1} diameters from {what}", if inlet { "the inlet" } else { "the outlet" }, b.name, gap / diameter);
        v.push(if inlet {
            format!("{at}: it holds back the speed-up the disk draws in front of it (3 % of it is still there two diameters upstream), so move it at least two diameters upstream")
        } else {
            format!("{at}: the slipstream has not settled there (it reaches 98 % of its final speed two diameters behind the disk), so move it at least two diameters downstream")
        });
    }
    v
}

/// A propeller disk on the flow: [`fluidcraft_case::zones::ActuatorDisk`] as a
/// [`MomentumSource`].
pub struct PropellerDisk {
    name: String,
    disk: ActuatorDisk,
    cells: DiskCells,
    rho: f64,
    /// Kinematic force per newton of thrust and per newton-metre of torque, per cell.
    unit_thrust: Vec<V3>,
    unit_torque: Vec<V3>,
    /// The plane the advance speed is measured on (inflow upstream).
    upstream: Option<DiskCells>,
    point: OperatingPoint,
    built: Vec<String>,
}

impl PropellerDisk {
    /// The disk of zone `name` (shape `shape`, cells `cells`, settings `disk`) on mesh `m` in
    /// fluid of density `rho`; `region`'s inlets and outlets are checked for their distance.
    pub fn build(name: &str, shape: &ZoneShape, disk: &ActuatorDisk, cells: &[usize], m: &FvMesh, region: Option<&Region>, rho: f64) -> Result<PropellerDisk, BuildError> {
        let d = DiskCells::new(m, shape, disk.hub_radius, cells)?;
        let (unit_thrust, unit_torque) = unit_loads(&d, disk.distribution, disk.rotation.sign(), rho)?;
        let what = format!("propeller disk \"{name}\"");
        let built = mesh_warnings(&what, &d, m, region, true);
        let upstream = match (disk.mode, disk.inflow) {
            (DiskMode::OpenWater, Inflow::Upstream) => {
                let (along, _) = d.cell_sizes(m);
                let centre = sub(d.centre, scale(d.axis, disk.upstream_diameters * 2.0 * d.radius));
                // a slab as thick as the disk, and at least two cells
                let plane = ZoneShape::Cylinder { centre, axis: d.axis, radius: d.radius, length: d.thickness.max(2.0 * along) };
                let found = crate::sources::cells_in(m, &plane);
                match DiskCells::new(m, &plane, disk.hub_radius, &found) {
                    Ok(p) => Some(p),
                    Err(_) => {
                        return fail(
                            format!("the plane {} diameters upstream of {what}, where its advance speed is measured, holds no cells", disk.upstream_diameters),
                            "move the plane closer (upstream_diameters), or measure the advance speed at the disk (inflow disk)",
                        )
                    }
                }
            }
            _ => None,
        };
        // the open-water curve sets the thrust from the first outer iteration on
        let given = disk.mode == DiskMode::Given;
        let point = OperatingPoint { thrust: if given { disk.thrust } else { 0.0 }, torque: if given { disk.torque } else { 0.0 }, ..Default::default() };
        Ok(PropellerDisk { name: name.into(), disk: disk.clone(), cells: d, rho, unit_thrust, unit_torque, upstream, point, built })
    }

    /// The operating point of the latest outer iteration.
    pub fn operating_point(&self) -> OperatingPoint {
        self.point
    }

    /// The cells the force acts on.
    pub fn cells(&self) -> &DiskCells {
        &self.cells
    }
}

impl MomentumSource for PropellerDisk {
    fn name(&self) -> &str {
        &self.name
    }

    fn prepare(&mut self, ctx: &SourceContext) {
        let v_disk = self.cells.axial_velocity(ctx.u);
        let v_a = match &self.upstream {
            Some(p) => p.axial_velocity(ctx.u),
            // the thrust that made this flow is the one applied last
            None => advance_speed(v_disk, self.point.thrust, self.rho, self.cells.area()),
        };
        self.point = operating_point(&self.disk, 2.0 * self.cells.radius, self.rho, v_disk, v_a);
    }

    fn save(&self, w: &mut Writer, key: &str) {
        w.f64s(&format!("{key}.disk"), &[self.point.thrust, self.point.torque]);
    }

    fn load(&mut self, r: &Reader, key: &str) -> Result<(), CheckpointError> {
        let name = format!("{key}.disk");
        if r.has(&name) {
            if let [thrust, torque] = r.f64s(&name)?[..] {
                (self.point.thrust, self.point.torque) = (thrust, torque);
            }
        }
        Ok(())
    }

    fn add(&self, _ctx: &SourceContext, i: usize, su: &mut [f64], _sp: &mut [f64]) {
        let (t, q) = (self.point.thrust, self.point.torque);
        for (k, &c) in self.cells.cells.iter().enumerate() {
            su[c] += t * self.unit_thrust[k][i] + q * self.unit_torque[k][i];
        }
    }

    fn report(&self, _ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        let p = &self.point;
        let mut v = vec![
            ("Thrust".to_string(), p.thrust, "N"),
            ("Torque".to_string(), p.torque, "N·m"),
            ("Axial velocity at the disk".to_string(), p.disk_velocity, "m/s"),
            ("Advance speed".to_string(), p.advance_speed, "m/s"),
        ];
        if let Some((j, kt, kq)) = p.coefficients {
            v.push(("Advance ratio J".into(), j, ""));
            v.push(("Thrust coefficient KT".into(), kt, ""));
            v.push(("Torque coefficient KQ".into(), kq, ""));
            if let Some(e) = p.efficiency() {
                v.push(("Open-water efficiency".into(), e, ""));
            }
            v.push(("Power".into(), 2.0 * PI * self.disk.rps() * p.torque, "W"));
        }
        v
    }

    fn warnings(&self) -> Vec<String> {
        let mut v = self.built.clone();
        if let (true, Some((j, _, _)), Some((lo, hi))) = (self.point.beyond_curve, self.point.coefficients, self.disk.j_range()) {
            v.push(format!(
                "propeller disk \"{}\" works at J = {j:.3}, beyond its open-water curve (J {lo} to {hi}): KT and KQ are held at the curve's end; extend the curve or check the rotation rate",
                self.name
            ));
        }
        v
    }

    fn force_field(&self) -> Option<&'static str> {
        Some("Propeller force")
    }
}

/// A fan on the flow: [`fluidcraft_case::zones::Fan`] as a [`MomentumSource`].
pub struct FanZone {
    name: String,
    fan: Fan,
    cells: DiskCells,
    /// Kinematic force per newton of thrust, per cell (uniform along the axis).
    unit: Vec<V3>,
    /// Volume flow (m³/s) and pressure rise (Pa) of the latest outer iteration, and whether the
    /// flow lay within the fan curve.
    flow: f64,
    rise: f64,
    inside: bool,
    built: Vec<String>,
}

impl FanZone {
    /// The fan of zone `name` (shape `shape`, cells `cells`, settings `fan`) on mesh `m` in fluid of
    /// density `rho`.
    pub fn build(name: &str, shape: &ZoneShape, fan: &Fan, cells: &[usize], m: &FvMesh, rho: f64) -> Result<FanZone, BuildError> {
        let d = DiskCells::new(m, shape, fan.hub_radius, cells)?;
        let (unit, _) = unit_loads(&d, Distribution::Uniform, 1.0, rho)?;
        let built = mesh_warnings(&format!("fan \"{name}\""), &d, m, None, false);
        let (rise, inside) = fan.pressure_rise(0.0);
        Ok(FanZone { name: name.into(), fan: fan.clone(), cells: d, unit, flow: 0.0, rise, inside, built })
    }

    /// Volume flow (m³/s) and pressure rise (Pa) at the latest outer iteration.
    pub fn operating_point(&self) -> (f64, f64) {
        (self.flow, self.rise)
    }
}

impl MomentumSource for FanZone {
    fn name(&self) -> &str {
        &self.name
    }

    fn prepare(&mut self, ctx: &SourceContext) {
        self.flow = self.cells.area() * self.cells.axial_velocity(ctx.u);
        (self.rise, self.inside) = self.fan.pressure_rise(self.flow);
    }

    fn add(&self, _ctx: &SourceContext, i: usize, su: &mut [f64], _sp: &mut [f64]) {
        let t = self.rise * self.cells.area();
        for (k, &c) in self.cells.cells.iter().enumerate() {
            su[c] += t * self.unit[k][i];
        }
    }

    fn report(&self, _ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        vec![
            ("Volume flow".into(), self.flow, "m³/s"),
            ("Pressure rise".into(), self.rise, "Pa"),
            ("Thrust".into(), self.rise * self.cells.area(), "N"),
            ("Air power".into(), self.rise * self.flow, "W"),
        ]
    }

    fn warnings(&self) -> Vec<String> {
        let mut v = self.built.clone();
        if !self.inside && self.fan.curve.len() > 1 {
            let (lo, hi) = (self.fan.curve[0].flow, self.fan.curve[self.fan.curve.len() - 1].flow);
            v.push(format!(
                "fan \"{}\" runs at {:.4} m³/s, beyond its fan curve ({lo} to {hi} m³/s): the pressure rise is held at the curve's end; extend the curve",
                self.name, self.flow
            ));
        }
        v
    }

    fn force_field(&self) -> Option<&'static str> {
        Some("Fan force")
    }
}

/// The force per unit volume (N/m³, three components per cell) of the sources of `flow` that
/// show theirs, by field name, for fluid of density `rho`; nothing without such sources.
pub fn force_fields(flow: &crate::simple::Simple, rho: f64) -> Vec<(&'static str, Vec<f64>)> {
    if !flow.sources.iter().any(|s| s.force_field().is_some()) {
        return Vec::new();
    }
    let time = flow.transient.as_ref().map(|t| (t.dt, t.time));
    let ctx = SourceContext { mesh: &flow.m, u: &flow.u, flux: &flow.flux, nu: flow.settings.nu, time };
    crate::sources::force_fields(&flow.sources, &ctx, rho)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Bc;
    use crate::simple::{FlowBc, Settings, Simple};
    use fluidcraft_case::zones::{OpenWaterPoint, Rotation};
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use fluidcraft_mesh::PatchKind;

    fn cube(n: usize) -> FvMesh {
        FvMesh::new(BlockMesh::new([n, n, n], [-1.0; 3], [1.0; 3]).build().unwrap())
    }

    fn disk(t: f64, q: f64, distribution: Distribution, rotation: Rotation) -> ActuatorDisk {
        ActuatorDisk { thrust: t, torque: q, hub_radius: 0.15, distribution, rotation, ..Default::default() }
    }

    /// Thrust along the axis and torque about it of the force `s` puts on the fluid (ρ = rho).
    fn integrals(s: &PropellerDisk, m: &FvMesh, rho: f64) -> (f64, f64, V3) {
        let n = m.n_cells();
        let u = [0, 1, 2].map(|_| ScalarField::uniform(m, "u", 0.0, Bc::ZeroGradient));
        let ctx = SourceContext { mesh: m, u: &u, flux: &[], nu: 1e-6, time: None };
        let f: Vec<Vec<f64>> = (0..3)
            .map(|i| {
                let (mut su, mut sp) = (vec![0.0; n], vec![0.0; n]);
                s.add(&ctx, i, &mut su, &mut sp);
                assert!(sp.iter().all(|x| *x == 0.0), "a disk's force is explicit");
                su
            })
            .collect();
        let (cc, vol) = (m.mesh.cell_centres(), m.mesh.cell_volumes());
        let d = s.cells();
        let (mut thrust, mut torque, mut total) = (0.0, 0.0, [0.0; 3]);
        for c in 0..n {
            let fc: V3 = std::array::from_fn(|i| rho * f[i][c] * vol[c]);
            thrust += dot(fc, d.axis);
            torque += dot(cross(sub(cc[c], d.centre), fc), d.axis);
            for i in 0..3 {
                total[i] += fc[i];
            }
        }
        (thrust, torque, total)
    }

    #[test]
    fn thrust_and_torque_integrate_to_the_input_exactly() {
        let m = cube(16);
        let rho = 998.0;
        // an oblique axis, off the mesh's lines, so cells are cut at every radius
        let axis = [1.0, 0.4, -0.3];
        let shape = ZoneShape::Cylinder { centre: [0.05, -0.02, 0.03], axis, radius: 0.8, length: 0.4 };
        let cells = crate::sources::cells_in(&m, &shape);
        assert!(cells.len() > 100, "{}", cells.len());
        for distribution in Distribution::ALL {
            for rotation in Rotation::ALL {
                let s = PropellerDisk::build("Prop", &shape, &disk(250.0, 40.0, distribution, rotation), &cells, &m, None, rho).unwrap();
                let (t, q, total) = integrals(&s, &m, rho);
                assert!((t - 250.0).abs() < 1e-9 * 250.0, "{distribution:?}: thrust {t}");
                assert!((q - rotation.sign() * 40.0).abs() < 1e-9 * 40.0, "{distribution:?} {rotation:?}: torque {q}");
                // the swirl nearly cancels sideways; the net force lies along the axis
                let a = unit(axis).unwrap();
                let side = norm(sub(total, scale(a, dot(total, a))));
                assert!(side < 0.05 * 250.0, "{distribution:?}: side force {side}");
            }
        }
    }

    #[test]
    fn hough_ordway_constants_match_the_closed_form() {
        // the discrete normalisation on a fine radial quadrature tends to
        // A_x = (105/8) T / (π Δ (3 R_H + 4 R)(R − R_H)), A_θ = A_x Q / (T R)
        let (r_tip, hub, delta, t, q) = (1.3, 0.25, 0.1, 1000.0, 150.0);
        let n = 200_000;
        let (mut sx, mut st) = (0.0, 0.0);
        for k in 0..n {
            let r = hub + (k as f64 + 0.5) / n as f64 * (r_tip - hub);
            let dv = 2.0 * PI * r * delta * (r_tip - hub) / n as f64;
            let (fx, ft) = radial_shape(Distribution::Optimum, r, hub, r_tip);
            sx += fx * dv;
            st += ft * r * dv;
        }
        let a_x = 105.0 / 8.0 * t / (PI * delta * (3.0 * hub + 4.0 * r_tip) * (r_tip - hub));
        let a_t = 105.0 / 8.0 * q / (PI * delta * r_tip * (3.0 * hub + 4.0 * r_tip) * (r_tip - hub));
        assert!((t / sx / a_x - 1.0).abs() < 1e-6, "{} vs {a_x}", t / sx);
        assert!((q / st / a_t - 1.0).abs() < 1e-6, "{} vs {a_t}", q / st);
        // zero at the hub and the tip, largest at two thirds of the blade
        assert_eq!(radial_shape(Distribution::Optimum, hub, hub, r_tip).0, 0.0);
        assert_eq!(radial_shape(Distribution::Optimum, r_tip, hub, r_tip).0, 0.0);
        let at = |s: f64| radial_shape(Distribution::Optimum, hub + s * (r_tip - hub), hub, r_tip).0;
        assert!(at(2.0 / 3.0) > at(0.6) && at(2.0 / 3.0) > at(0.72));
    }

    #[test]
    fn momentum_theory_takes_the_disks_own_speed_off() {
        // U = 2 m/s, C_T = 1: the disk sees U (1 + a) with a = (√(1 + C_T) − 1)/2
        let (u, rho, area) = (2.0, 1000.0, 0.5);
        let ct = 1.0;
        let t = ct * 0.5 * rho * u * u * area;
        let a = ((1.0f64 + ct).sqrt() - 1.0) / 2.0;
        let v_disk = u * (1.0 + a);
        assert!((advance_speed(v_disk, t, rho, area) - u).abs() < 1e-12);
        // a braking disk (a turbine, C_T = 8/9 at a = 1/3) sees U (1 − a)
        let t = -8.0 / 9.0 * 0.5 * rho * u * u * area;
        assert!((advance_speed(u * (1.0 - 1.0 / 3.0), t, rho, area) - u).abs() < 1e-12);
        // reverse flow is taken as it is, and a propeller's advance speed is never below zero
        assert_eq!(advance_speed(-0.3, 100.0, rho, area), -0.3);
        assert_eq!(advance_speed(0.01, 1e6, rho, area), 0.0);
    }

    #[test]
    fn the_open_water_curve_gives_the_operating_point() {
        let d = ActuatorDisk {
            mode: DiskMode::OpenWater,
            rpm: 600.0,
            open_water: vec![OpenWaterPoint { j: 0.2, kt: 0.4, kq: 0.06 }, OpenWaterPoint { j: 0.8, kt: 0.1, kq: 0.025 }],
            ..Default::default()
        };
        let (diameter, rho) = (0.25, 1000.0);
        // n = 10 rev/s, V_A = 1.25 m/s: J = 0.5, KT = 0.25, KQ = 0.0425
        let p = operating_point(&d, diameter, rho, 1.4, 1.25);
        let (j, kt, kq) = p.coefficients.unwrap();
        assert!((j - 0.5).abs() < 1e-12 && (kt - 0.25).abs() < 1e-12 && (kq - 0.0425).abs() < 1e-12);
        assert!((p.thrust - rho * 100.0 * diameter.powi(4) * 0.25).abs() < 1e-9);
        assert!((p.torque - rho * 100.0 * diameter.powi(5) * 0.0425).abs() < 1e-9);
        assert!((p.efficiency().unwrap() - 0.5 * 0.25 / (2.0 * PI * 0.0425)).abs() < 1e-12);
        assert!(!p.beyond_curve);
        // beyond the curve: held at its end, and said
        let p = operating_point(&d, diameter, rho, 3.0, 2.5);
        assert!(p.beyond_curve && (p.coefficients.unwrap().1 - 0.1).abs() < 1e-12);
        // a given thrust with a rotation rate reports its coefficients
        let g = ActuatorDisk { thrust: 390.625, torque: 2.0, rpm: 600.0, ..Default::default() };
        let p = operating_point(&g, diameter, rho, 1.0, 1.0);
        assert_eq!(p.thrust, 390.625);
        assert!((p.coefficients.unwrap().1 - 1.0).abs() < 1e-12, "KT = T/(ρ n² D⁴) = 1");
    }

    #[test]
    fn the_disk_reads_its_operating_point_from_the_flow() {
        // a uniform 1.25 m/s through the disk, measured on a plane upstream: J = V/(nD) exactly
        let m = cube(12);
        let shape = ZoneShape::Cylinder { centre: [0.2, 0.0, 0.0], axis: [1.0, 0.0, 0.0], radius: 0.6, length: 0.4 };
        let cells = crate::sources::cells_in(&m, &shape);
        let d = ActuatorDisk {
            mode: DiskMode::OpenWater,
            rpm: 60.0,
            hub_radius: 0.0,
            inflow: Inflow::Upstream,
            upstream_diameters: 0.75,
            open_water: vec![OpenWaterPoint { j: 0.0, kt: 0.5, kq: 0.08 }, OpenWaterPoint { j: 2.0, kt: 0.1, kq: 0.02 }],
            ..Default::default()
        };
        let mut s = PropellerDisk::build("Prop", &shape, &d, &cells, &m, None, 1000.0).unwrap();
        let u = [1.25, 0.0, 0.0].map(|v| ScalarField::uniform(&m, "u", v, Bc::ZeroGradient));
        let ctx = SourceContext { mesh: &m, u: &u, flux: &[], nu: 1e-6, time: None };
        s.prepare(&ctx);
        let p = s.operating_point();
        let (j, kt, _) = p.coefficients.unwrap();
        assert!((j - 1.25 / 1.2).abs() < 1e-12, "J = {j}");
        assert!((kt - (0.5 - 0.2 * j)).abs() < 1e-12);
        assert!((p.thrust - 1000.0 * 1.2f64.powi(4) * kt).abs() < 1e-9);
        let (t, _, _) = integrals(&s, &m, 1000.0);
        assert!((t - p.thrust).abs() < 1e-9 * p.thrust);
        let names: Vec<String> = s.report(&ctx).into_iter().map(|r| r.0).collect();
        assert!(names.contains(&"Open-water efficiency".to_string()) && names.contains(&"Advance ratio J".to_string()));
        // at the disk without a thrust yet, the advance speed is the disk's own average
        let mut d2 = d.clone();
        d2.inflow = Inflow::Disk;
        let mut s2 = PropellerDisk::build("Prop", &shape, &d2, &cells, &m, None, 1000.0).unwrap();
        s2.point.thrust = 0.0;
        s2.prepare(&ctx);
        assert!((s2.operating_point().advance_speed - 1.25).abs() < 1e-12);
    }

    #[test]
    fn the_report_reads_one_line_per_source() {
        let rows = [
            ("Prop".to_string(), "Thrust".to_string(), 1234.5678, "N"),
            ("Prop".to_string(), "Advance ratio J".to_string(), 0.61234, ""),
            ("Fan".to_string(), "Volume flow".to_string(), 0.0001234, "m³/s"),
        ];
        // the zones' shared report (crate::porous::report_lines): SI units pass through
        assert_eq!(crate::porous::report_lines(&rows, 1000.0), ["Zone Prop: Thrust 1235 N, Advance ratio J 0.6123", "Zone Fan: Volume flow 1.234e-4 m³/s"]);
    }

    #[test]
    fn coarse_disks_are_warned_about() {
        let warnings = |m: &FvMesh, radius: f64, length: f64| {
            let shape = ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius, length };
            let cells = crate::sources::cells_in(m, &shape);
            PropellerDisk::build("Prop", &shape, &disk(1.0, 0.0, Distribution::Uniform, Rotation::Clockwise), &cells, m, None, 1.0).unwrap().warnings()
        };
        // cells a third of a metre across: two along a 0.7 m radius, one through 0.4 m
        let coarse = cube(6);
        let w = warnings(&coarse, 0.7, 0.4);
        assert!(w.iter().any(|w| w.contains("along its radius")) && w.iter().any(|w| w.contains("cells thick")), "{w:?}");
        let w = warnings(&coarse, 0.3, 0.4);
        assert!(w.iter().any(|w| w.contains("only 8 cells")), "{w:?}");
        // 11 cells along the radius and 4 through the thickness raise nothing
        let fine = FvMesh::new(BlockMesh::new([10, 32, 32], [-0.25, -1.0, -1.0], [0.25, 1.0, 1.0]).build().unwrap());
        let w = warnings(&fine, 0.7, 0.2);
        assert!(w.is_empty(), "{w:?}");
        // a cylinder sticking out of the fluid
        let w = warnings(&fine, 2.0, 0.2);
        assert!(w.iter().any(|w| w.contains("holds fluid cells")), "{w:?}");
    }

    #[test]
    fn a_disk_needs_a_cylinder_and_cells_outside_its_hub() {
        let m = cube(8);
        let ball = ZoneShape::Sphere { centre: [0.0; 3], radius: 0.5 };
        let cells = crate::sources::cells_in(&m, &ball);
        let e = PropellerDisk::build("Prop", &ball, &ActuatorDisk::default(), &cells, &m, None, 1.0).err().unwrap();
        assert!(e.message.contains("cylinder"), "{e:?}");
        let shape = ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 0.5, length: 0.5 };
        let cells = crate::sources::cells_in(&m, &shape);
        let hub = ActuatorDisk { hub_radius: 0.6, ..Default::default() };
        let e = PropellerDisk::build("Prop", &shape, &hub, &cells, &m, None, 1.0).err().unwrap();
        assert!(e.message.contains("hub"), "{e:?}");
    }

    /// A channel with slip walls and plug flow at 1 m/s, 40 cells along it, 0.1 m square.
    fn channel() -> Simple {
        let mesh = BlockMesh::new([40, 2, 2], [0.0, 0.0, 0.0], [1.0, 0.1, 0.1])
            .shape(CellShape::Hex)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Symmetry)
            .side(3, "top", PatchKind::Symmetry)
            .side(4, "back", PatchKind::Symmetry)
            .side(5, "front", PatchKind::Symmetry)
            .build()
            .unwrap();
        let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1e-2, ..Default::default() }).unwrap();
        s.set_velocity(|_| [1.0, 0.0, 0.0]);
        s
    }

    /// A disk across the middle of the channel, 0.1 m thick, with the channel's area (0.01 m²).
    fn channel_disk() -> ZoneShape {
        ZoneShape::Cylinder { centre: [0.5, 0.05, 0.05], axis: [1.0, 0.0, 0.0], radius: 0.1 / PI.sqrt(), length: 0.1 }
    }

    /// Kinematic pressure far upstream, and the largest departures from plug flow of the cell
    /// velocities and of the face fluxes (relative to the face's area).
    fn upstream_pressure_and_wiggle(s: &Simple) -> (f64, f64, f64) {
        let (mut p, mut k, mut wiggle) = (0.0, 0, 0.0f64);
        for (c, x) in s.m.mesh.cell_centres().iter().enumerate() {
            wiggle = wiggle.max((s.u[0].cells[c] - 1.0).abs());
            if x[0] < 0.2 {
                p += s.p.cells[c];
                k += 1;
            }
            if x[0] > 0.8 {
                assert!(s.p.cells[c].abs() < 0.01, "p({}) = {}", x[0], s.p.cells[c]);
            }
        }
        let sf = s.m.mesh.face_areas();
        let flux = (0..s.m.n_internal()).map(|f| (s.flux[f] - sf[f][0]).abs() / norm(sf[f])).fold(0.0, f64::max);
        (p / k as f64, wiggle, flux)
    }

    #[test]
    fn a_disk_filling_a_slip_channel_takes_its_pressure_jump() {
        // continuity keeps the plug flow; the disk raises the pressure by T/(ρA) across it:
        // T = 0.005 N on 0.01 m² of fluid with ρ = 1 (C_T = 1) is 0.5 m²/s² of kinematic pressure
        let mut s = channel();
        let shape = channel_disk();
        let cells = crate::sources::cells_in(&s.m, &shape);
        assert_eq!(cells.len(), 16);
        let d = ActuatorDisk { thrust: 0.005, torque: 0.0, ..Default::default() };
        let disk = PropellerDisk::build("Disk", &shape, &d, &cells, &s.m, None, 1.0).unwrap();
        s.add_momentum_source(Box::new(disk));
        for _ in 0..300 {
            s.iterate();
        }
        let (p, wiggle, flux) = upstream_pressure_and_wiggle(&s);
        assert!((p + 0.5).abs() < 0.005, "upstream p = {p}, expected −0.5");
        // the face fluxes keep the plug flow; the cell velocities wiggle a little next to the
        // disk's faces (a step in the body force on a collocated grid)
        assert!(flux < 1e-4, "face flux off plug flow by {flux}");
        assert!(wiggle < 0.03, "cell velocities off plug flow by {wiggle}");
        let r = s.source_report();
        assert!(r.iter().any(|(n, l, v, u)| n == "Disk" && l == "Thrust" && *v == 0.005 && *u == "N"), "{r:?}");
    }

    #[test]
    fn a_fan_in_a_channel_works_at_its_curves_point() {
        // 0.01 m² at 1 m/s is 0.01 m³/s, where the curve gives a 0.4 Pa rise: with ρ = 1 the
        // kinematic pressure rises by 0.4 across the fan
        let mut s = channel();
        let shape = channel_disk();
        let cells = crate::sources::cells_in(&s.m, &shape);
        let point = |flow, pressure_rise| fluidcraft_case::zones::FanPoint { flow, pressure_rise };
        let fan = Fan { curve: vec![point(0.0, 0.6), point(0.02, 0.2)], hub_radius: 0.0 };
        let f = FanZone::build("Fan", &shape, &fan, &cells, &s.m, 1.0).unwrap();
        assert!((f.cells.area() - 0.01).abs() < 1e-15);
        s.add_momentum_source(Box::new(f));
        for _ in 0..300 {
            s.iterate();
        }
        let r = s.source_report();
        let get = |what: &str| r.iter().find(|x| x.0 == "Fan" && x.1 == what).unwrap_or_else(|| panic!("{what}: {r:?}")).2;
        let (flow, rise) = (get("Volume flow"), get("Pressure rise"));
        assert!((flow - 0.01).abs() < 5e-4, "flow {flow}");
        assert!((rise - (0.6 - 20.0 * flow)).abs() < 1e-12, "rise {rise} at {flow}");
        let (p, wiggle, flux) = upstream_pressure_and_wiggle(&s);
        assert!((p + rise).abs() < 0.005, "upstream p = {p}, expected −{rise}");
        assert!(flux < 1e-4 && wiggle < 0.03, "plug flow: faces {flux}, cells {wiggle}");
    }
}
