// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mixing planes between blade rows in steady runs ("Mixing plane interface" in STAR-CCM+,
//! "Mixing plane model" in Fluent): the two sides of a mesh interface stay boundaries of the
//! mesh, and each outer iteration passes the flow of one side to the other averaged around the
//! circumference, band by band across the passage (Denton 1992).
//!
//! # What crosses the plane
//!
//! Before every outer iteration [`MixingPlane::update`] averages the upstream side band by band
//! and gives the downstream side the averages as an inlet profile, and the downstream side's
//! static pressure back to the upstream side as an outlet profile (the pairing of ANSYS Fluent
//! 12.0 Theory Guide, section 2.3.2):
//!
//! * **mass**: the downstream faces of a band take, together, the band's net flow through the
//!   upstream side, scaled by the ratio of the two sides' shares of the circumference when the
//!   rows are meshed as sectors of different pitch (whose sides may lean and bend with the
//!   blades). The through-flow velocity is uniform over the band, and solved for so that the
//!   band's inflow is that flow exactly: mass is conserved across the plane at every iteration,
//!   to round-off (a mass-flow inlet, as Fluent's mixing plane offers);
//! * **flow direction and swirl**: the band's velocity along the plane (radial on a disc, axial
//!   on a cylinder) and its angular momentum r u_θ, averaged by mass flow, so the band's flux of
//!   angular momentum crosses unchanged; each downstream face turns at u_θ = (r u_θ)/r at its own
//!   radius. Velocities are absolute (the rotating frames of [`crate::mrf`] solve for the
//!   absolute velocity), so nothing changes frame at the plane;
//! * **turbulence, temperature and scalars**: averaged by mass flow, so their fluxes cross
//!   unchanged too;
//! * **pressure**: the downstream band's static pressure, averaged by area, is the upstream
//!   band's outlet pressure, under-relaxed by [`PRESSURE_RELAXATION`]. Flow that comes back
//!   through the upstream side has taken its speed u_n from that pressure, so its faces have
//!   what is left, p − ½ u_n² (the directional do-nothing condition of Bruneau and Fabrie 1994;
//!   relaxed as at a total-pressure inlet, [`TOTAL_PRESSURE_RELAX`]). Up to 0.13.0 they had the
//!   whole pressure: nothing held such flow back, and behind the tips of a turbine's rotor it
//!   grew without end.
//!
//! With [`MixingAveraging::Area`] everything but the mass flow is the plain mean over the band's
//! faces. The mass averages weigh each face by its outflow only, so faces where the flow comes
//! back through the upstream side do not count. A band whose net flow turns back (from the
//! downstream side to the upstream one) has nothing to pass on: its downstream faces keep their
//! own values, those of the cells next to them, until the flow goes the right way again, and the
//! run's warnings say so.
//!
//! # Bands
//!
//! The bands follow the plane's meridional line: radial bands on a disc normal to the axis (an
//! axial machine), axial bands on a cylinder about it (a radial machine), bands along the cone
//! in between ([`BandLayout`]). They split the plane's extent along that line evenly. Their
//! number, when not set, is the extent over the typical face size across the passage on the
//! coarser side, at least [`MIN_BANDS`] and at most [`MAX_BANDS`]; bands without a face centre on
//! either side are merged with the next, so each band has faces on both sides (Ansys Fluent
//! User's Guide 2024 R2, section 14.3: as many bands as the mesh resolves).
//!
//! # What the run reports
//!
//! [`MixingPlane::summary`]: the mass flow through each side (over the full circumference) and
//! the imbalance between them, the total pressure on each side and the mixed-out total pressure
//! upstream, and the mixing loss, the drop in mass-averaged total pressure across the plane. The
//! mixed-out state of a band is the uniform flow with the band's mass flow, momentum normal to
//! the plane and angular momentum (Denton 1993; Cumpsty and Horlock 2006).
//!
//! # Sources
//!
//! J. D. Denton, "The calculation of three-dimensional viscous flow through multistage
//! turbomachines", ASME Journal of Turbomachinery 114(1), 18–26, 1992. J. D. Denton, "Loss
//! mechanisms in turbomachines", ASME Journal of Turbomachinery 115(4), 621–656, 1993.
//! N. A. Cumpsty and J. H. Horlock, "Averaging nonuniform flow for a purpose", ASME Journal of
//! Turbomachinery 128(1), 120–129, 2006. C.-H. Bruneau and P. Fabrie, "Effective downstream
//! boundary conditions for incompressible Navier–Stokes equations", International Journal for
//! Numerical Methods in Fluids 19(8), 693–705, 1994. ANSYS Fluent 12.0 Theory Guide, section
//! 2.3.2, "The Mixing Plane Model", ANSYS Inc., 2009. Ansys Fluent User's Guide, Release 2024
//! R2, section 14.3, "Blade Row Interaction Modeling".
#![allow(clippy::needless_range_loop)]

pub mod case;

use crate::simple::{Simple, TOTAL_PRESSURE_RELAX};
use crate::{FvMesh, V3};
use fluidcraft_case::mixing::{MixingAveraging, MAX_BANDS, MIN_BANDS};
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub};
use std::f64::consts::{PI, TAU};

/// Under-relaxation of the static pressure each band passes upstream: half of the change per
/// outer iteration (FluidCraft's choice; Fluent relaxes the mixing plane's profiles too). The
/// mass flow is passed in full, so that mass is conserved at every iteration.
pub const PRESSURE_RELAXATION: f64 = 0.5;

/// The machine's axis: a point on it and its direction (a unit vector).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Axis {
    pub origin: V3,
    pub direction: V3,
}

impl Axis {
    /// The axis through `origin` along `direction` (of any length); None for a zero direction.
    pub fn new(origin: V3, direction: V3) -> Option<Axis> {
        let n = norm(direction);
        (n.is_finite() && n > 0.0).then(|| Axis { origin, direction: scale(direction, 1.0 / n) })
    }

    /// Axial position and radius of `x`, and the radial and tangential unit vectors there
    /// (zero on the axis). The tangential one turns positively about the axis.
    pub fn cylindrical(&self, x: V3) -> (f64, f64, V3, V3) {
        let d = sub(x, self.origin);
        let z = dot(d, self.direction);
        let rv = sub(d, scale(self.direction, z));
        let r = norm(rv);
        if r <= 0.0 {
            return (z, 0.0, [0.0; 3], [0.0; 3]);
        }
        let er = scale(rv, 1.0 / r);
        (z, r, er, cross(self.direction, er))
    }
}

/// How the bands of a mixing plane lie.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BandLayout {
    /// On a disc normal to the axis (an axial machine): bands from hub to tip.
    Radial,
    /// On a cylinder about the axis (a radial machine): bands along the axis.
    Axial,
    /// On a cone (a mixed-flow machine): bands along the cone.
    Conical,
}

impl BandLayout {
    pub fn label(self) -> &'static str {
        match self {
            BandLayout::Radial => "radial",
            BandLayout::Axial => "axial",
            BandLayout::Conical => "conical",
        }
    }
}

/// One side of a mixing plane: its faces, their bands and their geometry about the axis.
#[derive(Clone, Debug)]
pub struct Side {
    /// The mesh surfaces (patches) of the side.
    pub patches: Vec<String>,
    /// Its boundary faces.
    pub faces: Vec<usize>,
    /// The band of each face.
    pub band: Vec<usize>,
    /// Radius of each face centre, m.
    radius: Vec<f64>,
    /// Radial and tangential unit vectors at each face centre.
    radial: Vec<V3>,
    tangential: Vec<V3>,
    /// Area of each face, m².
    area: Vec<f64>,
    /// Area of each band, m².
    pub band_area: Vec<f64>,
    /// The share of the full circumference the side covers: 1 for a whole ring, 1/7 for one
    /// passage of seven.
    pub coverage: f64,
}

/// What [`MixingPlane::new`] needs: the plane's name, the surfaces of its upstream and
/// downstream sides, the axis, the bands asked for (None: automatic) and the averaging.
pub struct Spec<'a> {
    pub name: &'a str,
    pub upstream: &'a [String],
    pub downstream: &'a [String],
    pub axis: Axis,
    pub bands: Option<u32>,
    pub averaging: MixingAveraging,
}

/// A mixing plane on the flow's mesh, and what its latest exchange found.
#[derive(Clone, Debug)]
pub struct MixingPlane {
    pub name: String,
    pub axis: Axis,
    pub upstream: Side,
    pub downstream: Side,
    pub layout: BandLayout,
    /// The through-flow direction in the meridional plane, from the upstream side to the
    /// downstream one, as (axial, radial) components.
    pub normal: [f64; 2],
    /// The direction along the plane in the meridional plane, (axial, radial).
    pub tangent: [f64; 2],
    /// Bands across the passage, once merged so that each has faces on both sides.
    pub bands: usize,
    /// The bands set, or found from the face sizes, before merging.
    pub raw_bands: usize,
    pub averaging: MixingAveraging,
    /// Under-relaxation of the pressure passed upstream (1: none).
    pub relaxation: f64,
    /// Net flow of each band through the upstream side at the latest exchange, m³/s, positive
    /// downstream.
    pub band_flow: Vec<f64>,
    /// The bands whose flow turned back at the latest exchange.
    pub reversed: Vec<bool>,
    /// Exchanges done, and how many found flow turning back.
    pub updates: usize,
    pub reversed_updates: usize,
    /// Where the plane lies in the gap between the rows' blades, 0 at the upstream row's
    /// trailing edge and 1 at the downstream row's leading edge, when both rows have blades
    /// ([`case`] measures it).
    pub gap_position: Option<f64>,
}

/// What a mixing plane passed, at the end of a run (SI units).
#[derive(Clone, Debug, PartialEq)]
pub struct Summary {
    pub name: String,
    /// Mass flow out through the upstream side and in through the downstream one, kg/s, over
    /// the full circumference.
    pub mass_flow: [f64; 2],
    /// Their difference over the larger, %.
    pub imbalance: f64,
    /// Mass-averaged total pressure on the upstream side, Pa.
    pub total_pressure_up: f64,
    /// Mixed-out total pressure on the upstream side, Pa.
    pub mixed_out_up: f64,
    /// Mass-averaged total pressure on the downstream side, Pa: uniform in each band, so also
    /// its mixed-out value.
    pub total_pressure_down: f64,
    pub bands: usize,
    pub layout: BandLayout,
    pub averaging: MixingAveraging,
    /// Bands whose flow turned back at the latest exchange.
    pub reversed: usize,
    /// See [`MixingPlane::gap_position`].
    pub gap_position: Option<f64>,
}

impl Summary {
    /// The drop in mass-averaged total pressure across the plane, Pa.
    pub fn mixing_loss(&self) -> f64 {
        self.total_pressure_up - self.total_pressure_down
    }

    /// The run's note. The advisor reads the mass imbalance, the bands and the position in the
    /// gap from it (`fluidcraft_advisor::MixingFacts::with_notes`): keep their wording.
    pub fn line(&self) -> String {
        let mut s = format!(
            "mixing plane {}: {} kg/s upstream, {} kg/s downstream (mass imbalance {:.3} %); total pressure {} Pa upstream (mixed out {} Pa), {} Pa downstream (mixing loss {} Pa); {} {} band{}, {}",
            self.name,
            sig4(self.mass_flow[0]),
            sig4(self.mass_flow[1]),
            self.imbalance,
            sig4(self.total_pressure_up),
            sig4(self.mixed_out_up),
            sig4(self.total_pressure_down),
            sig4(self.mixing_loss()),
            self.bands,
            self.layout.label(),
            if self.bands == 1 { "" } else { "s" },
            match self.averaging {
                MixingAveraging::Mass => "mass-averaged",
                MixingAveraging::Area => "area-averaged",
            }
        );
        if let Some(g) = self.gap_position {
            s.push_str(&format!("; it lies {:.0} % of the way from the upstream row's blades to the downstream row's", 100.0 * g));
        }
        if self.reversed > 0 {
            s.push_str(&format!("; the flow turned back in {} band{}", self.reversed, if self.reversed == 1 { "" } else { "s" }));
        }
        s
    }
}

/// `x` to four significant digits.
fn sig4(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    let digits = (3 - x.abs().log10().floor() as i32).clamp(0, 12) as usize;
    format!("{x:.digits$}")
}

impl MixingPlane {
    /// Build the plane on mesh `m`: the faces of both sides, the through-flow direction, the
    /// bands and the sides' shares of the circumference.
    pub fn new(m: &FvMesh, spec: &Spec) -> Result<MixingPlane, String> {
        let name = spec.name;
        let faces_of = |names: &[String], which: &str| -> Result<Vec<usize>, String> {
            let mut v = vec![];
            for n in names {
                let p = m.mesh.patch(n).ok_or_else(|| format!("mixing plane {name}: the mesh has no surface {n} (on its {which} side)"))?;
                v.extend(p.faces());
            }
            if v.is_empty() {
                return Err(format!("mixing plane {name}: its {which} side has no faces"));
            }
            Ok(v)
        };
        let up = faces_of(spec.upstream, "upstream")?;
        let down = faces_of(spec.downstream, "downstream")?;
        if up.iter().any(|f| down.contains(f)) {
            return Err(format!("mixing plane {name}: a surface is on both of its sides"));
        }
        let axis = spec.axis;
        let a = axis.direction;
        let (fc, sf) = (m.mesh.face_centres(), m.mesh.face_areas());
        // the through-flow direction: out through the upstream side, in through the downstream
        let (mut nm, mut lean, mut total) = ([0.0; 2], 0.0, 0.0);
        for (faces, sign) in [(&up, 1.0), (&down, -1.0)] {
            for &f in faces.iter() {
                let (_, _, er, et) = axis.cylindrical(fc[f]);
                nm[0] += sign * dot(sf[f], a);
                nm[1] += sign * dot(sf[f], er);
                lean += dot(sf[f], et).abs();
                total += norm(sf[f]);
            }
        }
        if lean > 0.2 * total {
            return Err(format!("mixing plane {name} is not a surface of revolution about the axis: {:.0} % of its faces' area faces round the axis", 100.0 * lean / total));
        }
        let len = nm[0].hypot(nm[1]);
        if len.is_nan() || len <= 1e-6 * total {
            return Err(format!("mixing plane {name}: its two sides do not face each other across a surface about the axis"));
        }
        let normal = [nm[0] / len, nm[1] / len];
        let mvec = |er: V3| add(scale(a, normal[0]), scale(er, normal[1]));
        let facing = |faces: &[usize]| faces.iter().map(|&f| dot(mvec(axis.cylindrical(fc[f]).2), sf[f])).sum::<f64>();
        if facing(&up) <= 0.0 || facing(&down) >= 0.0 {
            return Err(format!("mixing plane {name}: its two sides do not face each other (the flow would leave or enter through both)"));
        }
        let mut tangent = [-normal[1], normal[0]];
        let flip = if tangent[1].abs() >= tangent[0].abs() { tangent[1] < 0.0 } else { tangent[0] < 0.0 };
        if flip {
            tangent = [-tangent[0], -tangent[1]];
        }
        let steep = 20f64.to_radians().cos();
        let layout = if normal[0].abs() >= steep {
            BandLayout::Radial
        } else if normal[1].abs() >= steep {
            BandLayout::Axial
        } else {
            BandLayout::Conical
        };
        // each face's centre and extent along the plane
        let along = |x: V3| {
            let (z, r, _, _) = axis.cylindrical(x);
            tangent[0] * z + tangent[1] * r
        };
        let pts = m.mesh.points();
        let extent = |f: usize| {
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for &p in m.mesh.face(f) {
                let s = along(pts[p]);
                lo = lo.min(s);
                hi = hi.max(s);
            }
            (along(fc[f]), lo, hi)
        };
        let eu: Vec<(f64, f64, f64)> = up.iter().map(|&f| extent(f)).collect();
        let ed: Vec<(f64, f64, f64)> = down.iter().map(|&f| extent(f)).collect();
        let lo = eu.iter().chain(&ed).map(|e| e.1).fold(f64::INFINITY, f64::min);
        let hi = eu.iter().chain(&ed).map(|e| e.2).fold(f64::NEG_INFINITY, f64::max);
        let span = hi - lo;
        let median = |e: &[(f64, f64, f64)]| {
            let mut h: Vec<f64> = e.iter().map(|e| e.2 - e.1).collect();
            h.sort_by(f64::total_cmp);
            h[h.len() / 2]
        };
        // the coarser side's face size across the passage
        let h = median(&eu).max(median(&ed));
        let raw = match spec.bands {
            Some(n) => n.clamp(1, MAX_BANDS),
            None if span > 0.0 && h > 0.0 => ((span / h).round().min(MAX_BANDS as f64) as u32).clamp(MIN_BANDS, MAX_BANDS),
            None => MIN_BANDS,
        } as usize;
        // (a face centre on a band's edge goes to the band above it on both sides alike)
        let band_of = |s: f64| -> usize {
            if span.is_nan() || span <= 0.0 {
                return 0;
            }
            let k = ((s - lo) / span * raw as f64 + 1e-9).floor();
            (k.max(0.0) as usize).min(raw - 1)
        };
        let ru: Vec<usize> = eu.iter().map(|e| band_of(e.0)).collect();
        let rd: Vec<usize> = ed.iter().map(|e| band_of(e.0)).collect();
        // merge bands until each has a face on both sides; the last ones join the band before
        let (mut cu, mut cd) = (vec![0usize; raw], vec![0usize; raw]);
        ru.iter().for_each(|&k| cu[k] += 1);
        rd.iter().for_each(|&k| cd[k] += 1);
        let mut merged = vec![0usize; raw];
        let (mut groups, mut has_up, mut has_down) = (0usize, false, false);
        for k in 0..raw {
            merged[k] = groups;
            has_up |= cu[k] > 0;
            has_down |= cd[k] > 0;
            if has_up && has_down {
                groups += 1;
                has_up = false;
                has_down = false;
            }
        }
        let bands = groups.max(1);
        merged.iter_mut().for_each(|k| *k = (*k).min(bands - 1));
        let side = |faces: Vec<usize>, raw_band: &[usize], names: &[String]| -> Side {
            let band: Vec<usize> = raw_band.iter().map(|&k| merged[k]).collect();
            let mut band_area = vec![0.0; bands];
            let (mut radius, mut radial, mut tangential, mut area) = (vec![], vec![], vec![], vec![]);
            for (i, &f) in faces.iter().enumerate() {
                let (_, r, er, et) = axis.cylindrical(fc[f]);
                let ar = norm(sf[f]);
                band_area[band[i]] += ar;
                radius.push(r);
                radial.push(er);
                tangential.push(et);
                area.push(ar);
            }
            let coverage = coverage(m, &faces, &axis, along);
            Side { patches: names.to_vec(), faces, band, radius, radial, tangential, area, band_area, coverage }
        };
        let upstream = side(up, &ru, spec.upstream);
        let downstream = side(down, &rd, spec.downstream);
        Ok(MixingPlane {
            name: name.into(),
            axis,
            upstream,
            downstream,
            layout,
            normal,
            tangent,
            bands,
            raw_bands: raw,
            averaging: spec.averaging,
            relaxation: PRESSURE_RELAXATION,
            band_flow: vec![0.0; bands],
            reversed: vec![false; bands],
            updates: 0,
            reversed_updates: 0,
            gap_position: None,
        })
    }

    /// The through-flow and along-the-plane directions at a point whose radial unit vector is
    /// `er`.
    fn directions(&self, er: V3) -> (V3, V3) {
        let a = self.axis.direction;
        (add(scale(a, self.normal[0]), scale(er, self.normal[1])), add(scale(a, self.tangent[0]), scale(er, self.tangent[1])))
    }

    /// Tell the flow that the pressure of the upstream side is the plane's to write, in every exchange and before the start.
    pub(crate) fn take_upstream(&self, flow: &mut Simple) {
        flow.leave_pressure_on(&self.upstream.patches);
    }

    /// One exchange across the plane, before an outer iteration: the downstream side gets the
    /// upstream side's band averages as its inflow (velocity, turbulence, scalars, and the face
    /// fluxes that carry the band's flow), the upstream side the downstream side's band
    /// pressures, relaxed. See the module documentation.
    pub fn update(&mut self, flow: &mut Simple) {
        self.take_upstream(flow);
        // the upstream side's velocity as the next iteration carries it out (it is a
        // zero-gradient boundary there), from the cells as they stand
        for i in 0..3 {
            let g = crate::periodic::velocity_gradient(&flow.m, &flow.u, i);
            flow.u[i].update_boundary(&flow.m, Some(&g));
        }
        let m = &flow.m;
        let ni = m.n_internal();
        let (sf, own) = (m.mesh.face_areas(), m.mesh.owner());
        let nb = self.bands;
        let a = self.axis.direction;
        let mass = self.averaging == MixingAveraging::Mass;
        // the upstream bands' sums: flow, weight, then weighted velocity along the plane,
        // angular momentum, each turbulence field and each scalar
        let nturb = flow.turbulence.as_ref().map_or(0, |t| t.model.fields().len());
        let k = 4 + nturb + flow.scalars.len();
        let mut sum = vec![0.0; nb * k];
        {
            let turb = flow.turbulence.as_ref().map(|t| t.model.fields()).unwrap_or_default();
            let up = &self.upstream;
            for (i, &f) in up.faces.iter().enumerate() {
                let fl = flow.flux[f];
                let w = if mass { fl.max(0.0) } else { up.area[i] };
                let u = [0, 1, 2].map(|d| flow.u[d].boundary[f - ni]);
                let row = &mut sum[up.band[i] * k..(up.band[i] + 1) * k];
                row[0] += fl;
                row[1] += w;
                row[2] += w * (self.tangent[0] * dot(u, a) + self.tangent[1] * dot(u, up.radial[i]));
                row[3] += w * up.radius[i] * dot(u, up.tangential[i]);
                for (j, t) in turb.iter().enumerate() {
                    row[4 + j] += w * t.boundary[f - ni];
                }
                for (j, s) in flow.scalars.iter().enumerate() {
                    row[4 + nturb + j] += w * s.field.boundary[f - ni];
                }
            }
        }
        // the pressure of the downstream bands goes to the upstream ones, less what the flow that
        // comes back through a face has taken of it there
        let taken: Vec<f64> = self.upstream.faces.iter().zip(&self.upstream.area).map(|(&f, area)| 0.5 * (flow.flux[f] / area).min(0.0).powi(2)).collect();
        let band_mean = |side: &Side, value: &dyn Fn(usize) -> f64| {
            let mut v = vec![0.0; nb];
            for (i, area) in side.area.iter().enumerate() {
                v[side.band[i]] += value(i) * area;
            }
            v.iter().zip(&side.band_area).map(|(s, ar)| s / ar.max(1e-300)).collect::<Vec<f64>>()
        };
        let p_down = band_mean(&self.downstream, &|i| flow.p.boundary[self.downstream.faces[i] - ni]);
        let p_up = band_mean(&self.upstream, &|i| flow.p.boundary[self.upstream.faces[i] - ni] + taken[i]);
        let relax = |by: f64| if self.updates == 0 { 1.0 } else { by };
        let (of_band, of_face) = (relax(self.relaxation), relax(TOTAL_PRESSURE_RELAX));
        for (i, &f) in self.upstream.faces.iter().enumerate() {
            let b = self.upstream.band[i];
            let p = &mut flow.p.boundary[f - ni];
            let had = p_up[b] - *p;
            *p = p_up[b] + of_band * (p_down[b] - p_up[b]) - (had + of_face * (taken[i] - had));
        }
        // the downstream bands' inflow: the velocity along the plane and the swirl from the
        // averages, the through-flow velocity so that the band's inflow is its share of the flow
        let ratio = self.downstream.coverage / self.upstream.coverage;
        let mut reversed: Vec<bool> = (0..nb).map(|b| !(sum[b * k] > 0.0 && sum[b * k + 1] > 0.0)).collect();
        let along: Vec<f64> = (0..nb).map(|b| if reversed[b] { 0.0 } else { sum[b * k + 2] / sum[b * k + 1] }).collect();
        let swirl: Vec<f64> = (0..nb).map(|b| if reversed[b] { 0.0 } else { sum[b * k + 3] / sum[b * k + 1] }).collect();
        let down = &self.downstream;
        let r_min = 1e-9 * down.radius.iter().fold(0.0, |x: f64, r| x.max(*r));
        let turn = |b: usize, i: usize| if down.radius[i] > r_min { swirl[b] / down.radius[i] } else { 0.0 };
        let (mut through, mut rest) = (vec![0.0; nb], vec![0.0; nb]);
        for (i, &f) in down.faces.iter().enumerate() {
            let b = down.band[i];
            let (mv, tv) = self.directions(down.radial[i]);
            through[b] += dot(mv, sf[f]);
            rest[b] += along[b] * dot(tv, sf[f]) + turn(b, i) * dot(down.tangential[i], sf[f]);
        }
        let mut speed = vec![0.0; nb];
        for b in 0..nb {
            if reversed[b] {
                continue;
            }
            // (the downstream side's outward normals point upstream: Σ M·S < 0)
            if through[b] < 0.0 {
                speed[b] = (-ratio * sum[b * k] - rest[b]) / through[b];
            } else {
                reversed[b] = true;
            }
        }
        for (i, &f) in down.faces.iter().enumerate() {
            let b = down.band[i];
            let v: V3 = if reversed[b] {
                [0, 1, 2].map(|d| flow.u[d].cells[own[f]])
            } else {
                let (mv, tv) = self.directions(down.radial[i]);
                add(add(scale(mv, speed[b]), scale(tv, along[b])), scale(down.tangential[i], turn(b, i)))
            };
            for d in 0..3 {
                flow.u[d].boundary[f - ni] = v[d];
            }
            flow.flux[f] = dot(v, sf[f]);
        }
        let value = |b: usize, j: usize, cell: f64| if reversed[b] { cell } else { sum[b * k + j] / sum[b * k + 1] };
        if let Some(t) = flow.turbulence.as_mut() {
            for (j, field) in t.model.fields_mut().into_iter().enumerate() {
                for (i, &f) in down.faces.iter().enumerate() {
                    field.boundary[f - ni] = value(down.band[i], 4 + j, field.cells[own[f]]);
                }
            }
        }
        for (j, s) in flow.scalars.iter_mut().enumerate() {
            for (i, &f) in down.faces.iter().enumerate() {
                s.field.boundary[f - ni] = value(down.band[i], 4 + nturb + j, s.field.cells[own[f]]);
            }
        }
        self.band_flow = (0..nb).map(|b| sum[b * k]).collect();
        self.updates += 1;
        if reversed.iter().any(|r| *r) {
            self.reversed_updates += 1;
        }
        self.reversed = reversed;
    }

    /// What the plane passes as the flow stands, with the fluid's density `rho`.
    pub fn summary(&self, flow: &Simple, rho: f64) -> Summary {
        let ni = flow.m.n_internal();
        let vel = |f: usize| [0, 1, 2].map(|d| flow.u[d].boundary[f - ni]);
        let total = |f: usize| {
            let u = vel(f);
            flow.p.boundary[f - ni] + 0.5 * dot(u, u)
        };
        // upstream: the flow out, its total pressure, and each band's mixed-out state from its
        // area, flow, pressure force and fluxes of momentum along the normal, along the plane
        // and about the axis
        let up = &self.upstream;
        let (mut q_up, mut w_up, mut p0_up) = (0.0, 0.0, 0.0);
        let mut bands = vec![[0.0; 7]; self.bands];
        for (i, &f) in up.faces.iter().enumerate() {
            let fl = flow.flux[f];
            q_up += fl;
            if fl > 0.0 {
                w_up += fl;
                p0_up += fl * total(f);
            }
            let u = vel(f);
            let (mv, tv) = self.directions(up.radial[i]);
            let x = &mut bands[up.band[i]];
            x[0] += up.area[i];
            x[1] += fl;
            x[2] += flow.p.boundary[f - ni] * up.area[i];
            x[3] += fl * dot(u, mv);
            x[4] += fl * dot(u, tv);
            x[5] += fl * up.radius[i] * dot(u, up.tangential[i]);
            x[6] += up.radius[i] * up.area[i];
        }
        let (mut q_mix, mut p0_mix) = (0.0, 0.0);
        for x in &bands {
            if x[1] > 0.0 && x[0] > 0.0 {
                let un = x[1] / x[0];
                let p = (x[2] + x[3] - x[1] * un) / x[0];
                let ut = x[4] / x[1];
                let r = x[6] / x[0];
                let uth = if r > 0.0 { x[5] / x[1] / r } else { 0.0 };
                p0_mix += x[1] * (p + 0.5 * (un * un + ut * ut + uth * uth));
                q_mix += x[1];
            }
        }
        // downstream: the flow in, and its total pressure
        let (mut q_down, mut w_down, mut p0_down) = (0.0, 0.0, 0.0);
        for &f in &self.downstream.faces {
            let fl = -flow.flux[f];
            q_down += fl;
            if fl > 0.0 {
                w_down += fl;
                p0_down += fl * total(f);
            }
        }
        let mass_flow = [rho * q_up / self.upstream.coverage, rho * q_down / self.downstream.coverage];
        let larger = mass_flow[0].abs().max(mass_flow[1].abs());
        let mean = |s: f64, w: f64| if w > 0.0 { rho * s / w } else { f64::NAN };
        Summary {
            name: self.name.clone(),
            mass_flow,
            imbalance: if larger > 0.0 { 100.0 * (mass_flow[0] - mass_flow[1]).abs() / larger } else { 0.0 },
            total_pressure_up: mean(p0_up, w_up),
            mixed_out_up: mean(p0_mix, q_mix),
            total_pressure_down: mean(p0_down, w_down),
            bands: self.bands,
            layout: self.layout,
            averaging: self.averaging,
            reversed: self.reversed.iter().filter(|r| **r).count(),
            gap_position: self.gap_position,
        }
    }

    /// Write the band of every face of the two sides, counted from 1, into `out`, one value per
    /// boundary face of mesh `m`: the "Mixing plane band" field of scenes.
    pub fn mark_bands(&self, m: &FvMesh, out: &mut [f64]) {
        let ni = m.n_internal();
        for side in [&self.upstream, &self.downstream] {
            for (i, &f) in side.faces.iter().enumerate() {
                out[f - ni] = (side.band[i] + 1) as f64;
            }
        }
    }
}

/// The share of the full circumference about `axis` that faces `faces` of mesh `m` cover (1 for a whole ring): the angle they cover on
/// circles about the axis, the median of nine between their first and last corner along the plane's line, over 2π. On every circle the
/// sides between two sectors cut off the pitch, also where they lean or bend from the hub to the casing, as those between blades do.
/// What an uneven edge leaves open at the hub or at the casing does not count.
fn coverage(m: &FvMesh, faces: &[usize], axis: &Axis, along: impl Fn(V3) -> f64) -> f64 {
    const CIRCLES: usize = 9;
    let a = axis.direction;
    let pick = if a[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let e1 = sub(pick, scale(a, dot(pick, a)));
    let e1 = scale(e1, 1.0 / norm(e1));
    let e2 = cross(a, e1);
    let pts = m.mesh.points();
    // a corner's place along the line, and its angle, which a corner on the axis has not
    let place = |p: usize| {
        let d = sub(pts[p], axis.origin);
        let (x1, x2) = (dot(d, e1), dot(d, e2));
        (along(pts[p]), (x1.hypot(x2) > 1e-12 * (1.0 + norm(d))).then(|| x2.atan2(x1)))
    };
    let corners: Vec<Vec<(f64, Option<f64>)>> = faces.iter().map(|&f| m.mesh.face(f).iter().map(|&p| place(p)).collect()).collect();
    let (lo, hi) = corners.iter().flatten().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| (lo.min(c.0), hi.max(c.0)));
    let mut covered: Vec<f64> = (0..CIRCLES)
        .map(|k| {
            let circle = lo + (hi - lo) * (k as f64 + 0.5) / CIRCLES as f64;
            // a face covers the angle that its outline turns through beyond the circle; what two faces share cancels
            let beyond = |s: f64, t: f64| {
                let (low, high) = (s.min(t), s.max(t));
                if high > low {
                    ((high - circle) / (high - low)).clamp(0.0, 1.0)
                } else if low >= circle {
                    1.0
                } else {
                    0.0
                }
            };
            let mut angle = 0.0;
            for c in &corners {
                for (i, (s, t)) in c.iter().enumerate() {
                    let (next, to) = c[(i + 1) % c.len()];
                    // (an edge that ends on the axis runs straight out from it)
                    if let (Some(t), Some(to)) = (t, to) {
                        angle += ((to - t + PI).rem_euclid(TAU) - PI) * beyond(*s, next);
                    }
                }
            }
            angle.abs()
        })
        .collect();
    covered.sort_by(f64::total_cmp);
    let share = covered[CIRCLES / 2] / TAU;
    if share > 1.0 - 1e-6 {
        1.0
    } else {
        share
    }
}
