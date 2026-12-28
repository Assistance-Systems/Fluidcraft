// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat, evaporation and icing in the liquid film ([`fluidcraft_case::film_heat`]): the film's
//! temperature is solved on its surface mesh, it evaporates into the gas and freezes into ice.
//!
//! ## The equations
//!
//! Each film cell holds liquid of mass m = ρ h A at one temperature T (well mixed across its
//! thickness h), carried with the liquid from cell to cell (upwind, as the film's mass is). Its
//! heat changes by what comes in through the wall and the surface:
//!
//! ```text
//! d(m c_w T)/dt = A (q_w + q_g − L ṁ″) − ṁ″ A c_w T + (heat carried in and out with the liquid)
//! q_w = (T_w − T) / (B/k_i + h/(2k))         wall held at T_w (through its ice B and half the film)
//!     = q                                    wall with a heat flux q,   0 adiabatic
//! q_g = h_g (T_g + T_r − T_s)                the gas next to the wall at T_g, kinetic heating T_r
//! G_s (T − T_s) = h_g (T_s − T_g − T_r) + L ṁ″,   G_s = 2k/h     (the surface, without heat of its own)
//! ṁ″ = h_m (ρ_v,s(T_s) − ρ_v,∞),   h_m = h_g / (ρ c_p Le^(2/3))  (Chilton and Colburn 1934)
//! ```
//!
//! h_g is the gas's heat transfer coefficient at the wall: ρ c_p D_w / d_n with D_w the
//! diffusivity of the energy equation's wall treatment (the molecular one where the sublayer is
//! resolved, Kader's thermal wall law otherwise) and d_n the distance of the wall cell's centre
//! from the wall. Held at T_w without ice, the steady film passes q = (T_w − T_g)/(h/k + 1/h_g):
//! conduction through the film in series with the gas. The step is implicit (backward Euler)
//! with the vapour density linearised about the last surface temperature, so it holds for any
//! time step, and the heat each cell gains is exactly what the wall and the gas give and the
//! vapour takes: the film's heat budget closes to round-off. A film that evaporates away within
//! a step dries out; the heat left over then stays in the wall (its account in the budget).
//!
//! ## Icing
//!
//! With icing on, water does not stay below its freezing point T_m (that of its brine with salt
//! water): where the heat runs out the film freezes, on Messinger's (1953) balance per wall face
//! with the ice's conduction of Myers (2001) and the compatibility of the SWIM model (Bourgault,
//! Beaugendre and Habashi 2000, "Development of a shallow-water icing model in FENSAP-ICE",
//! J. Aircraft 37, 640–646): water present ⇒ T ≥ T_m, ice growing ⇒ T ≤ T_m. Over a step:
//!
//! * the film is above freezing and has no ice under it: the heat equation above;
//! * water on ice, or water cooling below T_m (glaze): the water sits at T_m, its surface too,
//!   and what heat is missing freezes it, L_f′ Δm = −[m c_w (T − T_m) + A Δt (q_w + q_g − L ṁ″)]
//!   with q_w = k_i (T_w − T_m)/B through the ice to a wall held at T_w (Myers 2001); heat to
//!   spare melts the ice under it instead, then warms the water;
//! * all of it freezes (rime): the ice's surface sits below T_m, from Messinger's balance with
//!   the water that froze, the ice's sensible heat and sublimation, solved for T_s;
//! * a dry cell with ice: the ice's surface balance without water: it sublimates, or melts at
//!   T_m.
//!
//! The ice does not store heat (Myers's quasi-steady ice), conducts k_i (T_w − T)/B to the wall
//! and grows by Δm/ρ: rime ice (880 kg/m³) where all of the water froze, glaze (917 kg/m³) where
//! part of it ran on. Salt water traps a share k of its brine in the ice and sets (1 − k) L_f
//! free per kg (Makkonen 1987); the rest of the salt stays in the water, whose freezing point
//! falls as it grows saltier. The ice does not change the gas's mesh.

use super::FilmRun;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::droplets::Liquid;
use fluidcraft_case::film::WET_THICKNESS;
use fluidcraft_case::film_heat::{self as fh, FilmHeatResults, FilmWallHeat, IceProperties};

/// Ice thinner than this conducts as if it were this thick, m: water on a wall below freezing
/// freezes at once without a division by zero (a tenth of a micrometre; FluidCraft's choice).
pub const THINNEST_ICE: f64 = 1e-7;

/// A film cell holding less liquid than this, kg, counts as dried out.
const DRY_MASS: f64 = 1e-30;

/// The wall under the film, for its heat.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum WallHeat {
    /// Held at a temperature, K.
    Temperature(f64),
    /// A heat flux into the film, W/m².
    Flux(f64),
    /// No heat through it.
    Adiabatic,
}

/// Icing settings of a run.
#[derive(Clone, Debug, PartialEq)]
pub struct Icing {
    pub ice: IceProperties,
    /// Salinity of the water reaching the walls (droplets and feeds), g/kg.
    pub salinity: f64,
    /// k = S_ice / S_brine.
    pub entrapment: f64,
    /// Steady runs: how long the icing lasts, s.
    pub duration: f64,
}

/// What the film's heat needs to know, fixed for a run.
#[derive(Clone, Debug)]
pub struct HeatSettings {
    /// The liquid: specific heat, vapour pressure, latent heat, molar mass.
    pub liquid: Liquid,
    /// kg/m³
    pub density: f64,
    /// Thermal conductivity of the liquid, W/(m K).
    pub conductivity: f64,
    pub evaporation: bool,
    pub icing: Option<Icing>,
    /// The wall under each of the film's walls ([`super::FilmMesh::walls`]).
    pub walls: Vec<WallHeat>,
}

impl HeatSettings {
    /// Water of `density` with conductivity 0.6 W/(m K), no evaporation, no icing, adiabatic
    /// walls.
    pub fn water(walls: usize) -> HeatSettings {
        HeatSettings {
            liquid: Liquid::water(),
            density: fluidcraft_case::film::WATER_DENSITY,
            conductivity: fh::WATER_CONDUCTIVITY,
            evaporation: false,
            icing: None,
            walls: vec![WallHeat::Adiabatic; walls],
        }
    }

    fn cw(&self) -> f64 {
        self.liquid.specific_heat
    }

    fn latent(&self, t: f64) -> f64 {
        fh::latent_heat(&self.liquid, t)
    }

    /// Vapour density over the liquid at `t` with brine of salinity `s`, kg/m³.
    fn liquid_vapour(&self, t: f64, s: f64) -> f64 {
        fh::vapour_density(fh::liquid_vapour_pressure(&self.liquid, t, s), t, self.liquid.molar_mass)
    }

    /// Vapour density over ice at `t`, kg/m³.
    fn ice_vapour(&self, t: f64) -> f64 {
        fh::vapour_density(fh::ice_vapour_pressure(t), t, self.liquid.molar_mass)
    }

    fn ice_conductivity(&self) -> f64 {
        self.icing.as_ref().map_or(fh::ICE_CONDUCTIVITY, |i| i.ice.conductivity)
    }
}

/// The gas next to one film cell.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gas {
    /// Temperature, K, with the kinetic heating.
    pub t: f64,
    /// Heat transfer coefficient, W/(m² K).
    pub h: f64,
    /// Mass-transfer coefficient, m/s.
    pub hm: f64,
    /// Vapour density, kg/m³.
    pub vapour: f64,
}

/// One cell's liquid and ice over a step.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Cell {
    /// Liquid, kg; its temperature, K; the salt in it, kg.
    pub m: f64,
    pub t: f64,
    pub salt: f64,
    /// Ice per area, kg/m²; its thickness, m; the salt in it, kg.
    pub ice: f64,
    pub b: f64,
    pub ice_salt: f64,
    /// Surface temperature (of the film, the ice or the dry wall), K.
    pub ts: f64,
}

impl Cell {
    /// Salinity of the liquid, g/kg.
    fn salinity(&self) -> f64 {
        if self.m > 0.0 && self.salt > 0.0 {
            1000.0 * self.salt / self.m
        } else {
            0.0
        }
    }
}

/// What a step gave and took, J and kg.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Flows {
    /// Heat from the wall, and from the gas.
    pub wall: f64,
    pub gas: f64,
    /// Liquid (or ice) evaporated, and the heat its vapour carried off.
    pub vapour: f64,
    pub vapour_heat: f64,
    /// Ice formed (less what melted or sublimated), and its heat.
    pub ice: f64,
    pub ice_heat: f64,
    /// Liquid that froze.
    pub froze: f64,
    /// All of it froze where it was (rime).
    pub rime: bool,
}

/// Root of the decreasing function `f` in [lo, hi] (secant steps kept inside the bracket).
fn root(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let (mut flo, mut fhi) = (f(lo), f(hi));
    if flo <= 0.0 {
        return lo;
    }
    if fhi >= 0.0 {
        return hi;
    }
    for _ in 0..200 {
        let w = hi - lo;
        let mut x = lo + flo * w / (flo - fhi);
        if !(x > lo + 0.01 * w && x < hi - 0.01 * w) {
            x = 0.5 * (lo + hi);
        }
        let fx = f(x);
        if fx > 0.0 {
            lo = x;
            flo = fx;
        } else {
            hi = x;
            fhi = fx;
        }
        if hi - lo < 1e-11 {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// Surface temperature of a dry wall without ice: what its own condition gives under the gas.
fn dry_surface(g: &Gas, wall: WallHeat) -> f64 {
    match wall {
        WallHeat::Temperature(tw) => tw,
        WallHeat::Flux(q) if g.h > 0.0 => g.t + q / g.h,
        _ => g.t,
    }
}

/// The surface of a liquid film at temperature `c.t`, linearised about `t0`: T_s = α T + β₀,
/// with the series conductance G_s (1 − α) of film and gas (W/(m² K)); also the vapour density
/// and its slope, and the latent heat.
struct Surface {
    alpha: f64,
    beta0: f64,
    ks: f64,
    qs0: f64,
    rv: f64,
    drv: f64,
    t0: f64,
    lat: f64,
    hm: f64,
}

fn surface(c: &Cell, g: &Gas, s: &HeatSettings, area: f64) -> Surface {
    let h = c.m / (s.density * area);
    let gs = 2.0 * s.conductivity / h.max(1e-300);
    let t0 = if c.ts.is_finite() && c.ts > 0.0 { c.ts } else { c.t };
    let hm = if s.evaporation { g.hm } else { 0.0 };
    let (rv, drv, lat) = if hm > 0.0 {
        let sb = c.salinity();
        let d = 0.01;
        (s.liquid_vapour(t0, sb), (s.liquid_vapour(t0 + d, sb) - s.liquid_vapour(t0 - d, sb)) / (2.0 * d), s.latent(t0))
    } else {
        (0.0, 0.0, 0.0)
    };
    let k = g.h + lat * hm * drv;
    let den = gs + k;
    let beta0 = (g.h * g.t - lat * hm * (rv - drv * t0 - g.vapour)) / den;
    Surface { alpha: gs / den, beta0, ks: gs * k / den, qs0: gs * beta0, rv, drv, t0, lat, hm }
}

/// The liquid film over a step (no ice forms).
fn liquid(c: &mut Cell, g: &Gas, wall: WallHeat, s: &HeatSettings, area: f64, dt: f64) -> Flows {
    let cw = s.cw();
    let e0 = c.m * cw * c.t;
    let h = c.m / (s.density * area);
    let (gw, qw0) = match wall {
        WallHeat::Temperature(tw) => {
            let g = 1.0 / (c.b / s.ice_conductivity() + 0.5 * h / s.conductivity);
            (g, g * tw)
        }
        WallHeat::Flux(q) => (0.0, q),
        WallHeat::Adiabatic => (0.0, 0.0),
    };
    let sf = surface(c, g, s, area);
    let cap = c.m * cw / (area * dt);
    let t = (cap * c.t + qw0 + sf.qs0) / (cap + gw + sf.ks);
    let ts = sf.alpha * t + sf.beta0;
    let mdot = sf.hm * (sf.rv + sf.drv * (ts - sf.t0) - g.vapour);
    let mut f = Flows { wall: (qw0 - gw * t) * area * dt, gas: g.h * (g.t - ts) * area * dt, ..Flows::default() };
    let mev = mdot * area * dt;
    c.ts = ts;
    if mev >= c.m || c.m - mev < DRY_MASS {
        // it dries out within the step: the heat left over stays in the wall
        f.vapour = c.m;
        f.vapour_heat = c.m * (cw * t + sf.lat);
        f.wall -= e0 + f.wall + f.gas - f.vapour_heat;
        c.ice_salt += c.salt;
        c.salt = 0.0;
        c.m = 0.0;
        c.t = ts;
        return f;
    }
    f.vapour = mev;
    f.vapour_heat = mev * (cw * t + sf.lat);
    c.m -= mev;
    // the temperature from the heat budget itself (= t but for rounding), so that it closes
    c.t = (e0 + f.wall + f.gas - f.vapour_heat) / (c.m * cw);
    f
}

/// Conduction from the wall into a front at temperature `t` through ice of conductance `gi`
/// (W/(m² K)), W/m².
fn conduction(wall: WallHeat, gi: f64, t: f64) -> f64 {
    match wall {
        WallHeat::Temperature(tw) => gi * (tw - t),
        WallHeat::Flux(q) => q,
        WallHeat::Adiabatic => 0.0,
    }
}

/// Water at its freezing point on ice, or water cooling below it (glaze): it freezes what heat
/// is missing, or melts the ice under it with heat to spare.
#[allow(clippy::too_many_arguments)]
fn glaze(c: &mut Cell, g: &Gas, wall: WallHeat, s: &HeatSettings, ice: &Icing, area: f64, dt: f64, grow: bool) -> Flows {
    let cw = s.cw();
    let e0 = c.m * cw * c.t;
    let sb = c.salinity();
    let tm = fh::freezing_point(ice.ice.freezing_point, sb);
    let lf = fh::accretion_heat(&ice.ice, sb.max(if c.ice_salt > 0.0 { 1.0 } else { 0.0 }), ice.entrapment);
    let gi = ice.ice.conductivity / c.b.max(THINNEST_ICE);
    let hm = if s.evaporation { g.hm } else { 0.0 };
    let lat = s.latent(tm);
    let mev = (hm * (s.liquid_vapour(tm, sb) - g.vapour) * area * dt).min(c.m);
    let mut f = Flows { wall: conduction(wall, gi, tm) * area * dt, gas: g.h * (g.t - tm) * area * dt, ..Flows::default() };
    let avail = c.m * cw * (c.t - tm) + f.wall + f.gas - mev * lat;
    c.ts = tm;
    if avail <= 0.0 {
        let frz = -avail / lf;
        if frz + mev > c.m {
            return rime(c, g, wall, s, ice, area, dt, grow);
        }
        f.froze = frz;
        f.ice = frz;
        f.ice_heat = frz * (cw * tm - lf);
        f.vapour = mev;
        f.vapour_heat = mev * (cw * tm + lat);
        let trapped = if sb > 0.0 { (frz * ice.entrapment * sb / 1000.0).min(c.salt) } else { 0.0 };
        c.salt -= trapped;
        c.ice_salt += trapped;
        c.m -= frz + mev;
        c.ice += frz / area;
        if grow {
            c.b += frz / (area * ice.ice.glaze_density);
        }
    } else {
        // heat to spare: melt the ice under the water, then warm the water
        let have = c.ice * area;
        let melt = (avail / lf).min(have);
        if have > 0.0 && melt > 0.0 {
            let share = melt / have;
            let back = c.ice_salt * share;
            c.ice_salt -= back;
            c.salt += back;
            c.ice -= melt / area;
            if grow {
                c.b *= 1.0 - share;
            }
            if c.ice <= 0.0 {
                c.ice = 0.0;
                c.b = 0.0;
            }
        }
        f.ice = -melt;
        f.ice_heat = -melt * (cw * tm - lf);
        f.vapour = mev;
        f.vapour_heat = mev * (cw * tm + lat);
        c.m += melt - mev;
    }
    if c.m < DRY_MASS {
        f.wall -= e0 + f.wall + f.gas - f.vapour_heat - f.ice_heat;
        c.ice_salt += c.salt;
        c.salt = 0.0;
        c.m = 0.0;
        c.t = tm;
        return f;
    }
    c.t = (e0 + f.wall + f.gas - f.vapour_heat - f.ice_heat) / (c.m * cw);
    f
}

/// All of the cell's water freezes (rime): the ice's surface below the freezing point, from
/// Messinger's balance with the ice's sensible heat and sublimation.
#[allow(clippy::too_many_arguments)]
fn rime(c: &mut Cell, g: &Gas, wall: WallHeat, s: &HeatSettings, ice: &Icing, area: f64, dt: f64, grow: bool) -> Flows {
    let (cw, ci) = (s.cw(), ice.ice.specific_heat);
    let e0 = c.m * cw * c.t;
    let sb = c.salinity();
    let tm = fh::freezing_point(ice.ice.freezing_point, sb);
    let lf = fh::accretion_heat(&ice.ice, sb, ice.entrapment);
    let ls = s.latent(273.16) + ice.ice.latent_heat;
    let gi = ice.ice.conductivity / c.b.max(THINNEST_ICE);
    let hm = if s.evaporation { g.hm } else { 0.0 };
    let m = c.m;
    let adt = area * dt;
    let sub = |t: f64| hm * (s.ice_vapour(t) - g.vapour);
    let balance = |t: f64| m * (cw * (c.t - tm) + lf + ci * (tm - t)) + adt * (g.h * (g.t - t) + conduction(wall, gi, t) - ls * sub(t));
    let ts = root(balance, tm - 250.0, tm);
    let msub = (sub(ts) * adt).min(m + c.ice * area);
    let hi = cw * tm - lf - ci * (tm - ts);
    let net = m - msub;
    let mut f = Flows {
        wall: conduction(wall, gi, ts) * adt,
        gas: g.h * (g.t - ts) * adt,
        vapour: msub,
        vapour_heat: msub * (hi + ls),
        ice: net,
        ice_heat: net * hi,
        froze: m,
        rime: true,
    };
    // the wall takes what the root left of the balance
    f.wall -= e0 + f.wall + f.gas - f.vapour_heat - f.ice_heat;
    let mean = if c.b > 0.0 && c.ice > 0.0 { c.ice / c.b } else { ice.ice.rime_density };
    c.ice += net / area;
    if grow {
        c.b += net / (area * if net >= 0.0 { ice.ice.rime_density } else { mean });
    }
    if c.ice <= 0.0 {
        c.ice = 0.0;
        c.b = 0.0;
    }
    c.ice_salt += c.salt;
    c.salt = 0.0;
    c.m = 0.0;
    c.t = ts;
    c.ts = ts;
    f
}

/// A dry cell with ice: the ice's surface balance without water (Myers's quasi-steady ice): it
/// sublimates (or gathers frost), or melts at the freezing point.
#[allow(clippy::too_many_arguments)]
fn dry_ice(c: &mut Cell, g: &Gas, wall: WallHeat, s: &HeatSettings, ice: &Icing, area: f64, dt: f64, grow: bool) -> Flows {
    let (cw, ci) = (s.cw(), ice.ice.specific_heat);
    // the brine trapped in the ice melts at its own freezing point
    let brine = if c.ice_salt > 0.0 && c.ice > 0.0 { 1000.0 * c.ice_salt / (c.ice * area) / ice.entrapment } else { 0.0 };
    let tm = fh::freezing_point(ice.ice.freezing_point, brine);
    let lf = fh::accretion_heat(&ice.ice, brine, ice.entrapment);
    let ls = s.latent(273.16) + ice.ice.latent_heat;
    let gi = ice.ice.conductivity / c.b.max(THINNEST_ICE);
    let hm = if s.evaporation { g.hm } else { 0.0 };
    let adt = area * dt;
    let sub = |t: f64| hm * (s.ice_vapour(t) - g.vapour);
    let balance = |t: f64| g.h * (g.t - t) + conduction(wall, gi, t) - ls * sub(t);
    let have = c.ice * area;
    let mean = if c.b > 0.0 { c.ice / c.b } else { ice.ice.glaze_density };
    if balance(tm) > 0.0 {
        // it melts at the freezing point
        let mut f = Flows { wall: conduction(wall, gi, tm) * adt, gas: g.h * (g.t - tm) * adt, ..Flows::default() };
        let melt = ((f.wall + f.gas) / lf).clamp(0.0, have);
        let share = if have > 0.0 { melt / have } else { 0.0 };
        f.ice = -melt;
        f.ice_heat = -melt * (cw * tm - lf);
        let back = c.ice_salt * share;
        c.ice_salt -= back;
        c.salt += back;
        c.ice -= melt / area;
        if grow {
            c.b *= 1.0 - share;
        }
        if c.ice <= 0.0 {
            c.ice = 0.0;
            c.b = 0.0;
        }
        c.ts = tm;
        if melt * cw <= 0.0 || melt < DRY_MASS {
            f.wall -= f.wall + f.gas - f.ice_heat;
            c.t = tm;
            return f;
        }
        c.m = melt;
        c.t = (f.wall + f.gas - f.ice_heat) / (melt * cw);
        return f;
    }
    let ts = root(balance, tm - 250.0, tm);
    let msub = (sub(ts) * adt).min(have);
    let hi = cw * tm - lf - ci * (tm - ts);
    let mut f = Flows {
        wall: conduction(wall, gi, ts) * adt,
        gas: g.h * (g.t - ts) * adt,
        vapour: msub,
        vapour_heat: msub * (hi + ls),
        ice: -msub,
        ice_heat: -msub * hi,
        ..Flows::default()
    };
    f.wall -= f.wall + f.gas - f.vapour_heat - f.ice_heat;
    c.ice -= msub / area;
    if grow {
        c.b -= msub / (area * if msub > 0.0 { mean } else { ice.ice.rime_density });
    }
    if c.ice <= 0.0 {
        c.ice = 0.0;
        c.b = 0.0;
    }
    c.ts = ts;
    c.t = ts;
    f
}

/// One cell over a step of `dt` seconds: its liquid's heat, evaporation and freezing. `grow`:
/// the ice grows thicker (transient runs; a steady run keeps its starting ice for the
/// conduction).
pub fn step(c: &mut Cell, g: &Gas, wall: WallHeat, s: &HeatSettings, area: f64, dt: f64, grow: bool) -> Flows {
    if c.m <= 0.0 {
        c.m = 0.0;
        return match &s.icing {
            Some(ice) if c.ice > 0.0 => dry_ice(c, g, wall, s, ice, area, dt, grow),
            _ => {
                c.ts = dry_surface(g, wall);
                Flows::default()
            }
        };
    }
    let Some(ice) = &s.icing else {
        return liquid(c, g, wall, s, area, dt);
    };
    if c.ice <= 0.0 {
        let before = *c;
        let f = liquid(c, g, wall, s, area, dt);
        if c.m <= 0.0 || c.t >= fh::freezing_point(ice.ice.freezing_point, c.salinity()) {
            return f;
        }
        *c = before;
    }
    glaze(c, g, wall, s, ice, area, dt, grow)
}

/// The surface temperature of a cell now, without stepping it (what the gas's temperature on the
/// wall face takes in a two-way coupled run), K.
pub fn surface_now(c: &Cell, g: &Gas, wall: WallHeat, s: &HeatSettings, area: f64) -> f64 {
    if c.m > 0.0 {
        if let Some(ice) = &s.icing {
            let tm = fh::freezing_point(ice.ice.freezing_point, c.salinity());
            if c.ice > 0.0 || c.t <= tm {
                return tm;
            }
        }
        let sf = surface(c, g, s, area);
        return sf.alpha * c.t + sf.beta0;
    }
    if let (Some(ice), true) = (&s.icing, c.ice > 0.0) {
        let mut probe = *c;
        // a step of no length solves the ice's surface balance and changes nothing else
        dry_ice(&mut probe, g, wall, s, ice, area, 0.0, false);
        return probe.ts;
    }
    dry_surface(g, wall)
}

// ------------------------------------------------------------------ the run's state

/// The film's heat budget since the start, J (relative to liquid at 0 K), and its vapour and
/// ice, kg.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct HeatBudget {
    /// Heat of the liquid at the start.
    pub initial: f64,
    /// Brought by the droplets (with their kinetic energy) and the liquid fed in.
    pub brought: f64,
    /// Left with the liquid at the open rims, taken away by splashing droplets, or rounded away
    /// in emptied cells.
    pub left: f64,
    /// From the walls, and from the gas.
    pub wall: f64,
    pub gas: f64,
    /// Carried off by the vapour, and into the ice.
    pub vapour: f64,
    pub ice: f64,
    /// Liquid evaporated, and ice formed (less what melted and sublimated), kg.
    pub evaporated: f64,
    pub frozen: f64,
}

/// How the film's heat is coupled to the gas, set by [`super::case::couple`].
#[derive(Clone, Debug, PartialEq)]
pub struct Coupling {
    /// The gas's temperature, and its water vapour mass fraction, among the flow's scalars.
    pub temperature: usize,
    pub vapour: Option<usize>,
    /// The gas's ρ c_p (J/(m³ K)), molecular thermal diffusivity (m²/s), reference density
    /// (kg/m³) and absolute pressure (Pa).
    pub rho_cp: f64,
    pub alpha: f64,
    pub rho: f64,
    pub pressure: f64,
    /// Relative humidity of the gas where it carries no vapour of its own.
    pub humidity: f64,
    /// The gas takes the film's surface temperature on its wall faces and its vapour as a source
    /// (transient runs).
    pub two_way: bool,
    /// Which film cells give the gas their surface temperature (not those on walls shared with
    /// a conducting solid).
    pub coupled: Vec<bool>,
}

/// The heat, evaporation and icing state of a film.
#[derive(Clone, Debug)]
pub struct Thermal {
    pub settings: HeatSettings,
    /// The gas next to each cell: temperature (K), heat and mass transfer coefficients, vapour
    /// density.
    pub gas_t: Vec<f64>,
    pub htc: Vec<f64>,
    pub mass_transfer: Vec<f64>,
    pub vapour: Vec<f64>,
    /// Kinetic heating of the gas at the wall, K.
    pub recovery: f64,
    /// Surface temperature of each cell, K.
    pub surface: Vec<f64>,
    /// Ice per area (kg/m²) and its thickness (m) on each cell, and the ice they started with.
    pub ice: Vec<f64>,
    pub thickness: Vec<f64>,
    start_ice: Vec<f64>,
    start_thickness: Vec<f64>,
    /// Salt in each cell's liquid and in its ice, kg (empty for fresh water).
    pub salt: Vec<f64>,
    pub ice_salt: Vec<f64>,
    /// Over the current time step of the flow: liquid evaporated, frozen, ice gained, liquid
    /// arrived (droplets, feeds, and from the neighbours), kg per cell.
    vapour_now: Vec<f64>,
    froze_now: Vec<f64>,
    ice_now: Vec<f64>,
    pub(super) arrived_now: Vec<f64>,
    /// The last time step's evaporation (kg/(m² s)), freezing fraction and ice growth
    /// (kg/(m² s)) of each cell; where all of the water froze (rime).
    pub evaporation_rate: Vec<f64>,
    pub freezing_fraction: Vec<f64>,
    pub ice_rate: Vec<f64>,
    pub rime: Vec<bool>,
    /// Liquid evaporated from each cell since the start, kg (steady: kg/s).
    pub evaporated: Vec<f64>,
    /// The vapour the gas takes over its next time step, kg per cell.
    pub vapour_out: Vec<f64>,
    pub budget: HeatBudget,
    /// Steady runs: the settled budget, W and kg/s.
    pub rates: Option<HeatBudget>,
    pub coupling: Option<Coupling>,
}

impl Thermal {
    /// The heat state of a film of `n` cells at temperature `t` K with `settings`; no gas yet.
    pub fn new(settings: HeatSettings, n: usize, t: f64) -> Thermal {
        let salty = settings.icing.as_ref().is_some_and(|i| i.salinity > 0.0);
        Thermal {
            settings,
            gas_t: vec![t; n],
            htc: vec![0.0; n],
            mass_transfer: vec![0.0; n],
            vapour: vec![0.0; n],
            recovery: 0.0,
            surface: vec![t; n],
            ice: vec![0.0; n],
            thickness: vec![0.0; n],
            start_ice: vec![0.0; n],
            start_thickness: vec![0.0; n],
            salt: if salty { vec![0.0; n] } else { vec![] },
            ice_salt: if salty { vec![0.0; n] } else { vec![] },
            vapour_now: vec![0.0; n],
            froze_now: vec![0.0; n],
            ice_now: vec![0.0; n],
            arrived_now: vec![0.0; n],
            evaporation_rate: vec![0.0; n],
            freezing_fraction: vec![0.0; n],
            ice_rate: vec![0.0; n],
            rime: vec![false; n],
            evaporated: vec![0.0; n],
            vapour_out: vec![0.0; n],
            budget: HeatBudget::default(),
            rates: None,
            coupling: None,
        }
    }

    /// Salinity of the water that reaches the walls, g/kg.
    pub fn salinity(&self) -> f64 {
        self.settings.icing.as_ref().map_or(0.0, |i| i.salinity)
    }

    fn cell(&self, run: &FilmRun, c: usize) -> Cell {
        let v = run.volume[c];
        Cell {
            m: v * run.liquid.density,
            t: if v > 0.0 { run.heat[c] / v } else { self.surface[c] },
            salt: self.salt.get(c).copied().unwrap_or(0.0),
            ice: self.ice[c],
            b: self.thickness[c],
            ice_salt: self.ice_salt.get(c).copied().unwrap_or(0.0),
            ts: self.surface[c],
        }
    }

    fn gas(&self, c: usize) -> Gas {
        Gas { t: self.gas_t[c] + self.recovery, h: self.htc[c], hm: self.mass_transfer[c], vapour: self.vapour[c] }
    }
}

impl FilmRun {
    /// Switch the film's heat on with `settings` (its starting liquid at its temperature, with
    /// the salt of the water reaching the walls).
    pub fn attach_heat(&mut self, settings: HeatSettings) {
        let th = Thermal::new(settings, self.n_cells(), self.liquid.temperature);
        self.thermal = Some(th);
        self.heat_restart();
    }

    /// Start every cell of wall `wall` with ice `thickness` m thick (glaze density).
    pub fn set_initial_ice(&mut self, wall: usize, thickness: f64) {
        let Some(th) = self.thermal.as_mut() else { return };
        let rho = th.settings.icing.as_ref().map_or(fh::GLAZE_DENSITY, |i| i.ice.glaze_density);
        for c in 0..self.mesh.n_cells() {
            if self.mesh.wall[c] as usize == wall {
                th.thickness[c] = thickness.max(0.0);
                th.ice[c] = thickness.max(0.0) * rho;
                th.start_thickness[c] = th.thickness[c];
                th.start_ice[c] = th.ice[c];
            }
        }
    }

    /// The film's heat now, J (liquid at 0 K is zero).
    pub fn stored_heat(&self) -> f64 {
        let cw = self.thermal.as_ref().map_or(0.0, |t| t.settings.cw());
        self.heat.iter().sum::<f64>() * self.liquid.density * cw
    }

    /// The starting liquid's salt and heat, after the film was filled.
    pub(super) fn heat_restart(&mut self) {
        let stored = self.stored_heat();
        let rho = self.liquid.density;
        let Some(th) = self.thermal.as_mut() else { return };
        let s = th.salinity();
        if !th.salt.is_empty() {
            for (x, v) in th.salt.iter_mut().zip(&self.volume) {
                *x = v * rho * s / 1000.0;
            }
        }
        th.budget.initial = stored;
    }

    /// Heat, evaporation and freezing of every cell over a step of `dt` seconds (after the
    /// liquid moved). `grow`: the ice grows (transient runs).
    pub(super) fn thermal_step(&mut self, dt: f64, grow: bool) {
        let rho = self.liquid.density;
        let n = self.mesh.n_cells();
        let Some(th) = self.thermal.as_mut() else { return };
        for c in 0..n {
            let area = self.mesh.area[c];
            let v = self.volume[c];
            let mut cell = Cell {
                m: v * rho,
                t: if v > 0.0 { self.heat[c] / v } else { th.surface[c] },
                salt: th.salt.get(c).copied().unwrap_or(0.0),
                ice: th.ice[c],
                b: th.thickness[c],
                ice_salt: th.ice_salt.get(c).copied().unwrap_or(0.0),
                ts: th.surface[c],
            };
            if cell.m <= 0.0 && cell.ice <= 0.0 && th.htc[c] <= 0.0 {
                continue;
            }
            let gas = th.gas(c);
            let wall = th.settings.walls.get(self.mesh.wall[c] as usize).copied().unwrap_or(WallHeat::Adiabatic);
            let f = step(&mut cell, &gas, wall, &th.settings, area, dt, grow);
            self.volume[c] = cell.m / rho;
            self.heat[c] = self.volume[c] * cell.t;
            th.surface[c] = cell.ts;
            th.ice[c] = cell.ice;
            th.thickness[c] = cell.b;
            if !th.salt.is_empty() {
                th.salt[c] = cell.salt;
                th.ice_salt[c] = cell.ice_salt;
            }
            let b = &mut th.budget;
            b.wall += f.wall;
            b.gas += f.gas;
            b.vapour += f.vapour_heat;
            b.ice += f.ice_heat;
            b.evaporated += f.vapour;
            b.frozen += f.ice;
            th.vapour_now[c] += f.vapour;
            th.froze_now[c] += f.froze;
            th.ice_now[c] += f.ice;
            th.evaporated[c] += f.vapour;
            if f.froze > 0.0 || f.ice != 0.0 {
                th.rime[c] = f.rime;
            }
        }
    }

    /// End a time step of the flow of `dt` seconds: the rates of its evaporation and icing, and
    /// the vapour the gas takes over its next step.
    pub(super) fn thermal_end_step(&mut self, dt: f64) {
        let Some(th) = self.thermal.as_mut() else { return };
        for c in 0..self.mesh.n_cells() {
            let ad = self.mesh.area[c] * dt;
            th.evaporation_rate[c] = th.vapour_now[c] / ad;
            th.ice_rate[c] = th.ice_now[c] / ad;
            th.freezing_fraction[c] = if th.arrived_now[c] > 0.0 {
                (th.froze_now[c] / th.arrived_now[c]).clamp(0.0, 1.0)
            } else if th.froze_now[c] > 0.0 {
                1.0
            } else {
                0.0
            };
        }
        th.vapour_out.clone_from(&th.vapour_now);
        for v in [&mut th.vapour_now, &mut th.froze_now, &mut th.ice_now, &mut th.arrived_now] {
            v.iter_mut().for_each(|x| *x = 0.0);
        }
    }

    /// Steady runs, after a settling step of `dt` seconds that started with the temperatures
    /// `before` (K per cell) and the budget `budget`: whether the film's heat has settled, its
    /// cells' heat m c_w |ΔT| changing by less than [`super::SETTLE_TOLERANCE`] of the heat
    /// flowing through the film.
    pub(super) fn heat_settling(&self, dt: f64, before: &[f64], budget: &HeatBudget) -> bool {
        let Some(th) = self.thermal.as_ref() else { return true };
        let k = self.liquid.density * th.settings.cw();
        let t = self.temperature();
        let change: f64 = (0..self.n_cells()).map(|c| self.volume[c] * k * (t[c] - before[c]).abs()).sum::<f64>() / dt;
        let b = &th.budget;
        let flowing = ((b.wall - budget.wall).abs() + (b.gas - budget.gas).abs() + (b.vapour - budget.vapour).abs() + (b.ice - budget.ice).abs()) / dt;
        change <= super::SETTLE_TOLERANCE * flowing.max(1e-300)
    }

    /// The surface temperature of every cell now, K (with the gas as it is now).
    pub fn surface_temperatures(&self) -> Vec<f64> {
        let Some(th) = self.thermal.as_ref() else { return vec![] };
        (0..self.n_cells())
            .map(|c| {
                let wall = th.settings.walls.get(self.mesh.wall[c] as usize).copied().unwrap_or(WallHeat::Adiabatic);
                surface_now(&th.cell(self, c), &th.gas(c), wall, &th.settings, self.mesh.area[c])
            })
            .collect()
    }

    /// The heat, vapour and ice of the film's walls.
    pub(super) fn heat_results(&self) -> Option<FilmHeatResults> {
        let th = self.thermal.as_ref()?;
        let h = self.thickness();
        let t = self.temperature();
        let steady = self.settled.is_some();
        let walls = self
            .mesh
            .walls
            .iter()
            .enumerate()
            .map(|(w, name)| {
                let cells: Vec<usize> = (0..self.n_cells()).filter(|&c| self.mesh.wall[c] as usize == w).collect();
                let wet: Vec<usize> = cells.iter().copied().filter(|&c| h[c] >= WET_THICKNESS).collect();
                let wet_mass: f64 = wet.iter().map(|&c| self.volume[c]).sum();
                FilmWallHeat {
                    boundary: name.clone(),
                    area: cells.iter().map(|&c| self.mesh.area[c]).sum(),
                    temperature: if wet_mass > 0.0 { wet.iter().map(|&c| self.volume[c] * t[c]).sum::<f64>() / wet_mass } else { 0.0 },
                    evaporated: if steady { cells.iter().map(|&c| th.evaporation_rate[c] * self.mesh.area[c]).sum() } else { cells.iter().map(|&c| th.evaporated[c]).sum() },
                    ice_mass: cells.iter().map(|&c| th.ice[c] * self.mesh.area[c]).sum(),
                    max_ice: cells.iter().map(|&c| th.thickness[c]).fold(0.0, f64::max),
                    iced_area: cells.iter().filter(|&&c| th.ice[c] > 0.0).map(|&c| self.mesh.area[c]).sum(),
                    rime_area: cells.iter().filter(|&&c| th.ice[c] > 0.0 && th.rime[c]).map(|&c| self.mesh.area[c]).sum(),
                }
            })
            .collect::<Vec<_>>();
        let ice_mass = walls.iter().map(|w| w.ice_mass).sum();
        let b = th.rates.as_ref().unwrap_or(&th.budget);
        Some(FilmHeatResults {
            steady,
            walls,
            from_walls: b.wall,
            from_gas: b.gas,
            brought: b.brought,
            vapour: b.vapour,
            ice: b.ice,
            left: b.left,
            stored: if steady { 0.0 } else { self.stored_heat() },
            initial: if steady { 0.0 } else { b.initial },
            evaporated: b.evaporated,
            frozen: b.frozen,
            ice_mass,
            duration: if steady { th.settings.icing.as_ref().map_or(0.0, |i| i.duration) } else { 0.0 },
            two_way: th.coupling.as_ref().is_some_and(|c| c.two_way),
        })
    }

    /// Steady runs: the settled rates of the last step of `dt` seconds (W, kg/s), and the ice
    /// after the icing's duration.
    pub(super) fn heat_settled(&mut self, dt: f64, before: &HeatBudget) {
        let Some(th) = self.thermal.as_mut() else { return };
        let b = &th.budget;
        let r = |now: f64, then: f64| (now - then) / dt;
        th.rates = Some(HeatBudget {
            initial: 0.0,
            brought: r(b.brought, before.brought),
            left: r(b.left, before.left),
            wall: r(b.wall, before.wall),
            gas: r(b.gas, before.gas),
            vapour: r(b.vapour, before.vapour),
            ice: r(b.ice, before.ice),
            evaporated: r(b.evaporated, before.evaporated),
            frozen: r(b.frozen, before.frozen),
        });
        let duration = th.settings.icing.as_ref().map_or(0.0, |i| i.duration);
        let (glaze, rime) = th.settings.icing.as_ref().map_or((fh::GLAZE_DENSITY, fh::RIME_DENSITY), |i| (i.ice.glaze_density, i.ice.rime_density));
        for c in 0..self.mesh.n_cells() {
            let ad = self.mesh.area[c] * dt;
            th.evaporation_rate[c] = th.vapour_now[c] / ad;
            th.ice_rate[c] = th.ice_now[c] / ad;
            th.freezing_fraction[c] = if th.arrived_now[c] > 0.0 {
                (th.froze_now[c] / th.arrived_now[c]).clamp(0.0, 1.0)
            } else if th.froze_now[c] > 0.0 {
                1.0
            } else {
                0.0
            };
            th.evaporated[c] = th.vapour_now[c] / dt;
            // the ice after the icing lasted its duration at the settled rate
            let grown = (th.ice_rate[c] * duration).max(-th.start_ice[c]);
            th.ice[c] = th.start_ice[c] + grown;
            let rho = if grown >= 0.0 {
                if th.rime[c] {
                    rime
                } else {
                    glaze
                }
            } else if th.start_thickness[c] > 0.0 {
                th.start_ice[c] / th.start_thickness[c]
            } else {
                glaze
            };
            th.thickness[c] = (th.start_thickness[c] + grown / rho).max(0.0);
        }
    }

    /// Steady runs: forget the last settling step's flows (each step's are kept for its rates).
    pub(super) fn heat_step_start(&mut self) -> Option<HeatBudget> {
        let th = self.thermal.as_mut()?;
        for v in [&mut th.vapour_now, &mut th.froze_now, &mut th.ice_now, &mut th.arrived_now] {
            v.iter_mut().for_each(|x| *x = 0.0);
        }
        Some(th.budget.clone())
    }

    /// The heat fields of the film's cells: surface temperature (K), evaporation rate
    /// (kg/(m² s)), ice thickness (m), ice mass per area (kg/m²), freezing fraction.
    pub(super) fn heat_fields(&self) -> Vec<(&'static str, &'static str, Vec<f64>)> {
        let Some(th) = self.thermal.as_ref() else { return vec![] };
        let mut v = vec![("Film surface temperature", "K", th.surface.clone())];
        if th.settings.evaporation {
            v.push(("Film evaporation rate", "kg/(m²·s)", th.evaporation_rate.clone()));
        }
        if th.settings.icing.is_some() {
            v.push(("Ice thickness", "m", th.thickness.clone()));
            v.push(("Ice mass per area", "kg/m²", th.ice.clone()));
            v.push(("Freezing fraction", "1", th.freezing_fraction.clone()));
        }
        v
    }

    /// Write the film's heat state into a checkpoint.
    pub(super) fn save_heat(&self, w: &mut Writer) {
        let Some(th) = self.thermal.as_ref() else { return };
        w.f64s("film.surface", &th.surface);
        w.f64s("film.ice", &th.ice);
        w.f64s("film.ice_thickness", &th.thickness);
        w.f64s("film.evaporated", &th.evaporated);
        if !th.salt.is_empty() {
            w.f64s("film.salt", &th.salt);
            w.f64s("film.ice_salt", &th.ice_salt);
        }
        // what the gas takes up over its next time step, the water that has landed since the last, and what that did
        w.f64s("film.vapour_out", &th.vapour_out);
        w.f64s("film.arrived", &th.arrived_now);
        w.f64s("film.evaporation_rate", &th.evaporation_rate);
        w.f64s("film.freezing_fraction", &th.freezing_fraction);
        w.f64s("film.ice_rate", &th.ice_rate);
        w.bytes("film.rime", &th.rime.iter().map(|&r| u8::from(r)).collect::<Vec<u8>>());
        let b = &th.budget;
        w.f64s("film.heat_budget", &[b.initial, b.brought, b.left, b.wall, b.gas, b.vapour, b.ice, b.evaporated, b.frozen]);
    }

    /// Read what [`FilmRun::save_heat`] wrote (a checkpoint without it keeps the start).
    pub(super) fn load_heat(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        let Some(th) = self.thermal.as_mut() else { return Ok(()) };
        if !r.has("film.surface") {
            return Ok(());
        }
        r.f64s_into("film.surface", &mut th.surface)?;
        r.f64s_into("film.ice", &mut th.ice)?;
        r.f64s_into("film.ice_thickness", &mut th.thickness)?;
        r.f64s_into("film.evaporated", &mut th.evaporated)?;
        if !th.salt.is_empty() && r.has("film.salt") {
            r.f64s_into("film.salt", &mut th.salt)?;
            r.f64s_into("film.ice_salt", &mut th.ice_salt)?;
        }
        if r.has("film.vapour_out") {
            r.f64s_into("film.vapour_out", &mut th.vapour_out)?;
            r.f64s_into("film.arrived", &mut th.arrived_now)?;
            r.f64s_into("film.evaporation_rate", &mut th.evaporation_rate)?;
            r.f64s_into("film.freezing_fraction", &mut th.freezing_fraction)?;
            r.f64s_into("film.ice_rate", &mut th.ice_rate)?;
            let rime = r.bytes("film.rime")?;
            th.rime.iter_mut().zip(rime).for_each(|(x, y)| *x = y != 0);
        }
        if let [initial, brought, left, wall, gas, vapour, ice, evaporated, frozen] = r.f64s("film.heat_budget")?[..] {
            th.budget = HeatBudget { initial, brought, left, wall, gas, vapour, ice, evaporated, frozen };
        }
        Ok(())
    }
}
