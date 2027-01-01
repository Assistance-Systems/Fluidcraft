// SPDX-License-Identifier: AGPL-3.0-or-later
//! How warm the parts that make heat get, and how fast the fluid round them rises by that, estimated before a run: what the
//! mesh, the turbulence model and the advice go by where nothing blows.

use fluidcraft::case::Case;
use fluidcraft::reference::PartGeometry;
use fluidcraft_case::setup::{Continuum, Phases, STANDARD_GRAVITY};
use fluidcraft_case::solid::{HeatSource, Solid};
use fluidcraft_case::thermal::{rayleigh, warmth_in_still_fluid};

/// A part whose surface closes: its volume, m³, its surface, m², and the corners of the box round it.
pub(crate) struct Body {
    pub volume: f64,
    pub surface: f64,
    pub lo: [f64; 3],
    pub hi: [f64; 3],
}

/// `part` as a body. A heat sink's fins have an eighth of the volume over the surface that its box has, so its box will not do.
/// None where its surface closes nothing.
pub(crate) fn body(g: &PartGeometry, part: &str) -> Option<Body> {
    use fluidcraft_mesh::geom::{cross, dot, norm, sub};
    let own: Vec<bool> = g.groups.iter().map(|n| n.strip_prefix(part).is_some_and(|r| r.starts_with('/'))).collect();
    let middle = [0, 1, 2].map(|a| 0.5 * (g.lo[a] + g.hi[a]));
    let (mut volume, mut surface, mut sum) = (0.0, 0.0, [0.0; 3]);
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for (t, _) in g.tris.iter().zip(&g.tri_group).filter(|(_, k)| own.get(**k as usize) == Some(&true)) {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0])).map(|x| 0.5 * x);
        volume += dot(sub(t[0], middle), n) / 3.0;
        surface += norm(n);
        (0..3).for_each(|a| sum[a] += n[a]);
        for p in t {
            (lo, hi) = ([0, 1, 2].map(|a| lo[a].min(p[a])), [0, 1, 2].map(|a| hi[a].max(p[a])));
        }
    }
    // what closes a space faces as much one way as the other
    (surface > 0.0 && norm(sum) < 1e-6 * surface).then(|| Body { volume: volume.abs(), surface, lo, hi })
}

/// The solid parts of a case together: the heat they make, W, the surface they give it off from, m², and the box round them.
pub(crate) struct Together {
    pub made: f64,
    pub surface: f64,
    pub lo: [f64; 3],
    pub hi: [f64; 3],
}

impl Together {
    /// None where none makes heat.
    pub(crate) fn of(parts: &[(&Solid, &Body)]) -> Option<Together> {
        let heat = |(s, b): &(&Solid, &Body)| match s.heat_source {
            Some(HeatSource::Total { value }) => value,
            Some(HeatSource::PerVolume { value }) => value * b.volume,
            None => 0.0,
        };
        let (made, surface) = (parts.iter().map(heat).sum::<f64>(), parts.iter().map(|(_, b)| b.surface).sum::<f64>());
        let round = |(lo, hi): ([f64; 3], [f64; 3]), (_, b): &(&Solid, &Body)| ([0, 1, 2].map(|a| lo[a].min(b.lo[a])), [0, 1, 2].map(|a| hi[a].max(b.hi[a])));
        let (lo, hi) = parts.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), round);
        (made > 0.0 && surface > 0.0).then_some(Together { made, surface, lo, hi })
    }

    /// The heat through each square metre, W/m².
    pub(crate) fn flux(&self) -> f64 {
        self.made / self.surface
    }
}

/// The fluid that rises round the parts of a case by their own warmth, where nothing blows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Rising {
    /// How much warmer than the fluid the parts get, K.
    pub warmer: f64,
    /// The heat each square metre gives off per kelvin of that, W/(m²·K).
    pub h: f64,
    /// The height of the parts, m, and the Rayleigh number on it.
    pub height: f64,
    pub rayleigh: f64,
    /// About how fast the fluid gets, √(g β ΔT L), m/s.
    pub speed: f64,
}

impl Rising {
    /// How much warmer than the fluid the parts get, K, where what blows on them takes `h` of each square metre per kelvin.
    pub(crate) fn warmer_in(&self, h: Option<f64>) -> f64 {
        self.warmer * self.h / self.h.max(h.unwrap_or(0.0))
    }
}

/// The axis, 0 to 2, that `gravity` goes along, or most of it.
pub(crate) fn along(gravity: [f64; 3]) -> usize {
    (0..3).max_by(|a, b| gravity[*a].abs().total_cmp(&gravity[*b].abs())).unwrap_or(2)
}

/// What rises by the heat that the solid parts of `c` make in the fluid of `p`, under its gravity or the earth's where that is
/// off. None where no part makes heat, or one's surface does not close.
pub(crate) fn rising(c: &Case, p: &Continuum) -> Option<Rising> {
    let makes = |s: &Solid| s.makes_heat() && s.part_name().is_some();
    if !c.setup.solids.iter().any(makes) {
        return None;
    }
    let Phases::Single { material } = &p.phases else { return None };
    let fluid = c.setup.material(material)?;
    let (heat, nu, alpha) = (fluid.thermal?, fluid.nu(), fluid.alpha()?);
    let geometry = crate::session::case_part_geometry(c)?;
    let bodies: Vec<(&Solid, Body)> = c.setup.solids.iter().filter_map(|s| s.part_name().map(|part| Some((s, body(&geometry, part)?)))).collect::<Option<_>>()?;
    let parts: Vec<(&Solid, &Body)> = bodies.iter().map(|(s, b)| (*s, b)).collect();
    let all = Together::of(&parts)?;
    let gravity = p.gravity.unwrap_or(STANDARD_GRAVITY);
    let g = gravity.iter().map(|x| x * x).sum::<f64>().sqrt();
    // along gravity, and for what lies flat a quarter of its narrower side, a plate's area over its rim
    let size = [0, 1, 2].map(|a| all.hi[a] - all.lo[a]);
    let down = along(gravity);
    let across = (0..3).filter(|a| *a != down).map(|a| size[a]).fold(f64::INFINITY, f64::min);
    let height = size[down].max(0.25 * across);
    // the fluid goes out to the edge under the parts, along their sides, and in again over them
    let warmer = warmth_in_still_fluid(g, heat.expansion, all.flux(), size[down] + across, nu, alpha, heat.conductivity);
    let usable = warmer.is_finite() && warmer > 0.0 && g > 0.0 && heat.expansion > 0.0;
    usable.then(|| Rising {
        warmer,
        h: all.flux() / warmer,
        height,
        rayleigh: rayleigh(g, heat.expansion, warmer, height, nu, alpha),
        speed: (g * heat.expansion * warmer * height).sqrt(),
    })
}

/// [`rising`] in the first region of `c`, where the fluid is around the parts and nothing blows ([`Case::in_still_fluid`]).
pub(crate) fn in_still_fluid(c: &Case) -> Option<Rising> {
    let region = c.setup.regions.get(0).filter(|r| !r.domain.is_inside())?;
    c.in_still_fluid().then(|| rising(c, c.setup.physics.by_name(&region.physics)?)).flatten()
}
