// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solids that make heat in a gas and so radiate some of it, for `bp.cht.radiation_left_out`.

use super::Body;
use fluidcraft::case::{Case, ReportKind};
use fluidcraft::reports::VolumeStat;
use fluidcraft_advisor::RadiatingSolid;
use fluidcraft_case::setup::Phases;
use fluidcraft_case::solid::{HeatSource, Solid};

/// What the solid parts of a case have in common, where all their heat goes to a gas: a part's own is made of it ([`Solids::of`]).
pub(super) struct Solids {
    gas: f64,
    flux: f64,
    open: f64,
    alone: bool,
}

impl Solids {
    /// None where no part makes heat, where some of it leaves by another way than the gas, in a liquid (which takes up in its first
    /// millimetre what a wall radiates), and where a part's surface does not close: `bodies` has one for each solid, None there.
    pub(super) fn new(c: &Case, p: &fluidcraft_case::setup::Continuum, bodies: &[Option<Body>]) -> Option<Solids> {
        let Phases::Single { material } = &p.phases else { return None };
        if c.setup.material(material)?.density >= 20.0 {
            return None;
        }
        let gas = p.energy.as_ref()?.initial_temperature;
        let parts: Vec<(&Solid, &Body)> = c.setup.solids.iter().zip(bodies).filter(|(s, _)| s.part_name().is_some()).map(|(s, b)| Some((s, b.as_ref()?))).collect::<Option<_>>()?;
        let leaves = |s: &Solid| s.boundaries.iter().map(|b| b.condition).chain(s.outside).any(|b| b.lets_heat_out());
        if parts.iter().any(|(s, _)| leaves(s)) {
            return None;
        }
        let made: f64 = parts
            .iter()
            .map(|(s, b)| {
                s.heat_source.map_or(0.0, |q| match q {
                    HeatSource::Total { value } => value,
                    HeatSource::PerVolume { value } => value * b.volume,
                })
            })
            .sum();
        let surface: f64 = parts.iter().map(|(_, b)| b.surface).sum();
        // what sees past a part is no more than the box round it, and past all of them no more than the box round all
        let round = |lo: [f64; 3], hi: [f64; 3]| {
            let [x, y, z] = [0, 1, 2].map(|a| hi[a] - lo[a]);
            2.0 * (x * y + y * z + z * x)
        };
        let all =
            parts.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), (_, b)| ([0, 1, 2].map(|a| lo[a].min(b.lo[a])), [0, 1, 2].map(|a| hi[a].max(b.hi[a]))));
        let open = parts.iter().map(|(_, b)| b.surface.min(round(b.lo, b.hi))).sum::<f64>().min(round(all.0, all.1)) / surface;
        (made > 0.0 && gas > 0.0 && surface > 0.0).then_some(Solids { gas, flux: made / surface, open, alone: parts.len() == 1 })
    }

    /// What there is to tell of `solid`, one of them that makes heat.
    pub(super) fn of(&self, c: &Case, solid: &Solid) -> Option<RadiatingSolid> {
        let on_it = |statistic: VolumeStat| {
            let is = |k: &ReportKind| matches!(k, ReportKind::Volume { statistic: s, field, parts, .. } if *s == statistic && field.is_temperature() && parts[..] == [solid.name.clone()]);
            c.reports.iter().find(|r| is(&r.kind)).map(|r| r.name.clone())
        };
        (solid.makes_heat() && solid.part_name().is_some()).then(|| RadiatingSolid {
            gas: self.gas,
            flux: self.flux,
            open: self.open,
            alone: self.alone,
            report: on_it(VolumeStat::Maximum).or_else(|| on_it(VolumeStat::VolumeAverage)),
        })
    }
}
