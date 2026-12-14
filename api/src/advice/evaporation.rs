// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about evaporation and condensation at a free surface: the settings,
//! the liquid's and the vapour's densities and conductivities, the cells at the surface where
//! the case knows them before meshing, a time step set by hand, and the walls that heat or cool.

use fluidcraft::case::Case;
use fluidcraft_advisor::{EvaporationFacts, HeatedWall};
use fluidcraft_case::setup::{BoundaryKind, Continuum, Material, Phases, Region, ThermalBc};

/// The evaporation of free-surface physics `p` (None when it has none); `cell` is the size of
/// the cells at the free surface (m) where the case knows it, `user_dt` a time step set by hand.
pub(super) fn evaporation_facts(c: &Case, p: &Continuum, region: Option<&Region>, cell: Option<f64>, user_dt: Option<f64>) -> Option<EvaporationFacts> {
    let ev = p.evaporation.as_ref()?;
    let Phases::FreeSurface { liquid, gas, .. } = &p.phases else { return None };
    let (l, g) = (c.setup.material(liquid)?, c.setup.material(gas)?);
    let k = |m: &Material| m.thermal.as_ref().map_or(0.0, |t| t.conductivity);
    let walls = region
        .map(|r| {
            r.boundaries
                .iter()
                .filter(|b| matches!(b.kind, BoundaryKind::Wall { .. }))
                .filter_map(|b| {
                    let (temperature, heat_flux) = match b.thermal {
                        Some(ThermalBc::Temperature { value }) => (Some(value), None),
                        Some(ThermalBc::HeatFlux { value }) if value != 0.0 => (None, Some(value)),
                        _ => return None,
                    };
                    Some(HeatedWall { region: r.name.clone(), boundary: b.name.clone(), temperature, heat_flux })
                })
                .collect()
        })
        .unwrap_or_default();
    Some(EvaporationFacts {
        physics: p.name.clone(),
        evaporation: ev.clone(),
        rho_liquid: l.density,
        rho_vapour: g.density,
        k_liquid: k(&l),
        k_vapour: k(&g),
        cell: cell.filter(|x| x.is_finite() && *x > 0.0),
        dt: user_dt,
        walls,
    })
}
