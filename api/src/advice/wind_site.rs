// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the advisor needs about the wind over land that comes into the case's first region, and about the case's study of
//! the wind comfort round its buildings: the room round them, and the cells where people walk.

use super::vegetation::mesh_box;
use fluidcraft::case::Case;
use fluidcraft::preflight::{level_of, Level};
use fluidcraft_advisor::{WindFacts, WindStudyFacts};
use fluidcraft_case::initial::start_of;
use fluidcraft_case::setup::Initial;

/// `part` is the parts' size (m), for the automated mesh's automatic base size, and `frontal` the area they show the
/// wind (m²).
pub(super) fn wind_facts(case: &Case, part: Option<[f64; 3]>, frontal: f64) -> Option<WindFacts> {
    let r = case.setup.regions.get(0)?;
    let wind = r.main_inlet()?.wind?;
    let study = case.wind_comfort.as_ref().and_then(|w| {
        let b = mesh_box(case, r)?;
        // the box round the buildings, and where people walk round it: beside the middle of its sides and its corners
        let (lo, hi) = ([0, 1].map(|a| b.lo[a] + b.around[2 * a]), [0, 1].map(|a| b.hi[a] - b.around[2 * a + 1]));
        let (height, out) = (w.height(), 1.0);
        let across = |a: usize| [lo[a] - out, 0.5 * (lo[a] + hi[a]), hi[a] + out];
        let places = (0..9).filter(|i| *i != 4).map(|i| [across(0)[i % 3], across(1)[i / 3], b.lo[2] + height]);
        let cell = places.map(|x| super::porous::cell_at(case, part, x)).try_fold(0.0, |m: f64, c| c.map(|c| m.max(c)));
        Some(WindStudyFacts {
            tall: b.hi[2] - b.around[5] - b.lo[2],
            room: [b.around[0], b.around[1], b.around[2].min(b.around[3]), b.around[5]],
            blockage: frontal / ((b.hi[1] - b.lo[1]) * (b.hi[2] - b.lo[2])),
            height,
            cell,
            draft: level_of(case) == Some(Level::Draft),
        })
    });
    let starts_from_it = matches!(start_of(&case.setup, r), Some(Initial::FromInlets));
    Some(WindFacts { region: r.name.clone(), starts_from_it, gusts: wind.gusts.is_some(), study, for_people: fluidcraft::wind_site::for_people(case) })
}
