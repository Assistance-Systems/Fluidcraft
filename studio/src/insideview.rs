// SPDX-License-Identifier: AGPL-3.0-or-later
//! The geometry scene of a fluid inside the parts: the surfaces around the fluid, its walls
//! see-through, each opening with an arrow the way the flow goes, and the parts around it faint.
//! There is no wind tunnel in it.

use crate::pick::Highlight;
use crate::viewport::PICK;
use crate::views3d::{lines, rgba, surface_primitives, PartShown, ARROW_COLOR, PART_COLOR};
use fluidcraft::case::Case;
use fluidcraft::inside::{Inside, Role};
use fluidcraft_case::setup::{BoundaryKind, Region};
use fluidcraft_post::{Drawing, Primitive};
use std::sync::Arc;

/// Where the flow goes out, beside the blue of where it comes in ([`ARROW_COLOR`]).
const OUT_COLOR: [u8; 3] = [240, 140, 50];

/// What a surface around the fluid is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Look {
    /// A wall the fluid lies in.
    Wall,
    /// A body in the fluid.
    Body,
    /// A plane the flow slides along, or one side of a periodic pair.
    Plane,
    In,
    Out,
}

impl Look {
    /// What the boundary of surface `name` makes of it.
    fn of(region: &Region, name: &str, body: bool) -> Look {
        use BoundaryKind::*;
        if region.joins(name) {
            return Look::Plane;
        }
        match region.boundary_for(name).map(|b| &b.kind) {
            None | Some(Wall { slip: false }) if body => Look::Body,
            None | Some(Wall { slip: false }) => Look::Wall,
            Some(Wall { slip: true } | Symmetry) => Look::Plane,
            Some(Inlet { .. } | WaveInlet | MassFlowInlet { .. } | VolumeFlowInlet { .. } | TotalPressureInlet { .. }) => Look::In,
            Some(Outlet { .. } | CalmSea { .. } | FreeStream { .. } | Outflow { .. }) => Look::Out,
        }
    }

    fn color(self) -> [f32; 4] {
        match self {
            Look::Wall => rgba(PART_COLOR, 0.4),
            Look::Body => rgba(PART_COLOR, 1.0),
            Look::Plane => rgba(PART_COLOR, 0.2),
            Look::In => rgba(ARROW_COLOR, 0.8),
            Look::Out => rgba(OUT_COLOR, 0.8),
        }
    }
}

/// The fluid inside the parts as the geometry scene shows it, and what it was made from.
pub struct InsideView {
    made: Arc<Inside>,
    region: Region,
    /// Metres per unit of the drawing.
    unit: f64,
    /// The surfaces around the fluid, as a part's are shown.
    pub shown: PartShown,
    looks: Vec<Look>,
}

impl InsideView {
    /// The view of the case's fluid, `before` when nothing of it changed; None when the fluid is not
    /// inside the parts, or cannot be made.
    pub fn of(case: &Case, before: Option<&Arc<InsideView>>) -> Option<Arc<InsideView>> {
        let made = case.inside()?.ok()?;
        let region = case.setup.regions.get(0)?;
        let unit = case.tunnel.scale.max(1e-30);
        let same = before.filter(|v| Arc::ptr_eq(&v.made, &made) && v.unit == unit);
        if let Some(v) = same.filter(|v| v.region == *region) {
            return Some(v.clone());
        }
        let shown = same.map_or_else(|| surfaces(&made, unit), |v| v.shown.clone());
        let is_body = |name: &str| made.solids.iter().any(|s| made.is_body(s) && s.iter().any(|&k| made.pieces[k].name == name));
        let looks = shown.surfaces.iter().map(|n| Look::of(region, n, is_body(n))).collect();
        Some(Arc::new(InsideView { made, region: region.clone(), unit, shown, looks }))
    }

    /// The drawing, around `part` as the flow around it would see it: its surfaces, then the arrows
    /// in and out, then the surfaces around the fluid.
    pub fn drawing(&self, part: &PartShown) -> Drawing {
        // (parts that are the fluid itself have nothing around it)
        let around = if self.made.of_fluid { [0.0; 4] } else { rgba(PART_COLOR, 0.12) };
        let mut primitives = surface_primitives(part, |_| around);
        for (look, color) in [(Look::In, ARROW_COLOR), (Look::Out, OUT_COLOR)] {
            primitives.push(self.arrows(look, rgba(color, 1.0)));
        }
        primitives.extend(surface_primitives(&self.shown, |s| self.looks[s].color()));
        let mut d = Drawing { primitives, ..Default::default() };
        d.fit_bounds();
        d
    }

    /// An arrow at each opening of kind `look`, its tip where the flow comes in, or its tail where
    /// it goes out.
    fn arrows(&self, look: Look, color: [f32; 4]) -> Primitive {
        let is = |name: &str| self.shown.surfaces.iter().zip(&self.looks).any(|(n, l)| n == name && *l == look);
        let (lo, hi) = self.made.bounds();
        let all = (0..3).map(|a| (hi[a] - lo[a]).powi(2)).sum::<f64>().sqrt();
        let (mut points, mut strips) = (vec![], vec![0u32]);
        for o in self.made.openings_of(|p| matches!(p.role, Role::Opening | Role::Wall) && is(&p.name)) {
            // as long as the opening is wide, and never too small to see
            let l = o.diameter.clamp(0.06 * all, 0.4 * all);
            let at = |along: f64, side: [f64; 3], by: f64| [0, 1, 2].map(|a| ((o.centre[a] + along * l * o.normal[a] + by * l * side[a]) / self.unit) as f32);
            let (tail, tip, back) = if look == Look::In { (1.2, 0.1, 0.4) } else { (0.1, 1.2, 0.9) };
            let n = o.normal;
            // two directions across the arrow
            let least = (0..3).min_by(|a, b| n[*a].abs().total_cmp(&n[*b].abs())).unwrap_or(0);
            let mut e = [0.0; 3];
            e[least] = 1.0;
            let u = unit(cross(n, e));
            let v = cross(n, u);
            let mut line = |a: [f32; 3], b: [f32; 3]| {
                points.extend([a, b]);
                strips.push(points.len() as u32);
            };
            line(at(tail, u, 0.0), at(tip, u, 0.0));
            for (side, by) in [(u, 0.17), (u, -0.17), (v, 0.17), (v, -0.17)] {
                line(at(tip, u, 0.0), at(back, side, by));
            }
        }
        lines(points, strips, color, 2.5)
    }

    /// The colours of the scene this frame, by primitive: what `h` covers in the pick colour. The
    /// surfaces of `part` have the names `names`. The region is its walls: its openings keep the
    /// colours that tell them apart.
    pub fn overrides(&self, h: &Highlight, names: &[String]) -> Vec<(usize, [f32; 4])> {
        let fluid = names.len().max(1) + 2;
        let own = &self.shown.surfaces;
        let walls = |s: usize| matches!(self.looks[s], Look::Wall | Look::Plane);
        let mut out: Vec<(usize, [f32; 4])> = own
            .iter()
            .enumerate()
            .filter(|(_, n)| h.takes(n))
            .filter(|(s, _)| !h.domain || walls(*s))
            .map(|(s, _)| (fluid + s, rgba(PICK, if h.domain { self.looks[s].color()[3] } else { 1.0 })))
            .collect();
        // a surface of the parts the fluid does not touch
        out.extend(names.iter().enumerate().filter(|(_, n)| !h.domain && h.takes(n) && !own.contains(n)).map(|(s, _)| (s, rgba(PICK, 0.5))));
        out
    }
}

/// The surfaces around the fluid `made`, in units of `unit` metres.
fn surfaces(made: &Inside, unit: f64) -> PartShown {
    let (mut tris, mut of, mut names) = (vec![], vec![], Vec::<String>::new());
    // (pieces of one name lie together)
    for p in made.pieces.iter().filter(|p| matches!(p.role, Role::Wall | Role::Opening)) {
        if names.last() != Some(&p.name) {
            names.push(p.name.clone());
        }
        of.resize(of.len() + p.tris.len(), names.len() as u32 - 1);
        tris.extend(p.tris.iter().map(|t| t.map(|v| v.map(|x| x / unit))));
    }
    PartShown { tris: Arc::new(tris), tri_surface: Arc::new(of), surfaces: Arc::new(names), plain: false }
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let l = a.iter().map(|x| x * x).sum::<f64>().sqrt().max(1e-300);
    a.map(|x| x / l)
}
