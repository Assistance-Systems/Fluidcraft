// SPDX-License-Identifier: AGPL-3.0-or-later
//! Forces per named surface: the table of wall links between the fluid and the measured bodies,
//! each link placed on the surface it crosses.
//!
//! The step itself sums the force over all of a body's links and knows nothing of surfaces.
//! When a measured shape names its surfaces ([`Shape::surface_names`]), [`Solver::new`] lists the
//! same links here, and a pass after each step takes every link's momentum exchange from the
//! populations the step read and adds it to its surface's row. A solver whose shapes name
//! nothing has an empty table and does no extra work.
//!
//! [`Shape::surface_names`]: crate::geometry::Shape::surface_names
//! [`Solver::new`]: super::Solver::new

use super::mirrors::Mirrors;
use super::{is_solid, resolve, Face, Obstacle, BODY, VEL};
use crate::geometry::Grid;
use crate::lattice::{Lat, QMAX};
use rayon::prelude::*;
use std::sync::Arc;

/// [`SurfLink::k2`] of a link that bounces back without a second population.
pub const NO_SECOND: u8 = u8::MAX;

/// One fluid → measured-body wall link.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfLink {
    /// The fluid cell.
    pub cell: u32,
    /// Cell of the second population the bounce-back interpolates with (unused when `k2` is [`NO_SECOND`]).
    pub other: u32,
    /// Row of the load table: an index into the surface names, or their count for a link on no named surface.
    pub group: u32,
    /// Wall distance along the link, as a fraction of its length.
    pub q: f32,
    /// Outgoing direction (towards the body).
    pub d: u8,
    /// Direction of the second population in `other`; [`NO_SECOND`]: there is none.
    pub k2: u8,
}

/// The wall links of the measured bodies that name their surfaces.
#[derive(Default)]
pub struct SurfLinks {
    /// Ascending fluid cell, then ascending incoming direction.
    pub links: Arc<[SurfLink]>,
    /// Surface names of the measured obstacles, in obstacle order.
    pub names: Vec<String>,
    /// Links on no named surface (row `names.len()`).
    pub unassigned: usize,
}

/// The link of the fluid cell `cell` at `p` that the population `i` comes in through from a wall, as the step treats it: the
/// same neighbours and the same choice of second population as `update` in kernel.rs. The wall is at the share `q` of the way.
#[allow(clippy::too_many_arguments)]
pub(super) fn wall_link(dims: [usize; 3], faces: &[[Face; 2]; 3], lat: &Lat, flags: &[u8], mirror: &[[u8; QMAX]; 8], cell: usize, p: [usize; 3], i: usize, q: f32) -> SurfLink {
    let d = lat.opp[i];
    let (other, k2) = if q < 0.5 {
        let (nb2, m2) = resolve(dims, faces, p, lat.c[i], 1);
        if is_solid(flags[nb2]) || flags[nb2] == VEL {
            (cell as u32, NO_SECOND)
        } else {
            (nb2 as u32, mirror[m2][d])
        }
    } else {
        (cell as u32, i as u8)
    };
    SurfLink { cell: cell as u32, other, group: 0, q, d: d as u8, k2 }
}

impl SurfLinks {
    /// Rows a load table has: one per name and one for links on no named surface, or none without links.
    pub fn groups(&self) -> usize {
        if self.links.is_empty() {
            0
        } else {
            self.names.len() + 1
        }
    }

    /// Lists the links exactly as the step treats them: the same neighbours, the same wall distance and the
    /// same choice of second population as `update` in kernel.rs. Empty, without allocating, unless a
    /// measured obstacle names its surfaces.
    ///
    /// A link takes the surface its obstacle says it crosses. One the obstacle places nowhere takes the
    /// surface of the cell's first placed link to the same obstacle; failing that, and for measured
    /// obstacles without names, it goes to the row after the last name.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn build(g: &Grid, faces: &[[Face; 2]; 3], lat: &Lat, flags: &[u8], owner: &[u16], bnd: &[u32], qs: &[[f32; QMAX]], mirror: &[[u8; QMAX]; 8], obstacles: &[Obstacle], mirrors: &Mirrors) -> SurfLinks {
        let mut names: Vec<String> = vec![];
        // per obstacle: the row of its first surface
        let mut base: Vec<Option<u32>> = vec![];
        for o in obstacles {
            let s: &[String] = if o.measure { o.shape.surface_names() } else { &[] };
            base.push((!s.is_empty()).then_some(names.len() as u32));
            names.extend_from_slice(s);
        }
        if names.is_empty() {
            return SurfLinks::default();
        }
        let none = names.len() as u32;
        let dims = g.dims();
        let links: Vec<SurfLink> = (0..g.n())
            .into_par_iter()
            .filter(|&cell| bnd[cell] != u32::MAX)
            .flat_map_iter(|cell| {
                let p = g.coords3(cell);
                let a = g.center(p[0], p[1], p[2]);
                // link, and the obstacle it points at
                let mut v: Vec<(SurfLink, u16)> = vec![];
                for i in 1..lat.q {
                    let (nb, _) = resolve(dims, faces, p, lat.c[i], -1);
                    if flags[nb] != BODY {
                        continue;
                    }
                    let d = lat.opp[i];
                    let l = wall_link(dims, faces, lat, flags, mirror, cell, p, i, qs[bnd[cell] as usize][d]);
                    let b = [a[0] + lat.c[d][0] as f64 * g.dx, a[1] + lat.c[d][1] as f64 * g.dx, a[2] + lat.c[d][2] as f64 * g.dx];
                    let ob = owner[nb];
                    let group = base.get(ob as usize).copied().flatten().and_then(|first| mirrors.hit_surface(&*obstacles[ob as usize].shape, a, b).map(|s| first + s)).unwrap_or(none);
                    v.push((SurfLink { group, ..l }, ob));
                }
                for j in 0..v.len() {
                    let (l, ob) = v[j];
                    if l.group == none && base.get(ob as usize).copied().flatten().is_some() {
                        let placed = v.iter().find(|(l2, o2)| *o2 == ob && l2.group != none).map(|(l2, _)| l2.group);
                        if let Some(group) = placed {
                            v[j].0.group = group;
                        }
                    }
                }
                v.into_iter().map(|(l, _)| l)
            })
            .collect();
        let unassigned = links.iter().filter(|l| l.group == none).count();
        SurfLinks { links: links.into(), names, unassigned }
    }
}

/// Per row `[Fx, Fy, Fz, Tx, Ty, Tz]` from one scalar `m(k, link)` per link: the link's force is `c_d · m`
/// along its outgoing direction and its moment `(cell − mr) × F`, with the fluid cell as the lever like the
/// step's own sum (`mr` in cell indices). The links are summed in fixed chunks that are then added in order,
/// so the result does not depend on how the threads were scheduled.
pub(crate) fn regroup(links: &[SurfLink], groups: usize, g: &Grid, c: &[[i32; 3]], mr: [f64; 3], m: impl Fn(usize, &SurfLink) -> f64 + Sync) -> Vec<[f64; 6]> {
    const CHUNK: usize = 4096;
    let (nx, ny) = (g.nx, g.ny);
    let parts: Vec<Vec<[f64; 6]>> = links
        .par_chunks(CHUNK)
        .enumerate()
        .map(|(ci, ls)| {
            let mut acc = vec![[0.0; 6]; groups];
            for (j, l) in ls.iter().enumerate() {
                let s = m(ci * CHUNK + j, l);
                let cell = l.cell as usize;
                let r = [(cell % nx) as f64 - mr[0], ((cell / nx) % ny) as f64 - mr[1], (cell / (nx * ny)) as f64 - mr[2]];
                let cd = c[l.d as usize];
                let f = [cd[0] as f64 * s, cd[1] as f64 * s, cd[2] as f64 * s];
                let a = &mut acc[l.group as usize];
                a[0] += f[0];
                a[1] += f[1];
                a[2] += f[2];
                a[3] += r[1] * f[2] - r[2] * f[1];
                a[4] += r[2] * f[0] - r[0] * f[2];
                a[5] += r[0] * f[1] - r[1] * f[0];
            }
            acc
        })
        .collect();
    let mut out = vec![[0.0; 6]; groups];
    for part in &parts {
        for (o, p) in out.iter_mut().zip(part) {
            for k in 0..6 {
                o[k] += p[k];
            }
        }
    }
    out
}
