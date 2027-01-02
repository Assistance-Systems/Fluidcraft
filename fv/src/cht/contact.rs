// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solids that touch each other: where they touch, the heat they pass each other, and the solve of
//! the touching ones as one system.
//!
//! **Where they touch.** The solids are meshed one by one, so their faces on a surface they share
//! need not match, and a face may touch several things at once: a circuit board touches the chip
//! that stands on it, the air around the chip and the case under it. Every boundary face without a
//! condition of its own is sampled the way the fluid's interfaces are ([`super::mapping`]), and each
//! sample goes to the nearest surface that lies in front of it: the fluid's wall on the same surface
//! of the part, or a surface of another solid that faces it no more than [`TOUCH`] of a cell away.
//! What finds neither is bare, and gets the solid's condition for the outside.
//!
//! **The heat.** Each pair (face i of solid a, face j of solid b, shared area A_ij) carries
//!
//! ```text
//! Q_ij = U_ij A_ij (T_a,i − T_b,j),     1/U_ij = 1/h_a,i + R″ + 1/h_b,j
//! ```
//!
//! from the temperature of a's wall cell to that of b's (each extrapolated to the point under the
//! face centre): the two half cells, h = k_n/d_n, in series with the joint's thermal resistance per
//! unit area R″ (Incropera & DeWitt, *Fundamentals of Heat and Mass Transfer*, §3.1.4: contact
//! resistance). A profile that is linear in either solid with the jump q″ R″ between them is exact,
//! as at the fluid's interfaces.
//!
//! **The solve.** Handing the temperature from one solid to the other and back converges slowly:
//! each solid sees the other through a conductance of the size k/d, d being a cell, while the change
//! it is to pass on is of the size k/L, L being the solid. Touching solids are linear in each
//! other's temperatures, so nothing calls for that: their heat balances are put into one symmetric
//! matrix, the pairs as further faces between a cell of the one and a cell of the other, and solved
//! together by the conjugate-gradient solver of the single solid.

use super::mapping::{shares, Overlap, Reach, Shared, Side};
use super::{area_text, polygons, SolidBc, SolidRegion};
use crate::matrix::LduMatrix;
use crate::{grad, solve, FvMesh, PatchKind, V3};
use fluidcraft_mesh::geom::norm;

/// Solids whose surfaces are no farther apart than this share of the larger of their faces touch:
/// two meshes of one curved surface, or parts drawn with a gap that no cell can resolve.
pub const TOUCH: f64 = 0.25;
/// How far beside a surface of another solid a sample may lie and still touch it, in the same faces:
/// room for round-off, not for what stands next to the rim of a smaller part.
const BESIDE: f64 = 2e-3;
/// The largest product of the unit normals of two faces that face each other across a joint.
const FACING: f64 = -0.5;
/// The same for a fluid and a solid on one surface, whose meshes may cut a sharp edge differently.
pub(super) const ONE_SURFACE: f64 = 0.5;
/// Faces with less than this share of their area bare are covered.
const COVERED: f64 = 0.02;
/// Two surfaces farther apart than this share of a face, on average, are said to be.
const APART: f64 = 0.02;

/// Two solids that touch, and the heat that crosses from the first to the second.
#[derive(Clone, Debug)]
pub struct Contact {
    /// Indices of the solids in [`super::Cht::solids`].
    pub solids: [usize; 2],
    /// Boundary faces of either solid's mesh that may touch the other.
    pub faces: [Vec<usize>; 2],
    /// Which of them share which area.
    pub overlap: Overlap,
    /// The joint's thermal resistance over a unit area, m²·K/W: zero for a perfect contact,
    /// infinite for one that no heat crosses.
    pub resistance: f64,
    /// How far apart the two surfaces lie on average, m.
    pub apart: f64,
    /// Conductance of each pair, W/K.
    conductance: Vec<f64>,
    /// Heat each pair carries from the first solid to the second, W.
    flows: Vec<f64>,
}

impl Contact {
    /// Heat from the first solid to the second, W.
    pub fn heat_flow(&self) -> f64 {
        self.flows.iter().sum()
    }

    /// The area they share, m².
    pub fn area(&self) -> f64 {
        self.overlap.pairs.iter().map(|p| p.2).sum()
    }

    /// The names of the two solids, and the mean temperature of each on the area they share, K.
    pub fn sides<'a>(&self, solids: &'a [SolidRegion]) -> [(&'a str, f64); 2] {
        let mean = |side: usize| {
            let s = &solids[self.solids[side]];
            let ni = s.m.n_internal();
            let (sum, area) = self.overlap.pairs.iter().fold((0.0, 0.0), |(sum, area), &(i, j, a)| {
                (sum + a * s.t.boundary[self.faces[side][[i, j][side]] - ni], area + a)
            });
            (s.name.as_str(), sum / f64::max(area, 1e-300))
        };
        [mean(0), mean(1)]
    }

    /// The contact in words: which solids touch, over which area, how far apart and with what
    /// resistance.
    pub(super) fn describe(&self, solids: &[SolidRegion]) -> String {
        let [a, b] = self.solids.map(|k| &solids[k]);
        let mut s = format!("solids {} and {} touch over {}", a.name, b.name, area_text(self.area()));
        s += &match self.resistance {
            r if !r.is_finite() => ", and no heat crosses there".to_string(),
            r if r > 0.0 => format!(", with a contact resistance of {r:.3e} m²·K/W"),
            _ => " and pass heat as if they were one piece".to_string(),
        };
        // (two meshes of one curved surface are a little apart too)
        let size = typical_face(a).max(typical_face(b));
        if self.apart > APART * size {
            s += &format!("; their surfaces lie {:.3} mm apart there on average: give the contact a layer of air of that thickness if there is a gap", self.apart * 1e3);
        }
        s
    }

    /// The pairs as (face of the first solid, face of the second, conductance W/K).
    pub(super) fn pairs(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        self.overlap
            .pairs
            .iter()
            .zip(&self.conductance)
            .map(|(&(i, j, _), &ua)| (self.faces[0][i], self.faces[1][j], ua))
    }
}

/// The size of a solid's boundary faces: the square root of their mean area, m.
fn typical_face(s: &SolidRegion) -> f64 {
    let areas = &s.m.mesh.face_areas()[s.m.n_internal()..];
    (areas.iter().map(|a| norm(*a)).sum::<f64>() / areas.len().max(1) as f64).sqrt()
}

/// The boundary faces of a solid that may touch the fluid or another solid: those of the patches
/// that pass heat on, patch by patch.
pub(super) struct Open {
    pub faces: Vec<usize>,
    /// The part of `faces` on each patch: (patch, range).
    pub patches: Vec<(usize, std::ops::Range<usize>)>,
    pub side: Side,
}

impl Open {
    pub fn of(s: &SolidRegion) -> Open {
        let mut faces = vec![];
        let mut patches = vec![];
        for k in s.interface_patches() {
            let p = &s.m.mesh.patches()[k];
            if p.kind == PatchKind::Empty || p.len == 0 {
                continue;
            }
            let start = faces.len();
            faces.extend(p.faces());
            patches.push((k, start..faces.len()));
        }
        Open {
            side: Side::new(polygons(&s.m, &faces)),
            faces,
            patches,
        }
    }
}

/// What the faces of a solid touch.
pub(super) struct Touched {
    /// Per patch of [`Open::patches`] the area its faces (numbered from the patch's first) share
    /// with the fluid's faces on the same surface.
    pub fluid: Vec<Shared>,
    /// Per other solid the area shared with its open faces, and how far apart the two lie.
    pub solids: Vec<(Shared, f64)>,
    /// The area of each open face that touches nothing, m².
    pub bare: Vec<f64>,
}

impl Touched {
    /// A solid that touches none of `solids` solids and whose faces were not looked at.
    pub fn nothing(solids: usize) -> Touched {
        Touched {
            fluid: vec![],
            solids: vec![(vec![], 0.0); solids],
            bare: vec![],
        }
    }
}

/// Whether two solids may touch: the boxes of their open faces are close enough.
pub(super) fn near(a: &Open, b: &Open) -> bool {
    !a.faces.is_empty() && !b.faces.is_empty() && a.side.near(&b.side, TOUCH * a.side.size.max(b.side.size))
}

/// Sort the samples of solid `k`'s open faces: to the fluid's faces on the same surface (`fluid`,
/// per open patch, with the interface they belong to), to another solid, or to nothing.
pub(super) fn touched(k: usize, open: &[Open], fluid: &[Option<(usize, Side)>]) -> Touched {
    let me = &open[k];
    let mut out = Touched {
        fluid: vec![],
        solids: vec![(vec![], 0.0); open.len()],
        bare: vec![0.0; me.faces.len()],
    };
    // the other solids near this one
    let near: Vec<usize> = (0..open.len()).filter(|&o| o != k && near(me, &open[o])).collect();
    let mut apart = vec![(0.0, 0.0); open.len()];
    for ((_, range), wall) in me.patches.iter().zip(fluid) {
        let mut others: Vec<(&Side, Reach)> = near
            .iter()
            .map(|&o| {
                let side = &open[o].side;
                let size = me.side.size.max(side.size);
                (side, Reach { far: TOUCH * size, aside: BESIDE * size, normals: FACING })
            })
            .collect();
        if let Some((_, w)) = wall {
            let far = 2.0 * (me.side.size + w.size);
            others.push((w, Reach { far, aside: TOUCH * me.side.size.max(w.size), normals: ONE_SURFACE }));
        }
        if others.is_empty() {
            for i in range.clone() {
                out.bare[i] = me.side.areas[i];
            }
            out.fluid.push(vec![]);
            continue;
        }
        let mut found = shares(&me.side, range.clone(), &others, 1);
        let with_fluid = wall.as_ref().and_then(|_| found.with.pop()).unwrap_or_default();
        out.fluid.push(with_fluid.into_iter().map(|(i, j, a)| (i - range.start, j, a)).collect());
        for ((&o, list), d) in near.iter().zip(found.with).zip(&found.apart) {
            let area: f64 = list.iter().map(|p| p.2).sum();
            apart[o].0 += area;
            apart[o].1 += area * d;
            out.solids[o].0.extend(list);
        }
        for i in range.clone() {
            out.bare[i] = found.bare[i];
        }
    }
    for (s, (area, sum)) in out.solids.iter_mut().zip(apart) {
        s.1 = sum / f64::max(area, 1e-300);
    }
    for (b, a) in out.bare.iter_mut().zip(&me.side.areas) {
        if *b < COVERED * a {
            *b = 0.0;
        }
    }
    out
}

/// The contacts between the solids, from what each of them touches; `resistance` gives the joint of
/// two of them (their indices), m²·K/W.
pub(super) fn contacts(
    solids: &[SolidRegion],
    open: &[Open],
    touched: &[Touched],
    resistance: &dyn Fn(usize, usize) -> f64,
) -> Vec<Contact> {
    let mut v = vec![];
    for a in 0..solids.len() {
        for b in a + 1..solids.len() {
            let ((ab, da), (ba, db)) = (&touched[a].solids[b], &touched[b].solids[a]);
            // (both have to find the other: a rim that only just reaches is no contact)
            if ab.is_empty() || ba.is_empty() {
                continue;
            }
            let overlap = Overlap::of_shares(ab, ba, open[a].side.areas.clone(), open[b].side.areas.clone());
            let r = resistance(a, b);
            let conductance = overlap
                .pairs
                .iter()
                .map(|&(i, j, area)| {
                    if !r.is_finite() {
                        return 0.0;
                    }
                    let half = |s: &SolidRegion, f: usize| 1.0 / s.wall_conductance(f);
                    area / (half(&solids[a], open[a].faces[i]) + r.max(0.0) + half(&solids[b], open[b].faces[j]))
                })
                .collect();
            v.push(Contact {
                solids: [a, b],
                faces: [open[a].faces.clone(), open[b].faces.clone()],
                flows: vec![0.0; overlap.pairs.len()],
                overlap,
                resistance: r,
                apart: 0.5 * (da + db),
                conductance,
            });
        }
    }
    v
}

/// Solids that pass heat to each other, solved as one system.
pub(super) struct Group {
    /// Indices of the solids, and the first row of each in the system.
    pub solids: Vec<usize>,
    first: Vec<usize>,
    /// The system's addressing.
    m: FvMesh,
    /// Per solid the face of the system each of its internal faces is.
    faces: Vec<Vec<usize>>,
    /// Per contact between them: its index, and the face of the system each pair is.
    contacts: Vec<(usize, Vec<usize>)>,
}

/// The groups of solids that `contacts` tie together (a solid that touches no other is in none).
pub(super) fn groups(solids: &[SolidRegion], contacts: &[Contact]) -> Result<Vec<Group>, String> {
    let mut root: Vec<usize> = (0..solids.len()).collect();
    fn find(root: &[usize], mut k: usize) -> usize {
        while root[k] != k {
            k = root[k];
        }
        k
    }
    let tied = |c: &Contact| c.resistance.is_finite();
    for c in contacts.iter().filter(|c| tied(c)) {
        let (a, b) = (find(&root, c.solids[0]), find(&root, c.solids[1]));
        root[a.max(b)] = a.min(b);
    }
    let mut v = vec![];
    for r in 0..solids.len() {
        let members: Vec<usize> = (0..solids.len()).filter(|&k| find(&root, k) == r).collect();
        if members.len() > 1 {
            let own: Vec<usize> = (0..contacts.len()).filter(|&c| tied(&contacts[c]) && members.contains(&contacts[c].solids[0])).collect();
            v.push(Group::new(members, own, solids, contacts)?);
        }
    }
    Ok(v)
}

impl Group {
    fn new(members: Vec<usize>, own: Vec<usize>, solids: &[SolidRegion], contacts: &[Contact]) -> Result<Group, String> {
        let mut first = vec![];
        let mut rows = 0;
        for &k in &members {
            first.push(rows);
            rows += solids[k].m.n_cells();
        }
        let at = |k: usize| members.iter().position(|&x| x == k).expect("a member");
        // every coupling between two rows (lower row, higher row, which solid or contact, which
        // face or pair of it); two rows coupled more than once share a face of the system
        let mut list: Vec<(usize, usize, usize, usize)> = vec![];
        for (i, &k) in members.iter().enumerate() {
            let mesh = &solids[k].m.mesh;
            for (f, (o, n)) in mesh.owner().iter().zip(mesh.neighbour()).enumerate() {
                list.push((first[i] + o, first[i] + n, i, f));
            }
        }
        for (i, &c) in own.iter().enumerate() {
            let c = &contacts[c];
            let [a, b] = c.solids.map(at);
            for (p, (fa, fb, _)) in c.pairs().enumerate() {
                let ra = first[a] + solids[members[a]].m.mesh.owner()[fa];
                let rb = first[b] + solids[members[b]].m.mesh.owner()[fb];
                list.push((ra, rb, members.len() + i, p));
            }
        }
        list.sort_unstable();
        let mut faces: Vec<Vec<usize>> = members.iter().map(|&k| vec![0; solids[k].m.n_internal()]).collect();
        let mut pairs: Vec<Vec<usize>> = own.iter().map(|&c| vec![0; contacts[c].overlap.pairs.len()]).collect();
        let (mut owner, mut neighbour): (Vec<usize>, Vec<usize>) = (vec![], vec![]);
        for (o, n, from, f) in list {
            if owner.last() != Some(&o) || neighbour.last() != Some(&n) {
                owner.push(o);
                neighbour.push(n);
            }
            let at = owner.len() - 1;
            match from.checked_sub(members.len()) {
                None => faces[from][f] = at,
                Some(c) => pairs[c][f] = at,
            }
        }
        Ok(Group {
            m: FvMesh::addressing(rows, owner, neighbour).map_err(|e| format!("solids that touch: {e}"))?,
            solids: members,
            first,
            faces,
            contacts: own.into_iter().zip(pairs).collect(),
        })
    }

    /// Solve the heat balances of the group's solids together with their current conditions, as
    /// [`SolidRegion::solve`] does for one: `correctors` repeats the solve with the explicit parts
    /// brought up to date. Returns the initial residual of the first solve.
    pub fn solve(&self, solids: &mut [SolidRegion], contacts: &[Contact], correctors: usize) -> f64 {
        let controls = solids[self.solids[0]].controls;
        let mut before = None;
        for _ in 0..correctors.max(1) {
            self.refresh(solids, contacts);
            let mut a = LduMatrix::zeros(&self.m);
            let mut x = vec![0.0; self.m.n_cells()];
            let mut grads: Vec<Vec<V3>> = vec![];
            for ((&k, &start), faces) in self.solids.iter().zip(&self.first).zip(&self.faces) {
                let s = &solids[k];
                let g = grad::least_squares(&s.m, &s.t);
                let own = s.assemble(&g);
                let rows = start..start + s.m.n_cells();
                a.diag[rows.clone()].copy_from_slice(&own.diag);
                a.source[rows.clone()].copy_from_slice(&own.source);
                x[rows].copy_from_slice(&s.t.cells);
                for (f, &at) in faces.iter().enumerate() {
                    a.upper[at] += own.upper[f];
                    a.lower[at] += own.lower[f];
                }
                grads.push(g);
            }
            for (c, at) in &self.contacts {
                let c = &contacts[*c];
                let [i, j] = c.solids.map(|k| self.solids.iter().position(|&x| x == k).expect("a member"));
                for ((fa, fb, ua), &at) in c.pairs().zip(at) {
                    // Q = U A (T_a + s_a − T_b − s_b), with s the change from the cell's centre to
                    // the point under the face's
                    let row = |i: usize, f: usize| {
                        let s = &solids[self.solids[i]];
                        (self.first[i] + s.m.mesh.owner()[f], s.shift(f, &grads[i]))
                    };
                    let ((ra, sa), (rb, sb)) = (row(i, fa), row(j, fb));
                    a.diag[ra] += ua;
                    a.diag[rb] += ua;
                    a.upper[at] -= ua;
                    a.lower[at] -= ua;
                    a.source[ra] -= ua * (sa - sb);
                    a.source[rb] += ua * (sa - sb);
                }
            }
            let info = solve::pcg(&a, &self.m, &mut x, &controls);
            before.get_or_insert(info.initial_residual);
            for (&k, &start) in self.solids.iter().zip(&self.first) {
                let s = &mut solids[k];
                let n = s.m.n_cells();
                s.t.cells.copy_from_slice(&x[start..start + n]);
            }
        }
        self.refresh(solids, contacts);
        let before = before.unwrap_or(0.0);
        for &k in &self.solids {
            solids[k].residual = before;
        }
        before
    }

    /// Bring what each solid sees of the others, and its boundary temperatures, up to date with the
    /// current temperatures of the cells.
    pub fn refresh(&self, solids: &mut [SolidRegion], contacts: &[Contact]) {
        let grads: Vec<Vec<V3>> = self.solids.iter().map(|&k| solids[k].gradient()).collect();
        for &k in &self.solids {
            solids[k].clear_contact();
        }
        for (c, _) in &self.contacts {
            let c = &contacts[*c];
            let [a, b] = c.solids;
            let g = |k: usize| &grads[self.solids.iter().position(|&x| x == k).expect("a member")];
            for (fa, fb, ua) in c.pairs() {
                let ta = solids[a].wall_cell_temperature(fa, g(a));
                let tb = solids[b].wall_cell_temperature(fb, g(b));
                solids[a].add_contact(fa, ua, ua * tb);
                solids[b].add_contact(fb, ua, ua * ta);
            }
        }
        for (&k, g) in self.solids.iter().zip(&grads) {
            solids[k].update_boundary(g);
        }
    }
}

/// The heat every pair of the contacts carries with the current temperatures, `grads` being the
/// solids' gradients.
pub(super) fn update_flows(solids: &[SolidRegion], contacts: &mut [Contact], grads: &[Vec<V3>]) {
    for c in contacts.iter_mut() {
        let [a, b] = c.solids;
        let flows = c
            .pairs()
            .map(|(fa, fb, ua)| {
                if ua == 0.0 {
                    return 0.0;
                }
                ua * (solids[a].wall_cell_temperature(fa, &grads[a]) - solids[b].wall_cell_temperature(fb, &grads[b]))
            })
            .collect();
        c.flows = flows;
    }
}

/// Whether heat can leave solid `s` in a steady state other than to the solids it touches: through
/// a surface with a temperature or convection, or its bare faces.
pub(super) fn lets_heat_out(s: &SolidRegion) -> bool {
    let out = |bc: &SolidBc| match *bc {
        SolidBc::Temperature(_) => true,
        SolidBc::Convection { h, .. } => h > 0.0,
        _ => false,
    };
    let patches = s.m.mesh.patches().iter().zip(&s.bcs).any(|(p, bc)| p.kind != PatchKind::Empty && p.len > 0 && out(bc));
    patches || (out(&s.outside) && s.bare_area() > 0.0)
}
