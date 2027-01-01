// SPDX-License-Identifier: AGPL-3.0-or-later
//! The lowest stacks, left out of the finished mesh.
//!
//! Where the prisms of a full stack do not stand the search thins them, down to a 128th of their height
//! ([`super`]), and the stacks around them with them. What is left there can be far lower than the cell of the
//! core over it, and then the wall is worse off with the stack than without. The flow over such a stack is
//! held back by the wall through one face, the one between the last prism and the core cell, and the eddy viscosity on
//! that face is that of the thin side, next to nothing: the prisms stand almost still, and the core cell slides over
//! them with hardly any friction. In a turbulent channel (Reynolds number 100 000, k-ω SST, stacks of five
//! layers under cells a twentieth of the channel's width high) the friction is, against the right one:
//!
//! | stack over cell | 0.3 % | 1 % | 3 % | 10 % | 20 % | no layers |
//! |---|---|---|---|---|---|---|
//! | friction | 0.27 | 0.44 | 0.79 | 1.01 | 1.03 | 1.01 |
//!
//! Without layers the wall's own law (wall functions, or the all-y⁺ treatment) sees the core cell and has it right. So a
//! stack lower than [`LOWEST`] of the cell over it goes, and the face it carried on its top becomes the
//! wall's. The wall stands off the surface there by the stack's height, as it does at the points that a bare face shares
//! with a stack ([`super`]): too little to see beside the cell over it.
//!
//! Only what the search made low goes. Where the plan itself asks for a stack this low (a first layer for y⁺ = 1 with few
//! layers over coarse cells) the stacks stay, and the mesher warns of the jump in size.

use super::{Handoff, LayerReport};
use crate::geom::{dot, norm, scale, sub};
use crate::optimise::transition::handoff::TARGET;
use crate::{MeshError, Patch, PolyMesh, Zone};

/// A stack lower than this share of the height of the cell over it is left out.
pub const LOWEST: f64 = 0.03;

/// The stack on one face of a wall.
struct Stack {
    /// The wall face it stands on.
    wall: usize,
    /// Its prisms, from the wall up.
    prisms: Vec<usize>,
    height: f64,
    /// How thick its last prism is.
    last: f64,
    /// The height of the cell over it: twice the way from the stack's top to that cell's centre.
    over: f64,
}

impl Stack {
    /// The `layers` cells on the wall face `wall`, one on top of the other. `None` where they are no prisms, or end at a boundary.
    fn on(m: &PolyMesh, wall: usize, layers: usize) -> Option<Stack> {
        let mut s = Stack { wall, prisms: Vec::with_capacity(layers), height: 0.0, last: 0.0, over: 0.0 };
        let (mut bottom, mut c) = (wall, m.owner()[wall]);
        for _ in 0..layers {
            s.prisms.push(c);
            // the top of a prism is the only face of it that shares no point with its bottom
            let mut apart = m.cell_faces(c).iter().copied().filter(|&f| m.face(f).iter().all(|p| !m.face(bottom).contains(p)));
            let top = apart.next()?;
            if apart.next().is_some() || m.face(top).len() != m.face(bottom).len() || top >= m.n_internal_faces() {
                return None;
            }
            let (next, up) = if m.owner()[top] == c { (m.neighbour()[top], 1.0) } else { (m.owner()[top], -1.0) };
            let area = m.face_areas()[top];
            let up = scale(area, up / norm(area));
            s.last = dot(up, sub(m.face_centres()[top], m.face_centres()[bottom]));
            s.height += s.last;
            s.over = 2.0 * dot(up, sub(m.cell_centres()[next], m.face_centres()[top]));
            (bottom, c) = (top, next);
        }
        (s.height > 0.0 && s.over > 0.0).then_some(s)
    }
}

/// `mesh` without the stacks on `patches` that the search left lower than [`LOWEST`] of the cell over them, and `r`, the report of
/// the layers, with them told ([`LayerReport::left_out`]). The mesh comes back as it is when there are none, and when it has
/// periodic pairs or interfaces (they are joined after the layers are made).
pub fn leave_out_lowest(mesh: PolyMesh, patches: &[String], r: &mut LayerReport) -> Result<PolyMesh, MeshError> {
    // one cell on a bare face of the wall could be a single layer or the core's
    if r.prism_cells == 0 || r.layers == 0 || (r.layers == 1 && r.unlayered_faces > 0) || mesh.coupled().is_some() {
        return Ok(mesh);
    }
    let low = |s: &Stack| s.height < LOWEST * s.over && s.height < 0.5 * r.thickness;
    let mut stands = vec![];
    // the patch that takes the place of each prism that goes
    let mut gone: Vec<Option<usize>> = vec![None; mesh.n_cells()];
    let mut n = 0;
    for (i, p) in mesh.patches().iter().enumerate().filter(|(_, p)| patches.contains(&p.name)) {
        for s in p.faces().filter_map(|f| Stack::on(&mesh, f, r.layers)) {
            if low(&s) {
                n += 1;
                s.prisms.iter().for_each(|&c| gone[c] = Some(i));
            } else {
                stands.push(s);
            }
        }
    }
    if n == 0 {
        return Ok(mesh);
    }
    let (left, face) = without(&mesh, &gone)?;
    r.prism_cells = r.prism_cells.saturating_sub(n * r.layers);
    r.unlayered_faces += n;
    r.left_out += n;
    // all of them were under half of the plan
    r.thin_faces = r.thin_faces.saturating_sub(n);
    let ratio = |s: &Stack| s.last / s.over;
    let worst = stands.iter().min_by(|a, b| ratio(a).total_cmp(&ratio(b)));
    if let Some(s) = worst.filter(|_| r.handoff.is_some()) {
        r.min_last_to_cell = ratio(s);
        r.handoff = Some(Handoff {
            columns: stands.len(),
            below_target: stands.iter().filter(|s| ratio(s) < TARGET).count(),
            min_ratio: ratio(s),
            worst_wall: face[s.wall].unwrap_or_default(),
            last_height: s.last,
            core_height: s.over,
        });
    } else {
        r.handoff = None;
    }
    Ok(left)
}

/// `m` without the cells that `gone` names a patch for: where such a cell met one that stays, the face between them is that patch's.
/// Also where each face of `m` is in it, `None` for those that went with the cells.
fn without(m: &PolyMesh, gone: &[Option<usize>]) -> Result<(PolyMesh, Vec<Option<usize>>), MeshError> {
    let (own, nb, ni) = (m.owner(), m.neighbour(), m.n_internal_faces());
    let mut n_cells = 0;
    let number: Vec<Option<usize>> = gone
        .iter()
        .map(|g| {
            n_cells += usize::from(g.is_none());
            g.is_none().then(|| n_cells - 1)
        })
        .collect();
    // the faces of the mesh to be, by their old numbers, with those that must be turned round to look out of the cell that is left
    let mut inner = vec![];
    let mut outer: Vec<Vec<(usize, bool)>> = m.patches().iter().map(|p| p.faces().filter(|&f| gone[own[f]].is_none()).map(|f| (f, false)).collect()).collect();
    for f in 0..ni {
        match (gone[own[f]], gone[nb[f]]) {
            (None, None) => inner.push(f),
            (None, Some(p)) => outer[p].push((f, false)),
            (Some(p), None) => outer[p].push((f, true)),
            _ => {}
        }
    }
    let mut point = vec![None; m.n_points()];
    let mut points = vec![];
    let mut renumbered = |f: usize| -> Vec<usize> {
        let new = m.face(f).iter().map(|&p| {
            *point[p].get_or_insert_with(|| {
                points.push(m.points()[p]);
                points.len() - 1
            })
        });
        new.collect()
    };
    let mut at = vec![None; m.n_faces()];
    let (mut faces, mut owner, mut neighbour) = (vec![], vec![], vec![]);
    let cell = |c: usize| number[c].ok_or_else(|| MeshError::Topology("a face of a cell that was left out is still there".into()));
    for f in inner {
        at[f] = Some(faces.len());
        faces.push(renumbered(f));
        owner.push(cell(own[f])?);
        neighbour.push(cell(nb[f])?);
    }
    let mut patches = vec![];
    for (p, on) in m.patches().iter().zip(outer) {
        patches.push(Patch { name: p.name.clone(), kind: p.kind, start: faces.len(), len: on.len() });
        for (f, turned) in on {
            at[f] = Some(faces.len());
            let mut points = renumbered(f);
            if turned {
                points.reverse();
            }
            faces.push(points);
            owner.push(cell(if turned { nb[f] } else { own[f] })?);
        }
    }
    let mut left = PolyMesh::new(points, faces, owner, neighbour, patches)?;
    let zones =
        |of: &[Zone], new: &[Option<usize>]| -> Vec<Zone> { of.iter().map(|z| Zone { name: z.name.clone(), items: z.items.iter().filter_map(|&i| new[i]).collect() }).collect() };
    left.cell_zones = zones(&m.cell_zones, &number);
    left.face_zones = zones(&m.face_zones, &at);
    Ok((left, at))
}

#[cfg(test)]
mod tests {
    use super::super::{add_layers, LayerSpec};
    use super::*;
    use crate::block::BlockMesh;
    use crate::optimise::transition::handoff::measure;
    use crate::quality::check;
    use crate::PatchKind;

    const WALL: usize = 4;

    /// Whether `a` and `b` are the same mesh.
    fn same(a: &PolyMesh, b: &PolyMesh) -> bool {
        let faces = |m: &PolyMesh| (0..m.n_faces()).flat_map(|f| m.face(f).to_vec()).collect::<Vec<_>>();
        a.points() == b.points() && faces(a) == faces(b) && (a.owner(), a.neighbour(), a.patches()) == (b.owner(), b.neighbour(), b.patches())
    }

    /// A box of 6 × 6 × 6 cells with four layers on its floor, 3.2 cm of a cell's 17. The stacks over the half with x below 0.5 are
    /// pressed to `share` of their height.
    fn floor(share: f64) -> (PolyMesh, LayerReport, Vec<String>) {
        let room = BlockMesh::new([6; 3], [0.0; 3], [1.0; 3]).side(WALL, "floor", PatchKind::Wall).build().unwrap();
        let names = vec!["floor".to_string()];
        let spec = LayerSpec::new(names.clone(), 4, 0.006, 1.2);
        let (mut m, mut r) = add_layers(&room, &spec).unwrap();
        let points = m.points().iter().map(|&[x, y, z]| if x < 0.51 && z <= 1.01 * r.thickness { [x, y, share * z] } else { [x, y, z] }).collect();
        m.set_points(points);
        // what the search says of stacks that it presses
        r.thin_faces = 18;
        r.handoff = measure(&m, &names, &r);
        assert_eq!((r.prism_cells, r.unlayered_faces, r.handoff.unwrap().columns), (36 * 4, 0, 36));
        (m, r, names)
    }

    #[test]
    fn the_lowest_stacks_go_and_the_others_stand_as_they_were() {
        let (mut m, mut r, names) = floor(0.02);
        m.cell_zones = vec![Zone { name: "all".into(), items: (0..m.n_cells()).collect() }];
        m.face_zones = vec![Zone { name: "floor".into(), items: m.patch("floor").unwrap().faces().collect() }];
        let (before, was) = (m.clone(), r.clone());
        let m = leave_out_lowest(m, &names, &mut r).unwrap();
        // the 3 × 6 stacks over the pressed half; those that lean on its edge are half as high as the plan
        assert_eq!((r.left_out, r.unlayered_faces, r.prism_cells, r.thin_faces), (18, 18, 18 * 4, 0), "{r:?}");
        assert_eq!(m.n_cells(), before.n_cells() - 18 * 4);
        let q = check(&m);
        assert!(q.ok() && q.max_open_ratio < 1e-12, "{q:?}");
        // the wall's faces are as many as before with the sides of the stacks that stand beside the bare half, and look out of the room
        let floor = m.patch("floor").unwrap();
        assert_eq!((floor.len, floor.kind), (36 + 6 * 4, PatchKind::Wall));
        let sum = floor.faces().fold([0.0; 3], |s, f| crate::geom::add(s, m.face_areas()[f]));
        assert!((sum[2] + 1.0).abs() < 1e-12, "{sum:?}");
        let others = |m: &PolyMesh| m.patches().iter().filter(|p| p.name != "floor").map(|p| (p.name.clone(), p.kind)).collect::<Vec<_>>();
        assert_eq!(others(&m), others(&before));
        // no point is left behind, and what the room lost is what the stacks filled
        let mut used = vec![false; m.n_points()];
        (0..m.n_faces()).for_each(|f| m.face(f).iter().for_each(|&p| used[p] = true));
        assert!(used.iter().all(|&u| u));
        let volumes = |m: &PolyMesh| {
            let mut v = m.cell_volumes().to_vec();
            v.sort_by(f64::total_cmp);
            v
        };
        let (old, new) = (volumes(&before), volumes(&m));
        assert!(old[18 * 4..].iter().zip(&new).all(|(a, b)| (a - b).abs() < 1e-15), "the cells that stay are the ones that were there");
        assert_eq!((m.cell_zones[0].items.len(), m.face_zones[0].items.len()), (m.n_cells(), 18));
        assert!(m.face_zones[0].items.iter().all(|&f| m.patch_of_face(f) == m.patches().iter().position(|p| p.name == "floor")));
        // the hand-over is that of the stacks that stand
        let (h, all) = (r.handoff.unwrap(), was.handoff.unwrap());
        assert_eq!((h.columns, all.columns), (18, 36));
        assert!(h.min_ratio > 5.0 * all.min_ratio && h.min_ratio == r.min_last_to_cell, "{h:?} after {all:?}");
        let c = m.owner()[h.worst_wall];
        assert!((h.last_height / h.core_height - h.min_ratio).abs() < 1e-15 && m.face_centres()[h.worst_wall][0] > 0.5 && m.cell_volumes()[c] > 0.0);
    }

    #[test]
    fn stacks_that_are_not_so_low_stay() {
        let (m, r, names) = floor(0.3);
        let mut after = r.clone();
        assert!(same(&leave_out_lowest(m.clone(), &names, &mut after).unwrap(), &m));
        assert_eq!(after, r);
    }

    #[test]
    fn a_plan_of_thin_layers_is_kept() {
        let room = BlockMesh::new([6; 3], [0.0; 3], [1.0; 3]).side(WALL, "floor", PatchKind::Wall).build().unwrap();
        let names = vec!["floor".to_string()];
        let (m, mut r) = add_layers(&room, &LayerSpec::new(names.clone(), 3, 1e-4, 1.2)).unwrap();
        assert!(r.thickness < LOWEST / 6.0 && r.thin_faces == 0, "{r:?}");
        let was = r.clone();
        assert!(same(&leave_out_lowest(m.clone(), &names, &mut r).unwrap(), &m));
        assert_eq!(r, was);
    }

    #[test]
    fn no_wall_is_taken_from_a_patch_that_was_not_named() {
        let (m, mut r, _) = floor(0.02);
        let was = r.clone();
        assert!(same(&leave_out_lowest(m.clone(), &["roof".to_string()], &mut r).unwrap(), &m));
        assert_eq!(r, was);
    }
}
