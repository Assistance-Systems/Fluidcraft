//! Part surface operations (STAR-CCM+: Parts > Surfaces > Rename, Split by Angle, Split
//! Non-Contiguous, Combine, and the lids that close a part for the flow inside it) and feature
//! curves (sharp edges of a part).
//!
//! A part keeps its operations as a list ([`SurfaceOp`]) that is replayed on the surface the
//! part's source makes, every time it is made. A re-import of the file therefore keeps the
//! renamed, split and combined surfaces, and so does everything that names them (boundaries,
//! bodies, reports, mesh surface controls). Operations name surfaces without the part's name
//! (`Surface`, `wing`), as [`crate::parts::Part::surface_names`] gives them.
//!
//! Triangle adjacency is found by welding vertices at the same position (the files give each
//! triangle its own copies of its corners) and mapping each edge to the triangles that share it.

use crate::geometry::{cross, dot, sub, V3};
use crate::parts::Surface;
use fluidcraft_mesh::shells::weld;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// The angle between the normals of neighbouring triangles above which "split by angle" cuts
/// (STAR-CCM+'s default).
pub const SPLIT_ANGLE_DEG: f64 = 89.0;
/// The angle above which an edge is a feature edge when the part's feature angle is automatic.
pub const FEATURE_ANGLE_DEG: f64 = 30.0;

fn split_angle() -> f64 {
    SPLIT_ANGLE_DEG
}

/// One operation on a part's surfaces. Names are the surface's, without the part's name.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "op")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SurfaceOp {
    /// Give a surface another name; onto the name of another surface, it joins that one.
    Rename { from: String, to: String },
    /// Cut a surface where neighbouring triangles' normals differ by more than `angle_deg`
    /// (89 when left out). The pieces are named `<surface>_1`, `<surface>_2`, … in the order of
    /// their first triangle.
    SplitByAngle {
        surface: String,
        #[serde(default = "split_angle")]
        angle_deg: f64,
    },
    /// Cut a surface into its pieces that touch each other by no edge ("Split Non-Contiguous").
    /// Named as split by angle names them.
    SplitApart { surface: String },
    /// Make the surfaces one, named `into` (it takes the place of the first of them).
    Combine { surfaces: Vec<String>, into: String },
    /// Put a flat lid on each opening of the part's hollows (the ends of a pipe, the ports of a
    /// tank), each a surface named `<name> 1`, `<name> 2`, … (`Opening` when left out), the
    /// openings of the largest hollow first, from low x to high x. What
    /// counts as an opening: [`fluidcraft_mesh::hollow`]. Flow inside the part comes in and goes
    /// out through the lids; flow around it sees a closed body.
    CloseOpenings {
        #[serde(default = "opening", skip_serializing_if = "is_opening")]
        name: String,
    },
}

fn opening() -> String {
    SurfaceOp::OPENING.into()
}

fn is_opening(name: &String) -> bool {
    *name == opening()
}

impl SurfaceOp {
    /// What the lids on openings are called unless you name them.
    pub const OPENING: &'static str = "Opening";

    /// Whether the operation names `surface`.
    pub fn names(&self, surface: &str) -> bool {
        match self {
            SurfaceOp::Rename { from, to } => from == surface || to == surface,
            SurfaceOp::SplitByAngle { surface: s, .. } | SurfaceOp::SplitApart { surface: s } => s == surface,
            SurfaceOp::Combine { surfaces, into } => into == surface || surfaces.iter().any(|s| s == surface),
            SurfaceOp::CloseOpenings { name } => surface.strip_prefix(name.as_str()).and_then(|n| n.strip_prefix(' ')).is_some_and(|n| n.parse::<usize>().is_ok()),
        }
    }

    /// Apply the operation to `s`, whose surfaces are named `<head>/<name>` (`head` is
    /// `Part/`). Returns the names (without the head) the operation made, or why it cannot be
    /// applied (a surface it names is not there).
    pub fn apply(&self, head: &str, s: &mut Surface) -> Result<Vec<String>, String> {
        let full = |n: &str| format!("{head}{n}");
        let find = |s: &Surface, n: &str| s.groups.iter().position(|g| *g == full(n)).ok_or_else(|| format!("there is no surface \"{n}\""));
        match self {
            SurfaceOp::Rename { from, to } => {
                let i = find(s, from)?;
                check_surface_name(to)?;
                if let Some(j) = s.groups.iter().position(|g| *g == full(to)).filter(|&j| j != i) {
                    merge(s, &[i.min(j), i.max(j)], full(to));
                } else {
                    s.groups[i] = full(to);
                }
                Ok(vec![to.clone()])
            }
            SurfaceOp::Combine { surfaces, into } => {
                check_surface_name(into)?;
                let mut idx = vec![];
                for n in surfaces {
                    let i = find(s, n)?;
                    if !idx.contains(&i) {
                        idx.push(i);
                    }
                }
                if idx.len() < 2 {
                    return Err("combine needs two or more surfaces".into());
                }
                if let Some(j) = s.groups.iter().position(|g| *g == full(into)).filter(|j| !idx.contains(j)) {
                    idx.push(j);
                }
                merge(s, &idx, full(into));
                Ok(vec![into.clone()])
            }
            SurfaceOp::SplitByAngle { surface, angle_deg } => split(head, s, &find(s, surface)?, surface, Some(*angle_deg)),
            SurfaceOp::SplitApart { surface } => split(head, s, &find(s, surface)?, surface, None),
            SurfaceOp::CloseOpenings { name } => {
                check_surface_name(name)?;
                if !s.sides.is_empty() {
                    return Err("its openings are closed already".into());
                }
                let found = fluidcraft_mesh::hollow::find(&s.tris);
                if found.hollows.is_empty() {
                    return Err(NO_HOLLOW.into());
                }
                let first = s.groups.len();
                // a number whose name a surface has already is passed over
                let free: Vec<String> = (1..).map(|k| format!("{name} {k}")).filter(|n| !s.groups.contains(&full(n))).take(found.hollows.iter().map(|h| h.openings.len()).sum()).collect();
                s.close(&found, |k| full(&free[k - 1]));
                Ok(s.groups[first..].iter().map(|g| g[head.len()..].to_string()).collect())
            }
        }
    }
}

/// Why a part has nothing to close.
const NO_HOLLOW: &str = "it has no hollow: an opening is a hole in a flat face (the end of a pipe, the face of a flange) or the free edge of a sheet. A hole through a curved wall is closed in the CAD program. A part that is the fluid itself needs no lids";

/// A surface name: not empty, no `*` (a pattern's wildcard), no spaces around.
pub fn check_surface_name(n: &str) -> Result<(), String> {
    if n.trim().is_empty() || n.trim() != n {
        return Err("a surface needs a name without spaces at its ends".into());
    }
    if n.contains('*') {
        return Err("a surface name cannot hold *".into());
    }
    Ok(())
}

/// Make the groups `idx` one group `name`, at the place of the first of them.
fn merge(s: &mut Surface, idx: &[usize], name: String) {
    let keep = idx[0];
    for g in s.tri_group.iter_mut() {
        if idx.contains(&(*g as usize)) {
            *g = keep as u32;
        }
    }
    s.groups[keep] = name;
    drop_empty(s);
}

/// Remove groups without triangles, keeping the order of the others.
fn drop_empty(s: &mut Surface) {
    let sizes = s.group_sizes();
    let mut new = vec![0u32; sizes.len()];
    let mut groups = vec![];
    for (i, g) in s.groups.iter().enumerate() {
        if sizes[i] > 0 {
            new[i] = groups.len() as u32;
            groups.push(g.clone());
        }
    }
    s.groups = groups;
    for g in s.tri_group.iter_mut() {
        *g = new[*g as usize];
    }
}

/// Cut group `gi` (named `name` without the head) into its pieces; its pieces' groups replace it.
fn split(head: &str, s: &mut Surface, gi: &usize, name: &str, angle: Option<f64>) -> Result<Vec<String>, String> {
    let gi = *gi;
    let members: Vec<usize> = (0..s.tris.len()).filter(|&t| s.tri_group[t] as usize == gi).collect();
    let pieces = pieces_of(&s.tris, &members, angle);
    if pieces.len() < 2 {
        return Ok(vec![name.to_string()]);
    }
    // names of the others, so a piece never takes one
    let mut taken: Vec<String> = s.groups.iter().enumerate().filter(|(i, _)| *i != gi).map(|(_, g)| g.clone()).collect();
    let mut names = vec![];
    for k in 1..=pieces.len() {
        let mut n = format!("{name}_{k}");
        while taken.contains(&format!("{head}{n}")) {
            n.push('_');
        }
        taken.push(format!("{head}{n}"));
        names.push(n);
    }
    // the first piece keeps the group's place; the others follow it
    let base = s.groups.len() as u32;
    s.groups[gi] = format!("{head}{}", names[0]);
    for (k, piece) in pieces.iter().enumerate().skip(1) {
        s.groups.push(format!("{head}{}", names[k]));
        for &t in piece {
            s.tri_group[t] = base + (k as u32 - 1);
        }
    }
    // put the new groups right after the old one
    let order: Vec<usize> = {
        let n = s.groups.len();
        let mut o: Vec<usize> = (0..base as usize).collect();
        let at = o.iter().position(|&x| x == gi).unwrap_or(0);
        o.splice(at + 1..at + 1, base as usize..n);
        o
    };
    let mut pos = vec![0u32; order.len()];
    for (new, &old) in order.iter().enumerate() {
        pos[old] = new as u32;
    }
    s.groups = order.iter().map(|&i| s.groups[i].clone()).collect();
    for g in s.tri_group.iter_mut() {
        *g = pos[*g as usize];
    }
    Ok(names)
}

/// Triangle adjacency of an STL-like soup: for each edge (a pair of welded corners, low first),
/// the triangles that have it.
pub fn edge_map(tris: &[[V3; 3]]) -> HashMap<(u32, u32), Vec<u32>> {
    let w = weld(tris);
    let mut m: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    for (t, c) in w.iter().enumerate() {
        for e in 0..3 {
            let (a, b) = (c[e], c[(e + 1) % 3]);
            if a != b {
                m.entry((a.min(b), a.max(b))).or_default().push(t as u32);
            }
        }
    }
    m
}

/// How closed a surface is: edges (between welded corners) that only one triangle has (open),
/// and edges that three or more have (non-manifold). A closed solid has none of either. One pass
/// over the triangles with one hash map, so it costs about what the weld does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub struct Closure {
    pub open_edges: usize,
    pub non_manifold_edges: usize,
}

impl Closure {
    /// The one line that says it, for the import dialog and messages.
    pub fn line(&self) -> String {
        match (self.open_edges, self.non_manifold_edges) {
            (0, 0) => "Surface is closed".to_string(),
            (n, 0) => format!("Surface has {n} open edges: the mesher may leak. Repair it in your CAD program or mesh tool first."),
            (n, m) => format!("Surface has {n} open edges and {m} edges shared by three or more triangles: the mesher may leak. Repair it in your CAD program or mesh tool first."),
        }
    }
}

/// Count the open and non-manifold edges of a triangle soup (corners at the same position are one).
pub fn closure(tris: &[[V3; 3]]) -> Closure {
    let mut count: HashMap<(u32, u32), u32> = HashMap::with_capacity(tris.len() * 3 / 2);
    for c in weld(tris) {
        for e in 0..3 {
            let (a, b) = (c[e], c[(e + 1) % 3]);
            if a != b {
                *count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
    }
    Closure {
        open_edges: count.values().filter(|&&n| n == 1).count(),
        non_manifold_edges: count.values().filter(|&&n| n >= 3).count(),
    }
}

fn unit_normal(t: &[V3; 3]) -> Option<V3> {
    let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
    let l = dot(n, n).sqrt();
    (l > 0.0 && l.is_finite()).then(|| [n[0] / l, n[1] / l, n[2] / l])
}

/// The angle in degrees between the normals of two triangles (0 for one without an area).
fn angle_between(a: &[V3; 3], b: &[V3; 3]) -> f64 {
    match (unit_normal(a), unit_normal(b)) {
        (Some(x), Some(y)) => dot(x, y).clamp(-1.0, 1.0).acos().to_degrees(),
        _ => 0.0,
    }
}

/// The piece each triangle belongs to, as the number of its first triangle: those joined by an edge
/// that two of them share, and with `angle` also by a bend of at most that many degrees.
fn piece_of_each(tris: &[[V3; 3]], angle: Option<f64>) -> Vec<usize> {
    let mut parent: Vec<usize> = (0..tris.len()).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    for ts in edge_map(tris).values() {
        for pair in ts.windows(2) {
            let (a, b) = (pair[0] as usize, pair[1] as usize);
            if angle.is_none_or(|lim| angle_between(&tris[a], &tris[b]) <= lim) {
                let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
                if ra != rb {
                    parent[ra.max(rb)] = ra.min(rb);
                }
            }
        }
    }
    (0..tris.len()).map(|i| root(&mut parent, i)).collect()
}

/// The pieces of the triangles `members` (indices into `tris`) that are joined by an edge shared
/// by two of them, and with `angle` also by a bend of at most that many degrees. Each piece
/// lists its triangles in order; the pieces are in the order of their first triangle.
pub fn pieces_of(tris: &[[V3; 3]], members: &[usize], angle: Option<f64>) -> Vec<Vec<usize>> {
    let sub_tris: Vec<[V3; 3]> = members.iter().map(|&t| tris[t]).collect();
    let mut at: HashMap<usize, usize> = HashMap::new();
    let mut out: Vec<Vec<usize>> = vec![];
    for (i, first) in piece_of_each(&sub_tris, angle).into_iter().enumerate() {
        let k = *at.entry(first).or_insert_with(|| {
            out.push(vec![]);
            out.len() - 1
        });
        out[k].push(members[i]);
    }
    out
}

/// How many pieces `tris` are in that share no edge with one another: the houses of a street in
/// one file, a car's wheels beside its body.
pub fn pieces_apart(tris: &[[V3; 3]]) -> usize {
    piece_of_each(tris, None).iter().enumerate().filter(|(i, first)| i == *first).count()
}

/// How many pieces split by angle (or, without an angle, split apart) would make of the surface
/// `name` (without the part's name): its Preview.
pub fn split_count(head: &str, s: &Surface, name: &str, angle: Option<f64>) -> Result<usize, String> {
    let gi = s.groups.iter().position(|g| *g == format!("{head}{name}")).ok_or_else(|| format!("there is no surface \"{name}\""))?;
    let members: Vec<usize> = (0..s.tris.len()).filter(|&t| s.tri_group[t] as usize == gi).collect();
    Ok(pieces_of(&s.tris, &members, angle).len())
}

/// Replay `ops` on `s`; those that cannot be applied (a file that no longer has the surface they
/// name) are left out, and their reasons returned.
pub fn apply_all(ops: &[SurfaceOp], head: &str, s: &mut Surface) -> Vec<String> {
    ops.iter().filter_map(|op| op.apply(head, s).err()).collect()
}

/// The part's feature curves: its edges where neighbouring triangles' normals differ by more than
/// `angle_deg`, and its open edges (one triangle only, or three or more), chained into
/// polylines at their ends and at corners where more than two meet.
pub fn feature_curves(s: &Surface, angle_deg: f64) -> Vec<Vec<V3>> {
    let w = weld(&s.tris);
    let mut point: HashMap<u32, V3> = HashMap::new();
    for (t, c) in w.iter().enumerate() {
        for k in 0..3 {
            point.entry(c[k]).or_insert(s.tris[t][k]);
        }
    }
    let mut edges: Vec<(u32, u32)> = edge_map(&s.tris)
        .into_iter()
        .filter(|(_, ts)| match ts.as_slice() {
            [a, b] => angle_between(&s.tris[*a as usize], &s.tris[*b as usize]) > angle_deg,
            _ => true,
        })
        .map(|(e, _)| e)
        .collect();
    edges.sort_unstable();
    let mut at: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, (a, b)) in edges.iter().enumerate() {
        at.entry(*a).or_default().push(i);
        at.entry(*b).or_default().push(i);
    }
    let mut used = vec![false; edges.len()];
    let mut curves = vec![];
    // start at ends and corners first, then close the loops that are left
    let mut starts: Vec<u32> = at.iter().filter(|(_, v)| v.len() != 2).map(|(k, _)| *k).collect();
    starts.sort_unstable();
    let mut loops: Vec<u32> = at.keys().copied().collect();
    loops.sort_unstable();
    starts.extend(loops);
    for start in starts {
        for &e0 in &at[&start] {
            if used[e0] {
                continue;
            }
            let mut curve = vec![point[&start]];
            let (mut here, mut e) = (start, e0);
            loop {
                used[e] = true;
                let (a, b) = edges[e];
                here = if a == here { b } else { a };
                curve.push(point[&here]);
                let next = &at[&here];
                match next.as_slice() {
                    [x, y] => match [*x, *y].into_iter().find(|&n| !used[n]) {
                        Some(n) => e = n,
                        None => break,
                    },
                    _ => break,
                }
            }
            curves.push(curve);
        }
    }
    curves
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A unit cube's twelve triangles as one surface "P/all", each corner its own copy.
    fn cube() -> Surface {
        let mut s = Surface { groups: vec!["P/all".into()], ..Default::default() };
        let q = |a: V3, b: V3, c: V3, d: V3| [[a, b, c], [a, c, d]];
        let faces = [
            q([0., 0., 0.], [0., 1., 0.], [1., 1., 0.], [1., 0., 0.]),
            q([0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]),
            q([0., 0., 0.], [1., 0., 0.], [1., 0., 1.], [0., 0., 1.]),
            q([0., 1., 0.], [0., 1., 1.], [1., 1., 1.], [1., 1., 0.]),
            q([0., 0., 0.], [0., 0., 1.], [0., 1., 1.], [0., 1., 0.]),
            q([1., 0., 0.], [1., 1., 0.], [1., 1., 1.], [1., 0., 1.]),
        ];
        for f in faces {
            for t in f {
                s.tris.push(t);
                s.tri_group.push(0);
            }
        }
        s
    }

    #[test]
    fn a_closed_cube_has_no_open_edges_and_one_face_less_has_four() {
        let mut s = cube();
        assert_eq!(closure(&s.tris), Closure::default());
        assert_eq!(closure(&s.tris).line(), "Surface is closed");
        s.tris.truncate(10); // the last face's two triangles removed
        let c = closure(&s.tris);
        assert_eq!((c.open_edges, c.non_manifold_edges), (4, 0));
        assert!(c.line().starts_with("Surface has 4 open edges: the mesher may leak."), "{}", c.line());
        // a third triangle on an edge is non-manifold
        let mut t = cube().tris;
        t.push([[0., 0., 0.], [1., 0., 0.], [0.5, -1., 0.5]]);
        assert_eq!(closure(&t).non_manifold_edges, 1);
    }

    #[test]
    fn a_cube_splits_by_angle_into_its_six_faces_and_a_flat_square_stays_whole() {
        let mut s = cube();
        let n = SurfaceOp::SplitByAngle { surface: "all".into(), angle_deg: 89.0 }.apply("P/", &mut s).unwrap();
        assert_eq!(n, ["all_1", "all_2", "all_3", "all_4", "all_5", "all_6"]);
        assert_eq!(s.group_sizes(), [2; 6]);
        assert_eq!(split_count("P/", &cube(), "all", Some(89.0)).unwrap(), 6);
        assert_eq!(split_count("P/", &cube(), "all", Some(91.0)).unwrap(), 1, "a corner of 90 degrees does not cut at 91");
        assert_eq!(split_count("P/", &cube(), "all", None).unwrap(), 1, "it is one piece");
    }

    #[test]
    fn split_apart_separates_what_touches_by_no_edge() {
        let mut s = cube();
        // a second, far cube in the same surface
        let c = cube();
        for (t, g) in c.tris.iter().zip(&c.tri_group) {
            s.tris.push(t.map(|v| [v[0] + 5.0, v[1], v[2]]));
            s.tri_group.push(*g);
        }
        let n = SurfaceOp::SplitApart { surface: "all".into() }.apply("P/", &mut s).unwrap();
        assert_eq!(n, ["all_1", "all_2"]);
        assert_eq!(s.group_sizes(), [12, 12]);
        assert_eq!((pieces_apart(&s.tris), pieces_apart(&c.tris), pieces_apart(&[])), (2, 1, 0));
        // a file whose triangles are not joined has a piece for each
        let loose: Vec<[V3; 3]> = (0..1000).map(|i| [[0.0, 0.0, i as f64], [1.0, 0.0, i as f64], [0.0, 1.0, i as f64]]).collect();
        assert_eq!((pieces_apart(&loose), pieces_of(&loose, &(0..1000).collect::<Vec<_>>(), None).len()), (1000, 1000));
    }

    #[test]
    fn rename_and_combine_keep_order_and_merge_into_an_existing_name() {
        let mut s = cube();
        SurfaceOp::SplitByAngle { surface: "all".into(), angle_deg: 89.0 }.apply("P/", &mut s).unwrap();
        SurfaceOp::Rename { from: "all_2".into(), to: "top".into() }.apply("P/", &mut s).unwrap();
        assert_eq!(s.groups[1], "P/top");
        SurfaceOp::Combine { surfaces: vec!["all_3".into(), "all_4".into()], into: "sides".into() }.apply("P/", &mut s).unwrap();
        assert_eq!(s.groups, ["P/all_1", "P/top", "P/sides", "P/all_5", "P/all_6"]);
        assert_eq!(s.group_sizes(), [2, 2, 4, 2, 2]);
        SurfaceOp::Rename { from: "all_6".into(), to: "top".into() }.apply("P/", &mut s).unwrap();
        assert_eq!(s.group_sizes(), [2, 4, 4, 2]);
        assert!(SurfaceOp::Rename { from: "nope".into(), to: "x".into() }.apply("P/", &mut s).is_err());
    }

    #[test]
    fn feature_curves_of_a_cube_are_its_twelve_edges_and_none_for_a_loose_angle() {
        let s = cube();
        let c = feature_curves(&s, 30.0);
        let segments: usize = c.iter().map(|p| p.len() - 1).sum();
        assert_eq!(segments, 12, "{c:?}");
        assert!(feature_curves(&s, 100.0).is_empty());
    }

    #[test]
    fn the_operations_round_trip_through_json_with_the_default_angle() {
        let op: SurfaceOp = serde_json::from_str(r#"{"op":"split_by_angle","surface":"a"}"#).unwrap();
        assert_eq!(op, SurfaceOp::SplitByAngle { surface: "a".into(), angle_deg: 89.0 });
        let back: SurfaceOp = serde_json::from_value(serde_json::to_value(&op).unwrap()).unwrap();
        assert_eq!(back, op);
    }
}
