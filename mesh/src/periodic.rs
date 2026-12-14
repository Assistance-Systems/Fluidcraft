// SPDX-License-Identifier: AGPL-3.0-or-later
//! Periodic pairs: two boundary surfaces of a mesh joined face by face across a period.
//!
//! A periodic pair says that the flow leaving through side A comes back in through side B
//! ("Periodic interface" in STAR-CCM+, "Periodic boundary" in Fluent): a channel or pipe much
//! longer than its cross-section, the space between two blades of a row (rotational), one hill
//! of a row of hills. [`couple`] matches every face of side A with the face of side B that it
//! lands on when moved by the period, a translation or a rotation about an axis, and replaces
//! each matched pair by one internal face between their two cells: the owner on one side, the
//! neighbour across the period ([`crate::coupled`]). The operators then treat it like any other
//! internal face, with the distance between the two cells and the interpolation weights taken
//! across the period.
//!
//! The period is found from the geometry when it is not given: the translation is the distance
//! between the area-weighted centroids of the two sides, and the angle of a rotation is the
//! angle between the two centroids about the axis. Sides that do not match face by face (a
//! different number of faces, or a face of A that lands on no face of B) give an error that
//! names the pair, the face and what to change.

use crate::coupled::{assemble, NewFace, Rigid};
use crate::geom::{add, cross, dot, norm, scale, sub, V3};
use crate::{MeshError, PolyMesh};
use std::collections::HashMap;

/// How side A maps onto side B.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PeriodicKind {
    /// A translation; `offset` (m, from side A to side B) is found from the geometry when
    /// `None`.
    Translation { offset: Option<V3> },
    /// A rotation about the line through `origin` along `axis`; `angle` (radians, right-hand
    /// rule about `axis`, from side A to side B) is found from the geometry when `None`.
    Rotation { axis: V3, origin: V3, angle: Option<f64> },
}

/// One periodic pair to join.
#[derive(Clone, Debug, PartialEq)]
pub struct PeriodicSpec {
    pub name: String,
    /// Patch names of side A.
    pub side_a: Vec<String>,
    /// Patch names of side B.
    pub side_b: Vec<String>,
    pub kind: PeriodicKind,
}

/// What joining one pair found.
#[derive(Clone, Debug, PartialEq)]
pub struct PairReport {
    pub name: String,
    /// The transform from side A to side B.
    pub transform: Rigid,
    /// Whether the transform was found from the geometry.
    pub detected: bool,
    /// Matched face pairs.
    pub faces: usize,
    /// Area of side A, m².
    pub area: f64,
    /// Largest distance between a face centre of A moved across and its partner's centre,
    /// relative to the face's size (√area).
    pub mismatch: f64,
    /// New internal faces of the pair in the joined mesh, with +1 where the face kept side A's
    /// geometry (its area vector points out of the domain at side A, into side B's cell across
    /// the period) and −1 where it kept side B's (pointing out at side B, into side A's cell).
    /// The flow into the domain through side A is Σ −sign·F (see [`flow_through`]).
    pub new_faces: Vec<(usize, f64)>,
}

impl PairReport {
    /// The translation from side A to side B (zero for a rotation).
    pub fn offset(&self) -> V3 {
        if self.transform.is_translation() {
            self.transform.t
        } else {
            [0.0; 3]
        }
    }
}

/// Volume flow (m³/s) that enters the domain through side A of a joined pair, i.e. that
/// crosses the pair from side B into side A's cells, from the face fluxes (positive out of
/// each face's owner) of the joined mesh.
pub fn flow_through(pair: &PairReport, flux: &[f64]) -> f64 {
    pair.new_faces.iter().map(|&(f, s)| -s * flux[f]).sum()
}

/// A mesh with its periodic pairs joined.
#[derive(Clone, Debug)]
pub struct Joined {
    pub mesh: PolyMesh,
    pub pairs: Vec<PairReport>,
    /// The new index of every face of the old mesh: paired boundary faces map to the internal
    /// face that replaced them.
    pub old_face: Vec<usize>,
}

/// Relative distance (of the face size) within which a face of A moved across must land on a
/// face centre of B.
pub const MATCH_TOLERANCE: f64 = 0.01;

fn err(pair: &str, msg: String) -> MeshError {
    MeshError::Topology(format!("periodic pair {pair}: {msg}"))
}

fn fmt(v: V3) -> String {
    format!("({:.4}, {:.4}, {:.4})", v[0], v[1], v[2])
}

/// Faces of the named patches, and the patch indices.
fn side_faces(mesh: &PolyMesh, pair: &str, names: &[String], side: &str) -> Result<(Vec<usize>, Vec<usize>), MeshError> {
    if names.is_empty() {
        return Err(err(pair, format!("side {side} names no surface: pick the surfaces of side {side}")));
    }
    let mut faces = Vec::new();
    let mut patches = Vec::new();
    for n in names {
        let k = mesh.patches().iter().position(|p| &p.name == n).ok_or_else(|| {
            let have: Vec<&str> = mesh.patches().iter().map(|p| p.name.as_str()).collect();
            err(pair, format!("the mesh has no surface \"{n}\" (side {side}); it has {}", have.join(", ")))
        })?;
        patches.push(k);
        faces.extend(mesh.patches()[k].faces());
    }
    Ok((faces, patches))
}

/// Area-weighted centroid and total area of some faces.
fn centroid(mesh: &PolyMesh, faces: &[usize]) -> (V3, f64) {
    let (fc, fa) = (mesh.face_centres(), mesh.face_areas());
    let mut c = [0.0; 3];
    let mut a = 0.0;
    for &f in faces {
        let w = norm(fa[f]);
        c = add(c, scale(fc[f], w));
        a += w;
    }
    (scale(c, 1.0 / a.max(1e-300)), a)
}

/// The transform of a pair, given or found from the two sides' centroids.
fn transform(mesh: &PolyMesh, spec: &PeriodicSpec, a: &[usize], b: &[usize]) -> Result<(Rigid, bool), MeshError> {
    let (ca, _) = centroid(mesh, a);
    let (cb, _) = centroid(mesh, b);
    match spec.kind {
        PeriodicKind::Translation { offset: Some(t) } => Ok((Rigid::translation(t), false)),
        PeriodicKind::Translation { offset: None } => Ok((Rigid::translation(sub(cb, ca)), true)),
        PeriodicKind::Rotation { axis, origin, angle } => {
            let l = norm(axis);
            if !l.is_finite() || l <= 0.0 {
                return Err(err(&spec.name, "the rotation axis is zero: give the axis direction".into()));
            }
            let k = scale(axis, 1.0 / l);
            match angle {
                Some(t) => Ok((Rigid::rotation(k, origin, t), false)),
                None => {
                    let flat = |c: V3| {
                        let d = sub(c, origin);
                        sub(d, scale(k, dot(d, k)))
                    };
                    let (pa, pb) = (flat(ca), flat(cb));
                    let size = norm(sub(cb, ca)).max(norm(sub(ca, origin)));
                    if norm(pa) <= 1e-9 * size || norm(pb) <= 1e-9 * size {
                        return Err(err(&spec.name, "a side's centre lies on the rotation axis, so the angle cannot be found from the geometry: give the angle".into()));
                    }
                    let t = dot(cross(pa, pb), k).atan2(dot(pa, pb));
                    Ok((Rigid::rotation(k, origin, t), true))
                }
            }
        }
    }
}

/// Join the periodic pairs `specs` of `mesh`: each matched face pair becomes one internal face
/// between its two cells, and the pairs' patches are removed.
pub fn couple(mesh: &PolyMesh, specs: &[PeriodicSpec]) -> Result<Joined, MeshError> {
    let (fc, fa) = (mesh.face_centres(), mesh.face_areas());
    let own = mesh.owner();
    let mut removed: Vec<usize> = Vec::new();
    let mut transforms = Vec::new();
    let mut faces = Vec::new();
    let mut reports = Vec::new();
    // (pair, face of A, face of B, which side's geometry the new face keeps)
    let mut origin: Vec<(usize, usize, usize, f64)> = Vec::new();
    for (si, spec) in specs.iter().enumerate() {
        let (a, pa) = side_faces(mesh, &spec.name, &spec.side_a, "A")?;
        let (b, pb) = side_faces(mesh, &spec.name, &spec.side_b, "B")?;
        for k in pa.iter().chain(&pb) {
            if removed.contains(k) || pa.iter().filter(|x| *x == k).count() + pb.iter().filter(|x| *x == k).count() > 1 {
                return Err(err(&spec.name, format!("surface \"{}\" is used twice; each surface can be on one side of one pair only", mesh.patches()[*k].name)));
            }
        }
        removed.extend(&pa);
        removed.extend(&pb);
        if a.len() != b.len() {
            return Err(err(
                &spec.name,
                format!("side A has {} faces and side B {}; the two sides must be meshed as copies of each other (the same faces, moved by the period)", a.len(), b.len()),
            ));
        }
        let (t, detected) = transform(mesh, spec, &a, &b)?;
        // bucket B's face centres on a grid of the largest face size
        let size = |f: usize| norm(fa[f]).sqrt();
        let h = b.iter().map(|&f| size(f)).fold(0.0, f64::max).max(1e-300);
        let key = |x: V3| [0, 1, 2].map(|i| (x[i] / h).floor() as i64);
        let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
        for &f in &b {
            grid.entry(key(fc[f])).or_default().push(f);
        }
        let mut taken: HashMap<usize, usize> = HashMap::new();
        let mut mismatch: f64 = 0.0;
        let mut misses = Vec::new();
        let mut pairs = Vec::with_capacity(a.len());
        for &fa_ in &a {
            let x = t.apply(fc[fa_]);
            let k = key(x);
            let mut best: Option<(usize, f64)> = None;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(list) = grid.get(&[k[0] + dx, k[1] + dy, k[2] + dz]) {
                            for &fb in list {
                                let d = norm(sub(fc[fb], x));
                                if best.is_none_or(|(_, bd)| d < bd) {
                                    best = Some((fb, d));
                                }
                            }
                        }
                    }
                }
            }
            match best {
                Some((fb, d)) if d <= MATCH_TOLERANCE * size(fa_) => {
                    // moved across, A's outward normal must be the opposite of B's
                    let turned = t.rotate(fa[fa_]);
                    if norm(add(turned, fa[fb])) > MATCH_TOLERANCE * norm(fa[fb]) {
                        return Err(err(
                            &spec.name,
                            format!(
                                "the face at {} lands on the face at {} but they differ in size or direction (areas {:.4e} and {:.4e} m²); the two sides must be copies of each other",
                                fmt(fc[fa_]),
                                fmt(fc[fb]),
                                norm(fa[fa_]),
                                norm(fa[fb])
                            ),
                        ));
                    }
                    if let Some(other) = taken.insert(fb, fa_) {
                        return Err(err(&spec.name, format!("the faces at {} and {} both land on the face at {}", fmt(fc[other]), fmt(fc[fa_]), fmt(fc[fb]))));
                    }
                    mismatch = mismatch.max(d / size(fa_));
                    pairs.push((fa_, fb));
                }
                _ => misses.push((fa_, x)),
            }
        }
        if !misses.is_empty() {
            let shown: Vec<String> = misses.iter().take(3).map(|(f, x)| format!("{} (lands at {})", fmt(fc[*f]), fmt(*x))).collect();
            let what = if t.is_translation() { format!("moved by {}", fmt(t.t)) } else { format!("turned by {:.4}°", t.angle().to_degrees()) };
            let hint = if detected { "the period was found from the geometry; if it is wrong, give the offset or the angle" } else { "check the offset or angle you gave" };
            return Err(err(
                &spec.name,
                format!(
                    "{} of {} faces of side A, {what}, land on no face of side B: {}; {hint}, or mesh the two sides as copies of each other",
                    misses.len(),
                    a.len(),
                    shown.join(", ")
                ),
            ));
        }
        let ti = transforms.len();
        transforms.push(t);
        transforms.push(t.inverse());
        for &(x, y) in &pairs {
            let (ca, cb) = (own[x], own[y]);
            if ca == cb {
                return Err(err(&spec.name, format!("cell {ca} touches both sides (at {}); a periodic direction needs at least two cells across it", fmt(fc[x]))));
            }
            // the face keeps the geometry of the side whose cell has the lower number
            if ca < cb {
                faces.push(NewFace { points: mesh.face(x).to_vec(), owner: ca, neighbour: cb, transform: ti, seen: None });
                origin.push((si, x, y, 1.0));
            } else {
                faces.push(NewFace { points: mesh.face(y).to_vec(), owner: cb, neighbour: ca, transform: ti + 1, seen: None });
                origin.push((si, x, y, -1.0));
            }
        }
        let (_, area) = centroid(mesh, &a);
        reports.push(PairReport { name: spec.name.clone(), transform: t, detected, faces: pairs.len(), area, mismatch, new_faces: vec![] });
    }
    let built = assemble(mesh, &removed, vec![], transforms, faces)?;
    let mut old_face: Vec<usize> = built.old_face.iter().map(|f| f.unwrap_or(usize::MAX)).collect();
    for (k, &(si, x, y, sign)) in origin.iter().enumerate() {
        let nf = built.new_face[k];
        old_face[x] = nf;
        old_face[y] = nf;
        reports[si].new_faces.push((nf, sign));
    }
    Ok(Joined { mesh: built.mesh, pairs: reports, old_face })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;
    use crate::PatchKind;

    fn channel(nx: usize) -> PolyMesh {
        BlockMesh::new([nx, 3, 2], [0.0, 0.0, 0.0], [2.0, 1.0, 0.5])
            .side(0, "in", PatchKind::Patch)
            .side(1, "out", PatchKind::Patch)
            .side(2, "walls", PatchKind::Wall)
            .side(3, "walls", PatchKind::Wall)
            .distort(0.0)
            .build()
            .unwrap()
    }

    fn spec(kind: PeriodicKind) -> PeriodicSpec {
        PeriodicSpec { name: "x".into(), side_a: vec!["in".into()], side_b: vec!["out".into()], kind }
    }

    #[test]
    fn a_translational_pair_becomes_internal_faces_with_closed_cells() {
        let m = channel(4);
        let j = couple(&m, &[spec(PeriodicKind::Translation { offset: None })]).unwrap();
        let p = &j.pairs[0];
        assert!(p.detected && p.faces == 6 && p.mismatch < 1e-12);
        assert!(norm(sub(p.offset(), [2.0, 0.0, 0.0])) < 1e-12);
        assert_eq!(j.mesh.n_internal_faces(), m.n_internal_faces() + 6);
        assert!(j.mesh.patch("in").is_none() && j.mesh.patch("out").is_none());
        // the cells keep their volumes and centres: each sees its own side
        for c in 0..m.n_cells() {
            assert!((j.mesh.cell_volumes()[c] - m.cell_volumes()[c]).abs() < 1e-14);
            assert!(norm(sub(j.mesh.cell_centres()[c], m.cell_centres()[c])) < 1e-14);
        }
        // the neighbour across the period is one cell length away
        for &(f, _) in &p.new_faces {
            let d = sub(j.mesh.neighbour_centre(f), j.mesh.cell_centres()[j.mesh.owner()[f]]);
            assert!((norm(d) - 0.5).abs() < 1e-12, "{d:?}");
        }
        // internal faces stay sorted by owner, then neighbour
        let (o, n) = (j.mesh.owner(), j.mesh.neighbour());
        assert!((1..n.len()).all(|f| (o[f - 1], n[f - 1]) <= (o[f], n[f])));
        // a uniform flux along x crosses the pair once per face
        let flux: Vec<f64> = (0..j.mesh.n_faces()).map(|f| j.mesh.face_areas()[f][0]).collect();
        assert!((flow_through(p, &flux) - 0.5).abs() < 1e-12);
        // every old face maps somewhere
        assert!(j.old_face.iter().all(|&f| f < j.mesh.n_faces()));
    }

    #[test]
    fn mismatched_sides_give_a_clear_error() {
        let m = channel(4);
        let e = couple(&m, &[spec(PeriodicKind::Translation { offset: Some([1.5, 0.0, 0.0]) })]).unwrap_err().to_string();
        assert!(e.contains("land on no face of side B") && e.contains("check the offset"), "{e}");
        let e = couple(&m, &[PeriodicSpec { side_b: vec!["walls".into()], ..spec(PeriodicKind::Translation { offset: None }) }]).unwrap_err().to_string();
        assert!(e.contains("side A has 6 faces and side B 16"), "{e}");
        let e = couple(&m, &[PeriodicSpec { side_b: vec!["nope".into()], ..spec(PeriodicKind::Translation { offset: None }) }]).unwrap_err().to_string();
        assert!(e.contains("no surface \"nope\""), "{e}");
        // one cell across: the cell would be its own neighbour
        let e = couple(&channel(1), &[spec(PeriodicKind::Translation { offset: None })]).unwrap_err().to_string();
        assert!(e.contains("at least two cells"), "{e}");
    }

    /// An annular sector of 60° about z: rotational pair between θ = 0 and θ = 60°.
    pub(crate) fn sector(nr: usize, nt: usize, angle_deg: f64) -> PolyMesh {
        let m = BlockMesh::new([nr, nt, 1], [1.0, 0.0, 0.0], [2.0, 1.0, 0.2])
            .side(0, "inner", PatchKind::Wall)
            .side(1, "outer", PatchKind::Wall)
            .side(2, "theta0", PatchKind::Patch)
            .side(3, "theta1", PatchKind::Patch)
            .side(4, "frontAndBack", PatchKind::Empty)
            .side(5, "frontAndBack", PatchKind::Empty)
            .build()
            .unwrap();
        let a = angle_deg.to_radians();
        let pts = m
            .points()
            .iter()
            .map(|p| {
                let (r, t) = (p[0], p[1] * a);
                [r * t.cos(), r * t.sin(), p[2]]
            })
            .collect();
        let mut m = m;
        m.set_points(pts);
        m
    }

    #[test]
    fn a_rotational_pair_finds_its_angle_and_keeps_the_cells() {
        let m = sector(3, 4, 60.0);
        let s = PeriodicSpec {
            name: "sector".into(),
            side_a: vec!["theta0".into()],
            side_b: vec!["theta1".into()],
            kind: PeriodicKind::Rotation { axis: [0.0, 0.0, 1.0], origin: [0.0; 3], angle: None },
        };
        let j = couple(&m, &[s]).unwrap();
        let p = &j.pairs[0];
        assert!((p.transform.angle().to_degrees() - 60.0).abs() < 1e-9, "{}", p.transform.angle().to_degrees());
        assert_eq!(p.faces, 3);
        for c in 0..m.n_cells() {
            assert!((j.mesh.cell_volumes()[c] - m.cell_volumes()[c]).abs() < 1e-14);
        }
        // the neighbour seen from the owner sits just across the face, inside the 6th sector
        for &(f, _) in &p.new_faces {
            let o = j.mesh.owner()[f];
            let d = sub(j.mesh.neighbour_centre(f), j.mesh.cell_centres()[o]);
            assert!(norm(d) < 0.5, "{d:?}");
            assert!(dot(d, j.mesh.face_areas()[f]) > 0.0);
        }
        assert!(j.mesh.coupled().unwrap().rotates());
    }
}
