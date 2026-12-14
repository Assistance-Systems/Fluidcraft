// SPDX-License-Identifier: AGPL-3.0-or-later
//! Coupled faces: internal faces whose two cells see the face in different places.
//!
//! A periodic pair joins a cell on one side of the domain to a cell on the opposite side
//! ("Periodic interface" in STAR-CCM+, "Periodic boundary" in Fluent): the face lies where the
//! owner cell is, and the neighbour sees the same face moved by the period, a translation or a
//! rotation. A non-conformal interface joins two cells through a piece of face that the two
//! sides' faces have in common ("Interface" in STAR-CCM+, "Mesh interface" in Fluent); on a
//! curved interface the two sides' faces do not lie in exactly the same plane, so each cell sees
//! the piece on its own face.
//!
//! Both are stored the same way. The face itself (its points, centre and area vector) is the
//! owner's view, and [`CoupledFace`] holds the neighbour's view: the centre and area vector of
//! the face as the neighbour sees it, and the [`Rigid`] transform from the owner's frame to the
//! neighbour's (the identity for an interface). Cell centres and volumes use each cell's own
//! view, so every cell is closed; the face flux is one number, so the coupling is conservative.
//! Operators that compare positions or vectors of the two cells bring them into one frame with
//! the transform ([`PolyMesh::neighbour_centre`], [`PolyMesh::face_centre_seen_by`]).

use crate::geom::{add, cross, dot, norm, scale, sub, V3};
use crate::MeshError;

/// A rigid transform x ↦ R x + t: a rotation `r` (row-major) followed by a translation `t`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rigid {
    pub r: [[f64; 3]; 3],
    pub t: V3,
}

const I3: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

impl Rigid {
    pub const IDENTITY: Rigid = Rigid { r: I3, t: [0.0; 3] };

    /// A translation by `t`.
    pub fn translation(t: V3) -> Rigid {
        Rigid { r: I3, t }
    }

    /// A rotation by `angle` (radians, right-hand rule about `axis`) about the line through
    /// `origin` along `axis` (Rodrigues' rotation formula).
    pub fn rotation(axis: V3, origin: V3, angle: f64) -> Rigid {
        let l = norm(axis);
        let k = if l > 0.0 { scale(axis, 1.0 / l) } else { [0.0, 0.0, 1.0] };
        let (s, c) = angle.sin_cos();
        let v = 1.0 - c;
        let r = [
            [c + k[0] * k[0] * v, k[0] * k[1] * v - k[2] * s, k[0] * k[2] * v + k[1] * s],
            [k[1] * k[0] * v + k[2] * s, c + k[1] * k[1] * v, k[1] * k[2] * v - k[0] * s],
            [k[2] * k[0] * v - k[1] * s, k[2] * k[1] * v + k[0] * s, c + k[2] * k[2] * v],
        ];
        // x' = R (x − o) + o
        let ro = mat_vec(&r, origin);
        Rigid { r, t: sub(origin, ro) }
    }

    /// The image of point `x`.
    pub fn apply(&self, x: V3) -> V3 {
        add(mat_vec(&self.r, x), self.t)
    }

    /// The image of vector `v` (rotated, not translated).
    pub fn rotate(&self, v: V3) -> V3 {
        mat_vec(&self.r, v)
    }

    /// Vector `v` rotated back: Rᵀ v.
    pub fn rotate_back(&self, v: V3) -> V3 {
        let r = &self.r;
        [r[0][0] * v[0] + r[1][0] * v[1] + r[2][0] * v[2], r[0][1] * v[0] + r[1][1] * v[1] + r[2][1] * v[2], r[0][2] * v[0] + r[1][2] * v[1] + r[2][2] * v[2]]
    }

    /// The inverse transform: x ↦ Rᵀ (x − t).
    pub fn inverse(&self) -> Rigid {
        let mut rt = [[0.0; 3]; 3];
        for (i, row) in rt.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v = self.r[j][i];
            }
        }
        let t = mat_vec(&rt, self.t);
        Rigid { r: rt, t: scale(t, -1.0) }
    }

    /// Whether the rotation part is exactly the identity (a pure translation).
    pub fn is_translation(&self) -> bool {
        self.r == I3
    }

    /// Rotation angle in radians (0 for a translation).
    pub fn angle(&self) -> f64 {
        let tr = self.r[0][0] + self.r[1][1] + self.r[2][2];
        (0.5 * (tr - 1.0)).clamp(-1.0, 1.0).acos()
    }
}

fn mat_vec(r: &[[f64; 3]; 3], v: V3) -> V3 {
    [dot(r[0], v), dot(r[1], v), dot(r[2], v)]
}

/// The neighbour's view of one coupled internal face.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CoupledFace {
    pub face: usize,
    /// Index into [`CoupledFaces::transforms`]: maps the owner's frame to the neighbour's.
    pub transform: usize,
    /// Centre of the face as the neighbour sees it, in the neighbour's frame.
    pub centre: V3,
    /// Area vector of the face as the neighbour sees it, pointing from the owner into the
    /// neighbour (like the face's own area vector), in the neighbour's frame.
    pub area: V3,
    /// Whether `centre` and `area` follow from the face's own geometry and the transform
    /// (periodic faces, refreshed when the points move) or were given (interface faces).
    pub derived: bool,
}

/// The coupled faces of a mesh. Faces not listed are ordinary internal faces.
#[derive(Clone, Debug, PartialEq)]
pub struct CoupledFaces {
    /// Transforms from owner to neighbour frame. Interfaces use [`Rigid::IDENTITY`].
    pub transforms: Vec<Rigid>,
    faces: Vec<CoupledFace>,
    /// Index into `faces` of each internal face, or `NONE`.
    index: Vec<u32>,
    /// Whether any transform rotates (vectors then need turning across those faces).
    rotates: bool,
}

const NONE: u32 = u32::MAX;

impl CoupledFaces {
    /// Couplings of a mesh with `n_internal` internal faces.
    pub fn new(n_internal: usize, transforms: Vec<Rigid>, faces: Vec<CoupledFace>) -> Result<CoupledFaces, MeshError> {
        let mut index = vec![NONE; n_internal];
        for (k, c) in faces.iter().enumerate() {
            if c.face >= n_internal {
                return Err(MeshError::Topology(format!("coupled face {} is not an internal face", c.face)));
            }
            if c.transform >= transforms.len() {
                return Err(MeshError::Topology(format!("coupled face {} uses transform {}, but there are {}", c.face, c.transform, transforms.len())));
            }
            if index[c.face] != NONE {
                return Err(MeshError::Topology(format!("face {} is coupled twice", c.face)));
            }
            index[c.face] = k as u32;
        }
        let rotates = faces.iter().any(|c| !transforms[c.transform].is_translation());
        Ok(CoupledFaces { transforms, faces, index, rotates })
    }

    pub fn get(&self, f: usize) -> Option<&CoupledFace> {
        match self.index.get(f) {
            Some(&k) if k != NONE => Some(&self.faces[k as usize]),
            _ => None,
        }
    }

    /// The transform of internal face `f`, if it is coupled.
    pub fn transform_of(&self, f: usize) -> Option<&Rigid> {
        self.get(f).map(|c| &self.transforms[c.transform])
    }

    /// The transform of face `f` when it rotates (vectors must be turned across it).
    pub fn rotation_of(&self, f: usize) -> Option<&Rigid> {
        if !self.rotates {
            return None;
        }
        self.transform_of(f).filter(|t| !t.is_translation())
    }

    pub fn faces(&self) -> &[CoupledFace] {
        &self.faces
    }

    /// Whether any face rotates vectors.
    pub fn rotates(&self) -> bool {
        self.rotates
    }

    pub fn len(&self) -> usize {
        self.faces.len()
    }

    pub fn is_empty(&self) -> bool {
        self.faces.is_empty()
    }

    /// Recompute the neighbour's view of the derived (periodic) faces from the owner's.
    pub(crate) fn refresh(&mut self, fc: &[V3], fa: &[V3]) {
        for c in self.faces.iter_mut().filter(|c| c.derived) {
            let t = &self.transforms[c.transform];
            c.centre = t.apply(fc[c.face]);
            c.area = t.rotate(fa[c.face]);
        }
    }
}

/// A new coupled internal face for [`assemble`].
#[derive(Clone, Debug)]
pub struct NewFace {
    /// Its points, as the owner sees it (indices into the old points followed by the extra ones).
    pub points: Vec<usize>,
    pub owner: usize,
    /// Must be above `owner`.
    pub neighbour: usize,
    /// Index into the transforms given to [`assemble`].
    pub transform: usize,
    /// The neighbour's view (centre, area vector) when given; `None` derives it from the
    /// transform (periodic faces).
    pub seen: Option<(V3, V3)>,
}

/// A mesh rebuilt with new coupled faces.
#[derive(Clone, Debug)]
pub struct Assembled {
    pub mesh: crate::PolyMesh,
    /// The new index of every face of the old mesh (`None` for the boundary faces of the
    /// removed patches).
    pub old_face: Vec<Option<usize>>,
    /// The new index of every [`NewFace`], in the order given.
    pub new_face: Vec<usize>,
}

/// Rebuild `mesh` without the boundary patches `remove` (indices) and with `faces` added as
/// coupled internal faces. `extra` points are appended to the mesh's points; `transforms` are
/// the ones the new faces refer to. The mesh's own coupled faces are kept. Internal faces are
/// sorted by owner and neighbour again, as the linear solvers' sweeps need.
pub fn assemble(mesh: &crate::PolyMesh, remove: &[usize], extra: Vec<V3>, transforms: Vec<Rigid>, faces: Vec<NewFace>) -> Result<Assembled, MeshError> {
    use crate::{Patch, PolyMesh};
    let ni = mesh.n_internal_faces();
    let nf = mesh.n_faces();
    let mut points = mesh.points().to_vec();
    points.extend(extra);
    // the old couplings first, the new transforms after them
    let (mut all_t, old_coupled): (Vec<Rigid>, Vec<CoupledFace>) = match mesh.coupled() {
        Some(c) => (c.transforms.clone(), c.faces().to_vec()),
        None => (vec![], vec![]),
    };
    let base = all_t.len();
    all_t.extend(transforms);
    // internal faces: (owner, neighbour, source) with source = old face or new face index
    #[derive(Clone, Copy)]
    enum Src {
        Old(usize),
        New(usize),
    }
    let mut internal: Vec<(usize, usize, Src)> = (0..ni).map(|f| (mesh.owner()[f], mesh.neighbour()[f], Src::Old(f))).collect();
    for (k, f) in faces.iter().enumerate() {
        if f.owner >= f.neighbour {
            return Err(MeshError::Topology(format!("new face {k}: owner {} must be lower than neighbour {}", f.owner, f.neighbour)));
        }
        if f.neighbour >= mesh.n_cells() {
            return Err(MeshError::Topology(format!("new face {k} joins cell {}, but there are {} cells", f.neighbour, mesh.n_cells())));
        }
        if f.transform + base >= all_t.len() {
            return Err(MeshError::Topology(format!("new face {k} uses transform {} of {}", f.transform, all_t.len() - base)));
        }
        if let Some(&p) = f.points.iter().find(|&&p| p >= points.len()) {
            return Err(MeshError::Topology(format!("new face {k} uses point {p}, but there are {}", points.len())));
        }
        internal.push((f.owner, f.neighbour, Src::New(k)));
    }
    internal.sort_by_key(|&(o, n, _)| (o, n));
    let mut old_face = vec![None; nf];
    let mut new_face = vec![0; faces.len()];
    let mut face_pts: Vec<Vec<usize>> = Vec::with_capacity(internal.len() + nf - ni);
    let mut owner = Vec::with_capacity(internal.len() + nf - ni);
    let mut neighbour = Vec::with_capacity(internal.len());
    let mut coupled = Vec::new();
    let old_index: std::collections::HashMap<usize, CoupledFace> = old_coupled.iter().map(|c| (c.face, *c)).collect();
    for (i, &(o, n, src)) in internal.iter().enumerate() {
        owner.push(o);
        neighbour.push(n);
        match src {
            Src::Old(f) => {
                face_pts.push(mesh.face(f).to_vec());
                old_face[f] = Some(i);
                if let Some(c) = old_index.get(&f) {
                    coupled.push(CoupledFace { face: i, ..*c });
                }
            }
            Src::New(k) => {
                let nf = &faces[k];
                face_pts.push(nf.points.clone());
                new_face[k] = i;
                let (centre, area, derived) = match nf.seen {
                    Some((c, a)) => (c, a, false),
                    None => ([0.0; 3], [0.0; 3], true),
                };
                coupled.push(CoupledFace { face: i, transform: base + nf.transform, centre, area, derived });
            }
        }
    }
    let mut patches = Vec::new();
    for (k, p) in mesh.patches().iter().enumerate() {
        if remove.contains(&k) {
            continue;
        }
        let start = face_pts.len();
        for f in p.faces() {
            old_face[f] = Some(face_pts.len());
            face_pts.push(mesh.face(f).to_vec());
            owner.push(mesh.owner()[f]);
        }
        patches.push(Patch { name: p.name.clone(), kind: p.kind, start, len: p.len });
    }
    let n_internal = neighbour.len();
    let mut out = PolyMesh::new(points, face_pts, owner, neighbour, patches)?;
    if out.n_cells() != mesh.n_cells() {
        return Err(MeshError::Topology(format!("the rebuilt mesh has {} cells instead of {}", out.n_cells(), mesh.n_cells())));
    }
    out.cell_zones = mesh.cell_zones.clone();
    out.face_zones =
        mesh.face_zones.iter().map(|z| crate::Zone { name: z.name.clone(), items: z.items.iter().filter_map(|&f| old_face.get(f).copied().flatten()).collect() }).collect();
    if !coupled.is_empty() {
        out = out.with_coupled(CoupledFaces::new(n_internal, all_t, coupled)?)?;
    }
    Ok(Assembled { mesh: out, old_face, new_face })
}

/// A unit vector normal to `n` (any one), for building a frame on a plane.
pub fn perpendicular(n: V3) -> V3 {
    let a = if n[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let p = cross(n, a);
    scale(p, 1.0 / norm(p).max(1e-300))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: V3, b: V3) -> bool {
        norm(sub(a, b)) < 1e-12
    }

    #[test]
    fn rotation_about_an_axis_through_a_point() {
        let r = Rigid::rotation([0.0, 0.0, 2.0], [1.0, 0.0, 0.0], std::f64::consts::FRAC_PI_2);
        assert!(close(r.apply([2.0, 0.0, 5.0]), [1.0, 1.0, 5.0]));
        assert!(close(r.rotate([1.0, 0.0, 0.0]), [0.0, 1.0, 0.0]));
        assert!(close(r.rotate_back([0.0, 1.0, 0.0]), [1.0, 0.0, 0.0]));
        let i = r.inverse();
        assert!(close(i.apply(r.apply([0.3, -0.7, 2.0])), [0.3, -0.7, 2.0]));
        assert!((r.angle() - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
        assert!(!r.is_translation());
        let t = Rigid::translation([1.0, 2.0, 3.0]);
        assert!(t.is_translation() && t.angle() == 0.0);
        assert!(close(t.inverse().apply([1.0, 2.0, 3.0]), [0.0; 3]));
    }

    #[test]
    fn faces_are_looked_up_by_index() {
        let t = vec![Rigid::translation([1.0, 0.0, 0.0])];
        let f = CoupledFace { face: 2, transform: 0, centre: [0.0; 3], area: [0.0; 3], derived: true };
        let c = CoupledFaces::new(4, t.clone(), vec![f]).unwrap();
        assert!(c.get(1).is_none() && c.get(2).is_some() && c.get(9).is_none());
        assert!(c.rotation_of(2).is_none() && !c.rotates());
        assert!(CoupledFaces::new(2, t.clone(), vec![f]).is_err());
        assert!(CoupledFaces::new(4, vec![], vec![f]).is_err());
    }
}
