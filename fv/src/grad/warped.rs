// SPDX-License-Identifier: AGPL-3.0-or-later
//! Faces that are not flat: what an even slope of the pressure pushes through them beside its value in their middle.
//!
//! The force through a face is the pressure in the middle of it times the area vector ([`super::through_faces`]). That is all of it
//! where the pressure changes evenly and the face is flat. The four corners of a box or a prism over a curved wall, or of a part
//! turned askew, seldom lie in one plane. The halves of such a face look different ways, and a pressure that is higher on the
//! one half pushes aside too. In water in a closed box that is pushed sideways the pressure rises evenly from the front of the box to
//! the back and carries the water along. Without this push the water in some boxes with warped faces lagged behind by 5 % of the
//! speed of the box, and in prisms by 13 %.
//!
//! With the face as the triangles round its middle that the mesh makes its area of, S_t with their centres x_t, a slope g pushes
//! (Σ S_t ⊗ (x_t − x_f)) g more than what its value in the middle x_f does. The cells' volumes are those of the pyramids over
//! their faces as flat ones, and a third of that matrix's trace is what these leave out: it is taken off the diagonal, for both cells. Thin
//! cells have the volume of the triangles, or something between the two. They get the slope times what they have more.

use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{cross, dot, norm, sub};

/// A face is flat if what its triangles push aside is less than this share of the push on the smaller of its two cells. A third to a half
/// of the faces of an automated mesh are not, and only those need a matrix.
const FLAT: f64 = 1e-5;

/// In [`WarpedFaces::place`]: a flat face.
const NONE: u32 = u32::MAX;

/// The matrix that makes a push aside out of a slope. It is a small part of the force, for which 32-bit numbers will do.
type Turned = [[f32; 3]; 3];

/// The faces that are not flat.
pub(crate) struct WarpedFaces {
    /// For every face the place of its matrix in `aside`, [`NONE`] for a flat one.
    place: Vec<u32>,
    /// What the slope of the pressure pushes aside through the face, for each of them, along the face's area vector.
    aside: Vec<Turned>,
    /// For every cell its volume less that of the pyramids over its faces. None where that is nothing anywhere: faces with three or four
    /// corners leave nothing out.
    more: Option<Vec<f64>>,
}

impl WarpedFaces {
    /// The faces of `m` that are not flat, `None` if all are.
    pub fn find(m: &FvMesh) -> Option<WarpedFaces> {
        let all = crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| aside(m, f));
        let mut place = vec![NONE; all.len()];
        let mut aside = vec![];
        for (place, found) in place.iter_mut().zip(all) {
            if let Some(a) = found {
                *place = aside.len() as u32;
                aside.push(a.map(|row| row.map(|x| x as f32)));
            }
        }
        if aside.is_empty() {
            return None;
        }
        let vol = m.mesh.cell_volumes();
        let more = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
            let first = m.mesh.cell_centres()[c];
            let over = |f: usize| dot(m.area_seen_by(f, c), sub(m.mesh.face_centre_seen_by(f, c), first)) / 3.0;
            let pyramids: f64 = m.mesh.cell_faces(c).iter().map(|&f| if m.mesh.owner()[f] == c { over(f) } else { -over(f) }).sum();
            vol[c] - pyramids
        });
        let more = more.iter().zip(vol).any(|(more, v)| more.abs() > FLAT * v).then_some(more);
        Some(WarpedFaces { place, aside, more })
    }

    /// What the slope `g` of the pressure on face `f` pushes aside there, the way of the face's area vector. `None` for a flat face.
    pub fn push(&self, f: usize, g: impl FnOnce() -> V3) -> Option<V3> {
        let a = self.aside.get(self.place[f] as usize)?;
        let g = g();
        Some(a.map(|row| dot(row.map(f64::from), g)))
    }

    /// The place of every face's matrix, the matrices, and what every cell has more, as the fields of [`WarpedFaces`] have them.
    #[cfg(feature = "gpu")]
    pub fn parts(&self) -> (&[u32], &[Turned], Option<&[f64]>) {
        (&self.place, &self.aside, self.more.as_deref())
    }

    /// The volume of cell `c` less that of the pyramids over its faces.
    pub fn more(&self, c: usize) -> f64 {
        self.more.as_ref().map_or(0.0, |more| more[c])
    }
}

/// What a slope of the pressure pushes aside through the face `f` (a matrix, by rows), `None` where that is flat.
fn aside(m: &FvMesh, f: usize) -> Option<[V3; 3]> {
    let points = m.mesh.face(f);
    if points.len() < 4 {
        return None;
    }
    let at = |i: usize| m.mesh.points()[points[i % points.len()]];
    let mean: V3 = std::array::from_fn(|k| (0..points.len()).map(|i| at(i)[k]).sum::<f64>() / points.len() as f64);
    let middle = m.mesh.face_centres()[f];
    let mut a = [[0.0; 3]; 3];
    for i in 0..points.len() {
        let (p, q) = (at(i), at(i + 1));
        let s = cross(sub(p, mean), sub(q, mean)).map(|s| 0.5 * s);
        for k in 0..3 {
            for l in 0..3 {
                a[k][l] += s[k] * ((mean[l] + p[l] + q[l]) / 3.0 - middle[l]);
            }
        }
    }
    let third = (a[0][0] + a[1][1] + a[2][2]) / 3.0;
    (0..3).for_each(|k| a[k][k] -= third);
    let vol = m.mesh.cell_volumes();
    let least = m.mesh.neighbour().get(f).map_or(f64::INFINITY, |n| vol[*n]).min(vol[m.mesh.owner()[f]]);
    a.iter().any(|row| norm(*row) > FLAT * least).then_some(a)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Bc, ScalarField};
    use crate::grad;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    #[test]
    fn an_even_slope_pushes_every_cell_by_its_volume() {
        let g = [3.0, 1.0, -2.0];
        let off = |v: V3| norm(sub(v, g));
        for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly] {
            for height in [0.6, 0.06] {
                let m = FvMesh::new(BlockMesh::new([10, 9, 5], [0.0; 3], [1.0, 0.8, height]).shape(shape).distort(0.2).build().unwrap());
                assert_eq!(m.warped_faces().is_some(), shape != CellShape::Tet, "{shape:?}: only triangles are always flat");
                let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
                let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::Fixed);
                p.cells = m.mesh.cell_centres().iter().map(|x| dot(g, *x)).collect();
                p.boundary = (ni..m.mesh.n_faces()).map(|f| dot(g, m.mesh.face_centres()[f])).collect();
                let slope = grad::least_squares(&m, &p);
                let push = grad::through_faces(&m, &p, &grad::rises(&m, &p), &slope);
                // where the sides of a thin layer end on the boundary the way goes straight across it ([`FvMesh::delta`]), and the slopes there are
                // not the exact ones
                let even = |c: usize| off(slope[c]) < 1e-9;
                let inside: Vec<usize> = (0..m.n_cells()).filter(|&c| m.mesh.cell_faces(c).iter().all(|&f| even(own[f]) && (f >= ni || even(nb[f])))).collect();
                assert!(inside.len() >= if height > 0.1 { m.n_cells() } else { m.n_cells() / 5 }, "{shape:?} {height} m high: {} of {}", inside.len(), m.n_cells());
                let worst = inside.iter().map(|&c| off(push[c])).fold(0.0, f64::max);
                // (what faces that are all but flat push aside is left out)
                assert!(worst < 5.0 * FLAT * norm(g), "{shape:?} {height} m high: off by {worst:.1e} of {:.1e}", norm(g));
            }
        }
    }
}
