// SPDX-License-Identifier: AGPL-3.0-or-later
//! The film's own surface mesh: a finite-area mesh made of the boundary faces of the walls the
//! film is solved on (its cells) and the polygon edges between them (its edges).
//!
//! Each cell is a plane polygon with its area, centre and unit normal into the gas. Each edge
//! that two film cells share joins them; its geometry is seen from each side in that side's own
//! plane, as the finite-area method does on curved surfaces (Tuković and Jasak 2012, "A moving
//! mesh finite volume interface tracking method for surface tension dominated interfacial fluid
//! flow", Computers & Fluids 55, 70–84): the unit vector m in the cell's plane, normal to the
//! edge and pointing out of the cell, m = t × n oriented away from the cell's centre (t the
//! edge, n the cell's normal), and the distance of the cell's centre from the edge along m. Over
//! a fold (a wall that turns into another) the two sides' vectors differ; the edge's own normal
//! from one cell to the other is their mean, (m_P − m_N)/|m_P − m_N|.
//!
//! An edge of a film cell that no other film cell shares is a rim: what lies beyond it decides
//! what the film does there. It is closed (no liquid crosses) where it meets a symmetry plane, a
//! slip wall or the front and back of a 2D mesh, and open (the film may leave, and liquid may be
//! fed in) where it meets anything else: an inlet, an outlet, a wall the film is not solved on.

use crate::V3;
use fluidcraft_mesh::geom::{cross, dot, norm, scale, sub};
use fluidcraft_mesh::PolyMesh;
use std::collections::HashMap;

/// What lies beyond a rim (a film edge no other film cell shares).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Beyond {
    /// No liquid crosses: a symmetry plane, a slip wall, the front and back of a 2D mesh.
    Closed,
    /// The film may leave here, and liquid may be fed in: an inlet, an outlet, a wall without
    /// film. The number is the side's index in [`FilmMesh::sides`].
    Open(u16),
}

/// An edge two film cells share.
#[derive(Clone, Debug)]
pub struct Edge {
    pub p: u32,
    pub n: u32,
    /// Length, m.
    pub length: f64,
    /// Distances of P's and N's centres from the edge, each in its own plane, m.
    pub dp: f64,
    pub dn: f64,
    /// Unit normal of the edge from P to N.
    pub normal: V3,
    /// The unit vectors out of P and out of N across the edge, each in its cell's plane.
    pub mp: V3,
    pub mn: V3,
}

impl Edge {
    /// Linear-interpolation weight of P at the edge.
    pub fn weight(&self) -> f64 {
        self.dn / (self.dp + self.dn)
    }
}

/// A film edge no other film cell shares.
#[derive(Clone, Debug)]
pub struct Rim {
    pub cell: u32,
    pub length: f64,
    /// Distance of the cell's centre from the rim, m.
    pub d: f64,
    /// Unit normal out of the cell, in its plane.
    pub normal: V3,
    pub beyond: Beyond,
}

/// The film's surface mesh.
#[derive(Clone, Debug)]
pub struct FilmMesh {
    /// The volume mesh's face of each film cell.
    pub faces: Vec<usize>,
    /// The film wall (index into `walls`) of each cell.
    pub wall: Vec<u16>,
    /// Names of the walls the film is solved on.
    pub walls: Vec<String>,
    /// Names of what lies beyond the open rims (the boundaries the film may leave to).
    pub sides: Vec<String>,
    pub area: Vec<f64>,
    pub centre: Vec<V3>,
    /// Unit normal into the gas.
    pub normal: Vec<V3>,
    pub edges: Vec<Edge>,
    pub rims: Vec<Rim>,
    /// The film cell of each boundary face of the volume mesh (index face − internal faces;
    /// `u32::MAX`: no film there).
    pub cell_of: Vec<u32>,
    pub n_internal: usize,
}

/// Unit vector along `v` (zero for a zero vector).
pub(crate) fn unit(v: V3) -> V3 {
    let n = norm(v);
    if n > 0.0 {
        scale(v, 1.0 / n)
    } else {
        [0.0; 3]
    }
}

impl FilmMesh {
    /// The film on the patches of `mesh` that `film` marks with their wall's index into `walls`;
    /// `beyond[p]` says what a rim next to patch p does (`sides` names the open ones).
    pub fn new(mesh: &PolyMesh, film: &[Option<u16>], walls: Vec<String>, beyond: &[Beyond], sides: Vec<String>) -> FilmMesh {
        let ni = mesh.n_internal_faces();
        let (sf, fc) = (mesh.face_areas(), mesh.face_centres());
        let mut cell_of = vec![u32::MAX; mesh.n_faces() - ni];
        let mut faces = vec![];
        let mut wall = vec![];
        for (k, p) in mesh.patches().iter().enumerate() {
            if let Some(w) = film.get(k).copied().flatten() {
                for f in p.faces() {
                    cell_of[f - ni] = faces.len() as u32;
                    faces.push(f);
                    wall.push(w);
                }
            }
        }
        let area: Vec<f64> = faces.iter().map(|&f| norm(sf[f])).collect();
        let normal: Vec<V3> = faces.iter().map(|&f| unit(scale(sf[f], -1.0))).collect();
        let centre: Vec<V3> = faces.iter().map(|&f| fc[f]).collect();
        // the polygon edges of the film cells, by their two points
        let key = |a: usize, b: usize| if a < b { (a, b) } else { (b, a) };
        let mut by_points: HashMap<(usize, usize), Vec<u32>> = HashMap::new();
        for (c, &f) in faces.iter().enumerate() {
            let pts = mesh.face(f);
            for i in 0..pts.len() {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                if a != b {
                    by_points.entry(key(a, b)).or_default().push(c as u32);
                }
            }
        }
        let points = mesh.points();
        // the unit vector out of cell c across the edge (a, b), in c's plane, and its distance
        let side = |c: usize, a: usize, b: usize| -> (V3, f64) {
            let (pa, pb) = (points[a], points[b]);
            let mid = scale([pa[0] + pb[0], pa[1] + pb[1], pa[2] + pb[2]], 0.5);
            let mut m = unit(cross(sub(pb, pa), normal[c]));
            let to = sub(mid, centre[c]);
            if dot(m, to) < 0.0 {
                m = scale(m, -1.0);
            }
            // a centre (nearly) on the edge line: keep a small distance so gradients stay finite
            let d = dot(to, m).max(1e-3 * area[c].sqrt()).max(1e-300);
            (m, d)
        };
        let mut keys: Vec<(usize, usize)> = by_points.keys().copied().collect();
        keys.sort_unstable();
        let mut edges = vec![];
        let mut rims = vec![];
        // the rim of each edge only one film cell has, to find what lies beyond it
        let mut rim_of: HashMap<(usize, usize), usize> = HashMap::new();
        for k in keys {
            let cells = &by_points[&k];
            let length = norm(sub(points[k.1], points[k.0]));
            if cells.len() >= 2 && cells[0] != cells[1] {
                let (p, n) = (cells[0] as usize, cells[1] as usize);
                let (mp, dp) = side(p, k.0, k.1);
                let (mn, dn) = side(n, k.0, k.1);
                let mut e = unit(sub(mp, mn));
                if norm(e) == 0.0 {
                    e = mp;
                }
                edges.push(Edge { p: p as u32, n: n as u32, length, dp, dn, normal: e, mp, mn });
                // a third film face on the same edge (a non-manifold surface) sees a closed rim
                for &c in &cells[2..] {
                    let (m, d) = side(c as usize, k.0, k.1);
                    rims.push(Rim { cell: c, length, d, normal: m, beyond: Beyond::Closed });
                }
            } else {
                let c = cells[0] as usize;
                let (m, d) = side(c, k.0, k.1);
                rim_of.insert(k, rims.len());
                rims.push(Rim { cell: c as u32, length, d, normal: m, beyond: Beyond::Closed });
            }
        }
        // what lies beyond each rim: the first other boundary face that has the same edge
        let mut set = vec![false; rims.len()];
        for (k, p) in mesh.patches().iter().enumerate() {
            if film.get(k).copied().flatten().is_some() {
                continue;
            }
            let b = beyond.get(k).copied().unwrap_or(Beyond::Closed);
            for f in p.faces() {
                let pts = mesh.face(f);
                for i in 0..pts.len() {
                    if let Some(&r) = rim_of.get(&key(pts[i], pts[(i + 1) % pts.len()])) {
                        if !set[r] {
                            rims[r].beyond = b;
                            set[r] = true;
                        }
                    }
                }
            }
        }
        FilmMesh { faces, wall, walls, sides, area, centre, normal, edges, rims, cell_of, n_internal: ni }
    }

    pub fn n_cells(&self) -> usize {
        self.faces.len()
    }

    /// The film cell of volume-mesh face `f`, if the film is solved there.
    pub fn cell_of_face(&self, f: usize) -> Option<usize> {
        let c = *self.cell_of.get(f.checked_sub(self.n_internal)?)?;
        (c != u32::MAX).then_some(c as usize)
    }

    /// Total area of the film's walls, m².
    pub fn total_area(&self) -> f64 {
        self.area.iter().sum()
    }
}
