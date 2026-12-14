//! Structured block meshes.
//!
//! A box split into `nx × ny × nz` hexahedra, optionally graded towards one end of each axis.
//! For testing the solver on other cell shapes the block can also be
//!
//! * distorted: interior points moved by a repeatable pseudo-random offset,
//! * split into tetrahedra (six per hexahedron, conforming across cells),
//! * split into triangular prisms (two per hexahedron; triangles in 2D),
//! * merged into polyhedra: pairs of hexahedra joined and staggered like bricks in a wall, so
//!   each joined cell has ten faces, and its top, bottom and sides each touch two different
//!   cells.
//!
//! The six sides are named `xmin`, `xmax`, `ymin`, `ymax`, `zmin`, `zmax` unless renamed;
//! sides given the same name share one patch.

use crate::build::{build, PatchSpec};
use crate::geom::V3;
use crate::{MeshError, PatchKind, PolyMesh};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CellShape {
    Hex,
    Tet,
    /// Two triangular prisms per hexahedron, split along the xy diagonal (valid for 2D meshes).
    Prism,
    Poly,
}

#[derive(Clone, Debug)]
pub struct BlockMesh {
    pub n: [usize; 3],
    pub min: V3,
    pub max: V3,
    /// Ratio of the last cell size to the first along each axis (1 = uniform).
    pub grading: [f64; 3],
    /// Name and kind of the sides xmin, xmax, ymin, ymax, zmin, zmax.
    pub sides: [(String, PatchKind); 6],
    /// Interior point offset as a fraction of the local cell size (0 = none, 0.3 = strong).
    pub distortion: f64,
    pub shape: CellShape,
}

pub const SIDE_NAMES: [&str; 6] = ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"];

impl BlockMesh {
    pub fn new(n: [usize; 3], min: V3, max: V3) -> BlockMesh {
        BlockMesh {
            n,
            min,
            max,
            grading: [1.0; 3],
            sides: SIDE_NAMES.map(|s| (s.to_string(), PatchKind::Patch)),
            distortion: 0.0,
            shape: CellShape::Hex,
        }
    }

    /// A one-cell-thick mesh for 2D cases: the z sides become one `frontAndBack` patch of kind
    /// `Empty`.
    pub fn new_2d(nx: usize, ny: usize, min: [f64; 2], max: [f64; 2], thickness: f64) -> BlockMesh {
        let mut b = BlockMesh::new([nx, ny, 1], [min[0], min[1], 0.0], [max[0], max[1], thickness]);
        b.sides[4] = ("frontAndBack".into(), PatchKind::Empty);
        b.sides[5] = ("frontAndBack".into(), PatchKind::Empty);
        b
    }

    /// Rename a side (0..6 in the order of [`SIDE_NAMES`]) and set its kind.
    pub fn side(mut self, side: usize, name: &str, kind: PatchKind) -> Self {
        self.sides[side] = (name.to_string(), kind);
        self
    }
    pub fn grading(mut self, g: [f64; 3]) -> Self {
        self.grading = g;
        self
    }
    pub fn distort(mut self, amount: f64) -> Self {
        self.distortion = amount;
        self
    }
    pub fn shape(mut self, shape: CellShape) -> Self {
        self.shape = shape;
        self
    }

    fn coords(&self, axis: usize) -> Vec<f64> {
        let n = self.n[axis];
        let r = self.grading[axis];
        let q = if n > 1 { r.powf(1.0 / (n - 1) as f64) } else { 1.0 };
        let mut sizes: Vec<f64> = (0..n).map(|i| q.powi(i as i32)).collect();
        let total: f64 = sizes.iter().sum();
        for s in &mut sizes {
            *s *= (self.max[axis] - self.min[axis]) / total;
        }
        let mut x = vec![self.min[axis]];
        for s in sizes {
            x.push(x.last().unwrap() + s);
        }
        *x.last_mut().unwrap() = self.max[axis];
        x
    }

    pub fn build(&self) -> Result<PolyMesh, MeshError> {
        let [nx, ny, nz] = self.n;
        if nx == 0 || ny == 0 || nz == 0 {
            return Err(MeshError::Topology(
                "a block needs at least one cell along each axis".into(),
            ));
        }
        let xs = [self.coords(0), self.coords(1), self.coords(2)];
        let pid = |i: usize, j: usize, k: usize| i + (nx + 1) * (j + (ny + 1) * k);
        let mut points = Vec::with_capacity((nx + 1) * (ny + 1) * (nz + 1));
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    let mut p = [xs[0][i], xs[1][j], xs[2][k]];
                    let idx = [i, j, k];
                    if self.distortion != 0.0 {
                        for a in 0..3 {
                            let n = self.n[a];
                            if idx[a] == 0 || idx[a] == n {
                                continue; // keep boundary points on their side
                            }
                            let h = 0.5 * (xs[a][idx[a] + 1] - xs[a][idx[a] - 1]);
                            p[a] += self.distortion * h * (hash(pid(i, j, k), a) - 0.5);
                        }
                    }
                    points.push(p);
                }
            }
        }

        // The 8 corners of hexahedron (i, j, k) in the usual order: bottom face anticlockwise, then top.
        let corners = |i: usize, j: usize, k: usize| -> [usize; 8] {
            [
                pid(i, j, k),
                pid(i + 1, j, k),
                pid(i + 1, j + 1, k),
                pid(i, j + 1, k),
                pid(i, j, k + 1),
                pid(i + 1, j, k + 1),
                pid(i + 1, j + 1, k + 1),
                pid(i, j + 1, k + 1),
            ]
        };
        let mut cells: Vec<Vec<Vec<usize>>> = Vec::new();
        match self.shape {
            CellShape::Hex => {
                for k in 0..nz {
                    for j in 0..ny {
                        for i in 0..nx {
                            cells.push(hex_faces(&corners(i, j, k)));
                        }
                    }
                }
            }
            CellShape::Tet => {
                // Kuhn subdivision: one tetrahedron per path from corner 000 to 111 along the axes.
                // It is conforming because every cube splits its faces along the same diagonal.
                const PERMS: [[usize; 3]; 6] = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
                for k in 0..nz {
                    for j in 0..ny {
                        for i in 0..nx {
                            for perm in PERMS {
                                let mut at = [i, j, k];
                                let mut v = vec![pid(at[0], at[1], at[2])];
                                for a in perm {
                                    at[a] += 1;
                                    v.push(pid(at[0], at[1], at[2]));
                                }
                                cells.push(vec![
                                    vec![v[0], v[1], v[2]],
                                    vec![v[0], v[1], v[3]],
                                    vec![v[0], v[2], v[3]],
                                    vec![v[1], v[2], v[3]],
                                ]);
                            }
                        }
                    }
                }
            }
            CellShape::Prism => {
                for k in 0..nz {
                    for j in 0..ny {
                        for i in 0..nx {
                            let c = corners(i, j, k);
                            // Alternate the diagonal so the triangles do not all lean one way.
                            let (a, b) = if (i + j) % 2 == 0 {
                                ([0, 1, 2], [0, 2, 3])
                            } else {
                                ([0, 1, 3], [1, 2, 3])
                            };
                            for t in [a, b] {
                                let (p, q, r) = (c[t[0]], c[t[1]], c[t[2]]);
                                let (pt, qt, rt) = (c[t[0] + 4], c[t[1] + 4], c[t[2] + 4]);
                                cells.push(vec![
                                    vec![p, q, r],
                                    vec![pt, qt, rt],
                                    vec![p, q, qt, pt],
                                    vec![q, r, rt, qt],
                                    vec![r, p, pt, rt],
                                ]);
                            }
                        }
                    }
                }
            }
            CellShape::Poly => {
                // Join hexahedra (i, i+1) in pairs, shifted by one in every other row and layer, so
                // the joined cells are staggered like bricks in a wall.
                for k in 0..nz {
                    for j in 0..ny {
                        let shift = (j + k) % 2;
                        let mut i = 0;
                        while i < nx {
                            let pair = (i + shift) % 2 == 0 && i + 1 < nx;
                            if pair {
                                let mut faces = hex_faces(&corners(i, j, k));
                                let right = hex_faces(&corners(i + 1, j, k));
                                // Drop the shared face (the +x face of the left cell = -x face of the right).
                                faces.remove(3);
                                faces.extend(right.into_iter().enumerate().filter(|(n, _)| *n != 5).map(|(_, f)| f));
                                cells.push(faces);
                                i += 2;
                            } else {
                                cells.push(hex_faces(&corners(i, j, k)));
                                i += 1;
                            }
                        }
                    }
                }
            }
        }

        let mut names: Vec<(String, PatchKind)> = Vec::new();
        let mut side_patch = [0usize; 6];
        for (s, (name, kind)) in self.sides.iter().enumerate() {
            side_patch[s] = match names.iter().position(|(n, _)| n == name) {
                Some(p) => p,
                None => {
                    names.push((name.clone(), *kind));
                    names.len() - 1
                }
            };
        }
        let specs: Vec<PatchSpec> = names.iter().map(|(n, k)| PatchSpec::new(n.clone(), *k)).collect();
        let (lo, hi) = (self.min, self.max);
        let tol: Vec<f64> = (0..3).map(|a| 1e-9 * (hi[a] - lo[a]).abs().max(1e-300)).collect();
        build(points, &cells, &specs, |_, pts| {
            for a in 0..3 {
                if pts.iter().all(|p| (p[a] - lo[a]).abs() <= tol[a]) {
                    return side_patch[2 * a];
                }
                if pts.iter().all(|p| (p[a] - hi[a]).abs() <= tol[a]) {
                    return side_patch[2 * a + 1];
                }
            }
            usize::MAX
        })
    }
}

/// The six faces of a hexahedron with corners in the usual order:
/// -z, +z, -y, +x, +y, -x.
pub fn hex_faces(c: &[usize; 8]) -> Vec<Vec<usize>> {
    vec![
        vec![c[0], c[3], c[2], c[1]],
        vec![c[4], c[5], c[6], c[7]],
        vec![c[0], c[1], c[5], c[4]],
        vec![c[1], c[2], c[6], c[5]],
        vec![c[2], c[3], c[7], c[6]],
        vec![c[3], c[0], c[4], c[7]],
    ]
}

/// A repeatable number in [0, 1) from an index and an axis.
fn hash(i: usize, axis: usize) -> f64 {
    let mut x =
        (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ ((axis as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
    x ^= x >> 31;
    x = x.wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^= x >> 29;
    (x >> 11) as f64 / (1u64 << 53) as f64
}
