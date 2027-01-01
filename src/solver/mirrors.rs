// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a link meets of a solid that stands at a mirror ([`Face::Symmetry`]).
//!
//! Behind a mirror is the image of all that is before it. A link that goes through the mirror goes on there, and meets the
//! image of a solid as others meet the solid itself. The [`Shape`] knows nothing of that: a house on the ground ends in a
//! floor, which no air can come to, and below that there is nothing.

use super::Face;
use crate::geometry::{along, Grid, Shape, V3};

/// How far a way keeps off the mirror that it goes through, in cells: a face of the solid that lies there is no wall.
const OFF: f64 = 1e-3;

/// The sides of the domain that are mirrors.
pub(super) struct Mirrors {
    /// The axis that each of them lies across, its place along that, and the way from there into the domain.
    all: Vec<(usize, f64, f64)>,
    dx: f64,
}

/// A piece of a way with no mirror in it, folded back to where the solids are.
struct Piece {
    from: V3,
    to: V3,
    /// Where on the way it begins and ends.
    at: [f64; 2],
    /// The axes along which all is turned round there.
    turned: [bool; 3],
}

impl Mirrors {
    pub fn of(grid: &Grid, faces: &[[Face; 2]; 3]) -> Mirrors {
        let dims = grid.dims();
        let first = |a: usize| grid.origin[a] - 0.5 * grid.dx;
        let sides = (0..3).flat_map(|a| [(a, first(a), 1.0), (a, first(a) + dims[a] as f64 * grid.dx, -1.0)]);
        let all = sides.zip(faces.iter().flatten()).filter(|(_, f)| **f == Face::Symmetry).map(|(side, _)| side).collect();
        Mirrors { all, dx: grid.dx }
    }

    /// Where the solid is whose image is at `x`, and the axes along which all is turned round there.
    pub fn folded(&self, x: V3) -> (V3, [bool; 3]) {
        let (mut at, mut turned) = (x, [false; 3]);
        for &(k, place, into) in &self.all {
            if (at[k] - place) * into < 0.0 {
                at[k] = 2.0 * place - at[k];
                turned[k] = !turned[k];
            }
        }
        (at, turned)
    }

    /// The way from `a` to `b` between the mirrors that it goes through.
    fn pieces(&self, a: V3, b: V3) -> Vec<Piece> {
        let mut cuts = vec![0.0, 1.0];
        // (a way along a mirror goes through it nowhere)
        cuts.extend(self.all.iter().map(|&(k, place, _)| (place - a[k]) / (b[k] - a[k])).filter(|t| *t > 0.0 && *t < 1.0));
        cuts.sort_by(f64::total_cmp);
        let end = |t: f64| {
            let (mut p, _) = self.folded(along(a, b, t));
            for &(k, place, into) in &self.all {
                if (p[k] - place) * into < OFF * self.dx {
                    p[k] = place + into * OFF * self.dx;
                }
            }
            p
        };
        let piece = |t: &[f64]| Piece { from: end(t[0]), to: end(t[1]), at: [t[0], t[1]], turned: self.folded(along(a, b, 0.5 * (t[0] + t[1]))).1 };
        cuts.windows(2).filter(|t| t[1] - t[0] > 1e-9).map(piece).collect()
    }

    /// [`Shape::hit`] of `shape` and its images.
    pub fn hit(&self, shape: &dyn Shape, a: V3, b: V3) -> Option<f64> {
        self.pieces(a, b).iter().find_map(|p| Some(p.at[0] + (p.at[1] - p.at[0]) * shape.hit(p.from, p.to)?))
    }

    /// [`Shape::hit_surface`] of `shape` and its images.
    pub fn hit_surface(&self, shape: &dyn Shape, a: V3, b: V3) -> Option<u32> {
        self.pieces(a, b).iter().find_map(|p| shape.hit_surface(p.from, p.to))
    }

    /// [`Shape::hit_normal`] of `shape` and its images.
    pub fn hit_normal(&self, shape: &dyn Shape, a: V3, b: V3) -> Option<V3> {
        self.meets(shape, a, b).map(|(n, _)| n)
    }

    /// The same, and the axes along which that image is turned round.
    pub fn meets(&self, shape: &dyn Shape, a: V3, b: V3) -> Option<(V3, [bool; 3])> {
        self.pieces(a, b).iter().find_map(|p| {
            let n = shape.hit_normal(p.from, p.to)?;
            Some((std::array::from_fn(|k| if p.turned[k] { -n[k] } else { n[k] }), p.turned))
        })
    }
}

#[cfg(test)]
mod tests {
    use crate::case::Precision;
    use crate::geometry::{Grid, Shape, Sphere, TriMesh, V3};
    use crate::solver::{is_solid, Collision, Face, MovingWalls, Obstacle, Setup, Solver};

    /// A box between `lo` and `hi`, with a wedge for a roof, turned by `degrees` about its middle.
    fn house(lo: V3, hi: V3, degrees: f64) -> TriMesh {
        let middle = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
        let (sin, cos) = degrees.to_radians().sin_cos();
        let corner = |k: usize| {
            let [x, y, z] = [0, 1, 2].map(|a| if k >> a & 1 == 0 { lo[a] } else { hi[a] });
            // (narrower at the top)
            let by = if k >> 2 & 1 == 0 { 1.0 } else { 0.7 };
            let [x, y] = [by * (x - middle[0]), by * (y - middle[1])];
            [middle[0] + cos * x - sin * y, middle[1] + sin * x + cos * y, z]
        };
        let sides = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]];
        TriMesh::new(sides.iter().flat_map(|[a, b, c, d]| [[*a, *c, *b], [*a, *d, *c]]).map(|t| t.map(corner)).collect())
    }

    /// The upper half of a body that is alike above and below, standing on a mirror, has around it the flow that there is
    /// around the whole of it: each link meets the wall as far off, and so also the ones that go through the mirror. (Not to
    /// the last digit, for a way keeps off the mirror a little.)
    #[test]
    fn half_a_body_on_a_mirror_is_as_good_as_the_whole() {
        // the body from the middle of the domain up, or the image of that too
        let house = |whole: bool, degrees: f64| -> Box<dyn Shape> {
            let upper = house([4.3, 5.2, 8.0], [11.9, 10.6, 12.6], degrees);
            if !whole {
                return Box::new(upper);
            }
            let sides = upper.tris.iter().filter(|t| t.iter().any(|v| v[2] != 8.0));
            Box::new(TriMesh::new(sides.flat_map(|t| [*t, [t[0], t[2], t[1]].map(|v| [v[0], v[1], 16.0 - v[2]])]).collect()))
        };
        let ball = |_: bool| -> Box<dyn Shape> { Box::new(Sphere { c: [8.2, 7.9, 8.0], r: 3.7 }) };
        for collision in [Collision::Trt, Collision::Cumulant] {
            for body in [&(|w| house(w, 0.0)) as &dyn Fn(bool) -> Box<dyn Shape>, &|w| house(w, 90.0), &|w| house(w, 27.0), &ball] {
                let run = |whole: bool| {
                    let (dims, first) = if whole { ([18, 16, 16], 0.5) } else { ([18, 16, 8], 8.5) };
                    let mut s = Solver::with_moving_walls(
                        Setup {
                            grid: Grid::new(dims, [0.5, 0.5, first], 1.0),
                            collision,
                            faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]],
                            nu: 0.02,
                            smagorinsky: None,
                            obstacles: vec![Obstacle { shape: body(whole), measure: true }],
                            velocity: Box::new(|_| [0.05, 0.0, 0.0]),
                            ramp_steps: 0,
                            incompressible: false,
                            sponge: None,
                            precision: Precision::Double,
                        },
                        &MovingWalls::default(),
                    );
                    (0..60).for_each(|_| s.step());
                    s
                };
                let (half, whole) = (run(false), run(true));
                let mut links = 0;
                for i in 0..half.grid.n() {
                    let [x, y, z] = half.grid.coords3(i);
                    let j = whole.grid.idx(x, y, z + 8);
                    assert_eq!(half.flags[i], whole.flags[j]);
                    if is_solid(half.flags[i]) {
                        continue;
                    }
                    let (a, b) = (half.moments64(i), whole.moments64(j));
                    assert!((a.0 - b.0).abs() < 1e-5 && (0..3).all(|k| (a.1[k] - b.1[k]).abs() < 1e-5), "{collision:?} at {:?}: {a:?} and {b:?}", [x, y, z]);
                    if half.bnd[i] != u32::MAX {
                        let (p, q) = (half.qs[half.bnd[i] as usize], whole.qs[whole.bnd[j] as usize]);
                        assert!((0..half.lat.q).all(|d| (p[d] - q[d]).abs() < 1e-3), "{collision:?} at {:?}: {p:?} and {q:?}", [x, y, z]);
                        links += usize::from(z == 0);
                    }
                }
                assert!(links > 15, "{links} cells beside the foot");
            }
        }
    }
}
