// SPDX-License-Identifier: AGPL-3.0-or-later
//! Boundary values that follow a function of the position and the time
//! ([`fluidcraft_case::function`]) on a mesh: where each face of a patch is on its surface (its
//! distance from the middle and from the edge, the surface's hydraulic diameter) and what the function
//! gives there.
//!
//! The edge of a patch is made of the edges its faces share with faces of other patches, and only
//! those of no-slip walls when the patch meets any: the rim of a pipe's opening, the floor under an
//! inlet of a wind tunnel whose other sides the flow slides along. The hydraulic diameter is 4 A / P
//! with the patch's area A and the length P of that edge (F. M. White, *Fluid Mechanics*, "hydraulic
//! diameter"), so in a 2D mesh, whose front and back are no edge, it is twice the height of a channel.
#![allow(clippy::result_large_err)]

use crate::solver::err;
use fluidcraft_case::function::{Function, Place};
use fluidcraft_case::params;
use fluidcraft_case::setup::Boundary;
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::units::Dim;
use fluidcraft_mesh::geom::{add, dot, norm, scale, sub};
use fluidcraft_mesh::{Patch, PatchKind, PolyMesh};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

type V3 = [f64; 3];

/// The surface a patch makes, for the places on it.
#[derive(Debug)]
pub struct Surface {
    centre: V3,
    /// The edge, as pieces of straight line; empty when no function asks for it.
    edge: Vec<[V3; 2]>,
    width: f64,
    /// The places of the faces as the mesh was built, by the bits of their centres.
    known: HashMap<[u64; 3], Place>,
}

impl Surface {
    /// The surface of `patch`; with its edge when `with_edge`. `sticks` says which patches are no-slip
    /// walls. An error when the edge is asked for and there is none (a closed surface).
    pub fn new(mesh: &PolyMesh, patch: &Patch, with_edge: bool, sticks: &dyn Fn(&str) -> bool) -> Result<Surface, String> {
        let (areas, centres) = (mesh.face_areas(), mesh.face_centres());
        let (mut area, mut sum) = (0.0, [0.0; 3]);
        for f in patch.faces() {
            let a = norm(areas[f]);
            area += a;
            sum = add(sum, scale(centres[f], a));
        }
        let mut s = Surface { centre: scale(sum, 1.0 / area.max(1e-300)), edge: vec![], width: f64::NAN, known: HashMap::new() };
        if with_edge {
            s.edge = edge(mesh, patch, sticks);
            let length: f64 = s.edge.iter().map(|e| norm(sub(e[1], e[0]))).sum();
            if length <= 0.0 {
                return Err(format!("surface {} is closed: it has no edge to measure from", patch.name));
            }
            s.width = 4.0 * area / length;
        }
        s.known = patch.faces().map(|f| (centres[f].map(f64::to_bits), s.measure(centres[f]))).collect();
        Ok(s)
    }

    fn measure(&self, x: V3) -> Place {
        let to_edge = self.edge.iter().map(|e| to_line(x, *e)).fold(f64::INFINITY, f64::min);
        Place { at: x, radius: norm(sub(x, self.centre)), edge: to_edge, width: self.width }
    }

    /// The place of the face with centre `x` (of a mesh that moved: measured again).
    pub fn place(&self, x: V3) -> Place {
        self.known.get(&x.map(f64::to_bits)).copied().unwrap_or_else(|| self.measure(x))
    }
}

/// The distance from `x` to the straight line from `e[0]` to `e[1]`.
fn to_line(x: V3, e: [V3; 2]) -> f64 {
    let (d, r) = (sub(e[1], e[0]), sub(x, e[0]));
    let k = (dot(r, d) / dot(d, d).max(1e-300)).clamp(0.0, 1.0);
    norm(sub(r, scale(d, k)))
}

/// The edges that the faces of `patch` share with those of other patches (not the front and back of a
/// 2D mesh): with no-slip walls when there are any.
fn edge(mesh: &PolyMesh, patch: &Patch, sticks: &dyn Fn(&str) -> bool) -> Vec<[V3; 2]> {
    let around = |f: usize| {
        let p = mesh.face(f);
        (0..p.len()).map(move |i| (p[i], p[(i + 1) % p.len()])).map(|(a, b)| (a.min(b), a.max(b)))
    };
    // the edges of the patch, and whether a wall, or another patch, has them too
    let mut at: HashMap<_, (bool, bool)> = patch.faces().flat_map(around).map(|e| (e, (false, false))).collect();
    for other in mesh.patches().iter().filter(|p| p.name != patch.name && p.kind != PatchKind::Empty) {
        let wall = sticks(&other.name);
        for e in other.faces().flat_map(around) {
            if let Some(met) = at.get_mut(&e) {
                *met = (met.0 || wall, true);
            }
        }
    }
    let walls = at.values().any(|m| m.0);
    let mut of: Vec<_> = at.into_iter().filter(|(_, m)| if walls { m.0 } else { m.1 }).map(|(e, _)| e).collect();
    of.sort_unstable();
    let x = mesh.points();
    of.into_iter().map(|(a, b)| [x[a], x[b]]).collect()
}

/// What a function gave that is no number, to stop the run with; shared by the functions of a solver.
pub type Trouble = Arc<Mutex<Option<String>>>;

/// A function on a patch.
#[derive(Clone, Debug)]
pub struct OnPatch {
    f: Arc<Function>,
    on: Arc<Surface>,
    patch: String,
    /// What it is the function of, for the messages: `the function of speed at Inlet`.
    what: String,
    trouble: Trouble,
}

impl OnPatch {
    /// The value at the face with centre `x` at time `t`. Where the function has none, 0, and the run
    /// stops with [`Trouble`].
    pub fn at(&self, t: f64, x: V3) -> f64 {
        let v = self.f.at(&self.on.place(x), t);
        if v.is_finite() {
            return v;
        }
        let mut trouble = self.trouble.lock().unwrap_or_else(|e| e.into_inner());
        trouble.get_or_insert_with(|| no_value(&self.what, t, x));
        0.0
    }

    /// Whether the value changes with time.
    pub fn in_time(&self) -> bool {
        self.f.in_time()
    }

    /// The area and the value at time 0 of every face of the patch.
    fn start<'a>(&'a self, mesh: &'a PolyMesh) -> impl Iterator<Item = (f64, f64)> + 'a {
        let faces = mesh.patch(&self.patch).into_iter().flat_map(|p| p.faces());
        faces.map(move |f| (norm(mesh.face_areas()[f]), self.at(0.0, mesh.face_centres()[f])))
    }

    /// The mean of the values at the faces at time 0, by their areas.
    pub fn mean(&self, mesh: &PolyMesh) -> f64 {
        let (sum, area) = self.start(mesh).fold((0.0, 0.0), |s, (a, v)| (s.0 + a * v, s.1 + a));
        sum / area.max(1e-300)
    }

    /// The least and the largest value at the faces at time 0.
    pub fn range(&self, mesh: &PolyMesh) -> (f64, f64) {
        self.start(mesh).fold((f64::INFINITY, f64::NEG_INFINITY), |r, (_, v)| (r.0.min(v), r.1.max(v)))
    }

    /// The size of a speed, a flow rate or a total pressure to go by for the turbulence that comes in
    /// and the time step, with the number `value` the function takes the place of: the mean at the
    /// start; the number too, when that is more and the function changes with time (it may start from
    /// rest).
    pub fn size(&self, mesh: &PolyMesh, value: f64) -> f64 {
        let mean = self.mean(mesh).abs();
        if self.in_time() { mean.max(value.abs()) } else { mean }
    }

    /// What it gives at the start, for the run's notes, in the unit of the kind `dim`.
    fn note(&self, mesh: &PolyMesh, dim: Dim) -> String {
        let (least, most) = self.range(mesh);
        let unit = params::unit_of(dim);
        let show = |v: f64| format!("{} {unit}", params::show(sig4(v))).trim_end().to_string();
        let first = if least == most { format!("{} at the start", show(least)) } else { format!("{} to {} over the surface at the start, mean {}", show(least), show(most), show(self.mean(mesh))) };
        format!("{}: {first}{}", self.what, if self.in_time() { "; it changes with time" } else { "" })
    }
}

/// `v` with four figures.
fn sig4(v: f64) -> f64 {
    format!("{v:.3e}").parse().unwrap_or(v)
}

fn no_value(what: &str, t: f64, x: V3) -> String {
    format!("{what} has no value at ({:.4}, {:.4}, {:.4}) m, t = {t:.4} s: a division by zero or a root of a negative number there", x[0], x[1], x[2])
}

/// The functions of a region's boundaries, put on their patches as the solver asks for them.
pub struct Functions<'a> {
    /// Which patches are no-slip walls.
    sticks: &'a dyn Fn(&str) -> bool,
    /// The surfaces measured so far, by patch and with their edge or without.
    surfaces: HashMap<(String, bool), Arc<Surface>>,
    pub trouble: Trouble,
    /// What each function gives at the start, for the run's notes.
    pub notes: Vec<String>,
}

impl<'a> Functions<'a> {
    pub fn new(sticks: &'a dyn Fn(&str) -> bool) -> Functions<'a> {
        Functions { sticks, surfaces: HashMap::new(), trouble: Trouble::default(), notes: vec![] }
    }

    /// The function the number `field` of boundary `b` follows, on patch `patch` of `mesh`; `None` when
    /// it is a number. An error, at tree node `node`, when it was not read or has no value at a face at
    /// the start.
    pub fn on(&mut self, mesh: &PolyMesh, patch: &str, b: &Boundary, field: &str, node: &str) -> Result<Option<OnPatch>, SolverError> {
        const HINT: &str = "write a function that has a value on the whole surface, e.g. max(z, 0 m) under a root (boundary.function)";
        let (Some(v), Some((dim, ..)), Some(patch)) = (b.function_of(field), b.takes_function(field), mesh.patch(patch)) else { return Ok(None) };
        let f = v.function().map_err(|e| err(format!("boundary {}: {e}", b.name), node, "the functions are read from the case when the run starts"))?.clone();
        let with_edge = f.needs_edge();
        let key = (patch.name.clone(), with_edge);
        let on = match self.surfaces.get(&key) {
            Some(s) => s.clone(),
            None => {
                let s = Surface::new(mesh, patch, with_edge, self.sticks).map_err(|e| err(format!("boundary {}: the function of {field}: {e}", b.name), node, "use x, y, z or radius on a closed surface"))?;
                self.surfaces.entry(key).or_insert(Arc::new(s)).clone()
            }
        };
        let made = OnPatch { f, on, patch: patch.name.clone(), what: format!("the function of {field} at {}", b.name), trouble: self.trouble.clone() };
        if let Some(x) = patch.faces().map(|i| mesh.face_centres()[i]).find(|x| !made.f.at(&made.on.place(*x), 0.0).is_finite()) {
            return Err(err(no_value(&made.what, 0.0, x), node, HINT));
        }
        self.notes.push(made.note(mesh, dim));
        Ok(Some(made))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::params::Values;
    use fluidcraft_case::setup::BoundaryKind;
    use fluidcraft_mesh::block::BlockMesh;

    /// A channel 4 long, 2 high (y) and 1 deep (z), its floor and roof walls, its sides not.
    fn channel(n: [usize; 3]) -> PolyMesh {
        BlockMesh::new(n, [0.0; 3], [4.0, 2.0, 1.0]).build().unwrap()
    }

    fn surface(mesh: &PolyMesh, patch: &str, walls: &[&str]) -> Result<Surface, String> {
        Surface::new(mesh, mesh.patch(patch).unwrap(), true, &|n| walls.contains(&n))
    }

    #[test]
    fn a_place_is_measured_from_the_middle_and_the_walls() {
        let m = channel([2, 8, 4]);
        let s = surface(&m, "xmin", &["ymin", "ymax"]).unwrap();
        // two walls of length 1 around an opening of 2: 4 · 2 / 2, twice the height
        assert!((s.width - 4.0).abs() < 1e-12, "{}", s.width);
        let p = s.place([0.0, 0.125, 0.375]);
        assert!((p.edge - 0.125).abs() < 1e-12 && (p.radius - (0.875f64.powi(2) + 0.125f64.powi(2)).sqrt()).abs() < 1e-12, "{p:?}");
        // a floor alone: the distance is from the floor, wherever the roof is
        let s = surface(&m, "xmin", &["ymin"]).unwrap();
        assert!((s.place([0.0, 1.875, 0.5]).edge - 1.875).abs() < 1e-12 && (s.width - 8.0).abs() < 1e-12);
        // no wall at all: from any edge, with all of it around
        let s = surface(&m, "xmin", &[]).unwrap();
        assert!((s.place([0.0, 1.875, 0.5]).edge - 0.125).abs() < 1e-12 && (s.width - 4.0 * 2.0 / 6.0).abs() < 1e-12);
        assert!((s.place([0.0, 1.0, 0.875]).edge - 0.125).abs() < 1e-12);
        // a place the mesh did not have as it was built is measured then
        assert!((s.place([0.0, 1.0, 0.95]).edge - 0.05).abs() < 1e-12);
    }

    #[test]
    fn a_function_has_a_value_at_every_face() {
        let m = channel([2, 8, 4]);
        let sticks = |n: &str| n.starts_with('y');
        let mut all = Functions::new(&sticks);
        let mut b = Boundary { kind: BoundaryKind::Inlet { speed: 3.0, direction: [1.0, 0.0, 0.0], given: Default::default() }, ..Boundary::default_wall("xmin") };
        assert!(all.on(&m, "xmin", &b, "speed", "n").unwrap().is_none(), "a number");
        let read = |b: &mut Boundary, e: &str| {
            b.set_function("speed", Some(e));
            b.read_functions(&Values::of(&[])).unwrap();
        };
        b.set_function("speed", Some("value"));
        assert!(all.on(&m, "xmin", &b, "speed", "n").unwrap_err().message.contains("was not"), "not read yet");
        read(&mut b, "1.5 * value * (1 - (1 - 4 * edge / width)^2)");
        let f = all.on(&m, "xmin", &b, "speed", "n").unwrap().unwrap();
        // the parabola between two plates: its mean over 8 strips is a little above that of the curve
        assert!((f.at(0.0, [0.0, 0.875, 0.125]) - 4.5 * (1.0 - 0.125f64.powi(2))).abs() < 1e-12 && !f.in_time());
        assert!((f.mean(&m) - 3.0 * (1.0 + 0.5 / 64.0)).abs() < 1e-12, "{}", f.mean(&m));
        assert_eq!(all.notes, vec!["the function of speed at xmin: 1.055 m/s to 4.43 m/s over the surface at the start, mean 3.023 m/s"]);
        // one that starts from rest is sized by its number
        read(&mut b, "value * min(t / 1 s, 1)");
        let f = all.on(&m, "xmin", &b, "speed", "n").unwrap().unwrap();
        assert!(f.in_time() && f.mean(&m) == 0.0 && f.size(&m, 3.0) == 3.0 && (f.at(0.5, [0.0, 1.0, 0.5]) - 1.5).abs() < 1e-12);
        // no value at the start is refused, no value later stops the run
        read(&mut b, "value * sqrt((y - 1 m) / 1 m)");
        let e = all.on(&m, "xmin", &b, "speed", "regions/R/boundaries/Inlet").unwrap_err();
        assert!(e.message.contains("the function of speed at xmin") && e.message.contains("0.1250"), "{}", e.message);
        read(&mut b, "value * sqrt(1 - t / 1 s)");
        let f = all.on(&m, "xmin", &b, "speed", "n").unwrap().unwrap();
        assert!(all.trouble.lock().unwrap().is_none());
        assert_eq!(f.at(2.0, [0.0, 1.0, 0.5]), 0.0);
        assert!(all.trouble.lock().unwrap().as_ref().unwrap().contains("t = 2.0000 s"));
    }
}
