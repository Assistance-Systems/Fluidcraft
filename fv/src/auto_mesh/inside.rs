// SPDX-License-Identifier: AGPL-3.0-or-later
//! The automated mesh of the fluid inside the parts: the flow through a pipe, a duct, a valve or
//! a tank.
//!
//! [`plan`] is the plan of a mesh around the parts ([`super::plan_with`]) with its sizes taken
//! from the width of the passages, where a flow around a body has the body's length. That width is
//! the hydraulic diameter 4 V / A of the fluid, its volume V over the area A of its walls: the
//! diameter of a round pipe, and twice the distance between two plates.
//!
//! * **Base size**: a sixteenth of it, from wall to wall (an eighth at the Draft fidelity, half a sixteenth at Final).
//! * **Gap refinement**: 8 cells across a passage narrower than that (4 at Draft, 16 at Final): the same passages get finer cells
//!   at every fidelity, those narrower than half the hydraulic diameter, and all cells halve from one fidelity to the next.
//! * **Openings**: as many cells across each, also where a small one opens into a wide space.
//! * **Prism layers**: on the walls the flow sticks to, the first one sized from the friction in a
//!   pipe where the flow is fastest.
//! * **No wake refinement.**
//!
//! The mesh is the trimmed one: an octree over the box around the fluid whose cells inside the
//! fluid are kept ([`fluidcraft_mesh::octree::OctreeSpec::volumes`]).

use super::{bounds, plan_in, AutoMeshControls, Flow, MeshPlan, Room};
use fluidcraft_case::setup::MeshLevel;
use fluidcraft_mesh::merge::{merge_faces, ANY_FOLD};
use fluidcraft_mesh::octree::OctreeSpec;
use fluidcraft_mesh::{MeshError, PatchKind, PolyMesh, V3};
use std::borrow::Cow;

/// Base cells across the hydraulic diameter.
pub(super) const ACROSS: f64 = 16.0;
/// Cells across a narrow passage, and across an opening, at the fidelity Standard.
const PER_GAP: f64 = 8.0;

/// Cells across a narrow passage, and across an opening: twice as many at each fidelity as at the one before it, as of the base size. With
/// the same number at all of them a part with narrow passages had as many cells at Draft as at Standard, and the two runs
/// told nothing of what the cells in there do to the answer.
pub(super) fn per_gap(level: MeshLevel) -> f64 {
    PER_GAP / level.cell_factor()
}

/// Why the other meshers refuse a plan of the inside.
pub(super) const TRIMMED_ONLY: &str = "the fluid inside the parts is meshed with trimmed hexahedra so far: choose the trimmed mesher";
pub(super) const NOT_ADAPTIVE: &str = "adaptive mesh quality is for the flow around the parts: switch it off for the fluid inside them";

/// What a surface of the fluid is to its mesh.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bound {
    /// A wall the flow sticks to, which gets the prism layers.
    Wall,
    /// No boundary of the fluid by itself: the outside of a part with a hollow, or a lid the flow
    /// passes on its way from one part to the next. Where parts meet unevenly it is a wall.
    Hidden,
    /// A plane the flow slides along (symmetry, a slip wall): the layers of the walls beside it
    /// end on it.
    Slip,
    /// Where the flow comes in or goes out.
    Opening,
}

/// One surface of the fluid.
#[derive(Clone, Debug)]
pub struct Side {
    /// The patch it makes. Sides of one name follow each other and make one patch.
    pub name: String,
    /// Its triangles (m), their normals into the fluid.
    pub tris: Vec<[V3; 3]>,
    pub bound: Bound,
}

/// The fluid inside the parts, by the surfaces that bound it.
#[derive(Clone, Debug, Default)]
pub struct Fluid {
    /// The walls before the openings.
    pub sides: Vec<Side>,
    /// The volumes of fluid, each the sides that close it. They may touch and overlap.
    pub volumes: Vec<Vec<usize>>,
    /// The solids in and around the fluid, each the sides that close it.
    pub solids: Vec<Vec<usize>>,
    /// Its volume, m³.
    pub volume: f64,
    /// Its hydraulic diameter 4 V / A, m.
    pub diameter: f64,
    /// The hydraulic diameter where the flow is fastest, m: the speed of the plan's [`Flow`] is the
    /// speed there.
    pub throat: f64,
}

/// What a plan of a mesh inside the parts has besides ([`MeshPlan::inside`]). The numbers are those
/// of the plan's `parts`, which are the sides of the fluid.
#[derive(Clone, Debug, PartialEq)]
pub struct Within {
    pub volumes: Vec<Vec<usize>>,
    pub solids: Vec<Vec<usize>>,
    /// What each side is.
    pub bounds: Vec<Bound>,
    /// The hydraulic diameter of each opening, m (0 for the other sides).
    pub widths: Vec<f64>,
    /// The volume of the fluid, m³.
    pub volume: f64,
    /// The hydraulic diameter where the flow is fastest, m.
    pub throat: f64,
}

/// Distance from the wall (m) of y⁺ = `y_plus` in a smooth pipe of `diameter` with the mean speed of
/// `flow`: u_τ = U √(f / 8), with Darcy's friction factor f = 64 / Re of a laminar flow and Petukhov's
/// (0.790 ln Re − 1.64)⁻² of a turbulent one (Incropera and DeWitt, Fundamentals of Heat and Mass
/// Transfer, equations 8.19 and 8.21).
pub fn wall_distance(flow: Flow, diameter: f64, y_plus: f64) -> f64 {
    let speed = flow.speed.abs();
    let re = (speed * diameter / flow.nu.max(1e-12)).max(1.0);
    let f = if re < 2300.0 { 64.0 / re } else { (0.790 * re.ln() - 1.64).powi(-2) };
    y_plus * flow.nu / (speed * (f / 8.0).sqrt()).max(1e-12)
}

/// Plan the mesh of `fluid`. `base_size` 0 and `prism_layers` 0 let FluidCraft choose them.
pub fn plan(fluid: &Fluid, base_size: f64, prism_layers: usize, controls: &AutoMeshControls, flow: Flow) -> Result<MeshPlan, String> {
    if let Some(e) = controls.problem() {
        return Err(e);
    }
    let parts: Vec<(String, Vec<[V3; 3]>)> = fluid.sides.iter().map(|s| (s.name.clone(), s.tris.clone())).collect();
    let bounding: Vec<_> = fluid.volumes.iter().flatten().filter_map(|&k| parts.get(k)).cloned().collect();
    let (min, max) = bounds(&bounding).ok_or("the parts enclose no fluid")?;
    if !(fluid.diameter > 0.0 && fluid.throat > 0.0) {
        return Err("the fluid inside the parts has no size".into());
    }
    let within = Within {
        volumes: fluid.volumes.clone(),
        solids: fluid.solids.clone(),
        bounds: fluid.sides.iter().map(|s| s.bound).collect(),
        widths: fluid.sides.iter().map(|s| if s.bound == Bound::Opening { width(&s.tris) } else { 0.0 }).collect(),
        volume: fluid.volume,
        throat: fluid.throat,
    };
    Ok(plan_in(parts, &Room { min, max, length: fluid.diameter, within: Some(&within) }, base_size, prism_layers, controls, flow))
}

/// The hydraulic diameter of an opening (m): four times the area of the flat surface over the length
/// of its rim, the edges only one of its triangles has.
fn width(tris: &[[V3; 3]]) -> f64 {
    let (area, rim) = fluidcraft_mesh::geom::area_and_rim(tris);
    if rim > 0.0 {
        4.0 * area / rim
    } else {
        0.0
    }
}

impl Within {
    /// The cell size on side `i` of the plan when nothing else is asked for: the surface cell size
    /// `size`, or what puts `across` cells ([`per_gap`]) across an opening narrower than that (no finer than
    /// `floor`).
    pub(super) fn largest(&self, i: usize, across: f64, size: f64, floor: f64) -> f64 {
        match self.widths.get(i) {
            Some(&w) if w > 0.0 => size.min((w / across).max(floor)),
            _ => size,
        }
    }

    /// Whether side `i` bounds the fluid by itself.
    pub fn bounds_the_fluid(&self, i: usize) -> bool {
        self.bounds.get(i).is_some_and(|b| *b != Bound::Hidden)
    }

    /// Whether the flow sticks to side `i`, so that it gets the prism layers.
    pub(super) fn sticks(&self, i: usize) -> bool {
        matches!(self.bounds.get(i), Some(Bound::Wall | Bound::Hidden))
    }

    /// The name side `i` is meshed under: its own, or for the second of a name and those after it one
    /// that no other has.
    pub(super) fn patch_name(&self, parts: &[(String, Vec<[V3; 3]>)], i: usize) -> String {
        let name = &parts[i].0;
        match parts[..i].iter().filter(|p| p.0 == *name).count() {
            0 => name.clone(),
            n => format!("{name}\u{1}{n}"),
        }
    }

    /// The solids that stand in the fluid, not those round it.
    pub fn standing(&self) -> Vec<Vec<usize>> {
        self.solids.iter().filter(|solid| !self.volumes.iter().flatten().any(|i| solid.contains(i))).cloned().collect()
    }

    /// The sides of a plan with only those that bound the fluid: the others without triangles.
    pub(super) fn in_the_fluid<'a>(&self, parts: &'a [(String, Vec<[V3; 3]>)]) -> Cow<'a, [(String, Vec<[V3; 3]>)]> {
        if !self.bounds.contains(&Bound::Hidden) {
            return Cow::Borrowed(parts);
        }
        Cow::Owned(parts.iter().zip(&self.bounds).map(|(p, b)| if *b == Bound::Hidden { (p.0.clone(), vec![]) } else { p.clone() }).collect())
    }

    /// The cells of the base size `base` in the box `min` to `max`, m along each axis: a little larger
    /// or smaller than that, since they fit the box ([`fit`]).
    pub fn cell(&self, min: V3, max: V3, base: f64) -> V3 {
        [0, 1, 2].map(|a| base * fit((max[a] - min[a]) / base).1)
    }

    /// Make `spec`, the octree of the sizes of a plan with the base size `base`, the one that fills
    /// the fluid.
    pub(super) fn fill(&self, spec: &mut OctreeSpec, base: f64) {
        for (i, s) in spec.surfaces.iter_mut().enumerate() {
            s.remove_inside = self.solids.iter().any(|g| g.contains(&i));
            if self.bounds.get(i) == Some(&Bound::Hidden) {
                s.size = None;
            }
        }
        spec.volumes = self.volumes.clone();
        spec.joined = self.solids.clone();
        spec.open = (0..self.bounds.len()).filter(|&i| self.bounds[i] == Bound::Opening).collect();
        spec.fill = Some(base);
        // the box fits the fluid, so that the walls along the axes lie on the cells' faces, and its
        // cells are a little larger or smaller than asked for: the sizes go with them, or the
        // octree would halve cells that are hardly too large
        let fits = [0, 1, 2].map(|a| fit((spec.max[a] - spec.min[a]) / base));
        spec.root = Some(fits.map(|f| f.0));
        let stretch = fits.iter().fold(1.0, |s: f64, f| s.max(f.1));
        for h in spec.surfaces.iter_mut().filter_map(|s| s.size.as_mut()).chain(spec.fill.as_mut()) {
            *h *= stretch;
        }
        let zones = spec.boxes.iter_mut().map(|z| &mut z.size).chain(spec.spheres.iter_mut().map(|z| &mut z.size)).chain(spec.cylinders.iter_mut().map(|z| &mut z.size));
        zones.chain(spec.turned_boxes.iter_mut().map(|z| &mut z.size)).for_each(|h| *h *= stretch);
    }

    /// Say what the patches of the octree's mesh are, for the prism layers: those beside a plane the
    /// flow slides along stand on it.
    pub(super) fn slide(&self, parts: &[(String, Vec<[V3; 3]>)], mesh: &mut PolyMesh) {
        let slips: Vec<String> = (0..parts.len()).filter(|&i| self.bounds[i] == Bound::Slip).map(|i| self.patch_name(parts, i)).collect();
        if !slips.is_empty() {
            mesh.name_patches(|p| (p.name.clone(), if slips.contains(&p.name) { PatchKind::Patch } else { p.kind }));
        }
    }

    /// Give every cell of `mesh`, with its prism layers, one face on each flat side it ends on (the
    /// openings, the planes the flow slides along). A wall face with several edges on the rim of an
    /// opening grows layers with as many faces there side by side, each off to the side of the
    /// cell it closes, and the three faces of a step's corner lie across each other once they are
    /// snapped to one plane. They stay apart where the cell has nothing else to its sides (a sliver
    /// between the rim and one neighbour): a gradient needs a value in every direction ([`spread`]).
    pub(super) fn one_face_each(&self, parts: &[(String, Vec<[V3; 3]>)], mesh: PolyMesh) -> Result<PolyMesh, MeshError> {
        let flat: Vec<String> = (0..parts.len()).filter(|&i| !self.sticks(i)).map(|i| self.patch_name(parts, i)).collect();
        let flat: Vec<&str> = flat.iter().map(String::as_str).collect();
        merge_faces(&mesh, &flat, ANY_FOLD, |c, faces, centre| {
            let others = mesh.cell_faces(c).iter().filter(|f| !faces.contains(f)).map(|&f| if f < mesh.n_internal_faces() { mesh.cell_centres()[mesh.owner()[f] + mesh.neighbour()[f] - c] } else { mesh.face_centres()[f] });
            spread(mesh.cell_centres()[c], others.chain([centre])) > LEAST_SPREAD
        })
        .map(|m| m.0)
    }

    /// Give the patches of the finished mesh the names of the surfaces they are, one patch for each.
    pub(super) fn name(&self, mesh: &mut PolyMesh) {
        mesh.name_patches(|p| (p.name.split('\u{1}').next().unwrap_or_default().to_string(), p.kind));
    }
}

/// The least [`spread`] of the places around a cell for a gradient to be fitted through them.
const LEAST_SPREAD: f64 = 0.1;

/// How well the places `around` surround `x`: 0 where they all lie in one plane through it (a gradient
/// fitted through their values says nothing about the direction across the plane), about 2 for the
/// six neighbours of a cube. The least eigenvalue of Σ d dᵀ, d the directions to them.
fn spread(x: V3, around: impl Iterator<Item = V3>) -> f64 {
    let mut a = [[0.0; 3]; 3];
    for y in around {
        let d = [0, 1, 2].map(|k| y[k] - x[k]);
        let l = fluidcraft_mesh::geom::norm(d).max(1e-300);
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += d[i] / l * d[j] / l;
            }
        }
    }
    // the roots of the characteristic polynomial (O. K. Smith, "Eigenvalues of a symmetric 3 × 3
    // matrix", Comm. ACM 4 (1961) 168)
    let mean = (a[0][0] + a[1][1] + a[2][2]) / 3.0;
    let off = a[0][1].powi(2) + a[0][2].powi(2) + a[1][2].powi(2);
    let p = (((0..3).map(|i| (a[i][i] - mean).powi(2)).sum::<f64>() + 2.0 * off) / 6.0).sqrt();
    if p < 1e-12 {
        return mean;
    }
    let b = |i: usize, j: usize| (a[i][j] - if i == j { mean } else { 0.0 }) / p;
    let det = b(0, 0) * (b(1, 1) * b(2, 2) - b(1, 2) * b(2, 1)) - b(0, 1) * (b(1, 0) * b(2, 2) - b(1, 2) * b(2, 0)) + b(0, 2) * (b(1, 0) * b(2, 1) - b(1, 1) * b(2, 0));
    let angle = (0.5 * det).clamp(-1.0, 1.0).acos() / 3.0;
    mean + 2.0 * p * (angle + 2.0 * std::f64::consts::PI / 3.0).cos()
}

/// The most halvings from the root cells to the base size: root cells of 64 base cells, so that the
/// box around a long bent pipe has few of them.
const HALVINGS: u32 = 6;
/// How far the cells along an axis may be from the size asked for to have larger root cells.
const FIT: f64 = 0.04;

/// Root cells along an axis `cells` base sizes long, and the size their halves come to over the base
/// size: the largest root cells whose halves are within [`FIT`] of it, or, on a short axis where none
/// are, as many cells as come nearest.
fn fit(cells: f64) -> (usize, f64) {
    let at = |k: u32| {
        let h = f64::from(1u32 << k);
        let n = (cells / h).round().max(1.0);
        (n as usize, cells / (h * n))
    };
    (0..=HALVINGS).rev().map(at).find(|f| (f.1 - 1.0).abs() <= FIT).unwrap_or_else(|| at(0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_root_cells_fit_the_fluid() {
        // a long pipe: 1000 base cells are 125 root cells of 8, or 16 of 62.5 rounded to 64
        assert_eq!(fit(1000.0), (16, 1000.0 / 1024.0));
        assert_eq!(fit(16.0), (1, 1.0));
        assert_eq!(fit(17.6), (9, 17.6 / 18.0));
        assert_eq!(fit(16.4), (1, 16.4 / 16.0));
        // short axes take what comes nearest
        assert_eq!(fit(8.5), (9, 8.5 / 9.0));
        assert_eq!(fit(0.3), (1, 0.3));
    }

    #[test]
    fn places_all_around_give_a_gradient_and_places_in_a_plane_do_not() {
        let six = [[1.0, 0.0, 0.0], [-2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 3.0], [0.0, 0.0, -1.0]];
        assert!((spread([0.0; 3], six.into_iter()) - 2.0).abs() < 1e-9);
        // a sliver: above, below and on one side, the last a little off the plane of the others
        let sliver = [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0], [-1.0, 0.1, 0.0]];
        let s = spread([0.0; 3], sliver.into_iter());
        assert!((0.0..0.01).contains(&s), "{s}");
        // the least eigenvalue whichever way the places are turned: 2, 1 and 0.5 along the diagonals
        let r = 0.5_f64.sqrt();
        let turned = [[r, r, 0.0], [-r, -r, 0.0], [r, -r, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]];
        assert!((spread([0.0; 3], turned.into_iter()) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn the_wall_distance_follows_the_friction_of_a_pipe() {
        let flow = |speed: f64| Flow { speed, nu: 1e-6, y_plus: 1.0, resolve_wall: false, inviscid: false };
        // laminar: τ = 8 μ U / D, so y = ν / √(8 ν U / D)
        let y = wall_distance(flow(0.01), 0.1, 1.0);
        assert!((y - 1e-6 / (8.0 * 1e-6 * 0.01 / 0.1_f64).sqrt()).abs() < 1e-12);
        // Re = 10⁵: f = 0.0180 (Moody's chart for a smooth pipe), u_τ = 0.0474 m/s
        let y = wall_distance(flow(1.0), 0.1, 1.0);
        assert!((y - 1e-6 / 0.0474).abs() < 0.02 * y, "{y}");
    }
}
