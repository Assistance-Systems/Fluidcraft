// SPDX-License-Identifier: AGPL-3.0-or-later
//! The advancing layer mesher: layers that grow out from an even mesh of the part's surface, and
//! polyhedra in the room that is left.
//!
//! The other meshers start with the cells of the space, cut or move them onto the part and make
//! room for the layers afterwards. A sharp edge then falls where the cells happen to be, and the
//! layers get what room there is. Here the order is the other way round, the one of the
//! "advancing layer mesher" of STAR-CCM+:
//!
//! 1. [`unite`] makes one surface of parts that run through each other, and [`surface`] even triangles on the part, with its sharp edges as lines of mesh edges and its
//!    corners as mesh points.
//! 2. [`stack`]: every point moves out into the fluid, at a sharp edge to where the faces that meet
//!    there cross when moved out. The layers lie between.
//! 3. [`fill`]: the room outside is filled with tetrahedra that fit the outside of the layers
//!    exactly, as fine as the octree of the automated mesher asks for.
//! 4. [`cells`]: a polyhedron round every point of those, and under each of its wall faces a stack
//!    of prisms down to the part.

pub mod cells;
pub mod delaunay;
pub mod fill;
pub mod stack;
pub mod surface;
pub mod unite;

use crate::layers::LayerReport;
use crate::octree::{bcc_lattice, OctreeSpec};
use crate::progress::{Progress, Stage};
use crate::{MeshError, PolyMesh, V3};

/// One surface of a part.
pub struct Skin {
    pub name: String,
    pub triangles: Vec<[V3; 3]>,
    /// The cell size on each triangle, m.
    pub sizes: Vec<f64>,
    /// Whether it gets the layers.
    pub layers: bool,
}

/// The layers asked for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stack {
    pub layers: usize,
    /// Thickness of the layer on the wall, m.
    pub first: f64,
    /// Each layer this many times the one below it.
    pub ratio: f64,
}

impl Stack {
    pub fn total(&self) -> f64 {
        (0..self.layers).map(|k| self.first * self.ratio.powi(k as i32)).sum()
    }
}

/// The most points of the surface mesh.
const MOST_SURFACE_POINTS: usize = 2_000_000;

/// Faces further than this off orthogonal have the points round them moved, degrees.
const LIMIT: f64 = 60.0;
const SWEEPS: usize = 20;

/// Mesh the room round `skins`. `spec` gives the domain and the sizes in it, its surfaces standing
/// for how fine the cells near the parts are.
pub fn generate(skins: &[Skin], spec: &OctreeSpec, stack: &Stack, progress: &Progress) -> Result<(PolyMesh, LayerReport), MeshError> {
    let dbg = std::env::var("FC_DBG_ALM").is_ok();
    let clock = std::time::Instant::now();
    let say = |what: &str| {
        if dbg {
            eprintln!("{:7.2} s {what}", clock.elapsed().as_secs_f64());
        }
    };
    let (lo, hi) = (spec.min, spec.max);
    let mut soup = unite::Soup::default();
    for (i, s) in skins.iter().enumerate() {
        soup.tris.extend(&s.triangles);
        soup.from.extend(s.sizes.iter().map(|&h| (i as u32, h)));
    }
    let mut soup = unite::unite(soup);
    let feet = unite::stand(&mut soup, lo, hi);
    say(&format!("parts: {} triangles, {feet} feet", soup.tris.len()));
    let reference = surface::Reference::new(&soup, lo, hi)?;
    let mut m = surface::remesh(&reference, MOST_SURFACE_POINTS, progress)?;
    surface::check(&m, &reference)?;
    say(&format!("surface: {} points, {} triangles", m.x.len(), m.tris.len()));
    if let Ok(at) = std::env::var("FC_DBG_AT") {
        let c: Vec<f64> = at.split(',').filter_map(|v| v.parse().ok()).collect();
        for t in m.live().filter(|&t| m.tri(t).iter().any(|p| (0..3).all(|a| (p[a] - c[a]).abs() < c[3]))) {
            eprintln!("  {:?} {:.4?} {:.2?}", m.tris[t as usize], m.tri(t), surface::unit(surface::normal_of(m.tri(t))));
        }
    }
    let n = if skins.iter().any(|s| s.layers) { stack.layers } else { 0 };
    let total = if n > 0 { stack.total() } else { 0.0 };
    let patch = |region: u32| reference.patch[region as usize];
    let mut fronts = if n > 0 { stack::grow(&m, lo, hi, total, |r| skins[patch(r) as usize].layers) } else { stack::Fronts { reach: vec![[0.0; 3]; m.x.len()], share: vec![0.0; m.x.len()] } };
    say("stacks");
    let lattice = bcc_lattice(&even(spec), progress)?;
    say(&format!("lattice: {} points", lattice.points.len()));
    let core = fill::fill(&mut m, &mut fronts, &lattice, lo, hi, progress)?;
    drop(lattice);
    say(&format!("core: {} points", core.d.x.len()));
    progress.at(Stage::Layers, 0.0);
    let mut levels = vec![0.0; n + 1];
    for k in 0..n {
        levels[k + 1] = levels[k] + stack.first * stack.ratio.powi(k as i32) / total;
    }
    if n > 0 {
        levels[n] = 1.0;
    }
    let names: Vec<String> = skins.iter().map(|s| s.name.clone()).collect();
    let mut made = cells::cells(&m, &fronts, &core, &levels, &names, patch, lo, hi)?;
    say(&format!("cells: {}", made.mesh.n_cells()));
    let (smooth, done) = crate::optimise::improve(&made.mesh, LIMIT, SWEEPS);
    made.mesh = smooth;
    say(&format!("smoothed: {done:?}"));
    // on a surface with layers
    let layered = |t: u32| skins[patch(m.region[t as usize]) as usize].layers;
    let used: Vec<f64> = (0..m.x.len()).filter(|&p| !m.of[p].is_empty() && m.of[p].iter().all(|&t| layered(t))).map(|p| fronts.share[p]).collect();
    let thin = m.live().filter(|&t| layered(t) && m.tris[t as usize].iter().map(|&p| fronts.share[p as usize]).sum::<f64>() < 1.5).count();
    let report = if n == 0 {
        LayerReport::default()
    } else {
        LayerReport {
            layers: n,
            prism_cells: made.prisms,
            thickness: total,
            thinned_points: used.iter().filter(|&&s| s < 1.0 - 1e-9).count(),
            min_share: used.iter().copied().fold(1.0, f64::min),
            // two triangles of the front to each wall face
            thin_faces: thin / 2,
            ..Default::default()
        }
    };
    Ok((made.mesh, report))
}

/// `spec` with its sizes a little larger where the domain is no whole number of base sizes long: the
/// octree halves its cells along each axis by itself until they are no larger than asked, and a root
/// cell a hundredth too long along one axis would make cells half as long along that one.
fn even(spec: &OctreeSpec) -> OctreeSpec {
    let mut s = spec.clone();
    let longest = (0..3).map(|a| { let n = (spec.max[a] - spec.min[a]) / spec.base_size; n / n.round().max(1.0) }).fold(1.0, f64::max);
    if longest < 1.3 {
        let k = longest * (1.0 + 1e-9);
        s.surfaces.iter_mut().filter_map(|x| x.size.as_mut()).for_each(|h| *h *= k);
        s.boxes.iter_mut().for_each(|x| x.size *= k);
        s.spheres.iter_mut().for_each(|x| x.size *= k);
        s.cylinders.iter_mut().for_each(|x| x.size *= k);
    }
    s
}
