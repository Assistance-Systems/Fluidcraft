// SPDX-License-Identifier: AGPL-3.0-or-later
//! Overset assembly: which cells are solved, which are interpolated, and from where.
//!
//! # Method
//!
//! Components are in priority order (background first). A component with an overset boundary
//! hands over to the meshes behind it across a band of cells; the band's width is the
//! **overlap**, counted in cell layers of the body mesh from its overset boundary.
//!
//! 1. *Depth.* In each body mesh, the cells next to the overset boundary have depth 0, their
//!    neighbours depth 1 and so on (breadth-first over faces).
//! 2. *Holes.* A cell of a lower-priority mesh is a hole if its centre is inside the solid of a
//!    higher-priority body (its wall patches), or if it lies in a cell of a higher-priority body
//!    whose depth is at least the overlap. So the body mesh is responsible near the body, the
//!    background further out, and in between both are solved.
//! 3. *Fringes.* The body cells with depth below the number of fringe layers are fringe cells
//!    (they take over the background's values at the edge of the body mesh). Around every hole,
//!    the same number of layers of active cells become fringe cells.
//! 4. *Donors.* Each fringe cell's centre is located in the other meshes, highest priority
//!    first; the first cell that is active becomes the donor. Without an active donor the fringe
//!    cell is an orphan (no donor at all) or depends on another fringe (a chain).
//! 5. *Automatic overlap.* Unless the user fixes it, the overlap is the smallest number of layers
//!    for which every fringe cell has an active donor, plus one layer of margin. The choice is
//!    reported as a [`Resolved`] value with its rule.
//!
//! Two fringe layers (the default) keep the gradient of the first solved cell free of hole
//! values, which the second-order face reconstruction needs.
//!
//! The interpolation from donors is a quadratic least-squares fit over two rings of solved
//! cells around the donor. Quadratic (not linear) matters: with an overlap of a fixed number of
//! cells, the interpolation error at the fringes is amplified by about the inverse overlap
//! width (one over h), so linear interpolation (error h²) would make the whole solution only
//! first order; quadratic (error h³) keeps it second order (Chesshire & Henshaw 1990). Where
//! the fit is badly conditioned it falls back to linear, then to bounded inverse distance.

use crate::composite::Composite;
use crate::issue::{Finding, Severity};
use crate::transform::Rigid;
use fluidcraft_case::{Input, Resolved};
use fluidcraft_fv::solve::{self, Controls, SolveInfo};
use fluidcraft_fv::{CellConstraint, FvMesh, LduMatrix};
use fluidcraft_mesh::geom::{dot, norm, sub, V3};
use fluidcraft_mesh::search::{Aabb, CellIndex, SurfaceIndex};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use rayon::prelude::*;
use std::collections::VecDeque;

/// What the solver does with a cell.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum CellKind {
    /// Solved.
    Active = 0,
    /// Interpolated from a donor on another mesh.
    Fringe = 1,
    /// Inside a body or covered by a finer mesh; not solved, not shown.
    Hole = 2,
    /// Needs a donor but none was found.
    Orphan = 3,
}

impl CellKind {
    pub const ALL: [CellKind; 4] = [CellKind::Active, CellKind::Fringe, CellKind::Hole, CellKind::Orphan];
    /// Plain-language label for legends.
    pub fn label(self) -> &'static str {
        match self {
            CellKind::Active => "Solved",
            CellKind::Fringe => "Interpolated (fringe)",
            CellKind::Hole => "Cut out (hole)",
            CellKind::Orphan => "No donor (orphan)",
        }
    }
    /// Legend colour (sRGB).
    pub fn color(self) -> [u8; 3] {
        match self {
            CellKind::Active => [190, 212, 236],
            CellKind::Fringe => [245, 190, 70],
            CellKind::Hole => [150, 150, 150],
            CellKind::Orphan => [220, 40, 40],
        }
    }
}

/// How fringe values are interpolated from the donor neighbourhood.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Interpolation {
    /// Quadratic least-squares fit over two rings of cells around the donor (third-order
    /// interpolation, which keeps the overall solution second order with a fixed overlap in
    /// cells); falls back to linear, then inverse distance, where the fit is poorly conditioned.
    Quadratic,
    /// Linear least-squares fit over the donor's face neighbours.
    Linear,
    /// Inverse-distance weights (bounded, first order).
    InverseDistance,
    /// The donor cell's value (zeroth order; for debugging).
    Nearest,
}

/// How the solver couples the meshes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Coupling {
    /// Interpolated cells are held fixed during each linear solve and refreshed after each outer
    /// iteration (robust, but the hand-over lags by one iteration).
    Lagged,
    /// Interpolated cells are rows of the momentum systems: `φ_r − Σ w φ_donor = 0`, solved
    /// together with the flow cells (no lag; solved by BiCGStab). The pressure equation stays
    /// lagged: implicit rows there let continuity drift on DFG 2D-1.
    Implicit,
}

#[derive(Clone, Debug)]
pub struct Settings {
    /// Layers of fringe cells at the edge of each solved region.
    pub fringe_layers: usize,
    /// Overlap in body cell layers; `None` chooses it automatically.
    pub overlap: Option<usize>,
    pub interpolation: Interpolation,
    pub coupling: Coupling,
    /// The calm water surface of a free-surface case, for the waterline checks of the preflight.
    pub free_surface: Option<FreeSurfaceBand>,
}

/// Where the free surface is expected: the plane `up · x = level` and a band of `half_width`
/// on either side (the calm water line, plus the wave or motion amplitude).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FreeSurfaceBand {
    /// Unit vector pointing up (against gravity).
    pub up: V3,
    pub level: f64,
    pub half_width: f64,
    /// Largest cell size ratio accepted at a hand-over inside the band.
    pub max_size_ratio: f64,
}

impl FreeSurfaceBand {
    /// A band at `level` with the default size-ratio limit ([`SURFACE_SIZE_RATIO`]).
    pub fn new(up: V3, level: f64, half_width: f64) -> FreeSurfaceBand {
        FreeSurfaceBand { up, level, half_width, max_size_ratio: SURFACE_SIZE_RATIO }
    }

    /// The band of a sea mesh plan (`fluidcraft_case::setup::SeaMesh`): its half-width, and a
    /// size-ratio limit that the plan's own cells meet (band cell / hull cell, L/80 against
    /// L/150 by default) with 10 % margin, but at least [`SURFACE_SIZE_RATIO`]. z is up.
    pub fn from_sea_mesh(sea: &fluidcraft_case::setup::SeaMesh, level: f64) -> FreeSurfaceBand {
        let planned = sea.band_cell.value / sea.hull_cell.value.max(1e-12);
        let planned = planned.max(1.0 / planned.max(1e-12));
        FreeSurfaceBand { up: [0.0, 0.0, 1.0], level, half_width: sea.band.value, max_size_ratio: SURFACE_SIZE_RATIO.max(1.1 * planned) }
    }

    pub fn contains(&self, x: V3) -> bool {
        (self.up[0] * x[0] + self.up[1] * x[1] + self.up[2] * x[2] - self.level).abs() <= self.half_width
    }
}

/// Default largest cell size ratio where meshes hand over at the free surface (the general
/// overlap check warns from 3). The sea mesh plan's own hull and band cells (L/150, L/80) are
/// 1.9 apart, so its band uses that ratio with margin instead ([`FreeSurfaceBand::from_sea_mesh`]).
pub const SURFACE_SIZE_RATIO: f64 = 2.0;
/// Fewest cell layers between the hand-overs of the two meshes at the free surface.
pub const SURFACE_OVERLAP_LAYERS: f64 = 4.0;

impl Default for Settings {
    fn default() -> Self {
        Settings { fringe_layers: 2, overlap: None, interpolation: Interpolation::Quadratic, coupling: Coupling::Implicit, free_surface: None }
    }
}

/// The donors of one fringe cell: its value is `Σ w φ[donor]`.
#[derive(Clone, Debug, PartialEq)]
pub struct DonorStencil {
    pub receptor: usize,
    /// (cell, weight); the weights sum to one.
    pub donors: Vec<(usize, f64)>,
    /// Component of the donor cells.
    pub component: usize,
    /// The donor is itself a fringe cell (a chain: allowed with lagged coupling, but a warning).
    pub chained: bool,
}

/// Per-component counts of each cell kind (indexed by `CellKind as usize`).
pub type Counts = [usize; 4];

/// Search structures of one component, in its reference frame.
struct Search {
    cells: CellIndex,
    solid: Option<SurfaceIndex>,
    /// Layers from the overset boundary (`usize::MAX` for a background mesh).
    depth: Vec<usize>,
    max_depth: usize,
}

/// The result of an overset assembly.
pub struct Assembly {
    pub settings: Settings,
    pub kinds: Vec<CellKind>,
    frozen: Vec<bool>,
    pub stencils: Vec<DonorStencil>,
    /// Stencils that give covered hole cells a value (not solved, not drawn; keeps the data next
    /// to the fringes smooth).
    pub hole_fill: Vec<DonorStencil>,
    /// 1 for a cell that counts in volume integrals (solved, and not also solved by a
    /// higher-priority mesh), else 0. Integrals over the composite with these weights count every
    /// point of the domain once, to within a cell at the overlap's edges.
    pub coverage: Vec<f64>,
    comp_of: Vec<usize>,
    /// Overlap used (cell layers), with how it was chosen.
    pub overlap: Resolved<usize>,
    pub counts: Vec<Counts>,
    pub issues: Vec<Finding>,
    /// Largest ratio of receptor to donor cell size across the overlap.
    pub max_size_ratio: f64,
    searches: Vec<Search>,
    names: Vec<String>,
}

/// Cell kinds, fringe stencils, hole-fill stencils and the number of bad fringe cells.
type Classified = (Vec<CellKind>, Vec<DonorStencil>, Vec<DonorStencil>, usize);

/// Locations of a cell's centre in the other components: (component, composite donor cell).
type Hits = Vec<(usize, usize)>;

impl Assembly {
    /// Build the search structures and assemble.
    pub fn new(c: &Composite, settings: Settings) -> Assembly {
        let searches: Vec<Search> = c
            .components
            .par_iter()
            .map(|comp| {
                let cells = CellIndex::new(&comp.mesh);
                let walls: Vec<&str> = comp.wall_patches.iter().map(|s| s.as_str()).collect();
                let solid = (!walls.is_empty()).then(|| SurfaceIndex::from_patches(&comp.mesh, &walls));
                let (depth, max_depth) = depth_from(&comp.mesh, &comp.overset_patches);
                Search { cells, solid, depth, max_depth }
            })
            .collect();
        let mut a = Assembly {
            settings,
            kinds: Vec::new(),
            frozen: Vec::new(),
            stencils: Vec::new(),
            hole_fill: Vec::new(),
            coverage: Vec::new(),
            comp_of: Vec::new(),
            overlap: Resolved::user(0),
            counts: Vec::new(),
            issues: Vec::new(),
            max_size_ratio: 1.0,
            searches,
            names: c.components.iter().map(|k| k.name.clone()).collect(),
        };
        a.assemble(c);
        a
    }

    /// Classify again after the components moved (search structures are reused).
    pub fn assemble(&mut self, c: &Composite) {
        let n = c.mesh.n_cells();
        let nf = self.settings.fringe_layers;
        let comp_of: Vec<usize> = c.parts.iter().enumerate().flat_map(|(k, p)| p.cells.clone().map(move |_| k)).collect();
        let inv: Vec<Rigid> = c.components.iter().map(|k| k.placement.inverse()).collect();
        let centres = c.mesh.cell_centres();

        // Where every cell centre lies in the other components, and whether it is in a solid.
        let located: Vec<(Hits, bool)> = (0..n)
            .into_par_iter()
            .map(|cell| {
                let i = comp_of[cell];
                let x = centres[cell];
                let mut hits = Vec::new();
                let mut in_solid = false;
                for j in (0..c.n_components()).rev() {
                    if j == i {
                        continue;
                    }
                    let s = &self.searches[j];
                    let xr = inv[j].apply(x);
                    if !s.cells.bounds().contains(xr) && s.solid.is_none() {
                        continue;
                    }
                    if j > i && s.solid.as_ref().is_some_and(|sol| sol.inside(xr)) {
                        in_solid = true;
                    }
                    if let Some(d) = s.cells.locate(xr) {
                        hits.push((j, c.parts[j].cells.start + d));
                    }
                }
                (hits, in_solid)
            })
            .collect();

        let mut issues = Vec::new();
        check_2d(c, &mut issues);

        let try_overlap = |d: usize| -> Classified { self.classify(c, &comp_of, &located, d) };
        // With a free surface the hand-overs need room between them at the waterline
        // (SURFACE_OVERLAP_LAYERS cells), on top of the body mesh's own fringe and the fringe
        // around the cut-out behind it.
        let lo = match self.settings.free_surface {
            Some(_) => 2 * nf + SURFACE_OVERLAP_LAYERS.ceil() as usize,
            None => (2 * nf).max(1),
        };
        let hi = self.searches.iter().filter(|s| s.max_depth != usize::MAX).map(|s| s.max_depth + 1).max().unwrap_or(lo).max(lo);
        let (overlap, (kinds, stencils, hole_fill, _bad)) = match self.settings.overlap {
            Some(d) => (Resolved::user(d), try_overlap(d)),
            None => {
                let mut best: Option<(usize, Classified)> = None;
                let mut chosen = None;
                for d in lo..=hi {
                    let r = try_overlap(d);
                    if r.3 == 0 {
                        // One layer of margin if that still works.
                        let margin = if d < hi { try_overlap(d + 1) } else { (Vec::new(), Vec::new(), Vec::new(), 1) };
                        chosen = Some(if margin.3 == 0 { (d + 1, margin) } else { (d, r) });
                        break;
                    }
                    if best.as_ref().is_none_or(|b| r.3 < b.1 .3) {
                        best = Some((d, r));
                    }
                }
                let (d, r) = chosen.or(best).unwrap_or_else(|| (lo, try_overlap(lo)));
                let formula = match self.settings.free_surface {
                    Some(_) => "the smallest overlap, from the fringes plus 4 layers between the hand-overs at the waterline, at which every interpolated cell finds a solved donor, plus one layer of margin",
                    None => "the smallest overlap at which every interpolated cell finds a solved donor, plus one layer of margin",
                };
                (Resolved::auto(d, "overset.overlap", formula, vec![Input::new("fringe layers", nf), Input::new("overlaps tried", format!("{lo} to {hi} layers"))]), r)
            }
        };

        // Counts per component.
        let mut counts = vec![[0usize; 4]; c.n_components()];
        for (cell, k) in kinds.iter().enumerate() {
            counts[comp_of[cell]][*k as usize] += 1;
        }

        // Cell size ratio across the overlap.
        let vol = c.mesh.cell_volumes();
        let dim = if is_2d(&c.mesh) { 2.0 } else { 3.0 };
        let mut max_ratio: f64 = 1.0;
        let mut worst_at = None;
        for s in &stencils {
            let d = s.donors.iter().max_by(|a, b| a.1.total_cmp(&b.1)).map(|d| d.0).unwrap_or(s.receptor);
            let r = (vol[s.receptor] / vol[d]).powf(1.0 / dim);
            let r = r.max(1.0 / r);
            if r > max_ratio {
                max_ratio = r;
                worst_at = Some(centres[s.receptor]);
            }
        }

        self.report(c, &comp_of, &kinds, &stencils, &overlap, max_ratio, worst_at, &mut issues);
        if let Some(band) = self.settings.free_surface {
            self.surface_checks(c, &comp_of, &kinds, &stencils, dim, &band, &mut issues);
        }
        // Each point of the domain is counted once: by the highest-priority mesh with a solved
        // cell there or, where no mesh solves it (the edge of a hand-over), by the
        // highest-priority mesh with an interpolated cell there. A solved cell counts with the
        // part of its volume that no solved cell of a higher mesh covers (exact, by clipping
        // against those cells' face planes); an interpolated cell with the part of sample points
        // spread evenly through its volume that no other mesh owns. So the water volume has no
        // gaps, counts nothing twice, and does not jump when a moving body mesh shifts the
        // overlap by part of a cell.
        let pts = c.mesh.points();
        let ncomp = c.n_components();
        let kind_at = |j: usize, x: V3| -> Option<CellKind> { self.searches[j].cells.locate(inv[j].apply(x)).map(|d| kinds[c.parts[j].cells.start + d]) };
        let owns = |cell: usize, x: V3| -> bool {
            let me = comp_of[cell];
            if kinds[cell] == CellKind::Active {
                ((me + 1)..ncomp).all(|j| kind_at(j, x) != Some(CellKind::Active))
            } else {
                (0..ncomp).filter(|&j| j != me).all(|j| match kind_at(j, x) {
                    Some(CellKind::Active) => false,
                    Some(CellKind::Fringe) => j < me,
                    _ => true,
                })
            }
        };
        let fine = 4;
        let faces_pts = c.mesh.face_centres();
        self.coverage = (0..n)
            .into_par_iter()
            .map(|cell| {
                let full = match kinds[cell] {
                    CellKind::Active => 1.0,
                    CellKind::Fringe => 0.0,
                    _ => return 0.0,
                };
                let corners = c.mesh.cell_points(cell);
                let near = (0..ncomp).filter(|&j| j != comp_of[cell]).any(|j| corners.iter().any(|&p| self.searches[j].cells.bounds().contains(inv[j].apply(pts[p]))));
                if !near {
                    return full;
                }
                if kinds[cell] == CellKind::Active {
                    // Exact: the parts of the cell under solved cells of higher meshes, by clipping.
                    let poly = crate::clip::cell_polyhedron(&c.mesh, cell);
                    let v = crate::clip::volume(&poly);
                    if v.is_nan() || v <= 0.0 {
                        return full;
                    }
                    let mut under = 0.0;
                    for (j, (place, search)) in inv.iter().zip(&self.searches).enumerate().skip(comp_of[cell] + 1) {
                        let local: Vec<V3> = corners.iter().map(|&p| place.apply(pts[p])).collect();
                        let start = c.parts[j].cells.start;
                        for d in search.cells.cells_in_box(&Aabb::of_points(local.iter())) {
                            if kinds[start + d] == CellKind::Active {
                                under += crate::clip::volume_inside(&poly, &crate::clip::cell_planes(&c.mesh, start + d));
                            }
                        }
                    }
                    return (1.0 - under / v).clamp(0.0, 1.0);
                }
                // Interpolated cells fill gaps no solved cell covers: sampled uniformly in volume: the cell split into tetrahedra (centre, face centre, edge),
                // each sampled on a stratified grid mapped onto it without distortion of volume.
                let (mut owned, mut total) = (0.0, 0.0);
                for &f in c.mesh.cell_faces(cell) {
                    let fp = c.mesh.face(f);
                    for i in 0..fp.len() {
                        let tet = [centres[cell], faces_pts[f], pts[fp[i]], pts[fp[(i + 1) % fp.len()]]];
                        let vol = tet_volume(&tet);
                        if vol <= 0.0 {
                            continue;
                        }
                        // coarse first; a tetrahedron the boundary passes through again finely
                        let mut samples = tet_samples(&tet, 2);
                        let mut k = samples.iter().filter(|&&x| owns(cell, x)).count();
                        if k != 0 && k != samples.len() {
                            samples = tet_samples(&tet, fine);
                            k = samples.iter().filter(|&&x| owns(cell, x)).count();
                        }
                        owned += vol * k as f64 / samples.len() as f64;
                        total += vol;
                    }
                }
                if total > 0.0 {
                    owned / total
                } else {
                    full
                }
            })
            .collect();
        self.comp_of = comp_of;
        self.frozen = kinds.iter().map(|k| *k != CellKind::Active).collect();
        self.kinds = kinds;
        self.stencils = stencils;
        self.hole_fill = hole_fill;
        self.overlap = overlap;
        self.counts = counts;
        self.issues = issues;
        self.max_size_ratio = max_ratio;
    }

    fn classify(&self, c: &Composite, comp_of: &[usize], located: &[(Hits, bool)], overlap: usize) -> Classified {
        let m = &c.mesh;
        let n = m.n_cells();
        let nf = self.settings.fringe_layers;
        let mut kinds = vec![CellKind::Active; n];
        // Holes.
        for cell in 0..n {
            let i = comp_of[cell];
            let (hits, in_solid) = &located[cell];
            let covered = hits.iter().any(|&(j, d)| j > i && self.searches[j].depth[d - c.parts[j].cells.start] >= overlap);
            if *in_solid || covered {
                kinds[cell] = CellKind::Hole;
            }
        }
        // Fringe at the overset boundary of body meshes.
        for (k, part) in c.parts.iter().enumerate() {
            let s = &self.searches[k];
            if s.max_depth == usize::MAX {
                continue;
            }
            for (l, d) in s.depth.iter().enumerate() {
                let cell = part.cells.start + l;
                if *d < nf && kinds[cell] == CellKind::Active {
                    kinds[cell] = CellKind::Fringe;
                }
            }
        }
        // Fringe layers around holes.
        let mut front: Vec<usize> = (0..n).filter(|&c| kinds[c] == CellKind::Hole).collect();
        for _ in 0..nf {
            let mut next = Vec::new();
            for &cell in &front {
                for nb in neighbours(m, cell) {
                    if kinds[nb] == CellKind::Active {
                        kinds[nb] = CellKind::Fringe;
                        next.push(nb);
                    }
                }
            }
            front = next;
        }
        // Donors.
        // Covered holes get values too (from the mesh that covers them), so no garbage sits next
        // to the fringe: gradients and Rhie–Chow fluxes of the outer fringe layer see smooth data.
        let receptors: Vec<usize> = (0..n).filter(|&c| matches!(kinds[c], CellKind::Fringe | CellKind::Hole)).collect();
        let found: Vec<Option<(usize, usize, bool)>> = receptors
            .par_iter()
            .map(|&r| {
                let (hits, _) = &located[r];
                // Hits are in priority order, highest first.
                let active = hits.iter().find(|&&(_, d)| kinds[d] == CellKind::Active);
                match active {
                    Some(&(j, d)) => Some((j, d, false)),
                    None => hits.iter().find(|&&(_, d)| kinds[d] == CellKind::Fringe).map(|&(j, d)| (j, d, true)),
                }
            })
            .collect();
        let mut bad = 0;
        let mut stencils = Vec::with_capacity(receptors.len());
        let x = m.cell_centres();
        let two_d = is_2d(m);
        let mut fill = Vec::new();
        // inside a solid, or only near fringes: leave it
        let left = |r: usize, f: &Option<(usize, usize, bool)>| kinds[r] == CellKind::Hole && f.is_none_or(|(_, _, chained)| chained);
        let donors: Vec<Option<DonorStencil>> = receptors
            .par_iter()
            .zip(&found)
            .with_min_len(8)
            .map(|(&r, f)| {
                let (component, d, chained) = f.filter(|_| !left(r, f))?;
                let mut ring1: Vec<usize> = neighbours(m, d).filter(|&k| kinds[k] == CellKind::Active).collect();
                ring1.sort_unstable();
                ring1.dedup();
                let mut ring2: Vec<usize> =
                    ring1.iter().flat_map(|&k| neighbours(m, k)).filter(|&k| kinds[k] == CellKind::Active && k != d && ring1.binary_search(&k).is_err()).collect();
                ring2.sort_unstable();
                ring2.dedup();
                Some(DonorStencil { receptor: r, donors: weights(x, x[r], d, [&ring1, &ring2], self.settings.interpolation, two_d), component, chained })
            })
            .collect();
        let without: Vec<bool> = receptors.iter().zip(&found).map(|(&r, f)| f.is_none() && !left(r, f)).collect();
        for ((&r, st), without) in receptors.iter().zip(donors).zip(without) {
            match st {
                None if without => {
                    kinds[r] = CellKind::Orphan;
                    bad += 1;
                }
                None => {}
                Some(st) if kinds[r] == CellKind::Hole => fill.push(st),
                Some(st) => {
                    if st.chained {
                        bad += 1;
                    }
                    stencils.push(st);
                }
            }
        }
        (kinds, stencils, fill, bad)
    }

    #[allow(clippy::too_many_arguments)]
    fn report(
        &self,
        c: &Composite,
        comp_of: &[usize],
        kinds: &[CellKind],
        stencils: &[DonorStencil],
        overlap: &Resolved<usize>,
        ratio: f64,
        ratio_at: Option<V3>,
        issues: &mut Vec<Finding>,
    ) {
        let x = c.mesh.cell_centres();
        let node = |k: usize| format!("Overset/{}", self.names[k]);
        // Orphans, grouped per component.
        for k in 0..c.n_components() {
            let orphans: Vec<usize> = c.parts[k].cells.clone().filter(|&cell| kinds[cell] == CellKind::Orphan).collect();
            if orphans.is_empty() {
                continue;
            }
            let at = x[orphans[0]];
            let body = self.searches[k].max_depth != usize::MAX;
            let (message, fix) = if body {
                (
                    format!("{} cells at the outer edge of mesh \"{}\" have no other mesh behind them to take values from.", orphans.len(), self.names[k]),
                    "Make sure the body mesh lies completely inside the background mesh: enlarge the background, or move the body away from the domain boundary.".to_string(),
                )
            } else {
                (
                    format!("{} cells of mesh \"{}\" next to a cut-out region have no donor.", orphans.len(), self.names[k]),
                    "The body mesh is too thin for the background cells around it. Make the body mesh extend further from the wall, or refine the background near the body."
                        .to_string(),
                )
            };
            issues.push(Finding { severity: Severity::Error, node: node(k), message, fix, location: Some(at), cells: orphans.len(), rule: "overset.orphans" });
        }
        let chained: Vec<&DonorStencil> = stencils.iter().filter(|s| s.chained).collect();
        if !chained.is_empty() {
            let k = comp_of[chained[0].receptor];
            issues.push(Finding {
                severity: Severity::Warning,
                node: node(k),
                message: format!(
                    "{} interpolated cells take their values from other interpolated cells, because the meshes overlap too little ({} layers).",
                    chained.len(),
                    overlap.value
                ),
                fix: "Let the body mesh extend a few more cells from the wall, or make the background cells near the body about as small as the body mesh's outer cells.".into(),
                location: Some(x[chained[0].receptor]),
                cells: chained.len(),
                rule: "overset.overlap",
            });
        }
        if ratio > 3.0 {
            issues.push(Finding {
                severity: Severity::Warning,
                node: "Overset".into(),
                message: format!("Cell sizes differ by a factor {ratio:.1} where the meshes hand over; interpolation loses accuracy there."),
                fix: "Refine the coarser mesh in the overlap until the cell sizes match within a factor 2 (the background usually needs a refinement box around the body).".into(),
                location: ratio_at,
                cells: 0,
                rule: "overset.size_ratio",
            });
        }
        for k in 1..c.n_components() {
            let cut_into_lower = (0..c.mesh.n_cells()).any(|cell| comp_of[cell] < k && kinds[cell] == CellKind::Hole);
            if !cut_into_lower && self.searches[k].max_depth != usize::MAX {
                issues.push(Finding {
                    severity: Severity::Warning,
                    node: node(k),
                    message: format!("Mesh \"{}\" does not overlap any mesh behind it, so it is not connected to the flow.", self.names[k]),
                    fix: "Place the body inside the background mesh.".into(),
                    location: Some(c.mesh.cell_centres()[c.parts[k].cells.start]),
                    cells: 0,
                    rule: "overset.no_overlap",
                });
            }
        }
    }

    /// Waterline rules (lifeboat practice: fine, matching cells where the body mesh crosses the
    /// surface, a background refinement band around the surface that grows outwards). A
    /// mismatch there is what makes the hand-over of the free surface hard (the cut cells'
    /// pressure is off by about Δρ g h, see VALIDATION.md).
    #[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
    fn surface_checks(&self, c: &Composite, comp_of: &[usize], kinds: &[CellKind], stencils: &[DonorStencil], dim: f64, band: &FreeSurfaceBand, issues: &mut Vec<Finding>) {
        let x = c.mesh.cell_centres();
        let vol = c.mesh.cell_volumes();
        let thick = if dim == 2.0 { c.mesh.bounds().1[2] - c.mesh.bounds().0[2] } else { 1.0 };
        let size = |cell: usize| (vol[cell] / thick).powf(1.0 / dim);
        for k in 1..c.n_components() {
            let name = &self.names[k];
            // Size ratio between receptor and its main donor, both ways, in the band.
            let (mut worst, mut at, mut n) = (1.0f64, None, 0usize);
            for st in stencils.iter().filter(|st| band.contains(x[st.receptor])) {
                let (rk, dk) = (comp_of[st.receptor], st.component);
                if rk != k && dk != k {
                    continue;
                }
                let d = st.donors.iter().max_by(|a, b| a.1.total_cmp(&b.1)).map(|d| d.0).unwrap_or(st.receptor);
                let r = size(st.receptor) / size(d);
                let r = r.max(1.0 / r);
                if r > band.max_size_ratio {
                    n += 1;
                }
                if r > worst {
                    worst = r;
                    at = Some(x[st.receptor]);
                }
            }
            if worst > band.max_size_ratio {
                issues.push(Finding {
                    severity: Severity::Warning,
                    node: format!("Overset/{name}"),
                    message: format!("At the water surface the cells of mesh \"{name}\" and the mesh behind it differ in size by a factor {worst:.1} where they hand over."),
                    fix: format!(
                        "Refine the background in a band around the water surface down to the body mesh's cell size at the waterline (within a factor {:.1}), and let it grow gradually outwards from there.",
                        band.max_size_ratio
                    ),
                    location: at,
                    cells: n,
                    rule: "overset.surface_size_ratio",
                });
            }
            // Overlap at the surface: distance from the body mesh's fringe to the hand-over
            // on the mesh behind (its fringe around the cut-out), in body cells.
            let sample = |pred: &dyn Fn(usize) -> bool| -> Vec<usize> {
                let v: Vec<usize> = (0..c.mesh.n_cells()).filter(|&cell| kinds[cell] == CellKind::Fringe && band.contains(x[cell]) && pred(cell)).collect();
                let step = (v.len() / 2000).max(1);
                v.into_iter().step_by(step).collect()
            };
            let body = sample(&|cell| comp_of[cell] == k);
            let behind = sample(&|cell| comp_of[cell] < k);
            if body.is_empty() || behind.is_empty() {
                continue;
            }
            let dist = |a: V3, b: V3| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
            let (mut layers, mut at, mut cell_at) = (f64::INFINITY, None, 0.0);
            for &b in &body {
                let d = behind.iter().map(|&o| dist(x[b], x[o])).fold(f64::INFINITY, f64::min);
                let l = d / size(b);
                if l < layers {
                    layers = l;
                    at = Some(x[b]);
                    cell_at = size(b);
                }
            }
            if layers < SURFACE_OVERLAP_LAYERS {
                issues.push(Finding {
                    severity: Severity::Warning,
                    node: format!("Overset/{name}"),
                    message: format!("Where mesh \"{name}\" crosses the water surface, the two hand-overs are only {layers:.1} cells apart."),
                    fix: format!(
                        "Let the body mesh reach about {:.2} m further from the hull at the waterline (a larger hull zone margin), so at least {SURFACE_OVERLAP_LAYERS} cells lie between them. A larger overlap helps only while the body mesh has the room for it.",
                        (SURFACE_OVERLAP_LAYERS - layers) * cell_at
                    ),
                    location: at,
                    cells: 0,
                    rule: "overset.surface_overlap",
                });
            }
        }
    }

    /// Value of the field at every fringe cell from its donors (the lagged update).
    pub fn interpolate(&self, phi: &mut [f64]) {
        let all = || self.stencils.iter().chain(&self.hole_fill);
        let vals: Vec<f64> = all().map(|s| s.donors.iter().map(|(d, w)| w * phi[*d]).sum()).collect();
        for (s, v) in all().zip(vals) {
            phi[s.receptor] = v;
        }
    }

    /// Like [`Assembly::interpolate`], but each value is clipped to the range of its donors, so
    /// no new extrema appear (for a phase fraction, which jumps at the free surface: quadratic
    /// weights would overshoot there).
    pub fn interpolate_bounded(&self, phi: &mut [f64]) {
        let all = || self.stencils.iter().chain(&self.hole_fill);
        let vals: Vec<f64> = all()
            .map(|s| {
                let v: f64 = s.donors.iter().map(|(d, w)| w * phi[*d]).sum();
                let (lo, hi) = s.donors.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (d, _)| (lo.min(phi[*d]), hi.max(phi[*d])));
                if lo <= hi {
                    v.clamp(lo, hi)
                } else {
                    v
                }
            })
            .collect();
        for (s, v) in all().zip(vals) {
            phi[s.receptor] = v;
        }
    }

    /// The cell that represents the point `p` in the flow: the highest-priority mesh whose
    /// cell there is solved or interpolated (not a hole). For probes and point read-outs.
    pub fn locate(&self, c: &Composite, p: V3) -> Option<usize> {
        (0..c.n_components()).rev().find_map(|k| {
            let xr = c.components[k].placement.inverse().apply(p);
            let cell = self.searches[k].cells.locate(xr)? + c.parts[k].cells.start;
            matches!(self.kinds[cell], CellKind::Active | CellKind::Fringe).then_some(cell)
        })
    }

    /// Volume integral Σ φ V over the domain, each point counted once (e.g. the water volume
    /// with φ = α, for the α mass monitor).
    pub fn integrate(&self, phi: &[f64], volumes: &[f64]) -> f64 {
        phi.iter().zip(volumes).zip(&self.coverage).map(|((p, v), w)| p * v * w).sum()
    }

    /// Net volume flux out of the solved cells of each mesh into its interpolated and cut-out
    /// cells (`flux` per face, positive out of the owner). With mass-consistent hand-over this is
    /// zero for every mesh; the magnitude, relative to the throughflow, is the overset mass
    /// error.
    pub fn interface_flux(&self, mesh: &PolyMesh, flux: &[f64]) -> Vec<f64> {
        let mut q = vec![0.0; self.counts.len()];
        let (own, nb) = (mesh.owner(), mesh.neighbour());
        for f in 0..mesh.n_internal_faces() {
            let (o, n) = (own[f], nb[f]);
            let (ao, an) = (self.kinds[o] == CellKind::Active, self.kinds[n] == CellKind::Active);
            if ao && !an {
                q[self.comp_of[o]] += flux[f];
            } else if an && !ao {
                q[self.comp_of[n]] -= flux[f];
            }
        }
        q
    }

    pub fn n_errors(&self) -> usize {
        self.issues.iter().filter(|i| i.severity == Severity::Error).count()
    }

    /// One byte per cell (`CellKind as u8`), e.g. for a cell mask in Studio.
    pub fn cell_mask(&self) -> Vec<u8> {
        self.kinds.iter().map(|k| *k as u8).collect()
    }

    /// Short report for a properties panel.
    pub fn describe(&self) -> Vec<(String, String)> {
        let mut v = vec![("Overlap (cell layers)".into(), self.overlap.explain("Overlap")), ("Fringe layers".into(), self.settings.fringe_layers.to_string())];
        for (name, c) in self.names.iter().zip(&self.counts) {
            v.push((format!("Mesh \"{name}\""), format!("{} solved, {} interpolated, {} cut out, {} without donor", c[0], c[1], c[2], c[3])));
        }
        v.push(("Largest cell size ratio in the overlap".into(), format!("{:.2}", self.max_size_ratio)));
        v
    }
}

impl CellConstraint for Assembly {
    fn frozen(&self) -> &[bool] {
        &self.frozen
    }
    fn cell_types(&self) -> Vec<fluidcraft_case::field::CellType> {
        self.kinds.iter().map(|k| crate::contract::cell_type(*k)).collect()
    }
    fn update(&self, phi: &mut [f64]) {
        self.interpolate(phi);
    }
    fn coverage(&self) -> Option<&[f64]> {
        Some(&self.coverage)
    }
    fn update_bounded(&self, phi: &mut [f64]) {
        self.interpolate_bounded(phi);
    }
    fn visit_stencils(&self, f: &mut fluidcraft_fv::constraint::StencilVisitor) -> bool {
        for s in self.stencils.iter().chain(&self.hole_fill) {
            f(s.receptor, &s.donors);
        }
        true
    }
    fn solve(&self, a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls) -> Option<SolveInfo> {
        (self.settings.coupling == Coupling::Implicit).then(|| self.solve_implicit(a, m, x, c))
    }
}

impl Assembly {
    /// Solve `a x = source` with every interpolated (and filled hole) cell as an implicit row
    /// `D (x_r − Σ w x_d) = 0`; other holes are held at their values. `D` is the row's own
    /// diagonal, which keeps the system well scaled for the DILU preconditioner.
    pub fn solve_implicit(&self, a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls) -> SolveInfo {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let mut b = a.clone();
        let mut constrained = vec![false; x.len()];
        for s in self.stencils.iter().chain(&self.hole_fill) {
            constrained[s.receptor] = true;
        }
        // Rows of constrained and frozen cells lose their face couplings (columns stay: solved
        // cells keep seeing their interpolated neighbours implicitly).
        for f in 0..m.n_internal() {
            if self.frozen[own[f]] {
                b.upper[f] = 0.0;
            }
            if self.frozen[nb[f]] {
                b.lower[f] = 0.0;
            }
        }
        // Frozen cells without stencils (holes inside solids) are held at their values.
        for (cell, fr) in self.frozen.iter().enumerate() {
            if *fr {
                if b.diag[cell] == 0.0 {
                    b.diag[cell] = 1.0;
                }
                b.source[cell] = if constrained[cell] { 0.0 } else { b.diag[cell] * x[cell] };
            }
        }
        let diag = b.diag.clone();
        let rows: Vec<ImplicitRow> = self.stencils.iter().chain(&self.hole_fill).map(|s| (s.receptor, diag[s.receptor], s.donors.as_slice())).collect();
        let extra = move |v: &[f64], out: &mut [f64]| {
            for (r, d, donors) in &rows {
                out[*r] -= d * donors.iter().map(|(k, w)| w * v[*k]).sum::<f64>();
            }
        };
        solve::bicgstab_with(&b, m, x, c, Some(&extra))
    }
}

/// An implicit interpolation row: receptor, its diagonal, donors and weights.
type ImplicitRow<'a> = (usize, f64, &'a [(usize, f64)]);

fn is_2d(m: &PolyMesh) -> bool {
    m.patches().iter().any(|p| p.kind == PatchKind::Empty && p.len > 0)
}

/// 2D overset needs all meshes in the same slab.
fn check_2d(c: &Composite, issues: &mut Vec<Finding>) {
    let flags: Vec<bool> = c.components.iter().map(|k| is_2d(&k.mesh)).collect();
    if !flags.iter().any(|f| *f) {
        return;
    }
    let (lo0, hi0) = c.mesh.bounds();
    for (k, comp) in c.components.iter().enumerate() {
        let r = &c.parts[k].points;
        let z: Vec<f64> = c.mesh.points()[r.clone()].iter().map(|p| p[2]).collect();
        let (zl, zh) = z.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
        let bg = &c.parts[0].points;
        let zb: Vec<f64> = c.mesh.points()[bg.clone()].iter().map(|p| p[2]).collect();
        let (bl, bh) = zb.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
        let tol = 1e-9 * (hi0[0] - lo0[0]).abs().max(1.0);
        if !flags[k] || (zl - bl).abs() > tol || (zh - bh).abs() > tol || !comp.placement.keeps_z() {
            issues.push(Finding {
                severity: Severity::Error,
                node: format!("Overset/{}", comp.name),
                message: format!("Mesh \"{}\" is not in the same 2D plane as the background.", comp.name),
                fix: "In a 2D case all meshes must be one cell thick with the same front and back planes, and bodies may only move in that plane.".into(),
                location: None,
                cells: 0,
                rule: "overset.2d_plane",
            });
        }
    }
}

/// Face neighbours of a cell.
fn neighbours(m: &PolyMesh, c: usize) -> impl Iterator<Item = usize> + '_ {
    let (own, nb) = (m.owner(), m.neighbour());
    let ni = m.n_internal_faces();
    m.cell_faces(c).iter().filter(move |&&f| f < ni).map(move |&f| if own[f] == c { nb[f] } else { own[f] })
}

/// Layers from the overset boundary of a component mesh.
fn depth_from(m: &PolyMesh, overset: &[String]) -> (Vec<usize>, usize) {
    let n = m.n_cells();
    if overset.is_empty() {
        return (vec![usize::MAX; n], usize::MAX);
    }
    let mut depth = vec![usize::MAX; n];
    let mut q = VecDeque::new();
    for p in m.patches().iter().filter(|p| overset.contains(&p.name)) {
        for f in p.faces() {
            let c = m.owner()[f];
            if depth[c] != 0 {
                depth[c] = 0;
                q.push_back(c);
            }
        }
    }
    let mut max = 0;
    while let Some(c) = q.pop_front() {
        let d = depth[c];
        max = max.max(d);
        for nb in neighbours(m, c) {
            if depth[nb] == usize::MAX {
                depth[nb] = d + 1;
                q.push_back(nb);
            }
        }
    }
    // Cells not connected to the overset boundary (should not happen) count as deep.
    for d in depth.iter_mut() {
        if *d == usize::MAX {
            *d = max + 1;
        }
    }
    (depth, max)
}

/// Interpolation weights for the point `x` from donor `d` and the cells around it.
///
/// `rings[0]` are the donor's active face neighbours, `rings[1]` their active neighbours.
/// Quadratic uses both rings, linear the first; each falls back to the next simpler scheme
/// where the fit is singular or its weights are large (Σ|w| > 3, which would amplify noise).
fn weights(cc: &[V3], x: V3, d: usize, rings: [&[usize]; 2], how: Interpolation, two_d: bool) -> Vec<(usize, f64)> {
    let inverse_distance = || {
        let mut w: Vec<(usize, f64)> = std::iter::once(d)
            .chain(rings[0].iter().copied())
            .map(|k| {
                let r = norm(sub(cc[k], x));
                (k, 1.0 / (r * r).max(1e-300))
            })
            .collect();
        let s: f64 = w.iter().map(|p| p.1).sum();
        for p in &mut w {
            p.1 /= s;
        }
        w
    };
    let fit = |degree: usize| -> Option<Vec<(usize, f64)>> {
        let mut cells = vec![d];
        cells.extend_from_slice(rings[0]);
        if degree == 2 {
            cells.extend_from_slice(rings[1]);
        }
        let w = ls_weights(cc, x, cc[d], &cells, degree, two_d)?;
        let lebesgue: f64 = w.iter().map(|p| p.1.abs()).sum();
        (lebesgue <= 3.0).then_some(w)
    };
    match how {
        Interpolation::Nearest => vec![(d, 1.0)],
        Interpolation::InverseDistance => inverse_distance(),
        Interpolation::Linear => fit(1).unwrap_or_else(inverse_distance),
        Interpolation::Quadratic => fit(2).or_else(|| fit(1)).unwrap_or_else(inverse_distance),
    }
}

/// Weighted least-squares fit of a polynomial of `degree` (1 or 2) through the cell values of
/// `cells`, evaluated at `x`: returns the weight of each cell. The donor (first cell) gets a
/// large weight so the fit passes close to it; the others are weighted by inverse squared
/// distance. Coordinates are scaled by the stencil size for conditioning. The weights sum to one
/// and reproduce every polynomial of that degree exactly.
fn ls_weights(cc: &[V3], x: V3, xd: V3, cells: &[usize], degree: usize, two_d: bool) -> Option<Vec<(usize, f64)>> {
    let dims = if two_d { 2 } else { 3 };
    let basis = |r: V3| -> Vec<f64> {
        let mut b = vec![1.0];
        b.extend_from_slice(&r[..dims]);
        if degree == 2 {
            for i in 0..dims {
                for j in i..dims {
                    b.push(r[i] * r[j]);
                }
            }
        }
        b
    };
    let nb = basis([0.0; 3]).len();
    if cells.len() < nb + 1 {
        return None;
    }
    let h = cells.iter().map(|&k| norm(sub(cc[k], xd))).fold(0.0, f64::max).max(1e-300);
    let rel = |p: V3| sub(p, xd).map(|v| v / h);
    let rows: Vec<(Vec<f64>, f64)> = cells
        .iter()
        .enumerate()
        .map(|(i, &k)| {
            let r = rel(cc[k]);
            let w = if i == 0 { 100.0 } else { 1.0 / dot(r, r).max(1e-12) };
            (basis(r), w)
        })
        .collect();
    // Normal equations N = Aᵀ W A, then c_k = w_k a_kᵀ N⁻¹ b(x).
    let mut n = vec![vec![0.0; nb]; nb];
    for (a, w) in &rows {
        for i in 0..nb {
            for j in 0..nb {
                n[i][j] += w * a[i] * a[j];
            }
        }
    }
    let y = solve_dense(n, basis(rel(x)))?;
    Some(cells.iter().zip(&rows).map(|(&k, (a, w))| (k, w * a.iter().zip(&y).map(|(p, q)| p * q).sum::<f64>())).collect())
}

/// Solve a small dense system by Gaussian elimination with partial pivoting.
fn solve_dense(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    let scale = a.iter().flatten().map(|v| v.abs()).fold(0.0, f64::max);
    for col in 0..n {
        let piv = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[piv][col].abs() <= 1e-12 * scale {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let (top, rest) = a.split_at_mut(col + 1);
        let pivot_row = &top[col];
        for (k, row) in rest.iter_mut().enumerate() {
            let f = row[col] / pivot_row[col];
            if f != 0.0 {
                for (x, p) in row[col..].iter_mut().zip(&pivot_row[col..]) {
                    *x -= f * p;
                }
                b[col + 1 + k] -= f * b[col];
            }
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let s: f64 = (r + 1..n).map(|k| a[r][k] * x[k]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    Some(x)
}

/// Volume of a tetrahedron (unsigned).
fn tet_volume(t: &[V3; 4]) -> f64 {
    let a = [t[1][0] - t[0][0], t[1][1] - t[0][1], t[1][2] - t[0][2]];
    let b = [t[2][0] - t[0][0], t[2][1] - t[0][1], t[2][2] - t[0][2]];
    let c = [t[3][0] - t[0][0], t[3][1] - t[0][1], t[3][2] - t[0][2]];
    (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])).abs() / 6.0
}

/// s³ points spread evenly through a tetrahedron: the centres of an s×s×s grid in the unit
/// cube, folded onto the tetrahedron by a map that keeps volume (so equal cube cells become
/// equal parts of the tetrahedron).
fn tet_samples(t: &[V3; 4], s: usize) -> Vec<V3> {
    let mut out = Vec::with_capacity(s * s * s);
    let h = 1.0 / s as f64;
    for i in 0..s {
        for j in 0..s {
            for k in 0..s {
                let (mut a, mut b, mut c) = ((i as f64 + 0.5) * h, (j as f64 + 0.5) * h, (k as f64 + 0.5) * h);
                if a + b > 1.0 {
                    a = 1.0 - a;
                    b = 1.0 - b;
                }
                if b + c > 1.0 {
                    let tmp = c;
                    c = 1.0 - a - b;
                    b = 1.0 - tmp;
                } else if a + b + c > 1.0 {
                    let tmp = c;
                    c = a + b + c - 1.0;
                    a = 1.0 - b - tmp;
                }
                out.push(std::array::from_fn(|d| t[0][d] + a * (t[1][d] - t[0][d]) + b * (t[2][d] - t[0][d]) + c * (t[3][d] - t[0][d])));
            }
        }
    }
    out
}
