// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mixing planes from the case: what [`crate::solver::FvSolver`] does with a mesh interface of
//! kind mixing plane ([`fluidcraft_case::mixing`]).
//!
//! # Which side is upstream
//!
//! The rows on the two sides of a mixing plane are meshed apart, so its sides belong to parts of
//! the mesh that are not joined to each other ([`crate::periodic::join_region`] glues only the
//! glued interfaces). Unless the interface names its upstream side, [`plan`] follows the mixing
//! planes from the region's inlets: the side whose part the inlets reach first, through the
//! other mixing planes, is upstream. Without inlets the side nearer the outlets is downstream,
//! and with neither, side A is upstream. The upstream side is an outlet of its part, the
//! downstream side an inlet of its own ([`Plan::flow_bc`]).
//!
//! # The axis
//!
//! The rotating zone next to the plane gives the axis: the zone that holds most of the cells
//! along one of the plane's sides (that side turns with the rotor). A plane between two rows at
//! rest, in a multistage machine, takes the axis of the rotating zone nearest to holding either
//! side, and the run notes it.
//!
//! # Where the plane lies
//!
//! The faces of the walls that lean round the axis (|n·e_θ| above [`BLADE_LEAN`]) are blades;
//! hub and casing are surfaces of revolution and do not lean. The plane's place between the
//! blades of its two rows, measured along its through-flow direction from the upstream row's
//! nearest blade face to the downstream row's, goes into the run's summary, and the advisor
//! asks for about midway (`bp.mesh.mixing_plane_position`).
#![allow(clippy::result_large_err)]

use super::{Axis, MixingPlane, Side, Spec};
use crate::simple::{FlowBc, Simple};
use crate::FvMesh;
use fluidcraft_case::mixing::{mixing_planes, InterfaceSide};
use fluidcraft_case::setup::{BoundaryKind, Continuum, Region, Time};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::zones::ZoneModel;
use fluidcraft_case::NodePath;
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::PolyMesh;
use std::collections::VecDeque;

/// Wall faces that lean round the axis by more than this (|n·e_θ| of their unit normal) are
/// blade faces (FluidCraft's choice: a blade at 17° or more to the meridional plane).
pub const BLADE_LEAN: f64 = 0.3;

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// A mixing plane as the case sets it, to be built on the flow's mesh.
#[derive(Clone, Debug)]
pub struct Planned {
    pub name: String,
    /// The interface's tree node.
    pub node: String,
    /// The surfaces of the upstream side and of the downstream side.
    pub upstream: Vec<String>,
    pub downstream: Vec<String>,
    /// Which side of the interface is upstream, and how that was found ("as set", "from the
    /// inlets", "from the outlets", "side A").
    pub upstream_side: InterfaceSide,
    pub found: &'static str,
    pub axis: Axis,
    /// The rotating zone whose axis the plane takes, and the side whose cells lie in it.
    pub zone: String,
    pub turning: Option<InterfaceSide>,
    pub settings: fluidcraft_case::mixing::MixingPlane,
}

impl Planned {
    /// Which side turns and which is upstream, for the run's notes: "mixing plane Stage: side A
    /// turns with zone Impeller, side B stands still; side A is upstream (from the inlets)".
    pub fn sides(&self) -> String {
        let side = |s: InterfaceSide| match s {
            InterfaceSide::SideA => "side A",
            InterfaceSide::SideB => "side B",
        };
        let turns = match self.turning {
            Some(InterfaceSide::SideA) => format!("side A turns with zone {}, side B stands still", self.zone),
            Some(InterfaceSide::SideB) => format!("side B turns with zone {}, side A stands still", self.zone),
            None => format!("neither side turns; it averages about the axis of zone {}", self.zone),
        };
        let how = match self.found {
            "side A" => "by default: no inlet or outlet tells",
            f => f,
        };
        format!("mixing plane {}: {turns}; {} is upstream ({how})", self.name, side(self.upstream_side))
    }
}

/// The mixing planes of a region, planned from the case before the flow is built.
#[derive(Clone, Debug)]
pub struct Plan {
    pub planes: Vec<Planned>,
    /// The connected part of the mesh each cell belongs to.
    parts: Vec<usize>,
    /// What planning noticed, for the run's warnings.
    pub notes: Vec<String>,
}

/// The connected parts of `mesh`: cells joined through internal faces (periodic pairs and glued
/// interfaces included) share a part.
pub(crate) fn connected_parts(mesh: &PolyMesh) -> Vec<usize> {
    let n = mesh.n_cells();
    let mut parent: Vec<usize> = (0..n).collect();
    fn root(p: &mut [usize], mut c: usize) -> usize {
        while p[c] != c {
            p[c] = p[p[c]];
            c = p[c];
        }
        c
    }
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    for f in 0..mesh.n_internal_faces() {
        let (a, b) = (root(&mut parent, own[f]), root(&mut parent, nb[f]));
        if a != b {
            parent[a.max(b)] = a.min(b);
        }
    }
    // numbered 0, 1, … in the order of their first cell
    let mut number = vec![usize::MAX; n];
    let mut next = 0;
    (0..n)
        .map(|c| {
            let r = root(&mut parent, c);
            if number[r] == usize::MAX {
                number[r] = next;
                next += 1;
            }
            number[r]
        })
        .collect()
}

/// The part that most of the cells along faces `faces` belong to.
fn part_of(parts: &[usize], own: &[usize], faces: impl Iterator<Item = usize>) -> Option<usize> {
    let mut count: Vec<(usize, usize)> = vec![];
    for f in faces {
        let p = parts[own[f]];
        match count.iter_mut().find(|c| c.0 == p) {
            Some(c) => c.1 += 1,
            None => count.push((p, 1)),
        }
    }
    count.into_iter().max_by_key(|c| (c.1, std::cmp::Reverse(c.0))).map(|c| c.0)
}

/// How many mixing planes away from `sources` each part is (usize::MAX: not reached).
fn distances(n: usize, sources: &[usize], links: &[(usize, usize)]) -> Vec<usize> {
    let mut d = vec![usize::MAX; n];
    let mut queue: VecDeque<usize> = VecDeque::new();
    for &s in sources {
        if d[s] == usize::MAX {
            d[s] = 0;
            queue.push_back(s);
        }
    }
    while let Some(c) = queue.pop_front() {
        for &(x, y) in links {
            for (from, to) in [(x, y), (y, x)] {
                if from == c && d[to] == usize::MAX {
                    d[to] = d[c] + 1;
                    queue.push_back(to);
                }
            }
        }
    }
    d
}

/// The mixing planes of region `reg` (physics `phys`, tree node `node`) on its joined mesh
/// `mesh`, whose patches are named as the case's surfaces; None when it has none. Refused: a
/// run through time, a density that varies, thermal radiation, a region without a rotating
/// zone with an axis, surfaces the mesh does not have.
pub fn plan(reg: &Region, phys: &Continuum, node: &str, mesh: &PolyMesh) -> Result<Option<Plan>, SolverError> {
    let planes = mixing_planes(reg);
    let Some((first, _)) = planes.first() else { return Ok(None) };
    let inode = |name: &str| format!("{node}/interfaces/{name}");
    let here = inode(&first.name);
    if phys.time == Time::Transient {
        return Err(err(
            format!("interface {} is a mixing plane, which is steady, and physics {} runs through time", first.name, phys.name),
            &here,
            "make the physics steady, or glue the interface and turn the rotor with a sliding mesh",
        ));
    }
    if phys.density.is_variable() || !phys.equation_of_state.is_constant_density() {
        return Err(err(
            format!("interface {} is a mixing plane, which passes a flow of constant density, and the density of physics {} varies", first.name, phys.name),
            &here,
            "set the density constant (or Boussinesq), or glue the interface",
        ));
    }
    if phys.energy.as_ref().is_some_and(|e| e.radiation.is_some()) {
        return Err(err(format!("physics {} has thermal radiation, which does not cross a mixing plane yet", phys.name), &here, "switch the radiation off, or glue the interface"));
    }
    let zones: Vec<_> = reg
        .zones
        .iter()
        .filter_map(|z| match &z.model {
            ZoneModel::Rotating(r) => r.spin(&z.shape).map(|s| (z, s)),
            _ => None,
        })
        .collect();
    if zones.is_empty() {
        return Err(err(
            format!("interface {} is a mixing plane, and region {} has no rotating zone with an axis for it to take", first.name, reg.name),
            &here,
            "add a rotating zone around the rotor (a rotating frame), or glue the interface",
        ));
    }
    let own = mesh.owner();
    let faces_of = |names: &[String]| names.iter().filter_map(|n| mesh.patch(n)).flat_map(|p| p.faces()).collect::<Vec<usize>>();
    for (i, _) in &planes {
        if let Some(n) = i.side_a.iter().chain(&i.side_b).find(|n| mesh.patch(n).is_none()) {
            return Err(err(format!("interface {}: the mesh has no surface {n}", i.name), &inode(&i.name), "check the interface's surfaces: each side names surfaces of the mesh"));
        }
    }
    let parts = connected_parts(mesh);
    let n_parts = parts.iter().max().map_or(0, |m| m + 1);
    // the parts the inlets and outlets are on
    let (mut inlets, mut outlets) = (vec![], vec![]);
    for p in mesh.patches() {
        let Some(b) = reg.boundaries.iter().find(|b| b.name == p.name || b.surfaces.contains(&p.name)) else { continue };
        let to = match b.kind {
            BoundaryKind::Inlet { .. } => &mut inlets,
            BoundaryKind::Outlet { .. } => &mut outlets,
            _ => continue,
        };
        to.extend(p.faces().map(|f| parts[own[f]]));
    }
    for v in [&mut inlets, &mut outlets] {
        v.sort_unstable();
        v.dedup();
    }
    let sides: Vec<(Option<usize>, Option<usize>)> =
        planes.iter().map(|(i, _)| (part_of(&parts, own, faces_of(&i.side_a).into_iter()), part_of(&parts, own, faces_of(&i.side_b).into_iter()))).collect();
    let links: Vec<(usize, usize)> = sides.iter().filter_map(|s| s.0.zip(s.1)).filter(|(a, b)| a != b).collect();
    let (from_in, from_out) = (distances(n_parts, &inlets, &links), distances(n_parts, &outlets, &links));
    let cc = mesh.cell_centres();
    let mut notes = vec![];
    let mut planned = vec![];
    for ((i, settings), (pa, pb)) in planes.into_iter().zip(sides) {
        use InterfaceSide::{SideA, SideB};
        let (upstream_side, found) = match (settings.upstream, pa.zip(pb).filter(|(a, b)| a != b)) {
            (Some(s), _) => (s, "as set"),
            (None, Some((a, b))) if from_in[a] < from_in[b] => (SideA, "from the inlets"),
            (None, Some((a, b))) if from_in[b] < from_in[a] => (SideB, "from the inlets"),
            (None, Some((a, b))) if from_out[b] < from_out[a] => (SideA, "from the outlets"),
            (None, Some((a, b))) if from_out[a] < from_out[b] => (SideB, "from the outlets"),
            (None, _) => (SideA, "side A"),
        };
        if pa.is_some() && pa == pb {
            notes.push(format!("mixing plane {}: its two sides are joined through the mesh elsewhere, so the flow can go round the plane; mesh the two rows apart", i.name));
        }
        // the rotating zone that holds most of the cells along one side
        let inside = |names: &[String], shape: &fluidcraft_case::setup::ZoneShape| {
            let faces = faces_of(names);
            faces.iter().filter(|&&f| shape.contains(cc[own[f]])).count() as f64 / faces.len().max(1) as f64
        };
        let (share, a_in, zone, spin) = zones
            .iter()
            .map(|(z, s)| {
                let (sa, sb) = (inside(&i.side_a, &z.shape), inside(&i.side_b, &z.shape));
                (sa.max(sb), sa >= sb, z, s)
            })
            .fold(None, |best: Option<(f64, bool, _, _)>, x| match best {
                Some(b) if b.0 >= x.0 => Some(b),
                _ => Some(x),
            })
            .expect("a rotating zone");
        let turning = (share > 0.5).then_some(if a_in { SideA } else { SideB });
        if turning.is_none() {
            notes.push(format!("mixing plane {}: neither of its sides lies in a rotating zone; it averages about the axis of zone {}", i.name, zone.name));
        }
        let axis = Axis::new(spin.origin, spin.axis)
            .ok_or_else(|| err(format!("zone {} has no rotation axis", zone.name), &format!("{node}/zones/{}", zone.name), "give the zone an axis"))?;
        let (upstream, downstream) = match upstream_side {
            SideA => (i.side_a.clone(), i.side_b.clone()),
            SideB => (i.side_b.clone(), i.side_a.clone()),
        };
        planned.push(Planned {
            name: i.name.clone(),
            node: inode(&i.name),
            upstream,
            downstream,
            upstream_side,
            found,
            axis,
            zone: zone.name.clone(),
            turning,
            settings: settings.clone(),
        });
    }
    Ok(Some(Plan { planes: planned, parts, notes }))
}

impl Plan {
    /// The flow condition of mesh patch `patch` when it is a side of a mixing plane: an outlet
    /// upstream (its pressure comes from the plane), an inlet downstream (its velocity too).
    pub fn flow_bc(&self, patch: &str) -> Option<FlowBc> {
        let has = |v: &[String]| v.iter().any(|s| s == patch);
        self.planes.iter().find_map(|p| {
            if has(&p.upstream) {
                Some(FlowBc::Outlet(0.0))
            } else if has(&p.downstream) {
                Some(FlowBc::inlet(|_| [0.0; 3]))
            } else {
                None
            }
        })
    }

    /// The planes on the flow's mesh, with their place between the blades of their rows (the
    /// no-slip walls `walls`).
    pub fn build(self, flow: &Simple, walls: &[String]) -> Result<MixingPlanes, SolverError> {
        let mut planes = vec![];
        for p in &self.planes {
            let spec = Spec { name: &p.name, upstream: &p.upstream, downstream: &p.downstream, axis: p.axis, bands: p.settings.bands, averaging: p.settings.averaging };
            let mut mp = MixingPlane::new(&flow.m, &spec).map_err(|e| {
                err(e, &p.node, "the two sides must lie on one surface of revolution about the rotating zone's axis (a disc, a cylinder or a cone) and face each other")
            })?;
            mp.gap_position = gap_position(&flow.m, &mp, &self.parts, walls);
            planes.push(mp);
        }
        Ok(MixingPlanes { planes, planned: self.planes, notes: self.notes })
    }
}

/// Where plane `mp` lies between the blades of its two rows: 0 at the upstream row's nearest
/// blade face, 1 at the downstream row's, measured along the through-flow direction; None
/// unless both rows have blades among the walls `walls`.
fn gap_position(m: &FvMesh, mp: &MixingPlane, parts: &[usize], walls: &[String]) -> Option<f64> {
    let (own, fc, sf) = (m.mesh.owner(), m.mesh.face_centres(), m.mesh.face_areas());
    let level = |f: usize| {
        let (z, r, _, _) = mp.axis.cylindrical(fc[f]);
        mp.normal[0] * z + mp.normal[1] * r
    };
    let (mut at, mut area) = (0.0, 0.0);
    for side in [&mp.upstream, &mp.downstream] {
        for &f in &side.faces {
            let a = norm(sf[f]);
            at += level(f) * a;
            area += a;
        }
    }
    let at = at / area.max(1e-300);
    let part = |s: &Side| part_of(parts, own, s.faces.iter().copied());
    let (pu, pd) = (part(&mp.upstream)?, part(&mp.downstream)?);
    if pu == pd {
        return None;
    }
    let (mut du, mut dd) = (f64::INFINITY, f64::INFINITY);
    for p in walls.iter().filter_map(|w| m.mesh.patch(w)) {
        for f in p.faces() {
            let a = norm(sf[f]);
            let (_, _, _, et) = mp.axis.cylindrical(fc[f]);
            if a <= 0.0 || (dot(sf[f], et) / a).abs() <= BLADE_LEAN {
                continue;
            }
            let d = level(f) - at;
            let part = parts[own[f]];
            if part == pu && d < 0.0 {
                du = du.min(-d);
            } else if part == pd && d > 0.0 {
                dd = dd.min(d);
            }
        }
    }
    (du.is_finite() && dd.is_finite() && du + dd > 0.0).then(|| du / (du + dd))
}

/// The mixing planes of a run.
#[derive(Clone, Debug)]
pub struct MixingPlanes {
    pub planes: Vec<MixingPlane>,
    pub planned: Vec<Planned>,
    notes: Vec<String>,
}

impl MixingPlanes {
    /// The first exchange, from the starting field, then the starting field made divergence
    /// free again with the downstream sides' new inflow ([`Simple::potential_start`], the start
    /// of a steady run).
    pub fn start(&mut self, flow: &mut Simple) {
        self.update(flow);
        flow.potential_start();
    }

    /// One exchange across every plane, before an outer iteration.
    pub fn update(&mut self, flow: &mut Simple) {
        for p in self.planes.iter_mut() {
            p.update(flow);
        }
    }

    /// The run's notes: what each plane passed ([`super::Summary::line`]), then which of its
    /// sides turns and which is upstream.
    pub fn report_lines(&self, flow: &Simple, rho: f64) -> Vec<String> {
        let mut v = vec![];
        for (p, q) in self.planes.iter().zip(&self.planned) {
            v.push(p.summary(flow, rho).line());
            v.push(q.sides());
        }
        v
    }

    /// What planning noticed, and the bands whose flow turned back at the latest exchange.
    pub fn warnings(&self) -> Vec<String> {
        let mut w = self.notes.clone();
        for p in &self.planes {
            let n = p.reversed.iter().filter(|r| **r).count();
            if n > 0 {
                w.push(format!(
                    "mixing plane {}: the flow turned back through {n} of its {} bands, which passed nothing on (the downstream side kept its own values there); move the plane to where the flow goes one way, or let the run settle",
                    p.name, p.bands
                ));
            }
        }
        w
    }

    /// The band of every cell next to the planes' sides, counted from 1, NaN in the other cells
    /// (the "Mixing plane band" cell field, which scenes draw).
    pub fn band_cells(&self, m: &FvMesh) -> Vec<f64> {
        let faces = self.band_field(m);
        let (own, ni) = (m.mesh.owner(), m.n_internal());
        let mut v = vec![f64::NAN; m.n_cells()];
        for (b, band) in faces.iter().enumerate().filter(|(_, x)| x.is_finite()) {
            v[own[ni + b]] = *band;
        }
        v
    }

    /// The band of every face of the planes' sides, counted from 1, NaN on the other boundary
    /// faces (the "Mixing plane band" face field).
    pub fn band_field(&self, m: &FvMesh) -> Vec<f64> {
        let mut v = vec![f64::NAN; m.mesh.n_faces() - m.n_internal()];
        for p in &self.planes {
            p.mark_bands(m, &mut v);
        }
        v
    }
}
