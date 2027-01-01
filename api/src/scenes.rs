// SPDX-License-Identifier: AGPL-3.0-or-later
//! Field scenes drawn from a solution: the displayers of a [`FieldScene`] become a [`Drawing`]
//! from a run's fields (live, or saved with the run) and the case's field functions, and a
//! picture of it drawn on the CPU. `scene.render`, reports and Studio without a GPU use it, so
//! a scene looks the same everywhere.

use fluidcraft::case::{Case, Scene, SceneKind};
use fluidcraft::tunnel::picture_plane;
use fluidcraft_case::motion::Transform;
use fluidcraft_case::scene::{ColorBy, ColorScaleSpec, DerivedPart, Displayer, FieldFunction, FieldRef, FieldScene, PartShape, RangeSpec, Shape, View};
use fluidcraft_post::scene::{Geometry, Parts};
use fluidcraft_post::{render_view, Drawing, Evaluator, FieldKind, FieldSet, Image, Origin, RenderOptions};
use serde_json::{json, Value};
use std::sync::Arc;

/// The field scene called `name`, or why there is none.
pub fn field_scene<'a>(case: &'a Case, name: &str) -> Result<&'a FieldScene, String> {
    let s = case.scenes.by_name(name).ok_or_else(|| {
        let names: Vec<&str> = case.scenes.iter().map(|s| s.name.as_str()).collect();
        format!("there is no scene \"{name}\"; the scenes are {}", names.join(", "))
    })?;
    let what = match &s.kind {
        SceneKind::Field(f) => return Ok(f),
        SceneKind::Geometry => "geometry",
        SceneKind::VelocityHorizontal | SceneKind::VelocityVertical => "velocity-plane",
        SceneKind::Mesh { .. } => "mesh",
    };
    Err(format!("scene \"{name}\" is a {what} scene, not a field scene: it has no displayers to draw"))
}

/// The walls of the parts in plain grey, beside what a scene colours. With the fluid `inside` them
/// they are see-through: they would hide all of it.
pub fn grey_part(inside: bool) -> Displayer {
    let mut d = Displayer::new("Part", Shape::Surfaces { names: vec![] }, ColorBy::Solid { rgb: [0.75; 3] });
    if inside {
        d.opacity = 0.15;
    }
    d
}

/// The surfaces the flow comes in through when the fluid is inside the parts, where its streamlines
/// start: those of the inlets, else those of every opening. `None` with the fluid around them.
pub fn inlets_inside(case: &Case) -> Option<Vec<String>> {
    use fluidcraft_case::setup::BoundaryKind as K;
    let region = case.setup.regions.get(0).filter(|_| case.fluid_inside())?;
    let of = |pick: &dyn Fn(&K) -> bool| -> Vec<String> { region.boundaries.iter().filter(|b| pick(&b.kind)).flat_map(|b| b.surfaces.iter().cloned()).collect() };
    let inlets = of(&|k| matches!(k, K::Inlet { .. } | K::MassFlowInlet { .. } | K::VolumeFlowInlet { .. } | K::TotalPressureInlet { .. } | K::FreeStream { .. }));
    Some(if inlets.is_empty() { of(&|k| !matches!(k, K::Wall { .. } | K::Symmetry)) } else { inlets })
}

/// The field scene a velocity-plane scene ("Velocity, Z section", "Velocity, Y section") stands
/// for, placed in the solution `set`: a section through the middle of the domain, or of the `parts`' box
/// (m) where that passes beside them ([`picture_plane`]),
/// coloured by velocity magnitude over the range on the plane, with the part's surfaces ([`grey_part`],
/// with the fluid `inside` them or not), seen square on (from above for the
/// horizontal plane, x to the right and y up; from the side for the vertical one, x to the right
/// and z up). It draws every solver's fields, live or saved, the same way; None for other kinds
/// or fields with no extent.
pub fn velocity_plane(kind: &SceneKind, set: &FieldSet, inside: bool, parts: Option<crate::mesh::PartBox>) -> Option<FieldScene> {
    let (normal, view, name) = match kind {
        SceneKind::VelocityHorizontal => ([0.0, 0.0, 1.0], View::Top, "Plane across Z"),
        SceneKind::VelocityVertical => ([0.0, 1.0, 0.0], View::Right, "Plane across Y"),
        _ => return None,
    };
    let (lo, hi) = set.bounds()?;
    let origin = [0, 1, 2].map(|a| {
        let middle = 0.5 * (lo[a] + hi[a]);
        parts.map_or(middle, |(from, to)| picture_plane(middle, [from[a], to[a]]))
    });
    let plane = Displayer::new(
        name,
        Shape::Section { origin, normal },
        ColorBy::Field { field: FieldRef::new("Velocity"), scale: ColorScaleSpec { range: RangeSpec::Visible, ..ColorScaleSpec::default() } },
    );
    Some(FieldScene { displayers: vec![grey_part(inside), plane], view, outline: true, axes: true, ..Default::default() })
}

/// Whether the case solves the heat of a flow inside the parts, or of one that rises by its own warmth alone, for
/// [`follow_the_heat`].
pub(crate) fn heated(case: &Case) -> bool {
    (case.fluid_inside() || case.in_still_fluid()) && case.start_temperature().is_some()
}

/// The heat of such a flow ([`heated`]) is solved from now on, or no longer (`was`: whether it was before): a scene of the
/// temperature comes beside those of the velocity, unless one shows it, and goes again while it is as it was made. Returns
/// what was done.
pub(crate) fn follow_the_heat(case: &mut Case, was: bool) -> Option<String> {
    let now = heated(case);
    if now == was {
        return None;
    }
    let shows = |s: &Scene| matches!(&s.kind, SceneKind::Field(f) if f.fields().contains(&"Temperature"));
    if now {
        if case.scenes.iter().any(shows) {
            return None;
        }
        let made = temperature_plane(case, warmth_from_above(case), case.fluid_inside())?;
        let told = format!("scene \"{}\" added", made.name);
        let first = case.scenes.iter().position(|s| matches!(s.kind, SceneKind::VelocityHorizontal | SceneKind::VelocityVertical));
        case.scenes.0.insert(first.unwrap_or(case.scenes.len()), made);
        return Some(told);
    }
    // (it was made for the flow that there was: in the section that showed most of that, with the parts as they were seen in it)
    let as_made = [(false, false), (false, true), (true, false), (true, true)].map(|(above, inside)| temperature_plane(case, above, inside));
    let i = case.scenes.iter().position(|s| as_made.iter().flatten().any(|m| m == s))?;
    let gone = case.scenes.0.remove(i);
    Some(format!("scene \"{}\" removed", gone.name))
}

/// Whether the section from above shows more of a flow inside the parts than the one from the side, both through the middle
/// of the parts: the one that more of their openings lie in does, such as that of a pipe with its branch. With as much in
/// both it is the one that cuts the parts, whose box is `size`, the longest way, so that a bent pipe shows from end to end.
fn inside_from_above(case: &Case, size: Option<[f64; 3]>) -> bool {
    let cut = |a: usize| -> Option<f64> {
        let g = crate::session::case_part_geometry(case)?;
        let (made, middle) = (case.inside()?.ok()?, 0.5 * (g.lo[a] + g.hi[a]));
        let openings = made.pieces.iter().filter(|p| p.role == fluidcraft::inside::Role::Opening);
        let in_it = |p: &&fluidcraft::inside::Piece| {
            let along = || p.tris.iter().flatten().map(|v| v[a]);
            along().any(|v| v < middle) && along().any(|v| v > middle)
        };
        Some(openings.filter(in_it).map(|p| p.area).sum())
    };
    match (cut(2), cut(1)) {
        (Some(above), Some(side)) if (above - side).abs() > 0.01 * above.max(side) => above > side,
        _ => size.is_none_or(|s| s[2] <= 1.001 * s[1]),
    }
}

/// Whether what rises by its own warmth alone rises in the section from above, as it does under gravity along Y, and not in
/// the one from the side. None where something else moves the fluid ([`Case::in_still_fluid`]).
fn rises_from_above(case: &Case) -> Option<bool> {
    let region = case.setup.regions.get(0).filter(|_| case.in_still_fluid())?;
    Some(crate::warmth::along(case.setup.physics.by_name(&region.physics)?.gravity?) == 1)
}

/// Whether the section from above shows more of how warm such a flow ([`heated`]) is than the one from the side, as
/// [`live_scene`] picks it for the velocity.
fn warmth_from_above(case: &Case) -> bool {
    let size = || crate::session::case_part_geometry(case).map(|g| [0, 1, 2].map(|a| g.hi[a] - g.lo[a]));
    rises_from_above(case).filter(|_| !case.fluid_inside()).unwrap_or_else(|| inside_from_above(case, size()))
}

/// The temperature in the section through the middle of the parts, from above or from the side, with the parts seen through
/// where the fluid is `inside` them. In °C, unless you have picked a unit for temperatures.
fn temperature_plane(case: &Case, from_above: bool, inside: bool) -> Option<Scene> {
    let g = crate::session::case_part_geometry(case)?;
    let origin = [0, 1, 2].map(|a| 0.5 * (g.lo[a] + g.hi[a]));
    let (axis, normal, view) = if from_above { ("Z", [0.0, 0.0, 1.0], View::Top) } else { ("Y", [0.0, 1.0, 0.0], View::Right) };
    let unit = if fluidcraft_case::units::preferred_for(fluidcraft_case::units::Dim::TEMPERATURE).is_none() { "°C" } else { "" };
    let scale = ColorScaleSpec { map: fluidcraft_case::scene::Colormap::Plasma, range: RangeSpec::Visible, unit: unit.into(), ..Default::default() };
    let plane = Displayer::new(format!("Plane across {axis}"), Shape::Section { origin, normal }, ColorBy::Field { field: FieldRef::new("Temperature"), scale });
    let scene = FieldScene { displayers: vec![grey_part(inside), plane], view, outline: false, axes: true, ..Default::default() };
    Some(Scene::new(format!("Temperature, {axis} section"), SceneKind::Field(scene)))
}

/// The scene that shows a run from its start: the first field scene of the case's own, as an
/// example has or a user makes, else a velocity plane. That is the one from above, or the one from
/// the side when the part, whose box is `size`, reaches the middle of the domain only that way: a car
/// on its road is seen best with the road under it and its wake behind. With the fluid inside
/// the parts it is the one that more of their openings lie in ([`inside_from_above`]), and where nothing blows the one that
/// what is warm rises in.
pub fn live_scene(case: &Case, size: Option<[f64; 3]>) -> Option<&Scene> {
    let own = |s: &&Scene| matches!(&s.kind, SceneKind::Field(f) if f.displayers.iter().any(|d| d.visible));
    if let Some(s) = case.scenes.iter().find(own) {
        return Some(s);
    }
    let scene = |k: SceneKind| case.scenes.iter().find(|s| s.kind == k);
    let sides = case.setup.regions.get(0).map(|r| &r.domain).zip(size).map(|(d, size)| {
        let size = size.map(|v| v * case.tunnel.scale);
        (d.metres(size), size)
    });
    let through = |a: usize| sides.is_none_or(|(d, size)| (d[a][1] - d[a][0]).abs() <= size[a]);
    let (above, side) = (scene(SceneKind::VelocityHorizontal), scene(SceneKind::VelocityVertical));
    let from_above = if case.fluid_inside() { inside_from_above(case, size) } else { rises_from_above(case).unwrap_or_else(|| through(2) || !through(1)) };
    if from_above {
        above.or(side)
    } else {
        side.or(above)
    }
}

/// The parts' triangles in metres, so part surfaces can be drawn on lattice zones (which have no
/// boundary faces); nothing without a part. A wind tunnel made of parts has one entry per part,
/// named after it, which "<part>/*" and "<part>/<surface>" pick as well (a part is drawn whole),
/// and "Part" picks all of them unless one is called so; else there is the one part, named after
/// the case's.
pub fn part_geometry(case: &Case) -> Vec<Geometry> {
    let o = case.in_lab().tunnel_opts();
    if o.stl.as_os_str().is_empty() && o.parts.is_empty() {
        return vec![];
    }
    let entry = |name: String, also: Vec<String>, tris: &[[[f64; 3]; 3]], s: f64| {
        let triangles: Vec<[[f32; 3]; 3]> = tris.iter().map(|t| t.map(|p| p.map(|v| (v * s) as f32))).collect();
        Geometry { name, also, triangles: Arc::new(triangles), transform: Transform::default() }
    };
    if !o.parts.is_empty() {
        let all = !o.parts.iter().any(|p| p.name == "Part");
        // a part's surface is made in metres
        return o
            .parts
            .iter()
            .filter_map(|p| {
                let made = p.surface(std::path::Path::new(".")).ok()?;
                let mut also = vec![format!("{}/*", p.name)];
                also.extend(made.groups);
                if all {
                    also.push("Part".to_string());
                }
                Some(entry(p.name.clone(), also, &made.tris, 1.0))
            })
            .collect();
    }
    let Ok(tris) = fluidcraft::tunnel::read_part(&o) else { return vec![] };
    vec![entry(lattice_part(case), vec![], &tris, case.tunnel.scale)]
}

/// The name a lattice run draws the case's one part by ([`part_geometry`]), or "Part" for a wind
/// tunnel made of parts, where it picks all of them.
pub fn lattice_part(case: &Case) -> String {
    case.setup.parts.iter().next().filter(|_| case.tunnel.parts.is_empty()).map_or_else(|| "Part".to_string(), |p| p.name.clone())
}

/// The names a lattice run draws the parts by that `surfaces` reach (named as the setup names
/// them, patterns allowed; the sides of the domain are no surfaces of a part): in a wind tunnel
/// made of parts, those with a surface among them, else the case's one part.
pub fn lattice_parts_of(case: &Case, surfaces: &[String]) -> Vec<String> {
    use fluidcraft_case::setup::surface_matches;
    let of_parts: Vec<&str> = surfaces.iter().filter(|s| !s.starts_with("domain/")).map(String::as_str).collect();
    if case.tunnel.parts.is_empty() {
        return if of_parts.is_empty() { vec![] } else { vec![lattice_part(case)] };
    }
    let reached = |p: &fluidcraft::parts::Part| {
        of_parts.iter().any(|x| match x.split_once('/') {
            Some((part, _)) => surface_matches(part, &p.name),
            // a pattern over whole names ("*top") or the part itself
            None => surface_matches(x, &p.name) || p.surface_names(std::path::Path::new(".")).is_ok_and(|s| s.iter().any(|s| surface_matches(x, &format!("{}/{s}", p.name)))),
        })
    };
    case.tunnel.parts.iter().filter(|p| reached(p)).map(|p| p.name.clone()).collect()
}

/// The triangles of the case's derived parts that are surfaces from files, in metres, named
/// after their part. A file that cannot be read is left out (the scene says so).
pub fn part_meshes(case: &Case) -> Vec<Geometry> {
    case.derived_parts
        .iter()
        .filter_map(|p| match &p.shape {
            PartShape::Stl { path, scale } => {
                let tris = fluidcraft::stl::read_stl(path).ok()?;
                let s = if *scale > 0.0 { *scale } else { 1.0 };
                let triangles: Vec<[[f32; 3]; 3]> = tris.iter().map(|t| t.map(|q| q.map(|v| (v * s) as f32))).collect();
                Some(Geometry { name: p.name.clone(), also: vec![], triangles: Arc::new(triangles), transform: Transform::default() })
            }
            _ => None,
        })
        .collect()
}

/// What decides [`part_meshes`]: the files and scales of the parts from files.
pub fn part_meshes_key(case: &Case) -> String {
    let v: Vec<String> = case.derived_parts.iter().filter(|p| matches!(p.shape, PartShape::Stl { .. })).map(|p| format!("{}={:?}", p.name, p.shape)).collect();
    v.join("|")
}

/// The case's derived parts, and after them its physics zones in their own shapes
/// ([`zone_parts`]): a scene names both alike.
pub fn derived_parts(case: &Case) -> Vec<DerivedPart> {
    let mut v: Vec<DerivedPart> = case.derived_parts.iter().cloned().collect();
    v.extend(zone_parts(case));
    v
}

/// The physics zones (a tree's crown, a propeller disk, a porous medium) as derived parts named
/// after them. A name that a boundary, a part or a derived part has stands for that one, so a
/// zone of the same name is left out, as is the second of two zones that share theirs.
pub fn zone_parts(case: &Case) -> Vec<DerivedPart> {
    use fluidcraft_case::setup::ZoneShape;
    let s = &case.setup;
    let mut v: Vec<DerivedPart> = vec![];
    for z in s.regions.iter().flat_map(|r| r.zones.iter()) {
        let n = &z.name;
        let taken = case.derived_parts.by_name(n).is_some()
            || s.parts.by_name(n).is_some()
            || case.tunnel.parts.iter().any(|p| p.name == *n)
            || *n == lattice_part(case)
            || s.regions.iter().any(|r| r.boundaries.by_name(n).is_some())
            || v.iter().any(|p| p.name == *n);
        if taken {
            continue;
        }
        let shape = match z.shape {
            ZoneShape::Sphere { centre, radius } => PartShape::Sphere { centre, radius },
            ZoneShape::Box { min, max } => PartShape::Cuboid { min, max },
            ZoneShape::TurnedBox { centre, size, turn } => PartShape::TurnedBox { centre, size, turn },
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                let half = fluidcraft_post::geom::scale(axis, 0.5 * length / fluidcraft_post::geom::norm(axis).max(1e-300));
                PartShape::Cylinder { from: fluidcraft_post::geom::sub(centre, half), to: fluidcraft_post::geom::add(centre, half), radius }
            }
        };
        v.push(DerivedPart::new(n.clone(), shape));
    }
    v
}

/// The case's field functions, in the order the scene builder reads them, and with them its
/// parameters, which their expressions read as numbers in SI units
/// ([`fluidcraft_post::expr::parameter`]).
pub fn functions(case: &Case) -> Vec<FieldFunction> {
    let values = case.parameter_values();
    let params = values.names().filter_map(|n| {
        let v = values.get(n)?.as_ref();
        let unit = v.map(|q| fluidcraft_case::params::unit_of(q.dim)).unwrap_or_default();
        Some(fluidcraft_post::expr::parameter(n, v.map(|q| q.si).map_err(ToString::to_string), &unit))
    });
    // the case's frames: expressions name them in quotes, and the pickers list the components
    // of the vector fields in each
    let frames = case.setup.frames.iter().map(fluidcraft_post::expr::frame);
    case.field_functions.iter().cloned().chain(params).chain(frames).collect()
}

/// `scene` drawn from `set`, reading the solution's fields, the derived fields and the case's
/// field functions. Problems (a missing field, an expression that does not work) are notes on
/// the drawing; they never stop it.
/// `parts` are the case's derived parts and `meshes` the triangles of those from files
/// ([`part_meshes`]).
pub fn drawing(scene: &FieldScene, set: &FieldSet, functions: &[FieldFunction], geometry: &[Geometry], parts: &[DerivedPart], meshes: &[Geometry]) -> Drawing {
    drawing_with(scene, set, functions, geometry, parts, meshes, &[], None)
}

/// [`drawing`] with the planes of the setup's symmetry boundaries ([`symmetry_mirrors`]), which
/// the scene mirrors in when it asks for it, and the live values of the moment shown
/// ([`live_values`]) that annotations' placeholders read.
#[allow(clippy::too_many_arguments)]
pub fn drawing_with(
    scene: &FieldScene,
    set: &FieldSet,
    functions: &[FieldFunction],
    geometry: &[Geometry],
    parts: &[DerivedPart],
    meshes: &[Geometry],
    symmetry: &[fluidcraft_case::scene::Mirror],
    live: Option<fluidcraft_post::live::Live>,
) -> Drawing {
    let ev = Evaluator::new(set, functions);
    let mut d = fluidcraft_post::scene::draw_mirrored(scene, set, &ev, geometry, Parts { defs: parts, meshes }, symmetry);
    d.live = Some(live.unwrap_or_else(|| set_live(set)));
    // a field function the scene uses that cannot be computed: say why, once
    let mut used = scene.fields();
    let named: Vec<&str> = scene.displayers.iter().flat_map(|d| d.surface_names()).collect();
    used.extend(parts.iter().filter(|p| named.contains(&p.name.as_str())).filter_map(|p| p.field()).map(|f| f.name.as_str()));
    for i in ev.catalog().into_iter().filter(|i| i.origin == Origin::Function && used.contains(&i.name.as_str())) {
        if let Some(e) = i.error.filter(|_| !d.notes.iter().any(|n| n.contains(&format!("\"{}\"", i.name)))) {
            d.notes.push(format!("field function \"{}\": {e}", i.name));
        }
    }
    d
}

/// What the fields themselves say about the moment: their time and step (none for the mesh
/// shown before a run).
fn set_live(set: &FieldSet) -> fluidcraft_post::live::Live {
    let known = set.revision != 0 || set.step != 0 || set.time != 0.0;
    fluidcraft_post::live::Live { time: known.then_some(set.time), step: known.then_some(set.step), steady: set.steady, ..Default::default() }
}

/// The mirror planes of the setup's symmetry boundaries: for each domain side (`domain/y-`, ...)
/// that a symmetry boundary takes, the plane across that axis at the side of the domain `set`
/// holds, so a half model shows whole ("Mirror at symmetry boundaries").
pub fn symmetry_mirrors(case: &Case, set: &FieldSet) -> Vec<fluidcraft_case::scene::Mirror> {
    use fluidcraft_case::scene::{Mirror, MirrorAxis};
    use fluidcraft_case::setup::{BoundaryKind, DOMAIN_SURFACES};
    let Some((lo, hi)) = set.bounds() else { return vec![] };
    let mut out: Vec<Mirror> = vec![];
    for r in case.setup.regions.iter() {
        for b in r.boundaries.iter().filter(|b| matches!(b.kind, BoundaryKind::Symmetry)) {
            for surface in &b.surfaces {
                let Some(k) = DOMAIN_SURFACES.iter().position(|d| d == surface) else { continue };
                let (axis, at) = ([MirrorAxis::X, MirrorAxis::Y, MirrorAxis::Z][k / 2], if k % 2 == 0 { lo[k / 2] } else { hi[k / 2] });
                if !out.iter().any(|m| m.normal == axis) {
                    out.push(Mirror { normal: axis, at });
                }
            }
        }
    }
    out
}

/// The symmetry planes of the setup as the scene editor offers them: the axis, the side of the
/// domain and the position (when the case's domain is known from its solution `set`).
pub fn symmetry_sides(case: &Case) -> Vec<(fluidcraft_case::scene::MirrorAxis, bool)> {
    use fluidcraft_case::scene::MirrorAxis;
    use fluidcraft_case::setup::{BoundaryKind, DOMAIN_SURFACES};
    let mut out = vec![];
    for r in case.setup.regions.iter() {
        for b in r.boundaries.iter().filter(|b| matches!(b.kind, BoundaryKind::Symmetry)) {
            for surface in &b.surfaces {
                if let Some(k) = DOMAIN_SURFACES.iter().position(|d| d == surface) {
                    let e = ([MirrorAxis::X, MirrorAxis::Y, MirrorAxis::Z][k / 2], k % 2 == 1);
                    if !out.contains(&e) {
                        out.push(e);
                    }
                }
            }
        }
    }
    out
}

/// The live values of the moment `set` shows, for the text of annotations: the time and step of
/// the fields, the run's name, the case's name, and each report's value (in its display unit) at the
/// sample nearest the fields' step. They come from the session's own run while there is one,
/// else from the stored run `run` (a number in `results.list`; the newest when absent and the case
/// was opened from a file).
pub fn live_values(s: &crate::session::Session, set: &FieldSet, run: Option<u32>) -> fluidcraft_post::live::Live {
    use crate::report_table::{context_for, run_label};
    let mut live = set_live(set);
    live.case = s.case_path.as_ref().and_then(|p| p.file_stem()).map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
    let stored = if s.run.is_some() && run.is_none() { None } else { s.stored_run(run).ok().flatten() };
    let case = stored.as_ref().map_or_else(|| s.case_of_run(), |st| s.case.as_run(&st.case));
    let reports = case.reports_with_parameters();
    let (samples, ctx, label) = match (&stored, s.run.as_ref()) {
        (Some(st), _) => (st.samples.clone(), context_for(&s.case.reports, st.ctx, s.report_context()), format!("run {}", st.manifest.run)),
        (None, Some(r)) => r.progress(|p| (p.samples.clone(), context_for(&s.case.reports, p.ctx, s.report_context()), run_label(s))),
        (None, None) => (vec![], s.report_context(), String::new()),
    };
    live.run = label;
    live.reports = report_values(&reports, &samples, ctx.as_ref(), set.step);
    live
}

/// Each report's value (display unit) at the sample whose step is nearest `step`: (name, value,
/// unit); NaN where the report has no value. Reports that need no run read the context.
pub fn report_values(reports: &fluidcraft::case::ObjectList<fluidcraft::case::Report>, samples: &[fluidcraft::tunnel::Sample], ctx: Option<&fluidcraft::case::ReportContext>, step: u64) -> Vec<(String, f64, String)> {
    let nearest = samples.iter().enumerate().min_by_key(|(_, smp)| (smp.step as u64).abs_diff(step)).map(|(i, _)| i);
    let series = ctx.map(|c| fluidcraft::reports::Series::new(reports, samples, c));
    reports
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let shown = fluidcraft::case::shown_as(reports, r);
            let v = match (ctx, &series) {
                (Some(c), _) if !r.needs_run() => shown.of(r.value(&crate::report_table::EMPTY, c)),
                (Some(_), Some(series)) => nearest.map_or(f64::NAN, |k| shown.of(series.at(i)[k])),
                _ => f64::NAN,
            };
            (r.name.clone(), v, shown.unit)
        })
        .collect()
}

/// The picture of a drawing seen as `scene` says, `width` × `height` pixels, titled with the
/// scene's name and the solution's time (a steady run's iteration).
pub fn picture(name: &str, scene: &FieldScene, set: &FieldSet, d: &Drawing, width: u32, height: u32) -> Image {
    render_view(d, &scene.view, &picture_options(name, scene, set, width, height))
}

/// [`picture`] with the text, lines and colour bars `text_scale` times their usual size (1 = as
/// before; the picture then looks like a picture `text_scale` times smaller across) and, when
/// `transparent`, a background with no colour.
#[allow(clippy::too_many_arguments)]
pub fn picture_with(name: &str, scene: &FieldScene, set: &FieldSet, d: &Drawing, width: u32, height: u32, text_scale: f32, transparent: bool) -> Image {
    let mut o = picture_options(name, scene, set, width, height);
    if text_scale.is_finite() && text_scale > 0.0 {
        o.scale_factor = text_scale.clamp(0.25, 16.0);
    }
    o.transparent = transparent;
    render_view(d, &scene.view, &o)
}

/// How [`picture`] draws scene `name`.
fn picture_options(name: &str, scene: &FieldScene, set: &FieldSet, width: u32, height: u32) -> RenderOptions {
    // a scene that shows its time and step itself (the annotation "Show time and step") needs no
    // title that says so again
    let when = || if set.steady { format!("iteration {}", set.step) } else { format!("step {}, {}", set.step, time_text(set.time)) };
    let title = (!scene.shows_time_and_step()).then(|| format!("{name}: {}", when()));
    RenderOptions { width, height, axes: scene.axes, title, ..Default::default() }
}

/// What the [`picture`] of scene `name` (`width` × `height`) shows at pixel `at` (column, row from
/// the top-left corner), as JSON: the point in the case's coordinates (m), the boundary, part or
/// displayer it lies on and the value there of the field that colours it, as drawn; and in words
/// ("Pressure: −312.4 Pa at X 1.204, Y 0.000, Z 0.315 m (Hull/deck)"). The hover probe of
/// Studio's field scenes reads the same ([`fluidcraft_post::pick`]).
pub fn pick(name: &str, scene: &FieldScene, set: &FieldSet, d: &Drawing, width: u32, height: u32, at: [u32; 2]) -> Value {
    use fluidcraft_post::pick::{read, DrawingPick};
    let opts = picture_options(name, scene, set, width, height);
    let area = fluidcraft_post::scene_area(d, &opts);
    let mut j = json!({"scene": name, "step": set.step, "time_s": set.time, "pixel": at, "scene_area_px": area, "point": null});
    let cam = fluidcraft_post::view_camera(d, &scene.view, &opts);
    // through the middle of the pixel
    let Some((o, dir)) = fluidcraft_post::pixel_ray(d, &cam, &opts, [at[0] as f32 + 0.5, at[1] as f32 + 0.5]) else {
        j["note"] = json!("that pixel is not on the scene: it is on a colour bar, the title or the notes (scene_area_px is where the scene is drawn)");
        return j;
    };
    let Some(hit) = DrawingPick::new(d).hit(d, o, dir) else {
        j["note"] = json!("no surface is drawn at that pixel (lines and streamlines are not probed)");
        return j;
    };
    let r = read(d, &hit);
    j["point"] = json!(r.point);
    j["part"] = json!(probed_on(scene, &r));
    j["displayer"] = json!(r.displayer.and_then(|i| scene.displayers.get(i)).map(|x| &x.name));
    j["field"] = json!(r.field.as_ref().map(|f| &f.0));
    j["unit"] = json!(r.field.as_ref().map(|f| &f.1));
    j["value"] = if r.value.is_finite() { json!(r.value) } else { Value::Null };
    j["text"] = json!(probe_text(scene, d, &r));
    if r.field.is_some() && !r.value.is_finite() {
        j["note"] = json!("the field has no value there");
    }
    j
}

/// What a probe reading lies on: the boundary, part or derived part when the drawing names it,
/// else the displayer that drew it.
pub fn probed_on(scene: &FieldScene, r: &fluidcraft_post::pick::Reading) -> Option<String> {
    r.surface.clone().or_else(|| r.displayer.and_then(|i| scene.displayers.get(i)).map(|x| x.name.clone()))
}

/// A probe reading in words, as Studio's hover probe and `scene.pick` give it: "Pressure: −312.4
/// Pa at X 1.204, Y 0.000, Z 0.315 m (Hull/deck)".
pub fn probe_text(scene: &FieldScene, d: &Drawing, r: &fluidcraft_post::pick::Reading) -> String {
    r.text(probed_on(scene, r).as_deref(), fluidcraft_post::pick::decimals(d))
}

/// What `scene.render`'s `highlight` names cover, as Studio highlights what is selected in its
/// tree: a boundary its surfaces, a part all of its own, a region the surfaces of the parts its
/// boundaries take, a derived part itself; anything else with a `/` or a `*` is a surface as the
/// setup names it ("Hull/deck", "Hull/*", "domain/x-"). A lattice run draws each part whole
/// ([`lattice_parts_of`]): it is covered when surfaces of it are.
pub fn highlight_of(case: &Case, names: &[String]) -> Result<fluidcraft_post::highlight::Highlighted, String> {
    fn add(to: &mut Vec<String>, s: &str) {
        if !to.iter().any(|x| x == s) {
            to.push(s.to_string());
        }
    }
    let mut h = fluidcraft_post::highlight::Highlighted::default();
    for n in names {
        let boundaries: Vec<&fluidcraft_case::setup::Boundary> = case.setup.regions.iter().flat_map(|r| r.boundaries.iter()).filter(|b| b.name == *n).collect();
        if !boundaries.is_empty() {
            boundaries.iter().flat_map(|b| &b.surfaces).for_each(|s| add(&mut h.surfaces, s));
        } else if case.setup.parts.by_name(n).is_some() || case.tunnel.parts.iter().any(|p| p.name == *n) {
            add(&mut h.surfaces, &format!("{n}/*"));
        } else if case.derived_parts.by_name(n).is_some() || zone_parts(case).iter().any(|p| p.name == *n) {
            add(&mut h.derived, n);
        } else if let Some(r) = case.setup.regions.by_name(n) {
            r.boundaries.iter().flat_map(|b| &b.surfaces).filter(|s| !s.starts_with("domain/")).for_each(|s| add(&mut h.surfaces, s));
        } else if n.contains('/') || n.contains('*') {
            add(&mut h.surfaces, n);
        } else {
            return Err(format!(
                "highlight: nothing is named \"{n}\": give boundaries, parts, regions, derived parts or physics zones by name, or surfaces as the setup names them (\"Hull/deck\", \"Hull/*\", \"domain/x-\")"
            ));
        }
    }
    // a lattice run draws a part whole, by its name: it shows when surfaces of it do
    for n in lattice_parts_of(case, &h.surfaces) {
        add(&mut h.derived, &n);
    }
    Ok(h)
}

/// What a name or tree path given to Show in scene stands for.
enum Shown {
    /// Surfaces as the setup names them, patterns allowed ("Hull/*", "domain/x-").
    Surfaces(Vec<String>),
    /// A derived part or a physics zone, drawn by its name.
    Derived(String),
}

/// What `item` names, and the name of what it is: a tree path ("regions/Fluid/Hull",
/// "geometry/Hull", "geometry/parts/Wing", "derived_parts/Plane 1", "regions/Fluid/zones/Fan"),
/// else a boundary, a part, a derived part or a physics zone by name, in that order, else
/// surfaces as the setup names them.
fn shown(case: &Case, item: &str) -> Result<(Shown, String), String> {
    use fluidcraft::case::{MeshKind, PolySource};
    let s = &case.setup;
    // an imported mesh names its surfaces after the boundaries
    let imported = matches!(case.active_mesh().map(|m| &m.kind), Some(MeshKind::Polyhedral { source: PolySource::File { .. } }));
    let boundaries = |bs: &[&fluidcraft_case::setup::Boundary]| {
        let mut v: Vec<String> = bs.iter().flat_map(|b| b.surfaces.iter().cloned()).collect();
        if imported {
            v.extend(bs.iter().map(|b| b.name.clone()));
        }
        Shown::Surfaces(v)
    };
    let part = |p: &str| (Shown::Surfaces(vec![format!("{p}/*")]), p.to_string());
    let item = item.trim().trim_matches('/');
    let seg: Vec<&str> = item.splitn(3, '/').collect();
    let zone = |n: &str| zone_parts(case).iter().any(|p| p.name == n);
    match seg.as_slice() {
        ["regions", r, z] if z.strip_prefix("zones/").is_some_and(|z| s.regions.by_name(r).is_some_and(|r| r.zones.by_name(z).is_some())) => {
            let z = &z["zones/".len()..];
            return if zone(z) { Ok((Shown::Derived(z.to_string()), z.to_string())) } else { Err(format!("something else of the case is named \"{z}\" too: rename the zone")) };
        }
        ["regions", r, b] => {
            let found = s.regions.by_name(r).and_then(|r| r.boundaries.by_name(b));
            return found.map(|x| (boundaries(&[x]), b.to_string())).ok_or_else(|| format!("no boundary \"{b}\" in region \"{r}\""));
        }
        ["geometry", "parts", p] | ["geometry", p] => {
            // the wind tunnel's one part, read from its STL file, is the setup's first
            let one = || s.parts.get(0).filter(|_| seg.len() == 2 && case.tunnel.parts.is_empty() && !crate::setupedit::is_setup_case(s));
            if case.tunnel.parts.iter().any(|x| x.name == *p) {
                return Ok(part(p));
            }
            return s.parts.by_name(p).or_else(one).map(|x| part(&x.name)).ok_or_else(|| format!("no part \"{p}\""));
        }
        ["derived_parts", n] => {
            return case.derived_parts.by_name(n).map(|_| (Shown::Derived(n.to_string()), n.to_string())).ok_or_else(|| format!("no derived part \"{n}\""));
        }
        _ => {}
    }
    let named: Vec<&fluidcraft_case::setup::Boundary> = s.regions.iter().flat_map(|r| r.boundaries.iter()).filter(|b| b.name == item).collect();
    if !named.is_empty() {
        Ok((boundaries(&named), item.to_string()))
    } else if s.parts.by_name(item).is_some() || case.tunnel.parts.iter().any(|p| p.name == item) {
        Ok(part(item))
    } else if case.derived_parts.by_name(item).is_some() || zone(item) {
        Ok((Shown::Derived(item.to_string()), item.to_string()))
    } else if item.contains('/') || item.contains('*') {
        Ok((Shown::Surfaces(vec![item.to_string()]), item.to_string()))
    } else {
        Err(format!(
            "nothing is named \"{item}\": give boundaries, parts, derived parts or physics zones by name or tree path (\"regions/Fluid/Hull\", \"geometry/Hull\", \"derived_parts/Plane 1\", \"regions/Fluid/zones/Fan\"), or surfaces as the setup names them (\"Hull/deck\", \"Hull/*\", \"domain/x-\")"
        ))
    }
}

/// The surfaces a field scene's surfaces displayer names to show `items` (Show in scene), each a
/// boundary, part, derived part or physics zone by name or tree path, or surfaces as the setup
/// names them: the finite-volume mesh's surfaces ("Hull/deck", "domain/x-"; an imported mesh's by
/// the boundaries' names), a derived part or a zone by its name, and on a lattice each part as a whole, as the
/// lattice draws it ([`lattice_parts_of`]). With the names of what they are. Refused: a name nothing
/// has, and what would draw nothing (a side of the domain on a lattice, a pattern no surface of
/// the case matches).
pub fn shown_surfaces(case: &Case, items: &[String]) -> Result<(Vec<String>, Vec<String>), String> {
    use fluidcraft_case::setup::surface_matches;
    if items.is_empty() {
        return Err("name what to show: boundaries, parts, derived parts or physics zones".into());
    }
    let fv = case.solver.method.is_fv();
    // the surfaces the finite-volume mesh has, as reports on surfaces name them
    let known: Vec<String> = case.report_surfaces().into_iter().filter(|k| !k.contains('*')).collect();
    let (mut out, mut names): (Vec<String>, Vec<String>) = (vec![], vec![]);
    for item in items {
        let (what, name) = shown(case, item)?;
        let mut add = |x: &str| {
            if !out.iter().any(|o| o == x) {
                out.push(x.to_string());
            }
        };
        match what {
            Shown::Derived(n) => add(&n),
            // the lattice draws each part whole, and none of the domain's sides
            Shown::Surfaces(p) if !fv => {
                if p.is_empty() {
                    return Err(format!("\"{name}\" has no surfaces"));
                }
                if p.iter().all(|p| p.starts_with("domain/")) {
                    return Err(format!("\"{name}\" lies on the sides of the domain, which a lattice solution does not draw: it draws the part"));
                }
                let parts = lattice_parts_of(case, &p);
                if parts.is_empty() {
                    return Err(format!("\"{name}\" is no surface of a part, which is what a lattice solution draws"));
                }
                parts.iter().for_each(|n| add(n));
            }
            Shown::Surfaces(p) => {
                let mut hit = false;
                for p in &p {
                    if p.contains('*') {
                        for k in known.iter().filter(|k| surface_matches(p, k)) {
                            add(k);
                            hit = true;
                        }
                    } else {
                        add(p);
                        hit = true;
                    }
                }
                if !hit {
                    return Err(if p.is_empty() { format!("\"{name}\" has no surfaces") } else { format!("no surface of the case matches {} (\"{name}\")", p.join(", ")) });
                }
            }
        }
        if !names.contains(&name) {
            names.push(name);
        }
    }
    Ok((out, names))
}

/// A solution has surfaces, by their own names ("House/walls"). Where a displayer of `scene` names a
/// boundary or a part, as the tree does, put its surfaces ([`shown_surfaces`]); any other name stays.
pub fn name_surfaces(case: &Case, scene: &mut Scene) {
    let SceneKind::Field(f) = &mut scene.kind else { return };
    let own: Vec<String> = case.report_surfaces().into_iter().chain(derived_parts(case).into_iter().map(|p| p.name)).collect();
    for names in f.displayers.iter_mut().filter_map(Displayer::surface_names_mut) {
        let mut on: Vec<String> = vec![];
        for n in std::mem::take(names) {
            let of = if own.contains(&n) { None } else { shown_surfaces(case, std::slice::from_ref(&n)).ok() };
            for x in of.map_or_else(|| vec![n], |(surfaces, _)| surfaces) {
                if !on.contains(&x) {
                    on.push(x);
                }
            }
        }
        *names = on;
    }
}

/// The surfaces displayer Show in scene adds for `items` ([`shown_surfaces`]) to field scene
/// `scene` (None: to a new one), named after what it shows (or `name`): coloured by `color`, else
/// like the scene's first displayer, sharing its colour bar when both span the same values (its
/// range is the solution's or fixed), else by pressure, or for derived parts and physics zones
/// alone by velocity over their own range. Shapes that close a volume (a sphere, box or cylinder)
/// are see-through, so they hide nothing.
pub fn displayer_showing(
    case: &Case,
    scene: Option<&FieldScene>,
    items: &[String],
    color: Option<ColorBy>,
    name: Option<String>,
) -> Result<fluidcraft_case::scene::Displayer, String> {
    use fluidcraft_case::scene::Colormap;
    let (surfaces, names) = shown_surfaces(case, items)?;
    let all = derived_parts(case);
    let derived: Vec<&DerivedPart> = surfaces.iter().filter_map(|n| all.iter().find(|p| p.name == *n)).collect();
    let color = match (color, scene.and_then(|f| f.displayers.first())) {
        (Some(c), _) => c,
        (None, Some(first)) => {
            let mut c = first.color.clone();
            if let ColorBy::Field { scale, .. } = &mut c {
                scale.hide_bar |= first.visible && !matches!(scale.range, RangeSpec::Visible);
            }
            c
        }
        (None, None) if derived.len() == surfaces.len() => {
            ColorBy::Field { field: FieldRef::new("Velocity"), scale: ColorScaleSpec { map: Colormap::BlueRed, range: RangeSpec::Visible, ..Default::default() } }
        }
        (None, None) => ColorBy::Field { field: FieldRef::new("Pressure"), scale: ColorScaleSpec { map: Colormap::CoolWarm, ..Default::default() } },
    };
    let name = name.filter(|n| !n.trim().is_empty()).unwrap_or_else(|| match names.as_slice() {
        [one] => one.clone(),
        [a, b] => format!("{a}, {b}"),
        [a, rest @ ..] => format!("{a} and {} more", rest.len()),
        [] => "Surfaces".into(),
    });
    let closed = derived.len() == surfaces.len() && derived.iter().all(|p| p.shape.is_solid());
    let mut d = Displayer::new(name, Shape::Surfaces { names: surfaces }, color);
    if closed {
        d.opacity = 0.6;
    }
    Ok(d)
}

/// A new field scene that shows `items` (Show in scene > New scene), named after them: the
/// displayer [`displayer_showing`] makes, over the walls in grey when it shows derived parts or
/// physics zones alone.
pub fn scene_showing(case: &Case, items: &[String]) -> Result<fluidcraft::case::Scene, String> {
    let d = displayer_showing(case, None, items, None, None)?;
    let mut f = FieldScene::default();
    let all = derived_parts(case);
    if d.surface_names().iter().all(|n| all.iter().any(|p| p.name == *n)) {
        f.displayers.push(grey_part(case.fluid_inside()));
    }
    let name = case.scenes.unique_name(&d.name);
    f.add_displayer(d);
    Ok(fluidcraft::case::Scene::new(name, SceneKind::Field(f)))
}

/// A time for people: "0.25 s", "12 ms".
fn time_text(t: f64) -> String {
    if t == 0.0 || t.abs() >= 0.1 {
        format!("{t:.3} s")
    } else {
        format!("{:.2} ms", t * 1e3)
    }
}

/// What a picture shows, as JSON: its colour scales and notes.
pub fn drawing_json(d: &Drawing) -> Value {
    let one = |s: &fluidcraft_post::Scale| {
        let mut j = json!({"field": s.title, "unit": s.unit, "min": s.min, "max": s.max, "map": format!("{:?}", s.map), "levels": s.levels, "log": s.log});
        // (the numbers on the picture's own bar)
        if let Some(u) = &s.shown {
            j["bar_in"] = json!(u.unit);
        }
        j
    };
    let scales: Vec<Value> = d.scales.iter().map(one).collect();
    json!({"colour_scales": scales, "notes": d.notes})
}

/// Values of a field on derived part `part` of the case, as JSON: along a line (distance from
/// its start, position and value at each point in the flow), at a point, or on a surface (its
/// area, area-weighted mean, smallest and largest value).
pub fn probe(case: &Case, set: &FieldSet, part: &str, field: &fluidcraft_case::scene::FieldRef) -> Result<Value, String> {
    use fluidcraft_post::scene::{part_values, Built};
    let functions = functions(case);
    let ev = Evaluator::new(set, &functions);
    let defs = derived_parts(case);
    let meshes = part_meshes(case);
    let geometry = part_geometry(case);
    let def = defs.iter().find(|p| p.name == part).ok_or_else(|| {
        let names: Vec<&str> = defs.iter().map(|p| p.name.as_str()).collect();
        if names.is_empty() {
            format!("there is no derived part \"{part}\": the case has none")
        } else {
            format!("there is no derived part \"{part}\"; the derived parts are {}", names.join(", "))
        }
    })?;
    let unit = fluidcraft_post::Values::unit(&ev, &field.name);
    let head = json!({"part": part, "shape": def.shape.label(), "field": field.label(), "unit": unit, "step": set.step, "time_s": set.time});
    match &def.shape {
        PartShape::Point { at } => {
            let v = fluidcraft_post::probe::value_at(set, &ev, field, *at)?;
            let mut j = head;
            j["at"] = json!(at);
            j["value"] = if v.is_finite() { json!(v) } else { Value::Null };
            if !v.is_finite() {
                j["note"] = json!("the point lies outside the flow");
            }
            Ok(j)
        }
        PartShape::Line { from, to, points } => {
            let n = if *points == 0 { fluidcraft_post::parts::LINE_POINTS } else { (*points).max(2) } as usize;
            let rows = fluidcraft_post::probe::along_line(set, &ev, field, *from, *to, n)?;
            let len = fluidcraft_post::geom::norm(fluidcraft_post::geom::sub(*to, *from)).max(1e-300);
            let mut out = vec![];
            for (d, v) in &rows {
                if v.is_finite() {
                    let t = d / len;
                    let p: Vec<f64> = (0..3).map(|a| from[a] + t * (to[a] - from[a])).collect();
                    out.push(json!([d, p[0], p[1], p[2], v]));
                }
            }
            let vals: Vec<f64> = rows.iter().map(|r| r.1).filter(|v| v.is_finite()).collect();
            let mut j = head;
            j["columns"] = json!(["distance_m", "x", "y", "z", field.label()]);
            j["rows"] = json!(out);
            j["min"] = json!(vals.iter().cloned().reduce(f64::min));
            j["max"] = json!(vals.iter().cloned().reduce(f64::max));
            if vals.is_empty() {
                j["note"] = json!("the line lies outside the flow");
            }
            Ok(j)
        }
        _ => {
            let (built, notes) = part_values(set, &ev, &geometry, Parts { defs: &defs, meshes: &meshes }, part, field)?;
            let Built::Surface(t, _) = built else { return Err("not a surface".into()) };
            let (mut area, mut sum, mut lo, mut hi) = (0.0, 0.0, f64::INFINITY, f64::NEG_INFINITY);
            let pos = |i: u32| t.prim.positions[i as usize].map(|x| x as f64);
            for tri in t.prim.indices.as_chunks::<3>().0 {
                let vs: Vec<f64> = tri.iter().map(|i| t.values.get(*i as usize).copied().unwrap_or(f64::NAN)).collect();
                if vs.iter().any(|v| !v.is_finite()) {
                    continue;
                }
                let (a, b, c) = (pos(tri[0]), pos(tri[1]), pos(tri[2]));
                let ar = 0.5 * fluidcraft_post::geom::norm(fluidcraft_post::geom::cross(fluidcraft_post::geom::sub(b, a), fluidcraft_post::geom::sub(c, a)));
                area += ar;
                sum += ar * (vs[0] + vs[1] + vs[2]) / 3.0;
                for v in vs {
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
            }
            let mut j = head;
            j["area_m2"] = json!(area);
            j["mean"] = if area > 0.0 { json!(sum / area) } else { Value::Null };
            j["min"] = if lo <= hi { json!(lo) } else { Value::Null };
            j["max"] = if lo <= hi { json!(hi) } else { Value::Null };
            j["triangles"] = json!(t.triangles());
            if !notes.is_empty() {
                j["notes"] = json!(notes);
            }
            Ok(j)
        }
    }
}

/// The fields a run of this case will give, before it has run (name, unit, kind): what the
/// scene editor's pickers offer until there is a solution.
pub fn planned_fields(case: &Case) -> Vec<(&'static str, &'static str, FieldKind)> {
    use fluidcraft::case::SolverMethod;
    use fluidcraft_case::setup::Phases;
    let free_surface = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).any(|p| matches!(p.phases, Phases::FreeSurface { .. }));
    match case.solver.method {
        SolverMethod::FvRans { .. } if free_surface => {
            let mut v = vec![
                ("Water fraction", "", FieldKind::Scalar),
                ("Velocity", "m/s", FieldKind::Vector),
                ("Pressure", "Pa", FieldKind::Scalar),
                ("Pressure without hydrostatics", "Pa", FieldKind::Scalar),
                ("Density", "kg/m³", FieldKind::Scalar),
            ];
            // heat with a free surface: the temperature, and where the liquid evaporates or its
            // vapour condenses (the Lee model) the rate of it
            let heat = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).filter(|p| p.energy.is_some());
            if heat.clone().next().is_some() {
                v.push(("Temperature", "K", FieldKind::Scalar));
            }
            if heat.clone().any(|p| p.evaporation.is_some()) {
                v.push(("Mass transfer rate", "kg/(m³·s)", FieldKind::Scalar));
            }
            // a turbulence model (k-ω SST): its eddy viscosity (kinematic in this solver, as the
            // run names it), k and the walls' y+; a sea on overset meshes runs laminar for now,
            // with none of them
            let overset = crate::fv::overset_sea_plan(case).is_some();
            if !overset && case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).any(|p| p.free_surface() && p.turbulence != fluidcraft_case::setup::Turbulence::Laminar) {
                v.extend([("Turbulent viscosity", "m²/s", FieldKind::Scalar), ("Turbulent kinetic energy", "m²/s²", FieldKind::Scalar), ("Wall y+", "", FieldKind::Scalar)]);
            }
            // turbulence with a free surface: the model's fields, the statistics, the damping source
            // (a field the block above lists is not listed twice)
            // (an overset sea runs laminar for now: none)
            if !overset {
                for f in case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).flat_map(crate::free_surface_scale::planned_fields) {
                    if !v.iter().any(|g| g.0 == f.0) {
                        v.push(f);
                    }
                }
            }
            v
        }
        SolverMethod::FvRans { turbulence, time, .. } => {
            // the physics is what the run uses; the solver's model is the same once they are synced
            let model = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).map(|p| p.turbulence).next().unwrap_or(turbulence.turbulence());
            let mut v = vec![("Velocity", "m/s", FieldKind::Vector), ("Pressure", "Pa", FieldKind::Scalar)];
            // a run in time: the Courant number of the step in each cell
            if time == fluidcraft::case::TimeScheme::Transient {
                v.push(("Courant number", "", FieldKind::Scalar));
            }
            v.extend(turbulence_fields(model));
            // LES and DES: their own fields, and the time statistics of a transient run
            if let Some(p) = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).next() {
                v.extend(scale_resolving_fields(p));
            }
            // a non-Newtonian fluid's viscosity follows the shear rate
            let non_newtonian = case
                .setup
                .regions
                .iter()
                .filter_map(|r| case.setup.physics.by_name(&r.physics))
                .any(|p| matches!(&p.phases, Phases::Single { material } if case.setup.material(material.as_str()).is_some_and(|m| m.non_newtonian.is_some())));
            if non_newtonian {
                v.extend([("Viscosity", "Pa·s", FieldKind::Scalar), ("Shear rate", "1/s", FieldKind::Scalar)]);
            }
            // heat: the temperature, in the fluid and in the solids that conduct it
            if case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).any(|p| p.energy.is_some()) {
                v.push(("Temperature", "K", FieldKind::Scalar));
            }
            // a fluid that melts and solidifies (with heat): its liquid and solid fractions
            let phase_change = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).any(|p| {
                p.energy.is_some() && matches!(&p.phases, Phases::Single { material } if case.setup.material(material.as_str()).is_some_and(|m| m.phase_change.is_some()))
            });
            if phase_change {
                v.extend([("Liquid fraction", "", FieldKind::Scalar), ("Solid fraction", "", FieldKind::Scalar)]);
            }
            // ventilation and comfort results
            if let Some(p) = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).next() {
                v.extend(crate::ventilation::planned_fields(p));
            }
            // broadband noise sources: the acoustic power of the turbulence and of the walls
            if let Some(p) = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).next() {
                v.extend(crate::broadband::planned_fields(p));
            }
            // the solar load: what the walls absorb, and where the direct sun reaches
            if let Some(p) = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).next() {
                v.extend(crate::solar::planned_fields(p));
            }
            // mixing planes: the band of each cell along them
            if case.setup.regions.iter().any(|r| !fluidcraft_case::mixing::mixing_planes(r).is_empty()) {
                v.push(("Mixing plane band", "", FieldKind::Scalar));
            }
            // the mixture model: the dispersed phase's fraction and slip, the mixture's density
            if case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).any(|p| p.mixture.is_some()) {
                v.extend([
                    ("Dispersed volume fraction", "", FieldKind::Scalar),
                    ("Slip velocity", "m/s", FieldKind::Vector),
                    ("Dispersed phase velocity", "m/s", FieldKind::Vector),
                    ("Mixture density", "kg/m³", FieldKind::Scalar),
                    ("Mixture viscosity", "Pa·s", FieldKind::Scalar),
                ]);
            }
            // the liquid film on the walls (in the cells next to them): its thickness, velocity,
            // mass, the droplets' deposition and, with heat, its temperature
            let film = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).find(|p| p.film.as_ref().is_some_and(|f| !f.walls.is_empty()));
            if let Some(p) = film {
                v.extend([
                    ("Film thickness", "m", FieldKind::Scalar),
                    ("Film velocity", "m/s", FieldKind::Vector),
                    ("Film mass per area", "kg/m²", FieldKind::Scalar),
                    ("Film deposition rate", "kg/(m²·s)", FieldKind::Scalar),
                ]);
                if p.energy.is_some() {
                    v.push(("Film temperature", "K", FieldKind::Scalar));
                }
            }
            v
        }
        SolverMethod::FvDensity { .. } => {
            let mut v = vec![
                ("Velocity", "m/s", FieldKind::Vector),
                ("Pressure", "Pa", FieldKind::Scalar),
                ("Absolute pressure", "Pa", FieldKind::Scalar),
                ("Density", "kg/m³", FieldKind::Scalar),
                ("Temperature", "K", FieldKind::Scalar),
                ("Mach number", "", FieldKind::Scalar),
                ("Total temperature", "K", FieldKind::Scalar),
                ("Total pressure", "Pa", FieldKind::Scalar),
                ("Schlieren", "kg/m⁴", FieldKind::Scalar),
            ];
            // laminar flow holds the gas at the walls: friction and heat flux there
            let laminar = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).any(|p| p.turbulence == fluidcraft_case::setup::Turbulence::Laminar);
            if laminar {
                v.extend([
                    ("Wall shear stress", "Pa", FieldKind::Vector),
                    ("Wall heat flux", "W/m²", FieldKind::Scalar),
                    ("Wall temperature", "K", FieldKind::Scalar),
                ]);
            }
            v
        }
        _ => vec![("Velocity", "m/s", FieldKind::Vector), ("Pressure", "Pa", FieldKind::Scalar)],
    }
}

/// The six Reynolds stress fields of the Reynolds stress models, as the finite-volume solver
/// names them (`fluidcraft_fv::turbulence::stress::STRESS_NAMES`).
const REYNOLDS_STRESSES: [&str; 6] = ["Reynolds stress xx", "Reynolds stress yy", "Reynolds stress zz", "Reynolds stress xy", "Reynolds stress xz", "Reynolds stress yz"];

/// The cell fields a finite-volume run with this turbulence model writes besides velocity and
/// pressure, named as the solver names them.
fn turbulence_fields(model: fluidcraft_case::setup::Turbulence) -> Vec<(&'static str, &'static str, FieldKind)> {
    use fluidcraft_case::setup::Turbulence as T;
    let k = ("Turbulent kinetic energy", "m²/s²", FieldKind::Scalar);
    let omega = ("Specific dissipation rate", "1/s", FieldKind::Scalar);
    let epsilon = ("Turbulent dissipation rate", "m²/s³", FieldKind::Scalar);
    let wall = [("Wall distance", "m", FieldKind::Scalar), ("Wall y+", "", FieldKind::Scalar), ("Wall shear stress", "Pa", FieldKind::Vector)];
    let mut v = match model {
        T::Laminar => return wall.to_vec(),
        // their model's own fields come from [`scale_resolving_fields`]
        T::Les | T::Des => vec![],
        T::Inviscid => return vec![],
        T::KOmegaSst | T::KOmega => vec![k, omega, epsilon],
        T::KOmegaSstGamma => vec![k, omega, epsilon, ("Intermittency", "", FieldKind::Scalar)],
        T::KOmegaSstGammaReTheta => vec![
            k,
            omega,
            epsilon,
            ("Intermittency", "", FieldKind::Scalar),
            ("Transition onset Reynolds number", "", FieldKind::Scalar),
            ("Effective intermittency", "", FieldKind::Scalar),
        ],
        T::RealizableKEpsilon => vec![k, epsilon],
        T::StandardKEpsilon | T::RngKEpsilon => vec![k, epsilon],
        T::EllipticBlendingKEpsilon => vec![
            k,
            epsilon,
            ("Reduced wall-normal stress", "", FieldKind::Scalar),
            ("Elliptic blending factor", "", FieldKind::Scalar),
        ],
        // SST's fields; the SAS source comes from [`scale_resolving_fields`]
        T::KOmegaSstSas => vec![k, omega, epsilon],
        T::SpalartAllmaras => vec![("Modified turbulent viscosity", "m²/s", FieldKind::Scalar)],
        // the Reynolds stress models: k and ω, and the six stresses ⟨u_i' u_j'⟩
        T::KOmegaEarsm | T::SsgLrrRsm => {
            let mut v = vec![k, omega, epsilon];
            v.extend(REYNOLDS_STRESSES.map(|n| (n, "m²/s²", FieldKind::Scalar)));
            if model == T::KOmegaEarsm {
                v.push(("EARSM coefficient C_mu", "", FieldKind::Scalar));
            }
            v
        }
    };
    v.extend([("Turbulent viscosity", "Pa·s", FieldKind::Scalar), ("Turbulent viscosity ratio", "", FieldKind::Scalar)]);
    v.extend(wall);
    v
}

/// The fields of an LES or DES besides the eddy viscosity (the DES's RANS model's, its shielding
/// and LES region, the subgrid filter width), and the time statistics of a transient run that
/// gathers them, named as the finite-volume solver names them.
fn scale_resolving_fields(p: &fluidcraft_case::setup::Continuum) -> Vec<(&'static str, &'static str, FieldKind)> {
    use fluidcraft_case::scale_resolving::{DesBase, DesVariant, SubgridModel};
    use fluidcraft_case::setup::{Time, Turbulence as T};
    let sr = p.scale_resolving.clone().unwrap_or_default();
    let s = FieldKind::Scalar;
    let mut v = match p.turbulence {
        T::Les => {
            let mut v = vec![("Subgrid filter width", "m", s)];
            if sr.subgrid == SubgridModel::DynamicSmagorinsky {
                v.push(("Dynamic Smagorinsky coefficient", "", s));
            }
            v
        }
        T::Des => {
            let mut v = match sr.des_base {
                DesBase::KOmegaSst => vec![
                    ("Turbulent kinetic energy", "m²/s²", s),
                    ("Specific dissipation rate", "1/s", s),
                    ("Turbulent dissipation rate", "m²/s³", s),
                ],
                DesBase::SpalartAllmaras => vec![("Modified turbulent viscosity", "m²/s", s)],
            };
            if sr.des != DesVariant::Des {
                v.push(("DES shielding function", "", s));
            }
            v.extend([("DES LES region", "", s), ("Hybrid convection blending", "", s)]);
            v
        }
        T::KOmegaSstSas => vec![("SAS source", "1/s²", s), ("von Kármán length scale", "m", s)],
        _ => vec![],
    };
    if p.time == Time::Transient && sr.statistics_on(p.turbulence.is_scale_resolving()) {
        v.extend([
            ("Mean velocity", "m/s", FieldKind::Vector),
            ("Mean pressure", "Pa", s),
            ("Velocity RMS", "m/s", FieldKind::Vector),
            ("Reynolds shear stresses (u'v', u'w', v'w')", "m²/s²", FieldKind::Vector),
            ("Resolved turbulent kinetic energy", "m²/s²", s),
            ("Pressure RMS", "Pa", s),
        ]);
    }
    v
}

/// The fields an Eulerian multiphase run will give (none without the model): the volume
/// fraction and velocity of each phase by its name, the slip, the interphase drag force and the
/// mixture's density, and the bubble-induced viscosity when it is on.
fn eulerian_fields(case: &Case) -> Vec<(String, &'static str, FieldKind)> {
    use fluidcraft::case::SolverMethod;
    use fluidcraft_case::setup::Phases;
    let mut v = vec![];
    if !matches!(case.solver.method, SolverMethod::FvRans { .. }) {
        return v;
    }
    let Some(p) = case.setup.regions.iter().filter_map(|r| case.setup.physics.by_name(&r.physics)).find(|p| p.eulerian.is_some()) else { return v };
    let (Some(e), Phases::Single { material }) = (&p.eulerian, &p.phases) else { return v };
    for name in e.phases.iter().map(|d| d.name.as_str()).chain([material.as_str()]) {
        v.push((format!("Volume fraction of {name}"), "", FieldKind::Scalar));
        v.push((format!("Velocity of {name}"), "m/s", FieldKind::Vector));
    }
    for (n, u, k) in [("Slip velocity", "m/s", FieldKind::Vector), ("Interphase drag force", "N/m³", FieldKind::Vector), ("Mixture density", "kg/m³", FieldKind::Scalar)] {
        v.push((n.to_string(), u, k));
    }
    if e.bubble_induced_turbulence.value != fluidcraft_case::eulerian::BubbleInducedTurbulence::None && p.turbulence != fluidcraft_case::setup::Turbulence::Laminar {
        v.push(("Bubble-induced viscosity".to_string(), "m²/s", FieldKind::Scalar));
    }
    v
}

/// Every field a scene can use: the solution's (with derived fields and field functions), or
/// before a run the ones it will give.
pub fn catalog(case: &Case, set: Option<&FieldSet>) -> Vec<fluidcraft_post::FieldInfo> {
    let functions = functions(case);
    let mut v = match set {
        Some(set) => Evaluator::new(set, &functions).catalog(),
        None => {
            // the Eulerian model's fields are named by its phases
            let eulerian = eulerian_fields(case);
            let mut planned: Vec<(&str, &str, FieldKind)> = planned_fields(case);
            planned.extend(eulerian.iter().map(|(n, u, k)| (n.as_str(), *u, *k)));
            // the case's scalars and gases, and the cavitation fields (named by the case, not by the solver)
            let extra = crate::planned_extra::extra_fields(case);
            planned.extend(extra.iter().map(|(n, u, k)| (n.as_str(), u.as_str(), *k)));
            fluidcraft_post::derived::planned_catalog(&planned, &functions)
        }
    };
    // what particle tracks can be coloured by, when the case has particles
    if crate::particles::region_model(&case.setup).is_some() || set.is_some_and(|s| s.particles.is_some()) {
        let what = [
            "the particle's speed",
            "the particle's diameter",
            "the time since the particle was released",
            "the droplet's temperature (evaporating sprays)",
            "the droplet's Weber number, gas density × slip speed² × diameter / surface tension (sprays)",
        ];
        for ((name, unit), what) in fluidcraft_case::particles::TRACK_QUANTITIES.iter().zip(what) {
            v.push(fluidcraft_post::FieldInfo {
                name: name.to_string(),
                unit: unit.to_string(),
                kind: fluidcraft_post::FieldKind::Scalar,
                origin: fluidcraft_post::Origin::Derived,
                description: format!("{what}: for particle tracks only"),
                error: None,
            });
        }
    }
    v
}

/// The boundary names a surfaces displayer can show: every patch of the polyhedral zones and
/// the parts drawn on lattice zones.
pub fn surface_names(set: &FieldSet, geometry: &[Geometry]) -> Vec<String> {
    boundary_names(set, geometry)
}

/// The boundary names (patches of polyhedral zones, parts on lattice zones), without derived parts.
pub fn boundary_names(set: &FieldSet, geometry: &[Geometry]) -> Vec<String> {
    let mut v: Vec<String> = vec![];
    for z in &set.zones {
        match &z.mesh {
            fluidcraft_post::ZoneMesh::Poly(m) => v.extend(m.patches().iter().map(|p| p.name.clone())),
            fluidcraft_post::ZoneMesh::Lattice { .. } => v.extend(geometry.iter().map(|g| g.name.clone())),
        }
    }
    let mut seen = std::collections::HashSet::new();
    v.retain(|n| seen.insert(n.clone()));
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::case::{Edit, RansModel, SolverMethod, TimeScheme};

    fn names(case: &Case) -> Vec<&'static str> {
        planned_fields(case).into_iter().map(|(n, _, _)| n).collect()
    }

    #[test]
    fn a_run_opens_on_the_plane_that_goes_through_the_part() {
        use fluidcraft_case::setup::Domain;
        let mut case = Case::default();
        let size = Some([4.2, 1.7, 1.4]);
        let name = |c: &Case, size| live_scene(c, size).unwrap().name.clone();
        assert_eq!(name(&case, size), "Velocity, Z section");
        // on the road only the plane from the side does
        case.setup.regions.0[0].domain = Domain::automatic_on_ground();
        assert_eq!(name(&case, size), "Velocity, Y section");
        assert_eq!(name(&case, None), "Velocity, Z section");
        // a tower as high as the free air above it reaches the middle of the height
        case.setup.regions.0[0].domain = Domain::part_lengths([2.0, 6.0, 2.0, 2.0, 0.0, 1.0]);
        assert_eq!(name(&case, Some([1.0, 1.0, 9.0])), "Velocity, Z section");
        // by a wall and on the ground neither does, and without the one from the side there is the other
        case.setup.regions.0[0].domain = Domain::part_lengths([2.0, 6.0, 0.0, 2.0, 0.0, 2.0]);
        assert_eq!(name(&case, size), "Velocity, Z section");
        case.setup.regions.0[0].domain = Domain::automatic_on_ground();
        case.scenes.0.retain(|s| s.kind != SceneKind::VelocityVertical);
        assert_eq!(name(&case, size), "Velocity, Z section");
        case.scenes.0.clear();
        assert!(live_scene(&case, size).is_none());
        // inside a pipe it is the plane its bend lies in, and a straight one is seen from above
        let mut pipe = Case::default();
        pipe.setup.regions.0[0].domain = Domain::inside();
        assert_eq!(name(&pipe, Some([0.13, 0.06, 0.13])), "Velocity, Y section");
        assert_eq!(name(&pipe, Some([0.13, 0.13, 0.06])), "Velocity, Z section");
        assert_eq!(name(&pipe, Some([1.0, 0.06, 0.06])), "Velocity, Z section");
        assert_eq!(name(&pipe, None), "Velocity, Z section");
    }

    /// A quick scene goes through the middle of the domain, and through the part where that is over its roof.
    #[test]
    fn a_quick_scene_cuts_through_the_part() {
        use fluidcraft_case::field::CellType;
        use fluidcraft_post::{Zone, ZoneMesh};
        let mesh = ZoneMesh::Lattice { dims: [9, 5, 4], origin: [-3.5, -2.0, 0.5], spacing: 1.0 };
        let air = Zone { name: "Air".into(), mesh, transform: Transform::default(), mask: Arc::new(vec![CellType::Active; 180]), fields: vec![] };
        let set = FieldSet { zones: vec![air], ..Default::default() };
        let (lo, hi) = set.bounds().unwrap();
        let middle: [f64; 3] = std::array::from_fn(|a| 0.5 * (lo[a] + hi[a]));
        let cut = |kind: SceneKind, parts| {
            let f = velocity_plane(&kind, &set, false, parts).unwrap();
            f.displayers.iter().find_map(|d| if let Shape::Section { origin, normal } = d.shape { Some((origin, normal)) } else { None }).unwrap()
        };
        assert_eq!(cut(SceneKind::VelocityHorizontal, None), (middle, [0.0, 0.0, 1.0]));
        // a car on its road, and beside the middle of it
        let car = |y: f64| Some(([-1.0, y - 0.8, 0.0], [2.0, y + 0.8, 1.4]));
        assert_eq!(cut(SceneKind::VelocityHorizontal, car(0.0)), ([middle[0], middle[1], 0.7], [0.0, 0.0, 1.0]));
        assert_eq!(cut(SceneKind::VelocityVertical, car(0.0)).0[1], middle[1]);
        assert_eq!(cut(SceneKind::VelocityVertical, car(1.5)).0[1], 1.5);
    }

    #[test]
    fn a_run_opens_on_the_first_picture_of_the_cases_own() {
        use fluidcraft_case::scene::{ColorBy, Displayer, Shape};
        let part = |visible| {
            let d = Displayer::new("Part", Shape::Surfaces { names: vec![] }, ColorBy::Solid { rgb: [0.75; 3] });
            FieldScene::with(Displayer { visible, ..d })
        };
        let mut case = Case::default();
        let mut opens_with = |name: &str, f: FieldScene| {
            case.scenes.0.push(Scene::new(name, SceneKind::Field(f)));
            live_scene(&case, None).unwrap().name.clone()
        };
        // a scene that draws nothing yet does not count
        assert_eq!(opens_with("Empty", FieldScene::default()), "Velocity, Z section");
        assert_eq!(opens_with("Hidden", part(false)), "Velocity, Z section");
        assert_eq!(opens_with("Streamlines", part(true)), "Streamlines");
        assert_eq!(opens_with("Vortices", part(true)), "Streamlines");
    }

    #[test]
    fn scenes_can_pick_the_turbulence_fields_before_a_finite_volume_run() {
        let mut case = Case::default();
        assert_eq!(names(&case), ["Velocity", "Pressure"]);
        case.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst } }).unwrap();
        let v = names(&case);
        for f in ["Velocity", "Pressure", "Turbulent kinetic energy", "Specific dissipation rate", "Turbulent viscosity ratio", "Wall y+"] {
            assert!(v.contains(&f), "{f} missing from {v:?}");
        }
        case.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::Laminar } }).unwrap();
        assert!(!names(&case).contains(&"Turbulent viscosity"));
        // with heat (and the solids that conduct it) the temperature too
        assert!(!names(&case).contains(&"Temperature"));
        case.setup.physics.0[0].energy = Some(fluidcraft_case::setup::Energy::at(293.15));
        assert!(names(&case).contains(&"Temperature"));
        // a mixing plane: its bands, in the cells along it
        assert!(!names(&case).contains(&"Mixing plane band"));
        let mut i = fluidcraft_case::periodic::MeshInterface::new("Stage", &["Rotor/outlet"], &["Stator/inlet"]);
        i.kind = fluidcraft_case::mixing::InterfaceKind::MixingPlane(Default::default());
        case.setup.regions.0[0].interfaces.add(i);
        assert!(names(&case).contains(&"Mixing plane band"));
    }

    #[test]
    fn scenes_can_pick_the_turbulence_fields_of_a_free_surface_run_before_it_runs() {
        use fluidcraft_case::setup::{Phases, Turbulence};
        let mut case = Case::default();
        case.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::KOmegaSst } }).unwrap();
        let p = &mut case.setup.physics.0[0];
        p.phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        p.turbulence = Turbulence::KOmegaSst;
        let v = names(&case);
        for f in ["Water fraction", "Turbulent viscosity", "Turbulent kinetic energy", "Wall y+"] {
            assert!(v.contains(&f), "{f} missing from {v:?}");
        }
        // laminar flow has none of them
        case.setup.physics.0[0].turbulence = Turbulence::Laminar;
        let v = names(&case);
        assert!(v.contains(&"Water fraction") && !v.contains(&"Turbulent viscosity") && !v.contains(&"Turbulent kinetic energy") && !v.contains(&"Wall y+"), "{v:?}");
    }

    #[test]
    fn an_overset_sea_offers_no_turbulence_fields_as_it_runs_laminar() {
        use fluidcraft_case::setup::{BodyMeshMotion, MeshLevel, Phases, SeaMesh, Turbulence};
        let mut case = Case::default();
        case.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::KOmegaSst } }).unwrap();
        let p = &mut case.setup.physics.0[0];
        p.phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        p.turbulence = Turbulence::KOmegaSst;
        let mut sea = SeaMesh::new(8.0, 3.0, false, MeshLevel::default());
        sea.body_mesh_motion.value = BodyMeshMotion::Overset;
        case.setup.regions.0[0].sea_mesh = Some(sea);
        let v = names(&case);
        assert!(v.contains(&"Water fraction") && !v.contains(&"Turbulent viscosity") && !v.contains(&"Turbulent kinetic energy") && !v.contains(&"Wall y+"), "{v:?}");
        // the same sea moved as a whole domain runs the model
        case.setup.regions.0[0].sea_mesh.as_mut().unwrap().body_mesh_motion.value = BodyMeshMotion::WholeDomain;
        let v = names(&case);
        assert!(v.contains(&"Turbulent viscosity") && v.contains(&"Wall y+"), "{v:?}");
    }

    #[test]
    fn scenes_can_pick_the_fields_of_each_eulerian_phase_before_a_run() {
        use fluidcraft_case::setup::{Phases, Turbulence};
        let mut case = Case::default();
        case.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::KOmegaSst } }).unwrap();
        let p = &mut case.setup.physics.0[0];
        p.phases = Phases::Single { material: "Water".into() };
        p.eulerian = Some(fluidcraft_case::eulerian::Eulerian::air_bubbles());
        p.eulerian.as_mut().unwrap().bubble_induced_turbulence.value = fluidcraft_case::eulerian::BubbleInducedTurbulence::sato();
        p.turbulence = Turbulence::KOmegaSst;
        let v: Vec<String> = catalog(&case, None).into_iter().map(|f| f.name).collect();
        for f in ["Volume fraction of Air", "Volume fraction of Water", "Velocity of Air", "Velocity of Water", "Slip velocity", "Interphase drag force", "Mixture density", "Bubble-induced viscosity"] {
            assert!(v.iter().any(|n| n == f), "{f} missing from {v:?}");
        }
        // without the model, none of them
        case.setup.physics.0[0].eulerian = None;
        let v: Vec<String> = catalog(&case, None).into_iter().map(|f| f.name).collect();
        assert!(!v.iter().any(|n| n.starts_with("Volume fraction of") || n == "Interphase drag force"), "{v:?}");
    }

    #[test]
    fn scenes_can_pick_the_les_and_des_fields_and_statistics_before_a_run() {
        use fluidcraft_case::setup::{DesBase, ScaleResolving, Time, Turbulence};
        let mut case = Case::default();
        case.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::KOmegaSst } }).unwrap();
        let p = &mut case.setup.physics.0[0];
        (p.turbulence, p.time) = (Turbulence::Les, Time::Transient);
        let v = names(&case);
        for f in ["Turbulent viscosity", "Subgrid filter width", "Courant number", "Mean velocity", "Velocity RMS", "Resolved turbulent kinetic energy", "Wall y+"] {
            assert!(v.contains(&f), "{f} missing from {v:?}");
        }
        let p = &mut case.setup.physics.0[0];
        p.turbulence = Turbulence::Des;
        p.scale_resolving = Some(ScaleResolving { des_base: DesBase::SpalartAllmaras, ..ScaleResolving::default() });
        let v = names(&case);
        for f in ["Modified turbulent viscosity", "DES shielding function", "DES LES region", "Mean pressure"] {
            assert!(v.contains(&f), "{f} missing from {v:?}");
        }
        assert!(!v.contains(&"Turbulent kinetic energy") && !v.contains(&"Subgrid filter width"), "{v:?}");
        // SST-SAS: SST's fields, its source and length scale, and the statistics
        case.setup.physics.0[0].turbulence = Turbulence::KOmegaSstSas;
        let v = names(&case);
        for f in ["Turbulent kinetic energy", "Specific dissipation rate", "SAS source", "von Kármán length scale", "Courant number", "Mean velocity", "Wall y+"] {
            assert!(v.contains(&f), "{f} missing from {v:?}");
        }
        // the k-ε models: k and ε
        let p = &mut case.setup.physics.0[0];
        (p.turbulence, p.time) = (Turbulence::RngKEpsilon, Time::Steady);
        let v = names(&case);
        assert!(v.contains(&"Turbulent dissipation rate") && !v.contains(&"Specific dissipation rate") && !v.contains(&"SAS source"), "{v:?}");
    }

    #[test]
    fn the_courant_number_is_a_planned_field_of_runs_in_time_only() {
        let mut case = Case::default();
        case.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::KOmegaSst } }).unwrap();
        assert!(names(&case).contains(&"Courant number"), "{:?}", names(&case));
        case.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst } }).unwrap();
        assert!(!names(&case).contains(&"Courant number"), "{:?}", names(&case));
    }
}
