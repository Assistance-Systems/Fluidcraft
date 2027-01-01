// SPDX-License-Identifier: AGPL-3.0-or-later
//! What was changed between two runs of a case, in the words a person would use: "Speed 20 →
//! 25 m/s", "Fidelity Draft → Standard", "Part bracket.stl → bracket_b.stl".
//!
//! One change makes many settings differ: a new speed is also the inlet's and the start of the
//! flow, a fidelity the sizes of the mesh and the length of the run. So each change is given to a
//! copy of the earlier case with all that follows from it, and what still differs then is told
//! setting by setting. What does not bear on the answer (scenes, plots, the output folder) is left
//! out, and so are the automatic values, which FluidCraft worked out from the rest. Numbers are in
//! the units the person prefers. [`crate::recovery::diff`] is the whole list, as the case file has it.

use crate::commands::{stl_part, stl_part_name_of};
use crate::labels::{field_words, num, upper_first, words_by_type};
use crate::recovery::case_value;
use crate::setupedit::rename_in_case;
use crate::site::bearing;
use crate::surface_reports::{field_unit, worked_out_with};
use fluidcraft::case::{Case, MeshKind, PolySource, RansModel, SolverMethod, TimeScheme};
use fluidcraft::parts::{LengthUnit, Part, PartSource};
use fluidcraft::preflight::{mesh_level, size_for, Level};
use fluidcraft_case::scene::DerivedPart;
use fluidcraft_case::setup::{Phases, SetupKind};
pub(crate) use fluidcraft_case::units::shown;
use fluidcraft_case::units::Dim;
use fluidcraft_case::ObjectList;
use serde::Serialize;
use serde_json::Value;
use std::collections::HashSet;
use std::path::Path;

/// What [`Changed::what`] calls a change of the fidelity.
pub const FIDELITY: &str = "Fidelity";

/// What a change bears on.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Bears {
    /// What is solved: the part, the flow, the models.
    #[default]
    Solved,
    /// How fine the cells are, everywhere at once: the same flow on another grid of the family.
    Cells,
    /// How it is solved: the solver's numerics. And how a report is worked out.
    Numerics,
    /// When the run stops.
    Length,
}

/// One thing that was changed. (As JSON its [`Changed::text`].)
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Changed {
    /// "Speed", "Turbulence intensity of boundary \"Inlet\"", "Solid \"Chip\" added".
    pub what: String,
    /// What it was, and what it became; neither when `what` says it all.
    pub from: Option<String>,
    pub to: Option<String>,
    pub bears: Bears,
}

impl Serialize for Changed {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&self.text())
    }
}

impl Changed {
    pub(crate) fn new(what: impl Into<String>, from: impl Into<String>, to: impl Into<String>) -> Changed {
        Changed { what: what.into(), from: Some(from.into()), to: Some(to.into()), bears: Bears::Solved }
    }

    pub(crate) fn said(what: impl Into<String>) -> Changed {
        Changed { what: what.into(), from: None, to: None, bears: Bears::Solved }
    }

    /// It is how the run goes, not what it solves: a solution from before the change still fits the
    /// case.
    pub fn how(&self) -> bool {
        matches!(self.bears, Bears::Numerics | Bears::Length)
    }

    /// "Speed 20 → 25 m/s", "Solid \"Chip\" added".
    pub fn text(&self) -> String {
        match (&self.from, &self.to) {
            (Some(a), Some(b)) => format!("{} {a} → {b}", self.what),
            _ => self.what.clone(),
        }
    }
}

/// The changes in a line: "Speed 20 → 25 m/s; Fidelity Draft → Standard", with at most `most` of
/// them written out ("… and 2 more"). Empty when nothing was changed.
pub fn line(changes: &[Changed], most: usize) -> String {
    let shown: Vec<String> = changes.iter().take(most).map(Changed::text).collect();
    match changes.len().saturating_sub(most) {
        0 => shown.join("; "),
        more => format!("{} and {more} more", shown.join("; ")),
    }
}

/// Whether two runs had parts of the same shape, as far as is known: a file can hold another part
/// than before under the same name, and the same one under another.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Shape {
    #[default]
    Unknown,
    Same,
    Another,
}

/// What was changed from the case of one run, `before`, to that of a later one, `after`. Of the reports only the
/// definitions of `reports`, whose values are compared, are looked at, with all that those are worked out with: a point
/// that a probe reads at, the formula of a field, the report that a mean is taken of.
pub fn between(before: &Case, after: &Case, shape: Shape, reports: &[&str]) -> Vec<Changed> {
    let mut t = Telling { a: before.clone(), b: after.clone(), out: vec![], new_part: false, new_length: false };
    t.a.sync_setup();
    t.b.sync_setup();
    t.names();
    t.mesh_files();
    let shape = t.wind(shape);
    t.angle();
    t.part(shape);
    t.parameters();
    t.speed();
    t.fluid();
    t.solver();
    t.fidelity();
    t.rest(reports);
    t.out
}

struct Telling {
    /// The earlier case, with the changes told so far made to it.
    a: Case,
    b: Case,
    out: Vec<Changed>,
    /// The parts changed: the surfaces the boundaries list follow them.
    new_part: bool,
    /// The run's length follows from what was told (the fidelity, another kind of run).
    new_length: bool,
}

impl Telling {
    fn tell(&mut self, what: impl Into<String>, from: impl Into<String>, to: impl Into<String>) {
        self.out.push(Changed::new(what, from, to));
    }

    /// What was only renamed gets the name it has now, with all that refers to it. It is the object it was: there is
    /// nothing to tell, and a run from before is still one of this case. Two are left as they are. The values of a run are
    /// kept by the names of its reports, and a mesh that is read from a file knows its surfaces by theirs.
    fn names(&mut self) {
        use fluidcraft::case::Kind;
        use SetupKind::*;
        let read = |c: &Case| matches!(c.active_mesh().map(|m| &m.kind), Some(MeshKind::Polyhedral { source: PolySource::File { .. }, .. }));
        let surfaces_have_names = read(&self.a) || read(&self.b);
        if !surfaces_have_names {
            self.names_of_parts();
        }
        for kind in [Material, Physics, Body, Panels, Frame, Solid, Fsi, Injector] {
            self.names_in_setup(kind, None);
        }
        if !surfaces_have_names {
            self.names_in_setup(Region, None);
            for region in self.b.setup.regions.iter().map(|r| r.name.clone()).collect::<Vec<_>>() {
                for kind in [Boundary, Zone, Periodic, Interface] {
                    self.names_in_setup(kind, Some(&region));
                }
            }
        }
        for kind in [Kind::Parameter, Kind::Table, Kind::FieldFunction, Kind::DerivedPart, Kind::Mesh, Kind::Stop] {
            let list = |c: &Case| match kind {
                Kind::Parameter => as_data(&c.parameters),
                Kind::Table => as_data(&c.tables),
                Kind::FieldFunction => as_data(&c.field_functions),
                Kind::DerivedPart => as_data(&c.derived_parts),
                Kind::Mesh => as_data(&c.meshes),
                _ => as_data(&c.stopping),
            };
            let a = list(&self.a);
            for (old, new) in renamed(&a, &list(&self.b), true) {
                // (a rename keeps the order of the list)
                if let Some(i) = a.iter().position(|v| v["name"] == old.as_str()) {
                    let _ = self.a.rename(kind, i, &new);
                }
            }
        }
    }

    /// [`Telling::names`] of the parts: one is known by its file, or by what it is made as.
    fn names_of_parts(&mut self) {
        let (a, mut b) = (parts_beside(&self.a, &self.b), parts_beside(&self.b, &self.a));
        let gone: Vec<&Part> = a.iter().filter(|p| !b.iter().any(|q| q.name == p.name)).collect();
        b.retain(|q| !a.iter().any(|p| p.name == q.name));
        for p in gone {
            if let Some(i) = b.iter().position(|q| q.source == p.source) {
                let _ = rename_in_case(&mut self.a, SetupKind::Part, &p.name, None, &b.remove(i).name);
            }
        }
        // the one file of a case, and the parts of a setup that is not the wind tunnel's
        self.names_in_setup(SetupKind::Part, None);
    }

    fn names_in_setup(&mut self, kind: SetupKind, region: Option<&str>) {
        let names = |c: &mut Case| crate::setupedit::names(&mut c.setup, kind, region);
        if names(&mut self.a) == names(&mut self.b) {
            return;
        }
        // (what a part that was made here is made as, the setup does not hold)
        let known = |v: &Value| kind != SetupKind::Part || v["file"].as_str().is_some_and(|f| !f.is_empty());
        let values = |c: &mut Case| crate::setupedit::values(&mut c.setup, kind, region).map(|l| l.into_iter().filter(known).collect::<Vec<_>>());
        let (Ok(a), Ok(b)) = (values(&mut self.a), values(&mut self.b)) else { return };
        // (another fluid is told by its name, and a part by its file)
        let alone = !matches!(kind, SetupKind::Material | SetupKind::Part);
        for (old, new) in renamed(&a, &b, alone) {
            let _ = rename_in_case(&mut self.a, kind, &old, region, &new);
        }
    }

    /// A mesh file FluidCraft made goes along when the case gets a file of its own: the same mesh.
    fn mesh_files(&mut self) {
        for m in &mut self.a.meshes.0 {
            let now = self.b.meshes.by_name(&m.name).map(|m| &m.kind);
            if let (Some(MeshKind::Polyhedral { source: PolySource::File { path: now, .. } }), MeshKind::Polyhedral { source: PolySource::File { path, .. } }) = (now, &mut m.kind)
            {
                if crate::mesh::ownfiles::same(path, now) {
                    path.clone_from(now);
                }
            }
        }
    }

    /// Where the wind comes from, and with it how everything on the site stands and the room round a
    /// building. A part that stands otherwise has another shape in the case: nothing to tell then.
    fn wind(&mut self, shape: Shape) -> Shape {
        let (Some(from), Some(to)) = (self.a.wind_from(), self.b.wind_from()) else { return shape };
        if from == to {
            return shape;
        }
        self.tell("Wind from", bearing(from), bearing(to));
        self.a.stand_as_in(&self.b);
        if let (Some(r), Some(now)) = (self.a.setup.regions.0.first_mut(), self.b.setup.regions.get(0)) {
            if (r.domain.unit, r.domain.automatic) == (now.domain.unit, now.domain.automatic) {
                r.domain = now.domain.clone();
            }
        }
        match shape {
            Shape::Another => Shape::Unknown,
            shape => shape,
        }
    }

    /// The angle of attack of a wing section, and with it the directions of its drag and its lift.
    fn angle(&mut self) {
        let (Some(from), Some(to)) = (self.a.angle_of_attack(), self.b.angle_of_attack()) else { return };
        if from != to && self.a.set_angle_of_attack(to).is_ok() {
            let (from, to) = numbers(from, to, "°");
            self.tell("Angle of attack", from, to);
        }
    }

    fn part(&mut self, shape: Shape) {
        let (told, scale) = (self.out.len(), (self.a.tunnel.scale, self.b.tunnel.scale));
        match (self.a.tunnel.parts.is_empty(), self.b.tunnel.parts.is_empty()) {
            (true, true) if self.a.tunnel.stl != self.b.tunnel.stl && shape != Shape::Same => {
                let (from, to) = file_names(&self.a.tunnel.stl, &self.b.tunnel.stl);
                self.tell("Part", from, to);
            }
            (true, true) if scale.0 != scale.1 => {
                let unit = |s: f64| LengthUnit::of_metres(s).map_or_else(|| num(s), |u| u.label().to_string());
                self.tell("Unit of the part", unit(scale.0), unit(scale.1));
            }
            (true, true) => {}
            // the case's one part, kept as a part of a case made of parts: the same part
            _ if shape == Shape::Same && (self.a.tunnel.parts.is_empty() || self.b.tunnel.parts.is_empty()) => {}
            _ => self.parts(shape),
        }
        if shape == Shape::Another && self.out.len() == told {
            self.out.push(Changed::said("Part: another shape than before, in the same file"));
        }
        self.new_part = self.out.len() > told;
        (self.a.tunnel.stl, self.a.tunnel.scale) = (self.b.tunnel.stl.clone(), scale.1);
        self.a.tunnel.parts = self.b.tunnel.parts.clone();
    }

    /// The parts of a case made of parts, one by one. Where they have the shape they had, one from another file is
    /// the same part.
    fn parts(&mut self, shape: Shape) {
        let (mut a, b) = (parts_beside(&self.a, &self.b), parts_beside(&self.b, &self.a));
        for p in a.iter_mut().filter(|_| shape == Shape::Same) {
            let now = b.iter().find(|q| q.name == p.name).map(|q| &q.source);
            if let (PartSource::Discrete { file, .. }, Some(PartSource::Discrete { file: now, .. })) = (&mut p.source, now) {
                file.clone_from(now);
            }
        }
        for q in &b {
            match a.iter().find(|p| p.name == q.name) {
                Some(p) if p == q => {}
                Some(p) => self.one_part(p, q),
                None => self.out.push(Changed::said(format!("Part \"{}\" added", q.name))),
            }
        }
        for p in a.iter().filter(|p| !b.iter().any(|q| q.name == p.name)) {
            self.out.push(Changed::said(format!("Part \"{}\" removed", p.name)));
        }
    }

    fn one_part(&mut self, p: &Part, q: &Part) {
        let told = self.out.len();
        if let (PartSource::Discrete { file: x, unit: u, .. }, PartSource::Discrete { file: y, unit: v, .. }) = (&p.source, &q.source) {
            if x != y {
                let (from, to) = file_names(x, y);
                self.tell(format!("Part \"{}\"", q.name), from, to);
            }
            if u != v {
                self.tell(format!("Unit of part \"{}\"", q.name), u.label(), v.label());
            }
        }
        let was = p.variables();
        for (key, now) in q.variables() {
            let Some((_, then)) = was.iter().find(|x| x.0 == key && x.1 != now) else { continue };
            let (words, unit) = part_value(&key);
            let (from, to) = match (then.parse::<f64>(), now.parse::<f64>()) {
                (Ok(x), Ok(y)) => numbers(x, y, unit),
                _ => (then.clone(), now),
            };
            self.tell(format!("Part \"{}\" {words}", q.name), from, to);
        }
        if self.out.len() == told {
            self.out.push(Changed::said(format!("Part \"{}\" changed", q.name)));
        }
    }

    /// The parameters, and with them the numbers that follow them.
    fn parameters(&mut self) {
        let was = std::mem::replace(&mut self.a.parameters, self.b.parameters.clone());
        for q in self.b.parameters.clone().iter() {
            if let Some(p) = was.by_name(&q.name).filter(|p| p.expression != q.expression) {
                self.tell(format!("Parameter \"{}\"", q.name), &p.expression, &q.expression);
            }
        }
        self.a.apply_bindings();
    }

    fn speed(&mut self) {
        let (was, now) = (self.a.tunnel.speed, self.b.tunnel.speed);
        if was == now {
            return;
        }
        // (a flow rate that makes the speed is told itself)
        if (self.b.is_tunnel_region() || !self.b.solver.method.is_fv()) && self.b.speed_by_flow().is_none() {
            let (from, to) = numbers(was, now, "m/s");
            self.tell("Speed", from, to);
        }
        self.a.set_free_stream_speed(now);
        self.a.sync_setup();
    }

    /// Another fluid in the wind tunnel. (Other numbers of the same one are the material's.)
    fn fluid(&mut self) {
        let (Some(was), Some(now)) = (self.a.tunnel_material(), self.b.tunnel_material()) else { return };
        if was.name != now.name {
            self.tell("Fluid", was.name, &now.name);
            let physics = self.a.setup.regions.get(0).map(|r| r.physics.clone()).unwrap_or_default();
            if let Some(i) = self.a.setup.physics.find(&physics) {
                self.a.setup.physics.0[i].phases = Phases::Single { material: now.name };
            }
            self.a.setup.materials = self.b.setup.materials.clone();
        }
        (self.a.tunnel.nu, self.a.tunnel.rho) = (self.b.tunnel.nu, self.b.tunnel.rho);
        (self.a.template_inputs.nu, self.a.template_inputs.rho) = (self.b.tunnel.nu, self.b.tunnel.rho);
    }

    fn solver(&mut self) {
        let (was, now) = (self.a.solver.method.clone(), self.b.solver.method.clone());
        match (&was, &now) {
            (SolverMethod::FvRans { time: s, turbulence: j }, SolverMethod::FvRans { time: t, turbulence: k }) => {
                if s != t {
                    let words = |t: TimeScheme| if t == TimeScheme::Steady { "steady" } else { "in time" };
                    self.tell("Flow", words(*s), words(*t));
                    self.new_length = true;
                }
                if j != k {
                    let auto = if self.turbulence_is_automatic() { " (chosen by FluidCraft)" } else { "" };
                    self.tell("Turbulence model", model(*j), format!("{}{auto}", model(*k)));
                }
            }
            (SolverMethod::Lbm { collision: x, .. }, SolverMethod::Lbm { collision: y, .. }) => {
                if x != y {
                    use fluidcraft::preflight::collision_label;
                    self.tell("Accuracy model", collision_label(*x), collision_label(*y));
                }
            }
            (x, y) if x != y => {
                self.tell("Solver", x.describe(), y.describe());
                // with a mesh, a start and a run's length of its own, which can be of the same fidelity
                if let (Some(from), Some(to)) = (mesh_level(&self.a), mesh_level(&self.b)) {
                    self.level(from.label(), to);
                }
                (self.a.meshes, self.a.solver.mesh) = (self.b.meshes.clone(), self.b.solver.mesh.clone());
                (self.a.tunnel.refinement, self.a.tunnel.init) = (self.b.tunnel.refinement.clone(), self.b.tunnel.init.clone());
                self.a.stopping = self.b.stopping.clone();
                self.new_length = true;
            }
            _ => {}
        }
        self.a.solver.method = now;
        self.a.solver.collision_choice = self.b.solver.collision_choice.clone();
        for p in self.a.setup.physics.0.iter_mut() {
            if let Some(q) = self.b.setup.physics.by_name(&p.name) {
                (p.time, p.turbulence, p.turbulence_choice) = (q.time, q.turbulence, q.turbulence_choice.clone());
            }
        }
    }

    /// Whether FluidCraft chose the later run's turbulence model.
    fn turbulence_is_automatic(&self) -> bool {
        let physics = self.b.setup.regions.get(0).and_then(|r| self.b.setup.physics.by_name(&r.physics));
        physics.is_some_and(|p| p.turbulence_choice.as_ref().is_some_and(|c| c.is_auto()))
    }

    fn level(&mut self, was: &str, now: Level) {
        if was != now.label() {
            self.out.push(Changed { bears: Bears::Cells, ..Changed::new(FIDELITY, was, now.label()) });
        }
    }

    /// The mesh the solver runs on, or its fidelity and with it the length of the run.
    fn fidelity(&mut self) {
        let (was, now) = (self.a.solver.mesh.clone(), self.b.solver.mesh.clone());
        let same_kind = |t: &Telling| match (t.a.active_mesh(), t.b.active_mesh()) {
            (Some(x), Some(y)) => x.kind.describe() == y.kind.describe(),
            (x, y) => x.is_none() == y.is_none(),
        };
        if was != now || !same_kind(self) {
            self.tell("Mesh", was, &now);
            (self.a.meshes, self.a.solver.mesh, self.new_length) = (self.b.meshes.clone(), now, true);
            return;
        }
        let (was, Some(now)) = (mesh_level(&self.a), mesh_level(&self.b)) else { return };
        if was == Some(now) {
            return;
        }
        self.level(was.map_or("cells of your own", |l| l.label()), now);
        if size_for(&mut self.a, now).is_err() {
            // a sea's mesh plan has a level of its own
            self.a.meshes = self.b.meshes.clone();
            if let (Some(x), Some(y)) = (self.a.setup.regions.0.first_mut(), self.b.setup.regions.get(0)) {
                x.sea_mesh = y.sea_mesh.clone();
            }
        }
        self.new_length = true;
    }

    /// What still differs, setting by setting; those of one object together when there are many.
    fn rest(&mut self, reports: &[&str]) {
        const EACH: usize = 3;
        let mut found = vec![];
        differences(&case_value(&self.a), &case_value(&self.b), &mut vec![], &mut found);
        let read = &worked_out_with(&self.a, reports) | &worked_out_with(&self.b, reports);
        found.retain(|d| self.matters(d, &read));
        // the flow first, how long the run was last
        let rank = |d: &Differs| ["setup", "meshes", "solver", "tunnel", "reports", "derived_parts", "field_functions", "stopping"].iter().position(|r| d.path[0] == *r);
        found.sort_by_key(rank);
        let mut by_object: Vec<(String, Vec<Changed>)> = vec![];
        for d in &found {
            let (whose, field) = whose(&d.path);
            let bears = match (d.path[0].as_str(), field.first().map(String::as_str)) {
                ("solver" | "reports" | "derived_parts" | "field_functions", _) => Bears::Numerics,
                ("stopping", _) => Bears::Length,
                ("meshes", Some("base_size" | "cells")) => Bears::Cells,
                _ => Bears::Solved,
            };
            let (unit, called) = self.kind(d);
            let changed = Changed { bears, ..told(&whose, field, d, &unit, called) };
            match by_object.iter_mut().find(|o| o.0 == whose) {
                Some(o) => o.1.push(changed),
                None => by_object.push((whose, vec![changed])),
            }
        }
        for (whose, changes) in by_object {
            if changes.len() > EACH {
                let bears = changes[0].bears;
                let bears = if changes.iter().all(|c| c.bears == bears) { bears } else { Bears::Solved };
                self.out.push(Changed { bears, ..Changed::said(format!("{} settings of {whose} changed", changes.len())) });
            } else {
                self.out.extend(changes);
            }
        }
    }

    /// The SI unit of the numbers of a difference, where its name or its place tells, and what the number is called where its
    /// type says more than its name: the value of a wall's heat is a temperature or a heat flux.
    fn kind(&self, d: &Differs) -> (String, Option<String>) {
        let name = setting(&d.path);
        let made_from = d.path.get(1).filter(|_| d.path[0] == "derived_parts" && matches!(name, "value" | "min" | "max"));
        if let Some(f) = made_from.and_then(|n| self.b.derived_parts.by_name(n)).and_then(DerivedPart::field) {
            return (field_unit(&self.b, &f.name, None), None);
        }
        // what it is at its place, where both cases say the same: the heat of a solid is that of all of it or of each m³
        let (node, field) = place(&d.path);
        let kind = |c: &Case| Some((c.number_dim(&node, &field)?, words_by_type(c, &node, &field)));
        match (kind(&self.a), kind(&self.b)) {
            // (a solid's heat source is called one in both ways that it is given)
            (Some((a, words)), Some((b, _))) if a == b => (fluidcraft_case::params::unit_of(a), words.filter(|_| !field.starts_with("heat_source"))),
            (Some(_), Some(_)) => (String::new(), None),
            _ => (unit_of(name), None),
        }
    }

    /// Whether a difference bears on the answer, and was not told or made by another. `read` is what the values that are
    /// compared are worked out with ([`worked_out_with`]).
    fn matters(&self, d: &Differs, read: &HashSet<(&str, String)>) -> bool {
        let at = |i: usize| d.path.get(i).map(String::as_str).unwrap_or_default();
        let fv = self.b.solver.method.is_fv();
        match at(0) {
            "setup" => {
                let follows_the_parts = self.new_part && d.path.last().is_some_and(|k| k == "surfaces");
                !follows_the_parts && !matches!(at(1), "parts" | "other_inlets" | "mesh_surfaces" | "file_mesh")
            }
            "meshes" => at(1) == self.b.solver.mesh,
            "solver" => {
                !matches!(at(1), "mesh" | "method" | "time" | "turbulence" | "collision" | "gpu" | "collision_choice" | "autosave" | "save_fields" | "criteria_shown" | "step_size")
            }
            // the lattice's own; the finite-volume solvers do not read them
            "tunnel" => !fv && matches!(at(1), "init" | "refinement"),
            "reports" | "derived_parts" | "field_functions" => d.path.len() > 2 && read.iter().any(|(list, name)| *list == at(0) && name == at(1)),
            "stopping" => !self.new_length,
            _ => false,
        }
    }
}

/// The parts of `case`, to be told beside those of `other`. Its one STL file is a part as well: the one that it becomes
/// when it is turned or moved, by the name that has where `other` has it.
fn parts_beside(case: &Case, other: &Case) -> Vec<Part> {
    let (parts, stl) = (&case.tunnel.parts, &case.tunnel.stl);
    if !parts.is_empty() || stl.as_os_str().is_empty() {
        return parts.clone();
    }
    let own = stl_part_name_of(case);
    let there = |found: &dyn Fn(&Part) -> bool| other.tunnel.parts.iter().find(|p| found(p)).map(|p| p.name.clone());
    let name = there(&|p| p.name == own).or_else(|| there(&|p| matches!(&p.source, PartSource::Discrete { file, .. } if file == stl)));
    vec![stl_part(&name.unwrap_or(own), stl, case.tunnel.scale)]
}

fn as_data<T: Serialize>(list: &ObjectList<T>) -> Vec<Value> {
    list.0.iter().map(|x| serde_json::to_value(x).unwrap_or_default()).collect()
}

/// Which objects of the list `a` are in `b` under another name: (before, now). One is, that is the same in all but its
/// name. With `alone` the only one that is gone is the only one that is new as well, when that has its type and its place.
fn renamed(a: &[Value], b: &[Value], alone: bool) -> Vec<(String, String)> {
    let has = |list: &[Value], v: &Value| list.iter().any(|w| w["name"] == v["name"]);
    let not_in = |list: &[Value], other: &[Value]| -> Vec<(usize, Value)> { list.iter().cloned().enumerate().filter(|(_, v)| !has(other, v)).collect() };
    let same = |u: &Value, v: &Value| {
        let (mut u, mut found) = (u.clone(), vec![]);
        u["name"] = v["name"].clone();
        differences(&u, v, &mut vec![], &mut found);
        found.is_empty()
    };
    let pair = |u: &Value, v: &Value| (u["name"].as_str().unwrap_or_default().to_string(), v["name"].as_str().unwrap_or_default().to_string());
    let (mut gone, mut new) = (not_in(a, b), not_in(b, a));
    let mut out = vec![];
    gone.retain(|(_, u)| match new.iter().position(|(_, v)| same(u, v)) {
        Some(i) => {
            out.push(pair(u, &new.remove(i).1));
            false
        }
        None => true,
    });
    if let ([(i, u)], [(j, v)]) = (&gone[..], &new[..]) {
        let kind = |v: &Value| (v["type"].clone(), v["source"].as_str().map(str::to_string));
        if alone && i == j && kind(u) == kind(v) {
            out.push(pair(u, v));
        }
    }
    out
}

/// The names of two files, with their folders when the names are the same.
fn file_names(a: &Path, b: &Path) -> (String, String) {
    let name = |p: &Path| p.file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_else(|| "none".into());
    if name(a) != name(b) {
        return (name(a), name(b));
    }
    let with_folder = |p: &Path| match p.parent().and_then(Path::file_name) {
        Some(d) => format!("{}/{}", d.to_string_lossy(), name(p)),
        None => name(p),
    };
    (with_folder(a), with_folder(b))
}

/// The name of a turbulence model in a sentence.
fn model(m: RansModel) -> String {
    if m == RansModel::Laminar {
        "laminar".into()
    } else {
        m.label().to_string()
    }
}

/// What a value of a part ([`Part::variables`]) is called, and its unit.
pub(crate) fn part_value(key: &str) -> (String, &'static str) {
    let (kind, of) = key.split_once('.').unwrap_or((key, ""));
    let axis = of.to_uppercase();
    match kind {
        "param" => (of.to_string(), ""),
        "translate" => (format!("moved along {axis}"), "m"),
        "rotate" => (format!("turned about {axis}"), "°"),
        "size" => (format!("size along {axis}"), "m"),
        "radius" | "length" => (kind.to_string(), "m"),
        _ => (key.replace('.', " "), ""),
    }
}

/// A number in `unit` as [`shown`], with its unit: "72 km/h".
pub fn with_unit(v: f64, unit: &str) -> String {
    let (v, unit) = shown(v, unit);
    format!("{} {unit}", num(v))
}

/// Two numbers in `unit`, the second with the unit they are shown in: ("20", "25 m/s");
/// with as many digits as it takes to tell them apart.
fn numbers(a: f64, b: f64, unit: &str) -> (String, String) {
    let ((a, _), (b, unit)) = (shown(a, unit), shown(b, unit));
    let (mut from, mut to) = (num(a), num(b));
    if from == to && a != b {
        // (without what a conversion leaves in the last digits)
        let all = |v: f64| format!("{v:.9e}").parse::<f64>().unwrap_or(v).to_string();
        (from, to) = (all(a), all(b));
    }
    match unit {
        "" => {}
        // written on the number
        "°" | "%" => {
            let space = if unit == "%" { " " } else { "" };
            (from, to) = (format!("{from}{space}{unit}"), format!("{to}{space}{unit}"));
        }
        _ => to = format!("{to} {unit}"),
    }
    (from, to)
}

// ------------------------------------------------------------------------------- the rest

/// A setting that differs: where it is, and its values, none on the side that does not have it.
#[derive(Debug)]
struct Differs {
    path: Vec<String>,
    from: Option<Value>,
    to: Option<Value>,
}

/// How an automatic value shows beside one of the user's.
const AUTOMATIC: &str = "automatic";

/// A value with its origin ([`fluidcraft_case::Resolved`]): the value, and whether it is automatic.
fn resolved(v: &Value) -> Option<(&Value, bool)> {
    let kind = v.get("source")?.get("kind")?;
    v.get("locked")?;
    Some((v.get("value")?, kind == "auto"))
}

/// A length of the automated mesh ([`fluidcraft_case::setup::MeshLength`]), in words.
fn mesh_length(v: &Value) -> Option<String> {
    let m = v.as_object().filter(|m| m.len() == 1)?;
    let of = |k: &str| m.get(k).and_then(Value::as_f64);
    of("percent_of_base").map(|p| format!("{} % of the base size", num(p))).or_else(|| of("metres").map(|x| shown(x, "m")).map(|(x, unit)| format!("{} {unit}", num(x))))
}

/// Everything that differs from `a` to `b`, setting by setting; automatic values and what
/// FluidCraft keeps of where an object came from do not count.
fn differences(a: &Value, b: &Value, path: &mut Vec<String>, out: &mut Vec<Differs>) {
    if a == b {
        return;
    }
    let shown = |v: &Value| match resolved(v) {
        Some((_, true)) => Some(Value::from(AUTOMATIC)),
        Some((v, false)) => Some(v.clone()),
        None if v.is_null() => None,
        None => Some(v.clone()),
    };
    match (resolved(a), resolved(b)) {
        // it follows from something else, or it is the same number, yours now
        (Some((_, true)), Some((_, true))) => return,
        (Some((x, _)), Some((y, _))) if x == y => return,
        // numbers that share an origin (what a solid is made of): the ones that differ
        (Some((x, _)), Some((y, _))) if x.is_object() && y.is_object() && mesh_length(x).or(mesh_length(y)).is_none() => {
            return differences_in("value", x, y, path, out);
        }
        (Some((_, true)), None) | (None, Some((_, true))) if a.is_null() || b.is_null() => return,
        (None, None) => {}
        _ => {
            out.push(Differs { path: path.clone(), from: shown(a), to: shown(b) });
            return;
        }
    }
    let nothing = Value::Object(Default::default());
    match (a, b) {
        _ if mesh_length(a).or(mesh_length(b)).is_some() => out.push(Differs { path: path.clone(), from: shown(a), to: shown(b) }),
        (Value::Object(_) | Value::Null, Value::Object(_) | Value::Null) => {
            // (a table the file leaves out has its defaults)
            let (x, y) = (a.as_object().or(nothing.as_object()), b.as_object().or(nothing.as_object()));
            let (Some(x), Some(y)) = (x, y) else { return };
            let keys = x.keys().chain(y.keys().filter(|k| !x.contains_key(*k)));
            let before = out.len();
            for k in keys.filter(|k| !matches!(k.as_str(), "provenance" | "generated" | "group")) {
                differences_in(k, x.get(k).unwrap_or(&Value::Null), y.get(k).unwrap_or(&Value::Null), path, out);
            }
            // what is on by being there (the gusts of a wind) says so when all its settings are as standard
            if out.len() == before && a.is_null() != b.is_null() {
                out.push(Differs { path: path.clone(), from: shown(a), to: shown(b) });
            }
        }
        (Value::Array(x), Value::Array(y)) if named(x) && named(y) => {
            let find = |list: &[Value], n: &Value| list.iter().find(|v| v["name"] == *n).cloned();
            for v in y {
                let name = v["name"].as_str().unwrap_or_default();
                match find(x, &v["name"]) {
                    Some(u) => differences_in(name, &u, v, path, out),
                    None => out.push(Differs { path: [path, &[name.to_string()][..]].concat(), from: None, to: Some(v.clone()) }),
                }
            }
            for u in x.iter().filter(|u| find(y, &u["name"]).is_none()) {
                let name = u["name"].as_str().unwrap_or_default().to_string();
                out.push(Differs { path: [path, &[name][..]].concat(), from: Some(u.clone()), to: None });
            }
        }
        (Value::Null, Value::Array(y)) if named(y) && !y.is_empty() => differences(&Value::Array(vec![]), b, path, out),
        (Value::Array(x), Value::Null) if named(x) && !x.is_empty() => differences(a, &Value::Array(vec![]), path, out),
        _ => out.push(Differs { path: path.clone(), from: shown(a), to: shown(b) }),
    }
}

/// [`differences`] of what `key` holds.
fn differences_in(key: &str, a: &Value, b: &Value, path: &mut Vec<String>, out: &mut Vec<Differs>) {
    path.push(key.to_string());
    differences(a, b, path, out);
    path.pop();
}

/// Whether a list is one of named objects.
fn named(list: &[Value]) -> bool {
    list.iter().all(|v| v.get("name").is_some_and(Value::is_string))
}

/// The object a setting belongs to, in words ("boundary \"Inlet\"", "the solver"), and the setting's
/// path in it.
fn whose(path: &[String]) -> (String, &[String]) {
    const LISTS: [(&str, &str); 19] = [
        ("meshes", "mesh"),
        ("stopping", "stopping criterion"),
        ("reports", "report"),
        ("derived_parts", "derived part"),
        ("field_functions", "field function"),
        ("materials", "material"),
        ("physics", "physics"),
        ("regions", "region"),
        ("boundaries", "boundary"),
        ("solids", "solid"),
        ("bodies", "body"),
        ("zones", "zone"),
        ("panels", "panel grid"),
        ("frames", "frame"),
        ("injectors", "injector"),
        ("interfaces", "mesh interface"),
        ("periodic", "periodic pair"),
        ("fsi", "FSI coupling"),
        ("surfaces", "surface control"),
    ];
    let mut found = match path.first().map(String::as_str) {
        Some("solver") => ("the solver".to_string(), 1),
        Some("tunnel") => ("the wind tunnel".to_string(), 1),
        _ => ("the setup".to_string(), 1),
    };
    let mut i = 0;
    while i + 1 < path.len() {
        match LISTS.iter().find(|l| l.0 == path[i]) {
            Some((_, word)) => {
                found = (format!("{word} \"{}\"", path[i + 1]), i + 2);
                i += 2;
            }
            None => i += 1,
        }
    }
    (found.0, &path[found.1.min(path.len())..])
}

/// The object that the setting at `path` belongs to and the setting's name in it, as commands take them:
/// ("solids/Chip", "heat_source.value").
fn place(path: &[String]) -> (String, String) {
    let (_, field) = whose(path);
    let at = path.len() - field.len();
    (path[usize::from(path[0] == "setup").min(at)..at].join("/"), field.join("."))
}

/// What the object at `path` of `case` has been given beside what `plain` has, one of its kind with little given: each
/// setting by its name and its value in words, such as ("wind reference height", "10 m"), in the order they are kept.
/// Automatic values do not count.
pub(crate) fn given_in_words(case: &Case, path: &[&str], plain: &Value, now: &Value) -> Vec<(String, String)> {
    let mut left = vec![];
    differences(plain, now, &mut path.iter().map(|p| p.to_string()).collect(), &mut left);
    left.reverse();
    let mut told = vec![];
    while let Some(d) = left.pop() {
        let Some(value) = &d.to else { continue };
        let (node, field) = place(&d.path);
        let unit = case.number_dim(&node, &field).map_or_else(|| unit_of(setting(&d.path)), fluidcraft_case::params::unit_of);
        let name = || {
            // (a choice with settings of its own: "heat source total")
            let own = whose(&d.path).1;
            let own = own.strip_suffix(&["type".to_string()]).filter(|o| !o.is_empty()).unwrap_or(own);
            words_by_type(case, &node, &field).unwrap_or_else(|| called(own))
        };
        match (value_words(value, setting(&d.path), &unit), value) {
            (Some(words), _) => told.push((name(), words)),
            // an object that the plain one has none of: what it has been given
            (None, Value::Object(o)) => {
                let named: Value = o.iter().filter(|(k, _)| *k == "name").map(|(k, v)| (k.clone(), v.clone())).collect();
                let mut inner = vec![];
                differences(&named, value, &mut d.path.clone(), &mut inner);
                if inner.is_empty() {
                    told.push((name(), "on".into()));
                }
                left.extend(inner.into_iter().rev());
            }
            (None, Value::String(t)) => told.push((name(), t.clone())),
            (None, Value::Array(a)) => told.push((name(), list_words(a, setting(&d.path), &unit))),
            (None, _) => {}
        }
    }
    told
}

/// The list `a` of a setting called `name` in a line: texts and numbers one after another, and small objects by the texts
/// and numbers they hold. How many there are where that is too much to read.
fn list_words(a: &[Value], name: &str, unit: &str) -> String {
    const MOST: usize = 6;
    let of = |v: &Value| match v {
        Value::Object(o) => {
            let said: Option<Vec<String>> = o.iter().filter(|(k, _)| *k != "provenance").map(|(k, v)| value_words(v, k, &unit_of(k))).collect();
            said.filter(|s| (1..=3).contains(&s.len())).map(|s| s.join(" "))
        }
        v => value_words(v, name, unit),
    };
    match a.iter().map(of).collect::<Option<Vec<_>>>() {
        Some(said) if a.len() <= MOST => said.join(", "),
        _ => format!("{} values", a.len()),
    }
}

/// The settings kept as a share and told in per cent.
const SHARES: [&str; 2] = ["intensity", "disturbance"];

/// The settings that are a place, or the sides of something, where they are three numbers.
const PLACES: [&str; 11] = ["at", "about", "origin", "centre", "min", "max", "from", "to", "size", "u", "v"];

/// The settings that hold a text of the user's: a formula, and the names of what they made.
const TEXTS: [&str; 5] = ["expression", "at_part", "of", "report", "name"];

/// The name of the setting at `path`: a component of a vector goes by the vector's name.
fn setting(path: &[String]) -> &str {
    path.iter().rev().find(|k| k.parse::<usize>().is_err()).or(path.last()).map_or("", |k| k)
}

/// What the setting `field` of an object is called: its name, without what it is kept in where that says nothing (the group
/// of numbers it stands in, that a heat source has a value).
fn called(field: &[String]) -> String {
    let said = field.iter().map(String::as_str).filter(|k| !matches!(*k, "numerics" | "controls" | "shape" | "properties") && !(*k == "value" && field.len() > 1));
    let said: Vec<&str> = said
        .map(|k| match k {
            "at" => "place",
            "at_part" => "derived part",
            "of" => "source",
            k => k,
        })
        .collect();
    field_words(&if said.is_empty() { field.join(".") } else { said.join(".") })
}

/// A difference in words, `field` of the object `whose`; its numbers are in `unit`, and it is `called` something else than its
/// name where that is given.
fn told(whose: &str, field: &[String], d: &Differs, unit: &str, called: Option<String>) -> Changed {
    let Some(last) = field.last() else {
        return Changed::said(match (&d.from, &d.to) {
            (None, _) => format!("{} added", upper_first(whose)),
            (_, None) => format!("{} removed", upper_first(whose)),
            _ => format!("{} changed", upper_first(whose)),
        });
    };
    // on or off, the object is
    if let ("enabled", Some(Value::Bool(on))) = (last.as_str(), &d.to) {
        return Changed::said(format!("{} switched {}", upper_first(whose), if *on { "on" } else { "off" }));
    }
    let what = upper_first(&format!("{} of {whose}", called.unwrap_or_else(|| self::called(field))));
    let name = setting(field);
    // the automatic cell size and number of layers of a mesh are written 0
    let automatic = |v: &Option<Value>| matches!(name, "base_size" | "prism_layers") && v.as_ref().and_then(Value::as_f64) == Some(0.0);
    let number = |v: &Option<Value>| v.as_ref().filter(|_| !automatic(v) && !SHARES.contains(&name)).and_then(Value::as_f64);
    if let (Some(x), Some(y)) = (number(&d.from), number(&d.to)) {
        let (from, to) = numbers(x, y, unit);
        return Changed::new(what, from, to);
    }
    // what the file leaves out is as it is when nobody sets it
    let words = |v: &Option<Value>| match v {
        None if field.iter().any(|k| k == "controls" || k == "numerics") => Some(AUTOMATIC.to_string()),
        None => Some("as standard".to_string()),
        Some(_) if automatic(v) => Some(AUTOMATIC.to_string()),
        Some(v) => value_words(v, name, unit),
    };
    match (words(&d.from), words(&d.to)) {
        (Some(a), Some(b)) => Changed::new(what, a, b),
        _ => Changed::said(match (&d.from, &d.to) {
            (None, Some(Value::Object(_))) => format!("{what} switched on"),
            (Some(Value::Object(_)), None) => format!("{what} switched off"),
            _ => format!("{what} changed"),
        }),
    }
}

/// The SI unit of the settings called `name`, where the name tells.
fn unit_of(name: &str) -> String {
    let dim = match name {
        "base_size" | "surface_size" | "first_layer" | "roughness" | "roughness_length" | "reference_height" | "radius" => Some(Dim::LENGTH),
        "velocity" => Some(Dim::VELOCITY),
        "pressure" | "initial_pressure" => Some(Dim::PRESSURE),
        "density" => Some(Dim::DENSITY),
        "viscosity" => Some(Dim::DYNAMIC_VISCOSITY),
        "temperature" | "initial_temperature" => Some(Dim::TEMPERATURE),
        "conductivity" => Some(Dim::CONDUCTIVITY),
        "specific_heat" => Some(Dim::SPECIFIC_HEAT),
        // (kept in degrees)
        n if n.contains("angle") => None,
        n => crate::values::field_dim(n),
    };
    dim.map(fluidcraft_case::params::unit_of).unwrap_or_default()
}

/// A value of the setting `name`, in `unit`, to read in a line, when it is one: "0.5 m", "on", "k epsilon", "(0, 1, 0)".
fn value_words(v: &Value, name: &str, unit: &str) -> Option<String> {
    if let Some(l) = mesh_length(v) {
        return Some(l);
    }
    let si = if v.is_array() && PLACES.contains(&name) { "m" } else { unit };
    let (value, unit) = (|v: f64| num(shown(v, si).0), shown(0.0, si).1);
    let with_unit = |t: String| if unit.is_empty() { t } else { format!("{t} {unit}") };
    match v {
        Value::Number(n) if SHARES.contains(&name) => Some(format!("{} %", num(100.0 * n.as_f64()?))),
        Value::Number(n) => Some(with_unit(value(n.as_f64()?))),
        Value::Bool(on) => Some(if *on { "on" } else { "off" }.into()),
        Value::String(t) if t.chars().count() <= 60 => Some(if TEXTS.contains(&name) { t.clone() } else { choice_words(t) }),
        Value::Array(a) if (1..=3).contains(&a.len()) && a.iter().all(Value::is_number) => {
            Some(with_unit(format!("({})", a.iter().filter_map(Value::as_f64).map(value).collect::<Vec<_>>().join(", "))))
        }
        // a choice with settings of its own ("type": "uniform")
        Value::Object(m) => m.get("type").and_then(Value::as_str).filter(|_| m.len() == 1).map(choice_words),
        _ => None,
    }
}

/// A choice as the panels show it: a turbulence model by its own name ("k-ω SST"), others by the words the file has.
fn choice_words(id: &str) -> String {
    use fluidcraft_case::setup::{Turbulence, WallTreatment};
    let turbulence = Turbulence::ALL.iter().find(|t| t.id() == id).map(|t| t.label());
    turbulence.or_else(|| WallTreatment::ALL.iter().find(|t| t.id() == id).map(|t| t.label())).map_or_else(|| id.replace('_', " "), str::to_string)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{execute, Session};
    use serde_json::json;

    fn ok(s: &mut Session, id: &str, p: Value) -> Value {
        execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
    }

    /// A wind tunnel of 20 m/s of air, at Standard.
    fn tunnel() -> Session {
        let mut s = Session::default();
        ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "speed": 20.0, "fluid": "Air"}}));
        s.case.tunnel.stl = "parts/bracket.stl".into();
        s
    }

    fn told_of(a: &Case, b: &Case, shape: Shape) -> Vec<String> {
        between(a, b, shape, &["Drag coefficient"]).iter().map(Changed::text).collect()
    }

    /// What is told after the commands `then`.
    fn after(then: &[(&str, Value)]) -> Vec<String> {
        let mut s = tunnel();
        let before = s.case.clone();
        for (id, p) in then {
            ok(&mut s, id, p.clone());
        }
        told_of(&before, &s.case, Shape::Unknown)
    }

    /// One change is told once, whatever follows from it.
    #[test]
    fn one_change_is_told_once() {
        assert_eq!(after(&[("case.set", json!({"speed": 25.0}))]), ["Speed 20 → 25 m/s"]);
        assert_eq!(after(&[("case.level", json!({"level": "draft"}))]), ["Fidelity Standard → Draft"]);
        assert_eq!(after(&[("case.level", json!({"level": "final"}))]), ["Fidelity Standard → Final"]);
        assert_eq!(after(&[("case.set", json!({"fluid": "water"}))]), ["Fluid Air → Water"]);
        assert_eq!(after(&[]), [""; 0]);
        let both = after(&[("case.level", json!({"level": "draft"})), ("case.set", json!({"speed": 25.0, "fluid": "sea_water"}))]);
        assert_eq!(both, ["Speed 20 → 25 m/s", "Fluid Air → Sea water", "Fidelity Standard → Draft"]);
    }

    /// A cell size of your own is told beside the fidelity that the rest of the mesh has.
    #[test]
    fn a_cell_size_of_your_own_is_told_beside_the_fidelity() {
        let by = |level: &str, walls: Option<&str>| {
            let mut s = tunnel();
            ok(&mut s, "case.level", json!({"level": level}));
            if let Some(size) = walls {
                ok(&mut s, "value.set", json!({"node": "meshes/Automated mesh", "field": "surface_size", "value": size}));
            }
            s.case.clone()
        };
        let told = |a: &Case, b: &Case| told_of(a, b, Shape::Same);
        assert_eq!(told(&by("draft", Some("1 mm")), &by("final", Some("1 mm"))), ["Fidelity Draft → Final"]);
        let back = "Surface size of mesh \"Automated mesh\" 0.001 m → automatic";
        assert_eq!(told(&by("draft", Some("1 mm")), &by("final", None)), ["Fidelity Draft → Final", back]);
        assert_eq!(told(&by("draft", Some("1 mm")), &by("draft", None)), [back]);
    }

    /// The numbers are in the units the person prefers, as in the fields they were typed in.
    #[test]
    fn numbers_are_in_the_units_you_prefer() {
        use fluidcraft_case::units::{preferring, Preferred};
        let metric = || Preferred::preset("SI (mm, km/h, °C, kN)").unwrap();
        let mut s = tunnel();
        let before = s.case.clone();
        ok(&mut s, "case.set", json!({"speed": 25.0}));
        ok(&mut s, "value.set", json!({"node": "meshes/Automated mesh", "field": "base_size", "value": "20 mm"}));
        let after = s.case.clone();
        assert_eq!(told_of(&before, &after, Shape::Unknown), ["Speed 20 → 25 m/s", "Base size of mesh \"Automated mesh\" automatic → 0.02 m"]);
        let words = preferring(metric(), || told_of(&before, &after, Shape::Unknown));
        assert_eq!(words, ["Speed 72 → 90 km/h", "Base size of mesh \"Automated mesh\" automatic → 20 mm"]);
        // a temperature by the zero of its unit; angles and plain numbers as they are
        let two = |a: f64, b: f64, unit: &str| preferring(metric(), || numbers(a, b, unit));
        assert_eq!(two(293.15, 303.15, "K"), ("20".into(), "30 °C".into()));
        assert_eq!(two(20.0, 20.0004, "m/s"), ("72".into(), "72.00144 km/h".into()));
        assert_eq!((two(1.0, 2.0, "°"), two(1.0, 2.0, "")), (("1°".into(), "2°".into()), ("1".into(), "2".into())));
        assert_eq!(preferring(metric(), || value_words(&json!([0.0, 10.0, 0.0]), "velocity", "m/s")).as_deref(), Some("(0, 36, 0) km/h"));
    }

    /// Two numbers that read the same in four digits are told apart.
    #[test]
    fn close_numbers_are_told_apart() {
        assert_eq!(after(&[("case.set", json!({"speed": 20.0004}))]), ["Speed 20 → 20.0004 m/s"]);
        assert_eq!(numbers(1.0, 2.0, "°"), ("1°".to_string(), "2°".to_string()));
    }

    #[test]
    fn a_part_goes_by_its_file_and_its_shape() {
        let a = tunnel().case.clone();
        let mut b = a.clone();
        b.tunnel.stl = "parts/bracket_b.stl".into();
        assert_eq!(told_of(&a, &b, Shape::Unknown), ["Part bracket.stl → bracket_b.stl"]);
        assert_eq!(told_of(&a, &b, Shape::Another), ["Part bracket.stl → bracket_b.stl"]);
        assert_eq!(told_of(&a, &b, Shape::Same), [""; 0], "the same part under another name");
        assert_eq!(told_of(&a, &a, Shape::Another), ["Part: another shape than before, in the same file"]);
        b.tunnel.stl = "new/bracket.stl".into();
        assert_eq!(told_of(&a, &b, Shape::Unknown), ["Part parts/bracket.stl → new/bracket.stl"]);
        b.tunnel.stl = a.tunnel.stl.clone();
        b.tunnel.scale = 0.001;
        assert_eq!(told_of(&a, &b, Shape::Another), ["Unit of the part m → mm"]);
    }

    /// The case's one STL file becomes a part of its own when it is turned or moved. It is the part it was, turned or
    /// moved, and not one more.
    #[test]
    fn the_one_part_of_a_case_is_told_by_what_was_done_to_it() {
        let before = tunnel().case.clone();
        let mut after = before.clone();
        after.tunnel.parts = vec![stl_part(&stl_part_name_of(&before), &before.tunnel.stl, before.tunnel.scale)];
        for shape in [Shape::Unknown, Shape::Same] {
            assert_eq!((told_of(&before, &after, shape), told_of(&after, &before, shape)), (vec![], vec![]), "{shape:?}");
        }
        after.tunnel.parts[0].placement.rotate[2] = 30.0;
        for shape in [Shape::Unknown, Shape::Another] {
            assert_eq!(told_of(&before, &after, shape), ["Part \"Part\" turned about Z 0° → 30°"]);
            assert_eq!(told_of(&after, &before, shape), ["Part \"Part\" turned about Z 30° → 0°"]);
        }
        // by the name it has got since, in another unit, and with one that is new beside it
        after.tunnel.parts[0].name = "Bracket".into();
        after.tunnel.parts[0].placement.rotate[2] = 0.0;
        after.tunnel.parts[0].source = PartSource::Discrete { file: before.tunnel.stl.clone(), unit: LengthUnit::Mm, solid: None };
        after.tunnel.parts.push(Part { name: "Ball".into(), source: PartSource::Sphere { radius: 0.5 }, ..after.tunnel.parts[0].clone() });
        assert_eq!(told_of(&before, &after, Shape::Another), ["Unit of part \"Bracket\" m → mm", "Part \"Ball\" added"]);
    }

    #[test]
    fn the_parts_of_a_case_go_by_their_values() {
        let mut s = Session::default();
        let ball = |r: f64| json!({"name": "Ball", "source": {"type": "sphere", "radius": r}});
        ok(&mut s, "parts.add", ball(0.5));
        ok(&mut s, "parts.add", json!({"name": "Plate", "source": {"type": "box", "size": [1.0, 0.1, 0.5]}, "placement": {"translate": [3.0, 0.0, 0.0]}}));
        let before = s.case.clone();
        ok(&mut s, "part.set", json!({"name": "Plate", "placement": {"translate": [3.0, 0.0, 0.0], "rotate": [0.0, 0.0, 15.0]}}));
        ok(&mut s, "parts.set", json!({"name": "Ball", "values": {"radius": 0.6}}));
        assert_eq!(told_of(&before, &s.case, Shape::Another), ["Part \"Ball\" radius 0.5 → 0.6 m", "Part \"Plate\" turned about Z 0° → 15°"]);
        ok(&mut s, "parts.delete", json!({"name": "Ball"}));
        assert_eq!(told_of(&before, &s.case, Shape::Another), ["Part \"Plate\" turned about Z 0° → 15°", "Part \"Ball\" removed"]);
        assert_eq!(told_of(&s.case, &before, Shape::Another)[0], "Part \"Ball\" added");

        // the same shape from another file is no change, how it stands is
        let mut b = s.case.clone();
        let of = |file: &str| PartSource::Discrete { file: file.into(), unit: LengthUnit::M, solid: None };
        s.case.tunnel.parts[0].source = of("a/plate.stl");
        b.tunnel.parts[0].source = of("b/plate copy.stl");
        assert_eq!(told_of(&s.case, &b, Shape::Unknown), ["Part \"Plate\" plate.stl → plate copy.stl"]);
        assert_eq!(told_of(&s.case, &b, Shape::Same), [""; 0]);
        b.tunnel.parts[0].placement.translate[0] = 4.0;
        assert_eq!(told_of(&s.case, &b, Shape::Same), ["Part \"Plate\" moved along X 3 → 4 m"]);
    }

    /// What only got another name is what it was, whatever refers to it.
    #[test]
    fn a_new_name_is_no_change() {
        let setup = |kind: &str, name: &str, new: &str| ("setup.rename", json!({"kind": kind, "name": name, "new_name": new}));
        let boundary = |name: &str, new: &str| ("setup.rename", json!({"kind": "boundary", "region": "Tunnel", "name": name, "new_name": new}));
        let object = |kind: &str, name: &str, new: &str| ("object.rename", json!({"kind": kind, "name": name, "new_name": new}));
        let new_names = [
            setup("part", "Part", "Bracket"),
            setup("material", "Air", "Cold air"),
            setup("physics", "Fluid", "Flow"),
            boundary("Inlet", "Wind"),
            boundary("Part surface", "Bracket faces"),
            object("mesh", "Automated mesh", "Fine mesh"),
            object("stop", "Maximum steps", "At most"),
        ];
        for one in &new_names {
            assert_eq!(after(std::slice::from_ref(one)), [""; 0], "{one:?}");
        }
        assert_eq!(after(&new_names), [""; 0], "all at once");
        let region = setup("region", "Tunnel", "Room");
        assert_eq!(after(std::slice::from_ref(&region)), [""; 0]);
        // what was changed with it is told by the name it has now
        let speed = ("case.set", json!({"speed": 25.0}));
        assert_eq!(after(&[boundary("Inlet", "Wind"), region, speed]), ["Speed 20 → 25 m/s"]);
        let size = ("value.set", json!({"node": "meshes/Fine mesh", "field": "base_size", "value": 0.02}));
        assert_eq!(after(&[object("mesh", "Automated mesh", "Fine mesh"), size]), ["Base size of mesh \"Fine mesh\" automatic → 0.02 m"]);
        // the case's one part, that is turned as well
        let (mut s, (rename, bracket)) = (tunnel(), setup("part", "Part", "Bracket"));
        let before = s.case.clone();
        ok(&mut s, rename, bracket);
        s.case.tunnel.parts = vec![stl_part("Bracket", &before.tunnel.stl, before.tunnel.scale)];
        assert_eq!(told_of(&before, &s.case, Shape::Unknown), [""; 0]);
        s.case.tunnel.parts[0].placement.rotate[2] = 30.0;
        assert_eq!(told_of(&before, &s.case, Shape::Another), ["Part \"Bracket\" turned about Z 0° → 30°"]);
    }

    /// One thing in the place of another is not the same thing under a new name.
    #[test]
    fn another_object_is_not_a_new_name() {
        let mut s = Session::default();
        let post = |name: &str, r: f64, x: f64| json!({"name": name, "source": {"type": "sphere", "radius": r}, "placement": {"translate": [x, 0.0, 0.0]}});
        ok(&mut s, "parts.add", post("Ball", 0.5, 0.0));
        ok(&mut s, "parts.add", post("Post", 0.1, 3.0));
        let before = s.case.clone();
        ok(&mut s, "parts.rename", json!({"name": "Post", "new_name": "Pole"}));
        assert_eq!(told_of(&before, &s.case, Shape::Unknown), [""; 0]);
        ok(&mut s, "parts.delete", json!({"name": "Pole"}));
        ok(&mut s, "parts.add", post("Mast", 0.2, 3.0));
        assert_eq!(told_of(&before, &s.case, Shape::Unknown), ["Part \"Mast\" added", "Part \"Post\" removed"]);
        // a mesh that is read from a file knows its surfaces by their names
        let mut s = tunnel();
        for m in s.case.meshes.0.iter_mut().filter(|m| m.name == "Automated mesh") {
            m.kind = MeshKind::Polyhedral { source: PolySource::File { path: "wing.msh".into(), unit: LengthUnit::M, thickness_2d: None, surfaces: vec![] } };
        }
        let before = s.case.clone();
        ok(&mut s, "setup.rename", json!({"kind": "boundary", "region": "Tunnel", "name": "Inlet", "new_name": "Wind"}));
        assert_eq!(told_of(&before, &s.case, Shape::Unknown), ["Boundary \"Wind\" added", "Boundary \"Inlet\" removed"]);
        // another fluid is told, also when it is the only one
        let list = |names: &[(&str, f64)]| names.iter().map(|(n, d)| json!({"name": n, "type": "x", "density": d})).collect::<Vec<_>>();
        assert_eq!(renamed(&list(&[("Air", 1.2)]), &list(&[("Helium", 0.2)]), false), vec![]);
        let pair = |a: &str, b: &str| (a.to_string(), b.to_string());
        assert_eq!(renamed(&list(&[("Air", 1.2)]), &list(&[("Helium", 0.2)]), true), vec![pair("Air", "Helium")]);
        let (two, now) = (list(&[("A", 1.0), ("B", 2.0), ("C", 3.0)]), list(&[("C", 3.0), ("Q", 2.0), ("P", 1.0)]));
        assert_eq!(renamed(&two, &now, true), vec![pair("A", "P"), pair("B", "Q")], "each by what it is, wherever it stands");
        assert_eq!(renamed(&two, &list(&[("P", 5.0), ("Q", 6.0), ("C", 3.0)]), true), vec![], "two that are gone and two that are new");
    }

    /// Any other setting goes by its name and the object it belongs to.
    #[test]
    fn other_settings_go_by_name() {
        let inlet = json!({"node": "regions/Tunnel/Inlet/turbulence", "field": "intensity", "value": "5 %"});
        assert_eq!(after(&[("value.set", inlet)]), ["Turbulence intensity of boundary \"Inlet\" automatic → 5 %"]);
        let base = json!({"node": "meshes/Automated mesh", "field": "base_size", "value": "20 mm"});
        assert_eq!(after(&[("value.set", base)]), ["Base size of mesh \"Automated mesh\" automatic → 0.02 m"]);
        let relax = json!({"node": "solvers/solver", "field": "momentum_relaxation", "value": 0.5});
        assert_eq!(after(&[("value.set", relax)]), ["Momentum relaxation of the solver automatic → 0.5"]);
        let steps = json!({"kind": "stop", "name": "Maximum steps", "path": "/steps", "value": 3000});
        assert_eq!(after(&[("object.patch", steps)]), ["Steps of stopping criterion \"Maximum steps\" 2000 → 3000"]);
        assert_eq!(after(&[("stopping.enable", json!({"name": "Residual limit", "enabled": false}))]), ["Stopping criterion \"Residual limit\" switched off"]);
        let model = json!({"name": "Fluid", "turbulence": "spalart_allmaras"});
        assert_eq!(after(&[("physics.set", model)]), ["Turbulence model k-ω SST → Spalart–Allmaras"]);
    }

    /// What is on by being there is told too, when every setting of its own is as standard.
    #[test]
    fn what_is_switched_on_is_told() {
        let correction = json!({"physics": "Fluid", "on": true});
        assert_eq!(after(&[("curvature_correction.set", correction)]), ["Curvature correction of physics \"Fluid\" switched on"]);
        let mut s = tunnel();
        let mut with = |gusts: Value| {
            let wind = json!({"reference_height": 10.0, "roughness_length": 0.03, "gusts": gusts});
            ok(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": wind}));
            s.case.clone()
        };
        let (steady, gusty) = (with(Value::Null), with(json!({})));
        assert_eq!(told_of(&steady, &gusty, Shape::Same), ["Wind gusts of boundary \"Inlet\" switched on"]);
        assert_eq!(told_of(&gusty, &steady, Shape::Same), ["Wind gusts of boundary \"Inlet\" switched off"]);
    }

    /// The heat of a solid is in watts, or in watts for each m³, and without a unit where it went from one to the other.
    #[test]
    fn the_heat_of_a_solid_has_its_unit() {
        let mut s = tunnel();
        ok(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}}));
        let mut heat = |id: &str, kind: &str, value: f64| {
            let heat = json!({"type": kind, "value": value});
            let p = match id {
                "solid.add" => json!({"solid": {"name": "Chip", "shape": {"type": "part", "part": "bracket"}, "material": "Copper", "heat_source": heat}}),
                _ => json!({"name": "Chip", "heat_source": heat}),
            };
            ok(&mut s, id, p);
            s.case.clone()
        };
        let (five, eight) = (heat("solid.add", "total", 5.0), heat("solid.heat_source", "total", 8.0));
        let (each, more) = (heat("solid.heat_source", "per_volume", 8.0), heat("solid.heat_source", "per_volume", 9e6));
        assert_eq!(told_of(&five, &eight, Shape::Same), ["Heat source of solid \"Chip\" 5 → 8 W"]);
        assert_eq!(told_of(&each, &more, Shape::Same), ["Heat source of solid \"Chip\" 8 → 9e6 W/m³"]);
        assert_eq!(told_of(&five, &each, Shape::Same), ["Heat source type of solid \"Chip\" total → per volume", "Heat source of solid \"Chip\" 5 → 8"]);
        // one of its material's numbers is told by its name, in its own unit
        ok(&mut s, "parameter.add", json!({"name": "k", "value": "300 W/(m·K)"}));
        let copper = s.case.clone();
        ok(&mut s, "value.bind", json!({"node": "solids/Chip", "field": "properties.value.conductivity", "expression": "${k}"}));
        assert_eq!(told_of(&copper, &s.case, Shape::Same), ["Conductivity of solid \"Chip\" 401 → 300 W/(m·K)"]);
        // a wall's heat is called what it is there
        let mut s = tunnel();
        ok(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}}));
        let mut wall = |heat: Value| {
            ok(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Part surface", "thermal": heat}));
            s.case.clone()
        };
        let (warm, warmer) = (wall(json!({"type": "temperature", "value": 300.0})), wall(json!({"type": "temperature", "value": 320.0})));
        let (weak, strong) = (wall(json!({"type": "heat_flux", "value": 500.0})), wall(json!({"type": "heat_flux", "value": 800.0})));
        assert_eq!(told_of(&warm, &warmer, Shape::Same), ["Temperature of boundary \"Part surface\" 300 → 320 K"]);
        assert_eq!(told_of(&weak, &strong, Shape::Same), ["Heat flux of boundary \"Part surface\" 500 → 800 W/m²"]);
        // how much the air grows with its temperature is by the kelvin
        let mut grows = |by: f64| {
            let mut air = serde_json::to_value(s.case.setup.material("Air").unwrap()).unwrap();
            air["thermal"]["expansion"] = json!(by);
            ok(&mut s, "material.set", json!({"material": air}));
            s.case.clone()
        };
        let told = told_of(&grows(0.003), &grows(0.004), Shape::Same);
        assert!(matches!(told.as_slice(), [one] if one.contains("xpansion of ") && one.ends_with(" 0.003 → 0.004 1/K")), "{told:?}");
    }

    /// How the lattice Boltzmann solver starts is told where that solver runs, a share of the wind in per cent.
    #[test]
    fn the_start_of_a_lattice_run_is_told() {
        let (lattice, start) = (json!({"method": {"method": "lbm", "collision": "trt", "gpu": false}}), json!({"init": {"mode": "rest", "disturbance": 0.05}}));
        let mut s = tunnel();
        ok(&mut s, "solver.set", lattice);
        let before = s.case.clone();
        ok(&mut s, "case.set", start);
        let what = ["Start disturbance of the wind tunnel 2 % → 5 %", "Start mode of the wind tunnel freestream → rest"];
        let mut told = told_of(&before, &s.case, Shape::Same);
        told.sort();
        assert_eq!(told, what);
    }

    /// Scenes, plots, new reports and the output folder do not explain an answer.
    #[test]
    fn what_does_not_bear_on_the_answer_is_left_out() {
        let more = [
            ("scene.add", json!({"scene": {"name": "Seen from the side", "type": "geometry"}})),
            ("report.add", json!({"report": {"name": "Side", "type": "force", "direction": [0.0, 1.0, 0.0]}})),
            ("case.set", json!({"out": "elsewhere"})),
        ];
        assert_eq!(after(&more), [""; 0]);
        // but how the compared report is worked out does
        let area = json!({"kind": "report", "name": "Drag coefficient", "path": "/direction", "value": [0.0, 1.0, 0.0]});
        assert_eq!(after(&[("object.patch", area)]), ["Direction of report \"Drag coefficient\" (1, 0, 0) → (0, 1, 0)"]);
    }

    /// What the values of a compared report are worked out with is told as its own definition is: the point it reads at,
    /// the formula of its field, the reports it is made of. That of other reports is not.
    #[test]
    fn what_a_compared_report_is_worked_out_with_is_told() {
        let mut s = tunnel();
        for (id, p) in [
            ("derived_part.add", json!({"part": {"name": "Door", "shape": {"type": "point", "at": [1.0, 0.0, 2.0]}}})),
            ("derived_part.add", json!({"part": {"name": "Cut", "shape": {"type": "plane", "origin": [1.0, 0.0, 0.0], "normal": [1.0, 0.0, 0.0]}}})),
            ("derived_part.add", json!({"part": {"name": "Cold", "shape": {"type": "threshold", "field": {"name": "Temperature"}, "min": 273.15, "max": 293.15}}})),
            ("field_function.add", json!({"function": {"name": "Rise", "expression": "$Pressure / 100"}})),
            ("field_function.add", json!({"function": {"name": "Twice_the_rise", "expression": "2 * $Rise"}})),
            ("report.add", json!({"report": {"name": "At the door", "type": "probe", "at_part": "Door", "quantity": "speed"}})),
            ("report.add", json!({"report": {"name": "Over the cut", "type": "surface", "statistic": "area_average", "field": "Twice_the_rise", "parts": ["Cut"]}})),
            ("report.add", json!({"report": {"name": "Its mean", "type": "statistic", "of": "Over the cut", "statistic": "mean"}})),
            ("report.add", json!({"report": {"name": "Share", "type": "expression", "expression": "${Its mean} / 2"}})),
            ("report.add", json!({"report": {"name": "How much is cold", "type": "volume", "statistic": "volume", "parts": ["Cold"]}})),
        ] {
            ok(&mut s, id, p);
        }
        // what is told of `reports` after the change `then` of the case, which is taken back
        let mut told = |id: &str, then: Value, reports: &[&str]| -> Vec<String> {
            let before = s.case.clone();
            ok(&mut s, id, then);
            let now = std::mem::replace(&mut s.case, before);
            let changed = between(&s.case, &now, Shape::Same, reports);
            assert!(changed.iter().all(|c| c.bears == Bears::Numerics), "{changed:?}");
            changed.iter().map(Changed::text).collect()
        };
        let patch = |kind: &str, name: &str, path: &str, value: Value| json!({"kind": kind, "name": name, "path": path, "value": value});
        const ALL: [&str; 6] = ["Drag coefficient", "At the door", "Over the cut", "Its mean", "Share", "How much is cold"];
        const OF_THE_CUT: [&str; 3] = ["Over the cut", "Its mean", "Share"];
        // a change, how it is told, and the reports it bears on
        let each: [(Value, &str, &[&str]); 7] = [
            (patch("derived_part", "Door", "/shape/at", json!([1.0, 3.0, 2.0])), "Place of derived part \"Door\" (1, 0, 2) m → (1, 3, 2) m", &["At the door"]),
            (patch("derived_part", "Cut", "/shape/origin", json!([4.0, 0.0, 0.0])), "Origin of derived part \"Cut\" (1, 0, 0) m → (4, 0, 0) m", &OF_THE_CUT),
            (patch("derived_part", "Cold", "/shape/max", json!(283.15)), "Max of derived part \"Cold\" 293.1 → 283.1 K", &["How much is cold"]),
            (patch("field_function", "Rise", "/expression", json!("$Pressure / 200")), "Expression of field function \"Rise\" $Pressure / 100 → $Pressure / 200", &OF_THE_CUT),
            (patch("field_function", "Twice_the_rise", "/expression", json!("3 * $Rise")), "Expression of field function \"Twice_the_rise\" 2 * $Rise → 3 * $Rise", &OF_THE_CUT),
            (patch("report", "Its mean", "/statistic", json!("maximum")), "Statistic of report \"Its mean\" mean → maximum", &["Its mean", "Share"]),
            (patch("report", "Share", "/expression", json!("${Its mean} / 4")), "Expression of report \"Share\" ${Its mean} / 2 → ${Its mean} / 4", &["Share"]),
        ];
        for (then, words, on) in each {
            for r in ALL {
                let expected: &[&str] = if on.contains(&r) { &[words] } else { &[] };
                assert_eq!(told("object.patch", then.clone(), &[r]), expected, "{r} after {then}");
            }
        }
        assert_eq!(told("object.patch", patch("derived_part", "Door", "/shape/at", json!([0.0, 0.0, 2.0])), &[]), [""; 0]);
    }

    #[test]
    fn a_long_list_is_cut() {
        let c = |n: &str| Changed::said(n);
        assert_eq!(line(&[], 3), "");
        assert_eq!(line(&[c("A added"), Changed::new("Speed", "1", "2 m/s")], 3), "A added; Speed 1 → 2 m/s");
        assert_eq!(line(&[c("A"), c("B"), c("C"), c("D")], 2), "A; B and 2 more");
    }
}
