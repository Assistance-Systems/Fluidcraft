// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a region's periodic pairs and mesh interfaces: the surfaces of their two sides,
//! how side B of a pair lies from side A (shifted, or turned about an axis; the shift and the
//! angle are found from the mesh until you give them) and what drives the flow through a pair,
//! each change a `periodic.set` or `interface.set` command. An interface is glued (faces
//! joined) or a mixing plane between blade rows, with its bands across the passage, its
//! circumferential averaging and its upstream side (`interface.mixing_plane`); the panel names
//! the rotating zone whose side turns.

use super::{text, Panel, SET};
use crate::quantity::shown_unit;
use crate::setuptree::SetupNode;
use eframe::egui::{self, RichText};
use fluidcraft_case::mixing::{InterfaceKind, MixingAveraging, MixingPlane};
use fluidcraft_case::periodic::{FlowDrive, PeriodicTransform};
use fluidcraft_case::setup::{Region, Setup};
use fluidcraft_case::units::Dim;
use fluidcraft_case::zones::ZoneModel;
use serde_json::{json, Value};

/// Mass per time, for typed mass flows ("80 kg/s").
const MASS_FLOW: Dim = Dim::MASS_FLOW;
/// Pressure per length, for typed pressure drops ("12 Pa/m").
const PRESSURE_GRADIENT: Dim = Dim::PRESSURE_GRADIENT;

/// The label, unit and kind of the value a drive holds.
fn drive_value(d: &FlowDrive) -> (&'static str, &'static str, Dim) {
    match d {
        FlowDrive::BulkVelocity { .. } => ("Bulk velocity", "m/s", Dim::VELOCITY),
        FlowDrive::MassFlow { .. } => ("Mass flow", "kg/s", MASS_FLOW),
        FlowDrive::PressureDrop { .. } => ("Pressure drop", "Pa/m", PRESSURE_GRADIENT),
    }
}

/// The surfaces region `r` already gives to a boundary, a pair or an interface, other than the
/// pair or interface `own`, with what has them.
fn taken(r: &Region, own: &str) -> Vec<(String, String)> {
    let mut v: Vec<(String, String)> = r.boundaries.iter().flat_map(|b| b.surfaces.iter().map(|x| (x.clone(), b.name.clone()))).collect();
    for p in r.periodic.iter().filter(|p| p.name != own) {
        v.extend(p.side_a.iter().chain(&p.side_b).map(|x| (x.clone(), p.name.clone())));
    }
    for i in r.interfaces.iter().filter(|i| i.name != own) {
        v.extend(i.side_a.iter().chain(&i.side_b).map(|x| (x.clone(), i.name.clone())));
    }
    v
}

impl Panel<'_> {
    /// Periodic pair `name` of region `region`.
    pub(super) fn pair(&mut self, ui: &mut egui::Ui, region: &str, name: &str) {
        let Some(r) = self.s.regions.by_name(region) else { return };
        let Some(p) = r.periodic.by_name(name).cloned() else { return };
        let o = |v: &str, l: &str, why: Option<&str>| (v.to_string(), l.to_string(), why.map(String::from));
        let kinds = [o("translation", "Shifted (translation)", None), o("rotation", "Turned about an axis (rotation)", None)];
        let no_drive = p.is_rotational().then_some("a rotational pair has no direction along the period to drive the flow in");
        let drives = [o("none", "None", None), o("bulk_velocity", "Bulk velocity", no_drive), o("mass_flow", "Mass flow", no_drive), o("pressure_drop", "Pressure drop", no_drive)];
        let taken = taken(r, name);
        self.grid(ui, "pair", |me, ui| {
            me.name(ui);
            me.pick(ui, "transform", "Periodic type", if p.is_rotational() { "rotation" } else { "translation" }, &kinds);
            match p.transform {
                PeriodicTransform::Translation { offset } => {
                    me.auto_vec3(ui, "transform.offset", "Shift", offset, "m", Dim::LENGTH, "found from the mesh: from the centre of side A to the centre of side B");
                }
                PeriodicTransform::Rotation { axis, origin, angle } => {
                    me.vec3(ui, "transform.axis", "Axis direction", axis, "", Dim::NONE);
                    me.vec3(ui, "transform.origin", "Axis origin", origin, "m", Dim::LENGTH);
                    me.auto_angle(ui, angle.map(f64::to_radians));
                }
            }
            me.pick(ui, "drive", "Flow drive", p.drive.as_ref().map_or("none", FlowDrive::id), &drives);
            if let Some(d) = &p.drive {
                let (label, unit, dim) = drive_value(d);
                me.num(ui, "drive.value", label, d.value().0, unit, dim);
            }
            if let Some(e) = p.problem() {
                text(ui, "", RichText::new(e).color(crate::preflight::ERR));
            }
        });
        self.side(ui, "side_a", "Side A", &p.side_a, &[taken.clone(), p.side_b.iter().map(|x| (x.clone(), "side B".to_string())).collect()].concat());
        self.side(ui, "side_b", "Side B", &p.side_b, &[taken, p.side_a.iter().map(|x| (x.clone(), "side A".to_string())).collect()].concat());
    }

    /// Mesh interface `name` of region `region`: glued, or a mixing plane with its settings and
    /// the rotating zone whose side turns.
    pub(super) fn interface(&mut self, ui: &mut egui::Ui, region: &str, name: &str) {
        let Some(r) = self.s.regions.by_name(region) else { return };
        let Some(i) = r.interfaces.by_name(name).cloned() else { return };
        let taken = taken(r, name);
        let rotors: Vec<(String, SetupNode)> = r
            .zones
            .iter()
            .filter_map(|z| match &z.model {
                ZoneModel::Rotating(m) => Some((format!("{} ({} rpm)", z.name, super::sig6(m.rpm)), SetupNode::Zone(region.to_string(), z.name.clone()))),
                _ => None,
            })
            .collect();
        let o = |v: &str, l: &str| -> (String, String, Option<String>) { (v.to_string(), l.to_string(), None) };
        let kinds = [o("glued", InterfaceKind::Glued.label()), o("mixing_plane", InterfaceKind::MixingPlane(MixingPlane::default()).label())];
        self.grid(ui, "interface", |me, ui| {
            me.name(ui);
            me.pick(ui, "kind", "Interface type", i.kind.id(), &kinds);
            match i.kind.mixing_plane() {
                None => text(ui, "", RichText::new("The two sides must touch and cover each other; their faces need not match.").weak()),
                Some(m) => {
                    me.bands(ui, m.bands);
                    let averaging: Vec<_> = MixingAveraging::ALL.iter().map(|a| o(a.id(), a.label())).collect();
                    me.pick(ui, "averaging", "Circumferential averaging", m.averaging.id(), &averaging);
                    let upstream = [o("auto", "Automatic (from the inlets)"), o("side_a", "Side A"), o("side_b", "Side B")];
                    me.pick(ui, "upstream", "Upstream side", m.upstream.map_or("auto", |s| s.id()), &upstream);
                    let turns = if rotors.is_empty() {
                        RichText::new("No rotating zone in this region: a mixing plane joins a row that turns to one that stands still. Add a rotating zone round the rotor.").color(crate::preflight::ERR)
                    } else {
                        me.links(ui, "Rotating zone", rotors.clone());
                        RichText::new("The side whose cells lie in the rotating zone turns with it; the other side stands still. The plane averages about that zone's axis, and the run's notes name the side that turns and the one upstream.").weak()
                    };
                    text(ui, "", turns);
                    text(ui, "", RichText::new("Steady runs only: the flow is averaged around the circumference in each band, so the rows' unsteady interaction is left out (a sliding mesh resolves it). Put the plane about midway in the gap between the rows.").weak());
                }
            }
            if let Some(e) = i.problem() {
                text(ui, "", RichText::new(e).color(crate::preflight::ERR));
            }
        });
        self.side(ui, "side_a", "Side A", &i.side_a, &[taken.clone(), i.side_b.iter().map(|x| (x.clone(), "side B".to_string())).collect()].concat());
        self.side(ui, "side_b", "Side B", &i.side_b, &[taken, i.side_a.iter().map(|x| (x.clone(), "side A".to_string())).collect()].concat());
    }

    /// Tick boxes for the surfaces of one side (`key`: "side_a" or "side_b"), as for a
    /// boundary's surfaces; `taken` names what else has a surface.
    fn side(&mut self, ui: &mut egui::Ui, key: &str, title: &str, chosen: &[String], taken: &[(String, String)]) {
        let known = self.s.named_surfaces();
        let mut all = known.clone();
        all.extend(chosen.iter().filter(|c| !known.contains(c)).cloned());
        ui.add_space(4.0);
        let head = format!("{title} surfaces ({} of {})", chosen.len(), all.len());
        let r = egui::CollapsingHeader::new(RichText::new(head).strong()).id_salt(self.id(key)).default_open(true).show(ui, |ui| {
            for x in &all {
                let mut on = chosen.contains(x);
                let missing = !known.contains(x);
                let t = if missing { RichText::new(x).color(crate::preflight::ERR) } else { RichText::new(x) };
                crate::app::in_row(ui, |ui| {
                    let r = ui.checkbox(&mut on, t);
                    let r = if missing { r.on_hover_text("No part has this surface: import the part, or untick it") } else { r };
                    if let Some((_, owner)) = taken.iter().find(|(s, _)| s == x) {
                        ui.weak(format!("also in {owner}"));
                    }
                    if r.changed() {
                        let new: Vec<&String> = all.iter().filter(|y| if *y == x { on } else { chosen.contains(y) }).collect();
                        self.change(key, json!(new));
                    }
                });
            }
        });
        if let Some(t) = fluidcraft_api::glossary::lookup(title) {
            r.header_response.on_hover_text(fluidcraft_api::glossary::tooltip(t));
        }
    }

    /// The bands across a mixing plane's passage, which the mesh decides until a count is typed.
    fn bands(&mut self, ui: &mut egui::Ui, set: Option<u32>) {
        let (key, label) = ("bands", "Bands across the passage");
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(x) = self.num_box(ui, key, label, set.map(f64::from), "", Dim::NONE, 56.0, "auto") {
                self.change(key, json!(x.round().max(0.0)));
            }
            self.auto_or_set(
                ui,
                key,
                set.is_some(),
                "found from the mesh: about one band per face across the passage, and at least 10 so the profile from hub to tip crosses the plane",
            );
        });
        ui.end_row();
    }

    /// "Auto" while the mesh decides a value, or "set by you" with a Reset that hands it back.
    fn auto_or_set(&mut self, ui: &mut egui::Ui, key: &str, set: bool, why: &str) {
        if set {
            ui.colored_label(SET, "set by you").on_hover_text(why);
            if ui.small_button("Reset").on_hover_text("Find it from the mesh again").clicked() {
                self.change(key, Value::Null);
            }
        } else {
            ui.weak("Auto").on_hover_text(why);
        }
    }

    /// A row of three numbers in `unit` that the mesh decides until one is typed (`None`).
    #[allow(clippy::too_many_arguments)]
    fn auto_vec3(&mut self, ui: &mut egui::Ui, key: &str, label: &str, v: Option<[f64; 3]>, unit: &str, dim: Dim, why: &str) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            ui.spacing_mut().item_spacing.x = 3.0;
            for i in 0..3 {
                if let Some(x) = self.bare_box(ui, &format!("{key}.{i}"), label, v.map(|v| v[i]), unit, dim, 56.0, "auto") {
                    let mut n = v.unwrap_or([0.0; 3]);
                    n[i] = x;
                    self.change(key, json!(n));
                }
            }
            crate::app::unit_after(ui, shown_unit(unit, dim));
            self.auto_or_set(ui, key, v.is_some(), why);
        });
        ui.end_row();
    }

    /// The angle of a rotational pair (radians here, degrees in the case), which the mesh
    /// decides until one is typed.
    fn auto_angle(&mut self, ui: &mut egui::Ui, angle: Option<f64>) {
        let (key, label) = ("transform.angle", "Periodic angle");
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(x) = self.num_box(ui, key, label, angle, "°", Dim::ANGLE, 70.0, "auto") {
                self.change(key, json!(x));
            }
            self.auto_or_set(ui, key, angle.is_some(), "found from the mesh: the angle between the centres of the two sides about the axis");
        });
        ui.end_row();
    }
}

/// The `periodic.set` command that sets `key` of pair `name` of region `region` to `new`:
/// `transform` ("translation" or "rotation"), `transform.offset` (three numbers, m, or null for
/// the mesh's), `transform.axis`, `transform.origin`, `transform.angle` (radians, or null for
/// the mesh's), `drive` ("none", "bulk_velocity", "mass_flow", "pressure_drop"), `drive.value`
/// (m/s, kg/s or Pa/m), `side_a` and `side_b` (lists of surfaces).
pub(super) fn pair_edit(s: &Setup, region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let p = s.regions.by_name(region)?.periodic.by_name(name)?;
    let mut j = serde_json::to_value(p).ok()?;
    j.as_object_mut()?.remove("provenance");
    match key {
        "side_a" | "side_b" => j[key] = new,
        "transform" => {
            j["transform"] = match (new.as_str()?, p.is_rotational()) {
                ("translation", true) => json!({"type": "translation"}),
                ("rotation", false) => json!({"type": "rotation", "axis": [0.0, 0.0, 1.0]}),
                _ => return None,
            };
            // a rotational pair takes no drive
            if new.as_str() == Some("rotation") {
                j.as_object_mut()?.remove("drive");
            }
        }
        "transform.angle" => j["transform"]["angle"] = if new.is_null() { Value::Null } else { json!(new.as_f64()?.to_degrees()) },
        "transform.offset" | "transform.axis" | "transform.origin" => {
            let k = key.strip_prefix("transform.")?;
            let rotational = k != "offset";
            if rotational != p.is_rotational() {
                return None;
            }
            j["transform"][k] = new;
        }
        "drive" => match new.as_str()? {
            "none" => {
                j.as_object_mut()?.remove("drive");
            }
            id => {
                // keep the value when the kind stays; else 1 in the new kind's unit
                if p.drive.as_ref().map(FlowDrive::id) == Some(id) {
                    return None;
                }
                let v = 1.0;
                j["drive"] = match id {
                    "bulk_velocity" => json!({"type": id, "velocity": v}),
                    "mass_flow" => json!({"type": id, "mass_flow": v}),
                    "pressure_drop" => json!({"type": id, "per_metre": v}),
                    _ => return None,
                };
            }
        },
        "drive.value" => {
            let field = match p.drive.as_ref()? {
                FlowDrive::BulkVelocity { .. } => "velocity",
                FlowDrive::MassFlow { .. } => "mass_flow",
                FlowDrive::PressureDrop { .. } => "per_metre",
            };
            j["drive"][field] = json!(new.as_f64()?);
        }
        _ => return None,
    }
    Some(("periodic.set", json!({ "region": region, "pair": j })))
}

/// The command that sets `key` of interface `name` of region `region` to `new`: `side_a` and
/// `side_b` (lists of surfaces) with `interface.set`; `kind` ("glued" or "mixing_plane") and a
/// mixing plane's `bands` (a count, or null for the mesh's), `averaging` ("mass" or "area") and
/// `upstream` ("auto", "side_a" or "side_b") with `interface.mixing_plane`.
pub(super) fn interface_edit(s: &Setup, region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let i = s.regions.by_name(region)?.interfaces.by_name(name)?;
    let mixing = |m: Option<MixingPlane>| Some(("interface.mixing_plane", json!({ "region": region, "name": name, "mixing_plane": m })));
    match key {
        "side_a" | "side_b" => {
            let mut j = serde_json::to_value(i).ok()?;
            j.as_object_mut()?.remove("provenance");
            j[key] = new;
            Some(("interface.set", json!({ "region": region, "interface": j })))
        }
        "kind" => match (new.as_str()?, i.kind.is_glued()) {
            ("glued", false) => mixing(None),
            ("mixing_plane", true) => mixing(Some(MixingPlane::default())),
            _ => None,
        },
        "bands" | "averaging" | "upstream" => {
            let mut m = i.kind.mixing_plane()?.clone();
            match key {
                "bands" if new.is_null() => m.bands = None,
                "bands" => m.bands = Some(new.as_f64().filter(|v| v.is_finite() && *v >= 0.0)?.round() as u32),
                "averaging" => m.averaging = *MixingAveraging::ALL.iter().find(|a| Some(a.id()) == new.as_str())?,
                _ => m.upstream = if new.as_str()? == "auto" { None } else { Some(serde_json::from_value(new).ok()?) },
            }
            mixing(Some(m))
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setuptree::SetupNode;
    use fluidcraft_case::periodic::{MeshInterface, PeriodicPair};

    /// A wind tunnel whose y sides are a periodic pair and whose part meets the floor at an
    /// interface (the side walls keep z only).
    fn session() -> fluidcraft_api::Session {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut s = fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let r = &mut s.regions.0[0];
        r.boundaries.0.retain(|b| b.name != "Part surface");
        r.boundaries.0.iter_mut().find(|b| b.name == "Tunnel sides").unwrap().surfaces = vec!["domain/z+".into()];
        r.periodic.add(PeriodicPair::translation("Span", &["domain/y-"], &["domain/y+"]));
        r.interfaces.add(MeshInterface::new("Floor", &["Part/surface"], &["domain/z-"]));
        let mut session = fluidcraft_api::Session::default();
        session.case.setup = s;
        session
    }

    #[test]
    fn pair_and_interface_settings_are_commands_the_api_takes() {
        let mut session = session();
        let r = "Tunnel".to_string();
        let (pair, gap) = (SetupNode::Periodic(r.clone(), "Span".into()), SetupNode::Interface(r.clone(), "Floor".into()));
        let deg = std::f64::consts::PI / 180.0;
        let steps: Vec<(&SetupNode, &str, Value)> = vec![
            (&pair, "transform.offset", json!([0.0, 2.0, 0.0])),
            (&pair, "drive", json!("mass_flow")),
            (&pair, "drive.value", json!(80.0)),
            (&pair, "transform.offset", Value::Null),
            (&pair, "transform", json!("rotation")),
            (&pair, "transform.axis", json!([1.0, 0.0, 0.0])),
            (&pair, "transform.origin", json!([0.0, 0.5, 0.5])),
            (&pair, "transform.angle", json!(30.0 * deg)),
            (&pair, "side_b", json!(["domain/y+", "domain/z+"])),
            (&gap, "side_a", json!([])),
        ];
        for (n, key, v) in steps {
            let before = session.case.setup.clone();
            let (id, p) = crate::setupprops::edit_for(&session.case.setup, n, key, v.clone()).unwrap_or_else(|| panic!("{} has no setting {key}", n.path()));
            fluidcraft_api::execute(&mut session, id, p.clone()).unwrap_or_else(|e| panic!("{}: {key} = {v}: {id} {p}: {}", n.path(), e.message));
            assert_ne!(session.case.setup, before, "{}: {key} = {v} changed nothing", n.path());
        }
        let s = &session.case.setup;
        let p = crate::setuptree::pair(s, &r, "Span").unwrap();
        let PeriodicTransform::Rotation { axis, origin, angle: Some(angle) } = p.transform else { panic!("{:?}", p.transform) };
        assert!(axis == [1.0, 0.0, 0.0] && origin == [0.0, 0.5, 0.5] && (angle - 30.0).abs() < 1e-12, "{:?}", p.transform);
        assert!(p.drive.is_none(), "a rotational pair drops its drive");
        assert!(crate::setuptree::interface(s, &r, "Floor").unwrap().side_a.is_empty());
        // a rotational pair takes no drive, and a translation's offset is not one of its settings
        assert!(pair_edit(s, &r, "Span", "drive.value", json!(1.0)).is_none());
        assert!(pair_edit(s, &r, "Span", "transform.offset", json!([1.0, 0.0, 0.0])).is_none());
        assert!(interface_edit(s, &r, "Floor", "drive", json!("none")).is_none());
        // the tree finds, renames, duplicates and deletes them
        assert_eq!(SetupNode::from_path(s, "regions/Tunnel/periodic/Span"), Some(pair.clone()));
        assert_eq!(SetupNode::from_path(s, "regions/Tunnel/interfaces/Floor/x"), Some(gap.clone()));
        let rename = crate::setuptree::rename_command(s, &pair, "Spanwise").unwrap();
        let crate::tree::Command::Exec(id, p) = rename else { panic!("a command") };
        fluidcraft_api::execute(&mut session, &id, p).unwrap();
        assert!(crate::setuptree::pair(&session.case.setup, &r, "Spanwise").is_some());
        let del = crate::setuptree::delete_command(&session.case.setup, &gap).unwrap();
        let crate::tree::Command::Exec(id, p) = del else { panic!("a command") };
        fluidcraft_api::execute(&mut session, &id, p).unwrap();
        assert!(session.case.setup.regions.0[0].interfaces.is_empty());
    }

    #[test]
    fn pair_and_interface_panels_draw_each_value_once() {
        let mut session = session();
        session.case.setup.regions.0[0].periodic.0[0].drive = Some(FlowDrive::BulkVelocity { velocity: 1.5 });
        let rotational = PeriodicPair {
            name: "Sector".into(),
            transform: PeriodicTransform::Rotation { axis: [0.0, 0.0, 1.0], origin: [0.0; 3], angle: Some(30.0) },
            ..PeriodicPair::translation("Sector", &["Part/surface"], &["domain/x-"])
        };
        session.case.setup.regions.0[0].periodic.add(rotational);
        let c = &session.case;
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 2000.0))), ..Default::default() };
        let nodes: Vec<SetupNode> =
            crate::setuptree::outline(&c.setup).into_iter().map(|(n, _)| n).filter(|n| matches!(n, SetupNode::Periodic(..) | SetupNode::Interface(..))).collect();
        assert_eq!(nodes.len(), 3);
        for n in &nodes {
            for _ in 0..2 {
                let mut asked = None;
                let out = ctx.run_ui(input(), |ui| asked = Some(crate::setupprops::show(ui, c, None, n)));
                out.drop_without_applying_deltas();
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
            }
        }
    }

    #[test]
    fn a_mixing_plane_is_set_from_its_panel_with_commands_the_api_takes() {
        let mut session = session();
        let r = "Tunnel".to_string();
        let rotor = json!({"name": "Rotor", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0], "radius": 0.5, "length": 1.0},
                           "model": {"type": "rotating", "rpm": 1450.0}});
        session.case.setup.regions.0[0].zones.add(serde_json::from_value(rotor).unwrap());
        let gap = SetupNode::Interface(r.clone(), "Floor".into());
        let steps: Vec<(&str, Value)> = vec![
            ("kind", json!("mixing_plane")),
            ("bands", json!(16.0)),
            ("averaging", json!("area")),
            ("upstream", json!("side_b")),
            ("bands", Value::Null),
            ("upstream", json!("auto")),
        ];
        for (key, v) in steps {
            let before = session.case.setup.clone();
            let (id, p) = crate::setupprops::edit_for(&session.case.setup, &gap, key, v.clone()).unwrap_or_else(|| panic!("the interface has no setting {key}"));
            fluidcraft_api::execute(&mut session, id, p.clone()).unwrap_or_else(|e| panic!("{key} = {v}: {id} {p}: {}", e.message));
            assert_ne!(session.case.setup, before, "{key} = {v} changed nothing");
        }
        let s = &session.case.setup;
        let m = crate::setuptree::interface(s, &r, "Floor").unwrap().kind.mixing_plane().cloned().expect("a mixing plane");
        assert_eq!((m.bands, m.averaging, m.upstream), (None, MixingAveraging::Area, None));
        assert!(interface_edit(s, &r, "Floor", "kind", json!("mixing_plane")).is_none(), "it is one already");
        // the panel draws its settings and the rotating zone without asking for anything
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 2000.0))), ..Default::default() };
        for _ in 0..2 {
            let mut asked = None;
            let out = ctx.run_ui(input(), |ui| asked = Some(crate::setupprops::show(ui, &session.case, None, &gap)));
            out.drop_without_applying_deltas();
            let asked = asked.unwrap();
            assert!(asked.commands.is_empty() && asked.errors.is_empty(), "drawing asked for something");
        }
        // glued again, the interface has no mixing-plane settings
        let (id, p) = crate::setupprops::edit_for(&session.case.setup, &gap, "kind", json!("glued")).unwrap();
        fluidcraft_api::execute(&mut session, id, p).unwrap();
        let s = &session.case.setup;
        assert!(crate::setuptree::interface(s, &r, "Floor").unwrap().is_glued());
        assert!(interface_edit(s, &r, "Floor", "bands", json!(12.0)).is_none());
    }

    #[test]
    fn labels_have_glossary_entries() {
        for l in [
            "Interface type",
            "Bands across the passage",
            "Circumferential averaging",
            "Upstream side",
            "Rotating zone",
            "Mixing plane",
            "Periodic type",
            "Shift",
            "Axis direction",
            "Axis origin",
            "Periodic angle",
            "Flow drive",
            "Bulk velocity",
            "Mass flow",
            "Pressure drop",
            "Side A",
            "Side B",
            "Periodic pair",
            "Mesh interface",
        ] {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
    }
}
