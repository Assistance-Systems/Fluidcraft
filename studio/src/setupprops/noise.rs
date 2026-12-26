// SPDX-License-Identifier: AGPL-3.0-or-later
//! The properties of far-field noise: how it is computed (FW-H or Curle, the highest frequency of
//! interest, the recording and the spectra), a source surface (walls, or a permeable sphere,
//! cylinder or box) and a receiver (a point, a line, an arc or a sphere of microphones). Every
//! change is an `acoustics.set`, `acoustics.source` or `acoustics.receiver` ([`edit`]), so it
//! can be undone and an agent can make the same change. The far field itself (computing it, the
//! levels and the spectrum plot) is [`crate::acoustics`].

use super::Panel;
use crate::setuptree::SetupNode;
use eframe::egui;
use fluidcraft_case::acoustics::{AcousticMethod, ReceiverShape, SourceShape};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::units::Dim;
use serde_json::{json, Map, Value};

/// The command that sets `key` of a far-field noise node to `new` (SI units; angles in radians).
///
/// Keys: the settings' `method`, `max_frequency` (null: not set), `start`, `blocks`, `skip` and
/// `off`; a source's `type` (walls, sphere, cylinder, box) and its shape's fields (`surfaces`,
/// `center`, `radius`, `base`, `axis`, `caps`, `min`, `max`); a receiver's `type` (point, line,
/// arc, sphere) and its shape's fields (`position`, `from`, `to`, `count`, `center`, `normal`,
/// `start`, `radius`, `from_deg`, `to_deg`).
pub(super) fn edit(s: &Setup, node: &SetupNode, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let a = s.acoustics.as_ref()?;
    match node {
        SetupNode::Acoustics => {
            let mut set = Map::new();
            match key {
                "method" | "max_frequency" | "start" => {
                    set.insert(key.into(), new);
                }
                "blocks" => {
                    set.insert("spectrum".into(), json!({"blocks": new.as_f64()?.round().max(1.0) as u32}));
                }
                "skip" => {
                    set.insert("spectrum".into(), json!({ "skip": new }));
                }
                "off" => return Some(("acoustics.set", json!({"acoustics": null}))),
                _ => return None,
            }
            Some(("acoustics.set", json!({ "acoustics": set })))
        }
        SetupNode::AcousticSource(n) => {
            let src = a.sources.iter().find(|x| &x.name == n)?;
            let shape = match key {
                "type" => new_source(s, &src.shape, new.as_str()?)?,
                _ => {
                    let mut j = serde_json::to_value(&src.shape).ok()?;
                    j.get(key)?;
                    j[key] = new;
                    j
                }
            };
            Some(("acoustics.source", json!({"name": n, "source": shape})))
        }
        SetupNode::Receiver(n) => {
            let r = a.receivers.iter().find(|x| &x.name == n)?;
            let shape = match key {
                "type" => new_receiver(&r.shape, new.as_str()?)?,
                _ => {
                    let mut j = serde_json::to_value(&r.shape).ok()?;
                    j.get(key)?;
                    j[key] = match key {
                        "count" => json!(new.as_f64()?.round().max(1.0) as usize),
                        "from_deg" | "to_deg" => json!(new.as_f64()?.to_degrees()),
                        _ => new,
                    };
                    j
                }
            };
            Some(("acoustics.receiver", json!({"name": n, "receiver": shape})))
        }
        _ => None,
    }
}

/// The centre and size of a source shape (the origin and 1 m for walls).
fn source_place(shape: &SourceShape) -> ([f64; 3], f64) {
    match shape {
        SourceShape::Walls { .. } => ([0.0; 3], 1.0),
        SourceShape::Sphere { center, radius } => (*center, *radius),
        SourceShape::Cylinder { base, axis, radius, .. } => (std::array::from_fn(|i| base[i] + 0.5 * axis[i]), *radius),
        SourceShape::Box { min, max } => (std::array::from_fn(|i| 0.5 * (min[i] + max[i])), shape.size().unwrap_or(1.0)),
    }
}

/// A source of kind `kind` in place of `old`, where it was and as big.
fn new_source(s: &Setup, old: &SourceShape, kind: &str) -> Option<Value> {
    let (c, r) = source_place(old);
    Some(match kind {
        "walls" => json!({"type": "walls", "surfaces": s.parts.iter().map(|p| format!("{}/*", p.name)).collect::<Vec<_>>()}),
        "sphere" => json!({"type": "sphere", "center": c, "radius": r}),
        "cylinder" => json!({"type": "cylinder", "base": [c[0] - r, c[1], c[2]], "axis": [2.0 * r, 0.0, 0.0], "radius": r, "caps": true}),
        "box" => json!({"type": "box", "min": c.map(|x| x - r), "max": c.map(|x| x + r)}),
        _ => return None,
    })
}

/// A receiver of kind `kind` in place of `old`: round the same centre, as far out.
fn new_receiver(old: &ReceiverShape, kind: &str) -> Option<Value> {
    let (c, r) = match old {
        ReceiverShape::Point { position } => (*position, 1.0),
        ReceiverShape::Line { from, to, .. } => {
            let d: [f64; 3] = std::array::from_fn(|i| to[i] - from[i]);
            (std::array::from_fn(|i| 0.5 * (from[i] + to[i])), 0.5 * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt())
        }
        ReceiverShape::Arc { center, radius, .. } | ReceiverShape::Sphere { center, radius, .. } => (*center, *radius),
    };
    let r = if r > 0.0 { r } else { 1.0 };
    Some(match kind {
        "point" => json!({"type": "point", "position": [c[0], c[1], c[2] + r]}),
        "line" => json!({"type": "line", "from": [c[0] - r, c[1], c[2]], "to": [c[0] + r, c[1], c[2]], "count": 11}),
        "arc" => json!({"type": "arc", "center": c, "normal": [0.0, -1.0, 0.0], "start": [1.0, 0.0, 0.0], "radius": r, "from_deg": 0.0, "to_deg": 350.0, "count": 36}),
        "sphere" => json!({"type": "sphere", "center": c, "radius": r, "count": 100}),
        _ => return None,
    })
}

fn options(v: &[(&str, &str)]) -> Vec<(String, String, Option<String>)> {
    v.iter().map(|(k, l)| (k.to_string(), l.to_string(), None)).collect()
}

impl Panel<'_> {
    /// How the far-field noise is computed, recorded and turned into spectra; the far field's
    /// fluid.
    pub(super) fn acoustics(&mut self, ui: &mut egui::Ui) {
        let Some(a) = self.s.acoustics.clone() else { return };
        self.grid(ui, "acoustics", |me, ui| {
            let cur = match a.method {
                AcousticMethod::Fwh => "fwh",
                AcousticMethod::Curle => "curle",
            };
            me.pick(ui, "method", "Acoustic method", cur, &options(&[("fwh", AcousticMethod::Fwh.label()), ("curle", AcousticMethod::Curle.label())]));
            crate::app::field(ui, "Highest frequency of interest");
            crate::app::in_row(ui, |ui| {
                if let Some(v) = me.num_box(ui, "max_frequency", "Highest frequency of interest", a.max_frequency, "Hz", Dim::FREQUENCY, 90.0, "not set") {
                    me.change("max_frequency", json!(v));
                }
                ui.weak("Hz");
                if a.max_frequency.is_some() && ui.small_button("Clear").on_hover_text("No highest frequency: nothing is checked against one").clicked() {
                    me.change("max_frequency", Value::Null);
                }
            });
            ui.end_row();
            me.values(ui, "acoustics", Some(&["sample_every"]));
            me.num(ui, "start", "Start recording at", a.start, "s", Dim::TIME);
            me.num(ui, "blocks", "Spectrum blocks", a.spectrum.blocks as f64, "", Dim::NONE);
            me.num(ui, "skip", "Leave out the first", a.spectrum.skip, "s", Dim::TIME);
            let sources = a.sources.iter().map(|x| (x.name.clone(), SetupNode::AcousticSource(x.name.clone()))).collect();
            me.links(ui, "Source surfaces", sources);
            let receivers = a.receivers.iter().map(|x| (x.name.clone(), SetupNode::Receiver(x.name.clone()))).collect();
            me.links(ui, "Receivers", receivers);
        });
        ui.add_space(6.0);
        ui.strong("The far field");
        self.grid(ui, "medium", |me, ui| me.values(ui, "acoustics", Some(&["speed_of_sound", "density", "reference_pressure", "mean_flow"])));
        ui.add_space(4.0);
        ui.weak(match a.method {
            AcousticMethod::Fwh => "A transient finite-volume run records the source surfaces; the far field is computed from that record (below), also while the run goes on. Spectra: Welch's method with a Hann window, half-overlapping blocks.",
            AcousticMethod::Curle => "Curle's compact dipole: the walls' total force, sent out from one point. Right only while the part is much smaller than the wavelength (the advisor checks it against the highest frequency of interest).",
        });
    }

    /// A source surface: its kind and shape, its panels, and its walls.
    pub(super) fn acoustic_source(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(src) = self.s.acoustics.as_ref().and_then(|a| a.sources.iter().find(|x| x.name == name)).cloned() else { return };
        let vnode = self.path.clone();
        self.grid(ui, "source", |me, ui| {
            let cur = match src.shape {
                SourceShape::Walls { .. } => "walls",
                SourceShape::Sphere { .. } => "sphere",
                SourceShape::Cylinder { .. } => "cylinder",
                SourceShape::Box { .. } => "box",
            };
            let kinds = options(&[("walls", "Walls (the part's surfaces)"), ("sphere", "Permeable sphere"), ("cylinder", "Permeable cylinder"), ("box", "Permeable box")]);
            me.pick(ui, "type", "Source surface", cur, &kinds);
            match &src.shape {
                SourceShape::Walls { .. } => {}
                SourceShape::Sphere { center, radius } => {
                    me.vec3(ui, "center", "Centre", *center, "m", Dim::LENGTH);
                    me.num(ui, "radius", "Radius", *radius, "m", Dim::LENGTH);
                }
                SourceShape::Cylinder { base, axis, radius, caps } => {
                    me.vec3(ui, "base", "Base point", *base, "m", Dim::LENGTH);
                    me.vec3(ui, "axis", "Axis (its length)", *axis, "m", Dim::LENGTH);
                    me.num(ui, "radius", "Radius", *radius, "m", Dim::LENGTH);
                    me.check(ui, "caps", "End caps", *caps, None);
                }
                SourceShape::Box { min, max } => {
                    me.vec3(ui, "min", "Min corner", *min, "m", Dim::LENGTH);
                    me.vec3(ui, "max", "Max corner", *max, "m", Dim::LENGTH);
                }
            }
            me.values(ui, &vnode, Some(&["panel_size"]));
        });
        if let SourceShape::Walls { surfaces } = &src.shape {
            self.wall_surfaces(ui, surfaces);
        }
        ui.add_space(4.0);
        ui.weak(if src.shape.permeable() {
            "The flow's density, velocity and pressure on this closed surface carry the sound of everything inside it, the wake's turbulence included. Keep it in fine cells: they set the highest frequency it hears (20 cells a wavelength). Where the wake crosses it, its eddies sound as false noise: put it far enough downstream."
        } else {
            "The pressure on these walls makes the loading noise (and the thickness noise, when they move). The sound of the turbulence off the walls is left out: a permeable surface round the wake hears it."
        });
    }

    /// Tick boxes for the walls a source covers: every surface of a part ("<part>/*") or one, and those of the imported
    /// meshes.
    fn wall_surfaces(&mut self, ui: &mut egui::Ui, chosen: &[String]) {
        let mut all: Vec<(String, String)> = vec![];
        for p in self.s.parts.iter() {
            all.push((format!("{}/*", p.name), format!("{}: every surface", p.name)));
            if p.surfaces.len() > 1 {
                all.extend(p.surfaces.iter().map(|x| (format!("{}/{x}", p.name), format!("{}/{x}", p.name))));
            }
        }
        let of_the_parts = self.s.surfaces();
        all.extend(self.s.mesh_surfaces.iter().filter(|x| !of_the_parts.contains(x)).map(|x| (x.clone(), format!("{x} (imported mesh)"))));
        for c in chosen {
            if !all.iter().any(|(v, _)| v == c) {
                all.push((c.clone(), format!("{c} (no part has it)")));
            }
        }
        ui.add_space(4.0);
        ui.strong("Walls");
        for (v, l) in &all {
            let mut on = chosen.contains(v);
            if ui.checkbox(&mut on, l.as_str()).changed() {
                let new: Vec<&String> = all.iter().map(|(x, _)| x).filter(|x| if *x == v { on } else { chosen.contains(x) }).collect();
                self.change("surfaces", json!(new));
            }
        }
    }

    /// A receiver: its kind and where its microphones are.
    pub(super) fn receiver(&mut self, ui: &mut egui::Ui, name: &str) {
        let Some(r) = self.s.acoustics.as_ref().and_then(|a| a.receivers.iter().find(|x| x.name == name)).cloned() else { return };
        self.grid(ui, "receiver", |me, ui| {
            let cur = match r.shape {
                ReceiverShape::Point { .. } => "point",
                ReceiverShape::Line { .. } => "line",
                ReceiverShape::Arc { .. } => "arc",
                ReceiverShape::Sphere { .. } => "sphere",
            };
            let kinds = options(&[("point", "One microphone"), ("line", "Line of microphones"), ("arc", "Directivity arc"), ("sphere", "Sphere of microphones")]);
            me.pick(ui, "type", "Receiver", cur, &kinds);
            match &r.shape {
                ReceiverShape::Point { position } => me.vec3(ui, "position", "Position", *position, "m", Dim::LENGTH),
                ReceiverShape::Line { from, to, count } => {
                    me.vec3(ui, "from", "From", *from, "m", Dim::LENGTH);
                    me.vec3(ui, "to", "To", *to, "m", Dim::LENGTH);
                    me.num(ui, "count", "Microphones", *count as f64, "", Dim::NONE);
                }
                ReceiverShape::Arc { center, normal, start, radius, from_deg, to_deg, count } => {
                    me.vec3(ui, "center", "Centre", *center, "m", Dim::LENGTH);
                    me.vec3(ui, "normal", "Normal", *normal, "", Dim::NONE);
                    me.vec3(ui, "start", "Start direction", *start, "", Dim::NONE);
                    me.num(ui, "radius", "Radius", *radius, "m", Dim::LENGTH);
                    me.num(ui, "from_deg", "From angle", from_deg.to_radians(), "°", Dim::ANGLE);
                    me.num(ui, "to_deg", "To angle", to_deg.to_radians(), "°", Dim::ANGLE);
                    me.num(ui, "count", "Microphones", *count as f64, "", Dim::NONE);
                }
                ReceiverShape::Sphere { center, radius, count } => {
                    me.vec3(ui, "center", "Centre", *center, "m", Dim::LENGTH);
                    me.num(ui, "radius", "Radius", *radius, "m", Dim::LENGTH);
                    me.num(ui, "count", "Microphones", *count as f64, "", Dim::NONE);
                }
            }
        });
        ui.add_space(4.0);
        ui.weak("The far field is computed at every microphone from the run's record, so receivers can be added or moved after the run. With a stream (a wind tunnel), the microphones keep their place relative to the part.");
    }
}

#[cfg(test)]
mod tests {
    use super::super::{edit_for, show};
    use crate::setuptree::{noise::outline, SetupNode};
    use eframe::egui;
    use fluidcraft_api::{execute, Session};
    use serde_json::{json, Value};

    /// A wind tunnel with far-field noise: its walls, a permeable sphere, an arc and a microphone.
    fn noisy() -> Session {
        let mut s = Session::default();
        for (id, p) in [
            ("acoustics.set", json!({"acoustics": {"max_frequency": 1000.0}})),
            ("acoustics.source", json!({"name": "Walls", "source": {"type": "walls", "surfaces": ["Part/*"]}})),
            ("acoustics.source", json!({"name": "Sphere", "source": {"type": "sphere", "center": [0.0, 0.0, 0.0], "radius": 1.0}})),
            (
                "acoustics.receiver",
                json!({"name": "Arc", "receiver": {"type": "arc", "center": [0.0, 0.0, 0.0], "normal": [0.0, -1.0, 0.0], "start": [1.0, 0.0, 0.0], "radius": 10.0, "from_deg": 0.0, "to_deg": 180.0, "count": 19}}),
            ),
            ("acoustics.receiver", json!({"name": "Mic", "receiver": {"type": "point", "position": [0.0, 0.0, 10.0]}})),
        ] {
            execute(&mut s, id, p).unwrap();
        }
        s
    }

    /// Every far-field noise setting the panels offer is a command the API takes, and it changes
    /// the case.
    #[test]
    fn every_far_field_noise_setting_is_a_command() {
        let mut s = noisy();
        let settings = |n: &SetupNode| -> Vec<(&'static str, Value)> {
            match n {
                SetupNode::Acoustics => vec![
                    ("method", json!("curle")),
                    ("max_frequency", json!(800.0)),
                    ("start", json!(0.05)),
                    ("blocks", json!(4.0)),
                    ("skip", json!(0.01)),
                    ("max_frequency", Value::Null),
                ],
                SetupNode::AcousticSource(x) if x == "Walls" => vec![("surfaces", json!(["Part/surface"])), ("type", json!("box"))],
                SetupNode::AcousticSource(_) => {
                    vec![("radius", json!(1.5)), ("center", json!([0.5, 0.0, 0.0])), ("type", json!("cylinder")), ("caps", json!(false)), ("type", json!("walls"))]
                }
                SetupNode::Receiver(_) => vec![
                    ("type", json!("arc")),
                    ("radius", json!(20.0)),
                    ("count", json!(12.0)),
                    ("from_deg", json!(0.5)),
                    ("type", json!("sphere")),
                    ("type", json!("line")),
                    ("type", json!("point")),
                    ("position", json!([1.0, 2.0, 3.0])),
                ],
                _ => vec![],
            }
        };
        let nodes: Vec<SetupNode> = outline(&s.case.setup).into_iter().map(|(n, _)| n).collect();
        assert_eq!(nodes.len(), 5);
        let mut ran = 0;
        for n in &nodes {
            for (key, v) in settings(n) {
                let before = s.case.setup.clone();
                let (id, p) = edit_for(&s.case.setup, n, key, v.clone()).unwrap_or_else(|| panic!("{} has no setting {key}", n.path()));
                execute(&mut s, id, p.clone()).unwrap_or_else(|e| panic!("{}: {key} = {v}: {id} {p}: {}", n.path(), e.message));
                assert_ne!(s.case.setup, before, "{}: {key} = {v} changed nothing", n.path());
                ran += 1;
            }
        }
        assert!(ran >= 20, "{ran}");
        let a = s.case.setup.acoustics.as_ref().unwrap();
        assert_eq!((a.max_frequency, a.spectrum.blocks, a.sources.len(), a.receivers.len()), (None, 4, 2, 2));
        // the angle is typed in degrees and kept in degrees
        let arc = SetupNode::Receiver("Arc".into());
        execute(&mut s, "acoustics.receiver", json!({"name": "Arc", "receiver": {"type": "arc", "center": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0], "start": [1.0, 0.0, 0.0], "radius": 5.0, "from_deg": 0.0, "to_deg": 90.0, "count": 4}})).unwrap();
        let (id, p) = edit_for(&s.case.setup, &arc, "to_deg", json!(std::f64::consts::PI)).unwrap();
        assert_eq!(p["receiver"]["to_deg"], 180.0, "{id} {p}");
        assert!(edit_for(&s.case.setup, &arc, "colour", json!(1)).is_none());
        // switching it off
        let (id, p) = edit_for(&s.case.setup, &SetupNode::Acoustics, "off", Value::Null).unwrap();
        execute(&mut s, id, p).unwrap();
        assert!(s.case.setup.acoustics.is_none());
    }

    /// The panels draw, and ask for nothing until something is changed.
    #[test]
    fn far_field_noise_panels_draw() {
        let s = noisy();
        crate::setupprops::tests::nothing_is_cut_off(&s.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        for (n, _) in outline(&s.case.setup) {
            for _ in 0..2 {
                let mut asked = None;
                let out = ctx.run_ui(input(), |ui| {
                    asked = Some(show(ui, &s.case, None, &n));
                    if n == SetupNode::Acoustics {
                        // no run yet: the far field says how to get one
                        crate::acoustics::results(ui, &s);
                    }
                });
                out.drop_without_applying_deltas();
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
            }
        }
    }
}
