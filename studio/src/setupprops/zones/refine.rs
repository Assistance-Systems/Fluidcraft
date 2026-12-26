// SPDX-License-Identifier: AGPL-3.0-or-later
//! A physics zone's "Refine the mesh here": whether the automated mesh makes finer cells in the
//! zone's shape, automatically by its model, not at all, or to a cell size of your own; a
//! `zone.set` like the zone's other settings. The mesh lists the refinement greyed under its
//! refinement zones as "from physics zone <name>".

use super::super::Panel;
use crate::quantity::{Num, Range};
use eframe::egui;
use fluidcraft::case::{MeshKind, PolySource};
use fluidcraft_api::automesh::length;
use fluidcraft_case::setup::ZoneRefine;
use fluidcraft_case::units::Dim;
use fluidcraft_case::zones::PhysicsZone;
use serde_json::{json, Value};

/// The cell size a zone starts from when you give it one: what Auto gives a zone of its model
/// (an eighth of the base size where Auto gives none) for base size `base`, else a quarter of
/// the zone's thinnest extent.
pub(super) fn start_size(z: &PhysicsZone, base: Option<f64>) -> f64 {
    let share = ZoneRefine::auto_rule(&z.model).0.unwrap_or(0.125);
    match base {
        Some(b) => share * b,
        None => {
            let (lo, hi) = z.shape.bounds();
            ((0..3).map(|a| hi[a] - lo[a]).fold(f64::INFINITY, f64::min) / 4.0).max(1e-3)
        }
    }
}

/// Set the `refine` of zone JSON `j` for row `key`: "refine" to "auto" (left out, as a case file
/// has it), "off" or {"size": m}; "refine.size" to a size in metres. `None` for another key or a
/// value it cannot take.
pub(super) fn edit(j: &mut Value, key: &str, new: Value) -> Option<()> {
    let r: ZoneRefine = match key {
        "refine" => serde_json::from_value(new).ok()?,
        "refine.size" => ZoneRefine::Size(new.as_f64()?),
        _ => return None,
    };
    let o = j.as_object_mut()?;
    if r.is_auto() {
        o.remove("refine");
    } else {
        o.insert("refine".into(), serde_json::to_value(r).ok()?);
    }
    Some(())
}

impl Panel<'_> {
    /// Whether the solver's mesh is an automated one, the kind a physics zone refines.
    fn meshed_automatically(&self) -> bool {
        matches!(self.c.meshes.by_name(&self.c.solver.mesh).map(|m| &m.kind), Some(MeshKind::Polyhedral { source: PolySource::Automated { .. } }))
    }

    /// The base size of the solver's automated mesh, m: yours, else what its fidelity makes of the
    /// part's largest extent, as the mesh works it out; `None` before there is a part.
    fn mesh_base(&self) -> Option<f64> {
        match self.c.meshes.by_name(&self.c.solver.mesh).map(|m| &m.kind) {
            Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, .. } }) if *base_size > 0.0 => Some(*base_size),
            Some(MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } }) => self.size.map(|s| controls.level.base_size(s[0].max(s[1]).max(s[2]))),
            _ => None,
        }
    }

    /// The row "Refine the mesh here" of zone `z`: Auto (with what its model gives), Off, or a
    /// cell size of its own.
    pub(super) fn refine_row(&mut self, ui: &mut egui::Ui, z: &PhysicsZone) {
        let base = self.mesh_base();
        let (share, why) = ZoneRefine::auto_rule(&z.model);
        let automated = self.meshed_automatically();
        crate::app::field(ui, "Refine the mesh here");
        crate::app::in_row(ui, |ui| {
            let now = match z.refine {
                ZoneRefine::Auto => "auto",
                ZoneRefine::Off => "off",
                ZoneRefine::Size(_) => "size",
            };
            let auto_tip = format!("FluidCraft chooses by what the zone does: {why}");
            for (word, label, tip) in [("auto", "Auto", auto_tip.as_str()), ("off", "Off", "No finer cells than the mesh makes there anyway"), ("size", "Cell size", "Cells of at most a size of your own inside the zone")] {
                if ui.selectable_label(now == word, label).on_hover_text(tip).clicked() && now != word {
                    let v = match word {
                        "size" => json!({"size": start_size(z, base)}),
                        w => json!(w),
                    };
                    self.change("refine", v);
                }
            }
            match z.refine {
                ZoneRefine::Size(h) => {
                    let o = Num::new(self.id("refine.size"), Some(h), "mm", Dim::LENGTH).range(Range::above_to(0.0, 1e4)).width(70.0).drag(0.0).show(ui);
                    if let Some(v) = self.typed("Refine the mesh here", o) {
                        self.change("refine.size", json!(v));
                    }
                }
                ZoneRefine::Auto => {
                    let rule = why.split(':').next().unwrap_or(why);
                    let text = match (share, base) {
                        (Some(s), Some(b)) => format!("cells of {} ({rule})", length(s * b)),
                        _ => rule.to_string(),
                    };
                    ui.weak(text).on_hover_text(why);
                }
                ZoneRefine::Off => {}
            }
            if !automated && !matches!(z.refine, ZoneRefine::Off) {
                ui.weak("(for an automated mesh)").on_hover_text("The solver's mesh is not an automated mesh: the zone refines an automated mesh once the solver uses one");
            }
        });
        ui.end_row();
    }
}

#[cfg(test)]
mod tests {
    use super::super::zone_edit;
    use super::*;

    #[test]
    fn refine_the_mesh_here_is_a_zone_set_of_the_zone() {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut s = fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let r = s.regions.0[0].name.clone();
        let disk = json!({"name": "Prop", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.5, "length": 0.08}, "model": {"type": "actuator_disk", "thrust": 10.0, "torque": 1.0}});
        let z: PhysicsZone = serde_json::from_value(disk).unwrap();
        // an eighth of the base size, else a quarter of the disk's thickness
        assert_eq!((start_size(&z, Some(0.4)), start_size(&z, None)), (0.05, 0.02));
        s.regions.0[0].zones.add(z);
        for (key, v, want) in [("refine", json!("off"), json!("off")), ("refine", json!({"size": 0.02}), json!({"size": 0.02})), ("refine.size", json!(0.01), json!({"size": 0.01}))] {
            let (id, p) = zone_edit(&s, &r, "Prop", key, v).unwrap();
            assert_eq!((id, &p["zone"]["refine"]), ("zone.set", &want), "{key}");
            let e: fluidcraft_case::setup::SetupEdit = serde_json::from_value(json!({"command": id, "region": r, "zone": p["zone"]})).unwrap();
            s.apply(e).unwrap();
        }
        assert_eq!(s.regions.0[0].zones.by_name("Prop").unwrap().refine, ZoneRefine::Size(0.01));
        // back to automatic, which the zone leaves out; a word it does not know changes nothing
        let (_, p) = zone_edit(&s, &r, "Prop", "refine", json!("auto")).unwrap();
        assert!(p["zone"].get("refine").is_none(), "{p}");
        assert!(zone_edit(&s, &r, "Prop", "refine", json!("sometimes")).is_none());
    }
}
