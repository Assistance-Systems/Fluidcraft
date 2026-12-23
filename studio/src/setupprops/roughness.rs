// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wall roughness in the boundary panel: smooth, an equivalent sand-grain height (Nikuradse's
//! sand or Colebrook's gradual transition with its roughness constant), or the roughness length
//! z₀ of the ground under a wind. Every change is the `boundary.roughness` command. The labels
//! are glossary terms, so their tooltips carry the STAR-CCM+ and Fluent names ("Wall Surface
//! Specification: Rough", "Roughness Height", "Roughness Constant").

use super::{text, Panel};
use eframe::egui::{self, RichText};
use fluidcraft_case::roughness::WallRoughness;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Setup};
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// A new sand-grain height, m: a freshly painted surface (new ship paint, Schultz 2007).
const NEW_SAND_GRAIN: f64 = 30e-6;
/// A new roughness length without a wind in the region, m: open flat land.
const NEW_ROUGHNESS_LENGTH: f64 = 0.03;

/// The choices of the roughness drop-down, as (value, label, why it cannot be picked).
fn choices() -> Vec<(String, String, Option<String>)> {
    [
        ("smooth", "Smooth"),
        ("sand_grain", "Sand-grain height"),
        ("colebrook", "Sand-grain height, gradual (Colebrook)"),
        (
            "roughness_length",
            "Roughness length z₀ (ground under a wind)",
        ),
    ]
    .map(|(v, l)| (v.to_string(), l.to_string(), None))
    .to_vec()
}

/// What the choice means, with typical values, in plain words.
fn help(r: Option<WallRoughness>) -> &'static str {
    match r {
        None => "A smooth wall: friction from the viscous layer only. Make it rough where the bumps of the surface stick out of that layer (paint at full scale, rusty or cast metal, concrete, the ground under a wind).",
        Some(WallRoughness::SandGrain { .. }) => "The height of sand grains that would give the same friction (Nikuradse): new ship paint 0.03 mm, commercial steel 0.045 mm, galvanised iron 0.15 mm, concrete 0.3–3 mm. No effect while the grains hide in the viscous layer (k_s+ below 2.25); fully rough above 90.",
        Some(WallRoughness::Colebrook { .. }) => "Sand-grain height with Colebrook's gradual transition, as commercial pipes and paints behave: rough a little already at low k_s+. The roughness constant C_s shapes the transition (Fluent's \"Roughness Constant\"); left empty, 0.26 gives Nikuradse's fully rough limit.",
        Some(WallRoughness::RoughnessLength { .. }) => "The ground under a wind, by its aerodynamic roughness length: open sea 0.0002 m, open flat land 0.03 m, farmland 0.1 m, suburbs 0.5–1 m, city centres 1–2 m. Give it the wind profile's own z₀ so the wind keeps its profile; it holds at any first-cell height.",
    }
}

impl Panel<'_> {
    /// A no-slip wall's roughness (and any boundary's that has one, so it can be taken off).
    pub(super) fn wall_roughness(&mut self, ui: &mut egui::Ui, b: &Boundary) {
        if !matches!(b.kind, BoundaryKind::Wall { slip: false }) && b.roughness.is_none() {
            return;
        }
        let current = b.roughness.map_or("smooth", |r| r.id());
        self.pick(ui, "roughness", "Wall roughness", current, &choices());
        match b.roughness {
            Some(WallRoughness::SandGrain { height }) => self.num(
                ui,
                "roughness.height",
                "Sand-grain height",
                height,
                "mm",
                Dim::LENGTH,
            ),
            Some(WallRoughness::Colebrook { height, constant }) => {
                self.num(
                    ui,
                    "roughness.height",
                    "Sand-grain height",
                    height,
                    "mm",
                    Dim::LENGTH,
                );
                crate::app::field(ui, "Roughness constant");
                crate::app::in_row(ui, |ui| {
                    if let Some(v) = self.num_box(
                        ui,
                        "roughness.constant",
                        "Roughness constant",
                        constant,
                        "",
                        Dim::NONE,
                        90.0,
                        "0.26 (automatic)",
                    ) {
                        self.change("roughness.constant", json!(v));
                    }
                });
                ui.end_row();
            }
            Some(WallRoughness::RoughnessLength { length }) => self.num(
                ui,
                "roughness.length",
                "Roughness length",
                length,
                "m",
                Dim::LENGTH,
            ),
            None => {}
        }
        text(ui, "", RichText::new(help(b.roughness)).weak());
    }
}

/// The `boundary.roughness` command that sets `key` of boundary `name`'s roughness: `roughness`
/// ("smooth", "sand_grain", "colebrook" or "roughness_length") or `roughness.<setting>`
/// (`height`, `constant`, `length`). A new kind keeps the size it can (a sand-grain height from
/// a roughness length is k_s ≈ 32.6 z₀); a new roughness length is the region's wind's own.
pub(super) fn roughness_edit(
    s: &Setup,
    region: &str,
    name: &str,
    key: &str,
    new: Value,
) -> Option<(&'static str, Value)> {
    let reg = s.regions.by_name(region)?;
    let cur = reg.boundaries.by_name(name)?.roughness;
    let height = cur.map_or(NEW_SAND_GRAIN, |r| r.sand_grain_height());
    let roughness = match key {
        "roughness" => match new.as_str()? {
            "smooth" => None,
            "sand_grain" => Some(WallRoughness::sand_grain(height)),
            "colebrook" => Some(WallRoughness::Colebrook {
                height,
                constant: None,
            }),
            "roughness_length" => {
                let wind = reg
                    .boundaries
                    .iter()
                    .find_map(|b| b.wind.map(|w| w.roughness_length));
                Some(WallRoughness::roughness_length(
                    wind.or(cur.map(|r| r.length()))
                        .unwrap_or(NEW_ROUGHNESS_LENGTH),
                ))
            }
            _ => return None,
        },
        "roughness.height" => match cur? {
            WallRoughness::SandGrain { .. } => Some(WallRoughness::sand_grain(new.as_f64()?)),
            WallRoughness::Colebrook { constant, .. } => Some(WallRoughness::Colebrook {
                height: new.as_f64()?,
                constant,
            }),
            WallRoughness::RoughnessLength { .. } => return None,
        },
        "roughness.constant" => match cur? {
            WallRoughness::Colebrook { height, .. } => Some(WallRoughness::Colebrook {
                height,
                constant: new.as_f64(),
            }),
            _ => return None,
        },
        "roughness.length" => match cur? {
            WallRoughness::RoughnessLength { .. } => {
                Some(WallRoughness::roughness_length(new.as_f64()?))
            }
            _ => return None,
        },
        _ => return None,
    };
    Some((
        "boundary.roughness",
        json!({ "region": region, "name": name, "roughness": roughness }),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::roughness::sand_grain_from_length;
    use fluidcraft_case::setup::SetupEdit;

    fn tunnel() -> (Setup, String) {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let s = fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let r = s.regions.0[0].name.clone();
        (s, r)
    }

    /// Run the command `edit` makes of the setup as it is.
    fn run(s: &mut Setup, edit: impl FnOnce(&Setup) -> Option<(&'static str, Value)>) {
        let (id, mut p) = edit(s).unwrap();
        p["command"] = json!(id);
        let e: SetupEdit = serde_json::from_value(p).unwrap();
        s.apply(e).unwrap();
    }

    fn rough(s: &Setup, r: &str, b: &str) -> Option<WallRoughness> {
        s.regions
            .by_name(r)
            .unwrap()
            .boundaries
            .by_name(b)
            .unwrap()
            .roughness
    }

    #[test]
    fn a_wall_gets_rough_and_smooth_again_through_boundary_roughness() {
        let (mut s, r) = tunnel();
        let wall = "Part surface";
        run(&mut s, |s| {
            roughness_edit(s, &r, wall, "roughness", json!("sand_grain"))
        });
        assert_eq!(
            rough(&s, &r, wall),
            Some(WallRoughness::sand_grain(NEW_SAND_GRAIN))
        );
        run(&mut s, |s| {
            roughness_edit(s, &r, wall, "roughness.height", json!(1e-4))
        });
        // Colebrook keeps the height, its constant automatic until typed
        run(&mut s, |s| {
            roughness_edit(s, &r, wall, "roughness", json!("colebrook"))
        });
        assert_eq!(
            rough(&s, &r, wall),
            Some(WallRoughness::Colebrook {
                height: 1e-4,
                constant: None
            })
        );
        run(&mut s, |s| {
            roughness_edit(s, &r, wall, "roughness.constant", json!(0.5))
        });
        assert_eq!(
            rough(&s, &r, wall),
            Some(WallRoughness::Colebrook {
                height: 1e-4,
                constant: Some(0.5)
            })
        );
        run(&mut s, |s| {
            roughness_edit(s, &r, wall, "roughness.constant", Value::Null)
        });
        assert_eq!(
            rough(&s, &r, wall),
            Some(WallRoughness::Colebrook {
                height: 1e-4,
                constant: None
            })
        );
        run(&mut s, |s| {
            roughness_edit(s, &r, wall, "roughness", json!("smooth"))
        });
        assert_eq!(rough(&s, &r, wall), None);
        // settings of another kind, or of a smooth wall, are no command
        assert!(roughness_edit(&s, &r, wall, "roughness.height", json!(1.0)).is_none());
        assert!(roughness_edit(&s, &r, wall, "roughness", json!("bumpy")).is_none());
        // a slip wall has no friction to make rough: the case refuses
        let (id, mut p) =
            roughness_edit(&s, &r, "Tunnel sides", "roughness", json!("sand_grain")).unwrap();
        p["command"] = json!(id);
        assert!(s
            .apply(serde_json::from_value::<SetupEdit>(p).unwrap())
            .is_err());
    }

    #[test]
    fn the_ground_takes_the_roughness_length_of_the_wind() {
        let (mut s, r) = tunnel();
        let wall = "Part surface";
        s.regions.0[0]
            .boundaries
            .0
            .iter_mut()
            .find(|b| b.name == "Inlet")
            .unwrap()
            .wind = Some(fluidcraft_case::wind::WindProfile {
            roughness_length: 0.1,
            ..Default::default()
        });
        run(&mut s, |s| {
            roughness_edit(s, &r, wall, "roughness", json!("roughness_length"))
        });
        assert_eq!(
            rough(&s, &r, wall),
            Some(WallRoughness::roughness_length(0.1))
        );
        run(&mut s, |s| {
            roughness_edit(s, &r, wall, "roughness.length", json!(0.5))
        });
        // to a sand grain of the same fully rough friction
        run(&mut s, |s| {
            roughness_edit(s, &r, wall, "roughness", json!("sand_grain"))
        });
        let k = rough(&s, &r, wall).unwrap().sand_grain_height();
        assert!(
            (k - sand_grain_from_length(0.5)).abs() < 1e-12 && (k / 0.5 - 32.6).abs() < 0.1,
            "{k}"
        );
        assert_eq!(choices().len(), 4);
        for r in [
            None,
            Some(WallRoughness::sand_grain(1.0)),
            Some(WallRoughness::Colebrook {
                height: 1.0,
                constant: None,
            }),
            Some(WallRoughness::roughness_length(1.0)),
        ] {
            assert!(!help(r).is_empty());
        }
    }
}
