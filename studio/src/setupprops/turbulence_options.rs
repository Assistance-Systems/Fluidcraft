// SPDX-License-Identifier: AGPL-3.0-or-later
//! The options of the RANS models in the physics panel, under the turbulence model: the
//! quadratic constitutive relation (a tick box and, while it is on, its form) for
//! Spalart–Allmaras and k-ω SST, and the Kato–Launder production (a tick box) for the standard
//! and RNG k-ε models. Switching them and picking the form are the `qcr.set` and
//! `kato_launder.set` commands. The labels are glossary terms, so their tooltips carry the
//! STAR-CCM+ and Fluent names ("Quadratic Constitutive Relation", "Corner Flow Correction",
//! "Production Kato-Launder").

use super::{text, Panel};
use eframe::egui::{self, RichText};
use fluidcraft_case::setup::{Continuum, Turbulence};
use fluidcraft_case::turbulence_options::{kato_launder_applies, qcr_applies, QcrVariant};
use serde_json::{json, Value};

/// When to switch QCR on, in plain words.
const QCR_WHEN: &str = "For corners and junctions: square and rectangular ducts, wing–body junctions, inlets and diffusers with corners. A linear eddy viscosity gives no secondary flow in a corner; QCR gives the corner vortices, and with them the friction along the walls and the corner separation, at little cost.";
/// What QCR's forms do once it is on.
const QCR_ON: &str = "QCR2000 is the original and the usual choice. QCR2013 and QCR2013-V add an isotropic stress, which in flow of constant density only shifts the pressure. The run's notes say how large the extra stresses grew.";
/// When to switch the Kato–Launder production on, in plain words.
const KATO_LAUNDER_WHEN: &str = "For flow that runs into bodies: bluff bodies, buildings, impinging jets. The standard and RNG models make far too much turbulence where the flow stagnates; this production takes it from strain and vorticity together and leaves shear layers and boundary layers as they are.";
/// What it does once on.
const KATO_LAUNDER_ON: &str = "Turbulence is produced from strain times vorticity (ν_t S Ω) instead of the strain alone (ν_t S²): the same in shear flow, almost none where the flow stagnates.";

/// When to damp the turbulence at the interface.
const INTERFACE_DAMPING_WHEN: &str = "For a sheared flow under a smooth surface, such as a stratified channel or a hydraulic jump: a source in the specific dissipation rate keeps the model from making turbulence in the interface cells, where it has no business. Off by default.";
/// What it does once on.
const INTERFACE_DAMPING_ON: &str = "The factor B scales the source: 1 is weak, 10 the usual value of Menter's near-wall treatment. The best value depends on the mesh.";

/// Why an option made for `made_for` (the models `applies` takes) cannot be switched on for
/// physics `c`, if it cannot.
fn why_not(c: &Continuum, applies: fn(Turbulence) -> bool, made_for: &str) -> Option<String> {
    if c.free_surface() && !fluidcraft_case::free_surface_turbulence::takes(c.turbulence) {
        Some(format!("the free-surface solver does not take {}", c.turbulence.label()))
    } else if c.eulerian.is_some() {
        Some("the two-fluid (Eulerian) solver does not apply it".into())
    } else if !c.equation_of_state.is_constant_density() {
        Some("a run of a compressible gas does not apply it yet".into())
    } else if !applies(c.turbulence) {
        Some(format!("made for {made_for}, not {}", c.turbulence.label()))
    } else {
        None
    }
}

impl Panel<'_> {
    /// QCR and the Kato–Launder production of physics `c`: each shown for the models that take
    /// it, and wherever it is on so that it can be switched off.
    pub(super) fn turbulence_options(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        self.qcr(ui, c);
        self.kato_launder(ui, c);
        self.free_surface_turbulence(ui, c);
    }

    /// The damping at the interface of a free-surface run and its factor (`free_surface_turbulence.set`),
    /// shown for the models that have an ω equation.
    fn free_surface_turbulence(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        use fluidcraft_case::free_surface_turbulence as fst;
        if !c.free_surface() || !fst::model_runs(c) {
            return;
        }
        let damping = c.free_surface_turbulence.as_ref().and_then(|b| b.interface_damping.as_ref());
        if damping.is_none() && !fst::damping_applies(c) {
            return;
        }
        self.check(ui, "interface_damping", "Interface damping", damping.is_some(), None);
        match damping {
            Some(d) => {
                crate::app::field(ui, "Damping factor B");
                if let Some(v) = self.num_box(ui, "interface_damping.factor", "Damping factor B", Some(d.factor.value), "", fluidcraft_case::units::Dim::NONE, 90.0, "10") {
                    self.change("interface_damping.factor", json!(v));
                }
                ui.end_row();
                let why = (!fst::damping_applies(c)).then(|| format!("made for k-ω SST and the DES and SAS built on it, not {}", c.turbulence.label()));
                text(ui, "", RichText::new(why.map_or(INTERFACE_DAMPING_ON.to_string(), |w| format!("Not applied: {w}."))).weak());
            }
            None => text(ui, "", RichText::new(INTERFACE_DAMPING_WHEN).weak()),
        }
    }

    fn qcr(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let q = c.qcr.as_ref();
        if q.is_none() && !qcr_applies(c.turbulence) {
            return;
        }
        let why = why_not(
            c,
            qcr_applies,
            "Spalart–Allmaras and k-ω SST (also under DES and SAS)",
        );
        self.check(
            ui,
            "qcr",
            "Quadratic constitutive relation (QCR)",
            q.is_some(),
            if q.is_none() { why.as_deref() } else { None },
        );
        let Some(q) = q else {
            text(ui, "", RichText::new(QCR_WHEN).weak());
            return;
        };
        let forms: Vec<(String, String, Option<String>)> = QcrVariant::ALL
            .iter()
            .map(|v| (v.id().to_string(), v.label().to_string(), None))
            .collect();
        self.pick(ui, "qcr.variant", "QCR variant", q.variant.id(), &forms);
        text(
            ui,
            "",
            RichText::new(why.map_or(QCR_ON.to_string(), |w| format!("Not applied: {w}."))).weak(),
        );
    }

    fn kato_launder(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let on = c.kato_launder;
        if !on && !kato_launder_applies(c.turbulence) {
            return;
        }
        let why = why_not(c, kato_launder_applies, "the standard and RNG k-ε models");
        self.check(
            ui,
            "kato_launder",
            "Kato–Launder production",
            on,
            if on { None } else { why.as_deref() },
        );
        let note = match (on, why) {
            (false, _) => KATO_LAUNDER_WHEN.to_string(),
            (true, Some(w)) => format!("Not applied: {w}."),
            (true, None) => KATO_LAUNDER_ON.to_string(),
        };
        text(ui, "", RichText::new(note).weak());
    }
}

/// The command for `key` of physics `c`: `qcr` (on or off) and `qcr.variant` (its form) are
/// `qcr.set`, `kato_launder` (on or off) is `kato_launder.set`.
pub(super) fn options_edit(c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    Some(match key {
        "qcr" => ("qcr.set", json!({"physics": c.name, "on": new.as_bool()?})),
        "qcr.variant" => (
            "qcr.set",
            json!({"physics": c.name, "variant": new.as_str()?}),
        ),
        "kato_launder" => (
            "kato_launder.set",
            json!({"physics": c.name, "on": new.as_bool()?}),
        ),
        "interface_damping" => ("free_surface_turbulence.set", json!({"physics": c.name, "interface_damping": new.as_bool()?})),
        "interface_damping.factor" => ("free_surface_turbulence.set", json!({"physics": c.name, "damping_factor": new.as_f64()?})),
        _ => return None,
    })
}

/// Whether `key` is one of the options' settings.
pub(super) fn is_option_key(key: &str) -> bool {
    matches!(key, "qcr" | "qcr.variant" | "kato_launder" | "interface_damping" | "interface_damping.factor")
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::setup::{material, templates::wind_tunnel, Setup, SetupEdit};

    fn apply(s: &mut Setup, key: &str, new: Value) {
        let (id, mut p) = options_edit(&s.physics.0[0], key, new).unwrap();
        p["command"] = json!(id);
        s.apply(serde_json::from_value::<SetupEdit>(p).unwrap())
            .unwrap();
    }

    #[test]
    fn the_boxes_and_the_form_are_the_commands() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
        s.physics.0[0].turbulence = Turbulence::KOmegaSst;
        assert_eq!(why_not(&s.physics.0[0], qcr_applies, "SA and SST"), None);
        apply(&mut s, "qcr", json!(true));
        assert_eq!(
            s.physics.0[0].qcr.as_ref().map(|q| q.variant),
            Some(QcrVariant::Qcr2000)
        );
        apply(&mut s, "qcr.variant", json!("qcr2013_v"));
        assert_eq!(
            s.physics.0[0].qcr.as_ref().map(|q| q.variant),
            Some(QcrVariant::Qcr2013V)
        );
        apply(&mut s, "qcr", json!(false));
        assert!(s.physics.0[0].qcr.is_none());
        // SST does not take Kato–Launder production: the box says why
        let w = why_not(
            &s.physics.0[0],
            kato_launder_applies,
            "the standard and RNG k-ε models",
        )
        .unwrap();
        assert!(w.contains("k-ω SST"), "{w}");
        s.physics.0[0].turbulence = Turbulence::RngKEpsilon;
        apply(&mut s, "kato_launder", json!(true));
        assert!(s.physics.0[0].kato_launder);
        assert!(why_not(&s.physics.0[0], kato_launder_applies, "k-ε").is_none());
        assert!(options_edit(&s.physics.0[0], "qcr.other", json!(1.0)).is_none());
        assert!(is_option_key("qcr.variant") && !is_option_key("curvature_correction"));
    }

    /// The text egui painted for a shape (it paints a warning when two widgets share an id).
    fn painted(shapes: &[egui::epaint::ClippedShape]) -> Vec<String> {
        fn walk(s: &egui::Shape, out: &mut Vec<String>) {
            match s {
                egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let mut out = vec![];
        shapes.iter().for_each(|c| walk(&c.shape, &mut out));
        out
    }

    #[test]
    fn the_panel_shows_each_option_for_the_models_that_take_it() {
        use crate::setuptree::{Model, SetupNode};
        let mut case = fluidcraft_api::Session::default().case.clone();
        let ctx = egui::Context::default();
        let input = || egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(340.0, 3000.0),
            )),
            ..Default::default()
        };
        // (model, QCR on, Kato–Launder on, labels shown, labels not shown)
        let cases: [(Turbulence, bool, bool, &[&str], &[&str]); 4] = [
            (
                Turbulence::KOmegaSst,
                true,
                false,
                &["Quadratic constitutive relation (QCR)", "QCR variant"],
                &["Kato–Launder production"],
            ),
            (
                Turbulence::SpalartAllmaras,
                false,
                false,
                &["Quadratic constitutive relation (QCR)"],
                &["QCR variant", "Kato–Launder production"],
            ),
            (
                Turbulence::StandardKEpsilon,
                false,
                true,
                &["Kato–Launder production"],
                &["Quadratic constitutive relation (QCR)"],
            ),
            (
                Turbulence::RealizableKEpsilon,
                false,
                false,
                &[],
                &[
                    "Quadratic constitutive relation (QCR)",
                    "Kato–Launder production",
                ],
            ),
        ];
        for (t, qcr, kl, shown, hidden) in cases {
            let c = &mut case.setup.physics.0[0];
            c.turbulence = t;
            c.qcr = qcr.then(Default::default);
            c.kato_launder = kl;
            let node = SetupNode::Model(c.name.clone(), Model::Turbulence);
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| {
                    asked = Some(super::super::show(ui, &case, None, &node))
                });
                let text = painted(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
                assert!(
                    !text.iter().any(|t| t.contains("widget ID")),
                    "{t}: two widgets share an id: {text:?}"
                );
                assert!(
                    asked.unwrap().commands.is_empty(),
                    "{t}: drawing asked for something"
                );
                for l in shown {
                    assert!(text.iter().any(|x| x == l), "{t}: no {l} in {text:?}");
                }
                for l in hidden {
                    assert!(!text.iter().any(|x| x == l), "{t}: {l} in {text:?}");
                }
            }
        }
    }
}
