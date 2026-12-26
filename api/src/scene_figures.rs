// SPDX-License-Identifier: AGPL-3.0-or-later
//! The scenes of the HTML report: each scene marked for the report (its `in_report`, on by
//! default) drawn as `scene.render` draws it, 1600 × 900 pixels, from the saved fields of the
//! report's run at its latest saved step or the step asked for, with the case's field
//! functions and derived parts. A velocity-plane scene is drawn as the plane it stands for.

use fluidcraft::case::{Case, SceneKind};
use fluidcraft_post::FieldSet;
use fluidcraft_report::Figure;
use std::path::Path;

/// Width and height of a scene's picture in the report, pixels.
pub const SIZE: (u32, u32) = (1600, 900);

/// The fields run folder `dir` saved at step `step` (its latest saved step when None), with the
/// particles saved beside them.
pub fn saved(dir: &Path, step: Option<u64>) -> Result<FieldSet, String> {
    let m = fluidcraft_case::results::read_manifest(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let Some(entry) = m.post_file(step) else {
        let steps: Vec<String> = m.post.iter().map(|h| h.step.to_string()).collect();
        return Err(match step {
            _ if steps.is_empty() => format!("run {} saved no fields", m.run),
            Some(n) => format!("run {} saved no fields at step {n}; it saved steps {}", m.run, steps.join(", ")),
            None => format!("run {} saved no fields", m.run),
        });
    };
    crate::fields::read_post(&dir.join(&entry.file))
}

/// The scenes of a report as drawn.
#[derive(Default)]
pub struct Drawn {
    pub figures: Vec<Figure>,
    /// The step whose fields they were drawn from (None: there were none).
    pub step: Option<u64>,
    /// What the drawings say, by scene (a field the run does not have).
    pub notes: Vec<String>,
}

/// The scenes of the report on the run whose folder is `dir`: drawn from its fields saved at
/// `step` (its latest saved step when None); without a run folder (a run that has not ended),
/// from `live`, the fields of the run in memory, which have no step to pick.
pub fn for_report(case: &Case, dir: Option<&Path>, step: Option<u64>, live: impl FnOnce() -> Option<std::sync::Arc<FieldSet>>) -> Result<Drawn, String> {
    let set = match dir {
        Some(d) => match saved(d, step) {
            Ok(f) => std::sync::Arc::new(f),
            Err(e) if step.is_some() => return Err(e),
            // a run that saved no fields has no scenes to show
            Err(_) => return Ok(Drawn::default()),
        },
        None if step.is_some() => return Err("step needs a run that saves its fields in its run folder; results.list lists the stored runs".into()),
        None => match live() {
            Some(f) => f,
            None => return Ok(Drawn::default()),
        },
    };
    let (figures, notes) = figures(case, &set);
    Ok(Drawn { figures, step: Some(set.step), notes })
}

/// The pictures of `case`'s scenes marked for the report, drawn from `set`, captioned with
/// their names; and the notes of their drawings (a field the run does not have), by scene.
pub fn figures(case: &Case, set: &FieldSet) -> (Vec<Figure>, Vec<String>) {
    let functions = crate::scenes::functions(case);
    let geometry = crate::scenes::part_geometry(case);
    let parts = crate::scenes::derived_parts(case);
    let meshes = crate::scenes::part_meshes(case);
    let (mut figures, mut notes) = (vec![], vec![]);
    for sc in case.scenes.iter().filter(|s| s.in_report) {
        let scene = match &sc.kind {
            SceneKind::Field(f) => f.clone(),
            k @ (SceneKind::VelocityHorizontal | SceneKind::VelocityVertical) => match crate::scenes::velocity_plane(k, set, case.fluid_inside(), crate::mesh::part_box_of(case)) {
                Some(f) => f,
                None => continue,
            },
            _ => continue,
        };
        let d = crate::scenes::drawing(&scene, set, &functions, &geometry, &parts, &meshes);
        let im = crate::scenes::picture(&sc.name, &scene, set, &d, SIZE.0, SIZE.1);
        figures.push(Figure { caption: sc.name.clone(), png: im.to_png() });
        // a velocity plane is FluidCraft's own scene: what it cannot show (a part the mesh does
        // not have) is no news to anyone
        if matches!(sc.kind, SceneKind::Field(_)) {
            notes.extend(d.notes.iter().map(|n| format!("{}: {n}", sc.name)));
        }
    }
    (figures, notes)
}
