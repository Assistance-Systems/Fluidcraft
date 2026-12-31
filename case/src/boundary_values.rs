// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the flow that a run ended with has on its boundaries: the solver's own values on their
//! faces (the pressure, the velocity, the mass that goes through, the shear on walls) and the load
//! on each wall surface.
//!
//! The fields a run saves (`post/<step>.fcpf`) are those of its cells alone. This goes in a file
//! beside those it ended with (`post/<step>.boundaries.fcck`, a [`crate::checkpoint`]), so that a
//! report made after the run (the force on one surface, the flow through an outlet, the pressure drop
//! between two boundaries) has the value the run itself gives, also when the case is opened again.

use crate::checkpoint::{CheckpointError, Reader, Writer};
use crate::field::{FieldInfo, FieldSource};
use crate::solver::SurfaceLoad;
use std::path::{Path, PathBuf};

/// What a flow has on the boundaries of its first zone.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BoundaryValues {
    /// Each field with its values, as [`FieldSource::boundary_values`] gives them.
    pub fields: Vec<(FieldInfo, Vec<f64>)>,
    /// The load on each wall surface, as [`crate::solver::Solver::surface_loads`] gives them.
    pub loads: Vec<SurfaceLoad>,
}

impl BoundaryValues {
    /// Those of the solution `src`, whose loads are `loads`.
    pub fn of(src: &dyn FieldSource, loads: Vec<SurfaceLoad>) -> BoundaryValues {
        let fields = src.boundary_names(0).into_iter().filter_map(|i| src.boundary_values(0, &i.name).map(|v| (i, v.into_owned()))).collect();
        BoundaryValues { fields, loads }
    }

    /// Whether there is nothing to keep, as on a lattice, which has no boundary faces.
    pub fn is_empty(&self) -> bool {
        self.fields.is_empty() && self.loads.is_empty()
    }

    /// Whether every field has its values for each of `faces` boundary faces.
    pub fn fits(&self, faces: usize) -> bool {
        self.fields.iter().all(|(i, v)| v.len() == i.components.max(1) * faces)
    }

    /// The file kept beside post file `post` (`post/000012.fcpf` → `post/000012.boundaries.fcck`).
    pub fn beside(post: &Path) -> PathBuf {
        post.with_extension("boundaries.fcck")
    }

    pub fn save(&self, file: &Path) -> std::io::Result<()> {
        let mut w = Writer::new();
        w.u64("fields", self.fields.len() as u64);
        for (i, (info, values)) in self.fields.iter().enumerate() {
            w.scope(&format!("field {i}"), |w| {
                w.str("name", &info.name);
                w.str("unit", &info.unit);
                w.u64("components", info.components as u64);
                w.f64s("values", values);
            });
        }
        w.u64("loads", self.loads.len() as u64);
        for (i, l) in self.loads.iter().enumerate() {
            w.scope(&format!("load {i}"), |w| {
                w.str("surface", &l.surface);
                w.f64s("load", &[l.force, l.moment, l.pressure_force, l.pressure_moment].concat());
                w.u64("split", l.split.into());
            });
        }
        crate::restart::write_atomic(file, &w.finish())
    }

    pub fn read(file: &Path) -> Result<BoundaryValues, String> {
        let told = |e: String| format!("{}: {e}", file.display());
        let data = std::fs::read(file).map_err(|e| told(e.to_string()))?;
        let mut r = Reader::new(data).map_err(|e| told(e.to_string()))?;
        read_from(&mut r).map_err(|e| told(e.to_string()))
    }
}

fn read_from(r: &mut Reader) -> Result<BoundaryValues, CheckpointError> {
    let mut of = BoundaryValues::default();
    for i in 0..r.u64("fields")? {
        of.fields.push(r.scope(&format!("field {i}"), |r| -> Result<_, CheckpointError> {
            Ok((FieldInfo { name: r.str("name")?, unit: r.str("unit")?, components: r.u64("components")? as usize }, r.f64s("values")?))
        })?);
    }
    for i in 0..r.u64("loads")? {
        of.loads.push(r.scope(&format!("load {i}"), |r| -> Result<_, CheckpointError> {
            let mut v = [0.0; 12];
            r.f64s_into("load", &mut v)?;
            let at = |i: usize| [v[i], v[i + 1], v[i + 2]];
            Ok(SurfaceLoad { surface: r.str("surface")?, force: at(0), moment: at(3), pressure_force: at(6), pressure_moment: at(9), split: r.u64("split")? != 0 })
        })?);
    }
    Ok(of)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_on_the_boundaries_is_kept_in_a_file_and_a_damaged_one_is_told() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-boundaries-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let info = |name: &str, unit: &str, components| FieldInfo { name: name.into(), unit: unit.into(), components };
        let load = SurfaceLoad {
            surface: "Hull/Deck".into(),
            force: [1.0, 2.0, 3.0],
            moment: [4.0, 5.0, 6.0],
            pressure_force: [7.0, 8.0, 9.0],
            pressure_moment: [0.1, 0.2, 0.3],
            split: true,
        };
        let of = BoundaryValues {
            fields: vec![(info("Pressure", "Pa", 1), vec![1.5, -2.25]), (info("Velocity", "m/s", 3), vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0])],
            loads: vec![load.clone(), SurfaceLoad { surface: "domain/z-".into(), split: false, ..load }],
        };
        let post = dir.join("000012.fcpf");
        let file = BoundaryValues::beside(&post);
        assert_eq!(file.file_name().unwrap(), "000012.boundaries.fcck");
        of.save(&file).unwrap();
        assert_eq!(BoundaryValues::read(&file).unwrap(), of);
        assert!(BoundaryValues::default().is_empty() && !of.is_empty());
        assert!(of.fits(2) && !of.fits(3));

        // cut short, or not there
        let whole = std::fs::read(&file).unwrap();
        std::fs::write(&file, &whole[..whole.len() / 2]).unwrap();
        assert!(BoundaryValues::read(&file).unwrap_err().contains("000012.boundaries.fcck"));
        assert!(BoundaryValues::read(&dir.join("000013.boundaries.fcck")).is_err());
        std::fs::remove_dir_all(&dir).ok();
    }
}
