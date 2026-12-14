// SPDX-License-Identifier: AGPL-3.0-or-later
//! Broadband noise sources of a finite-volume run ([`fluidcraft_case::broadband`] has the
//! formulas and their sources): Proudman's acoustic power of the turbulence in every cell, from
//! the RANS model's k and ε, and the boundary-layer (Curle) surface acoustic power of every
//! no-slip wall face, from the wall shear stress and the wall cell's k. They are worked out
//! from the flow as it is and the flow does not feel them, so a run gives the same flow with
//! them or without.

use crate::simple::Simple;
use fluidcraft_case::broadband::BroadbandNoise;
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::setup::{Continuum, Setup};
use fluidcraft_case::solver::ReportQuantity;
use fluidcraft_mesh::geom::norm;
use fluidcraft_mesh::V3;

/// Proudman's acoustic power per volume, W/m³ (cells).
pub const POWER: &str = "Acoustic power";
/// Its level, dB re the reference power.
pub const LEVEL: &str = "Acoustic power level";
/// The boundary-layer surface acoustic power per area, W/m² (wall faces, and the cells next to
/// the walls for scenes).
pub const SURFACE_POWER: &str = "Surface acoustic power";
/// Its level, dB re the reference power.
pub const SURFACE_LEVEL: &str = "Surface acoustic power level";

/// The broadband noise sources of a run, with the fluid the sound travels in.
#[derive(Clone, Debug)]
pub struct BroadbandRun {
    pub settings: BroadbandNoise,
    /// Density ρ₀ (kg/m³) and speed of sound a₀ (m/s) of the fluid the sound travels in.
    pub rho0: f64,
    pub a0: f64,
    /// The density of the flow (kg/m³), which turns the solver's τ_w/ρ into a stress.
    pub rho: f64,
}

/// What the sources add up to.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Totals {
    /// Proudman's power of the whole region, W, with the cell where it is largest per volume
    /// and that value (W/m³). None when it is off or the model has no k and ε.
    pub volume: Option<(f64, usize, f64)>,
    /// The boundary-layer power of each wall surface (mesh patch): name, W, area (m²) and the
    /// largest value on it (W/m²), loudest first.
    pub walls: Vec<(String, f64, f64, f64)>,
}

impl BroadbandRun {
    /// The physics' broadband noise sources (None when it has none). `rho` is the flow's
    /// density.
    pub fn build(setup: &Setup, phys: &Continuum, rho: f64) -> Option<BroadbandRun> {
        let settings = phys.broadband_noise.clone()?;
        let (rho0, a0) = settings.medium(setup, phys).map_or(
            (rho, fluidcraft_case::acoustics::AIR_SOUND_SPEED),
            |(d, a)| (d.value, a.value),
        );
        Some(BroadbandRun {
            settings,
            rho0,
            a0,
            rho,
        })
    }

    /// Proudman's acoustic power in every cell, W/m³: None when it is off, without turbulence
    /// or with a model that has no k and ε (Spalart–Allmaras).
    pub fn volume_power(&self, flow: &Simple) -> Option<Vec<f64>> {
        if !self.settings.proudman {
            return None;
        }
        let t = flow.turbulence.as_ref()?;
        let k = t.model.k()?;
        let eps = t.model.epsilon()?;
        Some(
            k.iter()
                .zip(eps.iter())
                .map(|(k, e)| self.settings.proudman_power(self.rho0, self.a0, *k, *e))
                .collect(),
        )
    }

    /// The boundary-layer power of every no-slip wall face, W/m², as (face, power), from the
    /// wall shear stresses over density `shear` that [`Simple::wall_shear`] gives: None when it
    /// is off or the flow has no turbulence model.
    pub fn surface_power(&self, flow: &Simple, shear: &[(usize, V3)]) -> Option<Vec<(usize, f64)>> {
        if !self.settings.boundary_layer {
            return None;
        }
        let t = flow.turbulence.as_ref()?;
        let k = t.model.k();
        let own = flow.m.mesh.owner();
        Some(
            shear
                .iter()
                .map(|(f, s)| {
                    let kc = k.map_or(0.0, |k| k[own[*f]]);
                    (
                        *f,
                        self.settings
                            .surface_power(self.rho, self.rho0, self.a0, norm(*s), kc),
                    )
                })
                .collect(),
        )
    }

    /// Add the fields: the acoustic power and its level in the cells, the surface acoustic
    /// power and its level on the wall faces and, for scenes that colour walls by the cells
    /// next to them, in those cells (the area-weighted mean of their wall faces; NaN elsewhere).
    pub fn fields(
        &self,
        flow: &Simple,
        shear: &[(usize, V3)],
        cells: &mut Vec<(FieldInfo, Vec<f64>)>,
        faces: &mut Vec<(FieldInfo, Vec<f64>)>,
    ) {
        let info = |name: &str, unit: &str| FieldInfo {
            name: name.into(),
            unit: unit.into(),
            components: 1,
        };
        let level = |p: f64| self.settings.level(p);
        if let Some(p) = self.volume_power(flow) {
            cells.push((info(LEVEL, "dB"), p.iter().map(|v| level(*v)).collect()));
            cells.push((info(POWER, "W/m³"), p));
        }
        let Some(wall) = self.surface_power(flow, shear) else {
            return;
        };
        if wall.is_empty() {
            return;
        }
        let m = &flow.m;
        let ni = m.n_internal();
        let nb = m.mesh.n_faces() - ni;
        let n = m.n_cells();
        let (own, sf) = (m.mesh.owner(), m.mesh.face_areas());
        let mut on_faces = vec![f64::NAN; nb];
        let (mut sum, mut area) = (vec![0.0; n], vec![0.0; n]);
        for (f, p) in &wall {
            on_faces[f - ni] = *p;
            let a = norm(sf[*f]);
            sum[own[*f]] += p * a;
            area[own[*f]] += a;
        }
        let in_cells: Vec<f64> = sum
            .iter()
            .zip(&area)
            .map(|(s, a)| if *a > 0.0 { s / a } else { f64::NAN })
            .collect();
        let lv = |v: &[f64]| {
            v.iter()
                .map(|p| if p.is_nan() { f64::NAN } else { level(*p) })
                .collect::<Vec<f64>>()
        };
        cells.push((info(SURFACE_LEVEL, "dB"), lv(&in_cells)));
        cells.push((info(SURFACE_POWER, "W/m²"), in_cells));
        faces.push((info(SURFACE_LEVEL, "dB"), lv(&on_faces)));
        faces.push((info(SURFACE_POWER, "W/m²"), on_faces));
    }

    /// The total power of the region and of each wall surface.
    pub fn totals(&self, flow: &Simple, shear: &[(usize, V3)]) -> Totals {
        let m = &flow.m;
        let volume = self.volume_power(flow).map(|p| {
            let vol = m.mesh.cell_volumes();
            let total = p.iter().zip(vol).map(|(p, v)| p * v).sum::<f64>();
            let (c, max) =
                p.iter().enumerate().fold(
                    (0, 0.0),
                    |(c, max), (i, v)| if *v > max { (i, *v) } else { (c, max) },
                );
            (total, c, max)
        });
        let mut walls: Vec<(String, f64, f64, f64)> = vec![];
        if let Some(wall) = self.surface_power(flow, shear) {
            let ni = m.n_internal();
            let sf = m.mesh.face_areas();
            let patches = m.mesh.patches();
            for (f, p) in wall {
                let name = &patches[m.face_patch[f - ni]].name;
                let a = norm(sf[f]);
                match walls.iter_mut().find(|w| &w.0 == name) {
                    Some(w) => {
                        w.1 += p * a;
                        w.2 += a;
                        w.3 = w.3.max(p);
                    }
                    None => walls.push((name.clone(), p * a, a, p)),
                }
            }
            walls.sort_by(|a, b| b.1.total_cmp(&a.1));
        }
        Totals { volume, walls }
    }

    /// Lines for the run notes: what the turbulence and the walls radiate in all, where most,
    /// and the fluid the estimate takes.
    pub fn report(&self, flow: &Simple) -> Vec<String> {
        let shear = flow.wall_shear();
        let t = self.totals(flow, &shear);
        let db = |w: f64| self.settings.level(w);
        let mut lines = vec![];
        if let Some((total, c, max)) = t.volume {
            let x = flow.m.mesh.cell_centres()[c];
            lines.push(format!(
                "Broadband noise sources (estimates that rank where the noise comes from, not the sound at a listener): the turbulence radiates {total:.3e} W ({:.1} dB re {:e} W) by Proudman's formula, most per volume at ({:.3}, {:.3}, {:.3}) m with {max:.3e} W/m³ ({:.1} dB); ρ₀ = {:.4} kg/m³, a₀ = {:.2} m/s",
                db(total),
                self.settings.reference_power,
                x[0],
                x[1],
                x[2],
                db(max),
                self.rho0,
                self.a0
            ));
        } else if self.settings.proudman {
            lines.push("Broadband noise sources: no Proudman acoustic power, as the turbulence model gives no k and ε".into());
        }
        if !t.walls.is_empty() {
            let all: f64 = t.walls.iter().map(|w| w.1).sum();
            let each: Vec<String> = t
                .walls
                .iter()
                .take(6)
                .map(|(name, w, a, max)| {
                    format!(
                        "{name} {w:.3e} W ({:.1} dB; {:.3e} W/m² on average, up to {max:.3e})",
                        db(*w),
                        w / a.max(1e-300)
                    )
                })
                .collect();
            lines.push(format!("Boundary-layer (Curle) noise of the walls: {all:.3e} W ({:.1} dB re {:e} W) in all; {}", db(all), self.settings.reference_power, each.join(", ")));
        }
        lines
    }

    /// Whether [`BroadbandRun::sample`] answers a report: the integral of the acoustic power
    /// over the region (W), the mean surface acoustic power of a surface (W/m²) and the acoustic
    /// power a surface radiates (field "Acoustic power" averaged over a surface: W).
    pub fn answers(q: &ReportQuantity) -> bool {
        match q {
            ReportQuantity::VolumeIntegral { field, .. } => field == POWER,
            ReportQuantity::SurfaceAverage { field, .. } => {
                field == POWER || field == SURFACE_POWER
            }
            _ => false,
        }
    }

    /// The value and unit of a report [`BroadbandRun::answers`].
    pub fn sample(&self, flow: &Simple, q: &ReportQuantity) -> Option<(f64, String)> {
        match q {
            ReportQuantity::VolumeIntegral { field, .. } if field == POWER => {
                let p = self.volume_power(flow)?;
                Some((
                    p.iter()
                        .zip(flow.m.mesh.cell_volumes())
                        .map(|(p, v)| p * v)
                        .sum(),
                    "W".into(),
                ))
            }
            ReportQuantity::SurfaceAverage { field, surface, .. } => {
                let shear = flow.wall_shear();
                let t = self.totals(flow, &shear);
                let (_, w, a, _) = t.walls.iter().find(|w| w.0 == *surface)?;
                if field == POWER {
                    Some((*w, "W".into()))
                } else {
                    Some((w / a.max(1e-300), "W/m²".into()))
                }
            }
            _ => None,
        }
    }
}
