// SPDX-License-Identifier: AGPL-3.0-or-later
//! Fires in the finite-volume solver: what [`crate::solver::FvSolver`] builds from a physics'
//! fires ([`fluidcraft_case::fire`]). The physics comes with each fire's products as a gas of
//! its mixture ([`fluidcraft_case::fire::with_products`]), so [`crate::species`] transports them
//! and the ideal-gas density follows them.
//!
//! * Cells: a volume fire's are the cells whose centres lie in its box, cylinder or ball. A
//!   burner's are the cells on its faces and those over it up to the flame height (Heskestad's
//!   mean flame height at the peak heat release rate unless given): a cell is over a face when
//!   its centre lies within the flame height along the burner's normal and within the face's
//!   half-diagonal across. Heat, fuel and smoke are spread evenly per volume over the cells.
//! * Each time step a fire burns at its mean heat release rate over the step, Q̄ = ∫Q dt / Δt
//!   (exact for the curve), so the energy it gives is the curve's to the last joule; a steady run
//!   burns at the peak. The gas gets (1 − χ_r) Q̄ as a source of the energy equation,
//!   q'''/(ρ_ref c_p). The radiative part χ_r Q̄ goes into P-1 or discrete-ordinates radiation as
//!   an isotropic emission (the gas absorbs it where it is absorbing, walls take the rest), and
//!   is left out with surface-to-surface radiation or none.
//! * Mass: the fuel, Q̄/ΔH_c, is a mass source of the continuity equation; the products gas gains
//!   it with the air it burned with, and the carrier (air) loses that air.
//! * The fuel comes in at the surroundings' temperature T∞: the energy equation brings released
//!   mass in at the cell's own temperature ([`crate::density`]), so it gets s_m (T∞ − T) with the
//!   cell's latest temperature, refreshed every outer iteration; without it the fuel would bring
//!   ṁ c_p (T − T∞), a few per cent of the heat release.
//! * Fields: soot mass fraction, smoke density (soot mass per volume, mg/m³), extinction
//!   coefficient and visibility (K = K_m ρ Y_s, V = C/K with C = 3 for reflecting signs;
//!   Mulholland & Croarkin 2000, Jin 1978), CO in ppm, CO2 and O2 in vol-%, the heat release rate
//!   per volume, and in a transient run Purser's fractional effective dose, accumulated.
//! * Notes at the end of a run: each fire's heat release rate and the energy it gave the gas and
//!   the radiation; the hottest gas and the lowest visibility seen; the smoke layer of the
//!   domain's horizontally averaged temperature profile (Janssens & Tran 1992); the highest FED
//!   outside the fires; D*/δx at each fire.

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

use crate::simple::Simple;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::fire::{self as fc, Fire, FireShape, HrrCurve, Products};
use fluidcraft_case::gas::R_UNIVERSAL;
use fluidcraft_case::setup::{Boundary, Continuum, Material, Time};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::species::{library_gas, DensityModel, STANDARD_PRESSURE};
use fluidcraft_case::NodePath;
use fluidcraft_mesh::geom::{dot, norm};

/// One fire as the run burns it.
#[derive(Clone, Debug)]
struct RunFire {
    name: String,
    curve: HrrCurve,
    /// Radiative fraction χ_r.
    chi_r: f64,
    /// Effective heat of combustion, J/kg.
    heat_of_combustion: f64,
    products: Products,
    /// Index of its products' mass fraction among the scalars.
    scalar: usize,
    cells: Vec<usize>,
    /// Σ V of its cells, m³.
    volume: f64,
    /// What building it found (a burner's area and flame height).
    note: String,
    /// The nearest opening when it is within the fire's reach (empty otherwise).
    opening: String,
    /// Heat release rate of the current step, W.
    q: f64,
    /// Heat released so far, J (transient runs).
    released: f64,
}

/// The fires of a run.
#[derive(Clone, Debug)]
pub struct FireRun {
    fires: Vec<RunFire>,
    /// Index of the temperature among the scalars.
    temperature: usize,
    /// The mixture's gases (the carrier takes what they leave).
    gases: Vec<usize>,
    rho_ref: f64,
    /// ρ_ref c_p of the energy equation, J/(m³·K).
    rho_cp: f64,
    /// The surroundings' temperature, K: the fuel comes in at it.
    t_amb: f64,
    /// Thermodynamic pressure, Pa.
    p_ref: f64,
    steady: bool,
    /// Whether the radiative part goes into the radiation (P-1, discrete ordinates).
    radiates: bool,
    /// Per cell: the heat the gas gets over ρ_ref c_p (K/s), and the fuel over ρ_ref (1/s).
    heat: Vec<f64>,
    fuel: Vec<f64>,
    /// Whether a cell belongs to a fire.
    in_fire: Vec<bool>,
    /// Purser's fractional effective dose so far, per cell.
    fed: Vec<f64>,
    /// The hottest gas so far: temperature (K), where, when.
    hottest: [f64; 5],
    /// The lowest visibility so far outside the fires: metres, where, when.
    murkiest: [f64; 5],
    /// Up (against gravity), unit.
    up: [f64; 3],
    /// Name of the CO field ("CO concentration", or "Fire CO concentration" when the mixture has
    /// CO of its own, whose own field keeps that name).
    co_field: String,
    /// Name of the CO2 field ("CO2 volume percent", or "Fire CO2 volume percent" when the mixture
    /// has CO2 of its own).
    co2_field: String,
    /// Whether the O2 field is shown (the carrier is air and the mixture has no O2 of its own).
    o2_field: bool,
}

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// Build the fires of physics `phys` (with their products in its mixture) into `flow`, after the
/// gases and the density (`boundaries`: the case boundary of every mesh patch; `mat` the
/// reference material). None without fires.
pub fn build(flow: &mut Simple, phys: &Continuum, mat: &Material, boundaries: &[(String, Boundary)], pnode: &str) -> Result<Option<FireRun>, SolverError> {
    if phys.fires.is_empty() {
        return Ok(None);
    }
    let node = format!("{pnode}/fires");
    let temperature = flow.scalar_index("T").ok_or_else(|| err("a fire needs the energy equation", &node, "switch heat on in the physics (fire.set does it)"))?;
    if flow.density.is_none() || !matches!(phys.density, DensityModel::IdealGas { .. }) {
        return Err(err("a fire needs the ideal-gas density: its gases are hundreds of degrees hot", &node, "set the density model to ideal gas (fire.set does it)"));
    }
    let th = mat.thermal.ok_or_else(|| err(format!("material {} has no heat properties", mat.name), &node, "use air"))?;
    let species = phys.species.as_ref().ok_or_else(|| err("the fires' products have no mixture", &node, "build the physics with fluidcraft_case::fire::with_products"))?;
    let gases: Vec<usize> = species.components.iter().filter_map(|c| flow.scalar_index(&format!("{} mass fraction", c.label()))).collect();
    let carrier_air = species.carrier_properties.is_none() && library_gas(&species.carrier).is_some_and(|g| g.id == "air");
    let radiates = flow.radiation.as_ref().is_some_and(|r| !matches!(r.radiation.model, crate::radiation::Model::SurfaceToSurface { .. }));
    let p_ref = match phys.density {
        DensityModel::IdealGas { reference_pressure } => reference_pressure,
        _ => STANDARD_PRESSURE,
    };
    let n = flow.m.n_cells();
    let vol = flow.m.mesh.cell_volumes().to_vec();
    let mut fires = Vec::new();
    let mut in_fire = vec![false; n];
    for f in &phys.fires {
        let fnode = format!("{node}/{}", f.name);
        let mut f = f.clone();
        f.refresh();
        if let Some(p) = f.problem() {
            return Err(err(format!("fire {}: {p}", f.name), &fnode, "fix the fire's settings"));
        }
        let products = f.products().map_err(|e| err(e, &fnode, "check the fuel"))?;
        let scalar = flow
            .scalar_index(&format!("{} mass fraction", f.products_name()))
            .ok_or_else(|| err(format!("fire {}: its products are not in the mixture", f.name), &fnode, "build the physics with fluidcraft_case::fire::with_products"))?;
        let (cells, note) = match f.shape.zone() {
            Some(z) => (crate::sources::cells_in(&flow.m, &z), String::new()),
            None => burner_cells(flow, &f, boundaries, &fnode)?,
        };
        if cells.is_empty() {
            return Err(err(format!("fire {} holds no cell centre", f.name), &fnode, "make the fire larger or refine the mesh in it"));
        }
        for &c in &cells {
            in_fire[c] = true;
        }
        let volume = cells.iter().map(|&c| vol[c]).sum();
        let opening = near_opening(flow, &f, &cells, volume, boundaries, phys.gravity);
        fires.push(RunFire {
            name: f.name.clone(),
            curve: f.hrr.clone(),
            chi_r: f.radiative_fraction.value,
            heat_of_combustion: f.fuel.heat_of_combustion.value,
            products,
            scalar,
            cells,
            volume,
            note,
            opening,
            q: 0.0,
            released: 0.0,
        });
    }
    let g = phys.gravity.unwrap_or([0.0, 0.0, -9.81]);
    let gn = norm(g).max(1e-300);
    let has = |label: &str| species.components.iter().any(|c| c.label().eq_ignore_ascii_case(label));
    let mut run = FireRun {
        fires,
        temperature,
        gases,
        rho_ref: mat.density,
        rho_cp: mat.density * th.specific_heat,
        t_amb: crate::species::reference_temperature(phys),
        p_ref,
        steady: phys.time != Time::Transient,
        radiates,
        heat: vec![0.0; n],
        fuel: vec![0.0; n],
        in_fire,
        fed: vec![0.0; n],
        hottest: [f64::NAN; 5],
        murkiest: [f64::NAN; 5],
        up: g.map(|x| -x / gn),
        co_field: if has("CO") { "Fire CO concentration".into() } else { "CO concentration".into() },
        co2_field: if has("CO2") { "Fire CO2 volume percent".into() } else { "CO2 volume percent".into() },
        o2_field: carrier_air && !has("O2"),
    };
    run.set_sources(flow, 0.0, 0.0);
    Ok(Some(run))
}

/// A note when an opening (an outlet) comes closer to fire `f` (its `cells`, of `volume` m³)
/// than the fire reaches: its mean flame height (Heskestad, with the diameter of a circle of the
/// cells' footprint) or D*, whichever is larger. An opening holds the surroundings' pressure; on
/// the flames it forces the flow there. Empty when none is that close.
fn near_opening(flow: &Simple, f: &Fire, cells: &[usize], volume: f64, boundaries: &[(String, Boundary)], gravity: Option<[f64; 3]>) -> String {
    let m = &flow.m;
    let (cc, fcs) = (m.mesh.cell_centres(), m.mesh.face_centres());
    let g = gravity.unwrap_or([0.0, 0.0, -9.81]);
    let up = g.map(|x| -x / norm(g).max(1e-300));
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &c in cells {
        for i in 0..3 {
            lo[i] = lo[i].min(cc[c][i]);
            hi[i] = hi[i].max(cc[c][i]);
        }
    }
    // the box around the fire's cells (their centres and half a cell beyond), the fire's height
    // along the vertical, and the footprint's diameter from its volume
    let cell = (volume / cells.len().max(1) as f64).cbrt();
    for i in 0..3 {
        lo[i] -= 0.5 * cell;
        hi[i] += 0.5 * cell;
    }
    let height = (0..3).map(|i| (hi[i] - lo[i]) * up[i].abs()).sum::<f64>();
    let d = (4.0 * volume / height.max(1e-12) / std::f64::consts::PI).sqrt();
    let flames = fc::heskestad_flame_height(f.hrr.peak(), d);
    let reach = flames.max(fc::characteristic_diameter_in_air(f.hrr.peak()));
    let mut nearest: Option<(f64, &str)> = None;
    for (patch, b) in boundaries {
        if !matches!(b.kind, fluidcraft_case::setup::BoundaryKind::Outlet { .. }) {
            continue;
        }
        let Some(p) = m.mesh.patch(patch) else { continue };
        for k in p.faces() {
            // distance from the face centre to the box around the fire's cells
            let gap: f64 = (0..3).map(|i| (lo[i] - fcs[k][i]).max(fcs[k][i] - hi[i]).max(0.0).powi(2)).sum::<f64>().sqrt();
            if nearest.is_none_or(|(d, _)| gap < d) {
                nearest = Some((gap, b.name.as_str()));
            }
        }
    }
    match nearest {
        Some((gap, name)) if gap < reach => format!(
            "opening {name} is {gap:.2} m from the fire, within its reach of {reach:.2} m (flames {:.2} m tall, D* {:.2} m): the opening's fixed pressure acts on the flames; move it further away or let the domain go on beyond it",
            flames.max(0.0),
            fc::characteristic_diameter_in_air(f.hrr.peak())
        ),
        _ => String::new(),
    }
}

/// The cells of burner `f`: those on the faces of its boundary's patches, and those over them up
/// to the flame height. Returns them with a note on the burner's area and flame height.
fn burner_cells(flow: &Simple, f: &Fire, boundaries: &[(String, Boundary)], fnode: &str) -> Result<(Vec<usize>, String), SolverError> {
    let FireShape::Burner { boundary, .. } = &f.shape else {
        return Ok((vec![], String::new()));
    };
    let m = &flow.m;
    let (fc, sf, own, cc) = (m.mesh.face_centres(), m.mesh.face_areas(), m.mesh.owner(), m.mesh.cell_centres());
    let mut faces: Vec<usize> = Vec::new();
    for (patch, b) in boundaries {
        if &b.name == boundary {
            if let Some(p) = m.mesh.patch(patch) {
                faces.extend(p.faces());
            }
        }
    }
    if faces.is_empty() {
        return Err(err(format!("fire {}: boundary {boundary} has no faces in this mesh", f.name), fnode, "give the burner a boundary with surfaces of the mesh"));
    }
    let area: f64 = faces.iter().map(|&k| norm(sf[k])).sum();
    // the burner's normal into the fluid (a boundary face's area vector points out)
    let mut nrm = [0.0; 3];
    for &k in &faces {
        for i in 0..3 {
            nrm[i] -= sf[k][i];
        }
    }
    let nn = norm(nrm).max(1e-300);
    let nrm = nrm.map(|x| x / nn);
    let h = f.flame_height(area);
    let mut cells: Vec<usize> = faces.iter().map(|&k| own[k]).collect();
    // half-diagonal of each face (a square face of side a: a/√2), how far across a cell over it
    // may lie
    let reach: Vec<f64> = faces.iter().map(|&k| (0.5 * norm(sf[k])).sqrt()).collect();
    let rmax = reach.iter().fold(0.0, |a: f64, b| a.max(*b));
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &k in &faces {
        for i in 0..3 {
            for x in [fc[k][i] - rmax, fc[k][i] + rmax, fc[k][i] + h * nrm[i] - rmax, fc[k][i] + h * nrm[i] + rmax] {
                lo[i] = lo[i].min(x);
                hi[i] = hi[i].max(x);
            }
        }
    }
    for (c, x) in cc.iter().enumerate() {
        if (0..3).any(|i| x[i] < lo[i] || x[i] > hi[i]) {
            continue;
        }
        for (j, &k) in faces.iter().enumerate() {
            let d = [x[0] - fc[k][0], x[1] - fc[k][1], x[2] - fc[k][2]];
            let along = dot(d, nrm);
            if along <= 0.0 || along > h {
                continue;
            }
            let across = (dot(d, d) - along * along).max(0.0).sqrt();
            if across <= reach[j] {
                cells.push(c);
                break;
            }
        }
    }
    cells.sort_unstable();
    cells.dedup();
    let how = match f.shape {
        FireShape::Burner { flame_height: Some(_), .. } => "as given",
        _ => "Heskestad's mean flame height at the peak",
    };
    Ok((cells, format!("burner of {area:.3} m² on {boundary}, flame {h:.2} m tall ({how})")))
}

/// What the gas holds in every cell.
struct Smoke {
    /// Density, kg/m³.
    rho: Vec<f64>,
    soot: Vec<f64>,
    co_ppm: Vec<f64>,
    co2_percent: Vec<f64>,
    /// None when the carrier is not air.
    o2_percent: Option<Vec<f64>>,
}

impl FireRun {
    /// Set the fires' sources for a time step from `t0` to `t1` s (a steady run: the peak), on top
    /// of the gases' release zones that [`crate::species::GasRun::set_releases`] has just set.
    pub fn set_sources(&mut self, flow: &mut Simple, t0: f64, t1: f64) {
        let n = flow.m.n_cells();
        self.heat.iter_mut().for_each(|v| *v = 0.0);
        self.fuel.iter_mut().for_each(|v| *v = 0.0);
        let mut emission = vec![0.0; n];
        for f in self.fires.iter_mut() {
            let q = if self.steady {
                f.curve.peak()
            } else if t1 > t0 {
                f.curve.energy(t0, t1) / (t1 - t0)
            } else {
                f.curve.at(t0)
            };
            f.q = q;
            let per_volume = q / f.volume;
            // kg/(m³ s) over the reference density
            let fuel = q / f.heat_of_combustion / (self.rho_ref * f.volume);
            let smoke = fuel * f.products.per_fuel();
            let src = flow.scalars[f.scalar].cell_source.get_or_insert_with(|| vec![0.0; n]);
            for &c in &f.cells {
                self.heat[c] += (1.0 - f.chi_r) * per_volume / self.rho_cp;
                self.fuel[c] += fuel;
                emission[c] += f.chi_r * per_volume;
                src[c] += smoke;
            }
        }
        if let Some(d) = flow.density.as_mut() {
            for (m, s) in d.mass_source.iter_mut().zip(&self.fuel) {
                *m += s;
            }
        }
        if self.radiates {
            if let Some(rc) = flow.radiation.as_mut() {
                rc.radiation.set_emission(Some(emission));
            }
        }
        self.refresh(flow);
    }

    /// Bring the energy equation's source up to date with the temperature: the fires' heat and
    /// the fuel coming in at the surroundings' temperature. Called before every outer iteration.
    pub fn refresh(&self, flow: &mut Simple) {
        let t = &flow.scalars[self.temperature].field.cells;
        let src: Vec<f64> = (0..t.len()).map(|c| if self.in_fire[c] { self.heat[c] + self.fuel[c] * (self.t_amb - t[c]) } else { 0.0 }).collect();
        flow.scalars[self.temperature].cell_source = Some(src);
    }

    /// The heat release rate of every fire in the current step, W, by name.
    pub fn heat_release_rates(&self) -> Vec<(String, f64)> {
        self.fires.iter().map(|f| (f.name.clone(), f.q)).collect()
    }

    /// The heat put into the run per second now, W: to the gas, and to the radiation (or left
    /// out).
    pub fn heat_split(&self) -> (f64, f64) {
        let gas = self.fires.iter().map(|f| (1.0 - f.chi_r) * f.q).sum();
        let radiant = self.fires.iter().map(|f| f.chi_r * f.q).sum();
        (gas, radiant)
    }

    /// The fuel's mass put in per second now, kg/s, and the products', kg/s.
    pub fn mass_rates(&self) -> (f64, f64) {
        let fuel: f64 = self.fires.iter().map(|f| f.q / f.heat_of_combustion).sum();
        let products = self.fires.iter().map(|f| f.q / f.heat_of_combustion * f.products.per_fuel()).sum();
        (fuel, products)
    }

    /// Whether the radiative part goes into the radiation model.
    pub fn radiates(&self) -> bool {
        self.radiates
    }

    fn smoke(&self, flow: &Simple) -> Smoke {
        let n = flow.m.n_cells();
        let rho: Vec<f64> = flow.density.as_ref().map_or(vec![self.rho_ref; n], |d| d.density());
        let t = &flow.scalars[self.temperature].field.cells;
        let y = |i: usize, c: usize| flow.scalars[i].field.cells[c].clamp(0.0, 1.0);
        let mut soot = vec![0.0; n];
        let (mut co_ppm, mut co2_percent) = (vec![0.0; n], vec![0.0; n]);
        let mut o2 = self.o2_field.then(|| vec![0.0; n]);
        for c in 0..n {
            let (mut ys, mut yco, mut yco2) = (0.0, 0.0, 0.0);
            for f in &self.fires {
                let yp = y(f.scalar, c);
                ys += yp * f.products.soot;
                yco += yp * f.products.co;
                yco2 += yp * f.products.co2;
            }
            soot[c] = ys;
            // the mixture's molar mass from the gas law the density follows
            let mm = rho[c] * R_UNIVERSAL * t[c].max(1.0) / self.p_ref;
            co_ppm[c] = yco * mm / fc::M_CO * 1e6;
            co2_percent[c] = yco2 * mm / fc::carbon_dioxide_molar_mass() * 100.0;
            if let Some(o) = o2.as_mut() {
                let carrier = (1.0 - self.gases.iter().map(|&i| y(i, c)).sum::<f64>()).max(0.0);
                o[c] = fc::AIR_OXYGEN * carrier * mm / fc::oxygen_molar_mass() * 100.0;
            }
        }
        Smoke { rho, soot, co_ppm, co2_percent, o2_percent: o2 }
    }

    /// Fields for scenes and reports.
    pub fn fields(&self, flow: &Simple) -> Vec<(FieldInfo, Vec<f64>)> {
        let info = |name: &str, unit: &str| FieldInfo { name: name.into(), unit: unit.into(), components: 1 };
        let n = flow.m.n_cells();
        let s = self.smoke(flow);
        let density: Vec<f64> = (0..n).map(|c| s.rho[c] * s.soot[c]).collect();
        let mut hrr = vec![0.0; n];
        for f in &self.fires {
            for &c in &f.cells {
                hrr[c] += f.q / f.volume / 1e3;
            }
        }
        let mut out = vec![
            (info("Soot mass fraction", "kg/kg"), s.soot.clone()),
            (info("Smoke density", "mg/m³"), density.iter().map(|d| d * 1e6).collect()),
            (info("Extinction coefficient", "1/m"), density.iter().map(|d| fc::extinction(*d)).collect()),
            (info("Visibility", "m"), density.iter().map(|d| fc::visibility(*d, fc::SIGN_REFLECTING)).collect()),
            (info(&self.co_field, "ppm"), s.co_ppm),
            (info(&self.co2_field, "vol-%"), s.co2_percent),
        ];
        if let Some(o) = s.o2_percent {
            out.push((info("O2 volume percent", "vol-%"), o));
        }
        out.push((info("Heat release rate per volume", "kW/m³"), hrr));
        if !self.steady {
            out.push((info("Fractional effective dose", ""), self.fed.clone()));
        }
        out
    }

    /// At the end of a step of `dt` s (0 for a steady iteration): add up the heat released, the
    /// dose, and keep the hottest gas and the lowest visibility.
    pub fn end_step(&mut self, flow: &Simple, dt: f64) {
        let time = flow.transient.as_ref().map_or(0.0, |t| t.time);
        for f in self.fires.iter_mut() {
            f.released += f.q * dt;
        }
        let s = self.smoke(flow);
        let t = &flow.scalars[self.temperature].field.cells;
        let cc = flow.m.mesh.cell_centres();
        for c in 0..t.len() {
            if self.hottest[0].is_nan() || t[c] > self.hottest[0] {
                self.hottest = [t[c], cc[c][0], cc[c][1], cc[c][2], time];
            }
            if dt > 0.0 {
                let o2 = s.o2_percent.as_ref().map_or(20.9, |o| o[c]);
                self.fed[c] += fc::fed_per_minute(s.co_ppm[c], s.co2_percent[c], o2) * dt / 60.0;
            }
            if self.in_fire[c] {
                continue;
            }
            let v = fc::visibility(s.rho[c] * s.soot[c], fc::SIGN_REFLECTING);
            if self.murkiest[0].is_nan() || v < self.murkiest[0] {
                self.murkiest = [v, cc[c][0], cc[c][1], cc[c][2], time];
            }
        }
    }

    /// The smoke layer of the domain: the Janssens–Tran interface of the temperature profile
    /// averaged over horizontal slices (by volume, leaving out the fires' own cells), with the
    /// floor and ceiling of the mesh.
    pub fn layer(&self, flow: &Simple) -> Option<fc::Layer> {
        let m = &flow.m;
        let heights: Vec<f64> = m.mesh.points().iter().map(|p| dot(*p, self.up)).collect();
        let floor = heights.iter().cloned().fold(f64::INFINITY, f64::min);
        let ceiling = heights.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - floor;
        if ceiling.is_nan() || ceiling <= 0.0 {
            return None;
        }
        let bins = 40;
        let (mut tv, mut v) = (vec![0.0; bins], vec![0.0; bins]);
        let t = &flow.scalars[self.temperature].field.cells;
        let vol = m.mesh.cell_volumes();
        for (c, x) in m.mesh.cell_centres().iter().enumerate() {
            if self.in_fire[c] {
                continue;
            }
            let k = (((dot(*x, self.up) - floor) / ceiling * bins as f64) as usize).min(bins - 1);
            tv[k] += t[c] * vol[c];
            v[k] += vol[c];
        }
        let (z, temps): (Vec<f64>, Vec<f64>) = (0..bins).filter(|&k| v[k] > 0.0).map(|k| ((k as f64 + 0.5) * ceiling / bins as f64, tv[k] / v[k])).unzip();
        fc::janssens_tran(&z, &temps, ceiling)
    }

    /// Notes for the end of a run.
    pub fn report_lines(&self, flow: &Simple) -> Vec<String> {
        let mut lines = Vec::new();
        let rad = if self.radiates { "into the radiation" } else { "left out: no radiation model that carries it" };
        for f in &self.fires {
            let mut l = format!(
                "Fire {}: heat release rate {} now (peak {}), {:.0} % of it ({}) to the gas and {:.0} % as radiation ({rad}); fuel {} kg/s",
                f.name,
                fc::power(f.q),
                fc::power(f.curve.peak()),
                100.0 * (1.0 - f.chi_r),
                fc::power((1.0 - f.chi_r) * f.q),
                100.0 * f.chi_r,
                sig(f.q / f.heat_of_combustion)
            );
            if !self.steady {
                l.push_str(&format!("; {} MJ released so far", sig(f.released / 1e6)));
            }
            if !f.note.is_empty() {
                l.push_str(&format!("; {}", f.note));
            }
            if !f.opening.is_empty() {
                l.push_str(&format!("; {}", f.opening));
            }
            // D*/δx with the fire's own cells: 4 to 16 in the validation of NUREG-1824 (vol. 7)
            let dx = (f.volume / f.cells.len() as f64).cbrt();
            let d_star = fc::characteristic_diameter(f.curve.peak(), self.rho_ref, self.rho_cp / self.rho_ref, self.t_amb, 9.81);
            l.push_str(&format!("; D* {d_star:.2} m, D*/δx {:.1} with its cells of {dx:.3} m (4 to 16 resolves a plume, NUREG-1824)", d_star / dx));
            lines.push(l);
        }
        if self.hottest[0].is_finite() {
            let h = &self.hottest;
            lines.push(format!("Fire: hottest gas {:.0} K ({:.0} °C) at ({:.2}, {:.2}, {:.2}) m, t = {:.1} s", h[0], h[0] - 273.15, h[1], h[2], h[3], h[4]));
        }
        if self.murkiest[0].is_finite() && self.murkiest[0] < fc::VISIBILITY_MAX {
            let v = &self.murkiest;
            lines.push(format!(
                "Fire: lowest visibility outside the fires {:.1} m for reflecting signs ({:.1} m for lit ones) at ({:.2}, {:.2}, {:.2}) m, t = {:.1} s",
                v[0],
                v[0] * fc::SIGN_LIGHT_EMITTING / fc::SIGN_REFLECTING,
                v[1],
                v[2],
                v[3],
                v[4]
            ));
        }
        match self.layer(flow) {
            Some(l) if l.upper > l.lower + 1.0 => lines.push(format!(
                "Fire: smoke layer {:.2} m above the floor (Janssens & Tran, over the domain's mean temperature profile outside the fires), upper layer {:.0} K, lower {:.0} K",
                l.height, l.upper, l.lower
            )),
            Some(_) => lines.push("Fire: no smoke layer yet (the gas under the ceiling is no warmer than near the floor)".to_string()),
            None => {}
        }
        if !self.steady {
            let (mut worst, mut at) = (0.0, 0usize);
            for (c, d) in self.fed.iter().enumerate() {
                if !self.in_fire[c] && *d > worst {
                    (worst, at) = (*d, c);
                }
            }
            if worst > 0.0 {
                let x = flow.m.mesh.cell_centres()[at];
                lines.push(format!("Fire: highest fractional effective dose outside the fires {worst:.3} (Purser; 1 incapacitates) at ({:.2}, {:.2}, {:.2}) m", x[0], x[1], x[2]));
            }
        }
        if let Some(o2) = self.smoke(flow).o2_percent {
            for f in &self.fires {
                let (mut s, mut v) = (0.0, 0.0);
                let vol = flow.m.mesh.cell_volumes();
                for &c in &f.cells {
                    s += o2[c] * vol[c];
                    v += vol[c];
                }
                let mean = s / v.max(1e-300);
                if mean < 15.0 {
                    lines.push(format!("Fire {}: the air at the fire holds {mean:.1} vol-% oxygen; a real fire would burn less there (ventilation-limited), but this model keeps the heat release rate you gave", f.name));
                }
            }
        }
        lines
    }

    /// Write the fires' state (energy released, dose, extremes).
    pub fn save(&self, w: &mut Writer) {
        w.f64s("fire.released", &self.fires.iter().map(|f| f.released).collect::<Vec<f64>>());
        w.f64s("fire.fed", &self.fed);
        w.f64s("fire.hottest", &self.hottest);
        w.f64s("fire.murkiest", &self.murkiest);
    }

    /// Read what [`FireRun::save`] wrote (a checkpoint without fires starts them afresh).
    pub fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        if !r.has("fire.released") {
            return Ok(());
        }
        let released = r.f64s("fire.released")?;
        for (f, e) in self.fires.iter_mut().zip(released) {
            f.released = e;
        }
        r.f64s_into("fire.fed", &mut self.fed)?;
        let h = r.f64s("fire.hottest")?;
        let m = r.f64s("fire.murkiest")?;
        if h.len() == 5 && m.len() == 5 {
            self.hottest.copy_from_slice(&h);
            self.murkiest.copy_from_slice(&m);
        }
        Ok(())
    }
}

/// A number with three significant digits (an exponent for very small or large ones).
fn sig(x: f64) -> String {
    let a = x.abs();
    if a == 0.0 || !a.is_finite() {
        return format!("{x}");
    }
    if !(1e-3..1e6).contains(&a) {
        return format!("{x:.2e}");
    }
    let decimals = (2 - a.log10().floor() as i32).max(0) as usize;
    format!("{x:.decimals$}")
}
