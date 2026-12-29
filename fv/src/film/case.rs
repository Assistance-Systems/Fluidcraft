// SPDX-License-Identifier: AGPL-3.0-or-later
//! The liquid film of a case: built from the physics' film settings on the solver's mesh, given
//! the gas's shear and pressure on its walls after every iteration of the flow, stepped with the
//! flow's time steps, and shown as fields on the walls. With its heat on ([`super::heat`]) it
//! also takes the gas's temperature, heat transfer coefficient and vapour next to its walls; in
//! a run in time it gives the gas back its surface temperature on the wall faces and its vapour
//! as a source in the cells next to them (two-way), in a steady run it only takes (one-way).

#![allow(clippy::result_large_err)]

use super::heat::{Coupling, HeatSettings, Icing, WallHeat};
use super::{Beyond, FilmLink, FilmLiquid, FilmMesh, FilmRun};
use crate::simple::Simple;
use crate::V3;
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::film_heat as fh;
use fluidcraft_case::issue::NodePath;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Material, ThermalBc};
use fluidcraft_case::solver::SolverError;
use fluidcraft_mesh::geom::{dot, norm, scale, sub};
use fluidcraft_mesh::{PatchKind, PolyMesh};

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// The film's fields on the walls: name, unit, components (the temperature only with heat on;
/// the surface temperature with the film's heat on, its evaporation rate with evaporation, the
/// ice with icing).
pub const FIELDS: [(&str, &str, usize); 10] = [
    ("Film thickness", "m", 1),
    ("Film velocity", "m/s", 3),
    ("Film mass per area", "kg/m²", 1),
    ("Film deposition rate", "kg/(m²·s)", 1),
    ("Film temperature", "K", 1),
    ("Film surface temperature", "K", 1),
    ("Film evaporation rate", "kg/(m²·s)", 1),
    ("Ice thickness", "m", 1),
    ("Ice mass per area", "kg/m²", 1),
    ("Freezing fraction", "1", 1),
];

/// The film of physics `phys` on `mesh` (the mesh the flow is solved on), with the case boundary
/// of each of its patches (`boundaries`, as the solver binds them; a patch without one, such as
/// an overset hand-over, is a side the film may leave to). None when the physics has no film or
/// the film is on no wall.
///
/// A rim of the film (an edge of its walls that no other film wall shares) is closed where it
/// meets a symmetry plane, a slip wall or the front and back of a 2D mesh, and open elsewhere:
/// the film leaves there, and the liquid fed in at that boundary comes in there.
pub fn build(phys: &Continuum, mesh: &PolyMesh, boundaries: &[(String, Boundary)], pnode: &str) -> Result<Option<FilmLink>, SolverError> {
    let Some(f) = phys.film.as_ref() else {
        return Ok(None);
    };
    if f.walls.is_empty() {
        return Ok(None);
    }
    let node = format!("{pnode}/film");
    if let Some(p) = f.problem() {
        return Err(err(p, &node, "fix the film's settings (film.set)"));
    }
    let walls: Vec<String> = f.walls.iter().map(|w| w.boundary.clone()).collect();
    let n = mesh.patches().len();
    let mut film = vec![None; n];
    let mut beyond = vec![Beyond::Closed; n];
    let mut sides: Vec<String> = vec![];
    let mut side = |name: &str| -> u16 {
        match sides.iter().position(|s| s == name) {
            Some(k) => k as u16,
            None => {
                sides.push(name.to_string());
                (sides.len() - 1) as u16
            }
        }
    };
    for (k, p) in mesh.patches().iter().enumerate() {
        if p.kind == PatchKind::Empty {
            continue;
        }
        match boundaries.iter().find(|(name, _)| *name == p.name).map(|(_, b)| b) {
            Some(b) => {
                let wall = matches!(b.kind, BoundaryKind::Wall { slip: false });
                if let (true, Some(w)) = (wall, walls.iter().position(|w| *w == b.name)) {
                    film[k] = Some(w as u16);
                } else if !matches!(b.kind, BoundaryKind::Symmetry | BoundaryKind::Wall { slip: true }) {
                    beyond[k] = Beyond::Open(side(&b.name));
                }
            }
            None => beyond[k] = Beyond::Open(side(&p.name)),
        }
    }
    let mesh_film = FilmMesh::new(mesh, &film, walls.clone(), &beyond, sides);
    let liquid = FilmLiquid { density: f.density, viscosity: f.liquid.viscosity, surface_tension: f.liquid.surface_tension, temperature: f.liquid.temperature };
    let mut run = FilmRun::new(mesh_film, liquid, phys.gravity.unwrap_or([0.0; 3]));
    run.courant = f.courant_value();
    run.settle_steps = f.settle_limit();
    run.with_heat = phys.energy.is_some();
    let missing: Vec<&str> = walls.iter().enumerate().filter(|(w, _)| !film.contains(&Some(*w as u16))).map(|(_, name)| name.as_str()).collect();
    if !missing.is_empty() {
        run.notes.push(format!("the liquid film is set on {}, which has no faces in the mesh of this region: no film there", missing.join(", ")));
    }
    // the film's heat, evaporation and icing: its walls' own thermal conditions under it (the
    // gas's properties and the coupling come with `couple`, once the flow has its scalars)
    if fh::thermal(f) {
        let wall_heat = |name: &str| match boundaries.iter().find(|(_, b)| b.name == name).and_then(|(_, b)| b.thermal) {
            Some(ThermalBc::Temperature { value }) => WallHeat::Temperature(value),
            Some(ThermalBc::HeatFlux { value }) => WallHeat::Flux(value),
            _ => WallHeat::Adiabatic,
        };
        let icing = f.icing.as_ref().map(|i| Icing { ice: i.ice, salinity: i.salinity, entrapment: i.entrapment_value(), duration: i.duration_value() });
        run.attach_heat(HeatSettings {
            liquid: f.liquid.clone(),
            density: f.density,
            conductivity: fh::heat_of(f).conductivity,
            evaporation: f.evaporation.is_some(),
            icing,
            walls: walls.iter().map(|w| wall_heat(w)).collect(),
        });
    }
    for (w, fw) in f.walls.iter().enumerate() {
        if fw.initial_thickness > 0.0 {
            run.set_initial(w, fw.initial_thickness);
        }
        if fw.initial_ice > 0.0 && f.icing.is_some() {
            run.set_initial_ice(w, fw.initial_ice);
        }
    }
    for feed in &f.feeds {
        let fed = match run.mesh.sides.iter().position(|s| *s == feed.boundary) {
            Some(k) => run.add_feed(k, feed.mass_flow),
            None => false,
        };
        if !fed && feed.mass_flow > 0.0 {
            run.notes.push(format!(
                "the liquid fed in at {} does not reach the film: {} shares no open edge with the film's walls (feeds come in over the edges a film wall shares with an inlet, outlet or wall without film)",
                feed.boundary, feed.boundary
            ));
        }
    }
    Ok(Some(FilmLink::new(run)))
}

/// Give the film the gas's shear (`shear`: the wall shear stress over density of the no-slip
/// wall faces, as [`Simple::wall_shear`] gives it) and pressure on its walls; `rho` is the gas's
/// density. With the film's heat on, also the gas's temperature, heat and mass transfer
/// coefficients and vapour next to its walls.
pub fn gas_loads(link: &FilmLink, flow: &Simple, shear: &[(usize, V3)], rho: f64) {
    let mut run = link.lock();
    let n = run.n_cells();
    let mut tau = vec![[0.0; 3]; n];
    for (f, t) in shear {
        if let Some(c) = run.mesh.cell_of_face(*f) {
            tau[c] = t.map(|v| v * rho);
        }
    }
    let ni = flow.m.n_internal();
    let p: Vec<f64> = run.mesh.faces.iter().map(|&f| flow.p.boundary.get(f - ni).copied().unwrap_or(0.0) * rho).collect();
    run.set_gas(&tau, &p);
    gas_heat(&mut run, flow);
}

/// The fastest inlet's speed among `boundaries`, m/s.
fn fastest_inlet(boundaries: &[(String, Boundary)]) -> f64 {
    boundaries.iter().filter_map(|(_, b)| if let BoundaryKind::Inlet { speed, .. } = b.kind { Some(speed.abs()) } else { None }).fold(0.0, f64::max)
}

/// Couple the heat of the film `link` (when it has its heat on) to the flow: the gas's
/// temperature scalar (and water vapour, with it in the mixture), its properties, the kinetic
/// heating of icing, and in a `transient` run the film's surface temperature on its walls' faces
/// (their temperature condition becomes a given value, set every iteration) except on
/// `excluded` faces (those shared with a conducting solid). `rho_cp` is the gas's ρ c_p, None
/// without the energy equation.
#[allow(clippy::too_many_arguments)]
pub fn couple(
    link: &FilmLink,
    flow: &mut Simple,
    phys: &Continuum,
    mat: &Material,
    boundaries: &[(String, Boundary)],
    rho_cp: Option<f64>,
    transient: bool,
    excluded: &[usize],
    pnode: &str,
) -> Result<(), SolverError> {
    let Some(f) = phys.film.as_ref() else { return Ok(()) };
    let mut run = link.lock();
    if run.thermal.is_none() {
        return Ok(());
    }
    let node = format!("{pnode}/film");
    let what = if f.icing.is_some() {
        "icing"
    } else if f.evaporation.is_some() {
        "evaporation"
    } else {
        "heat exchange"
    };
    let (Some(ti), Some(rho_cp)) = (flow.scalar_index("T"), rho_cp) else {
        return Err(err(
            format!("the liquid film's {what} needs the energy equation, which gives the gas's temperature next to the film"),
            &node,
            "switch heat on in the physics (energy.set)",
        ));
    };
    let vapour = if f.evaporation.is_some() { flow.scalar_index("H2O mass fraction") } else { None };
    let pressure = match phys.density {
        fluidcraft_case::species::DensityModel::IdealGas { reference_pressure } => reference_pressure,
        _ => fluidcraft_case::droplets::ATMOSPHERE,
    };
    let (humidity, auto) = f.evaporation.as_ref().map_or((0.0, false), |e| e.humidity(f.icing.is_some()));
    // the kinetic heating of icing: r V²/(2 c_p) with the airspeed far upstream
    let recovery = match &f.icing {
        Some(i) => {
            let speed = i.airspeed.unwrap_or_else(|| fastest_inlet(boundaries));
            let pr = mat.prandtl().unwrap_or(0.71);
            let cp = mat.thermal.map_or(1005.0, |t| t.specific_heat);
            fh::kinetic_heating(speed, cp, fh::recovery_factor(pr, phys.turbulence != fluidcraft_case::setup::Turbulence::Laminar))
        }
        None => 0.0,
    };
    // the faces the film gives its surface temperature to: all of them in a run in time, but
    // those of walls shared with a conducting solid (their temperature is the solid's)
    let mut coupled = vec![transient; run.n_cells()];
    let mut skipped = vec![];
    for (c, &face) in run.mesh.faces.iter().enumerate() {
        if excluded.contains(&face) {
            coupled[c] = false;
            let w = &run.mesh.walls[run.mesh.wall[c] as usize];
            if !skipped.contains(w) {
                skipped.push(w.clone());
            }
        }
    }
    if transient {
        let patches: Vec<Vec<usize>> = flow.m.mesh.patches().iter().map(|p| p.faces().collect()).collect();
        for (k, faces) in patches.into_iter().enumerate() {
            if !faces.is_empty() && faces.iter().all(|&face| run.mesh.cell_of_face(face).is_some_and(|c| coupled[c])) {
                flow.fix_scalar_patch(ti, k);
            } else {
                for face in faces {
                    if let Some(c) = run.mesh.cell_of_face(face) {
                        coupled[c] = false;
                    }
                }
            }
        }
    }
    let alpha = flow.scalars[ti].spec.diffusivity;
    let th = run.thermal.as_mut().unwrap();
    th.recovery = recovery;
    th.coupling = Some(Coupling { temperature: ti, vapour, rho_cp, alpha, rho: mat.density, pressure, humidity, two_way: transient, coupled });
    if !skipped.is_empty() {
        run.notes.push(format!(
            "the liquid film on {} shares its wall with a conducting solid: the film takes the gas's heat there, but the gas keeps the solid's temperature",
            skipped.join(", ")
        ));
    }
    if f.evaporation.is_some() && vapour.is_none() {
        run.notes.push(format!(
            "the liquid film evaporates into a gas of fixed humidity, {:.0} %{}: its vapour leaves the run (add water vapour to a gas mixture to carry it)",
            100.0 * humidity,
            if auto { " (automatic)" } else { "" }
        ));
    }
    if !transient {
        run.notes.push(
            "the liquid film's heat settles at the end of the steady run under the gas's flow: the gas does not feel the film's heat and vapour (run in time for that)".into(),
        );
    }
    drop(run);
    gas_heat(&mut link.lock(), flow);
    Ok(())
}

/// The gas next to each film cell, for the film's heat: its temperature, its heat transfer
/// coefficient h_g = ρ_ref c_p D_w / d_n (D_w over ρ_ref, of the energy equation's wall treatment),
/// the mass-transfer coefficient of the Chilton–Colburn analogy h_g/(ρ c_p Le^(2/3)), a velocity
/// (ρ the gas's at the wall), and its vapour density (its water vapour, or the fixed humidity).
fn gas_heat(run: &mut FilmRun, flow: &Simple) {
    let faces = run.mesh.faces.clone();
    let Some(th) = run.thermal.as_mut() else { return };
    let Some(cp) = th.coupling.clone() else { return };
    let m = &flow.m;
    let ni = m.n_internal();
    let (own, sf, fc, cc) = (m.mesh.owner(), m.mesh.face_areas(), m.mesh.face_centres(), m.mesh.cell_centres());
    let t = &flow.scalars[cp.temperature].field.cells;
    let liquid = th.settings.liquid.clone();
    for (c, &f) in faces.iter().enumerate() {
        let o = own[f];
        let a = norm(sf[f]);
        let n = scale(sf[f], 1.0 / a.max(1e-300));
        let dn = dot(sub(fc[f], cc[o]), n).abs().max(1e-300);
        let u = flow.wall_diffusivity(cp.temperature, f - ni) / dn;
        let tg = t[o];
        th.gas_t[c] = tg;
        th.htc[c] = cp.rho_cp * u;
        let lewis = cp.alpha / liquid.diffusivity_at(tg, cp.pressure).max(1e-300);
        let r = flow.density.as_ref().map_or(1.0, |d| d.boundary[f - ni]);
        th.mass_transfer[c] = u / r / lewis.max(1e-12).powf(2.0 / 3.0);
        th.vapour[c] = match cp.vapour {
            Some(i) => flow.scalars[i].field.cells[o].clamp(0.0, 1.0) * cp.rho * flow.density.as_ref().map_or(1.0, |d| d.cells[o]),
            None => fh::vapour_density(cp.humidity * fh::liquid_vapour_pressure(&liquid, tg, 0.0), tg, liquid.molar_mass),
        };
    }
}

/// Before each iteration of a run in time: the gas's temperature on the film's wall faces is
/// the film's surface temperature (less the kinetic heating, which the gas's energy equation
/// does not have: the gas then takes h_g (T_s − T_g − T_r) from the film).
pub fn to_gas(link: &FilmLink, flow: &mut Simple) {
    let mut run = link.lock();
    let Some(cp) = run.thermal.as_ref().and_then(|t| t.coupling.clone()) else { return };
    if !cp.two_way {
        return;
    }
    gas_heat(&mut run, flow);
    let ts = run.surface_temperatures();
    let recovery = run.thermal.as_ref().map_or(0.0, |t| t.recovery);
    let ni = flow.m.n_internal();
    let field = &mut flow.scalars[cp.temperature].field;
    for (c, &f) in run.mesh.faces.iter().enumerate() {
        if cp.coupled[c] && ts[c].is_finite() {
            field.boundary[f - ni] = ts[c] - recovery;
        }
    }
}

/// At the start of a time step of `dt` seconds: the vapour the film gave off over the last one
/// goes into the gas's water vapour in the cells next to its walls (a mass source, and a source
/// of the gas's density with it), so that the water the film loses is the water the gas gains.
/// It adds to the sources the gas mixture's releases set afresh just before, every step
/// ([`crate::species::GasRun::set_releases`]: the vapour's scalar exists only with a mixture).
pub fn vapour_to_gas(link: &FilmLink, flow: &mut Simple, dt: f64) {
    let run = link.lock();
    let Some(th) = run.thermal.as_ref() else { return };
    let Some(cp) = th.coupling.as_ref() else { return };
    let (true, Some(i)) = (cp.two_way, cp.vapour) else { return };
    if dt.is_nan() || dt <= 0.0 || th.vapour_out.iter().all(|m| *m == 0.0) {
        return;
    }
    let n = flow.m.n_cells();
    let vol = flow.m.mesh.cell_volumes().to_vec();
    let own = flow.m.mesh.owner();
    let mut src = vec![0.0; n];
    for (c, &f) in run.mesh.faces.iter().enumerate() {
        let o = own[f];
        // kg/(m³ s) over the reference density
        src[o] += th.vapour_out[c] / (dt * cp.rho * vol[o]);
    }
    let cs = flow.scalars[i].cell_source.get_or_insert_with(|| vec![0.0; n]);
    for (a, b) in cs.iter_mut().zip(&src) {
        *a += b;
    }
    if let Some(d) = flow.density.as_mut() {
        for (a, b) in d.mass_source.iter_mut().zip(&src) {
            *a += b;
        }
    }
}

/// The film's fields on the walls, for scenes.
pub fn field_infos(link: &FilmLink) -> Vec<FieldInfo> {
    let run = link.lock();
    let heat = run.with_heat;
    let shown: Vec<&str> = run.heat_fields().iter().map(|f| f.0).collect();
    FIELDS
        .iter()
        .take(5)
        .filter(|(name, _, _)| heat || *name != "Film temperature")
        .chain(FIELDS.iter().skip(5).filter(|(name, _, _)| shown.contains(name)))
        .map(|(name, unit, k)| FieldInfo { name: (*name).into(), unit: (*unit).into(), components: *k })
        .collect()
}

/// The values of the film's field `name` on the `n_boundary` boundary faces of the mesh (NaN
/// where there is no film), None for another name.
pub fn field_values(link: &FilmLink, name: &str, n_boundary: usize) -> Option<Vec<f64>> {
    if !FIELDS.iter().any(|f| f.0 == name) {
        return None;
    }
    link.lock().fields(n_boundary).into_iter().find(|f| f.0 == name).map(|f| f.3)
}

/// The values of the film's field `name` in the cells next to its walls (NaN in the others), for
/// scenes, which colour a wall by the cells beside it, as they do the wall y+. A cell beside
/// several film faces takes the values of the one with the thickest film. `owner` is the owner
/// cell of each face of the mesh. None for another name.
pub fn cell_values(link: &FilmLink, name: &str, owner: &[usize], n_cells: usize) -> Option<Vec<f64>> {
    if !FIELDS.iter().any(|f| f.0 == name) {
        return None;
    }
    let run = link.lock();
    let ni = run.mesh.n_internal;
    let nb = owner.len().saturating_sub(ni);
    let (_, _, k, faces) = run.fields(nb).into_iter().find(|f| f.0 == name)?;
    let h = run.thickness();
    let mut thickest = vec![f64::NEG_INFINITY; n_cells];
    let mut v = vec![f64::NAN; k * n_cells];
    for (c, &f) in run.mesh.faces.iter().enumerate() {
        let (Some(&o), Some(b)) = (owner.get(f), f.checked_sub(ni)) else {
            continue;
        };
        if o < n_cells && b < nb && h[c] >= thickest[o] {
            thickest[o] = h[c];
            v[k * o..k * o + k].copy_from_slice(&faces[k * b..k * b + k]);
        }
    }
    Some(v)
}
