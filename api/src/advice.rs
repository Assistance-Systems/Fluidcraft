// SPDX-License-Identifier: AGPL-3.0-or-later
//! The best-practice advisor on a session: what [`fluidcraft_advisor`] needs to know about the
//! case, the part and the latest run ([`facts`]), and the session's full issue list with the
//! advice merged in and accepted deviations applied ([`Session::issues`]).

use crate::report_table::End;
use crate::run::RunState;
use crate::session::Session;
use fluidcraft::case::{converged_default, Case, CaseIssue, Logic, MeshKind, PolySource, RunKind, SolverMethod, StopCriterion, StopKind};
use fluidcraft_advisor::{DomainFacts, Facts, Flow, FvMesh, FvSource, PlannedLayers, InletFacts, JoinFacts, Lattice, Physics, RheologyFacts, RunFacts, SeaFacts, SolidFacts, SolverKind, StaleRun, StoppingFacts, StreamFacts, StudyFacts, TimeFacts, WaveFacts, YPlus, ZoneFacts};
use fluidcraft_advisor::{FsiFacts, FsiRecord};
use fluidcraft_advisor::AcousticFacts;
use fluidcraft_case::left_out::Runner;
use fluidcraft_case::regime::Passage;
use fluidcraft_case::setup::{BoundaryKind, Phases};
use serde_json::json;
use std::path::Path;

mod blades;
mod eulerian;
mod evaporation;
mod even;
mod film;
mod fins;
mod phase_change;
mod fire;
mod mixture;
mod porous;
mod radiating;
mod reactions;
mod roughness;
mod thin;
pub(crate) mod settling;
mod vegetation;
mod wind_site;

/// Free length of the lattice Boltzmann tunnel in frontal sizes towards −X, +X and the other
/// sides, when it sizes its tunnel itself ([`fluidcraft::tunnel::extents`]).
const LBM_TUNNEL: (f64, f64, f64) = (2.0, 5.0, 1.5);

/// What the advisor knows about the case as it is now, the part of size `part` (metres) and the
/// latest run (`run`, only when it was made from this setup).
pub fn facts(case: &Case, part: Option<[f64; 3]>, run: Option<RunFacts>, study: StudyFacts) -> Facts {
    let mut c = case.clone();
    c.sync_setup();
    let solver = match c.solver.method {
        SolverMethod::Lbm { .. } => SolverKind::Lbm,
        SolverMethod::FvRans { .. } | SolverMethod::FvDensity { .. } => SolverKind::Fv,
    };
    let region = c.setup.regions.get(0);
    // the fluid inside the parts flows through passages: there is no body in a stream and no box
    // around it, and what a length is asked for takes the passages' hydraulic diameter
    let inside = c.fluid_inside().then(|| crate::inside::passages_of(&c)).flatten();
    let part = part.filter(|_| !c.fluid_inside());
    let phys = region.and_then(|r| c.setup.physics.by_name(&r.physics)).or(c.setup.physics.get(0));
    let inlet = region.and_then(|r| {
        r.boundaries.iter().find_map(|b| match b.kind {
            BoundaryKind::Inlet { speed, .. } => Some((r, b, speed)),
            _ => None,
        })
    });
    let (speed, nu) = match solver {
        SolverKind::Lbm => (c.tunnel.speed, c.tunnel.nu),
        SolverKind::Fv => {
            let nu = phys
                .map(|p| match &p.phases {
                    Phases::Single { material } => material.clone(),
                    Phases::FreeSurface { liquid, .. } => liquid.clone(),
                })
                .and_then(|m| c.setup.material(&m).map(|m| m.nu()))
                .unwrap_or(c.tunnel.nu);
            // a compressible region's speed is its free stream's
            let speed = region.and_then(|r| c.setup.free_stream(r)).map(|f| f.speed());
            let passage = inside.and_then(|p| p.fastest).map(|f| f.0);
            // (no wind passes the parts: what rises or spreads by itself has no speed to go by before the run)
            let still = (c.in_still_fluid() || region.is_some_and(|r| crate::still_air::nothing_blows(&c, r))).then_some(0.0);
            (passage.or(speed).or(inlet.map(|i| i.2)).or(still).unwrap_or(c.tunnel.speed), nu)
        }
    };
    let sea = region.and_then(|r| r.sea_mesh.as_ref().map(|m| SeaFacts { region: r.name.clone(), mesh: m.clone() }));
    // a non-Newtonian fluid: its Reynolds number takes the viscosity it has at the flow's shear
    // rate (Metzner & Reed 1955), over the body's length
    let rheology = phys
        .and_then(|p| match &p.phases {
            Phases::Single { material } => c.setup.material(material.as_str()),
            Phases::FreeSurface { .. } => None,
        })
        .filter(|m| m.non_newtonian.is_some())
        .map(|m| RheologyFacts { material: m, speed, length: part.map(|s| s[0]).or(inside.map(|p| p.fastest.map_or(p.diameter, |f| f.1))).filter(|l| l.is_finite() && *l > 0.0) });
    let nu = match rheology.as_ref().and_then(|r| Some((r.metzner_reed()?.0, r.material.density))) {
        Some((mu, rho)) if solver == SolverKind::Fv && rho > 0.0 => mu / rho,
        _ => nu,
    };
    // the part's projected area along the flow, the one its coefficients divide by (a ball blocks
    // π/4 of its bounding box); the bounding box, an upper bound, when the part cannot be read
    let projected = part.and_then(|_| crate::fv::part_reference(&c)).map(|r| r.frontal_area).filter(|a| a.is_finite() && *a > 0.0);
    // a sea case's body length is the hull's; the free stream comes from the drop, not an inlet
    let flow = part.filter(|s| s.iter().all(|v| v.is_finite() && *v > 0.0) && sea.is_none() && speed > 0.0 && nu > 0.0).map(|s| Flow {
        speed,
        nu,
        length: s[0],
        frontal: s[1].max(s[2]),
        frontal_area: projected.unwrap_or(s[1] * s[2]),
    });
    let passage = inside.and_then(|p| p.fastest).filter(|_| nu > 0.0).map(|(speed, diameter)| Passage { speed, nu, diameter });
    let physics = phys.map(|p| Physics {
        name: p.name.clone(),
        time: p.time,
        turbulence: p.turbulence,
        wall_treatment: p.wall_treatment,
        free_surface: p.free_surface(),
        moving_body: c.setup.moving_bodies(),
    });
    let mesh = c.active_mesh();
    // what a lattice run costs, and whether its grid can resolve the flow: the preflight's own
    // estimate, whose `under_resolved` is what the case's `derived.les` and Studio's preflight say
    let estimate = match (solver, part) {
        (SolverKind::Lbm, Some(size)) => Some(fluidcraft::preflight::estimate(&c.tunnel_opts(), &c.stopping, size, c.gpu())),
        _ => None,
    };
    // the lattice's own tunnel round the part
    let own = part.map(|s| (fluidcraft::tunnel::extents(s, c.tunnel_opts().domain.as_ref().filter(|d| d.automatic)), s));
    let lattice = match mesh.map(|m| (&m.name, &m.kind)) {
        Some((name, MeshKind::Lattice { cells })) if solver == SolverKind::Lbm => Some(Lattice {
            mesh: name.clone(),
            cells_across: *cells,
            upstream: LBM_TUNNEL.0,
            downstream: LBM_TUNNEL.1,
            sides: LBM_TUNNEL.2,
            cross_section: own.map_or(0.0, |(e, s)| (s[1] + e[1][0] + e[1][1]) * (s[2] + e[2][0] + e[2][1])),
            on_ground: own.is_some_and(|(e, _)| e[2][0] == 0.0),
            les_at_reynolds: estimate.as_ref().filter(|e| e.under_resolved).map(|e| e.reynolds),
            wall_law: estimate.as_ref().is_some_and(|e| e.wall_law),
        }),
        _ => None,
    };
    let automated = c.meshes.iter().find(|m| matches!(m.kind, MeshKind::Polyhedral { source: PolySource::Automated { .. } })).map(|m| m.name.clone());
    let fv_mesh = match mesh.map(|m| (&m.name, &m.kind)) {
        Some((name, MeshKind::Polyhedral { source })) if solver == SolverKind::Fv => Some(FvMesh {
            mesh: name.clone(),
            source: match source {
                PolySource::Block { .. } => FvSource::Block,
                PolySource::File { .. } => FvSource::File,
                PolySource::Automated { .. } => FvSource::Automated,
            },
            automated_alternative: automated,
            layers: match source {
                PolySource::Automated { controls, .. } => Some(planned_layers(controls, flow.as_ref(), passage.as_ref())),
                _ => None,
            },
            thin: match source {
                PolySource::Automated { base_size, controls, .. } => thin::parts(&c, *base_size, controls),
                _ => None,
            },
        }),
        _ => None,
    };
    // the domain around the part, in its largest size: an automated mesh's, or the lattice
    // tunnel's when you set the region's domain (its own tunnel is in `lattice`)
    let automated_mesh = fv_mesh.as_ref().is_some_and(|m| m.source == FvSource::Automated);
    let lattice_domain = solver == SolverKind::Lbm && c.is_tunnel_region() && region.is_some_and(|r| !r.domain.automatic);
    let domain = match (region, part) {
        (Some(r), Some(s)) if r.sea_mesh.is_none() && (automated_mesh || lattice_domain) && fluidcraft_case::setup::part_length(s) > 0.0 => {
            let e = r.domain.metres(s);
            let l = fluidcraft_case::setup::part_length(s);
            Some(DomainFacts {
                region: r.name.clone(),
                x_min: e[0][0] / l,
                x_max: e[0][1] / l,
                y_min: e[1][0] / l,
                y_max: e[1][1] / l,
                z_min: e[2][0] / l,
                z_max: e[2][1] / l,
                body: l,
                cross_section: (s[1] + e[1][0] + e[1][1]) * (s[2] + e[2][0] + e[2][1]),
                size: s,
            })
        }
        _ => None,
    };
    let inlet_speed = inlet.map_or(0.0, |i| i.2);
    let inlet = inlet.and_then(|(r, b, _)| {
        let intensity = b.inflow_intensity()?;
        b.turbulence.as_ref().map(|t| InletFacts { region: r.name.clone(), boundary: b.name.clone(), intensity, viscosity_ratio: t.viscosity_ratio.value, wind: b.wind.is_some() })
    });
    let user_dt = phys.filter(|p| p.time_step.locked && p.time_step.value > 0.0).map(|p| p.time_step.value);
    let flow_throughs = c.stopping.iter().filter(|s| s.enabled && s.logic == Logic::Or).find_map(|s| match s.kind {
        StopKind::FlowThroughs { passes } => Some(passes),
        _ => None,
    });
    let watched: Vec<String> = c
        .stopping
        .iter()
        .filter(|s| s.enabled)
        .filter_map(|s| s.kind.report().map(str::to_string))
        .collect();
    // the drag coefficient (or the first coefficient, else the first force) to watch, and of a fire in still air what is measured in the flow
    let measured = crate::still_air::measured(&c);
    let pick = measured.first().copied().or_else(|| c.headline_report()).or_else(|| c.reports.iter().find(|r| c.has_its_sides(r)));
    let suggest = pick.map(|r| {
        // the advice is for steady runs, which count iterations: the shared default
        let kind = converged_default(&r.name, RunKind::Steady, None);
        (r.name.clone(), json!({ "criterion": StopCriterion::new(kind) }))
    });
    let waves = phys.and_then(|p| {
        let w = p.waves.as_ref()?;
        let g = p.gravity.map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt()).unwrap_or(9.80665);
        let sea = region.and_then(|r| r.sea_mesh.as_ref());
        let zones = region
            .map(|r| {
                r.boundaries
                    .iter()
                    .filter(|b| matches!(b.kind, BoundaryKind::CalmSea { .. } | BoundaryKind::Outlet { .. } | BoundaryKind::WaveInlet))
                    .map(|b| ZoneFacts {
                        region: r.name.clone(),
                        boundary: b.name.clone(),
                        inlet: matches!(b.kind, BoundaryKind::WaveInlet),
                        length: b.damping.as_ref().map(|d| d.length.value),
                    })
                    .collect()
            })
            .unwrap_or_default();
        Some(WaveFacts {
            physics: p.name.clone(),
            wave: w.wave.clone(),
            depth: w.depth.or(sea.map(|m| m.domain_depth.value)),
            g,
            cell: sea.map(|m| (m.band_cell.value, m.band_cell.value)),
            zones,
        })
    });
    let solids = solid_facts(&c, phys, flow.as_ref(), part);
    let taken = solids.first().and_then(|s| s.h);
    let heat = phys
        .filter(|p| p.energy.is_some() || !p.scalars.is_empty())
        .map(|p| heat_facts(&c, p, region, flow.as_ref(), part.or(inside.map(|p| [p.diameter; 3])), inlet_speed, taken));
    let scale_resolving = phys.filter(|_| solver == SolverKind::Fv).and_then(|p| scale_resolving_facts(&c, p, domain.as_ref(), part, inlet_speed));
    // the structure coupled to the flow; a transient finite-volume run's time step is the
    // physics' own, or 1 ms when it has none
    let fsi = c.setup.fsi.iter().next().map(|x| {
        let transient = phys.is_some_and(|p| p.time == fluidcraft_case::setup::Time::Transient);
        let rho = phys.and_then(|p| match &p.phases {
            Phases::Single { material } => c.setup.material(material).map(|m| m.density),
            Phases::FreeSurface { .. } => None,
        });
        FsiFacts {
            coupling: x.clone(),
            physics: phys.map(|p| p.name.clone()).unwrap_or_default(),
            transient,
            dt: phys.filter(|_| transient).map(|p| if p.time_step.value > 0.0 { p.time_step.value } else { 1e-3 }),
            frequency: x.structure.first_frequency(),
            added_mass_ratio: rho.and_then(|r| x.structure.added_mass_ratio(r)),
            record: None,
            folded: false,
        }
    });
    let particles = phys.and_then(|p| crate::particles::advice_facts(&c.setup, p, speed, domain.as_ref().map(|d| d.cross_section)));
    let disks = disk_facts(&c, region, phys, speed);
    let cavitation = phys.and_then(|p| cavitation_facts(&c, p, part));
    let multiphase = phys.and_then(|p| multiphase_facts(&c, p, part));
    let species = phys.filter(|p| p.species.is_some() || !p.density.is_constant()).map(|p| species_facts(&c, p, region, mesh.map(|m| &m.kind)));
    let spray = phys.and_then(|p| crate::particles::spray_facts(&c.setup, p, speed, domain.as_ref().map(|d| d.cross_section)));
    let dem = phys.and_then(|p| crate::particles::dem_facts(&c.setup, p));
    let surface_zones = surface_zone_facts(&c, region);
    let surface_tension = phys.and_then(|p| surface_tension_facts(&c, p, region, part, user_dt));
    // the cells at the free surface, as the surface tension's facts find them
    let evaporation = phys.and_then(|p| evaporation::evaporation_facts(&c, p, region, surface_tension.as_ref().and_then(|s| s.cell), user_dt));
    let courant = phys.and_then(|p| courant_plan(&c, p, region, surface_tension.as_ref().and_then(|s| s.cell)));
    Facts {
        courant,
        surface_zones,
        surface_tension,
        disks,
        blades: blades::blade_facts(&c),
        scale_resolving,
        rheology,
        fsi,
        acoustics: acoustic_facts(&c, phys, part),
        heat,
        radiation: radiation_facts(&c, phys, region, part, inside),
        phase_change: phase_change::phase_change_facts(&c, phys, region, part),
        joins: joins_of(&c),
        particles,
        species,
        fire: fire::fire_facts(&c, phys, region, part, estimate.as_ref()),
        reactions: reactions::reaction_facts(&c, phys, part),
        spray,
        dem,
        ventilation: phys.and_then(|p| crate::ventilation::advice_facts(p, region)),
        pressure_solver: pressure_solver_facts(&c),
        two_d: two_d_facts(&c),
        broadband: phys.and_then(|p| crate::broadband::advice_facts(&c.setup, p)),
        solar: phys.and_then(|p| crate::solar::advice_facts(p, region)),
        mixture: phys.and_then(|p| mixture::mixture_facts(&c, p, part)),
        properties: phys.and_then(|p| fluidcraft_advisor::PropertyFacts::of(&c.setup, p)),
        eulerian: phys.and_then(|p| eulerian::eulerian_facts(&c, p, part)),
        stream: stream_of(&c),
        porous: porous::porous_facts(&c, part),
        vegetation: vegetation::vegetation_facts(&c, part),
        wind: wind_site::wind_facts(&c, part, flow.as_ref().map_or(0.0, |f| f.frontal_area)),
        rotation: fluidcraft_advisor::RotationFacts::of(&c.setup).map(|r| r.ending(run_end(&c, phys))),
        roughness: fluidcraft_advisor::RoughnessFacts::of(&c.setup),
        load_parts: load_part_facts(&c),
        curvature: fluidcraft_advisor::CurvatureFacts::of(&c.setup),
        mixing: fluidcraft_advisor::MixingFacts::of(&c.setup),
        turbulence_options: fluidcraft_advisor::TurbulenceOptionFacts::of(&c.setup),
        free_surface_scale: fluidcraft_advisor::FreeSurfaceScaleFacts::of(&c.setup),
        viscous_stress: fluidcraft_advisor::ViscousStressFacts::of(&c.setup),
        gas: gas_of(&c),
        waves,
        cavitation,
        multiphase,
        solver,
        flow,
        passage,
        physics,
        lattice,
        fv_mesh,
        mesh_quality: None,
        still_air: region.is_some_and(|r| crate::still_air::nothing_blows(&c, r)),
        domain,
        sea,
        inlet,
        time: {
            let a = c.solver.autosave();
            let expected_hours = estimate.as_ref().and_then(|e| e.seconds).map(|s| s / 3600.0);
            TimeFacts { user_dt, flow_throughs, autosave_minutes: a.every_minutes, autosave_steps: a.every_steps, expected_hours }
        },
        stopping: StoppingFacts { watched, suggest },
        study,
        run,
        solids,
        touching: touching_solids(&c),
        mooring: crate::mooring::advice_facts(&c.setup, phys),
        evaporation,
        film: phys.and_then(|p| film::film_facts(&c, p)),
        stale_run: None,
    }
}

/// The Courant number of a transient finite-volume run in physics `p` before it runs: the
/// fastest speed (inflow, free stream or starting velocity), the smallest cell the planned mesh
/// gives (an automated mesh's surface, wake and zone sizes; a sea mesh's band, entry and hull
/// zone), the cells at the free surface (`surface_cell`, else the sea mesh's band), the inner
/// iterations of a time step and the largest Courant number of adaptive time steps you set.
fn courant_plan(c: &Case, p: &fluidcraft_case::setup::Continuum, region: Option<&fluidcraft_case::setup::Region>, surface_cell: Option<f64>) -> Option<fluidcraft_advisor::CourantPlanFacts> {
    use fluidcraft_case::setup::{Time, TimeStepping};
    if p.time != Time::Transient || !matches!(c.solver.method, SolverMethod::FvRans { .. } | SolverMethod::FvDensity { .. }) {
        return None;
    }
    let stream = region.and_then(|r| c.setup.free_stream(r)).map_or(0.0, |f| f.speed());
    let speed = crate::fv::reference_speed(&c.setup, p).max(stream);
    let sea = region.and_then(|r| r.sea_mesh.as_ref());
    let planned = match c.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, controls, .. } }) if *base_size > 0.0 => {
            // inside the parts the cells are of one size from wall to wall, and there is no wake
            let wake = if c.fluid_inside() { 1.0 } else { 0.25 };
            let surface = controls.surface_size.map(|l| l.metres(*base_size));
            let surface = surface.unwrap_or_else(|| if c.fluid_inside() { *base_size } else { thin::surface_size(c, *base_size) });
            let wake = controls.wake_size.filter(|_| !c.fluid_inside()).map_or(base_size * wake, |l| l.metres(*base_size));
            Some(zones.iter().map(|z| z.size).fold(surface.min(wake), f64::min))
        }
        _ => None,
    };
    let sea_cell = sea.map(|m| [m.band_cell.value, m.entry_cell.value].into_iter().filter(|x| *x > 0.0).fold(f64::INFINITY, f64::min)).filter(|x| x.is_finite());
    // a time step the case check already judged on the generated mesh (above 5) is not told twice
    let cell = [planned, sea_cell].into_iter().flatten().filter(|x| *x > 0.0 && x.is_finite()).reduce(f64::min).filter(|_| c.courant_issue().is_none());
    let interface_cell = p.free_surface().then(|| surface_cell.or(sea.map(|m| m.band_cell.value))).flatten().filter(|x| *x > 0.0);
    let target_max = match (p.time_stepping.locked, p.time_stepping.value) {
        (true, TimeStepping::Adaptive { target_max_courant, .. }) => Some(target_max_courant),
        _ => None,
    };
    Some(fluidcraft_advisor::CourantPlanFacts {
        physics: p.name.clone(),
        free_surface: p.free_surface(),
        speed,
        cell,
        interface_cell,
        alpha_substeps: alpha_substeps(p),
        max_inner_iterations: fluidcraft::case::inner_iterations(&c.stopping).0,
        target_max,
    })
}

/// What the advisor needs about an LES or DES, or a transient run with time statistics, in
/// physics `p` (None for other runs): its settings, one flow-through time of an automated
/// domain around the part, and when the stopping criteria end the run. The Courant numbers of
/// the latest run come from [`Session::advice_facts`].
fn scale_resolving_facts(c: &Case, p: &fluidcraft_case::setup::Continuum, domain: Option<&DomainFacts>, part: Option<[f64; 3]>, speed: f64) -> Option<fluidcraft_advisor::ScaleResolvingFacts> {
    use fluidcraft_case::setup::Time;
    let settings = p.scale_resolving.clone().unwrap_or_default();
    let transient = p.time == Time::Transient;
    if p.free_surface() || !(p.turbulence.is_scale_resolving() || (transient && settings.statistics_on(false))) {
        return None;
    }
    // the automated domain's length along the flow, over the inlet speed
    let flow_through = match (domain, part) {
        (Some(d), Some(s)) if speed > 0.0 => Some((s[0] + (d.x_min + d.x_max) * d.body) / speed),
        _ => None,
    };
    let end_time = c
        .stopping
        .iter()
        .filter(|s| s.enabled && s.logic == Logic::Or)
        .filter_map(|s| match s.kind {
            StopKind::PhysicalTime { seconds } => Some(seconds),
            _ => None,
        })
        .reduce(f64::min);
    Some(fluidcraft_advisor::ScaleResolvingFacts { physics: p.name.clone(), turbulence: p.turbulence, settings, flow_through, end_time, courant: None })
}

/// When the stopping criteria end a run through time of physics `p`, s of simulated time: the
/// earliest physical time, or a number of steps at the physics' time step when it has one.
fn run_end(c: &Case, p: Option<&fluidcraft_case::setup::Continuum>) -> Option<f64> {
    let p = p.filter(|p| p.time == fluidcraft_case::setup::Time::Transient)?;
    let dt = Some(p.time_step.value).filter(|dt| dt.is_finite() && *dt > 0.0);
    c.stopping
        .iter()
        .filter(|s| s.enabled && s.logic == Logic::Or)
        .filter_map(|s| match s.kind {
            StopKind::PhysicalTime { seconds } => Some(seconds),
            StopKind::Steps { steps } => dt.map(|dt| steps as f64 * dt),
            _ => None,
        })
        .reduce(f64::min)
}

/// Cell Courant numbers at the end of the latest run where it resolves the eddies (the LES
/// region of a DES), from the solver's "Courant number" field.
fn resolved_courant(s: &Session) -> Option<fluidcraft_advisor::CourantFacts> {
    s.run.as_ref()?.progress(|p| {
        let f = p.fields.as_ref()?;
        let (mut co, mut les) = (vec![], vec![]);
        for z in &f.zones {
            let Some(c) = z.field("Courant number") else { continue };
            co.extend(c.values.iter().copied());
            // without the DES LES region, every cell resolves the eddies (LES); SST-SAS resolves
            // them where its source acts
            match (z.field("DES LES region"), z.field("SAS source")) {
                (Some(r), _) => les.extend(r.values.iter().map(|x| *x > 0.5)),
                (None, Some(q)) => les.extend(q.values.iter().map(|x| *x > 0.0)),
                (None, None) => les.extend(std::iter::repeat_n(true, c.values.len())),
            }
        }
        fluidcraft_advisor::CourantFacts::of(&co, |c| les.get(c).copied().unwrap_or(true))
    })
}

/// The periodic pairs and mesh interfaces of the first region, with what else drives its flow
/// and whether the solver joins them (None when it has neither).
fn joins_of(c: &Case) -> Option<JoinFacts> {
    use fluidcraft_case::setup::Initial;
    let r = c.setup.regions.get(0)?;
    if r.periodic.is_empty() && r.interfaces.is_empty() {
        return None;
    }
    let phys = c.setup.physics.by_name(&r.physics);
    let open = r.boundaries.iter().any(|b| !matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry));
    let buoyancy = phys.is_some_and(|p| p.gravity.is_some() && p.energy.as_ref().is_some_and(|e| e.buoyancy));
    let free_surface = phys.is_some_and(|p| matches!(p.phases, Phases::FreeSurface { .. }));
    let unjoined_by = match c.solver.method {
        SolverMethod::Lbm { .. } => Some("lattice Boltzmann method"),
        SolverMethod::FvDensity { .. } => Some("density-based solver"),
        SolverMethod::FvRans { .. } if free_surface => Some("free-surface solver"),
        SolverMethod::FvRans { .. } => None,
    };
    let speed = phys
        .and_then(|p| match p.initial {
            Initial::Uniform { velocity } => Some(velocity.iter().map(|v| v * v).sum::<f64>().sqrt()),
            _ => None,
        })
        .filter(|s| *s > 0.0 && s.is_finite())
        .unwrap_or(1.0);
    Some(JoinFacts {
        region: r.name.clone(),
        pairs: r.periodic.iter().cloned().collect(),
        interfaces: r.interfaces.iter().map(|i| i.name.clone()).collect(),
        driven_otherwise: open || !r.zones.is_empty() || buoyancy || c.setup.moving_bodies(),
        unjoined_by: unjoined_by.map(String::from),
        speed,
    })
}

/// The case's far-field noise, as the advisor checks it (None without acoustics). The cells at
/// the sources come from the latest run's record ([`Session::advice_facts`]).
fn acoustic_facts(c: &Case, phys: Option<&fluidcraft_case::setup::Continuum>, part: Option<[f64; 3]>) -> Option<AcousticFacts> {
    let a = c.setup.acoustics.as_ref()?;
    let p = phys?;
    // the time step set, or the one an automatic time step takes: the next run's no longer than
    // the highest frequency needs, whatever an earlier run picked from the flow
    let set = (p.time_step.value > 0.0).then_some(p.time_step.value);
    let dt = match (set, fluidcraft_acoustics::farfield::auto_time_step(Some(a))) {
        (Some(d), Some(n)) if !p.time_step.locked => Some(d.min(n)),
        (set, n) => set.or(n),
    };
    // the run's length in simulated time: its earliest limit
    let run_time = c
        .stopping
        .iter()
        .filter(|s| s.enabled && s.logic == Logic::Or)
        .filter_map(|s| match s.kind {
            StopKind::PhysicalTime { seconds } => Some(seconds),
            StopKind::Steps { steps } => dt.map(|d| steps as f64 * d),
            _ => None,
        })
        .reduce(f64::min);
    Some(AcousticFacts {
        physics: p.name.clone(),
        transient: p.time == fluidcraft_case::setup::Time::Transient,
        dt,
        sample_every: a.sample_every.value,
        max_frequency: a.max_frequency,
        c0: a.speed_of_sound.value,
        curle: a.method == fluidcraft_case::acoustics::AcousticMethod::Curle,
        body: part.map(|s| s[0].max(s[1]).max(s[2])),
        run_time,
        start: a.start,
        skip: a.spectrum.skip,
        blocks: a.spectrum.blocks,
        cells: vec![],
    })
}

/// The propeller disks and fans of `region` (physics `phys`, flow coming in at `speed`), with
/// the cell size the case's automated mesh gives each: its base size, halved down to the finest
/// refinement zone that holds the disk's centre (the mesh's own, or a physics zone's "Refine the
/// mesh here", the disk's included). On a lattice, the spacing of its finest grid that holds the
/// disk's centre, and only the disks that solver takes.
fn disk_facts(c: &Case, region: Option<&fluidcraft_case::setup::Region>, phys: Option<&fluidcraft_case::setup::Continuum>, speed: f64) -> Vec<fluidcraft_advisor::DiskFacts> {
    use fluidcraft_case::setup::ZoneShape;
    use fluidcraft_case::zones::{DiskMode, ZoneModel};
    let Some(r) = region else { return vec![] };
    let density = phys
        .map(|p| match &p.phases {
            Phases::Single { material } => material.clone(),
            Phases::FreeSurface { liquid, .. } => liquid.clone(),
        })
        .and_then(|m| c.setup.material(&m).map(|m| m.density))
        .unwrap_or(0.0);
    let automated = c.active_mesh().and_then(|m| match &m.kind {
        MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, .. } } => Some((m.name.clone(), *base_size, zones.clone())),
        _ => None,
    });
    let lattice = matches!(c.solver.method, SolverMethod::Lbm { .. });
    r.zones
        .iter()
        // (the case check says it of a disk the lattice leaves out)
        .filter(|z| !lattice || fluidcraft::zones::left_out(z).is_none())
        .filter_map(|z| {
            let ZoneShape::Cylinder { centre, radius, length, .. } = z.shape else { return None };
            let mut d = fluidcraft_advisor::DiskFacts { region: r.name.clone(), zone: z.name.clone(), radius, thickness: length, speed, density, ..Default::default() };
            match &z.model {
                ZoneModel::ActuatorDisk(a) => {
                    d.hub = a.hub_radius;
                    match a.mode {
                        DiskMode::Given => d.thrust = Some(a.thrust),
                        DiskMode::OpenWater => {
                            d.rps = a.rps();
                            d.j_range = a.j_range();
                        }
                        DiskMode::BladeElement => d.rps = a.rps(),
                    }
                }
                ZoneModel::Fan(f) => {
                    d.fan = true;
                    d.hub = f.hub_radius;
                }
                _ => return None,
            }
            if lattice {
                d.mesh = porous::cell_at(c, None, centre).map(|h| (c.solver.mesh.clone(), h));
                return Some(d);
            }
            d.mesh = automated.as_ref().and_then(|(name, base, zones)| {
                let own = r.zones.iter().filter(|p| p.shape.contains(centre)).filter_map(|p| p.refine.size(&p.model, *base));
                let asked = zones.iter().filter(|m| m.shape.contains(centre) && m.size > 0.0).map(|m| m.size).chain(own).fold(f64::INFINITY, f64::min);
                let cell = match (*base > 0.0, asked.is_finite()) {
                    // the base size halved until it is at most the size asked
                    (true, true) if asked < *base => base / 2f64.powi((base / asked).log2().ceil() as i32),
                    (true, _) => *base,
                    (false, true) => asked,
                    // FluidCraft chooses the base size from the part when the mesh is made
                    (false, false) => return None,
                };
                Some((name.clone(), cell))
            });
            Some(d)
        })
        .collect()
}

/// The fastest flow the setup of `case` gives and its fluid, for the Mach number (None without
/// a physics, or with a material the case does not define).
pub fn stream(case: &Case) -> Option<StreamFacts> {
    let mut c = case.clone();
    c.sync_setup();
    stream_of(&c)
}

/// The ideal gas of a pressure-based case (the finite-volume RANS solver with Density: ideal
/// gas) and the Mach number of its fastest inlet; None with a constant density or on another
/// solver.
pub fn gas(case: &Case) -> Option<fluidcraft_advisor::GasFacts> {
    let mut c = case.clone();
    c.sync_setup();
    gas_of(&c)
}

/// [`gas`] of a case whose setup is in step with its settings.
fn gas_of(c: &Case) -> Option<fluidcraft_advisor::GasFacts> {
    matches!(c.solver.method, SolverMethod::FvRans { .. }).then(|| fluidcraft_advisor::GasFacts::of(&c.setup)).flatten()
}

/// [`stream`] of a case whose setup is in step with its settings: the lattice Boltzmann
/// tunnel's own speed and fluid, else the fastest inlet (the finite-volume solver's reference
/// speed) in the physics' material, the gas of a free surface; on the density-based solver, the
/// free stream with its own Mach number.
fn stream_of(c: &Case) -> Option<StreamFacts> {
    let region = c.setup.regions.get(0);
    let p = region.and_then(|r| c.setup.physics.by_name(&r.physics)).or(c.setup.physics.get(0))?;
    let (mut mach, mut reflecting_sides, mut free_stream, mut constant_viscosity, mut laminar_flux) = (None, vec![], None, None, None);
    let (fluid, speed, density) = match c.solver.method {
        // the tunnel's fluid is its physics' material, its rho in step with it
        SolverMethod::Lbm { .. } => (c.tunnel_material().map_or_else(|| fluidcraft::model::tunnel_fluid(&c.tunnel).name, |m| m.name), c.tunnel.speed, c.tunnel.rho),
        SolverMethod::FvRans { .. } => {
            let name = match &p.phases {
                Phases::Single { material } => material,
                Phases::FreeSurface { gas, .. } => gas,
            };
            // what an inlet gives, or a flow rate makes of it; inside the parts the narrowest opening may be another one
            let given = |b: &fluidcraft_case::setup::Boundary| match b.kind {
                BoundaryKind::Inlet { speed, .. } => Some(speed.abs()),
                _ => None,
            };
            let inlets = region.into_iter().flat_map(|r| r.boundaries.iter()).filter_map(|b| c.inflow(b).map(|f| f.speed).or_else(|| given(b)));
            let fastest = inlets.chain(fastest_through(c)).fold(0.0, f64::max);
            (name.clone(), fastest, c.setup.material(name)?.density)
        }
        SolverMethod::FvDensity { flux, .. } => {
            let Phases::Single { material } = &p.phases else { return None };
            let r = region?;
            let free = c.setup.free_stream(r)?;
            // inside the parts the narrowest opening may be another than the one it comes in through
            let fastest = fastest_through(c).unwrap_or(0.0).max(free.speed());
            mach = Some(if fastest > free.speed() { fastest / free.gas.sound_speed(free.temperature) } else { free.mach });
            reflecting_sides = reflecting_sides_of(r, imported_surfaces(c).as_deref());
            // the sides get the free stream as it is: the region's own free-stream boundary,
            // or the state its inlet gives
            let speed = free.speed();
            let own = r.boundaries.iter().find(|b| matches!(b.kind, BoundaryKind::FreeStream { .. })).map(|b| b.kind.clone());
            free_stream = own.or_else(|| {
                (speed > 0.0).then(|| BoundaryKind::FreeStream {
                    mach: free.mach,
                    direction: free.velocity.map(|u| u / speed),
                    pressure: free.pressure - p.equation_of_state.reference_pressure(),
                    temperature: free.temperature,
                })
            });
            // viscous flow (laminar or k-ω SST) with a viscosity that does not follow the temperature:
            // the fix gives the material Sutherland's law for air; and, in laminar flow, a flux that
            // smears the thermal layer
            use fluidcraft_case::setup::Turbulence;
            if matches!(p.turbulence, Turbulence::Laminar | Turbulence::KOmegaSst) {
                constant_viscosity = c.setup.material(material).filter(|m| m.sutherland.is_none()).map(|m| fluidcraft_case::setup::Material {
                    sutherland: Some(fluidcraft_case::setup::Sutherland::AIR),
                    ..m
                });
            }
            if p.turbulence == Turbulence::Laminar {
                use fluidcraft::case::GasFlux;
                laminar_flux = matches!(flux, GasFlux::Hlle | GasFlux::Rusanov).then(|| flux.label().to_string());
            }
            (material.clone(), fastest, free.density)
        }
    };
    Some(StreamFacts { physics: p.name.clone(), fluid, speed, density, mach, reflecting_sides, free_stream, constant_viscosity, laminar_flux })
}

/// The speed (m/s) in the opening where the flow inside the parts is fastest; None around them, or when nothing says it.
fn fastest_through(c: &Case) -> Option<f64> {
    c.fluid_inside().then(|| crate::inside::passages_of(c)).flatten()?.fastest.map(|f| f.0)
}

/// The names of the surfaces of the solver's imported mesh, as it was last read; None for any
/// other mesh, or one not read yet.
fn imported_surfaces(c: &Case) -> Option<Vec<&str>> {
    use fluidcraft::case::{MeshKind, PolySource};
    match &c.active_mesh()?.kind {
        MeshKind::Polyhedral { source: PolySource::File { surfaces, .. } } if !surfaces.is_empty() => Some(surfaces.iter().map(|s| s.name.as_str()).collect()),
        _ => None,
    }
}

/// Walls and symmetry planes of region `r` on the domain's far sides (±Y, ±Z), which reflect
/// shock waves. A side the body touches (the floor of a body on the ground) is a wall of the
/// flow, not a far side. With an imported mesh (its surfaces in `mesh`), only a boundary that has
/// a surface there counts: the wind tunnel's sides are not in a mesh from a file.
fn reflecting_sides_of(r: &fluidcraft_case::setup::Region, mesh: Option<&[&str]>) -> Vec<(String, String)> {
    let d = r.domain.sides();
    let far = |s: &str| match s {
        "domain/y-" => d[2] > 0.0,
        "domain/y+" => d[3] > 0.0,
        "domain/z-" => d[4] > 0.0,
        "domain/z+" => d[5] > 0.0,
        _ => false,
    };
    r.boundaries
        .iter()
        .filter(|b| matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry) && b.surfaces.iter().any(|s| far(s)))
        .filter(|b| mesh.is_none_or(|m| m.contains(&b.name.as_str()) || b.surfaces.iter().any(|s| m.contains(&s.as_str()))))
        .map(|b| (r.name.clone(), b.name.clone()))
        .collect()
}

/// What the advisor needs about cavitation in physics `p` (None without it): the settings as
/// resolved, the liquid's density, gravity, the part's height along it (along z without it)
/// and the refinement zones of an automated mesh.
fn cavitation_facts(c: &Case, p: &fluidcraft_case::setup::Continuum, part: Option<[f64; 3]>) -> Option<fluidcraft_advisor::CavitationFacts> {
    let settings = p.cavitation.clone()?;
    let liquid = match &p.phases {
        Phases::Single { material } => material,
        Phases::FreeSurface { liquid, .. } => liquid,
    };
    let density = c.setup.material(liquid).map_or(998.2, |m| m.density);
    let gravity = p.gravity.map(|v| (v, (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt())).filter(|(_, n)| *n > 0.0);
    let up = gravity.map_or([0.0, 0.0, 1.0], |(v, n)| [-v[0] / n, -v[1] / n, -v[2] / n]);
    let height = part.filter(|s| s.iter().all(|x| x.is_finite() && *x > 0.0)).map(|s| (0..3).map(|k| up[k].abs() * s[k]).sum());
    let mesh_zones = match c.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } }) => Some(zones.len()),
        _ => None,
    };
    Some(fluidcraft_advisor::CavitationFacts { physics: p.name.clone(), settings, density, g: gravity.map(|(_, n)| n), height, mesh_zones })
}

/// What the advisor needs about more fluids in physics `p` (None without them): the fluids'
/// densities, how thick each starts along gravity, the cells along gravity where they are known
/// before meshing (a block mesh around the part of size `part`, an automated mesh's base size
/// without refinement zones, a sea's surface band) and gravity.
fn multiphase_facts(c: &Case, p: &fluidcraft_case::setup::Continuum, part: Option<[f64; 3]>) -> Option<fluidcraft_advisor::MultiphaseFacts> {
    use fluidcraft_case::setup::StartRegion;
    let mp = p.multiphase.as_ref()?;
    let (liquid, gas) = match &p.phases {
        Phases::FreeSurface { liquid, gas, .. } => (liquid.as_str(), gas.as_str()),
        Phases::Single { material } => (material.as_str(), fluidcraft_case::multiphase::DEFAULT_GAS),
    };
    let fluids = mp.all(liquid, gas).into_iter().filter_map(|f| c.setup.material(&f).map(|m| (f, m.density))).collect();
    let gravity = p.gravity.map(|v| (v, (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt())).filter(|(_, n)| *n > 0.0);
    let up = gravity.map_or([0.0, 0.0, 1.0], |(v, n)| [-v[0] / n, -v[1] / n, -v[2] / n]);
    let starts = mp
        .start
        .iter()
        .map(|s| {
            let t = match s.region {
                StartRegion::Layer { from, to } => to - from,
                StartRegion::Box { min, max } => (0..3).map(|k| up[k].abs() * (max[k] - min[k])).sum(),
            };
            (s.material.clone(), t)
        })
        .collect();
    // the axis closest to gravity, and the block's extent along it (as fluidcraft::model::poly_mesh makes it)
    let axis = (0..3).max_by(|&a, &b| up[a].abs().total_cmp(&up[b].abs())).unwrap_or(2);
    let region = c.setup.regions.iter().find(|r| r.physics == p.name);
    let cell = match c.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Block { cells } }) => part.filter(|s| s.iter().all(|x| x.is_finite() && *x > 0.0)).map(|s| {
            let l = s[1].max(s[2]);
            (s[axis] + if axis == 0 { 7.0 * l } else { 3.0 * l }) / cells[axis].max(1) as f64
        }),
        Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, .. } }) if *base_size > 0.0 && zones.is_empty() => Some(*base_size),
        _ => region.and_then(|r| r.sea_mesh.as_ref()).map(|m| m.band_cell.value),
    };
    Some(fluidcraft_advisor::MultiphaseFacts { physics: p.name.clone(), fluids, starts, cell, g: gravity.map(|(_, n)| n) })
}

/// The gases that come into `region` of physics `p`, through its boundaries and its release zones, and how dense each is against the
/// surroundings (the gases' starting fractions) at the same temperature and pressure (ρ ∝ M).
pub(crate) fn source_densities(p: &fluidcraft_case::setup::Continuum, region: Option<&fluidcraft_case::setup::Region>) -> Vec<(String, f64)> {
    let mut v = vec![];
    let Some(s) = &p.species else { return v };
    let y0: Vec<f64> = s.components.iter().map(|c| c.initial).collect();
    let Some(m0) = s.molar_mass(&y0) else { return v };
    for b in region.iter().flat_map(|r| r.boundaries.iter()).filter(|b| !b.species.is_empty()) {
        let y: Vec<f64> = s.components.iter().map(|c| b.species.iter().find(|g| c.is(&g.gas)).map_or(c.initial, |g| g.mass_fraction)).collect();
        if let Some(m) = s.molar_mass(&y) {
            let names: Vec<String> = s.components.iter().filter(|c| b.species.iter().any(|g| c.is(&g.gas) && g.mass_fraction > 0.0)).map(|c| c.label()).collect();
            if !names.is_empty() {
                v.push((format!("{} (boundary {})", names.join(" + "), b.name), m / m0));
            }
        }
    }
    for r in &s.releases {
        if let Some(m) = s.component(&r.gas).and_then(|c| c.props().map(|g| (c.label(), g.molar_mass))) {
            v.push((format!("{} (release {})", m.0, r.name), m.1 / m0));
        }
    }
    v
}

/// What the advisor needs about the gas mixture and density model of physics `p`, whose
/// region `region` meshes with `mesh`.
fn species_facts(
    case: &Case,
    p: &fluidcraft_case::setup::Continuum,
    region: Option<&fluidcraft_case::setup::Region>,
    mesh: Option<&MeshKind>,
) -> fluidcraft_advisor::SpeciesFacts {
    let mixture = p.species.clone();
    let source_densities = source_densities(p, region);
    // the cell size at each release: the lattice's there, or an automated mesh's base size or its
    // finest refinement zone there
    let cell_at = |x: [f64; 3]| match mesh {
        _ if matches!(case.solver.method, SolverMethod::Lbm { .. }) => porous::cell_at(case, None, x),
        Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, .. } }) if *base_size > 0.0 => {
            Some(zones.iter().filter(|z| z.shape.contains(x)).map(|z| z.cell_size(*base_size)).fold(*base_size, f64::min))
        }
        _ => None,
    };
    let releases = mixture
        .iter()
        .flat_map(|s| s.releases.iter())
        .map(|r| {
            let (lo, hi) = r.shape.bounds();
            fluidcraft_advisor::ReleaseFacts { name: r.name.clone(), size: r.size(), duration: r.duration, cell: cell_at(std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]))) }
        })
        .collect();
    fluidcraft_advisor::SpeciesFacts {
        physics: p.name.clone(),
        density: p.density.clone(),
        g: p.gravity.map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt()),
        mixture,
        source_densities,
        turbulent: !matches!(p.turbulence, fluidcraft_case::setup::Turbulence::Laminar | fluidcraft_case::setup::Turbulence::Inviscid),
        transient: p.time == fluidcraft_case::setup::Time::Transient,
        releases,
    }
}

/// The physics zones of free-surface region `region` against its still water level (the
/// calm water it starts from, else a calm-sea boundary's level), along the upward direction
/// (against gravity, z without it). Rotating zones are left out: the rotating-machinery rules
/// weigh them against the surface (`fluidcraft_advisor::RotationFacts`).
fn surface_zone_facts(c: &Case, region: Option<&fluidcraft_case::setup::Region>) -> Vec<fluidcraft_advisor::SurfaceZoneFacts> {
    use fluidcraft_advisor::SurfaceZoneKind;
    use fluidcraft_case::setup::{unit, Initial};
    use fluidcraft_case::zones::ZoneModel;
    let Some(r) = region else { return vec![] };
    let Some(p) = c.setup.physics.by_name(&r.physics).filter(|p| p.free_surface()) else { return vec![] };
    let level = match p.initial {
        Initial::CalmWater { level } => Some(level),
        _ => r.boundaries.iter().find_map(|b| match b.kind {
            BoundaryKind::CalmSea { level, .. } => Some(level),
            _ => None,
        }),
    };
    let Some(level) = level else { return vec![] };
    let up = p.gravity.and_then(|g| unit(g.map(|x| -x))).unwrap_or([0.0, 0.0, 1.0]);
    r.zones
        .iter()
        .filter_map(|z| {
            let kind = match z.model {
                ZoneModel::Porous(_) => SurfaceZoneKind::Porous,
                ZoneModel::Net(_) => SurfaceZoneKind::Net,
                ZoneModel::Vegetation(_) => SurfaceZoneKind::Vegetation,
                ZoneModel::ActuatorDisk(_) => SurfaceZoneKind::Disk,
                ZoneModel::Fan(_) => SurfaceZoneKind::Fan,
                // a rotating zone is the rotating-machinery rules'; an actuator line is refused in
                // a free-surface run by the set-up check
                ZoneModel::Rotating(_) | ZoneModel::ActuatorLine(_) => return None,
            };
            // where the shape begins and ends along the upward direction
            let (bottom, top) = z.shape.extent(up);
            Some(fluidcraft_advisor::SurfaceZoneFacts { region: r.name.clone(), zone: z.name.clone(), kind, bottom, top, level })
        })
        .collect()
}

/// What the advisor needs about the surface tension of free-surface physics `p` (None for one
/// fluid, or more than two, where surface tension is refused, and for cavitation without it):
/// σ as set, or the known value of the pair when it is off; the fluids; gravity; the fastest
/// inlet of `region`; the part's smallest size (`part`, m); the cells at the free surface where
/// they are known before meshing (as [`multiphase_facts`] finds them along gravity) and the
/// time step set by the user.
fn surface_tension_facts(
    c: &Case,
    p: &fluidcraft_case::setup::Continuum,
    region: Option<&fluidcraft_case::setup::Region>,
    part: Option<[f64; 3]>,
    user_dt: Option<f64>,
) -> Option<fluidcraft_advisor::SurfaceTensionFacts> {
    let Phases::FreeSurface { liquid, gas, .. } = &p.phases else { return None };
    // more fluids refuse surface tension; a cavitating mixture does not resolve its bubbles'
    // surfaces, so it is not asked for there
    if p.multiphase.is_some() || (p.cavitation.is_some() && p.surface_tension.is_none()) {
        return None;
    }
    let (l, g) = (c.setup.material(liquid)?, c.setup.material(gas)?);
    let sigma = match &p.surface_tension {
        Some(st) => st.coefficient.value,
        None => fluidcraft_case::surface_tension::known(liquid, gas).map_or(0.0, |k| k.0),
    };
    let gravity = p.gravity.map(|v| (v, (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt())).filter(|(_, n)| *n > 0.0);
    let up = gravity.map_or([0.0, 0.0, 1.0], |(v, n)| [-v[0] / n, -v[1] / n, -v[2] / n]);
    let speed = region.map_or(0.0, |r| {
        r.boundaries
            .iter()
            .filter_map(|b| match b.kind {
                BoundaryKind::Inlet { speed, .. } => Some(speed.abs()),
                _ => None,
            })
            .fold(0.0, f64::max)
    });
    let part = part.filter(|s| s.iter().all(|x| x.is_finite() && *x > 0.0));
    // the cells along gravity, as multiphase_facts finds them (fluidcraft::model::poly_mesh
    // builds the block)
    let axis = (0..3).max_by(|&a, &b| up[a].abs().total_cmp(&up[b].abs())).unwrap_or(2);
    let cell = match c.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Block { cells } }) => part.map(|s| {
            let w = s[1].max(s[2]);
            (s[axis] + if axis == 0 { 7.0 * w } else { 3.0 * w }) / cells[axis].max(1) as f64
        }),
        Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, zones, .. } }) if *base_size > 0.0 && zones.is_empty() => Some(*base_size),
        _ => region.and_then(|r| r.sea_mesh.as_ref()).map(|m| m.band_cell.value),
    };
    Some(fluidcraft_advisor::SurfaceTensionFacts {
        physics: p.name.clone(),
        on: p.surface_tension.is_some(),
        sigma,
        rho_liquid: l.density,
        rho_gas: g.density,
        mu_liquid: l.viscosity,
        g: gravity.map(|(_, n)| n),
        speed,
        length: part.map(|s| s[0].min(s[1]).min(s[2])),
        cell,
        dt: user_dt,
    })
}

/// What the advisor needs about heat and scalars in physics `p`, whose flow takes `h` of each square metre of a solid, W/(m²·K).
fn heat_facts(
    c: &Case,
    p: &fluidcraft_case::setup::Continuum,
    region: Option<&fluidcraft_case::setup::Region>,
    flow: Option<&Flow>,
    part: Option<[f64; 3]>,
    speed: f64,
    h: Option<f64>,
) -> fluidcraft_advisor::HeatFacts {
    use fluidcraft_case::setup::ThermalBc;
    let mat = match &p.phases {
        Phases::Single { material } => c.setup.material(material),
        Phases::FreeSurface { liquid, .. } => c.setup.material(liquid),
    };
    let nu = mat.as_ref().map_or(1.5e-5, |m| m.nu());
    let mut temps: Vec<f64> = p.energy.iter().map(|e| e.initial_temperature).collect();
    let mut heated_walls = vec![];
    let mut brought: Vec<&str> = p.scalars.iter().filter(|x| x.initial != 0.0).map(|x| x.name.as_str()).collect();
    if let Some(r) = region {
        for b in r.boundaries.iter() {
            match b.thermal {
                Some(ThermalBc::Temperature { value }) => {
                    temps.push(value);
                    if matches!(b.kind, BoundaryKind::Wall { .. }) {
                        heated_walls.push((r.name.clone(), b.name.clone()));
                    }
                }
                Some(ThermalBc::HeatFlux { value }) if value != 0.0 => heated_walls.push((r.name.clone(), b.name.clone())),
                _ => {}
            }
            for x in &b.scalars {
                if x.value != 0.0 {
                    brought.push(x.scalar.as_str());
                }
            }
        }
    }
    let t_range = (temps.len() > 1).then(|| (temps.iter().copied().fold(f64::INFINITY, f64::min), temps.iter().copied().fold(f64::NEG_INFINITY, f64::max)));
    // the solids that make heat, where no temperature is given: how much warmer they get and how high they are
    let made = p.energy.as_ref().filter(|_| t_range.is_none()).and_then(|_| crate::warmth::rising(c, p));
    // the body's length, else the domain's height (a room, a cavity)
    let length = made.map(|r| r.height).or(flow.map(|f| f.body())).or(part.map(|s| s[0].max(s[1]).max(s[2]))).unwrap_or(1.0);
    fluidcraft_advisor::HeatFacts {
        physics: p.name.clone(),
        energy: p.energy.clone(),
        g: p.gravity.map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt()),
        beta: mat.as_ref().and_then(|m| m.thermal.map(|t| t.expansion)),
        nu,
        alpha: mat.as_ref().and_then(|m| m.alpha()),
        t_range,
        made_warmer: made.map(|r| r.warmer_in(h)),
        // (the lattice has a rule of its own against it at its outlets, and the other solvers have nothing else than outlets)
        let_in_for_nothing: region.filter(|r| c.runner() == Some(Runner::OneFluid) && !r.domain.is_inside() && c.in_still_fluid() && c.setup.regions.get(0).is_some_and(|first| first.name == r.name)).and_then(|r| {
            let freely = |b: &&fluidcraft_case::setup::Boundary| {
                matches!(b.kind, BoundaryKind::Outlet { .. }) && b.backflow == fluidcraft_case::outlet::Backflow::Normal && !b.surfaces.is_empty()
            };
            let outlets: Vec<String> = r.boundaries.iter().filter(freely).map(|b| b.name.clone()).collect();
            (!outlets.is_empty()).then(|| (r.name.clone(), outlets))
        }),
        heated_walls,
        length,
        speed,
        scalars_without_source: p.scalars.iter().filter(|x| !brought.contains(&x.name.as_str())).map(|x| x.name.clone()).collect(),
        scalars: p.scalars.iter().map(|x| x.name.clone()).collect(),
        even: region.is_some_and(|r| even::stays_even(c, p, r)),
    }
}

/// What the advisor needs about the thermal radiation of physics `p` (None without heat): the
/// settings, the fluid, the walls that bring heat in or take it out, and the domain's size and
/// cells where the case knows them (a mesh built around the part).
fn radiation_facts(
    c: &Case,
    p: Option<&fluidcraft_case::setup::Continuum>,
    region: Option<&fluidcraft_case::setup::Region>,
    part: Option<[f64; 3]>,
    inside: Option<crate::inside::Passages>,
) -> Option<fluidcraft_advisor::RadiationFacts> {
    use fluidcraft_case::setup::ThermalBc;
    let p = p?;
    let e = p.energy.as_ref()?;
    let mat = match &p.phases {
        Phases::Single { material } => c.setup.material(material),
        Phases::FreeSurface { .. } => None,
    };
    // the domain box around the part, as the automated and block meshes build it
    let mesh = c.active_mesh().map(|m| &m.kind);
    let around_part = matches!(mesh, Some(MeshKind::Polyhedral { source: PolySource::Automated { .. } | PolySource::Block { .. } }));
    let r0 = region.filter(|r| r.sea_mesh.is_none());
    let size = match (part.filter(|s| s.iter().all(|v| v.is_finite() && *v > 0.0)), r0) {
        (Some(s), Some(r)) if around_part => {
            // an automated mesh fills the region's domain, a block mesh its box
            let e = match mesh {
                Some(MeshKind::Polyhedral { source: PolySource::Block { .. } }) => fluidcraft::tunnel::extents(s, Some(&r.domain)),
                _ => r.domain.metres(s),
            };
            Some([0, 1, 2].map(|a| s[a] + e[a][0] + e[a][1]))
        }
        _ => None,
    };
    let room = size.map(|[x, y, z]| (x * y * z, 2.0 * (x * y + y * z + z * x))).or(inside.filter(|p| p.walls > 0.0).map(|p| (p.volume, p.walls)));
    let beam_length = room.map(|(volume, walls)| fluidcraft_case::radiation::mean_beam_length(volume, walls));
    let cells_across = match mesh {
        Some(MeshKind::Polyhedral { source: PolySource::Block { cells } }) => cells.iter().filter(|n| **n > 1).min().map(|n| *n as f64),
        Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, .. } }) if *base_size > 0.0 => {
            size.map(|s| s.iter().copied().fold(f64::INFINITY, f64::min) / base_size)
        }
        _ => None,
    };
    let walls = region
        .map(|r| {
            r.boundaries
                .iter()
                .filter(|b| matches!(b.kind, BoundaryKind::Wall { .. }))
                .filter_map(|b| {
                    let temperature = match b.thermal {
                        Some(ThermalBc::Temperature { value }) => Some(value),
                        Some(ThermalBc::HeatFlux { value }) if value > 0.0 => None,
                        _ => return None,
                    };
                    Some(fluidcraft_advisor::RadiatingWall { region: r.name.clone(), boundary: b.name.clone(), temperature, emissivity: b.radiation.and_then(|x| x.emissivity) })
                })
                .collect()
        })
        .unwrap_or_default();
    Some(fluidcraft_advisor::RadiationFacts {
        physics: p.name.clone(),
        radiation: e.radiation.clone(),
        available: matches!(c.solver.method, SolverMethod::FvRans { .. }),
        gas: mat.as_ref().is_some_and(|m| m.density < 20.0),
        conductivity: mat.as_ref().and_then(|m| m.thermal.map(|t| t.conductivity)),
        beam_length,
        cells_across,
        walls,
    })
}

/// What the advisor needs about the solids that conduct heat: their properties, a conduction
/// length (a part's volume over its surface, or its box's where its surface does not close and it is the case's
/// only part; a thin wall's thickness) and the heat transfer coefficient the forced flow gives the body, the
/// mean over a flat plate of the body's length: Nu = 0.664 Re^½ Pr^⅓ for a laminar boundary
/// layer, (0.037 Re^0.8 − 871) Pr^⅓ with transition at Re 5·10⁵ (Incropera & DeWitt,
/// *Fundamentals of Heat and Mass Transfer*, Eqs. 7.30 and 7.38), or that of the fluid that rises by the heat the solids
/// make ([`crate::warmth::rising`]) where it is the larger.
fn solid_facts(c: &Case, p: Option<&fluidcraft_case::setup::Continuum>, flow: Option<&Flow>, part: Option<[f64; 3]>) -> Vec<SolidFacts> {
    use fluidcraft_case::solid::SolidShape;
    let s = &c.setup;
    if s.solids.is_empty() {
        return vec![];
    }
    let fluid = p.and_then(|p| match &p.phases {
        Phases::Single { material } => s.material(material),
        Phases::FreeSurface { liquid, .. } => s.material(liquid),
    });
    let blown = match (flow, fluid.as_ref().and_then(|m| Some((m.thermal?.conductivity, m.prandtl()?)))) {
        (Some(f), Some((k, pr))) if f.length > 0.0 && k > 0.0 && pr > 0.0 => {
            let re = f.re();
            let nu = if re < 5e5 { 0.664 * re.sqrt() } else { 0.037 * re.powf(0.8) - 871.0 } * pr.cbrt();
            (nu > 0.0).then(|| nu * k / f.length)
        }
        _ => None,
    };
    // what rises by its warmth takes as much from them where little or nothing blows
    let rises = p.filter(|p| p.energy.as_ref().is_some_and(|e| e.buoyancy)).and_then(|p| crate::warmth::rising(c, p));
    let h = blown.into_iter().chain(rises.map(|r| r.h)).reduce(f64::max);
    let only_part = (s.parts.len() == 1).then(|| s.parts.get(0).map(|p| p.name.clone())).flatten();
    let temperatures = c.reports.iter().any(|r| fluidcraft::reports::gives_temperatures(&c.reports.0, r));
    let geometry = crate::session::case_part_geometry(c);
    let bodies: Vec<Option<crate::warmth::Body>> = s.solids.iter().map(|x| crate::warmth::body(geometry.as_ref()?, x.part_name()?)).collect();
    let radiating = p.and_then(|p| radiating::Solids::new(c, p, &bodies));
    s.solids
        .iter()
        .zip(&bodies)
        .map(|(x, body)| {
            let props = x.properties.value;
            let (thin_wall, length) = match &x.shape {
                SolidShape::Part { part: name } => {
                    let of_its_box = || part.filter(|_| only_part.as_deref() == Some(name.as_str())).map(|[a, b, c]| a * b * c / (2.0 * (a * b + b * c + c * a)).max(1e-300));
                    (false, body.as_ref().map(|b| b.volume / b.surface).or_else(of_its_box))
                }
                SolidShape::ThinWall { thickness, .. } => (true, Some(*thickness)),
            };
            let coupled = !x.interface_surfaces(s).is_empty();
            SolidFacts {
                name: x.name.clone(),
                thin_wall,
                density: props.density,
                specific_heat: props.specific_heat,
                conductivity: props.max_conductivity(),
                length: length.filter(|l| l.is_finite() && *l > 0.0),
                h,
                coupled,
                unwatched: !thin_wall && x.makes_heat() && !temperatures,
                across: x.part_name().filter(|_| coupled).and_then(|part| fins::across(c, geometry.as_ref()?, part)),
                radiating: radiating.as_ref().filter(|_| coupled).and_then(|r| r.of(c, x)),
            }
        })
        .collect()
}

/// The pairs of solid parts without a contact of their own whose boxes meet: they may touch (what
/// does is found from the surfaces when the run starts).
fn touching_solids(c: &Case) -> Vec<[String; 2]> {
    let parts: Vec<(&str, &str)> = c.setup.solids.iter().filter_map(|s| Some((s.name.as_str(), s.part_name()?))).collect();
    if parts.len() < 2 || !matches!(c.solver.method, SolverMethod::FvRans { .. }) {
        return vec![];
    }
    let Some(g) = crate::session::case_part_geometry(c) else { return vec![] };
    let of = |part: &str| {
        let own: Vec<bool> = g.groups.iter().map(|n| n.strip_prefix(part).is_some_and(|r| r.starts_with('/'))).collect();
        let points = g.tris.iter().zip(&g.tri_group).filter(|(_, k)| own.get(**k as usize) == Some(&true)).flat_map(|(t, _)| t);
        points.fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| ([0, 1, 2].map(|a| lo[a].min(p[a])), [0, 1, 2].map(|a| hi[a].max(p[a]))))
    };
    let boxes: Vec<([f64; 3], [f64; 3])> = parts.iter().map(|(_, part)| of(part)).collect();
    let mut v = vec![];
    for (i, (a, _)) in parts.iter().enumerate() {
        for (j, (b, _)) in parts.iter().enumerate().skip(i + 1) {
            let ((lo_a, hi_a), (lo_b, hi_b)) = (boxes[i], boxes[j]);
            // (round-off in the parts' files, and gaps no mesh can see)
            let room = 1e-3 * (0..3).map(|k| (hi_a[k] - lo_a[k]).min(hi_b[k] - lo_b[k])).fold(f64::INFINITY, f64::min);
            let meet = room.is_finite() && (0..3).all(|k| lo_a[k] <= hi_b[k] + room && lo_b[k] <= hi_a[k] + room);
            if meet && fluidcraft_case::solid::joint(&c.setup, a, b).is_none() {
                v.push([a.to_string(), b.to_string()]);
            }
        }
    }
    v
}

/// The run facts of the session's latest run (None without one).
/// The most volume-fraction sub-steps a step of physics `p`'s adaptive time stepping may take
/// (None for one, or a fixed time step).
fn alpha_substeps(p: &fluidcraft_case::setup::Continuum) -> Option<u32> {
    match p.time_stepping.value {
        fluidcraft_case::setup::TimeStepping::Adaptive { max_alpha_substeps, .. } if max_alpha_substeps > 1 && p.free_surface() => u32::try_from(max_alpha_substeps).ok(),
        _ => None,
    }
}

/// How long a run is only starting: iterations of a steady run, time steps of a run in time. What
/// it shows until then (a drag that swings, the wall y+) says little about what it settles to, so
/// a run stopped before that is not judged. A run in time that is to last some flow-throughs is
/// starting during the whole of the first: until the flow has crossed the domain once, it still
/// holds what it was started with.
const START_UP: (usize, usize) = (300, 100);

/// The wall cells of `z` the advice goes by, each with its y+ and the area of its walls: those at
/// the parts, where the mesher grows its layers. A wall on the sides of the region, such as the
/// road under a car, has cells as large as the flow far away and no layer to change, so it counts
/// only when there is no other wall. (A cell at both has the y+ of both in its own.)
fn wall_cells(z: &fluidcraft_post::Zone) -> Vec<(usize, f64, f64)> {
    // the cell field holds each wall cell's y+, and nothing elsewhere
    let Some(y) = z.field("Wall y+") else { return vec![] };
    let walls: Vec<(usize, f64)> = y.values.iter().copied().enumerate().filter(|(_, y)| y.is_finite() && *y > 0.0).collect();
    let fluidcraft_post::ZoneMesh::Poly(m) = &z.mesh else { return walls.into_iter().map(|(c, y)| (c, y, 1.0)).collect() };
    let (mut part, mut side) = (vec![0.0; m.n_cells()], vec![0.0; m.n_cells()]);
    for p in m.patches() {
        let at = if p.name.starts_with("domain/") { &mut side } else { &mut part };
        p.faces().for_each(|f| at[m.owner()[f]] += fluidcraft_mesh::geom::norm(m.face_areas()[f]));
    }
    let of = |on: &[f64], keep: &dyn Fn(usize) -> bool| -> Vec<(usize, f64, f64)> { walls.iter().filter(|(c, _)| keep(*c)).map(|(c, y)| (*c, *y, on[*c])).collect() };
    let at_the_parts = [of(&part, &|c| part[c] > 0.0 && side[c] == 0.0), of(&part, &|c| part[c] > 0.0)];
    at_the_parts.into_iter().find(|v| !v.is_empty()).unwrap_or_else(|| of(&side, &|_| true))
}

pub fn run_facts(s: &Session) -> Option<RunFacts> {
    let r = s.run.as_ref()?;
    // the density-based solver's k-ω SST resolves the wall layer (no wall functions)
    let density = matches!(s.case.solver.method, SolverMethod::FvDensity { .. });
    let phys_wall = {
        let mut c = s.case.clone();
        c.sync_setup();
        let region = c.setup.regions.get(0).cloned();
        region.and_then(|r| c.setup.physics.by_name(&r.physics).cloned()).or(c.setup.physics.get(0).cloned()).map(|p| if p.turbulence.resolves_transition() || density { (0.0, 2.0) } else { p.wall_treatment.y_plus_range() })
    };
    let steady = matches!(r.spec.fv.as_ref().map(|f| &f.case.solver.method), Some(SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Steady, .. }));
    // the volume-fraction sub-steps the free surface may take: its Courant number counts per sub-step
    let free_surface_substeps = s.case.setup.physics.iter().filter(|p| p.free_surface()).find_map(alpha_substeps);
    // a non-Newtonian fluid's law, for the cells at its bounds and below its yield stress
    let law = {
        let mut c = s.case.clone();
        c.sync_setup();
        let region = c.setup.regions.get(0).cloned();
        let p = region.and_then(|r| c.setup.physics.by_name(&r.physics).cloned()).or(c.setup.physics.get(0).cloned());
        match p.map(|p| p.phases) {
            Some(Phases::Single { material }) => c.setup.material(material.as_str()).and_then(|m| m.non_newtonian),
            _ => None,
        }
    };
    let case = s.case_of_run();
    let reports = case.reports_with_parameters();
    let draft = fluidcraft::preflight::level_of(&s.case) == Some(fluidcraft::preflight::Level::Draft);
    let run_kind = crate::report_table::kind_of(&r.spec);
    let start_up = if run_kind == RunKind::Steady { START_UP.0 } else { START_UP.1 };
    // (a steady run has no flow-through time)
    let crossing = s.timing().map(|(_, pass)| pass).filter(|_| fluidcraft::preflight::flow_throughs_of(&s.case.stopping).is_some());
    // a finite-volume run in time without a free surface whose time steps end at an inner
    // residual limit: whether they all took the most inner iterations they may (an FSI
    // coupling's own iterations are judged by its rules)
    let inner_limit = r.spec.fv.as_ref().is_some_and(|f| {
        let c = &f.case;
        let free_surface = c.setup.regions.get(0).and_then(|r| c.setup.physics.by_name(&r.physics)).is_some_and(|p| p.free_surface());
        c.solver.method.run_kind() == RunKind::Transient && !free_surface && c.setup.fsi.is_empty() && fluidcraft::case::inner_iterations(&c.stopping).1 > 0.0
    });
    r.progress(|p| {
        // its own criteria ended it, not you (Stop, or the steps of Step and Initialize)
        let by_criteria = p.state == RunState::Finished && !p.met.is_empty();
        let ended = matches!(p.state, RunState::Finished | RunState::Stopped);
        let started = p.step >= start_up;
        let crossed = crossing.is_none_or(|pass| p.samples.last().is_some_and(|x| x.time >= pass));
        let failed = (p.state == RunState::Failed).then(|| p.error.clone().unwrap_or_else(|| "unknown error".into()));
        let mut residual_drop: Option<(String, f64)> = None;
        // (one that goes on from a restart file has only the end of their fall)
        if let Some(last) = p.residuals.last().filter(|_| r.spec.resume.is_none()) {
            for r in &last.values {
                let max = p.residuals.iter().flat_map(|x| x.values.iter()).filter(|x| x.field == r.field).map(|x| x.value).fold(0.0, f64::max);
                if max > 0.0 && r.value > 0.0 {
                    let orders = (max / r.value).log10();
                    if residual_drop.as_ref().is_none_or(|(_, o)| orders < *o) {
                        residual_drop = Some((r.field.clone(), orders));
                    }
                }
            }
        }
        let settled = match p.ctx {
            Some(ctx) => {
                let series = fluidcraft::reports::Series::new(&reports, &p.samples, &ctx);
                let values: Vec<Vec<(f64, f64)>> = (0..reports.len()).map(|i| p.samples.iter().zip(series.at(i).iter()).map(|(x, y)| (x.time, *y)).collect()).collect();
                let ended = End::of(run_kind, &s.case.stopping, p.reason.as_deref()).ended;
                let mut all = settling::of_its_own(&case, settling::settling_of(&reports.0, &p.samples, &values, ended, ctx.start));
                // over a fire in still air the forces on the part never rest, and they are not what the run is for
                let measured = crate::still_air::measured(&s.case);
                all.retain(|x| measured.is_empty() || measured.iter().any(|r| r.name == x.report));
                all
            }
            None => vec![],
        };
        // enough to judge the result by: past the start-up, with values of its reports (if any)
        let judged = by_criteria || (started && crossed && (reports.0.is_empty() || !settled.is_empty()));
        let (finished, stopped_early) = (ended && judged, ended && !judged);
        // what the fields show on the walls counts once the flow has started
        let fields = p.fields.as_ref().filter(|_| finished || (p.state == RunState::Running && started));
        let wall_y_plus = phys_wall.and_then(|range| YPlus::by_area(fields?.zones.iter().flat_map(|z| wall_cells(z).into_iter().map(|(_, y, area)| (y, area))), range));
        // laminar share of the wall in a transition run
        let laminar_share = fields.and_then(|f| {
            let (mut wall, mut laminar) = (0.0, 0.0);
            for z in &f.zones {
                let Some(g) = z.field("Intermittency") else { continue };
                for (c, _, area) in wall_cells(z) {
                    if let Some(g) = g.values.get(c).filter(|g| g.is_finite()) {
                        wall += area;
                        laminar += if *g < 0.5 { area } else { 0.0 };
                    }
                }
            }
            (wall > 0.0).then(|| laminar / wall)
        });
        let (viscosity_at_bounds, unyielded_share) = match (law, fields) {
            (Some(nn), Some(f)) => rheology_shares(f, &nn),
            _ => (None, None),
        };
        let inner_at_max = (inner_limit && p.inner_at_max.1 > 0).then_some(p.inner_at_max);
        // the Courant number of a run in time: the largest any step had, the last step's and where
        // it was largest at the end, of the cells that limit a time step
        let courant = p.status.filter(|s| !steady && s.courant_max.is_some()).map(|s| {
            let spot = p.courant_spot.as_ref();
            let limiting = spot.and_then(|x| x.limiting);
            fluidcraft_advisor::CourantRunFacts {
                max_flow: p.courant_peak.0,
                last_flow: s.limiting_courant().unwrap_or(0.0),
                max_interface: (p.courant_peak.1 > 0.0).then_some(p.courant_peak.1),
                last_interface: s.interface_courant,
                flow_at: limiting.map_or(spot.and_then(|x| x.flow_at), |l| l.at),
                away_from_walls: s.courant_away_from_walls.is_some(),
                interface_at: spot.and_then(|x| x.interface_at),
                above_one: limiting.map(|l| l.above_one).or(spot.map(|x| x.above_one)),
                last_dt: s.time_step,
                alpha_substeps: free_surface_substeps,
            }
        });
        Some(RunFacts {
            finished,
            stopped_early,
            failed,
            steady,
            draft,
            steps: p.step,
            residual_drop,
            settled,
            wall_y_plus,
            laminar_share,
            viscosity_at_bounds,
            unyielded_share,
            inner_at_max,
            courant,
            energy_spot: p.energy_spot.clone().filter(|_| finished),
        })
    })
}

/// The shares of the cells (0–1) whose viscosity sits at the lowest and at the highest bound of
/// `nn`, and, for a law with a yield stress, whose stress (viscosity × shear rate) stays below
/// it: from a run's Viscosity and Shear rate fields.
fn rheology_shares(f: &crate::fields::FieldSet, nn: &fluidcraft_case::rheology::NonNewtonian) -> (Option<(f64, f64)>, Option<f64>) {
    let (lo, hi) = nn.bounds();
    let (mut n, mut at_lo, mut at_hi, mut below) = (0usize, 0usize, 0usize, 0usize);
    let tau_y = nn.law.yield_stress();
    for z in &f.zones {
        let Some(mu) = z.field("Viscosity") else { continue };
        let rate = z.field("Shear rate");
        for (c, m) in mu.values.iter().enumerate() {
            if !m.is_finite() {
                continue;
            }
            n += 1;
            at_lo += usize::from(*m <= lo * 1.001);
            at_hi += usize::from(*m >= hi * 0.999);
            if let (Some(t), Some(g)) = (tau_y, rate.and_then(|r| r.values.get(c))) {
                below += usize::from(m * g < t);
            }
        }
    }
    if n == 0 {
        return (None, None);
    }
    let n = n as f64;
    (Some((at_lo as f64 / n, at_hi as f64 / n)), tau_y.map(|_| below as f64 / n))
}

/// How far the result hangs on the mesh, as far as the advisor cares: from the runs of the case that
/// differ only in how fine their cells are ([`crate::meshstudy`]), or from a parameter study that
/// varies the grid.
pub fn study_facts(s: &Session) -> StudyFacts {
    let varied = crate::study::grid_uncertainty(s).unwrap_or_default();
    if varied.iter().any(|e| e.u.is_some()) {
        return StudyFacts { grids: 3, uncertainty: true, ..StudyFacts::default() };
    }
    let own = s.own_mesh_study();
    StudyFacts {
        grids: own.as_ref().map_or(1, |m| m.grids.len()),
        uncertainty: own.as_ref().is_some_and(|m| m.verifies()),
        moves: own.as_ref().and_then(|m| crate::meshstudy::move_of(m.main()?)),
        left: crate::meshstudy::left(s, own.as_deref()).into_iter().map(String::from).collect(),
    }
}

/// Stored checks only. Avoid building a mesh or reading its cells for advice.
/// An edited mesh can retain its old report, so verify the input hash and
/// stored copy before giving advice on a failing check.
fn measured_mesh_quality(s: &Session, current: Option<bool>) -> Option<fluidcraft_advisor::MeshQualityFacts> {
    let mesh = s.case.active_mesh()?;
    let checks = &mesh.generated.as_ref()?.quality;
    let value = |key: &str| checks.iter().find(|c| c.field == key).map(|c| c.value);
    let count = |key: &str| value(key).filter(|n| n.is_finite() && *n >= 0.0 && n.fract() == 0.0).map(|n| n as usize);
    let q = fluidcraft_advisor::MeshQualityFacts {
        invalid_cells: count("invalid_cells"),
        invalid_internal_faces: count("invalid_internal_faces"),
        invalid_boundary_faces: count("invalid_boundary_faces"),
        min_volume: value("min_volume"),
        negative_volumes: count("negative_volumes"),
        max_non_orthogonality: value("max_non_orthogonality"),
        min_volume_change: value("min_volume_change"),
        volume_jump_cells: count("volume_jump_cells"),
        last_layer: value("last_layer"),
        adaptive_quality: match &mesh.kind {
            MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } } if controls.mesher == fluidcraft_case::setup::Mesher::Trimmed && !s.case.meshes_from_sea_plan() => Some(controls.adaptive_quality),
            _ => None,
        },
    };
    if !q.needs_attention() {
        return None;
    }
    let fresh = current.unwrap_or_else(|| {
        crate::mesh::status(&s.case, s.case_path.as_deref(), s.part_box(), &mesh.name).is_ok_and(|status| status.up_to_date)
    });
    fresh.then_some(q)
}

impl Session {
    /// What the advisor knows now: the case, the part and the latest run when the setup has not
    /// changed since it started.
    pub fn advice_facts(&self) -> Facts {
        self.collect_advice(None)
    }

    /// Studio already checks the case on a worker. Never reload the part or
    /// hash triangles on the paint thread. A pending check gives no mesh advice.
    pub fn advice_with_status(&self, status: Option<&crate::mesh::MeshStatus>) -> (Vec<CaseIssue>, Facts) {
        let current = status.is_some_and(|s| {
            s.up_to_date && self.case.active_mesh().is_some_and(|m| {
                m.name == s.mesh && m.generated.as_ref().is_some_and(|g| Some(g.made_at_ms) == s.made_at_ms)
            })
        });
        let facts = self.collect_advice(Some(current));
        (self.issues_for(&facts), facts)
    }

    fn collect_advice(&self, mesh_current: Option<bool>) -> Facts {
        let part = self.part.as_ref().map(|p| p.size.map(|v| v * self.case.tunnel.scale));
        let changes = self.run_changes();
        let current = changes.as_ref().is_some_and(|c| c.is_empty());
        let run = if current { self.cached_run_facts() } else { self.stored_run_facts() };
        let mut f = facts(&self.case, part, run, study_facts(self));
        if f.fv_mesh.is_some() {
            f.mesh_quality = measured_mesh_quality(self, mesh_current);
        }
        // a finished run of an earlier setup: its checks are left out, and the case says why
        if let (Some(what), Some(r)) = (changes.filter(|c| !c.is_empty()), self.run.as_ref()) {
            if r.progress(|p| matches!(p.state, RunState::Finished | RunState::Stopped)) {
                f.stale_run = Some(StaleRun { run: self.run_number(), changed: what.into_iter().map(String::from).collect() });
            }
        }
        // the Courant numbers where an LES or DES resolved the eddies
        if let Some(sr) = f.scale_resolving.as_mut().filter(|s| current && s.turbulence.is_scale_resolving()) {
            sr.courant = resolved_courant(self);
        }
        // the latest run's coupling record (fsi.csv in its folder) and whether morphing stopped it
        if current {
            let folded = f.run.as_ref().and_then(|r| r.failed.as_ref()).is_some_and(|e| e.contains("morphing folded"));
            if let Some(x) = f.fsi.as_mut() {
                x.folded = folded;
                x.record = self.run_dir.as_ref().and_then(|d| fluidcraft_fsi::flow::read_record(&d.join("fsi.csv"))).map(|r| FsiRecord {
                    steps: r.steps,
                    unconverged: r.unconverged,
                    min_volume_ratio: r.min_volume_ratio,
                    max_displacement: r.max_displacement,
                });
            }
        }
        // the erosion map of the latest run of this setup: impacts per face, near-wall cells
        if let Some(sp) = f.spray.as_mut().filter(|s| s.model.erosion.is_some() && current) {
            sp.erosion_run = self.newest_run().and_then(|r| crate::particles::erosion_run_facts(&r.1));
        }
        // the DEM of the latest run of this setup: overlaps, spheres at walls, cells per sphere
        if let Some(d) = f.dem.as_mut().filter(|_| current) {
            d.run = self.newest_run().and_then(|r| crate::particles::dem_run_facts(&r.1));
        }
        // the age of air at the end of the latest run of this setup
        if let Some(x) = f.ventilation.as_mut().filter(|_| current) {
            x.age_at_end = self.run.as_ref().and_then(|r| r.progress(|p| p.fields.clone())).and_then(|fs| crate::ventilation::age_at_end(&fs));
        }
        // what the latest run of this setup found at its rotating zones (the free surface at a
        // frozen rotor or a sliding interface, the Courant number there)
        if let Some(r) = f.rotation.take() {
            let notes = if current { self.run.as_ref().map(|r| r.progress(|p| p.notes.clone())).unwrap_or_default() } else { vec![] };
            f.rotation = Some(r.with_notes(&notes));
        }
        // what the latest run of this setup reported at its mixing planes
        if let Some(m) = f.mixing.take() {
            let notes = if current { self.run.as_ref().map(|r| r.progress(|p| p.notes.clone())).unwrap_or_default() } else { vec![] };
            f.mixing = Some(m.with_notes(&notes));
        }
        // the mooring lines in the latest run of this setup (mooring.csv in its folder)
        if let Some(d) = self.run_dir.as_ref().filter(|_| current && !f.mooring.is_empty()) {
            crate::mooring::add_run(&mut f.mooring, &self.case.setup, d);
        }
        // the cells at the far-field noise's sources, from the record of the latest run of this setup
        if let Some(a) = f.acoustics.as_mut().filter(|a| a.max_frequency.is_some() && current) {
            a.cells = self.newest_run().map(|r| crate::acoustics::record_cells(&r.1)).unwrap_or_default();
        }
        // what the latest run of this setup said about its rotors' angles of attack
        if current {
            blades::run_notes(self, &mut f.blades);
        }
        // how far the cells next to the rough walls reach
        if let Some(r) = f.roughness.as_mut().filter(|_| current) {
            roughness::first_cells(self, r);
        }
        // the liquid film of the latest run of this setup: its thickness against the cells next
        // to its walls, its Reynolds number
        if let Some(x) = f.film.as_mut().filter(|_| current) {
            film::add_run(self, x);
        }
        f
    }

    /// Whether advice `rule` at tree node `node` can be accepted now: the advice must be firing
    /// at that node (its error says where it fires, else what is wrong with the rule's name),
    /// and an error cannot be accepted. `advice.accept` asks it before it keeps the acceptance.
    pub fn check_accept(&self, rule: &str, node: &str) -> Result<(), String> {
        let mut found = self.case.issues();
        found.extend(fluidcraft_advisor::advise(&self.advice_facts()));
        fluidcraft_advisor::check_acceptable(rule, node, &found)
    }

    /// Every problem with the case: the checks that keep it from running and the
    /// best-practice advice, with deviations the user accepted shown as accepted.
    pub fn issues(&self) -> Vec<CaseIssue> {
        self.issues_for(&self.advice_facts())
    }

    fn issues_for(&self, f: &Facts) -> Vec<CaseIssue> {
        let mut v = self.case.issues();
        v.extend(fluidcraft_advisor::advise(f));
        v.extend(self.refinement_issue());
        v.extend(self.memory_issue());
        fluidcraft_advisor::apply_accepted(v, &self.case.accepted)
    }

    /// [`Session::issues`] and what only a look at the generated mesh tells (it takes longer: it
    /// works out whether the mesh is up to date): the checks of a run's preflight and `case.check`.
    pub fn prerun_issues(&self) -> Vec<CaseIssue> {
        let mut v = self.issues();
        if let Ok(st) = crate::mesh::status(&self.case, self.case_path.as_deref(), self.part_box(), &self.case.solver.mesh) {
            v.extend(self.mesh_memory_issue(&st));
            v.extend(crate::mesh::stale_issue(&st));
        }
        v
    }

    /// What keeps a finite-volume run out of this computer's memory, with the cells that the state `st` of its mesh tells of.
    pub fn mesh_memory_issue(&self, st: &crate::mesh::MeshStatus) -> Option<CaseIssue> {
        let e = self.fv_estimate_alone(Some(st))?;
        crate::cost::memory_issue(&st.mesh, &e, || self.fv_levels(Some(st)), fluidcraft_mesh::memory::Left::now()?)
    }

    /// What keeps a run of the case out of this computer's memory, on the lattice or on the mesh whose state is `st`.
    pub(crate) fn run_memory_issue(&self, st: Option<&crate::mesh::MeshStatus>) -> Option<CaseIssue> {
        self.memory_issue().or_else(|| self.mesh_memory_issue(st?))
    }

    /// An error when the lattice's refinement boxes cannot be laid out around the part, such as
    /// for one that reaches to an inlet: the run would refuse to start with the same words.
    fn refinement_issue(&self) -> Option<CaseIssue> {
        let part = self.part.as_ref()?;
        let o = self.case.tunnel_opts();
        if o.refinement.is_off() || !matches!(self.case.solver.method, fluidcraft::case::SolverMethod::Lbm { .. }) {
            return None;
        }
        let e = fluidcraft::tunnel::level_grids(part.size.map(|v| v * o.scale), &o).err()?;
        Some(CaseIssue::error(fluidcraft_case::issue::NodePath::new(&["tunnel", "refinement"]), e))
    }

    /// What keeps the lattice out of this computer's memory: an error when a run cannot start (it
    /// would refuse with the same words), a warning when the disk would stand in for the memory.
    fn memory_issue(&self) -> Option<CaseIssue> {
        use fluidcraft_mesh::memory::{Fit, Left};
        let part = self.part.as_ref()?;
        if !matches!(self.case.solver.method, fluidcraft::case::SolverMethod::Lbm { .. }) {
            return None;
        }
        let o = self.case.tunnel_opts();
        let (fit, words) = fluidcraft::tunnel::memory_problem(part.size.map(|v| v * o.scale), &o, Left::now()?)?;
        let node = fluidcraft_case::issue::NodePath::new(&["meshes", &self.case.solver.mesh]);
        Some(if fit == Fit::No { CaseIssue::error(node, words) } else { CaseIssue::warning(node, words) })
    }

    /// Where the case stands on the validity ladder.
    pub fn verdict(&self) -> fluidcraft_advisor::Verdict {
        let f = self.advice_facts();
        let v = self.issues_for(&f);
        fluidcraft_advisor::verdict(&v, f.run.as_ref(), &f.study)
    }

    /// True when the latest run was made from the setup as it is now. Accepting advice, scenes
    /// and plots do not change what was simulated, and neither do the stopping criteria: a run
    /// goes on with new ones (`run.more`), so its checks stay.
    pub fn run_is_current(&self) -> bool {
        self.run_changes().is_some_and(|c| c.is_empty())
    }

    /// What the checks of the latest run are of, changed since it started, in words (empty: the
    /// run is the case's); `None` without a run. The stopping criteria and the tunnel's run
    /// length are left out, as for [`Session::solution_outdated`]: a run goes on with new ones.
    /// The solver's settings, the mesh the run uses and the reports are compared whole, since the
    /// checks read them (a mesh the run does not use may come and go).
    fn run_changes(&self) -> Option<Vec<&'static str>> {
        self.run.as_ref()?;
        let (c, n) = (self.case_at_run.as_ref()?, &self.case);
        let mut what = vec![];
        if c.setup != n.setup {
            what.push("the setup");
        }
        if c.active_mesh() != n.active_mesh() {
            what.push("the mesh");
        }
        if c.solver != n.solver {
            what.push("the solver");
        }
        // the flow-throughs of the tunnel are the run's length, as the stopping criteria are
        let tunnel = |c: &fluidcraft::case::Case| fluidcraft::tunnel::TunnelOpts { flow_throughs: 0.0, ..c.tunnel.clone() };
        if tunnel(c) != tunnel(n) {
            what.push("the part or the flow");
        }
        if c.reports != n.reports {
            what.push("the reports");
        }
        Some(what)
    }

    fn cached_run_facts(&self) -> Option<RunFacts> {
        let (seq, ended) = self.run.as_ref()?.progress(|p| (p.seq, !p.state.active()));
        let facts = || {
            let f = run_facts(self);
            if let (true, Some(f), Some(dir)) = (ended, &f, &self.run_dir) {
                keep_facts(dir, f);
            }
            f
        };
        self.facts_once((self.run_id, seq, self.case_no, u64::MAX), facts)
    }

    /// Keep what the checks go by of the session's run beside its results once it has ended, so that
    /// the case is judged by it when it is opened again.
    pub(crate) fn keep_run_facts(&self) {
        if self.run_is_current() && !self.running() {
            self.cached_run_facts();
        }
    }

    /// What the checks go by of the stored run whose answer a case opened again shows, as long as
    /// nothing but when the run stops was changed since. (A run that went on after it had ended and
    /// was cut short has those of its first end.) Whether its answer has settled is judged again, from
    /// the values it stored: so the advice says the same as the values beside it, whatever version of
    /// the program the run was made with.
    fn stored_run_facts(&self) -> Option<RunFacts> {
        let kept = || {
            let run = crate::runs::shown(self).filter(|r| r.manifest.finished_ms.is_some() && r.checks_hold(self))?;
            let t = std::fs::read_to_string(run.folder.join(FACTS)).ok()?;
            let f: RunFacts = serde_json::from_str(&t).ok()?;
            let settled = settling::of_its_own(&run.case, run.rows.iter().filter_map(|r| r.settling.clone()).collect());
            (!f.stopped_early).then_some(RunFacts { settled, energy_spot: run.manifest.energy_spot.clone(), ..f })
        };
        self.facts_once(self.shown_key().filter(|_| self.reads_stored_run())?, kept)
    }

    /// `facts`, worked out once for each `key`: Studio asks for them in every frame.
    fn facts_once(&self, key: crate::runs::ShownKey, facts: impl FnOnce() -> Option<RunFacts>) -> Option<RunFacts> {
        let mut cache = crate::guard::lock(&self.run_facts_cache);
        if let Some((_, f)) = cache.as_ref().filter(|(k, _)| *k == key) {
            return f.clone();
        }
        let f = facts();
        *cache = Some((key, f.clone()));
        f
    }
}

/// In a run's folder: what the checks go by of it ([`RunFacts`]).
const FACTS: &str = "checks.json";

/// Write `f` to the folder `dir` of its run. (Without the file the case is judged by its set-up alone when it is
/// opened again, which is no reason to stop.)
fn keep_facts(dir: &Path, f: &RunFacts) {
    if let Ok(t) = serde_json::to_string_pretty(f) {
        let _ = std::fs::write(dir.join(FACTS), t);
    }
}

/// A 2D case's thickness and chord, and the Reynolds number on the chord.
pub(crate) fn two_d_facts(c: &Case) -> Option<fluidcraft_advisor::TwoDFacts> {
    use fluidcraft::case::ReportKind as K;
    let t = c.two_d()?;
    let ctx = crate::fv::context(c, None);
    let nu = crate::fields::fv_viscosity(c);
    let reynolds = t.chord.filter(|_| nu > 0.0 && ctx.speed > 0.0).map(|l| ctx.speed * l / nu);
    let chord_used = c.reports.iter().any(|r| match &r.kind {
        K::ForceCoefficient { reference_area, .. } => reference_area.is_auto(),
        K::MomentCoefficient { reference_area, reference_length, .. } => reference_area.is_auto() || reference_length.is_none(),
        _ => false,
    });
    Some(fluidcraft_advisor::TwoDFacts { thickness: t.thickness, chord: t.chord, chord_used, reynolds })
}

/// The pressure solver the user forced, with the cells of the mesh (none while it is automatic, and none for a
/// solver without a pressure equation).
fn pressure_solver_facts(c: &Case) -> Option<fluidcraft_advisor::PressureSolverFacts> {
    use fluidcraft::linear_solver::LinearSolver;
    use fluidcraft_advisor::ForcedSolver;
    if c.linear_solver_refused().is_some() {
        return None;
    }
    let forced = match c.solver.linear_solver {
        LinearSolver::Auto => return None,
        LinearSolver::Dic => ForcedSolver::Dic,
        LinearSolver::Amg => ForcedSolver::Amg,
    };
    Some(fluidcraft_advisor::PressureSolverFacts { forced, cells: fluidcraft::linear_solver::mesh_cells(c) })
}

/// The prism layers an automated mesh's controls ask for, with the y+ of a first layer you set
/// (a thickness turned into y+ as the mesher does: with a flat plate's skin friction at the
/// body length, or a pipe's in a passage).
fn planned_layers(c: &fluidcraft_case::setup::AutoMeshControls, flow: Option<&Flow>, passage: Option<&Passage>) -> PlannedLayers {
    use fluidcraft_fv::auto_mesh::{inside, wall_distance, Flow as MeshFlow};
    let of = |speed, nu| MeshFlow { speed, nu, y_plus: 1.0, resolve_wall: false, inviscid: false };
    let of_first = |t: f64| {
        let one = match (passage, flow) {
            (Some(p), _) => inside::wall_distance(of(p.speed, p.nu), p.diameter, 1.0),
            (None, f) => wall_distance(of(f?.speed, f?.nu), f?.body(), 1.0),
        };
        (one > 0.0 && t > 0.0).then(|| t / one)
    };
    let (y_plus, set_by) = match (c.first_layer, c.y_plus) {
        (Some(t), _) => (of_first(t), Some("first_layer")),
        (None, Some(y)) => (Some(y), Some("y_plus")),
        (None, None) => (None, None),
    };
    PlannedLayers { none: c.no_prism_layers, y_plus, set_by: y_plus.and(set_by).map(str::to_string) }
}

/// Is the case made for how hot a part gets? Nobody asks for the lift of a heat sink, or for the load on each of its fins.
fn for_its_temperature(c: &Case) -> bool {
    c.headline_report().is_some_and(|r| fluidcraft::reports::gives_temperatures(&c.reports.0, r))
}

/// The parts' surfaces and the force and moment reports on them, for `bp.reports.*`.
fn load_part_facts(c: &Case) -> Option<fluidcraft_advisor::LoadPartFacts> {
    use fluidcraft::case::ReportKind as K;
    let is_load = |k: &K| matches!(k, K::Force { .. } | K::ForceCoefficient { .. } | K::Moment { .. } | K::MomentCoefficient { .. });
    let loads: Vec<_> = c.reports.iter().filter(|r| is_load(&r.kind)).collect();
    if loads.is_empty() || for_its_temperature(c) {
        return None;
    }
    let names: Vec<String> = if c.tunnel.parts.is_empty() {
        if c.tunnel.stl.as_os_str().is_empty() {
            vec![]
        } else {
            vec![crate::commands::stl_part_name_of(c)]
        }
    } else {
        c.tunnel.parts.iter().map(|p| p.name.clone()).collect()
    };
    let parts: Vec<(String, usize, String)> = names
        .into_iter()
        .filter_map(|n| {
            let s = crate::nodeactions::part_surfaces(c, &n)?;
            Some((n, s.len(), s.first().cloned().unwrap_or_default()))
        })
        .collect();
    // (counted for a part that is one surface: what there is to split)
    let apart = matches!(parts.as_slice(), [(_, 1, _)]).then(|| crate::session::case_part_geometry(c)).flatten().map_or(0, |g| g.pieces_apart());
    Some(fluidcraft_advisor::LoadPartFacts {
        parts,
        apart,
        // (one that has it shows how the load is shared)
        total_only: if loads.iter().any(|r| r.per_surface) { vec![] } else { loads.iter().filter(|r| r.surfaces.is_empty()).map(|r| r.name.clone()).collect() },
        loads: loads.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_walls_of_the_parts_are_judged_and_not_the_road_under_them() {
        use fluidcraft_post::{Field, FieldKind, Zone, ZoneMesh};
        // layers of three cells: the lowest on `below`, the highest on the road
        let zone = |layers: usize, below: &str| {
            let mut b = fluidcraft_mesh::block::BlockMesh::new([3, 1, layers], [0.0; 3], [3.0, 1.0, 2.0]);
            for (side, name) in b.sides.iter_mut().zip(["Car/Front", "Car/Back", "Car/Left", "Car/Right", below, "domain/z-"]) {
                side.0 = name.into();
            }
            let y = [50.0, f64::NAN, 70.0, 9e4, 2e5, 0.0][6 - 3 * layers..].to_vec();
            let y = Field::new("Wall y+", "", FieldKind::Scalar, y);
            Zone { name: "Fluid".into(), mesh: ZoneMesh::Poly(std::sync::Arc::new(b.build().unwrap())), transform: Default::default(), mask: Default::default(), fields: vec![y] }
        };
        // (a cell at the end of the row has four of the car's walls, a square metre each)
        assert_eq!(wall_cells(&zone(2, "Car/Floor")), [(0, 50.0, 4.0), (2, 70.0, 4.0)]);
        // cells that are at both when there are no others, by what they have of the car: they are twice as high here
        assert_eq!(wall_cells(&zone(1, "Car/Floor")), [(0, 9e4, 7.0), (1, 2e5, 5.0)]);
        // and a channel has no other walls than its sides
        let mut channel = zone(2, "domain/z+");
        let mut b = fluidcraft_mesh::block::BlockMesh::new([3, 1, 2], [0.0; 3], [3.0, 1.0, 2.0]);
        b.sides.iter_mut().for_each(|s| s.0 = format!("domain/{}", s.0));
        channel.mesh = ZoneMesh::Poly(std::sync::Arc::new(b.build().unwrap()));
        assert_eq!(wall_cells(&channel), [(0, 50.0, 4.0), (2, 70.0, 4.0), (3, 9e4, 4.0), (4, 2e5, 3.0)]);
    }
}
