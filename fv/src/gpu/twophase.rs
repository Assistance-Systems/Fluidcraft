//! The two-phase VOF time step on the device: [`GpuTwoPhase`].
//!
//! [`TwoPhase::step`] (water and air, one momentum equation for the mixture, PISO on p_rgh) with its fields on the GPU.
//! The case is built on the host as always ([`TwoPhase::new`], `set_calm_water` or `set_water`, the turbulence model)
//! and handed over ([`GpuTwoPhase::new`], [`GpuTwoPhase::load`]); a step is [`GpuTwoPhase::step`], and [`GpuTwoPhase::to_host`]
//! brings the state back, so a run can go from the CPU to the device and back at any step. The device does what the
//! CPU's step does, in its order:
//!
//! 1. **the phase fraction** (phase A, one submission and one read-back): the old time level of the velocity, the
//!    face flux and the density, the boundary values of the pressure patches, the Courant numbers of the cells and of the
//!    free surface, the flux extrapolated to the middle of the step with BDF2 (`φⁿ + ½ dt/dtⁿ⁻¹ (φⁿ − φⁿ⁻¹)`), and
//!    the transport of α ([`GpuAlpha`], with its sub-stepping; the read-back is the control block that holds the
//!    statistics, the Courant numbers and the number of sub-steps the device decided on);
//! 2. **the mixture**: ρ and μ of the cells and faces from the new α ([`GpuMixture`], with μ + ρ ν_t of the
//!    eddy viscosity), the boundary values of the pressure patches again (α is the cell's where the flux leaves and the
//!    still water's where it enters, p_rgh follows), the mass flux ρ_air φ + Δρ φ_α, the wall viscosity of the wall
//!    treatment;
//! 3. **the momentum matrices** with the conservative time term and the variable-step BDF2 correction (`k_tp_time`),
//!    the damping zones' sink `−ρ σ (u − target)` and the frame's acceleration `ρ a` (both in the same kernel: σ per
//!    cell, the target and the acceleration are step constants), convection by the mass flux with the limited gradient,
//!    the viscous term with the mixture's μ and the non-orthogonal correction; r_AU (one for each velocity component where
//!    a symmetry plane or a slip wall gives them diagonals of their own), its face value (the fluids of the two cells stand one
//!    behind the other on the way between the centres), the transient Rhie-Chow term from
//!    the old fluxes and the gravity flux `phig` (plain: `−(g·x_f) Δρ |S|²/(d·S) rAUf`; with level gravity from the module
//!    of [`GpuTwoPhaseOptions::level_gravity`]);
//! 4. **the momentum predictor** when [`Settings::momentum_predictor`] is on (a matrix of its own per component, what the
//!    cells gain by the balanced face forces, BiCGStab to [`Settings::predictor_rel_tol`]);
//! 5. **the PISO correctors**: HbyA, its face flux plus `phig` and the Rhie-Chow term, the divergence, the p_rgh matrix
//!    `−∇·(rAUf ∇p_rgh)` with, where the cells of the mesh slant, what the lines between their centres miss of the forces
//!    (`TwoPhase::askew_gain`: from what the cells gain with the latest pressure), the level pinned in cell 0 when no patch
//!    fixes it, the solve (CG with the aggregation multigrid cycle on the device), the corrected flux and the cell
//!    velocities, which gain what the fluxes of their faces gain (balanced force). The assembly of a corrector is the first submission of its
//!    solve and the correction the last ([`SolveAround`]: no submission or wait of its own). In a fluid so thick that they leave
//!    out friction the step ends with [`friction`]: three more solves;
//! 6. **turbulence** ([`GpuTurbulence`], k-ω SST in the kinematic form with the water's viscosity, as the CPU's step);
//! 7. **the report** ([`StepReport`]): the Courant numbers, the statistics of α, the first p_rgh solve's residual,
//!    the continuity and the largest speed (reductions in the last corrector's submission), the volume error and the
//!    iteration counts.
//!
//! # Host costs
//!
//! A step is one submission and one wait for the phase fraction (a second only when the Courant number asks for more
//! α sub-steps than the last step's count predicted), one momentum solve submission when the predictor is on, and for each
//! pressure solve (correctors × (non-orthogonal correctors + 1)) the solver's submissions: one when its first block of
//! iterations is enough and the multigrid set-up of the matrix is kept, two with the multigrid cycle (the coarsest matrix
//! comes back for the host's inverse). A step in a thick fluid has three solves more ([`friction`]). Nothing is read back
//! inside the corrector loop but the solvers' convergence scalars; the report's numbers come with the last solve's. The
//! tests count them ([`stats`](super::stats)).
//!
//! # What a towing-tank case asks every step
//!
//! The KCS hull-resistance case (`examples/kcs.rs --fixed --gpu`) drives the solver like this, and none of it goes through
//! the host's copy of the case:
//!
//! * **the tank accelerates with the inlet ramp**: [`GpuTwoPhase::set_patch_velocity`] (three queued writes of the
//!   patch's slice of the boundary values), [`GpuTwoPhase::set_damping_target`] and
//!   [`GpuTwoPhase::set_frame_acceleration`] (twelve numbers of the step's constants); the damping zones themselves
//!   ([`TwoPhase::add_damping_zone`]) are the cells' rates σ of [`GpuTwoPhase::load`];
//! * **the time step from the Courant numbers**: [`GpuTwoPhase::stable_dt`], [`GpuTwoPhase::courant`],
//!   [`GpuTwoPhase::auto_alpha_substeps`]. The numbers are those of the flux the last step left, made in that
//!   step's last submission (`flux` copied to the α flux's array and the Courant kernels of [`GpuAlpha`] run once more) and
//!   read back with the report: no submission or wait of their own; before the first step, or after a
//!   [`GpuTwoPhase::load`], they cost one;
//! * **the force on the hull**: [`GpuTwoPhase::set_force_patches`] once, then [`GpuTwoPhase::wall_force_parts`] after
//!   every step, as `FreeSurfaceRun::wall_force_parts` has it (pressure part, viscous part): per boundary face the
//!   total pressure `p_rgh + ρ g·x_f` times the area vector, and the wall shear `μ_w (u_c + ∇u_c·t − u_wall)/d_n |S|` with the
//!   least-squares gradient of the new velocity and the wall treatment's viscosity, summed over the faces of the patches
//!   by two fixed-shape tree reductions. They run in the last submission of the step (after the turbulence update, as the
//!   wall viscosity is the model's of the new step) and come back with its read-back;
//! * **the monitors**: the largest speed is [`StepReport::max_speed`], the water volume and the mass error are
//!   [`GpuTwoPhase::water_volume`] and [`GpuTwoPhase::mass_error`] (the statistics of the α step);
//! * **the output**: [`GpuTwoPhase::to_host`] when a file is written, not every step.
//!
//! # Gravity and the level gravity of the free surface
//!
//! [`GravityFlux`] is the face flux of the weight: [`GravityFlux::Plain`] (the mixture's density at the face, the
//! default and the one with `Settings::level_gravity = false`) or [`GravityFlux::Level`], with the water level in its cell,
//! [`Settings::level_gravity`], from a module that implements [`LevelGravityPlan`] (the device version of
//! `TwoPhase::level_gravity_flux`, `GpuLevelGravity`): its steps go into the step's plan after the ones that make
//! `rAUf` and before the ones that use `phig`, in the same submissions as the rest. The module is made for a case with
//! level gravity on by [`GpuTwoPhaseOptions::level_gravity`]; a case with it on (the default) and no such module is
//! refused by name.
//!
//! # What is not on the device
//!
//! [`TwoPhase::gpu_blockers`] names it: a moving mesh, overset constraints, cavitation, heat, more than two fluids, physics
//! zones, surface tension, rotating zones, forcing zones (wave making; the damping zones are on the device), wave inlets, a
//! liquid outside a pressure boundary, periodic faces, and the turbulence models other than k-ω SST and its detached-eddy
//! variants (SST-DES, SST-DDES, SST-IDDES; large-eddy simulation, SA-DES and SST-SAS stay on the CPU in a free-surface run, as does
//! the damping of the turbulence at the interface), and the full viscous stress at the interface
//! ([`crate::vof::inter::Settings::full_viscous_stress`]: the transposed part of the viscous stress is not ported; off, a run is as it
//! was). [`GpuTwoPhase::new`] returns an error with those names, and the caller runs the case on the CPU.
//!
//! # Detached-eddy simulation under a free surface
//!
//! With SST-DES, DDES or IDDES the model runs on the device as in a single-phase run ([`GpuTurbulence`] with its DES state), and
//! momentum is convected as the CPU's `vof::scale` does it: the upwind scheme implicit, and an explicit correction to the
//! scheme the VOF solver uses (linear upwind with the limited gradient of the settings) in the interface cells (0.01 < α < 0.99)
//! and their neighbours, to the low-dissipation scheme of the scale-resolving model (the hybrid scheme with the upwind weight σ of
//! the model, with the cell-limited gradient) everywhere else. The step's first kernel (`k_tp_split`) marks the interface cells
//! and takes the weights from the model; [`FvDevice::convection_split`] does the convection of every component. The tests
//! (`gpu_des`) compare the closed sloshing box of `vof_scale` with the CPU's to 1e-9 in 64-bit numbers and show that the scheme
//! is in force (a CPU run without it differs by 1e-3).

#![allow(clippy::needless_range_loop)]

mod friction;
mod halves;
mod walls;

use super::alpha::{GpuAlpha, GpuMixture};
use super::context::{read_staging, GpuContext, Precision};
use super::field::{DeviceMatrix, GpuArray, GpuField};
use super::fvk::Role::*;
use super::fvops::{kernel_stats, reset_kernel_stats, FvDevice, KernelStat, Op, Plan, SolveAround, SolveJob, Step};
use super::geom::{pack, unpack};
use super::krylov::DeviceMethod;
use super::turb::GpuTurbulence;
use crate::amg::AmgSettings;
use crate::field::Bc;
use crate::FvMesh;
use crate::ops::{Convection, TimeScheme};
use crate::solve::{Controls, SolveInfo};
use crate::vof::inter::edges::SharpEdges;
use crate::vof::inter::walls::{LENGTHWISE, ONE_WALL, TOO_THIN};
use crate::vof::inter::{up_axis, GradientLimiter, PreviousLevel, Settings, StepReport, TwoPhase, LEAN_ON_FIT};
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::{PatchKind, V3};
use friction::Friction;
use halves::HowFacesCount;
use std::sync::{Arc, Mutex};
use std::time::Instant;
use walls::{too_thin, BesideWalls};

/// The level gravity of a free surface on the device ([`Settings::level_gravity`]): the weight between the cells as a flux
/// through every face, with the water lying still at the bottom of the cells it shares with air, made by a module of the
/// device (`GpuLevelGravity`) as steps of the step's plan. Implementing it for that module is its three lines
/// `fn steps(&self, dev, alpha, rho, r_auf, phig) { GpuLevelGravity::steps(self, dev, alpha, rho, r_auf, phig) }`.
pub trait LevelGravityPlan: Send + Sync {
    /// The steps that make `phig` (one number per face, zero on the boundary faces) from the phase fraction `alpha`
    /// (the cells' values), the mixture density `rho` of the cells and the face coefficient `r_auf` (the coefficient of the
    /// pressure on the faces). Called once, when the gravity flux is chosen ([`GpuTwoPhase::set_gravity_flux`]): the buffers do
    /// not change afterwards. Nothing is run or submitted here.
    fn steps(&self, dev: &FvDevice, alpha: &GpuField, rho: &GpuArray, r_auf: &GpuArray, phig: &GpuArray) -> Result<Plan, String>;
}

/// How the weight enters the face flux of the pressure equation.
#[derive(Clone)]
pub enum GravityFlux {
    /// `−(g·x_f) (ρ_N − ρ_P) |S|²/(d·S) rAUf` on the inner faces (the CPU's with `Settings::level_gravity` off).
    Plain,
    /// With the water level in its cells, from another module of the device (see [`LevelGravityPlan`]).
    Level(Arc<dyn LevelGravityPlan>),
}

/// The most iterations of a pressure solve.
const PRESSURE_ITERATIONS: usize = 2000;

/// Makes the level gravity module of a device: `(device, mesh, gravity, ρ_water, ρ_air)`, which is the argument list of
/// `GpuLevelGravity::new`.
pub type LevelGravityFactory = Box<dyn Fn(&FvDevice, &FvMesh, [f64; 3], f64, f64) -> Result<Arc<dyn LevelGravityPlan>, String>>;

/// The linear solvers a step uses on the device and the level gravity module.
pub struct GpuTwoPhaseOptions {
    /// The momentum predictor's equations (not symmetric): [`DeviceMethod::BiCgStab`].
    pub momentum: DeviceMethod,
    /// The p_rgh equation (symmetric): [`DeviceMethod::PcgAmg`] with the GPU's multigrid settings by default; when the
    /// hierarchy does not suit the matrix or fit the device the step goes on with [`DeviceMethod::Pcg`] (Jacobi) and says so
    /// in [`GpuTwoPhase::pressure_fallback`].
    pub pressure: DeviceMethod,
    /// How to make the level gravity module for a case with `Settings::level_gravity` on (gravity on): called by
    /// [`GpuTwoPhase::with_options`]. The default is the device module [`super::GpuLevelGravity`]; `None`: such a case is
    /// refused.
    pub level_gravity: Option<LevelGravityFactory>,
}

impl LevelGravityPlan for super::GpuLevelGravity {
    fn steps(&self, dev: &FvDevice, alpha: &GpuField, rho: &GpuArray, r_auf: &GpuArray, phig: &GpuArray) -> Result<Plan, String> {
        super::GpuLevelGravity::steps(self, dev, alpha, rho, r_auf, phig)
    }
}

/// The level gravity module of the device ([`super::GpuLevelGravity`]) as a [`LevelGravityFactory`].
pub fn device_level_gravity() -> LevelGravityFactory {
    Box::new(|dev, m, g, rho_water, rho_air| {
        Ok(Arc::new(super::GpuLevelGravity::new(dev, m, g, rho_water, rho_air)?) as Arc<dyn LevelGravityPlan>)
    })
}

impl Default for GpuTwoPhaseOptions {
    fn default() -> Self {
        GpuTwoPhaseOptions {
            momentum: DeviceMethod::BiCgStab,
            pressure: DeviceMethod::PcgAmg(AmgSettings::gpu()),
            level_gravity: Some(device_level_gravity()),
        }
    }
}

/// Wall time of the phases of the last step, in seconds, when [`GpuTwoPhase::profile`] is set (every phase is then waited
/// for, which costs the overlap of the merged submissions).
#[derive(Clone, Copy, Debug, Default)]
pub struct TwoPhaseTimes {
    /// The old levels, the boundary values, the Courant numbers and the transport of α.
    pub alpha: f64,
    /// The mixture, the momentum matrices, r_AU, the Rhie-Chow term and the gravity flux, and the predictor's matrices.
    pub momentum_assembly: f64,
    /// The momentum predictor's solves.
    pub momentum_solve: f64,
    /// HbyA, its flux, the divergence and the p_rgh matrices of all correctors.
    pub pressure_assembly: f64,
    pub pressure_solve: f64,
    /// The corrected flux, the velocity and the report's reductions.
    pub correction: f64,
    /// The friction that the correctors leave out of a thick fluid.
    pub friction: f64,
    pub turbulence: f64,
    /// The Courant numbers of the new flux and the force on the force patches (the outputs of the end of a step).
    pub outputs: f64,
}

fn view(f: &GpuField) -> GpuField {
    GpuField {
        name: format!("{}-view", f.name),
        cells: f.cells.clone(),
        boundary: f.boundary.clone(),
        bcs: f.bcs.clone(),
        carried: f.carried,
        bc_table: f.bc_table.clone(),
        old: f.old.clone(),
        old_old: f.old_old.clone(),
        has_old: false,
        has_old_old: false,
    }
}

fn push(plan: &mut Plan, op: Result<Op, String>) -> Result<(), String> {
    plan.push(Step::Dispatch(op?));
    Ok(())
}

/// How [`through_faces`] takes what the cells have to a face between two of them.
#[derive(Clone, Copy)]
enum OnFaces<'a> {
    /// Interpolated, by the distance to the face.
    Linear,
    /// As the pressure's coefficient (`on_the_faces`), by how heavy the halves of the way between the centres are.
    Coefficient,
    /// Each cell by its share of what the face moves, of which these are the owners' ([`HowFacesCount::shares_of_the_way`]).
    ByShares(&'a GpuArray),
    /// As `Coefficient`, with halves that are all as heavy as their cells.
    EvenCoefficient,
}

/// Append `out`, on the faces what the components of the velocity have in the cells: `by` is one array for all of them, or
/// one each, which count by how much of a face they go through (`through_faces` of the CPU). `faces` has how heavy the halves of the way are.
fn through_faces(dev: &FvDevice, plan: &mut Plan, by: &[GpuArray], how: OnFaces, faces: &HowFacesCount, out: &GpuArray) -> Result<(), String> {
    match (by, how) {
        ([one], OnFaces::Linear) => dev.interpolate(plan, one, out),
        ([one], OnFaces::ByShares(w)) => push(plan, dev.op("k_tp_byshares", &[Own, Nbr], &[(Ia, &one.buf), (Ih, &w.buf), (Oa, &out.buf)], &[], &[], dev.n_faces())),
        ([one], _) => {
            let weigh = matches!(how, OnFaces::Coefficient) as u32;
            push(plan, dev.op("k_tp_behind", &[Own, Nbr, Wt], &[(Ia, &one.buf), (Ih, &faces.0.buf), (Oa, &out.buf)], &[], &[weigh], dev.n_faces()))
        }
        _ => {
            let (kind, count) = match how {
                OnFaces::Linear => (0, &faces.0),
                OnFaces::Coefficient => (1, &faces.0),
                OnFaces::ByShares(w) => (2, w),
                OnFaces::EvenCoefficient => (3, &faces.0),
            };
            push(
                plan,
                dev.op(
                    "k_tp_through",
                    &[Own, Nbr, Wt, Sf],
                    &[(Ia, &by[0].buf), (Ib, &by[1].buf), (Ic, &by[by.len() - 1].buf), (Ih, &count.buf), (Oa, &out.buf)],
                    &[],
                    &[kind, by.len() as u32],
                    dev.n_faces(),
                ),
            )
        }
    }
}

/// Append `out`, the matrix of the whole momentum equation of component `i`: `a`, which the correctors take apart, with the
/// forces in the cells in its source, by what the velocities `gain` from them, and relaxed towards the velocity `u` by the λ of
/// the step's constants `tc`.
fn whole_matrix(dev: &FvDevice, plan: &mut Plan, i: usize, a: &DeviceMatrix, u: &GpuField, [gain, tc]: [&GpuArray; 2], out: &DeviceMatrix) -> Result<(), String> {
    push(
        plan,
        dev.op(
            "k_tp_pred",
            &[],
            &[(Ia, &a.source.buf), (Ib, &a.diag.buf), (Ic, &u.cells.buf), (Id, &gain.buf), (Il, &tc.buf), (Oa, &out.source.buf), (Ob, &out.diag.buf)],
            &[],
            &[i as u32],
            dev.n_cells(),
        ),
    )
}

/// What the velocities gain when the forces on the faces and a pressure are taken together (`TwoPhase::gain`), of a mesh with
/// slanted cells.
struct Gain {
    /// Along the lines between the centres, as fluxes.
    along: GpuArray,
    /// In the cells.
    cells: GpuArray,
}

impl Gain {
    /// Append it for the forces' fluxes `applied`, made with the coefficients `r_f`, and the pressure `p`; in the cells by how heavy what each
    /// line moves there is, if there are `halves`.
    fn steps(&self, dev: &FvDevice, plan: &mut Plan, applied: &GpuArray, r_f: &GpuArray, p: &GpuField, (faces, halves): (&HowFacesCount, bool)) -> Result<(), String> {
        push(
            plan,
            dev.op(
                "k_tp_straight",
                &[Own, Nbr, Fpat, Sf, Dlt],
                &[(Ia, &applied.buf), (Ib, &r_f.buf), (Ic, &p.bc_table), (Id, &p.cells.buf), (Ie, &p.boundary.buf), (Oa, &self.along.buf)],
                &[],
                &[],
                dev.n_faces(),
            ),
        )?;
        let buffers = [(Ia, &self.along.buf), (Ic, &p.bc_table), (Ih, &faces.0.buf), (Oa, &self.cells.buf)];
        push(plan, dev.op("k_tp_net", &[Own, Cst, Cfc, Fpat, Sf, Dlt], &buffers, &[], &[halves as u32], dev.n_cells()))
    }
}

/// What the step needs where the lines between the centres stand askew on the faces (`TwoPhase::askew_gain`).
struct Slant {
    /// What the faces' fluxes gain beside the lines.
    askew: GpuArray,
    /// How much of what a face moves is its owner's.
    shares: GpuArray,
    gain: Gain,
}

/// How what the velocities in the cells gain comes from the fluxes through their faces (`TwoPhase::in_the_cells`): the 3 x 3
/// matrix of a cell's fit is the geometry's where the halves of the way are all as heavy, so its inverse is made once (unless
/// [`FvDevice::lsq_kept`] is off or the array does not fit a binding); the rough cells of a poor mesh, which has slanted cells, lean on the
/// gain of [`Gain`].
struct InTheCells {
    /// The inverse matrices.
    kept: Option<GpuArray>,
    /// 1 in the rough cells, of a poor mesh.
    rough: GpuArray,
    /// The gain of [`Gain`] in the cells, on a mesh with slanted ones.
    fit: GpuArray,
    faces: HowFacesCount,
}

impl InTheCells {
    /// Append `out`, what the velocities in the cells gain by the fluxes `applied` less `p_flux`, each face by how heavy its half of the way is
    /// (`weigh`) or all alike.
    fn steps(&self, dev: &FvDevice, plan: &mut Plan, [applied, p_flux]: [&GpuArray; 2], weigh: bool, out: &GpuArray) -> Result<(), String> {
        let (kernel, by) = match &self.kept {
            Some(inverse) => ("k_tp_recon_i", [(Ie, &inverse.buf), (Ig, &self.fit.buf)]),
            None => ("k_tp_recon", [(Id, &self.rough.buf), (Ie, &self.fit.buf)]),
        };
        let mut buffers = vec![(Ia, &applied.buf), (Ib, &p_flux.buf), (Ih, &self.faces.0.buf), (Oa, &out.buf)];
        buffers.extend(by);
        push(plan, dev.op(kernel, &[Own, Cst, Cfc, Sf], &buffers, &[LEAN_ON_FIT, too_thin(dev)], &[dev.geom.poor as u32, weigh as u32], dev.n_cells()))
    }
}

/// What runs after a pressure solve: by itself, after the last one of a step with the report's sums, and with the outputs of
/// the end of the step too (without and with the force on the force patches).
struct Ends {
    plain: Plan,
    report: Plan,
    outputs: [Plan; 2],
}

impl Ends {
    fn new(plain: Plan, report: &Plan, outputs: &[Plan; 2]) -> Ends {
        let mut with_report = plain.clone();
        with_report.extend(report);
        let outputs = [0, 1].map(|k| {
            let mut all = with_report.clone();
            all.extend(&outputs[k]);
            all
        });
        Ends { plain, report: with_report, outputs }
    }

    /// The plan for the last solve of a step (`last`) or another, and the last one's with these of the outputs.
    fn pick(&self, last: bool, outputs: Option<usize>) -> &Plan {
        match (last, outputs) {
            (false, _) => &self.plain,
            (true, None) => &self.report,
            (true, Some(k)) => &self.outputs[k],
        }
    }
}

/// The table of the pressure patches `k_tp_atm` reads (six planes of one number per boundary face): see the head of
/// `twophase.wgsl`. The still water's water fraction outside, the column value of p_rgh and the other constants are
/// those of `TwoPhase::update_boundaries`.
fn atmosphere_table(s: &TwoPhase) -> Vec<f64> {
    let m = &s.m;
    let ni = m.n_internal();
    let nb = m.mesh.n_faces() - ni;
    let ph = s.settings.phases;
    let gv = s.settings.gravity;
    let g = norm(gv);
    let up = up_axis(gv);
    let pts = m.mesh.points();
    let fc = m.mesh.face_centres();
    let top = pts.iter().map(|&x| dot(x, up)).fold(f64::NEG_INFINITY, f64::max);
    let heights = |f: usize| m.mesh.face(f).iter().map(|&i| dot(pts[i], up)).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| (lo.min(h), hi.max(h)));
    let level_gravity = s.level_gravity();
    let mut t = vec![0.0; 6 * nb];
    for &(k, p0, level) in &s.atmosphere {
        for f in m.mesh.patches()[k].faces() {
            let b = f - ni;
            let outside = match level {
                None => 0.0,
                Some(l) => {
                    let (lo, hi) = heights(f);
                    if hi - lo < 1e-12 {
                        if dot(fc[f], up) < l {
                            1.0
                        } else {
                            0.0
                        }
                    } else {
                        ((l - lo) / (hi - lo)).clamp(0.0, 1.0)
                    }
                }
            };
            t[nb + b] = outside;
            t[4 * nb + b] = dot(gv, fc[f]);
            match level {
                None => {
                    t[b] = 1.0;
                    t[2 * nb + b] = p0;
                }
                Some(l) => {
                    let p_level = p0 + ph.rho_air * g * (top - l);
                    t[3 * nb + b] = l;
                    if level_gravity {
                        t[b] = 2.0;
                        t[2 * nb + b] = p_level;
                    } else {
                        let (lo, hi) = heights(f);
                        let (pw, pa) = (p_level + ph.rho_water * g * l, p_level + ph.rho_air * g * l);
                        t[b] = 3.0;
                        t[2 * nb + b] = if hi <= l {
                            pw
                        } else if lo >= l {
                            pa
                        } else {
                            pw - g * lo * (ph.rho_water - ph.rho_air) * (1.0 - outside)
                        };
                    }
                }
            }
        }
    }
    t
}

/// The flags `k_tp_ffb` reads: for every boundary face whether each velocity component has a fixed value there (three
/// planes) and whether the face is on an empty patch.
fn boundary_flags(s: &TwoPhase) -> Vec<f64> {
    let m = &s.m;
    let ni = m.n_internal();
    let nb = m.mesh.n_faces() - ni;
    let mut t = vec![0.0; 4 * nb];
    for b in 0..nb {
        let k = m.face_patch[b];
        for i in 0..3 {
            if s.u[i].bcs[k] == Bc::Fixed {
                t[i * nb + b] = 1.0;
            }
        }
        if s.u[0].bcs[k] == Bc::Empty {
            t[3 * nb + b] = 1.0;
        }
    }
    t
}

/// What of the settings and the case is built into the plans: [`GpuTwoPhase::load`] refuses a case that differs in it.
fn settings_key(s: &TwoPhase) -> String {
    let st = &s.settings;
    format!(
        "{:?}|{:?}|{}|{:?}|{:?}|{}|{}|{:?}|{:?}",
        st.convection,
        st.gradient_limiter,
        st.level_gravity,
        st.gravity,
        st.phases,
        s.dims,
        s.atmosphere.len(),
        st.alpha,
        s.turbulence.is_some()
    )
}

/// The plans of the parts of a step that do not change from step to step.
struct Plans {
    /// α and p_rgh on the pressure patches, and the boundary values of the velocity and α that follow the cells.
    boundaries: Plan,
    /// The viscosity of the wall faces under the wall treatment (empty without turbulence).
    wall_mu: Plan,
    /// The momentum matrices with the time terms.
    momentum: Plan,
    /// V/A and the Rhie-Chow term of the old time level (and of the one before it).
    rau: [Plan; 2],
    /// What the velocities gain with the latest pressure, along the lines between the centres and in the cells (empty on a mesh
    /// without slanted cells).
    net: Plan,
    /// The predictor's matrices.
    predictor: Plan,
    after_predictor: Plan,
    /// The start of a corrector: HbyA, its flux, the divergence.
    corrector: Plan,
    /// The fluxes that tell in the first corrector of a step how hard the walls push (empty on a mesh without slanted cells).
    ahead: Plan,
    /// The p_rgh matrix's coefficients, once per outer iteration (with its first solve), and the source of every solve.
    matrix_once: Plan,
    matrix: Plan,
    /// The flux, the velocity and the boundary values from the solved pressure.
    correct: Ends,
    /// The sums of the report.
    report: Plan,
    /// The outputs of the end of a step that are not the report's: the Courant numbers of the new flux (and, with the
    /// force patches set, the force of the fluid on them): `[without, with the force]`.
    outputs: [Plan; 2],
    /// The same for the end of a step with turbulence: the force's velocity gradients are the model's, made in the same
    /// submission just before.
    outputs_after_turbulence: [Plan; 2],
    /// What the solver keeps of the mesh's geometry beyond the operators' (the inverse matrices of the force
    /// reconstruction), made again by [`GpuTwoPhase::refresh_geometry`].
    geometry: Plan,
}

/// One patch of the mesh: where its faces are among the boundary faces.
#[derive(Clone, Debug)]
struct PatchSpan {
    name: String,
    wall: bool,
    /// The first boundary face (face index minus the number of inner faces) and the number of faces.
    first: usize,
    count: usize,
}

/// What the end of a step produces besides the report: read back with the last submission of the step.
#[derive(Clone, Copy, Debug, Default)]
struct Outputs {
    /// The force of the fluid on the force patches: (pressure part, viscous part), N.
    force: Option<([f64; 3], [f64; 3])>,
    /// The largest Courant numbers of the cells and of the free surface for a step of one second with the flux the
    /// step left.
    courant: Option<(f64, f64)>,
}

/// The kernels one phase of a profiled step dispatched, with their statistics.
type PhaseMark = (&'static str, Vec<(&'static str, KernelStat)>);

/// The two-phase flow of a [`TwoPhase`] case, stepped on the device.
// the arrays the plans use without the struct reading them again are kept here by name
#[allow(dead_code)]
pub struct GpuTwoPhase {
    /// The operators and the solver workspace.
    pub dev: FvDevice,
    /// The velocity components: `old` is the level before the step (`old_old` the one before it, BDF2's), with their
    /// boundary values and conditions.
    pub u: [GpuField; 3],
    /// The modified pressure p_rgh = p − ρ g·x.
    pub p_rgh: GpuField,
    /// The phase fraction and its transport.
    pub alpha: GpuAlpha,
    /// The mixture's density and viscosity and the mass flux.
    pub mixture: GpuMixture,
    /// Volume flux through every face, positive out of the owner.
    pub flux: GpuArray,
    /// The k-ω SST model, when the case has one.
    pub turb: Option<GpuTurbulence>,
    pub settings: Settings,
    pub options: GpuTwoPhaseOptions,
    pub gravity: GravityFlux,
    /// Wait for each phase of a step and time it ([`GpuTwoPhase::phase_times`]).
    pub profile: bool,
    /// Set when the AMG pressure solve failed and Jacobi took over (the reason).
    pub pressure_fallback: Option<String>,
    pub dims: usize,
    /// Whether the mesh has slanted cells (`TwoPhase::slanted`): then the plan `net` has something to do.
    slanted: bool,
    time: f64,
    volume0: f64,
    outflow: f64,
    prev_valid: bool,
    prev_dt: f64,
    n_sub_last: usize,
    level_wanted: bool,
    iterations_total: u64,
    /// The iterations of each pressure solve of the last step (in the order of the solves), what the first block of
    /// the same solve of the next step is sized from.
    solve_history: Vec<usize>,
    iterations_base: u64,
    hits_total: u64,
    hits_base: u64,
    times: TwoPhaseTimes,
    /// The kernels each phase of the last profiled step dispatched (see [`GpuTwoPhase::phase_kernels`]).
    marks: Mutex<Vec<PhaseMark>>,
    // arrays: the plans hold the buffers, the handles are the ones the steps address (and keep the rest named)
    rel: GpuArray,
    flux_old: GpuArray,
    flux_prev: GpuArray,
    rho_old: GpuArray,
    /// V/A, what a force makes of a cell's velocity, and what goes with it in the old levels' part of the flux: one array for
    /// all components, or one each (`TwoPhase::diagonals`).
    r_a: Vec<GpuArray>,
    ddt_coef: Vec<GpuArray>,
    coef_prev: Vec<GpuArray>,
    r_auf: GpuArray,
    ddt_coef_f: GpuArray,
    coef_prev_f: GpuArray,
    ddt_corr: GpuArray,
    phig: GpuArray,
    hbya: Vec<GpuArray>,
    phi_hbya: GpuArray,
    div: GpuArray,
    p_flux: GpuArray,
    p_ref: GpuArray,
    src_base: GpuArray,
    net_gain: Option<Gain>,
    in_the_cells: InTheCells,
    faces: HowFacesCount,
    beside_walls: BesideWalls,
    /// What the velocities in the cells gain by the forces on the faces.
    gained: GpuArray,
    tc: GpuArray,
    res: GpuArray,
    res_stage: wgpu::Buffer,
    ctl_stage: wgpu::Buffer,
    a: Vec<DeviceMatrix>,
    bp: Vec<DeviceMatrix>,
    ap: DeviceMatrix,
    plans: Plans,
    phig_plan: Plan,
    plain_phig: Plan,
    rel_step: Plan,
    /// The largest viscosity, and the product of it and the time step over which a step ends with `friction`
    /// (`TwoPhase::thick_rule`).
    thick: (f64, f64),
    /// Made for the first step that needs it.
    friction: Option<Arc<Friction>>,
    /// Whether a patch gives the pressure's level.
    pressure_fixed: bool,
    atm: GpuArray,
    bfix: GpuArray,
    key: String,
    // the damping zones, the frame, the patches, the outputs of the end of a step
    damp: GpuArray,
    damping_target: V3,
    frame_acceleration: V3,
    spans: Vec<PatchSpan>,
    force_on: bool,
    wmask: GpuArray,
    fout: GpuArray,
    fout_stage: wgpu::Buffer,
    volume: f64,
    outputs: Mutex<Outputs>,
}

impl GpuTwoPhase {
    /// The case `s` on the device in precision `prec`: uploads the mesh and its geometry, compiles the kernels and loads the
    /// fields. `Err` for what the device does not have ([`TwoPhase::gpu_blockers`]), for level gravity (see
    /// [`GpuTwoPhaseOptions::level_gravity`]), for a device without 64-bit floats when `prec` is [`Precision::F64`] and
    /// for a mesh that does not fit.
    pub fn new(ctx: &Arc<GpuContext>, s: &TwoPhase, prec: Precision) -> Result<GpuTwoPhase, String> {
        Self::with_options(ctx, s, prec, GpuTwoPhaseOptions::default())
    }

    /// [`GpuTwoPhase::new`] with the options.
    pub fn with_options(ctx: &Arc<GpuContext>, s: &TwoPhase, prec: Precision, options: GpuTwoPhaseOptions) -> Result<GpuTwoPhase, String> {
        Self::check(s)?;
        let dev = FvDevice::new(ctx, &s.m, prec)?;
        Self::from_device(dev, s, options)
    }

    /// The case on the operators `dev` of the same mesh (kernels and the uploaded mesh shared: see [`FvDevice::from_parts`]).
    pub fn from_device(mut dev: FvDevice, s: &TwoPhase, options: GpuTwoPhaseOptions) -> Result<GpuTwoPhase, String> {
        Self::check(s)?;
        if dev.n_cells() != s.m.n_cells() || dev.n_faces() != s.m.mesh.n_faces() {
            return Err("the device operators belong to another mesh than the case".into());
        }
        dev.attach_topology(&s.m);
        let level_wanted = s.level_gravity();
        let gravity = if level_wanted {
            let make = options.level_gravity.as_ref().ok_or(
                "the GPU solver does not have: level gravity (Settings::level_gravity with gravity on) without the device module \
                 GpuLevelGravity: give GpuTwoPhaseOptions::level_gravity, or run with Settings::level_gravity = false or on the CPU",
            )?;
            let ph = s.settings.phases;
            GravityFlux::Level(make(&dev, &s.m, s.settings.gravity, ph.rho_water, ph.rho_air)?)
        } else {
            GravityFlux::Plain
        };
        let mut g = Self::build(dev, s, options, level_wanted)?;
        g.set_gravity_flux(gravity)?;
        g.load(s)?;
        Ok(g)
    }

    fn check(s: &TwoPhase) -> Result<(), String> {
        let b = s.gpu_blockers();
        if b.is_empty() {
            Ok(())
        } else {
            Err(format!("the GPU solver does not have: {}; run the case on the CPU", b.join("; ")))
        }
    }

    fn build(mut dev: FvDevice, s: &TwoPhase, options: GpuTwoPhaseOptions, level_wanted: bool) -> Result<GpuTwoPhase, String> {
        let (n, nf, ni, nb) = (dev.n_cells(), dev.n_faces(), dev.n_internal(), dev.n_boundary());
        let dims = s.dims;
        let st = s.settings;
        let ph = st.phases;
        let prec = dev.prec;
        let ctx = dev.ctx.clone();
        let boundary = |label: &str, comps: usize| GpuArray::new(&ctx, prec, label, nb, comps);
        dev.attach_leaning(&s.leaning())?;

        // fields
        let u = [dev.field_from(&s.u[0])?, dev.field_from(&s.u[1])?, dev.field_from(&s.u[2])?];
        let p_rgh = dev.field_from(&s.p_rgh)?;
        let flux = dev.face_scalar("flux")?;
        let rel = dev.face_scalar("flux-alpha")?;
        let turb = match &s.turbulence {
            Some(t) => {
                let nu_w = ph.mu_water / ph.rho_water;
                Some(GpuTurbulence::from_turbulence(&dev, t, nu_w, Some((1.0, TimeScheme::Euler)), &u, &flux)?)
            }
            None => None,
        };
        let alpha_field = dev.field_from(&s.alpha)?;
        let alpha = GpuAlpha::new(&dev, alpha_field, &rel, st.alpha)?;
        let mixture = GpuMixture::new(&dev, &alpha.alpha, ph, turb.as_ref().map(|t| &t.nut))?.with_mass_flux(&dev, &rel, &alpha.alpha_flux)?;
        let rho_flux = mixture.rho_flux.as_ref().ok_or("the mixture has no mass flux")?.clone();

        let cell = |l: &str| dev.cell_scalar(l);
        let face = |l: &str| dev.face_scalar(l);
        let flux_old = face("flux-old")?;
        let flux_prev = face("flux-previous")?;
        let rho_old = cell("rho-old")?;
        let each = s.diagonals();
        let of_each = |l: &str| (0..each).map(|i| cell(&format!("{l}{i}"))).collect::<Result<Vec<GpuArray>, String>>();
        let r_a = of_each("rA")?;
        let ddt_coef = of_each("ddt-coefficient")?;
        let coef_prev = of_each("ddt-coefficient-previous")?;
        let r_auf = face("rAUf")?;
        let ddt_coef_f = face("ddt-coefficient-face")?;
        let coef_prev_f = face("ddt-coefficient-previous-face")?;
        let ddt_corr = face("ddt-correction")?;
        let phig = face("phig")?;
        let phi_hbya = face("flux-hbya")?;
        let p_flux = face("flux-pressure")?;
        let ghf = face("g.x-face")?;
        let gu = dev.cell_vector("grad-u")?;
        let gl = dev.cell_vector("grad-u-limited")?;
        // a scale-resolving model (SST-DES, the one on the device) convects momentum by the low-dissipation scheme away from the
        // interface (vof::scale): its limited gradient, and the split between the interface cells and the upwind weights
        let low: Option<(Convection, GpuArray, GpuArray)> = match (&s.scale, &s.turbulence) {
            (Some(sc), Some(t)) if sc.low_dissipation => match crate::scale_resolving::convection(t.model.model()) {
                Some(scheme) => Some((scheme, dev.cell_vector("grad-u-limited-low")?, dev.cell_scalar("convection-split")?)),
                None => None,
            },
            _ => None,
        };
        let gained = dev.cell_vector("velocity-gain")?;
        let hbya: Vec<GpuArray> = (0..3).map(|i| cell(&format!("hbya{i}"))).collect::<Result<_, _>>()?;
        let div = cell("div-hbya")?;
        let divc = cell("div")?;
        let speed = cell("speed")?;
        let damp = cell("damping-rate")?;
        let p_ref = GpuArray::new(&ctx, prec, "p-reference", 1, 1)?;
        let tc = GpuArray::new(&ctx, prec, "step-constants", 16, 1)?;
        let res = GpuArray::new(&ctx, prec, "report-sums", 3, 1)?;
        let groups = n.max(nf).div_ceil(256).max(1);
        let partial = GpuArray::new(&ctx, prec, "partial-sums", groups, 1)?;
        let atm = boundary("pressure-patches", 6)?;
        let bfix = boundary("velocity-flags", 4)?;
        let a: Vec<DeviceMatrix> = (0..dims).map(|_| dev.matrix()).collect::<Result<_, _>>()?;
        let bp: Vec<DeviceMatrix> = (0..dims)
            .map(|i| Ok(DeviceMatrix { diag: cell("predictor-diag")?, upper: a[i].upper.clone(), lower: a[i].lower.clone(), source: cell("predictor-source")? }))
            .collect::<Result<_, String>>()?;
        let ap = dev.matrix()?;
        ghf.upload(&s.m.mesh.face_centres().iter().map(|x| dot(st.gravity, *x)).collect::<Vec<f64>>())?;
        atm.upload(&atmosphere_table(s))?;
        bfix.upload(&boundary_flags(s))?;
        let pressure_fixed = !s.atmosphere.is_empty();

        // ---- the plans -----------------------------------------------------------------------------------------
        let gn = norm(st.gravity);
        let up = up_axis(st.gravity);
        let sc_atm = [ph.rho_water, ph.rho_air, gn, up[0], up[1], up[2]];
        let mut boundaries = Plan::new();
        push(
            &mut boundaries,
            dev.op(
                "k_tp_atm",
                &[Own, Cc],
                &[(Ia, &alpha.alpha.cells.buf), (Ib, &flux.buf), (Ic, &mixture.rho.buf), (Id, &atm.buf), (Oa, &alpha.alpha.boundary.buf), (Ob, &p_rgh.boundary.buf)],
                &sc_atm,
                &[],
                nb,
            ),
        )?;
        for f in u.iter() {
            dev.update_boundary(&mut boundaries, f, None)?;
        }
        dev.update_boundary(&mut boundaries, &alpha.alpha, None)?;
        dev.update_boundary(&mut boundaries, &p_rgh, None)?;

        let mut wall_mu = Plan::new();
        if let Some(t) = &turb {
            push(
                &mut wall_mu,
                dev.op(
                    "k_tp_wallmu",
                    &[],
                    &[(Ia, &t.wall_mask.buf), (Ib, &t.wall_nu.buf), (Ic, &alpha.alpha.boundary.buf), (Oa, &mixture.mu_face.buf)],
                    &[ph.mu_water, ph.mu_air, ph.mu_water / ph.rho_water],
                    &[],
                    nb,
                ),
            )?;
        }

        // Where the cells of the mesh slant: what the velocities gain with the latest pressure, along the lines between the centres
        // and in the cells, and the flux the lines miss of the forces.
        let (slanted, poor) = (s.slanted(), s.m.poor);
        let gain = |along| Ok::<_, String>(Gain { along, cells: dev.cell_vector("gain-fitted")? });
        let slant = if slanted { Some(Slant { askew: face("flux-askew")?, shares: face("owners-shares")?, gain: gain(face("gain-along")?)? }) } else { None };

        // the momentum matrices
        let mut momentum = Plan::new();
        if let Some((scheme, _, split)) = &low {
            let sigma = turb.as_ref().and_then(|t| t.sigma());
            if *scheme == Convection::Hybrid && sigma.is_none() {
                return Err("the hybrid convection of the model needs the upwind weights of detached-eddy simulation, which the device model does not have".into());
            }
            let sigma_buf = sigma.map_or(&alpha.alpha.cells.buf, |a| &a.buf);
            let (lo, hi) = fluidcraft_case::free_surface_turbulence::INTERFACE_BAND;
            push(&mut momentum, dev.op("k_tp_split", &[], &[(Ia, &alpha.alpha.cells.buf), (Ib, sigma_buf), (Oa, &split.buf)], &[lo, hi], &[sigma.is_some() as u32], n))?;
        }
        // the slopes as they take the velocity to the faces hold every wall against what the cells around foretell for it (`grad::walls`)
        dev.look_beside_walls(&mut momentum, [&u[0], &u[1], &u[2]], dims, &gl)?;
        for i in 0..dims {
            let plan = &mut momentum;
            dev.grad_least_squares(plan, &u[i], &gu)?;
            dev.take_walls_off(plan, i, &gu)?;
            let gconv = match st.gradient_limiter {
                GradientLimiter::Auto => {
                    dev.for_convection(plan, &u[i], &gu, st.convection, &gl)?;
                    &gl
                }
                GradientLimiter::Always => {
                    dev.barth_jespersen(plan, &u[i], &gu, &gl)?;
                    &gl
                }
                GradientLimiter::Off => &gu,
            };
            dev.zero_matrix(plan, &a[i]);
            match &low {
                Some((scheme, gl2, split)) => {
                    // the limited gradient of the (limited) gradient of the model's scheme, as the CPU takes it
                    dev.for_convection(plan, &u[i], gconv, *scheme, gl2)?;
                    dev.convection_split(plan, &a[i], &rho_flux, &u[i], gconv, gl2, split, st.convection, *scheme)?;
                }
                None => dev.convection(plan, &a[i], &rho_flux, &u[i], st.convection, Some(gconv))?,
            }
            dev.put_walls_back(plan, i, &gu)?;
            // (friction's part of the first diagonal, for the end of this plan, in arrays that the report uses)
            let (without, drag) = (&divc, &speed);
            if i == 0 {
                dev.copy(plan, &a[i].diag, without)?;
            }
            dev.laplacian(plan, &a[i], &mixture.mu_face, &u[i], Some(&gu))?;
            if i == 0 {
                push(plan, dev.op("k_tp_diff", &[], &[(Ia, &a[i].diag.buf), (Ib, &without.buf), (Oa, &drag.buf)], &[], &[], n))?;
            }
            push(
                plan,
                dev.op(
                    "k_tp_time",
                    &[Vol],
                    &[(Ia, &mixture.rho.buf), (Ib, &rho_old.buf), (Ic, &u[i].old.buf), (Id, &u[i].old_old.buf), (Ie, &damp.buf), (Il, &tc.buf), (Oa, &a[i].diag.buf), (Ob, &a[i].source.buf)],
                    &[],
                    &[i as u32],
                    n,
                ),
            )?;
        }
        // where in the cells the water lies (the gradients of the velocity are done with)
        let sharp = s.behind_sharp_edges();
        let faces = HowFacesCount::new(&dev, s, &sharp)?;
        faces.halves(&dev, &mut momentum, &alpha.alpha, [&mixture.rho, &a[0].diag, &speed, &rho_flux], [ph.rho_water, ph.rho_air], &gu)?;
        let beside_walls = BesideWalls::new(&dev, &sharp, &faces, [&flux, &flux_old], &u, &p_rgh.bc_table)?;
        if slanted {
            beside_walls.say_of_the_fluxes(&dev, &mut momentum, [&mixture.mu_face, &a[0].diag, &speed, &bfix])?;
        }
        beside_walls.behind_edges(&dev, &mut momentum, [&mixture.mu_face, &rho_flux, &mixture.rho, &bfix, &tc])?;

        // V/A, its face value, the transient Rhie-Chow term from the old fluxes
        let mut rau0 = Plan::new();
        for i in 0..each {
            push(
                &mut rau0,
                dev.op(
                    "k_tp_rau",
                    &[Vol],
                    &[(Ia, &a[i].diag.buf), (Ib, &mixture.rho.buf), (Ic, &rho_old.buf), (Il, &tc.buf), (Oa, &r_a[i].buf), (Ob, &ddt_coef[i].buf), (Oc, &coef_prev[i].buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
        }
        through_faces(&dev, &mut rau0, &r_a, OnFaces::Coefficient, &faces, &r_auf)?;
        if let Some(Slant { shares, .. }) = &slant {
            faces.shares_of_the_way(&dev, &mut rau0, &r_a, shares)?;
        }
        // the share of an old level, whose velocities, flux and coefficients (on the faces and in the cells) these are
        let old_level = |plan: &mut Plan, k: u32, x: [&GpuArray; 3], flux: &GpuArray, on_faces: &GpuArray, by: &[GpuArray]| -> Result<(), String> {
            through_faces(&dev, plan, by, OnFaces::Linear, &faces, on_faces)?;
            let c = [0, 1, 2].map(|i| &by[i.min(each - 1)].buf);
            push(
                plan,
                dev.op(
                    "k_tp_ddtcorr",
                    &[Own, Nbr, Wt, Sf],
                    &[(Ia, &x[0].buf), (Ib, &x[1].buf), (Ic, &x[2].buf), (Id, &flux.buf), (Ie, &on_faces.buf), (Ig, c[0]), (Ih, c[1]), (Ii, c[2]), (Oa, &ddt_corr.buf)],
                    &[],
                    &[k],
                    ni,
                ),
            )
        };
        old_level(&mut rau0, 0, [0, 1, 2].map(|i| &u[i].old), &flux_old, &ddt_coef_f, &ddt_coef)?;
        let mut rau1 = rau0.clone();
        old_level(&mut rau1, 1, [0, 1, 2].map(|i| &u[i].old_old), &flux_prev, &coef_prev_f, &coef_prev)?;

        // the two steps of the gain in slanted cells
        let mut net = Plan::new();
        if let Some(Slant { gain, .. }) = &slant {
            gain.steps(&dev, &mut net, &phig, &r_auf, &p_rgh, (&faces, true))?;
        }
        // the flux the lines miss, from the gain as it is
        let askew = |plan: &mut Plan| -> Result<(), String> {
            let Some(Slant { askew, shares, gain }) = &slant else { return Ok(()) };
            push(
                plan,
                dev.op(
                    "k_tp_askew",
                    &[Own, Nbr, Fpat, Sf, Dlt],
                    &[(Ia, &gain.cells.buf), (Ic, &p_rgh.bc_table), (Id, &gain.along.buf), (Ie, &shares.buf), (Oa, &askew.buf)],
                    &[],
                    &[poor as u32],
                    nf,
                ),
            )
        };

        // what the velocities in the cells gain by the balanced forces on the faces
        let mut geometry = Plan::new();
        let none = GpuArray::new(&ctx, prec, "none", 1, 1)?;
        let rough = if poor { cell("rough-cells")? } else { none.clone() };
        if poor {
            rough.upload(&s.m.rough.iter().map(|&r| if r { 1.0 } else { 0.0 }).collect::<Vec<f64>>())?;
        }
        let kept = if dev.lsq_kept { GpuArray::new(&ctx, prec, "reconstruction-inverse", n, if poor { 7 } else { 6 }).ok() } else { None };
        if let Some(inv) = &kept {
            push(&mut geometry, dev.op("k_tp_recon_inv", &[Cst, Cfc, Sf], &[(Ib, &rough.buf), (Oa, &inv.buf)], &[LEAN_ON_FIT], &[poor as u32], n))?;
            dev.run(&geometry);
            dev.wait();
        }
        let in_the_cells = InTheCells { kept, rough, fit: slant.as_ref().map_or(none, |s| s.gain.cells.clone()), faces: faces.clone() };
        let recon = |plan: &mut Plan| in_the_cells.steps(&dev, plan, [&phig, &p_flux], true, &gained);

        // the pressure's flux as it is, with what the lines between the centres miss of the forces
        let pressure_flux = |plan: &mut Plan| -> Result<(), String> {
            dev.laplacian_flux(plan, &p_flux, &r_auf, &p_rgh, None)?;
            match &slant {
                Some(s) => push(plan, dev.op("k_tp_add", &[], &[(Ia, &s.askew.buf), (Oa, &p_flux.buf)], &[], &[], nf)),
                None => Ok(()),
            }
        };

        // the momentum predictor: what the cells gain by the balanced face forces, a matrix per component
        let mut predictor = Plan::new();
        askew(&mut predictor)?;
        pressure_flux(&mut predictor)?;
        recon(&mut predictor)?;
        for i in 0..dims {
            whole_matrix(&dev, &mut predictor, i, &a[i], &u[i], [&gained, &tc], &bp[i])?;
        }
        let mut after_predictor = Plan::new();
        for i in 0..dims {
            dev.update_boundary(&mut after_predictor, &u[i], None)?;
        }

        // a corrector: the pressure level to pin, HbyA, the flux of HbyA with the gravity flux and the old levels' share,
        // its divergence (last: `Friction::new` puts a step before it)
        let mut corrector = Plan::new();
        if !pressure_fixed {
            corrector.push(Step::Copy { src: p_rgh.cells.buf.clone(), dst: p_ref.buf.clone(), bytes: prec.bytes() as u64 });
        }
        beside_walls.what_comes(&dev, &mut corrector)?;
        for i in 0..dims {
            push(
                &mut corrector,
                dev.op(
                    "k_tp_hbya",
                    &[Own, Nbr, Cst, Cfc],
                    &[(Ia, &a[i].source.buf), (Ib, &a[i].upper.buf), (Ic, &a[i].lower.buf), (Id, &a[i].diag.buf), (Ie, &u[i].cells.buf), (Oa, &hbya[i].buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
        }
        push(
            &mut corrector,
            dev.op(
                "k_tp_ffi",
                &[Own, Nbr, Wt, Sf],
                &[(Ia, &hbya[0].buf), (Ib, &hbya[1].buf), (Ic, &hbya[2].buf), (Id, &phig.buf), (Ie, &ddt_corr.buf), (Oa, &phi_hbya.buf)],
                &[],
                &[],
                ni,
            ),
        )?;
        push(
            &mut corrector,
            dev.op(
                "k_tp_ffb",
                &[Own, Sf],
                &[(Ia, &hbya[0].buf), (Ib, &hbya[1].buf), (Ic, &hbya[2].buf), (Id, &u[0].boundary.buf), (Ie, &u[1].boundary.buf), (Ig, &u[2].boundary.buf), (Ih, &bfix.buf), (Oa, &phi_hbya.buf)],
                &[],
                &[],
                nb,
            ),
        )?;
        dev.divergence(&mut corrector, &phi_hbya, &div)?;

        // the p_rgh matrix: −∇·(rAUf ∇p_rgh), what the lines between the centres miss of the forces in the source, minus the
        // divergence. The coefficients (and the source of the boundary conditions) are rAUf's and the patches' values: the same
        // for every solve of an outer iteration, so `matrix_once` makes them at its first solve and keeps the source it made as
        // the base of the others; `matrix` makes what changes from solve to solve: what the lines miss, from the gain as it
        // is, and the divergence of HbyA's flux (and, where no patch fixes the level, the pin's source).
        let src_base = cell("pressure-source-base")?;
        let mut matrix_once = Plan::new();
        dev.zero_matrix(&mut matrix_once, &ap);
        dev.laplacian(&mut matrix_once, &ap, &r_auf, &p_rgh, None)?;
        matrix_once.push(Step::Copy { src: ap.source.buf.clone(), dst: src_base.buf.clone(), bytes: src_base.bytes() });
        if !pressure_fixed {
            push(&mut matrix_once, dev.op("k_pin", &[], &[(Ia, &p_ref.buf), (Oa, &ap.source.buf), (Ob, &ap.diag.buf)], &[], &[1], 1))?;
        }
        let mut matrix = Plan::new();
        let h = [0, 1, 2].map(|i| &hbya[i]);
        // (`net` made the gain just before, without the push)
        let push_of_the_walls = |plan: &mut Plan| slant.as_ref().map_or(Ok(()), |s| beside_walls.push(&dev, plan, h, &s.gain.cells));
        if slanted {
            beside_walls.over_the_edges(&dev, &mut matrix)?;
        }
        push_of_the_walls(&mut matrix)?;
        askew(&mut matrix)?;
        match &slant {
            Some(s) => {
                push(&mut matrix, dev.op("k_tp_psrc", &[Own, Cst, Cfc], &[(Ia, &s.askew.buf), (Ib, &div.buf), (Ic, &src_base.buf), (Oa, &ap.source.buf)], &[], &[], n))?
            }
            None => push(&mut matrix, dev.op("k_tp_diff", &[], &[(Ia, &src_base.buf), (Ib, &div.buf), (Oa, &ap.source.buf)], &[], &[], n))?,
        }
        if !pressure_fixed {
            push(&mut matrix, dev.op("k_pin", &[], &[(Ia, &p_ref.buf), (Oa, &ap.source.buf), (Ob, &ap.diag.buf)], &[], &[2], 1))?;
        }

        // The fluxes that tell in the first corrector of a step how hard the walls push: the last step's as they go on. They stand in the
        // place of the flux, which that corrector makes anew.
        let mut ahead = Plan::new();
        if slanted {
            let buffers = [(Ia, &flux_old.buf), (Ib, &flux_prev.buf), (Ic, &phi_hbya.buf), (Il, &tc.buf), (Oa, &flux.buf)];
            push(&mut ahead, dev.op("k_tp_ahead", &[], &buffers, &[], &[], nf))?;
        }

        // the correction: the boundary values of p_rgh, the pressure flux (with what the solve was made with), the corrected
        // flux, the fitted gain with the new pressure where rough cells lean on it, what the cells gain by the balanced face forces and
        // by the hold of the walls beside them, and the velocities
        let mut correct = Plan::new();
        dev.update_boundary(&mut correct, &p_rgh, None)?;
        pressure_flux(&mut correct)?;
        push(&mut correct, dev.op("k_tp_diff", &[], &[(Ia, &phi_hbya.buf), (Ib, &p_flux.buf), (Oa, &flux.buf)], &[], &[], nf))?;
        beside_walls.over_the_edges(&dev, &mut correct)?;
        if poor {
            correct.extend(&net);
            push_of_the_walls(&mut correct)?;
        }
        recon(&mut correct)?;
        beside_walls.hold(&dev, &mut correct, h, &in_the_cells.rough, &gained)?;
        for i in 0..dims {
            push(&mut correct, dev.op("k_tp_ucorr", &[], &[(Ia, &hbya[i].buf), (Ic, &gained.buf), (Oa, &u[i].cells.buf)], &[], &[i as u32], n))?;
            dev.update_boundary(&mut correct, &u[i], None)?;
        }

        // the report: the continuity sums and the largest speed
        let mut report = Plan::new();
        dev.divergence(&mut report, &flux, &divc)?;
        for (k, (src, count)) in [(&divc, n), (&flux, nf)].into_iter().enumerate() {
            push(&mut report, dev.op("k_red_abs", &[], &[(Ia, &src.buf), (Oa, &partial.buf)], &[], &[], count))?;
            push(&mut report, dev.op("k_red_fin", &[], &[(Ia, &partial.buf), (Oa, &res.buf)], &[], &[k as u32, count.div_ceil(256) as u32], 256))?;
        }
        push(&mut report, dev.op("k_tp_speed", &[], &[(Ia, &u[0].cells.buf), (Ib, &u[1].cells.buf), (Ic, &u[2].cells.buf), (Oa, &speed.buf)], &[], &[], n))?;
        push(&mut report, dev.op("k_red_max", &[], &[(Ia, &speed.buf), (Oa, &partial.buf)], &[], &[], n))?;
        push(&mut report, dev.op("k_red_maxfin", &[], &[(Ia, &partial.buf), (Oa, &res.buf)], &[], &[2, n.div_ceil(256) as u32], 256))?;

        // the α flux of the middle of the step
        let mut rel_step = Plan::new();
        push(&mut rel_step, dev.op("k_tp_rel", &[], &[(Ia, &flux.buf), (Ib, &flux_prev.buf), (Il, &tc.buf), (Oa, &rel.buf)], &[], &[], nf))?;

        // the gravity flux: the plain one (see `set_gravity_flux`)
        let mut phig_plan = Plan::new();
        push(&mut phig_plan, dev.op("k_tp_phig", &[Own, Nbr, Sf, Dlt], &[(Ia, &mixture.rho.buf), (Ib, &ghf.buf), (Ic, &r_auf.buf), (Oa, &phig.buf)], &[], &[], ni))?;

        // the outputs of the end of a step: the Courant numbers of the flux the step left (for the control of the next
        // step's size) and the force of the fluid on the force patches
        let mut courants = Plan::new();
        dev.copy(&mut courants, &flux, &rel)?;
        courants.extend(&alpha.plan_courants());
        let wmask = boundary("force-mask", 1)?;
        let wplanes = boundary("force-planes", 6)?;
        let wvisc = boundary("force-viscosity", 1)?;
        let wgroups = nb.div_ceil(256).max(1);
        let wpart = GpuArray::new(&ctx, prec, "force-partial-sums", 6 * wgroups, 1)?;
        let fout = GpuArray::new(&ctx, prec, "force-sums", 6, 1)?;
        let wall_nu = match &turb {
            Some(t) => t.wall_nu.clone(),
            None => boundary("wall-viscosity-none", 1)?,
        };
        // the force sums: the pressure part's and the viscous part's per face, then six sums. The viscous part takes the
        // gradients of the velocity components: after the turbulence update the model's own (made from the same cells
        // and boundary values: it ends with the least-squares gradient of the velocity after its boundary update, which is
        // the gradient this would make again), else made here.
        let forces_with = |gradients: Option<&[GpuArray; 3]>| -> Result<Plan, String> {
            let mut forces = Plan::new();
            push(
                &mut forces,
                dev.op(
                    "k_tp_wprep",
                    &[Own, Sf],
                    &[(Ia, &p_rgh.boundary.buf), (Ib, &mixture.rho.buf), (Ic, &ghf.buf), (Id, &wmask.buf), (Ie, &alpha.alpha.boundary.buf), (Ig, &wall_nu.buf), (Oa, &wplanes.buf), (Ob, &wvisc.buf)],
                    &[ph.mu_water, ph.mu_air, ph.mu_water / ph.rho_water, if turb.is_some() { 1.0 } else { 0.0 }],
                    &[],
                    nb,
                ),
            )?;
            for i in 0..3 {
                let g = match gradients {
                    Some(g) => &g[i],
                    None => {
                        dev.grad_least_squares(&mut forces, &u[i], &gu)?;
                        &gu
                    }
                };
                push(&mut forces, dev.op("k_tp_wvisc", &[Own, Sf, Dlt], &[(Ia, &u[i].cells.buf), (Ib, &u[i].boundary.buf), (Ic, &g.buf), (Id, &wvisc.buf), (Oa, &wplanes.buf)], &[], &[i as u32], nb))?;
            }
            push(&mut forces, dev.op("k_tp_wsum1", &[], &[(Ia, &wplanes.buf), (Oa, &wpart.buf)], &[], &[nb as u32, wgroups as u32], 6 * wgroups * 256))?;
            push(&mut forces, dev.op("k_tp_wsum2", &[], &[(Ia, &wpart.buf), (Oa, &fout.buf)], &[], &[0, wgroups as u32], 256))?;
            Ok(forces)
        };
        let forces = forces_with(None)?;
        let mut with_force = courants.clone();
        with_force.extend(&forces);
        let outputs = [courants.clone(), with_force];
        let outputs_after_turbulence = match &turb {
            Some(t) => {
                let mut with_force = courants.clone();
                with_force.extend(&forces_with(Some(&t.grad_u))?);
                [courants, with_force]
            }
            None => outputs.clone(),
        };
        let spans: Vec<PatchSpan> =
            s.m.mesh.patches().iter().map(|p| PatchSpan { name: p.name.clone(), wall: p.kind == PatchKind::Wall, first: p.start - ni, count: p.len }).collect();

        let correct = Ends::new(correct, &report, &outputs);
        let plans = Plans {
            boundaries,
            wall_mu,
            momentum,
            rau: [rau0, rau1],
            net,
            predictor,
            after_predictor,
            corrector,
            ahead,
            matrix_once,
            matrix,
            correct,
            report,
            outputs,
            outputs_after_turbulence,
            geometry,
        };
        let key = settings_key(s);
        let ctl_stage = alpha.control().staging();
        Ok(GpuTwoPhase {
            dev,
            u,
            p_rgh,
            alpha,
            mixture,
            flux,
            turb,
            settings: st,
            options,
            gravity: GravityFlux::Plain,
            profile: false,
            pressure_fallback: None,
            dims,
            slanted,
            time: 0.0,
            volume0: 0.0,
            outflow: 0.0,
            prev_valid: false,
            prev_dt: 0.0,
            n_sub_last: 1,
            level_wanted,
            iterations_total: 0,
            solve_history: Vec::new(),
            iterations_base: 0,
            hits_total: 0,
            hits_base: 0,
            times: TwoPhaseTimes::default(),
            marks: Mutex::new(Vec::new()),
            rel,
            flux_old,
            flux_prev,
            rho_old,
            r_a,
            ddt_coef,
            coef_prev,
            r_auf,
            ddt_coef_f,
            coef_prev_f,
            ddt_corr,
            phig,
            hbya,
            phi_hbya,
            div,
            p_flux,
            p_ref,
            src_base,
            net_gain: slant.map(|s| s.gain),
            faces,
            beside_walls,
            in_the_cells,
            gained,
            tc,
            res_stage: res.staging(),
            res,
            ctl_stage,
            a,
            bp,
            ap,
            plans,
            phig_plan: phig_plan.clone(),
            plain_phig: phig_plan,
            rel_step,
            thick: (0.0, f64::INFINITY),
            friction: None,
            pressure_fixed,
            atm,
            bfix,
            key,
            damp,
            damping_target: [0.0; 3],
            frame_acceleration: [0.0; 3],
            spans,
            force_on: false,
            wmask,
            fout_stage: fout.staging(),
            fout,
            volume: 0.0,
            outputs: Mutex::new(Outputs::default()),
        })
    }

    /// Choose how the gravity flux is made: [`GravityFlux::Plain`], or the level gravity of another module of the device
    /// ([`GravityFlux::Level`]). The choice must be the one the case's settings ask for: the boundary values of the
    /// pressure patches follow `Settings::level_gravity` (see [`GpuTwoPhaseOptions::level_gravity`]).
    pub fn set_gravity_flux(&mut self, g: GravityFlux) -> Result<(), String> {
        let mut plan = Plan::new();
        match (&g, self.level_wanted) {
            (GravityFlux::Plain, false) => plan.extend(&self.plain_phig),
            (GravityFlux::Level(lg), true) => plan.extend(&lg.steps(&self.dev, &view(&self.alpha.alpha), &self.mixture.rho, &self.r_auf, &self.phig)?),
            (GravityFlux::Plain, true) => return Err("the case has Settings::level_gravity on: it needs GravityFlux::Level".into()),
            (GravityFlux::Level(_), false) => return Err("the case has Settings::level_gravity off: it takes GravityFlux::Plain".into()),
        }
        self.phig_plan = plan;
        self.gravity = g;
        Ok(())
    }

    /// The case's time (the host's `TwoPhase::time` after [`GpuTwoPhase::load`], advanced by every step).
    pub fn time(&self) -> f64 {
        self.time
    }

    /// Make what the solver keeps of the mesh's geometry again (the device's least-squares matrices and the force
    /// reconstruction's inverse matrices), for a mesh whose geometry buffers have changed: the buffers stay, so the plans
    /// stay valid. A step does not need it on a fixed mesh.
    pub fn refresh_geometry(&mut self) -> Result<(), String> {
        self.dev.refresh_geometry()?;
        self.dev.run(&self.plans.geometry);
        self.dev.wait();
        Ok(())
    }

    /// Wall time of the phases of the last step (filled when [`GpuTwoPhase::profile`] is set).
    pub fn phase_times(&self) -> TwoPhaseTimes {
        self.times
    }

    /// Pressure solver iterations since the device state was made: the host's count at [`GpuTwoPhase::load`] plus the
    /// steps' (what `TwoPhase::pressure_iterations_total` holds after [`GpuTwoPhase::to_host`]).
    pub fn pressure_iterations_total(&self) -> u64 {
        self.iterations_base + self.iterations_total
    }

    /// Pressure solves that ran out of iterations, as `TwoPhase::pressure_max_iter_hits` counts them.
    pub fn pressure_max_iter_hits(&self) -> u64 {
        self.hits_base + self.hits_total
    }

    /// Whether the next step has a previous time level for BDF2 (the first step after a start is Euler's).
    pub fn has_previous_level(&self) -> bool {
        self.prev_valid
    }

    // ---- what the KCS-style tank asks of the solver every step ------------------------------------------------------

    /// Set the velocity of the faces of the patch `patch` (an inlet or a moving wall), as
    /// [`TwoPhase::set_patch_velocity`]: three queued writes of the patch's slice of the boundary values (they run
    /// before the next submission; no submission or wait of their own). `Err` for a patch the mesh does not have.
    pub fn set_patch_velocity(&mut self, patch: &str, v: V3) -> Result<(), String> {
        let span = self.spans.iter().find(|p| p.name == patch).ok_or_else(|| format!("the mesh has no patch {patch}"))?;
        let prec = self.dev.prec;
        for i in 0..3 {
            let data = pack(prec, &vec![v[i]; span.count]);
            self.dev.ctx.write(&self.u[i].boundary.buf, (span.first * prec.bytes()) as u64, &data);
        }
        self.outputs.lock().unwrap_or_else(|e| e.into_inner()).force = None;
        Ok(())
    }

    /// The velocity the damping zones relax the flow to ([`TwoPhase::set_damping_target`]); takes effect in the next
    /// step. The zones themselves are those of the case at [`GpuTwoPhase::load`].
    pub fn set_damping_target(&mut self, target: V3) {
        self.damping_target = target;
    }

    /// The uniform acceleration the frame adds to every parcel ([`TwoPhase::set_frame_acceleration`]); takes effect in
    /// the next step.
    pub fn set_frame_acceleration(&mut self, a: V3) {
        self.frame_acceleration = a;
    }

    /// The damping target now.
    pub fn damping_target(&self) -> V3 {
        self.damping_target
    }

    /// The frame acceleration now.
    pub fn frame_acceleration(&self) -> V3 {
        self.frame_acceleration
    }

    /// Choose the wall patches whose force the steps report ([`GpuTwoPhase::wall_force_parts`]): the faces of the
    /// patches named (all walls when `names` is empty, as `FreeSurfaceRun::wall_force_parts`). `Err` when none of the
    /// names is a patch of the mesh. From the next step the device sums the force in the last submission of the step
    /// and the number comes back with the read-back that is there anyway.
    pub fn set_force_patches(&mut self, names: &[String]) -> Result<(), String> {
        let mut mask = vec![0.0; self.dev.n_boundary()];
        let mut found = 0;
        for p in &self.spans {
            if if names.is_empty() { p.wall } else { names.contains(&p.name) } {
                mask[p.first..p.first + p.count].iter_mut().for_each(|m| *m = 1.0);
                found += 1;
            }
        }
        if found == 0 {
            return Err(format!("none of the patches {names:?} is a wall patch of the mesh"));
        }
        self.wmask.upload(&mask)?;
        self.force_on = true;
        self.outputs.lock().unwrap_or_else(|e| e.into_inner()).force = None;
        Ok(())
    }

    /// Stop summing the force of the steps.
    pub fn clear_force_patches(&mut self) {
        self.force_on = false;
        self.outputs.lock().unwrap_or_else(|e| e.into_inner()).force = None;
    }

    /// The force of the fluid on the force patches ([`GpuTwoPhase::set_force_patches`]) as
    /// `FreeSurfaceRun::wall_force_parts` has it: (pressure part, viscous part), N (per unit thickness on 2D meshes), of
    /// the state after the last step. It comes from that step's last read-back; only before the first step (or after a
    /// [`GpuTwoPhase::load`] or a change of the patch velocity) it costs a submission and a wait of its own.
    pub fn wall_force_parts(&self) -> Result<([f64; 3], [f64; 3]), String> {
        if !self.force_on {
            return Err("no force patches are set (GpuTwoPhase::set_force_patches)".into());
        }
        let cached = self.outputs.lock().unwrap_or_else(|e| e.into_inner()).force;
        if let Some(f) = cached {
            return Ok(f);
        }
        self.refresh_outputs()?;
        self.outputs.lock().unwrap_or_else(|e| e.into_inner()).force.ok_or_else(|| "the force was not computed".into())
    }

    /// Pressure plus viscous force on the force patches ([`GpuTwoPhase::wall_force_parts`] summed).
    pub fn wall_force(&self) -> Result<[f64; 3], String> {
        let (p, v) = self.wall_force_parts()?;
        Ok([p[0] + v[0], p[1] + v[1], p[2] + v[2]])
    }

    /// The largest Courant numbers of the cells and of the free surface for a step of `dt` with the current flux
    /// (`TwoPhase::courant`): from the last step's read-back (the numbers come with it), or, before the first step or
    /// after a [`GpuTwoPhase::load`], from a submission and a wait of their own.
    pub fn courant(&self, dt: f64) -> Result<(f64, f64), String> {
        let cached = self.outputs.lock().unwrap_or_else(|e| e.into_inner()).courant;
        let (co, ico) = match cached {
            Some(c) => c,
            None => {
                self.refresh_outputs()?;
                self.outputs.lock().unwrap_or_else(|e| e.into_inner()).courant.ok_or("the Courant numbers were not computed")?
            }
        };
        Ok((co * dt, ico * dt))
    }

    /// The largest step that keeps the flow Courant number at or below `max_co` and the free-surface Courant number at or
    /// below `max_interface_co`, capped at `max_dt` (`TwoPhase::stable_dt`).
    pub fn stable_dt(&self, max_co: f64, max_interface_co: f64, max_dt: f64) -> Result<f64, String> {
        let (co, ico) = self.courant(1.0)?;
        let mut dt = max_dt;
        if co > 0.0 {
            dt = dt.min(max_co / co);
        }
        if ico > 0.0 {
            dt = dt.min(max_interface_co / ico);
        }
        Ok(dt)
    }

    /// The α sub-steps a step of `dt` needs for the free-surface Courant number of each to stay at or below
    /// `max_interface_co`, within 1 and `cap` (`TwoPhase::auto_alpha_substeps`).
    pub fn auto_alpha_substeps(&self, dt: f64, max_interface_co: f64, cap: usize) -> Result<usize, String> {
        let (_, ico) = self.courant(dt)?;
        Ok(((ico / max_interface_co).ceil() as usize).clamp(1, cap.max(1)))
    }

    /// The water volume Σ α V after the last step (before the first: the loaded case's).
    pub fn water_volume(&self) -> f64 {
        self.volume
    }

    /// The water volume error since the start relative to the initial volume, (V - V₀ + net outflow)/V₀
    /// (`TwoPhase::mass_error`).
    pub fn mass_error(&self) -> f64 {
        if self.volume0 > 0.0 {
            (self.volume - self.volume0 + self.outflow) / self.volume0
        } else {
            0.0
        }
    }

    /// The numbers of an output read-back: the force sums `force` (when the force patches are on) and the control block
    /// `ctl` whose Courant numbers were made with the step `dt`.
    fn decode_outputs(force: Option<&[f64]>, ctl: &[f64], dt: f64) -> Outputs {
        let (_, co, ico, _) = GpuAlpha::decode_control(ctl);
        Outputs { force: force.map(|f| ([f[0], f[1], f[2]], [f[3], f[4], f[5]])), courant: Some((co / dt, ico / dt)) }
    }

    /// Run the outputs' plan and read its numbers: a submission and the waits for the force sums and the control block
    /// (the control block still holds the `dt` of the Courant numbers).
    fn read_outputs(&self, dt: f64) -> Result<Outputs, String> {
        let ctx = &self.dev.ctx;
        let ctl = self.alpha.control();
        let mut enc = ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("two-phase outputs") });
        self.dev.encode(&mut enc, &self.plans.outputs[self.force_on as usize].steps);
        if self.force_on {
            enc.copy_buffer_to_buffer(&self.fout.buf, 0, &self.fout_stage, 0, self.fout.bytes());
        }
        enc.copy_buffer_to_buffer(&ctl.buf, 0, &self.ctl_stage, 0, ctl.bytes());
        ctx.submit(enc);
        let c = unpack(ctl.prec, &read_staging(ctx, &self.ctl_stage, ctl.bytes() as usize)?);
        let f = if self.force_on { Some(unpack(self.fout.prec, &read_staging(ctx, &self.fout_stage, self.fout.bytes() as usize)?)) } else { None };
        Ok(Self::decode_outputs(f.as_deref(), &c, dt))
    }

    /// The outputs of the state as it is (between steps): the control block gets a step of one second.
    fn refresh_outputs(&self) -> Result<(), String> {
        self.alpha.write_control(1.0, 1, false);
        let o = self.dev.ctx.guarded(|| self.read_outputs(1.0))?;
        *self.outputs.lock().unwrap_or_else(|e| e.into_inner()) = o;
        Ok(())
    }

    /// The cell values of the velocity components (read back).
    pub fn velocity(&self) -> Result<[Vec<f64>; 3], String> {
        Ok([self.u[0].cells.download()?, self.u[1].cells.download()?, self.u[2].cells.download()?])
    }

    /// The cell values of p_rgh (read back).
    pub fn pressure(&self) -> Result<Vec<f64>, String> {
        self.p_rgh.cells.download()
    }

    /// The cell values of the phase fraction (read back).
    pub fn alpha_cells(&self) -> Result<Vec<f64>, String> {
        self.alpha.alpha.cells.download()
    }

    /// The mixture density of the cells (read back).
    pub fn density(&self) -> Result<Vec<f64>, String> {
        self.mixture.rho.download()
    }

    /// The volume flux through every face (read back).
    pub fn face_flux(&self) -> Result<Vec<f64>, String> {
        self.flux.download()
    }

    /// Write the state of `s` to the device: the fields with their boundary values and conditions, the flux, the density,
    /// the turbulence, the mass-error monitor, and the time level before the current one that BDF2 reads. `s` must be
    /// the case the device was made from or one with the same mesh and the same discretisation (the settings that are built
    /// into the plans, the patches' kinds); the controls that are read when a step runs (the tolerances, the number
    /// of correctors, the time scheme, the predictor, the outer iterations) are taken from `s`.
    pub fn load(&mut self, s: &TwoPhase) -> Result<(), String> {
        Self::check(s)?;
        if s.m.n_cells() != self.dev.n_cells() || s.m.mesh.n_faces() != self.dev.n_faces() {
            return Err("the case has another mesh than the device".into());
        }
        if settings_key(s) != self.key {
            return Err("the case differs from the one the device was made from in a setting that is built into the device's plans (convection scheme, gradient limiter, level gravity, gravity, phases, patches, turbulence, α scheme): make a new GpuTwoPhase".into());
        }
        if s.turbulence.is_some() != self.turb.is_some() {
            return Err("the case has a turbulence model and the device does not (or the other way round)".into());
        }
        self.settings = s.settings;
        self.thick = s.thick_rule();
        for i in 0..3 {
            self.u[i].load(&s.u[i])?;
            self.u[i].has_old = false;
            self.u[i].has_old_old = false;
        }
        self.p_rgh.load(&s.p_rgh)?;
        self.alpha.alpha.load(&s.alpha)?;
        self.flux.upload(&s.flux)?;
        self.mixture.rho.upload(&s.rho)?;
        self.atm.upload(&atmosphere_table(s))?;
        self.bfix.upload(&boundary_flags(s))?;
        self.damp.upload(s.damping_rates())?;
        self.damping_target = s.damping_target();
        self.frame_acceleration = s.frame_acceleration();
        if let (Some(tb), Some(t)) = (self.turb.as_mut(), s.turbulence.as_ref()) {
            tb.load_turbulence(&self.dev, t)?;
        }
        self.volume = s.water_volume();
        *self.outputs.lock().unwrap_or_else(|e| e.into_inner()) = Outputs::default();
        self.time = s.time;
        let (volume0, outflow) = s.mass_monitor();
        self.volume0 = volume0;
        self.outflow = outflow;
        self.iterations_base = s.pressure_iterations_total;
        self.iterations_total = 0;
        self.hits_base = s.pressure_max_iter_hits;
        self.hits_total = 0;
        self.prev_valid = false;
        self.prev_dt = 0.0;
        if self.settings.time_scheme == TimeScheme::Bdf2 {
            if let Some(p) = s.previous_level() {
                for i in 0..3 {
                    self.u[i].old.upload(&p.u[i])?;
                }
                self.flux_old.upload(&p.flux)?;
                self.prev_valid = true;
                self.prev_dt = p.dt;
            }
        }
        Ok(())
    }

    /// Copy the device's state into `s` (the inverse of [`GpuTwoPhase::load`]): the fields, the flux, the density, the
    /// turbulence, the time, the mass-error monitor, the pressure solver's counts and the BDF2 level, so that the host
    /// can go on from here (`TwoPhase::step`) or write a checkpoint.
    pub fn to_host(&self, s: &mut TwoPhase) -> Result<(), String> {
        for i in 0..3 {
            self.u[i].to_host(&mut s.u[i])?;
        }
        self.p_rgh.to_host(&mut s.p_rgh)?;
        self.alpha.alpha.to_host(&mut s.alpha)?;
        s.flux = self.flux.download()?;
        s.rho = self.mixture.rho.download()?;
        if let (Some(tb), Some(t)) = (self.turb.as_ref(), s.turbulence.as_mut()) {
            tb.to_host_turbulence(t, s.m.n_internal())?;
        }
        s.time = self.time;
        s.set_damping_target(self.damping_target);
        s.set_frame_acceleration(self.frame_acceleration);
        s.set_mass_monitor(self.volume0, self.outflow);
        s.pressure_iterations_total = self.pressure_iterations_total();
        s.pressure_max_iter_hits = self.pressure_max_iter_hits();
        if self.settings.time_scheme == TimeScheme::Bdf2 && self.prev_valid {
            s.set_previous_level(Some(PreviousLevel {
                u: [self.u[0].old.download()?, self.u[1].old.download()?, self.u[2].old.download()?],
                flux: self.flux_old.download()?,
                dt: self.prev_dt,
            }));
        } else {
            s.set_previous_level(None);
        }
        Ok(())
    }

    /// The constants of the step the kernels read (`tc` at the head of `twophase.wgsl`).
    fn write_constants(&self, dt: f64, previous: Option<f64>, lambda: f64) {
        let (e0, e1, e2, h, has) = match previous {
            Some(dt_prev) => {
                let w = dt / dt_prev;
                (w / (1.0 + w), w, w * w / (1.0 + w), 0.5 * dt / dt_prev, 1.0)
            }
            None => (0.0, 0.0, 0.0, 0.0, 0.0),
        };
        let (t, a) = (self.damping_target, self.frame_acceleration);
        self.tc.upload(&[dt, e0, e1, e2, h, has, lambda, 0.0, t[0], t[1], t[2], a[0], a[1], a[2], 0.0, 0.0]).expect("the constants have sixteen numbers");
    }

    /// Run `plan` with the alpha control block copied to the staging buffer, wait, read it: one submission.
    fn run_read_control(&self, plan: &Plan) -> Result<Vec<f64>, String> {
        let ctx = &self.dev.ctx;
        let ctl = self.alpha.control();
        let mut enc = ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("two-phase alpha") });
        self.dev.encode(&mut enc, &plan.steps);
        enc.copy_buffer_to_buffer(&ctl.buf, 0, &self.ctl_stage, 0, ctl.bytes());
        ctx.submit(enc);
        let bytes = read_staging(ctx, &self.ctl_stage, ctl.bytes() as usize)?;
        Ok(unpack(ctl.prec, &bytes))
    }

    fn phase(&self, t: &mut Instant, name: &'static str, slot: impl FnOnce(&mut TwoPhaseTimes) -> &mut f64, times: &mut TwoPhaseTimes) {
        if self.profile {
            self.dev.wait();
            *slot(times) += t.elapsed().as_secs_f64();
            // the kernels the phase dispatched (plans only: the pressure solver's own programs are in `stats()`)
            let k = kernel_stats();
            reset_kernel_stats();
            if !k.is_empty() {
                let mut marks = self.marks.lock().unwrap_or_else(|e| e.into_inner());
                match marks.iter_mut().find(|m| m.0 == name) {
                    Some(m) => {
                        for (kn, st) in k {
                            match m.1.iter_mut().find(|e| e.0 == kn) {
                                Some(e) => {
                                    e.1.dispatches += st.dispatches;
                                    e.1.read += st.read;
                                    e.1.written += st.written;
                                }
                                None => m.1.push((kn, st)),
                            }
                        }
                    }
                    None => marks.push((name, k)),
                }
            }
            *t = Instant::now();
        }
    }

    /// The kernels of the plans each phase of the last profiled step ([`GpuTwoPhase::profile`]) dispatched, by phase name
    /// (`alpha`, `momentum assembly`, `momentum solve`, `pressure assembly`, `pressure solve`, `correction`, `friction`,
    /// `turbulence`, `outputs`) and kernel name, with the dispatches and the modelled bytes ([`KernelStat`]). The dispatches of the
    /// linear solvers' own programs (the Krylov iterations, the multigrid cycle) are not in it: [`stats`](super::stats)
    /// counts them as dispatches.
    pub fn phase_kernels(&self) -> Vec<(&'static str, Vec<(&'static str, KernelStat)>)> {
        self.marks.lock().unwrap_or_else(|e| e.into_inner()).clone()
    }

    /// Whether the fitted gain has to be made again for the solve `k` of the corrector `corr`: the start of the outer iteration has
    /// made it for the first one.
    fn net_again(&self, corr: usize, k: usize) -> bool {
        self.slanted && (k > 0 || corr > 0)
    }

    /// The plans of a step in the order it runs them with how many times a step runs each (the outer iterations, the
    /// correctors and their further solves multiply the counts), for timing kernel by kernel
    /// ([`FvDevice::time_steps`]): the matrix terms add to what they find, so timing them is not a result. The pressure
    /// solves' programs are not plans.
    pub fn plans(&mut self) -> Result<Vec<(&'static str, Plan, usize)>, String> {
        let st = self.settings;
        let outers = st.outer_iterations.max(1);
        let correctors = st.correctors;
        let solves = correctors * (st.non_orth_correctors + 1);
        let mut v: Vec<(&'static str, Plan, usize)> = Vec::new();
        let mut a = Plan::new();
        a.extend(&self.alpha.plan_courants());
        a.extend(&self.plans.boundaries);
        a.extend(&self.rel_step);
        let n = self.n_sub_last.max(1);
        a.extend(&self.alpha.plan_advance(&self.dev, n, false)?);
        v.push(("alpha", a, 1));
        let mut mix = Plan::new();
        mix.extend(&self.mixture.plan_cells());
        mix.extend(&self.plans.boundaries);
        mix.extend(&self.mixture.plan_faces());
        mix.extend(&self.mixture.plan_mass());
        mix.extend(&self.plans.wall_mu);
        v.push(("mixture", mix, 1));
        v.push(("momentum matrices", self.plans.momentum.clone(), outers));
        let mut rau = self.plans.rau[self.prev_valid as usize].clone();
        rau.extend(&self.phig_plan);
        v.push(("rAU, Rhie-Chow term, gravity flux", rau, outers));
        if self.slanted {
            let again = (0..correctors).flat_map(|corr| (0..=st.non_orth_correctors).map(move |k| (corr, k))).filter(|&(corr, k)| self.net_again(corr, k)).count();
            v.push(("gain with the latest pressure", self.plans.net.clone(), outers * (1 + again)));
        }
        if st.momentum_predictor {
            v.push(("predictor matrices", self.plans.predictor.clone(), outers));
            v.push(("after the predictor", self.plans.after_predictor.clone(), outers));
        }
        v.push(("corrector start", self.plans.corrector.clone(), outers * correctors));
        if self.slanted {
            v.push(("the fluxes as they go on", self.plans.ahead.clone(), 1));
        }
        v.push(("pressure matrix, once per outer iteration", self.plans.matrix_once.clone(), outers));
        v.push(("pressure matrix", self.plans.matrix.clone(), outers * solves));
        v.push(("correction", self.plans.correct.plain.clone(), outers * correctors));
        if let Some(f) = &self.friction {
            v.extend(f.plans(outers, correctors));
        }
        v.push(("report", self.plans.report.clone(), 1));
        if let Some(t) = &self.turb {
            for (name, p) in t.plans() {
                v.push((name, p, 1));
            }
        }
        v.push(("outputs", self.plans.outputs[self.force_on as usize].clone(), 1));
        Ok(v)
    }

    /// One time step of size `dt`; panics on a device error (use [`GpuTwoPhase::try_step`] to get it as an error and go on
    /// with the CPU from [`GpuTwoPhase::to_host`] of the last good state).
    pub fn step(&mut self, dt: f64) -> StepReport {
        match self.try_step(dt) {
            Ok(r) => r,
            Err(e) => panic!("GPU step failed: {e}"),
        }
    }

    /// [`GpuTwoPhase::step`] with a device error returned.
    pub fn try_step(&mut self, dt: f64) -> Result<StepReport, String> {
        let ctx = self.dev.ctx.clone();
        ctx.guarded(|| self.step_inner(dt))
    }

    /// One solve of the pressure's matrix, for p_rgh in a corrector: the work before it in its first submission and,
    /// when it is the last of the corrector, the correction (and the report's sums) after it. `Some(sums)` when the
    /// correction has been made with the sums of the report.
    #[allow(clippy::too_many_arguments)]
    fn solve_pressure(
        &mut self,
        c: Controls,
        x: &GpuArray,
        before: &Plan,
        after: Option<&Plan>,
        merged: bool,
        report: bool,
        with_outputs: bool,
    ) -> Result<(SolveInfo, Vec<Vec<f64>>), String> {
        let method = if self.pressure_fallback.is_some() { DeviceMethod::Pcg } else { self.options.pressure };
        // the report's sums, and with them (when the step has no turbulence to run after the corrections) the outputs
        // of the end of the step: the force sums and the control block with the Courant numbers
        let mut read: Vec<(&GpuArray, &wgpu::Buffer)> = Vec::new();
        if merged && report {
            read.push((&self.res, &self.res_stage));
            if with_outputs {
                if self.force_on {
                    read.push((&self.fout, &self.fout_stage));
                }
                read.push((self.alpha.control(), &self.ctl_stage));
            }
        }
        let around = SolveAround { before: merged.then_some(before), after: if merged { after } else { None }, read: &read };
        let job = |m| SolveJob { a: &self.ap, x, method: m, c };
        let (mut infos, reads) = match self.dev.solve_with(&[job(method)], &around) {
            Err(e) if method.is_amg() => {
                self.pressure_fallback = Some(e);
                self.dev.solve_with(&[job(DeviceMethod::Pcg)], &around)?
            }
            r => r?,
        };
        Ok((infos.remove(0), reads))
    }

    fn step_inner(&mut self, dt: f64) -> Result<StepReport, String> {
        let st = self.settings;
        let dims = self.dims;
        if !dt.is_finite() || dt <= 0.0 {
            return Err(format!("the time step must be positive, not {dt}"));
        }
        let mut times = TwoPhaseTimes::default();
        if self.profile {
            self.dev.wait();
            reset_kernel_stats();
            self.marks.lock().unwrap_or_else(|e| e.into_inner()).clear();
        }
        let mut t = Instant::now();
        let merged = !self.profile;
        let bdf2 = st.time_scheme == TimeScheme::Bdf2;
        let previous = (bdf2 && self.prev_valid).then_some(self.prev_dt);
        self.write_constants(dt, previous, 1.0);
        let thick = self.thick.0 * dt > self.thick.1;
        if thick && self.friction.is_none() {
            self.friction = Some(Arc::new(Friction::new(self)?));
        }
        let friction = self.friction.clone().filter(|_| thick);

        // ---- 1. the phase fraction: the old levels, the boundary values, the Courant numbers, the transport of α ------------
        let mut plan = Plan::new();
        if previous.is_some() {
            for i in 0..3 {
                self.dev.copy(&mut plan, &self.u[i].old, &self.u[i].old_old)?;
            }
            self.dev.copy(&mut plan, &self.flux_old, &self.flux_prev)?;
        }
        for i in 0..3 {
            self.dev.copy(&mut plan, &self.u[i].cells, &self.u[i].old)?;
        }
        self.dev.copy(&mut plan, &self.flux, &self.flux_old)?;
        self.dev.copy(&mut plan, &self.mixture.rho, &self.rho_old)?;
        if let Some(tb) = self.turb.as_mut() {
            tb.store_old(&self.dev, &mut plan)?;
        }
        // the Courant numbers of the flux of the start of the step, as the CPU's `courant`
        self.dev.copy(&mut plan, &self.flux, &self.rel)?;
        self.alpha.write_control(dt, st.alpha_substeps, false);
        plan.extend(&self.alpha.plan_courants());
        plan.extend(&self.plans.boundaries);
        if previous.is_some() {
            plan.extend(&self.rel_step);
        }
        // what the host expects of the sub-steps: the count asked for, else what the last step needed (a step that needs more
        // costs a further submission)
        let cap = if st.alpha_substeps > 1 { self.alpha.settings.max_sub_cycles.max(st.alpha_substeps) } else { self.alpha.settings.max_sub_cycles.max(1) };
        let guess = if st.alpha_substeps > 1 { st.alpha_substeps } else { self.alpha.last_substeps(false) + self.alpha.extra_substeps };
        let mut n_enc = guess.clamp(1, cap);
        plan.extend(&self.alpha.plan_advance(&self.dev, n_enc, false)?);
        let mut c = self.run_read_control(&plan)?;
        let (mut astats, co, ico, n_sub) = GpuAlpha::decode_control(&c);
        while n_sub > n_enc {
            let more = self.alpha.plan_substeps(&self.dev, n_enc, n_sub, false)?;
            c = self.run_read_control(&more)?;
            astats = GpuAlpha::decode_control(&c).0;
            n_enc = n_sub;
        }
        self.alpha.note_substeps(false, n_sub);
        self.n_sub_last = n_sub;
        self.outflow += astats.boundary_outflow;
        self.phase(&mut t, "alpha", |x| &mut x.alpha, &mut times);

        // ---- 2.–3. the mixture, momentum, the correctors, repeated over the outer iterations --------------------------------
        // `pending` is the work queued for the next solve's first submission.
        let mut pending = Plan::new();
        pending.extend(&self.mixture.plan_cells());
        pending.extend(&self.plans.boundaries);
        pending.extend(&self.mixture.plan_faces());
        pending.extend(&self.mixture.plan_mass());
        pending.extend(&self.plans.wall_mu);
        let outers = st.outer_iterations.max(1);
        let mut res_p = 0.0;
        let mut p_iters = 0usize;
        let mut p_hit_max = false;
        let mut reads: Vec<Vec<f64>> = Vec::new();
        // the outputs of the end of the step come with the last read-back: of the last pressure solve without
        // turbulence (whose update runs after it), else of the turbulence's solves
        let outputs_here = merged && self.turb.is_none();
        let mut solve_index = 0usize;
        let mut history = Vec::new();
        for outer in 0..outers {
            let last_outer = outer + 1 == outers;
            pending.extend(&self.plans.momentum);
            pending.extend(&self.plans.rau[previous.is_some() as usize]);
            pending.extend(&self.phig_plan);
            pending.extend(&self.plans.net);
            if let Some(f) = &friction {
                pending.extend(&f.goes_on);
            }
            if !merged {
                self.dev.run(&pending);
                pending = Plan::new();
                self.phase(&mut t, "momentum assembly", |x| &mut x.momentum_assembly, &mut times);
            }
            // the momentum predictor
            if st.momentum_predictor {
                let lambda = if last_outer { 1.0 } else { st.relax_u.clamp(1e-3, 1.0) };
                self.write_constants(dt, previous, lambda);
                let mut before = std::mem::take(&mut pending);
                before.extend(&self.plans.predictor);
                if !merged {
                    self.dev.run(&before);
                    before = Plan::new();
                    self.phase(&mut t, "momentum assembly", |x| &mut x.momentum_assembly, &mut times);
                }
                let c = Controls { tolerance: 1e-10, rel_tol: st.predictor_rel_tol, max_iter: 200 };
                let jobs: Vec<SolveJob> = (0..dims).map(|i| SolveJob { a: &self.bp[i], x: &self.u[i].cells, method: self.options.momentum, c }).collect();
                let around = SolveAround { before: merged.then_some(&before), after: Some(&self.plans.after_predictor), read: &[] };
                self.dev.solve_with(&jobs, &around)?;
                self.phase(&mut t, "momentum solve", |x| &mut x.momentum_solve, &mut times);
            }
            // the PISO correctors
            for corr in 0..st.correctors {
                let last = corr + 1 == st.correctors;
                let ctl =
                    Controls { tolerance: st.pressure_tolerance, rel_tol: if last { st.pressure_final_rel_tol } else { st.corrector_rel_tol }, max_iter: PRESSURE_ITERATIONS };
                for k in 0..=st.non_orth_correctors {
                    let mut before = std::mem::take(&mut pending);
                    if k == 0 {
                        before.extend(friction.as_ref().map_or(&self.plans.corrector, |f| &f.corrector));
                    }
                    if corr == 0 && k == 0 {
                        before.extend(&self.plans.matrix_once);
                        if outer == 0 {
                            before.extend(&self.plans.ahead);
                        }
                    }
                    if self.net_again(corr, k) {
                        before.extend(&self.plans.net);
                    }
                    before.extend(&self.plans.matrix);
                    if !merged {
                        self.dev.run(&before);
                        before = Plan::new();
                        self.phase(&mut t, "pressure assembly", |x| &mut x.pressure_assembly, &mut times);
                    }
                    let final_k = k == st.non_orth_correctors;
                    let report = final_k && last && last_outer && friction.is_none();
                    let correct = self.plans.correct.pick(report, outputs_here.then_some(self.force_on as usize)).clone();
                    // the solves of a step differ (tolerances, the start vector): each is sized by what it needed last time
                    if let Some(&n) = self.solve_history.get(solve_index) {
                        self.dev.expect_iterations(&self.p_rgh.cells, n);
                    }
                    let p = self.p_rgh.cells.clone();
                    let (info, s) = self.solve_pressure(ctl, &p, &before, final_k.then_some(&correct), merged, report, outputs_here)?;
                    history.push(info.iterations);
                    solve_index += 1;
                    self.phase(&mut t, "pressure solve", |x| &mut x.pressure_solve, &mut times);
                    if report && merged {
                        reads = s;
                    }
                    p_iters += info.iterations;
                    if !info.converged && info.iterations >= ctl.max_iter {
                        p_hit_max = true;
                        self.hits_total += 1;
                    }
                    if outer == 0 && corr == 0 && k == 0 {
                        res_p = info.initial_residual;
                    }
                    if final_k && !merged {
                        self.dev.run(&correct);
                        self.phase(&mut t, "correction", |x| &mut x.correction, &mut times);
                    }
                }
            }
            if let (Some(f), true) = (&friction, last_outer) {
                let (info, s) = self.finish_friction(f, merged, outputs_here)?;
                if merged {
                    reads = s;
                }
                p_iters += info.iterations;
                if !info.converged && info.iterations >= PRESSURE_ITERATIONS {
                    p_hit_max = true;
                    self.hits_total += 1;
                }
                self.phase(&mut t, "friction", |x| &mut x.friction, &mut times);
            }
        }
        self.iterations_total += p_iters as u64;
        self.solve_history = history;
        // a step without correctors leaves the work queued: run it, and the report's sums; a profiled step has them from
        // the arrays (its corrections ran in their own submission)
        let (sums, mut out_reads) = if reads.is_empty() {
            let mut plan = std::mem::take(&mut pending);
            plan.extend(&self.plans.report);
            self.dev.run(&plan);
            self.dev.wait();
            (self.res.download()?, Vec::new())
        } else {
            let mut it = reads.into_iter();
            let sums = it.next().expect("the report's sums");
            (sums, it.collect::<Vec<_>>())
        };
        self.phase(&mut t, "correction", |x| &mut x.correction, &mut times);

        // ---- 4. turbulence with the new fluxes ---------------------------------------------------------------------------
        if let Some(tb) = self.turb.as_mut() {
            tb.set_time(dt, TimeScheme::Euler);
            if merged {
                // the wall state is made first thing in its submission: the force of the fluid on the patches and the
                // Courant numbers of the new flux follow the update in the last one
                let mut read: Vec<(&GpuArray, &wgpu::Buffer)> = Vec::new();
                if self.force_on {
                    read.push((&self.fout, &self.fout_stage));
                }
                read.push((self.alpha.control(), &self.ctl_stage));
                let (_, r) = tb.step_around(&mut self.dev, Some(&self.plans.outputs_after_turbulence[self.force_on as usize]), &read)?;
                out_reads = r;
            } else {
                tb.step(&mut self.dev)?;
            }
        }
        self.phase(&mut t, "turbulence", |x| &mut x.turbulence, &mut times);
        // the outputs: with the last read-back of a merged step, else (a profiled step, a step without correctors) in
        // a submission of their own
        let outs = if out_reads.is_empty() {
            let o = self.read_outputs(dt)?;
            self.phase(&mut t, "outputs", |x| &mut x.outputs, &mut times);
            o
        } else {
            let ctl = out_reads.pop().expect("the control block");
            let force = out_reads.pop();
            Self::decode_outputs(force.as_deref(), &ctl, dt)
        };
        *self.outputs.lock().unwrap_or_else(|e| e.into_inner()) = outs;
        self.volume = astats.volume;
        self.times = times;

        self.prev_valid = bdf2;
        self.prev_dt = dt;
        self.time += dt;
        let mass_error = if self.volume0 > 0.0 { (astats.volume - self.volume0 + self.outflow) / self.volume0 } else { 0.0 };
        Ok(StepReport {
            time: self.time,
            dt,
            courant: co,
            interface_courant: ico,
            alpha: astats,
            pressure_residual: res_p,
            continuity: sums[0] / (sums[1] * 0.5 + 1e-300),
            max_speed: sums[2],
            mass_error,
            overset_volume_correction: 0.0,
            pressure_iterations: p_iters,
            pressure_hit_max_iter: p_hit_max,
        })
    }
}
