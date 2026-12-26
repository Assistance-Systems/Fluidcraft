//! The VOF phase-fraction transport on the device (work package 6b): [`GpuAlpha`] is
//! [`crate::vof::alpha`] on a [`GpuField`] and a device face flux, and [`GpuMixture`] the mixture density and viscosity
//! from the phase fraction ([`Phases`]).
//!
//! | CPU ([`crate::vof::alpha`]) | device |
//! |---|---|
//! | [`advance`](crate::vof::alpha::advance) | [`GpuAlpha::advance`] |
//! | [`advance_substeps`](crate::vof::alpha::advance_substeps) | [`GpuAlpha::advance_substeps`] |
//! | [`advance_divergent`](crate::vof::alpha::advance_divergent) | [`GpuAlpha::advance_divergent`] |
//! | [`cell_courant`](crate::vof::alpha::cell_courant) | [`GpuAlpha::cell_courant`], [`GpuAlpha::max_courant`] |
//! | [`interface_cells`](crate::vof::alpha::interface_cells) | [`GpuAlpha::interface_cells`] |
//! | [`interface_courant`](crate::vof::alpha::interface_courant) | [`GpuAlpha::interface_courant`] |
//! | [`AlphaStats`] | the same struct, from [`GpuAlpha::advance`] and its siblings |
//! | `Phases::rho`, `Phases::mu`, the mass flux ρ_air φ + Δρ α_φ | [`GpuMixture`] |
//!
//! # One sub-step
//!
//! The kernels of `alpha.wgsl`, in the CPU's order (`sub_step`), each a gather over a cell's faces in increasing face
//! order or a loop over the faces, no float atomics, the arithmetic of the CPU's operation for operation (so the
//! 64-bit results agree to round-off; the tests check 1e-12):
//!
//! 1. `k_a_grad`: the boundary values of the patches that are not fixed from the cell values
//!    (`update_boundary`) and the least-squares gradient of α with them, in one kernel (the cell that owns a
//!    boundary face writes its value; nobody else reads it in the kernel). The upwind scheme has no gradient and
//!    uses `k_a_bnd` for the boundary values.
//! 2. `k_a_face`: the low-order (upwind) flux of every face, and the antidiffusive correction
//!    `F (α_f − α_D)` with the compressive face value of the scheme (HRIC or CICSAM, from the donor's normalised
//!    value with the virtual upwind–upwind value of Jasak, the face Courant number and the angle between the
//!    gradient and the donor–acceptor line). On a boundary face the second array carries the inflow value for the
//!    limiter.
//! 3. `k_a_pre`: the low-order values of the cells, `α − Δt/V Σ F_low`.
//! 4. `k_a_lim`: Zalesak's factors R⁺ and R⁻ of every cell from the range its neighbours (and the inflow boundary
//!    values) allow.
//! 5. `k_a_total`: the total face flux (low order plus the limited correction), the mean over the sub-steps of it
//!    (the flux the mass flux of the momentum equation needs), and the sum over the boundary faces, kept per
//!    workgroup.
//! 6. `k_a_upd`: the new α from the net outflow of the total flux (conservative to round-off: Σ α V changes only
//!    through the boundary faces), in place.
//!
//! Without the limiter the sub-step skips 3 and 4, and the upwind scheme also 1 (it needs `k_a_bnd` for the boundary
//! values only): 4 dispatches. With HRIC or CICSAM and the limiter it is 6. A step has two more in front (the Courant
//! numbers of the cells and the reduction to the number of sub-steps) and two behind (the statistics: smallest and
//! largest α and Σ α V, and the net boundary outflow). The face fluxes and the factors stay on the device.
//!
//! # One submission
//!
//! The number of sub-steps follows from the largest Courant number of the cells, which the device has just
//! computed, and the host would have to wait for it before it knew how many sub-steps to encode. It does not
//! wait: it encodes the number it expects (the count asked for in [`GpuAlpha::advance_substeps`], the last step's
//! otherwise), and every sub-step knows its index and **does nothing when the index is not below the device's
//! number of sub-steps**, a number the device decided from the Courant number in the same submission. So the
//! answer never depends on the guess, only the cost: a guess too high leaves guarded launches that return at once;
//! a guess too low, the same Courant limit forcing more sub-steps than asked for, is made up by a further
//! submission once the first one's read-back has told the host (the CPU's rule `max(substeps, ⌈Co / 1⌉)` of
//! [`advance_substeps`](crate::vof::alpha::advance_substeps)). In the usual step (the caller's count at least what
//! the Courant number asks for) a step is **one submission and one read-back**, of the sixteen numbers of the
//! control block: the Courant number, the number of sub-steps and the statistics.
//!
//! The Courant reductions are two passes with a fixed shape (a tree over each workgroup of 256, then one workgroup
//! over the partial results), so they do not depend on the scheduling; the sums (Σ α V, the boundary outflow) are
//! the same trees, which differ from the CPU's serial sums by round-off (the maxima and minima are equal).
//!
//! # Chaining on the device
//!
//! A caller that has its own plan (a flow step) appends the transport to it with [`GpuAlpha::plan_advance`]
//! and reads nothing until it needs the statistics ([`GpuAlpha::read_stats`]): the time step and the sub-step
//! count are four constants of the control block ([`GpuAlpha::write_control`]), written before the plan runs.
//!
//! # Boundary conditions
//!
//! As the CPU's `advance` sees them: a boundary face takes the cell value on outflow and the field's boundary
//! value (clamped to [0, 1]) on inflow, where the patch is not `Empty`; the boundary values of the patches
//! that are not fixed follow the cell values (zero gradient, or a given gradient) and the fixed ones stay as the
//! caller set them ([`GpuField::set_boundary`]).
//!
//! # Not on the device
//!
//! The multi-fluid transport ([`crate::vof::multi`]) and the Lee and cavitation sources around α keep running
//! on the CPU, and so does anything that is not a plain box of cells (coupled faces are refused by
//! [`FvDevice`]).

use super::context::read_staging;
use super::field::{GpuArray, GpuField};
use super::fvk::Role::*;
use super::fvops::{FvDevice, Plan, Step};
use super::geom::{pack, unpack};
use crate::vof::alpha::{AlphaSettings, AlphaStats, InterfaceScheme};
use crate::vof::inter::Phases;

/// The length of the control block (see the head of `alpha.wgsl`).
const CTL: usize = 16;
/// Slot of the largest Courant number of `k_a_co` alone in the control block.
const SLOT_CO: usize = 13;
/// Slot of the interface Courant number.
const SLOT_ICO: usize = 12;

fn scheme_code(s: InterfaceScheme) -> u32 {
    match s {
        InterfaceScheme::Upwind => 0,
        InterfaceScheme::Hric => 1,
        InterfaceScheme::Cicsam => 2,
    }
}

fn groups(n: usize) -> usize {
    n.div_ceil(256).max(1)
}

/// The phase fraction of a case on the device and the device version of its advection.
pub struct GpuAlpha {
    /// The phase fraction with its boundary values and conditions; [`GpuField::cells`] is moved by
    /// [`GpuAlpha::advance`] and its siblings.
    pub alpha: GpuField,
    /// The scheme and the controls (the compressive scheme and the limiter are baked into the kernels' parameters: a
    /// change is taken up by the next call, which makes the parameters again).
    pub settings: AlphaSettings,
    /// The volume flux through every face, positive out of the owner (shared with the caller, which writes it).
    pub flux: GpuArray,
    /// The mean over the sub-steps of the last step's α flux through every face: what [`GpuMixture`] and the
    /// momentum equation's mass flux take.
    pub alpha_flux: GpuArray,
    /// After [`GpuAlpha::advance_divergent`]: for every cell the volume α_P (Σ F)_P Δt the compensation put in.
    pub compensated: GpuArray,
    /// The gradient of α of the last sub-step.
    pub grad: GpuArray,
    /// Sub-steps encoded beyond what the host expects when the count follows the Courant number
    /// ([`GpuAlpha::advance`], [`GpuAlpha::advance_divergent`]): the last step's count is the guess, and a step that
    /// needs more costs a further submission, while a sub-step too many costs a few launches that return at once.
    /// 0 by default; 1 or 2 pays when the count wanders between steps.
    pub extra_substeps: usize,
    ctl: GpuArray,
    stage: wgpu::Buffer,
    low: GpuArray,
    anti: GpuArray,
    atd: GpuArray,
    rp: GpuArray,
    rm: GpuArray,
    co_cell: GpuArray,
    near: GpuArray,
    part: GpuArray,
    bacc: GpuArray,
    copart: GpuArray,
    groups_c: usize,
    groups_f: usize,
    // plans
    begin: [Plan; 2],
    end: Plan,
    q_courant: Plan,
    q_interface: Plan,
    q_near: Plan,
    steps: [Vec<Plan>; 2],
    built: (InterfaceScheme, bool),
    last_n_sub: [usize; 2],
}

impl GpuAlpha {
    /// The transport of `alpha` by the face flux `flux` (volume flux through every face, positive out of the owner;
    /// the array is shared: write the next step's flux into it before [`GpuAlpha::advance`]) on the operators `dev`.
    pub fn new(dev: &FvDevice, alpha: GpuField, flux: &GpuArray, settings: AlphaSettings) -> Result<GpuAlpha, String> {
        if dev.has_periodic_faces() {
            return Err("the free-surface transport is not on the device for a mesh with periodic faces (the compressive flux compares the centres of the two cells of a face without the period): run the case on the CPU".into());
        }
        let (nc, nf, nb) = (dev.n_cells(), dev.n_faces(), dev.n_boundary());
        if alpha.cells.len != nc || alpha.boundary.len != nb || alpha.cells.prec != dev.prec {
            return Err(format!("the field {} does not belong to this mesh and precision", alpha.name));
        }
        if alpha.bcs.len() != dev.geom.n_patches {
            return Err(format!("the field {} has conditions for {} patches, the mesh has {}", alpha.name, alpha.bcs.len(), dev.geom.n_patches));
        }
        if flux.len != nf || flux.comps != 1 || flux.prec != dev.prec {
            return Err(format!("the flux must be one number for each of the {nf} faces in {:?}", dev.prec));
        }
        let (gc, gf) = (groups(nc), groups(nf));
        let cell = |l: &str| dev.cell_scalar(l);
        let face = |l: &str| dev.face_scalar(l);
        let ctl = GpuArray::new(&dev.ctx, dev.prec, "alpha-control", CTL, 1)?;
        let mut a = GpuAlpha {
            stage: ctl.staging(),
            alpha_flux: face("alpha-flux")?,
            compensated: cell("alpha-compensation")?,
            grad: dev.cell_vector("alpha-gradient")?,
            low: face("alpha-low-flux")?,
            anti: face("alpha-antidiffusive-flux")?,
            atd: cell("alpha-low-order")?,
            rp: cell("alpha-r-plus")?,
            rm: cell("alpha-r-minus")?,
            co_cell: cell("alpha-courant")?,
            near: cell("alpha-interface")?,
            part: GpuArray::new(&dev.ctx, dev.prec, "alpha-partial", 3 * gc, 1)?,
            bacc: GpuArray::new(&dev.ctx, dev.prec, "alpha-outflow-partial", gf, 1)?,
            copart: GpuArray::new(&dev.ctx, dev.prec, "alpha-courant-partial", gc, 1)?,
            ctl,
            alpha,
            settings,
            flux: flux.clone(),
            extra_substeps: 0,
            groups_c: gc,
            groups_f: gf,
            begin: [Plan::new(), Plan::new()],
            end: Plan::new(),
            q_courant: Plan::new(),
            q_interface: Plan::new(),
            q_near: Plan::new(),
            steps: [Vec::new(), Vec::new()],
            built: (settings.scheme, settings.limiter),
            last_n_sub: [1, 1],
        };
        a.build_fixed(dev)?;
        Ok(a)
    }

    fn push(plan: &mut Plan, op: Result<super::fvops::Op, String>) -> Result<(), String> {
        plan.push(Step::Dispatch(op?));
        Ok(())
    }

    /// The plans that do not depend on the scheme: the Courant numbers, the statistics, the queries.
    fn build_fixed(&mut self, dev: &FvDevice) -> Result<(), String> {
        let (nc, nf) = (dev.n_cells(), dev.n_faces());
        let (gc, gf) = (self.groups_c as u32, self.groups_f as u32);
        // the first workgroup of the face kernels that has a boundary face (the faces are in mesh order)
        let first_boundary_group = (dev.n_internal() / 256) as u32;
        for mode in 0..2 {
            let mut p = Plan::new();
            Self::push(
                &mut p,
                dev.op("k_a_co", &[Own, Cst, Cfc, Vol], &[(Ia, &self.flux.buf), (Ig, &self.ctl.buf), (Oa, &self.co_cell.buf), (Ob, &self.copart.buf)], &[], &[0, mode as u32], nc),
            )?;
            Self::push(&mut p, dev.op("k_a_cofin", &[], &[(Ia, &self.copart.buf), (Oa, &self.ctl.buf)], &[], &[gc], 256))?;
            self.begin[mode] = p;
        }
        let mut e = Plan::new();
        Self::push(&mut e, dev.op("k_a_stat", &[Vol], &[(Ia, &self.alpha.cells.buf), (Oa, &self.part.buf)], &[], &[gc], nc))?;
        Self::push(&mut e, dev.op("k_a_statfin", &[], &[(Ia, &self.part.buf), (Ib, &self.bacc.buf), (Oa, &self.ctl.buf)], &[], &[gc, gf, first_boundary_group], 256))?;
        self.end = e;
        // the Courant numbers of the cells, their largest
        let mut q = Plan::new();
        Self::push(
            &mut q,
            dev.op("k_a_co", &[Own, Cst, Cfc, Vol], &[(Ia, &self.flux.buf), (Ig, &self.ctl.buf), (Oa, &self.co_cell.buf), (Ob, &self.copart.buf)], &[], &[1, 0], nc),
        )?;
        Self::push(&mut q, dev.op("k_a_maxfin", &[], &[(Ia, &self.copart.buf), (Oa, &self.ctl.buf)], &[], &[gc, SLOT_CO as u32], 256))?;
        self.q_courant = q;
        // the Courant number at the free surface
        let mut q = Plan::new();
        Self::push(
            &mut q,
            dev.op("k_a_ico", &[Own, Nbr, Cst, Cfc, Vol], &[(Ia, &self.flux.buf), (Ib, &self.alpha.cells.buf), (Ig, &self.ctl.buf), (Oa, &self.copart.buf)], &[], &[], nc),
        )?;
        Self::push(&mut q, dev.op("k_a_maxfin", &[], &[(Ia, &self.copart.buf), (Oa, &self.ctl.buf)], &[], &[gc, SLOT_ICO as u32], 256))?;
        self.q_interface = q;
        let mut q = Plan::new();
        Self::push(&mut q, dev.op("k_a_near", &[Own, Nbr, Cst, Cfc], &[(Ia, &self.alpha.cells.buf), (Oa, &self.near.buf)], &[], &[], nc))?;
        self.q_near = q;
        let _ = nf;
        Ok(())
    }

    /// The plan of sub-step `k`: see the head of this module.
    fn sub_step(&self, dev: &FvDevice, k: u32, divergent: bool) -> Result<Plan, String> {
        let (nc, nf, nb) = (dev.n_cells(), dev.n_faces(), dev.n_boundary());
        let scheme = scheme_code(self.settings.scheme);
        let limit = self.settings.limiter && scheme != 0;
        let f = &self.alpha;
        let div = divergent as u32;
        let mut p = Plan::new();
        if scheme == 0 {
            Self::push(&mut p, dev.op("k_a_bnd", &[Own, Fpat, Sf, Dlt], &[(Ia, &f.cells.buf), (Ic, &f.bc_table), (Ig, &self.ctl.buf), (Ob, &f.boundary.buf)], &[], &[k], nb))?;
        } else {
            Self::push(
                &mut p,
                dev.op(
                    "k_a_grad",
                    &[Own, Nbr, Cst, Cfc, Fpat, Sf, Dlt],
                    &[(Ia, &f.cells.buf), (Ic, &f.bc_table), (Ig, &self.ctl.buf), (Ob, &f.boundary.buf), (Oa, &self.grad.buf)],
                    &[],
                    &[k],
                    nc,
                ),
            )?;
            if let Some(l) = &dev.geom.by_faces {
                let buffers = [(Ia, &f.cells.buf), (Ib, &f.boundary.buf), (Ig, &self.ctl.buf), (Ih, &l.buf), (Oa, &self.grad.buf)];
                Self::push(&mut p, dev.op("k_a_grad_by_faces", &[Own, Nbr, Cst, Cfc], &buffers, &[], &[k, l.stride as u32], l.len))?;
            }
        }
        Self::push(
            &mut p,
            dev.op(
                "k_a_face",
                &[Own, Nbr, Fpat, Vol, Cc],
                &[(Ia, &f.cells.buf), (Ib, &f.boundary.buf), (Ic, &f.bc_table), (Id, &self.flux.buf), (Ie, &self.grad.buf), (Ig, &self.ctl.buf), (Oa, &self.low.buf), (Ob, &self.anti.buf)],
                &[],
                &[k, scheme],
                nf,
            ),
        )?;
        if limit {
            Self::push(
                &mut p,
                dev.op("k_a_pre", &[Own, Cst, Cfc, Vol], &[(Ia, &self.low.buf), (Ib, &f.cells.buf), (Id, &self.flux.buf), (Ig, &self.ctl.buf), (Oa, &self.atd.buf)], &[], &[k, div], nc),
            )?;
            Self::push(
                &mut p,
                dev.op(
                    "k_a_lim",
                    &[Own, Nbr, Cst, Cfc, Vol],
                    &[(Ia, &f.cells.buf), (Ib, &self.atd.buf), (Ic, &self.anti.buf), (Ig, &self.ctl.buf), (Oa, &self.rp.buf), (Ob, &self.rm.buf)],
                    &[],
                    &[k],
                    nc,
                ),
            )?;
        }
        Self::push(
            &mut p,
            dev.op(
                "k_a_total",
                &[Own, Nbr],
                &[(Ia, &self.anti.buf), (Ib, &self.rp.buf), (Ic, &self.rm.buf), (Ig, &self.ctl.buf), (Oa, &self.low.buf), (Ob, &self.alpha_flux.buf), (Oc, &self.bacc.buf)],
                &[],
                &[k, limit as u32, (dev.n_internal() / 256) as u32],
                nf,
            ),
        )?;
        Self::push(
            &mut p,
            dev.op("k_a_upd", &[Own, Cst, Cfc, Vol], &[(Ia, &self.low.buf), (Id, &self.flux.buf), (Ig, &self.ctl.buf), (Oa, &f.cells.buf), (Ob, &self.compensated.buf)], &[], &[k, div], nc),
        )?;
        Ok(p)
    }

    /// Make the plans of the sub-steps again when the scheme or the limiter changed.
    fn refresh(&mut self) {
        let key = (self.settings.scheme, self.settings.limiter);
        if key != self.built {
            self.steps = [Vec::new(), Vec::new()];
            self.built = key;
        }
    }

    /// The plans of sub-steps `from..to` (made on first use).
    fn steps_plan(&mut self, dev: &FvDevice, divergent: bool, from: usize, to: usize) -> Result<Plan, String> {
        self.refresh();
        let mode = divergent as usize;
        while self.steps[mode].len() < to {
            let k = self.steps[mode].len() as u32;
            let p = self.sub_step(dev, k, divergent)?;
            self.steps[mode].push(p);
        }
        let mut plan = Plan::new();
        for p in &self.steps[mode][from..to] {
            plan.extend(p);
        }
        Ok(plan)
    }

    /// Make the plans of the first `substeps` sub-steps now (the first step that needs a sub-step's plan makes it
    /// otherwise: every plan is a few small buffers and bind groups, and costs a few buffer writes once).
    pub fn prepare(&mut self, dev: &FvDevice, substeps: usize, divergent: bool) -> Result<(), String> {
        let n = substeps.min(self.settings.max_sub_cycles.max(substeps)).max(1);
        self.steps_plan(dev, divergent, 0, n).map(|_| ())
    }

    /// Write the constants a step of the transport reads from the device's control block: the time step, the
    /// sub-steps asked for (≤ 1: from the Courant number) and whether the flux is divergent
    /// ([`GpuAlpha::advance_divergent`]), with the controls of [`GpuAlpha::settings`]. [`GpuAlpha::advance`] and its
    /// siblings do it themselves; a caller that runs a plan of [`GpuAlpha::plan_advance`] does it before the run.
    pub fn write_control(&self, dt: f64, substeps: usize, divergent: bool) {
        let s = &self.settings;
        let mut c = [0.0; CTL];
        c[0] = dt;
        c[8] = substeps as f64;
        c[9] = s.max_courant;
        c[10] = s.max_sub_cycles as f64;
        c[11] = divergent as u32 as f64;
        self.ctl.upload(&c).expect("the control block has sixteen numbers");
    }

    /// The steps of one transport step on the device, to append to a plan of the caller's (no read-back,
    /// no submission): the Courant numbers, `n_enc` sub-steps (each does nothing when the device finds it needs
    /// fewer), the statistics. Write the constants first ([`GpuAlpha::write_control`]) and read the statistics
    /// with [`GpuAlpha::read_stats`] when needed. If the Courant number asks for more than `n_enc` sub-steps the
    /// rest is not done: [`GpuAlpha::read_stats`] says how many were needed and [`GpuAlpha::plan_substeps`] gives
    /// the missing ones.
    pub fn plan_advance(&mut self, dev: &FvDevice, n_enc: usize, divergent: bool) -> Result<Plan, String> {
        let mut plan = Plan::new();
        plan.extend(&self.begin[divergent as usize]);
        let n = n_enc.clamp(1, self.settings.max_sub_cycles.max(n_enc).max(1));
        plan.extend(&self.steps_plan(dev, divergent, 0, n)?);
        plan.extend(&self.end);
        Ok(plan)
    }

    /// Sub-steps `from..to` and the statistics, to follow a plan of [`GpuAlpha::plan_advance`] that encoded `from`
    /// of the `to` the device needed.
    pub fn plan_substeps(&mut self, dev: &FvDevice, from: usize, to: usize, divergent: bool) -> Result<Plan, String> {
        let mut plan = self.steps_plan(dev, divergent, from, to)?;
        plan.extend(&self.end);
        Ok(plan)
    }

    /// The number of sub-steps of the last step (1 before the first): what the next step expects.
    pub fn last_substeps(&self, divergent: bool) -> usize {
        self.last_n_sub[divergent as usize]
    }

    /// Tell the transport how many sub-steps a step that a caller ran itself (the plans of [`GpuAlpha::plan_advance`]) needed:
    /// [`GpuAlpha::last_substeps`] is what the next one expects.
    pub fn note_substeps(&mut self, divergent: bool, n: usize) {
        self.last_n_sub[divergent as usize] = n.max(1);
    }

    /// Run `plan`, copy the control block, wait, and read it: one submission, one read-back.
    fn run_read(&self, dev: &FvDevice, plan: &Plan) -> Result<Vec<f64>, String> {
        let ctx = &dev.ctx;
        ctx.guarded(|| {
            let mut enc = ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("alpha") });
            dev.encode(&mut enc, &plan.steps);
            enc.copy_buffer_to_buffer(&self.ctl.buf, 0, &self.stage, 0, self.ctl.bytes());
            ctx.submit(enc);
            let bytes = read_staging(ctx, &self.stage, self.ctl.bytes() as usize)?;
            Ok(unpack(self.ctl.prec, &bytes))
        })
    }

    fn stats_of(c: &[f64]) -> AlphaStats {
        AlphaStats { sub_cycles: c[2].round().max(0.0) as usize, courant: c[1], min: c[4], max: c[5], volume: c[6], boundary_outflow: c[7] }
    }

    /// The control block (sixteen numbers, see the head of `alpha.wgsl`): a caller that runs the plans of
    /// [`GpuAlpha::plan_advance`] itself copies it to a staging buffer ([`GpuArray::staging`]) in its own
    /// submission and reads the numbers with [`GpuAlpha::decode_control`].
    pub fn control(&self) -> &GpuArray {
        &self.ctl
    }

    /// The steps that make the largest Courant number of the cells and the one at the free surface (with the flux
    /// and α as they are) in the control block: the numbers [`GpuAlpha::decode_control`] returns. The time step is the
    /// control block's ([`GpuAlpha::write_control`]).
    pub fn plan_courants(&self) -> Plan {
        let mut p = self.q_courant.clone();
        p.extend(&self.q_interface);
        p
    }

    /// The statistics of a step, the largest Courant number of the cells and the one at the free surface from a
    /// copy of the control block: `(statistics, cell Courant number, free-surface Courant number, sub-steps)`. The
    /// two Courant numbers are those of [`GpuAlpha::plan_courants`] when it was part of the plan.
    pub fn decode_control(c: &[f64]) -> (AlphaStats, f64, f64, usize) {
        (Self::stats_of(c), c[SLOT_CO], c[SLOT_ICO], c[2].round().max(1.0) as usize)
    }

    /// The statistics of the last step (reads the control block: one submission, one wait).
    pub fn read_stats(&self, dev: &FvDevice) -> Result<AlphaStats, String> {
        Ok(Self::stats_of(&self.run_read(dev, &Plan::new())?))
    }

    fn run(&mut self, dev: &FvDevice, dt: f64, substeps: usize, divergent: bool) -> Result<AlphaStats, String> {
        self.refresh();
        let mode = divergent as usize;
        let s = self.settings;
        let cap = if divergent || substeps <= 1 { s.max_sub_cycles.max(1) } else { s.max_sub_cycles.max(substeps) };
        // what the host expects: the count it was asked for, else what the last step needed
        let guess = if !divergent && substeps > 1 { substeps } else { self.last_n_sub[mode] + self.extra_substeps };
        let mut n_enc = guess.clamp(1, cap);
        self.write_control(dt, substeps, divergent);
        let mut plan = self.plan_advance(dev, n_enc, divergent)?;
        let mut c = self.run_read(dev, &plan)?;
        // the Courant number asked for more sub-steps than were encoded: the rest, in a further submission
        let n_sub = c[2].round().max(1.0) as usize;
        while n_sub > n_enc {
            plan = self.plan_substeps(dev, n_enc, n_sub, divergent)?;
            c = self.run_read(dev, &plan)?;
            n_enc = n_sub;
        }
        self.last_n_sub[mode] = n_sub;
        Ok(Self::stats_of(&c))
    }

    /// Move α through one flow time step `dt` with the flux: [`crate::vof::alpha::advance`] on the device. The
    /// sub-steps follow the Courant number of the cells ([`AlphaSettings::max_courant`], at most
    /// [`AlphaSettings::max_sub_cycles`]); the mean α flux of the step is [`GpuAlpha::alpha_flux`].
    pub fn advance(&mut self, dev: &FvDevice, dt: f64) -> Result<AlphaStats, String> {
        self.run(dev, dt, 1, false)
    }

    /// [`GpuAlpha::advance`] with a chosen number of sub-steps ([`crate::vof::alpha::advance_substeps`]: `substeps` ≤ 1 is
    /// [`GpuAlpha::advance`], above 1 exactly that many, and more only for a cell above
    /// [`MAX_FORCED_SUBSTEP_COURANT`](crate::vof::alpha::MAX_FORCED_SUBSTEP_COURANT)). The whole sub-cycle is one
    /// submission and one read-back, of the statistics (a second submission only when the Courant number asks for
    /// more sub-steps than `substeps`).
    pub fn advance_substeps(&mut self, dev: &FvDevice, dt: f64, substeps: usize) -> Result<AlphaStats, String> {
        self.run(dev, dt, substeps, false)
    }

    /// [`GpuAlpha::advance`] for a flux that is not divergence free ([`crate::vof::alpha::advance_divergent`]): α moves
    /// by u·∇α; [`GpuAlpha::compensated`] holds the volume α_P (Σ F)_P Δt the compensation put in over the step.
    pub fn advance_divergent(&mut self, dev: &FvDevice, dt: f64) -> Result<AlphaStats, String> {
        self.run(dev, dt, 1, true)
    }

    // ---- Courant numbers -----------------------------------------------------------------------------

    /// The largest cell Courant number Δt Σ_out F / V of the flux: one submission, one read-back
    /// (`cell_courant(..).fold(0.0, f64::max)`).
    pub fn max_courant(&self, dev: &FvDevice, dt: f64) -> Result<f64, String> {
        Ok(self.query(dev, &self.q_courant, dt)?[SLOT_CO])
    }

    /// The Courant numbers of all cells ([`crate::vof::alpha::cell_courant`]), read back.
    pub fn cell_courant(&self, dev: &FvDevice, dt: f64) -> Result<Vec<f64>, String> {
        self.query(dev, &self.q_courant, dt)?;
        self.co_cell.download()
    }

    /// The Courant numbers of all cells, as the device array [`GpuAlpha::courant_array`] (valid until the next call
    /// of a Courant method), not waited for.
    pub fn cell_courant_device(&self, dev: &FvDevice, dt: f64) -> &GpuArray {
        self.write_dt(dt);
        dev.run(&self.q_courant);
        &self.co_cell
    }

    /// The Courant numbers of the last [`GpuAlpha::cell_courant`].
    pub fn courant_array(&self) -> &GpuArray {
        &self.co_cell
    }

    /// The largest Courant number among the cells at the free surface ([`crate::vof::alpha::interface_courant`]): one
    /// submission, one read-back.
    pub fn interface_courant(&self, dev: &FvDevice, dt: f64) -> Result<f64, String> {
        Ok(self.query(dev, &self.q_interface, dt)?[SLOT_ICO])
    }

    /// The cells at the free surface ([`crate::vof::alpha::interface_cells`]), read back.
    pub fn interface_cells(&self, dev: &FvDevice) -> Result<Vec<bool>, String> {
        dev.run(&self.q_near);
        Ok(self.near.download()?.into_iter().map(|x| x > 0.5).collect())
    }

    /// The flags of the cells at the free surface as a device array (1 or 0) after a call of
    /// [`GpuAlpha::interface_cells`].
    pub fn interface_array(&self) -> &GpuArray {
        &self.near
    }

    fn write_dt(&self, dt: f64) {
        self.ctl.ctx.write(&self.ctl.buf, 0, &pack(self.ctl.prec, &[dt]));
    }

    fn query(&self, dev: &FvDevice, plan: &Plan, dt: f64) -> Result<Vec<f64>, String> {
        self.write_dt(dt);
        self.run_read(dev, plan)
    }
}

/// The mixture density and viscosity of the phases from the phase fraction, on the device: the cells' and the
/// faces' arrays a momentum equation reads ([`Phases::rho`], [`Phases::mu`], and the mass flux
/// ρ_air φ + (ρ_water − ρ_air) ⟨α φ⟩ of the CPU's step).
pub struct GpuMixture {
    pub phases: Phases,
    /// ρ of every cell.
    pub rho: GpuArray,
    /// μ of every cell (with the eddy viscosity: μ + ρ ν_t).
    pub mu: GpuArray,
    /// ρ of every face: the cells' values interpolated on inner faces, the mixture of the boundary value of α on
    /// boundary faces.
    pub rho_face: GpuArray,
    /// μ of every face: the CPU's `mu_f` of the momentum step (the interpolated cells' viscosity, the boundary
    /// value's mixture on the boundary faces).
    pub mu_face: GpuArray,
    /// The mass flux ρ_air F + Δρ ⟨α F⟩ of every face, when made with [`GpuMixture::with_mass_flux`].
    pub rho_flux: Option<GpuArray>,
    cells: Plan,
    faces: Plan,
    mass: Plan,
}

impl GpuMixture {
    /// The mixture of `alpha` (cell values and boundary values), with the eddy viscosity `nut` of the cells if
    /// given (μ of the cells is then μ(α) + ρ ν_t, as the momentum step has it).
    pub fn new(dev: &FvDevice, alpha: &GpuField, phases: Phases, nut: Option<&GpuArray>) -> Result<GpuMixture, String> {
        let rho = dev.cell_scalar("mixture-rho")?;
        let mu = dev.cell_scalar("mixture-mu")?;
        let rho_face = dev.face_scalar("mixture-rho-face")?;
        let mu_face = dev.face_scalar("mixture-mu-face")?;
        let sc = [phases.rho_water, phases.rho_air, phases.mu_water, phases.mu_air];
        let mut cells = Plan::new();
        let nut_buf = nut.map(|a| &a.buf).unwrap_or(&alpha.cells.buf);
        GpuAlpha::push(&mut cells, dev.op("k_a_mix_cells", &[], &[(Ia, &alpha.cells.buf), (Ib, nut_buf), (Oa, &rho.buf), (Ob, &mu.buf)], &sc, &[nut.is_some() as u32], dev.n_cells()))?;
        let mut faces = Plan::new();
        GpuAlpha::push(
            &mut faces,
            dev.op("k_a_mix_faces", &[Own, Nbr, Wt], &[(Ia, &rho.buf), (Ib, &alpha.boundary.buf), (Ic, &mu.buf), (Oa, &rho_face.buf), (Ob, &mu_face.buf)], &sc, &[], dev.n_faces()),
        )?;
        Ok(GpuMixture { phases, rho, mu, rho_face, mu_face, rho_flux: None, cells, faces, mass: Plan::new() })
    }

    /// Also make the mass flux ρ_air F + (ρ_water − ρ_air) F_α of every face from the volume flux `flux` and the α
    /// flux (`GpuAlpha::alpha_flux`) of the step.
    pub fn with_mass_flux(mut self, dev: &FvDevice, flux: &GpuArray, alpha_flux: &GpuArray) -> Result<GpuMixture, String> {
        let out = dev.face_scalar("mixture-mass-flux")?;
        let sc = [self.phases.rho_water, self.phases.rho_air];
        GpuAlpha::push(&mut self.mass, dev.op("k_a_rho_flux", &[], &[(Ia, &flux.buf), (Ib, &alpha_flux.buf), (Oa, &out.buf)], &sc, &[], dev.n_faces()))?;
        self.rho_flux = Some(out);
        Ok(self)
    }

    /// Only the cells' steps (ρ and μ of every cell from α), for a caller that has to update the boundary values of α
    /// before the faces' arrays are made.
    pub fn plan_cells(&self) -> Plan {
        self.cells.clone()
    }

    /// Only the faces' steps (ρ and μ of every face from the cells' values and the boundary values of α).
    pub fn plan_faces(&self) -> Plan {
        self.faces.clone()
    }

    /// Only the mass flux step (empty without [`GpuMixture::with_mass_flux`]).
    pub fn plan_mass(&self) -> Plan {
        self.mass.clone()
    }

    /// The steps that update the cells' and the faces' arrays (and the mass flux) from the current α, to append to a
    /// plan of the caller's.
    pub fn plan(&self) -> Plan {
        let mut p = Plan::new();
        p.extend(&self.cells);
        p.extend(&self.faces);
        p.extend(&self.mass);
        p
    }

    /// Update the arrays now (one submission, not waited for).
    pub fn update(&self, dev: &FvDevice) {
        dev.run(&self.plan());
    }
}
