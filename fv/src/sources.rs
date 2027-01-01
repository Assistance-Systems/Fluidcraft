// SPDX-License-Identifier: AGPL-3.0-or-later
//! Momentum sources: forces per unit mass that act on the flow inside cells, added to the
//! momentum equations of [`crate::simple::Simple`] before under-relaxation. Physics zones use
//! them (porous media and nets, propeller disks, rotating frames, fans), and so can any other
//! model that pushes on the fluid.
//!
//! A source gives, for each velocity component `i` and each cell, an explicit part `su` (m/s²)
//! and an implicit part `sp` ≥ 0 (1/s) of the force per unit mass
//!
//! ```text
//! f_i = su − sp · u_i
//! ```
//!
//! The implicit part goes on the matrix diagonal (`sp · V`), which keeps the equations
//! diagonally dominant however strong a resistance is; the explicit part goes on the right-hand
//! side (`su · V`). Both are computed once per outer iteration, from the velocities at its
//! start.
//!
//! A body that stands in the flow and only holds it back (porous media, nets, plants, what has not melted yet) says so
//! ([`MomentumSource::resists`]). Its force goes by the flow through the faces and reaches the cells through these, as the
//! pressure it takes from the flow does.
//!
//! The pressure–velocity coupling (SIMPLEC) takes one `1/a` for all components, from the largest
//! of their diagonals, and what a component has less of goes to the right-hand side with its
//! latest velocity. The solution is the same, but it takes more iterations. So give all components
//! of a cell the same `sp` where you can: an anisotropic resistance can put its smallest
//! coefficient in `sp` and the rest, explicitly, in `su`.
//!
//! A rotating reference frame (MRF) also changes the flux that carries momentum and scalars
//! (the flux relative to the frame); [`MomentumSource::frame_flux`] gives the frame's own flux
//! through the faces, which the solver subtracts like a moving mesh's flux. The flux that
//! continuity and the pressure equation see stays the absolute one.

use crate::field::ScalarField;
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::setup::ZoneShape;

/// What a source can read about the flow when it is evaluated.
pub struct SourceContext<'a> {
    pub mesh: &'a FvMesh,
    /// Cell velocities at the start of the outer iteration.
    pub u: &'a [ScalarField; 3],
    /// Volume flux through every face, positive out of the owner (absolute, not relative to
    /// any frame).
    pub flux: &'a [f64],
    /// Kinematic laminar viscosity (m²/s).
    pub nu: f64,
    /// Time step and time at the end of the step, `None` for steady runs.
    pub time: Option<(f64, f64)>,
}

/// A force that changes evenly from cell to cell and ends at the edge of those that it covers, per unit mass ([`MomentumSource::balanced_force`]).
pub struct Balanced {
    /// In the cells, zero in those that it does not cover.
    pub cells: Vec<V3>,
    /// On the faces of the boundary, zero beside those cells too.
    pub boundary: Vec<V3>,
    /// The cells that it covers.
    pub covers: Vec<bool>,
}

/// A force on the flow inside some cells. See the module documentation for the sign
/// conventions.
pub trait MomentumSource: Send + Sync {
    /// Name for logs and reports (usually the zone's name).
    fn name(&self) -> &str;

    /// Called once per outer iteration, before the momentum equations are assembled: update
    /// anything that depends on the flow (a disk's inflow velocity, a fan's operating point).
    fn prepare(&mut self, _ctx: &SourceContext) {}

    /// Add this source's force on velocity component `i` (0 = x) to `su` (explicit, m/s²) and
    /// `sp` (implicit, ≥ 0, 1/s), one entry per cell. Only touch the cells the source covers.
    fn add(&self, ctx: &SourceContext, i: usize, su: &mut [f64], sp: &mut [f64]);

    /// Write what the next [`MomentumSource::prepare`] goes on from besides the flow (the thrust a propeller disk gave
    /// last, the gradient a periodic channel is driven with) for a restart file, under names that start with `key`.
    /// Nothing by default.
    fn save(&self, _w: &mut Writer, _key: &str) {}

    /// Read what [`MomentumSource::save`] wrote (a file without it leaves the source as it was built).
    fn load(&mut self, _r: &Reader, _key: &str) -> Result<(), CheckpointError> {
        Ok(())
    }

    /// The volume flux of a moving reference frame through every face (Ω × r · S, positive out
    /// of the owner), zero on faces outside the frame; `None` for sources that move no frame.
    fn frame_flux(&self, _mesh: &FvMesh) -> Option<Vec<f64>> {
        None
    }

    /// Thrust (N per unit density, m⁴/s²), torque or other figures to report after a run, as
    /// (label, value, unit). Empty by default.
    fn report(&self, _ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        Vec::new()
    }

    /// How strongly an iteration has to hold the fluid back in some cells, 1/s, for what this force makes of a disturbance there to die out: as a time step
    /// of one over it would. None by default.
    ///
    /// A force that hangs on the velocity in the cell is explicit where it couples the components, and a steady run goes a long way in one iteration.
    fn inertia(&self) -> Option<(&[usize], f64)> {
        None
    }

    /// The part of the force that the pressure stands against, where the source has one that turns the fluid round (a rotating frame's, whose centrifugal
    /// part holds up ½ρΩ²r²). None by default. It is in what [`MomentumSource::add`] gives as well.
    ///
    /// The solver takes it to the faces as what it asks of the pressure, like [`MomentumSource::face_force`]: put in the cells alone, a strong force that the
    /// pressure balances drives a false flow wherever the momentum coefficients or the cells vary, next to walls above all (Mencinger and Žun 2007,
    /// J. Comput. Phys. 221, 524–538). But this one changes evenly from cell to cell, so the pressure rises over the way between two of them by the
    /// mean of what both have, and not by what each has up to the face. The cells keep the force that they have.
    fn balanced_force(&self, _ctx: &SourceContext) -> Option<Balanced> {
        None
    }

    /// A force that acts through the faces, given in the cells: per unit volume over the reference
    /// density (per unit mass where the density is constant). Add its values to `cells` and
    /// return true; the default has none. It must not be in what [`MomentumSource::add`] gives.
    ///
    /// The solver takes it as what it asks of the pressure, the rise along the way over every face, each cell's force over
    /// its own part of the line between two centres. It reaches the cells and the faces through the pressure's own operators
    /// (`simple/ways.rs`), so the two cancel in a balanced flow on any mesh. A force with a jump (the edge of a packed bed of
    /// particles) taken cell by cell instead does not match that gradient, and the velocities of
    /// the cells around the jump drift far from the flow through the faces (the balanced-force
    /// idea of Francois et al. 2006, J. Comput. Phys. 213, 141–173).
    fn face_force(&self, _ctx: &SourceContext, _cells: &mut [V3]) -> bool {
        false
    }

    /// Whether this is a body that stands in the flow and only holds it back: a filter, a net, plants. False by default.
    ///
    /// The solver then takes its force through the faces, as it does the pressure that the body takes from the flow, and by the flow
    /// through the faces (`simple/resistance.rs`): [`MomentumSource::add`] is asked with the velocities that the fluxes make in the cells.
    /// Taken cell by cell instead, a strong resistance sends the velocities of the cells at the body's edge astray.
    fn resists(&self) -> bool {
        false
    }

    /// For a body that [`MomentumSource::resists`]: add to `cells` how its force changes with the velocity, −R, as the numbers xx, yy, zz, xy,
    /// xz and yz of R (1/s). By default the implicit part of [`MomentumSource::add`], the same in all directions.
    fn resistance(&self, ctx: &SourceContext, cells: &mut [[f64; 6]]) {
        let (mut su, mut sp) = (vec![0.0; cells.len()], vec![0.0; cells.len()]);
        self.add(ctx, 0, &mut su, &mut sp);
        for (r, sp) in cells.iter_mut().zip(&sp) {
            (0..3).for_each(|k| r[k] += sp);
        }
    }

    /// Warnings for the run's output window, in plain words with what to do: what was found
    /// when the source was built (a zone with too few cells, a boundary too close) and at its
    /// latest evaluation (an operating point beyond its curve). Empty by default.
    fn warnings(&self) -> Vec<String> {
        Vec::new()
    }

    /// The name of the field its force shows as in scenes ("Propeller force"), as force per
    /// unit volume (N/m³); None (the default) for a source without one.
    fn force_field(&self) -> Option<&'static str> {
        None
    }

    /// The force per unit mass (m/s²) this source adds in every cell when it is the same in all of them, does not
    /// depend on the flow or on time, and has no implicit part: a fixed pressure gradient along a periodic channel
    /// ([`crate::periodic::FlowDriver`] with [`crate::periodic::DriveTarget::Gradient`]). `None` (the default) for
    /// every other source, including a driver that holds a bulk velocity or a flow (its gradient follows the flow
    /// every iteration). The GPU solver takes the sources that give a value as the uniform body force they are and
    /// refuses the others ([`crate::simple::Simple::gpu_blockers`]).
    fn uniform_force(&self) -> Option<V3> {
        None
    }

    /// The longest time step the source allows (s), when it limits it (an actuator line's tips
    /// move at most a cell per step), for runs whose time step is left to FluidCraft. None by
    /// default.
    fn max_dt(&self) -> Option<f64> {
        None
    }

    /// Lines of a table for the run's output when it ends, after the [`MomentumSource::report`]
    /// figures (a rotor's loading along its blades). Empty by default.
    fn table(&self) -> Vec<String> {
        Vec::new()
    }
}

/// The force per unit volume (N/m³, three components per cell) of the sources that show
/// theirs ([`MomentumSource::force_field`]), by field name, for fluid of density `rho`: ρ (su −
/// sp·u) as their last evaluation gives it.
pub fn force_fields(sources: &[Box<dyn MomentumSource>], ctx: &SourceContext, rho: f64) -> Vec<(&'static str, Vec<f64>)> {
    let n = ctx.mesh.n_cells();
    let mut out: Vec<(&'static str, Vec<f64>)> = Vec::new();
    for s in sources {
        let Some(name) = s.force_field() else { continue };
        let k = match out.iter().position(|(m, _)| *m == name) {
            Some(k) => k,
            None => {
                out.push((name, vec![0.0; 3 * n]));
                out.len() - 1
            }
        };
        for i in 0..3 {
            let (mut su, mut sp) = (vec![0.0; n], vec![0.0; n]);
            s.add(ctx, i, &mut su, &mut sp);
            for (c, f) in out[k].1.as_chunks_mut::<3>().0.iter_mut().enumerate() {
                f[i] += rho * (su[c] - sp[c] * ctx.u[i].cells[c]);
            }
        }
    }
    out
}

/// The cells whose centres lie inside `shape`.
pub fn cells_in(m: &FvMesh, shape: &ZoneShape) -> Vec<usize> {
    m.mesh
        .cell_centres()
        .iter()
        .enumerate()
        .filter(|(_, c)| shape.contains(**c))
        .map(|(i, _)| i)
        .collect()
}

/// The explicit and implicit parts of `sources` for each velocity component, or `None`
/// when there are no sources. Without those of the bodies that hold the flow back ([`MomentumSource::resists`]).
pub(crate) fn evaluate(sources: &[Box<dyn MomentumSource>], ctx: &SourceContext) -> Option<[(Vec<f64>, Vec<f64>); 3]> {
    if sources.is_empty() {
        return None;
    }
    let n = ctx.mesh.n_cells();
    Some([0, 1, 2].map(|i| {
        let (mut su, mut sp) = (vec![0.0; n], vec![0.0; n]);
        for s in sources.iter().filter(|s| !s.resists()) {
            s.add(ctx, i, &mut su, &mut sp);
        }
        (su, sp)
    }))
}

/// The summed cell values of the `sources`' forces that act through the faces, or `None` when
/// none has one; see [`MomentumSource::face_force`].
pub(crate) fn face_force(sources: &[Box<dyn MomentumSource>], ctx: &SourceContext) -> Option<Vec<V3>> {
    let mut cells = vec![[0.0; 3]; ctx.mesh.n_cells()];
    let mut any = false;
    for s in sources {
        any |= s.face_force(ctx, &mut cells);
    }
    any.then_some(cells)
}

/// The summed frame fluxes of `sources`, or `None` when none moves a frame.
pub(crate) fn frame_flux(sources: &[Box<dyn MomentumSource>], m: &FvMesh) -> Option<Vec<f64>> {
    let mut total: Option<Vec<f64>> = None;
    for f in sources.iter().filter_map(|s| s.frame_flux(m)) {
        match &mut total {
            Some(t) => t.iter_mut().zip(&f).for_each(|(a, b)| *a += b),
            None => total = Some(f),
        }
    }
    total
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simple::{FlowBc, Settings, Simple};
    use crate::density::{Gas, Law, Temperature, VariableDensity, ViscosityLaw};
    use fluidcraft_case::species::library_gas;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use fluidcraft_mesh::PatchKind;

    /// A linear (Darcy) resistance `k` on the cells of `cells`.
    struct Darcy {
        k: f64,
        cells: Vec<usize>,
    }

    impl MomentumSource for Darcy {
        fn name(&self) -> &str {
            "darcy"
        }
        fn resists(&self) -> bool {
            true
        }
        fn add(&self, _ctx: &SourceContext, _i: usize, _su: &mut [f64], sp: &mut [f64]) {
            for &c in &self.cells {
                sp[c] += self.k;
            }
        }
    }

    #[test]
    fn a_resistance_zone_takes_its_pressure_drop() {
        // plug flow at u = 1 through a channel with slip walls; a resistance k = 10 1/s over
        // 0.25 < x < 0.75 takes Δp = k u L = 5 m²/s² (kinematic pressure)
        let mesh = BlockMesh::new_2d(40, 2, [0.0, 0.0], [1.0, 0.1], 0.1)
            .shape(CellShape::Hex)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Symmetry)
            .side(3, "top", PatchKind::Symmetry)
            .build()
            .unwrap();
        let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1e-2, ..Default::default() }).unwrap();
        s.set_velocity(|_| [1.0, 0.0, 0.0]);
        let zone = ZoneShape::Box { min: [0.25, -1.0, -1.0], max: [0.75, 1.0, 1.0] };
        let cells = cells_in(&s.m, &zone);
        assert_eq!(cells.len(), 40);
        s.add_momentum_source(Box::new(Darcy { k: 10.0, cells }));
        for _ in 0..300 {
            s.iterate();
        }
        let cc = s.m.mesh.cell_centres().to_vec();
        for (c, x) in cc.iter().map(|p| p[0]).enumerate() {
            assert!((s.u[0].cells[c] - 1.0).abs() < 1e-6, "u({x}) = {}", s.u[0].cells[c]);
            // up to the zone's side, which is a side of the cells too
            let left = (0.75 - x).clamp(0.0, 0.5);
            assert!((s.p.cells[c] - 10.0 * left).abs() < 1e-5, "p({x}) = {}", s.p.cells[c]);
        }
    }

    /// A packed bed's drag as particles give it: −k u in its cells, explicit.
    struct BedDrag {
        k: f64,
        cells: Vec<usize>,
    }

    impl MomentumSource for BedDrag {
        fn name(&self) -> &str {
            "bed"
        }
        fn add(&self, _ctx: &SourceContext, _i: usize, _su: &mut [f64], _sp: &mut [f64]) {}
        fn face_force(&self, ctx: &SourceContext, out: &mut [V3]) -> bool {
            for &c in &self.cells {
                (0..3).for_each(|i| out[c][i] -= self.k * ctx.u[i].cells[c]);
            }
            true
        }
    }

    /// Plug flow at 1 cm/s through a channel with slip walls and a drag k = 500 1/s in the cells
    /// below x = 42 mm, which starts at the inlet and ends inside the channel. Continuity gives
    /// u in every cell, and the inlet face's pressure is k u times the length of the bed's cells.
    /// `grading` stretches the cells along the channel; `variable_density` runs the solver's
    /// variable-density path (a gas at one temperature, under gravity across the channel), whose
    /// pressure gradient is rebuilt from the faces.
    fn bed_in_a_channel(grading: f64, variable_density: bool) {
        let (u, k, nu, side) = (0.01, 500.0, 1e-5, 0.02);
        let mesh = BlockMesh::new_2d(20, 1, [0.0, 0.0], [0.12, side], side)
            .grading([grading, 1.0, 1.0])
            .shape(CellShape::Hex)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Symmetry)
            .side(3, "top", PatchKind::Symmetry)
            .build()
            .unwrap();
        let bcs = [("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0))];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, ..Default::default() }).unwrap();
        s.set_velocity(move |_| [u, 0.0, 0.0]);
        if variable_density {
            let air = library_gas("air").unwrap().properties;
            let law = Law::IdealGas { pressure: 101_325.0, temperature: Temperature::Constant(293.15), gases: vec![Gas { scalar: None, props: air }] };
            let rho = law.state(ViscosityLaw::Constant(0.0), |_| 0.0).0;
            let d = VariableDensity::new(&s.m, law, ViscosityLaw::Constant(nu * rho), rho, Some([0.0, -9.81, 0.0]));
            s.enable_variable_density(d).unwrap();
        }
        s.start_transient(1e-3, crate::ops::TimeScheme::Euler);
        let cells = cells_in(&s.m, &ZoneShape::Box { min: [0.0, -1.0, -1.0], max: [0.042, 1.0, 1.0] });
        assert!(cells.len() > 2 && cells.len() < 18, "{}", cells.len());
        let length: f64 = cells.iter().map(|&c| s.m.mesh.cell_volumes()[c]).sum::<f64>() / (side * side);
        s.add_momentum_source(Box::new(BedDrag { k, cells }));
        for _ in 0..100 {
            s.step(3, 1e-9);
        }
        let ratios: Vec<String> = s.u[0].cells.iter().map(|v| format!("{:.2}", v / u)).collect();
        let worst = s.u[0].cells.iter().map(|v| (v / u - 1.0).abs()).fold(0.0, f64::max);
        assert!(worst < 0.01, "cell velocity over u: {}", ratios.join(", "));
        let patch = s.m.mesh.patch("inlet").unwrap().clone();
        for f in patch.faces() {
            let p = s.p.boundary[f - s.m.n_internal()] / (k * u * length);
            assert!((p - 1.0).abs() < 1e-3, "inlet pressure over the drag: {p}");
        }
    }

    #[test]
    fn a_bed_of_explicit_drag_keeps_the_superficial_velocity_in_every_cell() {
        bed_in_a_channel(1.0, false);
    }

    #[test]
    fn a_bed_of_explicit_drag_on_stretched_cells_takes_its_pressure_drop() {
        bed_in_a_channel(10.0, false);
    }

    #[test]
    fn a_bed_of_explicit_drag_keeps_the_superficial_velocity_with_variable_density() {
        bed_in_a_channel(1.0, true);
    }

    #[test]
    fn cells_in_a_zone_are_found_by_their_centres() {
        let m = FvMesh::new(BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).build().unwrap());
        let lower = ZoneShape::Box { min: [0.0; 3], max: [1.0, 1.0, 0.5] };
        assert_eq!(cells_in(&m, &lower).len(), 32);
        // the four central columns: centres at 0.375 and 0.625 in x and y, 0.177 off the axis
        let rod = ZoneShape::Cylinder { centre: [0.5, 0.5, 0.5], axis: [0.0, 0.0, 1.0], radius: 0.3, length: 2.0 };
        assert_eq!(cells_in(&m, &rod).len(), 16);
    }
}
