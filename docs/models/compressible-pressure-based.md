<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# An ideal gas in the pressure-based solver

The pressure-based finite-volume solver can let a gas compress. Set the physics' **Density** to
*Ideal gas (compressible)* and the density follows the absolute pressure and the temperature,
the energy equation carries the heat of the pressure work and of friction, and the pressure
equation takes the density's response to the pressure. It runs flow from Mach 0 up to about 0.8
(the speed over the speed of sound): subsonic flow of ducts, nozzles, plates, cylinders and
bodies, with the heat and the sound of a gas, for steady and for transient runs. It does **not**
capture shock waves: for those use the
[density-based solver](../user-guide.md#supersonic-flow). With a constant density (the default)
nothing changes. The lattice Boltzmann solver's own fluid has one density. What is lighter gets
its lift, and with an ideal gas its own inertia ([Smoke, gas and heat](lattice-gas.md)).

## When to use it

| You have | Pick | Why |
|---|---|---|
| air below Mach 0.3 (about 100 m/s) | constant density | the density changes by under 5 %; this is faster and has no heat to solve |
| air at Mach 0.3 to 0.7, forces, pressure drop or heating that the density changes matter to | **ideal gas, pressure-based** | the density changes by M²/2 along the flow (10 % at Mach 0.44); the advisor offers this as a fix |
| the heat of a fast flow: friction heating in a narrow gap, recovery temperature on a wall, a heated or cooled duct | **ideal gas, pressure-based** | the energy equation has the pressure work and the viscous heating |
| sound in a closed volume (a tube, a cavity), at a low Mach number | **ideal gas, pressure-based, in time** | the pressure waves are in the equations; a steady run gets none |
| Mach 0.7 and more, a body that gets a pocket of supersonic flow, any supersonic flow | density-based solver | shock waves: the advisor warns from Mach 0.7 and its fix switches solver |

## What you set

1. **Density: Ideal gas** in the physics panel (or `physics.set` with `equation_of_state: {"type": "ideal_gas"}`).
   It brings the energy equation with it, switched on at 288.15 K; the gas is air (molar mass
   0.028 964 7 kg/mol, γ from the material's c_p, viscosity from the material's law, Sutherland's
   law for air), and every pressure of the case (boundaries, initial pressure, the Pressure
   field) is relative to the **reference pressure** (101 325 Pa unless you change it).
2. A **velocity inlet** with the gas's speed. Its temperature is the physics' starting
   temperature unless the boundary sets its own thermal condition.
3. A **pressure outlet**, in gauge pressure from the reference pressure.
4. Walls as for heat: adiabatic (the default), a temperature, a heat flux or a convection
   condition. A wall holds the gas, and its viscosity is the gas's at the wall's temperature.
5. Laminar flow or **k-ω SST** with the mesh resolved to the wall (first cell at y⁺ of about 1).
   The model carries k and ω without the density, and takes the gas's molecular viscosity cell by
   cell; on the flat plate that costs less than half a per cent of the friction up to Mach 0.8
   (see below).

A steady run uses SIMPLEC with the same momentum under-relaxation as any other flow, 0.6, and the
density's response to the pressure has the pseudo-time step of the velocity. What comes in through an
inlet follows the pressure there slowly, 5 % of the way in each iteration: an inlet gives the velocity, so
it lets in more mass where the pressure is high, and in iterations that are no steps in time that feeds
the sound waves of the run until they swing for ever. When the run has come to rest the inlet's density
is the one at the pressure there. The steady gas settles at Mach 0.8, on meshes of boxes, prisms,
tetrahedra and polyhedra. A run in time needs no pressure level (a closed volume keeps the mass it has).

Scenes and reports get **Density**, **Absolute pressure**, **Mach number**, **Total temperature**,
**Total pressure**, **Absolute total pressure** and **Viscosity**. The total pressure is measured from
the reference pressure, as the pressure is; the absolute one is measured from vacuum. A report on a
boundary takes them on its faces, and its mass flow is the one the solver carries through them. A
restart file carries the pressure and the temperature, and the density follows.

## What it refuses

A feature that needs a density of its own is refused with the reason and a one-click way out (set
the density constant, or switch the feature off, or pick the density-based solver):
gravity, thermal radiation, passive scalars, gas mixtures and species, fires, the mixture,
Eulerian and free-surface models, films, evaporation, particles, cavitation, surface tension,
waves, solar load, ventilation, broadband noise, non-Newtonian materials, conducting solids,
physics zones, periodic pairs and mesh interfaces, injectors, the turbulence models other than
laminar and k-ω SST, curvature correction, QCR and Kato–Launder. The boundaries it does not take
yet: flow-rate (mass and volume) inlets, total-pressure inlets, the free-stream (far-field)
condition, outflow and a target mass flow. Use a velocity inlet and a pressure outlet.

## The model

For the kinematic pressure p (the gauge pressure over a reference density ρ_ref = P_ref/(R T_start)):

```text
density     ρ/ρ_ref = (P_ref + ρ_ref p) / (ρ_ref R T)             ψ = ∂(ρ/ρ_ref)/∂p = 1/(R T)
mass        ∂ρ/∂t + ∇·(ρ u) = 0                                   (pressure equation: ψ ∂p/∂t terms and ψ u·∇p convection)
momentum    ∂(ρu)/∂t + ∇·(ρ u u) = −∇P + ∇·(μ [∇u + ∇uᵀ − ⅔ (∇·u) I])
energy      ρ c_p DT/Dt = ∇·(k ∇T) + Dp/Dt + Φ,   Φ = μ_eff (2 S:S − ⅔ (∇·u)²),   k = μ(T) c_p / Pr
```

* The pressure equation is the SIMPLEC pressure correction with the mass flux's change with the
  pressure added (a convection part and a transient part), so it is no longer symmetric; it is
  solved with BiCGStab.
* The dilatation ∇·u in the viscous stress is taken from the cell's volume fluxes, not from the
  trace of the velocity gradients, so that a gas that does not compress has none of it on any mesh.
* The energy equation is the enthalpy form of a calorically perfect gas: exact for smooth flow
  and **not conservative across a shock**; that is why shocks are not captured.
* The conduction is the laminar viscosity's law over a constant Prandtl number (0.71 for air, or
  the material's), plus ρ ν_t/Pr_t of the turbulence model (Pr_t 0.9).
* The friction heats with the effective viscosity μ_eff = μ + μ_t: the work of the Reynolds
  stress that the eddy viscosity stands for heats the gas as the work of the molecular stress
  does. With the molecular viscosity alone a turbulent boundary layer recovers half the
  temperature rise of the friction.

## What it is checked against

The tests in `fv/tests/compressible_pb.rs`, `fv/tests/compressible_pb_sst.rs` and
`fv/tests/compressible_case.rs` run these; the references, the numbers and the status of each are
in the six validation cases `fv-gas-*` and in [VALIDATION.md](../../VALIDATION.md#compressible-flow-the-pressure-based-solver-ideal-gas-mach-0-to-08).

* **Rest:** a gas at rest stays at rest, the velocity at 5·10⁻¹⁴.
* **Rayleigh flow** (a frictionless duct with heat added, an exact solution of the conservation
  laws): the speed along the duct, as the rms error over the inlet speed, is 2.0·10⁻³, 7.2·10⁻⁴
  and 2.6·10⁻⁴ with 20, 40 and 80 cells at Mach 0.29, and 4.0·10⁻³, 1.6·10⁻³ and 6.6·10⁻⁴ when
  the heat takes the flow from Mach 0.58 to 0.8: the error falls by 2.1 to 2.8 for each doubling
  of the cells (the cells at the inlet and the outlet take first-order boundary values).
* **Sound:** the first standing mode of a closed tube has the period 2L/c to 0.13 %, and a sound
  mode of a viscous, heat-conducting gas decays at the Stokes–Kirchhoff rate to 0.03 % (without
  the dilatation's share of the viscous stress it would be 18 % low, without conduction 30 %).
* **Couette flow with friction heating** (a plate moving at 300 m/s over a fixed one): the
  temperature profile is within 5·10⁻⁴ of the rise, the speed within 2·10⁻⁷, the wall shear
  within 1·10⁻⁵.
* **A converging nozzle** (inlet Mach 0.3, the flow leaving at Mach 0.8, a boundary layer on the
  wall) against the area–Mach relation of isentropic flow in the core of the flow: at 40×16 cells
  the Mach number is within 1.8 %, the static temperature within 1.5 K and the total pressure
  within 2.7 % of the pressure drop; at 80×24 cells 0.42 %, 0.53 K and 1.2 %. Set up through the
  case layer the same nozzle gives 1.6 %, 1.5 K and 2.5 % at 40×16.
* **A laminar flat plate** (adiabatic, Sutherland's viscosity, Pr 0.71, Re 10⁵) against the
  compressible similarity solution: the friction is 1.60 % above it at Mach 0.05 (what the
  Navier–Stokes equations on this mesh add at this Reynolds number and leading edge), 1.65 % at
  Mach 0.5 and 1.48 % at 0.8, so the fall of the friction with the Mach number follows the
  solution's 0.35 % and 1.1 %. The wall's temperature falls 5 % short of the friction heating on
  the test mesh (110×56 cells) and 3 % on twice the cells in each direction.
* **Low Mach number against the incompressible solver:** the DFG cylinder 2D-1 at Mach 10⁻³ has
  the drag and the pressure drop of the incompressible solver to 1·10⁻⁶, which are Schäfer &
  Turek's published values (C_D 5.5795, Δp 0.11752) to 0.5 % on this mesh; the lid-driven cavity at
  Re 100 with isothermal walls agrees to 2.6·10⁻⁷.
* **The vortex street behind the DFG cylinder** (Re 100, a transient run with a real mean flow):
  at Mach 0.004 the peak drag, the peak lift and the Strouhal number are the incompressible
  solver's to 3·10⁻⁵ (7 periods). At Mach 0.06 and 0.2 the forces rise by the compressibility,
  the drag by 0.9 and 12.3 % and the lift by 1.6 and 19.7 %, as the square of the Mach number
  (14.2 and 12.0 times the first rise for 12.25; the drag also has a part that goes as the fourth
  power), and the Strouhal number moves by 0.1 and 1.2 %.
* **k-ω SST with the gas, a turbulent flat plate** (the Turbulence Modeling Resource's layout
  and free stream, 5 million per metre, adiabatic, 76 × 80 cells, first cell at y⁺ about 1): at
  Mach 0.2 the friction at x = 0.97 is 1.0 % below the Resource's value, and between Re_θ 5000 and
  12 000 the model is 2.7 % below van Driest II's correlation at Mach 0.2, 2.8 % at 0.5 and 3.1 %
  at 0.8: the fall of the friction with the Mach number follows the correlation to 0.4 points
  (the density-based solver is 2.4 % below it at Mach 2). The wall's temperature rise is 98 % of
  the recovery factor 0.89's. That is the cost of carrying k and ω without the density.

**Not checked yet:** a body at Mach 0.8 (the cylinder runs to Mach 0.2), separated or
transitional turbulent flow with the gas.

## On the GPU

A gas case runs on the GPU when the run asks for it and the case is one the device has: one ideal
gas with a constant, Sutherland or power-law viscosity, steady or transient (Euler or BDF2),
laminar or with k-ω SST with any of its wall treatments (low y⁺, all y⁺ and wall functions; the
temperature's law of the wall is Kader's, as on the CPU), with the temperature given as a value or
a zero gradient on every patch. The
device repeats the CPU's iteration step for step: the density from the pressure and the
temperature, the mass flux in the momentum, the dilatation stress, the pressure equation with the
compressibility flux, the energy equation with the pressure work and the viscous heating, and the
density update. The pressure equation of a gas is not symmetric, so it is solved by BiCGStab
(the multigrid-preconditioned CG of the incompressible flow needs a symmetric matrix). The
temperature's equation is solved by BiCGStab too, and where that does not report convergence (the
matrix of a long duct is nearly triangular, and BiCGStab with the preconditioner the device has
can lose the thread on it) the solve is made again from where it started by Jacobi sweeps, which
lower the true residual at every sweep, and the next 25 solves go by sweeps before BiCGStab is
tried again. A run can go from the device to the CPU and back at any step (a saved run, a failed step).

What the device does not have is named when the run asks for it, and the run goes on the CPU
with the reason: more than one species, other viscosity laws, gravity, a mass source, transported
scalars besides the temperature, turbulence models other than k-ω SST, rough walls, a given heat
flux, a convective heat transfer or a backflow temperature.

It agrees with the CPU on a software Vulkan device (every linear solve of both sides taken to the
same tight tolerance, 23 tests): in 64-bit numbers the fields agree to 1·10⁻¹¹ or better for a
nozzle from Mach 0.3 to 0.8 with a boundary layer, Sutherland's law and the power law, the density's
relaxation, a channel with crushed wall layers, a duct of leaning cells, a duct from rest and a closed
tube's sound wave, to 1.5·10⁻¹⁰ for the first iterations of a heated duct and for Couette flow with
friction heating, and to 7·10⁻¹³ for the turbulent nozzle (steady and in time, with a heated wall; k, ω
and the eddy viscosity to 7·10⁻¹¹). The temperature's law of the wall (all y⁺ and wall functions, on a
mesh with a first-cell y⁺ of 600 and on one with 0.7 to 8) agrees to 6·10⁻¹². A whole laminar case
through the run engine gives the CPU's fields to 1·10⁻¹³; a turbulent one agrees to the tolerance
of the k and ω solves (3·10⁻³), which the two sides set apart. In 32-bit numbers the fields agree
to 2·10⁻⁴ (turbulent nozzle) and 4·10⁻⁴ (the laminar cases), to 8·10⁻⁴ for the wall law on the
mesh stretched a thousand to one, and the sound wave only to 2·10⁻³: **use 64-bit numbers for
acoustics.**

**Speed.** On an RTX 4070 Ti (Vulkan over Direct3D 12) against the CPU's 32 threads, a heated duct
with the production linear solves, in milliseconds per iteration (or per BDF2 step of four outer
iterations; other programs were running on the CPU, one to three cores):

| duct | cells | CPU | GPU 64-bit | GPU 32-bit |
|---|---|---|---|---|
| laminar, steady | 16 384 | 246 | 36 (6.9×) | 31 (7.8×) |
| | 55 296 | 527 | 37 (14×) | 60 (8.8×) |
| | 131 072 | 813 | 57 (14×) | 64 (13×) |
| k-ω SST, steady | 16 384 | 351 | 44 (8.0×) | 35 (10×) |
| | 55 296 | 776 | 35 (22×) | 68 (11×) |
| | 131 072 | 1 324 | 53 (25×) | 68 (19×) |
| | 119 164 | 1 439 | 51 (28×) | 119 (12×) |
| laminar, BDF2 step | 16 384 | 2 072 | 159 (13×) | 139 (15×) |
| | 55 296 | 4 807 | 168 (29×) | 237 (20×) |

The gain grows with the mesh. About half of an iteration is the temperature's matrix and solve,
and the pressure's BiCGStab (20 iterations) is the biggest phase after it. A run started through
the case file always takes 64-bit numbers; 32-bit numbers are for the library and the benchmark
(`gpu_gas_pb_bench`), where they are correct but not always faster: on the long SST ducts
(31 × 31 × 124 and 32 × 32 × 128 cells) BiCGStab loses the thread on the temperature in 32-bit
numbers, the sweeps that take over need 600 sweeps, and a 32-bit iteration then takes as long as
a 64-bit one or longer.

## Limits

* No shock waves, and no local supersonic pockets: the solver smears them or fails to settle.
  The advisor warns from a free-stream Mach number of 0.7.
* Inlets are velocity inlets; the total conditions of a nozzle's reservoir are not an inlet yet.
* There is no non-reflecting boundary: a speed that starts at once rings the sound waves of the
  domain, which the inlet and the outlet reflect and nothing damps (the cylinder's street at Mach 0.2
  has its forces 37 to 45 % too high when it starts at once). Raise the speed of the inlet over
  several times the time a sound wave takes to cross the domain; the runs above take eight or more.
* A closed, adiabatic cavity with friction has no steady state (the friction heats it for ever):
  give a wall a temperature.
* `LinearUpwind` momentum can limit-cycle in thin wall cells at a high speed ratio (the
  incompressible solver too); first-order upwind converges.
* On the GPU the gas has what the section above lists; everything else goes to the CPU with the
  reason.
