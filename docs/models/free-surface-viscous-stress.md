<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# The full viscous stress at the free surface

Status: **implemented, verified.** An option of the free-surface (VOF) solver, off by default: with it
off every run is bit for bit what it was. With it on, the decay of a small standing wave on a viscous liquid
(`vof-standing-wave-viscous-decay`, exact answer of Lamb, Chandrasekhar and Prosperetti) comes out within 1.7 % on 16
to 128 cells per wavelength, and within 0.8 % from 32 cells on. Without it the wave dies out at a little over half the right rate.

## What it does

The momentum equation of the free-surface solver takes the viscous force of the mixture as ∇·(μ ∇u), the
Laplacian, with the viscosity μ of the mixture of the two fluids. The stress of a Newtonian fluid is
μ (∇u + (∇u)ᵀ) (Batchelor 1967, §3.3; Landau & Lifshitz, *Fluid Mechanics*, §15), so the force is
∇·(μ ∇u) + ∇·(μ (∇u)ᵀ), and for a flow without divergence the second part is (∇u)ᵀ·∇μ, component i
Σ_j ∂_j μ ∂_i u_j. **Where μ is uniform it is zero**, so inside each fluid the Laplacian is the whole force and a
single-phase run is right. At the free surface μ jumps (a factor 55 from water to air at 20 °C; 10⁵ and more for
oils), and there the second part is half of the surface's normal viscous stress, 2 μ ∂_n u_n, and the term
μ ∂_t u_n of its tangential stress μ (∂_n u_t + ∂_t u_n).

A small gravity wave on a viscous liquid loses amplitude at about the rate 2 ν k² (Lamb 1932, arts. 348–349;
Landau & Lifshitz §25), and the damping is the work of the normal stress at the surface: the potential flow of the
wave has no viscous *force* in the bulk (∇²u = 0) and is damped through 2 μ ∂_n u_n at the interface. The Laplacian
carries half of that stress. Without the transposed part a wave decays at about half the rate it should; the omission was
noted in the header of `fv/src/vof/inter.rs` and is zero in a rotating zone only because the rotating zones add the part
there for a different reason (a rigid rotation under a surface that is not level, `TwoPhase::transpose_stress`).

## The option

| Where | What |
|---|---|
| Case file | `full_viscous_stress` of the physics (false and not written by default; a file from an earlier version has it off) |
| Command | `full_viscous_stress.set {physics, on}` on the shared command layer: Studio, the agent (MCP) and the command line use the same one |
| Studio | Physics > Phases, "Full viscous stress at the interface" (a tick box under the free surface's fluids), with the glossary entry as its help |
| Solver | `fluidcraft_fv::vof::inter::Settings::full_viscous_stress` |
| Case check | `physics.full_viscous_stress_unused` (a warning with a fix that switches it off) when the physics has no free surface |
| Advisor | `bp.vof_viscous_damping.wave`: waves on a free surface whose **wave Reynolds number ω/(ν k²) is 1000 or less** (ω the angular frequency of the waves, k their wavenumber from the linear dispersion relation in the water's depth, ν the liquid's kinematic viscosity) with the option off. The damping rate of a small gravity wave is 2 ν k² (Lamb 1932, art. 349; Landau & Lifshitz, §25), so ω/(ν k²) = 1000 is a loss of 4π/1000 = 1.3 % of the amplitude in each period; the advice names the loss and has a fix that switches the option on. Water at the scale of ships and sea (periods of a second and more) has 10⁵ and more and gets no advice; oils, glycerol, melts and ripples a few centimetres long do |
| GPU | **not on the device.** `TwoPhase::gpu_blockers()` names it ("the full viscous stress at the interface …"), so a GPU run is refused in plain words and the case runs on the CPU; the GPU solver with the option off is unchanged |

## The discrete form

Every face between two cells with different viscosities carries the vector T_i = Σ_j (∂_i u_j) S_j, the flux of the
transposed gradient through the face (area vector S). The face gradient is the interpolation of the two cells'
least-squares gradients (on the boundary the cell's own), with the derivative along the line between the cell centres replaced by the compact
difference of the two cells' velocities, (u_N − u_P)·d/|d|² along d (the face difference the implicit Laplacian uses). A
cell takes the difference form

> Σ_f ± (μ_f − μ_c) T_f

over its faces (+ for the owner, − for the neighbour), with the Laplacian's own face viscosities μ_f
(arithmetic; on the boundary the cell's own viscosity) and μ_c, the cell's own viscosity where one fluid fills it and **that of the thinner fluid where it holds both**
(see the next section). A uniform viscosity gives exactly zero (faces between two cells full of the same fluid are
skipped), and so does a rigid rotation (antisymmetric gradient): the form cancels the Laplacian's spurious part
exactly as the rotating zones' cell-centred form does (`TwoPhase::transpose_stress`), which it replaces when both
would apply, so nothing is counted twice. In a cell full of one fluid the faces of the boundary add
nothing, for μ_c is taken off. In a cell with both they count: a wall that turns drives the fluid beside it by μ ∂_n u, also where the two
turn as one body, and only this half of the stress says that there is no strain. The term is explicit, taken from the velocity of the latest iteration, and gathered cell by cell in face order,
so the result does not depend on the number of threads. It costs three least-squares velocity gradients per momentum
iteration. Clean-room: the identity is textbook (Batchelor; Landau & Lifshitz; Ferziger, Perić & Street 2020, ch. 8–9
for the explicit treatment of the terms beyond the Laplacian); no code of another solver was used.

## What a cell on the surface takes off

Taking μ_c off the viscosity of the faces is free as long as the sum of the fluxes, Σ_f ± T_f = ∇(∇·u), is nothing. It is where the
flow is smooth. Across the surface it is not: the two fluids slip past each other there within a cell, and the gradient of a cell on
the surface takes that slip for a shear. With the mixture's viscosity as μ_c such a cell lost a part of the surface's own stress, and the
wave died out 14, 11 and 9 % too slowly on 32, 64 and 128 cells per wavelength, on the finest grid as on the coarse ones. With the
thinner fluid's viscosity there the cell feels the stress of its faces as it is.

Up to 0.14.0 it was the mixture's, and the wave came out 2 % too slow on 32 cells and 10 % on finer ones. The 2 % was a
cancellation: the solver itself then took as much from a wave of this steepness as 13 to 18 % of the exact viscous decay, on
every grid (see the results).

What was tried without gain (each change on its own): the viscosity of a face by how much of it is wet; the cells' forces moved to
the faces by mass; the velocity of the term extrapolated to the new time; the harmonic mean of the viscosities. The first try of all, the
rotating zones' cell-centred form with (∇u)ᵀ from the cells' gradients, overshot by 29 % on 32 cells, because the wide gradients
see the profile through three cells and spread the jump of μ over them.

## Results: the standing wave

Error of the decay rate and of the angular frequency against the exact values 0.66037 1/s and 7.7195 rad/s (a small
standing wave of one tank width, a k = 0.1, ν = 0.01 m²/s, under air, free-slip tank, time step 5 ms, BDF2, PISO with
3 correctors; `fv/tests/vof_standing_wave_decay.rs`, release build, measured on 2027-01-01):

| Cells per wavelength | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| option off (the default) | −35.9 % / −2.5 % | −43.3 % / 0.0 % | −44.9 % / +0.9 % | −44.1 % / +1.0 % |
| **option on** | **+1.7 % / −3.6 %** | **−0.2 % / −1.2 %** | **−0.8 % / −0.3 %** | **−0.2 % / −0.2 %** |
| option on, coupling converged inside each step (momentum predictor, 3 outer iterations) | +1.3 % / −3.7 % | −0.5 % / −1.2 % | −1.5 % / −0.4 % | |
| option on, time step 2.5 ms | | | −1.2 % / −0.3 % | |

The errors in the decay rate are about as large as the fit of the damped cosine is sensitive to its window (0.3 %). The frequency
falls to the exact one with the grid. Converged coupling and half the time step move neither by more than 0.7 %.

In a liquid of ν = 10⁻⁶ m²/s, where the exact decay is about 10⁻⁴ 1/s, the same wave dies out at 0.163, 0.040 and 0.010 1/s on 16, 32 and
64 cells: that is what the solver itself takes from a wave of this steepness. (Up to 0.14.0 it was 0.117, 0.091 and 0.088 1/s, and did not
go away with the grid. The cause was the pressure's coefficient on the faces between water and air.) If it adds to the viscous decay, a part of the good
agreement on 16 and 32 cells is luck: the loss is 25 and 6 % of the exact decay there. On 64 cells it is 1.5 %.

## Limitations

* **Explicit.** The term is taken from the velocity of the latest iteration (an implicit part was tried, see the next item).
* **Gas next to a very viscous liquid.** The term acts with equal and opposite force on the two cells of a face, and a light gas cell
  (1.2 kg/m³) takes the velocity that balances it. In a dam break of a liquid of 1 Pa s the fastest cell of the mixture is
  such a gas cell, 1.88 m/s against 1.32 m/s of the liquid, while the liquid's front is within 2 % of the run without the
  option and nothing grows; with water the front is the same to 0.00 %. (Up to 0.14.0 the gas ran at up to twice the liquid's speed.)
* **Not on the GPU** (refused by name; the CPU runs it).
* No-slip walls, surface tension and the turbulence models were not run together with the option on in the standing
  wave (it has free-slip walls, no surface tension and the baseline has no model); the dam break tests run it in a closed
  tank with no-slip walls and an open top, with water and a viscous liquid.
* With a turbulence model on, μ in the term is the effective viscosity of the mixture (μ + ρ ν_t), as in the
  Laplacian; the eddy-viscosity stress is then the full Boussinesq stress.
* At high Reynolds numbers the term is small next to inertia and the default (off) is the cheaper choice: a dam break of
  water to T = 3.4 gives the same front to 0.00 % with and without it.

## Tests

* `fv/tests/vof_standing_wave_decay.rs`: the standing wave with the option on (32 cells in the quick tier, 64 cells
  `full_viscous_stress_64`, and the three resolutions with the converged coupling in the diagnostic
  `the_full_viscous_stress_at_three_resolutions`); the term is zero where the viscosity is uniform.
* `fv/tests/vof_full_viscous_stress.rs`: off by default, the GPU solver refuses it by name, the case setting reaches
  the solver, a liquid at rest stays at rest, and dam breaks of water and of a viscous liquid stay stable.
* The case, advisor, glossary and Studio tests of the setting, the check and the rule.

## Sources

* G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge, 1967, §3.3–3.4 (the stress in a Newtonian fluid).
* L. D. Landau and E. M. Lifshitz, *Fluid Mechanics*, 2nd ed., Pergamon, 1987, §15 (the viscous stress tensor) and §25
  (damping of gravity waves, γ = 2 ν k²).
* H. Lamb, *Hydrodynamics*, 6th ed., Cambridge, 1932, arts. 348–349.
* S. Chandrasekhar, *Hydrodynamic and Hydromagnetic Stability*, Oxford, 1961, sec. 92; A. Prosperetti, Phys. Fluids 19,
  195 (1976) and 24, 1217 (1981).
* J. H. Ferziger, M. Perić and R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020,
  chs. 8–9 (the viscous terms beyond the Laplacian, deferred).
