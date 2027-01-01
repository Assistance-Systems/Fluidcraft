<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# The full viscous stress at the free surface

Status: **implemented, partly validated.** An option of the free-surface (VOF) solver, off by default: with it
off every run is bit for bit what it was. With it on, the decay of a small standing wave on a viscous liquid
(`vof-standing-wave-viscous-decay`, exact answer of Lamb, Chandrasekhar and Prosperetti) comes out within 2.1 % in
the decay rate and 0.4 % in the frequency at 32 cells per wavelength, where it was 36.4 % too slow; at 64 and 128 cells
the decay rate is 10 % low and at 16 cells 30 % high (the numbers and why are below). The case is *partial*, not
validated.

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
least-squares gradients, with the derivative along the line between the cell centres replaced by the compact
difference of the two cells' velocities, (u_N − u_P)·d/|d|² along d (the face difference the implicit Laplacian uses). A
cell takes the difference form

> Σ_f ± (μ_f − μ_c) T_f

over its internal faces (+ for the owner, − for the neighbour), with the Laplacian's own face viscosities μ_f
(arithmetic) and the cell's μ_c. A uniform viscosity gives exactly zero (faces whose two cells have the same μ are
skipped), and so does a rigid rotation (antisymmetric gradient): the form cancels the Laplacian's spurious part
exactly as the rotating zones' cell-centred form does (`TwoPhase::transpose_stress`), which it replaces when both
would apply, so nothing is counted twice. Faces of the boundary add nothing (the wall conditions set the wall's
shear). The term is explicit, taken from the velocity of the latest iteration, and gathered cell by cell in face order,
so the result does not depend on the number of threads. It costs three least-squares velocity gradients per momentum
iteration. Clean-room: the identity is textbook (Batchelor; Landau & Lifshitz; Ferziger, Perić & Street 2020, ch. 8–9
for the explicit treatment of the terms beyond the Laplacian); no code of another solver was used.

## Why a first explicit term overshot

The first try, the rotating zones' cell-centred form made unconditional ((∇u)ᵀ from the cells' gradients times the
Gauss gradient of the face viscosities), gave +28.9 % in the decay rate at 32 cells per wavelength (+73.8 % at 16, +4.3 %
at 64). What was measured (each change on its own, 32 cells):

* **Not the cause:** the explicit lag in time (the velocity extrapolated to the new level: +28.8 %); the tangential
  components of ∇μ (only the vertical one: +26.6 %); the face viscosity of the Laplacian (harmonic instead of
  arithmetic: −37.0 %, no change); the mixing rule of μ in a cut cell (harmonic: worse, −14 %).
* **The cause, in three parts.** (1) The normal-normal part of the cell-centred form uses the wide cell gradients, which
  see a velocity profile through three cells, while the implicit Laplacian uses the compact two-cell difference; the
  face form with the interpolated gradients alone gives +12 %, with the compact difference −2 %. (2) The cell form
  spreads the jump of μ over three cells with the cells' own gradients, so the result depends on where the interface sits
  inside the cell: the error went as h/a (+54, +29, +15 % for a = h/4, h/2, h); the face form does not (−1.0, −2.2, −2.2 %
  for a k = 0.05, 0.1, 0.2). (3) At 32 cells the vortical boundary layer of the wave, √(ν/ω) = 0.036 m = 1.15 cells, is not
  resolved, and any strengthening of the surface stress overshoots toward Lamb's 2 ν k² there (at 16 cells, 0.58 cells).
* Only the faces across the interface matter (the faces with a vertical normal alone give −2.24 %; the faces along the interface
  add nothing);
  the face-normal part of T gives about 12 points of the decay rate and the tangential part ∂_x w about 24.

## Results: the standing wave

Error of the decay rate and of the angular frequency against the exact values 0.66037 1/s and 7.7195 rad/s (a small
standing wave of one tank width, a k = 0.1, ν = 0.01 m²/s, under air, free-slip tank, time step 5 ms, BDF2, PISO with
3 correctors; `fv/tests/vof_standing_wave_decay.rs`, release build, measured on 2026-12-25):

| Cells per wavelength | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| option off (the default) | −2.5 % / +5.5 % | −36.4 % / +1.2 % | −44.6 % / +1.4 % | −44.8 % / +1.2 % |
| **option on** | +30.5 % / +5.1 % | **−2.1 % / +0.38 %** | −10.4 % / +0.56 % | −10.0 % / +0.43 % |
| option on, coupling converged inside each step (momentum predictor, 3 outer iterations) | +30.2 % / +5.0 % | −2.2 % / +0.43 % | −9.6 % / +0.17 % | −9.5 % / +0.13 % |
| option off, coupling converged | −2.5 % / +5.5 % | −36.2 % / +1.3 % | −44.2 % / +1.1 % | |
| option on, time step 2.5 ms | | | −11.0 % / +0.56 % | |
| option on, coupling converged and time step 2.5 ms | | | −10.1 % / +0.22 % | |

The option takes the error at 32 cells from 36 % to 2 % and on finer meshes from 45 % to 10 %; at 16 cells the
off-run's −2.5 % is luck (the interface's numerical damping fills in for the missing stress) and the on-run's +30 % is the
unresolved boundary layer. From 64 to 128 cells the answers hardly move any more: **the decay rate settles 10 % too
low with the option on, so the case stays *partial*.** What is left, as far as it was measured:

* **It is not the splitting of velocity and pressure.** ν Δt/h² is 0.0125, 0.05, 0.2 and 0.8 at 16, 32, 64 and 128 cells,
  and until 2026-12-25 the friction of so thick a liquid came late in a step on the fine meshes: at 64 cells the option
  gave −14.3 % and −3.2 %, and at 128 cells every run, with and without the option, lost 23 % of its frequency. The
  solver now finishes the friction within the step (`fv/src/vof/inter/friction.rs`), and the default coupling is within
  1 % of the converged one in the decay rate and 0.4 % in the frequency. Half the time step gives the same.
* **The interface-capturing scheme damps a wave of this steepness on its own.** In a liquid of ν = 10⁻⁶ m²/s (exact decay
  about 10⁻⁴ 1/s) the same wave decays at 0.117, 0.0914 and 0.0875 1/s at 16, 32, 64 cells (and its frequency is
  +7.4 %, +2.8 %, +1.2 % high); the loss does not depend on the time step, the convection scheme, the correctors or the
  time scheme, and is proportional to the steepness (0.026, 0.053, 0.091, 0.168 1/s for a k = 0.02, 0.05, 0.1, 0.2 at
  32 cells). It is 14 % of the exact viscous rate at a k = 0.1 and does not converge away with the mesh.
* **If that loss adds to the viscous one, the stress term alone falls short, and the agreement at 32 cells is helped
  by a cancellation.** Taking the measured error and subtracting the 14 % gives a stress that is about 16 % short at 32 cells
  and about 24 % short at 64, and +13 % over at 16. So −2.1 % at 32 cells is the term's shortfall
  and the interface's own damping nearly cancelling, not a term that is exact there. Why the term falls short, and by more
  on the finer mesh, was **not found**; what was ruled out is above (the lag in time, the face viscosity of the Laplacian,
  the mixing rule, the tangential part, the splitting and the time step). The arithmetic mean of the face viscosity inside the
  interface layer (a face between a liquid cell and a gas cell carries half of the liquid's viscosity, whatever the
  position of the surface in the cell) is the candidate that was not examined further.

## Limitations

* **Explicit.** The term is taken from the velocity of the latest iteration (an implicit part was tried, see the next item).
* **Gas next to a very viscous liquid.** The term acts with equal and opposite force on the two cells of a face, with the
  face viscosity μ_f (the average of the two) in (μ_f − μ_c); a light gas cell (1.2 kg/m³) cannot carry the force on its
  side and takes the velocity that balances it through the Laplacian's coupling to the liquid, a velocity that differs from
  the liquid's by about a cell's width times the liquid's shear beside it: the free-surface condition ∂_n u_t = −∂_t u_n
  set across the pair of cells. In a dam break of a liquid of 1 Pa s the fastest cell of the mixture is such a gas cell
  on the floor beside the front, 2.0 m/s against 1.3 m/s of the liquid (1.36 m/s of the mixture without the option),
  while the liquid's front is within 2 % of the run without the option and nothing grows; with water nothing shows (the
  same front to 0.00 %). Up to 0.14.0, when a wall gave the cells beside it too little of its push, it was 2.7 m/s. It is not the lag of the explicit term: an implicit isotropic share of the term in the matrix
  (deferred correction in the source) was tried, improved the standing wave at 32 cells to +0.8 % and worsened it at 16
  cells to +41 % (at 64 cells −12 %), and took the gas speed of then from 2.7 to 2.5 m/s, so it was not kept. The explanation above is the
  likely cause and was not isolated by a further test.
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
