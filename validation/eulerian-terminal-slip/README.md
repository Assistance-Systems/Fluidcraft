# Uniform swarm at its terminal slip (two-fluid model, exact) (`eulerian-terminal-slip`)

**Status: verified.** A uniform swarm in a closed column rises at the exact slip of its drag law (0.2489599710104 m/s, relative difference 1.8e-13), with no net volume flux and the mixture's hydrostatic pressure gradient to 1e-6 (re-run 2026-12-17, release build). Exact for the model: it checks the discretisation of the two-fluid equations, not the drag law against measurements. No open table of a bubble-plume or bubble-column measurement could be found for the model's published-benchmark leg (see `eulerian-subsea-plume-expansion`).


## Purpose
Verification of the Eulerian (two-fluid) model's core balance: a uniform swarm of bubbles in a
closed column of still water rises at the slip where the interphase drag balances buoyancy,
while the water goes down to make room. It checks the drag law, the partial elimination of the
drag between the phases, the volume-fraction-weighted pressure equation (the pressure must carry
the mixture's weight with no spurious flow) and the volume-fraction transport (a uniform swarm
must stay uniform away from its ends). Every bubble column, plume and settling run rests on
this balance.

## Reference
Exact for the model (analytic). In a uniform region of the swarm the momentum equations of the
two phases reduce to (Ishii & Hibiki 2011, ch. 9):

* the bubbles: (K/α_d) u_r = α_c (ρ_c − ρ_d) g, with K/α_d = ¾ C_D ρ_c |u_r| / d and C_D from
  the drag law (here Tomiyama et al. 1998, slightly contaminated water, which the model picks
  for bubbles in a liquid);
* continuity of the closed column: α_c u_c + α_d u_d = 0;
* the pressure: dp/dy = −(α_d ρ_d + α_c ρ_c) g.

The slip is the root of the first equation (FluidCraft's `Pair::uniform_slip`, solved to
round-off); reference.csv gives it for the quick run's set-up and the other relations as
dimensionless ratios. No uncertainty: the comparison is with the model's own exact solution.

## Set-up
* Column: 2-D, 0.02 m wide and 0.6 m tall, 2 × 60 cells (0.01 m × 0.01 m); symmetry planes at
  the sides, walls at the floor and the top.
* Phases: water (998.2 kg/m³, 1.002 × 10⁻³ Pa·s) and air bubbles of 3 mm (air at 1 atm and
  15 °C); surface tension 0.0727 N/m; gravity 9.80665 m/s².
* Model: Eulerian multiphase with the automatic interaction for bubbles in a liquid (Tomiyama
  drag, slightly contaminated; virtual mass 0.5; no lift or wall forces act in a uniform swarm),
  laminar, transient, automatic time step (at most 0.01 s).
* Start: volume fraction 0.02 everywhere, both phases at rest.
* Measured at mid-height after 0.3 s, where the swarm is still uniform (it thins out at the
  floor and gathers under the top): the slip u_d − u_c, the net volume flux, the vertical
  gradient of the static pressure.

## Results
| Metric | FluidCraft | Exact | Error |
|---|---|---|---|
| Slip velocity (m/s) | 0.2489599710104 | 0.2489599710104 | 1.8 × 10⁻¹³ (relative) |
| Net volume flux / slip | below 10⁻⁹ | 0 | – |
| dp/dy over −ρ_m g | 1 within 10⁻⁶ | 1 | – |

(single grid; the balance holds on any grid where the swarm is uniform). Re-run unchanged on 2026-12-17.

## Tolerances
The test asserts the slip within 10⁻⁶ of the exact balance, the net volume flux below 10⁻⁹ of
the slip and the pressure gradient within 10⁻⁶ of the mixture's weight. Round-off would allow
tighter bounds; these leave room for other compilers and processors.

## Known limitations
* It checks the drag balance only: lift, wall lubrication and turbulent dispersion vanish in a
  uniform swarm at rest.
* A single drag law per run; the other laws are checked against their published formulas in
  the case crate's unit tests (Stokes drag, published rise velocities, lift reversal).

## How to run
`cargo xtask validate eulerian-terminal-slip` (quick tier: the test, under a second), or
`cargo test --release -p fluidcraft-fv --test eulerian a_uniform_swarm_rises_at_the_slip_of_its_drag_law`.

## Sources (clean-room)
* Ishii & Hibiki (2011), *Thermo-Fluid Dynamics of Two-Phase Flow*, 2nd ed., Springer (the
  two-fluid model).
* Tomiyama, Kataoka, Zun & Sakaguchi (1998), Drag coefficients of single bubbles under normal
  and micro gravity conditions, JSME Int. J. Ser. B 41(2), 472–479.
* Spalding (1980), Numerical computation of multi-phase fluid flow and heat transfer, Recent
  Advances in Numerical Methods in Fluids 1, Pineridge (partial elimination).
