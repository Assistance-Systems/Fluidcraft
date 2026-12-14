# Transient lumped cooling of a small solid (`fv-cht-lumped-cooling`)

## Purpose
Transient conduction in a solid with convection to its surroundings: a good conductor at a
small Biot number stays at one temperature and cools exponentially. It checks the solid's
time stepping (BDF2), its heat capacity, the convection condition, and that a solid run in
time through the case and the solver contract keeps its heat content right.

## Reference
Exact for Bi → 0 (lumped capacitance): T − T∞ = (T₀ − T∞) exp(−t/τ), τ = ρ c_p V/(h A)
(Incropera & DeWitt, *Fundamentals of Heat and Mass Transfer*, 6th ed., §5.1–5.2; the model
holds to a few per cent below Bi = 0.1). Here Bi = 2·10⁻⁴, so the departure from one
temperature is of that order. reference.csv holds τ, the decay rate and the mean
temperature after τ.

## Set-up
* Part "Block", 0.05 m × 0.06 m × 0.04 m (V/A = 8.108 mm), its own mesh of 7 × 2 × 3 cells.
* ρ c_p = 2·10⁶ J/(m³·K), k = 400 W/(m·K); every surface cooled by h = 10 W/(m²·K) to
  300 K (none touches the fluid); 400 K at the start (the solid's own starting temperature).
* Transient, BDF2, Δt = τ/50, 50 steps to t = τ, then one more for the rate.

## Results
The quick run asserts the mean temperature at t = τ within 0.1 K of 336.788 K and the decay
rate within 0.5 % of 1/τ.

## Tolerances
See tolerances.toml: the time-stepping error of BDF2 at τ/50 and the Bi-sized departure from
one temperature are both far below them.

## Known limitations
Status stays *not-validated* until this README carries the run's numbers; the comparison is
exact, so it can then be marked *verified*. The block touches no fluid, so the coupling in
time is checked by the unit test `a_transient_solid_heats_up_as_the_coupled_fluid_supplies_it`
(the heat a fluid gives in each step is the heat the solid stores, to 1e-8).

## How to run
`cargo xtask validate fv-cht-lumped-cooling` (quick tier, seconds). Directly:
`cargo test -p fluidcraft-fv --test cht a_small_block_cools_at_the_lumped_rate`.

## Sources (clean-room)
Incropera, F.P. et al. (2007), *Fundamentals of Heat and Mass Transfer*, 6th ed., Wiley,
§5.1–5.2.
