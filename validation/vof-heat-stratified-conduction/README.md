# Heat conduction across water under air: series resistance (exact) (`vof-heat-stratified-conduction`)

## Purpose
The simplest check of heat with a free surface: heat goes from a hot floor through a layer of
water, across the free surface and through the air above to a cold lid. It checks the energy
equation of FluidCraft's volume-of-fluid (VOF) solver where both fluids meet: each fluid's
conductivity from its material, the conductivity of a cell the surface cuts (resistances in
series across the surface, the Wiener bound for a layered cell) and the face conductivity
between cells (harmonic mean), and the wall heat flux the run reports ("Wall heat flux").
A free surface in the middle of a cell (4.25 mm on 0.5 mm cells) is the case that a plain
volume average of the conductivities gets wrong (here a heat flux about 4 % too high).

## Reference
Exact: plane layers in series, q = ΔT / (h_w/k_w + h_a/k_a), the temperature linear in each
layer (Incropera, F. P., DeWitt, D. P., Bergman, T. L. & Lavine, A. S. (2007), *Fundamentals of
Heat and Mass Transfer*, 6th ed., Wiley, §3.1.2, the composite wall). With linear profiles the
finite-volume operators reproduce the exact solution, so the discrete solution is exact to
round-off when the interface cell's conductivity is the series value. reference.csv holds the
exact values for the built-in Water (k = 0.598 W/(m K)) and Air (k = 0.0253 W/(m K)).

## Set-up
* A 2D column 2 mm wide and 10 mm high, one cell across; gravity −9.81 m/s² along the column.
* Water up to 4 mm (a second run: 4.25 mm, the surface inside a cell), air above, both at rest
  (calm water start).
* Floor held at 310 K, lid at 290 K, sides slip and adiabatic; the fluids start at 300 K.
* In Studio: a free-surface physics of Water under Air, *Heat (energy equation)* ticked; the
  floor and lid walls given a temperature; the sides left adiabatic.
* Mesh: 20 cells along the column (0.5 mm), refinement family 10, 20, 40.
* Free-surface solver with heat, laminar; 60 steps of 20 s reach the steady state (the slowest
  mode, the water layer, decays in about a minute).

## Results
Not run as a validation yet. The quick run asserts the heat flux through the floor and lid
within 1e-5 of the series resistance (82.02 W/m² at 4 mm, 85.33 W/m² at 4.25 mm) and every
cell that one fluid fills within 1e-4 K of the exact profile.

## Tolerances
See tolerances.toml: the tolerances of the time stepping to an exact discrete steady state.

## Known limitations
One-dimensional: it does not test conduction along a tilted or curved surface, where the
laminate's direction matters, nor natural convection (the fluids stay at rest). The
conduction has no non-orthogonal correction, so the case needs an orthogonal mesh. Status
stays *not-validated* until this README carries a results table from
`cargo xtask validate vof-heat-stratified-conduction`; the arrangement is exact, so it can then
be marked *verified*.

## How to run
`cargo xtask validate vof-heat-stratified-conduction` (quick tier, seconds). Directly:
`cargo test -p fluidcraft-fv --profile fast --test vof_heat conduction_across_a_layer_of_water_under_air_is_the_series_resistance`.

## Sources (clean-room)
Incropera, F. P., DeWitt, D. P., Bergman, T. L. & Lavine, A. S. (2007), *Fundamentals of Heat
and Mass Transfer*, 6th ed., Wiley, §3.1. Interface conductivity: Wiener, O. (1912), Die
Theorie des Mischkörpers für das Feld der stationären Strömung, Abh. Math.-Phys. Kl. Kön.
Sächs. Ges. Wiss. 32, 509–604; Milton, G. W. (2002), *The Theory of Composites*, Cambridge
University Press. Face conductivity: Patankar, S. V. (1980), *Numerical Heat Transfer and Fluid
Flow*, Hemisphere, §4.2–4.3.
