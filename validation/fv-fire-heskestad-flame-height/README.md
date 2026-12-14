# Heskestad's mean flame height (Fire Safety Journal 5, 1983) (`fv-fire-heskestad-flame-height`)

## Purpose
Checks where a fire's heat goes and how tall its hot core is. Heskestad's correlation gives the
mean height of the luminous flames of a fire of power Q and diameter D:

    L = 0.235 Q^(2/5) − 1.02 D      (L, D in m; Q in kW)

FluidCraft's fire model has no combustion. A burner fire spreads its heat evenly over the cells
over the burner up to its flame height, which is Heskestad's L unless it is given. The case
therefore checks two things:

1. Verification: the cells that release heat over a burner reach L (within one cell) and no
   higher, for a range of powers and diameters.
2. Validation: the height on the axis where the mean temperature rise drops to the flame tip's
   value, against L. The flame tip's temperature rise is to be taken from the literature and
   cited before the first run.

## Reference
Heskestad, G. (1983), Luminous heights of turbulent diffusion flames, *Fire Safety Journal* 5,
103–108. Also Heskestad, *Fire plumes, flame height, and air entrainment*, in *SFPE Handbook of
Fire Protection Engineering*, 5th ed., Springer 2016.

reference.csv holds L for a few fires, computed from the correlation (exact for the
correlation). The measured flame heights behind it are not entered.
`fluidcraft_case::fire::heskestad_flame_height` evaluates the same formula (unit test
`correlations` in `case/src/fire.rs`).

## Set-up (planned)
* Domain: still air, open at the sides and the top (outlets at the surroundings' pressure,
  away from the flames), at least 2 L tall.
* Fire: a burner fire on a round or square floor patch of diameter D (square: the diameter of
  the same area), constant power; the fires of reference.csv.
* Model: transient, ideal-gas density, gravity on; radiation off.
* Mesh: D*/δx of 10 or more near the fire.
* Measured: the top of the heat-releasing cells (field "Heat release rate per volume"); the
  time-mean temperature on the axis and the height where it drops to the flame tip's value.

## Results
None yet. The quick run is a smoke test (`burner_cells_and_t_squared_steps`: a burner on the
floor heats exactly the rows of cells under its flame height of 0.2 m, and a t-squared fire
burns at the mean of its curve over each step).

## Tolerances
None yet (status not-validated). The verification check (1) is exact to one cell.

## Known limitations
With no combustion, the flame's height in a run follows the heat-release volume it was given;
only the temperature field above and around it is computed. Not run yet: needs a 3D mesh.

## How to run
`cargo xtask validate fv-fire-heskestad-flame-height` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Heskestad (1983), *Fire Safety Journal* 5, 103–108.
* Heskestad, SFPE Handbook of Fire Protection Engineering, 5th ed. (2016), *Fire plumes, flame
  height, and air entrainment*.
* U.S. NRC & EPRI (2007), NUREG-1824 / EPRI 1011999, vol. 7 (D*/δx for the mesh).
