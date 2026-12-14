# Smoke filling of a large test hall: VTT's NFSC2 series (Hostikka, Kokkala & Vaari 2001) (`fv-fire-vtt-hall`)

## Purpose
Validation of smoke filling in a large space: a fire's plume rises to the roof, the hot smoke
layer spreads under it and comes down as the fire goes on. It checks the plume and the layer
the fire's heat drives through the ideal-gas density, the smoke layer's height over time
(Janssens–Tran), the hot layer's temperature, and the effect of open doors and mechanical
smoke exhaust: what a smoke control design for an atrium, a hall or a warehouse rests on.

## Reference
Hostikka, S., Kokkala, M. & Vaari, J. (2001), *Experimental Study of the Localized Room Fires:
NFSC2 Test Series*, VTT Research Notes 2104 (VTT Tiedotteita – Meddelanden – Research Notes),
VTT Technical Research Centre of Finland, Espoo; ISBN 951-38-5838-3 (electronic). Made to give
well-documented data for zone models and CFD codes. Series 2 (this case): eight tests in a
27 × 13 × 19 m³ test hall, with the fire size, the mechanical smoke exhaust and open doors to the
surroundings varied. Measured: the fuel's burning rate, gas temperatures (smoke filling) and
steel tube temperatures. (Series 1, 21 tests in a 10 × 7 × 5 m³ room with a 2.4 × 3.0 m²
opening, is a candidate for a case of its own.)

reference.csv is empty: the hall's geometry and openings, the fires (fuel, pan sizes, measured
burning rates) and the measured gas temperatures are still to be digitised from the report; no
number is entered from memory.

## Set-up (planned)
* Domain: the hall with its openings (open doors as outlets at the surroundings' pressure, a
  block of the surroundings outside them, or the doors' own pressure when well away from the
  fire); the smoke exhaust as an outlet with the measured flow.
* Fire: a fire of the measured heat release rate (a table HRR curve from the burning rate and
  the fuel's heat of combustion), the fuel's preset for soot and CO.
* Model: transient, ideal-gas density, gravity on, k-ω SST or LES; radiation on (discrete
  ordinates) for fires of a megawatt or more.
* Mesh: D*/δx of 10 or more at the fire, coarser in the hall.
* Measured: gas temperatures on the measured vertical lines against time; the smoke layer's
  height and the upper layer's temperature (Janssens–Tran) against time.

## Results
None yet. The quick run is a smoke test (`smoke_rises_over_the_fire_and_gathers_under_the_ceiling`:
a 1 kW fire on the floor of a small 2D room with a vent; after 3 s the gas under the ceiling is
warmer than near the floor and the run notes give a Janssens–Tran smoke layer between the floor
and the ceiling), not the experiment.

## Tolerances
None yet (status not-validated).

## Known limitations
Not run yet. Needs the digitised data and a hall-sized 3D mesh with a transient of several
minutes (full tier).

## How to run
`cargo xtask validate fv-fire-vtt-hall` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Hostikka, Kokkala & Vaari (2001), VTT Research Notes 2104, VTT Technical Research Centre of
  Finland.
* Janssens & Tran (1992), Data reduction of room tests for zone model validation, *Journal of
  Fire Sciences* 10, 528–555 (the smoke layer's height).
* U.S. NRC & EPRI (2007), NUREG-1824 / EPRI 1011999, vol. 7 (D*/δx for the mesh).
