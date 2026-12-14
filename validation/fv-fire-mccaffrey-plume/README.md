# McCaffrey's purely buoyant diffusion flames (NBSIR 79-1910, 1979) (`fv-fire-mccaffrey-plume`)

## Purpose
Validation of a fire as a heat source in still air. The fire's heat goes into the gas as a
volume source, without combustion chemistry, and drives a buoyant plume through the ideal-gas
density. The case checks the temperature rise and the velocity on the centreline over the fire
in the three regions McCaffrey found (continuous flame, intermittent flame, buoyant plume), and
how they scale with the height over the fire's power, z/Q^(2/5).

## Reference
McCaffrey, B. J. (1979), *Purely Buoyant Diffusion Flames: Some Experimental Results*, NBSIR
79-1910, National Bureau of Standards, Washington, DC. Natural gas burned on a 0.30 m square
porous burner in still air at 14.4 to 57.5 kW. Centreline temperatures (thermocouples) and
velocities (bidirectional probes) were measured from the burner up through the plume.
McCaffrey's correlations, also given by Drysdale, *An Introduction to Fire Dynamics*, 3rd ed.,
Wiley 2011, ch. 4:

    u₀ / Q^(1/5) = κ (z/Q^(2/5))^η
    (2g ΔT₀ / T∞)^(1/2) = (κ/C) (z/Q^(2/5))^(η − 1/2),   C = 0.9

with Q in kW and z in m:

| region | z/Q^(2/5), m/kW^(2/5) | κ | η |
|---|---|---|---|
| continuous flame | below 0.08 | 6.8 m^(1/2)/s | 1/2 |
| intermittent flame | 0.08 to 0.20 | 1.9 m/(kW^(1/5) s) | 0 |
| plume | above 0.20 | 1.1 m^(4/3)/(kW^(1/3) s) | −1/3 |

reference.csv holds the correlation's values at a few heights. They are computed from these
constants: exact for the correlation, not measured points. The temperatures and velocities in
the report's figures are still to be digitised. `fluidcraft_case::fire::mccaffrey_centreline`
evaluates the same correlation (unit test `correlations` in `case/src/fire.rs`).

## Set-up (planned)
* Domain: still air, open at the sides and the top (outlets at the surroundings' pressure, a
  few fire diameters away from the burner), up to z/Q^(2/5) of 0.5 or more (about 2.5 m over
  a 57.5 kW fire).
* Fire: a burner fire on a 0.30 m × 0.30 m floor patch, constant power (14.4, 21.7, 33.0, 44.9
  or 57.5 kW), methane preset (natural gas). Radiation off: the radiant part leaves the
  domain, as it left the open laboratory.
* Model: transient, ideal-gas density, gravity on; LES or k-ω SST.
* Mesh: D*/δx of 10 or more near the fire (D* is 0.31 m at 57.5 kW: cells of 3 cm or less).
* Measured: time-mean centreline temperature rise and vertical velocity against z/Q^(2/5);
  the slopes in the plume region (ΔT ∝ z^(−5/3), u ∝ z^(−1/3)).

## Results
None yet. The quick run is a smoke test (`smoke_rises_over_the_fire_and_gathers_under_the_ceiling`:
a 1 kW fire on the floor of a small 2D room with a vent; after 3 s the warmest gas outside the
fire is over it, the gas under the ceiling is warmer than near the floor and the run notes give
a smoke layer). It is a line plume in 2D, not McCaffrey's round plume.

## Tolerances
None yet (status not-validated). They will be set when the run exists, from the scatter of
McCaffrey's measurements about his correlation.

## Known limitations
The model has no combustion: a fire's heat is spread evenly over its cells (for a burner, up
to its flame height; Heskestad's by default). The temperatures in the continuous and
intermittent flame regions therefore cannot follow McCaffrey's flame temperatures closely; the
plume region (z/Q^(2/5) above 0.2) is the main comparison. Not run yet: needs a 3D mesh fine
around the burner and a long enough transient for time-mean values (standard tier).

## How to run
`cargo xtask validate fv-fire-mccaffrey-plume` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* McCaffrey (1979), NBSIR 79-1910, National Bureau of Standards.
* Drysdale (2011), *An Introduction to Fire Dynamics*, 3rd ed., Wiley, ch. 4 (the correlation's
  constants).
* U.S. NRC & EPRI (2007), NUREG-1824 / EPRI 1011999, vol. 7 (D*/δx for the mesh).
