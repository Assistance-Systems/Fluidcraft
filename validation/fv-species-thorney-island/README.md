# Thorney Island heavy-gas trial 8 (McQuaid & Roebuck 1985) (`fv-species-thorney-island`)

## Purpose
Validation of heavy-gas dispersion: an instantaneous release of a gas mixture about twice as
dense as air slumps, spreads along the ground as a low, wide cloud and is carried and diluted by
the wind. It checks variable density with a large density ratio, the gravity-current spreading
along the ground, the mixing through the cloud's top and the transient arrival of gas at
sensors downwind: what a CO2, propane or chlorine release does.

## Reference
Field experiment: McQuaid, J. & Roebuck, B. (1985), *Large scale field trials on dense vapour
dispersion*, Commission of the European Communities, Report EUR 10029 EN (the Thorney Island
heavy gas dispersion trials, 1982–84). Phase I: instantaneous releases of about 2000 m³ of a
Freon-12 and nitrogen mixture from a collapsing cylindrical tent over flat grass, with gas
sensors on masts up to several hundred metres downwind. Also: McQuaid (ed.) (1985), *Heavy Gas
Dispersion Trials at Thorney Island*, Elsevier (Proceedings of a Symposium, University of
Sheffield, 1984); Britter & McQuaid (1988), *Workbook on the dispersion of dense gases*, HSE
Contract Research Report 17/1988, which tabulates the trials.

reference.csv is empty: trial 8's conditions (relative density, wind speed and height,
stability) and the measured arrival times and peak concentrations at the sensors are to be taken
from the data report or the workbook's tables before the first run. No number is entered from
memory.

## Set-up (planned)
* Domain: flat ground, several hundred metres downwind of the release, wind profile at the
  inlet (atmospheric boundary layer: the inlet's wind profile with the trial's roughness).
* Release: a cylinder of the gas mixture (a gas of its own, with the mixture's molar mass)
  standing on the ground at t = 0, released at rest (initial mass fraction 1 inside, 0
  outside), or a release zone of short duration.
* Model: variable density (ideal-gas mixture), transient, k-ω SST; gravity on.
* Mesh: several cells across the cloud's depth near the ground (the clouds were a few metres
  deep), a refinement zone around the release.
* Measured: the gas concentration against time at the trial's sensor positions; cloud arrival
  time, peak concentration and its duration.

## Results
None yet. The quick run is a small heavy-gas smoke test (`carbon_dioxide_slumps_along_the_floor`:
a column of CO2 slumps along the floor of a closed box, stays between 0 and 1 in mass
fraction, keeps its mass, and its front runs at a gravity current's speed), not the trial.

## Tolerances
None yet (status not-validated). Dense-gas model evaluations commonly accept peak
concentrations within a factor of two of the measurements (Britter & McQuaid 1988); the
tolerance will be set when the run exists.

## Known limitations
Not run yet. Needs the trial's data, a wind profile with the stability of the trial (neutral or
stable), and a domain of several hundred metres: a full-tier run.

## How to run
`cargo xtask validate fv-species-thorney-island` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* McQuaid & Roebuck (1985), CEC Report EUR 10029 EN.
* McQuaid (ed.) (1985), *Heavy Gas Dispersion Trials at Thorney Island*, Elsevier.
* Britter & McQuaid (1988), HSE Contract Research Report 17/1988.
* Benjamin (1968), Gravity currents and related phenomena, J. Fluid Mech. 31, 209–248 (front
  speed of a gravity current, for the smoke test).
