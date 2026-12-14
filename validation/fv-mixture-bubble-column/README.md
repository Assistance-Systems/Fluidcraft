# Square bubble column (Deen, Solberg & Hjertager 2001) (`fv-mixture-bubble-column`)

## Purpose
Validation of the mixture (drift-flux) model in the standard laboratory bubble column: air
rises from a sparger in the middle of the floor of a square column of water, the bubble plume
meanders, water rises in the core and falls along the walls. The case checks the bubble slip,
the buoyancy-driven circulation, the degassing surface and the time averages of a transient
run. Aerated reactors, fermenters and aeration tanks are designed with this flow.

## Reference
Experiment and simulation: Deen, N. G., Solberg, T. & Hjertager, B. H. (2001), Large eddy
simulation of the gas–liquid flow in a square cross-sectioned bubble column, *Chem. Eng. Sci.*
56, 6341–6349. The column and the comparison planes below are as Zhang, Deen & Kuipers describe
them in their simulations of the same column (CFD 2005 conference, SINTEF/NTNU Trondheim, paper
36), which compare with the measured time-averaged vertical velocities of both phases and the
rms liquid velocity fluctuations.

reference.csv holds no numbers yet: the measured profiles are to be digitised from the paper's
figures (with the figure numbers). Check the set-up against the paper itself before the first
full run.

## Set-up
* Column: square cross-section W = D = 0.15 m, filled with water to H = 0.45 m (H/D = 3).
* Sparger: air enters through a 0.03 m × 0.03 m square at the centre of the floor; superficial
  gas velocity 4.9 mm/s over the column's cross-section, i.e. 1.1 × 10⁻⁴ m³/s of air
  (0.12 m/s through the sparger square).
* Bubbles: 4 mm (the diameter the simulations use).
* Model: mixture model, dispersed phase air bubbles, Ishii–Zuber drag (distorted bubbles),
  transient, LES or SST with buoyancy, gravity on, turbulent Schmidt number 1. The sparger as an
  injection on a surface of the floor (or a thin zone above it); the water surface at 0.45 m a
  slip wall with the degassing boundary; the other walls no-slip.
* Mesh: about 2.5 to 5 mm cells (30 to 60 across the column).
* Averaging: start averaging after the plume has developed (some tens of seconds), then
  average over at least 100 s (the plume meanders slowly).
* Measured: time-averaged vertical liquid and gas velocities and rms liquid velocity
  fluctuations along the mid-plane z/W = 0.5 at y/H = 0.50 and 0.63.

## Results
None yet. The quick run is a small 2D aerated tank (`bubbles_rise_from_an_aerator_and_leave_through_the_surface`):
bubbles rise and leave through the degassing surface, the gas balance closes to round-off at
every step, the water rises over the aerator, a restart continues exactly. It does not compare
with the experiment.

## Tolerances
None yet (status not-validated). Target: the mean vertical liquid velocity on the axis within
15 % and the right shape of the profiles at both heights; rms fluctuations reported only.

## Known limitations
* One momentum equation, no lift or wall-lubrication forces: the radial spread of the gas, which
  two-fluid simulations of this column get from the lift force, comes here from the turbulence
  and the ν_t/Sc_t diffusion only. The gas velocity profiles may be narrower than measured.
* The slip is in local equilibrium and the bubble size fixed (no break-up or coalescence).
* The surface stays flat at 0.45 m (no free surface; the gas holdup does not raise the level).

## How to run
`cargo xtask validate fv-mixture-bubble-column` (quick tier: the smoke test, seconds). The full
run does not exist yet (a 3D transient run of a few hundred seconds of flow time).

## Sources (clean-room)
* Deen, Solberg & Hjertager (2001), Chem. Eng. Sci. 56, 6341–6349 (the experiment).
* Zhang, Deen & Kuipers (2005), simulations of the Deen column, CFD 2005 (International
  Conference on CFD in the Oil and Gas, Metallurgical & Process Industries), SINTEF/NTNU,
  Trondheim, paper 36 (column size, sparger, superficial velocity, bubble size and comparison
  heights as used there).
* Ishii & Zuber (1979), AIChE J. 25(5), 843–855 (drag of distorted bubbles).
* Manninen, Taivassalo & Kallio (1996), VTT Publications 288 (the mixture model).
