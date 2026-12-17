# Bubbly upflow in a vertical pipe (Wang, Lee, Jones & Lahey 1987) (`eulerian-bubbly-pipe-flow`)

**Status: not validated.** No published number could be read: Wang et al. (1987) give their radial profiles in figures, and no open table was found (searched 2026-12-17), so the case has no benchmark leg and the pipe itself is not set up. The quick run, a small 2-D turbulent column that keeps its gas to round-off and the drift-flux hold-up to 4 %, passes (re-run 2026-12-17).


## Purpose
Validation of the forces that move bubbles across a sheared flow: in turbulent air–water upflow
in a vertical pipe, small bubbles gather in a peak close to the wall (the lift pushes them
towards it, and wall lubrication keeps them a little off it), while in downflow they gather in
the core. The case checks the Tomiyama lift with its
sign, the Antal wall lubrication, the turbulent dispersion and the bubble-induced turbulence
that flattens the liquid's velocity profile, all of which a mixture model cannot represent.
Users meet the flow in risers, gas-lift wells, boiling-water channels and bubbly cooling loops.

## Reference
Experiment: Wang, S. K., Lee, S. J., Jones, O. C. Jr. & Lahey, R. T. Jr. (1987), 3-D turbulence
structure and phase distribution measurements in bubbly two-phase flows, *Int. J. Multiphase
Flow* 13(3), 327–343: hot-film anemometry of the local gas fraction, liquid velocity and
Reynolds stresses in air–water upflow and downflow in a vertical pipe. The TOPFLOW and MT-Loop
data of Lucas, Prasser and co-workers at HZDR are an alternative for larger pipes.

reference.csv holds no numbers yet: the radial profiles of each run are to be digitised from the
paper's figures (with their numbers).

## Set-up
From the paper (to be completed from the full text before the first full run):
* Pipe: vertical, the paper's inner diameter and measuring station (far enough from the inlet
  for developed profiles); take each run's liquid and gas superficial velocities from the paper.
* Model: Eulerian multiphase with air bubbles of the paper's size; the automatic interaction for
  bubbles in a liquid (Tomiyama drag and lift, virtual mass 0.5, Burns turbulent dispersion,
  Antal wall lubrication) and Sato's bubble-induced turbulence; transient to a steady state in
  the mean, k-ε or SST with wall functions. Inlet: the liquid at its superficial velocity and
  the gas at its fraction and velocity (`boundary.eulerian`); outlet at a given pressure; wall
  no-slip for the water, free slip for the bubbles.
* Mesh: a pipe of a few hundred diameters is long: run a periodic-like short pipe or a long 3-D
  pipe with about 20 cells across the radius, the first cell larger than the bubbles near the
  wall (the two-fluid averages need several bubbles per cell).
* Compare: radial profiles of the local gas fraction, the mean liquid velocity and the
  turbulence intensities at the measuring station.

## Results
None yet. The quick run is a small turbulent 2-D column with no-slip walls (`a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas`):
lift, wall lubrication, turbulent dispersion and bubble-induced turbulence on (automatic), the
gas balance closes to round-off and the hold-up is within 4 % of the drift-flux balance. It does
not compare with the experiment.

## Tolerances
None yet (status not-validated). Target: the wall peak of the gas fraction in upflow within two
bubble diameters of the measured position and within 30 % in height, the core peak in
downflow, the mean liquid velocity within 10 %; turbulence intensities reported only.

## Known limitations
* One bubble size: the lift turns over at about 5.8 mm (air–water), so bubbles near that size
  gather where the diameter you set sends them.
* Wall lubrication acts at no-slip walls only, within five bubble diameters; the first cell
  must not be smaller than a bubble.
* No non-orthogonal correction in the pressure equation: use a mesh of good quality across the
  pipe (an O-grid).

## How to run
`cargo xtask validate eulerian-bubbly-pipe-flow` (quick tier: the smoke test, seconds). The full
run does not exist yet.

## Sources (clean-room)
* Wang, Lee, Jones & Lahey (1987), Int. J. Multiphase Flow 13(3), 327–343 (the experiment).
* Tomiyama, Tamai, Zun & Hosokawa (2002), Chem. Eng. Sci. 57(11), 1849–1858 (lift).
* Antal, Lahey & Flaherty (1991), Int. J. Multiphase Flow 17(5), 635–652 (wall lubrication).
* Burns et al. (2004), ICMF 2004, paper 392 (turbulent dispersion).
* Sato & Sekoguchi (1975), Int. J. Multiphase Flow 2(1), 79–95 (bubble-induced turbulence).
