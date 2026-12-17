# Square bubble column, two-fluid model (Deen, Solberg & Hjertager 2001) (`eulerian-bubble-column-deen`)

**Status: not validated.** No published number could be read: Deen, Solberg & Hjertager (2001) give their PIV profiles in figures, and no open table of them was found (searched 2026-12-17; the HZDR data set found is another loop and restricted), so the case has no benchmark leg and the full 3-D run is not set up. The quick run, a small 2-D column held to the drift-flux balance and to the phases' mass balances, passes (re-run 2026-12-17; numbers in Results from the earlier run).


## Purpose
Validation of the Eulerian (two-fluid) model in the standard laboratory bubble column: air rises
from a sparger in the middle of the floor of a square column of water, the bubble plume
meanders, water rises in the core and falls along the walls. Unlike the mixture model
(`fv-mixture-bubble-column`), the bubbles here have their own momentum: the lift force spreads
the plume sideways, virtual mass and turbulent dispersion shape it, wall lubrication keeps the
gas off the walls. Aerated reactors, fermenters and aeration tanks are designed with this flow.

## Reference
Experiment and simulation: Deen, N. G., Solberg, T. & Hjertager, B. H. (2001), Large eddy
simulation of the gas–liquid flow in a square cross-sectioned bubble column, *Chem. Eng. Sci.*
56, 6341–6349 (PIV measurements of both phases; LES with the two-fluid model). The comparison:
time-averaged vertical velocities of the liquid and the gas and the rms fluctuations of the
liquid velocity, across the column's mid-plane at the paper's measuring heights.

reference.csv holds no numbers yet: the measured profiles are to be digitised from the paper's
figures (with the figure numbers). Check the set-up below against the paper itself before the
first full run.

## Set-up
As `fv-mixture-bubble-column` documents the column (from the paper and the simulations of
Zhang, Deen & Kuipers 2005), to be checked against the paper:
* Column: square cross-section 0.15 m × 0.15 m, filled with water to 0.45 m.
* Sparger: air through a 0.03 m × 0.03 m square at the centre of the floor; superficial gas
  velocity 4.9 mm/s over the column's cross-section.
* Bubbles: 4 mm.
* Model: Eulerian multiphase with air bubbles; the automatic interaction for bubbles in a
  liquid (Tomiyama drag, slightly contaminated; Tomiyama lift; virtual mass 0.5; Burns
  turbulent dispersion; Antal wall lubrication) and Sato's bubble-induced turbulence; transient,
  k-ε or SST; gravity on. The sparger is an inlet with gas fraction 1 at the gas's velocity
  through it (`boundary.eulerian`); the water surface at 0.45 m a slip wall with degassing; the
  other walls no-slip for the water, free slip for the bubbles.
* Mesh: about 5 mm cells (30 across the column), and a refinement.
* Averaging: start after the plume has developed (some tens of seconds), then average over at
  least 100 s (the plume meanders slowly).
* Compare: time-averaged vertical liquid and gas velocities and rms liquid velocity
  fluctuations along the mid-plane at the measuring heights.

## Results
None yet. The quick run is a small 2-D bubble column (`a_bubble_column_holds_up_what_the_slip_says`):
8 × 32 cells, 0.08 m × 0.32 m, 3 mm bubbles through the floor at a superficial gas velocity of
5 mm/s, degassing top. After 4 s of flow it holds up 0.0196 of gas against 0.0201 from the
drift-flux balance α = j_g / u_r(α), and the mass balance of each phase closes to round-off
(10⁻¹⁹ m³ of gas, 10⁻¹⁶ m³ of water). It does not compare with the experiment.

## Tolerances
None yet (status not-validated). Target: the mean vertical liquid velocity on the axis within
15 % at both heights and the right shape of the profiles; the gas velocity on the axis within
20 %; rms fluctuations reported only (RANS gives the modelled part of them).

## Known limitations
* One bubble size, no break-up or coalescence; the gas keeps its density.
* RANS of the continuous phase only (the paper's own simulation is LES): the plume's meandering
  is resolved only as far as the transient RANS run lets it.
* The surface stays flat at 0.45 m (no free surface; the hold-up does not raise the level).
* First-order upwind convection: the cells must be fine enough for the plume's width.

## How to run
`cargo xtask validate eulerian-bubble-column-deen` (quick tier: the smoke test, seconds). The full
run does not exist yet (a 3-D transient run of a few hundred seconds of flow time).

## Sources (clean-room)
* Deen, Solberg & Hjertager (2001), Chem. Eng. Sci. 56, 6341–6349 (the experiment).
* Zhang, Deen & Kuipers (2005), simulations of the Deen column, CFD 2005 (International
  Conference on CFD in the Oil and Gas, Metallurgical & Process Industries), SINTEF/NTNU,
  Trondheim, paper 36 (column size, sparger, superficial velocity and bubble size as used there).
* Tomiyama et al. (1998), JSME Int. J. Ser. B 41(2), 472–479 (drag); Tomiyama et al. (2002),
  Chem. Eng. Sci. 57(11), 1849–1858 (lift); Burns et al. (2004), ICMF 2004, paper 392
  (turbulent dispersion); Antal, Lahey & Flaherty (1991), Int. J. Multiphase Flow 17(5),
  635–652 (wall lubrication); Sato & Sekoguchi (1975), Int. J. Multiphase Flow 2(1), 79–95
  (bubble-induced turbulence).
* Schlegel, Hänsch, Krull, Meller & Kota (2025), Comparison of upper boundary treatments for
  bubble column simulations with the two-fluid model, Exp. Comput. Multiphase Flow 7(2),
  227–244 (degassing boundary).
