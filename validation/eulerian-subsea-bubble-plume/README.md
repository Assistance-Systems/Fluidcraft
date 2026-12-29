# Round bubble plume from a subsea gas release (Milgram 1983) (`eulerian-subsea-bubble-plume`)

**Status: not validated.** No published number could be read: Milgram's (1983) paper is paywalled (J. Fluid Mech.) and no open table of his centreline velocities and plume widths was found (searched 2026-12-17), so the case has no benchmark leg and the plume itself is not set up. The quick run, a small 2-D turbulent column with the dispersion and bubble-induced turbulence on automatically, passes (re-run 2026-12-17). The exact expansion of the gas with the pressure, which the plume depends on, is checked in `eulerian-subsea-plume-expansion`.


## Purpose
Validation of the Eulerian (two-fluid) model for a gas release at the sea floor: air rises from
a small source through deep still water as a round plume, drags water up with it (entrainment)
and spreads; at the surface the gas leaves and the water turns outward. With their own momentum
the bubbles lag and lead the water, the turbulent dispersion force spreads them over the plume,
and the virtual mass of the water they push sets how fast they answer. Users meet the flow in
subsea blowouts and pipeline leaks (where the gas surfaces, how strong the surface current is),
bubble curtains and barriers, and aeration of basins.

## Reference
Experiment: Milgram, J. H. (1983), Mean flow in round bubble plumes, *J. Fluid Mech.* 133,
345–376, doi:10.1017/S0022112083001950. The paper combines new large-scale measurements with
earlier data, covering plume heights from 3.66 to 50 m and gas flow rates from 0.0002 to
0.59 normal m³/s (abstract), and derives, through an integral plume theory, the entrainment
coefficient and the share of the momentum flux carried by turbulent fluctuations.

reference.csv holds no numbers yet: the centreline mean water velocity and the plume width
against height for each run are to be digitised from the paper's figures and tables (with
their numbers).

## Set-up
From the paper (to be completed from the full text before the first full run):
* Source: a small gas source on the floor of a deep body of still water; take each run's depth
  (3.66 to 50 m) and normal gas flow rate from the paper.
* Domain: axisymmetric in the mean; model the full 3-D basin (or a wedge) wide enough (several
  plume heights) that the return flow does not confine the plume.
* Model: Eulerian multiphase with air bubbles (about 3 to 5 mm, or the paper's size); the
  automatic interaction for bubbles in a liquid (Tomiyama drag and lift, virtual mass 0.5,
  Burns turbulent dispersion) and Sato's bubble-induced turbulence; transient, k-ε or SST, gravity
  on. The source as an inlet with gas fraction 1 at the gas's velocity through it, with the gas
  volume flow at the source depth (see Known limitations); the water surface a slip wall with
  degassing.
* Mesh: at least 10 cells across the plume at the lowest measured height; refine at the source.
* Compare: the mean vertical water velocity on the centreline and the plume width against
  height, averaged over a long window (the plume wanders).

## Results
None yet. The quick run is a small turbulent 2-D column (`a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas`):
k-ω SST with Burns turbulent dispersion and Sato's bubble-induced turbulence chosen
automatically, 3 mm bubbles through the floor at 5 mm/s, an outlet on top. After 3 s it holds
up 0.0194 of gas against 0.0201 from the drift-flux balance, the gas balance closes to
round-off, and the bubble-induced viscosity is on. It does not compare with the experiment.

## Tolerances
None yet (status not-validated). Target: the centreline velocity within the scatter of the
measurements at each height, away from the source and the surface layer; the plume width within
20 %.

## Known limitations
* The gas keeps its density (1 atm): in a 50 m plume the gas volume grows about six-fold on the
  way up. Compare first with the shallow plumes, or set the inlet's gas volume flow at the
  mid-depth pressure and record that choice.
* One bubble diameter, no break-up or coalescence, no gas dissolving.
* The surface stays flat (no free surface): the radial surface current runs under a slip lid.
* The turbulence equations are those of the water, not weighted by its volume fraction (exact
  in the dilute plume away from the source).

## How to run
`cargo xtask validate eulerian-subsea-bubble-plume` (quick tier: the smoke test, seconds). The
full run does not exist yet (hours of a 3-D transient run per plume).

## Sources (clean-room)
* Milgram (1983), J. Fluid Mech. 133, 345–376 (the experiment; abstract read for the ranges).
* Burns, Frank, Hamill & Shi (2004), ICMF 2004, Yokohama, paper 392 (turbulent dispersion).
* Tomiyama et al. (1998), JSME Int. J. Ser. B 41(2), 472–479 (drag); Tomiyama et al. (2002),
  Chem. Eng. Sci. 57(11), 1849–1858 (lift).
* Sato & Sekoguchi (1975), Int. J. Multiphase Flow 2(1), 79–95 (bubble-induced turbulence).
* Ishii & Hibiki (2011), *Thermo-Fluid Dynamics of Two-Phase Flow*, 2nd ed., Springer.
