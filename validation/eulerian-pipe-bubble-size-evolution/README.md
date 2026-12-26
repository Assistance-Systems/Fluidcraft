# Bubble size evolution along a vertical air-water pipe (`eulerian-pipe-bubble-size-evolution`)

**Status: not validated.** No published number could be read from an open source (searched 2026-12-17: the papers of Lucas et al. 2005 and Prasser et al. 2007 give the Sauter diameter against distance in figures only, and no open table of them was found), so the case has no benchmark leg and nothing is compared with the experiment. The quick run is a conservation test of the population balance: the gas volume stays to round-off while the Sauter mean diameter grows from 3.07 mm to 6.08 mm in the closed box (re-run 2026-12-25).


## Purpose
Validation of the Eulerian model's population balance (size classes with turbulent break-up and
coalescence): in bubbly flow in a vertical pipe the bubbles coalesce or break up as they travel,
the Sauter mean diameter changes with the distance from the injection, and with it the lift that
sets where the gas gathers (wall peak or core peak). Users meet the flow in bubble columns,
airlift reactors and nuclear thermal hydraulics.

## Reference
Experiments with wire-mesh sensors in vertical air-water pipes:
* Lucas, D., Krepper, E. & Prasser, H.-M. (2005), Development of co-current air-water flow in a
  vertical pipe, *Int. J. Multiphase Flow* 31, 1304-1328: 51.2 mm inner diameter, about 3 m, gas
  fraction and bubble size distributions at several distances from the injection for about 100
  combinations of gas and water flow.
* Prasser, H.-M. et al. (2007), Evolution of the structure of a gas-liquid two-phase flow in a
  large vertical pipe, *Nucl. Eng. Des.* 237(15-17), 1848-1861: 195 mm pipe at TOPFLOW, bubble-size
  resolved profiles, bubbly to churn-turbulent flow.

reference.csv holds no numbers yet: the Sauter mean diameter and gas fraction against distance for
chosen flow rates are to be digitised from the papers' figures and tables.

## Set-up
* Domain: a 3-D pipe (a wedge with symmetry planes, or the full section) of the experiment's
  diameter and length; the gas injected as in the experiment (take the injector and the bubble
  size at the injection from the paper).
* Model: Eulerian multiphase with air bubbles; automatic interaction (Tomiyama drag and lift,
  virtual mass 0.5, Burns turbulent dispersion, Antal wall lubrication) and Sato's bubble-induced
  turbulence; population balance with 10 to 20 classes spanning the measured sizes, Luo-Svendsen
  break-up, Prince-Blanch coalescence; k-omega SST; gas expansion on for the 8 m pipe.
* Compare: the Sauter mean diameter and the cross-section-averaged gas fraction at the measuring
  planes, and the bubble size distribution at the last plane.

## Results
None against the experiment. The quick run is a smoke test (`coalescence_alone_keeps_the_gas_volume_and_grows_the_bubbles`):
a closed box at a held dissipation rate of 0.1 m2/s3 with 3 mm bubbles at a gas fraction of 0.05:
the gas volume stays what it was to round-off and the Sauter mean diameter grows from 3.07 mm to
6.08 mm. It does not compare with the experiment.

## Tolerances
None yet (status not-validated). Target in tolerances.toml.

## Known limitations
* One population of bubbles with one velocity (the homogeneous discrete method): the lift
  separates bubbles by size in the experiments, which one velocity cannot (the inhomogeneous MUSIG
  model of Krepper et al. 2008 has velocity groups).
* Only turbulent collisions in the coalescence kernel (no wake entrainment or shear collisions);
  the dissipation rate is the turbulence model's (no bubble-induced dissipation added).
* Daughters smaller than the smallest class go into it with their volume (number not kept).

## How to run
`cargo xtask validate eulerian-pipe-bubble-size-evolution` (quick tier: the smoke test, seconds).
The full run does not exist yet.

## Sources (clean-room)
* Lucas, Krepper & Prasser (2005), Int. J. Multiphase Flow 31, 1304-1328.
* Prasser et al. (2007), Nucl. Eng. Des. 237(15-17), 1848-1861.
* Luo & Svendsen (1996), AIChE J. 42(5), 1225-1233; Prince & Blanch (1990), AIChE J. 36(10), 1485-1499.
* Kumar & Ramkrishna (1996), Chem. Eng. Sci. 51(8), 1311-1332.
* Krepper, Lucas, Frank, Prasser & Zwart (2008), Nucl. Eng. Des. 238, 1690-1702.
