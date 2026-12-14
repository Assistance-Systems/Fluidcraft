# Round bubble plumes (Milgram 1983) (`fv-mixture-bubble-plume`)

## Purpose
Validation of the mixture (drift-flux) model for rising gas bubbles: air released at the floor
of deep still water rises as a round plume, drags water up with it (entrainment) and spreads; at
the surface the gas leaves and the water turns outward. The case checks the bubble slip, the
buoyancy of the mixture that drives the water, the turbulent spreading of the fraction and the
degassing boundary. Users meet the same flow in aeration of basins, bubble curtains and
barriers, de-icing of harbours and the gas from underwater blowouts.

## Reference
Experiment: Milgram, J. H. (1983), Mean flow in round bubble plumes, *J. Fluid Mech.* 133,
345–376, doi:10.1017/S0022112083001950. The paper combines new large-scale measurements with
earlier data, covering plume heights from 3.66 to 50 m and gas flow rates from 0.0002 to
0.59 normal m³/s (abstract), and derives, through an integral plume theory, the entrainment
coefficient and the share of the momentum flux carried by turbulent fluctuations as functions
of the local plume properties.

reference.csv holds no numbers yet: the centreline mean liquid velocity and the plume width
against height for each run are to be digitised from the paper's figures and tables (with the
figure and table numbers). Fannelop & Sjoen's (1980) measurements of the plumes of underwater
blowouts are an alternative, if their data are accessible.

## Set-up
From the paper (to be completed from the full text before the first full run):
* Source: a small gas source on the floor of a deep body of still water; take each run's
  depth (3.66 to 50 m) and normal gas flow rate from the paper.
* Domain: axisymmetric in the mean; model a sector or the full 3D basin wide enough (several
  plume heights) that the return flow does not confine the plume.
* Model: mixture model, dispersed phase air bubbles, Ishii–Zuber drag (distorted bubbles, the
  diameter from the paper or about 3 to 5 mm), transient, RANS (k-ε or SST) with buoyancy,
  gravity on; turbulent Schmidt number 1. Injection as a zone at the source with the gas volume
  flow at the source depth (see Known limitations); the water surface a slip wall with the
  degassing boundary.
* Mesh: at least 10 cells across the plume width at the lowest measured height; refine the
  source region.
* Measured: mean vertical water velocity on the centreline and the plume width against height,
  averaged over a long enough window (the plume wanders).

## Results
None yet. The quick run is a small 2D aerated tank (`bubbles_rise_from_an_aerator_and_leave_through_the_surface`):
3 mm bubbles rise at about 0.23 m/s (Ishii–Zuber, distorted regime), the gas balance closes to
round-off at every step, gas leaves through the degassing surface within 0.8 s, the water rises
over the aerator, and a restart from a checkpoint continues exactly. It does not compare with
the experiment.

## Tolerances
None yet (status not-validated). Target: the centreline velocity within the scatter of the
measurements at each height, away from the source and the surface layer.

## Known limitations
* The model keeps the gas density constant (1 atm): in a 50 m plume the gas volume grows about
  six-fold on the way up. Compare first with the shallow plumes, or set the injected volume flow
  at the mid-depth pressure and record that choice.
* One bubble diameter, no break-up or coalescence; no lift or wall forces (one momentum
  equation): the plume's spreading comes from the turbulence model and the ν_t/Sc_t diffusion of
  the fraction only.
* The surface stays flat (no free surface): the radial surface current is modelled under a slip
  lid.

## How to run
`cargo xtask validate fv-mixture-bubble-plume` (quick tier: the smoke test, seconds). The full
run does not exist yet (several hours of a 3D transient RANS run per plume).

## Sources (clean-room)
* Milgram (1983), J. Fluid Mech. 133, 345–376 (the experiment; abstract read for the ranges).
* Ishii & Zuber (1979), Drag coefficient and relative velocity in bubbly, droplet or
  particulate flows, AIChE J. 25(5), 843–855 (drag of distorted bubbles).
* Manninen, Taivassalo & Kallio (1996), On the mixture model for multiphase flow, VTT
  Publications 288 (the algebraic slip mixture model).
* Schlegel, Hänsch, Krull, Meller & Kota (2025), Comparison of upper boundary treatments for
  bubble column simulations with the two-fluid model, Exp. Comput. Multiphase Flow 7(2), 227–244
  (degassing boundary).
