# Three-fluid dam break: silicone oil and salt water side by side under air, Furuya et al. (2014) (`vof-three-phase-dam-break`)

Status: **not validated** — a skeleton. The case is described and its reference named; no
FluidCraft run of the reference's vessel exists yet. The quick tier runs the three-fluid
dam-break smoke test.

## Purpose
Two immiscible liquids released side by side under air: when the partition between them is
withdrawn, the heavier salt water runs under the silicone oil and the oil over the salt water,
a lock exchange under a free surface, while the free surface above them stays nearly flat.
The case tests the more-fluids model of the VOF solver (docs/models/multiphase-vof.md) in
motion: three fluids moving together, an interface between two liquids of close density
driven by the reduced gravity g′ = g Δρ/ρ, a very viscous liquid next to a thin one, and the
free surface on top. It is the moving counterpart of `vof-three-layer-column`.

## Reference
M. Furuya, Y. Oka, M. Satoh, S. Lo, T. Arai, *Experiments and volume-of-fluid (VOF)
simulations of a three-fluid dam-break*, WIT Transactions on Engineering Sciences 83 (Heat
Transfer XIII), WIT Press, 2014, 363–374, doi:10.2495/HT140321.

Experiment: a vessel 96 mm wide, 71 mm deep and 102 mm high; silicone oil (linear PDMS,
kinematic viscosity 200, 1000 or 5000 mm²/s) in the left half and an NaCl solution (10 or
20 wt %, dyed) in the right half, both 45 mm deep, air above; a 0.5 mm partition at mid-width
withdrawn vertically. Four synchronised cameras (top, front, left, right). Reported: the
interfaces at 0, 2, 4, 6, 8, 10 and 30 s for the 200 and 5000 mm²/s oils (Figures 2–5), the
authors' own VOF simulation against the experiment for 5000 mm²/s and 10 wt % (Figure 6), and
the leading-edge position against the contact angle and the interfacial tension (Figures 7
and 8). The data are given in figures only (no tables of measurements); the oil's properties
are in the paper's Table 1. The interfacial tension of oil and salt water was not measured
(the authors' simulations take 0.024 N/m); the contact angle of the salt water on the walls
was about 90°.

What to compare: the position of the salt water's leading edge along the bottom and of the
oil's along the top, against time, for the 5000 mm²/s oil with 10 wt % salt water first; the
interface shapes on the front view's centreline at the reported times. reference.csv is empty
until the figures are digitised.

A related report by the same group on the spatial scaling of interfacial tension and contact
angle in a three-fluid dam break is listed in CiNii ("Spatial Scaling Effect of Interfacial
Tension and Contact Angle on Interfacial Motion in Three-Fluid Dam Break"); it has not been
read for this case and may add larger vessels. F. Garoosi, T. Mahdi (2022), Colloids and
Surfaces A 648, 129313, give code-to-code three-fluid benchmarks (a three-fluid
Rayleigh–Taylor instability, a rising bubble) for later cases.

## Set-up
* Vessel: closed box 96 mm (x) × 71 mm (y) × 102 mm (z), walls all round, gravity 9.81 m/s²
  along −z. A 2D slice of 96 mm × 102 mm (x–z) for a first comparison of the centreline, then
  the full 3D vessel (the reference shows the walls matter).
* Materials: *Salt water* and *Silicone oil* with the densities and viscosities of the
  reference's Table 1 (NaCl solutions of 10 and 20 wt % are roughly 1070 and 1150 kg/m³ at
  20 °C, PDMS oils roughly 970 kg/m³: check against the paper), *Air*.
* Physics: free surface with the salt water as the liquid (it is the heaviest) and air as the
  gas; *More fluids* with the silicone oil in between. Initial conditions uniform at rest (no
  calm water), so the domain starts as air and the starts place the liquids:

  ```json
  {"physics": "Fluid", "liquid": "Salt water", "gas": "Air",
   "multiphase": {"fluids": ["Silicone oil"],
                  "start": [{"material": "Silicone oil", "region": {"type": "box", "min": [0, 0, 0], "max": [0.048, 0.071, 0.045]}},
                            {"material": "Salt water", "region": {"type": "box", "min": [0.048, 0, 0], "max": [0.096, 0.071, 0.045]}}]}}
  ```
* Laminar (the oil's Reynolds number is of order one), transient, automatic time step, to
  30 s. The partition's withdrawal is not modelled: the liquids start free at t = 0.
* Mesh: at least 5 cells across the thinnest layer the flow makes; 1 mm cells (96 × 102 in
  2D) for a first run, then 0.5 mm.

## Results
None yet.

## Tolerances
None asserted yet; tolerances.toml lists the targets.

## Known limitations
No surface tension and no contact angle in the model: the reference shows both shift the
leading edge, the more so with the thinner oil, so the 200 mm²/s case is expected to differ
until they are modelled; compare the 5000 mm²/s case first. The liquids do not mix (fine for
oil and salt water). See docs/models/multiphase-vof.md.

## How to run
`cargo xtask validate vof-three-phase-dam-break` runs the quick tier:
`cargo test -p fluidcraft-fv --test vof_multiphase three_fluid_dam_break` (about 2 s).

## Sources (clean-room)
* M. Furuya, Y. Oka, M. Satoh, S. Lo, T. Arai (2014), as above.
* T. B. Benjamin, *Gravity currents and related phenomena*, J. Fluid Mech. 31 (1968) 209–248.
* J. E. Simpson, *Gravity Currents in the Environment and the Laboratory*, 2nd ed., Cambridge
  University Press, 1997.
* F. Garoosi, T. Mahdi, *New benchmark problems for validation and verification of
  incompressible multi-fluid flows based on the improved Volume-Of-Fluid (VOF) method*,
  Colloids and Surfaces A 648 (2022) 129313.
