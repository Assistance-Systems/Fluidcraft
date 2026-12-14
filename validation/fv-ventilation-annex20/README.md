# IEA Annex 20 two-dimensional ventilated room (Nielsen 1990) (`fv-ventilation-annex20`)

## Purpose
Validation of mixing ventilation, the flow behind most office and meeting-room studies: a plane
wall jet enters under the ceiling, runs along it, turns down the far wall and drives one large
recirculation through the room before the air leaves low on the wall below the supply's
opposite. The case checks how well the RANS models carry a wall jet along a ceiling and how
strong the return flow along the floor is, which set where fresh air reaches and the age of air,
the air change effectiveness and the draught at the occupants. It is one of the most used
benchmarks of room air flow.

## Reference
Specification and data: Nielsen, P. V. (1990), *Specification of a two-dimensional test case*,
International Energy Agency, Energy Conservation in Buildings and Community Systems, Annex 20:
Air Flow Patterns within Buildings, Research Item 1.45, Aalborg University, ISSN 0902-7513
R9040. The measurements are those of Restivo, A. (1979), *Turbulent flow in ventilated rooms*,
PhD thesis, Imperial College, University of London, reported in the specification as profiles
of u/U0.

reference.csv is empty: the profiles are to be taken from the specification before the first
full run. No number is entered from memory. The age of air has no measurement in this case; it
is checked by the exact identity that the air leaving is τn old (see
`fv-ventilation-tracer-decay`) and by a grid study.

## Set-up (planned)
* Geometry (Nielsen 1990): a 2D room of height H = 3.0 m and length L = 3H = 9.0 m; the supply
  is a slot of height h = 0.056 H = 0.168 m at the top of the left wall, the exhaust an opening
  of height t = 0.16 H = 0.48 m at the bottom of the right wall.
* Flow: isothermal, Re = U0 h/ν = 5000, so U0 = 0.455 m/s for air at about 20 °C
  (ν = 1.53·10⁻⁵ m²/s); the inlet's turbulence as the specification gives it.
* Model: steady RANS (k-ω SST, and realizable k-ε for comparison) on a 2D mesh with low y+ at
  the ceiling and the walls (the wall jet's peak sits close to the ceiling), several cells
  across the slot; age of air on (`ventilation.set` with defaults).
* Measured: u/U0 along the vertical lines x = H and x = 2H and along the horizontal lines
  y = H − h/2 (under the ceiling, in the jet) and y = h/2 (over the floor, in the return flow);
  reported: the mean age in the room and in the occupied zone, the age of the air leaving
  against τn, the air change effectiveness and the air exchange efficiency, with a grid study.

## Results
None yet. The quick run is a smoke test of the same layout on a small room
(`a_room_lets_its_air_out_as_old_as_its_time_constant`: 3 m × 2.5 m, 12 × 10 cells, a supply
slot under the ceiling of the left wall and the exhaust at the bottom of the right wall, laminar
and slow so that it settles in a few hundred iterations, with CO2 released by a person): the
nominal time constant is V/Q to round-off, the air leaves τn old within 1 %, the CO2 leaves at
ṁ/(ρQ) within 1 %, and the notes report the air change effectiveness, the air exchange
efficiency, the contaminant removal effectiveness and the occupied zone. It is not the
benchmark.

## Tolerances
None yet (status not-validated). They will be set on the velocity profiles from the first full
run and the scatter of the measurements.

## Known limitations
Not run yet. A 2D RANS run of a wall jet in a room is sensitive to the inlet's turbulence and to
the mesh near the ceiling; the measurements come from a model of finite width, so matching the
return flow along the floor may need a 3D run with the side walls.

## How to run
`cargo xtask validate fv-ventilation-annex20` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Nielsen (1990), Specification of a two-dimensional test case, IEA Annex 20, Research Item
  1.45, Aalborg University, ISSN 0902-7513 R9040.
* Restivo (1979), Turbulent flow in ventilated rooms, PhD thesis, Imperial College, University
  of London.
* Sørensen & Nielsen (2003), Quality control of computational fluid dynamics in indoor
  environments, Indoor Air 13(1), 2–17.
* Chen & Srebric (2002), A procedure for verification, validation, and reporting of indoor
  environment CFD analyses, HVAC&R Research 8(2), 201–216.
* Sandberg (1981), What is ventilation efficiency?, Building and Environment 16(2), 123–135
  (the age of the air leaving).
