# Displacement ventilation in an office with occupants (Yuan et al. 1999) (`fv-ventilation-displacement-office`)

## Purpose
Validation of displacement ventilation, where buoyancy does the work: air a little cooler than
the room comes in slowly low on a wall, spreads over the floor, and rises in the plumes of the
people, computers and lamps, which carry the heat and the contaminants they give off up to an
exhaust in the ceiling. The room stratifies, warm and stale above, cool and fresh below. The
case checks what the comfort and air quality results of FluidCraft rest on in such a room: the
vertical temperature gradient, the slow air speeds near the floor (draught at the ankles), the
plumes over heat sources, and how a tracer released by the occupants is carried up and out
(contaminant removal effectiveness above 1, unlike in mixing ventilation).

## Reference
Experiment: Yuan, X., Chen, Q., Glicksman, L. R., Hu, Y. & Yang, X. (1999), *Measurements and
computations of room airflow with displacement ventilation*, ASHRAE Transactions 105(1),
340–352. An office-sized test chamber with displacement ventilation, two occupants simulated by
heated bodies, computers and overhead lamps; measured air temperature, air speed and tracer-gas
concentration at several positions, from floor to ceiling.

A second candidate with a thermal manikin, if the room-scale profiles are not enough to check
the flow near a person: Nielsen, P. V., Murakami, S., Kato, S., Topp, C. & Yang, J.-H. (2003),
*Benchmark tests for a computer simulated person*, Aalborg University, Indoor Environmental
Engineering (the CSP benchmark).

reference.csv is empty: the chamber's dimensions, heat loads, supply and the measured profiles
are to be taken from the paper before the first full run. No number is entered from memory.

## Set-up (planned)
* Geometry, heat sources, diffuser and exhaust as in the paper; the occupants and computers as
  heated blocks with their measured heat output, the lamps as heat fluxes on their surfaces.
* Model: steady RANS with heat and Boussinesq buoyancy (k-ω SST), low y+ on the heated surfaces
  and the walls (the advisor's `bp.ventilation.heated_walls`), the measured wall temperatures or
  surface-to-surface radiation between the surfaces (much of the lamps' and computers' heat
  reaches the room by radiation).
* The tracer gas as a gas of the mixture (`species.add`), released where the paper releases it
  (`release.set`), reported as the contaminant (`ventilation.set` with `contaminant`); comfort
  with the occupants' activity and clothing (`comfort.set`), the occupied zone of seated people
  (`occupied_zone.set`, 1.1 m).
* Measured: the vertical profiles of air temperature, air speed and tracer concentration at the
  paper's positions; reported: PMV, PPD, the draught rate near the floor, the contaminant
  removal effectiveness and the air change effectiveness in the occupied zone.

## Results
None yet. The quick run is a smoke test of the comfort chain
(`a_heated_room_reports_comfort_and_condensation`: a 3 m × 2.5 m 2D room at 295 K with buoyancy,
supply at 290 K and a window at 283 K): PPD follows PMV, the draught rate stays within 0 to
100 %, the operative temperature is the mean of the air and mean radiant temperatures in still
air, the mean radiant temperature next to the cold window is more than 1 K below the one next
to the opposite wall, and the window, colder than the dew point of room air at 50 %, is reported
wet. It is not the experiment.

## Tolerances
None yet (status not-validated). They will be set on the profiles from the first full run and
the measurements' uncertainty.

## Known limitations
Not run yet. The occupants are heated blocks: FluidCraft has no model of a person (breathing,
the shape of a body, its skin temperature), so the flow close to them is approximate; the CSP
benchmark above is the case for that. Comfort results take the local air at each point as if no
one stood there.

## How to run
`cargo xtask validate fv-ventilation-displacement-office` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Yuan, Chen, Glicksman, Hu & Yang (1999), ASHRAE Transactions 105(1), 340–352.
* Nielsen, Murakami, Kato, Topp & Yang (2003), Benchmark tests for a computer simulated person,
  Aalborg University.
* ISO 7730:2005 (PMV, PPD, draught rate); ANSI/ASHRAE Standard 55 (occupied zone).
* Etheridge & Sandberg (1996), *Building Ventilation: Theory and Measurement*, Wiley
  (displacement ventilation, contaminant removal effectiveness).
