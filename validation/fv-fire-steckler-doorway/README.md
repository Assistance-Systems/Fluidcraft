# Fire-induced flows through a compartment's doorway (Steckler, Quintiere & Rinkinen 1982) (`fv-fire-steckler-doorway`)

## Purpose
Validation of the exchange flow a fire drives through a room's opening: hot smoke flows out
through the upper part of the doorway, fresh air in through the lower part. It checks buoyancy
with the ideal-gas density, the fire's heat as a source, the hot upper layer that forms in the
room, and an opening to the surroundings at their pressure: the velocity and temperature
profiles in the doorway, the neutral plane's height, and the mass flows in and out.

## Reference
Steckler, K. D., Quintiere, J. G. & Rinkinen, W. J. (1982), *Flow Induced by Fire in a
Compartment*, NBSIR 82-2520, National Bureau of Standards, Washington, DC. Also: Steckler,
Quintiere & Rinkinen, Flow induced by fire in a compartment, *Proceedings of the Nineteenth
Symposium (International) on Combustion*, The Combustion Institute, 1982, 913–920.

A methane burner at the floor of a room of about 2.8 m × 2.8 m × 2.18 m (high), with a doorway
or a window of varied width; the burner's power and position were varied between the tests.
Velocities (bidirectional probes) and temperatures (thermocouples) were measured across the
opening, with the room's gas temperatures.

reference.csv is empty: the tests' set-ups (room, opening, burner power and position) and the
measured doorway profiles, neutral plane heights and mass flows are still to be digitised from
the report's tables and figures. The room's size above is to be checked against the report
then; no number is entered from memory.

## Set-up (planned)
* Domain: the room with its doorway, and a block of the surroundings outside the doorway
  (open at the surroundings' pressure, at least a doorway's height from it, so that the fixed
  pressure does not act on the flows through the opening).
* Fire: a burner fire on the burner's floor patch, constant power, methane preset.
* Model: transient to a steady state (or steady), ideal-gas density, gravity on; k-ω SST;
  radiation on (discrete ordinates) with wall heat transfer, as the walls heat up.
* Mesh: D*/δx of 10 or more at the fire; several cells across the doorway's width and height.
* Measured: velocity and temperature profiles across the doorway's centreline; the neutral
  plane's height; the mass flows in and out.

## Results
None yet. The quick run is a smoke test (`transient_fire_in_a_room_puts_in_its_smoke_mass_and_heat`:
a 1 kW fire in a small 2D room with a vent puts in exactly its heat and its products, and the
room's mass gain and the vent's outflow add up to the fuel burned), not the experiment.

## Tolerances
None yet (status not-validated). They will be set from the experiment's stated uncertainty
when the data is digitised.

## Known limitations
Not run yet. Needs the digitised data and a 3D mesh of the room and the surroundings
(standard tier).

## How to run
`cargo xtask validate fv-fire-steckler-doorway` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Steckler, Quintiere & Rinkinen (1982), NBSIR 82-2520, National Bureau of Standards.
* Steckler, Quintiere & Rinkinen (1982), Proc. 19th Symposium (International) on Combustion,
  913–920.
* U.S. NRC & EPRI (2007), NUREG-1824 / EPRI 1011999, vol. 7 (D*/δx for the mesh).
