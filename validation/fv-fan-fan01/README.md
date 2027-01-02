# Axial fan in its duct (`fv-fan-fan01`)

Full write-up: [VALIDATION.md, an axial fan in its duct](../../VALIDATION.md#rotating-parts-an-axial-fan-in-its-duct-fan-01).

## Purpose
Pressure rise and shaft power of a low-pressure axial fan, the kind that cools a radiator or
moves air through a building. It exercises a rotating zone (frozen rotor) with walls at rest
inside it, the flow through the gap at the blades' tips, rotational periodic sides and a duct that
opens into a room.

## Reference
FAN-01, an open benchmark (CC BY 4.0) with the fan's CAD model, its characteristic measured in an
ISO 5801 inlet test chamber, and velocities by laser Doppler in a plane in front of the blades and
one behind them. characteristic.csv and velocities.csv have the numbers used here; the velocities
are means over the circumference.

## Set-up
`fv/tests/ducted_fan.rs`: one of the nine blades in a sector of 40° with rotational periodic sides.
Air is drawn through a bell mouth into a duct of 500 mm, passes the rotor (hub 248 mm, tip circle
495 mm, 1486 rpm) and leaves through a short diffuser into a room. The blade is built from chord
and stagger at twelve radii and a section, all cut from the CAD model. The gap of 2.5 mm has 7
cells across on the grid of 120 000. The rise is from the total pressure of the air drawn in to
the room's static pressure. k-ω SST, first cells at y+ about 1 on the blades.

## Results
With the version after 0.14.0, k-ω SST, 119 884 cells, rise from the total pressure
drawn in to the room's static pressure:

| Flow, m³/s | Rise, Pa | measured | | Power, W | measured | | Efficiency, % | measured |
|---|---|---|---|---|---|---|---|---|
| 1.19 | 161 | 138 | +17 % | 334 | 314 | +6 % | 57 | 52 |
| 1.31 | 146 | 134 | +9 % | 334 | 328 | +2 % | 57 | 53 |
| 1.36 | 140 | 130 | +8 % | 334 | 331 | +1 % | 57 | 53 |
| 1.40 | 137 | 126 | +8 % | 338 | 333 | +1 % | 57 | 53 |
| 1.45 | 139 | 121 | +15 % | 347 | 332 | +4 % | 58 | 53 |
| 1.49 | 142 | 116 | +23 % | 360 | 331 | +9 % | 59 | 52 |
| 1.70 | 98 | 86 | +14 % | 343 | 314 | +9 % | 49 | 47 |
| 1.91 | 36 | 43 | −15 % | 295 | 273 | +8 % | 24 | 30 |

From 1.19 to 1.70 m³/s the rise is 8 to 23 % too high, and at 1.91, near free delivery, 6 Pa (15 %)
too low. The power is 1 to 9 % too high throughout. At 1.36 and 1.45 m³/s the measured numbers are
read off between two points. A run goes on until rise and power stand still within 0.2 % for 200
iterations, which takes 850 of them at 1.70 m³/s, and for 4000 at most. At 1.36 and 1.40 m³/s it
reaches that limit, with the rise within 1 Pa for the last 800. At the design flow the transition
equation (k-ω SST + γ) brings the rise to 129 Pa (+2 %) and the power to 337 W (+1 %). On 354 752
cells the rise is 129 Pa (+2 %) and the power 329 W (−1 %). [The
write-up](../../VALIDATION.md#rotating-parts-an-axial-fan-in-its-duct-fan-01) has the grids and what
other programs give.

With the curvature correction, which the advisor suggests for all that turns, the rise there is
131 Pa (+4 %) and the power 332 W (0 %). On 354 752 cells it brings the rise under the measurement,
to 118 Pa (−7 %), and the power to 319 W (−4 %). [More on
it](../../VALIDATION.md#rotating-parts-with-the-curvature-correction).

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* The heights of the two planes the velocities were measured in are not tied to the CAD model's
  origin in the data set. They are taken where they fit between the blades' edges, 70 mm apart.
* The chamber's own flow is not in the runs: in front of the bell mouth a cylinder of stream
  leads the air in.
* The struts and the motor's mount behind the rotor are left out.

## How to run
`cargo xtask validate fv-fan-fan01` (about 40 seconds of processor time), `--tier standard` (the design
flow on 119 884 cells without and with the curvature correction, about three quarters of an hour on four
processors), `--tier full` (all eight flows without and with the correction, the transition equation,
the design flow on four grids and the finest of them with the correction, about eleven and a half hours
on four processors). A single run is quicker: `cargo xtask validate fv-fan-fan01:sector-four-grids`
takes three and a half hours of these. `case.toml` has the names.

## Sources (clean-room)
* F. Krömer, C. Junger, S. Becker, M. Kaltenbacher, F. Czwielong and S. Schoder, "FAN 01
  Benchmark: Low pressure Axial Fan in a short Duct", data set, version 5, 2026,
  <https://zenodo.org/records/20037409> (CC BY 4.0).
* S. Schoder and F. Czwielong, "Dataset FAN-01: Revisiting the EAA Benchmark for a low-pressure
  axial fan", 2022, <https://arxiv.org/abs/2211.12014>.
* F. Zenger, C. Junger, M. Kaltenbacher and S. Becker, "A benchmark case for aerodynamics and
  aeroacoustics of a low pressure axial fan", SAE Technical Paper 2016-01-1805, 2016.
* docs/models/rotating-frames.md.
