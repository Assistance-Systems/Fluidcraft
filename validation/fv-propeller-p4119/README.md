# Ship propeller DTMB P4119 in open water (`fv-propeller-p4119`)

Full write-up: [VALIDATION.md, a ship propeller in open water](../../VALIDATION.md#rotating-parts-a-ship-propeller-in-open-water-dtmb-p4119).

## Purpose
Thrust and torque of a propeller in open water are the first thing asked of a propeller
calculation. P4119 is the usual test: three blades without skew or rake, measured at the David
Taylor Model Basin, with a geometry that is published in full. It exercises the rotating zone
(frozen rotor), rotational periodic sides, a stream along the axis and the pressure on thin,
twisted blades.

## Reference
Thrust and torque coefficients K_T = T / (ρ n² D⁴) and K_Q = Q / (ρ n² D⁵) against the advance
ratio J = V / (n D), typed in from papers that quote the measurements (reference.csv says which).
At the design point J = 0.833 there are two measurements, 3 % apart in thrust. The point at
J = 0.889 lies some 4 % above a smooth curve through the others.

## Set-up
`fv/tests/propeller_open_water.rs`: one blade's sector of 120° with rotational periodic sides, in
a rotating zone that holds all of the water, at 10 revolutions a second and the Reynolds number
of the later measurement (V D / ν = 7.7e5 at J = 0.833). The blade is built from the published
chord, pitch, thickness and camber, with 20, 34 or 48 cells along each side of its section and the
first cells at y+ about 1, and is cut off at 99 % of the radius, where its chord closes. The hub runs through
the whole domain; the outer wall, 4 R out, slides along with the stream. k-ω SST.

## Results
With the version after 0.14.0, k-ω SST, 217 152 cells:

| J | K_T | measured | | 10 K_Q | measured | |
|---|---|---|---|---|---|---|
| 0.5 | 0.299 | 0.285 | +5 % | 0.485 | 0.479 | +1 % |
| 0.833 | 0.147 | 0.146 | 0 % | 0.288 | 0.280 | +3 % |
| 0.889 | 0.122 | 0.130 | −6 % | 0.254 | 0.266 | −5 % |
| 1.1 | 0.031 | 0.031 | −3 % | 0.111 | 0.105 | +6 % |

At the design point (J = 0.833) the thrust is 0.4 % over and the torque 3 % over the measurement
made at the same Reynolds number. Another program with the same model ends near the same numbers there
on 37.6 million cells, so what is left is the model and not the grid
([The write-up](../../VALIDATION.md#rotating-parts-a-ship-propeller-in-open-water-dtmb-p4119) has
both grid studies). Above the design point the thrust falls faster than measured. At J = 1.1 the
3 % are 0.001 in K_T, which is what 0.002 in J makes.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* The hub is a plain cylinder from end to end, without the fairing of the measured propeller.
* The measurements are at a model's Reynolds number, where part of the blade's boundary layer is
  laminar; k-ω SST takes it as turbulent from the nose on.
* The tip vortex leaves the blade on a grid that gets coarser behind it, so its core is not
  resolved, and nothing here checks it. Cavitation is not in the runs.

## How to run
`cargo xtask validate fv-propeller-p4119` (about half a minute of processor time), `--tier standard`
(four advance ratios on 74 324 cells, and the design point with the curvature correction, about a quarter
of an hour on four processors), `--tier full` (the four ratios on 217 152 cells and with the correction, the
transition equation, and the design point on three grids, about an hour and a quarter on four processors).
A single run: `cargo xtask validate fv-propeller-p4119:blade-three-grids`; `case.toml` has the names.

## Sources (clean-room)
* The section: D. T. Valentine, "The effect of nose radius on the cavitation-inception
  characteristics of two-dimensional hydrofoils", Naval Ship Research and Development Center,
  1974, AD 785834, table 1, <https://apps.dtic.mil/sti/pdfs/AD0785834.pdf>.
* Chord, pitch, thickness and camber, and the measurements at J = 0.833: table 2 and 3 of
  <https://arxiv.org/pdf/2104.13363>.
* The measurements at the other advance ratios: table 7 of
  <https://alichamkha.net/wp-content/uploads/2023/03/817.pdf>.
* The same propeller with k-ω SST and with a transition model in the program ReFRESCO: J. Baltazar,
  D. Melo and D. Rijpkema, "Analysis of the blade boundary-layer flow of a marine propeller with
  RANSE", MARINE 2019, Gothenburg, slides 13 and 21,
  <https://www.slideshare.net/JoaoBaltazar2/analysis-of-the-blade-boundarylayer-flow-of-a-marine-propeller-with-ranse>
  (numbers only, no code).
* docs/models/rotating-frames.md.
