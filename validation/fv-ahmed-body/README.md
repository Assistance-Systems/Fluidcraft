# Drag and lift of the Ahmed body, 25° and 35° slants (`fv-ahmed-body`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the way most users start: a car in the [wind tunnel template](../../docs/tutorials/01-car-drag-per-part.md), with the
automated mesh at the sizes it picks by itself. The Ahmed body is a simple car whose drag and lift have been measured in several
wind tunnels. What its flow does depends on the slant at the back: at 25° it stays on the slant between two strong vortices, which
gives lift, and at 35° it leaves the slant and the lift is gone. A solver has to get both right. This one gets 25° right and
keeps too much of the lift at 35°, which is why the case counts as *partial*.

## Reference
* W. Meile, G. Brenn, A. Reppenhagen, B. Lechner, A. Fuchs (2011), Experiments and numerical simulations on the aerodynamics of
  the Ahmed body. *CFD Letters* 3 (1), 32–39, [paper](https://www.akademiabaru.com/doc/CFDLV3_N1_P32_39.pdf). The coefficients are
  printed in Figure 4. 40 m/s, a Reynolds number of 2.78 million on the length, an open test section over a ground plate. They
  measured the load on the legs by itself and took it off.
* The shape: S. R. Ahmed, G. Ramm, G. Faltin (1984), Some salient features of the time-averaged ground vehicle wake. SAE Technical
  Paper 840300.

Kind: experiment. For the spread between wind tunnels: Ahmed et al. measured drag coefficients of 0.285 at 25° and 0.260 at 35° at
60 m/s, 5 and 7 % under those of Meile et al.

## Set-up
* The body is 1.044 m long, 0.389 m wide and 0.288 m high, with front edges rounded with 0.1 m and a slant 0.222 m long. It stands
  on four legs 30 mm thick, 50 mm over the ground. `api/tests/bodies/mod.rs` makes it as an STL file with a named surface for the
  nose, the sides, the roof, the floor, the slant, the base and the legs.
* The wind tunnel template with that file, 40 m/s and *Stands on the ground*, and the turbulence model set to k-ω SST. All else is
  as the template makes it: air, 1 % turbulence, 2.5 lengths of the body before it, 6 behind it and 2 beside and over it and a
  ground without friction.
* Standard mesh: the automated mesh untouched. Its *Base size* is 0.209 m, a fifth of the body's length, with cells of 13 mm on
  the body, 52 mm in the wake and 9 wall layers, 5.9 mm in all, with wall functions (median y⁺ 17).
* Finer meshes: *Base size* 0.16 m, for cells of 10 mm on the body, and half the Standard one, for 6.5 mm.
* The measurement had a plate that stood still for a ground. The template's ground has no friction, which is closer to a road
  under a car that drives. The runs marked "stands still" have the boundary *Tunnel sides −Z* set to *Wall*, and those are the
  ones to hold against the measurement. The tests have the template's ground.
* Steady, second order. The tests end when the drag has moved no more than 0.004 and the lift no more than 0.008 over 100
  iterations, and the other runs after 700 iterations. The coefficients are the mean over the last quarter of the
  iterations, on the frontal area without the legs, 0.112 m².

## Results
The code of the version after 0.14.0, run on 1 January 2027, on a processor. The differences are from Meile et al.

| Slant | Cells on the body | Cells | Iterations | Drag coefficient | Lift coefficient |
|---|---|---|---|---|---|
| 25° | 13 mm (Standard) | 139 674 | 183 | 0.317 (+6.1 %) | 0.380 (+10 %) |
| 25° | 6.5 mm | 502 488 | 323 | 0.290 (−3.1 %) | 0.384 (+11 %) |
| 25° | measured | | | 0.299 | 0.345 |
| 35° | 13 mm (Standard) | 138 588 | 496 | 0.338 (+21 %) | 0.237 (+0.233) |
| 35° | 6.5 mm | 499 406 | 537 | 0.302 (+8.1 %) | 0.144 (+0.140) |
| 35° | measured | | | 0.279 | 0.004 |

![Drag and lift, computed and measured](../../results/bodies-in-the-wind/ahmed.png)

At 25° the mesh the program picks by itself has the right flow, with a drag 6 % and a lift 10 % over the measured ones. At 35°
it has 21 % too much drag and a lift of 0.24 where there should be next to none. With half the cell size both come nearer, but
the order of the two slants is still wrong: the one of 35° should have 7 % less drag than the one of 25°, and has 4 % more.

**What keeps the lift at 35°.** The air leaves the middle of the slant, as it should. But along its two side edges stand vortices
that are weak in the wind tunnel, and they pull at the slant. How strong they are hangs on the stream under the body: 2 % more
speed there is 0.15 less lift. On the Standard mesh the gap of 50 mm has four cells in its height. With cells half as large in
that gap alone (315 524 cells in all) the drag is 0.31 and the lift 0.15, about as with half the cell size everywhere. So if the
lift of a car matters to you, give the gap under it a zone of finer cells first. Vortices leave the front legs on those cells, and
the lift swings by 0.02 to each side.

The same body over a ground that stands still, as in the measurement, and with another turbulence model, on the Standard mesh:

| Slant | Ground | Turbulence model | Drag coefficient | Lift coefficient |
|---|---|---|---|---|
| 25° | no friction (the template's) | k-ω SST | 0.317 (+6.1 %) | 0.380 (+10 %) |
| 25° | stands still | k-ω SST | 0.326 (+8.9 %) | 0.408 (+18 %) |
| 25° | stands still | realizable k-ε | 0.347 (+16 %) | 0.440 (+28 %) |
| 25° | measured | | 0.299 | 0.345 |
| 35° | no friction (the template's) | k-ω SST | 0.338 (+21 %) | 0.237 (+0.233) |
| 35° | stands still | k-ω SST | 0.344 (+23 %) | 0.266 (+0.262) |
| 35° | stands still | realizable k-ε | 0.368 (+32 %) | 0.389 (+0.385) |
| 35° | measured | | 0.279 | 0.004 |

**The ground.** A car that drives has a road under it that moves with the air, and in the measurement the plate stood still.
Krajnović and Davidson (2005, [paper](https://research.chalmers.se/en/publication/10437)) computed the same body with large eddies
and found that a floor that moves takes 8 % off the drag and 16 % off the lift. From the measured values that makes about 0.275
and 0.29 at 25°, and those are what a run over the template's ground should come near. Here the template's ground takes 3 % off
the drag and 7 % off the lift at 25°: the same way as theirs and less than half as much.

**The turbulence model.** Realizable k-ε is further off than k-ω SST at both slants. At 25° it has 16 % too much drag and 28 %
too much lift. At 35° the air leaves the middle of the slant with both, but realizable k-ε keeps strong vortices along its side
edges, with a lift of 0.39 and 32 % too much drag: the air runs down the edges at 15 m/s there, and at no more than 8 m/s with
k-ω SST. Others have found it the other way round at 25°. k-ω SST gave about 45 % too little lift in [a comparison of four
models](https://saemobilus.sae.org/content/02-16-04-0028), where realizable and RNG k-ε were within 10 % for both drag and lift,
and on 3.6 million cells it let the flow go over [the whole slant](https://arxiv.org/pdf/2304.11347).

**Against version 0.14.0.** It had a drag of 0.265 and a lift of 0.243 at 25° on the Standard mesh, and 0.286 and 0.038 at 35°.
The last two are nearer to the measurement than now, by two errors that cancelled. The thin cells on the two sides of a sharp
edge counted as one layer then, which made a false suction on the last cells before the edge. Under the rear edge of the floor
it drew 5 % more air through the gap, and that lifted the wake off the slant. On cells of 6.5 mm the lift went on to −0.091. The
edges are right now (`fv/src/grad/edges.rs` has the numbers, against cells that resolve the layer of air at the wall), and at 25°
the lift came nearer with that on both meshes. What is left at 35° is the error that the suction hid.

What each part has of the drag, on the Standard mesh:

| Slant | Nose | Sides | Roof | Floor | Slant | Base | Legs (not in the sum) |
|---|---|---|---|---|---|---|---|
| 25° | 0.040 | 0.018 | 0.009 | 0.011 | 0.142 | 0.097 | 0.059 |
| 35° | 0.041 | 0.018 | 0.009 | 0.011 | 0.164 | 0.095 | 0.059 |

**A slant of 12.5° should have the lowest drag, and on the Standard mesh it has not.** Ahmed et al. measured 0.230 there, at
60 m/s, against 0.285 at 25°. The Standard mesh (141 280 cells, 700 iterations) gives 0.317, 38 % over, and as much as at 25°, with
a lift of 0.152. Version 0.14.0 had 0.282 there. Cells of 6.5 mm (507 406 cells, 500 iterations) give 0.275 and a lift of 0.123.
That is 20 % over the measured drag, and puts this slant before the one of 25° (0.290), by 5 % where the measurement has 19 %.
Meile et al. did not measure this slant, and no test holds it.

## Tolerances
The tests in `api/tests/bodies_in_the_wind.rs` take the mean over the last quarter of the iterations. At 25° the drag may be 0.05
and the lift 0.2 off the values of Meile et al.: wide enough for what the mesh does to the lift, and narrow enough to tell the
flow that stays on the slant from the one that leaves it. At 35° the run is further off than that, a known discrepancy. So the
tests there hold it to what this version gives, a drag within 0.03 and a lift within 0.08 of 0.34 and 0.235 on the Standard mesh
and of 0.30 and 0.145 on cells half as large, and print what was measured beside it. A pass at 35° says that nothing has moved,
not that the answer is right.

## Known limitations
* On a slant of 25° to 35° small things decide whether the flow stays on, as ERCOFTAC's [advice on this
  body](https://www.kbwiki.ercoftac.org/w/index.php/Best_Practice_Advice_AC1-05) says too. Compare two meshes and two models, and
  look at the flow over the slant, before you trust the lift of a car with a slanted tail. A lift where the flow should have left
  the slant is what this case gets wrong.
* The tests have the template's ground, which has no friction. In the wind tunnel it was a plate that stood still.
* One wind speed. No profile of the wake has been compared.

## How to run
`cargo xtask validate fv-ahmed-body` checks the shapes. `--tier standard` runs both slants on the Standard mesh, five and eight
minutes on four cores, and `--tier full` both with half the *Base size*, eight and twenty minutes on the same.

## Sources (clean-room)
The papers and the advice above.
