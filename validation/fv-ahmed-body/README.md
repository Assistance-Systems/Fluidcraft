# Drag and lift of the Ahmed body, 25° and 35° slants (`fv-ahmed-body`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the way most users start: a car in the [wind tunnel template](../../docs/tutorials/01-car-drag-per-part.md), with the
automated mesh at the sizes it picks by itself. The Ahmed body is a simple car whose drag and lift have been measured in several
wind tunnels. What its flow does depends on the slant at the back: at 25° it stays on the slant between two strong vortices, which
gives lift, and at 35° it leaves the slant and the lift is gone. A solver has to get both right.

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
* Steady, second order. A run ends when the drag has moved no more than 0.004 and the lift no more than 0.008 over 100 iterations.
  The tests look at that from the start, and the other runs from iteration 500 on. The coefficients are the mean over the last
  quarter of the iterations, on the frontal area without the legs, 0.112 m².

## Results
The code of the version after 0.14.0, run on 26 December 2026, on a processor. The differences are from Meile et al.

| Slant | Cells on the body | Cells | Iterations | Drag coefficient | Lift coefficient |
|---|---|---|---|---|---|
| 25° | 13 mm (Standard) | 139 674 | 785 | 0.265 (−11 %) | 0.243 (−30 %) |
| 25° | 10 mm | 232 556 | 1500 | 0.278 (−6.9 %) | 0.191 (−45 %) |
| 25° | 6.5 mm | 502 488 | 247 | 0.289 (−3.3 %) | 0.279 (−19 %) |
| 25° | measured | | | 0.299 | 0.345 |
| 35° | 13 mm (Standard) | 138 588 | 1086 | 0.286 (+2.5 %) | 0.038 (+0.034) |
| 35° | 10 mm | 231 134 | 500 | 0.285 (+2.1 %) | 0.033 (+0.029) |
| 35° | 6.5 mm | 499 406 | 747 | 0.276 (−1.0 %) | −0.091 (−0.095) |
| 35° | measured | | | 0.279 | 0.004 |

![Drag and lift, computed and measured](../../results/bodies-in-the-wind/ahmed.png)

The same body over a ground that stands still, as in the measurement, and with another turbulence model:

| Slant | Cells on the body | Turbulence model | Drag coefficient | Lift coefficient |
|---|---|---|---|---|
| 25° | 13 mm (Standard) | k-ω SST | 0.283 (−5.5 %) | 0.288 (−17 %) |
| 25° | 13 mm (Standard) | realizable k-ε | 0.320 (+6.9 %) | 0.393 (+14 %) |
| 25° | 6.5 mm | k-ω SST | 0.291 (−2.8 %) | 0.325 (−5.9 %) |
| 25° | measured | | 0.299 | 0.345 |
| 35° | 13 mm (Standard) | k-ω SST | 0.289 (+3.5 %) | 0.065 (+0.061) |
| 35° | 13 mm (Standard) | realizable k-ε | 0.333 (+19 %) | 0.394 (+0.390) |
| 35° | 6.5 mm | k-ω SST | 0.279 (−0.1 %) | −0.032 (−0.036) |
| 35° | measured | | 0.279 | 0.004 |

On the mesh the program picks by itself both slants have the right flow: lift at 25° and hardly any at 35°. The drag is within
12 % and the lift at 25° is a third low. With the ground of the wind tunnel, which stands still, and cells of 6.5 mm the drag at
25° is 3 % and the lift 6 % too low, and at 35° the drag is within 1 % with hardly any lift.

**Smaller cells do not bring the lift steadily nearer.** At 25° it is 0.243 with cells of 13 mm, 0.191 with 10 mm and 0.279 with
6.5 mm. The drag does come nearer.

**How long the runs take to come to rest.** The test with cells of 6.5 mm at 25° ends after 247 iterations. When that run goes on
to 500, the lift is 0.277 and the drag 0.288, so it was at rest. So is the Standard one, which has a lift of 0.241 after 2500
iterations. With cells of 10 mm the rule stopped the run after 802 iterations, with a mean lift of 0.213 that was still falling,
so that one was given 1500. Three runs over the still ground never came to rest and were stopped after 2000 iterations: the two
with realizable k-ε, whose drag swings by 0.003 to each side, and the one at 35° with cells of 6.5 mm, whose drag swings by 0.009
and whose lift swings by 0.04. The means of that one have stood still since iteration 600.

**The ground.** A car that drives has a road under it that moves with the air, and in the measurement the plate stood still.
Krajnović and Davidson (2005, [paper](https://research.chalmers.se/en/publication/10437)) computed the same body with large eddies
and found that a floor that moves takes 8 % off the drag and 16 % off the lift. From the measured values that makes about 0.275
and 0.29 at 25°, and those are what a run over the template's ground should come near.

**The turbulence model.** On the Standard mesh k-ω SST lets the flow go in the lower middle of the slant, which costs lift at 25°.
The model does so in other programs too: it gave about 45 % too little lift in [a comparison of four
models](https://saemobilus.sae.org/content/02-16-04-0028), where realizable and RNG k-ε were within 10 % for both drag and lift,
and on 3.6 million cells it let the flow go over [the whole slant](https://arxiv.org/pdf/2304.11347). Realizable k-ε keeps the
flow on the slant here as well, and its lift at 25° is 14 % too high and its drag 7 %. But it keeps it there at 35° too, where the
measured flow has left: a lift of 0.394 where 0.004 was measured, and 19 % too much drag. So k-ω SST is the one that tells the two
slants apart here, with too little lift at 25°.

**The drag alone does not tell.** Version 0.13.0 had the drag at 35° within 3 % on its finest mesh, with the flow on the slant,
where it should not be: a lift of 0.324 where 0.004 was measured. Look at the lift and at the flow as well.

**Against version 0.13.0.** Its Standard mesh gave a drag of 0.295 and a lift of 0.292 at 25°, nearer to the measurement than now.
With half the base size it gave 0.299 and 0.334, and the code now gives 0.289 and 0.279, nearer to what the template's ground
should give. Most of the change is one correction, to where the solver puts the middle of a thin cell at a wall. The old rule
added lift on each of the five meshes and grounds it was tried on with k-ω SST, and on the Standard mesh that made up for some of
the lift the model loses there.

What each part has of the drag, on the Standard mesh:

| Slant | Nose | Sides | Roof | Floor | Slant | Base | Legs (not in the sum) |
|---|---|---|---|---|---|---|---|
| 25° | 0.031 | 0.020 | 0.009 | 0.012 | 0.117 | 0.076 | 0.056 |
| 35° | 0.032 | 0.019 | 0.010 | 0.012 | 0.116 | 0.097 | 0.056 |

**A slant of 12.5° should have the lowest drag, and on the Standard mesh it has not.** Ahmed et al. measured 0.230 there, at
60 m/s, against 0.285 at 25°. The Standard mesh (141 280 cells) gives 0.282, 23 % over, and that is more than it gives at 25°.
With cells of 6.5 mm (507 406 cells) the drag is 0.257, 12 % over, and less than at 25°, as measured. So take the smaller cells,
which the level *Final* has, to find out which of two shapes has the lower drag. The lift is 0.105 and 0.002. Meile et al. did not
measure this slant, and no test holds it.

## Tolerances
The tests in `api/tests/bodies_in_the_wind.rs` compare the mean over the last quarter of the iterations with Meile et al. The drag
may be 0.05 off. The lift may be 0.2 off at 25° and 0.1 at 35°: wide enough for what the mesh does to it, and narrow enough to
tell the flow that stays on the slant from the one that leaves it. A pass does not say that the lift is right.

## Known limitations
* On a slant of 25° to 35° small things decide whether the flow stays on, as ERCOFTAC's [advice on this
  body](https://www.kbwiki.ercoftac.org/w/index.php/Best_Practice_Advice_AC1-05) says too. The size of the cells, the ground and
  the turbulence model each move the lift at 25° by 0.05 to 0.11 here. Compare two meshes and two models, and look at the flow
  over the slant, before you trust the lift of a car with a slanted tail.
* The tests have the template's ground, which has no friction. In the wind tunnel it was a plate that stood still.
* One wind speed. No profile of the wake has been compared.

## How to run
`cargo xtask validate fv-ahmed-body` checks the shapes. `--tier standard` runs both slants on the Standard mesh, five and eight
minutes on four cores, and `--tier full` both with half the *Base size*, eight and twenty minutes on the same.

## Sources (clean-room)
The papers and the advice above.
