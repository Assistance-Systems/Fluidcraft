# Drag and lift of the Ahmed body, 25° and 35° slants (`fv-ahmed-body`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the way most users start: a car in the [wind tunnel template](../../docs/tutorials/01-car-drag-per-part.md), with
the automated mesh at the sizes it picks by itself. The Ahmed body is a simple car whose drag and lift have been measured in
several wind tunnels. What its flow does hangs on the slant at the back: at 25° it stays on the slant between two strong
vortices, which gives lift, and at 35° it leaves the slant and the lift is gone. A solver has to get both right.

## Reference
* W. Meile, G. Brenn, A. Reppenhagen, B. Lechner, A. Fuchs (2011), Experiments and numerical simulations on the aerodynamics
  of the Ahmed body. *CFD Letters* 3 (1), 32–39,
  [paper](https://www.akademiabaru.com/doc/CFDLV3_N1_P32_39.pdf). The coefficients are printed in Figure 4. 40 m/s, a
  Reynolds number of 2.78 million on the length, an open test section over a ground plate. They measured the load on the
  legs by itself and took it off.
* The shape: S. R. Ahmed, G. Ramm, G. Faltin (1984), Some salient features of the time-averaged ground vehicle wake.
  SAE Technical Paper 840300.

Kind: experiment. For the spread between wind tunnels: Ahmed et al. measured drag coefficients of 0.285 at 25° and 0.260 at
35° at 60 m/s, 5 and 7 % under those of Meile et al.

## Set-up
* The body is 1.044 m long, 0.389 m wide and 0.288 m high, with front edges rounded with 0.1 m and a slant 0.222 m long. It
  stands on four legs 30 mm thick, 50 mm over the ground. `api/tests/bodies/mod.rs` makes it as an STL file with a named
  surface for the nose, the sides, the roof, the floor, the slant, the base and the legs.
* The wind tunnel template with that file, 40 m/s and *Stands on the ground*, and the turbulence model set to k-ω SST. All
  else is as the template makes it: air, 1 % turbulence, 2 lengths of the body before it, 6 behind it and 2 beside and over
  it, and a ground without friction.
* Standard mesh: the automated mesh untouched. It asks for cells of 16 mm on the body, and rounding to whole cells makes
  them 16 mm along the wind and 8 mm across it. 10 wall layers, wall functions (median y⁺ 16).
* Finer meshes: *Base size* halved to 0.13 m, for cells of 8 mm, and *Base size* 0.20 m, which rounds to 6 mm. Neither
  has them everywhere: the sides and the floor keep cells of 16 mm on the first, and the roof cells of 13 mm on the second
  ([known limits](../../docs/known-limits.md#meshing)).
* Steady, second order. The coefficients are the mean over the last quarter of the iterations, on the frontal area without
  the legs, 0.112 m².

## Results
FluidCraft 0.13.0, 2000 iterations on the graphics card of a Windows computer. The differences are from Meile et al.

| Slant | Cells on the body | Cells | Drag coefficient | Lift coefficient |
|---|---|---|---|---|
| 25° | 16 × 8 × 8 mm (Standard) | 228 694 | 0.295 (−1.4 %) | 0.292 (−15 %) |
| 25° | 8 mm, sides and floor 16 mm | 223 561 | 0.299 (−0.1 %) | 0.334 (−3.1 %) |
| 25° | 6 mm, roof 13 mm | 619 590 | 0.287 (−3.9 %) | 0.346 (+0.4 %) |
| 25° | measured | | 0.299 | 0.345 |
| 35° | 16 × 8 × 8 mm (Standard) | 227 852 | 0.284 (+1.9 %) | 0.025 (+0.021) |
| 35° | 8 mm, sides and floor 16 mm | 221 783 | 0.290 (+3.9 %) | 0.002 (−0.002) |
| 35° | 6 mm, roof 13 mm | 613 622 | 0.287 (+2.9 %) | **0.324 (+0.320)** |
| 35° | measured | | 0.279 | 0.004 |

![Drag and lift, computed and measured](../../results/bodies-in-the-wind/ahmed.png)

On the mesh the program picks by itself both slants have the right flow: lift at 25° and none at 35°. The drag is within 2 %
and the lift at 25° is 15 % low. Half the *Base size* brings that lift within 3 %.

On the finest of the three meshes the flow stays on the slant at 35°, and the lift is 0.32 where hardly any was measured. The
drag does not show it, since it is still within 3 %. Look at the lift too, or at the flow over the slant.

The lift at 25° hangs on small things. ERCOFTAC's
[advice on this body](https://www.kbwiki.ercoftac.org/w/index.php/Best_Practice_Advice_AC1-05) says that k-ω models with SST tend
to let all of the flow go at 25°, and that a small change in the model, the numerics or the mesh can tip this flow from one
state to the other. Three more runs with the same solver show it:

| Slant 25° | Cells | Drag coefficient | Lift coefficient |
|---|---|---|---|
| Standard mesh, wall layers 7.3 mm thick in all | 228 694 | 0.295 | 0.292 |
| As many cells, wall layers 4 mm thick and thinner still along the edges | 228 814 | 0.310 | 0.167 |
| 8 mm on every wall, from a mesher that splits all wall cells alike and is not in the repository | 323 171 | 0.291 | 0.307 |
| All cells twice as large | 31 282 | 0.388 | 0.022 |
| Measured | | 0.299 | 0.345 |

So do not trust the lift of a slanted tail from one mesh. Look at the wall layers near the edges, and run a finer mesh beside the
first.

**The code after 0.13.0 makes the second of these meshes.** Its mesher lays thinner wall layers on the whole body where two cells near
an edge lean too far. The same runs with the code this case went in with:

| Slant | Cells on the body | Cells | Drag coefficient | Lift coefficient |
|---|---|---|---|---|
| 25° | 16 × 8 × 8 mm (Standard) | 228 814 | 0.309 (+3.3 %) | 0.168 (−51 %) |
| 25° | 8 mm, sides and floor 16 mm | 223 575 | 0.311 (+3.9 %) | 0.362 (+4.8 %) |
| 35° | 16 × 8 × 8 mm (Standard) | 227 992 | 0.319 (+14 %) | 0.034 (+0.030) |
| 35° | 8 mm, sides and floor 16 mm | 221 783 | 0.303 (+8.5 %) | 0.025 (+0.021) |

Another turbulence model tips it as well. Realizable k-ε on the Standard mesh of 0.13.0 has the lift at 25° right (0.354, +2.7 %) with
a drag of 0.307 (+2.5 %). At 35° it lets a part of the flow stay on the slant: a lift of 0.16 and a drag of 0.305 (+9.5 %).

At 35° every run starts with the flow on the slant. On the two coarser meshes it leaves between iterations 200 and 430, and
the lift falls from 0.5 to its final value. A run that ends while the lift still falls has the wrong flow, so the tests wait
until both the drag and the lift have come to rest.

What each part has of the drag, with half the *Base size*:

| Slant | Nose | Sides | Roof | Floor | Slant | Base | Legs (not in the sum) |
|---|---|---|---|---|---|---|---|
| 25° | 0.031 | 0.019 | 0.010 | 0.012 | 0.144 | 0.082 | 0.046 |
| 35° | 0.033 | 0.018 | 0.010 | 0.013 | 0.117 | 0.100 | 0.046 |

With a slant of 12.5° the Standard mesh (231 738 cells) gives a drag coefficient of 0.268 and a lift coefficient of 0.040.
Ahmed et al. measured a drag of 0.230 there, at 60 m/s: the computed one is 17 % high. Meile et al. did not measure this slant,
and no test holds it.

## Tolerances
The tests in `api/tests/bodies_in_the_wind.rs` compare the mean over the last quarter of the iterations with Meile et al. The drag
may be 0.05 off. The lift may be 0.2 off at 25° and 0.1 at 35°: wide enough for what the mesh does to it, and narrow enough to
tell the flow that stays on the slant from the one that leaves it. A pass does not say that the lift is right.

## Known limitations
* The 35° slant on the finest mesh, above. Why the flow stays on the slant there is not known yet. The wall layers are the first
  suspect: up to 60 mm from the edge between the roof and the slant they are a sixteenth as thick as planned (the first is
  0.017 mm, not 0.28 mm), where the two coarser meshes have whole ones. The finest mesh at 25° has the same thin layers, so
  its good lift may be luck.
* The ground has no friction, as the template makes it. In the wind tunnel it was a plate that stood still.
* One wind speed, and k-ω SST but for the two runs with realizable k-ε. No profile of the wake has been compared.

## How to run
`cargo xtask validate fv-ahmed-body` checks the shapes. `--tier standard` runs both slants on the Standard mesh, 12 to 20
minutes each on four cores, and `--tier full` both with half the *Base size*.

## Sources (clean-room)
The papers and the advice above.
