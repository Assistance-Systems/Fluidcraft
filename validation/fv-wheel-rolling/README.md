# Wheel that rolls along the ground (`fv-wheel-rolling`)

Full write-up: [VALIDATION.md, a wheel that rolls along the ground](../../VALIDATION.md#rotating-parts-a-wheel-that-rolls-along-the-ground).

## Purpose
A wheel on a road is a wall that turns above a wall that slides, with next to nothing between them. The case exercises both at once: **Motion:
Rotating** on the wheel, **Motion: Slides** on the ground, and the film of fluid in the gap, whose friction makes more than half of the drag in
the first of the flows. It also shows what the turning does: a wheel that rolls has a ninth of the lift of one that slides.

## Reference
Published calculations by S. J. Terrington, M. C. Thompson and K. Hourigan (both CC BY 4.0). They solve the flow round the wheel with finite
volumes and the film below it with Reynolds' equation, and put the two together:

* "The inner and outer solutions to the inertial flow over a rolling circular cylinder", J. Fluid Mech. (2023), doi:10.1017/jfm.2023.296: two
  dimensions. Table 2 has the numbers of Merlen and Frankiewicz (2011) and of Houdroge and others (2017) beside its own.
* "Flow over a finite-span circular cylinder rolling along a plane wall: forces and moments", J. Fluid Mech. 1010 (2025) A15,
  doi:10.1017/jfm.2025.329: a wheel as wide as it is high (table 6), and what the film under a wheel of any width adds (equations 2.36).

reference.csv has the numbers, typed in from those tables.

## Set-up
`fv/tests/rolling_wheel.rs`: a cylinder of diameter d, seen from the wheel, so that the stream and the ground come towards it with the speed U.
Laminar, Re = Ud/ν. The lines of cells leave the wheel square to it and come down square to the ground, 24 cells across the gap (34 where the wheel
sheds vortices); the rest is in straight rows. The numbers depend on the size of the room (the drag at Re 60 goes from 6.08 to 5.98 with twice as much
of it), so it is that of the papers: 10 d ahead, 25 d behind and above in two dimensions; 20 d ahead and 50 d behind, above and to the side for the
wheel with ends.

The gap is d/400 at Re 60 and d/100 at Re 100. Its pressure has to settle through a film where friction rules, which the usual damping of a steady
run (0.6) lets it do in some 800 iterations; the tests take 0.7 and 500.

## Results
C_D = D / (½ρU²dW), C_L = L / (½ρU²dW), C_M = M / (¼ρU²d²W) about the axis, in the direction of rolling, for a wheel of width W.

| Wheel | Re | Gap | Cells | C_D | Published | C_L | Published | C_M | Published |
|---|---|---|---|---|---|---|---|---|---|
| Two dimensions, rolls, steady | 60 | d/400 | 7 743 | 6.08 | 6.14 (−0.9 %), 6.01 (+1.2 %) | 1.91 | 1.91 (+0.1 %), 1.87 (+2.4 %) | −4.54 |  |
| Two dimensions, rolls, sheds vortices: means | 100 | d/100 | 19 690 | 3.16 | 3.16 (+0.1 %) | 1.49 | 1.49 (−0.2 %) | −1.57 | −1.57 (−0.2 %) |
| As wide as high, rolls | 100 | d/100 | 139 632 | 2.37 | 2.33 (+1.8 %) | 0.10 |  | −1.53 | −1.47 (+4.6 %) |
| As wide as high, slides | 100 | d/100 | 139 632 | 2.18 | 2.11 (+3.3 %) | 0.92 |  | −0.06 | −0.09 |

The first of two published numbers is that of Terrington and others, the second that of Merlen and Frankiewicz. The lift of the wheel with ends is
not compared: it goes on changing as the gap closes, and the published formula has it for no gap at all.

**The wake.** At Re 100 the wheel in two dimensions sheds a vortex every 14 diameters that it rolls: Strouhal number 0.0724, published 0.0722 (+0.2 %).
The drag, the lift and the moment swing by 0.052, 0.081 and 0.0106 (RMS), published 0.047, 0.077 and 0.0105. The swings need fine cells: on 9 990
they were 13 to 16 % smaller than published, the means 0.7 to 0.9 % off and the Strouhal number 0.0730.
The wheel with ends stays steady at this Reynolds number, as in the paper.

**The ends.** The wheel as wide as it is high has 2 % more drag and 5 % more moment than the paper's formula when it rolls, and finer cells do not
bring them closer: on 268 616 and 517 408 it has 2.5 and 3.7 % more drag and 5.8 and 6.7 % more moment. What is over is most likely friction on the
two flat ends. It gives 0.13 of the drag and 0.15 of the moment here, the latter 10 % more than a wide disk that turns as fast in fluid at rest is
held back by (von Kármán). The paper adds this friction with the factor d/W in front of its integral, for the drag and for the moment (equation 2.11).
With the definitions above, which are the paper's (1.1), and stresses over ρU², as in its integral over the round side (2.10), the factors are 2 d/W
and 4 d/W. The paper also finds the ends' share negligible at Re 200 (section 3.5.2), where the disk in fluid at rest alone gives a moment of 0.097, a
quarter of the 0.39 that the paper has for all that is outside the film. Counted as the paper prints it, the friction on the ends leaves the drag here
−0.9 % and the moment −3.1 % off, and −0.2 and +1.0 % and −2.0 and −1.2 % on the finer cells.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* Laminar, at Reynolds numbers of 60 and 100. A car's wheel runs at some hundred thousand to a million, with a tyre that is pressed flat where it
  stands; nothing here says how well that goes.
* A gap has to be there: the wheel cannot touch the ground. The drag and the moment grow as 1/√G as it closes (from d/100 to d/400 they double for the
  film's share), so a run needs a gap that is chosen, and cells across it.

## How to run
`cargo xtask validate fv-wheel-rolling` runs the steady wheel in two dimensions (17 s on one core), `--tier standard` the wake that sheds
vortices and the wheel with ends (a quarter of an hour each on one core) as well.

## Sources (clean-room)
The two papers above, for their numbers: <https://eng-web77-v02.ocio.monash.edu/publications/pdfs/TeThHo_jfm_2023b.pdf> and
<https://doi.org/10.1017/jfm.2025.329>. The torque on a disk that turns in fluid at rest, 0.616 (π/2) ρR⁴ √(νω³) on each side: T. von Kármán,
"Über laminare und turbulente Reibung", ZAMM 1 (1921), with the number of W. G. Cochran, Proc. Camb. Phil. Soc. 30 (1934).
docs/models/rotating-frames.md.
