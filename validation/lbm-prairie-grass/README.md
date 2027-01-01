# Gas in the wind over flat land, on a lattice (`lbm-prairie-grass`)

## Purpose
Gas that leaks out near the ground goes along with the wind, and the eddies of the wind lift it off the ground and spread it.
This case checks that in the lattice Boltzmann solver with the [gusts of the wind](../../docs/models/gusts.md)
([Smoke, gas and heat](../../docs/models/lattice-gas.md)): how much gas there is at each height 100 m down the wind of a leak.

## Reference
Project Prairie Grass, the field trial that much of what is known of gas in the wind stands on. In July and August 1956, five miles
northeast of O'Neill in Nebraska, sulphur dioxide was let out 0.46 m above mown grass for ten minutes at a time. It was measured at
600 places down the wind, and on six masts 100 m away at nine heights up to 17.5 m.

* M. L. Barad (ed.) (1958), *Project Prairie Grass, a field program in diffusion*, volumes I and II. Geophysical Research Papers 59,
  Air Force Cambridge Research Center. Its tables are at
  [harmo.org](https://harmo.org/jsirwin/PrairieGrassDiscussion.html).
* The numbers of run 57 as J. D. Wilson has them for the course
  [EAS 471 at the University of Alberta](https://www.eas.ualberta.ca/jdwilson/EAS471_16/eas471_2016_LSforPPG_scored_lab3.pdf): the gas
  added up across the wind, over what was let out and by the friction velocity. The readings of the six masts in table 5.3 of the
  report have the same shape.

Run 57 had a wind of 9 m/s at 10 m and air that was nearly neutral (Obukhov length −239 m). With that wind the profile adds up to
0.88 of what was let out: grass takes up sulphur dioxide. In the run nothing is taken up, so it should lie about a tenth higher.

Kind: experiment.

## Set-up
* Flat land 142 m long and 36 m wide, with 36 m of air over it, in cells of 1 m. The two sides and the top are mirrors.
* The wind over land with a roughness length of 5.8 mm and a friction velocity of 0.5 m/s, which is 9.1 m/s at 10 m, with the
  [gusts](../../docs/models/gusts.md) of such land. The ground is a wall with the same roughness length and takes from the wind what
  the land does.
* Large-eddy simulation (Smagorinsky) with the cumulant collision. The eddies that are smaller than a cell spread the gas with a
  turbulent Schmidt number of 0.7.
* The gas comes out of four cells round the nozzle, in the lowest layer, 20 m from the inlet. It weighs what air does, and there
  is so little of it that it does not push the wind.
* A tunnel needs a part: a wall one cell high and eight wide stands 8 m behind the masts, where the gas has been measured.
* The wind goes through the tunnel eight times, and the mean is over the last six of them.

## Results
Run 2026-12-26 on the processor. What the gas adds up to across the wind, by the friction velocity and over what is let out, 100 m
down the wind:

| Height | Measured, 1/m | On the lattice, 1/m | Of the measured |
|---|---|---|---|
| 0.5 m | 0.0117 | 0.0129 | 1.10 |
| 1.0 m | 0.0112 | 0.0124 | 1.11 |
| 1.5 m | 0.0106 | 0.0120 | 1.13 |
| 2.5 m | 0.0086 | 0.0106 | 1.23 |
| 4.5 m | 0.0055 | 0.0072 | 1.30 |
| 7.5 m | 0.0024 | 0.0034 | 1.39 |
| 10.5 m | 0.0011 | 0.0012 | 1.09 |
| 13.5 m | 0.00045 | 0.00030 | 0.66 |
| 17.5 m | 0.00011 | 0.00007 | 0.60 |

All of the gas goes by the masts (0.996 of it), where in the field a tenth or more had been taken up by the grass. The mean height
of the gas is 3.8 m, and 3.9 m was measured. There is a little too much of it in the middle of the plume and too little at its top.

## Tolerances
All that is let out goes by the masts, within 10 %. Up to 10.5 m there is 0.8 to 1.7 times the measured, and in the thin top of the
plume over that, where a hundredth of what is at the ground is left, it is within a factor of three. A model of gas in the wind is
called good when its mean is within some 30 % of the measured and it scatters by about a factor of two
([Chang & Hanna 2004](https://doi.org/10.1007/s00703-003-0070-7), *Meteorology and Atmospheric Physics* 87, 167–196).

## Known limitations
* One wind over one kind of land, and gas that weighs what air does.
* An eddy near the ground is about as large as its height over it, a metre or less in the lowest layers. Cells of 1 m do not have
  those, and what is let out is spread over the lowest cell from the start. Cells of 2 m are too large: 75 m down the wind there was a
  quarter too little gas at the ground and up to twice too much between 5 and 11 m.
* A run has luck in it: with a mean over 2.4 passes of the wind, its first and its second half differed by a factor of 1.6 at the
  ground. Six passes leave some 15 %.

## How to run
`cargo xtask validate lbm-prairie-grass --tier quick` (seconds) adds up what was measured, and `--tier full` runs the wind (an hour
and a half on two cores).
