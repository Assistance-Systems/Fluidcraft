# Paddle in thick liquids (`fv-stirred-tank-paddle`)

Full write-up: [VALIDATION.md, a paddle in thick liquids](../../VALIDATION.md#rotating-parts-a-paddle-in-thick-liquids).

## Purpose
Two flat blades on a shaft stir a round tank without baffles: syrup, paint, polymer. How much power that takes says how thick the liquid is as much as
how large the paddle is. In thick liquid it goes to friction alone and the power number falls as one over the Reynolds number; thinner liquid is thrown outwards by the
blades and round the tank, and more power goes into that. `fv-stirred-tank-rushton` and `vof-stirred-tank-vortex` stir water, whose friction
counts for little. Here friction on blades with sharp edges is what is asked for, in the frame that goes round with them, on a slice of half a
turn whose cut goes through the blades.

## Reference
Two formulas for the power number N_P = P/(ρN³d⁵) of a paddle in a tank without baffles, both made from measurements:

* From thick to thin liquids, for paddles of any size with any number of blades: Kamei and others, "Power Correlation for Paddle Impellers in Spherical and Cylindrical Agitated
  Vessels", Kagaku Kogaku Ronbunshu 21 (1995) 41–48, as printed in table 1 of Y. Kato, Y. Tada, Y. Takeda, Y. Hirai and Y. Nagatsu, "Correlation of Power
  Consumption for Propeller and Pfaudler Type Impellers", J. Chem. Eng. Japan 42 (2009) 6–9.
* For the thickest liquids alone, where N_P Re is one number: S. Hiraoka, I. Yamada, N. Doi, H. Takeda, A. Kawai, Y. Usui and R. Ito, "General Correlation Method of Power
  Consumption in Agitated Vessels" (Nagoya Institute of Technology, 1974), eq. 9, made from what Nagata and others measured with paddles of two blades.

For this paddle the first gives N_P Re = 36.4 in the thickest liquids and the second 31.1, so formulas like these are some 15 % apart. The papers show how well they meet the measurements in
figures and give no number for it. reference.csv has the values, and `formula` and `thickest` in the test work them out.

## Set-up
`fv/tests/stirring_paddle.rs`: a tank 1 m across and as deep, with the paddle halfway down: d = 0.5 m across, with upright blades 0.1 m high, on a shaft of 60 mm
that goes up through the surface. The blades have no thickness. Half the tank is in the grid, from one blade to the other, and the cut through
the axis is joined as a rotational periodic pair. The whole of it is solved in the frame that goes round with the paddle (frozen rotor, steady),
in which the tank's own wall goes backwards. The surface is flat and without friction.

Laminar, Re = ρNd²/μ from 1 to 100. Three grids: 15 818, 45 888 and 125 460 cells, with cells of 8.6, 6 and 4.3 mm at the blades' edges.

## Results
The power number from the torque on the blades and the shaft, and in brackets how far it is from the formula of Kamei and others.

| Re | 15 818 cells | 45 888 cells | 125 460 cells | Kamei and others | Hiraoka and others |
|---|---|---|---|---|---|
| 1 | 31.8 (−13 %) | 32.5 (−11 %) | 32.9 (−10 %) | 36.4 | 31.1 |
| 10 | 3.89 (−12 %) | 3.97 (−11 %) | 4.02 (−9 %) | 4.45 | |
| 100 | 1.86 (+8 %) | 1.83 (+6 %) |  | 1.73 | |

In the thickest liquid the calculation lies between the two formulas: 10 to 13 % under the one for all liquids and 2 to 6 % over the one for thick liquids alone. The first has N_P Re rise by 22 % from Re 1 to
Re 10, where the liquid begins to be thrown outwards, and so has the calculation (from 32.5 to 39.7 on 45 888 cells). At Re 100, where most of the power goes into that flow, the calculation is 6 to 8 % over the formula.

The three grids point to about 33.6 at Re 1 and 4.1 at Re 10 for endlessly fine cells: 7 to 8 % under the formula of Kamei and others, and at Re 1 8 % over that of Hiraoka and others. With cells of 3 mm at the blades' edges alone the power at Re 1 is 1 % higher than with 6 mm.

What the tank's wall and bottom take up is 2 to 6 % less than what blades and shaft put in. It settles last: the tests stop when blades and shaft are within 0.3 % of the numbers above, and then
the tank is 6 to 8 % behind them.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* Formulas for paddles of all sizes, not a measurement of this one. They do not say how thick the blades were, and these have no thickness.
* Laminar and steady. From a Reynolds number of some hundreds on the flow behind the blades is no longer steady.
* The blades' edges are sharp: the friction there grows without bound as the edge comes nearer, so the power comes up to its end value with the
  cells' size and not with its square.
* A steady run's answer hangs a little on how hard its iterations are damped, on cells of this size: with a momentum relaxation of 0.9 instead of the usual 0.6 the power is 3.3 to 3.6 % lower on
  15 818 cells, 2.4 to 2.5 % on 45 888 and 1.7 % on 125 460 (Re 1).

## How to run
`cargo xtask validate fv-stirred-tank-paddle` runs Re 10 on 15 818 cells (a good minute on one core), `--tier standard` Re 1, 10 and 100 on 45 888 cells as well (a quarter of an hour).

## Sources (clean-room)
The formulas only: <https://nitech.repo.nii.ac.jp/record/5419/files/Kato_2009_JChemEngJPN_1.pdf> and <https://nitech.repo.nii.ac.jp/record/1893/files/bnit1975_239.pdf>. The first stands in
H. Furukawa and others, "Correlation of Power Consumption for Several Kinds of Mixing Impellers" (2012), too. docs/models/rotating-frames.md.
