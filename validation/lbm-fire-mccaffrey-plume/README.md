# The plume over a gas burner in still air, on a lattice (`lbm-fire-mccaffrey-plume`)

## Purpose
A fire heats the gas over it, the hot gas rises, draws in cold air from all sides and cools. This case checks that for a
[fire in the lattice Boltzmann solver](../../docs/models/lattice-gas.md#fires): how warm the middle of the plume is, and how fast it
rises, over the flames of a gas burner in still air. It is also a hard trial of hot gas that is as quick to move as it is light
([Light and heavy gases](../../docs/models/lattice-gas.md#light-and-heavy-gases)): with the inertia of cold air the plume stood as a
straight column and was seven times too hot 1.8 m up.
[`fv-fire-mccaffrey-plume`](../fv-fire-mccaffrey-plume/README.md) is the same fire for the finite volumes.

## Reference
* B. J. McCaffrey (1979), *Purely Buoyant Diffusion Flames: Some Experimental Results*, [NBSIR
  79-1910](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir79-1910.pdf), National Bureau of Standards, Washington, DC. Natural
  gas burned on a square burner of 0.30 m in still air, at 14.4 to 57.5 kW, and its temperature and speed were measured up the
  middle. "Periodic activity of approximately 3 Hz can be observed consistently."
* D. Drysdale (2011), *An Introduction to Fire Dynamics*, 3rd ed., Wiley, chapter 4: the lines through those measurements. Over the
  flames, at z/Q^(2/5) of more than 0.2 m/kW^(2/5), the plume rises at 1.1 Q^(1/5) (z/Q^(2/5))^(−1/3) m/s and is
  (1.1/0.9)²/2g · (z/Q^(2/5))^(−5/3) times as much warmer than the air as the air is warm in kelvin.
  `reference.csv` has them for 57.5 kW at five heights.
* B. J. McCaffrey & G. Cox (1982), *Entrainment and Heat Flux of Buoyant Diffusion Flames*, [NBSIR
  82-2473](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir82-2473.pdf): 26 % of the heat of this burner leaves as radiation.

The report's own fit through the points of the plume gives temperatures 3 % lower than these lines.

Kind: experiment.

## Set-up
[`burner.fluidcraft.toml`](burner.fluidcraft.toml) opens in Studio.

* The burner is a box of 0.30 × 0.30 × 0.15 m on a floor, with a fire of 57.5 kW of methane over its top. 26 % of the heat leaves as
  radiation, and the rest goes into the gas over the burner, evenly up to the height of the flames (Heskestad's, 0.84 m).
* Still air of 20 °C. The domain goes 0.8 m out from the burner to each side and 3.2 m up, and is open there: what the plume draws in
  comes in through the sides, [out of still air](../../docs/models/lattice-gas.md#still-air-and-open-sides).
* Cells of 3.75 cm: eight across the burner, and as many to the length D* = 0.31 m that a plume is measured by. 0.25 million of
  them. A second run has cells of 3 cm, 0.51 million.
* Large-eddy simulation with the shear-improved Smagorinsky model, which the lattice picks [where a plume
  rises](../../docs/models/lattice-gas.md#how-it-works), and the cumulant collision. An ideal gas, whose weight and inertia both
  follow from its temperature.
* The air stirs a little at the start, by 0.4 % of the plume's speed and the same in every run: a plume that is alike on all sides
  would else stand still until rounding had made a difference.
* Twenty seconds, and the mean over the last fifteen of them.

## Results
Run 2026-12-30 on GitHub's Linux machine (4 cores), Actions run 52816129859 of 47a13690. Each number is the mean
over the last fifteen of the twenty seconds.

| Over the burner | Warmer than the air: measured | On cells of 3.75 cm | On cells of 3 cm | Rises at: measured | On cells of 3.75 cm | On cells of 3 cm |
|---|---|---|---|---|---|---|
| 1.0 m | 337 K | 427 K (+27 %) | 402 K (+19 %) | 4.27 m/s | 5.00 m/s (+17 %) | 4.44 m/s (+4 %) |
| 1.4 m | 190 K | 274 K (+44 %) | 283 K (+49 %) | 3.80 m/s | 4.86 m/s (+28 %) | 4.52 m/s (+19 %) |
| 1.8 m | 125 K | 174 K (+39 %) | 171 K (+37 %) | 3.49 m/s | 4.21 m/s (+21 %) | 3.91 m/s (+12 %) |
| 2.2 m | 89 K | 108 K (+21 %) | 95 K (+6 %) | 3.26 m/s | 3.44 m/s (+6 %) | 2.98 m/s (−9 %) |
| 2.6 m | 68 K | 72 K (+7 %) | 63 K (−7 %) | 3.09 m/s | 2.89 m/s (−6 %) | 2.52 m/s (−18 %) |

The plume stands over the burner all the way up and to the end of the run, and the heat that goes up in it is right
(41 to 43 kW of the 42.6 kW that go into the gas). But **it is between 7 % too cold and 49 % too warm, and rises
between 18 % too slowly and 28 % too fast**: it draws in too little air on its way up. The hot gas comes off the
burner as a straight column with a smooth edge, and starts to swell and to mix about a metre up, where a real fire
does so from the flames on. On cells of 3 cm it mixes a little more, so the plume cools faster with height: 7 % too
cold and 18 % too slow 2.6 m up, where the coarser cells are still 7 % too warm. Judge the smoke right over a fire by
that: it is hotter there than it would be, so it is thicker and higher too.

With Smagorinsky's eddy model, which other runs on the lattice have, the plume was warmer and faster still in a first trial of
eight seconds: 32 to 63 % too warm and 13 to 27 % too fast, where this model gave 11 to 41 % and at most 23 % over the same five
seconds. That model takes the steady slide between hot and cold gas for eddies, and makes the edge of the column tough.

## Tolerances
At each of the five heights the middle of the plume is 0.7 to 1.9 times as much warmer than the air as was measured, and rises
at 0.7 to 1.5 times the speed, on both sizes of cells. That holds this result in place, with room for the luck in the mean, and
shows when a change moves it. It does not say that a plume that is half as warm again is good enough.

## Known limitations
* No flames: the heat comes evenly out of a box as high as they are. How warm it is among them is not what the case is for.
* **The puffs are not those of the burner.** A real plume over this burner swells about three times a second, from the flames
  on. This one does so about once a second. How warm its middle is swings by 11 % 1.0 m up and by 52 % 2.2 m up, and how fast it
  rises by 8 and 39 % (root mean square). That it is so calm down there is likely why it draws in too little air.
* **Four cells to D* are too few.** On cells of 7.5 cm the plume swings from side to side, and its middle comes out the other way:
  36 % too cold 1.0 m up and 56 % 2.2 m up, and 32 and 45 % too slow (215 K and 2.91 m/s, 39 K and 1.78 m/s, over 16.6 seconds).
* A mean over fifteen seconds still has luck in it: from the first half of them to the second the warmth of the plume changes by up
  to 17 % and its speed by up to 15 %.
* The radiation that leaves the flames is a number that you give, and it is known to some 5 % of the heat. (The report of 1979 has
  20 %.) With 5 % more of the heat in the gas the plume is some 4 % warmer.

## How to run
`cargo xtask validate lbm-fire-mccaffrey-plume --tier quick` (seconds) checks the reference and the case file, and `--tier full` runs the
fire on both sizes of cells (about four hours on four cores).
