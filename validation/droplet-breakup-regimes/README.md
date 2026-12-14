# Secondary breakup of drops against the Weber number (`droplet-breakup-regimes`)

## Purpose
A drop that meets a gas stream fast enough is torn apart: secondary breakup, which sets the
drop sizes of sprays from nozzles, of rain in wind and of liquid fuel in engines. The case
checks the droplet breakup models of the particle solver (TAB for moderate Weber numbers, KH-RT
for high-speed injection) against the classic shock-tube measurements: when breakup starts,
which regime follows, and how long it takes.

**Status: not run yet as a spray.** The reference values are still to be read off the papers.
Until then the quick run checks the onset of breakup of single drops.

## Reference
* Pilch, M. and Erdman, C.A. (1987). Use of breakup time data and velocity history data to
  predict the maximum size of stable fragments for acceleration-induced breakup of a liquid
  drop. International Journal of Multiphase Flow 13(6), 741–757. A review of shock-tube data:
  the critical Weber number (about 12 at low Ohnesorge number, rising with Oh), the breakup
  regimes against We (vibrational, bag, bag-and-stamen, sheet stripping, wave crest stripping
  followed by catastrophic breakup) and a correlation of the total breakup time
  T = t U/d √(ρ_g/ρ_l) against We.
* Hsiang, L.-P. and Faeth, G.M. (1992). Near-limit drop deformation and secondary breakup.
  International Journal of Multiphase Flow 18(5), 635–652. Measurements of deformation and
  breakup of drops of several liquids behind shock waves: a regime map in We and Oh, the times
  of deformation and breakup, and the fragment sizes.

Data: the numbers above are to be entered from the papers with their equation, table and
figure numbers (reference.csv); none are entered from memory.

**What to compare:** the Weber number at which breakup starts (low Oh); the regime boundaries;
the breakup time in units of t* = d/U √(ρ_l/ρ_g) against We; the Sauter mean diameter of the
fragments.

## Set-up (planned)
* A straight duct with a uniform air stream; one injector releasing water drops of one size
  at rest in the stream (a point injector with zero velocity), one size per run, at Weber
  numbers from 5 to 1000 (set by the stream speed).
* Particle model: dispersion off, breakup TAB, then KH-RT (B1 = 40, C_RT = 0.1); the outlet
  Escape. With KH-RT give `max_parcels` room for the children.
* Read the breakups and child parcels from `particles.fates`, the Weber number and diameter
  along the parent's track (scene *Particle tracks* coloured by *Weber number*), and the
  *Sauter mean diameter* in the cells.

## The quick run: onset of breakup
A 1 mm water drop (σ = 0.0728 N/m, 998 kg/m³) meets air (1.2 kg/m³) suddenly, from rest, with
TAB: at We = 10 it only oscillates (10 oscillation periods, no breakup), at We = 14 it breaks
within its first oscillation. TAB's critical Weber number from rest is 12, as is Pilch and
Erdman's at low Ohnesorge number (Oh of a 1 mm water drop ≈ 0.004). KH-RT strips droplets
smaller than the parent off a 200 µm drop at 150 m/s (We ≈ 74, a stripping regime).

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick | TAB breakup of a 1 mm water drop at We = 10 / 14 | no / yes | critical We 12 |
| quick | KH stripping at We ≈ 74 | children smaller than the parent | stripping regime |
| spray | regimes, breakup times, fragment sizes | not run | to be entered |

## Tolerances
Quick run: TAB's critical Weber number lies between 10 and 14 (12 from the model's equations;
viscous damping raises it slightly). The spray comparison's tolerances are set from the first
runs against the papers' scatter.

## Known limitations
TAB gives one fragment size (the Sauter mean) per parcel and starts the fragments moving
apart across the slip; KH children start with the parent's velocity; the KH-RT breakup length
constant (B1/2) is to be checked against Beale and Reitz (1999). Neither model resolves the
bag or stamen shapes: the regimes are compared through breakup times and fragment sizes.

## How to run
Quick run: `cargo xtask validate droplet-breakup-regimes`, or
`cargo test -p fluidcraft-particles --test spray breakup_starts`. Under a second.

## Sources (clean-room)
* O'Rourke, P.J. and Amsden, A.A. (1987). The TAB method for numerical calculation of spray
  droplet breakup. SAE Technical Paper 872089.
* Reitz, R.D. (1987). Modeling atomization processes in high-pressure vaporizing sprays.
  Atomisation and Spray Technology 3, 309–337.
* Patterson, M.A. and Reitz, R.D. (1998). Modeling the effects of fuel spray characteristics
  on diesel engine combustion and emission. SAE Technical Paper 980131.
* Beale, J.C. and Reitz, R.D. (1999). Modeling spray atomization with the
  Kelvin-Helmholtz/Rayleigh-Taylor hybrid model. Atomization and Sprays 9(6), 623–650.
* Pilch and Erdman (1987); Hsiang and Faeth (1992), above.
