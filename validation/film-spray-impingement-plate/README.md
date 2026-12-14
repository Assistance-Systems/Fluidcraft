# Droplets impinging on a plate: deposition into the wall film and splashing against Mundo, Sommerfeld & Tropea (1995) (`film-spray-impingement-plate`)

## Purpose
Where a spray meets a wall, its liquid either joins the wall film or leaves it again: droplets
stick and spread, bounce off, or splash into smaller droplets. How much stays decides the film's
thickness and how much liquid the flow carries on (fuel in an engine port, a coating spray, a
spray-cooled plate). The case checks FluidCraft's spray–film coupling (the particle wall
condition *Film*) and its Bai–Gosman impingement regimes against measured droplet–wall
collisions.

**Status: not run yet.** The measurements are still to be digitised. Until then the quick run
checks the mechanism the case rests on: droplets that reach the plate give the film exactly
what does not splash off, and the regimes switch from adhesion to splashing with the impact
speed.

## Reference
* Mundo, C., Sommerfeld, M. and Tropea, C. (1995). Droplet-wall collisions: experimental studies
  of the deformation and breakup process. International Journal of Multiphase Flow 21(2),
  151–173. Experiment: streams of monodisperse droplets (several liquids, sizes, speeds and
  impact angles) on a smooth and a rough wall, observed with phase-Doppler anemometry. It gives
  the threshold between deposition and splashing in K = Oh Re^1.25 (about 57.7 on the smooth
  wall), and the sizes and velocities of the secondary droplets. Kind of reference: experiment.
* The model: Bai, C. and Gosman, A.D. (1995). Development of methodology for spray impingement
  simulation. SAE Technical Paper 950283.

Data: the thresholds and distributions in the paper's figures and tables, to be digitised with
their numbers recorded in reference.csv. The liquids, sizes, speeds and angles are taken from
the paper when the case is set up; none are assumed here.

**What to compare:** the onset of splashing against K, the share of the impinging mass that
deposits, and the size and speed of the secondary droplets.

## Set-up (planned)
* Geometry: a box of still air over a flat plate; the plate a no-slip wall with *Liquid film*
  ticked (its particle condition is then *Film*), the other boundaries open.
* Physics: Particles on (one-way), *Impingement regimes (Bai-Gosman)*; an injector (point or
  narrow cone) at the paper's droplet size, speed and impact angle, with the paper's liquid
  (surface tension and viscosity decide the regime).
* Measure: the particle fates (the film's mass, the splashed mass, the impacts per regime) and
  the parcels that leave the plate.

## The quick run: droplets that splash and droplets that adhere
`splashing_droplets_give_the_film_what_stays` (particles/tests/film_walls.rs): water droplets of
about 100 µm (Rosin–Rammler, spread 3) sprayed down at 0.01 kg/s in 200 parcels onto the floor
of a 0.2 m box of still air (4 × 4 × 4 cells), the floor the film wall. At 30 m/s (We ≈ 1200,
above the dry splash threshold 2630 La^−0.183 ≈ 520) some impacts splash; the film gets exactly
what did not splash off, and the film's mass, what escaped and what is in flight add up to what
was injected. At 2 m/s every impact on the dry plate adheres.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (box, 200 parcels) | regimes at 30 m/s and 2 m/s | splash at 30 m/s, adhesion only at 2 m/s | qualitative |
| quick | mass accounting | closes to 10⁻¹² | – |
| full | deposited share and onset of splashing against K | not run | Mundo et al. (1995), to be digitised |

## Tolerances
Quick run: mass accounting to round-off and the regimes (see tolerances.toml). Full case
(planned): to be set from the first runs and the scatter of the measurements.

## Known limitations
The splashed droplets leave with the rebound's velocity (Bai and Gosman's energy balance for
their speeds and angles is not modelled), so their speeds will not match the measurements; the
case will show by how much. Splashing takes no liquid from the film. The walls are taken below
the liquid's boiling point. Bai and Gosman's thresholds are in We and La; Mundo et al.'s K is
another fit to similar data, so the onset will differ somewhat.

## How to run
`cargo xtask validate film-spray-impingement-plate` (quick tier: the quick run above, under a
second), or `cargo test -p fluidcraft-particles --test film_walls splashing_droplets_give_the_film_what_stays`.

## Sources (clean-room)
Mundo et al. (1995) and Bai & Gosman (1995) as above. No code of other CFD programs was used.
