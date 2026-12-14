# Delft Twist-11 hydrofoil, cloud cavitation (Foeth 2008, SMP'11) (`vof-cavitation-twist11`)

Status: **not validated** — a skeleton. The case is described and its reference named; no
FluidCraft run of the foil exists yet. The quick tier runs the venturi smoke tests.

## Purpose
The test of unsteady cavitation: a twisted foil whose angle of attack is largest at
mid-span carries a sheet cavity that a re-entrant jet cuts off, so clouds of vapour shed and
collapse downstream in a regular cycle. It checks the cavity's 3D shape, the shedding
frequency and the lift, and how the mass-transfer model, the turbulence model and the time
step together reproduce the cycle.

## Reference
* E.-J. Foeth, *The structure of three-dimensional sheet cavitation*, PhD thesis, Delft
  University of Technology, 2008. Experiment in a cavitation tunnel: high-speed video of the
  cavity, its shedding frequency, and forces.
* M. Hoekstra, T. van Terwisga, E.-J. Foeth, *SMP'11 Workshop – Case 1: DelftFoil*, Second
  International Symposium on Marine Propulsors (smp'11), Hamburg, 2011: the workshop's case
  description, which fixes the conditions for computations.

What to compare: the cavity's extent and shape through a cycle against the video, the main
shedding frequency, and the time-averaged lift. reference.csv is empty until the values are
read from those sources.

## Set-up
* Foil: NACA 0009 sections, chord 0.15 m, span 0.3 m between the tunnel walls, twisted from
  0° at the walls to 11° at mid-span, set at −2° overall (9° at mid-span) — as specified for
  the workshop; confirm there. Half the span with a symmetry plane at mid-span is enough.
* Domain: the tunnel's test section (walls as slip or no-slip walls per the workshop),
  inlet ≥ 3 c ahead, outlet ≥ 5 c behind.
* Physics: Water, cavitation on (Schnerr–Sauer; Water vapour), vapour pressure at the
  tunnel's water temperature, gravity off, transient, k-ω SST.
* Boundaries: inlet at 6.97 m/s, outlet at gauge 0, reference pressure from σ = 1.07:
  p_ref = p_v + σ ½ρU².
* Mesh: refined over the suction side from the leading edge to the trailing edge and in the
  wake where the clouds travel; three meshes for a grid study.
* Time step: about 100 steps or more per shedding cycle (the automatic Courant-number step
  normally gives this); average over 10 cycles or more after the start-up.

## Results
None yet.

## Tolerances
None asserted yet; tolerances.toml lists the targets.

## Known limitations
See docs/models/cavitation.md. Cloud shedding is sensitive to the turbulence model: without
a turbulence correction in the mixture (FluidCraft has none yet) RANS tends to damp the
re-entrant jet and the shedding.

## How to run
`cargo xtask validate vof-cavitation-twist11` runs the quick tier:
`cargo test -p fluidcraft-fv --test vof_cavitation a_venturi` (a few seconds).

## Sources (clean-room)
* E.-J. Foeth (2008) and Hoekstra, van Terwisga & Foeth (2011), as above.
* J.-P. Franc, *Partial cavity instabilities and re-entrant jet*, CAV2001, Pasadena, lecture
  002 (shedding at a Strouhal number of 0.25–0.4 on the cavity length).
* G. H. Schnerr, J. Sauer, *Physical and numerical modeling of unsteady cavitation dynamics*,
  ICMF 2001, New Orleans.
