# NACA 66(MOD) hydrofoil with sheet cavitation, Shen & Dimotakis (1989) (`vof-cavitation-naca66`)

Status: **not validated** — a skeleton. The case is described and its reference named; no
FluidCraft run of the foil exists yet. The quick tier runs the case-contract smoke test.

## Purpose
A 2D hydrofoil at a small angle of attack with a steady-looking sheet cavity on its suction
side: the standard test of whether a cavitation model gets the pressure plateau at the vapour
pressure under the cavity, the length of the cavity and the pressure recovery behind it, as
the cavitation number falls.

## Reference
Y. T. Shen, P. E. Dimotakis, *The influence of surface cavitation on hydrodynamic forces*,
Proceedings of the 22nd American Towing Tank Conference (ATTC), St. John's, Newfoundland,
1989. Experiment: pressure distributions and forces on a NACA 66(MOD) hydrofoil in a water
tunnel, without and with cavitation.

What to compare: the suction-side C_p against x/c at α = 4° for σ = 0.84, 0.91 and 1.0 (as
later CFD studies quote the experiment, at a chord Reynolds number of 2·10⁶ — confirm against
the paper), the cavity length, and the lift coefficient. reference.csv is empty until the
figures are digitised.

## Set-up
* Foil: NACA 66 thickness form with the a = 0.8 mean line, thickness 9 % and camber 2 % of the
  chord c (the "modified" section of the reference; confirm the ordinates there). 2D: one cell
  across the span with symmetry planes on both sides.
* Domain: inlet and sides ≥ 5 c from the foil, outlet ≥ 10 c behind it (or the reference's
  tunnel walls).
* Physics: Water, cavitation on (Schnerr–Sauer; Water vapour), vapour pressure from the
  material at the reference's water temperature, gravity off, transient, k-ω SST.
* Boundaries: inlet at U for Re = U c / ν, outlet at gauge 0, slip sides; reference pressure
  p_ref = p_v + σ ½ρU² for each σ.
* Mesh: refined over the suction side from the leading edge to about 0.8 c, y+ ≈ 1 on the
  foil; three meshes for a grid study.
* Compare time averages over several cavity cycles.

## Results
None yet.

## Tolerances
None asserted yet; tolerances.toml lists the targets.

## Known limitations
See docs/models/cavitation.md. Without a turbulence correction in the cavity, k-ω SST on the
mixture may damp the re-entrant jet; for this nearly steady sheet cavity that matters less
than for cloud shedding. The free-surface solver runs laminar flow or k-ω SST only, and since
this version it runs the physics' k-ω SST (before, a run built from a case was laminar whatever
the physics said): the quick tier's venturi case sets k-ω SST, because the wind-tunnel template
it starts from is LES. Its checks (a cavity forms, the pressure in it holds the vapour pressure)
hold with the model.

## How to run
`cargo xtask validate vof-cavitation-naca66` runs the quick tier:
`cargo test -p fluidcraft-fv --test vof_cavitation a_cavitating_case_builds_from_the_setup_and_reports_its_cavity`
(a few seconds).

## Sources (clean-room)
* Y. T. Shen, P. E. Dimotakis (1989), as above.
* G. H. Schnerr, J. Sauer, *Physical and numerical modeling of unsteady cavitation dynamics*,
  ICMF 2001, New Orleans.
* J.-P. Franc, J.-M. Michel, *Fundamentals of Cavitation*, Kluwer, 2004.
