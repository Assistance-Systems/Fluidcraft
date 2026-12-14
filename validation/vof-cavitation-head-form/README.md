# Hemispherical head form in cavitating flow, Rouse & McNown (1948) (`vof-cavitation-head-form`)

Status: **not validated** — a skeleton. The case is described and its reference named; no
FluidCraft run of the head form exists yet. The quick tier runs the cavitation smoke test.

## Purpose
The classic test of a cavitation model: water flows along an axisymmetric body with a
hemispherical nose. The pressure falls below the free stream's at the shoulder, where the
hemisphere meets the cylinder; when the cavitation number σ = (p_ref − p_v)/(½ρU²) is below
about −C_p,min (about 0.75 here), a sheet cavity attaches there and grows with falling σ. The
case checks that the mass-transfer model holds the pressure near the vapour pressure inside
the cavity, the pressure recovery at its closure, and the cavity length against σ.

## Reference
H. Rouse, J. S. McNown, *Cavitation and pressure distribution: head forms at zero angle of
yaw*, Studies in Engineering Bulletin 32, State University of Iowa, Iowa City, 1948.
Experiment in a water tunnel: pressure coefficient along the surface of several head forms,
without cavitation and at several cavitation numbers. The hemispherical nose is the one used
here; σ ≈ 0.2–0.5 covers short to long sheet cavities.

What to compare: C_p against the arc length from the stagnation point over the diameter
(s/D), at σ = 0.2, 0.3, 0.4 and 0.5 and without cavitation; the cavity length (where C_p
leaves −σ) against σ. reference.csv is empty until the figures are digitised.

## Set-up
* Body: hemisphere of diameter D on a cylinder of the same diameter, long enough (≥ 5 D) that
  the cylinder's end does not reach back to the cavity. Zero yaw: a 3D wedge (axisymmetric)
  or a full 3D mesh.
* Domain: inlet ≥ 3 D ahead of the nose, outlet ≥ 10 D behind it, outer boundary far enough
  that the body blocks under 3 % of the cross-section (or the reference's tunnel walls).
* Physics: Water, cavitation on (Schnerr–Sauer, n₀ = 10¹³ m⁻³; Water vapour as the gas),
  vapour pressure from the material (2339.2 Pa at 20 °C; use the reference's water
  temperature), gravity off, transient, k-ω SST.
* Boundaries: inlet at speed U (take U and D, hence the Reynolds number, from the reference),
  outlet at gauge 0, slip outer wall. The reference pressure sets σ: p_ref = p_v + σ ½ρU².
* Mesh: refine from the stagnation point to about 3 D along the body, with cells a small
  fraction of the cavity's thickness at the shoulder; three meshes for a grid study.
* Compare the time average of C_p over several cavity cycles, after the start-up.

## Results
None yet.

## Tolerances
None asserted yet; tolerances.toml lists the targets.

## Known limitations
See docs/models/cavitation.md: incompressible phases, isothermal, no turbulence correction in
the cavity; Kunz/Merkle constants not calibrated.

## How to run
`cargo xtask validate vof-cavitation-head-form` runs the quick tier: the venturi smoke test
`cargo test -p fluidcraft-fv --test vof_cavitation a_venturi_cavitates_at_the_throat_and_stays_bounded`
(a few seconds).

## Sources (clean-room)
* H. Rouse, J. S. McNown (1948), as above.
* G. H. Schnerr, J. Sauer, *Physical and numerical modeling of unsteady cavitation dynamics*,
  ICMF 2001, New Orleans.
* C. E. Brennen, *Cavitation and Bubble Dynamics*, Oxford University Press, 1995.
