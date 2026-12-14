# Oscillating drop: the period of its shape oscillation against Lamb's frequency (`vof-oscillating-droplet`)

Status: **not validated** — a skeleton with an exact reference. The quick tier runs the static
drop of [`vof-laplace-droplet`](../vof-laplace-droplet/README.md); the oscillating drop has not
been run yet.

## Purpose
A drop pulled slightly out of round swings back and forth through its round shape, driven by
surface tension and carried by the inertia of the liquid: the period tests the surface tension
force in motion (its strength and its balance against inertia), where the static drop tests it
at rest. Too little curvature or a smeared force gives too long a period; spurious currents
show as noise on the oscillation. The case tests the surface tension of the free-surface solver
(docs/models/surface-tension.md) with a realistic pair of fluids, water and air.

## Reference
Exact for small amplitudes of an inviscid drop (linear theory: Lord Rayleigh, *On the capillary
phenomena of jets*, Proc. R. Soc. Lond. 29 (1879) 71–97; H. Lamb, *Hydrodynamics*, 6th ed.,
Cambridge University Press, 1932). For mode n of a drop of density ρ_i and radius R in a fluid
of density ρ_o:

    2D (a cylinder):  ω² = n (n² − 1) σ / ((ρ_i + ρ_o) R³)
    3D (a sphere):    ω² = n (n − 1)(n + 1)(n + 2) σ / (((n + 1) ρ_i + n ρ_o) R³)

For the mode-2 oscillation of a water drop of R = 2 mm in air (σ = 0.0728 N/m): ω = 233.7 rad/s,
a period of 26.88 ms in 2D; ω = 269.9 rad/s, 23.28 ms in 3D (reference.csv). Viscosity damps
the oscillation slowly (over about R²/((n − 1)(2n + 1)ν) ≈ 0.8 s for this drop, Lamb 1932),
so the period can be measured over several cycles; viscosity and a finite amplitude shift the
frequency a little, so the reference is the inviscid linear value.

## Set-up
* Drop: water (998.2 kg/m³, 1.002·10⁻³ Pa·s) of equivalent radius R = 2 mm in air (1.225 kg/m³,
  1.789·10⁻⁵ Pa·s), σ = 0.0728 N/m (automatic for water against air), no gravity.
* Start at rest with the mode-2 shape of 5 % amplitude: r(θ) = R (1 + 0.05 cos 2θ) in 2D.
* Box: closed, 8R across, walls all round (far enough that the drop does not feel them).
* Grids: 10, 20 and 40 cells across the radius; the time step from the automatic control,
  which keeps it below the capillary limit (33 µs on 0.1 mm cells).
* Measured: the drop's extent along x minus that along y (from the volume fraction's second
  moments) every step; the period from its zero crossings over the first five periods.
* In Studio: a free-surface physics of Water and Air with surface tension on and gravity off;
  the deformed drop has to be set through the solver directly (the case contract has no start
  region of that shape yet).

## Results
No run yet. The static drop of the quick tier holds the Laplace jump within 2 % on 10 cells
across the radius (see vof-laplace-droplet).

## Tolerances
No checks yet (targets in tolerances.toml: the period within 3 % on 20 cells across the radius,
6 % on 10).

## Known limitations
The curvature comes from a smoothed volume fraction (continuum surface force); its error and
the spurious currents it drives add noise to the oscillation, more so on coarse grids. A
deformed drop cannot be set up from a case yet.

## How to run
`cargo xtask validate vof-oscillating-droplet` runs the quick tier (the static drop):
`cargo test -p fluidcraft-fv --test vof_surface_tension a_droplet_at_rest_holds_the_laplace_pressure`.

## Sources (clean-room)
* Lord Rayleigh, *On the capillary phenomena of jets*, Proc. R. Soc. Lond. 29 (1879) 71–97.
* H. Lamb, *Hydrodynamics*, 6th ed., Cambridge University Press, 1932.
* J. U. Brackbill, D. B. Kothe, C. Zemach, *A continuum method for modeling surface tension*,
  J. Comput. Phys. 100 (1992) 335–354.
* M. M. Francois, S. J. Cummins, E. D. Dendy, D. B. Kothe, J. M. Sicilian, M. W. Williams, *A
  balanced-force algorithm for continuous and sharp interfacial surface tension models within a
  volume tracking framework*, J. Comput. Phys. 213 (2006) 141–173.
