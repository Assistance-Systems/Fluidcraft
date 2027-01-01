# Drop at rest: the Young-Laplace pressure jump and spurious currents (`vof-laplace-droplet`)

Status: **partial** — against an exact reference. The pressure jump stays within 3 % of the exact
one on every grid, with small spurious currents, but it does not converge: on fine cells it
settles 2.4 % low. The target of 2 % on 20 cells across the radius is missed by a little.

## Purpose
The first check of any surface tension model: a round drop at rest, without gravity, must keep
the pressure inside it higher than outside by the Young-Laplace jump and stay at rest. A
continuum surface force whose curvature is wrong gives the wrong jump; one that does not balance
the discrete pressure gradient drives "spurious currents", vortices around the interface that
never die out (Brackbill, Kothe & Zemach 1992; Francois et al. 2006). The case tests the
surface tension of the free-surface solver (docs/models/surface-tension.md): the smoothing of
the volume fraction, the curvature and its averaging over the interface band, and the
balanced-force face fluxes, at a density ratio of 1 and of 1000.

## Reference
Exact: the Young-Laplace law, Δp = σ/R across a cylindrical interface of radius R (a drop on a
2D mesh) and 2σ/R across a sphere (any text on capillarity, e.g. P.-G. de Gennes, F.
Brochard-Wyart, D. Quéré, *Capillarity and Wetting Phenomena*, Springer, 2004, ch. 1). The exact
velocity is zero. No uncertainty; reference.csv lists the jump and the curvature of the set-up.

## Set-up
* Box: a closed 2D box 1 m × 1 m, walls all round, no gravity.
* Drop: a circle of radius R = 0.25 m at the centre, at rest; σ = 1 N/m, so Δp = σ/R = 4 Pa.
* Fluids: (a) equal densities and viscosities, 1 kg/m³ and 0.1 Pa·s (Laplace number
  σρD/μ² = 50); (b) the drop 1000 kg/m³ and 0.1 Pa·s, outside 1 kg/m³ and 10⁻³ Pa·s.
* Grids: 40 cells across the box (10 across the radius) in the quick test; 20, 40, 80 and 160
  (5, 10, 20 and 40 across the radius) in the grid study, with fluids (b).
* Time step: below the capillary limit √(ρ_avg Δx³/(2πσ)) of the grid (1 ms and 2 ms on 40
  cells); 100 steps in the quick test, and half the limit for 0.2 s in the grid study.
* In Studio: a free-surface physics with surface tension on and the coefficient set to 1 N/m,
  gravity off; the drop as the liquid (the smoke test sets it up through the solver
  directly).
* Measured: the mean pressure of the cells within 0.6 R of the centre minus that of the cells
  beyond 1.4 R; the mean curvature of the cells with 0.1 < α < 0.9; the largest speed in the
  box (the spurious currents), as a capillary number μU/σ with the drop's μ = 0.1 Pa·s.

## Results
From the smoke test on 40 × 40 cells (`-- --nocapture` prints them): Δp = 3.94 Pa (equal
densities) and 3.93 Pa (ratio 1000) against 4 Pa, both 1.6 % low; the mean curvature 0.9 %
and 1.1 % low; the spurious currents at a capillary number of about 5·10⁻⁴; the drop's volume
kept to 10⁻⁶.

The grid study, at the density ratio of 1000 after 0.2 s:

| Cells across the radius | Δp, Pa | from σ/R = 4 Pa | spurious currents, μU/σ |
|---|---|---|---|
| 5 | 4.051 | +1.3 % | 0.35·10⁻⁴ |
| 10 | 3.934 | −1.6 % | 0.8·10⁻⁴ |
| 20 | 3.909 | −2.3 % | 2.0·10⁻⁴ |
| 40 | 3.903 | −2.4 % | 3.3·10⁻⁴ |

The jump does not converge to σ/R: the steps between the grids get smaller, but towards a value
about 2.5 % low. The likely reason, not looked into, is the smoothing of the volume fraction
that the curvature is taken from: a fixed number of passes over the neighbouring cells, so a
finer grid does not make it smoother. The currents are small on every grid but grow a little as
the cells get smaller, and 0.2 s is short for this drop, whose own time √(ρR³/σ) is 4 s: they may
still grow.

## Tolerances
The quick test asserts the jump and the curvature within 3 %, the spurious currents below
Ca = 2·10⁻³ and the volume to 10⁻⁶ (tolerances.toml says so; the test is the check). The grid
study asserts the same for the jump, the currents and the volume on every grid. Published CSF results with
kernel-smoothed curvature are within a few per cent at 10 cells across the radius (Williams,
Kothe & Puckett 1998), and balanced-force CSF keeps spurious currents at this order
(Francois et al. 2006).

## Known limitations
The curvature comes from a smoothed volume fraction, not from reconstructed heights: finer cells
do not bring it to the exact curvature, as they do with a height-function method, and the
spurious currents do not vanish. Expect the pressure in a small drop or bubble to come out 2 to
3 % low. A 3D sphere (2σ/R) is a planned run.

## How to run
`cargo xtask validate vof-laplace-droplet` runs the quick tier:
`cargo test -p fluidcraft-fv --test vof_surface_tension a_droplet_at_rest_holds_the_laplace_pressure`
(about a second with `--profile fast` or `--release`). `--tier standard` adds the grid study
(two minutes):
`cargo test --release -p fluidcraft-fv --test vof_surface_tension a_droplet_at_rest_on_finer_and_finer_cells -- --ignored --nocapture`.

## Sources (clean-room)
* J. U. Brackbill, D. B. Kothe, C. Zemach, *A continuum method for modeling surface tension*,
  J. Comput. Phys. 100 (1992) 335–354.
* M. M. Francois, S. J. Cummins, E. D. Dendy, D. B. Kothe, J. M. Sicilian, M. W. Williams, *A
  balanced-force algorithm for continuous and sharp interfacial surface tension models within a
  volume tracking framework*, J. Comput. Phys. 213 (2006) 141–173.
* M. W. Williams, D. B. Kothe, E. G. Puckett, *Accuracy and convergence of continuum surface
  tension models*, in W. Shyy, R. Narayanan (eds.), Fluid Dynamics at Interfaces, Cambridge
  University Press (1998) 294–305.
* B. Lafaurie, C. Nardone, R. Scardovelli, S. Zaleski, G. Zanetti, *Modelling merging and
  fragmentation in multiphase flows with SURFER*, J. Comput. Phys. 113 (1994) 134–147.
* P.-G. de Gennes, F. Brochard-Wyart, D. Quéré, *Capillarity and Wetting Phenomena*, Springer,
  2004.
