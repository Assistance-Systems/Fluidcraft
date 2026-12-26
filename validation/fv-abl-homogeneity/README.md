# Atmospheric boundary layer over rough ground: horizontal homogeneity (Richards and Hoxey 1993) (`fv-abl-homogeneity`)

## Purpose
Wind engineering's first check: an empty domain with a wind profile at the inlet and ground of
the same roughness should deliver the wind at the outlet as it came in. If it does not, a
building placed downstream meets another wind than the one specified. It exercises the wind
profile at the inlet, the ground's roughness length in the rough law of the wall (which
FluidCraft takes as z₀ itself, valid at any first-cell height), and the models' log-layer
balance.

## Reference
* P. J. Richards and R. P. Hoxey (1993), "Appropriate boundary conditions for computational wind
  engineering models using the k-ε turbulence model", *J. Wind Eng. Ind. Aerodyn.* 46–47,
  145–153: the profile U = (u*/κ) ln((z + z₀)/z₀), k = u*²/√C_μ, ε = u*³/(κ (z + z₀)) is an
  exact solution of the k-ε model over ground of roughness length z₀ (analytic).
* B. Blocken, T. Stathopoulos and J. Carmeliet (2007), "CFD simulation of the atmospheric
  boundary layer: wall function problems", *Atmos. Environ.* 41(2), 238–252: the requirements
  for horizontal homogeneity and why rough wall functions written for sand grains break it
  (k_s = 9.793 z₀/C_s and a first cell above k_s).

reference.csv holds the profile as U(z)/U(10 m) for z₀ = 0.1 m (formula values, exact).

## Set-up
2D, 1000 m long, 200 m high; inlet: *Atmospheric wind profile*, 10 m/s at 10 m, z₀ = 0.1 m;
ground: no-slip wall with *Wall roughness* = *Roughness length z₀* 0.1 m; top: an inlet with the same
wind profile, which holds the wind at its own speed there (Richards & Hoxey apply the wind's shear
stress); outlet: pressure outlet. Steady, all y+.

Meshes of 10 × 16, 20 × 32, 40 × 64 and 80 × 128 cells, graded to the ground: first cell centres 0.94,
0.48, 0.24 and 0.12 m up. All lie below the equivalent sand-grain height 32.6 z₀ = 3.3 m, which the
roughness-length law allows and a wall function made for sand does not. A run ends when none of the
three results below changes by 10⁻⁵ in 100 iterations.

A second quick test has a slip wall at the top, and compares with smooth ground.

## Results
At the far end, a kilometre downstream (26 December 2026). *Speed*: the largest difference of
U(z)/U(10 m) from reference.csv at 1, 5, 20, 50 and 100 m. *Turbulent energy*: the largest difference of
k from u*²/√C_μ in any cell up to 100 m. *Friction*: the shear stress on the last of the ground over
ρ u*².

| Model | Cells | Speed | Turbulent energy | Friction |
|---|---|---|---|---|
| k-ω SST | 10 × 16 | 1.40 % | 16.2 % | 0.975 |
| | 20 × 32 | 0.19 % | 11.2 % | 0.985 |
| | 40 × 64 | 0.78 % | 7.8 % | 0.995 |
| | 80 × 128 | 1.12 % | 4.7 % | 1.000 |
| standard k-ε | 10 × 16 | 0.60 % | 11.1 % | 1.003 |
| | 20 × 32 | 0.91 % | 9.1 % | 1.011 |
| | 40 × 64 | 0.72 % | 8.4 % | 1.023 |
| | 80 × 128 | 0.46 % | 8.1 % | 1.037 |
| realizable k-ε | 10 × 16 | 0.90 % | 8.2 % | 0.974 |
| | 20 × 32 | 2.04 % | 5.1 % | 0.973 |
| | 40 × 64 | 1.90 % | 3.5 % | 0.976 |
| | 80 × 128 | 0.76 % | 2.4 % | 0.983 |

The wind arrives within 1.4 % of its speed with k-ω SST, 1 % with standard k-ε and 2.1 % with realizable
k-ε. What differs most is the turbulent energy in the first cells at the ground, a peak that gets lower
and thinner on finer cells. The speed and the friction do not go to zero error with the cells, and need
not: the profile is an exact solution for a k-ε model whose constants fit κ = 0.41, and the published
constants give κ = 0.43 (standard k-ε, from κ² = σ_ε (C_ε2 − C_ε1) √C_μ). Standard k-ε therefore draws the
friction slowly up, to 3.7 % over the wind's own on the finest cells.

Over the same land with a slip wall at the top the speed stays within 3.0 % on 10 × 16 cells; over smooth
ground it departs by over 100 % near the ground.

## Tolerances
See tolerances.toml: on the finest mesh the speed within 2 %, the turbulent energy within 10 %, the
friction within 3 %.

## Known limitations
* 80 × 128 cells were run by hand, not as a part of the case (7 minutes for each model).
* With a slip wall for a top the wind loses the shear stress that drives it, which slowly changes the
  upper profile over long domains. With k-ω SST and four times the cells of the coarsest mesh the speed
  arrives within 2.6 % and the turbulent energy within 13 % under a top 200 m up, and within 0.8 % and
  10 % under one 500 m up (tried by hand).
* Neutral wind only; a layered atmosphere is not part of the case.

## How to run
`cargo xtask validate fv-abl-homogeneity` (quick tier, about 10 s; `--tier standard` adds the 40 × 64
cells, a minute), or directly `cargo test --release -p fluidcraft-fv --test roughness wind -- --nocapture`,
with `--include-ignored` for the finer cells.

## Sources (clean-room)
* Richards & Hoxey (1993); Blocken, Stathopoulos & Carmeliet (2007).
* J. Franke et al. (eds.), COST Action 732 best practice guideline (2007).
* docs/models/wall-roughness.md.
