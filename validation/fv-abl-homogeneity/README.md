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
ground: no-slip wall with *Wall roughness* = *Roughness length z₀* 0.1 m; top: slip wall;
outlet: pressure outlet. Mesh 10 × 16, graded to the ground (first cell centre ≈ 1 m, below
the equivalent sand-grain height 32.6 z₀ = 3.3 m, which the roughness-length law allows).
k-ω SST, all y+, steady.

## Results
None recorded as a validation run yet. The quick tier's test: over ground of the inlet's z₀
the speed at the outlet column stays within 5 % of the inlet profile up to 100 m (observed
3.0 %); over smooth ground it departs by over 100 % near the ground.

## Tolerances
See tolerances.toml (planned, not asserted yet).

## Known limitations
The slip top loses the shear stress Richards & Hoxey apply there, which slowly changes the
upper profile over long domains. The quick-tier mesh is coarse along the flow.

## How to run
`cargo xtask validate fv-abl-homogeneity` (quick tier), or directly
`cargo test --profile fast -p fluidcraft-fv --test roughness the_wind_profile` (about 2 s).

## Sources (clean-room)
* Richards & Hoxey (1993); Blocken, Stathopoulos & Carmeliet (2007).
* J. Franke et al. (eds.), COST Action 732 best practice guideline (2007).
* docs/models/wall-roughness.md.
