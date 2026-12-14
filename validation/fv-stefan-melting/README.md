# One-dimensional melting: the Stefan problem (`fv-stefan-melting`)

## Purpose
The basic check of melting by the enthalpy–porosity method: a slab of a pure substance, solid
at its melting point, melts from a face held above it. The front's position comes from the
latent heat alone (the solid stays at the melting point and takes no heat), so the case tests
the latent-heat source, its iterations within the time step and the energy balance, through
the case (a material with a phase change) and the finite-volume solver.

## Reference
Exact: Neumann's solution of the one-phase Stefan problem (Carslaw, H.S. & Jaeger, J.C. (1959),
*Conduction of Heat in Solids*, 2nd ed., Oxford University Press, §11.2; Alexiades, V. &
Solomon, A.D. (1993), *Mathematical Modeling of Melting and Freezing Processes*, Hemisphere).
The front is at

s(t) = 2 λ √(α t),  λ e^(λ²) erf(λ) = Ste / √π,  Ste = c (T_w − T_m) / L,

and the liquid's temperature is T = T_w − (T_w − T_m) erf(x / 2√(αt)) / erf(λ). For Ste = 0.1,
λ = 0.2200163 (reference.csv, with the front at the four times the test checks).

## Set-up
A slab 1 m long on 50 × 1 cells (2D), the left face held at T_m + 10 K, the other faces
insulated walls; no gravity, laminar, transient. The material melts at T_m = 300 K (a pure
substance: FluidCraft melts it over 0.01 K above T_m) with ρ = 1000 kg/m³, c = 1000 J/(kg·K),
k = 10⁶ W/(m·K) (α = 1 m²/s) and L = 10⁵ J/kg (Ste = 0.1); the solid has the liquid's
properties. It starts solid at T_m. Time stepping BDF2 with Δt = 0.01 s, 128 steps, so the
front crosses about one cell per step at the end. In Studio: the material's *Phase change* on
(solidus = liquidus = 300 K, latent heat 10⁵ J/kg), heat on with the starting temperature at
300 K, the hot face's temperature 310 K, transient physics on the finite-volume solver.

## Results
The quick run holds the melted thickness within 1 % of Neumann's front at t = 0.32, 0.64, 0.96
and 1.28 s. The solver's unit test of the same slab has the front within 0.12 % and the
liquid's temperature within 1.3 % of the wall's excess over T_m.

## Tolerances
See tolerances.toml: the front within 1 % of the exact one.

## Known limitations
One dimension and conduction only: the flow, the mushy-zone drag and buoyancy do not act here
(the gallium and tin cavities test them). The solid is at the melting point, so the
two-phase problem (a subcooled solid) is not covered.

## How to run
`cargo xtask validate fv-stefan-melting` (a few seconds), or
`cargo test -p fluidcraft-fv --test phase_change a_slab_melts_as_neumann_says`.

## Sources (clean-room)
Carslaw & Jaeger (1959) and Alexiades & Solomon (1993), as above. The method: Voller, V.R. &
Prakash, C. (1987), A fixed grid numerical modelling methodology for convection-diffusion mushy
region phase-change problems, *Int. J. Heat Mass Transfer* 30, 1709–1719; Voller, V.R. &
Swaminathan, C.R. (1991), General source-based method for solidification phase change,
*Numer. Heat Transfer B* 19, 175–189.
