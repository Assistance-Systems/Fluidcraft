# Composite wall: still fluid, solid and convection in series (`fv-cht-composite-wall`)

## Purpose
The simplest conjugate heat transfer check with an exact answer: heat goes from a held
temperature through a fluid layer, across the fluid–solid interface, through a solid and out
by convection. It checks the coupling of FluidCraft's finite-volume energy equation with a
conducting solid (the interface conductance, the mapping between faces that do not match,
the solid's own boundary conditions), the solid meshed from its part's surface, and the heat
reports ("Heat flow", "Wall temperature", the solid's temperature as a zone of its own).

## Reference
Exact: plane walls in series with convection, q = ΔT / Σ R (Incropera & DeWitt,
*Fundamentals of Heat and Mass Transfer*, 6th ed., Wiley 2007, §3.1.2, the composite wall). The
textbook case has convection on both sides; here the first film is a still fluid layer, whose
resistance L_f / k_f plays 1/h₁ (h₁ = 10 W/(m²·K)), so the fluid's own discretisation is
exercised. The temperature profiles are linear, which the finite-volume operators reproduce
exactly, so the discrete solution is exact to round-off: the tolerances are those of the
iterative solution, not of the mesh. reference.csv holds the exact values.

## Set-up
* Fluid gap, x = 0 to 0.1 m, cross-section 0.06 m × 0.04 m: still fluid with k = 1 W/(m·K)
  (ρ c_p = 1000 J/(m³·K)), its side at x = 0 held at 400 K, its other sides adiabatic walls.
* Part "Block", x = 0.1 to 0.15 m: a solid with k = 5 W/(m·K), its back ("Block/back")
  cooled by h = 50 W/(m²·K) to 290 K, its sides ("Block/sides") adiabatic; its front
  ("Block/surface") is a wall of the fluid and exchanges heat with it.
* In Studio: right-click the part, *Conduct heat inside it*; set the material's values in the
  solid's panel, give "Block/back" a convection condition and "Block/sides" adiabatic, and
  switch heat on in the physics.
* Meshes: fluid 10 × 3 × 2 cells; the solid meshed from its surface (twice the fluid's faces,
  four across), or a ready 7 × 2 × 3 mesh in the unit test, so the shared faces do not match.
* Steady SIMPLE with the energy equation, the solid solved and coupled in every outer
  iteration; 500 iterations.

## Results
The quick run asserts: heat flow into the fluid and out at the back within 1e-6 of
q A = 2.0308 W, interface temperature within 1e-5 K of 315.3846 K, solid mean within 1e-5 K
of 311.1538 K.

## Tolerances
See tolerances.toml: iterative-convergence tolerances on an exact discrete solution.

## Known limitations
Status stays *not-validated* until this README carries a results table from
`cargo xtask validate fv-cht-composite-wall`; the arrangement is exact, so it can then be
marked *verified*. One-dimensional only: it does not test heat spreading along a surface.

## How to run
`cargo xtask validate fv-cht-composite-wall` (quick tier, seconds). Directly:
`cargo test -p fluidcraft-fv --test cht a_solid_part_meshed_from_its_surface_conducts_the_exact_heat`.

## Sources (clean-room)
Incropera, F.P., DeWitt, D.P., Bergman, T.L., Lavine, A.S. (2007), *Fundamentals of Heat and
Mass Transfer*, 6th ed., Wiley, §3.1. Coupling: Patankar, S.V. (1980), *Numerical Heat
Transfer and Fluid Flow*, Hemisphere, §4.2–4.3 (interface conductance as resistances in
series); Giles, M.B. (1997), "Stability analysis of numerical interface conditions in fluid–
structure thermal analysis", *Int. J. Numer. Meth. Fluids* 25, 421–436.
