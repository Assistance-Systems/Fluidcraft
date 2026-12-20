# Compressible gas in the pressure-based solver: exact solutions (`fv-gas-exact-flows`)

Full write-up: [VALIDATION.md, compressible flow in the pressure-based solver](../../VALIDATION.md#compressible-pressure-based-exact-flows-rayleigh-flow-couette-heating-and-sound).

* **Purpose:** the ideal gas of the pressure-based solver (density from the absolute pressure and the temperature,
  the energy equation with the pressure work and the friction heating, the pressure equation with the density's
  response to the pressure) against six closed-form answers, before any boundary layer or body.
* **Reference:** exact solutions of the conservation laws and of the linearised equations:
  * a gas at rest stays at rest (nothing in the equations may make a flow);
  * **Rayleigh flow**, steady heated flow in a constant-area duct (Shapiro, *The Dynamics and Thermodynamics of
    Compressible Fluid Flow*, 1953, ch. 8): the mass flux, the momentum and the total enthalpy give the speed,
    temperature and pressure along the duct, at Mach 0.29 at the inlet and from Mach 0.58 to 0.8;
  * **Couette flow with friction heating** between a moving and a fixed plate (White, *Viscous Fluid Flow*, 3rd ed.,
    2006, §3-4.1): the speed U y/H, the temperature parabola and the heat each plate takes away, μ U²/(2H);
  * the first standing sound mode of a closed tube has the period 2L/c (Kinsler & Frey, *Fundamentals of
    Acoustics*, 4th ed., 2000, §9.2);
  * a sound mode of a viscous, heat-conducting gas decays at the Stokes–Kirchhoff rate Γ = k²/(2ρ)
    [4μ/3 + μ(γ − 1)/Pr] (Kinsler & Frey §8.2).
* **Set-up:** the tests in `fv/tests/compressible_pb.rs`: air at 101 325 Pa and 300 K (R, c_p from the case
  library, Sutherland's law or a constant viscosity as the test says), one-cell-thick meshes, SIMPLEC, BDF2 in time.
  The duct: 1 m, 20, 40 and 80 cells, a uniform heat of 7 400 K/s (about 8.7 MW/m³; 18 000 K/s for the fast one) added to
  gas that enters at 100 m/s (200 m/s) and 300 K; the pressure at the outlet is the reference pressure and the exact
  flow is the one with the same outlet pressure.
* **Result:** see VALIDATION.md. At rest |u| 5·10⁻¹⁴ m/s; Rayleigh flow's speed error (rms over the inlet speed)
  2.0·10⁻³, 7.2·10⁻⁴, 2.6·10⁻⁴ at 20, 40, 80 cells (a factor of 2.8 for each doubling: the end cells are first order), and 4.0·10⁻³, 1.6·10⁻³, 6.6·10⁻⁴ from Mach 0.58 to 0.8;
  Couette temperature within 5·10⁻⁴ of the rise, speed 2·10⁻⁷, wall shear 1·10⁻⁵; tube period +0.13 %; absorption +0.03 %.
* **Tolerances:** tolerances.toml (the tests assert them).

`cargo xtask validate fv-gas-exact-flows`.
