# Laminar boundary layer with the gas of the pressure-based solver (`fv-gas-flat-plate-laminar`)

Full write-up: [VALIDATION.md, compressible flow in the pressure-based solver](../../VALIDATION.md#compressible-pressure-based-laminar-flat-plate-mach-005-to-08).

* **Purpose:** the first wall-bounded flow with a changing density and viscosity: the skin friction and the temperature of the wall of a
  laminar boundary layer at Mach 0.05, 0.5 and 0.8, where the friction heats the gas by up to 10 %.
* **Reference:** the similarity solution of the laminar compressible boundary layer on an adiabatic plate (White, *Viscous Fluid Flow*,
  3rd ed., ch. 7), the same one the density-based solver's plate at Mach 2 is held to (`fv/tests/navier_stokes.rs`), computed by the test.
* **Set-up:** `fv/tests/compressible_pb.rs`: the plate of length L with Re_L = 1·10⁵, 110 × 56 cells (rows growing 1:40), Sutherland's law,
  adiabatic, steady, the middle of the plate (0.2 L to 0.8 L) averaged.
* **Result:** c_f √Re_x is +1.60 %, +1.65 % and +1.48 % above the similarity solution at Mach 0.05, 0.5 and 0.8: the Mach number's effect on the friction
  is the similarity solution's to 0.04 % and 0.12 %, the +1.6 % is what the full equations on this mesh add at this Reynolds number and leading edge (the same at
  Mach 0.05). The wall's temperature rise is 4.9 to 5.1 % short of the friction heating (95.1, 95.0, 94.9 % of the similarity solution's).
* **Known limits and why the status is partial:** the energy equation of this solver is the one for the static temperature (it is exact for smooth flow
  and not conservative across shocks), and it leaves the wall 5 % short of the friction heating on 110 × 56 cells (3 % on 220 × 112: the error falls with the mesh).
  The conservative total-energy form of step 2 of the model removes it. The tolerance asks for 92 to 100 % of the rise.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate fv-gas-flat-plate-laminar --tier standard`.
