# Gas of the pressure-based solver at low Mach number (`fv-gas-low-mach-limit`)

Full write-up: [VALIDATION.md, compressible flow in the pressure-based solver](../../VALIDATION.md#compressible-pressure-based-low-mach-limit-dfg-cylinders-and-cavity).

* **Purpose:** a gas that moves at a few thousandths of the speed of sound must behave as the incompressible fluid. The check
  that matters to the user is the one the solver is used for first: switching on the ideal gas (`equation_of_state: ideal_gas`) on a case that was
  incompressible must not change its answer where the Mach number is small, and must change it by the compressibility, and
  nothing else, where it is not.
* **Reference:** the incompressible solver of the same code on the same mesh, which meets the published numbers (the cases
  `fv-cylinder-2d1`, `fv-cylinder-2d2`, `fv-cavity-re100`), and Schäfer & Turek's (1996) DFG values for the cylinder.
* **Set-up:** `fv/tests/compressible_pb.rs`. The same case run by the incompressible solver and by the gas: the DFG 2D-1 cylinder (Re 20,
  steady, coarse mesh), the lid-driven cavity at Re 100 (32 × 32, closed on all sides, the gas isothermal at the walls: a closed
  adiabatic box has no steady state, friction heats it), the DFG 2D-2 vortex street (Re 100, BDF2, from rest to 8 s at Mach 0.0043),
  and the same street with the speed raised 20 and 70 times (Mach 0.06 and 0.2 at the inlet's mean speed; the inlet's speed
  rises over 6 s of the incompressible time, which is 0.3 s and 0.09 s of the gas's: a start at once rings the channel's sound waves, which it reflects
  at the inlet and outlet and nothing damps, and the forces come out 37 and 45 % high).
* **Result:** DFG 2D-1 gas against incompressible 1.0·10⁻⁶ (C_D) and 1.1·10⁻⁶ (pressure difference), against Schäfer & Turek −0.009 % and +0.14 %;
  the cavity's centre-line speed 2.6·10⁻⁷; the vortex street at Mach 0.0043: max C_D +0.002 %, max C_L +0.003 %, Strouhal number +0.000 % of the
  incompressible solver's, the same 7 periods; at Mach 0.06 and 0.2 the forces rise by +0.87 % and +12.3 % (C_D) and +1.6 % and +19.7 % (C_L), which
  is 14.2 and 12.0 times as much for the 12.25 of the square of the Mach number, and the Strouhal number moves by +0.10 % and +1.2 %. Two more
  speeds (Mach 0.03 and 0.12) show that the drag's rise is a M² + b M⁴ to 0.02 points, the fourth power being 18 % of the square at Mach 0.2.
* **Tolerances:** tolerances.toml (the tests assert them).
* **Known limits:** there are no published values for the vortex street at these Mach numbers; the check is the law above, which a
  resonance of the channel's sound waves with the shedding would break. The coarse mesh gives the incompressible solver's own errors in
  max C_L (−2.0 %) and the Strouhal number (−2.4 %), which the gas has too.

`cargo xtask validate fv-gas-low-mach-limit` (quick: the cylinder and the cavity; `--tier standard` adds the two streets, about 25 minutes).
