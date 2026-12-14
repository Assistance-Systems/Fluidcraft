# Conjugate laminar flat plate heated from below (`fv-cht-luikov-plate`)

## Purpose
The classic conjugate problem with flow: a plate of finite thickness and conductivity is
heated from below and cooled by a laminar boundary layer above. The boundary layer takes the
most heat near the leading edge, where it is thinnest, so the interface is coolest there and
warms along the plate; how much depends on the plate's conduction resistance against the
boundary layer's. It checks FluidCraft's coupling with a moving fluid: the heat crossing the
interface from the fluid's own wall discretisation, and conduction along the plate.

## Reference
Luikov, A.V. (1974), "Conjugate convective heat transfer problems", *International Journal
of Heat and Mass Transfer* 17(2), 257–265, doi:10.1016/0017-9310(74)90087-8: an approximate
analytical solution of the laminar plate (boundary-layer theory) with conduction in the
plate, governed by the conjugation parameter, as usually quoted the Brun number
Br = (b/L)(k_f/k_s) Re_L^½ Pr^⅓; Br → 0 gives the isothermal plate. Theory, not an
experiment. The paper is not
open access: the values in reference.csv are still to be digitised from its figures (record
the figure and the tool), and the set-up below confirmed against it when they are.

## Set-up (to be confirmed against the paper)
* Plate of length L and thickness b; its lower side at a fixed temperature T₀ (the solid's
  "Temperature" condition), its ends adiabatic; its upper side exchanges heat with the flow.
* Uniform laminar inflow at T∞ from the leading edge; a slip top far enough away that it does
  not speed the flow up (the displacement thickness is 1.72 x Re_x^−½).
* Values of Br as in the paper's curves, set through k_s at fixed b, L, Re and Pr.
* Compare: the interface temperature (T − T∞)/(T₀ − T∞) and the local Nusselt number
  along x/L; the total heat against the isothermal plate, Nu = 0.664 Re_L^½ Pr^⅓ for Br → 0.
* Mesh study: about 20 cells across the boundary layer at the trailing edge, stretched
  towards the wall; refine the leading edge.

## Results
None yet. The smoke test (Re_L = 2000, Pr = 1, b = 2 mm, k_s = 0.05 W/(m·K), Br ≈ 0.18,
24 × 10 cells) gives the heat balance to 1e-4, the interface rising from 341.8 K at the
leading edge to 346.3 K at the end (bottom at 350 K, flow at 300 K), and 14 % more heat than
the isothermal flat plate at the interface's mean temperature (the channel's top and the
coarse mesh).

## Tolerances
None until there are digitised values; see tolerances.toml for what the smoke test asserts.

## Known limitations
The smoke test's channel is low (blockage speeds the flow up) and its mesh coarse; it is not
a comparison with the reference.

## How to run
`cargo xtask validate fv-cht-luikov-plate` (quick tier: the smoke test, seconds). Directly:
`cargo test -p fluidcraft-fv --test cht a_plate_heated_from_below_warms_a_laminar_flow_along_it`.

## Sources (clean-room)
Luikov (1974) above; Incropera, F.P. et al. (2007), *Fundamentals of Heat and Mass
Transfer*, 6th ed., Wiley, §7.2 (laminar flat plate).
