# Sucking interface: evaporation into superheated liquid (Welch & Wilson 2000, exact) (`vof-sucking-interface`)

## Purpose
The second one-dimensional check of evaporation at a free surface. The heat
comes from the liquid side: water superheated far from the surface conducts heat to it through
a thin thermal layer, and the steam between the surface and the wall stays at saturation. The
growing steam layer pushes the water away. It checks that FluidCraft's Lee model draws the
right heat from a steep temperature gradient in the liquid next to the surface cell, with the
liquid moving through the mesh, where the Stefan problem (`vof-stefan-evaporation`) draws it
from the vapour. Without a sharp interface temperature condition it is the harder of the
two: the heat comes through a thermal layer only a few cells thick at the surface.

## Reference
Welch, S. W. J. & Wilson, J. (2000), A volume of fluid based method for fluid flows with phase
change, J. Comput. Phys. 160, 662–682: the sucking interface problem, one of their
one-dimensional tests with an exact solution. The exact solution used here is derived for
this set-up from the energy equation of the moving liquid and the Stefan condition at the
surface (as in Welch & Wilson's problem):

* the steam (0 < x < s) is at T_sat and at rest; the liquid moves at u_l = (1 − ε) ds/dt,
  ε = ρ_v/ρ_l, and obeys ∂T/∂t + u_l ∂T/∂x = α_l ∂²T/∂x²;
* at the surface T = T_sat and ρ_v L ds/dt = k_l ∂T/∂x; far away T = T_sat + ΔT;
* with η = x / (2√(α_l t)): s = 2β√(α_l t), β e^{ε²β²} erfc(εβ) = Ja/√π with the Jakob
  number Ja = ρ_l c_l ΔT / (ρ_v L), and T = T_sat + ΔT [erf(η − (1 − ε)β) − erf(εβ)] / erfc(εβ)
  in the liquid.

For the built-in saturated water and steam at 1 atm and ΔT = 5 K (our choice): Ja = 14.980,
ε = 6.2356·10⁻⁴, β = 8.50233, α_l = 1.68049·10⁻⁷ m²/s. reference.csv holds the exact values.
Welch & Wilson's own property values and their figure of the interface position against time
are still to be digitised for a code-to-code comparison.

## Set-up
* A channel 8 mm long (2D, one cell across): the wall at x = 0, held at T_sat = 373.124 K; an
  open end at x = 8 mm, a pressure outlet the water leaves through; sides slip and adiabatic.
* Fluids: the built-in *Water at 100 °C* and *Steam at 100 °C* (water 958.37 kg/m³,
  4216 J/(kg K), 0.679 W/(m K); steam 0.5976 kg/m³); T_sat and L = 2.2567 MJ/kg automatic.
* Start from the exact solution at t0 = 0.1 s: steam at T_sat up to s0 = 2.2044 mm, the
  liquid's profile beyond (5 K superheated far away). Run to t = 0.5 s (s = 4.929 mm). The
  thermal layer moves with the liquid and stays well inside the channel.
* Gravity along the channel from the wall into the water, only so that a calm-water start puts
  the steam at the wall (as in `vof-stefan-evaporation`); the start temperature is set from the
  exact solution as in that case's smoke test.
* Meshes: uniform cells of 25, 12.5 and 6.25 µm (320, 640 and 1280 cells), about 10 to 40
  cells across the liquid's thermal layer 2√(α_l t0) = 0.26 mm.
* Free-surface solver with heat and evaporation, automatic Lee coefficients, adaptive time step.

## Results
Not run yet. The quick run is the Stefan problem's smoke test, which exercises the same
coupling with the heat from the vapour side.

## Tolerances
See tolerances.toml: targets only, for when the case runs.

## Known limitations
The surface temperature is that of the surface cell, not a sharp interface condition: the
heat the liquid gives up depends on how well the cells resolve its thin thermal layer, so the
error is expected to be larger than in the Stefan problem at the same mesh. Constant
properties; the steam's density does not change with pressure.

## How to run
`cargo xtask validate vof-sucking-interface` (quick tier: the Stefan smoke test, seconds).

## Sources (clean-room)
Welch, S. W. J. & Wilson, J. (2000), A volume of fluid based method for fluid flows with phase
change, J. Comput. Phys. 160, 662–682. Alexiades, V. & Solomon, A. D. (1993), *Mathematical
Modeling of Melting and Freezing Processes*, Hemisphere (similarity solutions of Stefan
problems). Lee, W. H. (1980), A pressure iteration scheme for two-phase flow modeling, in
Veziroglu, T. N. (ed.), *Multiphase Transport: Fundamentals, Reactor Safety, Applications*,
Hemisphere, 407–431. Water and steam: Wagner, W. & Pruß, A. (1993), J. Phys. Chem. Ref. Data
22, 783–787; Wagner, W. & Pruß, A. (2002), J. Phys. Chem. Ref. Data 31, 387–535; Huber, M. L.
et al. (2012), J. Phys. Chem. Ref. Data 41, 033102.
