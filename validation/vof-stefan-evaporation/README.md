# Vapour layer growing on a superheated wall: Stefan problem of evaporation (exact) (`vof-stefan-evaporation`)

## Purpose
The basic check of evaporation at a free surface. A wall above the saturation temperature
holds a layer of steam against water at saturation; heat conducted through the steam
evaporates the water at the surface and the layer grows. It checks the Lee model's coupling in
FluidCraft's volume-of-fluid solver end to end: the latent heat taken at the surface
(implicit, so the surface stays at saturation), the mass source in the volume fraction, the
volume source in the pressure equation (the water is pushed out of the open end), the
automatic saturation temperature and latent heat of water at 1 atm, the automatic Lee
coefficients for the mesh, and the conservation of the vapour's mass and of energy (the run
notes report the evaporated mass).

## Reference
Exact: the one-phase Stefan problem (Alexiades, V. & Solomon, A. D. (1993), *Mathematical
Modeling of Melting and Freezing Processes*, Hemisphere, ch. 2), which Welch & Wilson (2000,
J. Comput. Phys. 160, 662–682) use as a test of their VOF method with phase
change. The water is at saturation, so all the heat goes into the steam layer and the surface:
s(t) = 2β√(α_v t), with β e^{β²} erf β = St/√π and St = c_p,v ΔT / L. For the built-in
saturated steam at 1 atm and ΔT = 10 K: St = 0.009217, β = 0.067782, α_v = 2.0193·10⁻⁵ m²/s.
The steam is at rest; the water moves away from the wall at (1 − ρ_v/ρ_l) ds/dt, which does
not change the solution because the water's temperature is uniform. reference.csv holds the
exact values.

## Set-up
* A channel 2 mm long (2D, one cell across): the wall at x = 0, an open end at x = 2 mm (a
  pressure outlet the water leaves through); sides slip and adiabatic.
* Fluids: the built-in *Water at 100 °C* and *Steam at 100 °C* (saturated at 1 atm, IAPWS
  values: steam 0.5976 kg/m³, 2080 J/(kg K), 0.0251 W/(m K)); T_sat = 373.124 K and
  L = 2.2567 MJ/kg are the automatic values.
* The wall at T_sat + 10 K. Gravity 9.81 m/s² along the channel, from the wall into the water,
  so that the calm-water start puts the steam at the wall; it plays no other part.
* Start from the exact solution when the layer is 0.25 mm thick (t0 = 0.1684 s): the erf
  profile in the steam, water at T_sat. Run to t = 9 t0 = 1.516 s, when the exact layer is
  0.75 mm thick.
* In Studio: a free-surface physics, *Heat* and *Evaporation and condensation* ticked (the
  phases become water and steam at saturation); the wall given its temperature, the open end a
  pressure outlet.
* Meshes: 20, 40, 80 and 160 cells across 2 mm (5 to 40 cells across the starting layer).
* Free-surface solver with heat and evaporation, automatic Lee coefficients, adaptive time step.

## Results
Not run as a validation yet. The quick run (20 and 40 cells) gives the layer at the end 4.6 %
and 1.9 % of the growth thicker than exact; the same set-up gives 0.8 % on 80 and 0.2 % on 160
cells. The vapour's mass and the energy are kept to round-off.

## Tolerances
See tolerances.toml: the quick run's own assertions, set from the measured errors with a
margin.

## Known limitations
One-dimensional and with the water at saturation: the heat flux at the surface comes from the
steam only, so this case does not test heat drawn from superheated liquid (see
`vof-sucking-interface`). The surface temperature is that of the surface cell (no
sharp-interface condition), which is why the error falls only as the mesh resolves the
starting layer.

## How to run
`cargo xtask validate vof-stefan-evaporation` (quick tier, seconds). Directly:
`cargo test -p fluidcraft-fv --profile fast --test vof_heat a_vapour_layer_grows_on_a_superheated_wall_as_the_stefan_problem_says -- --nocapture`
(prints the layer and the error on each mesh).

## Sources (clean-room)
Alexiades, V. & Solomon, A. D. (1993), *Mathematical Modeling of Melting and Freezing
Processes*, Hemisphere, ch. 2. Welch, S. W. J. & Wilson, J. (2000), A volume of fluid based method
for fluid flows with phase change, J. Comput. Phys. 160, 662–682. Lee, W. H. (1980), A pressure
iteration scheme for two-phase flow modeling, in Veziroglu, T. N. (ed.), *Multiphase Transport:
Fundamentals, Reactor Safety, Applications*, Hemisphere, 407–431. Water and steam at 1 atm:
Wagner, W. & Pruß, A. (1993), J. Phys. Chem. Ref. Data 22, 783–787 (saturation line);
Wagner, W. & Pruß, A. (2002), J. Phys. Chem. Ref. Data 31, 387–535 (IAPWS-95); Huber, M. L. et
al. (2012), J. Phys. Chem. Ref. Data 41, 033102 (conductivity).
