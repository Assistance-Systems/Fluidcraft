# Film condensation on a cold vertical plate (Nusselt 1916, exact) (`vof-film-condensation`)

## Purpose
The basic check of condensation with a free surface. Saturated steam condenses on a vertical
plate held below the saturation temperature; the condensate forms a thin film that drains down
the plate under gravity and thickens as it goes, so the heat transfer coefficient falls along
the plate. It checks FluidCraft's Lee model in its condensing branch (the latent heat released
at the surface, the steam drawn in by the volume sink), the free surface of a thin film moving
under gravity and viscosity, and the wall heat flux the run reports ("Wall heat flux").

## Reference
Exact: Nusselt, W. (1916), Die Oberflächenkondensation des Wasserdampfes, *Zeitschrift des
Vereines Deutscher Ingenieure* 60, 541–546 and 569–575, as given in Incropera, F. P., DeWitt,
D. P., Bergman, T. L. & Lavine, A. S. (2007), *Fundamentals of Heat and Mass Transfer*, 6th ed.,
Wiley, §10.7 (laminar film condensation on a vertical plate):

* film thickness δ(x) = [4 k_l μ_l ΔT x / (g ρ_l (ρ_l − ρ_v) h_fg)]^{1/4}, x down from the
  plate's top edge;
* local heat transfer coefficient h_x = k_l/δ, local Nusselt number Nu_x = x/δ;
* mean over a plate of height L: 4/3 h_x(L); condensate flow per unit width
  Γ = g ρ_l (ρ_l − ρ_v) δ³ / (3 μ_l).

Assumptions: a laminar, wave-free film (film Reynolds number 4Γ/μ_l below about 30), steam at
T_sat and at rest with no shear on the film, a linear temperature across the film, constant
properties. Rohsenow (1956) adds the film's sensible heat, h'_fg = h_fg + 0.68 c_l ΔT, which the
run counts too: for this case it thins the film by 0.32 %. reference.csv holds the exact values
for the built-in saturated water and steam at 1 atm, ΔT = 10 K and a plate 10 mm high
(4Γ/μ_l = 12.9 at the bottom: wave-free).

## Set-up
* 2D: a vertical plate 10 mm high, held at T_sat − 10 K (363.124 K), no slip; a strip of steam
  1 mm wide beside it. Above the plate a slip wall at T_sat; the far side an opening at the
  reference pressure that brings in steam at T_sat; the bottom an outlet the condensate and
  steam leave through. Gravity 9.81 m/s² down along the plate.
* Fluids: the built-in *Water at 100 °C* and *Steam at 100 °C* (water 958.37 kg/m³,
  2.82·10⁻⁴ Pa s, 4216 J/(kg K), 0.679 W/(m K); steam 0.5976 kg/m³); T_sat = 373.124 K and
  L = 2.2567 MJ/kg automatic.
* Start: steam at T_sat everywhere, at rest. The film forms and drains; run until the film and
  the wall heat flux are steady (about 2 s: the film at the bottom moves at about 2 cm/s).
* In Studio: a free-surface physics, *Heat* and *Evaporation and condensation* ticked; the
  plate a wall with its temperature; the far side and the bottom openings.
* Meshes: cells graded toward the plate, about 3, 1.5 and 0.75 µm at the wall (at least 10, 20
  and 40 cells across the 31 µm film at x = 2.5 mm), 100, 200 and 400 cells along the plate.
  The conduction has no non-orthogonal correction: keep the mesh orthogonal.
* Free-surface solver with heat and evaporation (automatic Lee coefficients for the mesh),
  adaptive time step.

## Results
Not run yet. The quick run is the Stefan problem's smoke test, which exercises the same
coupling of the Lee model; the condensing branch is covered by the unit tests of
`fv/src/vof/lee.rs` (a cell below saturation condenses at the Lee rate, bounded by the vapour
it holds).

## Tolerances
See tolerances.toml: targets only, for when the case runs.

## Known limitations
The film is tens of micrometres thick, so the mesh near the plate must be very fine, and the
steam comes in some 1600 times faster than the film grows (the density ratio), which keeps the
time step small: a run takes many thousands of steps. Near the plate's top edge the film is
thinner than any cell and Nusselt's solution does not hold there either; compare away from it.
The surface temperature is that of the surface cell, not a sharp interface condition.

## How to run
`cargo xtask validate vof-film-condensation` (quick tier: the Stefan smoke test, seconds).

## Sources (clean-room)
Nusselt, W. (1916), Die Oberflächenkondensation des Wasserdampfes, Z. VDI 60, 541–546 and
569–575. Rohsenow, W. M. (1956), Heat transfer and temperature distribution in laminar film
condensation, Trans. ASME 78, 1645–1648. Incropera, F. P., DeWitt, D. P., Bergman, T. L. &
Lavine, A. S. (2007), *Fundamentals of Heat and Mass Transfer*, 6th ed., Wiley, §10.7. Lee, W. H.
(1980), A pressure iteration scheme for two-phase flow modeling, in Veziroglu, T. N. (ed.),
*Multiphase Transport: Fundamentals, Reactor Safety, Applications*, Hemisphere, 407–431. Water
and steam: Wagner, W. & Pruß, A. (1993), J. Phys. Chem. Ref. Data 22, 783–787; Huber, M. L. et
al. (2009), J. Phys. Chem. Ref. Data 38, 101–125 (viscosity); Huber, M. L. et al. (2012), J. Phys.
Chem. Ref. Data 41, 033102 (conductivity).
