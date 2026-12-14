# Melting of gallium in a side-heated cavity (`fv-gallium-melting-gau-viskanta`)

## Purpose
Melting driven by natural convection in a liquid metal (Pr ≈ 0.02): the melt rises along the
hot wall and carries its heat to the top of the front, which tilts and melts fastest near the
top. The case tests the enthalpy–porosity method with the Carman–Kozeny drag of the mushy zone
and Boussinesq buoyancy in the melt, against the classic experiment that Brent, Voller & Reid
(1988) used to validate the method.

## Reference
Gau, C. & Viskanta, R. (1986), Melting and solidification of a pure metal on a vertical wall,
*J. Heat Transfer* 108(1), 174–181, doi:10.1115/1.3246884. Experiment: gallium in a
rectangular cavity, one vertical wall heated, the opposite one cooled, the melt front recorded
at successive times. What to compare: the front's distance from the
hot wall over the height at each of the experiment's times (2 to 19 minutes). The data are not
in reference.csv yet: they are still to be digitised from the paper's melt-front figure,
naming the figure and the tool. Brent, A.D., Voller, V.R. & Reid, K.J. (1988), Enthalpy-porosity
technique for modeling convection-diffusion phase change: application to the melting of a
pure metal, *Numer. Heat Transfer* 13, 297–318, give the properties used here (their Table 1)
and compare their numerical fronts with the same data.

## Set-up
Cavity 88.9 mm wide and 63.5 mm high, 2D. Left wall at 38 °C, right wall at 28.3 °C, top and
bottom insulated; the gallium starts solid at 28.3 °C. Gallium as Brent et al. (1988) give it
(`fluidcraft_case::phase_change::gallium`): melting point 302.78 K, latent heat 80 160 J/kg,
density 6093 kg/m³, viscosity 1.81 × 10⁻³ Pa·s, specific heat 381.5 J/(kg·K), conductivity
32 W/(m·K), expansion 1.2 × 10⁻⁴ 1/K; a pure substance, so FluidCraft melts it over 0.01 K.
Ra = 6 × 10⁵, Pr = 0.0216, Ste = 0.039. Mushy-zone constant automatic (1.6 × 10⁶ kg/(m³·s),
Brent et al.'s value), laminar, transient, buoyancy with the reference temperature at the
melting point. Meshes: the convection rolls of a low-Prandtl melt depend strongly on the mesh;
Hannoun, Alexiades & Mai (2003, *Numer. Heat Transfer B* 44, 253–276) needed hundreds of cells
across the cavity to settle them early in the melting. A grid family of 42 × 32, 84 × 64 and
168 × 128 cells is a start; time steps of about 0.05 s (the advisor's
`bp.phase_change.time_step` works it out from the mesh). In Studio: a block mesh around a part
the size of the cavity, the gallium material with its phase change, heat with buoyancy on,
the two walls' temperatures.

## Results
None yet against the reference. The quick-tier smoke test runs 10 × 8 cells for three steps of
2 s: the column at the hot wall melts, the cold side stays solid, the run reports the liquid
volume and the melted mass, and a restart from a checkpoint continues exactly.

## Tolerances
None yet (tolerances.toml). Planned: the melt front within a few per cent of the cavity's
width of the measured one at each time, on the finest mesh of the family.

## Known limitations
The reference data are to be digitised, and a run of 19 minutes of melting on a fine grid
family is a standard- or full-tier case still to be set up. The experiment is
three-dimensional; a 2D run leaves out its front and back walls.

## How to run
`cargo xtask validate fv-gallium-melting-gau-viskanta` runs the smoke test (seconds), or
`cargo test -p fluidcraft-fv --test phase_change gallium_melts_from_the_hot_wall_and_reports_it`.

## Sources (clean-room)
Gau & Viskanta (1986), Brent, Voller & Reid (1988) and Hannoun, Alexiades & Mai (2003), as
above.
