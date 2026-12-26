# Solids that touch: a contact resistance in series, flat and round (`fv-cht-contact`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the heat that crosses from one solid part to another where they touch, and the resistance of the
joint between them (`solid.contact`). It covers the whole way from the case to the answer: finding where
the surfaces of two parts meet, meshes that do not match, solids that are solved together, the solid's
condition for its outside (`solid.outside`) and what the run says of a contact at its end.

## Reference
* **Flat.** A still layer of fluid, two walls with a joint between them and convection behind them, all in
  series: q = ΔT / (L_f/k_f + L₁/k₁ + R″ + L₂/k₂ + 1/h), with the step q R″ in temperature across the joint.
  F. P. Incropera, D. P. DeWitt, T. L. Bergman & A. S. Lavine, *Fundamentals of Heat and Mass Transfer*,
  6th ed., Wiley, 2007, §3.1.3 (composite wall) and §3.1.4 (contact resistance). A layer of paste of thickness t
  and conductivity k has R″ = t/k.
* **Round.** A pipe held at T_i inside with a layer around it that convection cools:
  Q = 2πL (T_i − T∞) / (ln(r₂/r₁)/k₁ + R″/r₂ + ln(r₃/r₂)/k₂ + 1/(h r₃)). The same book, §3.3.1.

Kind: exact. No data files; the values in reference.csv follow from the formulas above.

## Set-up
* **Flat.** A gap of 0.1 m with a still fluid of 1 W/(m·K), held at 400 K on its far side; a "Chip" of
  30 mm and 5 W/(m·K); 0.2 mm of paste of 0.01 W/(m·K), R″ = 0.02 m²·K/W; a "Sink" of 50 mm and 20 W/(m·K),
  cooled by 50 W/(m²·K) to 290 K at its back. Cross-section 60 × 40 mm. 10 × 3 × 2 cells in the fluid; the two
  parts are meshed one by one from their surfaces. The paste is given as
  `solid.contact` with `{"type": "layer", "thickness": 2e-4, "conductivity": 0.01}`.
* **Round.** A pipe from 20 to 24 mm radius, 15 W/(m·K), held at 400 K inside, in a layer out to 30 mm of
  25 W/(m·K) that 2000 W/(m²·K) cools to 300 K outside: a condition for the outside of the layer, not for a
  surface of it. With R″ = 3·10⁻⁴ m²·K/W between them, and as one piece. The pipe is drawn with 48 corners and
  the layer with 60, turned against each other, so that the two surfaces lie up to 40 µm apart and nowhere
  match. 1 mm cells.
* Steady. The solids are solved together in every outer iteration: 600 iterations for the flat case, whose
  still fluid settles slowly, and 10 for the round one.

## Results
| Quantity | Computed | Exact |
|---|---|---|
| Flat: heat flow through all four surfaces | within 10⁻⁶ | 1.77778 W |
| Flat: the chip's side of the joint | within 10⁻⁵ K | 321.4815 K |
| Flat: step in temperature across the joint | within 10⁻⁵ K | 14.8148 K |
| Round with R″: heat flow | 249.88 W (−0.08 %) | 250.09 W |
| Round as one piece: heat flow | 332.65 W (−0.08 %) | 332.91 W |

23 December 2026, on the CPU; all of it takes a few seconds.

## Tolerances
The flat case is linear in every layer, which the finite volumes give exactly, so its tolerances are those of
the iterative solution. The round one has the error of its mesh, 1 mm cells with stepped sides snapped onto a
polygon, for which 1 % leaves room; the area the two parts share is held to 1 % too, and what goes in on
the inside has to come out on the outside to 10⁻⁶.

## Known limitations
One resistance for the whole of the shared surface, which does not follow the temperature or the pressure on
the joint. The resistance of a real joint is an input: no model of rough surfaces is checked here.

## How to run
`cargo xtask validate fv-cht-contact` (quick tier, seconds). Directly:
`cargo test -p fluidcraft-fv --test cht_contact`.

## Sources (clean-room)
Incropera, F.P., DeWitt, D.P., Bergman, T.L., Lavine, A.S. (2007), *Fundamentals of Heat and Mass Transfer*,
6th ed., Wiley, §3.1 and §3.3. Coupling: Patankar, S.V. (1980), *Numerical Heat Transfer and Fluid Flow*,
Hemisphere, §4.2–4.3 (interface conductance as resistances in series).
