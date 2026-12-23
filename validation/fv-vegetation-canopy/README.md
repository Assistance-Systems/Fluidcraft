# Wind in a deep forest, and trees across a channel (`fv-vegetation-canopy`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks what a vegetation zone does to the flow: the drag of the leaves, the turbulence they make and break up
in the k-ε and k-ω models, and the heat they take from the air.

## Reference
All of it exact; the values in reference.csv follow from the formulas below, and
`fv/tests/vegetation.rs` derives them.

* **A deep forest.** In a uniform forest much deeper than its drag length 1/(C_d a), without a pressure
  gradient, the wind dies out downwards from the treetops as U = U_h exp(b z), with k = K U² and
  ε = E C_d a U³. The equations of momentum, k and ε then say 2 C_μ K² (b/(C_d a))² = E,
  ½ + β_p + (3/σ_k − β_d) K = E and ½ C1 + C_ε4 β_p + (6/σ_ε − C_ε5 β_d) K = C2 E: two linear equations for
  K and E, and b from the first. The k-ω models give the same with ε = β* k ω. The exponential wind is the
  profile of Inoue (1963) for the inside of canopies.
* **Far inside plants** in a uniform wind, the turbulence the leaves make and break up balances the
  dissipation: k/u² = (β_p/β_d) (C2 − C_ε4)/(C2 − C_ε5).
* **Trees across a channel** take Δp = ρ C_d a u² L from the pressure and ΔT = q L/(ρ c_p u) from the
  temperature.

Kind: exact.

## Set-up
* **Deep forest.** C_d a = 0.5 1/m, 3 m/s at the treetops, two-dimensional, 20 m long and 1.5 decay lengths
  deep in 20 × 40 cells. The inflow, the treetops and the floor carry the exact solution; the run starts
  from the treetops' wind and turbulence everywhere. The standard k-ε model with the constants of Katul et
  al. (2004), Liu et al. (1996) and Green (1992), and k-ω SST and k-ω (Wilcox 2006) with those of Katul.
* **Far inside.** 20 m of plants with C_d a = 0.5 1/m in 200 cells, 2 m/s with k = 0.01 u² at the inlet,
  Liu's constants, six turbulence models.
* **Across a channel.** A zone of a case file, 10 m long, that fills a channel 20 m long: a = 1.5 m²/m³,
  C_d = 0.2, 300 W/m³, air of 1.2 kg/m³ and 1000 J/(kg·K) at 2 m/s, k-ω SST with the energy equation.
* Steady SIMPLE, second order in space, 64-bit numbers. In the first two the kinematic viscosity is 10⁻⁹ m²/s, so
  that only the turbulence mixes, and the walls are taken to be far away.

## Results
The largest error in any cell of the downwind half of the deep forest:

| Model and constants | b/(C_d a), exact | k/U², exact | u*/U_h | U | k | ω |
|---|---|---|---|---|---|---|
| Standard k-ε, Katul et al. | 6.989 | 0.3105 | 0.267 | 0.06 % | 0.13 % | 0.12 % |
| Standard k-ε, Liu et al. | 17.10 | 0.1596 | 0.171 | 0.06 % | 0.13 % | 0.11 % |
| Standard k-ε, Green | 0.988 | 1.2328 | 0.711 | 0.06 % | 0.14 % | 0.12 % |
| k-ω SST, Katul et al. | 9.239 | 0.2515 | 0.233 | 0.08 % | 0.14 % | 0.05 % |
| k-ω (2006), Katul et al. | 6.666 | 0.2734 | 0.274 | 0.08 % | 0.13 % | 0.08 % |

k/u² far inside plants:

| Model | Computed | Exact |
|---|---|---|
| Standard k-ε | 0.079545 | 0.079545 |
| RNG k-ε | 0.041667 | 0.041667 |
| Realizable k-ε | 0.076880 | 0.076923 |
| k-ω (2006) | 0.060393 | 0.060393 |
| k-ω SST, and EARSM | 0.079545 | 0.079545 |

Trees across a channel: a force of 5.758 N against 5.76 N, and the pressure drop of 14.4 Pa and the
temperature drop of 1.25 K within 0.2 %.

23 December 2026, on the CPU; all of it takes about half a minute.

## Tolerances
1 % for the forest and 0.5 % far inside, which leaves room for other computers' rounding and not for a
missing or doubled term: any of the four constants off by a tenth moves K or b by several per cent.

## Known limitations
* The solutions check that the equations are solved as they are written, not that they describe a forest.
  The measured u*/U_h at the top of forests and crops is about 0.3 (below 0.33 after Raupach, Antonia &
  Rajagopalan 1991); the default constants give 0.23 to 0.27. A comparison with a measured profile is still
  to be made.
* No crown with an edge the wind turns past is part of the case. How many cells such a crown needs is measured
  in [Trees and other vegetation in the wind](../../docs/models/vegetation.md#the-mesh).

## How to run
`cargo xtask validate fv-vegetation-canopy` (quick tier), or directly
`cargo test --release -p fluidcraft-fv --test vegetation -- --nocapture`. Each run prints its solution and
its errors.

## Sources (clean-room)
* E. Inoue, "On the turbulent structure of airflow within crop canopies", *Journal of the Meteorological
  Society of Japan* 41, 317–326, 1963.
* G. G. Katul, L. Mahrt, D. Poggi & C. Sanz, "One- and two-equation models for canopy turbulence",
  *Boundary-Layer Meteorology* 113, 81–109, 2004.
* J. Liu, J. M. Chen, T. A. Black & M. D. Novak, "E-ε modelling of turbulent air flow downwind of a model
  forest edge", *Boundary-Layer Meteorology* 77, 21–44, 1996.
* S. R. Green, "Modelling turbulent air flow in a stand of widely-spaced trees", *PHOENICS Journal of
  Computational Fluid Dynamics and its Applications* 5, 294–312, 1992.
* A. Viana Parente Lopes, J. M. L. M. Palma & J. Silva Lopes, *Journal of Fluid Mechanics* 910, A7, 2021
  (the sets of constants side by side).
