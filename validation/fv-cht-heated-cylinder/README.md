# Cylinder with internal heat generation in cross flow (`fv-cht-heated-cylinder`)

## Purpose
A heated body cooled by a cross flow, the everyday conjugate case (a resistor, a cable, a
heating rod): heat made inside a solid leaves through its surface into the flow. It checks the
heat source in a solid, the solid's temperature field against an exact result, and the heat
transfer from the flow against a correlation of measurements.

## Reference
* **Exact (conduction inside):** with uniform generation q''' in a cylinder of radius R and
  conductivity k_s, the temperature is q'''(R² − r²)/(4k_s) plus a harmonic function, so
  T_centre − (mean surface temperature) = q''' R²/(4k_s) whatever the flow does to the
  surface temperature (the mean-value property; for a uniform surface it is Incropera &
  DeWitt, §3.5.2). In the settled state the surface gives off what the solid makes:
  q''' π R² per metre, q''' R / 2 per m² on average. Both hold for time averages of a
  periodic flow too.
* **Correlation (heat transfer from the flow):** Churchill, S.W., Bernstein, M. (1977), "A
  correlating equation for forced convection from gases and liquids to a circular cylinder
  in crossflow", *Journal of Heat Transfer* 99(2), 300–306, for the mean Nusselt number, good
  to some 20 %. It is for a uniform surface temperature, which a body making heat inside has
  only roughly.
* reference.csv holds the exact values and the correlation's value for this set-up.

## Set-up
* Cylinder D = 20 mm of the built-in PVC (k = 0.16 W/(m·K), so Bi = h R / k ≈ 1.5: the
  inside matters), making q''' = 1·10⁵ W/m³ (31.4 W per metre).
* Built-in air at 15 °C, U = 1 m/s, T∞ = 293.15 K: Re_D = 1369, Pr = 0.711; buoyancy is
  negligible (Richardson number 0.014).
* 2D (one cell thick), domain about 10 D upstream, 20 D downstream, 20 D across; about 100
  cells around the cylinder, stretched to the wall; the solid meshed with 20 or more cells
  across.
* Transient and laminar (the wake sheds vortices), started from a steady run: the solid
  takes minutes to settle (ρ c_p R/(2h) ≈ 300 s, R²/α ≈ 900 s) against a shedding period of
  about 0.1 s, so settle it steady first, then average at least 20 shedding periods.
* Compare: mean surface heat flux, centre minus mean surface temperature, mean surface
  temperature (→ Nu = h D / k with h = q''/(T̄_s − T∞)).

## Results
None yet: the case has no run of its own. The quick run is a smoke test of a solid making
heat (20 W in a block, run in time, restarted from a checkpoint).

## Tolerances
Proposed in tolerances.toml: 1–2 % on the exact quantities, 20 % on the correlation.

## Known limitations
Needs the 2D cylinder mesh (the automated mesh, or a polyhedral mesh with the part's surface
as its own patch) and a transient run of some minutes; not set up yet.

## How to run
`cargo xtask validate fv-cht-heated-cylinder` (quick tier: the smoke test).

## Sources (clean-room)
Churchill & Bernstein (1977) above; Incropera, F.P. et al. (2007), *Fundamentals of Heat and
Mass Transfer*, 6th ed., Wiley, §3.5.2 (conduction with generation in a cylinder), §7.4
(cylinder in cross flow).
