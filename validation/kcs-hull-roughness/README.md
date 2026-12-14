# KCS at full scale with a painted hull: rough hull against the ITTC 1978 roughness allowance (`kcs-hull-roughness`)

## Purpose
Ship resistance at full scale needs the roughness of the paint. The ITTC 1978 performance
prediction adds it to the smooth hull's friction as the roughness allowance ΔC_F; a CFD hull
can carry it directly as an equivalent sand-grain height. This case compares the two on the
KCS, so users know what the rough hull gives against the method they are used to, and that
adding both counts the roughness twice (the advisor's `bp.physics.hull_roughness`).

## Reference
No measured data: the KCS is a design hull with towing-tank data at model scale only (Tokyo
2015, see `kcs-resistance`), where the paint is hydraulically smooth (k_s+ ≈ 2 for 30 μm).
* ITTC Recommended Procedure 7.5-02-03-01.4, *1978 ITTC Performance Prediction Method*: the
  roughness allowance ΔC_F = 0.044 [(AHR/L)^(1/3) − 10 Re^(−1/3)] + 0.000125 (Townsin's
  formula, recommended by the 17th ITTC, 1984), AHR = 150 μm for a new hull.
* R. L. Townsin, D. Byrne, T. E. Svensen and A. Milne (1981), "Estimating the technical and
  economic penalties of hull and propeller roughness", *Trans. SNAME* 89, 295–318.
* M. P. Schultz (2007), "Effects of coating roughness and biofouling on ship resistance and
  powering", *Biofouling* 23(5), 331–341, Table 2: AHR 150 μm ↔ k_s 30 μm for a typical
  as-applied antifouling coating.

This is a code-to-method comparison, not a validation against measurements; reference.csv
stays empty until the full-scale set-up fixes L, speed and ν.

## Set-up
To be set up: the KCS hull at full scale (Lpp 230 m, 24 knots, Re ≈ 2.4e9), double body
(single phase, a symmetry plane at the waterline: the free-surface solver has no rough walls),
k-ω SST with wall functions (y+ 100–1000 at full scale), once smooth and once with the hull's
*Wall roughness* = *Sand-grain height* 0.03 mm. Compare C_F(rough) − C_F(smooth) with ΔC_F
for AHR = 150 μm (about 0.18e-3 at this L and Re: about 13 % of the smooth C_F).

## Results
None yet.

## Tolerances
None (informational comparison).

## Known limitations
The hull geometry is not in the repository (see `kcs-resistance`). The double body leaves out
the wave resistance, which the roughness hardly changes. Townsin's formula is an empirical
average over ships; a CFD difference of ±30 % from it is within the scatter it was fitted to.

## How to run
`cargo xtask validate kcs-hull-roughness` (quick tier: the rough-wall law in a channel).

## Sources (clean-room)
* ITTC 7.5-02-03-01.4; Townsin et al. (1981); Schultz (2007).
* docs/models/wall-roughness.md; validation/kcs-resistance/README.md (the hull and its source).
