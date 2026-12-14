# KCS in regular head waves, Tokyo 2015 Case 2.10 (`kcs-waves`)

## Purpose
The step from the calm-water hull ([`kcs-resistance`](../kcs-resistance/)) to seakeeping: the
KRISO Container Ship towed at constant speed in regular head waves, free to heave and pitch.
It exercises the wave inlet and damping zones ([`vof-wave-tank`](../vof-wave-tank/)), the
two-phase RANS solver around a hull and the coupled heave/pitch motion over many wave
encounters.

Status: **not validated**. The reference data, conditions and targets are in place; the run
waits for the calm-water case to give a trusted C_T, since every quantity here is measured on
top of it.

## Reference
Tokyo 2015 Workshop on CFD in Ship Hydrodynamics, Case 2.10. Measurements by FORCE Technology
(Simonsen et al. 2008, model 2, scale 1:37.89). The conditions:

| Condition | λ (m) | H (m) | λ/Lpp |
|---|---|---|---|
| C0 | calm | | |
| C1 | 3.949 | 0.062 | 0.65 |
| C2 | 5.164 | 0.078 | 0.85 |
| C3 | 6.979 | 0.123 | 1.15 |
| C4 | 8.321 | 0.149 | 1.37 |
| C5 | 11.840 | 0.196 | 1.95 |

[reference.csv](reference.csv) cites three values, for C3, the condition to run first: the
first-harmonic heave amplitude 0.90 ζ (ζ = H/2), the first-harmonic pitch amplitude 0.75 kζ
(k = 2π/λ) and the mean C_T 14.2 × 10⁻³ (on S/Lpp² = 0.1818 with rudder). A quantity is written
X(t) = X0 + Σ Xn cos(2nπ f_e t + γn) with f_e the encounter frequency and the wave crest at the
FP at t = 0. Heave is positive up, pitch positive bow up, at the centre of gravity.

The measured harmonics of all six conditions are not in the repository: the workshop's case
workbook states no terms of use. Get `[Identifier]_6conditions_2-10_20150914.xlsx` from
https://t2015.nmri.go.jp/Instructions_KCS/Case_2.10/Case_2-10.html to compare the other
conditions and harmonics. The hull IGES carries no stated terms either and is not here: get
`KCS_hull_Case2-11.zip` from https://t2015.nmri.go.jp/kcs_gc.html.

## Set-up (planned)
Model 2: Lpp 6.0702 m, draft 0.2850 m, displacement 0.9571 m³, KG 0.378 m, GM 0.0158 m,
k_yy = 0.252 Lpp, LCB −1.48 % Lpp (forward positive), U = 2.017 m/s, Fr = 0.261,
Re = 1.074 × 10⁷, ρ = 998.63 kg/m³, ν = 1.14 × 10⁻⁶ m²/s.

The calm-water domain of `kcs-resistance` with the inflow replaced by a wave inlet (Stokes
waves from `fluidcraft-waves`, carried by the towing stream) and damping zones of one wave length
at the inlet and two at the outlet and side, the free hull released in heave and pitch after
the ramp. C3 first (λ/Lpp = 1.15, near resonance, the largest motions), then C5 and C1. At
least 10 encounter periods; the harmonics are taken over the last 5, as in the workshop.
Long runs go through restart files and are resumed.

## Tolerances
See tolerances.toml: first-harmonic heave and pitch within 10 %, mean C_T in waves within 15 %
(for C3 against the cited values, for the other conditions against the workbook).
The quick tier runs the wave tank the case builds on.

## Sources
- Tokyo 2015 Workshop, Case 2.10 instructions and EFD workbook (link above).
- C. D. Simonsen et al. (2008), EFD and CFD for KCS heaving and pitching
  in regular head waves, Proc. 27th Symp. on Naval Hydrodynamics, Seoul.
