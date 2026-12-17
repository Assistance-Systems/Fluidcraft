# Viscous decay of a small standing wave, scale-resolving models on (`vof-standing-wave-viscous-decay`)

Status: **not validated yet.** The case runs (re-run 2026-12-17, release build, 4 cores): the exact solution is built and
checked, and a small standing wave on a viscous liquid in a closed two-phase tank is run with no model and with LES
(WALE, Smagorinsky), SST-DDES, SST-IDDES, SST-SAS, SST-DDES with interface damping, and SA-DDES. **What holds:** with any
model on, the decay rate stays within 0.04 % and the frequency within 0.001 % of the run without a model, the eddy viscosity
stays below 0.2 % of ν, the damping removes 99.99 % of the eddy viscosity in the interface cells, and the water volume
is conserved to 1e-15. **What does not:** the run without a model misses the exact viscous decay rate by −36.6 % at 32 cells
per wavelength (−2.2 % at 16, −47.1 % at 64) and the frequency by +1.0 % (+5.2 %, −2.5 %). The error is in the free-surface
solver's viscous stress, not in the turbulence models (see "What the miss is"). The exact answer is therefore matched by
nothing yet, and the case stays `not-validated` until the interface stress is fixed.

## Purpose

A closed tank with a viscous liquid is the plainest flow with a free surface that has an exact answer with viscosity in it:
a small standing wave decays at a rate set by ν alone. A scale-resolving model that is switched on in such a flow must do
nothing (the flow is laminar, a Reynolds number of a few): the subgrid or hybrid eddy viscosity must stay small against ν,
the interface damping must remove it at the interface, and the decay must stay what it was without the model. The case
measures that against a baseline without a model and, separately, the baseline against the exact solution.

## Reference (exact)

Linear waves e^{ikx + st} on the interface z = 0 between a liquid below (ρ₁, μ₁) and a gas above (ρ₂, μ₂), both deep,
no surface tension: Lamb, *Hydrodynamics*, 6th ed. (1932), art. 349 (free surface); Chandrasekhar, *Hydrodynamic and
Hydromagnetic Stability* (1961), sec. 92 (two viscous fluids); Prosperetti, Phys. Fluids 19, 195 (1976) and 24, 1217 (1981)
(the initial-value problem: the damped normal mode is its late-time answer). With u = φ_x + ψ_z, w = φ_z − ψ_x, φ₁ = A₁e^{kz},
ψ₁ = B₁e^{m₁z} below, φ₂ = A₂e^{−kz}, ψ₂ = B₂e^{−m₂z} above, m_j² = k² + sρ_j/μ_j, p′_j = −ρ_j s φ_j, and the interface displacement
η = w/s, the conditions at z = 0 are: (i) w₁ = w₂; (ii) u₁ = u₂; (iii) μ₁(∂_z u₁ + ∂_x w₁) = μ₂(∂_z u₂ + ∂_x w₂); (iv)
[(ρ₁ − ρ₂) g + σk²] η − p′₁ + p′₂ + 2μ₁∂_z w₁ − 2μ₂∂_z w₂ = 0. The determinant of this 4 × 4 system is zero at the growth
rates s; the test finds the least damped root by a complex secant iteration. It checks the solver before using it: for a free
surface it equals the root of Lamb's closed form (s + 2νk²)² + gk = 4ν²k³(k² + s/ν)^{1/2} to nine digits, in the inviscid limit it is
√(gk(ρ₁ − ρ₂)/(ρ₁ + ρ₂)) (and the capillary-gravity value), the gas's viscous layer raises the thin-layer decay over Lamb's by 4β_gas
(a Stokes-layer estimate: the gas's potential flow moves against the interface) to 2.8 %, and swapping the fluids with gravity
reversed gives the same root to 1e-9. For the case's parameters (`reference.csv`; k = 2π/m, liquid ρ 998.2 kg/m³ and
ν = 0.01 m²/s, air, ε = νk²/ω₀ = 0.050): **decay rate 0.66037 1/s, angular frequency 7.7195 rad/s (period 0.81393 s)**; Lamb's
2νk² = 0.790 1/s is 19.6 % above the exact rate, the free surface without gas 0.12 % above.

## Set-up

* Tank 1 m wide (one wavelength) and 1.5 m high, liquid 1 m deep, air above; free-slip walls on all sides (the cosine mode
  satisfies them exactly, so no wall layers); 2-D, 32 cells per wavelength (quick) or 64 (full), square cells.
* Phases: liquid ρ 998.2 kg/m³, ν 0.01 m²/s (silicone oil of 10 000 cSt); air ρ 1.204, μ 1.813e-5 Pa s; g = 9.81 m/s²;
  no surface tension; the VOF solver's defaults otherwise (BDF2, PISO with 3 correctors, level-potential gravity).
* Start at rest, η = a cos kx with a k = 0.1 (a = 15.9 mm, half a cell at 32 cells); run 3.7 s (4.5 periods, the amplitude falls
  to 9 % of its start); time step 5 ms (T/160), the flow Courant number stays about 0.02.
* Models: free stream of the k-ω models u = a ω₀, 1 % intensity, ν_t/ν = 10⁻³ (so they start with a tiny eddy viscosity);
  DES hybrid time scale 1/(k a ω₀); LES takes ν_t from the resolved field. Default constants (C_w 0.325, C_s 0.1).
* **Measurement:** the modal amplitude (2/n) Σ η_i cos(k x_i) of the column-integrated water volume at every step; the damped
  cosine e^{−βt}(c₁ cos ωt + c₂ sin ωt) fitted by least squares (Nelder–Mead on β, ω with the linear part solved exactly; the fit
  recovers a synthetic series to 1e-6). The fit's own scatter between the windows t ≥ 0 and t ≥ 0.75 s is 0.6 % of the exact rate in β, 0.1 % in ω.
  The period from the zero crossings (0.80545 s, −1.04 %) agrees with the fit's (−0.96 %).

## Results (32 cells per wavelength; `every_scale_resolving_model…`, 165 s)

Exact: β = 0.66037 1/s, ω = 7.71954 rad/s.

| Run | β (1/s) | error | ω (rad/s) | error | β against baseline | ν_t/ν: mean, largest cell, interface cells |
|---|---|---|---|---|---|---|
| no model | 0.41889 | −36.57 % | 7.79439 | +0.970 % | | 0 |
| LES, WALE | 0.41898 | −36.55 % | 7.79445 | +0.970 % | +0.02 % | 1e-4, 1.6e-3, 1.0e-3 |
| LES, Smagorinsky | 0.41905 | −36.54 % | 7.79445 | +0.970 % | +0.04 % | 2e-4, 1.2e-3, 9.7e-4 |
| SST-DDES | 0.41902 | −36.55 % | 7.79445 | +0.970 % | +0.03 % | 1e-3, 1e-3, 7.4e-4 |
| SST-IDDES | 0.41902 | −36.55 % | 7.79445 | +0.970 % | +0.03 % | 1e-3, 1e-3, 7.4e-4 |
| SST-SAS | 0.41900 | −36.55 % | 7.79446 | +0.971 % | +0.02 % | 1e-3, 1e-3, 7.4e-4 |
| SST-DDES, interface damping B = 10 | 0.41895 | −36.56 % | 7.79448 | +0.971 % | +0.02 % | 9e-4, 1e-3, **2e-8** |
| SA-DDES | 0.41895 | −36.56 % | 7.79448 | +0.971 % | +0.01 % | 0 (the SA free stream is ν̃ = 0) |

The k-ω models' 10⁻³ is the free-stream value they start from; the LES models' 10⁻⁴ to 10⁻³ is real (the strain of the wave is
about 1 s⁻¹, so (C Δ)² |S| is a thousandth of ν). SST-IDDES and SST-DDES coincide because the tank has no wall: the delay
function never acts. SA-DDES never leaves ν_t = 0, so it tests the plumbing, not an eddy viscosity. **The case cannot show that a model is
right, only that it does no harm to laminar flow, and an eddy viscosity below about 10⁻³ ν is below what it can see.**

## What the miss is

Baseline against exact, with no model (`the_baseline_at_three_resolutions`, ignored, 2 minutes):

| Cells per wavelength | 16 | 32 | 64 |
|---|---|---|---|
| decay rate | 0.6458 (−2.2 %) | 0.4189 (−36.6 %) | 0.3496 (−47.1 %) |
| angular frequency | 8.119 (+5.2 %) | 7.794 (+1.0 %) | 7.525 (−2.5 %) |

The error grows with the resolution, so it is not discretisation error that refinement removes. The VOF momentum equation takes the viscous
stress as ∇·(μ∇u) and leaves out ∇·(μ(∇u)ᵀ) (said in the header of `fv/src/vof/inter.rs`: "not yet included"; it is zero for constant μ and
exists in the code for rotating zones only). A potential flow has no viscous *force* in the bulk; its damping comes from the normal stress 2μ ∂_z w
at the surface, and ∇·(μ∇u) carries half of it. The limit is therefore about half of 2νk² (0.40 1/s) less the surface layer, consistent with 0.35 at 64 cells; at
16 cells the interface's numerical damping makes up the rest by accident. Switching the missing term on explicitly, (∇u)ᵀ·∇μ with the cells' velocity gradient and the Gauss
gradient of the face viscosities (the rotating zones' `transpose_stress`, made unconditional in a throw-away experiment that is not kept), gave +28.9 % in β
and −1.2 % in ω at 32 cells: the right direction and size, an overshoot, not the exact value. A sharp 10⁶ jump of μ across one cell
needs more than an explicit lagged term (harmonic face averaging of μ, or a conservative face form of the transposed stress); that is the fix this case waits for.
Air and water (μ ratio 55) are probably much less sensitive, which would be why no earlier case showed it; viscous liquids (oils, mud, melts with a free surface) are not.

## Tolerances

`tolerances.toml`: the exact solver's checks, the bounds of the runs with a model against the baseline (decay rate 1 %, frequency 0.2 %, ν_t/ν 1 % mean and 5 % per
cell, damping at the interface below 1 % of the undamped value; each above what was measured), and the reason that nothing is asserted about the baseline against the exact
values. The full run (64 cells per wavelength) uses the same bounds.

## Known limitations

* The baseline misses the exact decay rate (above); the case is a coupling and regression check of the turbulence models until the interface stress is right.
* The exact answer is the normal mode of the linear two-fluid problem; the initial-value problem of the same wave (Prosperetti 1981) has a small non-modal part
  that decays algebraically (the fit residual of the baseline is 0.3 % of the initial amplitude, most of it that and the nonlinearity of a k = 0.1).
* A free-slip tank: the wall boundary layers of a no-slip tank (the usual experiment) are not tested. One amplitude, one liquid, one gas.
* The eddy viscosities are tiny here (laminar flow): a model that was wrong by 100 % in ν_t would pass. Turbulent free-surface flow with an exact answer does not exist.

## How to run

* `cargo xtask validate vof-standing-wave-viscous-decay` — quick tier: the exact solver's checks and every model at 32 cells per wavelength (about 3 minutes once built).
* Full tier (workstation, about 15 minutes on 4 cores): `cargo test --release -p fluidcraft-fv --test vof_standing_wave_decay full_64 -- --ignored --nocapture`
  (or `cargo xtask validate vof-standing-wave-viscous-decay --tier full`).
* Baseline at three resolutions: `… --test vof_standing_wave_decay the_baseline_at_three -- --ignored --nocapture`.

## Sources (clean-room: books and papers only)

* Lamb, H., *Hydrodynamics*, 6th ed., Cambridge, 1932, arts. 230, 348–349. Chandrasekhar, S., *Hydrodynamic and Hydromagnetic Stability*, Oxford, 1961, sec. 92.
* Prosperetti, A., "Viscous effects on small-amplitude surface waves", Phys. Fluids 19, 195–203, 1976; "Motion of two superposed viscous fluids", Phys. Fluids 24, 1217–1223, 1981.
* The free-surface turbulence set-up and the interface damping: `docs/models/free-surface-des.md` (Egorov 2004 damping as Frederix et al. 2018 write it).
