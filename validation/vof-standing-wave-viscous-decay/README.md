# Viscous decay of a small standing wave, scale-resolving models on (`vof-standing-wave-viscous-decay`)

Status: **verified.** The exact solution is built and checked, and a small standing wave on a viscous liquid in a closed
two-phase tank is run with the free-surface solver's **full viscous stress at the interface** off (the default) and on, and with
LES (WALE, Smagorinsky), SST-DDES, SST-IDDES, SST-SAS, SST-DDES with interface damping and SA-DDES (run 2026-12-30, release build).

* **With the full viscous stress on** the decay rate is within 1.7 % of the exact one on 16 cells per wavelength and within 0.8 % on 32, 64 and 128.
  The frequency is 3.6, 1.2, 0.3 and 0.2 % low.
* **With it off, the default,** the wave dies out 36 to 45 % too slowly: the momentum equation then takes the viscous force as ∇·(μ∇u)
  and leaves out ∇·(μ(∇u)ᵀ), which is half of the normal stress that damps a wave at the surface of a viscous liquid. That is what the option is for.
* **With any model on** the decay rate stays within 0.14 % and the frequency within 0.005 % of the run without a
  model (0.17 and 0.008 % on 64 cells), the eddy viscosity stays below 0.2 % of ν, the damping removes 99.99 % of the eddy viscosity in the interface cells, and the
  water volume is conserved to 1e-14.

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
  no surface tension; the VOF solver's defaults otherwise (BDF2, PISO with 3 correctors, the water level in its cell for gravity), the full viscous stress at the interface off except where a row says on.
* Start at rest, η = a cos kx with a k = 0.1 (a = 15.9 mm, half a cell at 32 cells); run 3.7 s (4.5 periods, the amplitude falls
  to 9 % of its start); time step 5 ms (T/160), the flow Courant number stays about 0.02.
* Models: free stream of the k-ω models u = a ω₀, 1 % intensity, ν_t/ν = 10⁻³ (so they start with a tiny eddy viscosity);
  DES hybrid time scale 1/(k a ω₀); LES takes ν_t from the resolved field. Default constants (C_w 0.325, C_s 0.1).
* **Measurement:** the modal amplitude (2/n) Σ η_i cos(k x_i) of the column-integrated water volume at every step; the damped
  cosine e^{−βt}(c₁ cos ωt + c₂ sin ωt) fitted by least squares (Nelder–Mead on β, ω with the linear part solved exactly; the fit
  recovers a synthetic series to 1e-6). The fit's own scatter between the windows t ≥ 0 and t ≥ 0.75 s is at most 0.3 % of the exact rate in β, 0.05 % in ω.
  The period from the zero crossings (0.81391 s, exact 0.81393) agrees with the fit's (+0.02 %).

## Results (32 cells per wavelength; `every_scale_resolving_model…`, about a minute)

Exact: β = 0.66037 1/s, ω = 7.71954 rad/s.

| Run | β (1/s) | error | ω (rad/s) | error | β against baseline | ν_t/ν: mean, largest cell, interface cells |
|---|---|---|---|---|---|---|
| no model | 0.37440 | −43.30 % | 7.71805 | −0.019 % | | 0 |
| LES, WALE | 0.37452 | −43.29 % | 7.71840 | −0.015 % | +0.03 % | 9.3e-5, 1.7e-3, 9.8e-4 |
| LES, Smagorinsky | 0.37461 | −43.27 % | 7.71839 | −0.015 % | +0.05 % | 2.1e-4, 1.3e-3, 1e-3 |
| SST-DDES | 0.37488 | −43.23 % | 7.71822 | −0.017 % | +0.13 % | 1e-3, 1.1e-3, 1.1e-3 |
| SST-IDDES | 0.37488 | −43.23 % | 7.71822 | −0.017 % | +0.13 % | 1e-3, 1.1e-3, 1.1e-3 |
| SST-SAS | 0.37453 | −43.29 % | 7.71803 | −0.020 % | +0.03 % | 1e-3, 1e-3, 1e-3 |
| SST-DDES, interface damping B = 10 | 0.37453 | −43.28 % | 7.71831 | −0.016 % | +0.04 % | 8.6e-4, 1e-3, **1e-8** |
| SA-DDES | 0.37459 | −43.28 % | 7.71830 | −0.016 % | +0.05 % | 9.7e-4, 9.7e-4, 9.7e-4 |

The 10⁻³ of the k-ω models and of Spalart-Allmaras is the free-stream value they start from; the LES models' 10⁻⁴ to 10⁻³ is real (the strain of the wave is
about 1 s⁻¹, so (C Δ)² |S| is a thousandth of ν). SST-IDDES and SST-DDES coincide because the tank has no wall: the delay
function never acts. SA-DDES never leaves its free-stream value, so it tests the plumbing, not an eddy viscosity. **The case cannot show that a model is
right, only that it does no harm to laminar flow, and an eddy viscosity below about 10⁻³ ν is below what it can see.**

## The option that gives the decay

Error of the decay rate and of the frequency against the exact values (`the_baseline_at_three_resolutions` and `the_full_viscous_stress_at_three_resolutions`, both ignored,
about 2 and 15 minutes; the quick test is the 32-cell value with the option on):

| Cells per wavelength | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| option off (the default) | −35.9 % / −2.5 % | −43.3 % / 0.0 % | −44.9 % / +0.9 % | −44.1 % / +1.0 % |
| **option on** | **+1.7 % / −3.6 %** | **−0.2 % / −1.2 %** | **−0.8 % / −0.3 %** | **−0.2 % / −0.2 %** |
| option on, coupling converged (momentum predictor, 3 outer iterations) | +1.3 % / −3.7 % | −0.5 % / −1.2 % | −1.5 % / −0.4 % | |
| option on, time step 2.5 ms | | | −1.2 % / −0.3 % | |

**Off.** The momentum equation takes the viscous stress as ∇·(μ∇u) and leaves out ∇·(μ(∇u)ᵀ): zero for constant μ, and the whole normal-stress half of the interface's viscous stress where μ jumps.
A potential flow has no viscous *force* in the bulk; its damping comes from the normal stress 2μ ∂_z w at the surface, and ∇·(μ∇u) carries half of it. The error does not go away with the grid.

**On.** `full_viscous_stress` (Settings::full_viscous_stress; command `full_viscous_stress.set`; Studio: Physics > Phases > "Full viscous stress at the interface";
default off, and then every run is bit for bit what it was) adds the term from the faces between cells of different viscosity,
Σ_f ± (μ_f − μ_c) (∇u)ᵀ_f S_f, with the face gradient of the two cells' gradients and the compact difference along the cell-to-cell line (`fv/src/vof/inter/stress.rs`;
[docs/models/free-surface-viscous-stress.md](../../docs/models/free-surface-viscous-stress.md)).

**What it took to get there.** Up to 0.14.0 the decay with the option on settled 10 % too low on 64 and 128 cells, and nobody knew why. Two errors were in it, and on 32 cells they nearly cancelled (−2.1 %):

* A cell on the surface took the slip between liquid and gas for a shear, and lost a part of the surface's stress by it (the page above says how). That alone made the decay 9 to 14 % too slow.
* The solver itself damped a wave of this steepness by 13 to 18 % of the exact viscous decay, on every grid, because the pressure's coefficient on a face between water and air was that of air all the way.
  Now it goes away with the grid: 25, 6 and 1.5 % on 16, 32 and 64 cells (a wave in a liquid of 10⁻⁶ m²/s). If it adds to the viscous decay, a part of the good agreement on 16 and 32 cells is luck.

Air and water (μ ratio 55) are much less sensitive to the omitted term, which is why no other case shows it; viscous liquids (oils, mud, melts with a free surface) are not.

## Tolerances

`tolerances.toml`: the exact solver's checks; the bounds of the runs with a model against the baseline (decay rate 1 %, frequency 0.2 %, ν_t/ν 1 % mean and 5 % per
cell, damping at the interface below 1 % of the undamped value; each above what was measured); and the bounds of the run with the full viscous stress on **against the exact values**: at 32 cells the
decay rate and the frequency within 2 % (measured −0.2 % and −1.2 %), at 64 cells (workstation) within 2 % and 1 % (measured −0.8 % and −0.3 %), and one viscosity for both fluids gives the same run
with the option on and off. The baseline without the option has no bound against the exact values: it is the default, and its miss is what the option is for.

## Known limitations

* The default (option off) misses the exact decay rate (above). The turbulence models are only coupling and regression checks here.
* The full viscous stress is explicit and not on the GPU.
* The exact answer is the normal mode of the linear two-fluid problem; the initial-value problem of the same wave (Prosperetti 1981) has a small non-modal part
  that decays algebraically (the fit residual is 0.3 % of the initial amplitude with the option on, most of it that and the nonlinearity of a k = 0.1).
* A free-slip tank: the wall boundary layers of a no-slip tank (the usual experiment) are not tested. One amplitude, one liquid, one gas.
* The eddy viscosities are tiny here (laminar flow): a model that was wrong by 100 % in ν_t would pass. Turbulent free-surface flow with an exact answer does not exist.

## How to run

* `cargo xtask validate vof-standing-wave-viscous-decay` — quick tier: the exact solver's checks and every model at 32 cells per wavelength (about a minute once built).
* Full tier (workstation, about 15 minutes on 4 cores): `cargo test --release -p fluidcraft-fv --test vof_standing_wave_decay full_64 -- --ignored --nocapture`
  (or `cargo xtask validate vof-standing-wave-viscous-decay --tier full`).
* Baseline at three resolutions: `… --test vof_standing_wave_decay the_baseline_at_three -- --ignored --nocapture`.
* The full viscous stress on: quick (32 cells, 10 s) `… --test vof_standing_wave_decay the_full_viscous_stress_gives -- --nocapture`; 64 cells (about 5 minutes) `… full_viscous_stress_64 -- --ignored --nocapture`;
  all three resolutions, default and converged coupling (about 15 minutes) `… the_full_viscous_stress_at_three_resolutions -- --ignored --nocapture`
  (the environment variables `STANDING_WAVE_CELLS=64`, `STANDING_WAVE_COUPLING=default|converged` and `STANDING_WAVE_DT_MS=2.5` pick the resolutions, the coupling and the largest time step).

## Sources (clean-room: books and papers only)

* Lamb, H., *Hydrodynamics*, 6th ed., Cambridge, 1932, arts. 230, 348–349. Chandrasekhar, S., *Hydrodynamic and Hydromagnetic Stability*, Oxford, 1961, sec. 92.
* Prosperetti, A., "Viscous effects on small-amplitude surface waves", Phys. Fluids 19, 195–203, 1976; "Motion of two superposed viscous fluids", Phys. Fluids 24, 1217–1223, 1981.
* The free-surface turbulence set-up and the interface damping: `docs/models/free-surface-des.md` (Egorov 2004 damping as Frederix et al. 2018 write it).
