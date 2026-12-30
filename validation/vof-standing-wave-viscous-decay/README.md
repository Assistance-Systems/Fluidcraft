# Viscous decay of a small standing wave, scale-resolving models on (`vof-standing-wave-viscous-decay`)

Status: **partial.** The exact solution is built and checked, and a small standing wave on a viscous liquid in a closed
two-phase tank is run with the free-surface solver's **full viscous stress at the interface** off (the default) and on, and with
LES (WALE, Smagorinsky), SST-DDES, SST-IDDES, SST-SAS, SST-DDES with interface damping and SA-DDES (re-run 2026-12-25, release build,
4 cores). **What holds:** with any model on, the decay rate stays within 0.14 % and the frequency within 0.005 % of the run without a
model, the eddy viscosity stays below 0.2 % of ν, the damping removes 99.99 % of the eddy viscosity in the interface cells, and the
water volume is conserved to 1e-15. **The viscous decay:** the run with the stress at the default (off) misses the exact decay rate by
−36.4 % at 32 cells per wavelength (−2.5 % at 16, −44.6 % at 64, −44.8 % at 128) and the frequency by +1.2 % (+5.5 %, +1.4 %, +1.2 %), because the momentum equation
takes the viscous force as ∇·(μ∇u) and leaves out ∇·(μ(∇u)ᵀ); **with the option on** the decay rate is **−2.1 %** and the frequency
**+0.38 %** at 32 cells, −10.4 % and +0.56 % at 64, −10.0 % and +0.43 % at 128, +30.5 % and +5.1 % at 16.
That is *partial*, not validated: within a few per cent at 32 cells, but on finer meshes the decay rate settles 10 % too low (why is not understood;
the 32-cell agreement is helped by the interface-capturing scheme's own damping; see "What the miss was").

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
  no surface tension; the VOF solver's defaults otherwise (BDF2, PISO with 3 correctors, level-potential gravity), the full viscous stress at the interface off except where a row says on.
* Start at rest, η = a cos kx with a k = 0.1 (a = 15.9 mm, half a cell at 32 cells); run 3.7 s (4.5 periods, the amplitude falls
  to 9 % of its start); time step 5 ms (T/160), the flow Courant number stays about 0.02.
* Models: free stream of the k-ω models u = a ω₀, 1 % intensity, ν_t/ν = 10⁻³ (so they start with a tiny eddy viscosity);
  DES hybrid time scale 1/(k a ω₀); LES takes ν_t from the resolved field. Default constants (C_w 0.325, C_s 0.1).
* **Measurement:** the modal amplitude (2/n) Σ η_i cos(k x_i) of the column-integrated water volume at every step; the damped
  cosine e^{−βt}(c₁ cos ωt + c₂ sin ωt) fitted by least squares (Nelder–Mead on β, ω with the linear part solved exactly; the fit
  recovers a synthetic series to 1e-6). The fit's own scatter between the windows t ≥ 0 and t ≥ 0.75 s is 0.6 % of the exact rate in β, 0.1 % in ω.
  The period from the zero crossings (0.80545 s, −1.04 %) agrees with the fit's (−0.96 %).

## Results (32 cells per wavelength; `every_scale_resolving_model…`, about a minute)

Exact: β = 0.66037 1/s, ω = 7.71954 rad/s.

| Run | β (1/s) | error | ω (rad/s) | error | β against baseline | ν_t/ν: mean, largest cell, interface cells |
|---|---|---|---|---|---|---|
| no model | 0.41981 | −36.43 % | 7.81071 | +1.181 % | | 0 |
| LES, WALE | 0.42016 | −36.37 % | 7.81104 | +1.185 % | +0.09 % | 1e-4, 1.5e-3, 7.8e-4 |
| LES, Smagorinsky | 0.42024 | −36.36 % | 7.81104 | +1.185 % | +0.10 % | 2e-4, 1.2e-3, 1.0e-3 |
| SST-DDES | 0.42037 | −36.34 % | 7.81090 | +1.183 % | +0.13 % | 1e-3, 1.1e-3, 1.1e-3 |
| SST-IDDES | 0.42037 | −36.34 % | 7.81090 | +1.183 % | +0.13 % | 1e-3, 1.1e-3, 1.1e-3 |
| SST-SAS | 0.42005 | −36.39 % | 7.81075 | +1.182 % | +0.06 % | 1e-3, 1.0e-3, 1.0e-3 |
| SST-DDES, interface damping B = 10 | 0.42010 | −36.38 % | 7.81101 | +1.185 % | +0.07 % | 9e-4, 1e-3, **2e-8** |
| SA-DDES | 0.42016 | −36.37 % | 7.81099 | +1.185 % | +0.08 % | 1e-3, 1e-3, 1e-3 |

The 10⁻³ of the k-ω models and of Spalart-Allmaras is the free-stream value they start from; the LES models' 10⁻⁴ to 10⁻³ is real (the strain of the wave is
about 1 s⁻¹, so (C Δ)² |S| is a thousandth of ν). SST-IDDES and SST-DDES coincide because the tank has no wall: the delay
function never acts. SA-DDES never leaves its free-stream value, so it tests the plumbing, not an eddy viscosity. **The case cannot show that a model is
right, only that it does no harm to laminar flow, and an eddy viscosity below about 10⁻³ ν is below what it can see.**

## What the miss was, and the option that fixes most of it

Without a model, the default (option off), against the exact values (`the_baseline_at_three_resolutions`, ignored, 2 minutes):

| Cells per wavelength | 16 | 32 | 64 | 128 (not in the test) |
|---|---|---|---|---|
| decay rate | 0.6439 (−2.5 %) | 0.4198 (−36.4 %) | 0.3657 (−44.6 %) | 0.3647 (−44.8 %) |
| angular frequency | 8.147 (+5.5 %) | 7.811 (+1.2 %) | 7.824 (+1.4 %) | 7.816 (+1.2 %) |

The error grows with the resolution and settles at 45 %, so it is not discretisation error that refinement removes. The VOF momentum equation takes the viscous
stress as ∇·(μ∇u) and leaves out ∇·(μ(∇u)ᵀ): zero for constant μ, and the whole normal-stress half of the interface's viscous stress where μ jumps. A potential flow has no
viscous *force* in the bulk; its damping comes from the normal stress 2μ ∂_z w at the surface, and ∇·(μ∇u) carries half of it. The limit is therefore about half of
2νk² (0.40 1/s) less the surface layer, consistent with 0.365 at 64 and 128 cells; at 16 cells the interface's numerical damping makes up the rest by accident.

**The option** `full_viscous_stress` (Settings::full_viscous_stress; command `full_viscous_stress.set`; Studio: Physics > Phases > "Full viscous stress at the interface";
default off, and then every run is bit for bit what it was) adds the term from the faces between cells of different viscosity,
Σ_f ± (μ_f − μ_c) (∇u)ᵀ_f S_f, with the face gradient of the two cells' gradients and the compact difference along the cell-to-cell line (`fv/src/vof/inter/stress.rs`;
[docs/models/free-surface-viscous-stress.md](../../docs/models/free-surface-viscous-stress.md)). Decay rate and frequency errors (`the_full_viscous_stress_at_three_resolutions`, ignored,
about 15 minutes; the quick test is the 32-cell row):

| Cells per wavelength | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| option off | −2.5 % / +5.5 % | −36.4 % / +1.2 % | −44.6 % / +1.4 % | −44.8 % / +1.2 % |
| **option on** | +30.5 % / +5.1 % | **−2.1 % / +0.38 %** | −10.4 % / +0.56 % | −10.0 % / +0.43 % |
| option on, coupling converged (momentum predictor, 3 outer iterations) | +30.2 % / +5.0 % | −2.2 % / +0.43 % | −9.6 % / +0.17 % | −9.5 % / +0.13 % |
| option off, coupling converged | −2.5 % / +5.5 % | −36.2 % / +1.3 % | −44.2 % / +1.1 % | |
| option on, time step 2.5 ms | | | −11.0 % / +0.56 % | |
| option on, coupling converged and time step 2.5 ms | | | −10.1 % / +0.22 % | |

**Why a first explicit term overshot** (+28.9 % at 32 cells; the rotating zones' cell-centred `transpose_stress` made unconditional): (1) its normal-normal part uses the wide
cell gradients (a profile through three cells) where the implicit Laplacian uses the compact two-cell difference (+12 % with face-interpolated gradients, −2 % with the compact normal derivative);
(2) it spreads the jump of μ over three cells with the cells' own gradients, so the result depends on where the interface sits in the cell (error ∝ h/a: +54, +29, +15 % for a = h/4, h/2, h; the face form −1.0, −2.2, −2.2 % for a k = 0.05, 0.1, 0.2);
(3) at 32 cells the vortical boundary layer √(ν/ω) = 0.036 m is 1.15 cells (0.58 at 16) and unresolved, where any strengthening of the surface stress overshoots toward Lamb's 2νk².
Tried and **not** the cause: the lag of the explicit term in time (+28.8 % with the velocity extrapolated), the tangential components of ∇μ (+26.6 % with the vertical one only), harmonic instead
of arithmetic face viscosity in the Laplacian (−37.0 %: no change) and the harmonic mixing rule of μ in a cut cell (worse).

**What is left on fine meshes, and why the case is partial** (nothing of it was changed to pass): from 64 to 128 cells the answers hardly move, so the decay rate settles 10 % too low with the option on. It is not the splitting of
velocity and pressure: until 2026-12-25 the friction of so thick a liquid came late in a step on the fine meshes (ν Δt/h² = 0.0125, 0.05, 0.2, 0.8 at 16, 32, 64, 128 cells), so that 64 cells gave −14.3 % and −3.2 %, and at 128 cells every run, on or off, lost 23 % of its frequency; the solver now
finishes the friction within the step (`fv/src/vof/inter/friction.rs`), the default coupling is within 1 % of the converged one in the decay rate and 0.4 % in the frequency, and half the time step gives the same. But the interface-capturing
scheme damps a wave of this steepness on its own (ν = 10⁻⁶ m²/s: decay 0.117, 0.0914, 0.0875 1/s at 16, 32, 64 cells against an exact 10⁻⁴; proportional to a k; independent of the time step, the convection scheme and the
time scheme; about 14 % of the exact viscous rate at a k = 0.1). **If that loss adds to the viscous decay, the stress term alone is about 16 % short at 32 cells and 24 % at 64, and the −2.1 % at 32 cells is a near cancellation of the two**;
why the term falls short, and by more on the finer mesh, was not found (the lag, the Laplacian's face viscosity, the mixing rule, the tangential part, the splitting and the time step were ruled out; the arithmetic mean of the face viscosity inside the interface layer is the candidate not examined). The case's tolerance for the 64-cell run says so (`tolerances.toml`).
Air and water (μ ratio 55) are much less sensitive to the omitted term, which is why no earlier case showed it; viscous liquids (oils, mud, melts with a free surface) are not.

## Tolerances

`tolerances.toml`: the exact solver's checks; the bounds of the runs with a model against the baseline (decay rate 1 %, frequency 0.2 %, ν_t/ν 1 % mean and 5 % per
cell, damping at the interface below 1 % of the undamped value; each above what was measured); and the bounds of the run with the full viscous stress on **against the exact values**: at 32 cells the
decay rate within 5 % (measured −2.1 %) and the frequency within 1 % (measured +0.38 %), at 64 cells (workstation) 13 % and 1.5 % (measured −10.4 % and +0.56 %: the first bound is wide on purpose, because the
decay rate settles 10 % too low; it only catches a regression of the term), and one viscosity for both fluids gives the same run with the option on and off. The baseline without the option has no
bound against the exact values: it is the default, and its miss is what the option is for. No tolerance was loosened to reach a status.

## Known limitations

* The default (option off) misses the exact decay rate (above). With the option on the decay rate is a few per cent at 32 cells per wavelength only; 30 % high at 16, 10 % low at 64 and 128
  (not understood, above). The turbulence models are still only coupling and regression checks.
* The full viscous stress is explicit and not on the GPU; next to a very viscous liquid (1 Pa s dam break) the light gas cells beside the interface move up to 1.5 times as fast as the liquid, whose front stays within 2 % (see the option's page).
* The exact answer is the normal mode of the linear two-fluid problem; the initial-value problem of the same wave (Prosperetti 1981) has a small non-modal part
  that decays algebraically (the fit residual of the baseline is 0.3 % of the initial amplitude, most of it that and the nonlinearity of a k = 0.1).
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
