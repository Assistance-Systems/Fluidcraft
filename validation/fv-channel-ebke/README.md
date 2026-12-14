# Elliptic-blending k-ε in fully developed channel flow, Re_τ = 395 and 590 (`fv-channel-ebke`)

Status: **not-validated** (skeleton). A one-column test runs at the quick tier against Dean's
correlation and the log law; the DNS profiles are still to be typed in.

## Purpose

Checks the elliptic-blending k-ε model of Billard & Laurence (2012) in the finite-volume solver
(`elliptic_blending_k_epsilon`, `fv/src/turbulence/ebke.rs`) on the simplest wall-bounded
flow that it was built for: fully developed plane channel flow, resolved to the wall. The
channel tests every part of the model's near-wall behaviour without a streamwise development:
the blending coefficient α (0 at the wall, 1 away from it, from its elliptic equation), the
reduced wall-normal stress φ = v²/k going to zero at the wall, the eddy viscosity C_μ φ k T
with the Kolmogorov time scale near the wall, the wall value of ε (ν k_P / y_P², the wall
limit of the modified dissipation the model carries), and the near-wall sink E of the k
equation, which carries the second derivative of the velocity and sets the buffer layer and
with it the log-law intercept and the friction. Channel DNS at these Reynolds numbers is the
usual first test of near-wall models.

## Reference

* **DNS:** Moser, R. D., Kim, J. and Mansour, N. N. (1999), "Direct numerical simulation of
  turbulent channel flow up to Re_τ = 590", Phys. Fluids 11(4), 943–945; the Re_τ = 395 and
  590 cases. Spectral method; the mean velocity, Reynolds-stress and budget profiles are
  published as data files by the authors. A DNS has no measurement error; its statistical
  uncertainty is small against a RANS model's.
* **Provenance:** nothing from the DNS is in `reference.csv` yet; the profiles and the bulk
  velocities are still to be digitised from the authors' data files, each row with the file it
  came from.
* Until then the test compares with two correlations of measurements (reference.csv):
  * Dean, R. B. (1978), "Reynolds number dependence of skin friction and other bulk flow
    variables in two-dimensional rectangular duct flow", J. Fluids Eng. 100(2), 215–223:
    C_f = 0.073 Re_b^(−1/4), with C_f = τ_w / (½ρU_b²) and Re_b = 2hU_b/ν; in wall units
    C_f = 2/U_b⁺², Re_b = 2 U_b⁺ Re_τ.
  * The log law u⁺ = ln(y⁺)/κ + B with κ = 0.41, B = 5.2 (Pope 2000, §7.1); B is the mean of
    u⁺ − ln(y⁺)/0.41 over 50 ≤ y⁺ ≤ 0.3 Re_τ.

## Set-up

* Wall units: half height h = 1, u_τ = 1, ν = 1/Re_τ. The flow is driven by the mean pressure
  gradient −dp/dx = u_τ²/h, so Re_τ is fixed and the bulk velocity U_b⁺ (hence C_f and Re_b)
  is the result.
* The half channel 0 < y < h as one column of cells (fully developed: no streamwise
  derivatives), no-slip wall at y = 0, symmetry on the centre line. Cells grow geometrically
  from the wall: 80 cells from y⁺ 0.5 at Re_τ 395, 90 from y⁺ 0.5 at Re_τ 590.
* Each iteration updates the turbulence model once (the model's own equations, discretisation
  and wall conditions, through the solver's `Turbulence::update`) and then solves the momentum
  equation d/dy[(ν + ν_t) dU/dy] = −u_τ²/h across the column exactly (tridiagonal), until the
  bulk velocity changes by less than 1e-10 (at most 4000 iterations).
* Start: Reichardt's profile, k = u_τ², ν_t = 30 ν.

## Results

| Re_τ | Column | U_b⁺ | Re_b | C_f | Dean | C_f against Dean | B | B against 5.2 |
|---|---|---|---|---|---|---|---|---|
| 395 | 80 cells from y⁺ 0.5 | 17.114 | 13 520 | 0.00683 | 0.00677 | +0.9 % | 5.00 | −3.8 % |
| 395 | 240 cells from y⁺ 0.2 | | | | | +0.2 % | 5.07 | −2.5 % |
| 590 | 90 cells from y⁺ 0.5 | 17.971 | 21 206 | 0.00619 | 0.00605 | +2.4 % | 4.78 | −8.1 % |
| 590 | 300 cells from y⁺ 0.2 | | | | | +1.7 % | 4.84 | −6.9 % |

Outside the two DNS cases (`EBKE_CHANNEL`, columns of 70 to 160 cells from y⁺ 0.5): C_f
against Dean −1.1 % at Re_τ 180 (whose log layer is too short for B), +4.7 % at 1000 (B 4.54),
+8.6 % at 2000 (4.30), +15.5 % at 5200 (4.08). The model's friction rises above the
correlation with the Reynolds number and its log-law intercept falls; see Known limitations.

Profiles against the DNS: not yet (reference.csv). `EBKE_PRINT=1` prints u⁺, k⁺, ε⁺, φ, α and
ν_t/ν against y⁺ for that comparison.

## Tolerances

tolerances.toml, asserted by the test: C_f within 3 % (Re_τ 395) and 4 % (590) of Dean's
correlation, itself a fit to measurements that scatter by a few per cent; B within 6 %
and 10 % of 5.2. These are smoke-test limits around the measured values, not a validation;
the status stays "not-validated" until the profiles are compared with the DNS and C_f with the
DNS's own bulk velocity.

## Known limitations

* **The friction rises with the Reynolds number** (above): +0.9 % at Re_τ 395, +2.4 % at 590,
  +15.5 % at 5200, and 19 % above SST on the TMR flat plate at Re_x ≈ 5·10⁶
  (`fv-flat-plate-ebke`). The log layer keeps its slope (κ 0.41–0.42 over 50 < y⁺ < 150
  at Re_τ 2000) but its intercept falls: k and ν_t next to the wall grow with Re_τ (at y⁺ = 15,
  ν_t/ν is 2.35 at Re_τ 395, 2.80 at 2000), probably through the turbulent diffusion of k
  from the longer log layer, and the buffer layer thins. An independent one-dimensional solver of the
  same equations gives the same numbers (Re_τ 395: +0.7 %, B 5.02; 2000: +8.7 %, B 4.29), so
  the trend belongs to the equations as FluidCraft reads them, not to the discretisation. The
  near-wall sink E is FluidCraft's reading of the published model
  (docs/models/elliptic-blending-k-epsilon.md, *Where the sources differ*), and the paper's own
  channel results were not at hand to compare.
* The DNS profiles are not in reference.csv yet, so only the integral quantities are checked.
* One column of cells: the test exercises the model, not the pressure–velocity coupling of the
  full solver. A two-dimensional periodic channel would test both.

## How to run

`cargo test --profile fast -p fluidcraft-fv --test ebke channel -- --nocapture` (about 4 s for
both). `EBKE_PRINT=1` prints the profiles; `EBKE_CHANNEL=re_tau,ny,first_y_plus` runs another
column in the Re_τ = 395 test. `cargo xtask validate fv-channel-ebke` runs the same tests.

## Sources (clean-room)

* Billard, F. and Laurence, D. (2012), "A robust k–ε–v²/k elliptic blending turbulence model
  applied to near-wall, separated and buoyant flows", Int. J. Heat Fluid Flow 33(1), 45–58.
* Manceau, R. and Hanjalić, K. (2002), "Elliptic blending model: a new near-wall
  Reynolds-stress turbulence closure", Phys. Fluids 14(2), 744–754.
* Tunstall, R., Laurence, D., Prosser, R. and Skillen, A. (2014), "RANS studies of a
  T-junction: a comparison of turbulence models on low y+ meshes", 10th International ERCOFTAC
  Symposium on Engineering Turbulence Modelling and Measurements (ETMM10), Marbella (the
  model's equations and coefficients as Billard & Laurence's group states them).
* Simcenter STAR-CCM+ User Guide, theory: Elliptic Blending K-Epsilon model (equations only).
* Moser, Kim & Mansour (1999), Dean (1978), above; Pope, S. B. (2000), Turbulent Flows,
  Cambridge University Press, §7.1.
