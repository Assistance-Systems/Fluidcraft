# k-ω SST with the γ-Re_θ transition model on the ERCOFTAC T3A flat plate (`fv-t3a-gamma-retheta`)

Status: **not-validated** (skeleton). A smoke test runs at the quick tier; the refinement study
and the full comparison are still to be done.

## Purpose
Checks the four-equation γ-Re_θ transition model of Langtry & Menter (2009) in the
finite-volume solver (`k_omega_sst_gamma_re_theta`): bypass transition of a zero-pressure-gradient
flat-plate boundary layer under 3 % free-stream turbulence. It exercises the transported onset
Reynolds number R̃e_θt (its free-stream value from the local turbulence intensity, Langtry &
Menter's correlation), the onset and length functions of the intermittency equation, the
coupling of the effective intermittency to SST's production and destruction of k, and the decay
of the free-stream turbulence between the inlet and the leading edge. T3A is the standard first
test of every transition model, and the case Langtry & Menter calibrated against.

## Reference
Experiment: ERCOFTAC Classic Collection case 020, the Rolls-Royce T3 series. Roach, P. E. and
Brierley, D. H. (1992), "The influence of a turbulent free-stream on zero pressure gradient
transitional boundary layer development, Part I: test cases T3A and T3B", in *Numerical
Simulation of Unsteady Flows and Transition to Turbulence*, eds. Pironneau, Rodi, Ryhming,
Savill & Truong, Cambridge University Press, pp. 319–347.

reference.csv cites two values only: the start of transition (the least C_f, Re_x 1.348e5) and
its end (C_f first at 90 % of the turbulent law 0.0592 Re_x^(−1/5), Re_x 2.735e5). The
station-by-station measurements are not in the repository, since the ERCOFTAC wiki that
publishes them is licensed CC BY-NC-SA 4.0 (non-commercial). Get them from the summary file
t3ay.dat of case 020, http://cfd.mace.manchester.ac.uk/ercoftac/doku.php?id=cases:case020, to
compare C_f and the decay of the free-stream turbulence intensity along the plate with the run
(`T3_PRINT=1` prints C_f); no test reads them.

What the test compares: the start and end of transition, found in the run as above, against the
cited values; C_f ahead of it against Blasius and after it against the turbulent law.

## Set-up
As in Langtry & Menter (2009) and the AIAA transition modeling workshop: 5.4 m/s, ν = 1.5e-5
m²/s; the free stream (Tu 3.5 %, ν_t/ν 11.9) is set at an inlet 0.04 m ahead of the leading
edge, a symmetry plane between, and decays to the measured 3.0 % at x = 0.045 m. Plate 1.2 m in
the test (1.7 m in the experiment), domain 0.3 m high with a symmetry plane on top, fixed
pressure at the outlet. k-ω SST with γ-Re_θ, low-y⁺ wall treatment (first cell 20 µm, y⁺ below
1). Second-order upwind convection, SIMPLE with α_u 0.7, α_p 0.3.

Smoke mesh (`fv/tests/gamma_re_theta.rs`): 8 columns ahead of the plate and 30 along it, both
growing geometrically from 2 mm at the leading edge; 30 rows to 0.3 m; 400 iterations.
`T3_MESH=nx,ny` changes the columns along the plate and the rows for a refinement study,
`T3_ITERATIONS` the iterations.

## Results
Smoke mesh: transition from Re_x 1.338e5 to 2.936e5 (measured 1.348e5 to 2.735e5: −0.7 % and
+7.4 %); laminar C_f 10–20 % above Blasius ahead of transition (the experiment: 3–9 %);
turbulent C_f within 10 % of the turbulent law past 1.2 × the measured end. No refinement study
yet.

## Tolerances
See tolerances.toml: start and end of transition within 20 % (smoke-test limits on a coarse
mesh), laminar C_f between Blasius and 25 % above it, turbulent C_f within 10 % of the law.

## Known limitations
- Smoke mesh only; the laminar C_f is high on it (the leading-edge columns are wide).
- The T3A case of the one-equation γ model (`fv-transition-plate`) uses a longer plate and a
  finer mesh; the two should be compared on the same mesh.

## How to run
`cargo test --profile fast -p fluidcraft-fv --test gamma_re_theta t3a -- --nocapture` (a few
seconds); `T3_PRINT=1` prints C_f against Blasius and the turbulent law, `T3_PROFILE=x1,x2` the
boundary layer (u, γ, γ_eff, R̃e_θt, ν_t/ν) at those x. `cargo xtask validate
fv-t3a-gamma-retheta` runs the same test.

## Sources (clean-room)
- Langtry, R. B. and Menter, F. R. (2009), "Correlation-based transition modeling for
  unstructured parallelized computational fluid dynamics codes", AIAA Journal 47(12),
  2894–2906.
- Menter, F. R., Langtry, R. B., Likki, S. R., Suzen, Y. B., Huang, P. G. and Völker, S.
  (2006), "A correlation-based transition model using local variables—Part I: model
  formulation", Journal of Turbomachinery 128(3), 413–422.
- NASA Turbulence Modeling Resource, "Langtry-Menter Transition Model" page
  (https://turbmodels.larc.nasa.gov/langtrymenter_4eqn.html), equations only.
- Spalart, P. R. and Rumsey, C. L. (2007), "Effective inflow conditions for turbulence models in
  aerodynamic calculations", AIAA Journal 45(10), 2544–2553 (free-stream decay).
- Roach & Brierley (1992), above, for the measurements.
