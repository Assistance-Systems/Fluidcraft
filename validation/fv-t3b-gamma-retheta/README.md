# k-ω SST with the γ-Re_θ transition model on the ERCOFTAC T3B flat plate (`fv-t3b-gamma-retheta`)

Status: **not-validated** (skeleton). A smoke test runs at the quick tier; the refinement study
and the full comparison are still to be done.

## Purpose
Checks the four-equation γ-Re_θ transition model of Langtry & Menter (2009)
(`k_omega_sst_gamma_re_theta`) at high free-stream turbulence: bypass transition of a
zero-pressure-gradient flat plate under 6 % turbulence, which starts close to the leading edge
and ahead of T3A's. Together with `fv-t3a-gamma-retheta` it checks that the onset moves upstream
as the turbulence intensity rises, which is what the onset correlation R̃e_θt(Tu) is for.

## Reference
Experiment: ERCOFTAC Classic Collection case 020, the Rolls-Royce T3 series. Roach, P. E. and
Brierley, D. H. (1992), "The influence of a turbulent free-stream on zero pressure gradient
transitional boundary layer development, Part I: test cases T3A and T3B", in *Numerical
Simulation of Unsteady Flows and Transition to Turbulence*, eds. Pironneau, Rodi, Ryhming,
Savill & Truong, Cambridge University Press, pp. 319–347.

reference.csv cites two values only: the Re_x of the least C_f (5.91e4) and where C_f first
reaches 90 % of the turbulent law 0.0592 Re_x^(−1/5) (1.245e5). The station-by-station
measurements are not in the repository, since the ERCOFTAC wiki that publishes them is licensed
CC BY-NC-SA 4.0 (non-commercial). Get them from the summary file t3by.dat of case 020,
http://cfd.mace.manchester.ac.uk/ercoftac/doku.php?id=cases:case020, to compare C_f and the
decay of the free-stream turbulence intensity along the plate with the run (`T3_PRINT=1` prints
C_f); no test reads them.

What the test compares: where C_f reaches 90 % of the turbulent law against the cited value and
against T3A's start, and C_f after it against the law.

## Set-up
9.4 m/s, ν = 1.5e-5 m²/s; the free stream (Tu 6.5 %, ν_t/ν 100) is set at an inlet 0.04 m ahead
of the leading edge, a symmetry plane between. These inlet values were chosen so that SST's
free-stream decay follows the measured intensity (the run has 5.3 % at x = 0.095 m against the
measured 5.2 %); Langtry & Menter (2009) do not list their T3B inlet values. Plate 0.6 m in the
test (1.7 m in the experiment), domain 0.3 m high with a symmetry plane on top, fixed pressure
at the outlet. k-ω SST with γ-Re_θ, low-y⁺ wall treatment (first cell 20 µm).

Smoke mesh (`fv/tests/gamma_re_theta.rs`): 8 columns ahead of the plate and 24 along it, both
growing geometrically from 2 mm at the leading edge; 24 rows to 0.3 m; 400 iterations.

## Results
Smoke mesh: C_f reaches 90 % of the turbulent law from Re_x 1.025e5 (measured 1.245e5, −18 %),
ahead of T3A's measured start; turbulent C_f within 10 % of the law downstream. The C_f near the
leading edge is already above the laminar value (the model's onset, Re_θc of about 95 at this
intensity, lies near Re_x = 2e4).

## Tolerances
See tolerances.toml: turbulent from within 35 % of the measured Re_x and before T3A's start;
C_f at Re_x ≈ 2e4 below 85 % of the turbulent law; turbulent C_f within 10 % of the law.

## Known limitations
- On coarse meshes the run settles on one of two branches: transition from the leading edge on
  (24 × 24, and a 90 × 70 mesh) or a laminar stretch first with a sudden transition (a 24 × 30
  mesh: least C_f at Re_x 4.9e4, turbulent from 1.03e5, after a jump near iteration 700–800).
  The smoke test asserts what both share. A refinement study must find which branch the
  converged solution is on.
- Transition comes early: at 6 % the 2009 onset correlation gives Re_θt ≈ 107 and the critical
  Reynolds number correlation Re_θc ≈ 95, which a Blasius layer reaches at Re_x ≈ 2e4, where
  the experiment is still laminar to about 6e4. Whether this is the model or the set-up (inlet
  values, mesh near the leading edge) is for the validation to find out.

## How to run
`cargo test --profile fast -p fluidcraft-fv --test gamma_re_theta t3b -- --nocapture` (a few
seconds); `T3_PRINT=1` prints C_f, `T3_MESH=nx,ny` and `T3_ITERATIONS=n` change the mesh and the
iterations. `cargo xtask validate fv-t3b-gamma-retheta` runs the same test.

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
