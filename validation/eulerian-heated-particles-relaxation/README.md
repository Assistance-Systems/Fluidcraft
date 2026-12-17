# Uniform heated particles relaxing in a hot liquid (`eulerian-heated-particles-relaxation`)

**Status: verified.** The temperature difference of the phases relaxes as the exact exponential of the Ranz-Marshall time constant: -11.156508007422 K after 1.5 tau against -11.156508007421 K exact (relative difference 5e-14), and the weighted mean temperature is unchanged to 1e-9 K (re-run 2026-12-17, release build). Exact for the model, with no measurement involved: the model's published-measurement leg is missing (no open data table found, see `eulerian-subsea-plume-expansion`).


## Purpose
Verification of the Eulerian model's heat exchange between the phases: the interphase heat
transfer coefficient (Ranz-Marshall), the heat capacities of both phases and the exact integration
of the exchange over a time step. Every heated slurry, bubble column with heat and spray cooling
run rests on it.

## Reference
Exact for the model (analytic). For uniform, still phases Nu = 2 and, with C_k = alpha_k rho_k
c_pk and H = (Nu k_c / d)(6 alpha_d / d) (Ranz & Marshall 1952, *Evaporation from drops*, Chem.
Eng. Prog. 48(3), 141-146 and 48(4), 173-180),

* C_d dT_d/dt = H (T_c - T_d), C_c dT_c/dt = -H (T_c - T_d);
* T_d - T_c = (T_d0 - T_c0) exp(-t/tau), 1/tau = H (1/C_c + 1/C_d);
* C_c T_c + C_d T_d is constant.

No uncertainty: the comparison is with the model's own exact solution.

## Set-up
See case.toml: a closed 3 x 3 box, no gravity, water at 350 K with sand of 1 mm at a volume
fraction of 0.1 at 300 K, adiabatic walls; 30 steps to 1.5 time constants.

## Results
The quick run (`heated_particles_relax_with_the_ranz_marshall_time_constant`): tau = 0.2796 s; the
temperature difference after 1.5 tau, -11.156508007422 K, against -11.156508007421 K exact
(relative difference 5e-14); the weighted mean unchanged to 1e-9 K. Re-run unchanged on 2026-12-17.

## Tolerances
See tolerances.toml.

## Known limitations
* The exact exponential holds for still, uniform phases (Nu = 2). With slip the Nusselt number
  follows Re and the exchange rate varies in time and space: not exact.
* No pressure work or viscous heating; no conduction inside the particles (a lumped temperature
  per particle: valid for Biot numbers below about 0.1).

## How to run
`cargo xtask validate eulerian-heated-particles-relaxation` (quick tier, seconds).

## Sources (clean-room)
* Ranz & Marshall (1952), Chem. Eng. Prog. 48(3), 141-146 and 48(4), 173-180.
* Ishii & Hibiki (2011), *Thermo-Fluid Dynamics of Two-Phase Flow*, 2nd ed., Springer.
