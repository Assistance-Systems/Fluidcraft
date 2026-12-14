# Differentially heated cavity, Ra = 10³ to 10⁶ (`fv-heated-cavity`)

Full write-up: [VALIDATION.md, heat](../../VALIDATION.md#heat-differentially-heated-cavity-de-vahl-davis-1983).

* **Purpose:** the energy equation, Boussinesq buoyancy and their coupling to SIMPLEC in laminar
  natural convection.
* **Reference:** de Vahl Davis (1983), Int. J. Numer. Meth. Fluids 3, 249–264, the benchmark
  solution (Richardson-extrapolated, about 0.1 % on Nu). Values in reference.csv typed in from
  the published table.
* **Set-up:** unit square, hot wall x = 0, cold wall x = 1, adiabatic top and bottom, Pr = 0.71,
  without dimensions (g β = 1, ΔT = 1, ν = √(Pr/Ra)). Uniform meshes up to Ra 10⁴, clustered
  towards the walls above. `fv/tests/common/cavity.rs`.
* **Result:** mean Nusselt number +0.01 % (Ra 10³, 80²), +0.23 % (10⁴, 80²), +0.08 % (10⁵,
  160²); +0.36 % at Ra 10⁶ (160²; +0.07 % against Le Quéré 1991); velocities in VALIDATION.md.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate fv-heated-cavity`; mesh study
`cargo run --release -p fluidcraft-fv --example heated_cavity`.
