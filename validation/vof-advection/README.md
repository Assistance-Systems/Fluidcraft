# VAL-05a: phase-fraction transport (VOF advection)

Pure advection of the water fraction α on prescribed, exactly divergence-free velocity
fields. Checks that the free-surface scheme keeps the surface sharp, keeps α in [0, 1] and
conserves the water volume.

* **Zalesak slotted disk** (Zalesak 1979): disk radius 0.15 at (0.5, 0.75) in the unit square,
  slot 0.05 wide reaching 0.1 above the centre, one solid-body revolution about (0.5, 0.5) in
  unit time.
* **Single vortex** (Rider & Kothe 1998): circle radius 0.15 at (0.5, 0.75), stream function
  ψ = sin²(πx) sin²(πy) cos(πt/T)/π with T = 4; the circle is stretched into a spiral and
  returns at t = T.
* **Translation on triangles**: circle radius 0.15 moved by (0.3, 0.3) with u = (1, 1).

The reference solution is the initial shape (the exact solution returns to it), so
`reference.csv` holds the published error measure definition and the values FluidCraft is
held to. Run: `cargo test -p fluidcraft-fv --release --test vof_advection -- --nocapture`.
Results and discussion: VALIDATION.md, section "Free surface (VOF): transport of the phase
fraction".
