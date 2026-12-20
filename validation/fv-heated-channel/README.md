# Turbulent heat transfer in a heated plane channel (`fv-heated-channel`)

Full write-up: [VALIDATION.md, heat](../../VALIDATION.md#heat-heated-plane-channel-gnielinski-dittusboelter).

* **Purpose:** turbulent internal flow with the energy equation: friction factor and Nusselt
  number of the fully developed channel, through a resolved sublayer and the thermal wall
  function.
* **Reference:** open textbook correlations. Gnielinski (1976) and Dittus & Boelter (1930) for
  Nu on the hydraulic diameter, Dean (1978) for the channel's friction. Replaces the
  Vattenfall T-junction, whose data are not open.
* **Set-up:** half a plane channel, 60 D_h long, uniform inflow at T = 0, walls at T = 1, air
  (Pr = 0.71), Re_Dh 2·10⁴ to 5·10⁵, k-ω SST. `fv/tests/heat_channel.rs`.
* **Result:** at 50 D_h, Nu within 0.0 to +5.7 % of Gnielinski with the run's own friction
  factor and −0.7 to +8.7 % of Dittus–Boelter; f −0.6 to +8.5 % of Dean (within 1 % with the
  sublayer resolved, 4–9 % high with the wall function).
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate fv-heated-channel`.
