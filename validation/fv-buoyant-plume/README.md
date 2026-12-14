# Round turbulent buoyant plume (`fv-buoyant-plume`)

Full write-up: [VALIDATION.md, heat](../../VALIDATION.md#heat-round-turbulent-buoyant-plume-shabbir--george).

* **Purpose:** Boussinesq buoyancy driving a free turbulent flow, as above a hot exhaust or a
  fire.
* **Reference:** Shabbir & George (1992), NASA TM 105955, open on NTRS (J. Fluid Mech. 275,
  1994): centreline constants B = 9.4 and A = 3.4, half-widths 0.101 z and 0.1075 z.
* **Set-up:** a slow warm source in the floor, still surroundings, quarter domain, k-ω SST.
  `fv/tests/heat_plume.rs`.
* **Result:** partial. The plume is self-similar (B constant to 4 %), but too narrow: half-widths
  14–22 % small, centreline buoyancy 45–51 % high, the finer mesh further from the data. SST has
  no buoyancy terms in its k and ω equations yet.
* **Tolerances:** tolerances.toml.
