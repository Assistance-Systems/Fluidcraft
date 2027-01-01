# Taylor's vortices between a shaft and its casing (`fv-taylor-vortices`)

Full write-up: [VALIDATION.md, Taylor's vortices between a shaft and its casing](../../VALIDATION.md#rotating-parts-taylors-vortices-between-a-shaft-and-its-casing).

## Purpose
The fluid between a shaft that turns and a casing at rest goes round in circles as long as the shaft is slow. Faster, it is thrown outwards from
the shaft more strongly than friction can hold it, and it rolls up into rings that lie on top of each other along the shaft. They make the shaft
harder to turn and stir the gap: in bearings, in the air gap of an electric motor, in instruments that measure how thick a liquid is. The case
goes on where `fv-couette-rotating` ends, whose circles have an exact answer. The rings live on the small difference between the push outwards
and the pressure that holds against it, so an error in either, or in the friction at the walls, shows at once in when they come and how fast
they turn.

## Reference
Published calculations by other methods, as two later papers give them:

* The speed outwards in the middle of the gap, where two rings throw the fluid out: C. A. Jones, J. Comput. Phys. 61 (1985) 321–344, in table 3 of
  A. P. Willis and C. F. Barenghi, "Hydromagnetic Taylor–Couette flow: numerical formulation and comparison with experiment" (2002), whose own
  finest numbers are the same to 0.002 %.
* The torque: R. D. Moser, P. Moin and A. Leonard, J. Comput. Phys. 52 (1983) 524–544, and P. S. Marcus, J. Fluid Mech. 146 (1984) 65–113, in
  table 1 of K. Shariff, "PADÉ: a code for protoplanetary disk turbulence based on Padé differencing" (2024), whose own are within 0.2 % of them.
* The threshold: 68.2 for a casing twice as wide as the shaft (Chandrasekhar, as given by G. Rüdiger and others, "Stability and instability of
  hydromagnetic Taylor–Couette flows", 2017).

reference.csv has the numbers.

## Set-up
`fv/tests/taylor_vortices.rs`: a slice of the ring, 3° and two cells thick, whose cut sides are joined as a rotational periodic pair. It holds one
ring, from the plane where the fluid goes outwards to the one where it comes back, with symmetry at both, and has cells of one size: 24 or 48
across the gap and as many along the shaft. Steady, laminar, Re = ΩR₁d/ν with the gap d.

The flow starts in circles, with a weak stream outwards at one end and back at the other (a tenth of the shaft's speed). Without it nothing
disturbs the circles. They are an answer too, above the threshold as well, and the solver would stay in them.

## Results
The speed outwards in ν/d and the torque on the shaft and on the casing in ρν² for a unit of length.

| R₁/R₂ | Re | What | 24 × 24 cells | 48 × 48 cells | Published |
|---|---|---|---|---|---|
| 0.5 | 60 | Torque | 1008, 1006 (+0.3 %, +0.1 %) |  | 1005 (circles, exact) |
| 0.5 | 72.5 | Speed outwards | 4.52 (+6.7 %) | 4.30 (+1.6 %) | 4.23 |
| 0.5 | 78.8 | Torque | 1503, 1497 (+1.1 %, +0.7 %) | 1487, 1489 (+0.0 %, +0.1 %) | 1487 |
| 0.5 | 106 | Speed outwards | 18.23 (+1.5 %) | 18.04 (+0.4 %) | 17.97 |
| 0.5 | 150 | Speed outwards | 34.11 (+1.3 %) | 33.81 (+0.4 %) | 33.68 |
| 0.875 | 139 | Torque | 65 480, 65 610 (+0.7 %, +0.9 %) | 65 100, 65 140 (+0.2 %, +0.2 %) | 65 010 |

Below the threshold (Re 60) the stream that the run starts with dies out and the torque is that of the circles.

Just above it (Re 72.5) the rings are weak, and their speed grows as the root of how far above it the flow is. So a mesh on which they come a
little too early gives much too fast rings there: 7 % on 24 cells across the gap, 1.6 % on 48.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* Laminar, and the same all the way round. From some speed on the rings get waves that run round the shaft, and the slice cannot hold them.
* The height of the rings is given. In a long gap they choose it themselves.
* The steady solver needs some hundred iterations for the rings to grow, and more the closer the flow is to the threshold. A run that is stopped
  early shows circles that look settled. Damping of 0.9 (under-relaxation of the momentum) has them in a third of the time that the usual 0.6 takes.

## How to run
`cargo xtask validate fv-taylor-vortices` runs three flows on 24 × 24 cells (half a minute on one core), `--tier standard` the five flows on
48 × 48 as well (ten minutes).

## Sources (clean-room)
The papers' numbers only: <https://arxiv.org/pdf/astro-ph/0207560>, <https://arxiv.org/pdf/2406.15611> and <https://arxiv.org/pdf/1703.09919>.
docs/models/rotating-frames.md.
