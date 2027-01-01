# Mixing plane in an annular duct: swirling flow passed unchanged, every band's mass kept (`fv-mixing-plane-annulus`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the **mixing plane** of the pressure-based finite-volume solver (`fluidcraft_fv::mixing`;
STAR-CCM+: *Mixing Plane interface*, Fluent: *Mixing Plane model*): the steady interface
between a blade row that turns and one that stands still, which passes the flow of the
upstream row to the downstream one averaged around the circumference in bands across the
passage, and the downstream row's pressure back. Users rely on it for steady runs of pump,
fan, compressor and turbine stages whose rows have different blade counts. The exchange must
not change a flow that is already uniform round the circumference, must pass every band's mass
(and with mass averaging its angular momentum, turbulence and scalars) to round-off, also
between rows meshed as sectors of different pitch, and must make a non-uniform flow uniform
round the circumference. Fluid that comes back through the plane must have taken its speed from the
pressure behind it, or it grows without end. A case set up with a mixing plane must run end to end, and a case
whose interface is glued must run exactly as before mixing planes existed.

## Reference
Kind: exact. The checks follow from what a mixing plane is (J. D. Denton, "The calculation of
three-dimensional viscous flow through multistage turbomachines", *ASME Journal of
Turbomachinery* 114(1), 18–26, 1992; ANSYS Fluent 12.0 Theory Guide, section 2.3.2, "The Mixing
Plane Model", 2009):

* an axisymmetric flow is uniform round the circumference in every band, so its band averages
  are the flow itself: every downstream face takes the upstream values at its radius, every
  upstream face the downstream pressure, and nothing is mixed, so the mixed-out total pressure
  equals the mass-averaged one (N. A. Cumpsty and J. H. Horlock, "Averaging nonuniform flow for a
  purpose", *ASME Journal of Turbomachinery* 128(1), 120–129, 2006);
* the downstream side of each band is a mass-flow inlet taking the band's net flow through the
  upstream side, scaled by the ratio of the two sides' shares of the circumference, so mass
  crosses unchanged at every iteration; between a sector of 1/5 and one of 1/7 of the
  circumference each band's flow downstream is 5/7 of its flow upstream;
* the mass average weighted by each face's outflow carries the band's fluxes of angular
  momentum r·u_θ, turbulence and scalars unchanged;
* one value per band crosses, so the downstream flow is uniform round the circumference;
* fluid that comes back in through the upstream side comes out of the band behind the plane, so by
  Bernoulli's equation its faces have the band's pressure less u_n²/2, as at an open boundary where
  the flow turns (C.-H. Bruneau and P. Fabrie, "Effective downstream boundary conditions for
  incompressible Navier-Stokes equations", *International Journal for Numerical Methods in Fluids*
  19(8), 693–705, 1994).

No data files; reference.csv holds the exact values.

## Set-up
* Annulus about z between r = 1 m and r = 2 m: two blocks 0.5 m long, 3 cells along z, meshed
  apart (no shared points), the upstream block ending in surface `rotor_out` at z = 0.5 m, the
  downstream one starting at `stator_in` there; walls at the hub, casing and (for sectors) the
  sector sides. The two sides form the mixing plane: a disc across the axis, so the bands are
  radial.
* `rings-24x4-24x4`: 24 × 4 faces on both sides, the downstream ring turned by half a cell;
  10 bands asked for, merged to 4 (one per ring of faces) so each band has faces on both sides.
  An axisymmetric swirling flow: axial speed 1 + 0.5 (r − 1) m/s, swirl 0.8 r + 0.3/r m/s,
  pressure, k, ω and a passive scalar varying with radius only; one exchange.
* `rings-40x4-32x3-and-sectors-5-7`: 40 × 4 faces upstream, 32 × 3 downstream (3 bands after
  merging), and two sectors, 1/5 of the circumference upstream (8 × 3 faces) and 1/7
  downstream (6 × 3), with straight sides and with sides that lean (the casing turned by 0.2 rad
  against the hub upstream and by −0.4 rad downstream); a flow varying round the circumference
  (axial speed, swirl, a little radial flow, pressure, k, ω, scalar); one exchange. A whole ring
  whose casing is uneven by 3 % must count as a whole ring.
* `rings-40x4-32x3-uneven`: the same rings and flow; the band averages, the uniformity of the
  downstream side and the band fluxes after one exchange.
* `rings-24x4-20x4-jet`: 24 × 4 faces upstream, 20 × 4 downstream; laminar, ν = 0.01 m²/s; 3 m/s
  through the part of the inlet where x > 0.8 m and 0.02 m/s through the rest. The jet draws along the
  fluid beside it, and more comes in through the plane, at up to 0.14 m/s; 200 outer iterations.
* `stage-24x4-20x4`: a case (`fv/tests/mixing_plane.rs`, `case()`): ρ = 1000 kg/m³,
  μ = 100 Pa·s, laminar, steady; rotating zone *Rotor* (frozen rotor, 30 rpm about z) holding the
  upstream block, its hub turning with it; interface *Stage* of kind mixing plane between
  `rotor_out` and `stator_in`; inlet 1 m/s along z at z = 0, outlet 0 Pa at z = 1 m; 24 × 4
  faces upstream and 20 × 4 downstream; 30 outer iterations.
* `glued-16x2`: the same duct with matching rings (16 × 2 faces), the interface glued; 5 outer
  iterations of a case naming the glued kind against one without a kind (as before mixing
  planes existed).
* In Studio: region → *Periodic pairs and interfaces* → *New periodic pair or interface* →
  *Mixing plane (between blade rows, steady)*, sides `rotor_out` and `stator_in`; a rotating zone
  round the upstream block.

## Results
| Run | Metric | Reference | The test asserts |
|---|---|---|---|
| rings-24x4-24x4 | downstream face values against the upstream values at their radius | equal | to 1e-12 (relative) |
| rings-24x4-24x4 | mixing loss, mass imbalance | 0 | below 1e-9 of the total pressure, below 1e-10 % |
| rings-40x4-32x3 | each band's flow out against its flow in | equal | to 1e-13 |
| sectors-5-7 | each band's flow downstream over upstream, with straight sides between the passages and with sides that lean | 5/7 | to 1e-12 |
| uneven | variation round each downstream band | 0 | below 1e-12 |
| uneven | band fluxes of mass, scalar, angular momentum, k | equal on both sides | to 1e-12 |
| jet | pressure on the faces that fluid comes back through | the band's less u_n²/2 | to 1e-5 m²/s² (0.010 at the fastest) |
| stage-24x4-20x4 | mass imbalance after 30 iterations; mass flow | 0; ρ U A | below 0.01 %; within 2 % |
| glued-16x2 | face fluxes, pressure and axial velocity after 5 iterations | as before | bit for bit |

All runs pass (`cargo test -p fluidcraft-fv --profile fast --test mixing_plane`: 8 tests, about
0.3 s).

## Tolerances
The exchange is exact by construction, so the tests assert round-off (1e-12 to 1e-15 relative).
The stage case is a short steady run (30 outer iterations): its mass imbalance reflects how much
the flow still changes between iterations, so 0.01 % is asserted; its mass flow is checked
against ρ U A to 2 % (the polygonal rings' area differs from π (r2² − r1²)).

## Known limitations
The status is verified: the exact results of the exchange are met to round-off on every mesh, so
there is no order to observe. These are checks of the exchange and of the case wiring, not of a
turbomachine:
`fv-utrc-turbine-stage` holds three rows, sectors closed by rotational periodic pairs, to
measurements, and the mixing-plane variants of `fv-centrifugal-pump` and `fv-stirred-tank-rushton`
are not run yet. The pitch ratio itself is checked here, also between passages whose sides lean.

## How to run
`cargo xtask validate fv-mixing-plane-annulus` (quick tier: the six runs, seconds), or
`cargo test -p fluidcraft-fv --profile fast --test mixing_plane`.

## Sources (clean-room)
* J. D. Denton, "The calculation of three-dimensional viscous flow through multistage
  turbomachines", *ASME Journal of Turbomachinery* 114(1), 18–26, 1992.
* N. A. Cumpsty and J. H. Horlock, "Averaging nonuniform flow for a purpose", *ASME Journal of
  Turbomachinery* 128(1), 120–129, 2006.
* ANSYS Fluent 12.0 Theory Guide, section 2.3.2, "The Mixing Plane Model", ANSYS Inc., 2009:
  concepts only.
* C.-H. Bruneau and P. Fabrie, "Effective downstream boundary conditions for incompressible
  Navier-Stokes equations", *International Journal for Numerical Methods in Fluids* 19(8), 693–705,
  1994.
* docs/models/mixing-plane.md.
