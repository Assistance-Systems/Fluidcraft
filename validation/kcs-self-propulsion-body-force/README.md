# KCS self-propulsion with a body-force propeller, Tokyo 2015 case 2.5 (`kcs-self-propulsion-body-force`)

## Purpose
Self-propulsion of the KRISO Container Ship at model scale with its propeller KP505 as a
propeller disk ("body-force propeller"; the "virtual disk" of STAR-CCM+): the disk reads its
thrust and torque every outer iteration from the KP505 open-water curve at the advance speed
it sees behind the hull, and the rotation rate is adjusted until the thrust balances the
resistance less the skin-friction correction. It checks the open-water mode, the advance speed
measured at the disk behind a hull, the Hough–Ordway load distribution, and the coupling of a
propeller disk with the free-surface solver of `kcs-resistance`.

## Reference
Tokyo 2015 Workshop on CFD in Ship Hydrodynamics, KCS self-propulsion at Fr = 0.26 (case 2.5),
model scale 1:31.6: Hino, T., Stern, F., Larsson, L., Visonneau, M., Hirata, N. & Kim, J.
(eds.) (2021), Numerical Ship Hydrodynamics: An Assessment of the Tokyo 2015 Workshop, Lecture
Notes in Applied and Computational Mechanics 94, Springer, Cham, doi:10.1007/978-3-030-47572-7;
measured data in the chapter "Experimental Data for KCS Resistance, Sinkage, Trim, and
Self-propulsion" (pp. 53–59), the CFD assessment, body-force propellers included, in
"Evaluation of Resistance, Sinkage, Trim and Self-propulsion Predictions for KCS" (pp.
311–331). reference.csv: still to be digitised (n, KT, 10KQ, sinkage, trim), with table numbers.

KP505 open-water curve: towing-tank tests at the Ship Research Institute (now NMRI), Japan,
tabulated by Çınar, Dikmen & Uçar (2025), Table 4 (the Studio preset "KP505 (KCS)").

## Set-up
The free-surface set-up of `kcs-resistance` (hull, domain, k-ω SST, sinkage and trim free) with
the rudder, and a propeller disk at the propeller plane: a cylinder of radius 0.125 m (D = 0.25
m), axis pointing aft (the way the propeller pushes the water), about 0.1 D thick; open-water
mode with the KP505 preset (hub ratio 0.18, clockwise seen from behind, optimum load), the
advance speed measured at the disk. A refinement zone around the disk with cells of at most
R/10 (ITTC 7.5-03-03-01). The rotation rate is set to the measured self-propulsion point first;
the thrust balance then follows from the run.

## Results
Not run yet. The quick tier runs the open-water smoke test (a disk on its open-water curve in a
channel, fv/tests/actuator_disk.rs), which checks J, KT and T = ρ n² D⁴ KT through the case.

## Tolerances
Targets in tolerances.toml (n within 2 %, KT and KQ within 5 %), to be confirmed against the
spread of the body-force submissions in Hino et al. (2021).

## Known limitations
A body-force propeller has no blades: no blade-rate unsteadiness, no blade–rudder interaction
beyond the mean slipstream, and the advance speed at the disk is an estimate (momentum theory
takes the disk's own induced speed off its average). The rotation-rate search (self-propulsion
point) is not automated yet.

## How to run
`cargo xtask validate kcs-self-propulsion-body-force` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Hino, T., Stern, F., Larsson, L., Visonneau, M., Hirata, N. & Kim, J. (eds.) (2021),
  Numerical Ship Hydrodynamics: An Assessment of the Tokyo 2015 Workshop, Lecture Notes in
  Applied and Computational Mechanics 94, Springer, Cham, doi:10.1007/978-3-030-47572-7.
* Çınar, M., Dikmen, F. & Uçar, H. (2025), Numerical investigation of the self propulsion
  performance of KCS hull, Journal of Naval Sciences and Engineering 21(1), 25–49,
  doi:10.56850/jnse.1573476 (Table 4: KP505 open-water tests).
* Hough, G. R. & Ordway, D. E. (1965), The generalized actuator disk, Developments in
  Theoretical and Applied Mechanics 2, 317–336.
* Stern, F., Kim, H. T., Patel, V. C. & Chen, H. C. (1988), A viscous-flow approach to the
  computation of propeller–hull interaction, Journal of Ship Research 32(4), 246–262.
* ITTC (2024), Practical guidelines for ship self-propulsion CFD, Recommended procedure
  7.5-03-03-01.
