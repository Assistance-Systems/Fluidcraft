# Propeller disks and fans in the lattice Boltzmann wind tunnel (`lbm-zones-disks`)

## Purpose
A propeller disk pushes the air with its thrust and turns it with its torque; a fan pushes with the
pressure rise of its curve. On an open-water curve or a fan curve the push depends on the flow through
the disk, which depends on the push. This case checks that a disk in the lattice Boltzmann wind tunnel
gives the thrust and torque it was told, that the flow through it is momentum theory's, that a curve and
the flow find each other (falling, rising and very steep curves), that a saved run goes on as it was, and
that the finite volumes give the same fan and the same crown of a tree.

## Reference
* **Momentum theory** (Rankine 1865, Froude 1889, in Glauert's form 1947): a disk that adds Δp to a stream U
  makes a slipstream √(U² + 2Δp/ρ), and the speed at the disk is halfway between the two. The disks here
  have a thrust coefficient T/(½ρU²A) of 1: the slipstream is √2 U and the speed at the disk 1.2071 U.
* **The curves.** An open-water curve that gives this thrust at the free stream's advance ratio, and fan
  curves that give this pressure rise at that flow. The run must end on its curve.
* **The finite volumes** (`fluidcraft-fv`), which share only the laws of the zones with the lattice.

`reference.csv` has the numbers.

## Set-up
Air at U = 2 m/s, cells of 0.01 m, a disk of radius 0.04 m (four cells) and three cells thick in a tunnel 0.32 m
wide and high with the free stream on its sides, 0.16 m to the inlet and 0.32 m to the outlet. Each tunnel is made
around a small ball that stands out of the way (`tests/tunnel_zones.rs`).

* Thrust and torque given, clockwise.
* An open-water curve, with the advance speed at the disk and on a plane one diameter upstream.
* Fans with a hub: a falling curve, a rising one, and one that gives nothing at 2.6 % more air. One whose curve is
  too short.
* A hedge, a slanted fan and a slanted propeller in one tunnel, on one and on two grids: saved halfway, and on
  the graphics card.
* In both solvers (`api/tests/zones_in_both_solvers.rs`): a round crown six cells across that would take twice
  the dynamic pressure through its middle, and a fan eight cells across, in a channel 0.23 m wide with mirrors for
  sides and a viscosity of 1.5·10⁻³ m²/s, laminar and steady.

## Results

| Case | Got | Against |
|---|---|---|
| Thrust and torque given | 0.01206 N and 1.000·10⁻⁴ N·m | the same |
| the speed at that disk | 2.356 m/s | 2.414 m/s (−2.4 %) |
| Open-water curve, speed measured at the disk: thrust | 0.01251 N | 0.01206 N (+3.7 %) |
| Open-water curve, speed measured upstream: thrust | 0.01190 N | 0.01206 N (−1.4 %) |
| Fan on a falling, a rising and a very steep curve: pressure rise | 2.523, 2.358, 2.692 Pa | their curves at the flow, within 0.5 % |
| the flow through those fans | 0.01076, 0.01067, 0.01101 m³/s | 0.01104 m³/s (−2.6, −3.4, −0.3 %) |
| A run saved halfway | every number | the same run in one go, to the last digit |
| The graphics card, one grid and two | every figure | the processor's, within 0.002 % |

In a wider tunnel the speed at a disk is 2.9 % below momentum theory with four cells along the radius and 2.0 %
with eight, and the same for a disk one or three cells thick.

**Both solvers.** On cells of 0.01 m, and with cells half as large:

| | Lattice, 0.01 m | Finite volumes, 0.01 m | Lattice, 0.005 m | Finite volumes, 0.005 m |
|---|---|---|---|---|
| Crown: force, N | 0.007226 | 0.007199 | 0.006975 | 0.007000 |
| Crown: mean speed among the leaves, m/s | 1.2696 | 1.2668 | 1.2456 | 1.2465 |
| the wind 0.055, 0.105 and 0.205 m behind its middle, m/s | 0.511, 0.799, 1.284 | 0.598, 0.784, 1.171 | 0.564, 0.793, 1.229 | 0.583, 0.787, 1.189 |
| Fan: flow, m³/s | 0.011813 | 0.012125 | 0.011894 | 0.011874 |
| Fan: pressure rise, Pa | 2.475 | 2.350 | 2.442 | 2.450 |
| the air at the same places behind it, m/s | 2.724, 2.822, 2.747 | 2.795, 2.820, 2.772 | 2.718, 2.757, 2.740 | 2.717, 2.749, 2.721 |

The two come together as the cells get smaller: the fan's flow from 2.6 % apart to 0.2 %, and the wind furthest
behind the crown from 5.7 % of the stream to 2.0 %. The quick tier runs the coarse cells.

## Tolerances
In `tolerances.toml`; the tests assert them.

## Known limitations
The speed at a disk is 2 to 3 % below momentum theory with four to eight cells along its radius: the rim is smeared
over a cell. The finite volumes ask for ten. Momentum theory has no swirl, so the torques here are small.
Nothing here is a measurement: `fv-disk-wake-lignarolo` is planned for that.

## How to run
`cargo xtask validate lbm-zones-disks` (quick tier, about 2 minutes; add `--gpu` for the graphics card).

## Sources (clean-room)
* Rankine, W. J. M. (1865), On the mechanical principles of the action of propellers, Transactions of the
  Institution of Naval Architects 6, 13–39.
* Froude, R. E. (1889), On the part played in propulsion by differences of fluid pressure, Transactions of the
  Institution of Naval Architects 30, 390–405.
* Glauert, H. (1947), The Elements of Aerofoil and Airscrew Theory, 2nd ed., Cambridge University Press.
