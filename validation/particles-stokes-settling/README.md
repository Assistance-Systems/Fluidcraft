# Stokes settling of a small droplet in still air (`particles-stokes-settling`)

## Purpose
Checks the particle equation of motion where it has an exact solution: a small water droplet
released at rest in still air accelerates under gravity, buoyancy and Stokes drag to its
terminal speed. It exercises the exact (exponential) velocity update of the particle solver,
the gravity and buoyancy terms, and the face-to-face tracking through a distorted tetrahedral
mesh (no fallback searches, nothing lost). This is the basic check behind every settling,
sedimentation and deposition result.

## Reference
Exact solution of the equation of motion with Stokes drag, C_D = 24/Re (Stokes 1851):

    v(t) = w (1 − e^(−t/τ)),   z₀ − z(t) = w (t − τ (1 − e^(−t/τ))),
    w = (ρ_p − ρ_f) g d² / (18 μ),   τ = ρ_p d² / (18 μ).

For the case's droplet w = 2.716280e-2 m/s and τ = 2.772222e-3 s (reference.csv). At its
Reynolds number of 0.054 the default Schiller–Naumann drag law (Schiller and Naumann 1933)
is 2 % stronger, so the droplet settles about 2 % slower; the test checks it settles exactly
where that law's drag balances gravity, and between 0 and 2.5 % below Stokes' speed.

## Set-up
* Air at rest, ρ_f = 1.2 kg/m³, μ = 1.8e-5 Pa·s, gravity 9.81 m/s² downwards.
* One water droplet, d = 30 µm, ρ_p = 998 kg/m³, released at rest 6 mm below the top of a
  30 × 30 × 50 mm box; Stokes drag (then Schiller–Naumann), no turbulent dispersion.
* Mesh: 3 × 3 × 5 hexahedra cut into tetrahedra, interior points moved by up to 20 % of a cell.
* Transient: 30 time steps of 0.01 s (about 100 relaxation times), so the droplet passes from
  rest to its terminal speed and crosses cells on the way.

In Studio: a box, one physics with gravity and particles on (drag Stokes, dispersion off), a
point injector of 30 µm water droplets with one parcel at rest, walls set to Stick, a transient
run with the flow switched off (or any run with the air at rest).

## Results
| Metric | FluidCraft | Reference | Error |
|---|---|---|---|
| velocity after every step (Stokes drag) | exact solution | exact | < 1e-9 w |
| distance fallen after every step | exact solution | exact | < 1e-10 m |
| terminal speed, Stokes drag | 2.716280e-2 m/s | 2.716280e-2 m/s | < 1e-9 |
| terminal speed, Schiller–Naumann | 2.663008e-2 m/s | balance of its drag and gravity | < 1e-6; −1.96 % from Stokes |

## Tolerances
Round-off only for Stokes drag: over a step the velocity update solves the linear equation
exactly, whatever the step. Schiller–Naumann: the drag factor is taken at the start of each
step, so the terminal speed is the fixed point of w_SN = w / f(Re(w_SN)), reached to 1e-6.

## Known limitations
No Basset history force and no Cunningham slip correction (it matters below about 1 µm in air).
The status stays "not-validated" until the case is reviewed; the check itself is against an
exact solution and passes.

## How to run
`cargo xtask validate particles-stokes-settling`, or directly
`cargo test -p fluidcraft-particles --test validation stokes_settling -- --nocapture`
(prints the terminal speeds). Under a second.

## Sources (clean-room)
* Stokes, G.G. (1851). On the effect of the internal friction of fluids on the motion of
  pendulums. Transactions of the Cambridge Philosophical Society 9, 8–106.
* Schiller, L. and Naumann, A. (1933). Über die grundlegenden Berechnungen bei der
  Schwerkraftaufbereitung. Zeitschrift des Vereines Deutscher Ingenieure 77, 318–320.
* Crowe, C.T., Schwarzkopf, J.D., Sommerfeld, M. and Tsuji, Y. (2012). Multiphase Flows with
  Droplets and Particles, 2nd ed. CRC Press.
