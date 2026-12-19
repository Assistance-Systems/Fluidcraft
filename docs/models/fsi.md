<!-- SPDX-License-Identifier: AGPL-3.0-or-later -->
<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>
# Fluid–structure interaction (FSI)

A structure carried by wall surfaces of the flow: a flag behind a cylinder, a fin, a panel, a
cylinder on springs. The fluid's pressure and friction on those walls load the structure, the
structure deforms, and the walls and the mesh around them move with it.

STAR-CCM+ calls this a fluid–structure interaction (co-simulation) with a *Morpher*; Fluent calls
it a two-way *System Coupling* with *dynamic mesh smoothing*. In FluidCraft it is one object of
the case, an **FSI coupling** (`fsi` in the case file, the **FSI** folder of Studio's tree, the
commands `fsi.add` and `fsi.set`).

In Studio, right-click the **FSI** folder and pick *New FSI coupling* and the kind of structure
(a wind tunnel's part offers *Couple to a structure (FSI)* in its menu); its panel sets the
structure, the coupling and the surfaces. An agent does the same with `fsi.add` and `fsi.set`.

FSI runs with the pressure-based finite-volume solver, one fluid, transient or steady. One FSI
coupling per case for now (put all of the structure's surfaces in it).

## How it works

The coupling is *partitioned*: the flow solver and the structural solver each solve their own
equations and exchange loads and displacements at the wet surface (Felippa, Park & Farhat 2001).

**Transient flow**, every time step:

1. The structure's position at the end of the step is predicted by linear extrapolation of the
   last two steps, and the mesh is morphed there.
2. Each **coupling iteration** runs up to *flow iterations* (default 10) PIMPLE iterations of the
   flow. The pressure and friction on the coupled walls go to the structure, which answers with
   its displacement at the end of the step, solved from its state at the start of the step.
3. The coupler gives the next displacement (below) and the mesh is morphed there from where it
   was at the start of the step, so the volumes the faces sweep, and with them the space
   conservation law, hold for the whole step. The coupled walls move with the mesh: their
   velocity is the face centres' motion over the step by the same backward difference as the
   flow's time derivative (BDF2 after the first step).
4. The step is done when the coupling residual is below the *coupling tolerance* (default 1e-4)
   or after *coupling iterations* (default 20) iterations.

**Steady flow**: once the flow has run 5 × *flow iterations* SIMPLEC iterations, the structure is
solved statically (K d = F) every *flow iterations* iterations, relaxed like coupling iterations.

### Coupling scheme and acceleration

| Setting | Values | Default |
|---|---|---|
| `coupling` | `implicit` (iterate every step), `explicit` (exchange once per step) | `implicit` |
| `acceleration` | `iqn_ils`, `aitken`, `constant` | `iqn_ils` |
| `relaxation` | relaxation factor of the first iteration of a step (Aitken, IQN-ILS) or of every iteration (constant), 0–1 | 0.5 |
| `tolerance` | coupling tolerance: change of the displacement over an iteration as a share of the displacement (RMS) | 1e-4 |
| `max_iterations` | coupling iterations per step | 20 |
| `flow_iterations` | flow iterations per coupling iteration (transient) or between exchanges (steady) | 10 |
| `reuse_steps` | IQN-ILS: earlier steps whose iterations it keeps learning from | 0 |

- **Explicit** coupling exchanges once per step: cheap, but stable only for structures much
  heavier than the fluid they move (steel in air). When the fluid's **added mass** is comparable
  to the structure's own mass (light structures in water) explicit coupling is unstable whatever
  the time step (Causin, Gerbeau & Nobile 2005; Förster, Wall & Ramm 2007).
- **Constant relaxation**: x ← x + ω (x̃ − x).
- **Aitken's Δ² method**: the factor ω adapts every iteration from the last two residuals
  (Irons & Tuck 1969; Küttler & Wall 2008), kept within [0.001, 1].
- **IQN-ILS** (interface quasi-Newton with an inverse Jacobian from a least-squares model;
  Degroote, Bathe & Vierendeels 2009): the differences of the residuals and of the structure's
  answers over the iterations so far give a least-squares model of the inverse Jacobian; columns
  that add little are dropped by a QR filter (Haelterman, Bogaerts, Uekermann & Blom 2016).
  It needs the fewest iterations and converges where Aitken stalls under strong added mass.
  `reuse_steps` 2–8 often saves more when the flow changes slowly.

The **coupling residual** is ‖x̃ − x‖ / ‖x̃‖ over the structure's unknowns, x̃ being the
structure's answer to the displacement x the flow saw (rotations and modal amplitudes weighed by
their length scale, so they count like displacements). It shows in the residual plot as
**FSI coupling**.

### Load and displacement transfer

The fluid's face forces (pressure and friction, from the same wall-force code as the force
reports) go to the structure's nodes, and the nodes' displacements back to the wet surface and
the mesh. With the displacement transfer written as u = H q, the forces are transferred with the
transpose, f = Hᵀ F, so the work F·u = f·q is the same on both sides and the total force (and,
where H moves rigid sections, the moment) is kept (Farhat, Lesoinne & Le Tallec 1998).

- **Beams and spring-mounted bodies** move the surface exactly: each surface point moves with
  the rigid cross-section of the beam it belongs to (Euler–Bernoulli kinematics: translation
  plus rotation about the beam axis' point), or with the body. Force and moment are kept.
- **Modal models and external solvers** are known at nodes: `mapping` = `rbf` (default) uses
  radial basis functions (Wendland's C2 function) over the 16 nearest nodes with a linear
  polynomial, exact for any rigid motion, so force and moment are kept (Beckert & Wendland
  2001); `nearest` takes each face to its nearest node and keeps the total force only.

### Mesh morphing

The displacement of the coupled walls is spread into the volume by radial basis functions
(de Boer, van der Schoot & Bijl 2007; Rendall & Allen 2008): Wendland's C2 function of compact
support (Wendland 1995) plus a linear polynomial, which reproduces rigid translations and
rotations exactly. Points on the other boundaries are held; the front and back planes of a 2D
mesh are left out, so its points move in their plane.

| Setting (`morphing`) | Meaning | Default |
|---|---|---|
| `radius` | support radius, m: how far from the moving surfaces the mesh deforms | 3 × the size of the moving surfaces |
| `max_points` | most control points; above it the points that matter most are picked by a greedy selection (Rendall & Allen 2008, 2009) | 1000 |
| `tolerance` | error the picked points may leave at the others, share of the largest displacement | 1e-3 |

Every move is checked: a cell whose volume would turn negative stops the run with the cell's
position and how far the surface had moved. Morphing keeps the cells and their connections, so
it suits moderate motion; for large motion (a flag flapping far, a body rotating) use an overset
mesh or remesh. The smallest cell volume left (as a share of the volume as built) is recorded
every step, and the advisor warns below 30 %.

## Structural models

`structure.model` is one of:

### `beam`: Euler–Bernoulli beam

A straight elastic beam from `root` to `tip`, bending in two directions, stretching and
twisting, its cross-sections staying rigid and square to its axis (Euler–Bernoulli; Przemieniecki
1968, Cook et al. 2002). Two-node elements with cubic (Hermite) bending, linear stretching and
twisting, and their consistent mass (rotary inertia neglected).

| Key | Meaning | Default |
|---|---|---|
| `root`, `tip` | ends, m (the root is the clamped end of a cantilever) | |
| `normal` | direction the beam bends in with `second_moment[0]` | |
| `support` | `cantilever`, `clamped_clamped`, `pinned_pinned`, `clamped_pinned` | `cantilever` |
| `elements` | elements along the beam | 20 |
| `youngs_modulus` | E, Pa | |
| `poisson_ratio` | ν (torsion: G = E / 2(1 + ν)) | 0.3 |
| `density` | ρ_s, kg/m³ | |
| `area` | cross-section area A, m² | |
| `second_moment` | [I towards `normal`, I sideways], m⁴ (w h³/12 for a strip bending through its thickness h) | |
| `torsion_constant` | J, m⁴ | I₁ + I₂ |
| `damping_ratio` | Rayleigh damping, share of critical in the first two modes | 0 |

Linear: the beam's stiffness does not change as it deflects (no geometric nonlinearity), which
is accurate while the deflection stays well below its length (a few per cent).

Time integration is generalised-α (Chung & Hulbert 1993) with ρ∞ = 0.9: second order, with a
little damping of the highest modes only. A steady case solves K d = F.

### `modal`: modal model

A linear structure given by its natural modes: the displacement is a sum of mode shapes, each
mode a damped oscillator driven by the load projected on its shape (Clough & Penzien 1993,
ch. 12). Few modes carry most of the response of a stiff structure; the modes come from an FE
program (`file`) or from a beam (`beam`, the same keys as above).

| Key | Meaning | Default |
|---|---|---|
| `file` | mode file, relative to the case file | |
| `beam` | or the modes of this beam | |
| `modes` | modes kept, lowest first (0: all in the file, 6 of a beam) | 0 |
| `damping_ratio` | damping as a share of critical, for modes the file gives none | 0 |

**Mode file** (JSON, `fluidcraft-modes`, version 1):

```json
{ "format": "fluidcraft-modes", "version": 1,
  "nodes": [[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]],
  "modes": [ { "frequency": 2.5, "damping": 0.01, "mass": 1.0,
               "shape": [[0.0, 0.0, 0.0], [0.0, 0.02, 0.0]] } ] }
```

Positions in m as built, in the case's axes; `frequency` in Hz; `damping` a share of critical
(optional); `mass` the modal mass φᵀMφ of the shape as given (optional, 1 for mass-normalised
shapes); `shape` one displacement per node. The wet surface follows the nodes through the load
mapping.

### `spring_mount`: rigid body on springs

A rigid body that moves as a whole along up to three axes, each with a spring and a damper: the
classic set-up of vortex-induced vibration (Khalak & Williamson 1997).

| Key | Meaning | Default |
|---|---|---|
| `mass` | the structure's mass, kg (the fluid adds its own) | |
| `free` | [x, y, z]: the directions it may move in | [false, true, false] |
| `stiffness` | spring stiffness along x, y, z, N/m | |
| `damping` | damping along x, y, z, N·s/m | [0, 0, 0] |

A 2D case (one cell deep) gives the force on the mesh's depth: give the mass of that depth.

### `solid`: finite-element solid (large deflection)

A block of elastic material meshed with 27-node (quadratic, "Q2") hexahedra, with large
displacements and rotations ("Solid Stress" in STAR-CCM+; Fluent's System Coupling with Mechanical,
large deflection on). Use it where the beam's linear theory fails: flaps and flags whose tip moves a
good share of their length (Turek and Hron's FSI2 and FSI3).

- **Formulation.** Total Lagrangian: Green–Lagrange strain E = (FᵀF − I)/2, second
  Piola–Kirchhoff stress S = ∂W/∂E, internal forces ∫ F S ∇₀N dV₀ and the consistent tangent
  (material part plus initial-stress part). Materials: St. Venant–Kirchhoff (stress linear in E;
  the benchmarks' law, good to moderate strains) and compressible neo-Hookean (W = μ/2 (tr C − 3)
  − μ ln J + λ/2 (ln J)²; stays stable under hard compression).
- **Why Q2.** Quadratic hexahedra do not lock in bending (one or two elements through a flap's
  thickness follow it: CSM1's tip is within 1.6 % on 16 × 2 elements and within 0.3 % on 32 × 4) and are far less sensitive to
  nearly incompressible material (ν = 0.4) than trilinear ones; the benchmark's reference
  solutions use quadratic elements too. The cost is 81 unknowns and 27 Gauss points per element.
  Enhanced-strain 8-node elements (Simo & Rifai 1990) would be cheaper per element but need
  more elements along a flap; they are not built.
- **Solution.** Newton–Raphson with the exact tangent, an energy line search and a direct
  skyline LDLᵀ solver. *Steady* flow: a static solve; the first one from rest applies the load in
  `load_steps` increments, later ones take the whole change and cut it if Newton fails. *Transient*
  flow: generalized-α (Chung & Hulbert 1993). The default spectral radius ρ∞ = 1 is the
  trapezoidal rule: second order, and the energy of free vibration is conserved (tested to
  2 × 10⁻⁴ over three periods on a nonlinear flap); lower it to 0.8–0.9 to damp the highest
  frequencies if the loads are noisy. Gravity acts from the start; the solid begins in balance
  with it (its acceleration, not a jump).
- **Mesh.** A box from `corner`, `size` and `divisions` (elements along x, y, z), clamped sides
  (`clamped`: any of x_min … z_max), and `plane_strain` (along x, y or z) for 2-D cases: the
  fluid mesh is one cell thick, the solid one element thick, and no node moves along that axis.
  The block must coincide with the wetted surfaces (a point farther than half an element
  outside it is refused with its position).
- **Coupling.** The unknowns are the free nodal displacements. A point of the wetted surface
  moves with the shape functions of the element it lies in (`mapping = rbf`, exact for rigid
  translation and linear fields) or with its nearest node (`nearest`); the transposed map takes
  face forces to the nodes with their total force and moment. Fluid loads act as dead loads
  within a solve. The monitor point is the middle of the face across from the single clamped
  side (Turek and Hron's point A); `frequencies` are the four lowest of the structure at rest
  (subspace iteration, up to 6000 unknowns); damping is Rayleigh from `damping_ratio` in the first
  two modes. Checkpoints keep displacement, velocity, acceleration and load: a restart continues
  exactly.
- **Checks and advice.** Set-up: solid held nowhere (error), elements 10 times longer than thick,
  one element across the thickness (info), each with a fix. Advisor: `bp.fsi.low_density_ratio`
  (light structure without IQN-ILS), `bp.fsi.solid_incompressible` (ν ≥ 0.48), plus the existing
  explicit-coupling and steps-per-period rules.
- **Verification.** Patch test (homogeneous strain exact), consistent tangent against finite
  differences, rigid rotation without energy, cantilever tip load against Euler–Bernoulli (1 %),
  elastica (Bisshopp & Drucker 1945) within 0.3 % at PL²/EI = 1 and 3, CSM1 and CSM2 against the
  reference values of Turek & Hron (2006) on 16 × 2, 32 × 4, 64 × 8 and 128 × 16 elements (tip error
  −1.5, −0.25, +0.26 and +0.43 % in ux and −0.9, −0.15, +0.14 and +0.24 % in uy for CSM1; CSM2
  within 0.05 points of that). The benchmark's flag is clamped along the cylinder's arc, so its
  length lies between a 0.35 m and a 0.35101 m straight block, and the reference values sit 87 % of
  the way to the longer one on 64 × 8 and 78 % on 128 × 16; the error of the 0.35101 m block does not
  shrink with the mesh (about +0.5 % in ux extrapolated), which the bracket attributes to the root.
  CSM3 on 16 × 2 elements with Δt = 0.01 s gives uy = −63.39 ± 65.27 mm against
  −63.61 ± 65.16 mm and 1.0979 Hz against 1.0978 Hz at the same level; on 32 × 4 elements with
  Δt = 0.005 s the reference frequency (1.0995 Hz) lies between the two roots' 1.0949 and 1.1008 Hz.
  A solid panel in a channel flow deflects like the beam of its plane-strain modulus to +0.5 %.
  Validation cases: `fsi-turek-hron-csm1/2/3` (validated), `solid-cantilever-elastica` and
  `fsi-solid-panel-vs-beam` (verified); `fsi-turek-hron-fsi1/2/3` and `fsi-wall-ramm-cantilever`
  are not run (the cylinder-and-flag mesh is not in the repository). The numbers are in
  VALIDATION.md, *Finite-element solid for FSI*.

### `external`: external structural solver

A structural program of your own (FieldCraft, CalculiX through an adapter, an in-house FE code)
speaking the protocol below.

| Key | Meaning | Default |
|---|---|---|
| `transport` | `{"type": "listen", "address": "127.0.0.1:50211"}`: FluidCraft listens and the solver connects; `{"type": "connect", "address": …}`: FluidCraft connects to the solver; `{"type": "process", "command": …, "args": […]}`: FluidCraft starts it and talks over its standard input and output | |
| `timeout` | how long to wait for it to connect or answer, s | 600 |

## Monitors

- **FSI coupling** residual in the residual plot, every coupling iteration.
- `fsi.csv` in the run folder, one row per time step (steady: per exchange):
  `step,time,iterations,residual,converged,dx,dy,dz,fx,fy,fz,min_volume_ratio,relaxation`:
  coupling iterations, final coupling residual, whether it converged (1/0), the displacement of
  the monitor point (m), the total force on the coupled walls (N), the smallest cell volume left
  as a share of its volume as built, and the relaxation factor of the last iteration.
- `monitor_point` (m, as built): where the displacement is recorded. When not given: a
  cantilever's tip, the middle of a beam held at both ends, the mode-file node that moves most in
  the first mode, or else the centre of the coupled surfaces' points.
- At the end of a run, a note with the steps, coupling iterations per step, largest displacement
  and smallest cell volume.
- The **Mesh displacement** field (m, per cell) in scenes.

## Advice

The set-up checks (`fsi.*` issues) stop a run that cannot work: no surface, a surface no part
has, a surface that is not a no-slip wall or moves with a rigid body, bad structural values or
settings, a free surface (`fsi.free_surface`), the Eulerian multiphase model (`fsi.eulerian`,
fix: switch the model off), a compressible gas, a freely moving body, a second coupling, and a
solver other than the pressure-based finite-volume solver (`fsi.solver`, with a fix; this also
covers the density-based solver, which the run refuses).

The advisor adds:

| Rule | When | Source |
|---|---|---|
| `bp.fsi.added_mass_explicit` | explicit coupling of a structure whose added mass is ≥ 0.3 times its own (warning, fix: implicit) or of a structure whose added mass is unknown (note) | Causin, Gerbeau & Nobile 2005; Förster, Wall & Ramm 2007 |
| `bp.fsi.steps_per_period` | fewer than 20 time steps per period of the structure's first natural frequency (fix: 40 steps per period) | Hughes 1987, ch. 9; Bathe 2014, ch. 9 |
| `bp.fsi.morphing_limit` | the latest run folded a cell or squeezed one below 30 % of its volume | de Boer, van der Schoot & Bijl 2007 |
| `bp.fsi.coupling_unconverged` | time steps of the latest run ended at the coupling iteration limit (fix: IQN-ILS, or twice the iterations) | Küttler & Wall 2008; Degroote, Bathe & Vierendeels 2009 |

The added-mass ratio of a beam is estimated as the mass of fluid in a circle across its widest
section, ρ_f π c²/4 per length, over the beam's ρ_s A (the added mass of a flat plate of width c
moving across itself; Newman 1977).

## External structural solvers: the FSI protocol, version 1

FluidCraft does the load and displacement mapping, so the structural solver only ever sees its
own wet-surface nodes: forces in, displacements out.

**Transport.** One JSON object per line (UTF-8, ending in `\n`), over a TCP connection or over
the standard input and output of a process FluidCraft starts. Every message has a `"type"`.
A process's standard error is not part of the protocol: it goes to FluidCraft's own standard
error (the console of the run).

**Units and axes.** SI, the case's global axes: positions and displacements in m, forces in N,
time in s.

**Handshake.**

```text
FluidCraft → {"type":"hello","protocol":"fluidcraft-fsi","version":1,"solver":"FluidCraft 0.10.0","coupling":"Flag"}
solver     → {"type":"hello","protocol":"fluidcraft-fsi","version":1,"solver":"MyFE 2.1"}
solver     → {"type":"interface","nodes":[[0.0,0.0,0.0],[0.05,0.0,0.0], ...]}
```

`nodes` are the wet-surface nodes as built. A solver that speaks another protocol or version
answers `hello` with its own and FluidCraft stops with both named.

**Each time step.**

```text
FluidCraft → {"type":"begin_step","step":1,"time":0.01,"dt":0.01}
FluidCraft → {"type":"loads","step":1,"iteration":1,"forces":[[fx,fy,fz], ...]}
solver     → {"type":"displacements","step":1,"iteration":1,"displacements":[[dx,dy,dz], ...]}
             ... one loads/displacements pair per coupling iteration ...
FluidCraft → {"type":"end_step","step":1,"converged":true}
solver     → {"type":"step_done","step":1}
```

- `time` is the time at the end of the step; `dt` is null for a static solve (steady flow).
- `forces`: one per node, in the order of `interface`. `displacements`: one per node, from the
  position as built, at the end of the step.
- Every `loads` of a step is solved **from the state at the start of that step**: the
  structural solver keeps that state and does not advance until `end_step`, when it accepts its
  last solution. This is what lets FluidCraft iterate a step.
- `displacements` may carry `"monitors": {"name": value, ...}` (stress, strain energy, …).

**End.** `{"type":"stop","reason":"…"}`; no answer is expected. Either side may send
`{"type":"error","message":"…"}` instead of the message expected; the other side stops and shows
the message.

**Restarts.** FluidCraft's restart file keeps the step, the time and the last accepted
displacements it received. The structural solver restores its own state for that step; after a
restart FluidCraft sends `hello` again and continues with the next `begin_step`.

**Reference.** `fluidcraft_fsi::protocol::serve` is a reference implementation of the
structural side; the tests serve the built-in beam over TCP and compare with the beam coupled
directly.

## Limitations

- The beam is linear (no geometric nonlinearity): deflections of more than a few per cent of its
  length (Turek & Hron's FSI2 and FSI3 flags) need the finite-element solid (`solid`).
- The solid is a structured box (no extruded outlines, no contact, no mixed u/p elements for
  ν near 0.5), its fluid loads are dead loads, assembly and factorisation are serial, and the
  case does not check whether the fluid mesh is 2-D when plane strain is on.
- Mesh morphing only: no remeshing or overset FSI. The wall distance of turbulence models is not
  updated as the mesh moves.
- Symmetry planes and other boundaries hold their points (they do not slide).
- One FSI coupling per case; not with freely moving rigid bodies, a free surface or a
  compressible gas.
- The control-point search and the morphing are dense (O(N·M)); large 3D cases with many
  surface points are slow to morph.
- A restart starts the next step's mesh motion with a first-order (BDF1) mesh velocity, and
  IQN-ILS's reused iterations are not kept.

## References

- Bisshopp, K. E. & Drucker, D. C. (1945). Large deflection of cantilever beams. *Quarterly of Applied Mathematics* 3, 272–275.
- Bonet, J. & Wood, R. D. (2008). *Nonlinear Continuum Mechanics for Finite Element Analysis*, 2nd ed. Cambridge University Press.
- Belytschko, T., Liu, W. K., Moran, B. & Elkhodary, K. I. (2014). *Nonlinear Finite Elements for Continua and Structures*, 2nd ed. Wiley.
- Simo, J. C. & Rifai, M. S. (1990). A class of mixed assumed strain methods and the method of incompatible modes. *International Journal for Numerical Methods in Engineering* 29, 1595–1638.
- Turek, S. & Hron, J. (2006). Proposal for numerical benchmarking of fluid–structure interaction between an elastic object and laminar incompressible flow. In Bungartz & Schäfer (eds.), *Fluid–Structure Interaction*, LNCSE 53, Springer, 371–385.
- Zienkiewicz, O. C., Taylor, R. L. & Fox, D. D. (2014). *The Finite Element Method for Solid and Structural Mechanics*, 7th ed. Butterworth-Heinemann.

- Bathe, K.-J. (2014). *Finite Element Procedures*, 2nd ed. Watertown, MA: K.J. Bathe.
- Beckert, A. & Wendland, H. (2001). Multivariate interpolation for fluid-structure-interaction
  problems using radial basis functions. *Aerospace Science and Technology* 5(2), 125–134.
- Causin, P., Gerbeau, J.-F. & Nobile, F. (2005). Added-mass effect in the design of partitioned
  algorithms for fluid–structure problems. *Computer Methods in Applied Mechanics and
  Engineering* 194, 4506–4527.
- Chung, J. & Hulbert, G. M. (1993). A time integration algorithm for structural dynamics with
  improved numerical dissipation: the generalized-α method. *Journal of Applied Mechanics* 60,
  371–375.
- Clough, R. W. & Penzien, J. (1993). *Dynamics of Structures*, 2nd ed. McGraw-Hill.
- Cook, R. D., Malkus, D. S., Plesha, M. E. & Witt, R. J. (2002). *Concepts and Applications of
  Finite Element Analysis*, 4th ed. Wiley.
- de Boer, A., van der Schoot, M. S. & Bijl, H. (2007). Mesh deformation based on radial basis
  function interpolation. *Computers & Structures* 85, 784–795.
- Degroote, J., Bathe, K.-J. & Vierendeels, J. (2009). Performance of a new partitioned procedure
  versus a monolithic procedure in fluid–structure interaction. *Computers & Structures* 87,
  793–801.
- Farhat, C., Lesoinne, M. & Le Tallec, P. (1998). Load and motion transfer algorithms for
  fluid/structure interaction problems with non-matching discrete interfaces. *Computer Methods
  in Applied Mechanics and Engineering* 157, 95–114.
- Felippa, C. A., Park, K. C. & Farhat, C. (2001). Partitioned analysis of coupled mechanical
  systems. *Computer Methods in Applied Mechanics and Engineering* 190, 3247–3270.
- Förster, C., Wall, W. A. & Ramm, E. (2007). Artificial added mass instabilities in sequential
  staggered coupling of nonlinear structures and incompressible viscous flows. *Computer Methods
  in Applied Mechanics and Engineering* 196, 1278–1293.
- Haelterman, R., Bogaerts, A., Uekermann, B. & Blom, D. (2016). Improving the performance of the
  partitioned QN-ILS procedure for fluid–structure interaction problems: filtering. *Computers
  & Structures* 171, 9–17.
- Hughes, T. J. R. (1987). *The Finite Element Method: Linear Static and Dynamic Finite Element
  Analysis*. Prentice-Hall.
- Irons, B. M. & Tuck, R. C. (1969). A version of the Aitken accelerator for computer iteration.
  *International Journal for Numerical Methods in Engineering* 1, 275–277.
- Khalak, A. & Williamson, C. H. K. (1997). Fluid forces and dynamics of a hydroelastic structure
  with very low mass and damping. *Journal of Fluids and Structures* 11, 973–982.
- Küttler, U. & Wall, W. A. (2008). Fixed-point fluid–structure interaction solvers with dynamic
  relaxation. *Computational Mechanics* 43, 61–72.
- Newman, J. N. (1977). *Marine Hydrodynamics*. MIT Press.
- Przemieniecki, J. S. (1968). *Theory of Matrix Structural Analysis*. McGraw-Hill.
- Rendall, T. C. S. & Allen, C. B. (2008). Unified fluid–structure interpolation and mesh motion
  using radial basis functions. *International Journal for Numerical Methods in Engineering*
  74, 1519–1559.
- Rendall, T. C. S. & Allen, C. B. (2009). Efficient mesh motion using radial basis functions
  with data reduction algorithms. *Journal of Computational Physics* 228, 6231–6249.
- Turek, S. & Hron, J. (2006). Proposal for numerical benchmarking of fluid-structure
  interaction between an elastic object and laminar incompressible flow. In: Bungartz, H.-J. &
  Schäfer, M. (eds.), *Fluid-Structure Interaction*, Lecture Notes in Computational Science and
  Engineering 53, Springer, 371–385.
- Wall, W. A. & Ramm, E. (1998). Fluid–structure interaction based upon a stabilized (ALE) finite
  element method. In: Idelsohn, S., Oñate, E. & Dvorkin, E. (eds.), *Computational Mechanics:
  New Trends and Applications*, Proc. 4th World Congress on Computational Mechanics, CIMNE,
  Barcelona.
- Wendland, H. (1995). Piecewise polynomial, positive definite and compactly supported radial
  functions of minimal degree. *Advances in Computational Mathematics* 4, 389–396.
