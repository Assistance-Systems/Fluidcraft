# Mooring: static catenary with touchdown and seabed friction (exact solution) (`mooring-static-catenary`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: verified.** The quick run checks the catenary solver against the exact solution and
passes with errors of at most 6.3e-12 (re-run 2026-12-17, release build): code verification, no
published measurement is involved. The same check through a run (a body held at rest in calm
water by one line in a free-surface run, with the tension the run records in `mooring.csv`
against the exact catenary at its fairlead) is not set up; the dynamic line's rest state is
compared with the same catenary in `mooring-dynamic-static-catenary`, and a line with a moving
upper end against measurements in `mooring-dynamic-oscillated-cable`.

## Purpose
Every catenary mooring line in FluidCraft is solved as a quasi-static elastic catenary at each
coupling iteration of a run, and for the offset curve and pretension shown before a run. This
case checks that solver where the answer is known exactly: a chain resting partly on the seabed
and hanging up to its fairlead, with and without friction on the seabed, and a line pulled
straight so that only its elasticity holds it. The fairlead tension, its vertical part (what
pulls the body down), the length on the seabed and the anchor tension are what a user reads off
a run's notes and `mooring.csv`.

## Reference
Exact solutions (code verification), no uncertainty:
* the inextensible catenary with touchdown: a chain of weight w per metre in water whose
  hanging part rises h from the touchdown point to the fairlead under a horizontal tension H
  hangs over a length s = √(h² + 2ah), a = H/w, spans a·asinh(s/a) horizontally and pulls the
  fairlead with T = H + wh (Irvine 1981, ch. 1; Faltinsen 1990, ch. 8);
* Coulomb friction along the part on the seabed, the tension falling by C_B·w per metre
  towards the anchor, as in the quasi-static model of Jonkman (2007, sec. 4.2):
  H_anchor = max(H − C_B·w·(L − s), 0);
* a line lying straight along the seabed and pulled past its length L: a straight elastic bar,
  H = EA (x/L − 1).

The numbers in reference.csv are these formulas evaluated in double precision.

## Set-up
* Chain of unstretched length L = 1000 m, weight in water w = 1000 N/m, inextensible
  (EA infinite), from an anchor on a flat seabed to a fairlead 200 m above it and
  959.037545644 m away horizontally: then H = 1 MN exactly.
* The same with a seabed friction coefficient C_B = 0.5.
* The OC4-DeepCwind chain (835.5 m, 108.63 kg/m in water, EA = 753.6 MN; Robertson et al.
  2014, table 5-1) with its fairlead on the seabed 837.5 m from the anchor.
* In Studio: a body's **Mooring lines** node, *Add a catenary line*, then *Weight in water*,
  *Unstretched length*, *Axial stiffness EA* and *Seabed friction*; the panel's *Pretension* row
  and `body.mooring_curve` show the tension at the start without a run.

## Results
Measured on 2026-12-04 and re-run unchanged on 2026-12-17 (`cargo test --release -p fluidcraft-motion --test mooring static_catenary -- --nocapture`):

| Metric | FluidCraft | Exact | Relative error | Tolerance |
| --- | --- | --- | --- | --- |
| Horizontal tension H | 999 999.999995 N | 1 000 000 N | 4.7e-12 | 1e-9 |
| Vertical tension at the fairlead | 663 324.958070 N | 663 324.958071 N | 1.5e-12 | 1e-9 |
| Fairlead tension | 1 199 999.999996 N | 1 200 000 N | 3.7e-12 | 1e-9 |
| Length on the seabed | 336.675042 m | 336.675042 m | 2.9e-12 | 1e-9 |
| Anchor tension | 999 999.999995 N | 1 000 000 N | 4.7e-12 | 1e-9 |
| Anchor tension, C_B = 0.5 | 831 662.479030 N | 831 662.479036 N | 6.3e-12 | 1e-9 |
| Chain pulled straight, H | 1 803 949.7307 N | 1 803 949.7307 N | 1.3e-16 | 1e-12 |

The solver's own unit tests (motion/src/mooring/catenary.rs) add the inverse of the elastic
equations in every branch (touchdown, fully suspended, both friction cases, a line anchored in
mid-water), a chain hanging between two points at the same height, slack lines in a heap, a
fairlead right above its anchor, a hard start far from the solution, and errors for lines that
cannot reach.

## Tolerances
The test asserts a relative error below 1e-9 for the catenary values, the Newton iteration's
tolerance (1e-10 of the line's length) with room to spare, and 1e-12 for the straight bar,
which is closed form. A wrong term in the equations gives errors of order one, a wrong
friction term of order 0.1, so the tolerances separate right from wrong by many orders.

## Known limitations
* Quasi-static: the line's own inertia and the water's drag on it are left out, so the case
  says nothing about dynamic tensions (snap loads, a line moved fast); a lumped-mass line
  (Hall & Goupee 2015) would be needed for those.
* The seabed is flat and level at the anchor; a sloping seabed is not modelled.
* The free-surface run of the full tier is not set up yet.

## How to run
`cargo xtask validate mooring-static-catenary` runs the quick tier:
`cargo test --release -p fluidcraft-motion --test mooring static_catenary_against_its_exact_solution`
(well under a second once built). The full tier has no run yet.

## Sources (clean-room)
* Irvine, H. M. (1981). *Cable Structures*. MIT Press (Dover reprint 1992), ch. 1 and 2.
* Faltinsen, O. M. (1990). *Sea Loads on Ships and Offshore Structures*. Cambridge University
  Press, ch. 8 (mooring line equations).
* Jonkman, J. M. (2007). *Dynamics Modeling and Loads Analysis of an Offshore Floating Wind
  Turbine*. NREL/TP-500-41958, National Renewable Energy Laboratory, sec. 4.2.
* Peyrot, A. H. & Goulois, A. M. (1979). Analysis of cable structures. *Computers &
  Structures* 10, 805–813 (the solver's starting guess).
* Robertson, A., Jonkman, J., Masciola, M., Song, H., Goupee, A., Coulling, A. & Luan, C.
  (2014). *Definition of the Semisubmersible Floating System for Phase II of OC4*.
  NREL/TP-5000-60601, table 5-1.
* docs/models/mooring.md (FluidCraft's mooring model and its references).
