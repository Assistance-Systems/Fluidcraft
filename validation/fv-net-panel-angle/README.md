# Drag and lift of a net panel against its angle to the flow (`fv-net-panel-angle`)

## Purpose
Checks the net or screen zone (Studio: New zone > Net panel), the model for aquaculture nets
and other screens that are far thinner than any cell: the net's drag and lift from a screen
model (Loland 1991, or the Reynolds-dependent model after Kristiansen and Faltinsen 2012),
spread as a force over a layer of cells. A net's lift and the fall of its drag as it turns
from the flow are what bend the flow around and through a cage, so both must follow the
measured panel across the angles.

## Reference
Patursson, O., Swift, M. R., Tsukrov, I., Simonsen, K., Baldwin, K., Fredriksson, D. W. and
Celikkol, B. (2010), Development of a porous media model with application to flow through and
around a net panel, Ocean Engineering 37(2-3), 314-324, doi:10.1016/j.oceaneng.2009.10.001.
Tow-tank measurements of the drag and lift on a knotless nylon net panel (2.8 mm twine, 29 mm
mesh) at several speeds and angles of attack, and of the velocity behind it. The same tests are
described in Patursson's PhD dissertation (Flow through and around fish farming nets, University
of New Hampshire, 2008), whose full text is openly available; its tables or figures are the
preferred source for reference.csv. Nothing is digitised yet; the uncertainty quoted there goes in with
the values.

Before digitising, check in the paper whether 29 mm is the bar length (knot to knot) or the
full mesh: the solidity is 0.18 for the first (Sn = 2 d/l - (d/l)^2), 0.35 for the second.

## Set-up
Still to be built as a runnable case:
- A flat net panel (a thin box zone, model net with the twine diameter and bar length above)
  in a domain large enough that the walls do not matter (blockage below 5 %), the panel turned
  to each tested angle by turning the inflow (the panel's normal is the box's thinnest side).
- Speeds as in the tests; water at the tank temperature; k-omega SST or laminar as the twine
  Reynolds number allows.
- "Net in open water" on: the screen coefficients are referred to the speed far upstream.
- Both screen models; drag and lift from the run's notes (Zone <name>: drag, lift).
- Mesh: at least three cells across the net layer (`bp.porous.cells_across`).

## Results
None yet. The quick tier checks the building block: a net of solidity 0.25 straight across a
slip channel (open water off) takes the 2.075 N of Loland's formula within 0.001 N, and no lift.
The unit test `a_net_panel_in_uniform_flow_takes_the_screen_formula_force` (fv/src/porous.rs)
checks drag and lift at an angle against the screen formula.

## Tolerances
To be set with the reference data: the tests' scatter plus the screen model's own fit error.

## Known limitations
- Loland's coefficients do not depend on the Reynolds number; the Reynolds-dependent model
  takes Loland's angle dependence and lift, scaled to its own drag at normal incidence.
- The open-water correction uses actuator-disc momentum theory, capped at C_D = 1.
- Panels are boxes aligned with the axes; a panel at an angle needs a turned inflow.

## How to run
`cargo xtask validate fv-net-panel-angle` (quick tier, a few seconds). The full case is a
follow-up.

## Sources (clean-room)
- Patursson et al. (2010), above; Patursson (2008), PhD dissertation, University of New
  Hampshire (scholars.unh.edu/dissertation/434).
- Loland, G. (1991), Current forces on and flow through fish farms, Dr.ing. thesis, Division of
  Marine Hydrodynamics, Norwegian Institute of Technology (NTH), Trondheim.
- Kristiansen, T. and Faltinsen, O. M. (2012), Modelling of current loads on aquaculture net
  cages, Journal of Fluids and Structures 34, 218-235.
- Martin, T., Kamath, A., Wang, G. and Bihs, H. (2021), Modelling open ocean aquaculture
  structures using CFD and a simulation-based screen force model, MARINE 2021 (the solidity of a
  square-mesh net, eq. 8).
