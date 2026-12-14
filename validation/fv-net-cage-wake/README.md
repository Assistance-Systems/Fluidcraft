# Flow through and around a net cage: the speed inside and behind it (`fv-net-cage-wake`)

## Purpose
Checks the net cage (Studio: New zone > Net cage (fish farm)): a net zone on a cylinder puts the
net on the cylinder's side, with radial normals, and across its bottom, with axial normals, in
a layer a few cells thick. A cage's front net slows the flow, its sides turn it, its rear net
slows it again; the speed inside the cage (water exchange for the fish) and the wake behind it
(for the next cage downstream) are what fish-farm studies need, together with the drag on the
net.

## Reference
Still to be chosen and digitised; no open data set of a cage wake was found. Candidates:
- Patursson, O. (2008), Flow through and around fish farming nets, PhD dissertation, University
  of New Hampshire, Durham (scholars.unh.edu/dissertation/434, open full text): the velocity
  reduction in the wake of a cage compared with tow-tank measurements.
- The published model-scale studies of flow inside and around stocked and empty cages from
  SINTEF Ocean and NTNU (Trondheim), whose data are not open: usable only for the values printed
  in tables.

For a first check without measurements, Loland's velocity reduction behind one net, r = 1 - 0.46
C_D (Loland 1991), gives the speed behind the front net of an empty cage to compare with the
run's "speed inside"; for the cage behind the rear net, r squared. These are model values, not
reference data.

## Set-up
Still to be built as a runnable case:
- A cage of the tested size (radius, depth, twine and bar), axis vertical, bottom net on, in a
  domain of at least 5 cage diameters downstream and 2 to the sides; the inflow at the tested
  speed; "Net in open water" on.
- Mesh: at least three cells across the net layer (the automatic layer is three cells thick),
  and a refinement zone around the cage and its near wake.
- Steady k-omega SST first; transient if the wake sheds.
- Compare: the drag (Zone <cage>: drag), the speed inside (Zone <cage>: speed inside, % of the
  inflow), and the speed along the centre line behind the cage (a probe line in a scene).

## Results
None yet against references. The quick tier runs a cage of Sn 0.23 (3 mm twine, 25 mm bar),
radius 0.45 m and depth 0.9 m in a slip box of 0.15 m cells, a viscous fluid at 1 m/s: drag
338 N, speed inside 89.5 % of the inflow, the net layer three cells thick.

## Tolerances
To be set with the reference data.

## Known limitations
- The net layer is a band of whole cells: on a coarse mesh the cage's outline is jagged; the
  force is spread over the layer's nominal thickness.
- The speed inside is the mean over the cells inside the net, weighted by volume.
- No fish: a stocked cage slows the flow more (a porous zone inside the cage can stand in).

## How to run
`cargo xtask validate fv-net-cage-wake` (quick tier, a few seconds). The full case is a
follow-up.

## Sources (clean-room)
- Patursson (2008), above.
- Loland, G. (1991), Current forces on and flow through fish farms, Dr.ing. thesis, Division of
  Marine Hydrodynamics, Norwegian Institute of Technology (NTH), Trondheim.
- Kristiansen, T. and Faltinsen, O. M. (2012), Modelling of current loads on aquaculture net
  cages, Journal of Fluids and Structures 34, 218-235.
