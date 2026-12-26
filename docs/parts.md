<a href="../README.md"><img src="../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Parts and parameter studies

A FluidCraft case keeps where its geometry comes from, so it can be made again with other values.
Geometry is never turned into triangles for good at import. There are four kinds of part:

| Kind | Source | What a study can change |
|---|---|---|
| **Parametric** | A SolidCraft design (`.sc`) with values for some of its parameters | Any design parameter (`param.NAME`), and placement |
| **Discrete** | A file whose shape is fixed: STL or 3MF, or STEP (read through SolidCraft) | Placement only: `translate.x/y/z`, `rotate.x/y/z`, `scale` |
| **Shape** | A box, sphere or cylinder defined in FluidCraft | Its sizes (`size.x`, `radius`, `length`), and placement |
| **Buildings** | The buildings of a map file ([below](#buildings-from-map-data)) | Placement only |

Parts go in the case file as `[[tunnel.parts]]` tables. When a case has parts, `stl` and
`scale` in `[tunnel]` are not used for the geometry. Lengths are in metres. A value can also be
given with a unit (`"40 mm"`, `"5 deg"`).

```toml
[[tunnel.parts]]
name = "Wing"
placement = { rotate = [0.0, -4.0, 0.0] }   # degrees about x, then y, then z
[tunnel.parts.source]
type = "parametric"
design = "wing.sc"                          # relative to the case file
parameters = { span = "300 mm" }            # SolidCraft expressions; others keep the design's values

[[tunnel.parts]]
name = "Mast"
source = { type = "discrete", file = "mast.stl", unit = "mm" }

[[tunnel.parts]]
name = "Ball"
source = { type = "sphere", radius = 0.05 }
```

## Buildings from map data

`geometry.import_buildings` (MCP: `geometry_import_buildings`) makes an OpenStreetMap area into
closed building solids, for a study of the wind about a city block. FluidCraft downloads nothing:
you give it the file.

```json
{"path": "block.json", "wind_from": 225, "crop": {"metres": [-250, -200, 250, 200]}}
```

The file is an [Overpass API](https://overpass-api.de) reply that carries its geometry
(`out geom`), or a GeoJSON FeatureCollection of Polygons and MultiPolygons, in longitude and
latitude (WGS 84). An Overpass query that gets what is used (the box is south, west, north, east):

```
[out:json];
(
  way["building"](59.905,10.755,59.911,10.766);
  way["building:part"](59.905,10.755,59.911,10.766);
  relation["building"](59.905,10.755,59.911,10.766);
  relation["building:part"](59.905,10.755,59.911,10.766);
);
out geom;
```

* **Coordinates.** Metres in a flat projection about the middle of the file's buildings: x east,
  y north, ground at z = 0. With `wind_from`, the bearing the wind comes from (225: from the
  south-west), the model is turned so that the wind runs along +X; the reply's `turned_deg`,
  `east_in_model` and `north_in_model` say how.
* **Heights.** `height` (metres, `80 m`, or feet as `260'`; the largest of `30;60`), else
  `building:levels` × 3 m, else 10 m (`level_height`, `default_height`). `min_height` and
  `building:min_level` lift the bottom. Roofs are flat.
* **Building parts** stand for their outline when they cover at least half of it. A small part in a
  large outline (a tower, a lift shaft) keeps both, and their union is taken.
* **Courtyards** are holes (one that shares a corner with the outline is drawn 2 cm in from it).
  An outline that crosses itself, is not closed or has more than 4000 points is left out.
* **Left out:** `building=no`, `location=underground` or `indoor`, and roofs that stand on posts
  (`building=roof` without a raised bottom).
* **`crop`** takes the buildings whose middle is in a rectangle, in degrees
  (`{"degrees": [west, south, east, north]}`) or in metres from the origin an import of the whole
  file reports (`{"metres": [x_min, y_min, x_max, y_max]}`, before turning).

The reply counts the buildings, gives their extent and the number of heights from each source,
and lists what was left out and why. Read the height counts: where many buildings took the default
height, the model is a guess there.

The buildings are a part like any other (surfaces `Buildings/Walls`, `/Roofs`, `/Bottoms`; the
case keeps the map file and the settings). They may overlap and share walls: both solvers take their
union. In a finite-volume mesh of your own, leave the prism layers off them: layers do not fit
between walls that nearly meet.

### A wind study

**From every direction**, to see where it blows too hard for people on foot: **File > New case > Wind
comfort round buildings**, or `template_apply` with the template `wind_comfort`. See [Wind comfort for
people on foot round buildings](models/wind-comfort.md).

**From one direction:**

1. `geometry_import_buildings` with `wind_from`.
2. `wind_comfort_prepare` with the `land` round the buildings (`sea`, `open`, `farmland`, `suburb`,
   `city`). It makes the bottom of the tunnel a rough wall at the buildings' feet, gives the inlet the
   wind over that land, makes room (5 building heights in front, to the sides and above, 15 behind) and
   puts fine cells where people walk.
3. `case.set` `speed` to the wind speed at 10 m, and `run_start`.

**By hand**, each of them:

1. Ground and open sky: `boundary.split` the boundary *Tunnel sides*, then `boundary.type` its −Z
   piece to `wall`.
2. `region.set` the domain in metres with `z_min` 0, so the ground is at the buildings' feet:
   several building heights upstream, above and to the sides, more downstream. In the lattice
   Boltzmann solver the outlet has a damping layer half of `cells` (step 4) wide (so has an inlet
   without a wind profile): keep the buildings outside it.
   Then `boundary.roughness` on that −Z piece, with the wind's roughness length (step 3), so the
   wind keeps its profile on the way to the buildings ([the ground under a
   wind](models/wall-roughness.md#the-ground-under-a-wind)); left as the slip wall it was, it
   keeps it too.
3. `boundary.wind` on *Inlet* (`reference_height` 10 m and the terrain's `roughness_length`), and
   `case.set` `speed` to the wind speed at that height. The wind follows the log law up from the
   ground. On a lattice, where it gets more than twice as fast as at 10 m near the top of a tall
   domain, the lattice speed is lowered to keep the run stable, and the time step is shorter with it.
4. The cells. On a lattice `case.set` `cells`: the cells across the model's larger size in y or z, so
   the cell size is that size divided by `cells`; 2 to 3 m resolves the larger buildings, with
   `collision: "cumulant"`. In a finite-volume mesh, zones of finer cells.

What such a study leaves out: the terrain is flat, roofs are flat, there are no trees or cars, the
inlet's wind is smooth (no gusts come in with it), and a height that the map does not give is a
guess. It is not a study for design or safety decisions.

**Licence.** OpenStreetMap data is © OpenStreetMap contributors under the
[ODbL](https://www.openstreetmap.org/copyright). Credit them on pictures, videos and reports made
from it, and follow the ODbL if you pass the data, or a database made from it, on.

## Named surfaces

Every part produces named surfaces, `Part/...`. Boundary conditions and reports are bound to
these names, not to triangle numbers, so they keep working when the geometry changes:

* Parametric parts are named after SolidCraft's persistent face names (`Wing/Body1/F1:top`).
  SolidCraft keeps those names through parameter edits. A face without a name is numbered
  (`Face7`).
* 3MF files with SolidCraft face tags give one surface per CAD face. Other 3MF files give one
  surface per body.
* STEP files are read through SolidCraft, which must be installed: one surface per CAD face,
  named and numbered as SolidCraft imports them (`Bracket/bracket/F3:face:0`); face names
  stored in the STEP file are not kept. A STEP file exported again from the CAD program may
  number its faces otherwise.
* STL files with several `solid NAME` blocks (ASCII) give one surface per block name (spaces
  and `/` in a name become `_`). Otherwise the whole file is one surface. In a case's setup the
  surfaces of the imported part start in the part's wall boundary. The finite-volume automated
  mesh makes each one its own patch, so any of them can get its own boundary, such as an
  exhaust outlet (see [the helideck demo](demos/helideck.md)). Together they must close the
  part.
* Shapes have fixed names: `XMin` … `ZMax` for a box, `Side`, `Bottom` and `Top` for a cylinder.

A force or moment report can be taken on some of the surfaces instead of the whole part, with
either solver: list them in the report's `surfaces` (in Studio, tick them in the report's
panel). `*` stands for any run of characters, so `"Wing/*"` is every surface of the part `Wing`
and `"*/F3:deck"` that face on every part. A study can so follow the drag of the wing and of
the mast apart: the surfaces' forces add up to the force on the whole part. (With the
finite-volume solver the force on the whole part also takes in a tunnel wall without slip if
the case has one; a report on `"Part/*"` leaves that wall out.) A coefficient divides by the
same reference area and speed as one on the whole part. The pressure is gauge pressure (zero at
the outlet, or at the open top above a sea), so the force on an open piece of a part, such as
the front half of a ball, depends on that reference. Renaming a part renames it in these
reports too.

The lattice Boltzmann solver gives these reports on the CPU and on the GPU, also on refined
grids, under the same names as the finite-volume solver, so one case file works with both
solvers. What to know when you use it:

* Each value is the average over the steps of a sample, like the force on the whole part.
* The pressure is gauge here too: a fluid at rest gives no force on any surface.
* The surfaces add up to the force on the whole part, to rounding. On the wing of
  `examples/parts/wing_study` (six surfaces, 3.0 million cells), `"Wing/*"` and the force on
  the whole part differed by 3.0e-7 (drag) and 3.7e-7 (lift) of their value on the GPU, and
  by nothing in the printed digits on the CPU.
* Put the reports in the case before the run starts. One added while a run goes gets its
  values from the next run; a run that started with no such report says so in a note.
* A sample carries at most eight different loads on named surfaces; a force and its
  coefficient share one. The case check warns about more, and the extra reports have no value.
* The lattice takes all parts as one solid. A wall link belongs to the surface it crosses
  first, so a surface inside another part, where two closed parts overlap, gets no force. Let
  parts touch rather than overlap if you want the force on each of them.
* A wall link that no surface can be given to (rare) counts in the force on the whole part and
  in no surface's; the run says how many there were.
* The GPU keeps 12 bytes for each wall link of the named parts. A part whose links do not fit
  in one storage buffer of the adapter runs on the CPU, and the run's device name says why.
* Asking for these reports costs little. The wing run took 42.43 s on the GPU with eight of
  them and 42.36 s without, within the spread between runs. A run with none computes as it did
  before.
* A name that is not a surface of a part, such as `"domain/x-"`, has no value with the
  lattice solver: it measures walls of the parts only, and the case check says so.

Reports on surfaces work for the part a case imports (its `stl`, or a part of a case set up in
the setup tree) and for every part of a wind tunnel made of `[[tunnel.parts]]`. Such a tunnel's
setup has a part for each of its parts, with its named surfaces, and all of them start in the
parts' wall (`Part surface`). The finite-volume automated mesh makes each surface its own
patch and meshes each part as a solid of its own; the lattice sorts its wall links by surface.
A report on `"Sting/*"` gives the force on the sting alone with either solver, and the
reports on the parts add up to the force on all of them. The setup follows the parts: a
part added, renamed or deleted takes its setup part and its wall surfaces along (a wall you
changed, say gave a fixed temperature, keeps your change), and a case file saved before this
takes its parts into its setup when it is read. When a part's file names its pieces otherwise
(an STL exported again), the setup follows at the next command (any change in Studio), when the
case is opened and when a run starts: the tunnel's boundaries let go of the names that are gone,
and the new ones join the parts' wall, and a wall you deleted comes back for the surfaces no
boundary takes. A surface you leave out of every boundary is a no-slip wall, as the case's check
says.

```toml
[[reports]]
name = "Mast drag"
type = "force"
direction = [1.0, 0.0, 0.0]
surfaces = ["Mast/*"]
```

`fluidcraft parts case.fluidcraft.toml` lists each part, its surfaces and the values a study can
set.

## How a parametric part is rebuilt

FluidCraft runs SolidCraft's command-line tool `solidcraft-cli`. SolidCraft is a separate
program, not part of FluidCraft. Install it from solidcraft.io. FluidCraft looks for it through the
`FLUIDCRAFT_SOLIDCRAFT_CLI` environment variable, then on `PATH`, then in the default install
folders. For each set of parameter values it:

1. runs `solidcraft-cli run --in design.sc --params-file … --results` with a script that exports
   the model as *3MF with face tags*, where every triangle carries its CAD face, and
2. runs a second script that lists each body's faces with their names (`model.faces`).

The result is cached by the design's contents, the values and the SolidCraft version, so running
a case again does not rebuild it. The lattice Boltzmann solver needs no body-fitted mesh, because
the surface is voxelised on the lattice. A new design point therefore costs only the rebuild and
the voxelisation, a few seconds.

`fluidcraft solidcraft-params design.sc` prints a design's parameters as SolidCraft reports them.

## Parameter studies

A `[study]` lists variables, as `Part/value`, with the values to try:

```toml
[study]
combine = "grid"          # every combination; "zip" pairs the first values, then the second, ...

[[study.variables]]
target = "Wing/param.chord"
values = ["80 mm", "100 mm"]

[[study.variables]]
target = "Wing/rotate.y"
values = ["0 deg", "-4 deg", "-8 deg"]
```

`fluidcraft study case.fluidcraft.toml` checks every design point first, then runs them one by
one, on the device the case's `[solver]` says (`gpu` is on by default): the GPU when the build has
GPU support, and the CPU, with a warning, when the GPU cannot be used (a build without GPU support
runs on the CPU with no warning). With `--gpu` a point that cannot get the GPU fails instead, and
the study ends with "no design point ran" if none ran. A study runs lattice Boltzmann cases only; a
finite-volume case is refused before the first point. Each point's results go to `point_NNN` in the
case's output folder, and `study.csv` gets one row per point with the values, C_D, the forces and
every report. The table is written after each point. A point that fails is recorded and the study
goes on.

Examples: `examples/parts/ball_study.fluidcraft.toml` (a sphere radius sweep that runs anywhere)
and `examples/parts/wing_study.fluidcraft.toml` (the SolidCraft design `wing.sc` next to it, a
straight wing whose chord and angle of attack the study varies; needs SolidCraft).

## In Studio and for agents

![Studio's simulation tree with two parts: the sphere example's STL and a cylinder sting that an AI agent added through parts.add, with the sting's panel below](../results/studio_parts.png)

Studio lists the parts under Geometry > Parts in the simulation tree, also in the setup tree it
shows once you give a part's surface a boundary of your own. Right-click Parts to add a box, a
sphere or a cylinder, an STL, 3MF or STEP file, or a SolidCraft design. A 3MF, STEP or
SolidCraft file dropped on the window comes in as a part too (in a wind tunnel case, and not
while a run is going). Once a case has parts, Import part (or an STL file dropped on the
window) adds the file as one more part, and each part carries its own unit. A case that so far has one STL part keeps it as a part, under
the name its setup gives it (`Part` unless you renamed it); reports on its surface follow the
surface's new name (`Part/Surface`, or the STL's solid name). A new STL part is taken to be in
millimetres when it spans more than 20 of the file's units, as CAD exports usually do, else in
metres. A part's panel sets its sizes, its file
and unit, or its design and parameter values (SolidCraft expressions such as `40 mm`), and its
position, rotation and scale. It also lists the part's named surfaces. Each change makes the
part again (SolidCraft takes a few seconds to rebuild a design) and can be undone. Rename (F2),
duplicate and delete (Del) are on the part's menu, and reports on a renamed part's surfaces
follow it.

**Vary in a parameter study…**, on the part's menu and panel, opens the **Study** tab with that
value as an input. The tab varies part values together with the speed, the fluid, the cells, the
fidelity and any other number of the case (every combination, or one input at a time), and each run
makes its parts again when its turn comes. The plan the tab shows while you type makes none, so a
SolidCraft design is not rebuilt at every edit. Each input has its unit beside it: the one you
[prefer](user-guide.md#preferred-units) for a length and degrees for a rotation, or another one when
you write it (`40, 60 mm`); a design's own parameters take their unit with the number. The tab keeps
its table to itself; the case file's `[study]` is what `fluidcraft study` runs.

Agents do the same through the commands `parts.list`, `parts.add`, `parts.set`, `parts.rename`
and `parts.delete`, and vary part values with `study.plan` and `study.start`
(`{"key": "Ball/radius", "values": [0.04, 0.05, 0.06]}`). A case made of parts takes no
`geometry.import` and no other tunnel `unit` or `scale`: those belong to an STL part, and each
part has its own. Deleting a part says which reports, study inputs and boundaries you made
still name it. In a tunnel made of parts the setup's parts are the tunnel's, so `setup.rename`,
`part.add` and `setup.delete` leave them to these commands, also once a boundary of your own
makes it a case of the setup tree. Other cases of the setup tree have setup parts instead.

## Not yet

* A live link to a running SolidCraft window, so a changed dimension reruns the case at once.
* OBJ import.
