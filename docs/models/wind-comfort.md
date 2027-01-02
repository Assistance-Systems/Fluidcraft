<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Wind comfort for people on foot round buildings

How much of the time does it blow too hard to walk, stand or sit round a building? A study of the wind
comfort runs the wind from every direction, weighs each with how often it blows from there, and draws a
map of the ground in the classes of a standard: NEN 8100, Lawson, or the Lawson criteria of the City of
London. It marks where the wind is dangerous.

Use it to compare designs: where the entrance and the tables of the café should be, what a hedge or a
canopy does, and whether a taller building makes the street beside it worse.

## From a map to the answer

**In Studio.**

1. **File > New case > Wind comfort round buildings.** Pick the buildings, say what land is round them, and
   press **Create**. The buildings are a [map file](../parts.md#buildings-from-map-data) or a model of them (STL,
   3MF or STEP) at full size, with z up and y to the north. Take in the two or three rows of buildings round
   the place too: they decide the wind at its feet as much as the building itself does.
2. The **Wind comfort** window opens (later: **Wind comfort…** in the box above the tree, or **Tools > Wind
   comfort…**). It says how the tunnel was made ready for the buildings, how many directions there are to run, and
   the most cells, memory and time they take.
3. **Run the directions**, and not **Run**, which is the wind from one side alone. They run one after the other on
   copies of the case; the case itself is not changed. The window can be closed meanwhile: the box above the tree
   says how far they have come. **Stop** keeps those that are done, and the study goes on from there, also after
   Studio was closed.
4. **Read weather file…** gives the study the wind of the place, before the runs or after them. Then the map shows
   the classes. Point at a place to read what it is like there and where the hard wind comes from.
5. **Write report…** makes a page to hand over: one HTML file, which prints to PDF. It has the map, how much of the
   ground is in each class, the windiest places, the wind rose, and a map of the wind from each direction.

Another weather station, other years or another standard need no new run, since the wind from each direction is
kept. Changed buildings, zones or cells do need one: the window says what was changed since the directions were run,
and what running them again takes. What they found is kept, and counts again if you set the change back.

A case of your own can have a study too: open the window in it. **Make the tunnel ready** sets the tunnel up
round the parts that are there; **It is ready as it is** leaves a tunnel that you have set up yourself alone.

**With commands** (the API and the MCP server take the same):

| Command | What it does |
|---|---|
| `wind_comfort.prepare` | makes the tunnel ready for the buildings: `land` or `roughness_length`, `level`, `cell_size`, `solver` |
| `wind_comfort.climate` | reads the wind of the place from a weather file |
| `wind_comfort.set` | the standard, whether gusts count, the number of directions, the height, the ground the map is of, where the y axis points, or a wind climate as a table |
| `wind_comfort.plan` | what the study will run, with the cells, the memory and the time of each direction |
| `wind_comfort.start`, `.status`, `.stop` | run the directions in the background, follow them, stop them |
| `wind_comfort.results` | how much of the ground is in each class, the windiest places, and what it is like at the places you name |
| `wind_comfort.report` | the page, in English (`en`) or Norwegian (`nb`) |

```json
{"command": "template.apply", "inputs": {"template": "wind_comfort", "buildings": "quarter.geojson",
 "land": "suburb", "level": "standard", "weather": "station.csv"}}
{"command": "wind_comfort.start"}
{"command": "wind_comfort.status", "wait_s": 300}
{"command": "wind_comfort.results", "at": [[12, -30], [45, 8]]}
{"command": "wind_comfort.report", "path": "wind comfort.html"}
```

The settings are in the case file (`[wind_comfort]`). The wind from each direction is in the folder `wind_comfort`
of the case's output, each with its case (`from_030-5f2c81d0.fluidcraft.toml`), which opens as any other. **Open the
flow from…** in the window opens it on a picture of how the wind goes round the corners, at the height the wind is
judged at and the way round the map is, and **Back to the study** in the box above the tree leads back. The end of the
name stands for all that the flow is made from, so two cases that share an output folder do not write over each other's
directions. A case that is saved for the first time, or in another file, keeps the directions that have been run. So it
does when you update FluidCraft: the window and the page say which version ran them, since the cells and the solver change
between versions, and **Run them again** runs those directions with the version you have.

## How it is reckoned

Round buildings with sharp edges the flow looks the same at every speed. One run for each direction therefore
gives the wind at a point on the ground as a share γ of the wind that comes in. The wind climate of the place
says how much of the time (p) it blows from each direction, and how strong it is then: a Weibull distribution
with the scale A and the shape k. The wind at the point is above a threshold U_t for this share of the time:

    P(U > U_t) = Σ p exp(−(U_t / (c γ A))^k)      summed over the directions

c is the wind over the site, at the height the inlet gives its speed for, for each m/s at the weather station.
High above both the wind is the same, and rougher land takes more off it on the way down: the friction velocity
follows the roughness length to the power 0.07, as in EN 1991-1-4, and each wind follows the log law. Where the
climate has other directions than the study has run, γ is between those of the two beside it.

The wind of a direction is the mean over the last half of its run. In the wake of a tall building a steady run never
comes to rest: the wind there swings about its mean over 100 to 200 iterations, long after the drag has settled. So a
steady run goes on after its stopping criteria, until the first and the second half of that mean are within 2 % of
each other, or for half as many iterations again. The report says how far apart they were.

### The standards

All three take the mean wind of an hour. Lawson LDDC counts [gusts](#gusts) beside it.

**NEN 8100** (the Netherlands, 2006) counts how much of the time the wind is above 5 m/s, 1.75 m above the ground:

| Class | Above 5 m/s | Walking through | Strolling | Sitting |
|---|---|---|---|---|
| A | less than 2.5 % of the time | good | good | good |
| B | 2.5 to 5 % | good | good | moderate |
| C | 5 to 10 % | good | moderate | poor |
| D | 10 to 20 % | moderate | poor | poor |
| E | 20 % or more | poor | poor | poor |

Above 15 m/s, 0.05 % of the time is a limited risk and 0.3 % is dangerous.

**Lawson** (2001) and the form of it that the City of London uses (**Lawson LDDC**) go by the speed the wind passes
5 % of the time, 1.5 m above the ground:

| The wind passes, 5 % of the time | Lawson | Lawson LDDC |
|---|---|---|
| less than 2.5 m/s | A, sitting | A, sitting often |
| less than 4 m/s | A, sitting | B, sitting now and then |
| less than 6 m/s | B, standing | C, standing |
| less than 8 m/s | C, strolling | D, walking |
| less than 10 m/s | D, walking with an errand | E, uncomfortable |
| 10 m/s or more | E, uncomfortable | E, uncomfortable |

Lawson: 15 m/s in 0.023 % of the time (two hours a year) is unsafe for the frail and for cyclists, 20 m/s for all.
Lawson LDDC: 15 m/s in 0.022 % of the time is unsafe.

### Gusts

Between buildings the wind can be gusty where its mean is low. The guidelines of the City of London therefore take the
*gust-equivalent mean* of a place, where that is above its mean wind U:

    (U + 3.5 σ) / 1.85

σ is the standard deviation of the wind there, and U + 3.5 σ the strength of its gusts. A wind whose gusts are 1.85 times
its mean, as they are at a head's height over open land, counts as its mean; a wind that is gustier counts as more.

With Lawson LDDC the study does this for every place and every direction. With the other standards it goes by the mean
wind, unless you ask for it (**Gusts** in the window, `gusts` of `wind_comfort.set`). It takes no new run.

What a run tells of the gusts depends on the solver. The lattice shows the large ones come and go when
[gusts come in with the wind](gusts.md). The steady finite-volume solver has all of them in the energy k of its turbulence
model: σ = √(2k/3). Over open land that is 1.5 times the friction velocity, where a real wind swings by 2.4 times that along
itself: the slow swings, over minutes, are not in the model. Nor is the swaying of the wake behind a tall building. Held
against [the measured tower](#how-good-it-is) the finite volumes have the wind with its gusts 4 % too weak in front of it, 18 %
beside it and 32 % behind it, so a calm place in the lee of a tower may be gustier than its class says. Spalart-Allmaras
has no k, and a steady run with it does not tell the gusts.

### The wind of the place

A weather file is a CSV file with a row for each hour: a column with the mean speed and one with the direction the
wind comes from. FluidCraft downloads nothing; the files of these are read as they come:

* **seklima.met.no** (Norway): *Middelvind* and *Vindretning*, hourly.
* **KNMI** (the Netherlands): the hourly files with `FH` and `DD`.
* **Open-Meteo** (anywhere): `wind_speed_10m` and `wind_direction_10m`, from a weather model run over past years.

Any other file will do when you name its columns (`speed` and `direction` of `wind_comfort.climate`). The unit is
read from the column's name (m/s, km/h, knots, mph), and hours without a wind in them are left out. Take ten years
or more where you can: one stormy winter moves the classes. The station is taken to stand in open land with a
roughness length of 0.03 m and to measure at 10 m; say so when it does not (`roughness_length`, `height`).

## The tunnel round the buildings

**Make the tunnel ready** (`wind_comfort.prepare`) follows the guidelines of the Architectural Institute of Japan
(Tominaga et al. 2008) and of COST Action 732 (Franke et al. 2007). H is the height of the tallest building:

| | |
|---|---|
| Room | 5 H in front of the buildings, to the sides and above, and 15 H behind; more to the sides and above until the buildings fill at most 3 % of the cross-section, whichever way they are turned |
| Ground | a wall at their feet with the roughness length of the land |
| Wind | the wind over that land, from the inlet and from the start of the run |
| Where people walk | cells of 0.6 m at Standard, so that the height the wind is judged at is in the third cell above the ground; 1.2 m at Draft and 0.3 m at Final; larger where the buildings cover much ground |
| Elsewhere | twice that on the buildings, four times on the land round them, eight times or more far away |
| Solver | the steady finite-volume solver with k-ω SST |

| Terrain | Roughness length |
|---|---|
| Open sea | 0.0002 m |
| Open, flat land | 0.03 m |
| Farmland, scattered houses | 0.1 m |
| Suburb, village or wood | 0.5 m |
| Town centre | 1 m |

The terrain is what the wind blows over on its way to the buildings of the model, not what is among them.

For each direction the buildings are turned, and the tunnel round them stays. Zones and probes that stand among them
turn with them: [trees and hedges](vegetation.md), [filters, screens and nets](porous-and-nets.md) and finer
cells. So put the hedge you plan into the case, run the study again, and compare the two pages.

**On a lattice.** With the solver *Lattice Boltzmann* (`"solver": "lattice"`) the runs follow the wind in time. The
[gusts](gusts.md) of the land come in with it, the ground holds it back as the land does, and the mean and the swings are
over the last half of the run. A lattice has cubes, so it takes many millions of them, and a graphics card. The smallest
stand round the buildings, in one or two [boxes inside each other](lattice-refinement.md), as small as a card has room for
in all: 20 million cells at Standard, 6 at Draft and 45 at Final. For a quarter 130 m across with a tower of 45 m that is
0.67 m where people walk at Standard, and four times as much far away.

A mean over few gusts has luck in it. In [the wind tunnel below](#how-good-it-is) the mean at a typical place swung by
18 % from one pass of the wind to the next. Over four passes it is then about 9 % off by luck alone, and over ten 6 %.
The wind passes three times unless you say otherwise. A tunnel round a real quarter is longer, so more gusts go by in a
pass. The page of the study tells how far the two halves of the mean are apart at most. Where that is too much, let the
wind pass more times: `case.set {"flow_throughs": 10}` gives a mean over five passes.

The two solvers read the wind in different ways. The lattice gives the mean of the speed, as an anemometer on the spot
does. A steady finite-volume run gives the speed of the mean wind. Where the wind blows along a street they are the same.
Behind a tall building, where it comes from all sides in turn, the anemometer reads more: round the tower
[below](#how-good-it-is) the measurements give 0.53 there in the one way and 0.32 in the other. With the gusts counted
the two are close, 0.72 and 0.68.

## How good it is

* **Over open land** the wind must stay as it came in. Over 300 m of grass (z₀ = 0.03 m, 2 m cells at the ground) the
  wind at 1.75 m is within 0.5 to 2.3 % of the log law it started as. That takes a run that starts from the wind of the
  inlet, as **Make the tunnel ready** has it: one that starts with the same wind at every height is a third too strong
  there after 60 iterations and 9 % after 150.
* **Round a tower among low blocks** it was held against the wind tunnel of Tominaga & Shirzadi (2021): nine
  cubes, the middle one three times as tall, 105 points at a tenth of the cubes' height. The table has the speed over
  that of the wind that comes in at the height of the cubes.

| | Measured | 10 cells along a cube | 15 cells along a cube |
|---|---|---|---|
| All 105 points | 0.453 | 0.477 (+5 %) | 0.426 (−6 %) |
| In front of the tower | 0.568 | 0.610 (+7 %) | 0.600 (+6 %) |
| Beside the tower | 0.482 | 0.406 (−16 %) | 0.352 (−27 %) |
| Behind the tower | 0.320 | 0.388 (+21 %) | 0.299 (−7 %) |
| Points within a factor of two | | 95 % | 93 % |
| Points within 25 % | | 51 % | 57 % |

  The wind of the whole place is right within a tenth, and the windy streets are where they were measured. In the
  passages beside the tower it is too weak, so a windy one may be windier than its class says. A single point is often a
  quarter off or more. Finer cells do not by themselves come closer: from the one grid to the other the wind gets 11 %
  weaker. At Draft a building 18 m tall has 15 cells along its height, at Standard 30. See
  [the validation case](../../validation/fv-wind-tower/README.md).
* **Round the same tower on the lattice, with the gusts of the wind**, the run has the mean of the speed, as an
  anemometer does. In a wake that is far higher than the speed of the mean above: 0.53 behind the tower, where the
  table has 0.32. With 8 cells along a cube and the [law of the wall](lattice-wall-law.md), which buildings of full size
  have by themselves, it is 5 % too weak in front of the tower, a quarter beside it and a third behind it. 95 % of the
  points are within a factor of two and 47 % within 25 %, and the swings of the wind are 22 % too small. So for the mean
  wind the finite volumes are the better choice on cells of this size. See
  [the validation case](../../validation/lbm-wind-tower/README.md).

A study therefore tells windy places from calm ones and one design from another better than it tells the exact class
of a place near the edge between two.

## What it leaves out

* **Gusts**, with NEN 8100 and Lawson: they go by the mean wind of an hour. Behind a corner the wind can be gusty where
  its mean is low. Lawson LDDC [counts them](#gusts), and the others do when you ask for it.
* **Hills.** The ground is flat.
* **What is not in the model**: trees, fences, cars and the buildings further away. A map gives flat roofs, and a
  height it does not have is a guess: read how many buildings had one.
* It does not replace the wind study that a building authority asks for, unless the authority takes it.

## References

* NEN 8100:2006, *Wind comfort and wind danger in the built environment* (in Dutch).
* T. V. Lawson (2001), *Building Aerodynamics*. Imperial College Press.
* City of London Corporation (2019), *Wind Microclimate Guidelines for Developments in the City of London*.
* Y. Tominaga et al. (2008), AIJ guidelines for practical applications of CFD to pedestrian wind environment around
  buildings. *J. Wind Eng. Ind. Aerodyn.* 96, 1749–1761.
* J. Franke et al. (2007), *Best practice guideline for the CFD simulation of flows in the urban environment*. COST
  Action 732.
* P. J. Richards & R. P. Hoxey (1993), Appropriate boundary conditions for computational wind engineering models using
  the k-ε turbulence model. *J. Wind Eng. Ind. Aerodyn.* 46–47, 145–153.
* Y. Tominaga & M. Shirzadi (2021), Wind tunnel measurement dataset of 3D turbulent flow around a group of generic
  buildings with and without a high-rise building. *Data in Brief* 39, 107504.
  [doi:10.1016/j.dib.2021.107504](https://doi.org/10.1016/j.dib.2021.107504) (CC BY 4.0).
* EN 1991-1-4:2005, *Eurocode 1: Actions on structures. Wind actions*.
