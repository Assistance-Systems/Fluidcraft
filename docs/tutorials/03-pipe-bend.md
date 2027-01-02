<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Tutorial 3: Water through a pipe bend

You will run water through a ready-made pipe bend, read how much pressure it takes, check that by
hand, look at what the bend does to the flow, try other speeds in one go, and find out how far the
cells still decide the answer. Under an hour, most of it the runs.

**You need:** FluidCraft Studio, and nothing else. Step 7 does the same with a part of your own.

**The idea.** In a wind tunnel you ask for the force on a part. Inside a pipe, a valve or a manifold you
ask what the flow *loses* on its way: the pressure drop, which is what the pump or the fan has to give.
You bring the solid as it is drawn, and FluidCraft finds the hollow in it, puts lids on its openings and
fills it with cells.

## 1. Open the example

On the start page (**File > Start page**), under **Try an example**, click **Water through a pipe
bend**. Studio opens a copy of it.

**You should see** the water, with the pipe see-through round it. The blue arrow is where the water comes
in, the orange one where it goes out:

![The water in the pipe bend: a blue arrow into one end, an orange arrow out of the other](images/03-pipe-openings.png)

The pipe is 50 mm wide inside, and turns 90° round a bend whose middle line has a radius of 75 mm, with
150 mm of straight pipe before it and after it. The water comes in at 1 m/s, faster in the middle than
near the wall, as after a long pipe.

The region **Fluid volume** is selected in the tree. Its panel says **Where the fluid is**, *Inside the
parts*, and lists the two **Openings**: one is the boundary *Inlet*, the other *Outlet*. A click on the
name selects the boundary, where the speed is.

## 2. Run it

Press **Run**. The window **Before you run** says how many cells the mesh will have, about 100 000, what
memory it takes and about how long. Press **Run** in it.

Studio makes the mesh first, then the run starts, and the box above the tree shows the pressure drop so
far. The run stops by itself when that has stayed within 0.5 % over 100 iterations, here after about
300 of them.

## 3. Read the answer, and check it by hand

The box says **Pressure drop** 131.5 Pa, and that it has settled. Is that likely? For flow through a part
the yardstick is the dynamic pressure, ½ρv²: here ½ · 998 kg/m³ · (1 m/s)² = 499 Pa.

| | Pressure |
|---|---|
| Friction in 0.42 m of smooth pipe 50 mm wide: friction factor 0.021 · 8.4 diameters · 499 Pa | 88 Pa |
| This run | 131.5 Pa |
| So the bend itself | 44 Pa |

A handbook has more. A smooth bend like this one costs about 0.21 times the dynamic pressure, 105 Pa, on
top of the friction. Both are right, and the difference is worth knowing. Most of what a bend costs is
not lost in the bend. It is lost in the straight pipe *after* it, over thirty diameters and more, while
the flow evens out again ([K. H. Beij,
1938](https://nvlpubs.nist.gov/nistpubs/jres/21/jresv21n1p1_A1b.pdf) measured it on nine bends). This
pipe ends three diameters after the bend, so the run has only the first of it. The same bend with 25
diameters of pipe after it, 1.25 m, gives 408 Pa. The friction is 318 Pa of that, and the bend 90 Pa.

**What you leave out of the part is left out of the answer.** When the flow in your part has an uneven
stretch behind it, draw that pipe too.

## 4. Look at the flow

Open **Scenes** in the tree and double-click *Speed through the bend*:

![The speed on the middle plane: fast along the inside of the bend, and slow water along the inside wall after it](images/03-pipe-speed.png)

The water runs fastest round the inside of the corner. After it the slow water gathers along the inside
wall and the fast water moves to the outside, which is the unevenness that costs pressure further on.
*Pressure on the wall* shows why the water turns at all: the pressure is high on the outside of the bend
and low on the inside.

## 5. What does twice the speed cost?

1. Select the boundary **Inlet** and right-click the number after **Velocity**. Pick **Try several
   values…**: the **Study** tab opens with the speed in it.
2. Type `0.5 1 2` as the values and press **Run the study**. The case has the run at 1 m/s from step 2,
   so the study makes the two others.

**You should see** a row for each speed, and over them the pressure drop as a chart:

![The study's table and chart: the pressure drop at three speeds](images/03-pipe-study.png)

| Speed | Pressure drop | Over the dynamic pressure |
|---|---|---|
| 0.5 m/s | 37.7 Pa | 0.30 |
| 1 m/s | 131.5 Pa | 0.26 |
| 2 m/s | 466 Pa | 0.23 |

Twice the speed costs 3.5 times the pressure, a little less than four times, since the friction factor
of a smooth pipe falls as the flow gets faster. The power for the pump is the pressure drop times the
flow, so it grows about sevenfold.

## 6. How far do the cells decide it?

One run cannot tell. Pick **Draft** as **Fidelity** in the box above the tree and press **Run**, then do
the same with **Final** when you have the time.

| Fidelity | Cells | Pressure drop |
|---|---|---|
| Draft | 19 400 | 145.0 Pa |
| Standard | 96 900 | 131.5 Pa |
| Final | 472 100 | 127.3 Pa |

Draft is 14 % above Final, Standard 3 %. Once two fidelities have run, the box says how far a finer mesh
may still move the answer: a first idea from two of them, and by about 5 % here from all three. **Runs**
(under **Results**) has every run in one table, with what was changed from one to the next.

## 7. Your own part

**File > New case**, **Flow inside a part**. Give it the file of the part, STL, 3MF or STEP, with its
walls as they are drawn, and check the **Size** under it. Give the speed at the inlet and the fluid, and
press **Create**.

* **Look at the openings first.** The *Openings* in the panel of the region **Fluid volume** say which one
  the flow comes in through. If it is the wrong one, select each of the two and change its **Boundary type**.
  To close an opening, make it a wall.
* **Several ways out.** Each outlet has a report of the flow through it, and the box says how the flow
  divides: "5 % leaves through Opening 2 and 95 % through Opening 3".
* **A flow instead of a speed.** Type it where the speed goes when you make the case: `120 L/min`, or `2 kg/s`.
  In a case you have, select the inlet and pick *Volume flow inlet* or *Mass flow inlet* as its **Boundary
  type**: it starts with the flow that the speed brought. *Settings > Units* has L/min and m³/h for flows.
* **A body in the flow**, such as the disc of a valve, is a part of its own beside the housing: **Parts >
  Import part**.

[Internal flow](../models/internal-flow.md) says how the openings are found, what cells the mesh gets,
and how accurate the friction is.

## What to do if it does not look like that

* **An opening is not found.** It needs a flat face round it. Cut the pipe off square in the CAD program,
  or import the volume of the fluid itself, as a closed part.
* **"Not settled".** The flow may swing, as behind a half-closed valve. The box offers more steps, and
  says by how much the answer moves.
* **"Do not use this answer".** The flow left with more energy than it came in with, which no flow does.
  Run it with the cells FluidCraft picks (*Fidelity*), without sizes of your own.

An AI agent does the same with `template.apply {"inputs": {"template": "internal_flow", "part": "…/pipe.stl",
"scale": 0.001, "speed": 1.0, "fluid": "Water"}}`, `run.start`, and
`study.start {"parameters": [{"key": "speed", "values": [0.5, 1, 2]}]}`: see [AI agents](../ai-agents.md).
