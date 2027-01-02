<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Tutorial 4: How much air a heat sink needs

You will blow air past a chip with a heat sink on it, read how hot the chip gets, check that by hand,
see where the heat has to fight its way out, and find out how much air it takes to keep the chip below
a limit. About an hour, most of it the runs, and a good half hour more for the finest of them in step 6.

**You need:** FluidCraft Studio, and nothing else. Step 7 does the same with a part of your own.

**The idea.** A part that makes heat gets warmer until the air takes away as much as it makes. How warm
that is depends on two things after one another: how the heat spreads *inside* the solids, and how
easily it passes from their surface to the air. FluidCraft works out both in one run. The heat conducts
through the chip and the fins while the air flows round them, and you give no number for how well the
air cools: that is the answer.

## 1. Open the example

On the start page (**File > Start page**), under **Try an example**, click **Cooling a chip**. Studio
opens a copy of it.

**You should see** a circuit board with a chip on it, and a heat sink with six fins on the chip. The air
comes along the fins:

![The heat sink on its chip and board, with the arrow of the air along the fins](images/04-parts.png)

Studio shows temperatures in K until you choose otherwise. For °C, as here, press the gear for **Settings**
and pick °C after *temperature* under **Units**.

Open **Solids** in the tree. There are three, each with the material that its part is made of:

| Solid | Material | Heat |
|---|---|---|
| Board | PVC | none |
| Chip | Copper | 10 W |
| Heat sink | Aluminium | none |

Click **Chip**. *Heat made* is the 10 W. Under **Contact with other solids** the heat sink has a *Layer
between them*, 0.1 mm of thermal paste. Two solids that touch pass heat to each other by themselves; the
layer says how hard that is.

The tree's **Inlet** says how fast the air comes: 5 m/s, and *Physics* how warm it is: 20 °C.

## 2. Run it

Press **Run**. The window **Before you run** says how many cells the mesh will have, about 210 000, what
memory it takes and about how long. Press **Run** in it.

**You should see** the *Highest temperature of Chip* in the box above the tree rise and then settle. The run
stops by itself when it has stayed within 0.5 % of its rise over 100 iterations, here after about 360 of them.

## 3. Read the answer, and check it by hand

The box says **51.3 °C**. The air is at 20 °C, so the chip is 31.3 °C warmer than the air with 10 W: 3.1 °C
for each watt. That last number is what a data sheet of a heat sink gives, and what you compare two of them by.

Is it likely? By hand, with the formula for a flat plate along the air:

| | |
|---|---|
| Reynolds number along a fin: 5 m/s · 0.03 m / 1.5·10⁻⁵ m²/s | 9 900 |
| Laminar, so the Nusselt number is 0.664 · √9900 · ∛0.71 | 59 |
| The heat transfer coefficient: 59 · 0.026 W/(m·K) / 0.03 m | 51 W/(m²·K) |
| From the 0.0063 m² of the heat sink that the air touches: 1 / (51 · 0.0063) | 3.1 °C per watt |
| Through the paste: 0.1 mm / (1 W/(m·K) · 4 cm²) | 0.25 °C per watt |
| By hand | 3.4 °C per watt |
| This run | 3.1 °C per watt |

A formula for one plate alone in the wind should not be trusted further than that. It does not know that the
air hardly moves in the corner where two fins meet the plate: at the end of the gaps it goes 5.6 m/s near the
tips of the fins, and 0.4 m/s down at the plate. Nor does it know that some of the heat finds another way out,
which is the next step.

## 4. Where the heat goes

Press **Scenes** in the box above the tree and pick *How warm they get*:

![The temperature of the board and the heat sink: the sink almost even, the board cold in front of it and a little warm behind it](images/04-temperature.png)

The heat sink has almost one colour, so the aluminium spreads the heat well. The board is another matter:
plastic conducts so badly that 6 mm in front of the chip it is at 22 °C again. Behind the chip it is the air
from between the fins that keeps it at 26 to 30 °C.

The last lines of **Output**, at the foot of the window, have the numbers:

| Of the 10 W | |
|---|---|
| Through the paste into the heat sink, and off its fins | 9.32 W |
| Down into the board, and off that | 0.38 W |
| Straight into the air from the sides of the chip | 0.30 W |

and the temperature on both sides of the paste, *a step of 2.33 K*. So the way out is this:

| | Warmer than the air |
|---|---|
| The chip | 31.3 °C |
| The heat sink where it lies on the paste | 28.8 °C |
| The heat sink on the whole | 28.0 °C |

Nine tenths of it is between the fins and the air. The best paste there is could win two degrees, and copper in
place of aluminium not even one. **What helps is more air, or more fin for the air to touch.**

## 5. How much air does it take?

1. Select the boundary **Inlet** and right-click the number after **Velocity**. Pick **Try several
   values…**: the **Study** tab opens with the speed in it.
2. Type `2.5 5 10` as the values and press **Run the study**. The case has the run at 5 m/s from step 2,
   so the study makes the two others.

**You should see** a row for each speed, and over them the temperature of the chip as a chart:

![The study's table and chart: the temperature of the chip at three speeds of the air](images/04-study.png)

| Speed of the air | The chip | Warmer than the air | For each watt |
|---|---|---|---|
| 2.5 m/s | 66.4 °C | 46.4 °C | 4.6 °C |
| 5 m/s | 51.3 °C | 31.3 °C | 3.1 °C |
| 10 m/s | 40.0 °C | 20.0 °C | 2.0 °C |

**Twice the air does not halve it.** By the formula in step 3 what a plate gives off grows with the square root of
the speed, so twice the air leaves the chip about 30 % less warm. Here it is 32 and 36 %. The fan works up to eight times
as hard for it.

Now the other way round. Say the chip may not pass 60 °C: the speed for that lies between 2.5 and 5 m/s. Put `3.5`
among the values and press **Run the study** again. The runs that are there stay, and only the new one is made:
**58.7 °C**.

The air in a cabinet is warmer than the air in the room. With air of 40 °C everything here is 20 °C warmer, and
10 m/s only just keeps the chip to 60 °C.

## 6. How far do the cells decide it?

One run cannot tell. Pick **Draft** as **Fidelity** in the box above the tree and press **Run**, then do
the same with **Final** when you have the time. It takes four to five times as long as Standard.

| Fidelity | Cells | The chip | Warmer than the air |
|---|---|---|---|
| Draft | 66 700 | 49.0 °C | 29.0 °C |
| Standard | 200 100 | 51.3 °C | 31.3 °C |
| Final | 710 900 | 51.4 °C | 31.4 °C |

Draft has the chip 2.4 °C too cool, and Standard is within 0.1 °C of Final. Once two fidelities have run,
the box says how far a finer mesh may still move the answer: a first and careful idea from Draft and
Standard, about 9 °C, and about 0.1 °C from all three. **Runs** (under **Results**) has every run in one
table, with what was changed from one to the next.

## 7. Your own part

**File > New case**, **Cooling a hot part**. Give it the file of the part, STL, 3MF or STEP, and check the
**Size** under it. Give what it is made of, how much heat it makes and how fast the air comes, and press
**Create**.

* **The air blows along X.** Fins that stand across it let little air in between them. *Best practice* says so
  before the run, and has a button that turns the part.
* **No fan at all?** Give 0 as the speed. The part's own warmth then sets the air in motion, and the box round
  it is open on all sides.
* **Several parts.** Import each with **Parts > Import part** and give it a solid of its own under **Solids**.
  Two that touch pass heat to each other by themselves. A bare joint of two metals passes it worse than you
  would think: the paste, pad or glue between them goes in *Layer between them*.
* **More heat needs no new run.** With the same air the chip is as many degrees over it for each watt,
  whatever the watts are: 20 W would make this one 62.6 °C warmer than the air.
* **A hot part radiates too**, and a run does not take that heat from it yet. For a chip at 50 °C it hardly
  counts. For a block at 400 °C it does: *Best practice* says how hot it would be if it were painted black.

[Conjugate heat transfer](../models/conjugate-heat-transfer.md) says how the solids and the air pass heat
to each other, what cells the inside of a part gets, and what is left out.

## What to do if it does not look like that

* **Far hotter than by hand.** Look at the **Size** of the part first: a file in millimetres read as metres
  gives a chip as large as a house. Then at **Contact with other solids**: two parts that a hair's width of
  air keeps apart in the file do not touch, and the heat stays in the chip.
* **Colder than the air can make it.** The heat may leave another way: a *Temperature* on the underside of the
  board holds it at that temperature whatever comes in.
* **"Not settled".** The box offers more steps, and says by how much the answer moves.

An AI agent does the same with `template.apply {"inputs": {"template": "hot_part", "part": "…/block.stl",
"scale": 0.001, "material": "Aluminium", "heat": 10, "fluid": "air", "speed": 5}}`, `run.start`, and
`study.start {"parameters": [{"key": "speed", "values": [2.5, 5, 10]}]}`: see [AI agents](../ai-agents.md).
