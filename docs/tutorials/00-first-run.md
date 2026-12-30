<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Tutorial 0: Your first run in 10 minutes

You will open a ready-made example, run it, look at the flow, read the drag and see what the
advisor says. **You need:** FluidCraft Studio, and nothing else: no file of your own, no
AI agent. The example is a ball in a 3 m/s wind.

## 1. Open the example

1. Start Studio. The start page opens (it is also under **File > Start page**).
2. Under **Try an example**, click **Wind past a ball**. Studio opens a copy in
   `Documents\FluidCraft examples`, so your changes never touch the original.

**You should see** the ball in its wind tunnel. Choose **Model** from the **Workspace** button
to see the tree with properties underneath. The box above the tree says "Ready: press Run.", how
accurate the run will be (**Fidelity**) and about how long it takes. The row of dots in it, the
validity ladder, shows where the case stands, from *Cannot run* to *Verified*.

## 2. Press Run

Press **Run** in the upper right corner. If a **Before you run** window opens,
read it: it says how many cells the grid has, how much memory it needs, whether it runs on the
GPU or the CPU and about how long it takes, and warns if something is off. Press **Run** in it
to go on.

While it runs, the picture updates and the box above the tree shows the drag so far. The track
under the views shows how far the run is, and the status bar its speed and the time left. **Stop**
ends it early; you do not need to, and **Run** goes on from where it stopped.

## 3. Look at the flow

The example comes with prepared pictures, called scenes. In the tree, open the **Scenes**
folder and double-click a scene to open it as a tab:

* **Streamlines**: air that meets the ball, followed downstream.
* **Wake on the mid plane**: the speed on a plane through the ball. The wake is the slow air
  behind it.
* **Vortices behind the ball**: the vortices the ball sheds, drawn as a surface of constant
  Q-criterion and coloured by speed.

Drag with the left mouse button to turn the view. The colour bar says what the colours mean.
While the case runs the scenes update, and when it ends they show the last result.

## 4. Read the drag

The box above the tree has it: the drag coefficient and the force in newtons, and a line that says
whether they have settled. The wake of a ball swings, and so does its drag, so expect "It swings"
or "Not settled" here. When the box says to run longer, the button beside it, **Run 1000 more steps**,
goes on from where the run ended.

For more, open the **Reports** folder in the tree, where each report has its value after its name.
Double-click the folder: the **Report values** tab shows each report's latest value, how it stood at
the end of the run, and its mean, minimum and maximum over the last quarter of the run. The plot
**Drag coefficient monitor** under **Plots** shows how the drag settled during the run.

**Why the status turns amber.** After the run the status line may say *Against best practice*
and ask you to run longer. That is the advisor being honest, not a fault in the run. At this speed
the ball's wake is turbulent (Reynolds number about 2·10⁵), and the quick lattice solver cannot
resolve the turbulence on 16 cells across the ball, so the forces from it are indicative and the
pictures are the point of this example. Press **Why?** on the status to read the reason and the
published guidance behind it. For a drag number you can lean on, switch to the finite-volume solver
(the *Before you run* window has a button for it) and compare with a reference.

Read the number as a first look. This is a coarse grid, and turbulent lattice Boltzmann flow round
a part is not validated yet (see [VALIDATION.md](../../VALIDATION.md)); the advisor says so when it
applies. Textbooks give a smooth ball a drag coefficient of about 0.5 at this Reynolds number, and
this run gives about 0.6.

## 5. Change the fidelity and run again

**Fidelity**, in the box above the tree and on the **Solve** tab, trades run time for accuracy:
**Draft** is a rough answer in minutes, **Standard** a usable answer on a medium grid, and **Final**
a fine grid and a longer run, for numbers you hand over. The list says what each one costs on your
computer; hover a choice to see the cells across the part and the flow-throughs it sets. Pick
another one, and press **Run** again: the **Before you run** numbers change with it, and so does the
drag. Comparing the two tells you how much the grid matters, which is the first thing to learn in
CFD.

## 6. What the advisor colours mean

The advisor checks the case against published CFD guidelines, before the run and after it. It is
rule-based, runs on your computer and never blocks a run. Its place for your case is the ladder
above the tree:

| Colour | Step | Meaning |
|---|---|---|
| Red | **Cannot run** | something must be fixed first |
| Orange | **Against best practice** | it runs, but the result may not be trustworthy |
| Blue | **Ready to run** | the setup follows best practice |
| Blue | **Rough answer** | a Draft has run: run at Standard for a result to use |
| Green | **Valid simulation**, **Verified** | the run converged and its checks pass; a grid study gives the uncertainty |

The text after **Next:** in the box says the one thing to do now, when something needs doing.
Click the ladder to open **Best practice**, which lists each piece of advice with the reason and its
source, and often a button that fixes it. If you disagree on purpose, you can accept the deviation
and give a reason. The dots on the ribbon tabs and tree nodes use the same colours: red for an
error, orange for a warning, green when there is neither.

## Where next

* [Tutorial 1](01-car-drag-per-part.md) sets up your own model (bring an STL file).
* The [user guide](../user-guide.md) lists every setting.
* [AI agents](../ai-agents.md): ask an agent to do the same thing for you.
* Stuck? Ask in [GitHub Discussions](https://github.com/Assistance-Systems/Fluidcraft/discussions).
