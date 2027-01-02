<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Tutorials

Step-by-step lessons for FluidCraft Studio. Each one is a single case,
with what to expect at each step and what to do if it does not look like that. The
[user guide](../user-guide.md) is the reference: it lists every setting. These tutorials teach
the order in which to use them.

| # | Tutorial | You learn |
|---|---|---|
| 0 | [Your first run in 10 minutes](00-first-run.md) | Open a ready-made example (nothing to prepare), run it, look at the flow, read the drag, change the fidelity, read the advisor's colours |
| 1 | [A car in the wind tunnel: drag on each part](01-car-drag-per-part.md) (bring your own model: a car STL) | Import an STL, split it into parts, set up the tunnel and a moving ground, read the drag on the body, wheels and mirrors |
| 2 | [A wing section in 2D (NACA 0012)](02-wing-section-2d.md) | Make a 2D mesh around an airfoil, run it at Reynolds number 6 million, read the drag coefficient of the section and try it at several angles |
| 3 | [Water through a pipe bend](03-pipe-bend.md) | Run the flow inside a ready-made part, read the pressure it takes and check it by hand, try several speeds in one go, and see how far the cells decide the answer |
| 4 | [How much air a heat sink needs](04-heat-sink.md) | Run a chip with a heat sink on it, read how hot it gets and check that by hand, see which way the heat goes, and try three speeds of the air in one go |

Start with tutorial 0. More are planned: a ship hull in a towing tank (the KCS case), a heated room, and setting a case up
with an AI agent. Tell us which you want first by opening an issue.

The tutorials are inside Studio too, as text without the pictures: **Help > Tutorials**, or **Learn** on the
start page.

Every tutorial can also be done with an AI agent: the commands named in the text
(`part.surface.split`, `report.add`, …) are the ones the agent calls, see [AI agents](../ai-agents.md).
