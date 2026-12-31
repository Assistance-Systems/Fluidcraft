<a href="../README.md"><img src="../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# AI agents (MCP)

FluidCraft comes with an MCP server, `fluidcraft-mcp`. Connect an AI agent to it (any client of the
[Model Context Protocol](https://modelcontextprotocol.io) that starts servers over stdio; the
sections below show Claude Code, Claude Desktop, Codex, Cursor and VS Code) and ask in plain words: *"What is the
drag on this bracket at 30 m/s?"* The agent imports the part, sets up the case, checks it with
the best-practice advisor, runs it and reads the results, through the same commands as the
buttons in FluidCraft Studio. When Studio is open, you watch it happen in the window and can take
over at any point.

The agent does not have to know CFD best practice by heart. FluidCraft's advisor checks the setup
before the run, and the results after it, against published guidance (ITTC, ERCOFTAC, COST 732,
NASA's Turbulence Modeling Resource and others), says why each point matters and gives the fix as
a command. The rules are code in the repository, run on your computer, and give the same answer
every time. The agent's job is to ask the advisor before it runs and after, apply the fixes or ask
you, and explain the result in words you can check. The advisor does not replace your judgement:
it knows the rules it has, not your problem.

* [Connect an agent](#connect-an-agent)
* [Your first session](#your-first-session)
* [Prompts](#prompts)
* [Best practice: the advisor loop](#best-practice-the-advisor-loop)
* [What an agent can do](#what-an-agent-can-do)
* [Things to ask](#things-to-ask)
* [Privacy and safety](#privacy-and-safety)
* [Troubleshooting](#troubleshooting)

## Connect an agent

`fluidcraft-mcp` (`fluidcraft-mcp.exe` on Windows) sits next to the app in every FluidCraft
package. It speaks MCP on stdin and stdout, so a client starts it as a program; nothing listens on
the network. Use the full path to the program in the examples below, for instance
`C:\FluidCraft\fluidcraft-mcp.exe` if you unzipped the Windows package to `C:\FluidCraft`.

Inside the Linux AppImage the program is reachable only after
`./FluidCraft-*.AppImage --appimage-extract`, which makes `squashfs-root/usr/bin/fluidcraft-mcp`.
An agent on Linux is easier to set up from the tar.gz package, where `fluidcraft-mcp` sits next
to the app: prefer that one.

**Which clients we have tried.** The recorded session below was played by a script over the
headless server, not by any of the clients named here. We have not tested Claude Code, Claude
Desktop, Codex, Cursor or VS Code against FluidCraft: the configuration snippets follow each
client's documented way of starting an stdio MCP server. Any client that does follow the protocol
should work; if one does not, please open an issue.

### Claude Code

```sh
claude mcp add fluidcraft -- /path/to/fluidcraft-mcp
```

On Windows, in PowerShell or cmd: `claude mcp add fluidcraft -- C:\FluidCraft\fluidcraft-mcp.exe`. Then start
`claude` and ask. `/mcp` shows the server and its tools.

### Claude Desktop

Settings → Developer → Edit Config opens `claude_desktop_config.json`. Add FluidCraft and restart
Claude Desktop:

```json
{
  "mcpServers": {
    "fluidcraft": { "command": "C:\\FluidCraft\\fluidcraft-mcp.exe" }
  }
}
```

On macOS the command is the path to `fluidcraft-mcp` in the unpacked folder, for example
`/Applications/FluidCraft/fluidcraft-mcp`.

### Codex CLI

```sh
codex mcp add fluidcraft -- /path/to/fluidcraft-mcp
```

or in `~/.codex/config.toml`:

```toml
[mcp_servers.fluidcraft]
command = "/path/to/fluidcraft-mcp"
```

### Cursor

Settings → MCP → Add new MCP server, or `~/.cursor/mcp.json`:

```json
{
  "mcpServers": {
    "fluidcraft": { "command": "/path/to/fluidcraft-mcp" }
  }
}
```

### VS Code (agent mode)

`.vscode/mcp.json` in your workspace:

```json
{
  "servers": {
    "fluidcraft": { "type": "stdio", "command": "/path/to/fluidcraft-mcp" }
  }
}
```

### Other clients

Any client that starts MCP servers over stdio works the same way: the command is the path to
`fluidcraft-mcp`, with no arguments (or with the options in the table below). `fluidcraft-mcp
--version` prints the version.

### With Studio, or headless

| Start | What the agent drives |
|---|---|
| `fluidcraft-mcp` | the FluidCraft Studio window open on this computer (the newest, when there are several), else its own case without a window |
| `fluidcraft-mcp --headless` | always its own case, without a window (servers, scripts, a second agent beside you) |
| `fluidcraft-mcp --connect PORT` | the Studio listening on PORT (when several are open) |
| `fluidcraft-mcp --toolset core` | as above, with a short tool list (see [Clients with a tool limit](#clients-with-a-tool-limit-start-with---toolset-core)) |

With Studio open, every change the agent makes appears in the simulation tree as it happens,
each command shows in the Output panel (`agent: run.start`), and Undo takes back the agent's
steps as it takes back yours. Start Studio before the client, or restart the server in the
client after you open Studio.

## Your first session

Open FluidCraft Studio, then ask your agent something like this. The first needs no file of
yours:

> Run the bundled sphere example at Draft quality and tell me the drag coefficient.

or, with your own part:

> Import `bracket.stl` (it is in millimetres) and tell me its drag in air at 30 m/s. Check the
> setup with FluidCraft's advisor before you run it, and tell me how far I can trust the number.

A good session goes like this:

1. **Set up.** The agent imports the part (`geometry_import`: an STL, 3MF or STEP file), sets the
   speed and the fluid (`case_set`), and reads the case back (`case_get`): the Reynolds number, the
   Mach number, the grid size and the memory it will need.
2. **Check.** It asks the advisor (`advice_list`). The advisor answers with where the case
   stands on the validity ladder, the next step, and each piece of advice with its reason, its
   source and a fix as a command.
3. **Fix or ask.** The agent applies the fixes it agrees with and asks you about the rest. A
   deliberate deviation is accepted with a reason (`advice_accept`), which the case and its
   reports keep.
4. **Run.** It asks what the run will cost (`run_preflight`: the cells, the memory, the device and
   the time, at each fidelity) and picks one (`case_level`). It starts the run (`run_start`) and
   waits for it (`run_status {wait_s: 50, until_end: true}`, again while the run is still going).
   The run goes on in the background; you can watch it in Studio. While a finite-volume run makes
   its mesh, `meshing` in the status says how far that is.
5. **Read and judge.** The status of a finished run has its `answer`: the drag coefficient, the
   force, and a line that says whether they have settled. The agent reads the other reports
   (`report_get`, each with its `trend`: settled, swings or changing), looks at the drag plot and a
   section of the flow as pictures (`plot_render`, `scene_render`), and asks the advisor again:
   after a run it also checks the residuals, whether the forces have settled and, on walls, y⁺.
6. **Explain.** It tells you the result, where the case stands on the ladder, and what
   FluidCraft has and has not validated for this kind of flow ([VALIDATION.md](../VALIDATION.md)).
   An agent in a client such as Claude Desktop cannot read that file, so the server's instructions
   carry a short summary of it: what is validated, where FluidCraft is weak (turbulent flow round a
   part on the lattice is qualitative below Re 500 000: a sphere at Re 1000 on 16 cells per diameter
   gives C_D about 0.75 against 0.44) and what is not validated yet.

### A recorded session

This is a session with the headless server (`fluidcraft-mcp --headless`), shortened. A script
played the agent: it chose a coarse setup on purpose (12 cells across a 10 mm ball, 1.5
flow-throughs), and it sent the advisor's fix exactly as the advisor gave it. Every answer below
is FluidCraft's own output, cut to the lines that matter.

The part is the bundled `sphere.stl`: `examples/sphere/sphere.stl` inside the package folder
(give the agent its absolute path, as above; the server needs absolute paths).

```text
→ geometry_import {"path": "/path/to/FluidCraft/examples/sphere/sphere.stl", "unit": "cm"}
← part 10 x 10 x 10 mm; 5120 triangles
→ case_set {"speed": 0.15, "cells": 12, "flow_throughs": 1.5, "device": "cpu"}
← Re 102.7; grid 97 x 49 x 49 = 232 897 cells
→ advice_list
← Against best practice (2 open)
  next: 12 cells across the body is too coarse for forces: drag can be off by 5–10 %;
        fix it, or accept the deviation with a reason
  warning bp.mesh.lattice_resolution: at Re 100 a sphere is 5.8 % off at 12 cells and 2.9 %
        at 20, and 32 or more give numbers to use there; a higher Reynolds number needs more
        cells. Source: FluidCraft VALIDATION.md; Krüger et al., The Lattice Boltzmann Method
        (2017). Fix: case.level {"level": "standard"}
  warning bp.time.run_length: the run lasts 1.5 flow-throughs; the start-up transient needs
        about 2 to wash out before the forces mean anything. Source: ERCOFTAC BPG
  info bp.domain.blockage: the body blocks 6.2 % of the domain's cross-section (best
        practice: at most 3 %); expect drag a few per cent high. Source: COST Action 732
→ case_level {"level": "standard"}
← Standard: 32 cells across the part, 3 flow-throughs
→ advice_list
← Ready to run (0 open)
→ run_start
→ run_status {"wait_s": 50, "until_end": true}     (eleven times)
← finished, step 15420/15420, elapsed 548.2 s, CPU: 8 threads
→ report_get
← Drag coefficient: mean over the last quarter 1.177 (min 1.134, max 1.226)
→ advice_list
← Valid simulation
  next: for numbers to hand over, run a grid study (three grids, each about 1.4× finer)
        to get their numerical uncertainty
```

"Valid simulation" means the setup follows best practice, the run converged and its checks
passed. It does not mean the number is right: the textbook value (Schiller and Naumann) at this
Reynolds number is 1.078, and the run is 9 % above it. The advisor's blockage note points to one
reason, the tight default tunnel. The same coarse setup run on purpose gave 1.216 (13 % high),
and the advisor added that its drag was still drifting. For a number to hand over, the next
step is the one the advisor names: a grid study.

The session was recorded before two fixes it led to. The blockage note took the ball's bounding
box and now takes its disc, the area the drag coefficient divides by, so it says 4.9 %. And the
estimate before the run counted all 32 threads of the computer where the run used 8.

## Prompts

The server offers three prompts. Clients show them as commands; in Claude Code they are
`/mcp__fluidcraft__wind_tunnel` and so on.

| Prompt | Arguments | What the agent does |
|---|---|---|
| `wind_tunnel` | `part` (the absolute path to an STL, 3MF or STEP file), `speed` (optional, in m/s, a plain number such as `30`), `fluid` (optional: air or water) | sets up a wind-tunnel case for the part, checks it with the advisor, explains each choice and each piece of advice, runs coarse first, reads the forces and says how far the result can be trusted; without a speed it asks you |
| `check_case` | none | checks the open case (`case_check`) and asks the advisor, explains each piece of advice with its reason and source, and proposes the fixes as commands; it applies them only when you agree |
| `explain_results` | none | reads the reports and plots of the latest run, runs the advisor's run checks, and explains the results, where the case stands on the ladder and its limits |

In Claude Code the arguments follow the command, separated by spaces:
`/mcp__fluidcraft__wind_tunnel C:\parts\bracket.stl 30 air`.

## Best practice: the advisor loop

The advisor places every case on a ladder:

| Step | Meaning (the advisor's own words) |
|---|---|
| Cannot run | something must be fixed before the case can run |
| Against best practice | the case runs, but the result may not be trustworthy where it goes against best practice |
| Ready to run | the setup follows best practice; the run will show whether the result does too |
| Rough answer | the setup follows best practice, and its Draft run gave a rough answer on a coarse mesh (`stage` is `ready_to_run` still) |
| Valid simulation | the run converged and its checks pass: the result is a valid simulation of this setup |
| Verified | valid, and runs on three meshes give the numerical uncertainty of the results |

Three runs of the case that differ only in the mesh are enough for the last step, and Draft, Standard
and Final are such runs: `run_status` then says how far the mesh decides the answer (`mesh_study`),
after two of them already.

`advice_list` returns the step, the next thing to do, and every piece of advice: what the rule
checks, why it matters, the guideline it follows and, where there is one, the fix as a command
the agent can run. `advice_rules` lists every rule the advisor knows, with its source. Errors
cannot be accepted; a warning can, with `advice_accept` and a reason, and `advice_revoke` takes
that back. Only advice that is firing can be accepted, at the node it fires at (the node is
case-sensitive): a misspelt rule is answered with the closest rule ids, and a node that does not
match with the nodes where the advice fires now.

Two cases the ladder does not call ready. Where the lattice grid cannot resolve the Reynolds
number, the lattice switches a Smagorinsky large-eddy model on (`case_set` reports it as
`derived.les`), and `bp.mesh.lattice_under_resolved` says what its forces are worth. Below a Reynolds
number of 500 000 they are indicative only: in FluidCraft's validation a sphere at Re 1000 on 16
cells per diameter had a drag coefficient of 0.75 against about 0.44, so more cells (`case_level`)
make the grid nearer the flow but not yet a number to rely on. From there on the walls take the
friction of the law of the wall (`derived.wall_law`), and the forces are a first estimate: a
car-like body had its drag 10 % and its lift 43 % too low.

And the checks of a finished run (residuals, settled forces, wall y+) belong to the setup that made
it: new stopping criteria, more flow-throughs and `run_more` keep them, a change of the physics,
mesh, solver, reports or flow takes them away (`run_checked` is then false) and the next step says
that the case changed since the run and to run it again. A run you stop during its start-up is not
judged either: `run_checked` is false until `run_more` has taken it further. The start-up is the
first 300 iterations of a steady run, and the first flow-through (at least 100 time steps) of a run
in time. A force or moment about zero, such as the lift of a symmetric body, is judged for settling
against the largest force or moment of its kind in the case, not against its own mean.

The same advisor runs in Studio: the box above the simulation tree shows the next step and the
ladder, and the nodes the advice is about get a yellow or red dot in the tree. An agent and a
person see the same thing.

What the advisor does not do: it cannot make a model valid for a flow it has not been validated
for, and it does not replace a grid study or engineering judgement. FluidCraft is alpha software;
do not base safety, design-approval or certification decisions on its results.

## What an agent can do

Every tool is a command of the shared command layer (crate `fluidcraft-api`), the same commands
Studio's buttons and menus run, so an agent can do what a person can do in the app:

* **Set up:** import parts (STL, 3MF, STEP), [buildings from map data](parts.md#buildings-from-map-data), the
  [ready-made starts](user-guide.md#ready-made-starts) (`template_list`, `template_apply`: a wind tunnel, the flow inside a part, the
  wind on a building, the cooling of a hot part), the simulation tree (regions,
  boundaries, physics, meshes, solvers, stopping criteria, reports, plots, scenes), parameters
  and expressions, units.
* **Mesh and run:** plan and generate meshes, start, step, continue and stop runs, queue jobs to
  run while you are away, parameter studies (`study_inputs` lists what can vary, `study_plan`, `study_start`,
  `study_report`), the [wind comfort round buildings](models/wind-comfort.md) with the wind from every
  direction (`wind_comfort_prepare`, `wind_comfort_start`, `wind_comfort_results`).
* **Check:** the advisor (`advice_list`, `advice_rules`), the case check, undo, redo and the
  history of every change, a journal of every command that can be saved and run again.
* **Compare:** what was changed from one run to the next, and what the answer was then (`results_list`, `run_status`),
  the value of any report in every run (`results_list` with `reports`, also of one added after the runs),
  and back to the set-up of an earlier run (`version_restore` with `run 3`).
* **Read results:** report values and their history, plots and scenes as pictures (the agent
  can look at them), probes along lines and on surfaces, HTML reports.
* **Export:** CSV, VTK for ParaView, EnSight, OpenFOAM meshes, animations, and photo-realistic
  renders in Blender.

The [user guide](user-guide.md#ai-agents-mcp) has the full table of tools, and
`fluidcraft-mcp --tools` prints every tool with its full JSON Schema.

The advisor's fixes name a command by its id, with a dot (`case.level`), and its tool is the same
name with an underscore (`case_level`). The server takes either. A name that is no tool gets an
error that names the tools it is close to (`case_levl`: did you mean `case_level`?), and a
parameter error (a value of the wrong shape, a missing or unknown field; also in a step of
`case_batch`) ends with where the full schema is: `see tool_schema {tool: "case_set"} for the
full schema`. A field that a tool does not have is not left out in silence: nothing is done, and
the error says where the field stands, also inside an object, and which one it may have meant
(``unknown field `no_prism_layer` in `mesh.controls` (did you mean `no_prism_layers`?)``). An
object that the case does not have is told in the same way, with the one it may have meant or those
there are (`no report named "drag force"; did you mean "Drag force"?`). A nested object or array that
an agent sends as a string of JSON, also in the steps of a batch, is taken as the object or array it
spells; a string where a string is valid stays a string.

### Paths and the working folder

A relative path is taken from the server's working folder, which the client chooses (Claude
Desktop on macOS often starts servers in `/`), and, once the case has a file (after `case_open`
or `case_save`), from the folder of that file. The default results folder, `out`, is relative
too. The headless server therefore checks at start-up that its folder takes files, and if not,
moves to `FluidCraft` in your home folder (`HOME`, or `USERPROFILE` on Windows), which it makes,
and says so on stderr. `session_info` reports the `working_folder`, and the instructions tell the
agent to give absolute paths to `geometry_import`, `geometry_import_buildings`, `case_open`, `case_save` and `case_set {out}`.
With Studio, relative paths start where Studio does.

### How big the tool list is

There are more than 300 tools. Their full JSON Schemas come to over a million characters (more
than 250 000 tokens), because every tool's schema repeats the definitions of the objects it takes. A client that
puts every tool in the model's context at the start of a conversation could not fit that. So
`tools/list` sends compact schemas, a little under 300 000 characters (roughly 70 000 tokens or
more, and growing with each release): every
parameter keeps its name, type, description and default, and a big nested object (a physics, a
boundary, a report) is shown as an object whose description ends with
`Full schema: tool_schema {tool: "physics_add"}`. The agent calls `tool_schema` for that one tool
before it fills the object in; the server's instructions tell it to.

Claude Code can hold MCP tools back and load each one when it is needed, so the size matters less there. Start the server
with `--full-schemas` if your client and model have room for the full list and you would rather
the agent never had to ask.

### Clients with a tool limit: start with --toolset core

Some clients cap the number of tools or degrade long before 300 of them (the limits differ by
client and change; we have not measured them). For those, start the server with `--toolset core`:

```json
{
  "mcpServers": {
    "fluidcraft": { "command": "/path/to/fluidcraft-mcp", "args": ["--toolset", "core"] }
  }
}
```

(Claude Code: `claude mcp add fluidcraft -- /path/to/fluidcraft-mcp --toolset core`.) The list is
then about 35 tools for the whole basic loop: session info, case new, open, save, get, set and
level, geometry import, the advisor, run start, status and stop, reports, plots, scenes, exports
and `tool_schema`. Every other command is one tool away: `command_call {command, params}` calls
any command by name, `command_search {query}` finds commands by a word, and `tool_schema {tool}`
gives the input schema to fill in. The server's instructions tell the agent so. The default
stays the full list. `--toolset core` goes with `--headless` and `--connect PORT`.

## Things to ask

* "Import `bracket.stl` in millimetres and find its drag at 30 m/s in air. Check the setup with
  the advisor first."
* "Why does the advisor say this case goes against best practice? Fix what you can and ask me
  about the rest."
* "Run the sphere example again on a finer grid and tell me how much the drag coefficient
  changes."
* "Make a parameter study of the wing from 0 to 10 degrees angle of attack and plot the lift
  against the angle."
* "Show the vortices behind the part, coloured by velocity, and save a picture."
* "Export the pressure on the hull for ParaView."
* "Queue the fine grid as a job for tonight." And the next day: "How did last night's job go?"

## Privacy and safety

* **Local.** FluidCraft runs on your computer and sends nothing anywhere (Studio only asks GitHub at start whether a newer version is out; Settings can switch that off). Your agent's model sees
  what the tools return (settings, numbers, pictures of the flow), and that goes to your model
  provider under its terms. Use a local model, or keep confidential geometry out of the session,
  if that matters to you.
* **The Studio link.** Studio's control channel listens on 127.0.0.1 only, and a client must
  send a token that Studio writes to a file only your user can read. `FLUIDCRAFT_CONTROL=off`
  keeps it closed. See the [user guide](user-guide.md#ai-agents-mcp) for the details.
* **Changes you can take back.** Every change an agent makes is a step you can undo. The Journal
  tab lists every command of the session, and the Output panel marks the agent's
  (`agent: case.set`).

## Troubleshooting

| Problem | What to do |
|---|---|
| The client cannot start the server | Give the full path to `fluidcraft-mcp`. On Windows, unblock the file if SmartScreen stopped it (*More info*, then *Run anyway*); version 0.10.0 is not signed, so with Smart App Control on it may not start at all. On macOS, allow it once under System Settings → Privacy & Security. |
| The agent works headless while Studio is open | Studio was opened after the server started: restart the server in the client (Claude Code: `/mcp`), or start the server with `--connect PORT` (Studio's Output panel shows the port). |
| "Is FluidCraft Studio still open?" | Studio was closed during the session. Open it again and restart the server, or start it with `--headless`. |
| The client says the tool list is too large, or the model's context fills up quickly | Check that the server runs without `--full-schemas`: the compact list is about 70 000 tokens, or start with `--toolset core` (about 35 tools). With a small context window, turn off the other MCP servers you do not need for the session. |
| A long run makes the tool call time out | Runs go on in the background; ask the agent to call `run_status` again. For runs of hours, use jobs (`job_submit`). |
| "Permission denied" at the first run, or `case_save` puts the file somewhere unexpected | The client started the server in a folder that cannot be written to or that you did not expect. Look at `working_folder` in `session_info` (headless only; the headless server moves to `FluidCraft` in your home folder when its own folder takes no files) and ask the agent for absolute paths. |
