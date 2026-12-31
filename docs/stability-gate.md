<a href="../README.md"><img src="../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# The stability gate

A fixed set of typical shapes and meshes that is run before every release. It asks one question:
does the finite-volume solver stay stable on what people actually run? It does not ask whether the
answer is accurate (that is [VALIDATION.md](../VALIDATION.md)).

It exists because 0.14.0 went out with a failure that the test suite missed. A car run with prism
layers broke down at step 55 to 90, where the same run on 0.13.x stayed stable. Our tests ran 50 to
60 steps and looked fine. **Every case here runs at least 150 steps** (`--steps` is raised to 150
if you give less).

## Running it

```sh
cargo run --release -p fluidcraft-api --example stability_gate -- --list
cargo run --release -p fluidcraft-api --example stability_gate -- --tier quick      # about 10 min on 4 cores
cargo run --release -p fluidcraft-api --example stability_gate -- --tier standard   # quick + medium meshes
cargo run --release -p fluidcraft-api --example stability_gate -- --only car-layers-coarse --steps 400
```

Each case builds its own geometry in code (no data files), meshes it with the automated mesher,
runs the solver through the same commands that Studio and the agents use, and prints one line.
The exit code is 1 when a case that is not a known failure fails. The files go to `--out`
(default: the temp folder): `gate.md` (the table), and per case `body.stl`, `cd.csv` (drag
coefficient per step) and the run's own folder.

`GATE_MESHER=trimmed|tet|polyhedral|advancing_layers` runs the same cases on another mesher than the default.

Your own geometry, for example a DrivAer or a customer's car, with a known failure marked:

```sh
stability_gate --stl drivaer_across.stl --name drivaer-across --road --speed 30 --area 2.2 \
  --base 0.5 --surface 0.0625 --steps 300 --known "crushed prism stacks at the roof edge"
```

## What counts as a failure

A case fails when

- the run ends with an error (the message is printed; a mesh the mesher refuses is a failure),
- the drag is not a number at some step,
- the drag coefficient leaves the case's band after step 40 (the bands are wide: they catch a
  break-down, not a 5 % error), or
- the drag is still moving at the end (the mean of the last fifth against the fifth before).

A steady run that stops early because it has converged counts as finished.

**Known failures.** A case with a `known` text is expected to fail. It prints `KNOWN` with the text
and does not fail the gate. If it passes, it prints `FIXED`: remove the `known` text so the case
guards the fix from then on.

## The cases

Shapes: sphere (Re 1e6 with k-ω SST, with and without prism layers, and laminar Re 100), cube
(sharp edges), thin plate across the flow, a finite cylinder, a NACA 0012 wing (sharp and blunt trailing edge), and a lofted
car-like body on a moving road, each with and without prism layers where that matters. `quick`
meshes have 40 000 to 330 000 cells; `standard` adds the medium and fine meshes people run.

## Before a release

1. `--tier standard` on a clean checkout of the commit that is to be released, in the cloud or on
   any machine with 16 GB of memory. Do not run two at once.
2. Every line is `PASS`, `KNOWN` or `FIXED`. A `FAIL` stops the release until it is fixed or
   (with a reason, in the case list) marked known and named in the release notes.
3. Paste `gate.md` into the release pull request.

Add a case whenever a break-down is found in the field: a shape that failed becomes a case, marked
`known` until it is fixed. When the mesher, the layers or the solver's numerics change, run the
gate before merging, not only before the release.

## Known failures today

- `wing-layers-medium` (NACA 0012, 325 000 cells, prism layers): the flow diverges at step 30 with 5
  or 8 layers. The same wing on a coarse mesh (`wing-layers`, 113 000 cells) is stable. Found by
  the first run of the gate; not the 3-face-cell regression of 0.14.0, since it fails with that fix.
- The generic 1.3 M-cell car and the DrivAer variants (`--stl`) break down at step 55 to 90 on old
  code too (crushed prism stacks); they are not built into the gate because their geometry is not
  in the repository.
