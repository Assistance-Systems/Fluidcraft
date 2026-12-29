<a href="../README.md"><img src="../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Frequently asked questions

I am Thomas Bjørnson Larsen, the engineer behind FluidCraft. These are the questions I expect, and
I answer them as plainly as I can. If yours is not here, ask it in
[GitHub Discussions](https://github.com/Assistance-Systems/Fluidcraft/discussions).

## An AI wrote this. Why should I trust it?

You should not, and I do not expect you to. AI agents wrote the code, I directed them, and most of
it has not been read line by line by a human. What I ask is that you test it yourself. Every
validation case, its reference data and its tolerances are in the repository, and the cases that
miss are published with how much they miss by. `cargo xtask validate` reruns them from source; the
status of each case is in [VALIDATION.md](../VALIDATION.md). Do not base safety, design-approval or
certification decisions on FluidCraft results.

## Why not contribute to OpenFOAM or SU2 instead?

My goal was never a better solver core. It was an interface that a normal engineer can understand.
In my experience OpenFOAM has always been very hard to use. I have not followed where it stands
today, so that may have changed. FluidCraft is an attempt to wrap capable CFD in a program that
explains itself: it says what each setting means, checks your setup against published guidance,
and tells you what to do next. OpenFOAM and SU2 are capable, and they are what I would compare
against; see [the comparison](comparison.md).

On speed and accuracy I did compare: on three classic 2D cases the answers are about the same, and on
one core FluidCraft is 1.05 to 1.8 times slower than OpenFOAM, which also scales better over several
processes. See [the benchmark](openfoam-benchmark.md).

## Did the AI copy GPL code?

The agents were instructed not to read or use the source code of OpenFOAM or any other CFD code,
and to work from papers, theory guides and public reference data. The rule is written down in
[CONTRIBUTING.md](../CONTRIBUTING.md):

> Do not copy, paraphrase or translate source code from OpenFOAM or any other CFD code, not even
> short excerpts, and do not read such code while writing the matching part of FluidCraft.
> Work from papers, textbooks and public documents, and cite them in the pull request's
> "Sources" section and in the code where a formula comes from.

The pull request template asks for the sources used: "Papers and public documents used. Never the
source code of OpenFOAM or other CFD codes." I cannot prove what a language model saw in its
training. If you find code that looks derived from another program, please open an issue and it
will be rewritten.

## What is the licence?

FluidCraft is free software under the GNU Affero General Public License, version 3 or later
([LICENSE](../LICENSE)). If you distribute it, or offer it to others over a network, you share
your changes under the same licence. If the AGPL does not fit your use, for example to embed
FluidCraft in a closed-source product, a commercial licence is available on request:
contact@fluidcraft.io. Contributors agree to the [Contributor Licence Agreement](../CLA.md), which
is what makes both possible. This is a summary, not legal advice. Questions are welcome.

## Does it run on Linux, on a Mac, or without a GPU? How many cells fit in 8 or 16 GB?

Yes to all three. There are packages for Windows, Linux (AppImage and tar.gz) and macOS (Apple
silicon and Intel), on the [latest release page](https://github.com/Assistance-Systems/Fluidcraft/releases/latest).
Windows is the main platform; Linux is less tested and macOS is untested, so feedback is wanted.
Without a GPU, FluidCraft runs on the CPU. The packages support GPU runs for lattice Boltzmann
and for eligible pressure-based finite-volume cases. Finite-volume GPU runs require 64-bit
shader floats. Cases the GPU cannot run fall back to the CPU and report why.

For the lattice Boltzmann solver, Studio's memory estimate is 160 bytes per cell (TRT collision,
single precision) or 224 bytes (cumulant collision). By that estimate alone, about 50 million
cells fit in 8 GB and about 100 million in 16 GB (about 35 and 70 million with cumulant collision).
These are approximate: the system and the display need memory too, and the driver limits the size
of one buffer, which typically caps a grid at a few tens of millions of cells. Studio's *Before
you run* window says whether your grid fits. For the finite-volume solver Studio estimates 5 kB
per cell, so about 1.5 million cells in 8 GB. That is measured on the CPU only, on meshes of
42 000 to 73 000 cells (4.2 to 4.9 kB per cell with k-ω SST and the γ transition model); large
meshes and graphics cards are not measured systematically yet.

## Do I need an AI subscription? Does anything leave my machine?

No. Studio and the command line work on their own. The MCP server lets an agent you already have
(Claude, Codex, Cursor and others) drive FluidCraft; see [AI agents](ai-agents.md). FluidCraft
itself runs on your computer and sends nothing anywhere, with one exception: at start, Studio asks
GitHub for the latest release so it can tell you a newer version is out (nothing about you or your
cases is sent, and you can switch it off in Settings > Appearance). If you use an agent, its model sees what
the tools return (settings, numbers, pictures of the flow), and that goes to your model provider
under its terms. *Help > Report a problem* builds a report that you read, and send yourself if you
choose: FluidCraft sends nothing on its own.

## How does it compare with FluidX3D or other GPU lattice Boltzmann codes?

I have not benchmarked FluidCraft against them, and I make no claim. If you want to compare, run
the bundled GPU benchmark (`tests\GPU-benchmark.bat` in the Windows package, or
`cargo run --release --features gpu --example bench_gpu` from source) and post your numbers and
your graphics card in [Discussions](https://github.com/Assistance-Systems/Fluidcraft/discussions).

## One maintainer, a few weeks old: will this exist in a year?

I cannot promise. FluidCraft is an alpha written by one engineer, started on 27 November 2026. The
code is under the AGPL, so it stays available whatever happens to me or to the project. Whether it
grows depends on whether people find it useful, so tell me what works and what does not.
