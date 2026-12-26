<a href="../README.md"><img src="../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# How FluidCraft compares

This page sets FluidCraft beside four CFD programs many engineers know: OpenFOAM, SimScale,
Ansys Fluent and Simcenter STAR-CCM+. It is meant to help you decide whether FluidCraft is worth
a try for your problem, not to rank the programs.

**Short version.** FluidCraft is an alpha (work started on 27 November 2026). The established programs have decades of
industrial use, far more physics that has been validated, scale to large clusters, and come with
support you can call. Several now also connect to AI agents over MCP. FluidCraft is free and open
source; its MCP server comes with a rule-based advisor whose rules are open and cite their
sources; and every validation case is in the repository for anyone to rerun from source,
including the ones that miss.

**How this table was made.** From the vendors' own public pages, release notes and
documentation, read on 9 and 10 December 2026 (the [sources](#sources) are listed below, by
product; FluidCraft's own cells describe version 0.13.0 and come from this repository). Much
vendor documentation sits behind a login, so a cell describes what is documented publicly, not
everything a program can do. Prices are not given because none of the commercial vendors publish
them. If a cell is wrong or out of date, please
[open an issue](https://github.com/Assistance-Systems/fluidcraft/issues) with a source and it will be
corrected.

Names are trademarks of their owners. FluidCraft is not affiliated with, endorsed by or sponsored
by any of these vendors.

## The table

| | FluidCraft 0.13 | OpenFOAM | SimScale | Ansys Fluent 2026 R1 | Simcenter STAR-CCM+ 2612 |
|---|---|---|---|---|---|
| **Licence and cost** | Free, AGPL-3.0-or-later; commercial licence on request | Free, GPL; paid support and training available | Cloud service; free Community plan (up to 2,000 core hours, 10 simulations, public projects only); paid plans priced on request | Commercial, priced on request; free 30-day trial and free student version | Commercial, priced on request; several licence models (sessions, hours, tokens) |
| **Source code** | Open (Rust) | Open (C++) | Closed; Python and C# SDKs are open source | Closed; PyFluent and PyFluent-MCP are open source | Closed |
| **How you use it** | Desktop app (FluidCraft Studio), command line, AI agents | Command line and text dictionaries; no official GUI, several third-party ones (FreeCAD CfdOF, SimFlow, HELYX-OS) | Web browser | Desktop app, journals, Python (PyFluent); a web interface for monitoring and light setup | Desktop app (client-server), batch; Simcenter X as a cloud service |
| **Operating systems** | Windows (main platform); Linux and macOS, less tested (macOS untested) | Linux; Windows through WSL, Docker or cross-compiled binaries (openfoam.com); macOS through Docker, a virtual machine or a source build | Any, in a browser | Windows and Linux; macOS is not in the supported-platform list | Windows and Linux; macOS is not in the supported-platform list |
| **GPU** | Lattice Boltzmann on Vulkan, Metal or DirectX 12. The packages also run eligible finite-volume cases, pressure-based and density-based, on GPUs with 64-bit shader floats. Other cases run on the CPU. | openfoam.com v2606: first GPU offload (field algebra and linear solvers), on a separate development branch, intended for v2612; mature GPU paths are third-party libraries | GPU for the lattice Boltzmann and SPH solvers, on paid plans | Native multi-GPU solver (CFD Enterprise or HPC Ultimate licence), including VOF, LES and combustion | GPU-native solver, including VOF, multiphase, species and Lagrangian spray; NVIDIA and AMD |
| **Lattice Boltzmann** | Yes: TRT and cumulant collision, local refinement, smoke, gases and heat | No | Yes (Pacefish-based), on paid plans | No | Not in STAR-CCM+; Simcenter Ultrafluid, a GPU lattice Boltzmann code, is a separate Siemens product |
| **Finite-volume RANS** | Yes: k-ω SST, Spalart–Allmaras, realizable k-ε, Wilcox k-ω, γ transition; partly validated | Yes, many models | Yes (OpenFOAM-based and Simerics-based analysis types) | Yes, many models | Yes, many models |
| **Free surface (VOF)** | Yes; validated on a dam break and a wedge entry, drop tests over-predict the peak force | Yes | Yes, on paid plans | Yes (CFD Premium and up) | Yes |
| **Compressible and supersonic** | Pressure-based solver: ideal gas up to about Mach 0.8, laminar or k-ω SST, partly validated. Density-based solver: steady or transient, inviscid, laminar or k-ω SST (wall-resolved); shock relations exact, turbulent supersonic flat plates validated, bow shock partly validated. With a turbulence model, heat and friction at much hotter or colder walls are wrong in 0.13.0 | Yes | Yes, including supersonic validation cases | Yes, up to hypersonic | Yes, all speed regimes |
| **Moving bodies (6-DOF, overset)** | In development, not validated | 6-DOF yes; overset in openfoam.com | Not found in the public documentation (6-DOF appears in example projects) | Yes (CFD Premium and up) | Yes (DFBI and overset) |
| **Scripting and API** | Command line (lattice Boltzmann cases), text case files, and the command layer over MCP or a local control channel; no Python package yet | C++, dictionaries and utilities; community Python bindings listed in v2606 | REST API, Python and C# SDKs | PyFluent (Python), journals, user-defined functions | Java macros and API |
| **AI agents (MCP)** | MCP server in every package: more than 300 tools, drives the open Studio window or runs headless, local only; the agent works with the advisor | No official MCP server found; several community ones | Official MCP server on every plan; a built-in agent (uses AI credits) | PyFluent-MCP, open source, published by Ansys, alpha; Engineering Copilot, a help assistant (needs an AnsysGPT AI+ licence) | Native MCP servers announced in 2612 (Siemens, 2 December 2026); agents analyse, summarise and edit the simulation |
| **Setup checks** | Rule-based advisor: more than 260 open rules, each with its reason and source; places each case on a ladder from *Cannot run* to *Verified* before and after the run; fixes as commands | `checkMesh`, a y⁺ function object, a dry run (openfoam.com) | The agent checks setups for problems; mesh quality in post-processing | Case Check: recommendations per tab, applied automatically or by hand | Mesh diagnostics and validity checks; the 2612 agents advise on the setup |
| **Public validation** | 247 cases in the repository, rerun from source with `cargo xtask validate` (6 also as runs in the Windows package). Of those, 78 are verified, 23 validated, 39 partial and 107 awaiting validation. | Tutorials ship and run; no central public validation suite found | About 100 validation cases in the documentation, each with a public project you can copy (sign-in needed) | Verification manual in the public help (78 Fluent and CFX cases, plus 10 GPU cases); the case files need the customer portal | Verification suite for customers; a declaration of conformity (ISO 9001 quality system, NQA-1) for 2602 |
| **Scale** | One computer: one GPU, or the CPU cores of one machine; no cluster (MPI) runs | MPI on clusters | Up to 192 cores per run on paid plans; multi-GPU lattice Boltzmann | CPU clusters and multi-GPU | CPU clusters and multi-GPU |
| **Track record and support** | Alpha, started 27 November 2026, written by AI agents; GitHub issues | Since 2004; large academic and industrial user base; paid support from OpenCFD, maintenance plans from the Foundation | Since 2013; SOC 2 Type II | Since the early 1980s; enterprise support and training | Since 2004; enterprise support and training |

## Where FluidCraft is behind

* **Validated physics.** Laminar flow, natural convection, turbulent heat transfer on plates and
  in channels, the dam break and the wedge entry are validated. The RANS models match NASA's flat
  plate but miss parts of separated, transitional and buoyant flows; turbulent lattice
  Boltzmann has the friction between walls and the drag of a car-like body, not its lift; ship
  resistance and moving bodies are not validated yet. Many models are built but
  have not been run against their reference cases. [VALIDATION.md](../VALIDATION.md) has every
  case and every miss.
* **Scale.** Runs use the CPU cores or one GPU of a single computer.
* **Track record.** Nobody has used FluidCraft for real projects yet. Do not base safety,
  design-approval or certification decisions on its results.
* **Support.** There is no support line, only GitHub issues.

## What FluidCraft adds

* **Free and open, on the desktop.** No licence server, no cloud account, no per-core cost.
  Windows first; Linux and macOS are less tested.
* **Open rules for the agent to follow.** The MCP server is in every package and uses the same
  commands as the app's buttons. The advisor's rules are in the repository: each gives the agent
  its reason, its source and a fix as a command, so you can check what the agent relied on. See
  [AI agents](ai-agents.md).
* **Validation you can rerun.** Every case, its reference data and its tolerances are in the
  repository, and `cargo xtask validate` reruns them from source (the published numbers need the
  full tier, which takes hours). The cases that miss are listed with how much they miss by.
* **Lattice Boltzmann on the desktop GPU.** External aerodynamics without a meshing step, through
  Vulkan, Metal or DirectX 12 rather than one vendor's toolkit (so far measured on NVIDIA).

## Notes

* **OpenFOAM** has two distributions: openfoam.com (OpenCFD, part of Keysight; v2606, June 2026)
  and openfoam.org (the OpenFOAM Foundation, developed by CFD Direct; version 14, July 2026). They
  differ in release cadence, solver layout and packaging, and case files are not always portable
  between them. The GPU offload and the community Python bindings are in openfoam.com.
* **SimScale** runs several solvers: some analysis types are based on OpenFOAM, the multi-purpose
  type on Simerics-MP and the lattice Boltzmann type on Pacefish.
* **COMSOL Multiphysics** is not in the table, but version 2027 also comes with an MCP server.
* **Ansys** is now part of Synopsys. 2026 R1 is the latest Fluent release on Ansys's pages as of
  10 December 2026.

## Sources

Read on 9 and 10 December 2026.

* OpenFOAM: [openfoam.com](https://www.openfoam.com/),
  [v2606 release notes](https://www.openfoam.com/news/main-news/openfoam-v2606),
  [v2606 GPU offloading](https://www.openfoam.com/node/684),
  [openfoam.org downloads](https://openfoam.org/download/),
  [OpenFOAM 14](https://openfoam.org/release/14/).
* SimScale: [pricing](https://www.simscale.com/product/pricing/),
  [collaboration (public projects)](https://www.simscale.com/docs/platform/collaboration/),
  [MCP server](https://www.simscale.com/technology/mcp/),
  [Autumn 2026 update](https://www.simscale.com/blog/whats-new-simscale-autumn-2026/),
  [analysis types](https://www.simscale.com/docs/analysis-types/),
  [lattice Boltzmann](https://www.simscale.com/docs/analysis-types/incompressible-lbm/),
  [validation cases](https://www.simscale.com/docs/validation-cases/),
  [API](https://www.simscale.com/product/api/),
  [security](https://www.simscale.com/product/security/).
* Ansys Fluent: [product page](https://ansys.synopsys.com/products/fluids/ansys-fluent),
  [2026 R1 capabilities by licence](https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/flu_ug/flu_gs_sec_gs_capabilities.html),
  [what's new in 2026 R1](https://ansys.synopsys.com/blog/whats-new-across-ansys-fluids-2026-r1),
  [platform support](https://ansys.synopsys.com/it-solutions/platform-support),
  [Case Check](https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/flu_ug/flu_ug_sec_solve_check.html),
  [verification manual](https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/fbu_vm/vmflintrochp.html),
  [Engineering Copilot requirements](https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/copilot_ug/copilot_ug_requirements.html),
  [PyFluent](https://pypi.org/project/ansys-fluent-core/),
  [PyFluent-MCP](https://pypi.org/project/ansys-fluent-mcp/).
* Simcenter STAR-CCM+: [product page](https://www.siemens.com/en-gb/products/simcenter/fluids-thermal-simulation/star-ccm/),
  [what's new in 2612](https://blogs.sw.siemens.com/simcenter/whats-new-simcenter-star-ccm-2612/),
  [2602](https://blogs.sw.siemens.com/simcenter/simcenter-star-ccm-2602-released/) and
  [2606](https://blogs.sw.siemens.com/simcenter/simcenter-star-ccm-2606-released/) release posts,
  [CFD on GPU](https://blogs.sw.siemens.com/simcenter/cfd-on-gpu-a-seamless-disruption/),
  [Simcenter Ultrafluid 2026.1](https://blogs.sw.siemens.com/simcenter/simcenter-ultrafluid-2026-1-released/),
  [declaration of conformity](https://assets.new.siemens.com/siemens/assets/api/uuid:209be5d0-0023-48d9-b3c7-c7a59bee2c6b/quality-management-simcenterstarccmplus-siemensindustryswnv-multisite-en.pdf).
* COMSOL: [version 2027, COMSOL Desktop](https://www.comsol.com/release/v2027/comsol-desktop).
