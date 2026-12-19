<a href="README.md"><img src="site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Security policy

## Supported versions

FluidCraft is in alpha. Security fixes go into the latest release only.

## Reporting a vulnerability

Please do **not** open a public issue for a security problem. Report it privately instead:

* on GitHub: the repository's **Security** tab → **Report a vulnerability**, or
* by e-mail to contact@fluidcraft.io with "security" in the subject.

Describe the problem, the version, and how to reproduce it. You will get an answer within a
week. Once a fix is released, you will be credited in the release notes unless you prefer not to be.

## Areas of interest

* **Studio's control channel.** Studio listens on 127.0.0.1 (ports 27979–27994) so that
  `fluidcraft-mcp` and scripts can drive it. A client must present a 256-bit token stored in a file
  that only the same user can read. Anything that lets another user or a remote machine use this
  channel is a vulnerability.
* **Case files and meshes.** FluidCraft opens case files (`*.fluidcraft.toml`), STL, IGES, Gmsh
  and OpenFOAM meshes. A crafted file that makes FluidCraft write outside the case's folders, or run
  a program, is a vulnerability. A file that only makes a run fail or use much memory is a normal bug.
* **External programs.** FluidCraft can start Blender and the SolidCraft command-line tool when
  the user asks for it. Anything that makes it start other programs is a vulnerability.
