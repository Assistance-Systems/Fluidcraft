FluidCraft @VERSION@ for Windows (x64)   (built from @COMMIT@, @DATE@)
=====================================================================

Start the program:   double-click fluidcraft-studio.exe

New case:            File -> New case... (Ctrl+N), pick a template and fill in the form.
Try an example:      on the start page, click a card under "Try an example" (a ball in the
                     wind, a wing, water through a pipe bend, a house behind trees, a chip
                     with a heat sink, Santa), then press Run: a few minutes on an ordinary
                     PC. The ball and the wing open at Draft quality; raise Fidelity for a
                     finer picture.
                     (File -> Open case... or dropping an STL file on the window also works.)
Look at the fields:  right-click Scenes -> New scene -> Field scene, and pick for example Scalar.
Finite volume:       Solvers -> Flow solver: pick Finite volume RANS, a turbulence model and a
                     wall treatment.

What is where
-------------
  fluidcraft-studio.exe     the program
  fluidcraft.exe            command line (run fluidcraft.exe --help for help)
  fluidcraft-mcp.exe        lets an AI agent set up and run cases:
                            claude mcp add fluidcraft -- "C:\path\to\fluidcraft-mcp.exe"
  WHATS_NEW.txt             what is new in this version
  THIRD_PARTY_LICENSES.txt  licences of the open-source components in the programs
  examples\                 example cases: open them in Studio, or double-click a .bat
  examples\reference-cases\ published benchmarks (KCS hull, wedge drops, dam break, ...):
                            double-click a .bat and compare with the folder's README.txt
  validation\               validation you run yourself: one folder per benchmark case.
                            Double-click the .bat file and compare with the reference
                            (Documentation.html in the folder).
  tests\                    automatic tests: Quick test (pass / fail) and GPU benchmark
                            (the speed in MLUPS)
  documentation\            user guide and validation documentation: open index.html

FluidCraft is alpha software. Do not base safety, design-approval or certification decisions
on its results. The validation pages (documentation\validation\index.html) say what is
validated and what is not yet.

The programs are signed by ASSISTANCE SYSTEMS AS (right-click a program, choose Properties,
then Digital Signatures). Windows may still show "Windows protected your PC" about a program
that few people have downloaded yet: choose "More info" -> "Run anyway".
On Windows 11 with Smart App Control turned on, Windows blocks programs that are not signed,
and Smart App Control has no "Run anyway" choice. Signed programs are meant to start there;
if one does not, please tell us (an issue on GitHub, or Help -> Report a problem in Studio).
