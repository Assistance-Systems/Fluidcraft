FluidCraft @VERSION@ for Windows (x64)   (built from @COMMIT@, @DATE@)
=====================================================================

Start the program:   double-click fluidcraft-studio.exe

New case:            File -> New case... (Ctrl+N), pick a template and fill in the form.
Try an example:      File -> Open case... and pick examples\sphere\sphere.fluidcraft.toml
                     (or drop an STL file on the window). Press Run.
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

Windows may show "Windows protected your PC" because the program is not signed yet.
Choose "More info" -> "Run anyway".
On Windows 11 with Smart App Control turned on, Windows can block programs that are not
signed, and Smart App Control has no "Run anyway" choice. The unsigned alpha may not start
there until the builds are code-signed.
