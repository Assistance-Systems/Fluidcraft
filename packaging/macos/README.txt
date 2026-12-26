FluidCraft @VERSION@ for macOS
==============================

These macOS packages are untested: nobody has run them on a Mac yet. They are built the same
way as the Windows and Linux packages, but if something does not work, we want to hear about it.
Please open an issue at https://github.com/Assistance-Systems/Fluidcraft (or use
Help -> Report a problem in Studio).

Start the program
-----------------
1. Unpack the tar.gz (double-click it in Finder). Use the package for your Mac: arm64 is Apple
   silicon (M1 and later), x64 is an Intel Mac.
2. Open "FluidCraft Studio.app". The app is not notarised by Apple yet, so macOS stops it the
   first time:
     * Right-click (or Control-click) the app and choose Open, then Open again; or
     * try to open it once, then go to System Settings -> Privacy & Security, scroll down to
       the message about FluidCraft Studio and click "Open Anyway".
   If macOS still refuses, remove the quarantine mark in Terminal:
       xattr -dr com.apple.quarantine "/path/to/FluidCraft Studio.app"
   and do the same for the programs next to it:
       xattr -dr com.apple.quarantine /path/to/the/unpacked/folder
   Move the unpacked folder out of Downloads first if you like (for example into Applications).
   Keep "FluidCraft Studio.app" and the examples folder in the same folder: Studio looks for
   the examples next to the app.

Try an example
--------------
Studio's start page shows "Try an example": click a card (a ball in the wind, a wing, water
through a pipe bend, a house behind trees, a chip with a heat sink, Santa at Mach 3.5), then
press Run: a few minutes on an ordinary computer. The ball and the wing open at Draft quality;
raise Fidelity for a finer picture. Studio opens a copy in Documents/FluidCraft examples, so
your changes are kept. The example cases are in the examples/ folder beside the app.

What is where
-------------
  FluidCraft Studio.app   the program with the windows
  fluidcraft              command line: in Terminal, run ./fluidcraft --help in this folder
  fluidcraft-mcp          lets an AI agent set up and run cases, for example
                              claude mcp add fluidcraft -- "/full/path/to/fluidcraft-mcp"
  examples/               example cases
  documentation/          user guide and validation pages: open documentation/index.html
  documentation/WHATS_NEW.txt   available features, experimental options and known limits
  VALIDATION.md           what is validated and what is not
  THIRD_PARTY_LICENSES.txt   licences of the open-source components in the programs

FluidCraft is alpha software. Do not base safety, design-approval or certification decisions
on its results.

Web site:  https://fluidcraft.io
Source, issues and questions:  https://github.com/Assistance-Systems/Fluidcraft
