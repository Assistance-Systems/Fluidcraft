FluidCraft @VERSION@ for Linux (x64)
====================================

Start the program
-----------------
Tar.gz:     open a terminal in this folder and run
                chmod +x fluidcraft-studio fluidcraft fluidcraft-mcp     (once, if needed)
                ./fluidcraft-studio
AppImage:   make the file executable and run it
                chmod +x FluidCraft-@VERSION@-x86_64.AppImage
                ./FluidCraft-@VERSION@-x86_64.AppImage
            Recent Ubuntu (22.04 and later) has no FUSE 2, which AppImages need. Either install
            it (sudo apt install libfuse2, or libfuse2t64 on Ubuntu 24.04), or unpack the image
            and start the program from the unpacked folder:
                ./FluidCraft-@VERSION@-x86_64.AppImage --appimage-extract
                ./squashfs-root/usr/bin/fluidcraft-studio

Studio needs a graphics driver with Vulkan or OpenGL. On a PC without a strong graphics card
the runs use the CPU; they are slower, and the Fidelity box shows the time to expect.

On an X11 desktop Studio also needs libxkbcommon-x11, which most desktops already have. If it is
missing, Studio says so when it is started from a terminal:
                sudo apt install libxkbcommon-x11-0      (Debian, Ubuntu, Mint)
                sudo dnf install libxkbcommon-x11        (Fedora)

Try an example
--------------
Studio's start page shows "Try an example": click a card (a ball in the wind, a wing, water
through a pipe bend, a house behind trees, a chip with a heat sink, Santa at Mach 3.5), then
press Run: a few minutes on an ordinary PC. The ball and the wing open at Draft quality; raise
Fidelity for a finer picture. Studio opens a copy in Documents/FluidCraft examples, so your
changes are kept and the package stays as it is.
Where they are: examples/ beside the programs in the tar.gz; in the AppImage they sit inside
the image (usr/share/fluidcraft/examples) and Studio finds them there. After --appimage-extract
they are in squashfs-root/usr/share/fluidcraft/examples.

What is where
-------------
  fluidcraft-studio    the program with the windows
  fluidcraft           command line (run ./fluidcraft --help)
  fluidcraft-mcp       lets an AI agent set up and run cases, for example
                           claude mcp add fluidcraft -- "/full/path/to/fluidcraft-mcp"
                       In the tar.gz it sits beside the other programs. In the AppImage it is
                       only reachable after --appimage-extract, at squashfs-root/usr/bin/fluidcraft-mcp.
  examples/            example cases (tar.gz)
  documentation/       user guide and validation pages: open documentation/index.html in a browser
  documentation/WHATS_NEW.txt   available features, experimental options and known limits
  VALIDATION.md        what is validated and what is not
  THIRD_PARTY_LICENSES.txt   licences of the open-source components in the programs

FluidCraft is alpha software. Do not base safety, design-approval or certification decisions
on its results. The Windows package is the one that has been tested most; the Linux package
is built the same way but has had less testing, so tell us what you find.

Web site:  https://fluidcraft.io
Source, issues and questions:  https://github.com/Assistance-Systems/Fluidcraft
(Studio: Help -> Report a problem builds a bug report you can read before you send it.)
