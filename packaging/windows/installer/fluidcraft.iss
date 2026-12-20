; SPDX-License-Identifier: AGPL-3.0-or-later
; Inno Setup script for the FluidCraft Windows installer. The Release workflow (job installer-windows)
; compiles it after the programs have been signed:
;   iscc /DAppVersion=0.12.0 /DSourceDir=C:\path\to\unpacked\fluidcraft-0.12.0-windows-x64 /DIconFile=site\assets\app.ico /DOutDir=C:\out fluidcraft.iss
; The installer puts the same folder as the zip into the user's own programs folder
; (%LOCALAPPDATA%\Programs\FluidCraft): no administrator rights, no UAC question. Studio finds its examples
; and documentation next to its program, so the folder is installed whole.

#ifndef AppVersion
  #error Pass /DAppVersion=<version>
#endif
#ifndef SourceDir
  #error Pass /DSourceDir=<the unpacked package folder>
#endif
#ifndef IconFile
  #error Pass /DIconFile=<site\assets\app.ico>
#endif
#ifndef OutDir
  #define OutDir "."
#endif

[Setup]
AppId={{6F1B6B1E-5C2E-4B0B-9B7B-4E7C1D0C5A31}
AppName=FluidCraft
AppVersion={#AppVersion}
AppVerName=FluidCraft {#AppVersion}
AppPublisher=Assistance Systems AS
AppPublisherURL=https://fluidcraft.io
AppSupportURL=https://github.com/Assistance-Systems/fluidcraft/issues
AppUpdatesURL=https://github.com/Assistance-Systems/fluidcraft/releases/latest
DefaultDirName={autopf}\FluidCraft
DefaultGroupName=FluidCraft
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
LicenseFile={#SourceDir}\LICENSE
SetupIconFile={#IconFile}
UninstallDisplayIcon={app}\fluidcraft-studio.exe
OutputDir={#OutDir}
OutputBaseFilename=fluidcraft-{#AppVersion}-windows-x64-setup
Compression=lzma2/normal
SolidCompression=yes
WizardStyle=modern
CloseApplications=yes

[Tasks]
Name: "desktopicon"; Description: "Create a shortcut on the desktop"; GroupDescription: "Shortcuts:"; Flags: unchecked

[Files]
Source: "{#SourceDir}\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs ignoreversion

[Icons]
Name: "{autoprograms}\FluidCraft Studio"; Filename: "{app}\fluidcraft-studio.exe"
Name: "{autoprograms}\FluidCraft documentation"; Filename: "{app}\documentation\index.html"
Name: "{autoprograms}\FluidCraft examples"; Filename: "{app}\examples"
Name: "{autodesktop}\FluidCraft Studio"; Filename: "{app}\fluidcraft-studio.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\fluidcraft-studio.exe"; Description: "Start FluidCraft Studio"; Flags: nowait postinstall skipifsilent
