@echo off
rem Continues the run in out\ from its newest saved state (after a stop, a crash or a restart
rem of the PC). To run longer, change --t-end below, here and in "2 Run the hull".
cd /d "%~dp0"

set IGES=
if exist "KCS_hull_SVA.igs" set IGES=KCS_hull_SVA.igs
if exist "KCS_hull_SVA\KCS_hull_SVA.igs" set IGES=KCS_hull_SVA\KCS_hull_SVA.igs
if "%IGES%"=="" if exist "KCS_hull_SVA.zip" (
  echo Unpacking KCS_hull_SVA.zip ...
  powershell -NoProfile -Command "Expand-Archive -Force 'KCS_hull_SVA.zip' 'KCS_hull_SVA'"
  if exist "KCS_hull_SVA\KCS_hull_SVA.igs" set IGES=KCS_hull_SVA\KCS_hull_SVA.igs
)
if "%IGES%"=="" (
  echo The hull lines are missing. Download KCS_hull_SVA.zip from
  echo   https://t2015.nmri.go.jp/kcs_gc.html
  echo and put it in this folder: %~dp0
  echo See README.txt.
  pause
  exit /b 1
)
rem Towing-tank practice: full speed after a short 0.5 s ramp, hull locked, released
rem once the wave pattern has settled (at 4 s).
set KCS_RAMP=0.5
set KCS_AIR_MOVING=1

start "" /b /wait /belownormal "..\programs\kcs.exe" --mixed --iges "%IGES%" --grid coarse --out out --t-end 20 --release 4 --keep 4 --resume latest
pause
