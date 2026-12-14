@echo off
rem KCS towing tank, coarse grid, 20 s of model time: hull locked until 4 s, then free in heave
rem and pitch. Runs at below-normal priority so the PC stays usable. Takes one to two days.
rem Saves its state every 15 minutes: if it stops, run "3 Continue the run.bat".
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

start "" /b /wait /belownormal "..\programs\kcs.exe" --mixed --iges "%IGES%" --grid coarse --out out --t-end 20 --release 4 --keep 4
pause
