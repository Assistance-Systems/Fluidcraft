@echo off
rem As 1, with 12.5 mm cells to 30 ms: several hours.
cd /d "%~dp0"
start "" /b /wait /belownormal "..\programs\taltech_wedge.exe" --run m1_H100 --h 0.0125 --t-end 0.03 --out out
pause
