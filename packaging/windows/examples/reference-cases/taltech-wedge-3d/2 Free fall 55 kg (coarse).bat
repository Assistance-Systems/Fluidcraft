@echo off
rem The wedge falls freely (heave, 55 kg) from the measured impact speed, 25 mm cells, to 60 ms.
cd /d "%~dp0"
start "" /b /wait /belownormal "..\programs\taltech_wedge.exe" --run m1_H100 --h 0.025 --t-end 0.06 --free 55 --out out
pause
