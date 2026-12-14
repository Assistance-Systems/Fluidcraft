@echo off
rem The wedge follows the measured drop speed of drop m1_H100 (55 kg, 1 m), 25 mm cells, to 60 ms.
cd /d "%~dp0"
start "" /b /wait /belownormal "..\programs\taltech_wedge.exe" --run m1_H100 --h 0.025 --t-end 0.06 --out out
pause
