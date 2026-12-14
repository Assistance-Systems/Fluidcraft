@echo off
rem The same ellipsoid on one uniform grid, 64 cells across (96 uniform would need about 18 GB).
cd /d "%~dp0"
"..\..\fluidcraft.exe" tunnel ellipsoid_mm.stl --scale 0.001 --speed 20 --cells 64 --refine off --passes 2 --cumulant --gpu --out results_uniform
pause
