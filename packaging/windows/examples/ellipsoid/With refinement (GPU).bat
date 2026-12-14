@echo off
rem The ellipsoid with local refinement: a coarse grid far out, finer boxes around the body and
rem the wake. 96 cells across the ellipsoid on the finest level; the levels are chosen automatically.
cd /d "%~dp0"
"..\..\fluidcraft.exe" tunnel ellipsoid_mm.stl --scale 0.001 --speed 20 --cells 96 --refine auto --passes 2 --cumulant --gpu --out results_refined
pause
