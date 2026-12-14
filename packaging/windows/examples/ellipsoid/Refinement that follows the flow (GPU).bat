@echo off
rem Refinement that follows the flow: the boxes start around the body, then move and grow into
rem the wake where the vorticity |w|*dx/U is above 0.05. At most 40 M cells.
cd /d "%~dp0"
"..\..\fluidcraft.exe" tunnel ellipsoid_mm.stl --scale 0.001 --speed 20 --cells 96 --refine auto --refine-wake 0 --refine-follow vorticity --refine-threshold 0.05 --refine-max-cells 40 --passes 2 --cumulant --gpu --out results_dynamic
pause
