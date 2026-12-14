@echo off
rem GPU benchmark: the speed in MLUPS (million lattice-cell updates per second), in single and
rem double precision, about 27 M cells, 1-2 minutes.
cd /d "%~dp0"
bench_gpu.exe 240 15
pause
