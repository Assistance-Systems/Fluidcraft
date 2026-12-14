@echo off
rem Cylinder in a channel at Re = 20: drag, lift and pressure drop.
cd /d "%~dp0"
"..\programs\simple.exe" dfg_2d1_cylinder_drag_and_pressure_drop --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
