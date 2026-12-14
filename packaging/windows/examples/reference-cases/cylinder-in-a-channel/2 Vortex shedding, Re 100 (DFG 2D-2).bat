@echo off
rem Cylinder at Re = 100, transient: peak drag and lift and the Strouhal number.
cd /d "%~dp0"
"..\programs\dfg.exe" dfg_2d2_vortex_shedding_on_the_coarse_mesh --exact --nocapture --test-threads=1 --ignored

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
