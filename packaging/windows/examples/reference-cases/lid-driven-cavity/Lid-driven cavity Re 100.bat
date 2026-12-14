@echo off
rem Lid-driven cavity at Re = 100 on quadrilaterals and polygons against Ghia et al.
cd /d "%~dp0"
"..\programs\simple.exe" lid_driven_cavity_matches_ghia_at_re_100 --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
