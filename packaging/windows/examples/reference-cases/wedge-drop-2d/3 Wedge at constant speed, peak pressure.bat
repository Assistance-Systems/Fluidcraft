@echo off
rem 30 deg wedge entering at constant speed: peak pressure against the similarity solution.
cd /d "%~dp0"
"..\programs\vof_wedge.exe" wedge_30_degrees_peak_pressure --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
