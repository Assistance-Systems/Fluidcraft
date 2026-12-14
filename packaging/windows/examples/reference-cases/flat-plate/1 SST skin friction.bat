@echo off
rem Turbulent flat plate (NASA TMR), k-omega SST: skin friction at x = 0.97.
cd /d "%~dp0"
"..\programs\turbulence.exe" flat_plate_skin_friction --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
