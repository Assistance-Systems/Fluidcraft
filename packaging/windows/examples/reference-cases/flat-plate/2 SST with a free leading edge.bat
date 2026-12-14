@echo off
rem TMR layout: symmetry plane ahead of the plate, the boundary layer turns turbulent on its own.
cd /d "%~dp0"
"..\programs\turbulence.exe" flat_plate_with_a_free_leading_edge_turns_turbulent --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
