@echo off
rem Differentially heated square cavity at Ra = 1e3 and 1e4 against de Vahl Davis.
cd /d "%~dp0"
"..\programs\scalar.exe" heated_cavity_matches_de_vahl_davis_at_ra_1e3_and_1e4 --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
