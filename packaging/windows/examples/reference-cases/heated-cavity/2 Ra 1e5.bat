@echo off
rem The same at Ra = 1e5.
cd /d "%~dp0"
"..\programs\scalar.exe" heated_cavity_matches_de_vahl_davis_at_ra_1e5 --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
