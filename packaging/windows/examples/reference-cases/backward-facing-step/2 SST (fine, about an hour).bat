@echo off
rem Twice as fine in each direction (47 000 cells).
cd /d "%~dp0"
"..\programs\backstep.exe" backstep_sst_low_y_plus_fine --exact --nocapture --test-threads=1 --ignored

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
