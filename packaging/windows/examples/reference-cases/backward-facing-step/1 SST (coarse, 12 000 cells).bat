@echo off
rem Backward-facing step, k-omega SST, y+ about 1.
cd /d "%~dp0"
"..\programs\backstep.exe" backstep_sst_low_y_plus --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
