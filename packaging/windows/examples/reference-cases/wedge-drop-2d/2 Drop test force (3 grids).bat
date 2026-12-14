@echo off
rem The same on 30, 45 and 60 cells.
cd /d "%~dp0"
set VOF_SURVEY=1
"..\programs\vof_wedge.exe" wedge_drop_test_force --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
