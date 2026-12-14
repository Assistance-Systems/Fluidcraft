@echo off
rem 30 deg wedge dropped at 6.15 m/s on a moving mesh; force on the measuring section against MARINTEK.
cd /d "%~dp0"
"..\programs\vof_wedge.exe" wedge_drop_test_force --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
