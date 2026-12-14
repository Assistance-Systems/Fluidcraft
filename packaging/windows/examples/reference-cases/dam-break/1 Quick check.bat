@echo off
rem Water column collapse, 16 cells per column width, tank 6 columns long, to T = 3.4.
cd /d "%~dp0"
"..\programs\vof_flow.exe" dam_break_front --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
