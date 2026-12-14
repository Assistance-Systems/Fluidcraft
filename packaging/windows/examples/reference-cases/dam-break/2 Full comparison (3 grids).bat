@echo off
rem 8, 16 and 32 cells per column width, tank 15 columns long, to T = 9.4; histories into results\.
cd /d "%~dp0"
set VOF_SURVEY=1
set VOF_WRITE=%~dp0results
"..\programs\vof_flow.exe" dam_break_front --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
