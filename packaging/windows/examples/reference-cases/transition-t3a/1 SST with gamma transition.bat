@echo off
rem ERCOFTAC T3A plate (3 % free-stream turbulence), k-omega SST with Menter's one-equation gamma model.
cd /d "%~dp0"
"..\programs\transition.exe" t3a_turns_turbulent_on_the_plate --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
