@echo off
rem The same plate with the four-equation gamma-Re_theta model (Langtry & Menter 2009).
cd /d "%~dp0"
"..\programs\gamma_re_theta.exe" t3a_turns_turbulent_near_the_measured_onset --exact --nocapture --test-threads=1 

echo.
echo "test result: ok" means every check passed; "FAILED" names the check that did not.
pause
