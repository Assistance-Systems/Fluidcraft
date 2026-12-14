@echo off
rem The sphere from sphere.fluidcraft.toml in the wind tunnel (the same as File -> Open case in Studio).
cd /d "%~dp0"
"..\..\fluidcraft.exe" run sphere.fluidcraft.toml --gpu
pause
