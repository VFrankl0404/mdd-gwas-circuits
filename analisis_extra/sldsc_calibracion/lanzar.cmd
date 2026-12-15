@echo off
wsl -d Ubuntu-22.04 -- bash -c "NPAR=2 bash \"$(wslpath '%~dp0')correr_sldsc_calibracion.sh\"" > logs\run_main.log 2>&1
