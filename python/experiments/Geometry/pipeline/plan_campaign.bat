@echo off
rem Check a campaign and write its manifest (runs nothing): plan_campaign.bat <campaign file>
call "%~dp0activate_env.bat"
if errorlevel 1 exit /b 1
cd /d "%~dp0.."
python -m pipeline.plan "%~f1"
