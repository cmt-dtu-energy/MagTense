@echo off
rem Run a campaign's pending runs: run_campaign.bat <campaign folder> [jobs]
rem Resumable: run it again to continue. To stop, create a file named STOP in the campaign folder.
call "%~dp0activate_env.bat"
if errorlevel 1 exit /b 1
set JOBS=%~2
if "%JOBS%"=="" set JOBS=1
cd /d "%~dp0.."
python -m pipeline.run_queue "%~f1" --jobs %JOBS%
