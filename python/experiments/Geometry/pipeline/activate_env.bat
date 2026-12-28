@echo off
rem Activates the MagTense conda environment for plan_campaign.bat and run_campaign.bat.
rem Environment name: MAGTENSE_ENV, default magtense-env-314.
rem Conda: CONDA_ROOT (the folder holding Scripts\activate.bat) if set, else the conda that set CONDA_EXE, else the
rem usual install folders.
if "%MAGTENSE_ENV%"=="" set "MAGTENSE_ENV=magtense-env-314"
if /i "%CONDA_DEFAULT_ENV%"=="%MAGTENSE_ENV%" exit /b 0
set "_MT_CONDA_EXE_ROOT="
if defined CONDA_EXE for %%F in ("%CONDA_EXE%") do set "_MT_CONDA_EXE_ROOT=%%~dpF.."
set "_MT_ACT="
for %%D in ("%CONDA_ROOT%" "%_MT_CONDA_EXE_ROOT%" "%LOCALAPPDATA%\anaconda3" "%LOCALAPPDATA%\miniconda3" "%USERPROFILE%\anaconda3" "%USERPROFILE%\miniconda3" "%ProgramData%\anaconda3" "%ProgramData%\miniconda3") do (
    if not defined _MT_ACT if not "%%~D"=="" if exist "%%~D\Scripts\activate.bat" set "_MT_ACT=%%~D\Scripts\activate.bat"
)
if not defined _MT_ACT (
    echo Conda not found: set CONDA_ROOT to the folder that holds Scripts\activate.bat 1>&2
    exit /b 1
)
call "%_MT_ACT%" %MAGTENSE_ENV% >nul 2>&1
@echo off
set "_MT_ACT="
set "_MT_CONDA_EXE_ROOT="
if /i not "%CONDA_DEFAULT_ENV%"=="%MAGTENSE_ENV%" (
    echo Could not activate the conda environment %MAGTENSE_ENV% ^(set MAGTENSE_ENV to its name^) 1>&2
    exit /b 1
)
exit /b 0
