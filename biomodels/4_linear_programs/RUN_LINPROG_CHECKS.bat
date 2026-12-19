@echo off
rem ======================================================================================
rem  RUN_LINPROG_CHECKS.bat - runs the 5 flux-balance (linear programming) models through
rem  Kintecus -linprog and checks each optimum against its reference (about 1 minute).
rem  Result: linprog_report.txt / .csv in this folder. Needs Python 3.8 or newer.
rem  Optional arguments are passed on, e.g.  RUN_LINPROG_CHECKS.bat --solver 1
rem ======================================================================================
setlocal
cd /d "%~dp0"
if "%KINTECUS_EXE%"=="" set "KINTECUS_EXE=C:\Kintecus\Kintecus.exe"
if not exist "%KINTECUS_EXE%" set /p "KINTECUS_EXE=Full path to Kintecus.exe: "
set "PY="
where py >nul 2>nul && set "PY=py -3"
if "%PY%"=="" where python >nul 2>nul && set "PY=python"
if "%PY%"=="" (
    echo Python 3 was not found. Install it from https://www.python.org/downloads/
    pause
    exit /b 1
)
%PY% "%~dp0tools\run_linprog_checks.py" --kintecus "%KINTECUS_EXE%" %*
pause
