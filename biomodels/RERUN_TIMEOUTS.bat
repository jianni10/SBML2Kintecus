@echo off
rem ======================================================================================
rem  RERUN_TIMEOUTS.bat - run again only the models that ran out of time (TIMEOUT, STALLED or
rem  TOO_SLOW in kintcheck_report.csv), with new time limits. Start it after RUN_ALL_CHECKS.bat
rem  has finished.
rem
rem  Double-click it and type the two limits, or from a command prompt:
rem     RERUN_TIMEOUTS.bat 14400 7200     maximum 14400 s per model, stall 7200 s (0 = no limit)
rem     RERUN_TIMEOUTS.bat --list         only show which models would be run
rem
rem  Results: kintcheck_rerun_1.csv and .txt (then _2, _3, ...). kintcheck_report.csv is not changed.
rem ======================================================================================
setlocal
cd /d "%~dp0"
if not exist "%~dp0kintcheck.py" (
    echo kintcheck.py is not in this folder. Put RERUN_TIMEOUTS.bat and rerun_timeouts.py
    echo in the main folder of the release, next to RUN_ALL_CHECKS.bat.
    pause
    exit /b 1
)
if "%KINTECUS_EXE%"=="" set "KINTECUS_EXE=C:\Kintecus\Kintecus.exe"
if not exist "%KINTECUS_EXE%" if exist "%~dp0Kintecus.exe" set "KINTECUS_EXE=%~dp0Kintecus.exe"
if not exist "%KINTECUS_EXE%" set /p "KINTECUS_EXE=Full path to Kintecus.exe: "
set "PY=py -3"
%PY% -c "import sys" >nul 2>nul
if not errorlevel 1 goto :run
set "PY=python"
%PY% -c "import sys" >nul 2>nul
if not errorlevel 1 goto :run
echo Python 3 was not found.
pause
exit /b 1

:run
%PY% "%~dp0rerun_timeouts.py" %*
echo.
pause
