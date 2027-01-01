@echo off
rem ======================================================================================
rem  MAKE_COMPARISONS.bat - one Excel-ready file per model, Kintecus and SBML side by side.
rem
rem  Run it after RUN_ALL_CHECKS.bat ... --keep. It reads kintcheck_work and references and
rem  writes kintcheck_compare\<ID>_compare.csv and kintcheck_compare\_SUMMARY.csv.
rem  Double-click for all models, or:   MAKE_COMPARISONS.bat 10 24 373
rem  Needs Python 3.8 or newer; no extra packages. Kintecus is not run.
rem ======================================================================================
setlocal
cd /d "%~dp0"
if not exist "%~dp0kintcheck.py" (
    echo kintcheck.py is not in this folder. Put MAKE_COMPARISONS.bat and make_compare.py
    echo in the main folder of the release, next to RUN_ALL_CHECKS.bat.
    pause
    exit /b 1
)
set "PY=py -3"
%PY% -c "import sys" >nul 2>nul
if not errorlevel 1 goto :run
set "PY=python"
%PY% -c "import sys" >nul 2>nul
if not errorlevel 1 goto :run
echo Python 3 was not found. Install it from https://www.python.org/downloads/ and run this again.
pause
exit /b 1

:run
%PY% "%~dp0make_compare.py" %*
echo.
pause
