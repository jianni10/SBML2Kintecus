@echo off
rem ======================================================================================
rem  PLOT_RESULTS.bat - Kintecus-over-SBML overlay plots from your own runs.
rem
rem  First run the models and KEEP the run folders:
rem     RUN_ALL_CHECKS.bat --keep
rem  then run this file. One PNG per model goes to the "my_plots" folder, plus plot_index.csv.
rem
rem  Usage:
rem     PLOT_RESULTS.bat                                  every kept run
rem     PLOT_RESULTS.bat --only BIOMD0000000010           only the listed model IDs
rem     PLOT_RESULTS.bat --top 8 --out D:\plots           fewer species per plot, other folder
rem  Any options are passed to plots\plot_results.py (python plots\plot_results.py --help).
rem
rem  Needs Python 3.8+ with matplotlib and numpy:  python -m pip install matplotlib numpy
rem ======================================================================================
setlocal
cd /d "%~dp0"

set "PY="
where py >nul 2>nul && set "PY=py -3"
if "%PY%"=="" where python >nul 2>nul && set "PY=python"
if "%PY%"=="" (
    echo Python 3 was not found. Install it from https://www.python.org/downloads/ and run this again.
    pause
    exit /b 1
)

%PY% -c "import matplotlib, numpy" >nul 2>nul
if errorlevel 1 (
    echo Installing matplotlib and numpy ...
    %PY% -m pip install matplotlib numpy
)

%PY% "%~dp0plots\plot_results.py" %*
echo.
echo Done. See the my_plots folder.
pause
