@echo off
rem ======================================================================================
rem  RUN_MECHV.bat - Kintecus mechanism validation (-MECHV) on every .kintpack.
rem  A separate test from RUN_ALL_CHECKS.bat: no concentrations are compared.
rem
rem  Each model runs as   Kintecus.exe -ig:mass -MECHV   in its own folder under mechv_work\
rem  (constant species released for the analysis, as in the published run). The Kintecus
rem  report of each model is kept as mechv_work\<ID>\view.txt.
rem
rem  Results (in the mechv folder):
rem     my_mechv_results.csv   one row per pack; same columns as mechv_results_20261226c.csv
rem     my_mechv_summary.txt   counts of Cases 1-4
rem
rem  Usage:
rem     RUN_MECHV.bat                                   all packs
rem     RUN_MECHV.bat --only BIOMD0000000230            only the listed model IDs
rem     RUN_MECHV.bat --cap 1800                        seconds allowed per model (default 900)
rem  Any options are passed to mechv\run_mechv.py (python mechv\run_mechv.py --help).
rem
rem  NOTE: use a Kintecus build of 12-26-2026 or later. In earlier builds the Case 4 (linear
rem  programming) verdict could change with the length of the run folder's path.
rem
rem  Needs Python 3.8+ and pywinpty (Kintecus writes the report straight to the console):
rem     python -m pip install pywinpty
rem ======================================================================================
setlocal
cd /d "%~dp0"

if "%KINTECUS_EXE%"=="" set "KINTECUS_EXE=C:\Kintecus\Kintecus.exe"
if not exist "%KINTECUS_EXE%" if exist "%~dp0Kintecus.exe" set "KINTECUS_EXE=%~dp0Kintecus.exe"
if not exist "%KINTECUS_EXE%" (
    echo Kintecus.exe was not found at "%KINTECUS_EXE%".
    set /p "KINTECUS_EXE=Full path to Kintecus.exe: "
)
if not exist "%KINTECUS_EXE%" (
    echo Still not found - stopping.
    pause
    exit /b 1
)

set "PY="
where py >nul 2>nul && set "PY=py -3"
if "%PY%"=="" where python >nul 2>nul && set "PY=python"
if "%PY%"=="" (
    echo Python 3 was not found. Install it from https://www.python.org/downloads/ and run this again.
    pause
    exit /b 1
)

%PY% -c "import winpty" >nul 2>nul
if errorlevel 1 (
    echo Installing pywinpty ...
    %PY% -m pip install pywinpty
)

echo Kintecus: %KINTECUS_EXE%
echo Python:   %PY%
echo.
%PY% "%~dp0mechv\run_mechv.py" --kintecus "%KINTECUS_EXE%" %*
echo.
echo Done. See mechv\my_mechv_results.csv and mechv\my_mechv_summary.txt.
pause
