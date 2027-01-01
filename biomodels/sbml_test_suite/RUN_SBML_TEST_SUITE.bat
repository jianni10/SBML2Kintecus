@echo off
rem ======================================================================================
rem  RUN_SBML_TEST_SUITE.bat - convert the SBML Test Suite cases, run them in Kintecus.exe
rem  and compare CONC.TXT with the official answers. Every case keeps its folder:
rem     sts_work\00001\compare.csv      Kintecus and official values side by side
rem     sts_work\00001\00001_deck\      MODEL.DAT, SPECIES.DAT, PARM.DAT, .TXT, .LUA, CONC.TXT
rem
rem  Double-click it, or from a command prompt:
rem     RUN_SBML_TEST_SUITE.bat 1 26 952          only these cases
rem     RUN_SBML_TEST_SUITE.bat --random 20       20 cases picked at random
rem     RUN_SBML_TEST_SUITE.bat --workers 4       all cases, 4 at a time
rem     RUN_SBML_TEST_SUITE.bat --resume          go on after an interrupted run
rem     RUN_SBML_TEST_SUITE.bat --suite D:\sbml-test-suite.zip    your own copy of the suite
rem
rem  Needs 64-bit Python 3.10 or newer (python.org). See README_TEST_SUITE.txt.
rem ======================================================================================
setlocal
cd /d "%~dp0"

rem ---- where is Kintecus.exe?  Edit this line, or set KINTECUS_EXE before running.
if "%KINTECUS_EXE%"=="" set "KINTECUS_EXE=C:\Kintecus\Kintecus.exe"
if not exist "%KINTECUS_EXE%" if exist "%~dp0Kintecus.exe" set "KINTECUS_EXE=%~dp0Kintecus.exe"
if not exist "%KINTECUS_EXE%" (
    echo Kintecus.exe was not found at "%KINTECUS_EXE%".
    set /p "KINTECUS_EXE=Full path to Kintecus.exe: "
)
set "KINTECUS_EXE=%KINTECUS_EXE:"=%"
if not exist "%KINTECUS_EXE%" (
    echo Kintecus.exe was not found. Nothing was run.
    pause
    exit /b 1
)

rem ---- which Python?  To use a certain one:  set KIN_PYTHON=C:\Python312\python.exe
set "OKPY=import sys; sys.exit(0 if sys.version_info >= (3,10) and sys.maxsize > 2**32 else 1)"
if "%KIN_PYTHON%"=="" goto :findpy
set PY="%KIN_PYTHON%"
%PY% -c "%OKPY%" >nul 2>nul
if not errorlevel 1 goto :havepy
:findpy
set "PY=py -3"
%PY% -c "%OKPY%" >nul 2>nul
if not errorlevel 1 goto :havepy
set "PY=python"
%PY% -c "%OKPY%" >nul 2>nul
if not errorlevel 1 goto :havepy
echo 64-bit Python 3.10 or newer was not found. Install it from https://www.python.org/downloads/ and run this again.
pause
exit /b 1

:havepy
%PY% -c "import libsbml, sympy, numpy, roadrunner" >nul 2>nul
if not errorlevel 1 goto :run
echo These Python packages are needed: python-libsbml sympy numpy libroadrunner
echo Press a key to install them with pip, or close this window to stop.
pause >nul
%PY% -m pip install python-libsbml sympy numpy libroadrunner
%PY% -c "import libsbml, sympy, numpy, roadrunner"
if not errorlevel 1 goto :run
echo.
echo The packages could not be loaded (see the message above). Nothing was run.
pause
exit /b 1

:run
if "%~1"=="" (
    %PY% "%~dp0sts_windows.py" --ask
) else (
    %PY% "%~dp0sts_windows.py" %*
)
echo.
pause
