@echo off
rem MECHV_LP_FOLDER_BIOMD0000000094 - the -MECHV linear-programming (Case 4) verdict changes with the
rem length of the run folder's path. Same deck, same build, same switches; only the folder differs.
rem Runs the deck in 8 folders whose paths differ only in length; after each run, read the LP verdict.
rem Usage: REPRO.bat [path\to\Kintecus.exe]
setlocal enabledelayedexpansion
set "K=%~1"
if "%K%"=="" set "K=C:\Kintecus\Kintecus.exe"
set "BASE=%TEMP%\mvlp"
set "N="
for %%L in (a aaaa aaaaaaa aaaaaaaaaa aaaaaaaaaaaaa aaaaaaaaaaaaaaaa aaaaaaaaaaaaaaaaaaaa aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa) do (
    set "D=%BASE%\%%L"
    if exist "!D!" rmdir /s /q "!D!"
    mkdir "!D!"
    copy /y "%~dp0MODEL.DAT" "!D!" >nul
    copy /y "%~dp0SPECIES.DAT" "!D!" >nul
    copy /y "%~dp0PARM.DAT" "!D!" >nul
    pushd "!D!"
    echo ===== folder !D!
    "%K%" -ig:mass -MECHV
    popd
    echo ===== folder !D!: note the "LP HAS ... LOCATED" line under LP solution #1 above
    pause
)
