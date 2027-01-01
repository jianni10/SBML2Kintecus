SBML TEST SUITE IN KINTECUS, ON WINDOWS
=======================================
Converts the 1,823 SBML Test Suite cases with sbml2kintpack, runs them in your Kintecus.exe and compares CONC.TXT with the
official answers that come with the suite.

START
  1. Python 3.10 or newer, 64-bit, from python.org.
  2. Double-click RUN_SBML_TEST_SUITE.bat. The first time it offers to install four Python packages (python-libsbml, sympy,
     numpy, libroadrunner) and downloads the official suite from github.com/sbmlteam (104 MB).
  3. It asks which cases to run: Enter = all, R 20 = 20 picked at random, or case numbers such as 1 26 952.
  Kintecus.exe is looked for in C:\Kintecus, then in this folder; otherwise the script asks. Or: set KINTECUS_EXE=...
  To use a certain Python: set KIN_PYTHON=C:\...\python.exe

WHERE THINGS ARE  (sts_work\00001 for case 00001; nothing is deleted afterwards)
  case_info.txt              what the case tests, the exact commands, where every compared number comes from, the result
  compare.csv                time, Kintecus, official, difference, allowed difference, OK?   (open in Excel)
  official\                  the SBML file, the official answers (00001-results.csv) and settings, copied unchanged
  00001_deck\                MODEL.DAT, SPECIES.DAT, PARM.DAT, any .TXT and .LUA files, and CONC.TXT from the run
  00001.kintpack             the same input as one file
  converter_log.txt          what the converter printed
  sts_work\RESULTS.csv, .txt all cases in one table (RESULTS_selected_cases.* when only some were run)

HOW IT IS JUDGED
  The suite's own rule: |Kintecus - official| <= absolute + relative * |official| at every output time, with the two
  tolerances given in the case's settings file.
  Kintecus writes the variables it integrates. Amounts are the CONC.TXT concentration times the compartment size. Reaction
  rates and assignment rules are worked out from CONC.TXT with the formula in the SBML file (sbmlvalue.py). For constants only
  the value in the SBML file is compared. case_info.txt says which was done for each variable.

RESULTS YOU WILL SEE
  PASS                          every variable matches
  PASS, NOT ALL COMPARED        what can be compared matches, one variable cannot be worked out from the output
  WRONG, WITH A WARNING         the converter said INCOMPLETE CONVERSION (algebraic rules, fast reactions, ...)
  WRONG, NO WARNING             should not happen; please look at it
  REFUSED BY THE CONVERTER      the converter stopped with a message
  KINTECUS STOPS WITH AN ERROR  CONC.TXT does not reach the end time
  NOTHING TO INTEGRATE          no reactions or rate rules
  NOT A TIME COURSE             steady-state, flux-balance and similar tests

THINGS TO KNOW WHEN CHECKING BY HAND
  - The one change made after conversion: parameters that events change get Display = Y in SPECIES.DAT, so that CONC.TXT
    shows them. case_info.txt lists them.
  - libRoadRunner is used by the converter only for values at t = 0. It is not used in the comparison.
  - To avoid this script completely: copy official\*.xml elsewhere, run sbml2kintpack.py on it, run Kintecus.exe yourself
    with the switches in case_info.txt, and compare CONC.TXT with 00001-results.csv.
  - The RESULTS table also shows the result recorded on 2026-12-29 and whether yours is the same. The recorded run
    used libRoadRunner 2.12.0. Version 2.11.0 gives no starting values for algebraic rules, which changes 29 cases; to
    update it:  py -3 -m pip install -U libroadrunner
  - PASS with a warning (36 cases): the feature that is not converted does not change the answer in that case.
  - To use your own copy of the suite:  RUN_SBML_TEST_SUITE.bat --suite D:\sbml-test-suite.zip   (or its folder)
  - More cases at a time: --workers 6. An interrupted run: --resume. Close files of a case in Excel before rerunning it.
