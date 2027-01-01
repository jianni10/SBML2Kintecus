FIXED in the Kintecus build of 2026-12-26: LOCATED at every path length tried. Text below as written before the fix.

MECHV_LP_FOLDER_BIOMD0000000094  (2026-12-22, build 2026-12-14c)
-------------------------------------------------------------------------------------------------
Deck: BIOMD0000000094 as -MECHV runs it (constant species released). Command: Kintecus.exe -ig:mass -MECHV

The LP part prints the same solution in every folder:
   IERR= 3   "WARNING: There were problems finding a solution to the LP linear programming part, it may be incomplete."
   Linear Programming (LP) solution # 1:  25.7 25.7 8.6 8.6 8.6 8.6 8.6 8.6 0.0 8.6 0.0 8.6
but the verdict on that solution depends on the folder the run is in:

   folder (Wine, Linux path; Kintecus sees Z:\ + this)   solution #1 verdict
   /tmp/len/a ... /tmp/len/aaaaaaaa   (10-18 characters)  LP HAS NOT LOCATED ANY ILLEGAL LOOPS!
   /tmp/len/aaaaaaaaa ... (19-27 characters)              LP HAS LOCATED A FEW ILLEGAL LOOPS!
   28, 29, 31 characters                                  NOT LOCATED
   33, 35, 39 characters                                  LOCATED
   49, 69, 99 characters                                  NOT LOCATED
Repeated runs in one folder always give the same verdict; the deck files are byte-identical in every
folder. Solution #2 is NOT LOCATED everywhere. The independent exact check (mechv/
INDEPENDENT_CHECK_0094_0200_0230_0599.txt) finds illegal loops in this model, so LOCATED is right.

A result that follows the length of a path string suggests a variable in the LP loop check that is used
before it is set (or a character buffer overrun next to it); the folder path is held in memory nearby.
Seen only after the "may be incomplete" LP warning (all 34 models where it happened, see
mechv/CASE4_PATH_DEPENDENCE.txt).

REPRO.bat runs the deck in 8 folders under %TEMP%\mvlp with paths of different lengths. The thresholds on
Windows will not be those above (different path prefix), but the verdict should change between some of them.
