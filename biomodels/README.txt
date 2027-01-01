BioModels -> Kintecus .kintpack collection
==========================================
Built 2026-11-13; updated 2026-11-24 (95 packs read Kintecus TIME) 2026-11-28 to 2026-12-03 (31 packs with SBML events in Lua, see below) 2026-12-09 (10 packs with S[LUA] rate constants for long rate laws; 10 more from converter fixes) 2026-12-10 (0437 and 0408: their SBML events now in Lua; pass at 1.34% and 0.00075%; 15 more from variable volumes, rateOf(), exact a == b and delay() via Lua history - see README.md) 2026-12-14 (the 5 flux-balance models solved as linear programs by Kintecus -linprog, folder 4_linear_programs). Source: the curated BioModels set as mirrored in github.com/sys-bio/temp-biomodels
(entries up to BIOMD0000001080, mirror dated June 2025).

1072 curated models -> 1058 .kintpack files + 5 linear programs (.mps files, solved by Kintecus -linprog).
SUCCESS (Kintecus output under 4% of the original SBML; rule set 2026-10-30): 1059 = 1054 packs + 5 linear
  programs (PASS[4]: the Kintecus optimum matches the reference optimum; see 4_linear_programs/README_LINPROG.txt)
  (1030 of them within 0.1%, the earlier rule; column within_0.1pct in the table).
Packs shown to reproduce the SBML (SUCCESS, or folder 2 where an independent SciPy run of the deck matches
  within 0.1% but Kintecus is too slow or differs): 987.
1072 entries (including every former #39/#999 pack) were rebuilt with the latest converter
fixes; the others keep their earlier build and result (column built_with_latest_fixes in the table).

START HERE: FINAL_RESULTS_TABLE.csv (open in Excel) or FINAL_RESULTS_TABLE.txt - one row per model with the
match %, SUCCESS yes/no, and a note on why it failed or how far off it is.

WHAT IS IN THIS ZIP   (full table of contents: CONTENTS.txt)
  1_success_under_4pct/                          1054  Kintecus output matches the SBML to under 4%
  2_deck_verified_kintecus_too_slow_or_differs/     0  the deck reproduces the SBML (independent
                                                       check), but Kintecus is too slow, stops, or differs
  3_off_partial_or_unverified/                     4  off by 4% or more, too slow, parts not convertible,
                                                       or no SBML reference to check against
  4_linear_programs/                               5  flux-balance models as linear programs (.mps), solved by
                                                       Kintecus -linprog: all PASS[4] (RUN_LINPROG_CHECKS.bat)
  (no pack)                                         9  nothing convertible / converter error / not SBML
  FINAL_RESULTS_TABLE.csv / .txt   the results table (see above)
  RUN_ALL_CHECKS.bat               re-run every pack on YOUR PC and compare with the SBML reference (below)
  RUN_SLOW_JOBS.bat                run the packs that did not finish here, with no time limit (SLOW_JOBS_README.txt)
  RUN_REGRESSION.bat               after a Kintecus change: re-run the passing packs and list the ones that now fail
                                   (regression_report_FAILED.csv; FAILED = over 4%, WORSE = error grew > 10x)
  kintcheck.py                     the checker the .bat runs (plain Python 3, no packages needed)
  (original SBML + SED-ML inputs: separate download biomodels_original_sbml.zip, one folder per entry)
  references/                      SBML reference output for 1049 packs (libRoadRunner), used by kintcheck.py
  DESCRIPTIONS.txt                 one entry per model: results, switches, what was not converted
  KINTECUS_ISSUES.txt              Kintecus V2027 issues found, with minimal repros
  results_detail.csv               the full per-model data behind the table
  sbml2kintpack/                   convert ANY SBML file to a .kintpack on your PC (see below)
  runkintpack/                     unpack any .kintpack and run Kintecus on it, with field overrides (see below)
  kintpack2sbml/                   export a .kintpack or Kintecus deck to SBML / SED-ML / Kintecus XML
  converter/                       the scripts that built and verified every pack

CHECKING THE PACKS ON YOUR OWN PC (RUN_ALL_CHECKS.bat)
  1. Unzip everything into one folder (keep the folder structure).
  2. Install Python 3.8+ from python.org if you don't have it (no extra packages are needed).
  3. Open RUN_ALL_CHECKS.bat in Notepad and set the Kintecus.exe path on the line
        if "%KINTECUS_EXE%"=="" set "KINTECUS_EXE=C:\Kintecus\Kintecus.exe"
     (or put Kintecus.exe next to the .bat, or answer the prompt when it asks).
  4. Double-click RUN_ALL_CHECKS.bat. For each pack it writes the DAT/profile files into
     kintcheck_work\<ID>\ exactly as the GUI does, runs Kintecus with the pack's switches plus -i, watches
     KDONE.OUT / KERR.OUT / CONC.TXT, and compares CONC.TXT with references\<ID>.csv.
  5. Results: kintcheck_report.txt (summary) and kintcheck_report.csv (per pack: PASS/OFF/STALLED/...,
     match error %, worst species, Kintecus message, and the result this pack gave when it was built, so a
     new Kintecus version's changes stand out). Failed runs stay in kintcheck_work\ for inspection.
  Options (add after the .bat name in a command prompt, or edit the .bat):
     --folder 1_success          only packs in matching folders     --only BIOMD0000000010 ...  only these IDs
     --stall 120 --cap 1800      more patience (seconds)            --tol 0.04                   threshold (4%)
     --switches "-ig:mass -INT:5:59:1e-20 -obeymaxint"  force other switches     --show  show Kintecus windows
  A full run of all packs takes hours (each stuck pack waits --stall seconds; slow ones up to --cap).
  Start with  RUN_ALL_CHECKS.bat --folder 1_success  (about 1054 packs).

FINISHING THE PACKS THAT RAN OUT OF TIME HERE (RUN_SLOW_JOBS.bat)
  SLOW_JOBS.csv lists every pack that ran out of time on all integrators tried here, with the integrator that
  progressed fastest and a run-time estimate. RUN_SLOW_JOBS.bat runs them with no time limit, fastest first, prints
  progress every minute and compares each finished run with its SBML reference (slow_jobs_report.csv). Full
  instructions: SLOW_JOBS_README.txt. Packs that failed on a Kintecus error instead are in NOT_TIME_PROBLEMS.csv.
  Note: kintcheck.py was tested here under Wine on Linux; the native-Windows launch (hidden console via
  CREATE_NEW_CONSOLE) could not be exercised here - if Kintecus windows misbehave, try --show.

CONVERTING YOUR OWN SBML FILES (sbml2kintpack/)
  Install once:  pip install python-libsbml sympy libroadrunner numpy
                 (libroadrunner + numpy are optional but recommended: exact initial values and automatic duration)
  Drag SBML files onto sbml2kintpack\MAKE_KINTPACK.bat, or from a command prompt:
     python sbml2kintpack.py model.xml                         duration from a .sedml next to the model
     python sbml2kintpack.py model.xml --t-end 500 --points 1000
     python sbml2kintpack.py model.xml --kintecus "C:\Kintecus\Kintecus.exe"
  Output next to the model: <name>.kintpack (load in the GUI) and <name>_deck\ (MODEL.DAT, SPECIES.DAT,
  PARM.DAT, profile files). --kintecus runs the long-USER-expression check in Kintecus itself and repairs
  lines Kintecus mis-reads (recommended; MAKE_KINTPACK.bat does it when it finds Kintecus.exe - set the
  path at the top of the .bat). For a BioModels entry (ID in the file or folder name, or the model's own
  annotation) the duration, sampling, switches, accuracy and deck variant (shifted states etc.) of the released
  pack are taken from sbml2kintpack
elease_settings.csv: converting any of the 1054 SUCCESS packs from
  biomodels_original_sbml.zip this way was checked here to give the verified deck (838 identical; 52 written by
  the current converter instead of an older one, all 52 run in Kintecus and PASS). --no-release-settings skips
  the table. States that go below zero are written shifted with an OUTC[] output (--no-shift: signed lines).
  Other SBML files are converted the same way but are not verified - check the description's conversion notes
  and "NOT converted" list.

RUNNING A PACK FROM THE COMMAND LINE (runkintpack/)
  runkintpack.bat PACK.kintpack [options]        (or: python runkintpack.py ...; Python 3.8+, no packages)
  Writes every sheet and file of the pack - MODEL.DAT, SPECIES.DAT, PARM.DAT, THERM.DAT, TRANSPORT.DAT,
  fitdata and perturbation/profile files - tab-delimited into <pack>_run\ (or -o DIR) and runs Kintecus.exe
  there. The .kintpack itself is never changed.
     -k "SWITCHES"   override the pack's Kintecus switches       -p PATH   Kintecus.exe (overrides the pack's)
     -i              international inputs: 4,34 -> 4.34 (--set fields are then separated by ';')
     --set species.H2O.initialconcentration=4.34      --set parm.temperature=897
     --set model.12="3.4e10,0,0,A+B==>C,my comment"  --set model.12.A=3.4e10
     --set fitdata001.5="0,1.25,3.5"                  --set therm.3.2=NASA     --set transport.4="..."
     --list (show settable fields)  --check (validate --set only)  -u (unpack only)
     --batch [--stall S] [--cap S]  (unattended: hidden console, stops stuck runs)
  runkintpack.bat --help lists everything; runkintpack\RUNKINTPACK_MANUAL.txt has the full manual with examples.

EXPORTING TO SBML (kintpack2sbml/)
  kintpack2sbml.bat INPUT [options]   INPUT = a .kintpack, a Kintecus deck folder, or its MODEL.DAT
  Writes NAME.xml (SBML L3V2), NAME.sedml (time course) and NAME_kintecus_unsupported.txt (everything SBML
  cannot hold, with the original text; also in an XML comment and the model notes). --format both adds a
  lossless NAME.kintecus.xml. --validate runs the libSBML check. Needs: pip install python-libsbml.
  Full manual: kintpack2sbml\KINTPACK2SBML_MANUAL.txt

HOW THE MATCH IS SCORED
  Reference = the original SBML simulated by libRoadRunner (relative tolerance 1e-10, absolute 1e-16) on the
  pack's own sampling grid. 11 models (0055 0165 0179 0180 0250 0286 0658 0858 0859 0948 1025) use absolute 1e-12,
  because CVODE fails at 1e-16; 3 (0288 0451 0540) use the libRoadRunner default tolerances (1e-6, 1e-12). 5 models
  whose reactions are marked fast (0137 0424 0490 0512 0588), which libRoadRunner rejects, were simulated with the fast
  flags removed. Delay and logical models have independent references. For every displayed species: max over the run of |Kintecus - SBML| divided by that
  species' peak |value|; the pack's match error is the worst species. SUCCESS < 4% (0.1% before 2026-10-30).
  Rows within half a sampling interval of an event time are skipped (both sides jump there), and so is the part
  before the SED-ML output start time. The deck column in the table is the same score for the deck integrated
  independently in SciPy with Kintecus semantics: if the deck matches but Kintecus does not, the difference
  arises inside Kintecus. The shipped references keep up to 1000 rows per pack (plus each species' extreme
  points); the table was scored on every row.

HOW TO USE A PACK (Kintecus GUI)
  Home page -> "Load Package..." (or drag the .kintpack onto the drop zone). All grids load, plus any O_ files
  (Constant File profiles for events/switches). Run switches are stored in the pack, normally
     -ig:mass -INT:1 -obeymaxint      or, where that failed,   -ig:mass -INT:5 -obeymaxint (DASPK)
     or, where both ran out of time,  -ig:mass -INT:2 -obeymaxint (Cash-Karp Runge-Kutta, no Jacobian)
  Read the pack's Description box first: verification results, time span, conversion notes, what was NOT
  converted, renamed species.

CONVERSION CONVENTIONS (also in each pack's description)
  * SBML time units are used unchanged as Kintecus seconds; concentrations as given (MOLES/LITER label).
  * Mass-action laws -> plain rate constants; other laws -> A+S[USER;cX,...:(expr)]==>B lines.
  * Each reaction's comment is on its own '#' line just above it. Reaction fields are at most 2,153 characters
    (longest in the collection: 2,148, BIOMD0000000406); 51 packs have fields over 897 and need Kintecus V2027
    compiled 2026-11-03 16:34:03 or later (older builds: 897, FATAL #24 above it).
  * At most 3 reactant entries per line (Kintecus limit, FATAL #39): rate modifiers are kept inside the USER
    expression when a line would exceed it, and reactions with 4+ consumed reactants are split over several
    lines carrying the same rate.
  * Long USER expressions (Kintecus mis-reads them, see KINTECUS_ISSUES #2): constants shortened to 7 digits,
    powers written without '^' (x*x, exp(y*log(x))), species in them given short names (Q1, Q2, ...; listed in
    the description and the SPECIES comments column), and each long line's value checked in Kintecus itself
    against the intended value, re-padded with redundant parentheses where Kintecus mis-read it.
  * Kintecus species names are at most 26 characters (a USER variable c<name> may have 27). Packs rebuilt
    for this release need Kintecus V2027 compiled 2026-10-30 22:51:25 or later: older builds limit USER
    variables to 10 characters and misread function names inside them (before 10-26 15:30; KINTECUS_ISSUES 4
    and 5), allow 301 or 943 USER lines (before 10-30 17:13; now 2,043) and 52 variables per USER line
    (before 10-30 22:51; now 92, and 93+ gives a clean "missing a variable list" error).
    Packs with reaction fields over 897 characters need the 2026-11-03 16:34:03 build (md5 59fca291...),
    which also carries the faster USER interpreters (KINTECUS_ISSUES 22). Packs whose Constant Files are
    Time/value pairs (first line contains "Time") need the 2026-11-05 08:40:46 build (md5 9b45994d...;
    KINTECUS_ISSUES 21). Kintecus holds 95 pair files of up to 1,052 pairs (TSX1/TSY1(95,1052)); the
    largest model uses 64 files (BIOMD0000000235) and the largest file 7 pairs.
    The 95 packs whose rate laws use time read Kintecus TIME in their USER functions (since 2026-11-24) and need
    the 2026-11-23e build (md5 88f7fe5e...) or later; on older builds TIME reads 0 or the last output time
    (KINTECUS_ISSUES 27). To rebuild such a pack for an older build, convert it with KIN_NATIVE_TIME=0 (time
    becomes the pseudo-species TIME_, source==>TIME_ at k=1).
    31 packs run their SBML events (state-triggered thresholds, resets, delays) in a Lua script EVENTS.LUA with the
    switch -LUA:EVENTS.LUA:EV (Lua event-location build of 2026-12-03, md5 6aee4d3e..., or later; run on -INT:5).
    After each step Kintecus asks the script whether an event is due (step(K, 4, 0)); if so it retakes the step
    in halves until the firing time is known to 1e-10 and applies the event there (step(K, 1, 0)); step(K, 5, 0)
    marks an accepted step. Steps are at most 1/10 of the output interval. Their references leave out the rows
    within half a sampling interval of an event firing, as for converted events. Converter: KIN_LUA_EVENTS=1 and
    KIN_LUA_EV=1 (release_settings variant flags +lua, +luaall, +luaev; without +luaev the script is called at a
    fixed spacing, -LUA:EVENTS.LUA:<spacing>, +luamNN = NN calls per output interval).
    10 packs (since 2026-12-09) have rate laws too long for any S[USER] form (even with short names and split
    lines): those lines are written 'A+S[LUA;n]==>B' and Kintecus takes their rate constant from the Lua script
    (RATES.LUA, or EVENTS.LUA with Lua events) at every derivative evaluation, step(K, 2, n), multiplied by the
    reactant concentrations as for S[USER]. Switch -LUA:RATES.LUA:EV (the script reports no events); needs the
    S[LUA] build of 2026-12-08b (md5 e93dddff...) or later. Converter: KIN_LUA_RATES=1 (variant flag +luarate);
    the Lua rates are the same expressions the S[USER] line would hold. Kintecus takes at most 10 product
    entries per line: longer product lists go on extra lines with the same rate, reactants on both sides.
    0457, 0577, 0628 pass; 0469-0473, 0496, 0497 are deck verified and in SLOW_JOBS.csv (1.6-3.5 h here).
    Reference-spread PASS (2026-12-09): 0374, 0375, 0376, 0682 are bursting oscillators whose SBML reference is not
    converged in the fast spikes: libRoadRunner itself, at rtol 1e-6 to 1e-12, differs from its own rtol 1e-10
    reference by up to 99-110% there. Each counts as PASS (status PASS_REFERENCE_SPREAD) because every species is
    within 4% of the reference or within that libRoadRunner scatter; the slow variables agree to under 1%. 0373
    passes the same test with Accuracy 1e-10 (2026-12-11: V 60.0% against a 63.4% scatter; it missed at 1e-8).
    Added 2026-12-11 (14 more SUCCESS, 1050 in all; libRoadRunner simulates 1,042 of the 1,063
    SBML models as published, and 5 more once their fast flags are removed):
    - Dose-response models 0673, 1008 (no time course, only assignment rules): a dummy reaction dummyA ==> dummyB keeps
      Kintecus running and DOSE.LUA (-LUA:DOSE.LUA:1) sets the next dose of the SED-ML scan every second and
      calculates every assignment rule; the output row at t = k + 1 is dose point k. Reference: the same scan by
      libRoadRunner. Built by sbml2kintpack/static2kin.py MID OUTDIR SBML.
    - Logical (SBML-qual) models 0562, 0592, 0593: every node is a species holding 0/1; LOGIC.LUA (-LUA:LOGIC.LUA:1)
      updates the network synchronously once per second, one experiment per combination of the external inputs.
      libRoadRunner cannot simulate SBML-qual; the reference is an independent Python evaluation of the transitions
      (exact match). The steady states found by checking every state match the curation pictures (GINsim: 9 for
      0592, 25 for 0593). Built by sbml2kintpack/qual2kin.py MID OUTDIR SBML.
    - 0144: its state-triggered division event now runs in EVENTS.LUA (+lua+luaev), Maximum Integration Time 2 so a
      2.7-unit trigger window is not stepped over; duration 2000 (was 100000).
    - 0611, 0608, 0235: species that stay exactly 0 fixed at 0 (+zeropin; +zeropinev for 0235, which has events and
      was checked against the reference). Kintecus raises exact zeros to 1E-55 (KINTECUS_ISSUES 44). zeropin.py no
      longer pins in models with events unless +zeropinev is given (0137: an insulin step starts a 'zero' species).
    - 0666: catalysts folded into the rate (+catfold, sbml2kintpack/catfold.py): a fast catalytic line made Kintecus
      lose the slow decay of its catalyst (KINTECUS_ISSUES 43).
    - 0246: the 20,654-character rate as S[LUA;1] (+luarate) after two converter fixes: sqrt(x^2) is written abs(x),
      and g*(1/g + a) is written 1 + g*a in Lua rates (it was 0*inf at g = 0).
    - 0336: the reference now holds the 18 species; the SBML parameter I runs to -1e164 without affecting any of them.
    - 0373: Accuracy 1e-10, reference-spread PASS (above).
    - 0137: -INT:5:10:0 (DASPK non-negativity enforcement off). After the insulin is removed the receptor
      species decay toward 0; with enforcement on Kintecus crawled (projected 87 h); off, 440 s and 0.0002%.
    kintcheck.py reads Kintecus's 3-digit exponents written without the E (0.253420+211; KINTECUS_ISSUES 45).
    Added 2026-12-15 (1 more SUCCESS, 1059 in all): 0541 Yugi2014 insulin/PFKL signalling, now PASS at 0.00055%
    (-INT:5, 80 s; -INT:1 0.00048%; the SciPy run of the deck 0.88%). The duration is now 0-60 min, the span of
    Figure 6C that BioModels curated the model against (the SED-ML is only the generic 0-10 default). Over the
    automatic 3000 the inputs drive PEP through -0.633 at t = 602, where the PFKL rate's factor 1/(PEP + 0.633) is a
    true division by zero in the SBML: Kintecus stopped there on every integrator and -cfloor/-y setting, and
    libRoadRunner failed at rtol 1e-10. Over 0-60 libRoadRunner runs at rtol 1e-10 (new reference). Removed from
    SLOW_JOBS.csv. libRoadRunner's F1,6BP peaks at 132 uM (the curated figure, read by eye, about 127).
    Added 2026-12-14 (1 more SUCCESS, 1058 in all): 0215 Schulz2009 Th1 differentiation, now PASS at 0.00049%
    (-INT:5, 3.5 s; the SciPy run of the deck 6e-07%). The duration is now 0-120 h, the span of Figure 3D that
    BioModels curated the model against; the entry's SED-ML is only the generic 0-10 default, so 30000 had been picked
    from the dynamics, and over 30000 h the T-bet/receptor feedback grows without bound (1e229) after the antigen
    switches off at 34 h. New libRoadRunner reference over 0-120 h (it reproduces Figure 3D); deck unchanged. Removed
    from SLOW_JOBS.csv.
    Added 2026-12-14 (1 more SUCCESS, 1057 in all): 0056 Chen2004 budding-yeast cell cycle, now PASS[2] at 0.0005%
    (was FATAL #167 at t = 4). Its 4 state-triggered events run in EVENTS.LUA (-LUA:EVENTS.LUA:EV, -INT:1, 98 s).
    The converter now has a variant flag +keeproot (sbml2kintpack, release_settings.csv; off unless named): square
    roots are kept whole while rates are cancelled and expanded. Without it sympy multiplied the Goldbeter-Koshland
    radicand (Vi - Va + Ja*Vi + Ji*Va)^2 - 4*(Vi - Va)*Ji*Va out into a polynomial in the species, whose rounding went
    below 0 at t = 4.45 (sqrt -> NaN). The shorter lines also drop the Q1-Q4 species aliases (Q1 = CLB2, Q2 = CLB5,
    Q3 = CLN2, Q4 = MASS; the reference columns are renamed to match). Only 0056 uses +keeproot; the 60 other packs
    with square roots regenerate exactly as with the converter before this change.
    Added 2026-12-14 (1 more SUCCESS, 1056 in all): 0111 Novak2001 fission-yeast cell cycle, now PASS[2] at 0.00099%
    (was 4887%). Its 2 state-triggered events (division when MPF falls to 0.1 halves M; MPF rising above 0.1 re-arms
    the flag) run in EVENTS.LUA, located by Kintecus (-LUA:EVENTS.LUA:EV), with -INT:4 at accuracy 1e-10. slp1 rides
    just below the pole of the IEP activation term (slp1T - slp1)/(slp1T - slp1 + 0.001) (denominator about 6.5e-9);
    -INT:1 at 1e-8 or 1e-10 steps across that pole after the first division and moves the later divisions.
    Added 2026-12-14 (5 more SUCCESS, 1055 in all): the flux-balance models 1046, 1061, 1062, 1063, 1064 (SBML 'fbc',
    no kinetic laws, no time course) are linear programs: maximize c.v subject to S.v = 0, lb <= v <= ub.
    4_linear_programs/tools/fbc2mps.py writes each as a fixed-format MPS file, and Kintecus (build 2026-12-14c or later)
    solves it with -linprog:SOLVER:FILE.mps[:MAXITER] (IMSL DENSE_LP / DLPRS / SLPRS; SOLVER 0 = automatic with
    fallback). All 5 match the reference optimum (SciPy/HiGHS on the SBML) to 4.1e-10 or better, with every species
    balance and bound kept: mark PASS[4], status LP_MATCH. On 1062 and 1063 SLPRS stops with IMSL error 46 (dependent
    rows in the stoichiometric matrix) and the automatic order falls back to DENSE_LP. Details and the rerun .bat:
    4_linear_programs/README_LINPROG.txt.
    Converter update and check (2026-12-27, converter/CONVERTER_CHECK_20261227.txt): formula-set and changing
    stoichiometry, conversion factors, submodels, the rest of the MathML functions, state events, delays and event
    priorities now convert for any SBML file; anything left out is announced as an INCOMPLETE CONVERSION. All 1058 packs
    rebuild as before (1042 identical, 16 rerun). SBML Test Suite run in Kintecus itself against the official answers:
    1392 pass, 4 more match but have a variable that could not be compared, 120 wrong with a warning, 9 refused, 4 stop
    with an error, 294 have nothing to run; none is wrong without a warning. (Corrected 2026-12-29; the first count, 1382,
    left some variables out.) To run it on Windows: sbml_test_suite\RUN_SBML_TEST_SUITE.bat (README_TEST_SUITE.txt there).
    Earlier converter check (2026-12-14, converter/CONVERTER_CHECK_20261214.txt): all 1058 packs rebuilt from their original
    SBML; 1042 identical to the released packs, the other 16 written differently and rerun in Kintecus with the same
    results (0775 better: 0.0003%). 0338/0339 release settings corrected (+zeropinev) so they rebuild as released.
    SBML Test Suite (1823 cases): 780 decks match libRoadRunner within 0.1%; the gaps (conversion factors,
    stoichiometry set by initial assignments, ...) are listed there. Xor with 3 or more arguments fixed.
    Marks (2026-12-10): every PASS/FAIL carries [1] when libRoadRunner cannot simulate the SBML, runs it only at its
    default tolerances (0288, 0451, 0540) or gives no converged result (0286), [2] when the SciPy run of the same deck cannot run or does not reproduce the SBML within 4%,
    [1,2] for both; COMPLETED[3] means Kintecus ran but there is nothing to compare; [4] (2026-12-14) a linear program
    solved by Kintecus -linprog whose optimum matches the reference. Counts (2026-12-29): PASS 926, PASS[1] 1,
    PASS[2] 115, PASS[1,2] 12, PASS[4] 5; FAIL[2] 2, FAIL[1,2] 2; no pack 9. Column 'result' in
    FINAL_RESULTS_TABLE.csv / results_detail.csv; the note is at the bottom of each table and sheet.
    Laptop runs (James, 2026-12-10): -INT:1 at accuracy 1e-8 finishes 0469-0473, 0496, 0497 in 82-205 min and matches
    the SBML to 0.00046% (0496) and 0.0005% (0497), checked here against libRoadRunner over every output species; these
    -INT:1 runs are now the recorded results (-INT:4 stays the fast alternative). 0541 was within 0.0015% when it hit
    the 4 h cap at t=602 of 3000 (projected 14401 s): rerun it with a longer cap.
    Integrator settings (2026-12-09): 0496 and 0497 pass on DVODE (-INT:4) at accuracy 1e-12 in about 75 s (0.88%,
    0.86%; -INT:1 projected 1.5 h, -INT:5 stalls at t = 0); their error falls with the accuracy (5.06/3.16% at 1e-8,
    2.66/1.24% at 1e-10). 0469-0473 finish on -INT:4 in about 30 s but are flat at their curated settings (nothing
    changes over 0-10), so they count as 'runs, nothing changes'. A sweep of DVODE and DASPK settings (manual pages
    63-65) on 0144, 0215, 0235, 0336, 0608, 0611, 0627, 0666 found no other pass; 0215 and 0235 are correct as far
    as they ran on -INT:4:1:23 and -INT:4:1:10 and were in SLOW_JOBS.csv with those switches (0215 passes since 2026-12-14 over 0-120 h).
    Converter fixes (2026-12-09, second round): 10 more packs pass. 0849: division by a constant zero parameter is
    evaluated as IEEE inf like libRoadRunner (was a crash). 0703: a kinetic law's local parameter (KUI) no longer
    leaks into a global assignment rule expanded inside it (was 27% off). 0081: a stoichiometry of 1.666e-18 was
    taken for 0 (was 7811% off). 0531, 0532, 0555, 0561, 0566, 0567: outputs that are explicit formulas of time
    (no reactions to convert) become states with d/dt = the exact derivative of the formula. 0632 converts again
    (nothing changes at its curated settings). Not converter errors: 0373, 0376, 0682 (references not converged:
    libRoadRunner at rtol 1e-12 differs from them by 89-99%), 0374, 0375 (phase-sensitive oscillators), 0286 (a
    molecule-count model for stochastic simulation; unphysical deterministically), 0673 and 1008 (no time course).
  * Long rates (since 2026-11-06): a rate law the SBML writes in factored form ((1+a/Ka)(1+b/Kb)...) is kept in
    that form (sympy's cancel/expand used to multiply such laws out to 5,000-20,000 characters); a rate that is
    still longer than the 2,153-character field and is a sum (or a factor times a sum) is written as several lines
    with the same reactants and products, each carrying part of the rate (rates add, so this is exact).
  * A reaction id used inside another expression is that reaction's rate (its kinetic law); constants beyond
    the double range (e.g. exp(3800) inside a switch) are written as +-1e308, which is what IEEE arithmetic in
    Kintecus gives; a time trigger whose threshold the events themselves change (time >= t_int*cups + t_lag,
    cups = cups + 1) is unrolled like the time-only events below.
  * Step functions, signs and exp() (since 2026-11-07; why the slow jobs were slow). Kintecus USER has no
    conditionals, so SBML piecewise/relations on the state are written with H(z) = (z/(abs(z)+1e-300)+1)/2.
    That step, and max(z,0) = (z+abs(z))/2, are now kept as one factor while rates are simplified; before,
    sympy multiplied them out into terms of size ~1/|z| on separate lines that cancel, so near the switch
    point the rate was rounding noise and the integrators crawled (deck round trip through CVODE: 158,707 steps
    for BIOMD0000000603 against 1,767 for the SBML; now 1,832). Terms of opposite sign that depend on the same
    species stay one rate instead of separate (signed) lines; exp() is kept whole (sympy wrote exp(3800-4t) as
    1e308*exp(-4t), which overflows to inf/NaN); conditions on time alone (daily light windows with
    floor(time/24), time - c >= 0, i == k) become switch species with Time/value pairs; and a negative
    product of a sum is printed -1*(a+b), not -1*a+b. Packs kept from before this change are rebuilt the old
    way by sbml2kintpack (release_settings.csv variant "...+pre1107").
  * Events that depend only on time (since 2026-11-05): triggers built from time, constants and variables that
    only the events themselves change - time windows ((time > 50) && (time <= 300)), periodic doses written with
    % or floor ((time - t1) % P == 0), self-resetting clocks (Day = Day + 24), exact instants (time == 20) - are
    unrolled by an exact discrete simulation (piecewise-affine triggers: breakpoints of floor/% and the root of
    each relation inside each segment) into their firing times up to the end time, and written as -SET/-ADD
    Time/value pairs. 20 models; firing times checked against libRoadRunner. Events whose triggers use a
    continuously changing variable (thresholds on concentrations), delays, or values taken from the state at
    the firing time are still not converted (they need event handling inside Kintecus).
  * Non-integer reactant stoichiometry (since 2026-10-31): a coefficient up to 4 is written as a Kintecus
    coefficient ('0.25CaER+...': Kintecus uses [CaER]^0.25 in the rate and consumes 0.25 x rate), and the USER
    rate is divided by [CaER]^0.25 to match. A larger one (e.g. 2923.98) is consumed on its own line
    ('X+S[USER;...:(n*rate/cX)]==>sink') so [X]^n never over- or underflows.
  * Rate order different from the stoichiometry (since 2026-11-01). Kintecus ties a reactant's order to its
    coefficient; when the SBML rate is not proportional to [A]^n, A is consumed on its own line:
    first order in A -> 'A+S[USER;n*rate/cA]==>sink'; zero order in A -> 'source+S[USER;-n*rate]==>A' (a signed
    line, exactly as the SBML, so A may go below zero where the SBML's does; such packs also get -INT:5:10:0).
    Rates where no term is proportional (lin-log kinetics) are written once, signed. This replaced the
    divided form rate*[A]/([A]+1e-30), whose on/off switch at [A] ~ 1e-30 stalled the integrators, and the
    huge powers ((cA+1e-30)^99) behind FATAL #167. Time conditions inside SBML assignment rules now become
    0/1 switch species (Constant Files) like the others, not abs() step functions.
    Where the new deck does worse, run_model also tries the deck written before 11-01 and keeps the better one.
  * Variables the SBML takes below zero (membrane potentials, deviations from basal, species of models whose
    published rates let them go negative; detected from the libRoadRunner run, more than 0.1% of the peak):
    Kintecus integrates X_o = X + shift (shift = 1-2-5 step >= 2 x |min|, so X_o stays positive), rates use
    (cX_o-shift), and the output-only species X = OUTC[X_o;-shift*source] gives the value itself (CONC.TXT, the
    plots and the references use X). The SPECIES comments give the shift. If X is a concentration, the
    published model is defective (it lets X go negative).
  * No NULL: an inflow is written source==>X and an outflow X==>sink, with source and sink held constant at
    1.0 in SPECIES.DAT (an SBML species named Source or Sink becomes Source1 / Sink1).
  * PARM.DAT sampling interval and maximum integration time are rounded up in the 10th digit, so Constant
    File changes land exactly on their event times (KINTECUS_ISSUES 12).
  * Species never changed by a reaction are pinned with SPECIES.DAT column 7.
  * Time events -> Constant File profiles (pinned, -SET or -ADD); conditions on time -> 0/1 switch species.
    State-triggered events, delays, algebraic rules and variable compartments are NOT converted and are
    listed in the notes.
  * Entries whose SED-ML was only an auto-generated placeholder got a duration chosen from the dynamics.
