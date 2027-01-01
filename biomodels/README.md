# BioModels → Kintecus: 1,072 curated SBML models, converted and verified

Every curated [BioModels](https://www.ebi.ac.uk/biomodels/) entry converted to a Kintecus `.kintpack`, run in
Kintecus V2027 and compared with the original SBML simulated by [libRoadRunner](https://libroadrunner.org/).

| | Models |
|---|---|
| Curated entries | 1,072 |
| `.kintpack` files written | 1,058 |
| Linear programs (flux-balance models, `.mps`) solved by Kintecus `-linprog` | 5 |
| **SUCCESS** — Kintecus within 4% of the SBML (or within libRoadRunner's own spread, 5 bursting models), plus the 5 linear programs whose optimum matches | **1059** |
| … of which within 0.1% | 1030 |
| Deck reproduces the SBML (independent check), Kintecus too slow | 0 |
| Off, partial, or no SBML reference to check against | 4 |
| No pack (nothing convertible / converter error / not SBML) | 9 |

Match error = max over species of |Kintecus − SBML| / peak of that species. Status as of 2026-12-29. libRoadRunner simulates 1,042 of the 1,063 SBML models as published, and 5 more once the `fast` flags it does not support are removed; Kintecus passes 1,059 (1,054 packs + 5 linear programs).

Every PASS/FAIL now carries marks: **[1]** libRoadRunner cannot simulate the SBML, runs it only at its default tolerances (0288, 0451, 0540) or gives no converged result (0286), **[2]** the SciPy run of the same deck cannot run or misses by more than 4%, **[1,2]** both; **COMPLETED[3]** = Kintecus ran, nothing to compare; **[4]** = linear program solved by Kintecus `-linprog`, optimum matches the reference. Breakdown: PASS 926, PASS[1] 1, PASS[2] 115, PASS[1,2] 12, PASS[4] 5 · FAIL[2] 2, FAIL[1,2] 2 · no pack 9. See the `result` column and the note at the bottom of each table.

**Kintecus itself is not included.** It is copyrighted, proprietary software; get it from
[kintecus.com](http://www.kintecus.com/). The packs need the build of 2026-11-05 08:40:46 or later
(Time/value-pair Constant Files); the 95 packs whose rate laws use time read Kintecus `TIME` in their USER
functions and need the 2026-11-23e build (md5 `88f7fe5e…`) or later. The 44 packs whose SBML events run in a Lua
script (`EVENTS.LUA`, switch `-LUA:EVENTS.LUA:EV`: Kintecus locates each event during the integration) need the
Lua event-location build of 2026-12-03 (md5 `6aee4d3e…`) or later. The 10 packs whose rate laws are too long for a
Kintecus `S[USER]` expression take those rate constants from a Lua script (`S[LUA;n]` lines, `RATES.LUA`, switch
`-LUA:RATES.LUA:EV`) and need the build of 2026-12-08b (md5 `e93dddff…`) or later. So do the 7 packs whose SBML
uses `delay()` (0024, 0025, 0034, 0154, 0155, 0196, 0841): each delayed rate is an `S[LUA;n]` line, and the Lua script
keeps the solution at Kintecus's accepted steps and returns the delayed value by cubic interpolation.

**Added 2026-12-15 (1 more SUCCESS, 1059 in all): BIOMD0000000541** (Yugi2014 insulin/PFKL signalling) now passes at
0.00055% (`-INT:5`, 80 s; `-INT:1` 0.00048%; the SciPy run of the deck 0.88%), mark PASS. The duration is now 0–60 min, the
span of Figure 6C that BioModels curated the model against (the SED-ML is only the generic 0–10 default). Over the
automatic 3000 the inputs drive PEP through −0.633 at t = 602, where the PFKL rate's factor 1/(PEP + 0.633) is a true
division by zero in the SBML: Kintecus stopped there on every integrator and `-cfloor`/`-y` setting, and libRoadRunner
failed at rtol 1e-10. Over 0–60 libRoadRunner runs at rtol 1e-10 (new reference). Removed from `SLOW_JOBS.csv`.
libRoadRunner's F1,6BP peaks at 132 µM (the curated figure, read by eye, about 127).

**Added 2026-12-14 (1 more SUCCESS, 1058 in all): BIOMD0000000215** (Schulz2009 Th1 differentiation) now passes at
0.00049% (`-INT:5`, 3.5 s; the SciPy run of the deck agrees to 6e-07%), mark PASS. The duration is now 0–120 h, the span of
Figure 3D that BioModels curated the model against. The entry's SED-ML is only the generic 0–10 default, so 30000 had been
picked from the dynamics; over 30000 h the T-bet/receptor feedback grows without bound (to 1e229) after the antigen switches
off at 34 h. New libRoadRunner reference over 0–120 h (it reproduces Figure 3D); the deck is unchanged. Removed from
`SLOW_JOBS.csv`.

**Added 2026-12-14 (1 more SUCCESS, 1057 in all): BIOMD0000000056** (Chen2004 budding-yeast cell cycle) now passes at
0.0005% (was FATAL #167 at t = 4), mark PASS[2]. Its four state-triggered events run in `EVENTS.LUA`
(`-LUA:EVENTS.LUA:EV`, `-INT:1`, 98 s). The converter has a new variant flag `+keeproot` (off unless named in
`release_settings.csv`) that keeps square roots whole while rates are cancelled and expanded. Without it sympy multiplied
the Goldbeter–Koshland radicand (Vi − Va + Ja·Vi + Ji·Va)² − 4(Vi − Va)·Ji·Va out into a polynomial in the species,
whose rounding went below 0 at t = 4.45 (√ of a negative number → NaN). The shorter lines also drop the Q1–Q4 species
aliases (Q1 = CLB2, Q2 = CLB5, Q3 = CLN2, Q4 = MASS; the reference columns are renamed to match). Only 0056 uses
`+keeproot`; the 60 other packs with square roots regenerate exactly as with the converter before this change.

**Added 2026-12-14 (1 more SUCCESS, 1056 in all): BIOMD0000000111** (Novak2001 fission-yeast cell cycle) now passes at
0.00099% (was 4887%), mark PASS[2]. Its two state-triggered events (division when MPF falls to 0.1 halves M; MPF rising
above 0.1 re-arms the flag) run in `EVENTS.LUA`, located by Kintecus (`-LUA:EVENTS.LUA:EV`), with `-INT:4` at accuracy
1e-10. slp1 rides just below the pole of the IEP activation term (slp1T − slp1)/(slp1T − slp1 + 0.001) (denominator
about 6.5e-9); `-INT:1` at 1e-8 or 1e-10 steps across that pole after the first division and moves the later divisions.

**Added 2026-12-14 (5 more SUCCESS, 1055 in all): flux-balance models as linear programs.** BIOMD0000001046, 1061, 1062,
1063 and 1064 are SBML `fbc` models with no kinetic laws, so there is no time course: each is the linear program
maximize c·v subject to S·v = 0, lb ≤ v ≤ ub. `4_linear_programs/tools/fbc2mps.py` writes them as fixed-format MPS
files and Kintecus (build 2026-12-14c or later) solves them with `-linprog:SOLVER:FILE.mps[:MAXITER]` (IMSL DENSE_LP /
DLPRS / SLPRS; SOLVER 0 = automatic with fallback). All five match the reference optimum (SciPy/HiGHS on the SBML) to
4.1e-10 or better and keep every species balance and bound (mark PASS[4], status LP_MATCH). See
[`4_linear_programs/README_LINPROG.txt`](4_linear_programs/README_LINPROG.txt).

**Converter update and check (2026-12-27):** formula-set and changing stoichiometry, conversion factors, submodels, the
rest of the MathML functions, state events, delays and event priorities now convert for any SBML file, and anything left
out is announced as an INCOMPLETE CONVERSION. All 1058 packs rebuild as before (1042 identical, 16 rerun). The 1823 SBML
Test Suite cases were run in Kintecus itself and compared with the official answers: 1392 pass, 4 more match
but have a variable that could not be compared, 120 are wrong with a warning, 9 are refused, 4 stop with an error, 294 have
nothing to run; none is wrong without a warning. (Corrected 2026-12-29; the first count, 1382, left some variables out.)
Run it yourself on Windows: [`sbml_test_suite/README_TEST_SUITE.txt`](sbml_test_suite/README_TEST_SUITE.txt). See
[`converter/CONVERTER_CHECK_20261227.txt`](converter/CONVERTER_CHECK_20261227.txt).

**Earlier converter check (2026-12-14):** all 1058 packs were rebuilt from their original SBML — 1042 identical to the released
packs, the other 16 written differently and rerun in Kintecus with the same results (0775 improves to 0.0003%). The SBML
Test Suite (1823 cases): 780 decks match libRoadRunner within 0.1%; the SBML features not handled (conversion factors,
stoichiometry set by initial assignments, …) are listed in
[`converter/CONVERTER_CHECK_20261214.txt`](converter/CONVERTER_CHECK_20261214.txt). Xor with three or more arguments fixed.

**Added 2026-12-11 (14 more SUCCESS, 1050 in all):**
- *Dose-response models* (0673, 1008): no time course, only assignment rules. A dummy reaction `dummyA ==> dummyB`
  keeps Kintecus running and `DOSE.LUA` (`-LUA:DOSE.LUA:1`) sets the next dose of the SED-ML scan every second and
  calculates every assignment rule (`sbml2kintpack/static2kin.py`).
- *Logical (SBML-qual) models* (0562, 0592, 0593): each node is a 0/1 species; `LOGIC.LUA` updates the network
  synchronously once per second, one experiment per input combination (`sbml2kintpack/qual2kin.py`). libRoadRunner
  cannot run SBML-qual; the reference is an independent Python evaluation (exact match), and the steady states match
  the GINsim pictures in the curation notes.
- *Lua events* (0144): the state-triggered division event in `EVENTS.LUA`, Maximum Integration Time 2.
- *Exact zeros* (0611, 0608, 0235): species that stay exactly 0 are fixed at 0 (`+zeropin`/`+zeropinev`); Kintecus
  raises exact zeros to 1E-55 and autocatalytic loops take off (KINTECUS_ISSUES 44, `repros/ZERO_FLOOR_SEEDS_0611`).
- *Catalysts* (0666): folded into the rate (`+catfold`); a fast catalytic line hid its catalyst's slow decay
  (KINTECUS_ISSUES 43, `repros/CATALYST_CANCEL_0666`).
- *Long Lua rate* (0246): `S[LUA;1]` after two converter fixes (`sqrt(x^2)` → `abs(x)`; `g*(1/g+a)` → `1+g*a`).
- *Reference fixes* (0336: species only; 0373: Accuracy 1e-10, reference-spread PASS).
- *Integrator setting* (0137): `-INT:5:10:0`, DASPK non-negativity enforcement off; species decaying toward 0 made it
  crawl (projected 87 h), off it takes 440 s.

**Added 2026-12-10 (17 more SUCCESS):**
- *Variable volumes* (0429, 0570, 0856, 0338, 0339, 0342): a compartment whose size changes (rate rule, assignment
  rule or event) is rewritten before conversion (`sbml2kintpack/vvol.py`). The volume becomes a parameter, its species
  are integrated as concentrations with the dilution term −[S]·(dV/dt)/V, and events that change it keep the amounts.
  0338/0339 also fix 7/11 species that stay exactly 0 in the SBML (`zeropin.py`, variant `+zeropin`). Otherwise an
  integrator's rounding starts their autocatalytic loop.
- *rateOf()* (0696): written out as the variable's rate expression (`rateof.py`).
- *Equality conditions* (0301): `a == b` used to be written as 1/2 when true; it is now exactly 0 or 1.
- *delay()* (7 models, above): libRoadRunner cannot simulate delays. Their references come from
  `converter/ddesim.py` (method of steps, scipy DOP853, rtol 1e-11) via `converter/gen_refs_dde.py`. Radau at rtol
  1e-10 agrees to ≤7e-7%, and with the delays removed ddesim matches libRoadRunner to ≤4e-6% on all 7.
- *Lua event location* (0437, 0408).

## Start here

* [`FINAL_RESULTS_TABLE.csv`](FINAL_RESULTS_TABLE.csv) — one row per model: status, match %, and why it failed
  or how far off it is. Plain-text version: [`FINAL_RESULTS_TABLE.txt`](FINAL_RESULTS_TABLE.txt).
* [`BioModels_Kintecus_Catalog.xlsx`](BioModels_Kintecus_Catalog.xlsx) — the same results with model names,
  descriptions and filters.
* [`plots/`](plots) — Kintecus vs. SBML overlay for every model that ran
  ([`plots/PLOT_INDEX.csv`](plots/PLOT_INDEX.csv)); `PLOT_RESULTS.bat` makes the same plots from your own runs.
* [`README.txt`](README.txt) — the full release notes, conversion conventions and known Kintecus issues
  ([`KINTECUS_ISSUES.txt`](KINTECUS_ISSUES.txt)).

## Layout

| Folder / file | What it is |
|---|---|
| `1_success_under_4pct/` | packs that match the SBML to under 4% |
| `2_deck_verified_kintecus_too_slow_or_differs/` | deck verified, Kintecus too slow or stops |
| `3_off_partial_or_unverified/` | everything else that has a pack |
| `4_linear_programs/` | the 5 flux-balance models as linear programs (`.mps`), their reference optima, Kintecus `-linprog` results and `RUN_LINPROG_CHECKS.bat` |
| `references/` | libRoadRunner reference time courses (CSV) used by `kintcheck.py` |
| `sbml2kintpack/` | **converter**: `sbml2kintpack.py` + `MAKE_KINTPACK.bat` (SBML → .kintpack); uses `sbml2kin_batch.py` and `release_settings.csv` |
| `converter/` | the batch pipeline that built and verified the collection (`run_model.py`, `gen_refs.py`, `deck_sim.py`, …) |
| `runkintpack/` | run a `.kintpack` in Kintecus from the command line |
| `kintpack2sbml/` | convert a `.kintpack` back to SBML |
| `kintcheck.py` | runs packs in Kintecus and compares with `references/` |
| `RUN_ALL_CHECKS.bat` | re-run every pack on your PC and compare with the SBML |
| `RUN_SLOW_JOBS.bat` | run the packs that were too slow here, without a time limit ([`SLOW_JOBS_README.txt`](SLOW_JOBS_README.txt)) |
| `RUN_REGRESSION.bat` | after a Kintecus change: re-run the passing packs and list any that now fail |
| `PLOT_RESULTS.bat` | overlay plots (SBML solid, Kintecus dashed) from your own runs: run `RUN_ALL_CHECKS.bat --keep` first; writes `my_plots\` (uses `plots/plot_results.py`; needs matplotlib, numpy) |
| `RUN_MECHV.bat` | rerun the `-MECHV` test (packs with a non-integer coefficient are skipped) and rebuild the per-model CSV (`mechv/run_mechv.py`; needs pywinpty) |
| `sbml/` | the 1,063 original SBML files the packs were converted from |
| `repros/` | small decks that reproduce Kintecus issues |
| `mechv/` | **separate test**: Kintecus `-MECHV` mechanism validation of every kinetic pack with more than one reaction line and only integer coefficients: 1,012 tested, 1,009 completed, 445 with no violation ([summary](mechv/MECHANISM_VALIDATION_SUMMARY_20261226c.txt), per-model CSV, Kintecus output, exact check in `mechv/scripts/exact_proof.py`); the catalog's Illegal Loops column comes from here. Use a Kintecus build of 2026-12-26 or later: in earlier builds the Case 4 (LP) verdict could change with the run folder. |

## Converting your own SBML

```bat
cd sbml2kintpack
MAKE_KINTPACK.bat path\to\model.xml
```

or `python sbml2kintpack.py model.xml --kintecus C:\Kintecus\Kintecus.exe`. Needs Python 3.8+ with
`python-libsbml`, `libroadrunner`, `sympy`, `numpy`. For a BioModels entry the duration, sampling, switches,
accuracy and deck variant of the verified pack are taken from `release_settings.csv`, so converting any of the
1054 SUCCESS packs from its original SBML gives the verified deck. Other SBML is converted the same way but is
not verified — check the pack description's conversion notes and "NOT converted" list.

## Checking a Kintecus build

```bat
RUN_REGRESSION.bat                         :: all passing packs
RUN_REGRESSION.bat --only BIOMD0000000535  :: selected models
```

Writes `regression_report_FAILED.csv`: packs that passed when built and now fail (FAILED) or pass with an error
more than 10× larger (WORSE).
