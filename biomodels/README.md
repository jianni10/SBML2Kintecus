# BioModels → Kintecus: 1,072 curated SBML models, converted and verified

Every curated [BioModels](https://www.ebi.ac.uk/biomodels/) entry converted to a Kintecus `.kintpack`, run in
Kintecus V2027 and compared with the original SBML simulated by [libRoadRunner](https://libroadrunner.org/).

| | Models |
|---|---|
| Curated entries | 1,072 |
| `.kintpack` files written | 1,053 |
| **SUCCESS** — Kintecus within 4% of the SBML (or within libRoadRunner's own spread, 4 bursting models) | **1036** |
| … of which within 0.1% | 1009 |
| Deck reproduces the SBML (independent check), Kintecus too slow | 4 |
| Off, partial, or no SBML reference to check against | 13 |
| No pack (nothing convertible / converter error) | 19 |

Match error = max over species of |Kintecus − SBML| / peak of that species. Status as of 2026-12-10.

Every PASS/FAIL now carries marks: **[1]** libRoadRunner fails on the SBML, **[2]** the SciPy run of the same deck cannot run or misses by more than 4%, **[1,2]** both; **COMPLETED[3]** = Kintecus ran, nothing to compare. Breakdown: PASS 913, PASS[1] 8, PASS[2] 103, PASS[1,2] 12 · FAIL 3, FAIL[2] 11, FAIL[1,2] 3 · no pack 19. See the `result` column and the note at the bottom of each table.

**Kintecus itself is not included.** It is copyrighted, proprietary software; get it from
[kintecus.com](http://www.kintecus.com/). The packs need the build of 2026-11-05 08:40:46 or later
(Time/value-pair Constant Files); the 95 packs whose rate laws use time read Kintecus `TIME` in their USER
functions and need the 2026-11-23e build (md5 `88f7fe5e…`) or later. The 41 packs whose SBML events run in a Lua
script (`EVENTS.LUA`, switch `-LUA:EVENTS.LUA:EV`: Kintecus locates each event during the integration) need the
Lua event-location build of 2026-12-03 (md5 `6aee4d3e…`) or later. The 10 packs whose rate laws are too long for a
Kintecus `S[USER]` expression take those rate constants from a Lua script (`S[LUA;n]` lines, `RATES.LUA`, switch
`-LUA:RATES.LUA:EV`) and need the build of 2026-12-08b (md5 `e93dddff…`) or later. So do the 7 packs whose SBML
uses `delay()` (0024, 0025, 0034, 0154, 0155, 0196, 0841): each delayed rate is an `S[LUA;n]` line, and the Lua script
keeps the solution at Kintecus's accepted steps and returns the delayed value by cubic interpolation.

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
  ([`plots/PLOT_INDEX.csv`](plots/PLOT_INDEX.csv)).
* [`README.txt`](README.txt) — the full release notes, conversion conventions and known Kintecus issues
  ([`KINTECUS_ISSUES.txt`](KINTECUS_ISSUES.txt)).

## Layout

| Folder / file | What it is |
|---|---|
| `1_success_under_4pct/` | packs that match the SBML to under 4% |
| `2_deck_verified_kintecus_too_slow_or_differs/` | deck verified, Kintecus too slow or stops |
| `3_off_partial_or_unverified/` | everything else that has a pack |
| `references/` | libRoadRunner reference time courses (CSV) used by `kintcheck.py` |
| `sbml2kintpack/` | **converter**: `sbml2kintpack.py` + `MAKE_KINTPACK.bat` (SBML → .kintpack); uses `sbml2kin_batch.py` and `release_settings.csv` |
| `converter/` | the batch pipeline that built and verified the collection (`run_model.py`, `gen_refs.py`, `deck_sim.py`, …) |
| `runkintpack/` | run a `.kintpack` in Kintecus from the command line |
| `kintpack2sbml/` | convert a `.kintpack` back to SBML |
| `kintcheck.py` | runs packs in Kintecus and compares with `references/` |
| `RUN_ALL_CHECKS.bat` | re-run every pack on your PC and compare with the SBML |
| `RUN_SLOW_JOBS.bat` | run the packs that were too slow here, without a time limit ([`SLOW_JOBS_README.txt`](SLOW_JOBS_README.txt)) |
| `RUN_REGRESSION.bat` | after a Kintecus change: re-run the passing packs and list any that now fail |
| `repros/` | small decks that reproduce Kintecus issues |

## Converting your own SBML

```bat
cd sbml2kintpack
MAKE_KINTPACK.bat path\to\model.xml
```

or `python sbml2kintpack.py model.xml --kintecus C:\Kintecus\Kintecus.exe`. Needs Python 3.8+ with
`python-libsbml`, `libroadrunner`, `sympy`, `numpy`. For a BioModels entry the duration, sampling, switches,
accuracy and deck variant of the verified pack are taken from `release_settings.csv`, so converting any of the
1036 SUCCESS models from its original SBML gives the verified deck. Other SBML is converted the same way but is
not verified — check the pack description's conversion notes and "NOT converted" list.

## Checking a Kintecus build

```bat
RUN_REGRESSION.bat                         :: all passing packs
RUN_REGRESSION.bat --only BIOMD0000000535  :: selected models
```

Writes `regression_report_FAILED.csv`: packs that passed when built and now fail (FAILED) or pass with an error
more than 10× larger (WORSE).
