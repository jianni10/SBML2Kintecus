Lua build of 2026-11-28 (md5 30ef0beb5bbfe8a37d88124bfbc48587), run under Wine 9.0 with -i.

1_numeric_spacing  (your enzyme example, Enzyme_pertub_test3_lua_script_run.xlsm)
   Kintecus -ig:mass -LUA:enzyme_pert.lua:lua_times.txt   -> correct: 1802 rows, S jumps at 700 and 1101,
                                                             identical to the workbook's CONC sheet (2e-16)
   Kintecus -ig:mass -LUA:enzyme_pert.lua:1               -> 13 rows only (0, 245, 297, 378, 522, 1800 ...),
   (also :0.5 and :7, with or without -obeymaxint)           the sampling interval is ignored and the script
                                                             is never called at 699/1100 (S never jumps)
   A time-list file works, but takes at most 10000 times ("more than 10000 time values"). For SBML events
   called every sampling/10 or finer, 10000 is the limit that decides accuracy (see below).

2_INT5_hang  (A ==> Y at rate [P]; script t.lua; lt.txt = 0.1, 0.2, ... 10.0; sampling 0.5, 10 s)
   Kintecus -ig:mass -INT:5 -LUA:t.lua:lt.txt  -> hangs at t = 1.6: DASPK-- TOUT (=R1) TOO CLOSE TO T (=R2)
                                                  R1 = R2 = 0.16D+01, repeated without end
                                                  (305,534 times in 2 minutes)
   Kintecus -ig:mass -INT:1 -LUA:t.lua:lt.txt  -> runs, 103 rows
   Every one of 35 SBML event packs stalls the same way on -INT:5 (same message), so -INT:5 cannot be used
   with a dense Lua time list yet.

3_pinned_species  (same deck: P pinned at 1 in the Constant File column, Q not pinned)
   t.lua sets P = 3 and Q = 7 once at t >= 5. Q stays 7. P goes back to 1 after one interval
   (A decays at rate 3 for one 0.1 s step only). If that is intended (pinned = constant), the converter
   writes event-changed variables unpinned, which is what it does now.

4_times_skipped  (deck of BIOMD0000000493, script noop.lua: step() always returns 0)
   -LUA:noop.lua:LUATIMES.TXT        times 0.3000000003, 0.6000000006, ... (k x 3.000000003/10, the sampling
                                     interval in PARM.DAT is 3.000000003)
                                     -> only 8 rows: 0, 0.3, 0.6, 0.9, 1.2, then 1017.29 and 3000. After 4 calls
                                        Kintecus no longer stops at the listed times and ignores -obeymaxint.
   -LUA:noop.lua:LUATIMES_clean.txt  times 0.3, 0.6, ... -> 10002 rows, correct.
   Without -LUA: 1002 rows, correct. The script plays no part (noop.lua). 7 of my 35 event packs hit this
   before I switched to clean times.

5_time_zero  (same deck, list starting with 0)
   -LUA:noop.lua:LUATIMES0.txt  -> repeats the t = 0 row without end (stopped after 60 s).

-INT:4 (DVODE) stalls like -INT:5 with a dense Lua time list, at the same simulated times (all 21 packs tried),
also when every Lua time is shifted by half a spacing so that none is near an output time.

init(K) is first run at the first listed time, so it cannot see the t = 0 state; the event scripts now carry the
t = 0 trigger values (worked out by the converter from the deck's initial values).
