CATALYST_CANCEL_0666 - a slow change of a catalyst is lost next to a fast catalytic line (found 2026-12-11)
Kintecus build 2026-12-08b. Run each folder with:  Kintecus -ig:mass -INT:1 -obeymaxint   (-INT:5 gives the same)

All three decks are the same chemistry, 0..1800 s:
    D ==> sink          k = 1.92527e-5 /s     (D starts at 1.25e-10 M)
    X + D ==> Y + D     k = 1e10              (D is a catalyst: on both sides)
    source ==> X        k = 100               (X starts at 120000 M; source is constant at 1)
D only decays:  D(t) = 1.25e-10 * exp(-1.92527e-5 t)  ->  1.2457e-10 at 180 s, 1.2074e-10 at 1800 s.

A_decay_line_first   D==>sink is line 1.   D stays at 1.250000E-10 for the whole run.   WRONG
B_decay_line_last    same lines, D==>sink moved to the end.   D decays correctly.
C_catalyst_folded    line 2 written  X+S[USER;cD:(1e10*cD)]==>Y  (D taken off both sides).   D decays correctly.

What seems to happen: the catalytic line adds -r and +r to D's rate of change (r is about 100 M/s here). The decay
term is about 2.4e-15 M/s, far below the rounding of 100, so when it is added before the two catalytic terms it
is lost: (-2.4e-15 - 100) + 100 = 0. Added after them it survives. The order of the lines decides the answer.
Suggested fix: when a species is on both sides of a line with the same coefficient, give it no rate-of-change term
from that line (net stoichiometry), and/or add each line's net change once.

BioModels: BIOMD0000000666 (Dabrafenib, 1.25e-10 M, catalyst of a fast bRaf line) went from 99.2% off to PASS
0.0005% with the workaround of C applied to its one Dabrafenib line (catfold.py).

STATUS 2026-12-14 (builds 2026-12-13d and 2026-12-14c): unchanged (the slow decay is still lost unless the decay line
comes last or the catalyst is folded into the rate). BIOMD0000000666 keeps its +catfold workaround and passes.
