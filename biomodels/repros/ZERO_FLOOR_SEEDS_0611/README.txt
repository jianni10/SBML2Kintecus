ZERO_FLOOR_SEEDS_0611 - a species that should stay exactly 0 is raised to 1e-55 and then grows (found 2026-12-11)
Kintecus build 2026-12-08b. Run deck\ with:  Kintecus -ig:mass -INT:5 -obeymaxint     (0..10 s, sampling 1)

    A + E ==> 2E    k = 1000      A = 1, E = 0
    B ==> C         k = 1         B = 1, C = 0
E starts at exactly 0, so the first line has zero rate and E must stay 0 (A stays 1) for the whole run.

Kintecus:   t = 0.16 s  E = 1.5E-26;   t = 0.33 s  E = 1.0, A = 1.6E-09;   then A = 1E-55.     WRONG
After the first step E is 1E-55 instead of 0 (the same 0.100000E-54 shows up wherever a value should be 0), and the
autocatalytic line multiplies it. -y0 does not change this. With -INT:1, E shows 1E-55 and values up to 2E-43 but
does not take off in 10 s; without the second line E stays at 1E-55 with both integrators.
Suggested fix: keep a value of exactly 0 at 0 (apply the lower bound only to values that are not 0), or make the
floor 0 when -y0 is given.

BioModels: BIOMD0000000611 has 9 species that stay exactly 0 in the SBML and feed each other autocatalytically; in
Kintecus they took off from 1E-55 (1.3e7% off). Pinning them at 0 (converter variant +zeropin) gives PASS 0.0005%.
