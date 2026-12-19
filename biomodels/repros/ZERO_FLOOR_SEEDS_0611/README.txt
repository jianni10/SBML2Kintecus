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

STATUS 2026-12-14 (builds 2026-12-13d and 2026-12-14c): PARTLY FIXED. New switch -cfloor:VALUE:MODE (default 1e-55, mode 2):
  mode 0 old behavior (|c| < VALUE -> VALUE); 1 set to 0; 2 raise to VALUE but keep an exact 0 at 0.
  This deck, max E over 0..10 s (exact: 0):
    -INT:1 (default)                      2.0E-43   does not take off
    -INT:1 -cfloor:1e-40:1                0         (mode 1 with VALUE >= ~1e-70 clears the integrator noise)
    -INT:5 (default)                      1.0       still takes off
    -INT:5 -cfloor:1e-100:1               4.8E-42
  The remaining E comes from integrator noise of about 2e-80 that scales with -y, not with VALUE; mode 2 lifts it to
  VALUE. Mode 1 as the default stalls 0424, 0565, 0578, 0994 (-INT:1), so the default stays mode 2 and BIOMD0000000611
  keeps its +zeropin workaround. All 1050 packs give the same results as before on build 2026-12-13d.
