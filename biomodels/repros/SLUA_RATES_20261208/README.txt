S[LUA;n] rate constants (Kintecus build 2026-12-08b, md5 e93dddff..., or later)

  1  0  0  S+S[LUA;1]==>P      rate constant VMAX/(KM+[S]) from ex3_rates.lua (Michaelis-Menten)
  1  0  0  P+S[LUA;2]==>Q      rate constant K0*exp(-t/TAU) from ex3_rates.lua
  0.002 0 0  Q==>S             ordinary line
S = 0.06, P = Q = 0; 0..1800 s, sampling 1.

Run:  Kintecus.exe -ig:mass -INT:5 -obeymaxint -LUA:ex3_rates.lua:EV   (also -INT:1, -INT:2, -INT:4)
Expected: scipy_reference.csv (SciPy Radau, rtol 1e-12). At 1800 s: S = 0.000262845, P = 0.0573546,
Q = 0.00238258. Build 2026-12-08b: max |Kintecus - SciPy| = 8.7e-05% of peak on all four integrators.
Changing MODEL.DAT's last line to 'Q+S[LUA;3]==>S' (an id the script does not define) stops the run at t = 0
with the script's message "no rate is defined for S[LUA;3]".
