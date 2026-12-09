 -- ex3_rates.lua : rate constants computed by Lua during the integration (icall = 2)
 -- Model lines that use it (Kintecus multiplies the returned value by the
 -- reactant concentrations, as for any rate constant):
 --     1   S+S[LUA;1]==>P        Michaelis-Menten: rate = VMAX*[S]/(KM+[S])
 --     1   P+S[LUA;2]==>Q        k(t) = K0*exp(-t/TAU), decays with time
 -- The 1 in the rate-constant column is ignored for S[LUA;n] lines.
 --
local VMAX, KM = 2.0e-4, 0.01      -- for S[LUA;1]
local K0,  TAU = 1.0e-3, 500.0     -- for S[LUA;2]
local iS = nil
 --
function init(K)
  iS = K.idx["S"]
end
 --
function step(K, icall, irxn)
  if icall == 2 then
    --  K holds the integrator's trial values: read it, never change it.
    if irxn == 1 then
      return VMAX / (KM + K.conc[iS])
    elseif irxn == 2 then
      return K0 * math.exp(-K.time / TAU)
    end
    error(string.format("no rate is defined for S[LUA;%d]", irxn))
  end
  return 0
end
