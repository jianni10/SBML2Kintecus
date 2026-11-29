--[[
 enzyme_pert.lua : Lua version of the Constant File used in
 Enzyme_pertub_test2.xlsm
 --
   It adds 0.03 M to species S at t = 699 s
   and       0.05 M to species S at t = 1100 s.
 --
 IMPORTANT: for this run set the Constant File column of S to "No",
 otherwise S is perturbed twice (once by the Constant File, once by Lua).
 --
 How Kintecus calls this script
 ------------------------------
   init(K)              once, before the run starts
   step(K, icall, irxn) during the run
 --
   K      the table Kintecus passes in:
            K.time      current time (s)
            K.conc[i]   concentration of species i
            K.idx["S"]  the number i of species "S"
   icall  tells the script WHERE in Kintecus the call comes from:
            1 = outside the integration (where Constant Files are applied)
            2 = inside the integration, from a reaction with S[LUA;n]
            3 = reserved for future use
   irxn   the number n from S[LUA;n] (icall = 2). It is 0 for icall = 1.
 --
 Timing: icall = 1 comes after the output at time t is written and before
 Kintecus integrates from t to t+dt. So the CONC row at t = 699 still shows
 the old S; the jump shows up in the next row (the same for 1100).
 Kintecus must call the script AT each time in TIMES (the integrator stops
 there). If it is called later, the entry is applied late and a WARNING
 is printed; if it is called earlier, nothing is applied yet.
]]
 --
 ------------------------------------------------------------------------
 -- The perturbation data: one time and one value per entry.
 -- Change, add or remove entries here. What is done with each value
 -- is up to you (here it is added to S, see step()).
 ------------------------------------------------------------------------
local SPECIES = "S"                 -- species to perturb
local TIMES   = { 699,  1100 }      -- times (s), in increasing order
local VALUES  = { 0.03, 0.05 }      -- amount (M) to add at each time
 --
local iS      = nil                 -- number of species S (set in init)
local nextp   = 1                   -- next entry in TIMES not yet applied
 --
 --
 ------------------------------------------------------------------------
 -- init(K): called once before the run.
 -- Look up the species number here, so step() does not search by name
 -- every time it is called.
 ------------------------------------------------------------------------
function init(K)
  iS = K.idx[SPECIES]
  if not iS then
    error("species " .. SPECIES .. " is not in the model")
  end
  print(string.format("[lua] %d perturbation(s) of %s loaded", #TIMES, SPECIES))
end
 --
 --
 ------------------------------------------------------------------------
 -- step(K, icall, irxn): called by Kintecus during the run.
 ------------------------------------------------------------------------
function step(K, icall, irxn)
 --
  ----------------------------------------------------------------------
  -- icall = 1 : perturbations, outside the integration.
  -- Here the script MAY change K.conc. It returns
  --   1 if it changed something (Kintecus then restarts the integrator)
  --   0 if nothing changed
  ----------------------------------------------------------------------
  if icall == 1 then
    local changed = 0
    -- apply every entry whose time has been reached
    -- (the small tolerance allows for round-off in K.time)
    while nextp <= #TIMES and K.time >= TIMES[nextp] - 1.0e-9 * math.max(1.0, TIMES[nextp]) do
      if K.time > TIMES[nextp] + 1.0e-9 * math.max(1.0, TIMES[nextp]) then
        print(string.format("[lua] WARNING: entry for t=%g applied late, at t=%g " ..
                            "(Kintecus did not call the script at t=%g)",
                            TIMES[nextp], K.time, TIMES[nextp]))
      end
      local old = K.conc[iS]
      K.conc[iS] = old + VALUES[nextp]
      print(string.format("[lua] t=%g  %s: %.6g -> %.6g", K.time, SPECIES, old, K.conc[iS]))
      nextp   = nextp + 1
      changed = 1
    end
    return changed
 --
  ----------------------------------------------------------------------
  -- icall = 2 : a reaction written with S[LUA;n] in the model, e.g.
  --     1  0  0  OH+H2+S[LUA;1]==>H2O+H
  -- Called inside the integration, like a USER function. irxn = n.
  -- Return the rate constant for reaction n; Kintecus multiplies it by
  -- the reactant concentrations, as it does for USER.
  -- Only READ K here (K.time, K.conc): these are the integrator's trial
  -- values, so do not change them. Always return a number.
  --
  -- (Not used by this model yet. Example for S[LUA;1]:)
  --   if irxn == 1 then
  --     return 1.0e8 * math.exp(-K.time / 500.0)
  --   end
  ----------------------------------------------------------------------
  elseif icall == 2 then
    error(string.format("no rate is defined in this script for S[LUA;%d]", irxn))
 --
  ----------------------------------------------------------------------
  -- icall = 3 : reserved for future use. Nothing to do yet.
  ----------------------------------------------------------------------
  elseif icall == 3 then
    return 0
 --
  ----------------------------------------------------------------------
  -- any other icall is a mistake: stop the run with a message
  ----------------------------------------------------------------------
  else
    error(string.format("step() called with icall=%s (must be 1, 2 or 3)", tostring(icall)))
  end
end
