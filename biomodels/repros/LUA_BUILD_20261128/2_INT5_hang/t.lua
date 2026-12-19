local iP, iQ, done
function init(K) iP = K.idx["P"]; iQ = K.idx["Q"] end
function step(K, icall, irxn)
  if icall ~= 1 then return 0 end
  if not done and K.time >= 5 then K.conc[iP] = 3; K.conc[iQ] = 7; done = true; return 1 end
  return 0
end
