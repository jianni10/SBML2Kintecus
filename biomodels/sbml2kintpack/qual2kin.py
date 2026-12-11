"""qual2kin.py MID OUTDIR [SBML] : a Kintecus pack for an SBML-qual (logical) model, run with Lua (2026-12-11).
Every node is a Kintecus species holding its level (0/1). A dummy reaction dummyA ==> dummyB keeps Kintecus integrating,
and LOGIC.LUA (-LUA:LOGIC.LUA:1) updates the network once per second (synchronous update: every node takes the value
its transition function gives for the previous state). The run is a series of experiments, one per combination of the
external inputs, each starting with every other node at 0 and lasting STEPS updates; the state at the end of each
experiment is the attractor it reached.
Also writes the reference: the same schedule by an independent Python evaluation of the SBML-qual transitions, plus
an exhaustive list of all steady states (every state checked) to compare with GINsim/BoolNet."""
import csv, itertools, json, math, os, sys, datetime
import numpy as np, libsbml
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # the release folder
src = open(os.path.join(ROOT, "converter", "gen_refs.py")).read()
exec(src[src.index("def fmt("):src.index("def make(")])

MID, OUT = sys.argv[1], sys.argv[2]
STEPS = 30
os.makedirs(OUT, exist_ok=True)
SB = sys.argv[3] if len(sys.argv) > 3 else f"{MID}_url.xml"   # the SBML file (BioModels download)
doc = libsbml.readSBMLFromFile(SB)
M = doc.getModel(); q = M.getPlugin("qual")
nodes = [s.getId() for s in q.getListOfQualitativeSpecies()]
maxl = {s.getId(): (s.getMaxLevel() if s.isSetMaxLevel() else 1) for s in q.getListOfQualitativeSpecies()}
assert set(maxl.values()) == {1}, "Boolean models only"
trans = {}
thr = {}
for t in q.getListOfTransitions():
    assert t.getNumOutputs() == 1
    trans[t.getListOfOutputs().get(0).getQualitativeSpecies()] = t
    for x in t.getListOfInputs():
        if x.isSetId() and x.isSetThresholdLevel():
            thr[x.getId()] = x.getThresholdLevel()
inputs = [n for n in nodes if n not in trans or
          [x.getQualitativeSpecies() for x in trans[n].getListOfInputs()] == [n]]

# --------------------------------------------------------------- Python evaluation (the reference)
def ev(a, L):
    t = a.getType(); k = [a.getChild(i) for i in range(a.getNumChildren())]
    if t in (libsbml.AST_INTEGER, libsbml.AST_REAL, libsbml.AST_REAL_E):
        return a.getValue()
    if t == libsbml.AST_NAME:
        n = a.getName()
        return thr[n] if n in thr else L[n]
    if t == libsbml.AST_CONSTANT_TRUE: return True
    if t == libsbml.AST_CONSTANT_FALSE: return False
    ops = {libsbml.AST_RELATIONAL_EQ: lambda x, y: x == y, libsbml.AST_RELATIONAL_NEQ: lambda x, y: x != y,
           libsbml.AST_RELATIONAL_GEQ: lambda x, y: x >= y, libsbml.AST_RELATIONAL_GT: lambda x, y: x > y,
           libsbml.AST_RELATIONAL_LEQ: lambda x, y: x <= y, libsbml.AST_RELATIONAL_LT: lambda x, y: x < y}
    if t in ops: return ops[t](ev(k[0], L), ev(k[1], L))
    if t == libsbml.AST_LOGICAL_AND: return all(ev(x, L) for x in k)
    if t == libsbml.AST_LOGICAL_OR: return any(ev(x, L) for x in k)
    if t == libsbml.AST_LOGICAL_NOT: return not ev(k[0], L)
    raise ValueError(f"type {t}")


def nxt(L):
    N = {}
    for n in nodes:
        if n not in trans:
            N[n] = L[n]; continue
        t = trans[n]; v = t.getDefaultTerm().getResultLevel()
        for ft in t.getListOfFunctionTerms():
            if ev(ft.getMath(), L):
                v = ft.getResultLevel(); break
        N[n] = v
    return N


combos = list(itertools.product([0, 1], repeat=len(inputs)))
states = []                                     # state index k = experiment * STEPS + step
ends = []
for c in combos:
    L = {n: 0 for n in nodes}
    L.update(dict(zip(inputs, c)))
    states.append(dict(L))
    for s in range(1, STEPS):
        L = nxt(L); states.append(dict(L))
    ends.append(dict(L))
N = len(states)
reached = sorted({tuple(e[n] for n in nodes) for e in ends if nxt(e) == e})
cycles = sum(1 for e in ends if nxt(e) != e)
# exhaustive steady states (every one of the 2^n states)
def evv(a, A):                                   # the same evaluation on numpy arrays (one entry per state)
    t = a.getType(); k = [a.getChild(i) for i in range(a.getNumChildren())]
    if t in (libsbml.AST_INTEGER, libsbml.AST_REAL, libsbml.AST_REAL_E): return a.getValue()
    if t == libsbml.AST_NAME:
        n = a.getName(); return thr[n] if n in thr else A[n]
    if t == libsbml.AST_CONSTANT_TRUE: return True
    if t == libsbml.AST_CONSTANT_FALSE: return False
    ops = {libsbml.AST_RELATIONAL_EQ: np.equal, libsbml.AST_RELATIONAL_NEQ: np.not_equal,
           libsbml.AST_RELATIONAL_GEQ: np.greater_equal, libsbml.AST_RELATIONAL_GT: np.greater,
           libsbml.AST_RELATIONAL_LEQ: np.less_equal, libsbml.AST_RELATIONAL_LT: np.less}
    if t in ops: return ops[t](evv(k[0], A), evv(k[1], A))
    if t == libsbml.AST_LOGICAL_AND:
        r = evv(k[0], A)
        for x in k[1:]: r = r & evv(x, A)
        return r
    if t == libsbml.AST_LOGICAL_OR:
        r = evv(k[0], A)
        for x in k[1:]: r = r | evv(x, A)
        return r
    if t == libsbml.AST_LOGICAL_NOT: return ~evv(k[0], A)
    raise ValueError(f"type {t}")


fixed = []
nn = len(nodes); CH = min(nn, 22)
low = np.arange(2 ** CH, dtype=np.int64)
for hi in range(2 ** (nn - CH)):
    code = (hi << CH) | low
    A = {n: ((code >> (nn - 1 - j)) & 1).astype(np.int8) for j, n in enumerate(nodes)}
    ok = np.ones(code.size, bool)
    for n in nodes:
        if n not in trans: continue
        t = trans[n]; v = np.full(code.size, t.getDefaultTerm().getResultLevel(), np.int8)
        done = np.zeros(code.size, bool)
        for ft in t.getListOfFunctionTerms():
            c = np.asarray(evv(ft.getMath(), A), bool) & ~done
            v[c] = ft.getResultLevel(); done |= c
        ok &= (v == A[n])
    for c in code[ok]:
        fixed.append(tuple(int((c >> (nn - 1 - j)) & 1) for j in range(nn)))
for f in fixed:                                  # cross-check with the scalar evaluation
    L = dict(zip(nodes, f)); assert nxt(L) == L

# --------------------------------------------------------------- LOGIC.LUA
def lua(a):
    t = a.getType(); k = [a.getChild(i) for i in range(a.getNumChildren())]
    if t in (libsbml.AST_INTEGER, libsbml.AST_REAL, libsbml.AST_REAL_E):
        return repr(int(a.getValue())) if float(a.getValue()).is_integer() else repr(a.getValue())
    if t == libsbml.AST_NAME:
        n = a.getName()
        return repr(int(thr[n])) if n in thr else f'L["{n}"]'
    rel = {libsbml.AST_RELATIONAL_EQ: "==", libsbml.AST_RELATIONAL_NEQ: "~=", libsbml.AST_RELATIONAL_GEQ: ">=",
           libsbml.AST_RELATIONAL_GT: ">", libsbml.AST_RELATIONAL_LEQ: "<=", libsbml.AST_RELATIONAL_LT: "<"}
    if t in rel: return f"({lua(k[0])} {rel[t]} {lua(k[1])})"
    if t == libsbml.AST_LOGICAL_AND: return "(" + " and ".join(lua(x) for x in k) + ")"
    if t == libsbml.AST_LOGICAL_OR: return "(" + " or ".join(lua(x) for x in k) + ")"
    if t == libsbml.AST_LOGICAL_NOT: return f"(not {lua(k[0])})"
    if t == libsbml.AST_CONSTANT_TRUE: return "true"
    if t == libsbml.AST_CONSTANT_FALSE: return "false"
    raise ValueError(f"type {t}")


title = M.getName() or MID
Ls = [f" --[[ LOGIC.LUA : {title} ({MID}), generated 2026-12-11.",
      " A logical (Boolean) network from an SBML-qual file: every node is a species holding its level, 0 or 1.",
      " Kintecus keeps time moving with a dummy reaction (dummyA ==> dummyB); this script (-LUA:LOGIC.LUA:1)",
      " is called every second and updates every node at once from the previous state (synchronous update).",
      f" The run is {len(combos)} experiments, one for each combination of the external inputs",
      f" ({', '.join(inputs)}); each starts with all other nodes at 0 and lasts {STEPS} updates. The call at",
      " t = k s sets state k, which shows in the output row at t = k + 1 s.",
      "]]",
      f"local STEPS = {STEPS}",
      "local NODES = { " + ", ".join(f'"{n}"' for n in nodes) + " }",
      "local INPUTS = { " + ", ".join(f'"{n}"' for n in inputs) + " }",
      "local L = {}                    -- the levels now, by node name",
      "local ix = {}",
      " --",
      "local function update()         -- one synchronous step: every node from the previous state",
      "  local N = {}"]
for n in nodes:
    if n not in trans:
        Ls.append(f'  N["{n}"] = L["{n}"]                -- external input: no transition')
        continue
    t = trans[n]; d = t.getDefaultTerm().getResultLevel()
    fts = list(t.getListOfFunctionTerms())
    if len(fts) == 1 and fts[0].getResultLevel() == 1 and d == 0:
        Ls.append(f'  N["{n}"] = {lua(fts[0].getMath())} and 1 or 0')
    else:
        expr = str(d)
        for ft in reversed(fts):
            expr = f"({lua(ft.getMath())} and {ft.getResultLevel()} or {expr})"
        Ls.append(f'  N["{n}"] = {expr}')
Ls += ["  L = N", "end", " --",
       "local function start(e)         -- experiment e (0, 1, ...): inputs from the bits of e, all else 0",
       "  for _, n in ipairs(NODES) do L[n] = 0 end",
       "  for j, n in ipairs(INPUTS) do",
       "    L[n] = (e // 2 ^ (#INPUTS - j)) % 2",
       "  end",
       "end",
       " --",
       "function init(K)",
       "  for j, n in ipairs(NODES) do",
       "    ix[j] = K.idx[n]",
       "    if not ix[j] then error('species ' .. n .. ' is not in the model') end",
       "  end",
       "end",
       " --",
       "function step(K, icall, irxn)",
       "  if icall ~= 1 then return 0 end",
       "  local k = math.floor(K.time + 0.5)          -- state number to set",
       f"  if k >= {N} then return 0 end",
       "  if k % STEPS == 0 then",
       "    start(k // STEPS)",
       "  else",
       "    if k == 1 then start(0) end               -- state 0 is the starting values",
       "    update()",
       "  end",
       "  for j, n in ipairs(NODES) do K.conc[ix[j]] = L[n] end",
       "  return 1",
       "end"]
bad = [l for l in Ls if l.startswith("-") or not l.strip()]
assert not bad, bad
script = "\n".join(Ls)

# --------------------------------------------------------------- pack
t_end = N
sw = "-ig:mass -INT:5 -obeymaxint -LUA:LOGIC.LUA:1"
sp_rows = [["#", "", "", "", "", "", "", "Species Description Spreadsheet", ""],
           ["# Species", "Residence", "Initial", "Display", "External", "Species Special", "Constant File?", "Comments", ""]]
for n in nodes:
    sp_rows.append([n, "0", str(states[0][n]), "Y", "0", "No", "No",
                    f"node {n}: level 0/1 (set by LOGIC.LUA){' - external input' if n in inputs else ''} [{n}]", ""])
sp_rows += [["dummyA", "0", "1", "N", "0", "No", "No", "dummy reaction: keeps the integrator running [__dummy__]", ""],
            ["dummyB", "0", "0", "N", "0", "No", "No", "dummy reaction product [__dummy__]", ""],
            ["END", "", "", "", "", "", "", "", ""]]
md_rows = [["#", "", "", "Model Description SpreadSheet", ""],
           ["#", "", "", f"{title}  (source file {os.path.basename(SB)})", ""],
           ["#", "", "", "Logical (SBML-qual) model: a dummy reaction keeps time moving; LOGIC.LUA updates the network", ""],
           ["#", "T^m", "Ea", "Reaction", "Comments"],
           ["1e-6", "0", "0", "dummyA==>dummyB", "dummy reaction (no effect on the nodes)"],
           ["END", "", "", "", ""]]
parm = [["#", "Parameter Description SpreadSheet", "", "", "", ""],
        ["# Starting Integration Time", "Maximum Integration Time", "Ea UNITS (Kcal, KJ,J,CAL,K)", "Conc. Units(moles/L, moles/cc, molecules/cc)", "X0", ""],
        ["1e-6", "1", "KCAL", "MOLES/LITER", "0", ""],
        ["#Temperature (K) or Filename", "Pressure (Constant ? (Yes/No) )", "Volume Profile (Filename/No)", "External Heat Source", "X0", ""],
        ["298", "NOPE", "NO", "No", "0", ""],
        ["#       DAYS", "Hours", "Minutes", "Seconds", "PicoSeconds", ""],
        ["0", "0", "0", str(t_end), "0", ""],
        ["#hv(filename)", "Sampling Interval (s)", "Percent(%)", "Accuracy", "X0", ""],
        ["None1", "1", "0", "1e-8", "0", ""],
        ["# CSTR/PFR inlet Flow Temperature", "X0", "X0", "X0", "X0", ""],
        ["0", "0", "0", "0", "0", ""],
        ["END", "", "", "", "", ""]]
fx = "; ".join("".join(str(b) for b in f) for f in fixed)
desc = "\n".join([
    title, f"BioModels {MID} (curated). SBML file: {os.path.basename(SB)}.",
    f"Simulation: 0 to {t_end} time units ({len(combos)} experiments x {STEPS} synchronous updates; the output row at "
    f"time k + 1 is state k), sampling 1.",
    f"Run switches: {sw}",
    "Not verified yet.",
    f"Logical model (2026-12-11): the SBML-qual network ({len(nodes)} nodes, {len(trans)} transitions) has no kinetics. "
    "A dummy reaction dummyA ==> dummyB keeps Kintecus running, and LOGIC.LUA updates every node once per second "
    f"(synchronous update). One experiment per combination of the external inputs ({', '.join(inputs)}), the other "
    f"nodes starting at 0. The model has {len(fixed)} steady states in all (every one of the 2^{len(nodes)} states "
    f"checked); the experiments reach {len(reached)} of them" + (f" and {cycles} end in a cycle" if cycles else "") + ".",
    f"Steady states (nodes in the order {', '.join(nodes)}): {fx}",
    "libRoadRunner cannot simulate SBML-qual models; the reference is an independent Python evaluation of the "
    "transitions with the same schedule."])
pack = {"version": 3, "created": datetime.datetime.now(datetime.timezone.utc).isoformat(), "description": desc,
        "settings": {"kpath": "", "switches": sw, "nation": False},
        "grids": {"model": {"rows": md_rows}, "species": {"rows": sp_rows}, "parm": {"rows": parm}},
        "ofiles": [{"filename": "LOGIC.LUA", "key": "O_LOGIC.LUA", "cols": ["Col1"], "rows": [[l] for l in Ls]}]}
tmpl = json.load(open(os.path.join(ROOT, "1_success_under_4pct", "BIOMD0000000437.kintpack")))   # grid layout only
for g in ("model", "species", "parm"):
    for key, v in tmpl["grids"][g].items():
        if key != "rows":
            pack["grids"][g][key] = v
json.dump(pack, open(f"{OUT}/{MID}.kintpack", "w"), indent=1)
open(f"{OUT}/LOGIC_{MID}.lua", "w").write(script)
rowstate = [0] + list(range(N))
with open(f"{OUT}/{MID}.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["#kintcheck-reference", "v1", MID])
    w.writerow(["#t_end", fmt(float(t_end)), "sampling", fmt(1.0), "switches", sw])
    w.writerow(["#result_here", "", "max_rel_error", "", "deck_check", ""])
    w.writerow(["#source", "independent Python evaluation of the SBML-qual transitions, same schedule (synchronous update)",
                f"{N + 1} rows: row k + 1 is state k"])
    scales = [max(1.0, max(s[n] for s in states)) for n in nodes]
    w.writerow(["#scale"] + [fmt(float(x)) for x in scales])
    w.writerow(["Time"] + nodes)
    for r in range(N + 1):
        w.writerow([fmt(float(r))] + [str(states[rowstate[r]][n]) for n in nodes])
json.dump({"nodes": nodes, "inputs": inputs, "fixed": fixed, "reached": reached, "cycles": cycles},
          open(f"{OUT}/{MID}_attractors.json", "w"))
print(MID, len(nodes), "nodes;", len(combos), "experiments;", N, "states;", len(fixed), "steady states in all;",
      len(reached), "reached;", cycles, "experiments end in a cycle")
