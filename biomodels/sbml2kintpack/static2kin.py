"""static2kin.py MID OUTDIR [SBML] : a Kintecus pack for an SBML model with no time course (only assignment rules of constants),
run as its SED-ML dose scan: a dummy reaction dummyA ==> dummyB keeps Kintecus integrating, and DOSE.LUA (icall = 1,
-LUA:DOSE.LUA:1) sets the next dose every second and calculates every assignment rule, so the output row at time k is
dose point k. Also writes the libRoadRunner reference (the SED-ML scan computed by libRoadRunner) in kintcheck format.
2026-12-11."""
import csv, json, math, os, re, sys, datetime
import numpy as np, libsbml, roadrunner
roadrunner.Logger.setLevel(roadrunner.Logger.LOG_ERROR)
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # the release folder
src = open(os.path.join(ROOT, "converter", "gen_refs.py")).read()
exec(src[src.index("def fmt("):src.index("def make(")])

MID, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)

# --------------------------------------------------------------- the SED-ML scans of the two models
SCANS = {
    "BIOMD0000000673": dict(
        file="BIOMD0000000673_url.xml", title="Lockwood2006 - Alzheimer's Disease PBPK model",
        loops=[("CeA", "parameter", "for i = 0, 75 do CeA = i end", [float(i) for i in range(76)])],
        note="SED-ML scan: CeA = 0, 1, ..., 75 (task2), output S against CeA (MODEL_TYPE = 3, sigmoidal)"),
    "BIOMD0000001008": dict(
        file="Scaramellini1997.xml", title="Scaramellini1997 - Two-receptor:One-transducer model",
        loops=[("Agonist_2", "species", None, [1e-15, 3.1623e-13, 1e-11, 3.1623e-10]),
               ("Agonist_1", "species", None, [10 ** (-14 + 8 * i / 1000) for i in range(1001)])],
        note="SED-ML scan: Agonist_1 = 1e-14 ... 1e-6 M (1001 log-spaced values) for each Agonist_2 = 1e-15, 3.1623e-13, "
             "1e-11, 3.1623e-10 M; output Effect against Agonist_1"),
}
S = SCANS[MID]
SB = sys.argv[3] if len(sys.argv) > 3 else S["file"]   # the SBML file (BioModels download)
doc = libsbml.readSBMLFromFile(SB)
cp = libsbml.ConversionProperties(); cp.addOption("expandFunctionDefinitions", True); doc.convert(cp)
M = doc.getModel()
spec = {s.getId() for s in M.getListOfSpecies()}
asg = [(r.getVariable(), r.getMath()) for r in M.getListOfRules() if r.isAssignment()]
assert M.getNumReactions() == 0 and all(r.isAssignment() for r in M.getListOfRules())

# dose points: the outer loop first in the list
points = [{}]
for var, kind, _, vals in S["loops"]:
    points = [dict(p, **{var: v}) for p in points for v in vals]
N = len(points)

# --------------------------------------------------------------- libRoadRunner at every dose point
rr = roadrunner.RoadRunner(SB)
outs = [v for v, _ in asg]
inputs = [v for v, _, _, _ in S["loops"]]
cols = inputs + outs
vals = np.zeros((N, len(cols)))
for k, p in enumerate(points):
    pass
    for v, x in p.items():
        if v in spec:
            rr.setValue(f"init([{v}])", x)
        else:
            rr.setValue(f"init({v})", x)
    rr.reset()
    for j, c in enumerate(cols):
        vals[k, j] = rr.getValue(f"[{c}]" if c in spec else c)

# --------------------------------------------------------------- Lua expressions of the rules
FN = {libsbml.AST_FUNCTION_EXP: "math.exp", libsbml.AST_FUNCTION_LN: "math.log", libsbml.AST_FUNCTION_ABS: "math.abs",
      libsbml.AST_FUNCTION_FLOOR: "math.floor", libsbml.AST_FUNCTION_CEILING: "math.ceil",
      libsbml.AST_FUNCTION_SIN: "math.sin", libsbml.AST_FUNCTION_COS: "math.cos", libsbml.AST_FUNCTION_TAN: "math.tan"}
REL = {libsbml.AST_RELATIONAL_LT: "<", libsbml.AST_RELATIONAL_LEQ: "<=", libsbml.AST_RELATIONAL_GT: ">",
       libsbml.AST_RELATIONAL_GEQ: ">=", libsbml.AST_RELATIONAL_EQ: "==", libsbml.AST_RELATIONAL_NEQ: "~="}


def lua(a):
    t = a.getType(); k = [a.getChild(i) for i in range(a.getNumChildren())]
    if t in (libsbml.AST_INTEGER, libsbml.AST_REAL, libsbml.AST_REAL_E, libsbml.AST_RATIONAL):
        return repr(float(a.getValue()))
    if t == libsbml.AST_NAME:
        return f'V["{a.getName()}"]'
    if t == libsbml.AST_PLUS:
        return "(" + " + ".join(lua(x) for x in k) + ")"
    if t == libsbml.AST_MINUS:
        return f"(-{lua(k[0])})" if len(k) == 1 else f"({lua(k[0])} - {lua(k[1])})"
    if t == libsbml.AST_TIMES:
        return "(" + " * ".join(lua(x) for x in k) + ")"
    if t == libsbml.AST_DIVIDE:
        return f"({lua(k[0])} / {lua(k[1])})"
    if t in (libsbml.AST_POWER, libsbml.AST_FUNCTION_POWER):
        return f"({lua(k[0])} ^ {lua(k[1])})"
    if t in FN:
        return f"{FN[t]}({lua(k[0])})"
    if t == libsbml.AST_FUNCTION_LOG:
        return f"(math.log({lua(k[1])}) / math.log({lua(k[0])}))" if len(k) == 2 else f"math.log({lua(k[0])}, 10)"
    if t == libsbml.AST_FUNCTION_PIECEWISE:
        return "PW(" + ", ".join(lua(x) for x in k) + ")"
    if t in REL:
        return f"({lua(k[0])} {REL[t]} {lua(k[1])})"
    if t == libsbml.AST_LOGICAL_AND:
        return "(" + " and ".join(lua(x) for x in k) + ")"
    if t == libsbml.AST_LOGICAL_OR:
        return "(" + " or ".join(lua(x) for x in k) + ")"
    if t == libsbml.AST_LOGICAL_NOT:
        return f"(not {lua(k[0])})"
    raise ValueError(f"MathML type {t}")


def names(a, out):
    if a.getType() == libsbml.AST_NAME:
        out.add(a.getName())
    for i in range(a.getNumChildren()):
        names(a.getChild(i), out)
    return out


# dependency order of the rules
order, done, rules = [], set(), dict(asg)
def visit(v, stack=()):
    if v in done or v not in rules: return
    if v in stack: raise ValueError("cyclic rules")
    for w in names(rules[v], set()):
        visit(w, stack + (v,))
    done.add(v); order.append(v)
for v, _ in asg:
    visit(v)

# Kintecus names: species keep their id, parameters get "p_"
kname = {c: (c if c in spec else f"p_{c}") for c in cols}
# a value that goes negative during the scan is kept shifted (Kintecus concentrations cannot be negative)
shift = {}
for j, c in enumerate(cols):
    lo = vals[:, j].min()
    if lo < 0:
        shift[c] = float(10 ** math.ceil(math.log10(2 * -lo)))

# --------------------------------------------------------------- DOSE.LUA
consts = []
for p in M.getListOfParameters():
    if p.getId() not in rules:
        consts.append((p.getId(), p.getValue()))
for s in M.getListOfSpecies():
    if s.getId() not in rules:
        consts.append((s.getId(), s.getInitialConcentration() if s.isSetInitialConcentration() else s.getInitialAmount()))
for c in M.getListOfCompartments():
    consts.append((c.getId(), c.getSize()))
L = [f" --[[ DOSE.LUA : {S['title']} ({MID}), generated 2026-12-11.",
     " This SBML model has no time course: every output is a formula of constants (a dose-response",
     f" calculation). {S['note']}.",
     " Kintecus runs it with a dummy reaction (dummyA ==> dummyB) to keep time moving; this script",
     " (-LUA:DOSE.LUA:1) is called every second: the call at t = k s sets dose point k and calculates every",
     " formula, which shows in the output row at t = k + 1 s. Change a dose list or a parameter below and rerun.",
     "]]",
     "local function PW(...)          -- SBML piecewise(value1, condition1, value2, condition2, ..., otherwise)",
     "  local a = {...}",
     "  for i = 1, #a - 1, 2 do",
     "    if a[i + 1] then return a[i] end",
     "  end",
     "  if #a % 2 == 1 then return a[#a] end",
     "  return 0.0",
     "end",
     " --",
     "local V = {}                    -- every SBML value by its id",
     " -- constants (parameters, compartments, species not set by a rule)"]
for v, x in consts:
    L.append(f'V["{v}"] = {x!r}')
L += [" --", " -- the dose points (the scan of the SED-ML file)", "local DOSES = {}"]
loops = S["loops"]
if MID == "BIOMD0000000673":
    L += ["for i = 0, 75 do                -- CeA = 0, 1, ..., 75",
          '  DOSES[#DOSES + 1] = { CeA = i }',
          "end"]
else:
    L += ["local A2 = { 1e-15, 3.1623e-13, 1e-11, 3.1623e-10 }   -- Agonist_2 (M)",
          "for _, a2 in ipairs(A2) do",
          "  for i = 0, 1000 do            -- Agonist_1 = 1e-14 ... 1e-6 M, log-spaced",
          "    DOSES[#DOSES + 1] = { Agonist_2 = a2, Agonist_1 = 10 ^ (-14 + 8 * i / 1000) }",
          "  end",
          "end"]
L += [" --", " -- the formulas (SBML assignment rules), in the order they depend on each other",
      "local function evaluate()"]
for v in order:
    L.append(f'  V["{v}"] = {lua(rules[v])}')
L += ["end", " --", " -- outputs: Kintecus species, SBML id, shift (a value that can be negative is kept shifted)",
      "local OUT = {"]
for c in cols:
    nm = kname[c] + ("_o" if c in shift else "")
    L.append(f'  {{ "{nm}", "{c}", {shift.get(c, 0.0)!r} }},')
L += ["}", "local ix = {}", "local k = 0                     -- dose point now shown",
      " --",
      "function init(K)",
      "  for j, o in ipairs(OUT) do",
      "    ix[j] = K.idx[o[1]]",
      "    if not ix[j] then error('species ' .. o[1] .. ' is not in the model') end",
      "  end",
      "end",
      " --",
      "function step(K, icall, irxn)",
      "  if icall ~= 1 then return 0 end",
      "  k = math.floor(K.time + 0.5)   -- the call at t = k sets dose point k; it shows in the row at t = k + 1",
      "  if k > #DOSES - 1 then return 0 end",
      "  for name, x in pairs(DOSES[k + 1]) do V[name] = x end",
      "  evaluate()",
      "  for j, o in ipairs(OUT) do",
      "    K.conc[ix[j]] = V[o[2]] + o[3]",
      "  end",
      "  return 1",
      "end"]
script = "\n".join(L)
bad = [l for l in L if l.startswith("-") or not l.strip()]
assert not bad, bad

# --------------------------------------------------------------- the pack
t_end = N
sp_rows = [["#", "", "", "", "", "", "", "Species Description Spreadsheet", ""],
           ["# Species", "Residence", "Initial", "Display", "External", "Species Special", "Constant File?", "Comments", ""]]
for j, c in enumerate(cols):
    what = "species" if c in spec else "parameter"
    v0 = vals[0, j]
    if c in shift:
        sh = shift[c]
        sp_rows.append([kname[c] + "_o", "0", repr(float(v0 + sh)), "N", "0", "No", "No",
                        f"{what} {c} + {sh:g} (shifted state, set by DOSE.LUA) [__shifted__{c}]", ""])
        sp_rows.append([kname[c], "0", "0", "Y", "0", f"OUTC[{kname[c]}_o;-{sh:g}*source]", "No",
                        f"{what} {c} (= {kname[c]}_o - {sh:g}) [{c}]", ""])
    else:
        sp_rows.append([kname[c], "0", repr(float(v0)), "Y", "0", "No", "No", f"{what} {c} (set by DOSE.LUA) [{c}]", ""])
sp_rows += [["dummyA", "0", "1", "N", "0", "No", "No", "dummy reaction: keeps the integrator running [__dummy__]", ""],
            ["dummyB", "0", "0", "N", "0", "No", "No", "dummy reaction product [__dummy__]", ""],
            ["source", "0", "1", "N", "0", "No", "1", "constant 1.0 (for the OUTC shifts) [__source__]", ""],
            ["END", "", "", "", "", "", "", "", ""]]
md_rows = [["#", "", "", "Model Description SpreadSheet", ""],
           ["#", "", "", f"{S['title']}  (source file {S['file']})", ""],
           ["#", "", "", "No reactions in the SBML: a dummy reaction keeps time moving; DOSE.LUA does the calculation", ""],
           ["#", "T^m", "Ea", "Reaction", "Comments"],
           ["1e-6", "0", "0", "dummyA==>dummyB", "dummy reaction (no effect on the outputs)"],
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
sw = "-ig:mass -INT:5 -obeymaxint -LUA:DOSE.LUA:1"
desc = "\n".join([
    S["title"],
    f"BioModels {MID} (curated). SBML file: {S['file']}.",
    f"Simulation: 0 to {t_end} time units (the output row at time k + 1 is dose point k, k = 0..{N - 1}: {S['note']}), sampling 1.",
    f"Run switches: {sw}",
    "Not verified against libRoadRunner yet.",
    "Dose-response model (2026-12-11): the SBML has no reactions and no time course; every output is a formula of "
    "constants. A dummy reaction dummyA ==> dummyB keeps Kintecus running, and DOSE.LUA sets the next dose every "
    "second and calculates every assignment rule: the call at time k sets dose point k of the SED-ML scan, which shows "
    "in the output row at time k + 1.",
    "Conversion notes:"] + [f"  [info] {kname[c]} kept shifted by {shift[c]:g} (it is negative at some doses)" for c in shift])
pack = {"version": 3, "created": datetime.datetime.now(datetime.timezone.utc).isoformat(), "description": desc,
        "settings": {"kpath": "", "switches": sw, "nation": False},
        "grids": {"model": {"rows": md_rows}, "species": {"rows": sp_rows}, "parm": {"rows": parm}},
        "ofiles": [{"filename": "DOSE.LUA", "key": "O_DOSE.LUA", "cols": ["Col1"], "rows": [[l] for l in L]}]}
# grid metadata the release packs carry
tmpl = json.load(open(os.path.join(ROOT, "1_success_under_4pct", "BIOMD0000000437.kintpack")))   # grid layout only
for g in ("model", "species", "parm"):
    for key, v in tmpl["grids"][g].items():
        if key != "rows":
            pack["grids"][g][key] = v
json.dump(pack, open(f"{OUT}/{MID}.kintpack", "w"), indent=1)
open(f"{OUT}/DOSE_{MID}.lua", "w").write(script)

# --------------------------------------------------------------- reference (libRoadRunner at every dose point)
times = np.arange(N + 1, dtype=float)       # row k + 1 shows dose point k; row 0 the starting dose
rowdose = [0] + list(range(N))
scales = [float(np.max(np.abs(vals[:, j]))) for j in range(len(cols))]
keep = [j for j, s in enumerate(scales) if s > 0]
with open(f"{OUT}/{MID}.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["#kintcheck-reference", "v1", MID])
    w.writerow(["#t_end", fmt(float(t_end)), "sampling", fmt(1.0), "switches", sw])
    w.writerow(["#result_here", "", "max_rel_error", "", "deck_check", ""])
    w.writerow(["#source", "libRoadRunner: the SED-ML dose scan, model reset and evaluated at each dose point",
                f"{N + 1} rows: row k + 1 is dose point k, row 0 the starting dose"])
    w.writerow(["#scale"] + [fmt(scales[j]) for j in keep])
    w.writerow(["Time"] + [kname[cols[j]] for j in keep])
    for r in range(N + 1):
        w.writerow([fmt(times[r])] + [fmt(vals[rowdose[r], j]) for j in keep])
print(MID, N, "points;", len(cols), "outputs;", "shifted:", shift)
