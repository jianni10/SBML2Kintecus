"""gen_refs_dde.py PACK SBML OUT.csv [method rtol] : reference in the kintcheck format from ddesim (same rules as mkref.py:
the pack's output grid, species keyed by Kintecus name from the pack comments, scale = species peak)."""
import csv, json, math, re, sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ddesim
src = open("/home/claude/sbml2kintecus/biomodels/converter/gen_refs.py").read()
exec(src[src.index("def fmt("):src.index("def make(")])
pk_path, sbml, out = sys.argv[1:4]
method = sys.argv[4] if len(sys.argv) > 4 else "DOP853"; rtol = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-11
pack = json.load(open(pk_path)); mid = re.search(r"BIOMD\d+", pk_path).group(0)
d = pack["description"]
t_end = float(re.search(r"Simulation: 0 to (\S+) time units", d).group(1))
samp = float(re.search(r"sampling (\S+?)\.?\n", d).group(1).rstrip("."))
sw = pack["settings"].get("switches", "")
names = []
for r in pack["grids"]["species"]["rows"]:
    m = re.search(r"\[([^\[\]]+)\]\s*$", r[7] if len(r) > 7 else "")
    if r[0] and not r[0].startswith("#") and r[0] != "END" and str(r[3]).upper().startswith("Y") and m:
        names.append((r[0], m.group(1)))
times = np.round(np.linspace(0, t_end, int(round(t_end / samp)) + 1), 12)
ids, Y = ddesim.simulate(sbml, times, method=method, rtol=rtol, atol=1e-14 if method == "DOP853" else 1e-12)
col = {v: i for i, v in enumerate(ids)}
M = ddesim.Model(sbml)
sel = []
for n, s in names:
    if s in col:
        sel.append((n, Y[:, col[s]]))
    elif s in M.asg:                                  # species/parameter set by an assignment rule
        f = eval(f"lambda t, Y: {M.py(M.asg[s], 'Y')}", M.glob())
        sel.append((n, np.array([f(t, Y[i]) for i, t in enumerate(times)])))
    elif s in M.const:
        sel.append((n, np.full(len(times), M.const[s])))
ref = np.column_stack([times] + [v for _, v in sel])
scales = [float(np.nanmax(np.abs(ref[:, j]))) for j in range(1, len(sel) + 1)]
gmax = max(scales)
cols = [j for j, sc in enumerate(scales, 1) if sc > 1e-12 * gmax and sc > 0]
rows = np.arange(len(times))
pick = set(np.unique(np.round(np.linspace(0, len(rows) - 1, min(1000, len(rows)))).astype(int)))
for j in cols:
    pick |= {int(np.nanargmax(ref[:, j])), int(np.nanargmin(ref[:, j]))}
rows = rows[sorted(pick)]
with open(out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["#kintcheck-reference", "v1", mid])
    w.writerow(["#t_end", fmt(t_end), "sampling", fmt(samp), "switches", sw])
    w.writerow(["#result_here", "", "max_rel_error", "", "deck_check", ""])
    w.writerow(["#source", f"ddesim.py (SBML with delay(); scipy {method})", f"rtol {rtol:g}", "constant history = initial state",
                f"{len(rows)} of {len(times)} compared rows"])
    w.writerow(["#scale"] + [fmt(scales[j - 1]) for j in cols])
    w.writerow(["Time"] + [sel[j - 1][0] for j in cols])
    for i in rows:
        w.writerow([fmt(ref[i, 0])] + [fmt(ref[i, j]) for j in cols])
print(f"{mid}: {len(cols)} species, {len(rows)} rows, {method} rtol {rtol:g}")
