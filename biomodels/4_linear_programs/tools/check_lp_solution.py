"""check_lp_solution.py -- check a flux-balance solution (e.g. written by Kintecus -linprog) against its MPS file
and the reference optimum.

    python check_lp_solution.py MODEL.mps SOLUTION.txt [--reference MODEL_reference.txt] [--names MODEL_names.csv]
                                [--objective VALUE] [--tol 1e-6]

SOLUTION: one variable per line, "name value" (spaces, tabs or a comma between), names either the MPS names
(R0001..) or, with --names, the SBML reaction ids. Lines that do not parse (headers, comments) are skipped.
Variables not listed count as 0.

Checks (reads the MPS with its own parser, independent of the solvers):
  1. every constraint row: |A.x - rhs| (E rows) or the one-sided violation (L/G rows)  <= tol * max(1, max|x|)
  2. every variable bound: violation                                                 <= tol * max(1, |bound|)
  3. objective: fbc value recomputed from x, and the --objective value Kintecus reported (if given), each within
     tol (relative, or absolute below 1) of the reference objective
PASS when all three hold. FBA optima are usually not unique, so individual fluxes are not compared.
"""
import argparse, csv, math, re, sys
from collections import defaultdict


def read_mps(path):
    rows, cols, rhs, bnd = {}, defaultdict(dict), {}, {}
    obj_row, sec = None, None
    for line in open(path):
        if not line.strip() or line.startswith("*"):
            continue
        if not line[0].isspace():
            sec = line.split()[0]
            continue
        f = line.split()
        if sec == "ROWS":
            rows[f[1]] = f[0]
            if f[0] == "N" and obj_row is None:
                obj_row = f[1]
        elif sec == "COLUMNS":
            for k in range(1, len(f) - 1, 2):
                cols[f[0]][f[k]] = float(f[k + 1])
        elif sec == "RHS":
            for k in range(1, len(f) - 1, 2):
                rhs[f[k]] = float(f[k + 1])
        elif sec == "BOUNDS":
            t, v = f[0], f[2]
            lo, up = bnd.get(v, (0.0, math.inf))
            x = float(f[3]) if len(f) > 3 else None
            if t == "UP": up = x
            elif t == "LO": lo = x
            elif t == "FX": lo = up = x
            elif t == "FR": lo, up = -math.inf, math.inf
            elif t == "MI": lo = -math.inf
            elif t == "PL": up = math.inf
            bnd[v] = (lo, up)
    return rows, obj_row, cols, rhs, bnd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mps"); ap.add_argument("solution")
    ap.add_argument("--reference"); ap.add_argument("--names")
    ap.add_argument("--objective", type=float, help="objective value reported by the solver (fbc sense)")
    ap.add_argument("--maximize", action="store_true", default=None,
                    help="fbc objective is maximize (OBJ row = -c); read from --reference when given")
    ap.add_argument("--tol", type=float, default=1e-6)
    a = ap.parse_args()
    rows, obj_row, cols, rhs, bnd = read_mps(a.mps)
    alias = {}
    if a.names:
        for r in csv.DictReader(open(a.names, encoding="utf-8")):
            alias[r["sbml_id"]] = r["mps_name"]
    x = {}
    for line in open(a.solution, encoding="latin-1"):
        f = re.split(r"[\s,;]+", line.strip())
        if len(f) < 2:
            continue
        name = alias.get(f[0], f[0])
        if name not in cols:
            continue
        try:
            x[name] = float(f[-1].replace("D", "E"))
        except ValueError:
            continue
    ref, maximize = None, a.maximize
    if a.reference:
        t = open(a.reference).read()
        ref = float(re.search(r"REFERENCE OBJECTIVE = (\S+)", t).group(1))
        maximize = "(maximize" in t
    sgn = -1.0 if maximize else 1.0
    xmax = max([abs(v) for v in x.values()] + [1.0])
    act = defaultdict(float)
    for c, ent in cols.items():
        v = x.get(c, 0.0)
        if v:
            for r, a_ in ent.items():
                act[r] += a_ * v
    worst_row = (0.0, "")
    for r, t in rows.items():
        if t == "N":
            continue
        d = act[r] - rhs.get(r, 0.0)
        viol = abs(d) if t == "E" else max(d, 0.0) if t == "L" else max(-d, 0.0)
        if viol > worst_row[0]:
            worst_row = (viol, r)
    worst_b = (0.0, "")
    for c in cols:
        lo, up = bnd.get(c, (0.0, math.inf))
        v = x.get(c, 0.0)
        viol = max(lo - v, v - up, 0.0)
        scale = max(1.0, abs(lo) if viol and lo - v > 0 else abs(up) if math.isfinite(up) else 1.0)
        if viol / scale > worst_b[0]:
            worst_b = (viol / scale, c)
    obj = sgn * act[obj_row]
    ok_rows = worst_row[0] <= a.tol * xmax
    ok_b = worst_b[0] <= a.tol

    def close(u, v):
        return abs(u - v) <= a.tol * max(1.0, abs(v))

    print(f"solution: {len(x)} of {len(cols)} variables given (others = 0); max |x| = {xmax:.4g}")
    print(f"1. constraints: worst violation {worst_row[0]:.3e} at {worst_row[1] or '-'}  (limit {a.tol * xmax:.3e})  "
          f"{'OK' if ok_rows else 'FAIL'}")
    print(f"2. bounds:      worst violation {worst_b[0]:.3e} (relative) at {worst_b[1] or '-'}  {'OK' if ok_b else 'FAIL'}")
    ok_obj = True
    line = f"3. objective recomputed from x = {obj:.10g}"
    if ref is not None:
        ok_obj = close(obj, ref)
        line += f"   reference = {ref:.10g}   rel. diff {abs(obj - ref) / max(1e-300, abs(ref)):.2e}  {'OK' if ok_obj else 'FAIL'}"
    print(line)
    if a.objective is not None and ref is not None:
        ok2 = close(a.objective, ref) and close(a.objective, obj)
        print(f"   reported objective = {a.objective:.10g}  {'OK' if ok2 else 'FAIL'}")
        ok_obj = ok_obj and ok2
    res = ok_rows and ok_b and ok_obj
    print("RESULT:", "PASS" if res else "FAIL")
    sys.exit(0 if res else 1)


if __name__ == "__main__":
    main()
