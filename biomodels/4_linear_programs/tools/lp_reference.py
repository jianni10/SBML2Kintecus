"""lp_reference.py -- reference optimum for each flux-balance LP, solved two independent ways:

  1. from the SBML (libsbml -> sparse S, bounds, objective) with SciPy linprog (HiGHS dual simplex), and
  2. from the MPS file written by fbc2mps.py, read and solved by HiGHS itself (highspy),

so the MPS file is checked against the SBML. Writes, per model, NAME_reference.txt (objective, status, both routes)
and NAME_reference_fluxes.csv (one optimal flux vector; FBA optima are usually not unique - only the objective value
is comparable between solvers).

    python lp_reference.py --lp DIR ID [ID ...] --sbml-dir DATA
"""
import argparse, csv, math, os, sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import highspy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fbc2mps


def solve_sbml(path):
    lp = fbc2mps.read_fbc(path)
    rx, nsp = lp["rxns"], len(lp["species"])
    rows, cols, vals = [], [], []
    for j, r in enumerate(rx):
        for i, v in r["st"].items():
            rows.append(i); cols.append(j); vals.append(v)
    S = coo_matrix((vals, (rows, cols)), shape=(nsp, len(rx))).tocsr()
    c = np.array([r["c"] for r in rx])
    sgn = -1.0 if lp["sense"] == "maximize" else 1.0
    bounds = [(None if r["lb"] == -math.inf else r["lb"], None if r["ub"] == math.inf else r["ub"]) for r in rx]
    res = linprog(sgn * c, A_eq=S, b_eq=np.zeros(nsp), bounds=bounds, method="highs-ds")
    obj = sgn * res.fun if res.status == 0 else float("nan")
    return lp, S, res, obj


def solve_mps(path, sense, tight=False):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    if tight:                                   # exact-ish: catches coefficients that only balance within ~1e-7
        h.setOptionValue("primal_feasibility_tolerance", 1e-10)
        h.setOptionValue("dual_feasibility_tolerance", 1e-10)
        h.setOptionValue("presolve", "off")
    h.readModel(path)
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    val = h.getInfo().objective_function_value
    obj = -val if sense == "maximize" else val
    return st, obj, list(h.getSolution().col_value)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="+")
    ap.add_argument("--lp", required=True)
    ap.add_argument("--sbml-dir", required=True)
    a = ap.parse_args()
    for mid in a.ids:
        lp, S, res, o1 = solve_sbml(os.path.join(a.sbml_dir, mid, f"{mid}.xml"))
        st2, o2, x2 = solve_mps(os.path.join(a.lp, f"{mid}.mps"), lp["sense"])
        st3, o3, x3 = solve_mps(os.path.join(a.lp, f"{mid}.mps"), lp["sense"], tight=True)
        x = res.x
        resid = float(np.max(np.abs(S @ x))) if x is not None else float("nan")
        bviol = max((max(r["lb"] - xi, xi - r["ub"], 0.0) for r, xi in zip(lp["rxns"], x)), default=0.0)
        rel = abs(o1 - o2) / max(1e-12, abs(o1))
        L = [f"{mid}  reference optimum of the flux-balance LP ({lp['sense']} objective '{lp['objective_id']}')",
             f"  1. SBML -> SciPy linprog (HiGHS dual simplex): status {res.status} ({res.message.strip()})",
             f"     objective = {o1:.10g}   max |S.v| = {resid:.2e}   max bound violation = {bviol:.2e}",
             f"  2. MPS file -> HiGHS {highspy.Highs().version()}: status {st2}",
             f"     objective = {o2:.10g}",
             f"  3. MPS file -> HiGHS, feasibility tolerances 1e-10, no presolve: status {st3}",
             f"     objective = {o3:.10g}",
             f"  agreement: SBML vs MPS {rel:.2e}, SBML vs MPS-tight {abs(o1 - o3) / max(1e-12, abs(o1)):.2e}",
             f"  REFERENCE OBJECTIVE = {o1:.10g}"]
        open(os.path.join(a.lp, f"{mid}_reference.txt"), "w").write("\n".join(L) + "\n")
        names = [f"R{j + 1:04d}" for j in range(len(lp["rxns"]))]
        with open(os.path.join(a.lp, f"{mid}_reference_fluxes.csv"), "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["mps_name", "sbml_id", "flux"])
            for n, r, v in zip(names, lp["rxns"], x):
                w.writerow([n, r["id"], f"{v:.12g}"])
        print("\n".join(L)); print()


if __name__ == "__main__":
    main()
