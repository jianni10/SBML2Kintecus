"""kkt_check.py MPS LINPROG.TXT  (diagnostic)
 -- optimality certificate from the duals in LINPROG.TXT.
Reduced costs r = c - A'y (y = row duals, sign tried both ways). For min c'x, Ax=b, l<=x<=u the point is
optimal when the dual is feasible: r_j >= 0 where x_j sits at its lower bound, r_j <= 0 at its upper bound,
r_j = 0 strictly between, and the duality gap c'x - (b'y + sum l_j*max(r_j,0) + u_j*min(r_j,0)) is ~0.
Caution: with very large duals (max|y| > ~1e6) the certificate is numerically meaningless; then compare with the
reference objective instead (check_lp_solution.py)."""
import sys, math, re
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_lp_solution import read_mps
rows, obj, cols, rhs, bnd = read_mps(sys.argv[1])
x, y = {}, {}
for l in open(sys.argv[2]):
    f = l.split()
    if len(f) == 2 and f[0] in cols: x[f[0]] = float(f[1])
    if len(f) == 2 and f[0].startswith('#') and f[0][1:] in rows: y[f[0][1:]] = float(f[1])
def kkt(sg):
    worst = 0.0; dual = sum(rhs.get(r, 0.0) * sg * y.get(r, 0.0) for r in rows if rows[r] != 'N'); primal = 0.0; inf = False
    for cn, ent in cols.items():
        c = ent.get(obj, 0.0); r = c - sum(a * sg * y.get(rn, 0.0) for rn, a in ent.items() if rn != obj)
        lo, up = bnd.get(cn, (0.0, math.inf)); xv = x.get(cn, 0.0); primal += c * xv
        sc = max(1.0, abs(xv)); tol = 1e-7 * sc
        atlo = abs(xv - lo) <= tol if math.isfinite(lo) else False
        atup = abs(xv - up) <= tol if math.isfinite(up) else False
        if atlo and atup: v = 0.0
        elif atlo: v = max(-r, 0.0)
        elif atup: v = max(r, 0.0)
        else: v = abs(r)
        worst = max(worst, v)
        if r > 0: dual += lo * r if math.isfinite(lo) else math.inf
        elif r < 0: dual += up * r if math.isfinite(up) else -math.inf
    return worst, primal, dual
for sg in (1, -1):
    w, p, d = kkt(sg)
    print(f"  y sign {sg:+d}: worst reduced-cost violation {w:.3e}   primal {p:.10g}   dual {d:.10g}   gap {p - d:.3e}")
