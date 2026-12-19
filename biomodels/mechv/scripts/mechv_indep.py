"""mechv_indep.py -- independent check (Python/SciPy, no Kintecus code) of a Kintecus -MECHV report.

Reads the deck exactly as Kintecus ran it (MODEL.DAT, physical line numbers) and the report (VIEW.TXT), then:
 Case 1  For every reversible-pair cycle Kintecus lists, find the cycle coefficients v (S v = 0 on those pairs) and
         compute the closure error  sum v*ln(kf/kr)  in decades; also test the whole mechanism (Wegscheider:
         ln(kf/kr) must lie in the row space of the reversible-pair stoichiometry).
 Cases 2-4  For every illegal loop Kintecus prints, check with exact fractions that the printed combination closes
         (S x = 0), that every irreversible line in it runs forward, and that it contains at least one irreversible
         line (otherwise it is not an illegal loop). If the printed coefficients do not close, test whether ANY loop
         with exactly that support and those directions exists (LP).
 Exact LP   Independently of Kintecus: does an illegal loop exist (x >= 0 on irreversible lines, free on reversible
         pairs, S x = 0, sum x_irr = 1)? Which irreversible lines lie on at least one illegal loop?
Species semantics follow Kintecus -MECHV: every name in the reaction (including source and sink) is a species;
S[...] and M[...] enhancers are not."""
import re, sys, math, json
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import null_space

ANSI = re.compile(r"\x1b\[[0-9;?]*[a-zA-Z]")


def split_top(s, sep):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch in "[(":
            depth += 1
        elif ch in "])":
            depth -= 1
        if ch == sep and depth == 0:
            out.append(cur); cur = ""
        else:
            cur += ch
    out.append(cur)
    return out


def side(txt):
    d = {}
    for t in split_top(txt, "+"):
        t = t.strip()
        if not t or re.match(r"^[SM]\[", t, re.I):
            continue
        m = re.match(r"^(\d+\.?\d*|\.\d+)\s*(.+)$", t)
        c, s = (Fraction(m.group(1)), m.group(2).strip()) if m else (Fraction(1), t)
        d[s] = d.get(s, 0) + c
    return d


def read_model(path):
    L = open(path, encoding="latin-1").read().replace("\r", "").split("\n")
    R = {}
    for n, l in enumerate(L, start=1):
        f = l.split("\t")
        if not l.strip() or l.lstrip().startswith("#") or f[0].strip().upper() == "END" or len(f) < 4:
            continue
        rx = f[3]
        if "==>" not in rx:
            continue
        lhs, rhs = rx.split("==>", 1)
        R[n] = dict(line=n, k=float(f[0]), m=float(f[1] or 0), Ea=float(f[2] or 0), lhs=side(lhs), rhs=side(rhs))
    return R


def stoich(R, lines, species):
    ix = {s: i for i, s in enumerate(species)}
    S = [[Fraction(0)] * len(lines) for _ in species]
    for j, n in enumerate(lines):
        for s, c in R[n]["lhs"].items():
            S[ix[s]][j] -= c
        for s, c in R[n]["rhs"].items():
            S[ix[s]][j] += c
    return S


def pairs_of(R):
    key = lambda d: tuple(sorted(d.items()))
    partner, lines = {}, sorted(R)
    for i, a in enumerate(lines):
        if a in partner:
            continue
        for b in lines[i + 1:]:
            if b not in partner and key(R[a]["lhs"]) == key(R[b]["rhs"]) and key(R[a]["rhs"]) == key(R[b]["lhs"]) \
                    and key(R[a]["lhs"]) != key(R[a]["rhs"]):
                partner[a], partner[b] = b, a
                break
    return partner


def sections(v):
    i1 = v.find("Wegscheider's Condition Test")
    i2 = v.find("Performing Reversible Reactions Loop Analysis on FULL MECHANISM")
    i3 = v.find("PART2:")
    i4 = v.find("Now Performing Linear Programming")
    end = len(v)
    cut = lambda a, b: v[a:b] if a >= 0 else ""
    nxt = lambda *xs: min([x for x in xs if x >= 0] + [end])
    return {1: cut(i1, nxt(i2, i3, i4)), 2: cut(i2, nxt(i3, i4)), 3: cut(i3, nxt(i4)), 4: cut(i4, end)}


def loops_in(sec):
    """[(entries=[(sign, coef, line, rev_line|None)], text)] for each printed illegal loop."""
    out = []
    for blk in re.split(r"This illegal loop is composed of these reactions:|Reactions composing this illegal loop::", sec)[1:]:
        head = blk.split("Again the reactions")[0]
        combo = re.sub(r"[\s*]", "", head)
        terms = re.findall(r"([+-])\((\d+)\)R(\d+)", combo)
        ent = re.findall(r"^\s*([+-]?)\s*(\d+)\s*\[\s*(\d+)\s*\](?:\s*\[\s*(\d+)\s*\])?", blk, re.M)
        coef = {int(n): (sg, int(c)) for sg, c, n in terms}
        if terms:
            e = [(sg or "+", coef.get(int(n), (sg, 1))[1], int(ln), int(rv) if rv else None) for sg, n, ln, rv in ent]
            out.append((e, combo))
        else:          # first rho-reduction format: only the lines, "all coefficients of the same sign"
            e = [("+", None, int(ln), int(rv) if rv else None) for sg, n, ln, rv in ent]
            out.append((e, "same-sign loop on lines " + ",".join(str(x[2]) for x in e)))
    return out


def case1_cycles(sec):
    cyc = []
    for blk in sec.split("Condition #1 violation")[1:]:
        cyc.append([(int(a), int(b)) for a, b in re.findall(r"^\s*\d+\s*,\s*(\d+)\s*\[\s*(\d+)\s*\]", blk, re.M)])
    return cyc


def check(d):
    R = read_model(f"{d}/MODEL.DAT")
    v = ANSI.sub("", open(f"{d}/view.txt", encoding="latin-1").read())
    partner = pairs_of(R)
    fw = sorted(a for a, b in partner.items() if a < b)              # forward line of each reversible pair
    irr = sorted(n for n in R if n not in partner)
    species = sorted({s for r in R.values() for s in list(r["lhs"]) + list(r["rhs"])})
    out = dict(lines=len(R), reversible_pairs=len(fw), irreversible=len(irr), species=len(species),
               k_temperature_dependent=sum(1 for r in R.values() if r["m"] or r["Ea"]))
    sec = sections(v)

    # ---- Case 1
    S_fw = np.array(stoich(R, fw, species), dtype=float)
    lnK = np.array([math.log(R[a]["k"] / R[partner[a]]["k"]) for a in fw])
    N = null_space(S_fw, rcond=1e-10) if fw else np.zeros((0, 0))
    worst = float(np.max(np.abs(N.T @ lnK))) / math.log(10) if N.size else 0.0
    c1 = dict(independent_cycles=N.shape[1] if N.size else 0,
              mechanism_violates=bool(N.size and worst > 1e-6), cycles=[])
    for cyc in case1_cycles(sec[1]):
        fl = [a if a in partner and a < partner[a] else partner.get(a, a) for a, _ in cyc]
        Sc = np.array(stoich(R, fl, species), dtype=float)
        n = null_space(Sc, rcond=1e-10)
        if n.shape[1] != 1:
            c1["cycles"].append(dict(lines=fl, closes=False, note=f"{n.shape[1]} independent cycles on these pairs"))
            continue
        x = n[:, 0] / np.abs(n[:, 0][np.abs(n[:, 0]) > 1e-9]).min()
        dec = float(x @ np.array([math.log(R[a]["k"] / R[partner[a]]["k"]) for a in fl])) / math.log(10)
        c1["cycles"].append(dict(lines=fl, coefficients=[round(float(t), 4) for t in x], closure_error_decades=round(dec, 4),
                                 violated=abs(dec) > 1e-6))
    out["case1"] = c1

    # ---- Cases 2-4: every printed loop
    for case in (2, 3, 4):
        res = []
        for ent, combo in loops_in(sec[case]):
            lines = [ln for _, _, ln, _ in ent]
            if ent and ent[0][1] is None:      # same-sign loop: is there S x = 0 with x >= 1 on exactly these lines?
                Sf = np.array(stoich(R, lines, species), dtype=float)
                q = linprog(np.zeros(len(lines)), A_eq=Sf, b_eq=np.zeros(len(species)), bounds=[(1, None)] * len(lines), method="highs")
                fwd_irr = [ln for ln in lines if ln not in partner]
                res.append(dict(printed=combo, lines=lines, closes_exactly=None, irreversible_forward=fwd_irr,
                                irreversible_backward=[], loop_with_this_support_exists=q.status == 0,
                                coefficients=[round(float(t) / min(q.x), 4) for t in q.x] if q.status == 0 else None,
                                illegal=q.status == 0 and bool(fwd_irr)))
                continue
            x = {ln: (c if sg == "+" else -c) for sg, c, ln, _ in ent}
            fwd_lines = [ln if (ln not in partner or ln < partner[ln]) else partner[ln] for ln in lines]
            xs = {}
            for ln, f in zip(lines, fwd_lines):
                xs[f] = xs.get(f, 0) + (x[ln] if f == ln else -x[ln])
            S = stoich(R, list(xs), species)
            resid = [sum(S[i][j] * Fraction(list(xs.values())[j]) for j in range(len(xs))) for i in range(len(species))]
            closes = all(r_ == 0 for r_ in resid)
            irr_in = [f for f in xs if f not in partner]
            backward_irr = [f for f in irr_in if xs[f] < 0]
            fwd_irr = [f for f in irr_in if xs[f] > 0]
            exists = None
            if not closes:                         # any loop with this support and these directions?
                keys = list(xs); Sf = np.array(S, dtype=float)
                bnds = [(0, None) if xs[f] > 0 else (None, 0) if xs[f] < 0 else (None, None) for f in keys]
                bnds = [(0, None) if f not in partner and xs[f] >= 0 else b for f, b in zip(keys, bnds)]
                A = np.vstack([Sf, [1.0 if f in fwd_irr else 0.0 for f in keys]])
                q = linprog(np.zeros(len(keys)), A_eq=A, b_eq=np.r_[np.zeros(len(species)), 1.0], bounds=bnds, method="highs")
                exists = q.status == 0
            res.append(dict(printed=combo, lines=lines, closes_exactly=closes,
                            irreversible_forward=fwd_irr, irreversible_backward=backward_irr,
                            loop_with_this_support_exists=exists,
                            illegal=(closes or bool(exists)) and bool(fwd_irr) and not backward_irr))
        out[f"case{case}"] = res

    # ---- exact LP, independent of Kintecus
    S = np.array(stoich(R, irr + fw, species), dtype=float)
    ni, npr = len(irr), len(fw)
    on = []
    for t in range(ni):
        b = [(0, None)] * ni + [(None, None)] * npr; b[t] = (1, 1)
        q = linprog(np.zeros(ni + npr), A_eq=S, b_eq=np.zeros(len(species)), bounds=b, method="highs")
        if q.status == 0:
            on.append(irr[t])
    out["lp_illegal_loop_exists"] = bool(on)
    out["lp_irreversible_lines_on_illegal_loops"] = on
    return out


if __name__ == "__main__":
    allres = {}
    for mid in sys.argv[1:]:
        r = check(f"/home/claude/mechv2/runs/{mid}")
        allres[mid] = r
        print(f"== {mid}: {r['lines']} lines, {r['reversible_pairs']} reversible pairs, {r['irreversible']} irreversible, "
              f"{r['species']} species; temperature-dependent k: {r['k_temperature_dependent']}")
        c1 = r["case1"]
        print(f"   Case 1: mechanism violates Wegscheider: {c1['mechanism_violates']} ({c1['independent_cycles']} independent cycles); "
              f"Kintecus listed {len(c1['cycles'])} cycle(s): " +
              ", ".join(f"{c.get('closure_error_decades','?')} dec" for c in c1["cycles"]))
        for case in (2, 3, 4):
            L = r[f"case{case}"]
            print(f"   Case {case}: Kintecus printed {len(L)} loop(s); verified illegal: {sum(x['illegal'] for x in L)}"
                  + ("".join(f"\n      NOT CONFIRMED: {x['printed']} closes={x['closes_exactly']} support_exists={x['loop_with_this_support_exists']} backward_irr={x['irreversible_backward']}" for x in L if not x['illegal'])))
        kin_lines = sorted({ln for case in (2, 3, 4) for x in r[f"case{case}"] for ln in x["irreversible_forward"]})
        lp = r["lp_irreversible_lines_on_illegal_loops"]
        print(f"   Exact LP: illegal loop exists: {r['lp_illegal_loop_exists']}; irreversible lines on some illegal loop: {len(lp)} of {r['irreversible']}")
        print(f"   Irreversible lines in Kintecus's printed loops: {len(kin_lines)}; all of them on LP's list: {set(kin_lines) <= set(lp)}; "
              f"LP lines not in any printed loop: {sorted(set(lp) - set(kin_lines))}")
    json.dump(allres, open("/home/claude/mechv2/mechv_indep_4.json", "w"), indent=1, default=str)
