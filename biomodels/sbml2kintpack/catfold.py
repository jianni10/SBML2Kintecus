"""catfold.py : fold catalysts into the rate (2026-12-11). Converter variant flag +catfold; also a CLI:
    python catfold.py IN.kintpack OUT.kintpack [SPECIES ...]
A model line with a species on both sides, 'A+D+S[USER;v:(e)]==>B+D', is written 'A+S[USER;v,cD:((e)*cD)]==>B'
(plain 'k: A+D==>B+D' becomes 'A+S[USER;cD:(k*cD)]==>B' with column 1 = 1; a line whose reactants are all catalysts
gets the constant species 'source' as its reactant). Same rate, same net change, but D no longer gets -r and +r from
the line. Workaround for the Kintecus summation issue in repros/CATALYST_CANCEL_0666: a fast catalytic line wipes out
a slow change of its catalyst. With SPECIES given, only those catalysts are folded."""
import json, re, sys


def _split(side):
    out, d, cur = [], 0, ""
    for ch in side:
        if ch == "[": d += 1
        if ch == "]": d -= 1
        if ch == "+" and d == 0:
            out.append(cur); cur = ""
        else:
            cur += ch
    out.append(cur)
    return [x for x in out if x]


def _coef(t):
    m = re.fullmatch(r"(\d*\.?\d*)([A-Za-z_].*)", t)
    return (float(m.group(1)) if m.group(1) else 1.0, m.group(2))


def fold(model_rows, species_rows, only=()):
    """Rewrite model rows in place; returns the number of lines folded."""
    only = set(only)
    has_source = any(r and r[0] == "source" and len(r) > 6 and r[6] not in ("No", "") for r in species_rows)
    n = 0
    for r in model_rows:
        if not r or r[0] in ("#", "END") or len(r) < 4 or "==>" not in str(r[3]):
            continue
        L, R = r[3].split("==>")
        lt, rt = _split(L), _split(R)
        user = [x for x in lt if x.startswith("S[")]
        lc = [_coef(x) for x in lt if not x.startswith("S[")]
        rc = [_coef(x) for x in rt]
        cats = [s for c, s in lc if c == 1.0 and (1.0, s) in rc and (not only or s in only)]
        if not cats or (user and not user[0].startswith("S[USER;")):
            continue
        if all(s in cats for c, s in lc) and not has_source:
            cats = cats[:-1]
            if not cats:
                continue
        for s in cats:
            lc.remove((1.0, s)); rc.remove((1.0, s))
        if not lc:
            lc = [(1.0, "source")]
        cv = ",".join("c" + s for s in cats); cm = "*".join("c" + s for s in cats)
        if user:
            m = re.fullmatch(r"S\[USER;([^:]*):\((.*)\)\]", user[0], re.S)
            if not m:
                continue
            u = f"S[USER;{m.group(1)},{cv}:(({m.group(2)})*{cm})]"
            k = r[0]
        else:
            u = f"S[USER;{cv}:({r[0]}*{cm})]"; k = "1"
        f = lambda c, s: (s if c == 1.0 else f"{c:g}{s}")
        r[0] = k
        r[3] = "+".join([f(c, s) for c, s in lc] + [u]) + "==>" + ("+".join(f(c, s) for c, s in rc) or "sink")
        if len(r) > 4:
            r[4] = (r[4] + " " if r[4] else "") + f"(catalyst {', '.join(cats)} folded into the rate)"
        n += 1
    return n


if __name__ == "__main__":
    src, dst, only = sys.argv[1], sys.argv[2], sys.argv[3:]
    p = json.load(open(src))
    n = fold(p["grids"]["model"]["rows"], p["grids"]["species"]["rows"], only)
    json.dump(p, open(dst, "w"), indent=1)
    print(f"{n} lines folded")
