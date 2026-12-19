"""fbc2mps.py -- convert an SBML flux-balance model (fbc package) into a linear program in fixed-format MPS,
for Kintecus -linprog (IMSL READ_MPS + DENSE_LP / DLPRS / SLPRS).

    python fbc2mps.py MODEL.xml [--out DIR] [--id NAME]

Writes, in DIR (default: next to the SBML):
  NAME.mps          the LP: minimize OBJ subject to  S.v = 0 (one E row per species), lb <= v <= ub
  NAME_names.csv    short MPS name -> SBML id, SBML name, type, bounds, objective coefficient, stoichiometry count
  NAME_lp.txt       summary: sizes, objective, sign convention, bound counts, number rounding

Conventions
  * Columns R0001.. = reactions (fluxes v), rows M0001.. = species (non-boundary).  Short names keep every
    name within the 8 characters of fixed-format MPS; NAME_names.csv maps them back.
  * MPS minimizes. For an fbc objective of type "maximize" the OBJ row holds -c, so
        fbc objective value = -(MPS minimum).
    For "minimize" the OBJ row holds +c. NAME_lp.txt states which.
  * Infinite fbc bounds become MI (no lower bound) / PL (no upper bound); equal bounds become FX.
  * Numbers are written in at most 12 characters (the fixed-MPS field width) with the most significant digits
    that fit; the largest relative rounding is reported in NAME_lp.txt.

Needs Python 3.8+ and python-libsbml (pip install python-libsbml).
"""
import argparse, csv, math, os, sys
import libsbml


def num12(x):
    """Text of at most 12 characters for x. The magnitude is rounded first, in at most 11 characters
    (fixed, exponent or leading-dot form, whichever rounds least), and the sign is added after, so +v and -v
    always get identical digits: a reaction that consumes and releases equal amounts stays exactly balanced.
    (Rounding a negative value in 12 characters including its sign used to cost it a digit, e.g. BIOMD1063's
    biomass wrote -0.11682032 against +0.1168203202, which made the tRNA cycle balance only at zero growth.)
    IMSL READ_MPS reads the leading-dot form (.1168203202)."""
    if x == 0:
        return "0", 0.0
    m = abs(float(x))
    cands = [repr(m)]
    for p in range(16, -1, -1):
        for t in (f"{m:.{p}g}", f"{m:.{p}e}", f"{m:.{p}f}"):
            if "e" in t:
                a, e = t.split("e")
                t = f"{a}e{int(e)}"
            cands.append(t)
    best = None
    for t in cands:
        for u in (t, t[1:] if t.startswith("0.") else t):
            if len(u) <= 11 and u not in ("", "."):
                try:
                    err = abs(float(u) - m) / m
                except ValueError:
                    continue
                key = (err, "e" in u, len(u))          # least rounding, then plain notation, then shortest
                if best is None or key < best[2]:
                    best = (u, err, key)
    if best is None:
        raise ValueError(f"cannot write {x} in 12 characters")
    return ("-" + best[0] if x < 0 else best[0]), best[1]


def read_fbc(path):
    doc = libsbml.readSBMLFromFile(path)
    errs = [doc.getError(i) for i in range(doc.getNumErrors()) if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR]
    if errs:
        raise SystemExit(f"{path}: {len(errs)} SBML errors, first: {errs[0].getMessage()}")
    m = doc.getModel()
    fp = m.getPlugin("fbc")
    if fp is None:
        raise SystemExit(f"{path}: no fbc package - not a flux-balance model")
    ver = fp.getPackageVersion()
    params = {p.getId(): p.getValue() for p in m.getListOfParameters()}
    species = [s for s in m.getListOfSpecies() if not s.getBoundaryCondition()]
    sidx = {s.getId(): i for i, s in enumerate(species)}
    # fbc v1 bounds
    v1b = {}
    if ver == 1:
        for b in fp.getListOfFluxBounds():
            v1b.setdefault(b.getReaction(), {})[b.getOperation()] = b.getValue()
    rxns = []
    for r in m.getListOfReactions():
        st = {}
        for sr, sign in [(x, -1.0) for x in r.getListOfReactants()] + [(x, 1.0) for x in r.getListOfProducts()]:
            sp = sr.getSpecies()
            if sp not in sidx:
                continue                      # boundary species: no balance row
            stoich = sr.getStoichiometry() if sr.isSetStoichiometry() else 1.0
            st[sidx[sp]] = st.get(sidx[sp], 0.0) + sign * stoich
        st = {k: v for k, v in st.items() if v != 0.0}
        lb = -math.inf if r.getReversible() else 0.0
        ub = math.inf
        if ver >= 2:
            rp = r.getPlugin("fbc")
            if rp is not None and rp.isSetLowerFluxBound():
                lb = params[rp.getLowerFluxBound()]
            if rp is not None and rp.isSetUpperFluxBound():
                ub = params[rp.getUpperFluxBound()]
        else:
            b = v1b.get(r.getId(), {})
            for op, val in b.items():
                if op in ("greaterEqual", "greater"):
                    lb = val
                elif op in ("lessEqual", "less"):
                    ub = val
                elif op == "equal":
                    lb = ub = val
        rxns.append({"id": r.getId(), "name": r.getName(), "st": st, "lb": lb, "ub": ub, "c": 0.0})
    obj = fp.getActiveObjective() or (fp.getObjective(0) if fp.getNumObjectives() else None)
    if obj is None:
        raise SystemExit(f"{path}: fbc model without an objective")
    ridx = {r["id"]: i for i, r in enumerate(rxns)}
    for fo in obj.getListOfFluxObjectives():
        rxns[ridx[fo.getReaction()]]["c"] += fo.getCoefficient()
    sense = obj.getType()          # "maximize" / "minimize"
    species = [{"id": x.getId(), "name": x.getName()} for x in species]
    return {"model_id": m.getId(), "model_name": m.getName(), "fbc_version": ver, "species": species,
            "rxns": rxns, "objective_id": obj.getId(), "sense": sense}


def write_mps(lp, name, out):
    rx, sp = lp["rxns"], lp["species"]
    sgn = -1.0 if lp["sense"] == "maximize" else 1.0
    rn = [f"R{i + 1:04d}" for i in range(len(rx))]
    mn = [f"M{i + 1:04d}" for i in range(len(sp))]
    worst = 0.0

    def field(code, a, b, c="", d="", e=""):
        s = f" {code:<2s} {a:<8s}  {b:<8s}  {c:>12s}"
        if d:
            s += f"   {d:<8s}  {e:>12s}"
        return s.rstrip()

    L = [f"NAME          {name}", "ROWS", " N  OBJ"]
    L += [f" E  {m}" for m in mn]
    L.append("COLUMNS")
    for j, r in enumerate(rx):
        ents = []
        if r["c"] != 0.0:
            t, e = num12(sgn * r["c"]); worst = max(worst, e); ents.append(("OBJ", t))
        for i in sorted(r["st"]):
            t, e = num12(r["st"][i]); worst = max(worst, e); ents.append((mn[i], t))
        if not ents:                                     # a column must appear: give it a zero OBJ entry
            ents.append(("OBJ", "0"))
        for k in range(0, len(ents), 2):
            pair = ents[k:k + 2]
            L.append(field("", rn[j], pair[0][0], pair[0][1], *(pair[1] if len(pair) > 1 else ("", ""))))
    L.append("RHS")
    L.append(field("", "RHS", mn[0] if mn else "OBJ", "0"))
    L.append("BOUNDS")
    counts = {"FR": 0, "MI": 0, "PL": 0, "FX": 0, "LO": 0, "UP": 0}
    for j, r in enumerate(rx):
        lb, ub = r["lb"], r["ub"]
        if lb == ub and math.isfinite(lb):
            t, e = num12(lb); worst = max(worst, e); L.append(field("FX", "BND", rn[j], t)); counts["FX"] += 1; continue
        if lb == -math.inf and ub == math.inf:
            L.append(field("FR", "BND", rn[j])); counts["FR"] += 1; continue
        if lb == -math.inf:
            L.append(field("MI", "BND", rn[j])); counts["MI"] += 1
        elif lb != 0.0:
            t, e = num12(lb); worst = max(worst, e); L.append(field("LO", "BND", rn[j], t)); counts["LO"] += 1
        if ub == math.inf:
            if lb == -math.inf:
                pass                                   # MI already leaves the upper bound at +inf
            # default upper bound is +inf: nothing to write
        else:
            t, e = num12(ub); worst = max(worst, e); L.append(field("UP", "BND", rn[j], t)); counts["UP"] += 1
    L.append("ENDATA")
    with open(os.path.join(out, f"{name}.mps"), "w", newline="\r\n") as fh:
        fh.write("\n".join(L) + "\n")
    with open(os.path.join(out, f"{name}_names.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["mps_name", "type", "sbml_id", "sbml_name", "lower_bound", "upper_bound", "objective_coefficient", "nonzeros"])
        for j, r in enumerate(rx):
            w.writerow([rn[j], "reaction", r["id"], r["name"], r["lb"], r["ub"], r["c"], len(r["st"])])
        for i, s in enumerate(sp):
            w.writerow([mn[i], "species", s["id"], s["name"], "", "", "", ""])
    nnz = sum(len(r["st"]) for r in rx)
    obj_terms = [(rn[j], r["id"], r["c"]) for j, r in enumerate(rx) if r["c"] != 0.0]
    S = [f"{name}: SBML fbc v{lp['fbc_version']} model '{lp['model_id']}' ({lp['model_name']}) as a linear program",
         f"  variables (reactions, columns R0001..): {len(rx)}",
         f"  constraints (species balances S.v = 0, rows M0001..): {len(sp)}",
         f"  nonzeros in S: {nnz}  ({nnz / max(1, len(rx)):.2f} per column; dense S would be {len(sp)} x {len(rx)} = "
         f"{len(sp) * len(rx) * 8 / 1e6:.1f} MB in double precision)",
         f"  objective '{lp['objective_id']}': {lp['sense']} " + " + ".join(f"{c:g}*{rid} ({mn_})" for mn_, rid, c in obj_terms),
         f"  MPS objective row OBJ = {'-' if lp['sense'] == 'maximize' else '+'}(fbc objective); MPS minimizes, so "
         f"fbc objective value = {'-' if lp['sense'] == 'maximize' else '+'}(MPS minimum)",
         "  bounds: " + ", ".join(f"{k} {v}" for k, v in counts.items()) +
         f"; finite bound values used: {sorted({b for r in rx for b in (r['lb'], r['ub']) if math.isfinite(b)})[:12]}",
         f"  largest relative rounding of a number to the 12-character MPS field: {worst:.2e}"]
    with open(os.path.join(out, f"{name}_lp.txt"), "w") as fh:
        fh.write("\n".join(S) + "\n")
    return S


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sbml")
    ap.add_argument("--out")
    ap.add_argument("--id")
    a = ap.parse_args()
    out = a.out or os.path.dirname(os.path.abspath(a.sbml))
    os.makedirs(out, exist_ok=True)
    name = a.id or os.path.splitext(os.path.basename(a.sbml))[0]
    for line in write_mps(read_fbc(a.sbml), name, out):
        print(line)


if __name__ == "__main__":
    main()
