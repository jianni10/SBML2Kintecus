#!/usr/bin/env python3
"""make_compare.py -- after RUN_ALL_CHECKS.bat ... --keep: one Excel-ready file per model with the Kintecus and SBML
values side by side.

Reads    kintcheck_work\\<ID>\\CONC.TXT   what Kintecus wrote
         references\\<ID>.csv            the SBML result
Writes   kintcheck_compare\\<ID>_compare.csv
             Time | for every species: Kintecus, SBML, difference as % of the species' SBML peak | Kintecus row
             (Kintecus row = "exact" when CONC.TXT has a row at that time, "interpolated" between two rows when not)
         kintcheck_compare\\_SUMMARY.csv  one row per model, largest difference first

Nothing is run and nothing in the other folders is changed. Python 3.8 or newer, no extra packages.

    python make_compare.py                                  all models that have a run folder
    python make_compare.py BIOMD0000000010 24 373           only these (the full ID or just the number)
    options: --work FOLDER  --refs FOLDER  --out FOLDER
"""
import argparse, bisect, csv, math, os, sys
from kintcheck import read_conc, read_reference          # the same readers the checker uses

HERE = os.path.dirname(os.path.abspath(__file__))


def one(mid, conc, ref_path, out):
    r = {"id": mid}
    if not os.path.exists(conc):
        r["note"] = "no CONC.TXT: Kintecus wrote no output"; return r
    if not os.path.exists(ref_path):
        r["note"] = "no SBML reference file for this model"; return r
    tk, cols = read_conc(conc)
    if not tk:
        r["note"] = "CONC.TXT has no rows"; return r
    meta, names, scale, rows = read_reference(ref_path)
    t_end, samp = float(meta["t_end"][0]), float(meta["t_end"][2])
    order = sorted(range(len(tk)), key=lambda i: tk[i]); t = [tk[i] for i in order]
    tol = 1e-6 * max(samp, 1e-300)
    use = [(j, n) for j, n in enumerate(names) if n.upper() in cols]
    col = {j: [cols[n.upper()][i] for i in order] for j, n in use}
    head = ["Time"]
    for _, n in use:
        head += [f"{n} Kintecus", f"{n} SBML", f"{n} diff % of peak"]
    head.append("Kintecus row")
    worst = (-1.0, "", "", "", ""); n_int = n_rows = 0
    with open(os.path.join(out, mid + "_compare.csv"), "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh); w.writerow(head)
        for x in rows:
            line = [x[0]]; k = bisect.bisect_left(t, x[0] - tol); how = "exact"; f = 0.0
            if x[0] > t[-1] + tol:
                how = "not reached"
            elif not (k < len(t) and abs(t[k] - x[0]) <= tol):          # between two rows, as in the checker
                how = "interpolated"; k = min(max(k, 1), len(t) - 1)
                f = (x[0] - t[k - 1]) / (t[k] - t[k - 1]) if t[k] > t[k - 1] else 0.0
            for j, n in use:
                s = x[j + 1]
                if how == "not reached":
                    line += ["", s, ""]; continue
                c = col[j]; v = c[k] if how == "exact" else c[k - 1] + (c[k] - c[k - 1]) * f
                e = abs(v - s) / scale[j] * 100 if math.isfinite(v) else math.inf
                line += [v, s, e]
                if e > worst[0]:
                    worst = (e, n, x[0], v, s)
            n_int += how == "interpolated"; n_rows += how != "not reached"
            w.writerow(line + [how])
    notes = []
    if t[-1] < t_end * (1 - 1e-6):
        notes.append(f"Kintecus stopped at t = {t[-1]:g} of {t_end:g}: compared up to there")
    miss = [n for n in names if n.upper() not in cols]
    if miss:
        notes.append("not in CONC.TXT: " + ", ".join(miss[:5]))
    if mid[-4:] in ("0373", "0374", "0375", "0376", "0682"):
        notes.append("bursting model: its spikes shift with any solver's tolerance, so a large difference is expected")
    r.update(largest_difference_percent_of_peak=worst[0], species=worst[1], at_time=worst[2], kintecus_value=worst[3],
             sbml_value=worst[4], species_compared=len(use), rows_compared=n_rows, rows_interpolated=n_int,
             reference_made_with=", ".join(x for x in meta.get("source", [])[:3] if x), note="; ".join(notes),
             file=mid + "_compare.csv")
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="*"); ap.add_argument("--work", default=os.path.join(HERE, "kintcheck_work"))
    ap.add_argument("--refs", default=os.path.join(HERE, "references")); ap.add_argument("--out", default=os.path.join(HERE, "kintcheck_compare"))
    a = ap.parse_args()
    if not os.path.isdir(a.work):
        sys.exit(f"No run folder: {a.work}\nRun RUN_ALL_CHECKS.bat with --keep first.")
    ids = [x.upper() if x.upper().startswith("BIOMD") else f"BIOMD{int(x):010d}" for x in a.ids] or \
          sorted(d for d in os.listdir(a.work) if os.path.isdir(os.path.join(a.work, d)))
    os.makedirs(a.out, exist_ok=True); R = []
    for i, m in enumerate(ids, 1):
        try:
            r = one(m, os.path.join(a.work, m, "CONC.TXT"), os.path.join(a.refs, m + ".csv"), a.out)
        except PermissionError:
            r = {"id": m, "note": "could not write the file: it is open in Excel"}
        except Exception as ex:
            r = {"id": m, "note": f"error: {type(ex).__name__}: {ex}"}
        R.append(r); e = r.get("largest_difference_percent_of_peak")
        print(f"[{i}/{len(ids)}] {m}  " + (f"{e:.4g}%  {r['species']}" if e is not None else "-") + (f"   ({r['note']})" if r.get("note") else ""), flush=True)
    R.sort(key=lambda r: -r.get("largest_difference_percent_of_peak", -1))
    F = ["id", "largest_difference_percent_of_peak", "species", "at_time", "kintecus_value", "sbml_value", "species_compared",
         "rows_compared", "rows_interpolated", "reference_made_with", "note", "file"]
    p = os.path.join(a.out, "_SUMMARY.csv")
    try:
        fh = open(p, "w", newline="", encoding="utf-8-sig")
    except PermissionError:
        p = os.path.join(a.out, "_SUMMARY_new.csv"); fh = open(p, "w", newline="", encoding="utf-8-sig")
    with fh:
        w = csv.DictWriter(fh, F); w.writeheader(); w.writerows(R)
    n = sum("file" in r for r in R)
    print(f"\n{n} comparison files written to {a.out}\nStart with {p}")
    if n < len(R):
        print(f"{len(R) - n} models have no comparison file; the note column says why.")


if __name__ == "__main__":
    main()
