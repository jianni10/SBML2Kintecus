"""compare_mechv.py -- compare -MECHV result CSVs from runs in different folders (or builds).

Each file is a my_mechv_results.csv from run_mechv.py, or mechv_results_20261215.csv (the published run).
Only models that completed in every file are compared. Prints, per case 1-4, how many models disagree
and which, and writes mechv_compare.csv (one row per model that disagrees anywhere).

Usage (from the biomodels folder):
  python mechv\\compare_mechv.py C:\\m_out\\my_mechv_results.csv C:\\m2_out\\my_mechv_results.csv
  python mechv\\compare_mechv.py mechv\\mechv_results_20261215.csv C:\\m_out\\my_mechv_results.csv C:\\m2_out\\my_mechv_results.csv
"""
import csv
import os
import sys


def load(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return {r["id"]: r for r in csv.DictReader(fh)}


def cases(r):
    return {c.strip() for c in (r.get("cases") or "").split(",") if c.strip()}


def main(paths):
    if len(paths) < 2:
        sys.exit(__doc__)
    runs = [load(p) for p in paths]
    labels = [f"run{i + 1}" for i in range(len(paths))]
    for lab, p in zip(labels, paths):
        print(f"{lab}: {p}")
    ids = sorted(set.intersection(*[set(r) for r in runs]))
    done = [i for i in ids if all(r[i]["status"] == "completed" for r in runs)]
    print(f"\nmodels in every file: {len(ids)};  completed in every file: {len(done)}")
    status_diff = [i for i in ids if len({r[i]['status'] == 'completed' for r in runs}) > 1]
    if status_diff:
        print(f"completed in some files only ({len(status_diff)}): " +
              ", ".join(f"{i} [" + " | ".join(r[i]['status'][:40] for r in runs) + "]" for i in status_diff))
    rows = {}
    for k in "1234":
        diff = [i for i in done if len({k in cases(r[i]) for r in runs}) > 1]
        counts = "  ".join(f"{lab} {sum(k in cases(r[i]) for i in done)}" for lab, r in zip(labels, runs))
        print(f"\nCase {k}: {len(diff)} models disagree.   Case {k} count: {counts}")
        if diff:
            print("   " + ", ".join(diff))
        for i in diff:
            rows.setdefault(i, {})[f"case{k}"] = " / ".join("yes" if k in cases(r[i]) else "no" for r in runs)
    nov = [i for i in done if len({not cases(r[i]) for r in runs}) > 1]
    print(f"\n'no violation' differs for {len(nov)} models" + (": " + ", ".join(nov) if nov else ""))
    out = os.path.join(os.getcwd(), "mechv_compare.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["id"] + [f"case{k} ({' / '.join(labels)})" for k in "1234"] + [f"cases {lab}" for lab in labels])
        for i in sorted(rows):
            w.writerow([i] + [rows[i].get(f"case{k}", "same") for k in "1234"] + [runs[j][i]["cases"] for j in range(len(runs))])
    print(f"\nwrote {out} ({len(rows)} models that disagree on any case)")
    if not rows and not status_diff:
        print("ALL RUNS AGREE.")


if __name__ == "__main__":
    main(sys.argv[1:])
