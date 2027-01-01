#!/usr/bin/env python3
"""rerun_timeouts.py -- run again only the models that ran out of time in RUN_ALL_CHECKS.bat, with new limits.

It reads kintcheck_report.csv, takes the rows marked TIMEOUT, STALLED or TOO_SLOW and runs those models with the same
switches and the new limits. A model that finished in an earlier rerun is not run again. The first report is not changed:
each rerun writes its own kintcheck_rerun_1.csv/.txt, kintcheck_rerun_2.csv/.txt, ... The run folders in kintcheck_work are
replaced by the new runs and kept, so MAKE_COMPARISONS.bat then uses the new results.

    python rerun_timeouts.py --kintecus C:\\Kintecus\\Kintecus.exe CAP STALL      (seconds; 0 = no limit)
    python rerun_timeouts.py --list                                            only show which models would be run
"""
import argparse, csv, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LATE = ("TIMEOUT", "STALLED", "TOO_SLOW")


def rows(p):
    with open(p, newline="", encoding="utf-8-sig", errors="replace") as fh:
        return [r for r in csv.DictReader(fh) if r.get("id") and r.get("check")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cap", nargs="?"); ap.add_argument("stall", nargs="?")
    ap.add_argument("--kintecus", default=os.environ.get("KINTECUS_EXE", r"C:\Kintecus\Kintecus.exe"))
    ap.add_argument("--list", action="store_true"); ap.add_argument("--runner", help=argparse.SUPPRESS)
    a = ap.parse_args()
    first = os.path.join(HERE, "kintcheck_report.csv")
    if not os.path.exists(first):
        sys.exit("kintcheck_report.csv was not found here: run RUN_ALL_CHECKS.bat first.")
    last = {r["id"]: r for r in rows(first)}; n = 0
    old = sorted((int(m[1]), f) for f in os.listdir(HERE) for m in [re.fullmatch(r"kintcheck_rerun_(\d+)\.csv", f)] if m)
    for n, f in old:                                          # later results replace earlier ones
        last.update({r["id"]: r for r in rows(os.path.join(HERE, f))})
    todo = [r for r in last.values() if r["check"] in LATE]
    if not todo:
        print("No model is marked TIMEOUT, STALLED or TOO_SLOW. Nothing to rerun."); return
    print(f"{len(todo)} to rerun:")
    for r in todo:
        print(f"  {r['id']}  {r['check']:<9} {r.get('kintecus_message', '')}")
    if a.list:
        return

    def ask(v, what, d):
        while True:
            v = v if v is not None else input(f"{what} in seconds, 0 = no limit [{d}]: ").strip() or d
            try:
                if float(v) >= 0:
                    return v
            except ValueError:
                pass
            print(f"  not a number of seconds: {v}"); v = None
    cap = ask(a.cap, "Maximum time per model", "14400"); stall = ask(a.stall, "Stall time (no new output row)", "7200")
    name = f"kintcheck_rerun_{n + 1}"; jobs = os.path.join(HERE, name + "_models.csv")
    with open(jobs, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh); w.writerow(["id", "switches"]); w.writerows([r["id"], r.get("switches", "")] for r in todo)
    cmd = [sys.executable, os.path.join(HERE, "kintcheck.py"), "--kintecus", a.kintecus, "--jobs", jobs, "--name", name,
           "--cap", cap, "--stall", stall, "--no-projection", "--keep", "--progress", "60"]
    if a.runner:
        cmd += ["--runner", a.runner]
    print(flush=True); sys.exit(subprocess.call(cmd, cwd=HERE))


if __name__ == "__main__":
    main()
