"""run_linprog_checks.py -- run every <ID>.mps in this folder through Kintecus -linprog and check each result.

    python tools/run_linprog_checks.py --kintecus C:\\Kintecus\\Kintecus.exe [--solver 0] [--maxiter N]
    python tools/run_linprog_checks.py --kintecus Kintecus.exe --runner "wine {cmd}"      (outside Windows)

For each model: copies <ID>.mps into work/<ID>/, runs  Kintecus -linprog:SOLVER:<ID>.mps[:MAXITER]  there, and checks
work/<ID>/LINPROG.TXT with check_lp_solution.py against <ID>_reference.txt (species balances, bounds, objective
within 1e-6 of the reference optimum). Writes linprog_report.csv and linprog_report.txt next to the .mps files.
Python 3.8+, no extra packages.
"""
import argparse, csv, os, re, shlex, shutil, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.dirname(HERE)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kintecus", required=True, help="path of Kintecus.exe")
    ap.add_argument("--runner", help='launch template outside Windows, e.g. "wine {cmd}"')
    ap.add_argument("--solver", type=int, default=0, help="0 automatic (default), 1 DENSE_LP, 2 DLPRS, 3 SLPRS")
    ap.add_argument("--maxiter", type=int, help="SLPRS iteration limit (default: Kintecus' own)")
    ap.add_argument("--timeout", type=int, default=1800, help="seconds per model (default 1800)")
    a = ap.parse_args()
    exe = os.path.abspath(a.kintecus)
    ids = sorted(f[:-4] for f in os.listdir(TOP) if f.lower().endswith(".mps"))
    rows = []
    for mid in ids:
        work = os.path.join(TOP, "work", mid)
        shutil.rmtree(work, ignore_errors=True)
        os.makedirs(work)
        shutil.copy(os.path.join(TOP, mid + ".mps"), work)
        sw = f"-linprog:{a.solver}:{mid}.mps" + (f":{a.maxiter}" if a.maxiter else "")
        cmd = [exe, sw]
        if a.runner:
            cmd = shlex.split(a.runner.replace("{cmd}", " ".join(shlex.quote(c) for c in cmd)))
        t0 = time.time()
        try:
            out = subprocess.run(cmd, cwd=work, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, timeout=a.timeout).stdout.decode("latin-1", "replace")
        except subprocess.TimeoutExpired:
            out = "TIMEOUT"
        secs = time.time() - t0
        with open(os.path.join(work, "console.txt"), "w") as fh:
            fh.write(out)
        lp = os.path.join(work, "LINPROG.TXT")
        line = next((l.strip() for l in out.splitlines() if l.strip().startswith("-linprog")), "")
        solver, obj, result, detail = "", "", "NO OUTPUT", ""
        if os.path.exists(lp):
            txt = open(lp, encoding="latin-1").read()
            m = re.search(r"^# result from (\S+)", txt, re.M)
            solver = m.group(1) if m else ""
            m = re.search(r"^OBJECTIVE_NEGATED\s+(\S+)", txt, re.M)
            obj = m.group(1) if m else ""
            chk = [sys.executable, os.path.join(HERE, "check_lp_solution.py"), os.path.join(TOP, mid + ".mps"), lp,
                   "--reference", os.path.join(TOP, mid + "_reference.txt")] + (["--objective", obj] if obj else [])
            c = subprocess.run(chk, stdout=subprocess.PIPE, stderr=subprocess.STDOUT).stdout.decode()
            result = "PASS" if "RESULT: PASS" in c else "FAIL"
            m = re.search(r"objective recomputed.*", c)
            detail = re.sub(r"\s+", " ", m.group(0)) if m else c.strip().splitlines()[-1] if c.strip() else ""
        rows.append({"id": mid, "result": result, "solver": solver, "objective": obj, "seconds": f"{secs:.1f}",
                     "kintecus_line": line, "check": detail, "switch": sw})
        print(f"{mid}  {result:9s} {solver:9s} {secs:7.1f} s  {detail}", flush=True)
    with open(os.path.join(TOP, "linprog_report.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    with open(os.path.join(TOP, "linprog_report.txt"), "w") as fh:
        fh.write(f"Kintecus -linprog checks   {time.strftime('%Y-%m-%d %H:%M')}   {exe}\n")
        fh.write(f"PASS {sum(r['result'] == 'PASS' for r in rows)} of {len(rows)}\n\n")
        for r in rows:
            fh.write(f"{r['id']}  {r['result']:9s} {r['solver']:9s} {r['seconds']:>7s} s  {r['check']}\n")
    print(f"PASS {sum(r['result'] == 'PASS' for r in rows)} of {len(rows)}; report: linprog_report.csv / .txt")


if __name__ == "__main__":
    main()
