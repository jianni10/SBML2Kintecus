"""run_mechv.py -- run Kintecus mechanism validation (-MECHV) on every .kintpack and tabulate the four cases.

Cases (Kintecus manual, Mechanism Validation chapter):
  1  microscopic reversibility / rate-constant consistency around reversible cycles (Wegscheider)
  2  illegal irreversible loop(s) found by the first rho-reduction
  3  illegal irreversible loop(s) found by the second rho-reduction
  4  illegal irreversible loop(s) found by linear programming
-MECHV is a separate test from the concentration checks: no CONC.TXT is used or kept.

Packs with one reaction line or fewer are skipped (nothing to validate). A mechanism with
one or more non-integer coefficients is not validated (J. Ianni, 2026-12-26). These are found from the reaction column
of the pack and from fractional_stoichiometry_models.csv, which adds the models whose SBML fraction the converter moved
into the rate. Constant (fixed) species are
released for the analysis, as in the published run. Each model runs as:  Kintecus.exe -ig:mass -MECHV
Kintecus writes its report straight to the console, so the console is captured through a pseudo-console:
on Windows with the pywinpty package (python -m pip install pywinpty), elsewhere with a POSIX pty
(for example --runner "wine {cmd}").

Run one model at a time (as this script does): two or three -MECHV runs at once can run the PC out of memory
on the largest models. With builds before 2026-12-26 the Case 4 (LP) verdict of some models depends on the run folder
(CASE4_PATH_DEPENDENCE.txt); Cases 1-3 reproduce the published run exactly.

Output (in --out, default this folder):
  my_mechv_results.csv   one row per pack, same columns as mechv_results_20261226c.csv
  my_mechv_summary.txt   counts per case
  <work>\\<ID>\\view.txt   the Kintecus report of each model (kept)

Usage (from the biomodels folder):
  python mechv\\run_mechv.py --kintecus C:\\Kintecus\\Kintecus.exe
  python mechv\\run_mechv.py --kintecus ... --only BIOMD0000000230 BIOMD0000000094 --cap 1800
  python mechv\\run_mechv.py --kintecus ... --only BIOMD0000000094 --extra "-DEBUG"   (Kintecus debug listing)
"""
import argparse
import collections
import csv
import glob
import json
import os
import re
import shlex
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(HERE, "scripts"))
sys.path.insert(0, os.path.join(ROOT, "runkintpack"))
import mechv_parse as MP          # noqa: E402
import runkintpack as RK          # noqa: E402

ANSI = re.compile(r"\x1b\[[0-9;?]*[a-zA-Z]|\x1b\][^\x07]*\x07")


def reaction_lines(pack):
    rows = pack["grids"]["model"]["rows"]
    return [r for r in rows if r and str(r[0]).strip() and not str(r[0]).lstrip().startswith("#")
            and str(r[0]).strip().upper() != "END"]


def fractional_terms(pack):
    """Terms of the reaction column with a fractional coefficient, e.g. 0.5ATP ([USER;...] text is ignored)."""
    found = []
    for r in reaction_lines(pack):
        rx = next((str(x) for x in r if "==>" in str(x)), "")
        for t in re.split(r"\+|==>", re.sub(r"\[[^\]]*\]", "", rx)):
            m = re.match(r"\s*(\d*\.?\d+(?:[eE][-+]?\d+)?)", t)
            if m and abs(float(m.group(1)) - round(float(m.group(1)))) > 1e-12:
                found.append(t.strip())
    return found


def fractional_list():
    """IDs in fractional_stoichiometry_models.csv (next to this script)."""
    p = os.path.join(HERE, "fractional_stoichiometry_models.csv")
    if not os.path.exists(p):
        sys.exit(f"Missing {p}: needed to skip the models with fractional stoichiometry")
    return {r["id"].upper() for r in csv.DictReader(open(p, newline=""))}


def write_deck(pack, d):
    """Kintecus input files for the analysis, with constant species released (as published)."""
    os.makedirs(d, exist_ok=True)
    released = []
    for r in pack["grids"]["species"]["rows"]:
        name = str(r[0]).strip() if r else ""
        if name and not name.startswith("#") and name.upper() != "END":
            if len(r) > 6 and str(r[6]).strip().upper() not in ("NO", "N", ""):
                released.append(f"{name}={r[6]}")
                r[6] = "No"
    RK.Deck(pack).write(d, False)
    return released


def run_console(argv, cwd, cap, runner):
    """Run argv in a pseudo-console; return (captured text, seconds, timed_out)."""
    start = time.time()
    out, timed_out = [], False
    if os.name == "nt" and not runner:
        try:
            from winpty import PtyProcess
        except ImportError:
            sys.exit("pywinpty is needed on Windows:  python -m pip install pywinpty")
        import threading
        p = PtyProcess.spawn(subprocess.list2cmdline(argv), cwd=cwd, dimensions=(60, 250))

        def reader():                              # p.read blocks, so read in a thread
            while True:
                try:
                    chunk = p.read(65536)
                except Exception:                  # EOFError when the console closes
                    break
                if chunk:
                    out.append(chunk)
                elif not p.isalive():
                    break
        th = threading.Thread(target=reader, daemon=True)
        th.start()
        while th.is_alive():
            if cap and time.time() - start > cap:
                timed_out = True
                break
            if not p.isalive():
                th.join(5)                         # collect what is still buffered
                break
            time.sleep(0.2)
        if p.isalive():
            try:
                p.terminate(force=True)
            except Exception:
                pass
    else:
        import pty
        import select
        cmd = runner.replace("{cmd}", " ".join(shlex.quote(a) for a in argv)) if runner else " ".join(shlex.quote(a) for a in argv)
        master, slave = pty.openpty()
        try:
            import fcntl
            import struct
            import termios
            fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack("HHHH", 60, 250, 0, 0))
        except Exception:
            pass
        p = subprocess.Popen(cmd, shell=True, cwd=cwd, stdin=slave, stdout=slave, stderr=slave, start_new_session=True)
        os.close(slave)
        while True:
            if cap and time.time() - start > cap:
                timed_out = True
                break
            r, _, _ = select.select([master], [], [], 0.5)
            if r:
                try:
                    data = os.read(master, 65536)
                except OSError:
                    break
                if not data:
                    break
                out.append(data.decode("latin-1", errors="replace"))
            elif p.poll() is not None:
                break
        if p.poll() is None:
            import signal
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except Exception:
                p.kill()
        try:
            p.wait(timeout=10)
        except Exception:
            pass
        os.close(master)
    return "".join(out), time.time() - start, timed_out


def classify(d, model_lines, secs, timed_out, cap, released):
    v = open(os.path.join(d, "view.txt"), encoding="latin-1", errors="replace").read()
    r = MP.parse(d)
    is_user = lambda n: 0 < n <= len(model_lines) and "USER" in model_lines[n - 1].upper()
    c1 = r.get("c1_failures", 0) or 0
    c1_user = 0
    blocks = re.findall(r"in your MODEL spreadsheet\s*\n((?:\s*\d+\s*,\s*\d+\s*\[\s*\d+\s*\]\s*\n)+)",
                        MP.section(v, "Performing Microscopic Reversibility", "Adding in an additional") or
                        MP.section(v, "Performing Microscopic Reversibility", "There are NO additional") or
                        MP.section(v, "Performing Microscopic Reversibility", None))
    for blk in blocks:
        pairs = re.findall(r"\d+\s*,\s*(\d+)\s*\[\s*(\d+)\s*\]", blk)
        if any(is_user(int(a)) or is_user(int(b)) for a, b in pairs):
            c1_user += 1
    ended = "Ending mechanism validation" in v or "There are NO additional irreversible reactions" in v
    sz0 = re.search(r"Error(\(part2\))?: sz=0", v) is not None
    fatal = re.search(r"FATAL\s+Error\s*#\s*(\d+)", v, re.I)
    cases = [k for k, hit in ((1, c1 > 0), (2, r.get("c2")), (3, r.get("c3")), (4, r.get("c4"))) if hit]
    if ended:
        status = "completed"
    elif sz0:
        status = 'stopped: Kintecus message "sz=0, should i stop here with reaction network that has all loops?"' + \
                 (" (in the full-mechanism analysis)" if "(part2)" in v else "")
    elif fatal:
        status = f"stopped: FATAL Error #{fatal.group(1)}"
    elif timed_out:
        status = f"stopped: did not finish within {cap:.0f} s"
    elif re.search(r"^\s*Killed\s*$", v, re.M) or "insufficient virtual memory" in v.lower():
        status = "stopped: out of memory (killed by the system)"
    elif not r.get("ran"):
        status = "stopped: -MECHV did not start (see view.txt)"
    else:
        status = "stopped: ended before the analysis finished (see view.txt)"
    return dict(cases=",".join(map(str, cases)), n_cases=len(cases), case1_loops=c1,
                case1_loops_with_user_lines=c1_user,
                case1_skipped=("yes (invalid loops)" if r.get("c1_skipped") else ""),
                no_reversible=("yes" if r.get("no_reversible") else ""),
                case2_loops=r.get("c2_loops", 0), case3_loops=r.get("c3_loops", 0), case4_loops=r.get("c4_loops", 0),
                lp_may_be_incomplete=("yes" if r.get("lp_incomplete") else ""),
                status=status, seconds=round(secs, 1),
                constants_released=f"{released[:6]} {len(released)}")


def main():
    ap = argparse.ArgumentParser(description="Run Kintecus -MECHV on every .kintpack and tabulate cases 1-4")
    ap.add_argument("--kintecus", default=os.environ.get("KINTECUS_EXE", os.path.join(ROOT, "Kintecus.exe")))
    ap.add_argument("--packs", default=ROOT, help="folder searched (recursively) for .kintpack files")
    ap.add_argument("--work", default=os.path.join(ROOT, "mechv_work"), help="one folder per model; view.txt kept")
    ap.add_argument("--out", default=HERE, help="where my_mechv_results.csv and my_mechv_summary.txt go")
    ap.add_argument("--only", nargs="*", help="only these model IDs")
    ap.add_argument("--cap", type=float, default=900, help="seconds allowed per model (0 = no limit); default 900")
    ap.add_argument("--runner", default="", help='launch template outside Windows, e.g. "wine {cmd}"')
    ap.add_argument("--extra", default="", help='more Kintecus switches, e.g. --extra "-DEBUG"')
    a = ap.parse_args()
    if not os.path.exists(a.kintecus) and not a.runner:
        sys.exit(f"Kintecus.exe not found: {a.kintecus}")
    skip = {os.path.abspath(a.work)}
    packs = sorted(p for p in glob.glob(os.path.join(a.packs, "**", "*.kintpack"), recursive=True)
                   if not any(os.path.abspath(p).startswith(s) for s in skip))
    if a.only:
        want = {x.upper() for x in a.only}
        packs = [p for p in packs if os.path.basename(p).split(".")[0].split("_")[0].upper() in want]
    rows = []
    frac_ids = fractional_list()
    for i, pf in enumerate(packs, 1):
        mid = os.path.basename(pf).split(".")[0].split("_")[0]
        pack = json.load(open(pf, encoding="utf-8"))
        lines = reaction_lines(pack)
        user = sum(1 for r in lines if "USER" in " ".join(str(x) for x in r).upper())
        base = dict(id=mid, reaction_lines=len(lines), user_lines=user)
        if len(lines) <= 1:
            rows.append(dict(base, status="not tested: one reaction line or fewer", cases="", n_cases=0))
            print(f"[{i}/{len(packs)}] {mid}: skipped (one reaction line)")
            continue
        if mid.upper() in frac_ids or fractional_terms(pack):
            rows.append(dict(base, status="not tested: non-integer coefficient", cases="", n_cases=0))
            print(f"[{i}/{len(packs)}] {mid}: skipped (non-integer coefficient)")
            continue
        d = os.path.join(a.work, mid)
        if os.path.isdir(d):
            for f in os.listdir(d):
                try:
                    os.remove(os.path.join(d, f))
                except OSError:
                    pass
        released = write_deck(pack, d)
        text, secs, timed_out = run_console([a.kintecus, "-ig:mass", "-MECHV"] + a.extra.split(), d, a.cap, a.runner)
        open(os.path.join(d, "console.log"), "w", encoding="latin-1", errors="replace").write(text)
        open(os.path.join(d, "view.txt"), "w", encoding="latin-1", errors="replace").write(ANSI.sub("", text).replace("\r\n", "\n").replace("\r", "\n"))
        try:
            os.remove(os.path.join(d, "CONC.TXT"))
        except OSError:
            pass
        model_lines = open(os.path.join(d, "MODEL.DAT"), encoding="latin-1", errors="replace").read().split("\n")
        row = dict(base, **classify(d, model_lines, secs, timed_out, a.cap, released))
        rows.append(row)
        print(f"[{i}/{len(packs)}] {mid}: {row['status']}; cases {row['cases'] or 'none'} ({secs:.1f} s)", flush=True)
    keys = ["id", "reaction_lines", "user_lines", "status", "seconds", "cases", "n_cases", "case1_loops",
            "case1_loops_with_user_lines", "case1_skipped", "no_reversible", "case2_loops", "case3_loops",
            "case4_loops", "lp_may_be_incomplete", "constants_released"]
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "my_mechv_results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    tested = [r for r in rows if not r["status"].startswith("not tested")]
    done = [r for r in tested if r["status"] == "completed"]
    lines = [f"Kintecus -MECHV on {len(packs)} packs ({time.strftime('%Y-%m-%d %H:%M')})",
             f"tested (more than one reaction line, integer coefficients): {len(tested)}",
             f"skipped for a non-integer coefficient: {sum('non-integer' in r['status'] for r in rows)}",
             f"completed: {len(done)}   stopped: {len(tested) - len(done)}",
             f"completed with no violation: {sum(r['n_cases'] == 0 for r in done)}"]
    for k in (1, 2, 3, 4):
        lines.append(f"case {k}: {sum(str(k) in str(r.get('cases', '')).split(',') for r in tested)}")
    lines.append("stopped: " + ", ".join(f"{r['id']} ({r['status']})" for r in tested if r["status"] != "completed"))
    open(os.path.join(a.out, "my_mechv_summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n" + "\n".join(lines))


if __name__ == "__main__":
    main()
