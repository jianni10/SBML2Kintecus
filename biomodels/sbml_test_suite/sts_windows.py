"""sts_windows.py -- run the SBML Test Suite through the converter and Kintecus.exe on Windows (also runs elsewhere).

For every case: the SBML file is converted by sbml2kintpack.py, Kintecus.exe runs the DAT files it wrote, and CONC.TXT is
compared with the official answers that come with the suite, by the suite's own rule
    |Kintecus - official| <= absolute + relative * |official|      at every output time.

Every case keeps its folder:  sts_work\\00001\\
    case_info.txt          what the case is, the exact commands, where each compared number comes from, the result
    compare.csv            time, Kintecus, official, difference and allowed difference side by side (opens in Excel)
    official\\              the SBML file, the official answers and the official settings, copied unchanged
    00001_deck\\            MODEL.DAT, SPECIES.DAT, PARM.DAT, any .TXT / .LUA files, and the CONC.TXT that Kintecus wrote
    00001.kintpack         the same input as one file for the Kintecus GUI
    converter_log.txt      everything the converter printed

usage:  python sts_windows.py --kintecus C:\\Kintecus\\Kintecus.exe [options] [CASE ...]
    no CASE         all cases                       1 26 00952      only these cases
    --random N      N cases picked at random        --workers N     cases at the same time (default: half the processors)
    --cap SEC       time limit for one Kintecus run (default 120)
    --suite PATH    a copy of the test suite you downloaded yourself (folder or .zip)
    --work PATH     where the case folders go (default: sts_work next to this script)
    --resume        keep finished cases from an interrupted run
    --ask           ask which cases to run
"""
import argparse, csv, json, math, os, random, re, shutil, subprocess, sys, threading, time, traceback, zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))


def find(rel):
    for b in (HERE, os.path.dirname(HERE)):
        if os.path.exists(os.path.join(b, rel)):
            return os.path.join(b, rel)
    return None


COMMIT = "bbcbc80c4daec79fea301299f981746408a1742b"        # the version of the suite the recorded results are for
URL = f"https://github.com/sbmlteam/sbml-test-suite/archive/{COMMIT}.zip"
RECORDED = find("SBML_TEST_SUITE_20261229.csv") or find(os.path.join("converter", "SBML_TEST_SUITE_20261229.csv"))
LEVELS = ("l3v2", "l3v1", "l2v5", "l2v4", "l2v3", "l2v2", "l2v1", "l1v2")
PASS, PART, WARN, BAD, REFUSED, STOP, NOTHING, NOTTC, ERROR = (
    "PASS", "PASS, NOT ALL COMPARED", "WRONG, WITH A WARNING", "WRONG, NO WARNING", "REFUSED BY THE CONVERTER", "KINTECUS STOPS WITH AN ERROR",
    "NOTHING TO INTEGRATE", "NOT A TIME COURSE", "SCRIPT ERROR")
ORDER = (PASS, PART, WARN, BAD, REFUSED, STOP, NOTHING, NOTTC, ERROR)


def rd(p):
    with open(p, encoding="utf-8", errors="replace") as fh:
        return fh.read()


# ====================================================================== one case (runs in its own process)
def settings(d, c):
    st = dict(l.split(":", 1) for l in rd(os.path.join(d, f"{c}-settings.txt")).splitlines() if ":" in l)
    return {k.strip(): v.strip() for k, v in st.items()}


def official(d, c):
    import numpy as np
    rows = [r for r in csv.reader(rd(os.path.join(d, f"{c}-results.csv")).splitlines()) if any(x.strip() for x in r)]
    h = [x.strip() for x in rows[0]]
    f = lambda x: float(x.strip().lower().replace("infinity", "inf") or "nan")
    return h, np.array([[f(x) for x in r[:len(h)]] for r in rows[1:]])


def names_of(pack):
    m = re.search(r"Renamed species \(Kintecus name = SBML id\): (.*)", json.loads(rd(pack)).get("description", ""))
    return dict(x.split(" = ", 1) for x in m[1].split("; ")) if m else {}


def judge(src, d, c, cols, tcol, ren, sbml, init):
    """compare; also writes compare.csv and says where each compared number comes from"""
    import numpy as np, libsbml, sbmlvalue as SV
    st = settings(src, c); h, A = official(src, c); t = A[:, 0]
    am = {x.strip() for x in st.get("amount", "").split(",")}
    want = [x.strip() for x in st["variables"].split(",") if x.strip()]
    prep = [f for f in os.listdir(d) if f.endswith("_prep.xml")]
    doc = libsbml.readSBMLFromFile(os.path.join(d, prep[0]) if prep else sbml); m = doc.getModel()
    sid2k = {v: k.upper() for k, v in ren.items()}
    order = np.argsort(tcol, kind="stable"); tc = tcol[order]; tt = max(1.0, abs(t).max())

    def at(sid, T):
        k = sid2k.get(sid, sid.upper())
        if k not in cols:
            return None
        y = cols[k][order]      # the last row at a time: after an event at that time, as in the official answers
        i = np.clip(np.searchsorted(tc, T + 1e-7 * tt, side="right") - 1, 0, len(tc) - 1)
        return np.where(abs(tc[i] - T) <= 1e-5 * tt, y[i], np.interp(T, tc, y))
    val = SV.Values(m, at, tcol, init)
    n, worst, wv, bad, miss, table, where = 0, 0.0, "", [], [], [], []
    ab, re_ = float(st["absolute"]), float(st["relative"]); held = []
    for v in want:
        s = m.getSpecies(v); r = A[:, h.index(v)]; fin = np.isfinite(r)
        col = f"CONC.TXT column {sid2k.get(v, v.upper())}"
        try:
            with np.errstate(all="ignore"):
                y = at(v, t); note = col
                if y is None:
                    y = val.conc(v, t); ru = m.getAssignmentRuleByVariable(v); rx = m.getReaction(v)
                    if ru is not None:
                        note = f"worked out from the CONC.TXT columns with the SBML rule {v} = {libsbml.formulaToL3String(ru.getMath())}"
                    elif rx is not None:
                        note = f"worked out from the CONC.TXT columns: rate of reaction {v} = {libsbml.formulaToL3String(rx.getKineticLaw().getMath())}"
                    else:
                        note = f"constant, {y[0]:g} (the value in the SBML file; Kintecus does not write constants)"; held.append(v)
                if s is not None and v in am:
                    cid = s.getCompartment(); V = val.sym(cid, t); y = y * V
                    vn = f"CONC.TXT column {sid2k.get(cid, cid.upper())}" if at(cid, t) is not None else f"{V[0]:g}" if np.ptp(V) == 0 else "from its rule"
                    note += f", times the size of compartment {cid} ({vn}): the official answer is an amount"
        except SV.Unknown as ex:
            miss.append(v); where.append((v, f"NOT COMPARED: not in CONC.TXT, and {ex}")); continue
        # infinity and nan in the official answer must be the same in the result
        same = (np.isnan(y) & np.isnan(r)) | (y == r)
        dif = np.where(same, 0.0, np.where(np.isfinite(y) & fin, abs(y - r), np.inf)); tol = np.where(fin, ab + re_ * abs(r), 0.0)
        table.append((v, y, r, dif, tol)); where.append((v, note)); n += 1
        pk = abs(r[fin]).max() if fin.any() else 0.0
        e = dif.max() / pk if pk > 0 else (0.0 if dif.max() <= ab else math.inf)
        if (dif > tol * (1 + 1e-9)).any():
            bad.append(v)
        if e > worst or not wv:
            worst, wv = float(e), v
    with open(os.path.join(d, "compare.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh); hd = ["time"]
        for v, *_ in table:
            hd += [f"{v} Kintecus", f"{v} official", f"{v} difference", f"{v} allowed", f"{v} OK?"]
        w.writerow(hd)
        for i in range(len(t)):
            row = [f"{t[i]:.10g}"]
            for v, y, r, dif, tol in table:
                ok = "yes" if dif[i] <= tol[i] * (1 + 1e-9) else "NO"
                row += [f"{y[i]:.10g}", f"{r[i]:.15g}", f"{dif[i]:.3e}", f"{tol[i]:.3e}", ok]
            w.writerow(row)
    return dict(n=n, want=len(want), err=worst, worst=wv, bad=bad, missing=miss, held=held, where=where)


def one(a, c):
    import contextlib, io
    t0 = time.time(); src = os.path.join(a.suite, c); d = os.path.join(a.work, c)
    r = dict(case=c, result=ERROR, err=None, worst="", n="", want="", lua="", level="", msg="", switches="")
    for k in range(5):
        try:
            if os.path.exists(d):
                shutil.rmtree(d)
            break
        except OSError as ex:
            if k == 4:
                r["msg"] = f"could not empty {d} (is a file in it open, for example in Excel?): {ex}"; return r, None
            time.sleep(1)
    off = os.path.join(d, "official"); os.makedirs(off)
    mm = os.path.join(src, f"{c}-model.m")
    tt = re.search(r"^testType:\s*(\S+)", rd(mm), re.M) if os.path.exists(mm) else None
    lv = [x for x in LEVELS if os.path.exists(os.path.join(src, f"{c}-sbml-{x}.xml"))]
    r["level"] = lv[0] if lv else ""
    for f in [f"{c}-settings.txt", f"{c}-results.csv", f"{c}-model.m"] + [f"{c}-sbml-{x}.xml" for x in lv[:1]]:
        if os.path.exists(os.path.join(src, f)):
            shutil.copyfile(os.path.join(src, f), os.path.join(off, f))
    for f in os.listdir(src):                                 # models that the case refers to (submodels in other files)
        if f.endswith(".xml") and "sbml-l" not in f:
            shutil.copyfile(os.path.join(src, f), os.path.join(off, f))
    if not tt or tt[1] != "TimeCourse" or not lv:
        r["result"] = NOTTC; r["msg"] = f"test type {tt[1] if tt else 'unknown'}"; return r, None
    b = find("sbml2kintpack"); sys.path[:0] = [b, os.path.dirname(find("kintcheck.py"))]
    import numpy as np, sbml2kintpack as S, kintcheck as KC
    try:
        import roadrunner; roadrunner.Logger.setLevel(roadrunner.Logger.LOG_FATAL)
    except Exception:
        pass
    sb = os.path.join(off, f"{c}-sbml-{lv[0]}.xml"); st = settings(src, c)
    end = float(st["start"] or 0) + float(st["duration"]); n = int(st["steps"])
    argv = [sb, "--t-end", repr(end), "--points", str(n), "--out", d, "--name", c, "--no-release-settings"]
    r["converter"] = "sbml2kintpack.py " + subprocess.list2cmdline(argv)
    sys.argv = ["sbml2kintpack.py"] + argv; buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            S.main()
    except (S.K.Unsupported, ValueError) as ex:
        r["result"] = REFUSED; r["msg"] = f"this model cannot be converted: {ex}"; return r, None
    except SystemExit as ex:
        r["result"] = NOTHING if "nothing convertible" in str(ex) else REFUSED; r["msg"] = str(ex); return r, None
    finally:
        with open(os.path.join(d, "converter_log.txt"), "w", encoding="utf-8") as fh:
            fh.write(r["converter"] + "\n\n" + buf.getvalue() + (f"\n{r['msg']}\n" if r["msg"] else ""))
    log = buf.getvalue(); warn = [x.strip() for x in re.findall(r"^    - (.*)$", log, re.M)]
    r["msg"] = " | ".join(warn)
    ren = names_of(os.path.join(d, f"{c}.kintpack")); deck = os.path.join(d, f"{c}_deck")
    init = {}
    try:
        init = dict(S.rr_load(sb)[1])
    except Exception:
        pass
    # parameters that events change are hidden (Display N) by default: show them, so that they can be compared
    sd = os.path.join(deck, "SPECIES.DAT"); shown = []
    with open(sd, newline="", encoding="latin-1") as fh:
        L = fh.read().split("\n")
    for i, l in enumerate(L):
        q = l.split("\t")
        if len(q) > 7 and q[3] == "N" and q[7].startswith("parameter ") and "shifted" not in q[7]:
            q[3] = "Y"; L[i] = "\t".join(q); shown.append(q[0].strip())
    if shown:
        with open(sd, "w", newline="", encoding="latin-1") as fh:
            fh.write("\n".join(L))
    r["shown"] = shown
    r["lua"] = " ".join(sorted(x for x in os.listdir(deck) if x.upper().endswith(".LUA")))
    r["switches"] = re.search(r"Kintecus\.exe (.*?)   \(in", log)[1]
    state, kmsg, wall = KC.run_kintecus(a.kintecus, r["switches"], deck, a.runner, end, 0, a.cap, False)
    r["kintecus_seconds"] = round(wall, 1); r["kintecus_message"] = str(kmsg)[:300]
    if state == "launch_error":
        r["msg"] = f"Kintecus did not start: {kmsg}"; return r, None
    try:
        tk, cols = KC.read_conc(os.path.join(deck, "CONC.TXT"))
    except OSError:
        tk, cols = [], {}
    if not tk or max(tk) < end * (1 - 1e-6):
        r["result"] = STOP
        r["msg"] = f"stopped at t = {max(tk) if tk else 0:g} of {end:g} ({state}: {str(kmsg)[:200]})" + (" | " + r["msg"] if warn else "")
        return r, None
    j = judge(src, d, c, {k: np.array(v, float) for k, v in cols.items()}, np.array(tk, float), ren, sb, init)
    r.update(err=100 * j["err"], worst=j["worst"], n=j["n"], want=j["want"], bad=j["bad"], missing=j["missing"], held=len(j["held"]))
    r["result"] = (PASS if not j["bad"] and not j["missing"] and j["n"] else WARN if warn else
                   PART if not j["bad"] and j["n"] else BAD)
    return r, j


def info(a, c, r, j):
    src = os.path.join(a.suite, c); d = os.path.join(a.work, c)
    L = [f"SBML Test Suite case {c}", "=" * 26, f"Result: {r['result']}"]
    if r["err"] is not None:
        L.append(f"Largest difference: {r['err']:.3g}% of the variable's peak ({r['worst']}); {r['n']} of {r['want']} variables compared")
        if r.get("held"):
            L.append(f"{r['held']} of these are constants: only the value in the SBML file is compared, Kintecus does not write them")
        if r.get("missing"):
            L.append("Not compared: " + ", ".join(r["missing"]))
        if r.get("bad"):
            L.append("Outside the allowed difference: " + ", ".join(r["bad"]))
    if r["msg"]:
        L.append("Message: " + r["msg"])
    mm = os.path.join(src, f"{c}-model.m")
    if os.path.exists(mm):
        q = re.search(r"^synopsis:\s*(.*)$", rd(mm), re.M)
        L += ["", "What the suite says this case tests: " + (q[1].strip() if q else "")]
    sf = os.path.join(src, f"{c}-settings.txt")
    if os.path.exists(sf):
        L += ["", f"Official settings (official{os.sep}{c}-settings.txt):"] + ["    " + x.strip() for x in rd(sf).splitlines() if x.strip()]
    if r.get("converter"):
        L += ["", "Converter command:", "    " + r["converter"]]
    if r["switches"]:
        L += ["", f"Kintecus command, run in the folder {c}_deck:", f"    Kintecus.exe {r['switches']} -i",
              f"    ran {r['kintecus_seconds']} s; message: {r['kintecus_message']}"]
    if r.get("shown"):
        L += ["", "Changed by this script before the run: Display set from N to Y in SPECIES.DAT for " + ", ".join(r["shown"]) +
              "\n(parameters that events change; only so that CONC.TXT shows them)."]
    if j:
        L += ["", "Where each 'Kintecus' number in compare.csv comes from:"] + [f"    {v}: {w}" for v, w in j["where"]]
        L += ["", f"Allowed difference at each time: absolute + relative * |official|  (both from the official settings)"]
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "case_info.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


def child(a):
    c = a.child; j = None
    try:
        r, j = one(a, c)
    except Exception as ex:
        r = dict(case=c, result=ERROR, err=None, worst="", n="", want="", lua="", level="", switches="",
                 msg=f"{type(ex).__name__}: {ex}")
        os.makedirs(os.path.join(a.work, c), exist_ok=True)
        with open(os.path.join(a.work, c, "error.txt"), "w", encoding="utf-8") as fh:
            fh.write(traceback.format_exc())
    try:
        info(a, c, r, j)
    except OSError:
        pass
    with open(os.path.join(a.work, f"{c}.result.json"), "w", encoding="utf-8") as fh:
        json.dump(r, fh)


# ====================================================================== all cases
def get_suite(a):
    """-> folder with 00001, 00002, ...; downloads the official suite once if there is no copy"""
    def look(p):
        for q in ("", "semantic", os.path.join("cases", "semantic")):
            if os.path.isdir(os.path.join(p, q, "00001")):
                return os.path.abspath(os.path.join(p, q))

    def unpack(z):
        out = os.path.join(HERE, "suite"); n = 0
        print(f"Unpacking the cases from {z} ...", flush=True)
        with zipfile.ZipFile(z) as f:
            for x in f.namelist():
                m = re.search(r"(?:^|/)(?:cases/)?semantic/(\d{5})/([A-Za-z0-9_.\-]+\.(?:xml|csv|txt|m))$", x)
                if m:
                    os.makedirs(os.path.join(out, m[1]), exist_ok=True)
                    with open(os.path.join(out, m[1], m[2]), "wb") as fh:
                        fh.write(f.read(x))
                    n += 1
        if not n:
            sys.exit(f"No test cases were found in {z}")
        return out
    if a.suite:
        if os.path.isfile(a.suite):
            return unpack(a.suite)
        s = look(a.suite)
        return s or sys.exit(f"No folder 00001 was found in {a.suite}")
    s = look(os.path.join(HERE, "suite"))
    if s:
        return s
    z = os.path.join(HERE, "sbml-test-suite.zip")
    if not os.path.exists(z):
        print(f"Downloading the official SBML Test Suite (about 104 MB, once) from\n  {URL}", flush=True)
        import urllib.request
        try:
            with urllib.request.urlopen(URL, timeout=60) as u, open(z + ".part", "wb") as fh:
                n = 0
                while True:
                    b = u.read(1 << 20)
                    if not b:
                        break
                    fh.write(b); n += len(b); print(f"\r  {n / 1e6:6.0f} MB", end="", flush=True)
            print(); zipfile.ZipFile(z + ".part").close(); os.replace(z + ".part", z)
        except Exception as ex:
            sys.exit(f"\nThe download failed ({ex}).\nOpen the address above in a browser, save the file as\n  {z}\nand run this again.")
    return unpack(z)


def save(path, text):
    """write; if the file is open in Excel, write next to it under a new name"""
    try:
        with open(path, "w", encoding="utf-8", newline="") as fh:
            fh.write(text)
        return path
    except PermissionError:
        b, e = os.path.splitext(path); path = f"{b}_{time.strftime('%H%M%S')}{e}"
        with open(path, "w", encoding="utf-8", newline="") as fh:
            fh.write(text)
        return path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter, usage=argparse.SUPPRESS)
    ap.add_argument("cases", nargs="*"); ap.add_argument("--kintecus", default=os.environ.get("KINTECUS_EXE", r"C:\Kintecus\Kintecus.exe"))
    ap.add_argument("--random", type=int, default=0); ap.add_argument("--workers", type=int, default=0)
    ap.add_argument("--cap", type=float, default=120); ap.add_argument("--suite"); ap.add_argument("--work", default=os.path.join(HERE, "sts_work"))
    ap.add_argument("--resume", action="store_true"); ap.add_argument("--ask", action="store_true")
    ap.add_argument("--runner", default=None, help=argparse.SUPPRESS); ap.add_argument("--child", help=argparse.SUPPRESS)
    a = ap.parse_args(); a.work = os.path.abspath(a.work)
    if a.child:
        return child(a)
    a.kintecus = os.path.abspath(a.kintecus)
    if not os.path.exists(a.kintecus):
        sys.exit(f"Kintecus.exe was not found: {a.kintecus}")
    for x in ("sbml2kintpack", "kintcheck.py"):
        if not find(x):
            sys.exit(f"{x} was not found next to this script or one folder up: unzip the whole package.")
    a.suite = get_suite(a); have = sorted(x for x in os.listdir(a.suite) if re.fullmatch(r"\d{5}", x))
    words = list(a.cases)
    if a.ask and not words and not a.random:
        print(f"\nWhich cases?   Enter = all {len(have)}     R 20 = 20 picked at random     or type case numbers, e.g.  1 26 952")
        words = input("> ").replace(",", " ").split()
        if words and words[0].upper() == "R":
            a.random = int(words[1]) if len(words) > 1 and words[1].isdigit() else 20; words = []
    todo = [w.zfill(5) for w in words] if words else sorted(random.sample(have, min(a.random, len(have)))) if a.random else have
    unknown = [c for c in todo if c not in have]
    if unknown:
        sys.exit("Not in the suite: " + " ".join(unknown))
    todo = list(dict.fromkeys(todo)); full = len(todo) == len(have)
    os.makedirs(a.work, exist_ok=True); rj = lambda c: os.path.join(a.work, f"{c}.result.json")
    R = {}
    for c in todo:
        if os.path.exists(rj(c)):
            if a.resume:
                try:
                    R[c] = json.loads(rd(rj(c))); continue
                except ValueError:
                    pass
            os.remove(rj(c))
    run = [c for c in todo if c not in R]; w = a.workers or max(1, (os.cpu_count() or 2) // 2)
    print(f"\nKintecus:   {a.kintecus}\nTest suite: {a.suite}\nCase folders: {a.work}\n{len(run)} cases to run, {w} at a time"
          + (f" ({len(R)} kept from the last run)" if R else "") + ". Ctrl+C stops; --resume continues.\n", flush=True)
    base = [sys.executable, os.path.abspath(__file__), "--kintecus", a.kintecus, "--suite", a.suite, "--work", a.work, "--cap", str(a.cap)]
    if a.runner:
        base += ["--runner", a.runner]
    stop = threading.Event(); live = set()

    def kill(p):
        if os.name == "nt":                                  # with the Kintecus it started
            subprocess.run(["taskkill", "/PID", str(p.pid), "/T", "/F"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        else:
            p.kill()

    def go(c):
        if stop.is_set():
            return c, None
        lf = os.path.join(a.work, f"{c}.log")
        with open(lf, "wb") as fh:
            p = subprocess.Popen(base + ["--child", c], stdin=subprocess.DEVNULL, stdout=fh, stderr=fh); live.add(p); m = ""
            try:
                p.wait(timeout=a.cap + 300)
            except subprocess.TimeoutExpired:
                kill(p); p.wait(); m = f"no answer in {a.cap + 300:.0f} s"
            live.discard(p)
        try:
            r = json.loads(rd(rj(c))); os.remove(lf)
        except (OSError, ValueError):
            tail = rd(lf).strip().splitlines()[-1:] or [""]
            r = dict(case=c, result=ERROR, err=None, worst="", n="", want="", lua="", level="", msg=m or f"exit code {p.returncode}: {tail[0]}"[:300])
        return c, r
    t0 = time.time()
    with ThreadPoolExecutor(w) as ex:
        fs = [ex.submit(go, c) for c in run]
        try:
            for k, f in enumerate(as_completed(fs), 1):
                c, r = f.result()
                if r is None:
                    continue
                R[c] = r; left = (time.time() - t0) / k * (len(run) - k) / 60
                e = f"{r['err']:.3g}%" if r["err"] is not None else ""
                print(f"[{k}/{len(run)}] {c}  {r['result']:<29}{e:<11}" + (f"{left:.0f} min left" if len(run) > 20 and k % 10 == 0 else ""), flush=True)
        except KeyboardInterrupt:
            stop.set(); print("\nStopping ...", flush=True)
            for p in list(live):
                kill(p)
    rec = {}
    if RECORDED:
        rec = {x["case"]: x for x in csv.DictReader(rd(RECORDED).splitlines())}
    import io
    o = io.StringIO(); q = csv.writer(o)
    q.writerow(["case", "result", "largest_error_percent_of_peak", "worst_variable", "variables_compared", "of_these_constants", "variables_asked", "not_compared", "lua_script",
                "sbml_file", "warning_or_message", "recorded_result_20261229", "recorded_error_percent", "same_result", "folder"])
    diff = []
    for c in todo:
        if c not in R:
            continue
        r = R[c]; z = rec.get(c, {}); same = "" if not z else "yes" if z["result"] == r["result"] else "NO"
        if same == "NO":
            diff.append(f"  {c}: here {r['result']}; recorded {z['result']}")
        q.writerow([c, r["result"], "" if r["err"] is None else f"{r['err']:.3g}", r["worst"], r["n"], r.get("held", ""), r["want"], " ".join(r.get("missing", [])), r["lua"], r["level"],
                    " ".join(r["msg"].split())[:300], z.get("result", ""), z.get("kintecus_largest_error_percent_of_peak", ""), same,
                    os.path.join(a.work, c)])
    cnt = {k: sum(r["result"] == k for r in R.values()) for k in ORDER}; er = [r["err"] for r in R.values() if r["result"] == PASS and r["err"] is not None]
    from importlib.metadata import version, PackageNotFoundError
    vs = []
    for x in ("python-libsbml", "libroadrunner", "sympy", "numpy"):
        try:
            vs.append(f"{x} {version(x)}")
        except PackageNotFoundError:
            vs.append(f"{x} missing")
    T = [f"SBML Test Suite in Kintecus, {time.strftime('%Y-%m-%d %H:%M')}", f"Kintecus.exe: {a.kintecus}, file date "
         f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(os.path.getmtime(a.kintecus)))}, {os.path.getsize(a.kintecus)} bytes",
         f"Python {sys.version.split()[0]}, " + ", ".join(vs),
         f"Cases: {len(R)} of the {len(have)} in the suite" + ("" if len(R) == len(todo) else f" (stopped early: {len(todo) - len(R)} not run)"), ""]
    T += [f"  {v:5d}  {k}" for k, v in cnt.items() if v or k in (PASS, BAD)]
    if er:
        T += ["", f"Largest difference among the passes: {max(er):.3g}% of the variable's peak"]
    if rec:
        n = sum(c in rec for c in R)
        T += ["", f"Same result as recorded on 2026-12-29: {n - len(diff)} of {n}"] + diff
    nm = os.path.join(a.work, "RESULTS" if full else "RESULTS_selected_cases")
    p1 = save(nm + ".csv", o.getvalue()); p2 = save(nm + ".txt", "\r\n".join(T) + "\r\n")
    print("\n" + "\n".join(T) + f"\n\nWrote {p1}\n      {p2}\nEach case: {os.path.join(a.work, '<case>')}{os.sep}  (start with case_info.txt and compare.csv)")


if __name__ == "__main__":
    main()
