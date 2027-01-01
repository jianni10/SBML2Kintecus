"""sts2.py -- SBML Test Suite semantic cases through sbml2kintpack.py (no release settings), then
  (a) the package's input files integrated by SciPy (deck_sim.py; packages with Lua events are not run by it), and
  (b) the package run by Kintecus itself,
both compared with the official answers that come with the suite (its own rule: |x - ref| <= absolute + relative*|ref|
at every output time) and by the largest difference as a fraction of each variable's peak.
usage: sts2.py OUT.jsonl WORKERS [CASE ...]    env: KEXE, KRUN (launch template), SUITE, BIO, WORK, CAP"""
import csv, io, json, math, multiprocessing as mp, os, re, signal, sys, time, traceback, contextlib
import numpy as np
E = os.environ.get
BIO = E("BIO", "/home/claude/biomodels"); SUITE = E("SUITE", "/home/claude/sts/suite/cases/semantic")
WORK = E("WORK", "/home/claude/sts/w"); KEXE = E("KEXE", "/home/claude/kin/20261226d/Kintecus.exe")
KRUN = E("KRUN", "env -u TMPDIR /usr/lib/wine/wine64 {cmd}"); CAP = float(E("CAP", "60"))
sys.path[:0] = [f"{BIO}/sbml2kintpack", f"{BIO}/converter", BIO]
import sbml2kintpack as S, deck_sim, kintcheck as KC
try:
    import roadrunner; roadrunner.Logger.setLevel(roadrunner.Logger.LOG_FATAL)
except Exception:
    pass


def settings(c):
    st = dict(l.split(":", 1) for l in open(f"{SUITE}/{c}/{c}-settings.txt") if ":" in l)
    return {k.strip(): v.strip() for k, v in st.items()}


def official(c):
    rows = [r for r in csv.reader(open(f"{SUITE}/{c}/{c}-results.csv")) if any(x.strip() for x in r)]
    h = [x.strip() for x in rows[0]]
    f = lambda x: float(x.strip().lower().replace("infinity", "inf") or "nan")
    a = np.array([[f(x) for x in r[:len(h)]] for r in rows[1:]])
    return h, a


def names_of(pack):
    d = json.load(open(pack)); desc = d.get("description", "")
    m = re.search(r"Renamed species \(Kintecus name = SBML id\): (.*)", desc)
    ren = dict(x.split(" = ", 1) for x in m[1].split("; ")) if m else {}
    return ren, desc


def judge(c, cols, tcol, ren, sbml):
    """cols: kintecus name (upper) -> values at times tcol"""
    import libsbml
    st = settings(c); h, A = official(c); t = A[:, 0]
    am = {x.strip() for x in st.get("amount", "").split(",")}
    want = [x.strip() for x in st["variables"].split(",") if x.strip()]
    m = libsbml.readSBMLFromFile(sbml).getModel()
    prep = [f for f in os.listdir(f"{WORK}/{c}") if f.endswith("_prep.xml")]
    if prep:
        m = libsbml.readSBMLFromFile(f"{WORK}/{c}/{prep[0]}").getModel()
    by = {}
    for k in cols:
        by[k] = cols[k]
    sid2k = {v: k.upper() for k, v in ren.items()}
    order = np.argsort(tcol, kind="stable"); tc = tcol[order]
    def at(k):
        y = by[k][order]
        # the last row at that time: after an event at t, as the official answers
        i = np.clip(np.searchsorted(tc, t + 1e-7 * max(1.0, abs(t).max()), side="right") - 1, 0, len(tc) - 1)
        ok = abs(tc[i] - t) <= 1e-5 * max(1.0, abs(t).max())
        y = np.where(ok, y[i], np.interp(t, tc, y))
        return y
    def col(sid):
        k = sid2k.get(sid, sid.upper())
        return at(k) if k in by else None
    n, worst, wv, bad, miss = 0, 0.0, "", [], []
    for v in want:
        y = col(v); s = m.getSpecies(v)
        if y is None:                                   # defined by an assignment rule: worked out from the output
            y = rule_val(m, v, col, t)
        if y is None:
            miss.append(v); continue
        if s is not None and v in am:
            cid = s.getCompartment(); V = col(cid)
            if V is None:
                V = rule_val(m, cid, col, t)            # volume set by an assignment rule
            if V is None:
                if cid in h:
                    V = A[:, h.index(cid)]
                else:
                    V = INIT.get(cid, m.getCompartment(cid).getSize())
            y = y * V
        r = A[:, h.index(v)]
        fin = np.isfinite(r)
        if not fin.any():
            miss.append(v); continue
        d = np.where(np.isfinite(y), abs(y - r), np.inf)[fin]; r = r[fin]
        tol = float(st["absolute"]) + float(st["relative"]) * abs(r)
        n += 1
        pk = abs(r).max(); e = d.max() / pk if pk > 0 else (0.0 if d.max() <= float(st["absolute"]) else math.inf)
        if (d > tol * (1 + 1e-9)).any():
            bad.append(v)
        if e > worst or not wv:
            worst, wv = float(e), v
    return dict(n=n, want=len(want), err=worst, worst=wv, bad=bad, missing=miss)


INIT = {}


def rule_val(m, v, col, t, depth=0):
    """value over time of a variable set by an assignment rule, from the columns Kintecus wrote (None: not possible)"""
    import sympy as sp
    r = m.getAssignmentRuleByVariable(v)
    if r is None or not r.isSetMath() or depth > 20:
        return None
    sym = {}
    def res(n):
        if n == "__time__":
            sym["t__"] = t; return sp.Symbol("t__")
        y = col(n); s = m.getSpecies(n)
        if y is None:
            y = rule_val(m, n, col, t, depth + 1)
            if y is None:
                y = INIT.get(n)
                if y is None or m.getReaction(n) is not None:
                    raise KeyError(n)
            elif s is not None:                          # a rule gives the amount for an amount species
                sym["v_" + n] = y; return sp.Symbol("v_" + n)
        if s is not None and s.getHasOnlySubstanceUnits():
            V = col(s.getCompartment())
            if V is None: V = rule_val(m, s.getCompartment(), col, t, depth + 1)
            y = y * (INIT.get(s.getCompartment(), 1.0) if V is None else V)
        sym["v_" + n] = y; return sp.Symbol("v_" + n)
    try:
        e = S.K.MathConv(res)(r.getMath())
        k = list(sym); f = sp.lambdify([sp.Symbol(x) for x in k], e, modules=[{"KEXP": np.exp}, "numpy"])
        with np.errstate(all="ignore"):
            y = np.broadcast_to(np.asarray(f(*[sym[x] for x in k]), float), t.shape).copy()
        s = m.getSpecies(v)
        if s is not None and s.getHasOnlySubstanceUnits():    # columns hold concentrations
            V = col(s.getCompartment())
            if V is None: V = rule_val(m, s.getCompartment(), col, t, depth + 1)
            y = y / (INIT.get(s.getCompartment(), 1.0) if V is None else V)
        return y
    except Exception:
        return None


def one(c):
    r = {"case": c}; t0 = time.time()
    try:
        tt = re.search(r"^testType:\s*(\S+)", open(f"{SUITE}/{c}/{c}-model.m").read(), re.M)
        r["type"] = tt[1] if tt else ""
        f = [x for x in ("l3v2", "l3v1", "l2v5", "l2v4", "l2v3", "l2v2", "l2v1", "l1v2")
             if os.path.exists(f"{SUITE}/{c}/{c}-sbml-{x}.xml")]
        r["level"] = f[0] if f else ""
        if r["type"] != "TimeCourse" or not f:
            r["result"] = "NOT_TIMECOURSE"; return r
        sb = f"{SUITE}/{c}/{c}-sbml-{f[0]}.xml"; st = settings(c)
        end = float(st["start"] or 0) + float(st["duration"]); n = int(st["steps"])
        d = f"{WORK}/{c}"; os.system(f"rm -rf {d}"); os.makedirs(d)
        sys.argv = ["x", sb, "--t-end", repr(end), "--points", str(n), "--out", d, "--name", c, "--no-release-settings"]
        buf = io.StringIO(); signal.alarm(120)
        try:
            with contextlib.redirect_stdout(buf):
                S.main()
        except (S.K.Unsupported, ValueError) as ex:
            r["result"] = "REFUSED"; r["msg"] = f"this model cannot be converted: {ex}"[:300]; return r
        except SystemExit as ex:
            r["result"] = "NOTHING" if "nothing convertible" in str(ex) else "REFUSED"
            r["msg"] = str(ex)[:300]; return r
        finally:
            signal.alarm(0)
        log = buf.getvalue(); r["warn"] = [x.strip() for x in re.findall(r"^    - (.*)$", log, re.M)][:6]
        ren, desc = names_of(f"{d}/{c}.kintpack"); deck = f"{d}/{c}_deck"
        try:
            _, i0 = S.rr_load(sb); INIT.update(i0)
        except Exception:
            pass
        # show parameters that events change (hidden by default), so that they can be compared
        sd = f"{deck}/SPECIES.DAT"; L = open(sd, newline="").read().split("\n")
        for i, l in enumerate(L):
            q = l.split("\t")
            if len(q) > 7 and q[3] == "N" and q[7].startswith("parameter ") and "shifted" not in q[7]:
                q[3] = "Y"; L[i] = "\t".join(q)
        open(sd, "w", newline="").write("\n".join(L))
        lua = [x for x in os.listdir(deck) if x.upper().endswith(".LUA")]; r["lua"] = lua
        r["events"] = bool(re.search(r"<event[ >]", open(sb, encoding="utf-8", errors="replace").read()))
        r["switches"] = re.search(r"Kintecus\.exe (.*?)   \(in", log)[1]
        times = np.linspace(0, end, n + 1)
        if E("NOSCIPY") or any(x.upper().startswith("EVENTS") for x in lua) or "HIST" in "".join(open(f"{deck}/{x}").read() for x in lua):
            r["scipy"] = "SKIP"
        else:
            signal.alarm(60)
            try:
                sim = deck_sim.simulate(deck, times)
                j = judge(c, {k.upper(): v for k, v in sim.items()}, times, ren, sb); r["scipy"] = j
            except Exception as ex:
                r["scipy"] = "ERROR " + (str(ex) or type(ex).__name__)[:150]
            finally:
                signal.alarm(0)
        if CAP > 0:
            sw = r["switches"]
            state, msg, wall = KC.run_kintecus(KEXE, sw, deck, KRUN, end, 0, CAP, False)
            r["kstate"], r["kmsg"], r["kwall"] = state, str(msg)[:160], round(wall, 1)
            try:
                tk, cols = KC.read_conc(f"{deck}/CONC.TXT")
                if not tk or max(tk) < end * (1 - 1e-6):
                    r["kin"] = f"INCOMPLETE to t={max(tk) if tk else 0:g} of {end:g}"
                else:
                    r["kin"] = judge(c, {k: np.array(v, float) for k, v in cols.items()}, np.array(tk, float), ren, sb)
            except Exception as ex:
                r["kin"] = "ERROR " + (f"{type(ex).__name__} {ex}")[:150]
        r["result"] = "RUN"
    except Exception as ex:
        r["result"] = "ERROR"; r["msg"] = traceback.format_exc().strip().splitlines()[-1][:250]
    r["secs"] = round(time.time() - t0, 1)
    return r


def _al(*a):
    raise TimeoutError("time limit")


def init_():
    signal.signal(signal.SIGALRM, _al)


if __name__ == "__main__":
    out, w = sys.argv[1], int(sys.argv[2]); cases = sys.argv[3:] or sorted(x for x in os.listdir(SUITE) if x.isdigit())
    with mp.get_context("fork").Pool(w, init_, maxtasksperchild=1) as p, open(out, "w") as fo:
        for r in p.imap_unordered(one, cases, chunksize=1):
            fo.write(json.dumps(r) + "\n"); fo.flush()
