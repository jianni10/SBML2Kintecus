"""sts_run.py CASE [CASE ...] -- SBML Test Suite semantic cases through the converter (sbml2kintpack.py, no release
settings) and the deck check: the deck integrated by SciPy (deck_sim.py) vs libRoadRunner on the case's SBML, at the
case's duration/steps, scored as the release scores packs (max |deck - SBML| / species peak). One JSON line per case
to stdout."""
import json, os, re, subprocess, sys, time, traceback
import numpy as np
BIO = "/home/claude/sbml2kintecus/biomodels"
sys.path.insert(0, f"{BIO}/converter")
sys.path.insert(0, f"{BIO}/sbml2kintpack")
import run_model as R, deck_sim, sbml2kin_batch as K
SUITE = "/home/claude/sts/suite/cases/semantic"
OUT = "/home/claude/sts/out"


def tags(case):
    t = open(f"{SUITE}/{case}/{case}-model.m").read()
    g = lambda k: [x.strip() for x in (re.search(rf"^{k}:\s*(.*)$", t, re.M).group(1) if re.search(rf"^{k}:", t, re.M) else "").split(",") if x.strip()]
    return g("componentTags"), g("testTags"), (re.search(r"^testType:\s*(\S+)", t, re.M) or [None, ""])[1]


def one(case):
    r = {"case": case}
    sb = f"{SUITE}/{case}/{case}-sbml-l3v2.xml"
    if not os.path.exists(sb):
        r["result"] = "NO_L3V2"; return r
    comp, tt, ttype = tags(case)
    r.update(comp=comp, tags=tt, type=ttype)
    if ttype != "TimeCourse":
        r["result"] = "NOT_TIMECOURSE"; return r
    st = dict(l.split(":", 1) for l in open(f"{SUITE}/{case}/{case}-settings.txt") if ":" in l)
    dur, steps = float(st["duration"]), int(st["steps"])
    od = f"{OUT}/{case}"
    os.makedirs(od, exist_ok=True)
    p = subprocess.run([sys.executable, f"{BIO}/sbml2kintpack/sbml2kintpack.py", sb, "--t-end", str(dur), "--points", str(steps),
                        "--out", od, "--name", case, "--no-release-settings"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       timeout=300)
    log = p.stdout.decode("utf-8", "replace")
    open(f"{od}/convert.log", "w").write(log)
    deck = f"{od}/{case}_deck"
    if p.returncode != 0 or not os.path.exists(f"{deck}/MODEL.DAT"):
        r["result"] = "CONVERT_FAILED"; r["msg"] = log.strip().splitlines()[-1][:200] if log.strip() else ""
        return r
    nc = re.search(r"not converted[^\n]*?(\d+)", log, re.I)
    r["not_converted_log"] = [l.strip()[:160] for l in log.splitlines() if "not converted" in l.lower()][:3]
    lua = any(f.upper().endswith(".LUA") for f in os.listdir(deck))
    r["lua"] = lua
    try:
        rr, init = R.rr_load(sb)
    except Exception as ex:
        r["result"] = "RR_FAILED"; r["msg"] = str(ex)[:200]; return r
    try:
        conv = K.convert(sb, init, dur)
        times = np.linspace(0, dur, steps + 1)
        sim = deck_sim.simulate(deck, times)
        kin = {"Time(s)": times, **sim}
        ev = sorted({e["t"] for e in conv.events})
        err, wsp, per, n, nrows = R.compare(rr, conv, kin, 0.0, ev, dur / steps)
        r.update(err=err, worst=wsp, nspecies=n, not_converted=len(getattr(conv, "not_converted", []) or []))
        r["result"] = ("NOTHING_COMPARED" if n == 0 else "PASS" if err < 1e-3 else "OFF")
    except Exception as ex:
        r["result"] = "DECKSIM_FAILED"; r["msg"] = (str(ex) or type(ex).__name__)[:200]
    return r


class _Timeout(Exception):
    pass


def _alarm(sig, frm):
    raise _Timeout()


if __name__ == "__main__":
    import signal
    signal.signal(signal.SIGALRM, _alarm)
    for c in sys.argv[1:]:
        t0 = time.time()
        signal.alarm(int(os.environ.get("STS_CASE_TIMEOUT", "90")))
        try:
            r = one(c)
        except _Timeout:
            r = {"case": c, "result": "TIMEOUT", "msg": "over the per-case limit"}
        except Exception as ex:
            r = {"case": c, "result": "ERROR", "msg": traceback.format_exc().strip().splitlines()[-1][:200]}
        signal.alarm(0)
        r["secs"] = round(time.time() - t0, 1)
        print(json.dumps(r), flush=True)
