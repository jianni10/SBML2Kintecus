"""Rebuild every released package from its original SBML with the current converter and compare it with the released one,
ignoring descriptions, comments, number formatting, order of species in a reaction side and order of lines."""
import contextlib, io, json, multiprocessing as mp, os, re, sys, glob, signal
B = "/home/claude/biomodels"; C = os.environ.get("CONV", f"{B}/sbml2kintpack"); W = os.environ.get("W", "/home/claude/fix/rb")
def num(x):
    try: return repr(float(x))
    except Exception: return x.strip()
NUM = re.compile(r"(?<![A-Za-z0-9_.])\d+\.?\d*(?:[eE][+-]?\d+)?(?![A-Za-z0-9_.])")
def nrx(rx):
    m = re.search(r"\+?S\[.*\]", rx); u = ""
    if m: u = NUM.sub(lambda q: num(q[0]), m[0].lstrip("+")); rx = rx[:m.start()] + rx[m.end():]
    s = [ "+".join(sorted(p.strip() for p in side.split("+") if p.strip())) for side in rx.split("==>")]
    return "==>".join(s) + " " + u
def norm(p):
    o = {}
    def grid(k):
        v = p.get(k); return v
    for k, v in p.items():
        if k in ("description", "created", "modified", "version", "name", "title"): continue
        o[k] = v
    t = json.dumps(o)
    return o
def rows(v):
    if isinstance(v, dict): v = v.get("rows", v.get("data", []))
    return [r for r in v if any(str(c).strip() for c in r) and not str(r[0]).strip().startswith("#")]
def canon(p):
    g = p["grids"]; out = {}
    data = lambda k: [r for r in g[k]["rows"] if any(str(c).strip() for c in r) and not str(r[0]).strip().startswith("#")]
    for k in g:
        if k == "model":
            out[k] = sorted((num(str(r[0])), num(str(r[1])), num(str(r[2])), nrx(str(r[3]))) for r in data(k) if len(r) > 3)
        elif k == "species":
            out[k] = sorted(tuple(num(str(x)) for x in r[:7]) for r in data(k))
        else:
            out[k] = [[num(str(x)) for x in r] for r in g[k].get("rows", [])]
    out["switches"] = p["settings"]["switches"].split()
    out["ofiles"] = sorted((o["filename"], json.dumps([[num(str(x)) for x in r] if isinstance(r, list) else r for r in o["rows"]]) if "rows" in o
                            else re.sub(r"(?m)^\s*--.*$", "", json.dumps({k: v for k, v in o.items()}))) for o in p["ofiles"])
    return out
def one(i):
    rel = glob.glob(f"{B}/[13]_*/{i}.kintpack")[0]; d = f"{W}/{i}"; os.makedirs(d, exist_ok=True)
    try:
        signal.signal(signal.SIGALRM, lambda *a: (_ for _ in ()).throw(TimeoutError("over 1500 s"))); signal.alarm(1500)
        # qual and dose-response models have converters of their own; reported apart
        sys.argv = ["x", f"{B}/sbml/{i}.xml", "--out", d, "--name", i]
        with contextlib.redirect_stdout(io.StringIO()) as buf: S.main()
        signal.alarm(0)
        a, b = canon(json.load(open(rel))), canon(json.load(open(f"{d}/{i}.kintpack")))
        diff = [k for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)]
        ds = json.load(open(f"{d}/{i}.kintpack"))["description"]
        return i, "SAME" if not diff else "DIFF", ",".join(diff), "INCOMPLETE" in ds
    except SystemExit as ex: return i, "EXIT", str(ex)[:200], False
    except Exception as ex: return i, "ERROR", f"{type(ex).__name__} {ex}"[:200], False
if __name__ == "__main__":
    sys.path.insert(0, C)
    import sbml2kintpack as S
    try:
        import roadrunner; roadrunner.Logger.setLevel(roadrunner.Logger.LOG_FATAL)
    except Exception: pass
    ids = sys.argv[3:] or sorted(os.path.basename(p)[:-9] for p in glob.glob(f"{B}/[13]_*/*.kintpack"))
    ids.sort(key=lambda i: os.path.getsize(f"{B}/sbml/{i}.xml"))
    with mp.get_context("fork").Pool(int(sys.argv[2]), maxtasksperchild=1) as p, open(sys.argv[1], "w") as f:
        for r in p.imap_unordered(one, ids, chunksize=1): f.write(json.dumps(r) + "\n"); f.flush()
