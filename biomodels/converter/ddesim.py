"""ddesim.py : SBML simulator with delay() (constant delays), independent of libRoadRunner and of the Kintecus
converter. Used to make references for the BioModels entries libRoadRunner cannot simulate (delay differential
equations), 2026-12-10.

Model: species (constant compartments) as concentrations, parameters with rate rules, assignment rules inlined,
reactions (stoichiometry * kinetic law / compartment size), SBML events (trigger false -> true, assignments with
the values at trigger time, no event delays). delay(e, tau) = e evaluated on the stored solution at t - tau; for
t - tau < 0 the initial state is used (constant history, as COPASI-style simulators do).
Integration: method of steps. The time line is cut at every multiple of each delay (the breakpoints where the
solution's derivatives jump), each piece is integrated by scipy solve_ivp (DOP853 by default) with dense output,
and delayed values are read from the dense output of earlier pieces, so every delayed time is in the past.
simulate(path, times, method, rtol, atol) -> (ids, array [len(times), len(ids)]) of species concentrations."""
import math, bisect
import numpy as np, libsbml
from scipy.integrate import solve_ivp

FN = {libsbml.AST_FUNCTION_EXP: "math.exp", libsbml.AST_FUNCTION_LN: "math.log", libsbml.AST_FUNCTION_ABS: "abs",
      libsbml.AST_FUNCTION_FLOOR: "math.floor", libsbml.AST_FUNCTION_CEILING: "math.ceil",
      libsbml.AST_FUNCTION_SIN: "math.sin", libsbml.AST_FUNCTION_COS: "math.cos", libsbml.AST_FUNCTION_TAN: "math.tan",
      libsbml.AST_FUNCTION_TANH: "math.tanh", libsbml.AST_FUNCTION_SINH: "math.sinh",
      libsbml.AST_FUNCTION_COSH: "math.cosh", libsbml.AST_FUNCTION_ARCTAN: "math.atan"}
REL = {libsbml.AST_RELATIONAL_LT: "<", libsbml.AST_RELATIONAL_LEQ: "<=", libsbml.AST_RELATIONAL_GT: ">",
       libsbml.AST_RELATIONAL_GEQ: ">=", libsbml.AST_RELATIONAL_EQ: "==", libsbml.AST_RELATIONAL_NEQ: "!="}


def _pw(*a):
    for k in range(0, len(a) - 1, 2):
        if a[k + 1]:
            return a[k]
    return a[-1] if len(a) % 2 else float("nan")


def _pow(a, b):
    try:
        return a ** b
    except ZeroDivisionError:
        return float("inf")


class Model:
    def __init__(self, path):
        doc = libsbml.readSBMLFromFile(path)
        cp = libsbml.ConversionProperties(); cp.addOption("expandFunctionDefinitions", True)
        doc.convert(cp)
        m = self.m = doc.getModel()
        self.comp = {c.getId(): (c.getSize() if c.isSetSize() else 1.0) for c in m.getListOfCompartments()}
        for c in m.getListOfCompartments():
            if not c.getConstant() and any(r.getVariable() == c.getId() for r in m.getListOfRules()):
                raise ValueError("variable compartment")
        self.par = {p.getId(): p.getValue() for p in m.getListOfParameters()}
        self.asg = {r.getVariable(): r.getMath() for r in m.getListOfRules() if r.isAssignment()}
        self.rate = {r.getVariable(): r.getMath() for r in m.getListOfRules() if r.isRate()}
        if any(r.isAlgebraic() for r in m.getListOfRules()):
            raise ValueError("algebraic rule")
        evtarget = {a.getVariable() for e in m.getListOfEvents() for a in e.getListOfEventAssignments()}
        spec = {s.getId(): s for s in m.getListOfSpecies()}
        self.spec = spec
        reacting = set()
        for r in m.getListOfReactions():
            for x in list(r.getListOfReactants()) + list(r.getListOfProducts()):
                reacting.add(x.getSpecies())
        # states: species not set by an assignment rule and changed by reactions / rate rules / events;
        # parameters with rate rules or event assignments
        self.state = []
        for sid, s in spec.items():
            if sid in self.asg:
                continue
            if sid in self.rate or sid in evtarget or (sid in reacting and not s.getBoundaryCondition()):
                self.state.append(sid)
        for pid in self.par:
            if (pid in self.rate or pid in evtarget) and pid not in self.asg:
                self.state.append(pid)
        self.ix = {v: i for i, v in enumerate(self.state)}
        self.delays = []
        self.const = {}
        for sid, s in spec.items():          # constant values of species that are not states
            if sid not in self.ix and sid not in self.asg:
                self.const[sid] = self.init_species(s)
        # initial values (initial assignments evaluated with everything else at t = 0)
        y0 = np.zeros(len(self.state))
        for v, i in self.ix.items():
            y0[i] = self.init_species(spec[v]) if v in spec else self.par[v]
        self.y0 = y0
        ia = {i.getSymbol(): i.getMath() for i in m.getListOfInitialAssignments()}
        for _ in range(3):                    # a few passes for initial assignments that depend on each other
            for sym, ast in ia.items():
                val = eval(self.py(ast, "Y"), self.glob(), {"Y": self.y0, "t": 0.0})
                if sym in self.ix:
                    self.y0[self.ix[sym]] = val
                elif sym in self.par:
                    self.par[sym] = val
                elif sym in self.comp:
                    self.comp[sym] = val
                elif sym in self.const:
                    self.const[sym] = val
        self.build()

    def init_species(self, s):
        if s.isSetInitialConcentration():
            v = s.getInitialConcentration()
        elif s.isSetInitialAmount():
            v = s.getInitialAmount() / self.comp[s.getCompartment()]
        else:
            v = 0.0
        return v

    def glob(self):
        return {"math": math, "_pw": _pw, "_pow": _pow, "_D": self._D, "inf": float("inf"), "nan": float("nan")}

    # ---- formula -> Python
    def py(self, a, Y, depth=0):
        if depth > 60:
            raise ValueError("rule recursion")
        t = a.getType()
        k = [a.getChild(i) for i in range(a.getNumChildren())]
        P = lambda x: self.py(x, Y, depth + 1)
        if t in (libsbml.AST_INTEGER, libsbml.AST_REAL, libsbml.AST_REAL_E, libsbml.AST_RATIONAL):
            return repr(float(a.getValue()))
        if t == libsbml.AST_NAME_TIME:
            return "t"
        if t == libsbml.AST_NAME:
            n = a.getName()
            if n in self.ix:
                s = self.spec.get(n)
                v = f"{Y}[{self.ix[n]}]"
                return f"({v}*{self.comp[s.getCompartment()]!r})" if s is not None and s.getHasOnlySubstanceUnits() else v
            if n in self.asg:
                return "(" + self.py(self.asg[n], Y, depth + 1) + ")"
            if n in self.const:
                s = self.spec[n]
                v = self.const[n] * (self.comp[s.getCompartment()] if s.getHasOnlySubstanceUnits() else 1.0)
                return repr(float(v))
            if n in self.par:
                return repr(float(self.par[n]))
            if n in self.comp:
                return repr(float(self.comp[n]))
            raise ValueError(f"unknown name {n}")
        if t == libsbml.AST_CONSTANT_PI:
            return repr(math.pi)
        if t == libsbml.AST_CONSTANT_E:
            return repr(math.e)
        if t == libsbml.AST_CONSTANT_TRUE:
            return "True"
        if t == libsbml.AST_CONSTANT_FALSE:
            return "False"
        if t == libsbml.AST_PLUS:
            return "(" + " + ".join(P(x) for x in k) + ")" if k else "0.0"
        if t == libsbml.AST_MINUS:
            return f"(-{P(k[0])})" if len(k) == 1 else f"({P(k[0])} - {P(k[1])})"
        if t == libsbml.AST_TIMES:
            return "(" + " * ".join(P(x) for x in k) + ")" if k else "1.0"
        if t == libsbml.AST_DIVIDE:
            return f"({P(k[0])} / {P(k[1])})"
        if t in (libsbml.AST_POWER, libsbml.AST_FUNCTION_POWER):
            return f"_pow({P(k[0])}, {P(k[1])})"
        if t == libsbml.AST_FUNCTION_ROOT:
            return f"_pow({P(k[1])}, 1.0 / {P(k[0])})" if len(k) == 2 else f"math.sqrt({P(k[0])})"
        if t == libsbml.AST_FUNCTION_LOG:
            return f"math.log10({P(k[0])})" if len(k) == 1 else f"(math.log({P(k[1])}) / math.log({P(k[0])}))"
        if t in FN:
            return f"{FN[t]}({P(k[0])})"
        if t == libsbml.AST_FUNCTION_PIECEWISE:
            return "_pw(" + ", ".join(P(x) for x in k) + ")"
        if t in REL:
            return f"({P(k[0])} {REL[t]} {P(k[1])})"
        if t == libsbml.AST_LOGICAL_AND:
            return "(" + " and ".join(P(x) for x in k) + ")"
        if t == libsbml.AST_LOGICAL_OR:
            return "(" + " or ".join(P(x) for x in k) + ")"
        if t == libsbml.AST_LOGICAL_NOT:
            return f"(not {P(k[0])})"
        if hasattr(libsbml, "AST_FUNCTION_MAX") and t == libsbml.AST_FUNCTION_MAX:
            return "max(" + ", ".join(P(x) for x in k) + ")"
        if hasattr(libsbml, "AST_FUNCTION_MIN") and t == libsbml.AST_FUNCTION_MIN:
            return "min(" + ", ".join(P(x) for x in k) + ")"
        if t == libsbml.AST_FUNCTION_DELAY:
            try:
                tau = float(eval(self.py(k[1], "NOSTATE"), self.glob(), {"t": 0.0}))
            except NameError:
                raise ValueError("state-dependent delay")
            self.delays.append(tau)
            inner = self.py(k[0], "Z", depth + 1)
            return f"_D(lambda Z, t: {inner}, t - {tau!r})"
        raise ValueError(f"MathML type {t} ({a.getName()})")

    def build(self):
        m = self.m
        dy = {v: [] for v in self.state}
        for v, ast in self.rate.items():
            if v in dy:
                s = self.spec.get(v)
                f = self.py(ast, "Y")
                if s is not None and s.getHasOnlySubstanceUnits():
                    f = f"({f}) / {self.comp[s.getCompartment()]!r}"
                dy[v].append(f)
        for r in m.getListOfReactions():
            kl = r.getKineticLaw()
            law = kl.getMath()
            loc = {lp.getId(): lp.getValue() for lp in list(kl.getListOfParameters()) + list(kl.getListOfLocalParameters())}
            saved = {}
            for k_, v in loc.items():                  # local parameters shadow globals
                saved[k_] = self.par.get(k_, None); self.par[k_] = v
            ix_ = dict(self.ix)
            for k_ in loc:
                self.ix.pop(k_, None)
            f = self.py(law, "Y")
            self.ix = ix_
            for k_, v in saved.items():
                if v is None:
                    self.par.pop(k_)
                else:
                    self.par[k_] = v
            net = {}
            for x in r.getListOfReactants():
                net[x.getSpecies()] = net.get(x.getSpecies(), 0) - x.getStoichiometry()
            for x in r.getListOfProducts():
                net[x.getSpecies()] = net.get(x.getSpecies(), 0) + x.getStoichiometry()
            for sid, st in net.items():
                if st == 0 or sid not in dy or sid in self.rate or self.spec[sid].getBoundaryCondition():
                    continue
                vol = self.comp[self.spec[sid].getCompartment()]
                dy[sid].append(f"{st!r} * _r{r.getId()} / {vol!r}")
            setattr(self, f"_law_{r.getId()}", f)
        src = ["def _f(t, Y):", "    dY = [0.0] * %d" % len(self.state)]
        for r in m.getListOfReactions():
            src.append(f"    _r{r.getId()} = {getattr(self, '_law_' + r.getId())}")
        for v, terms in dy.items():
            if terms:
                src.append(f"    dY[{self.ix[v]}] = " + " + ".join(terms))
        src.append("    return dY")
        g = self.glob(); exec("\n".join(src), g); self.f = g["_f"]
        # events
        self.events = []
        for e in m.getListOfEvents():
            if e.isSetDelay():
                raise ValueError("event with delay")
            trig = self.py(e.getTrigger().getMath(), "Y")
            gtrig = eval(f"lambda t, Y: {trig}", self.glob())
            # a continuous function for the root finder: the difference of the relation's two sides
            tm = e.getTrigger().getMath()
            if tm.getType() in REL:
                a_, b_ = self.py(tm.getChild(0), "Y"), self.py(tm.getChild(1), "Y")
                groot = eval(f"lambda t, Y: ({a_}) - ({b_})", self.glob())
            else:
                groot = lambda t, Y, g=gtrig: 1.0 if g(t, Y) else -1.0
            sets = [(a.getVariable(), eval(f"lambda t, Y: {self.py(a.getMath(), 'Y')}", self.glob()))
                    for a in e.getListOfEventAssignments()]
            self.events.append((e.getId(), gtrig, groot, sets))
        self.hist = []            # (t0, t1, dense) pieces

    def _D(self, fn, s):
        if s <= 0.0 or not self.hist:
            return fn(self.y0, 0.0)
        k = bisect.bisect_right(self.hstart, s) - 1
        k = max(0, min(k, len(self.hist) - 1))
        t0, t1, sol = self.hist[k]
        if s > t1 + 1e-12 * max(1.0, abs(t1)):
            raise RuntimeError(f"delayed time {s} beyond history end {t1}")
        return fn(sol(min(s, t1)), s)


def simulate(path, times, method="DOP853", rtol=1e-11, atol=1e-14, max_piece=None):
    M = Model(path)
    times = np.asarray(times, float); t_end = float(times[-1])
    taus = sorted({d for d in M.delays if d > 0})
    bps = {0.0, t_end}
    for tau in taus:
        n = int(t_end / tau)
        if n > 200000:
            raise ValueError("too many breakpoints")
        bps |= {k * tau for k in range(1, n + 1)}
    if taus:
        step = min(taus)
        x = 0.0
        while x < t_end:
            bps.add(x); x += step
    if max_piece:
        bps |= set(np.arange(0, t_end, max_piece))
    bps = sorted(b for b in bps if b <= t_end)
    M.hist, M.hstart = [], []
    y = M.y0.copy()
    prev = [bool(g(0.0, y)) for _, g, _, _ in M.events]
    out = np.full((len(times), len(M.state)), np.nan)
    it = 0
    if times[0] == 0:
        out[0] = y; it = 1
    for a, b in zip(bps[:-1], bps[1:]):
        t = a
        while t < b - 1e-13 * max(1.0, b):
            evf = []
            for i, (eid, g, groot, sets) in enumerate(M.events):
                def ef(tt, Y, groot=groot):
                    return groot(tt, Y)
                ef.terminal = True
                ef.direction = 0
                evf.append(ef)
            sol = solve_ivp(M.f, (t, b), y, method=method, rtol=rtol, atol=atol, dense_output=True,
                            events=evf or None)
            if sol.status < 0:
                raise RuntimeError(f"solve_ivp failed at t = {t}: {sol.message}")
            tb = sol.t[-1]
            M.hist.append((t, tb, sol.sol)); M.hstart.append(t)
            while it < len(times) and times[it] <= tb + 1e-12 * max(1.0, tb):
                out[it] = sol.sol(min(times[it], tb)); it += 1
            y = sol.y[:, -1].copy()
            if sol.status == 1:                     # a root: fire the events whose trigger turned true
                te = tb
                fired = False
                yn = y.copy()
                vals = []
                for i, (eid, g, groot, sets) in enumerate(M.events):
                    now = bool(g(te + 1e-12, y)) if not prev[i] else bool(g(te, y))
                    # look a hair ahead to see the trigger's new state
                    ya = M.f(te, y)
                    yh = y + 1e-9 * max(1.0, abs(te)) * np.asarray(ya)
                    now = bool(g(te + 1e-9 * max(1.0, abs(te)), yh))
                    if now and not prev[i]:
                        vals.append([(v, fn(te, y)) for v, fn in sets]); fired = True
                    prev[i] = now
                for vs in vals:
                    for v, val in vs:
                        if v in M.ix:
                            yn[M.ix[v]] = val
                        else:
                            raise ValueError(f"event sets non-state {v}")
                y = yn
                # a tiny step past the root so the same root is not found again
                t = te
                if fired:
                    for i, (eid, g, groot, sets) in enumerate(M.events):
                        prev[i] = bool(g(te + 1e-9 * max(1.0, abs(te)), y))
                tn = min(b, te + 1e-10 * max(1.0, abs(te)))
                if tn > te:
                    s2 = solve_ivp(M.f, (te, tn), y, method=method, rtol=rtol, atol=atol, dense_output=True)
                    M.hist.append((te, tn, s2.sol)); M.hstart.append(te)
                    y = s2.y[:, -1].copy(); t = tn
            else:
                t = b
    return M.state, out
