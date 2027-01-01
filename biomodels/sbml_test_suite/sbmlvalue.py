"""sbmlvalue.py -- the value over time of any SBML variable, worked out from the columns Kintecus wrote to CONC.TXT.

Kintecus writes the integrated variables. The test suite also asks for variables that are not integrated: assignment rules,
reaction rates, rateOf, delay() and constants. They are evaluated here straight from the formulas in the SBML file with
numpy; no converter code is used. Unknown is raised when that cannot be done from the output."""
import math
import numpy as np
import libsbml as L


class Unknown(Exception):
    pass


def _fact(x):
    return np.vectorize(lambda v: math.gamma(v + 1) if v >= 0 else math.nan, otypes=[float])(x)


F1 = {L.AST_FUNCTION_ABS: np.abs, L.AST_FUNCTION_EXP: np.exp, L.AST_FUNCTION_LN: np.log, L.AST_FUNCTION_FLOOR: np.floor,
      L.AST_FUNCTION_CEILING: np.ceil, L.AST_FUNCTION_FACTORIAL: _fact, L.AST_LOGICAL_NOT: lambda x: (x == 0) * 1.0,
      L.AST_FUNCTION_SIN: np.sin, L.AST_FUNCTION_COS: np.cos, L.AST_FUNCTION_TAN: np.tan,
      L.AST_FUNCTION_SEC: lambda x: 1 / np.cos(x), L.AST_FUNCTION_CSC: lambda x: 1 / np.sin(x), L.AST_FUNCTION_COT: lambda x: 1 / np.tan(x),
      L.AST_FUNCTION_SINH: np.sinh, L.AST_FUNCTION_COSH: np.cosh, L.AST_FUNCTION_TANH: np.tanh,
      L.AST_FUNCTION_SECH: lambda x: 1 / np.cosh(x), L.AST_FUNCTION_CSCH: lambda x: 1 / np.sinh(x), L.AST_FUNCTION_COTH: lambda x: 1 / np.tanh(x),
      L.AST_FUNCTION_ARCSIN: np.arcsin, L.AST_FUNCTION_ARCCOS: np.arccos, L.AST_FUNCTION_ARCTAN: np.arctan,
      L.AST_FUNCTION_ARCSEC: lambda x: np.arccos(1 / x), L.AST_FUNCTION_ARCCSC: lambda x: np.arcsin(1 / x), L.AST_FUNCTION_ARCCOT: lambda x: np.arctan(1 / x),
      L.AST_FUNCTION_ARCSINH: np.arcsinh, L.AST_FUNCTION_ARCCOSH: np.arccosh, L.AST_FUNCTION_ARCTANH: np.arctanh,
      L.AST_FUNCTION_ARCSECH: lambda x: np.arccosh(1 / x), L.AST_FUNCTION_ARCCSCH: lambda x: np.arcsinh(1 / x), L.AST_FUNCTION_ARCCOTH: lambda x: np.arctanh(1 / x)}
REL = {L.AST_RELATIONAL_EQ: np.equal, L.AST_RELATIONAL_GEQ: np.greater_equal, L.AST_RELATIONAL_GT: np.greater,
       L.AST_RELATIONAL_LEQ: np.less_equal, L.AST_RELATIONAL_LT: np.less}


class Values:
    """at(name, T) -> column of an SBML id at the times T, or None; tgrid: the times Kintecus wrote; init: values at t = 0"""

    def __init__(self, model, at, tgrid, init):
        self.m, self.at, self.grid, self.init = model, at, np.unique(tgrid), init
        self.changed = set()
        for i in range(model.getNumEvents()):
            e = model.getEvent(i)
            self.changed |= {e.getEventAssignment(j).getVariable() for j in range(e.getNumEventAssignments())}
        self.sref = {}
        for i in range(model.getNumReactions()):
            r = model.getReaction(i)
            for x in list(r.getListOfReactants()) + list(r.getListOfProducts()):
                if x.isSetIdAttribute():
                    self.sref[x.getIdAttribute()] = x

    def _delayed(self, T):
        """delayed times must be before the start or on rows that Kintecus wrote: no guessing between rows"""
        g = self.grid; q = np.clip(T, g[0], g[-1]); i = np.clip(np.searchsorted(g, q), 1, len(g) - 1)
        near = np.minimum(abs(g[i] - q), abs(g[i - 1] - q))
        if (near > 1e-6 * max(1.0, abs(g).max())).any():
            raise Unknown("delay() needs values between the output rows")

    # ---- value of an id as it is meant in a formula (amount for a species with hasOnlySubstanceUnits)
    def sym(self, n, T, depth=0):
        if depth > 40:
            raise Unknown("rules refer to each other")
        m = self.m; s = m.getSpecies(n); before = T < self.grid[0]
        ia = m.getInitialAssignmentBySymbol(n) if before.any() else None
        if ia is not None and ia.isSetMath():                # delay() reaching back before the start: the initial formula
            q = np.where(before, T, self.grid[0]); p = self.ev(ia.getMath(), q, {}, depth + 1)
            return np.where(before, p, self.sym(n, np.where(before, self.grid[0], T), depth + 1))
        y = self.at(n, T)
        if s is not None:
            if y is not None:                                # columns hold concentrations
                return y * self.sym(s.getCompartment(), T, depth + 1) if s.getHasOnlySubstanceUnits() else y
            r = m.getAssignmentRuleByVariable(n)
            if r is not None:
                return self.math(r, T, depth)
            y = self.const(n, T)                             # init holds concentrations
            return y * self.sym(s.getCompartment(), T, depth + 1) if s.getHasOnlySubstanceUnits() else y
        if y is not None:
            return y
        r = m.getAssignmentRuleByVariable(n)
        if r is not None:
            return self.math(r, T, depth)
        r = m.getReaction(n)
        if r is not None:
            return self.rate(r, T, depth)
        return self.const(n, T)

    def conc(self, n, T):
        s = self.m.getSpecies(n); y = self.sym(n, T)
        return y / self.sym(s.getCompartment(), T) if s is not None and s.getHasOnlySubstanceUnits() else y

    def math(self, r, T, depth):
        if not r.isSetMath():
            raise Unknown("the rule has no formula")
        return self.ev(r.getMath(), T, {}, depth + 1)

    def const(self, n, T):
        if n in self.changed or self.m.getRateRuleByVariable(n) is not None:
            raise Unknown(f"{n} changes with time but is not in CONC.TXT")
        v = self.init.get(n)
        if v is None:
            ia = self.m.getInitialAssignmentBySymbol(n)
            if ia is not None and ia.isSetMath():
                return self.ev(ia.getMath(), np.zeros_like(T), {}, 1)
            p = self.m.getParameter(n); c = self.m.getCompartment(n); x = self.sref.get(n)
            v = p.getValue() if p is not None and p.isSetValue() else c.getSize() if c is not None and c.isSetSize() \
                else x.getStoichiometry() if x is not None and x.isSetStoichiometry() else None
        if v is None or v != v:
            raise Unknown(f"no value for {n}")
        return np.full_like(T, float(v))

    def rate(self, r, T, depth=0):
        k = r.getKineticLaw()
        if k is None or not k.isSetMath():
            raise Unknown(f"reaction {r.getId()} has no rate formula")
        env = {}
        for lst in (k.getListOfParameters(), k.getListOfLocalParameters()):
            for p in lst:
                env[p.getId()] = (lambda v: lambda q: np.full_like(q, v))(p.getValue())
        return self.ev(k.getMath(), T, env, depth + 1)

    def rate_of(self, n, T, depth):
        """d/dt of an id, from the rate rules and reactions of the model; nothing changes before the start"""
        if (T < self.grid[0]).any():
            b = T < self.grid[0]
            return np.where(b, 0.0, self.rate_of(n, np.where(b, self.grid[0], T), depth + 1))
        m = self.m; r = m.getRateRuleByVariable(n); s = m.getSpecies(n)
        if r is not None:
            return self.math(r, T, depth)
        if m.getAssignmentRuleByVariable(n) is not None:
            raise Unknown("rateOf a variable set by a rule")
        z = np.zeros_like(T)
        if s is None or s.getBoundaryCondition() or s.getConstant():
            return z
        for i in range(m.getNumReactions()):
            q = m.getReaction(i)
            for lst, sg in ((q.getListOfReactants(), -1.0), (q.getListOfProducts(), 1.0)):
                for x in lst:
                    if x.getSpecies() == n:
                        xi = x.getIdAttribute() if x.isSetIdAttribute() else ""
                        st = self.sym(xi, T, depth + 1) if xi else x.getStoichiometry()
                        z = z + sg * st * self.rate(q, T, depth)
        cf = s.getConversionFactor() if s.isSetConversionFactor() else m.getConversionFactor() if m.isSetConversionFactor() else ""
        if cf:
            z = z * self.sym(cf, T, depth + 1)
        if s.getHasOnlySubstanceUnits():
            return z
        V = self.sym(s.getCompartment(), T, depth + 1)
        return (z - self.sym(n, T, depth + 1) * self.rate_of(s.getCompartment(), T, depth + 1)) / V

    # ---- formulas; env: argument name -> function of T
    def ev(self, a, T, env, depth):
        if depth > 200:
            raise Unknown("formula too deep")
        ty = a.getType(); n = a.getNumChildren()
        E = lambda i: self.ev(a.getChild(i), T, env, depth + 1)
        full = lambda v: np.full_like(T, float(v))
        if ty in (L.AST_INTEGER, L.AST_REAL, L.AST_REAL_E, L.AST_RATIONAL):
            return full(a.getValue() if ty != L.AST_INTEGER else a.getInteger())
        if ty == L.AST_NAME:
            return env[a.getName()](T) if a.getName() in env else self.sym(a.getName(), T, depth + 1)
        if ty == L.AST_NAME_TIME: return T.copy()
        if ty == L.AST_NAME_AVOGADRO: return full(6.02214179e23)
        if ty == L.AST_CONSTANT_E: return full(math.e)
        if ty == L.AST_CONSTANT_PI: return full(math.pi)
        if ty == L.AST_CONSTANT_TRUE: return full(1)
        if ty == L.AST_CONSTANT_FALSE: return full(0)
        if ty == L.AST_PLUS: return sum((E(i) for i in range(n)), full(0))
        if ty == L.AST_TIMES:
            y = full(1)
            for i in range(n): y = y * E(i)
            return y
        if ty == L.AST_MINUS: return -E(0) if n == 1 else E(0) - E(1)
        if ty == L.AST_DIVIDE: return E(0) / E(1)
        if ty in (L.AST_POWER, L.AST_FUNCTION_POWER): return np.power(E(0), E(1))
        if ty == L.AST_FUNCTION_ROOT: return np.power(E(1), 1 / E(0)) if n == 2 else np.sqrt(E(0))
        if ty == L.AST_FUNCTION_LOG: return np.log(E(1)) / np.log(E(0)) if n == 2 else np.log10(E(0))
        if ty in F1: return F1[ty](E(0))
        if ty in REL:
            v = [E(i) for i in range(n)]; y = np.ones(len(T), bool)
            for p, q in zip(v, v[1:]): y &= REL[ty](p, q)
            return y * 1.0
        if ty == L.AST_RELATIONAL_NEQ: return (E(0) != E(1)) * 1.0
        if ty in (L.AST_LOGICAL_AND, L.AST_LOGICAL_OR, L.AST_LOGICAL_XOR):
            v = [E(i) != 0 for i in range(n)]; y = np.full(len(T), ty == L.AST_LOGICAL_AND)
            for p in v: y = y & p if ty == L.AST_LOGICAL_AND else y | p if ty == L.AST_LOGICAL_OR else y ^ p
            return y * 1.0
        if ty == L.AST_LOGICAL_IMPLIES: return ((E(0) == 0) | (E(1) != 0)) * 1.0
        if ty == L.AST_FUNCTION_PIECEWISE:
            y = E(n - 1) if n % 2 else full(math.nan)
            for i in range(2 * (n // 2) - 2, -1, -2): y = np.where(E(i + 1) != 0, E(i), y)
            return y
        if ty == L.AST_FUNCTION_MAX: return np.max([E(i) for i in range(n)], axis=0)
        if ty == L.AST_FUNCTION_MIN: return np.min([E(i) for i in range(n)], axis=0)
        if ty == L.AST_FUNCTION_QUOTIENT: return np.trunc(E(0) / E(1))
        if ty == L.AST_FUNCTION_REM: return np.fmod(E(0), E(1))
        if ty == L.AST_FUNCTION_RATE_OF:
            return self.rate_of(a.getChild(0).getName(), T, depth + 1)
        if ty == L.AST_FUNCTION_DELAY:
            q = T - E(1); self._delayed(q)
            return self.ev(a.getChild(0), q, env, depth + 1)
        if ty == L.AST_FUNCTION:
            f = self.m.getFunctionDefinition(a.getName())
            if f is None or f.getBody() is None:
                raise Unknown(f"function {a.getName()} has no formula")
            sub = {f.getArgument(i).getName(): (lambda c: lambda q: self.ev(c, q, env, depth + 1))(a.getChild(i)) for i in range(n)}
            return self.ev(f.getBody(), T, sub, depth + 1)
        raise Unknown(f"formula element {a.getName() or ty} is not handled")
