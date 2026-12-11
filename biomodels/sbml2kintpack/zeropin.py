"""zeropin.py : species that stay exactly zero in the SBML's exact solution are written as fixed at 0 (2026-12-10).

A species Z with initial value 0 and no rule stays 0 for all time when every reaction that
changes it has zero rate (and every event assignment to it gives 0) while all such species are 0 (the largest such set is found by iteration). The exact
solution keeps them 0, but an integrator's rounding (a 1e-34 from a linear solve) can start an autocatalytic loop
among them (BIOMD0000000338/339: XIIa -> K -> XIIa contact activation) and the run goes to a different state. Such
species are made boundary species fixed at 0 and taken out of the reactions; every rate that uses them is unchanged.
The zero-rate test is numerical: each kinetic law is evaluated with the candidate species at 0 and every other
species at several random positive values (parameters at their t = 0 values); a law that cannot be evaluated
keeps its species out of the fixed set.
pin(path_in, path_out, init) -> list of pinned species ids (path_out written only when the list is not empty)."""
import math, random
import libsbml

_F = {libsbml.AST_FUNCTION_EXP: math.exp, libsbml.AST_FUNCTION_LN: math.log, libsbml.AST_FUNCTION_ABS: abs,
      libsbml.AST_FUNCTION_FLOOR: math.floor, libsbml.AST_FUNCTION_CEILING: math.ceil,
      libsbml.AST_FUNCTION_SIN: math.sin, libsbml.AST_FUNCTION_COS: math.cos, libsbml.AST_FUNCTION_TAN: math.tan,
      libsbml.AST_FUNCTION_TANH: math.tanh, libsbml.AST_FUNCTION_SINH: math.sinh, libsbml.AST_FUNCTION_COSH: math.cosh,
      libsbml.AST_FUNCTION_ARCTAN: math.atan}


class _NoEval(Exception):
    pass


def _ev(a, env):
    t = a.getType()
    k = [a.getChild(i) for i in range(a.getNumChildren())]
    E = lambda x: _ev(x, env)
    if t in (libsbml.AST_INTEGER, libsbml.AST_REAL, libsbml.AST_REAL_E, libsbml.AST_RATIONAL):
        return a.getValue()
    if t == libsbml.AST_NAME:
        if a.getName() not in env:
            raise _NoEval(a.getName())
        return env[a.getName()]
    if t == libsbml.AST_NAME_TIME:
        return env["__time__"]
    if t == libsbml.AST_CONSTANT_PI:
        return math.pi
    if t == libsbml.AST_CONSTANT_E:
        return math.e
    if t == libsbml.AST_CONSTANT_TRUE:
        return 1.0
    if t == libsbml.AST_CONSTANT_FALSE:
        return 0.0
    if t == libsbml.AST_PLUS:
        return sum(E(x) for x in k)
    if t == libsbml.AST_MINUS:
        return -E(k[0]) if len(k) == 1 else E(k[0]) - E(k[1])
    if t == libsbml.AST_TIMES:
        p = 1.0
        for x in k:
            p *= E(x)
        return p
    if t == libsbml.AST_DIVIDE:
        n, d = E(k[0]), E(k[1])
        if d == 0:
            raise _NoEval("division by zero")
        return n / d
    if t in (libsbml.AST_POWER, libsbml.AST_FUNCTION_POWER):
        b, e = E(k[0]), E(k[1])
        if b == 0 and e <= 0:
            raise _NoEval("0^e")
        return b ** e
    if t == libsbml.AST_FUNCTION_ROOT:
        if len(k) == 2:
            return E(k[1]) ** (1.0 / E(k[0]))
        return math.sqrt(E(k[0]))
    if t == libsbml.AST_FUNCTION_LOG:
        return math.log10(E(k[-1])) if len(k) == 1 else math.log(E(k[1])) / math.log(E(k[0]))
    if t in _F:
        return _F[t](E(k[0]))
    if t == libsbml.AST_FUNCTION_PIECEWISE:
        for i in range(0, len(k) - 1, 2):
            if E(k[i + 1]):
                return E(k[i])
        if len(k) % 2:
            return E(k[-1])
        raise _NoEval("piecewise without otherwise")
    rel = {libsbml.AST_RELATIONAL_LT: lambda x, y: x < y, libsbml.AST_RELATIONAL_LEQ: lambda x, y: x <= y,
           libsbml.AST_RELATIONAL_GT: lambda x, y: x > y, libsbml.AST_RELATIONAL_GEQ: lambda x, y: x >= y,
           libsbml.AST_RELATIONAL_EQ: lambda x, y: x == y, libsbml.AST_RELATIONAL_NEQ: lambda x, y: x != y}
    if t in rel:
        return float(rel[t](E(k[0]), E(k[1])))
    if t == libsbml.AST_LOGICAL_AND:
        return float(all(E(x) for x in k))
    if t == libsbml.AST_LOGICAL_OR:
        return float(any(E(x) for x in k))
    if t == libsbml.AST_LOGICAL_NOT:
        return float(not E(k[0]))
    if hasattr(libsbml, "AST_FUNCTION_MAX") and t == libsbml.AST_FUNCTION_MAX:
        return max(E(x) for x in k)
    if hasattr(libsbml, "AST_FUNCTION_MIN") and t == libsbml.AST_FUNCTION_MIN:
        return min(E(x) for x in k)
    raise _NoEval(f"AST type {t}")


def pin(path_in, path_out, init, samples=6, allow_events=False):
    doc = libsbml.readSBMLFromFile(path_in)
    cp = libsbml.ConversionProperties(); cp.addOption("expandFunctionDefinitions", True)
    doc.convert(cp)
    m = doc.getModel()
    if m.getNumEvents() and not allow_events:   # an event can change a value the test assumed fixed (0137: the
        return []                               # insulin step starts x17); pin in event models only when asked
                                                # (+zeropinev, checked against the reference: 0235) (2026-12-11)
    ruled = {r.getVariable() for r in m.getListOfRules()}
    ruled |= {ia.getSymbol() for ia in m.getListOfInitialAssignments() if init.get(ia.getSymbol(), 0) != 0}
    spec = {s.getId(): s for s in m.getListOfSpecies()}
    Z = {sid for sid, s in spec.items() if not s.getBoundaryCondition() and not s.getConstant() and sid not in ruled
         and init.get(sid, 1.0) == 0.0}
    if not Z:
        return []
    changers = {}
    for r in m.getListOfReactions():
        net = {}
        for x in r.getListOfReactants():
            net[x.getSpecies()] = net.get(x.getSpecies(), 0) - x.getStoichiometry()
        for x in r.getListOfProducts():
            net[x.getSpecies()] = net.get(x.getSpecies(), 0) + x.getStoichiometry()
        for sid, v in net.items():
            if v != 0:
                changers.setdefault(sid, []).append(r)
    rng = random.Random(12345)
    base = {}
    for p in m.getListOfParameters():
        base[p.getId()] = float(init.get(p.getId(), p.getValue()))
    for c in m.getListOfCompartments():
        base[c.getId()] = float(init.get(c.getId(), c.getSize() if c.isSetSize() else 1.0))
    envs = []
    for _ in range(samples):
        env = dict(base)
        for sid in spec:
            v0 = abs(float(init.get(sid, 0.0)))
            env[sid] = (v0 if v0 > 0 else 1.0) * 10 ** rng.uniform(-1, 1)
        env["__time__"] = rng.uniform(0, 100)
        envs.append(env)

    def zero_rate(r, Zs):
        kl = r.getKineticLaw()
        if kl is None or not kl.isSetMath():
            return False
        loc = {lp.getId(): lp.getValue() for lp in list(kl.getListOfParameters()) + list(kl.getListOfLocalParameters())}
        for env in envs:
            e = dict(env); e.update(loc); e.update({z: 0.0 for z in Zs})
            try:
                if _ev(kl.getMath(), e) != 0:
                    return False
            except (_NoEval, ValueError, OverflowError, ZeroDivisionError, TypeError):
                return False
        return True
    evset = {}                                   # event assignments: must also give 0 while the set is 0
    for e in m.getListOfEvents():
        for a in e.getListOfEventAssignments():
            evset.setdefault(a.getVariable(), []).append(a.getMath())

    def zero_math(ast, Zs):
        for env in envs:
            e = dict(env); e.update({z: 0.0 for z in Zs})
            try:
                if _ev(ast, e) != 0:
                    return False
            except (_NoEval, ValueError, OverflowError, ZeroDivisionError, TypeError):
                return False
        return True
    changed = True
    while changed and Z:
        changed = False
        for sid in sorted(Z):
            if not all(zero_rate(r, Z) for r in changers.get(sid, [])) or \
                    not all(zero_math(a, Z) for a in evset.get(sid, [])):
                Z.discard(sid); changed = True
    # species that no reaction changes stay 0 anyway (nothing to fix): keep only those in a reaction
    Z = {z for z in Z if z in changers}
    if not Z:
        return []
    for sid in Z:
        s = spec[sid]
        s.setBoundaryCondition(True)
        for r in m.getListOfReactions():
            for lst in (r.getListOfReactants(), r.getListOfProducts()):
                for i in reversed(range(lst.size())):
                    if lst.get(i).getSpecies() == sid:
                        lst.remove(i)
    libsbml.writeSBMLToFile(doc, path_out)
    return sorted(Z)
