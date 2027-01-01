"""sbmlprep.py : rewrite SBML features that have no direct Kintecus form as an equivalent plain SBML model, before the
conversion (2026-12-27). A model that uses none of them is left alone (needed() is empty), so its deck does not change.

  * submodels (comp package): flattened into one model with libSBML;
  * a rule, initial assignment or event assignment with no math (allowed in L3V2): removed, as it has no effect;
  * species or model conversionFactor f: d(amount of S)/dt = f * stoichiometry * rate, so the coefficient of S is
    multiplied by f;
  * a stoichiometric coefficient set by an initial assignment, or whose id is used in a formula: the coefficient gets
    its value at t = 0, and the id becomes a constant parameter with that value;
  * a coefficient that changes during the run (assignment rule, rate rule, event or L2 stoichiometryMath on it): the id
    becomes a parameter n with the same rule, and the species leaves the reaction for a reaction of its own with
    coefficient 1 and rate n * f * rate.
needed(doc) -> list of reasons; rewrite(path_in, path_out, init) -> notes. init: libRoadRunner values at t = 0 ({} if
not available: values are then worked out from the SBML)."""
import math

import libsbml
import sympy as sp

L = libsbml


def _name(n):
    a = L.ASTNode(L.AST_NAME); a.setName(n); return a


def _num(v):
    a = L.ASTNode(L.AST_REAL); a.setValue(float(v)); return a


def _mul(*k):
    a = L.ASTNode(L.AST_TIMES)
    for x in k:
        a.addChild(x)
    return a


def _names(ast, out):
    if ast is None:
        return out
    if ast.getType() == L.AST_NAME:
        out.add(ast.getName())
    for i in range(ast.getNumChildren()):
        _names(ast.getChild(i), out)
    return out


def _maths(m):
    for x in list(m.getListOfRules()) + list(m.getListOfInitialAssignments()):
        yield x
    for r in m.getListOfReactions():
        if r.getKineticLaw() is not None:
            yield r.getKineticLaw()
    for e in m.getListOfEvents():
        for x in [e.getTrigger(), e.getDelay(), e.getPriority()] + list(e.getListOfEventAssignments()):
            if x is not None:
                yield x


def _refs(m):
    for r in m.getListOfReactions():
        for kind, lst in (("r", r.getListOfReactants()), ("p", r.getListOfProducts())):
            for sr in lst:
                yield r, kind, sr


def _submodels(doc):
    p = doc.getModel().getPlugin("comp") if doc.getModel() is not None else None
    return p is not None and p.getNumSubmodels() > 0


def _all_submodels(doc):
    out = list(doc.getModel().getPlugin("comp").getListOfSubmodels())
    pd = doc.getPlugin("comp")
    for md in (pd.getListOfModelDefinitions() if pd is not None else []):
        p = md.getPlugin("comp")
        if p is not None:
            out += list(p.getListOfSubmodels())
    return out


def _math_ids(m):
    out = set()
    for x in _maths(m):
        if x.isSetMath():
            _names(x.getMath(), out)
    return out


def _targets(m):
    ea = {a.getVariable() for e in m.getListOfEvents() for a in e.getListOfEventAssignments()}
    ar = {r.getVariable() for r in m.getListOfRules() if r.isAssignment()}
    rr = {r.getVariable() for r in m.getListOfRules() if r.isRate()}
    ia = {i.getSymbol() for i in m.getListOfInitialAssignments()}
    return ea, ar, rr, ia


def _no_math(m):
    out = [r for r in m.getListOfRules() if not r.isSetMath()]
    out += [i for i in m.getListOfInitialAssignments() if not i.isSetMath()]
    out += [a for e in m.getListOfEvents() for a in e.getListOfEventAssignments() if not a.isSetMath()]
    out += [e for e in m.getListOfEvents() if e.getTrigger() is None or not e.getTrigger().isSetMath()]
    return out


def _const_ast(ast, m):
    """a formula whose value cannot change: numbers and parameters or compartments that nothing changes"""
    ea, ar, rr, _ = _targets(m)
    return not _has_type(ast, L.AST_NAME_TIME) and all(
        (m.getParameter(n) is not None or m.getCompartment(n) is not None) and n not in (ea | ar | rr)
        for n in _names(ast, set()))


def _has_type(ast, t):
    return ast.getType() == t or any(_has_type(ast.getChild(i), t) for i in range(ast.getNumChildren()))


def needed(doc):
    m = doc.getModel()
    if m is None:
        return []
    why = []
    if _submodels(doc):
        why.append("submodels")
    if _no_math(m):
        why.append("missing math")
    if m.isSetConversionFactor() or any(s.isSetConversionFactor() for s in m.getListOfSpecies()):
        why.append("conversion factors")
    ea, ar, rr, ia = _targets(m)
    used = _math_ids(m)
    for _, _, sr in _refs(m):
        if sr.isSetId() and sr.getId() and sr.getId() in (ea | ar | rr | ia | used):
            why.append("stoichiometry ids"); break
    if any(sr.isSetStoichiometryMath() and not _const_ast(sr.getStoichiometryMath().getMath(), m) for _, _, sr in _refs(m)
           if sr.isSetStoichiometryMath() and sr.getStoichiometryMath().isSetMath()):
        why.append("stoichiometryMath")
    return why


class _Values:
    """SBML values at t = 0"""
    def __init__(self, m, init):
        import sbml2kin_batch as K
        self.K, self.m, self.init = K, m, init
        self.ar = {r.getVariable(): r for r in m.getListOfRules() if r.isAssignment()}
        self.ia = {i.getSymbol(): i for i in m.getListOfInitialAssignments()}
        self.sr = {sr.getId(): sr for _, _, sr in _refs(m) if sr.isSetId() and sr.getId()}
        self.rx = {r.getId(): r for r in m.getListOfReactions()}

    def ev(self, ast, loc=None, depth=0):
        if depth > 60:
            raise self.K.Unsupported("initial values depend on each other")
        e = self.K.MathConv(lambda n: self.val(n, loc or {}, depth + 1))(ast)
        if e.has(self.K.DLY):                       # delay(x, d) at t = 0: x at t = 0
            e = e.replace(self.K.DLY, lambda a, d: a)
        v = complex(e.evalf()) if not e.is_Number else complex(float(e))
        if abs(v.imag) > 1e-12 * max(1.0, abs(v.real)) or not math.isfinite(v.real):
            raise self.K.Unsupported("a value at t = 0 is not a finite number")
        return v.real

    def val(self, n, loc, depth):
        F = lambda v: sp.Float(float(v), 17)
        if n == "__time__":
            return sp.Integer(0)
        if n in loc:
            return F(loc[n])
        if n in self.ar:
            return F(self.ev(self.ar[n].getMath(), None, depth))
        if n in self.ia:
            return F(self.ev(self.ia[n].getMath(), None, depth))
        m = self.m
        if n in self.sr:
            return F(self.coef(self.sr[n]))
        s = m.getSpecies(n)
        if s is not None:
            V = float(self.val(s.getCompartment(), {}, depth))
            c = self.init.get(n)
            if c is None:
                c = (s.getInitialConcentration() if s.isSetInitialConcentration() else
                     s.getInitialAmount() / V if s.isSetInitialAmount() else 0.0)
            return F(c * V if s.getHasOnlySubstanceUnits() else c)
        p, c = m.getParameter(n), m.getCompartment(n)
        if p is not None:
            return F(self.init.get(n, p.getValue()))
        if c is not None:
            v = self.init.get(n, c.getSize() if c.isSetSize() else 1.0)
            return F(v if math.isfinite(v) else 1.0)
        if n in self.rx:
            kl = self.rx[n].getKineticLaw()
            if kl is not None and kl.isSetMath():
                return F(self.ev(kl.getMath(), _locals(kl), depth))
        raise self.K.Unsupported(f"unknown symbol '{n}'")

    def coef(self, sr):
        i = sr.getId() if sr.isSetId() else ""
        if i and i in self.ar:
            return self.ev(self.ar[i].getMath())
        if i and i in self.ia:
            return self.ev(self.ia[i].getMath())
        if sr.isSetStoichiometryMath() and sr.getStoichiometryMath().isSetMath():
            return self.ev(sr.getStoichiometryMath().getMath())
        v = sr.getStoichiometry() if (sr.isSetStoichiometry() or self.m.getLevel() < 3) else 1.0
        return v if math.isfinite(v) else 1.0


def initial_values(path):
    """id -> value at t = 0 of every species (concentration), parameter and compartment, worked out from the SBML (rules
    and initial assignments included), for when libRoadRunner is not there or cannot load the model."""
    import sbml2kin_batch as K
    doc = L.readSBMLFromFile(path)
    cp = L.ConversionProperties(); cp.addOption("expandFunctionDefinitions", True)
    doc.convert(cp)
    m = doc.getModel(); V, out = _Values(m, {}), {}
    V.start = True
    for lst in (m.getListOfCompartments(), m.getListOfParameters(), m.getListOfSpecies()):
        for x in lst:
            try:
                v = float(V.val(x.getId(), {}, 0))
                if lst.getElementName() == "listOfSpecies" and x.getHasOnlySubstanceUnits():
                    v /= float(V.val(x.getCompartment(), {}, 0))
                if math.isfinite(v):
                    out[x.getId()] = v
            except (K.Unsupported, ValueError, ZeroDivisionError, OverflowError, TypeError):
                pass
    return out


def _locals(kl):
    out = {}
    for p in list(kl.getListOfParameters()) + list(kl.getListOfLocalParameters()):
        out[p.getId()] = p.getValue()
    return out


def _all_ids(m):
    out = set()
    for lst in (m.getListOfCompartments(), m.getListOfSpecies(), m.getListOfParameters(), m.getListOfReactions(),
                m.getListOfEvents(), m.getListOfFunctionDefinitions()):
        out |= {x.getId() for x in lst}
    for _, _, sr in _refs(m):
        if sr.isSetId():
            out.add(sr.getId())
    return out


def _new_id(base, ids):
    n, k = base, 1
    while n in ids:
        k += 1; n = f"{base}_{k}"
    ids.add(n)
    return n


def flatten(doc):
    cp = L.ConversionProperties()
    cp.addOption("flatten comp", True)
    cp.addOption("leavePorts", False)
    cp.addOption("abortIfUnflattenable", "none")
    return doc.convert(cp) == L.LIBSBML_OPERATION_SUCCESS and not _submodels(doc)


def rewrite(path_in, path_out, init):
    doc = L.readSBMLFromFile(path_in)
    notes = []
    if _submodels(doc):
        if any(s.isSetTimeConversionFactor() for s in _all_submodels(doc)) and "symbols/delay" in L.writeSBMLToString(doc):
            raise ValueError("a submodel with a time conversion factor uses delay()")
        if not flatten(doc):
            raise ValueError("libSBML could not flatten the submodels")
        notes.append("submodels (comp package) flattened into one model")
        init = {}                                   # ids changed: values are taken again from the flattened model
        L.writeSBMLToFile(doc, path_out)
        doc = L.readSBMLFromFile(path_out)
    cp = L.ConversionProperties(); cp.addOption("expandFunctionDefinitions", True)
    doc.convert(cp)
    m = doc.getModel()
    gone = _no_math(m)
    if gone:
        n = len(gone)
        for lst in (m.getListOfRules(), m.getListOfInitialAssignments()):
            for i in reversed(range(lst.size())):
                if not lst.get(i).isSetMath():
                    lst.remove(i)
        for i in reversed(range(m.getNumEvents())):
            e = m.getEvent(i)
            for j in reversed(range(e.getNumEventAssignments())):
                if not e.getEventAssignment(j).isSetMath():
                    e.getListOfEventAssignments().remove(j)
            if e.getTrigger() is None or not e.getTrigger().isSetMath():
                m.removeEvent(i)
        notes.append(f"{n} rule(s), initial assignment(s) or event part(s) without a formula have no effect: left out")
    V = _Values(m, init)
    ea, ar, rr, ia = _targets(m)
    used = _math_ids(m)
    ids = _all_ids(m)

    def cfactor(s):
        pid = s.getConversionFactor() if s.isSetConversionFactor() else m.getConversionFactor() if m.isSetConversionFactor() else ""
        return pid or None
    todo, nconst, nvar, ncf = [], 0, 0, set()
    for r, kind, sr in list(_refs(m)):
        i = sr.getId() if sr.isSetId() else ""
        s = m.getSpecies(sr.getSpecies())
        f = cfactor(s) if s is not None else None
        fv = float(V.val(f, {}, 0)) if f else 1.0
        sm = sr.isSetStoichiometryMath() and sr.getStoichiometryMath().isSetMath() and \
            not _const_ast(sr.getStoichiometryMath().getMath(), m)
        var = bool(i) and i in (ea | ar | rr) or sm
        if not var and not f and not (i and i in (ia | used)):
            continue
        todo.append((r.getId(), kind, sr.getId() if i else "", sr, f, fv, var, sm, V.coef(sr)))
        if f:
            ncf.add(sr.getSpecies())
    # values first (they may use each other), then the changes
    new_rx, drop = [], []
    for rid, kind, i, sr, f, fv, var, sm, n0 in todo:
        r = m.getReaction(rid)
        if i and (var or i in (ia | used)):
            p = m.createParameter(); p.setId(i); p.setConstant(not (i in (ea | ar | rr))); p.setValue(float(n0))
            if i in ia and i not in (ea | ar | rr):
                m.removeInitialAssignment(i)
            elif i in ia:
                m.getInitialAssignment(i).setMath(_num(n0))
            nconst += not var
        kl = r.getKineticLaw()
        # a coefficient of 0 or below, or one that changes, goes to a reaction of its own
        if var or (f and fv * n0 <= 0):
            nvar += bool(var)
            pid = i
            if sm:
                pid = _new_id(f"{rid}_{sr.getSpecies()}_n", ids)
                p = m.createParameter(); p.setId(pid); p.setConstant(False); p.setValue(float(n0))
                a = m.createAssignmentRule(); a.setVariable(pid); a.setMath(sr.getStoichiometryMath().getMath().deepCopy())
            if kl is not None and kl.isSetMath():
                law = [kl.getMath().deepCopy()]
                loc = _locals(kl)
                law.insert(0, _name(pid) if pid and var else _num(n0))
                if pid in loc:                       # a local parameter with that id: written as its number
                    law[-1].replaceArgument(pid, _num(loc[pid])); del loc[pid]
                if f and fv != 1.0:
                    law.insert(1, _num(fv))
                new_rx.append((_new_id(f"{rid}__{sr.getSpecies()}", ids), kind, sr.getSpecies(), _mul(*law), loc))
            drop.append((rid, kind, sr))
        else:
            if sr.isSetStoichiometryMath():
                sr.unsetStoichiometryMath()
            sr.setStoichiometry(float(n0) * fv)
        if sr.isSetId():
            sr.unsetId()
    for rid, kind, sr in drop:
        r = m.getReaction(rid)
        lst = r.getListOfReactants() if kind == "r" else r.getListOfProducts()
        for j in range(lst.size()):
            if int(lst.get(j).this) == int(sr.this):
                lst.remove(j); break
        else:
            raise ValueError(f"species reference of '{rid}' not found")
    for rid, kind, sid, law, loc in new_rx:
        r = m.createReaction(); r.setId(rid); r.setReversible(True)
        if m.getLevel() < 3 or m.getVersion() < 2:
            r.setFast(False)
        x = r.createReactant() if kind == "r" else r.createProduct()
        x.setSpecies(sid); x.setStoichiometry(1.0)
        if m.getLevel() > 2:
            x.setConstant(True)
        kl = r.createKineticLaw(); kl.setMath(law)
        for k, v in loc.items():
            p = kl.createLocalParameter() if m.getLevel() > 2 else kl.createParameter()
            p.setId(k); p.setValue(v)
        for n in sorted(_names(law, set())):
            if m.getSpecies(n) is not None and n != sid and n not in loc:
                r.createModifier().setSpecies(n)
    if ncf:
        for s in m.getListOfSpecies():
            s.unsetConversionFactor()
        m.unsetConversionFactor()
        notes.append(f"conversion factors multiplied into the coefficients of {len(ncf)} species")
    elif "conversion factors" in needed(doc):       # set, but on species that no reaction changes
        for s in m.getListOfSpecies():
            s.unsetConversionFactor()
        m.unsetConversionFactor()
    if nconst:
        notes.append(f"{nconst} stoichiometric coefficient(s) set by a formula or used in one: written with the value at t = 0")
    if nvar:
        notes.append(f"{nvar} stoichiometric coefficient(s) that change during the run: each written as a line of its own "
                     f"with the coefficient in the rate")
    L.writeSBMLToFile(doc, path_out)
    return notes
