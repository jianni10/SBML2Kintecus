"""vvol.py : rewrite an SBML model whose compartment volumes change during the simulation (rate rule, assignment
rule or event assignment on a compartment) as an equivalent model with constant volumes, so that the converter can
write it as a Kintecus deck (2026-12-10).

  * each variable compartment C becomes a global parameter C (same id, its rules, initial assignment and event
    assignments unchanged); its species move to a constant unit-volume compartment and keep their ids;
  * every such species is integrated as its concentration [S] = amount / C (what libRoadRunner reports):
      - reaction terms: d[S]/dt = stoichiometry * rate / C. A reaction whose species all sit in C gets rate / C;
        a reaction with species in several compartments is split: the species of each variable compartment get a
        reaction of their own with rate / C, the others keep the original reaction and rate;
      - dilution: d[S]/dt gets -[S] * (dC/dt) / C (one reaction per species, rate [S]*(dC/dt)/C; a rate rule for a
        boundary species); dC/dt is C's rate rule, or for an assignment rule its time derivative;
      - an event that changes C keeps the amounts: [S] := [S] * C / C_new (unless the event sets S itself);
  * a hasOnlySubstanceUnits species (its id means the amount) is written as (S * C) wherever it is used; its own
    rules and event assignments (amounts) are divided by C (by the new C in an event that also changes C);
  * a concentration rate rule (hasOnlySubstanceUnits false) defines d[S]/dt and is kept as written.
Initial concentrations are taken from libRoadRunner at t = 0 (initial assignments of the moved species included).
transform(path, init) -> (sbml_text, notes) or (None, []) when no compartment changes."""
import libsbml
import sympy as sp

UNIT = "vvol_unit"


def _name(n):
    a = libsbml.ASTNode(libsbml.AST_NAME); a.setName(n); return a


def _num(x):
    a = libsbml.ASTNode(libsbml.AST_REAL); a.setValue(float(x)); return a


def _op(t, *kids):
    a = libsbml.ASTNode(t)
    for k in kids:
        a.addChild(k.deepCopy() if k.getParentSBMLObject() is not None or True else k)
    return a


def _div(a, b): return _op(libsbml.AST_DIVIDE, a, b)
def _mul(a, b): return _op(libsbml.AST_TIMES, a, b)
def _sub(a, b): return _op(libsbml.AST_MINUS, a, b)
def _neg(a): return _op(libsbml.AST_MINUS, a)


def _names(ast, out=None):
    out = set() if out is None else out
    if ast is None:
        return out
    if ast.getType() == libsbml.AST_NAME:
        out.add(ast.getName())
    for i in range(ast.getNumChildren()):
        _names(ast.getChild(i), out)
    return out


def _subst(ast, sid, repl):
    """copy of ast with every name sid replaced by repl"""
    if ast is None:
        return None
    if ast.getType() == libsbml.AST_NAME and ast.getName() == sid:
        return repl.deepCopy()
    a = ast.deepCopy()
    a.replaceArgument(sid, repl)
    return a


def _to_sympy(ast, loc):
    s = libsbml.formulaToL3String(ast)
    return sp.sympify(s.replace("^", "**"), locals=loc)


def _from_sympy(e):
    a = libsbml.parseL3Formula(sp.sstr(e).replace("**", "^"))
    if a is None:
        raise ValueError(f"cannot write {e}")
    return a


def needed(m):
    rr = {r.getVariable() for r in m.getListOfRules() if not r.isAlgebraic()}
    ea = {a.getVariable() for e in m.getListOfEvents() for a in e.getListOfEventAssignments()}
    return [c.getId() for c in m.getListOfCompartments() if not c.getConstant() and (c.getId() in rr or c.getId() in ea)]


def doubtful(m):
    """events this rewrite cannot carry over exactly"""
    var = set(needed(m)); out = []
    inside = {s.getId() for s in m.getListOfSpecies() if s.getCompartment() in var}
    for e in m.getListOfEvents():
        sets = {a.getVariable() for a in e.getListOfEventAssignments()}
        if e.isSetDelay() and sets & (inside | var):
            out.append(f"event '{e.getId()}' has a delay and acts on a compartment whose volume changes: the volume at "
                       f"its trigger time is used, not the one when it takes effect")
    return out


def transform(path, init):
    doc = libsbml.readSBMLFromFile(path)
    cp = libsbml.ConversionProperties(); cp.addOption("expandFunctionDefinitions", True)
    doc.convert(cp)
    m = doc.getModel()
    var = needed(m)
    if not var:
        return None, []
    notes = []
    rate = {r.getVariable(): r for r in m.getListOfRules() if r.isRate()}
    asg = {r.getVariable(): r for r in m.getListOfRules() if r.isAssignment()}
    spc = {C: [s for s in m.getListOfSpecies() if s.getCompartment() == C] for C in var}
    moved = {s.getId(): C for C in var for s in spc[C]}
    hosu = {sid for sid, C in moved.items() if m.getSpecies(sid).getHasOnlySubstanceUnits()}

    # 1. amount species: id -> (S * C) in every formula (their own rule/assignment targets keep the id)
    def every_math():
        for r in m.getListOfRules():
            yield r, r.getMath, r.setMath
        for r in m.getListOfReactions():
            kl = r.getKineticLaw()
            if kl is not None and kl.isSetMath():
                yield kl, kl.getMath, kl.setMath
        for e in m.getListOfEvents():
            yield e.getTrigger(), e.getTrigger().getMath, e.getTrigger().setMath
            if e.isSetDelay():
                yield e.getDelay(), e.getDelay().getMath, e.getDelay().setMath
            if e.isSetPriority():
                yield e.getPriority(), e.getPriority().getMath, e.getPriority().setMath
            for a in e.getListOfEventAssignments():
                yield a, a.getMath, a.setMath
        for ia in m.getListOfInitialAssignments():
            yield ia, ia.getMath, ia.setMath
    for sid in hosu:
        rep = _mul(_name(sid), _name(moved[sid]))
        for obj, get, set_ in every_math():
            a = get()
            if a is not None and sid in _names(a):
                set_(_subst(a, sid, rep))

    # 2. dC/dt for each variable compartment (None: changed by events only)
    loc = {}
    def cdot(C, depth=0):
        if C in rate:
            return rate[C].getMath().deepCopy()
        if C in asg:
            g = asg[C].getMath()
            free = _names(g)
            for v in free:
                loc.setdefault(v, sp.Symbol(v))
            ge = _to_sympy(g, loc)
            tot = sp.Integer(0)
            for v in free:
                if v in rate:
                    tot += sp.diff(ge, loc[v]) * _to_sympy(rate[v].getMath(), loc)
                elif v in asg:
                    if depth > 20:
                        raise ValueError("assignment rule recursion")
                    sub = cdot(v, depth + 1)
                    if sub is not None:
                        tot += sp.diff(ge, loc[v]) * _to_sympy(sub, loc)
                elif m.getSpecies(v) is not None and not m.getSpecies(v).getConstant():
                    raise ValueError(f"volume of '{C}' depends on species '{v}'")
            if "time" in str(ge):
                tot += sp.diff(ge, sp.Symbol("time"))
            tot = sp.simplify(tot)
            return None if tot == 0 else _from_sympy(tot)
        return None
    dC = {C: cdot(C) for C in var}

    # 3. compartments -> parameters; species -> unit compartment, initial concentration from libRoadRunner
    u = m.createCompartment(); u.setId(UNIT); u.setSize(1.0); u.setConstant(True)
    if m.getLevel() > 2 or not u.isSetSpatialDimensions():
        u.setSpatialDimensions(3)
    for C in var:
        p = m.createParameter(); p.setId(C); p.setConstant(False)
        p.setValue(float(init.get(C, m.getCompartment(C).getSize())))
        for c in m.getListOfCompartments():
            if c.isSetOutside() and c.getOutside() == C:
                c.unsetOutside()
    for sid, C in moved.items():
        s = m.getSpecies(sid)
        s.setCompartment(UNIT); s.setHasOnlySubstanceUnits(False)
        s.unsetInitialAmount(); s.setInitialConcentration(float(init.get(sid, 0.0)))
        if s.isSetSubstanceUnits() and m.getLevel() < 3:
            pass
        if m.getInitialAssignment(sid) is not None:
            m.removeInitialAssignment(sid)
    for C in var:
        m.removeCompartment(C)

    # 4. rules of amount species: amounts -> concentrations
    for sid in hosu:
        C = moved[sid]
        if sid in asg:
            asg[sid].setMath(_div(asg[sid].getMath(), _name(C)))
        if sid in rate:
            f = _div(rate[sid].getMath(), _name(C))
            if dC[C] is not None:
                f = _sub(f, _div(_mul(_name(sid), dC[C]), _name(C)))
            rate[sid].setMath(f)

    # 5. reactions: rate / C for the species of each variable compartment
    nsplit = 0
    for r in list(m.getListOfReactions()):
        refs = [("r", x) for x in r.getListOfReactants()] + [("p", x) for x in r.getListOfProducts()]
        groups = {}
        for kind, x in refs:
            groups.setdefault(moved.get(x.getSpecies()), []).append((kind, x.getSpecies()))
        if set(groups) == {None}:
            continue
        kl = r.getKineticLaw()
        if kl is None or not kl.isSetMath():
            raise ValueError(f"reaction '{r.getId()}' has no kinetic law")
        if len(groups) == 1:
            kl.setMath(_div(kl.getMath(), _name(next(iter(groups)))))
            continue
        for C, members in groups.items():
            if C is None:
                continue
            nr = r.clone(); nr.setId(f"{r.getId()}_vv_{C}"); nsplit += 1
            for lst in (nr.getListOfReactants(), nr.getListOfProducts()):
                for i in reversed(range(lst.size())):
                    if moved.get(lst.get(i).getSpecies()) != C:
                        lst.remove(i)
            nr.getKineticLaw().setMath(_div(kl.getMath(), _name(C)))
            m.addReaction(nr)
            for lst in (r.getListOfReactants(), r.getListOfProducts()):
                for i in reversed(range(lst.size())):
                    if moved.get(lst.get(i).getSpecies()) == C:
                        lst.remove(i)

    # 6. dilution while the volume changes continuously
    ndil = 0
    for C in var:
        if dC[C] is None:
            continue
        for s in spc[C]:
            sid = s.getId()
            if sid in asg or sid in rate:
                continue
            if s.getConstant():                  # constant amount: its concentration still follows the volume
                s.setConstant(False); s.setBoundaryCondition(True)     # (2026-12-27, SBML Test Suite 01117)
            term = _div(_mul(_name(sid), dC[C]), _name(C))
            if s.getBoundaryCondition():
                rr_ = m.createRateRule(); rr_.setVariable(sid); rr_.setMath(_neg(term))
            else:
                nr = m.createReaction(); nr.setId(f"vvdil_{sid}"); nr.setReversible(True)
                if m.getLevel() > 2:
                    nr.setFast(False)
                x = nr.createReactant(); x.setSpecies(sid); x.setStoichiometry(1.0)
                if m.getLevel() > 2:
                    x.setConstant(True)
                nr.createKineticLaw().setMath(term)
            ndil += 1

    # 7. events: amounts set by an event become concentrations; an event that changes a volume keeps the amounts
    nev = 0
    for e in m.getListOfEvents():
        sets = {a.getVariable(): a for a in e.getListOfEventAssignments()}
        new_vol = {}
        for C in var:
            if C in sets:
                new_vol[C] = sets[C].getMath().deepCopy()
            elif C in asg and _names(asg[C].getMath()) & set(sets):
                cnew = asg[C].getMath().deepCopy()
                hit = sorted(_names(cnew) & set(sets))
                for k, v in enumerate(hit):          # simultaneous: every assignment uses the pre-event values
                    cnew = _subst(cnew, v, _name(f"__vv_tmp{k}"))
                for k, v in enumerate(hit):
                    cnew = _subst(cnew, f"__vv_tmp{k}", sets[v].getMath())
                new_vol[C] = cnew
        for sid in hosu:
            if sid in sets:
                C = moved[sid]
                sets[sid].setMath(_div(sets[sid].getMath(), new_vol.get(C, _name(C))))
        for sid, a in sets.items():              # a concentration set in the same event as the volume: the amount is
            C = moved.get(sid)                   # value * old volume, then the volume changes (Test Suite 01506)
            if C in new_vol and sid not in hosu:
                a.setMath(_div(_mul(a.getMath(), _name(C)), new_vol[C]))
        for C, cnew in new_vol.items():
            if e.isSetDelay():
                notes.append(f"event '{e.getId()}' changes volume '{C}' after a delay: concentrations rescaled with "
                             f"the values at its trigger time")
            for s in spc[C]:
                sid = s.getId()
                if sid in asg or sid in sets:
                    continue
                if s.getConstant():
                    s.setConstant(False); s.setBoundaryCondition(True)
                a = e.createEventAssignment(); a.setVariable(sid)
                a.setMath(_div(_mul(_name(sid), _name(C)), cnew))
                nev += 1
    notes.append(f"variable volume: compartment(s) {', '.join(var)} written as parameters; their "
                 f"{len(moved)} species integrated as concentrations in a constant unit volume"
                 + (f" ({len(hosu)} amount species written as concentration x volume)" if hosu else "")
                 + (f"; {nsplit} reaction(s) split by compartment" if nsplit else "")
                 + (f"; {ndil} dilution term(s) -[S](dV/dt)/V" if ndil else "")
                 + (f"; {nev} event rescaling(s) [S]*V/V_new" if nev else ""))
    err = [doc.getError(i) for i in range(doc.getNumErrors()) if doc.getError(i).isFatal() or doc.getError(i).isError()]
    return libsbml.writeSBMLToString(doc), notes
