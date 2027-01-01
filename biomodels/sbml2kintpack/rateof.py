"""rateof.py : replace SBML rateOf(x) (L3V2 csymbol) by the expression for dx/dt (2026-12-10):
  * x with a rate rule: the rule's formula;
  * a species changed by reactions: sum of stoichiometry * kinetic law (local parameters written as numbers),
    divided by the compartment size unless hasOnlySubstanceUnits (then the amount rate);
  * anything else (constant, or set by an assignment rule): 0 (an assignment-rule target is refused).
needed(m) -> True if any formula uses rateOf; rewrite(path_in, path_out) -> notes."""
import libsbml

RATE_OF = libsbml.AST_FUNCTION_RATE_OF


def _maths(m):
    for r in m.getListOfRules():
        yield r
    for r in m.getListOfReactions():
        if r.getKineticLaw() is not None:
            yield r.getKineticLaw()
    for e in m.getListOfEvents():
        yield e.getTrigger()
        if e.isSetDelay():
            yield e.getDelay()
        if e.isSetPriority():
            yield e.getPriority()
        for a in e.getListOfEventAssignments():
            yield a
    for ia in m.getListOfInitialAssignments():
        yield ia


def _has(ast):
    if ast is None:
        return False
    if ast.getType() == RATE_OF:
        return True
    return any(_has(ast.getChild(i)) for i in range(ast.getNumChildren()))


def needed(m):
    return any(o.isSetMath() and _has(o.getMath()) for o in _maths(m))


def _num(v):
    a = libsbml.ASTNode(libsbml.AST_REAL); a.setValue(float(v)); return a


def _name(n):
    a = libsbml.ASTNode(libsbml.AST_NAME); a.setName(n); return a


def _bin(t, a, b):
    x = libsbml.ASTNode(t); x.addChild(a); x.addChild(b); return x


def rate_expr(m, sid, depth=0):
    rules = {r.getVariable(): r for r in m.getListOfRules()}
    if sid in rules and rules[sid].isRate():
        return _rebuild(m, rules[sid].getMath(), depth + 1)
    if sid in rules and rules[sid].isAssignment():
        raise ValueError(f"rateOf('{sid}'): '{sid}' is set by an assignment rule")
    s = m.getSpecies(sid)
    if s is None or s.getConstant() or s.getBoundaryCondition():
        return _num(0)
    tot = None
    for r in m.getListOfReactions():
        st = 0.0
        for x in r.getListOfReactants():
            if x.getSpecies() == sid:
                st -= x.getStoichiometry()
        for x in r.getListOfProducts():
            if x.getSpecies() == sid:
                st += x.getStoichiometry()
        if st == 0:
            continue
        kl = r.getKineticLaw()
        law = _rebuild(m, kl.getMath(), depth + 1, {x.getId() for x in list(kl.getListOfParameters()) +
                                                    list(kl.getListOfLocalParameters())})
        for lp in list(kl.getListOfParameters()) + list(kl.getListOfLocalParameters()):
            law.replaceArgument(lp.getId(), _num(lp.getValue()))
        term = law if st == 1 else _bin(libsbml.AST_TIMES, _num(st), law)
        tot = term if tot is None else _bin(libsbml.AST_PLUS, tot, term)
    if tot is None:
        return _num(0)
    if not s.getHasOnlySubstanceUnits():
        tot = _bin(libsbml.AST_DIVIDE, tot, _name(s.getCompartment()))
    return tot


def _rebuild(m, ast, depth=0, local=()):
    if depth > 30:
        raise ValueError("rateOf recursion")
    if ast.getType() == RATE_OF:
        ch = ast.getChild(0)
        if ch is None or ch.getType() != libsbml.AST_NAME:
            raise ValueError("rateOf of an expression")
        if ch.getName() in local:            # a local parameter is constant (SBML Test Suite 01460)
            return _num(0)
        return rate_expr(m, ch.getName(), depth)
    a = ast.deepCopy()
    for i in range(ast.getNumChildren()):
        if _has(ast.getChild(i)):
            a.replaceChild(i, _rebuild(m, ast.getChild(i), depth, local), True)
    return a


def rewrite(path_in, path_out):
    doc = libsbml.readSBMLFromFile(path_in)
    cp = libsbml.ConversionProperties(); cp.addOption("expandFunctionDefinitions", True)
    doc.convert(cp)
    m = doc.getModel()
    n = 0
    for o in list(_maths(m)):
        if o.isSetMath() and _has(o.getMath()):
            loc = {x.getId() for x in list(o.getListOfParameters()) + list(o.getListOfLocalParameters())} \
                if isinstance(o, libsbml.KineticLaw) else ()
            o.setMath(_rebuild(m, o.getMath(), 0, loc)); n += 1
    libsbml.writeSBMLToFile(doc, path_out)
    return [f"rateOf(): {n} formula(s) use the rate of change of a variable; written out as that variable's "
            f"rate expression (reaction kinetic laws / rate rule)"]
