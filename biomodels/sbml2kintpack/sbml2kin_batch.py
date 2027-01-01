"""
sbml2kin_batch.py -- SBML (L2/L3) -> Kintecus deck + .kintpack (v3), built around probed Kintecus V2027 behavior.

Encoding rules (each verified on the keyless V2027 build under Wine):
  * mass action             k<TAB>A+B==>C                          rate = k*[A]*[B]
  * any other rate law      1<TAB>A+S[USER;cA,cK:(expr)]==>C        rate = expr*[A]  (column 1 ignored)
  * zero order              1 source+S[USER;...:(expr)]==>C         ('source' = constant species 1.0)
  * nothing produced        A+S[USER;...]==>sink                    ('sink' = constant species 1.0; NULL is not used)
  * negative rate terms are sent through a reverse line (Kintecus stalls on negative rates)
  * consumption only via the left side (negative product coefficients are not parsed)
  * USER expression <= 780 chars and <= 50 variables per line; long laws split into additive terms
  * species never changed by any line are pinned: SPECIES.DAT column 7 = value (unpinned modifiers stall)
  * SBML time      -> pseudo-species TIME_ fed by 1 source==>TIME_
  * rate rules     -> USER production/consumption lines on the target (pseudo-species for parameters)
  * time events    -> Constant File profiles: pinned piecewise profile for parameters/constant species,
                      '-SET' / '-ADD' profile for reacting species when the event times allow it
  * function definitions are inlined into the USER expressions
Anything else (state-triggered events, algebraic rules, piecewise, delay, ...) is flagged and the rest converted.
"""
import json, math, re, sys, os
from fractions import Fraction
import libsbml
import sympy as sp

# Kintecus build 2026-11-03 12:39: the reaction-equation field holds 897 characters (898 -> FATAL #24); the MODEL.DAT
# row itself may be longer (a 2,100-character comment runs). Builds up to 2026-10-30 22:51 limited the whole row to 897
# (reaction field 890, USER expression 840). KIN_FIELD_MAX overrides for newer builds.
REACTION_FIELD_MAX = int(os.environ.get("KIN_FIELD_MAX", 2153))
USER_MAX_LEN = REACTION_FIELD_MAX
MODEL_LINE_MAX = REACTION_FIELD_MAX + len('1\t0\t0\t') + 1
LINE_MAX = REACTION_FIELD_MAX   # reaction field of a USER line; comments go on a '#' line above
USER_SAFE = 840         # converter preference only (long USER lines evaluate correctly since 2026-10-30; KINTECUS_ISSUES 2); was 236 for builds before 2026-10-30, whose parsers mis-evaluated (FATAL #999 or silently wrong) USER expressions past
                        # ~248 characters when they contain '^' (fewer with many '^'); len + count('^') is kept <= this
FRAC_MIN = 1e-9         # non-integer coefficients below this go on their own line (a [A]^1e-18 order is meaningless)
MAX_PRODUCTS = 10       # Kintecus build 2026-12-08b: 10 product entries per line work, an 11th is misread (FATAL #87/#40)
MAX_REACTANTS = 3       # Kintecus V2027: a 4th reactant entry on one line gives FATAL #39
USER_MAX_VARS = 92     # Kintecus build 2026-10-30 22:51: 92 variables per USER line run; 93 -> "missing a variable list" error
NAME_MAX = 26          # Kintecus >= 2026-10-26 15:30: USER variable 'c'+name up to 27 characters (was 10 -> 9)
RESERVED = {"M", "S", "T", "P", "R", "NULL", "HV", "END", "E", "SOURCE", "SINK"}
# J. Ianni 2026-10-30: no NULL in reactions. Nothing consumed -> reactant "source", nothing produced -> product "sink";
# both are SPECIES.DAT entries pinned at 1.0 (column 7), so rate = k*[source]*... = k*... and sink never changes.
# SBML species called Source/Sink are renamed (Source1, Sink1) because these two names are taken.
SOURCE, SINK = "source", "sink"
# Kintecus builds before 2026-10-26 14:44 recognized function/constant names INSIDE USER variable names
# (pi, ln, exp, log, sin, cos, tan, atn, sqrt, abs, floor) - fixed in that build, so no renaming is needed:
BAD_SUB = ()
BAD_SUB_OLD_BUILDS = ("PI", "LN", "EXP", "LOG", "SIN", "COS", "TAN", "ATN", "SQRT", "ABS", "FLOOR")
NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")


class Unsupported(Exception):
    pass


# ----------------------------------------------------------------------------- math -> sympy
STEP_EPS = sp.Float("1e-300")
DIV_EPS = sp.Float(os.environ.get("DIV_EPS", "1e-30"))
DIV_MODE = os.environ.get("DIV_MODE", "split_signed")   # split_signed (2026-11-01) | eps: [A]+1e-30 (old) | abs
DIV_REL = float(os.environ.get("DIV_REL", "1e-10"))
SIGNED_NONPROP = os.environ.get("SIGNED_NONPROP", "0") == "1"   # non-proportional terms: signed source lines
ARULE_SWITCH = os.environ.get("ARULE_SWITCH", "1") == "1"   # time conditions in assignment rules -> switch species
PROF_MAX = 20001       # Kintecus V2027 (2026-10-30 22:51) reads at most 20,002 values from a profile file (FATAL #94)
PROFILE_FORMAT = os.environ.get("KIN_PROFILE_FORMAT", "pairs")   # "pairs": Time/value pairs (needs build 2026-11-05+);
                                                                  # "spacing": negative spacing + one value per step
PAIR_MAX = 1000        # pairs per Constant File (dimension 1052; largest file in the collection: 7 pairs)
SPLIT_LONG = os.environ.get("KIN_SPLIT", "1") == "1"   # rate too long for one line -> several lines
UNROLL = os.environ.get("KIN_UNROLL", "1") == "1"   # time-determined events -> time events
# state-triggered events -> a Lua script called by Kintecus between steps (-LUA:EVENTS.LUA:<spacing>, Kintecus
# Lua build of 2026-11-29c or later). Off by default; when on, ALL events of such a model go to the script.
LUA_EVENTS = os.environ.get("KIN_LUA_EVENTS", "0") in ("1", "all")
LUA_ALL = os.environ.get("KIN_LUA_EVENTS", "0") == "all"      # every model with events: all events to Lua
LUA_FILE, LUA_M, LUA_MAX_ROWS, LUA_EV = "EVENTS.LUA", 20, 200000, False   # Lua calls per output interval, row limit
# rate laws too long for a Kintecus line (or with more than USER_MAX_VARS variables) -> model line 'A+S[LUA;n]==>B'
# whose rate constant the Lua script returns at each derivative evaluation (step(K, 2, n); Kintecus build 2026-12-08b
# or later). Used only when the line cannot be written as S[USER] even with short names. Script: EVENTS.LUA when the
# model also has Lua events, otherwise RATES.LUA (run with -LUA:RATES.LUA:EV).
LUA_RATES = os.environ.get("KIN_LUA_RATES", "0") == "1"
# models with nothing else to convert whose outputs are explicit formulas of time (assignment rules y = f(t) with
# constants only, e.g. fitted aggregation curves): y becomes a state with dy/dt = f'(t) (sympy derivative) and
# y(0) = f(0). Used only when no reaction or rate rule could be converted otherwise.
TIME_RULES = os.environ.get("KIN_TIME_RULES", "1") == "1"
LUA_RATE_FILE = "RATES.LUA"
# SBML delay(e, tau) (constant tau) -> the rate is an S[LUA;n] line; the Lua script keeps the solution at Kintecus's
# accepted steps (step(K, 5, 0); step(K, 1, 0) in spacing mode) and returns e at t - tau by cubic interpolation of
# that history (the initial state before t = 0). 2026-12-10; needs LUA_RATES (Kintecus build 2026-12-08b or later).
LUA_DELAY = os.environ.get("KIN_LUA_DELAY", "0") == "1"


class DLY(sp.Function):
    """delay(e, tau): opaque for sympy; printed only in Lua (D(function(t, C) return e end, t - tau, t, C))."""
    nargs = 2
PAIR_FILES_MAX = 95    # pair files per model (J. Ianni 11-05: TSX1(95,1052), TSY1(95,1052))
FRAC_MAX = 4.0          # non-integer reactant coefficients up to this are written as Kintecus coefficients (rate ~ [A]^n)


class KSTEP(sp.Function):
    """Heaviside step H(z): 1 for z>0, 0 for z<0. Kept as ONE opaque factor while rates are cancelled, expanded and
    split into lines, and written only when printed, as (z/(abs(z)+1e-300)+1)/2 (Kintecus USER has no
    conditionals). Before 2026-11-07 the abs() form itself went through sympy: cancel/expand_mul multiplied it into
    the rest of the rate, e.g. max(x,0) = x*H(x) became x^2/(2|x|) + x/2 expanded into terms ~1/|x| that cancel only
    in exact arithmetic - each of those terms on its own Kintecus line. Near the switch point (x -> 0) the lines are
    huge and of opposite sign: the integrator crawls (0474, 0603-0606, 0610, 0589, ...)."""
    nargs = 1

    @classmethod
    def eval(cls, z):
        if z.is_Number:
            return sp.Integer(1) if z > 0 else sp.Integer(0)

    def fdiff(self, argindex=1):
        return sp.Integer(0)

    def _eval_evalf(self, prec):
        return ((self.args[0] / (sp.Abs(self.args[0]) + STEP_EPS) + 1) / 2).evalf(prec)


class KPOS(sp.Function):
    """max(z, 0) = (z+abs(z))/2, opaque like KSTEP (piecewise(z, z>0, 0) and its multiples)."""
    nargs = 1

    @classmethod
    def eval(cls, z):
        if z.is_Number:
            return z if z > 0 else sp.Integer(0)

    def fdiff(self, argindex=1):
        return KSTEP(self.args[0])

    def _eval_evalf(self, prec):
        return ((self.args[0] + sp.Abs(self.args[0])) / 2).evalf(prec)


class KEXP(sp.Function):
    """exp(x) kept whole. sympy's own exp pulls Float terms out of its argument when it is built: exp(3800.0 - 4*t)
    becomes 2.08e+1650*exp(-4*t), a constant beyond double range (written 1e308) times exp(-4*t); in Kintecus
    1e308*exp(-4*t)*[A] overflows to inf and the rate to NaN (0554: sigmoid stimulus 1/(1+exp(-sr*(t - t0))))."""
    nargs = 1

    @classmethod
    def eval(cls, x):
        if x.is_Number:
            return sp.exp(x)

    def fdiff(self, argindex=1):
        return self

    def _eval_evalf(self, prec):
        return sp.exp(self.args[0]).evalf(prec)


ATOMIC_STEP = os.environ.get("KIN_ATOMIC_STEP", "1") == "1"
WHOLE_EXP = os.environ.get("KIN_WHOLE_EXP", "1") == "1"
MERGE_OPPOSITE = os.environ.get("KIN_MERGE_OPPOSITE", "1") == "1"
TIME_SWITCH = os.environ.get("KIN_TIME_SWITCH", "1") == "1"   # time-only conditions -> switch species
PRINT_NEG_FIX = os.environ.get("KIN_PRINT_NEG_FIX", "1") == "1"   # parenthesize -1*(sum) (wrong as -1*a+b before 11-07)
NATIVE_TIME = os.environ.get("KIN_NATIVE_TIME", "1") == "1"   # USER reads Kintecus TIME (needs the 2026-11-23e build); 0 = TIME_ pseudo-species for older builds
KEEP_ROOT = os.environ.get("KIN_KEEP_ROOT", "0") == "1"   # variant flag +keeproot (2026-12-14): square roots kept whole
                                                            # while rates are cancelled/expanded (0056 Goldbeter-Koshland)


def _is_root(e):
    return isinstance(e, sp.Pow) and e.exp.is_Number and not e.exp.is_Integer and e.base.is_Add


def hide_roots(u):
    """With KEEP_ROOT: replace each x^(p/q) of a sum x by a placeholder symbol, so that sp.cancel and sp.expand_mul
    treat it as one factor. Without it they also multiply out the radicand: the Goldbeter-Koshland
    root((Vi - Va + Ja*Vi + Ji*Va)^2 - 4*(Vi - Va)*Ji*Va), never negative as written, became a polynomial in the
    species whose rounding goes below 0 near a switch (sqrt -> NaN; 0056 at t = 4.45). Returns (expr, restore)."""
    if not KEEP_ROOT:
        return u, (lambda c: c)
    back = {}
    def _h(e):
        d = sp.Dummy(); back[d] = e
        return d
    try:
        u2 = u.replace(_is_root, _h)
    except Exception:
        return u, (lambda c: c)
    def restore(c):
        for _ in range(10):
            if not (c.free_symbols & set(back)):
                break
            c = c.xreplace(back)
        return c
    return u2, restore
TSWITCH_MAX = 60   # see Converter._merge_opposite


def step(z):
    """Heaviside step: 1 for z>0, 0 for z<0 (see KSTEP)."""
    if z.is_Number:
        return sp.Integer(1) if z > 0 else sp.Integer(0)
    if ATOMIC_STEP:
        return KSTEP(z)
    return (z / (sp.Abs(z) + STEP_EPS) + 1) / 2


def _times_step(v, c):
    """v * c for a piecewise branch value v and condition c; when c = H(z) and v = a*z (a constant: v vanishes where
    the condition switches, e.g. max(x,0) or a turgor-pressure law), the product is written a*max(z,0)."""
    if ATOMIC_STEP and isinstance(c, KSTEP) and not v.is_Number:
        z = c.args[0]
        try:
            if sp.count_ops(v) < 60:
                a = sp.cancel(v / z)
                if a.is_number:
                    return a * KPOS(z)
        except Exception:
            pass
    return v * c


def _not_step(c):
    """1 - c, written H(-z) when c = H(z) (equal except at z = 0) so it stays one factor."""
    return KSTEP(-c.args[0]) if ATOMIC_STEP and isinstance(c, KSTEP) else 1 - c


def _more_functions(t, k):
    """MathML functions Kintecus has no function for, written with the ones it has (sec x = 1/cos x, arcsinh x =
    ln(x + sqrt(x^2 + 1)), max(a, b) = (a + b + |a - b|)/2, ...). None: not one of these."""
    T = libsbml
    g = lambda name: getattr(T, name, -99)
    x = k[0] if k else None
    asinh = lambda z: sp.log(z + sp.sqrt(z ** 2 + 1))
    acosh = lambda z: sp.log(z + sp.sqrt(z ** 2 - 1))
    atanh = lambda z: sp.log((1 + z) / (1 - z)) / 2
    one = {g("AST_FUNCTION_SEC"): lambda: 1 / sp.cos(x), g("AST_FUNCTION_CSC"): lambda: 1 / sp.sin(x),
           g("AST_FUNCTION_COT"): lambda: sp.cos(x) / sp.sin(x), g("AST_FUNCTION_SECH"): lambda: 1 / sp.cosh(x),
           g("AST_FUNCTION_CSCH"): lambda: 1 / sp.sinh(x), g("AST_FUNCTION_COTH"): lambda: 1 / sp.tanh(x),
           g("AST_FUNCTION_ARCSEC"): lambda: sp.acos(1 / x), g("AST_FUNCTION_ARCCSC"): lambda: sp.asin(1 / x),
           g("AST_FUNCTION_ARCCOT"): lambda: sp.atan(1 / x), g("AST_FUNCTION_ARCSINH"): lambda: asinh(x),
           g("AST_FUNCTION_ARCCOSH"): lambda: acosh(x), g("AST_FUNCTION_ARCTANH"): lambda: atanh(x),
           g("AST_FUNCTION_ARCSECH"): lambda: acosh(1 / x), g("AST_FUNCTION_ARCCSCH"): lambda: asinh(1 / x),
           g("AST_FUNCTION_ARCCOTH"): lambda: atanh(1 / x)}
    if t in one:
        return one[t]()
    if t in (g("AST_FUNCTION_MAX"), g("AST_FUNCTION_MIN")) and k:
        sg = 1 if t == g("AST_FUNCTION_MAX") else -1
        out = k[0]
        for y in k[1:]:
            out = (out + y + sg * sp.Abs(out - y)) / 2
        return out
    if t in (g("AST_FUNCTION_QUOTIENT"), g("AST_FUNCTION_REM")) and len(k) == 2 and all(y.is_number for y in k):
        q = sp.Integer(int(float(k[0]) / float(k[1])))
        return q if t == g("AST_FUNCTION_QUOTIENT") else k[0] - k[1] * q
    if t == g("AST_LOGICAL_IMPLIES") and len(k) == 2:
        return 1 - k[0] + k[0] * k[1]
    if t == g("AST_FUNCTION_FACTORIAL") and x.is_number and float(x) == int(float(x)) and float(x) >= 0:
        return sp.Float(math.factorial(int(float(x))), 17)
    return None


class MathConv:
    used_step = False

    def __init__(self, resolve, switch=None):
        self.resolve = resolve          # name -> sympy expr (raises Unsupported)
        self.switch = switch            # (t0, up) -> sympy symbol of a 0/1 pinned profile species

    def __call__(self, ast):
        if ast is None:
            raise Unsupported("missing math")
        return self.conv(ast)

    def conv(self, n):
        t = n.getType()
        T = libsbml
        lazy = (T.AST_FUNCTION_PIECEWISE, T.AST_RELATIONAL_GT, T.AST_RELATIONAL_GEQ, T.AST_RELATIONAL_LT,
                T.AST_RELATIONAL_LEQ, T.AST_RELATIONAL_EQ, T.AST_RELATIONAL_NEQ, T.AST_LOGICAL_AND,
                T.AST_LOGICAL_OR, T.AST_LOGICAL_NOT, T.AST_LOGICAL_XOR)
        k = None if t in lazy else [self.conv(n.getChild(i)) for i in range(n.getNumChildren())]
        T = libsbml
        if t == T.AST_PLUS:
            return sp.Add(*k) if k else sp.Integer(0)
        if t == T.AST_MINUS:
            return -k[0] if len(k) == 1 else k[0] - k[1]
        if t == T.AST_TIMES:
            return sp.Mul(*k) if k else sp.Integer(1)
        if t == T.AST_DIVIDE:
            if k[1].is_Number and k[1].is_zero:          # x/0 as in IEEE arithmetic (libRoadRunner): +-inf, 0/0 = nan;
                if k[0].is_Number:                    # sympy then simplifies 1/(1+inf) to 0 as the SBML evaluates
                    return sp.nan if k[0] == 0 else (sp.oo if k[0] > 0 else -sp.oo)
                return sp.zoo * k[0]
            return k[0] / k[1]
        if t in (T.AST_POWER, T.AST_FUNCTION_POWER):
            return k[0] ** k[1]
        if t == T.AST_INTEGER:
            return sp.Integer(n.getInteger())
        if t in (T.AST_REAL, T.AST_REAL_E):
            v = n.getReal()
            if math.isinf(v) or math.isnan(v):
                raise Unsupported("inf/nan literal")
            return sp.Float(v, 17)
        if t == T.AST_RATIONAL:
            return sp.Rational(n.getNumerator(), n.getDenominator())
        if t == T.AST_NAME:
            return self.resolve(n.getName())
        if t == T.AST_NAME_TIME:
            return self.resolve("__time__")
        if t == T.AST_NAME_AVOGADRO:
            return sp.Float(6.02214076e23, 17)
        if t == T.AST_CONSTANT_E:
            return sp.E
        if t == T.AST_CONSTANT_PI:
            return sp.pi
        if t == T.AST_FUNCTION_EXP:
            return KEXP(k[0]) if WHOLE_EXP else sp.exp(k[0])
        if t == T.AST_FUNCTION_LN:
            return sp.log(k[0])
        if t == T.AST_FUNCTION_LOG:
            return sp.log(k[1], k[0]) if len(k) == 2 else sp.log(k[0], 10)
        if t == T.AST_FUNCTION_ROOT:
            arg = k[-1]
            if (len(k) == 1 or (k[0].is_Number and float(k[0]) == 2.0)) and arg.is_Pow and arg.exp.is_Number \
                    and float(arg.exp) == 2.0:
                return sp.Abs(arg.base)         # sqrt(x^2) = |x|: sympy may otherwise fold it to x (0246 I_Na_abs)
            return k[1] ** (1 / k[0]) if len(k) == 2 else sp.sqrt(k[0])
        if t == T.AST_FUNCTION_ABS:
            return sp.Abs(k[0])
        fn = {T.AST_FUNCTION_SIN: sp.sin, T.AST_FUNCTION_COS: sp.cos, T.AST_FUNCTION_TAN: sp.tan,
              T.AST_FUNCTION_ARCSIN: sp.asin, T.AST_FUNCTION_ARCCOS: sp.acos, T.AST_FUNCTION_ARCTAN: sp.atan,
              T.AST_FUNCTION_SINH: sp.sinh, T.AST_FUNCTION_COSH: sp.cosh, T.AST_FUNCTION_TANH: sp.tanh,
              T.AST_FUNCTION_FLOOR: sp.floor}
        if t in fn:
            return fn[t](k[0])
        if t == T.AST_FUNCTION_CEILING:
            return sp.ceiling(k[0])
        x = _more_functions(t, k)               # 2026-12-27: the rest of the MathML functions SBML allows
        if x is not None:
            return x
        if t == T.AST_LAMBDA:
            raise Unsupported("lambda")
        if t == T.AST_FUNCTION_PIECEWISE:
            kids = [n.getChild(i) for i in range(n.getNumChildren())]
            pairs = [(kids[i], kids[i + 1]) for i in range(0, len(kids) - 1, 2)]
            other = self.conv(kids[-1]) if len(kids) % 2 == 1 else sp.Integer(0)
            out = other
            for val, cond in reversed(pairs):
                c = self.conv(cond)
                out = _times_step(self.conv(val), c) + (_times_step(out, _not_step(c)) if out != 0 else 0)
            self.used_step = True
            return out
        rel = {T.AST_RELATIONAL_GT: 1, T.AST_RELATIONAL_GEQ: 1, T.AST_RELATIONAL_LT: -1, T.AST_RELATIONAL_LEQ: -1}
        if t in rel:
            kids = [self.conv(n.getChild(i)) for i in range(n.getNumChildren())]
            tsym = sp.Symbol("cTIME_")
            if len(kids) == 2 and self.switch is not None and (
                    (kids[0] == tsym and kids[1].is_Number) or (kids[1] == tsym and kids[0].is_Number)):
                t0 = float(kids[1] if kids[0] == tsym else kids[0])
                up = (rel[t] > 0) == (kids[0] == tsym)        # time > t0  -> 0 before, 1 after
                return self.switch(t0, up)
            out = sp.Integer(1)
            conv_ = getattr(self.switch, "__self__", None)
            for a, b in zip(kids, kids[1:]):
                g = rel[t] * (a - b)
                sw = conv_.tswitch(g, "ge" if t in (T.AST_RELATIONAL_GEQ, T.AST_RELATIONAL_LEQ) else "gt") \
                    if conv_ is not None and TIME_SWITCH else None
                if sw is not None:
                    out *= sw
                    continue
                out *= step(g)
                self.used_step = True
            return out
        if t in (T.AST_RELATIONAL_EQ, T.AST_RELATIONAL_NEQ):
            a, b = self.conv(n.getChild(0)), self.conv(n.getChild(1))
            conv_ = getattr(self.switch, "__self__", None)
            sw = conv_.tswitch(a - b, "eq" if t == T.AST_RELATIONAL_EQ else "ne") \
                if conv_ is not None and TIME_SWITCH else None
            if sw is not None:
                return sw
            # a != b as 0/1: H(|a-b|) is 1/2 at a = b (H(0) = 1/2), so 2*H(|a-b|) - 1 = |a-b|/(|a-b|+eps): exactly
            # 0 when equal, 1 otherwise (before 2026-12-10: H(|a-b|), which made a == b worth 1/2; BIOMD0000000301)
            d = a - b
            ne = (sp.Integer(0) if d == 0 else sp.Integer(1)) if d.is_Number else 2 * step(sp.Abs(d)) - 1
            self.used_step = True
            return ne if t == T.AST_RELATIONAL_NEQ else 1 - ne
        if t == T.AST_LOGICAL_AND:
            return sp.Mul(*[self.conv(n.getChild(i)) for i in range(n.getNumChildren())])
        if t == T.AST_LOGICAL_OR:
            out = sp.Integer(0)
            for i in range(n.getNumChildren()):
                c = self.conv(n.getChild(i)); out = out + c - out * c
            return out
        if t == T.AST_LOGICAL_NOT:
            return 1 - self.conv(n.getChild(0))
        if t == T.AST_LOGICAL_XOR:              # n-ary: true when an odd number of arguments is true (2026-12-14;
            out = sp.Integer(0)                  # before: only the first two arguments - SBML Test Suite 00201)
            for i in range(n.getNumChildren()):
                c = self.conv(n.getChild(i)); out = out + c - 2 * out * c
            return out
        if t == T.AST_CONSTANT_TRUE:
            return sp.Integer(1)
        if t == T.AST_CONSTANT_FALSE:
            return sp.Integer(0)
        if t == T.AST_FUNCTION_DELAY:
            if not LUA_DELAY:
                raise Unsupported("delay")
            e, tau = self.conv(n.getChild(0)), self.conv(n.getChild(1))
            if not tau.is_number:
                raise Unsupported("state-dependent delay")
            if float(tau) <= 0:
                return e
            return DLY(e, sp.Float(float(tau), 17))
        if t == T.AST_FUNCTION:
            raise Unsupported(f"function '{n.getName()}' not inlined")
        raise Unsupported(f"MathML node '{n.getName() or t}'")


# ----------------------------------------------------------------------------- printing for Kintecus USER
def num(v, digits=17):
    v = float(v)
    if not math.isfinite(v):
        raise Unsupported("non-finite number")
    if v == int(v) and abs(v) < 1e15:
        return str(int(v))
    # default: exact round-trip (shortest repr) - rounding can put a value exactly on a singularity
    # (e.g. 2.99999999999998 -> 3); shorter forms are used only for long USER expressions (see emit)
    out = repr(v) if digits >= 17 else f"{v:.{digits}g}"
    if "e" in out:
        m, e = out.split("e")
        out = f"{m}e{int(e)}"                # 1e-30, 1.5e16 (no '+', no leading zeros)
    return out


from sympy.printing.str import StrPrinter
from sympy.printing.precedence import precedence


OFFSET = sp.Function("OFFSET")     # OFFSET(cX_o, shift) = cX_o - shift; opaque so expansion never splits it


class KPrinter(StrPrinter):
    """Minimal-parenthesis printer in Kintecus USER syntax: ^ powers, (-1*x) negative exponents, log = ln, atn."""
    digits = 17
    nopow = False      # print powers without '^' (Kintecus V2027 mis-evaluates long USER expressions with '^')

    def _print_Float(self, e):
        v = float(e)
        if math.isinf(v) and e.is_finite:
            # finite but beyond double range (sympy keeps e.g. exp(3800) exactly): print the largest double, which
            # gives what Kintecus (IEEE double) computes - m/(1+exp(3800)) -> 0
            v = math.copysign(1e308, v)
        return num(v, self.digits)

    def _print_Integer(self, e):
        return str(int(e))

    def _print_Rational(self, e):
        return num(float(e), self.digits)

    def _print_Pow(self, e, rational=False):
        b, x = e.base, e.exp
        if x.is_Number and float(x) == 1.0:      # e.g. Pow(cB^12.5033, 1.0) left unsimplified by sympy
            # keep the base's parentheses: the caller placed this node as a power (tight binding), so a bare
            # sum here would lose them - (a)*(b-c)^1.0 must not print as a*b-c
            return self.parenthesize(b, precedence(e), strict=True)
        if x == sp.Rational(1, 2):
            return f"sqrt({self._print(b)})"
        if x.is_Number and x < 0:
            if x == -1:
                return f"1/{self.parenthesize(b, precedence(e))}"
            return f"1/{self._print(b ** (-x)) if (b ** (-x)).is_Symbol else '(' + self._print(b ** (-x)) + ')'}"
        if self.nopow:
            atom = lambda z: z.is_Symbol or (z.is_Number and z >= 0)
            if x.is_Integer and 1 < x <= 6:
                bs = self._print(b) if atom(b) else f"({self._print(b)})"
                return "(" + "*".join([bs] * int(x)) + ")"
            xs = self._print(x)
            xs = xs if atom(x) else f"({xs})"
            if b.is_Number and b > 0:
                return f"exp({num(math.log(float(b)), self.digits)}*{xs})"
            return f"exp({xs}*log({self._print(b)}))"
        bs = self.parenthesize(b, precedence(e), strict=True)
        if b.is_Pow and not bs.startswith("("):  # Kintecus cannot read a^b^c: write (a^b)^c
            bs = f"({bs})"
        xs = self._print(x)
        if not (x.is_Symbol or (x.is_Number and x > 0)):
            xs = f"({xs})"
        return f"{bs}^{xs}"

    def _print_Mul(self, e):
        c, rest = e.as_coeff_Mul()
        if c < 0:
            ne = -e
            inner = self._print(ne)
            if ne.is_Add and PRINT_NEG_FIX:      # Mul(-1, a+b) left unevaluated: -1*(a+b), not -1*a+b
                inner = f"({inner})"
            return f"(-1*{inner})"
        return super()._print_Mul(e)

    def _print_Add(self, e, order=None):
        parts = []
        for i, a in enumerate(e.as_ordered_terms()):
            c, _ = a.as_coeff_Mul()
            t = self._print(-a) if c < 0 else self._print(a)
            parts.append(("-" if c < 0 else ("+" if i else "")) + t)
        return "".join(parts)

    def _print_Function(self, e):
        if e.func.__name__ == "OFFSET":          # shifted state: (c<state> - shift), kept as one factor
            return f"({self._print(e.args[0])}-{self._print(e.args[1])})"
        if e.func.__name__ == "KEXP":
            return f"exp({self._print(e.args[0])})"
        if e.func.__name__ == "KSTEP":           # H(z) = (z/(abs(z)+1e-300)+1)/2, one parenthesized factor
            z = e.args[0]
            return "(" + self._print((z / (sp.Abs(z) + STEP_EPS) + 1) / 2) + ")"
        if e.func.__name__ == "KPOS":            # max(z,0) = (z+abs(z))/2
            z = e.args[0]
            return "(" + self._print((z + sp.Abs(z)) / 2) + ")"
        fmap = {"exp": "exp", "log": "log", "sin": "sin", "cos": "cos", "tan": "tan", "asin": "asin",
                "acos": "acos", "atan": "atn", "sinh": "sinh", "cosh": "cosh", "tanh": "tanh", "Abs": "abs",
                "floor": "floor"}
        nm = type(e).__name__
        if nm == "log" and len(e.args) == 2:
            return f"log({self._print(e.args[0])})/log({self._print(e.args[1])})"
        if nm == "ceiling":
            return f"(-1*floor(-1*{self._print(e.args[0])}))"
        if nm not in fmap:
            raise Unsupported(f"function {nm} not available in Kintecus USER")
        return f"{fmap[nm]}({self._print(e.args[0])})"

    _print_exp = _print_log = _print_Abs = _print_floor = _print_ceiling = _print_Function

    def _print_Exp1(self, e):
        return "exp(1)"

    def _print_Pi(self, e):
        return repr(math.pi)

    def emptyPrinter(self, e):
        raise Unsupported(f"cannot print {type(e).__name__}")


def ulen(body):
    return len(body) + body.count("^")


def unfold_recip(e):
    """g^p*(1/g + a)^p -> (1 + g*a)^p, bottom-up (2026-12-11). Inlined rules leave products like C*(1/C + 0.16),
    1/(C*(1/C + 0.16)) or 1/(B^2*(1/B^2 + 1)), which are 0*inf = NaN when the species is 0 (0246 VIP_accumulation
    at t = 0). The rewritten form is the same function without the 0*inf."""
    if not isinstance(e, sp.Basic) or e.is_Atom:
        return e
    args = [unfold_recip(a) for a in e.args]
    if args != list(e.args):
        e = e.func(*args)
    if not e.is_Mul:
        return e
    fs = [f.as_base_exp() for f in e.args]
    changed = True
    while changed:
        changed = False
        for i, (A, pa) in enumerate(fs):
            if not A.is_Add or not pa.is_Number:
                continue
            for j, (b, pb) in enumerate(fs):
                if j == i or b.is_Number or not pb.is_Number:
                    continue
                g = b ** (pb / pa)
                if any((t * g).is_Number for t in A.args):
                    fs = [f for k, f in enumerate(fs) if k not in (i, j)] + [(sp.Add(*[t * g for t in A.args]), pa)]
                    changed = True
                    break
            if changed:
                break
    return sp.Mul(*[b ** x for b, x in fs])


class LuaPrinter(KPrinter):
    """A rate constant in Lua for the S[LUA;n] lines: the USER printer's syntax (Lua has the same operators and ^), with
    concentrations as C[ix[k]] (k from ix, a dict kintecus name -> position in the script's NAMES list), time as t,
    and every number written as a float literal (Lua 5.4 integer arithmetic wraps around on overflow)."""

    def __init__(self, conv, ix=None):
        super().__init__()
        self.conv, self.ix = conv, ({} if ix is None else ix)
        self.digits, self.nopow = 17, False

    def _float(self, s):
        return s + ".0" if re.fullmatch(r"-?\d+", s) else s

    def _print_Float(self, e):
        return self._float(super()._print_Float(e))

    def _print_Integer(self, e):
        return self._float(str(int(e)))

    def _print_Rational(self, e):
        return self._float(num(float(e), self.digits))

    def _print_Function(self, e):
        if e.func.__name__ == "DLY":           # delay(e, tau): e on the stored solution at t - tau
            return (f"D(function(t, C) return {self._print(e.args[0])} end, t - {self._print(e.args[1])}, t, C)")
        return super()._print_Function(e)

    def _print_Symbol(self, e):
        if e.name == "cTIME_":
            return "t"
        nm = e.name[1:]
        if not e.name.startswith("c") or not nm:          # Kintecus species (switch species SWn included;
            raise Unsupported(f"Lua rate: unknown variable {e.name}")   # the script's init checks each name)
        return f"C[ix[{self.ix.setdefault(nm, len(self.ix) + 1)}]]"

    def doprint(self, e):
        e = unfold_recip(e)
        s = super().doprint(e)
        if "**" in s or "Piecewise" in s or re.search(r"(?<![A-Za-z0-9_])(zoo|nan|NaN|inf|oo)(?![A-Za-z0-9_])", s):
            raise Unsupported("expression contains constructs the Lua rate printer cannot write")
        return s.replace("--", "- -")       # never a Lua comment


def lua_wrap(expr, width=160, indent="    "):
    """Split a long Lua expression over lines after '+', '*', '/', ',' or '(' (always between tokens; numbers are
    printed without '+'); every line is indented, so none starts with '-' (Excel O_ sheets)."""
    out, cur = [], ""
    for ch in expr:
        cur += ch
        if len(cur) >= width and ch in "+*/,(":
            out.append(indent + cur); cur = ""
    if cur:
        out.append(indent + cur)
    return out


def kprint(e, digits=17, nopow=False):
    pr = KPrinter(); pr.digits = digits; pr.nopow = nopow
    s = pr.doprint(e)
    if "**" in s or "Piecewise" in s or re.search(r"(?<![A-Za-z0-9_])(zoo|nan|NaN|inf|oo)(?![A-Za-z0-9_])", s):
        raise Unsupported("expression contains constructs Kintecus USER cannot evaluate")
    return s


# ----------------------------------------------------------------------------- the converter
# ---------------------------------------------------------------------------- time-determined events
RELEASED = False          # set by sbml2kintpack.py for a BioModels entry with release settings (verified as it is)


def _jumps(y, t_end, n=4001):
    """True if y(t) jumps between 0 and t_end: a step between neighboring points that does not shrink when the points
    get closer (2026-12-27; SBML Test Suite 00936)."""
    T = sp.Symbol("cTIME_")
    if not (y.has(sp.Abs) or y.has(KSTEP) or y.has(KPOS)):
        return False
    try:
        g = sp.lambdify(T, y.replace(KSTEP, lambda z: (sp.sign(z) + 1) / 2).replace(
            KPOS, lambda z: (z + sp.Abs(z)) / 2), "math")
        f = lambda t: float(complex(g(t)).real)
        ts = [t_end * (i + 0.137) / n for i in range(n)]
        v = [f(t) for t in ts]
        size = max(max(v) - min(v), 1e-300)
        for i in sorted(range(n - 1), key=lambda i: -abs(v[i + 1] - v[i]))[:6]:
            a, b, va, vb = ts[i], ts[i + 1], v[i], v[i + 1]
            for _ in range(30):
                m = (a + b) / 2; vm = f(m)
                if abs(vm - va) > abs(vb - vm):
                    b, vb = m, vm
                else:
                    a, va = m, vm
            if abs(vb - va) > 1e-6 * size:
                return True
    except Exception:
        return False
    return False


class _TD(Exception):
    pass


def _feq(a, b):
    return abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b))


def safe_cancel(u):
    """sp.cancel (removes common factors, e.g. a reactant concentration a rate is divided by) - but cancel writes
    the result as expanded polynomial / expanded polynomial, which turns factored rate laws such as
    (1+a/Ka)(1+b/Kb)... into thousands of characters. When the cancelled form would not fit on a Kintecus line,
    the expression is kept as written."""
    # exp(...) is kept whole: cancel writes exp(3800 - 4t) as exp(3800)*exp(-4t), and exp(3800) is beyond double
    # range (printed 1e308): 1e308*exp(-4t)*[A] overflows to inf and the rate to NaN (0554 sigmoid switches)
    cache, back = {}, {}
    def _hide(e):
        if e not in cache:
            d = sp.Dummy(); cache[e] = d; back[d] = e
        return cache[e]
    try:
        u2 = u.replace(lambda e: isinstance(e, sp.exp), _hide) if WHOLE_EXP else u
    except Exception:
        u2, back = u, {}
    u2, _unroot = hide_roots(u2)
    c = _unroot(sp.cancel(u2))
    for _ in range(10):
        if not back or not (c.free_symbols & set(back)):
            break
        c = c.xreplace(back)
    if back:
        try:
            c = c.replace(lambda e: e.is_Mul and sum(isinstance(f, sp.exp) for f in e.args) > 1,
                          lambda e: sp.powsimp(e, combine="exp"))       # exp(a)*exp(-a) -> 1
        except Exception:
            pass
    if len(str(c)) > USER_MAX_LEN and len(str(c)) > 2 * len(str(u)):
        return u                 # keep the SBML's own (factored) form; sp.factor can run for hours on these
    return c


def split_rate(e):
    """terms whose sum is e: the terms of a sum, or of the largest sum inside a product (the other factors
    multiplied into every term); [e] when e is not a sum."""
    if e.is_Add:
        out = []
        for t in e.args:
            sub = split_rate(t) if not t.is_Add else list(t.args)
            out.extend(sub)
        return out
    if e.is_Mul:
        adds = [f for f in e.args if f.is_Add]
        if adds:
            big = max(adds, key=lambda f: len(str(f)))
            rest = sp.Mul(*[f for f in e.args if f is not big], evaluate=False)
            out = []
            for t in big.args:
                out.extend(split_rate(sp.Mul(rest, t, evaluate=False)) if t.is_Mul or t.is_Add else [sp.Mul(rest, t, evaluate=False)])
            return out
    return [e]


class EventUnroller:
    """Exact discrete simulation of events whose triggers depend only on time, constants and variables changed
    only by these events (time windows, periodic doses written with % or floor, self-resetting clocks, time == c).
    Between firings every trigger is piecewise-affine in time, so its changes are found exactly: breakpoints of
    floor / ceil / % with affine arguments, then the root of each relation inside each affine segment."""
    T = libsbml

    def __init__(self, m, init, t_end, dynamic):
        self.m, self.t_end = m, float(t_end)
        self.events = list(m.getListOfEvents())
        self.consts = {}
        for coll in (m.getListOfParameters(), m.getListOfCompartments(), m.getListOfSpecies()):
            for x in coll:
                v = init.get(x.getId())
                if v is None:
                    v = x.getValue() if hasattr(x, "getValue") and x.isSetValue() else \
                        x.getSize() if hasattr(x, "getSize") and x.isSetSize() else \
                        x.getInitialConcentration() if hasattr(x, "isSetInitialConcentration") and x.isSetInitialConcentration() else \
                        x.getInitialAmount() if hasattr(x, "isSetInitialAmount") and x.isSetInitialAmount() else None
                if v is not None:
                    self.consts[x.getId()] = float(v)
        targets = {a.getVariable() for e in self.events for a in e.getListOfEventAssignments()}
        self.P = {v for v in targets if v not in dynamic}          # discrete variables (changed only by events)
        self.dynamic = dynamic
        for e in self.events:
            if e.isSetDelay():
                raise _TD("event with delay")
            if not e.isSetTrigger() or e.getTrigger().getMath() is None:
                raise _TD("event without trigger")
            for s in self.symbols(e.getTrigger().getMath()):
                if s != "<time>" and s not in self.P and (s in dynamic or s not in self.consts):
                    raise _TD(f"trigger uses '{s}', which changes continuously")

    def symbols(self, ast, out=None):
        out = set() if out is None else out
        if ast is None:
            return out
        if ast.getType() == self.T.AST_NAME:
            out.add(ast.getName())
        elif ast.getType() == self.T.AST_NAME_TIME:
            out.add("<time>")
        for i in range(ast.getNumChildren()):
            self.symbols(ast.getChild(i), out)
        return out

    # evaluation ------------------------------------------------------------------------
    def ev(self, a, t, P):
        T, ty = self.T, a.getType()
        ch = [a.getChild(i) for i in range(a.getNumChildren())]
        E = lambda x: self.ev(x, t, P)
        if ty == T.AST_NAME_TIME:
            return t
        if ty == T.AST_NAME:
            n = a.getName()
            if n in P:
                return P[n]
            if n in self.consts:
                return self.consts[n]
            raise _TD(f"unknown symbol '{n}'")
        if ty in (T.AST_INTEGER, T.AST_REAL, T.AST_REAL_E, T.AST_RATIONAL):
            return float(a.getValue())
        if ty == T.AST_CONSTANT_TRUE: return True
        if ty == T.AST_CONSTANT_FALSE: return False
        if ty == T.AST_CONSTANT_PI: return math.pi
        if ty == T.AST_CONSTANT_E: return math.e
        if ty == T.AST_PLUS: return sum(E(c) for c in ch)
        if ty == T.AST_MINUS: return -E(ch[0]) if len(ch) == 1 else E(ch[0]) - E(ch[1])
        if ty == T.AST_TIMES:
            v = 1.0
            for c in ch: v *= E(c)
            return v
        if ty == T.AST_DIVIDE: return E(ch[0]) / E(ch[1])
        if ty in (T.AST_POWER, T.AST_FUNCTION_POWER): return E(ch[0]) ** E(ch[1])
        if ty == T.AST_FUNCTION_FLOOR: return math.floor(E(ch[0]) + 1e-12 * max(1.0, abs(E(ch[0]))))
        if ty == T.AST_FUNCTION_CEILING: return math.ceil(E(ch[0]) - 1e-12 * max(1.0, abs(E(ch[0]))))
        if ty == T.AST_FUNCTION_ABS: return abs(E(ch[0]))
        if ty == T.AST_FUNCTION_EXP: return math.exp(E(ch[0]))
        if ty == T.AST_FUNCTION_LN: return math.log(E(ch[0]))
        if ty == getattr(T, "AST_FUNCTION_REM", -1):
            x, y = E(ch[0]), E(ch[1]); r = math.fmod(x, y)
            return 0.0 if _feq(r, 0) or _feq(abs(r), abs(y)) else r
        if ty == getattr(T, "AST_FUNCTION_QUOTIENT", -1):
            return float(math.trunc(E(ch[0]) / E(ch[1]) + 1e-12))
        if ty == T.AST_LOGICAL_AND: return all(E(c) for c in ch)
        if ty == T.AST_LOGICAL_OR: return any(E(c) for c in ch)
        if ty == T.AST_LOGICAL_NOT: return not E(ch[0])
        if ty == T.AST_LOGICAL_XOR: return sum(bool(E(c)) for c in ch) % 2 == 1
        if ty in (T.AST_RELATIONAL_EQ, T.AST_RELATIONAL_NEQ, T.AST_RELATIONAL_LT, T.AST_RELATIONAL_LEQ,
                  T.AST_RELATIONAL_GT, T.AST_RELATIONAL_GEQ):
            x, y = E(ch[0]), E(ch[1])
            eq = _feq(float(x), float(y))
            return {T.AST_RELATIONAL_EQ: eq, T.AST_RELATIONAL_NEQ: not eq, T.AST_RELATIONAL_LT: x < y and not eq,
                    T.AST_RELATIONAL_LEQ: x < y or eq, T.AST_RELATIONAL_GT: x > y and not eq,
                    T.AST_RELATIONAL_GEQ: x > y or eq}[ty]
        if ty == T.AST_FUNCTION_PIECEWISE:
            for i in range(0, len(ch) - 1, 2):
                if E(ch[i + 1]):
                    return E(ch[i])
            return E(ch[-1]) if len(ch) % 2 else float("nan")
        raise _TD(f"unsupported function in trigger ({libsbml.formulaToL3String(a)[:40]})")

    # critical times -------------------------------------------------------------------
    def affine(self, a, P):
        """(slope, intercept) if a is affine in time over [0, t_end], else None."""
        ts = [0.0, 0.37 * self.t_end, self.t_end]
        try:
            v = [float(self.ev(a, t, P)) for t in ts]
        except (ZeroDivisionError, ValueError, OverflowError):
            return None
        s = (v[2] - v[0]) / self.t_end
        if not _feq(v[1], v[0] + s * ts[1]):
            return None
        return s, v[0]

    def critical(self, P, lo):
        """sorted times in (lo, t_end] at which some trigger may change value."""
        T = self.T
        steps = (T.AST_FUNCTION_FLOOR, T.AST_FUNCTION_CEILING, getattr(T, "AST_FUNCTION_REM", -1),
                 getattr(T, "AST_FUNCTION_QUOTIENT", -1))
        rel = (T.AST_RELATIONAL_EQ, T.AST_RELATIONAL_NEQ, T.AST_RELATIONAL_LT, T.AST_RELATIONAL_LEQ,
               T.AST_RELATIONAL_GT, T.AST_RELATIONAL_GEQ)
        brk, rels = set(), []

        def walk(a):
            ty = a.getType()
            if ty in steps:
                arg = a.getChild(0) if ty in (T.AST_FUNCTION_FLOOR, T.AST_FUNCTION_CEILING) else None
                if arg is None:                                 # x % y, quotient(x, y): breaks where x/y is integer
                    num, den = self.affine(a.getChild(0), P), self.affine(a.getChild(1), P)
                    if num is None or den is None or den[0] != 0 or den[1] == 0:
                        raise _TD("% or quotient with a non-affine argument")
                    s, b = num[0] / den[1], num[1] / den[1]
                else:
                    af = self.affine(arg, P)
                    if af is None:
                        raise _TD("floor/ceiling with a non-affine argument")
                    s, b = af
                if s != 0:
                    k0, k1 = sorted(((s * lo + b), (s * self.t_end + b)))
                    n = math.floor(k1) - math.ceil(k0) + 1
                    if n > 200000:
                        raise _TD("too many breakpoints")
                    for k in range(math.ceil(k0), math.floor(k1) + 1):
                        brk.add((k - b) / s)
            if ty in rel:
                rels.append(a)
            for i in range(a.getNumChildren()):
                walk(a.getChild(i))
        for e in self.events:
            walk(e.getTrigger().getMath())
        pts = sorted({lo, self.t_end} | {x for x in brk if lo < x < self.t_end})
        roots = set()
        for x0, x1 in zip(pts, pts[1:]):                       # inside a segment each relation is affine in time
            if x1 - x0 <= 1e-12 * max(1.0, self.t_end):
                continue
            ta, tb = x0 + 0.25 * (x1 - x0), x0 + 0.75 * (x1 - x0)
            for r in rels:
                try:
                    ga = float(self.ev(r.getChild(0), ta, P)) - float(self.ev(r.getChild(1), ta, P))
                    gb = float(self.ev(r.getChild(0), tb, P)) - float(self.ev(r.getChild(1), tb, P))
                except (ZeroDivisionError, ValueError, OverflowError, TypeError):
                    continue
                if ga != gb:
                    tr = ta - ga * (tb - ta) / (gb - ga)
                    if x0 - 1e-12 * self.t_end <= tr <= x1 + 1e-12 * self.t_end:
                        roots.add(min(max(tr, x0), x1))
        return sorted({x for x in set(pts) | brk | roots if lo < x <= self.t_end})

    # simulation ------------------------------------------------------------------------
    def run(self, max_fire=20000):
        P = {v: self.consts.get(v, 0.0) for v in self.P}
        prev = [bool(e.getTrigger().getInitialValue()) if e.getTrigger().isSetInitialValue() else True
                for e in self.events]
        trig_vars = set()
        for e in self.events:
            trig_vars |= self.symbols(e.getTrigger().getMath())
        firings = []

        def step(t, probe):
            """evaluate every trigger at `probe`; fire (at time t) those that go false -> true, cascading over
            assignments made at the same time. Returns True if a variable used in a trigger changed."""
            nonlocal P
            moved = False
            for _ in range(100):
                fired = False
                for i, e in enumerate(self.events):
                    now = bool(self.ev(e.getTrigger().getMath(), probe, P))
                    if now and not prev[i]:
                        vals = {a.getVariable(): self.value(a, probe, P) for a in e.getListOfEventAssignments()}
                        firings.append((t, i, vals))
                        if len(firings) > max_fire:
                            raise _TD(f"more than {max_fire:,} event firings")
                        newP = dict(P)
                        for k, (kind, v) in vals.items():
                            if k in self.P:
                                newP[k] = v
                        if any(newP[k] != P[k] for k in P if k in trig_vars):
                            moved = True
                        P = newP
                        fired = True
                    prev[i] = now
                if not fired:
                    return moved
            raise _TD("events keep re-firing at the same time")

        # the initial values come from libRoadRunner after its t = 0 events have fired, so events that fire at
        # t = 0 are already applied: start from the trigger values at t = 0
        prev[:] = [bool(self.ev(e.getTrigger().getMath(), 0.0, P)) for e in self.events]
        t = 0.0
        while True:
            cand = self.critical(P, t)
            restart = False
            for k, tc in enumerate(cand):
                nxt = cand[k + 1] if k + 1 < len(cand) else tc
                moved = step(tc, tc)                              # the instant tc
                if not moved and nxt > tc:                        # the open interval after tc (fires 'at' tc)
                    moved = step(tc, 0.5 * (tc + nxt))
                if moved:
                    t, restart = tc, True
                    break
            if not restart:
                return firings

    def value(self, a, t, P):
        """('set', v) or ('add', d) for one assignment, evaluated at the firing time."""
        tgt, ast = a.getVariable(), a.getMath()
        syms = self.symbols(ast)
        if tgt in self.dynamic:
            if tgt in syms:
                T = self.T
                if ast.getType() in (T.AST_PLUS, T.AST_MINUS) and ast.getNumChildren() == 2:
                    a0, a1 = ast.getChild(0), ast.getChild(1)
                    if a0.getType() == T.AST_NAME and a0.getName() == tgt and tgt not in self.symbols(a1):
                        d = float(self.ev(a1, t, P))
                        return ("add", d if ast.getType() == T.AST_PLUS else -d)
                    if ast.getType() == T.AST_PLUS and a1.getType() == T.AST_NAME and a1.getName() == tgt \
                            and tgt not in self.symbols(a0):
                        return ("add", float(self.ev(a0, t, P)))
                raise _TD(f"value assigned to '{tgt}' depends on its own state")
            if any(s in self.dynamic for s in syms):
                raise _TD(f"value assigned to '{tgt}' depends on a continuously changing variable")
        return ("set", float(self.ev(ast, t, P)))


class Converter:
    def __init__(self, sbml_path, rr_init=None, alias=None, offsets=None):
        self.path = sbml_path
        self.offsets_req = dict(offsets or {})   # sid -> shift: variables the SBML takes below zero (2026-11-01)
        self.offset = {}                         # sid -> shift actually applied
        self.outname = {}                        # sid -> name of its OUTC[] output species
        self.alias = alias or {}   # sid -> short Kintecus name (used only when USER expressions are too long)
        self.long_lines = []       # (comment, ulen, variables) of USER expressions over USER_SAFE
        self.overlong = []         # (comment, variables) of USER lines refused for length (rate term or whole line)
        self.flags = []          # (severity, text)  severity: 'info' | 'partial' | 'blocker'
        self.lines = []          # (k, reaction, comment)
        self.ofiles = []         # dict(filename, rows)
        rd = libsbml.SBMLReader()
        self.doc = rd.readSBMLFromFile(sbml_path)
        if self.doc.getModel() is None:
            raise Unsupported("no <model>")
        cp = libsbml.ConversionProperties(); cp.addOption("expandFunctionDefinitions", True)
        if self.doc.convert(cp) != libsbml.LIBSBML_OPERATION_SUCCESS:
            self.flag("partial", "function definitions could not all be inlined")
        self.m = self.doc.getModel()
        self.init = rr_init or {}          # values at t=0 from roadrunner: id -> value
        self.time_used = False
        self.switches = {}                 # (t0, up) -> kintecus name
        self.tswitches = {}                # (v0, ((t, v), ...)) -> kintecus name (time-only conditions, tswitch)
        self.lua_events = []               # events handled by the Lua script (KIN_LUA_EVENTS)
        self.lua_targets = set()           # their assignment targets
        self.lua_rates = []                # (sympy rate constant, comment) of the S[LUA;n] lines, n = position + 1
        self.toomany = []                  # comments of USER lines refused for too many variables
        self.time_rules_on = False         # convert(): assignment rules y = f(t) as states dy/dt = f'(t)
        self.time_rule = set()
        self.lua_rates_on = False          # convert() turns this on when S[USER] lines do not fit (LUA_RATES)
        self.lua_file = LUA_FILE

    def flag(self, sev, text):
        if (sev, text) not in self.flags:
            self.flags.append((sev, text))

    # -- setup ---------------------------------------------------------------
    def classify(self):
        m = self.m
        self.comp = {c.getId(): c for c in m.getListOfCompartments()}
        self.spec = {s.getId(): s for s in m.getListOfSpecies()}
        self.par = {p.getId(): p for p in m.getListOfParameters()}
        self.arule, self.rrule = {}, {}
        for r in m.getListOfRules():
            if r.isAlgebraic():
                self.flag("blocker", "algebraic rule not convertible (Kintecus has no algebraic constraints)")
            elif r.isAssignment():
                self.arule[r.getVariable()] = r
            elif r.isRate():
                self.rrule[r.getVariable()] = r
        for v in list(self.rrule):
            if v in self.comp:
                self.flag("blocker", f"rate rule on compartment '{v}' (variable volume) not convertible")
                del self.rrule[v]
        if self.time_rules_on:
            self.classify_time_rules()
        for c in self.comp:
            if c in self.arule:
                self.flag("partial", f"compartment '{c}' has an assignment rule; its t=0 size is used")
        if m.getNumConstraints():
            self.flag("info", "constraints ignored")
        for r in m.getListOfReactions():
            if r.isSetFast() and r.getFast():
                self.flag("info", f"fast reaction '{r.getId()}' integrated as normal kinetics")
        for s in m.getListOfSpecies():
            if s.isSetConversionFactor() or m.isSetConversionFactor():
                self.flag("partial", "conversion factors ignored")
                break

    def classify_time_rules(self):
        """Assignment rules whose value depends on time and constants only (through other such rules too) become
        rate-rule states: dy/dt = f'(t), y(0) = f(0) (see TIME_RULES)."""
        m = self.m
        changed = set(self.rrule) | {a.getVariable() for e in m.getListOfEvents() for a in e.getListOfEventAssignments()}
        for r in m.getListOfReactions():
            for sr in list(r.getListOfReactants()) + list(r.getListOfProducts()):
                sp_ = self.spec.get(sr.getSpecies())
                if sp_ is not None and not sp_.getBoundaryCondition() and not sp_.getConstant():
                    changed.add(sr.getSpecies())
        memo = {}

        def dep(ast, seen):
            """'time', 'const' or None (depends on a state)"""
            out = "const"
            stack = [ast]
            while stack:
                n = stack.pop()
                t = n.getType()
                if t == libsbml.AST_NAME_TIME:
                    out = "time"
                elif t == libsbml.AST_NAME:
                    k = kind(n.getName(), seen)
                    if k is None:
                        return None
                    if k == "time":
                        out = "time"
                stack.extend(n.getChild(i) for i in range(n.getNumChildren()))
            return out

        def kind(name, seen):
            if name in memo:
                return memo[name]
            if name in seen or name in changed:
                return None
            if name in self.arule:
                k = dep(self.arule[name].getMath(), seen | {name})
            elif name in self.spec or name in self.par or name in self.comp:
                k = "const"
            else:
                k = None
            memo[name] = k
            return k
        for v in list(self.arule):
            if (v in self.spec or v in self.par) and kind(v, set()) == "time":
                self.rrule[v] = self.arule.pop(v)
                self.time_rule.add(v)
        if self.time_rule:
            self.flag("info", f"assignment rule(s) of time only, {', '.join(sorted(self.time_rule))}, integrated as "
                              f"d/dt = derivative of the formula (the model has no reactions or rate rules to convert)")

    def vol(self, cid):
        c = self.comp[cid]
        v = self.init.get(cid, c.getSize() if c.isSetSize() else 1.0)
        if v is None or not math.isfinite(v) or v == 0:
            v = 1.0
        return float(v)

    # names --------------------------------------------------------------------
    def make_names(self):
        self.kname, used = {}, set()

        def assign(sid, prefix=""):
            # Kintecus USER variables ('c' + species name) longer than 10 characters give FATAL #999 (probed on V2027),
            # so every Kintecus species name is kept to 9 characters.
            if sid in self.alias:
                used.add(self.alias[sid].upper()); self.kname[sid] = self.alias[sid]
                return self.alias[sid]
            base = prefix + sid
            clean = lambda nm: not any(b in ("C" + nm).upper() for b in BAD_SUB)
            ok = (NAME_RE.match(base) and len(base) <= NAME_MAX and base.upper() not in RESERVED
                  and base.upper() not in used and clean(base))
            name = base if ok else None
            if name is None:
                stem = re.sub(r"[^A-Za-z0-9]", "", base)
                guard = 0
                while any(x in ("C" + stem).upper() for x in BAD_SUB) and guard < 20:
                    full = "C" + stem
                    for x in BAD_SUB:
                        i = full.upper().find(x)
                        if i >= 0:
                            full = full[:i + 1] + "x" + full[i + 1:]
                            break
                    stem = full[1:] if full[0] == "C" and full[1] != "x" else "X" + full[2:]
                    guard += 1
                if not stem or not stem[0].isalpha():
                    stem = "X" + stem
                mt = re.match(r"^(.*?[A-Za-z])0*(\d+)$", stem)       # keep the id's trailing number
                if mt and len(mt.group(2)) < NAME_MAX:
                    tail = mt.group(2)
                    cand = mt.group(1)[:NAME_MAX - len(tail)] + tail
                    if cand.upper() not in used and cand.upper() not in RESERVED and clean(cand):
                        name = cand
                i = 1
                while name is None:
                    suf = str(i)
                    cand = stem[:NAME_MAX - len(suf)] + suf
                    if cand.upper() not in used and cand.upper() not in RESERVED and clean(cand):
                        name = cand
                    i += 1
            used.add(name.upper())
            self.kname[sid] = name
            return name
        for sid in self.spec:
            assign(sid)
        self._assign = assign

    def sym(self, sid):
        if sid in self.offset:                   # shifted state: the model's value is (state - shift)
            return OFFSET(sp.Symbol("c" + self.kname[sid]), sp.Float(self.offset[sid], 17))
        return sp.Symbol("c" + self.kname[sid])

    def apply_offsets(self):
        """A variable that the SBML takes below zero (a membrane potential, a deviation from basal, a species of a
        defective model) is integrated as state = value + shift >= 0; rates use (c<state> - shift) and an
        output-only species OUTC[state;-source*shift] gives the value itself (OUTC[] is not used in any rate).
        Kintecus stalls when it has to integrate a variable through zero, so this keeps every state positive."""
        if not self.offsets_req:
            return
        used = {n.upper() for n in self.kname.values()}
        for sid, shift in self.offsets_req.items():
            if sid not in self.kname or not (shift and shift > 0):
                continue
            if sid in self.arule:
                continue                     # defined by an assignment rule, not integrated
            if sid in self.changed_by_event and sid not in self.lua_targets:
                self.flag("info", f"'{sid}' goes below zero in the SBML but is changed by events; not shifted")
                continue
            if sid in self.spec and sid not in self.rrule:
                s = self.spec[sid]
                if s.getBoundaryCondition() or s.getConstant():
                    continue
            if sid in self.par and sid not in self.pseudo:
                continue
            out = self.kname[sid]
            base = out[:NAME_MAX - 2] + "_o"
            i = 1
            while base.upper() in used:
                base = out[:NAME_MAX - 2 - len(str(i))] + f"{i}_o"; i += 1
            used.add(base.upper())
            self.outname[sid] = out
            self.kname[sid] = base
            if sid in self.pseudo:
                self.pseudo[sid] = base
            self.offset[sid] = float(shift)
            self.flag("info", f"'{sid}' goes below zero in the SBML: integrated as {base} = value + {num(shift)}, "
                              f"output as {out} = OUTC[{base};-{num(shift)}*source]")

    # state determination --------------------------------------------------------
    def states(self):
        """Decide which SBML species / parameters become Kintecus species."""
        self.pseudo = {}
        self.events = self.parse_events()
        self.changed_by_event = {a for ev in self.events for a in ev["assign"]} | self.lua_targets
        self.pseudo = {}       # sbml id (parameter) -> kintecus name
        for pid in self.par:
            if pid in self.rrule or pid in self.changed_by_event:
                self.pseudo[pid] = self._assign(pid, "p_")
        # species in Kintecus = all species without assignment rule
        self.kspec = [s for s in self.spec if s not in self.arule]
        for s in self.spec:
            if s in self.arule:
                self.flag("info", f"species '{s}' is defined by an assignment rule; not a Kintecus state (not output)")

    # symbol resolution --------------------------------------------------------
    def resolver(self, local=None, depth=0):
        local = local or {}

        def res(name):
            if name == "__time__":
                self.time_used = True
                return sp.Symbol("cTIME_")
            if name in local:
                return sp.Float(local[name], 17)
            if name in self.arule:
                if depth > 50:
                    raise Unsupported("assignment rule recursion")
                # time conditions inside assignment rules become exact 0/1 switch species too (not abs() steps).
                # A global rule is expanded without the kinetic law's local parameters: in SBML a local parameter
                # applies only to the kinetic law's own math (BIOMD0000000703: local KUI = 0.01 in U_syn must not
                # replace the global KUI inside the rule for Ip)
                return MathConv(self.resolver(None, depth + 1), self.switch if ARULE_SWITCH else None)(
                    self.arule[name].getMath())
            if name in self.spec:
                s = self.spec[name]
                varying = getattr(self, "varying", None)
                if varying is not None and name not in varying:
                    v0 = self.init.get(name)
                    if v0 is None:
                        v0 = (s.getInitialConcentration() if s.isSetInitialConcentration() else
                              s.getInitialAmount() / self.vol(s.getCompartment()) if s.isSetInitialAmount() else 0.0)
                    v0 = float(v0)
                    return sp.Float(v0 * self.vol(s.getCompartment()) if s.getHasOnlySubstanceUnits() else v0, 17)
                c = self.sym(name)
                return c * self.vol(s.getCompartment()) if s.getHasOnlySubstanceUnits() else c
            if name in self.pseudo:
                return self.sym(name)
            if name in self.par:
                v = self.init.get(name, self.par[name].getValue())
                if v is None or not math.isfinite(float(v)):
                    raise Unsupported(f"parameter '{name}' has no finite value")
                return sp.Float(float(v), 17)
            if name in self.comp:
                return sp.Float(self.vol(name), 17)
            for r in self.m.getListOfReactions():          # reaction id used as a symbol = its rate (kinetic law)
                if r.getId() == name:
                    kl = r.getKineticLaw()
                    if kl is None or kl.getMath() is None:
                        raise Unsupported(f"reaction id '{name}' used as a variable (reaction has no kinetic law)")
                    if depth > 50:
                        raise Unsupported("reaction rate recursion")
                    loc = {}
                    for lp in list(kl.getListOfParameters()) + list(getattr(kl, "getListOfLocalParameters", lambda: [])()):
                        if lp.isSetValue():
                            loc[lp.getId()] = lp.getValue()
                    return MathConv(self.resolver(loc, depth + 1))(kl.getMath())
            raise Unsupported(f"unknown symbol '{name}'")
        return res

    # events --------------------------------------------------------------------
    def parse_events(self):
        if LUA_ALL and self.m.getNumEvents():
            self.lua_events = list(self.m.getListOfEvents())
            self.lua_targets = {a.getVariable() for e in self.lua_events for a in e.getListOfEventAssignments()}
            return []
        # events with priorities need the script: which one runs first can depend on the others (2026-12-27)
        prio = LUA_EVENTS and not RELEASED and any(e.isSetPriority() for e in self.m.getListOfEvents())
        if UNROLL and self.m.getNumEvents() and not prio:
            plain = True
            for ev in self.m.getListOfEvents():
                try:
                    self.time_trigger(ev.getTrigger().getMath() if ev.isSetTrigger() else None)
                except Unsupported:
                    plain = False
            if not plain:
                try:
                    return self.unroll_events()
                except _TD as ex:
                    self.flag("info", f"events not unrolled as time events ({ex})")
        if LUA_EVENTS and self.m.getNumEvents():
            plain = not prio
            for ev in self.m.getListOfEvents():
                try:
                    self.time_trigger(ev.getTrigger().getMath() if ev.isSetTrigger() else None)
                    if ev.isSetDelay() and (self.changes(ev.getDelay().getMath()) or
                                            not MathConv(self.resolver())(ev.getDelay().getMath()).is_Number):
                        raise Unsupported("state-dependent delay")
                    if ev.isSetDelay() and not RELEASED and self.old_values(ev):
                        plain = False
                except Unsupported:
                    plain = False
            if not plain:
                self.lua_events = list(self.m.getListOfEvents())
                self.lua_targets = {a.getVariable() for e in self.lua_events for a in e.getListOfEventAssignments()}
                return []
        out = []
        for ev in self.m.getListOfEvents():
            eid = ev.getId() or "event"
            try:
                t0 = self.time_trigger(ev.getTrigger().getMath() if ev.isSetTrigger() else None)
                if ev.isSetDelay():
                    d = MathConv(self.resolver())(ev.getDelay().getMath())
                    if not d.is_Number or self.changes(ev.getDelay().getMath()):
                        raise Unsupported("state-dependent delay")
                    t0 += float(d)
                if self.true_at_start(ev, t0 if not ev.isSetDelay() else t0 - float(d)):
                    continue            # already true at t = 0 with initialValue="true": it never turns true
                assign = {}
                for a in ev.getListOfEventAssignments():
                    assign[a.getVariable()] = a.getMath()
                out.append({"id": eid, "t": t0, "assign": assign})
            except Unsupported as ex:
                self.flag("blocker", f"event '{eid}' not converted ({ex})")
        return out

    def old_values(self, ev):
        """a delayed event that sets a variable from the running state at its trigger time (SBML Test Suite 01706)"""
        if ev.isSetUseValuesFromTriggerTime() and not ev.getUseValuesFromTriggerTime():
            return False
        dyn = {sr.getSpecies() for x in self.m.getListOfReactions()
               for sr in list(x.getListOfReactants()) + list(x.getListOfProducts())}

        def uses(ast):
            return ast is not None and (self.changes(ast) or (ast.getType() == libsbml.AST_NAME and ast.getName() in dyn)
                                        or any(uses(ast.getChild(i)) for i in range(ast.getNumChildren())))
        return any(uses(a.getMath()) for a in ev.getListOfEventAssignments())

    def changes(self, ast, depth=0):
        """True if the formula uses time or a parameter that a rate rule or an event changes, directly or through
        assignment rules (2026-12-27, SBML Test Suite 01268: a delay taken at its t = 0 value)"""
        if ast is None or depth > 50:
            return False
        if ast.getType() == libsbml.AST_NAME_TIME:
            return True
        if ast.getType() == libsbml.AST_NAME:
            n = ast.getName()
            if n in self.arule:
                return self.changes(self.arule[n].getMath(), depth + 1)
            return n in self.rrule or any(a.getVariable() == n for e in self.m.getListOfEvents()
                                          for a in e.getListOfEventAssignments())
        return any(self.changes(ast.getChild(i), depth) for i in range(ast.getNumChildren()))

    @staticmethod
    def true_at_start(ev, t0):
        """L3 trigger initialValue="true" (the default) and the condition, true from t0 on, already holds at t = 0: the
        event does not fire (2026-12-27, SBML Test Suite 00929). time > 0 is false at t = 0, so it does fire."""
        tr = ev.getTrigger()
        if ev.getLevel() < 3 or not (tr.isSetInitialValue() and tr.getInitialValue()):
            return False
        strict = tr.getMath().getType() in (libsbml.AST_RELATIONAL_GT, libsbml.AST_RELATIONAL_LT)
        return t0 < 0 or (t0 == 0 and not strict)

    def unroll_events(self):
        """All events time-determined (see EventUnroller): their firings become plain time events."""
        dyn = {r.getVariable() for r in self.m.getListOfRules() if r.isRate() or r.isAssignment()}
        for r in self.m.getListOfReactions():
            for sr in list(r.getListOfReactants()) + list(r.getListOfProducts()):
                sp_ = self.m.getSpecies(sr.getSpecies())
                if sp_ is not None and not sp_.getBoundaryCondition() and not sp_.getConstant():
                    dyn.add(sr.getSpecies())
        U = EventUnroller(self.m, self.init, self.t_end, dyn)
        fir = U.run()
        out = []
        for t, i, vals in fir:
            eid = self.m.getEvent(i).getId() or "event"
            assign = {}
            for tgt, (kind, v) in vals.items():
                assign[tgt] = libsbml.parseL3Formula(repr(v) if kind == "set" else f"{tgt} + ({repr(v)})")
            out.append({"id": eid, "t": t, "assign": assign})
        ne = self.m.getNumEvents()
        self.flag("info", f"{ne} event(s) depend only on time (and on variables only they change): unrolled into "
                          f"{len(out)} firing(s) up to t = {num(self.t_end)}")
        return out

    def time_trigger(self, ast):
        """Accept triggers of the form time >= t0 / time > t0 / t0 <= time (optionally inside and(...) with true)."""
        if ast is None:
            raise Unsupported("no trigger")
        T = libsbml
        t = ast.getType()
        if t in (T.AST_RELATIONAL_GEQ, T.AST_RELATIONAL_GT, T.AST_RELATIONAL_LEQ, T.AST_RELATIONAL_LT) \
                and ast.getNumChildren() == 2:
            a, b = ast.getChild(0), ast.getChild(1)
            lhs_time = a.getType() == T.AST_NAME_TIME
            rhs_time = b.getType() == T.AST_NAME_TIME
            if lhs_time ^ rhs_time:
                other = b if lhs_time else a
                ev_t = {x.getVariable() for e in self.m.getListOfEvents() for x in e.getListOfEventAssignments()}
                names = set()
                stack = [other]
                while stack:
                    n_ = stack.pop()
                    if n_.getType() == T.AST_NAME:
                        names.add(n_.getName())
                    stack.extend(n_.getChild(i) for i in range(n_.getNumChildren()))
                if names & ev_t:      # e.g. time >= t_int*cups + t_lag with cups = cups + 1: re-arms, not one firing
                    raise Unsupported("trigger threshold is changed by events")
                v = MathConv(self.resolver())(other)
                if not v.is_Number:
                    raise Unsupported("trigger threshold is not constant")
                forward = (t in (T.AST_RELATIONAL_GEQ, T.AST_RELATIONAL_GT)) == lhs_time
                if not forward:
                    raise Unsupported("trigger fires while time is below a threshold")
                return float(v)
        raise Unsupported("state-triggered (not a time >= t0 trigger)")

    def switch(self, t0, up):
        key = (round(t0, 12), up)
        if key not in self.switches:
            self.switches[key] = f"SW{len(self.switches) + len(self.tswitches) + 1}"
        self.time_used = True                       # keeps the time pseudo-species out of the way of names
        return sp.Symbol("c" + self.switches[key])

    def tswitch(self, g, mode):
        """A condition on time alone (g > 0, g >= 0, g == 0 or g != 0 with g a function of time only, e.g. a daily
        light window written with floor(time/24), or 'time - (to + tend) >= 0'): its 0/1 value over [0, t_end] is
        worked out here and written as a switch species with a Time/value-pair Constant File, instead of an abs()
        step of time inside the rate (a step the integrator has to find by shrinking its step, every period).
        None (caller falls back to the abs() step) if g is not time-only, or the schedule is not found reliably."""
        tsym = sp.Symbol("cTIME_")
        if not hasattr(self, "t_end") or g.is_Number or g.free_symbols != {tsym} or PROFILE_FORMAT != "pairs":
            return None
        T_ = float(self.t_end)
        try:
            f = sp.lambdify(tsym, g, modules=[{"floor": math.floor, "ceiling": math.ceil, "KEXP": math.exp,
                                               "KSTEP": lambda z: 1.0 if z > 0 else 0.0,
                                               "KPOS": lambda z: max(z, 0.0)}, "math"])
            f(0.0)
        except Exception:
            return None
        brk = set()
        for fl in g.atoms(sp.floor, sp.ceiling):
            try:
                P = sp.Poly(fl.args[0], tsym)
            except Exception:
                return None
            if P.degree() > 1 or any(x.free_symbols for x in P.all_coeffs()):
                return None
            co = [float(x) for x in P.all_coeffs()]
            sl, b = (co[0], co[1]) if len(co) == 2 else (0.0, co[0])
            if sl == 0:
                continue
            k0, k1 = sorted((b, sl * T_ + b))
            if math.floor(k1) - math.ceil(k0) > 20000:
                return None
            brk |= {(k - b) / sl for k in range(math.ceil(k0), math.floor(k1) + 1)}
        tol = 1e-12 * max(1.0, T_)
        val = lambda x: f(x)
        def cond(x):
            v = val(x)
            return (v > 0 if mode == "gt" else v >= 0 if mode == "ge" else abs(v) <= 1e-12 * max(1.0, abs(x))
                    if mode == "eq" else abs(v) > 1e-12 * max(1.0, abs(x)))
        pts = sorted({0.0, T_} | {x for x in brk if 0 < x < T_})
        changes = []
        try:
            for x0, x1 in zip(pts, pts[1:]):
                if x1 - x0 <= tol:
                    continue
                n = 512
                tiny = 1e-9 * (x1 - x0)
                xs = [x0 + tiny] + [x0 + (x1 - x0) * (i + 0.5) / n for i in range(n)] + [x1 - tiny]
                cs = [cond(x) for x in xs]
                changes.append((x0, cs[0]))                  # value just after the breakpoint x0
                for (xa, ca), (xb, cb) in zip(zip(xs, cs), zip(xs[1:], cs[1:])):
                    if ca == cb:
                        continue
                    lo, hi = xa, xb
                    ga, gb = val(xa), val(xb)
                    if mode in ("gt", "ge") and ga != gb:     # affine inside the segment: exact root
                        r = xa - ga * (xb - xa) / (gb - ga)
                        eps = 1e-9 * (xb - xa)
                        if lo < r < hi and cond(r - eps) == ca and cond(r + eps) == cb:
                            changes.append((r, cb)); continue
                    for _ in range(200):
                        mid = 0.5 * (lo + hi)
                        if cond(mid) == ca: lo = mid
                        else: hi = mid
                    changes.append((hi, cb))
        except Exception:
            return None
        v0 = 1.0 if cond(0.0) else 0.0
        sched, cur = [], v0
        for x, c in changes:
            c = 1.0 if c else 0.0
            if c != cur:
                sched.append((x, c)); cur = c
        sched = [(x, c) for x, c in sched if x < T_]
        if sched and sched[0][0] <= tol:                    # changes at t = 0+ (e.g. time > 0): initial value
            v0 = sched[0][1]; sched = sched[1:]
        if not sched:
            return sp.Integer(int(v0))
        if len(sched) > PAIR_MAX or len(self.switches) + len(self.tswitches) >= TSWITCH_MAX:
            return None
        key = (v0, tuple((round(t_, 12), c) for t_, c in sched))
        if key not in self.tswitches:
            self.tswitches[key] = f"SW{len(self.switches) + len(self.tswitches) + 1}"
        self.time_used = True
        return sp.Symbol("c" + self.tswitches[key])

    # reactions -----------------------------------------------------------------
    def split_terms(self, v):
        if sp.count_ops(v) > 150:                  # expansion of large nested laws can explode
            return self._merge_opposite(list(sp.Add.make_args(v)), v) if len(sp.Add.make_args(v)) <= 40 else [v]
        try:
            v2, _unroot = hide_roots(v)
            ex = _unroot(sp.expand_mul(v2))
        except Exception:
            ex = v
        terms = list(sp.Add.make_args(ex))
        if len(terms) > 40:
            return [v]
        if max(len(str(t)) for t in terms) > USER_MAX_LEN and len(str(ex)) > 2 * len(str(v)):
            return [v]          # expand_mul multiplied a factored law out into a term too long for a line
        return self._merge_opposite(terms, v)

    def _merge_opposite(self, terms, v):
        """Terms of opposite sign that depend on the same species are one rate split apart by the expansion, not
        separate reactions: a2*Ag/(K1+Ag)*I/(K2+I) with Ag = 1 - t^10/(K+t^10) (0215), k*A*max(x,0) (0474),
        k*A*(1 - H) ... Written as separate lines they are large and cancel (a negative one becomes a signed
        zero-order line), which leaves the integrator a rate made of rounding error near the cancellation point.
        Such terms are kept together (the whole rate as written if all terms are one group). Terms with different
        species (kf*A - kr*B) stay separate lines."""
        if not MERGE_OPPOSITE or getattr(self, "_nomerge", False) or len(terms) < 2:
            return terms
        spec = {sp.Symbol("c" + n) for n in self.kname.values() if n != "TIME_" and not re.match(r"SW\d+$", n)}
        groups = {}
        for t in terms:
            groups.setdefault(frozenset(t.free_symbols & spec), []).append(t)
        neg = lambda t: t.as_coeff_Mul()[0] < 0
        mixed = {k for k, ts in groups.items() if any(neg(t) for t in ts) and not all(neg(t) for t in ts)}
        if not mixed:
            return terms
        if len(groups) == 1:
            return [v]
        out = []
        for k, ts in groups.items():
            if k in mixed:
                out.append(sp.factor_terms(sp.Add(*ts)))
            else:
                out.extend(ts)
        return out

    def emit(self, term, lhs, rhs, comment, allowed=frozenset()):
        """lhs/rhs: gross (kintecus name, stoich) lists. term: rate contribution in conc/time, already divided by
        the group volume. Species in `allowed` that multiply the rate are moved onto both sides so Kintecus's
        Jacobian sees the dependence (a zero-order line hides it, which breaks stiff semi-implicit steps)."""
        c, rest = term.as_coeff_Mul()
        if c == 0:
            return
        if c < 0:
            lhs, rhs, term = rhs, lhs, -term
        offs = {self.kname[s] for s in self.offset}
        if offs and any(nm in offs for nm, _ in list(lhs) + list(rhs)):
            # shifted states change only through signed source lines (their 'concentration' is value + shift)
            nf = lambda n: sp.Integer(1) if abs(float(n) - 1) < 1e-12 else sp.Float(float(n), 17)
            for nm, st in lhs:
                if nm in offs:
                    self._line(-nf(st) * term, [], nm, f"{comment} (shifted {nm})")
            for nm, st in rhs:
                if nm in offs:
                    self._line(nf(st) * term, [], nm, f"{comment} (shifted {nm})")
            lhs = [x for x in lhs if x[0] not in offs]
            rhs = [x for x in rhs if x[0] not in offs]
            if not lhs and not rhs:
                return
            if not lhs:                          # only products left: zero order from source
                R = "+".join(nm if abs(float(n) - 1) < 1e-12 else f"{coef(float(n))}{nm}" for nm, n in rhs)
                self._line(term, [], R, comment)
                return
        side_l, side_r = {}, {}
        sep = False                              # a reactant consumed on its own line
        frac = {}                                # non-integer reactant coefficients, written as Kintecus coefficients
        denom = sp.Integer(1)
        tot = {}
        for nm, st in lhs:
            tot[nm] = tot.get(nm, 0.0) + float(st)
        for nm, n in tot.items():
            if abs(n - round(n)) <= 1e-12 and (round(n) != 0 or n == 0):
                side_l[nm] = int(round(n))
                denom *= sp.Symbol("c" + nm) ** int(round(n))
            elif FRAC_MIN <= n <= FRAC_MAX:
                # Kintecus: a line 'nA+...' has rate = (k or USER) * [A]^n and consumes n*rate of A (probed with
                # 0.25, 0.5, 0.7, 1.5, 4.33 and 0.0009967), so the rate is divided by [A]^n like an integer order
                frac[nm] = n
                denom *= sp.Symbol("c" + nm) ** sp.Float(n, 17)
                self.flag("info", f"{comment}: non-integer reactant coefficient {num(n)} on {nm} written as a "
                                  f"Kintecus coefficient")
            else:
                # large non-integer coefficient: [A]^n in the rate would over/underflow; consume A on its own line
                # at n*rate (A + S[USER; n*rate/cA] ==> sink) and keep A out of the main line. Same for a tiny one
                # (BIOMD0000000081: 1.666e-18, a unit-conversion stoichiometry, was taken for 0 and A not consumed)
                self.flag("info", f"{comment}: non-integer reactant coefficient {num(n)} on {nm} consumed on a "
                                  f"separate line ({'n > %s' % FRAC_MAX if n > FRAC_MAX else 'n < %s' % FRAC_MIN})")
                self.emit(term * sp.Float(n, 17), [(nm, 1)], [], f"{comment} consumption of {nm}", allowed)
                sep = True
        for nm, st in rhs:
            side_r[nm] = side_r.get(nm, 0) + float(st)
        for nm, n in list(side_r.items()):
            if 0 < n < FRAC_MIN:                 # tiny product coefficient: its own production line at n*rate
                del side_r[nm]
                self.flag("info", f"{comment}: product coefficient {num(n)} on {nm} produced on a separate line")
                self.emit(term * sp.Float(n, 17), list(lhs), [(nm, 1)] + list(lhs), f"{comment} production of {nm}",
                          allowed)
                sep = True
        if sep and not side_l and not frac and not side_r:
            return                               # everything went on separate lines: no main line
        user = term / denom                      # Mul flattening cancels monomial factors automatically
        inden = lambda u: any(sp.Symbol("c" + n) in u.as_numer_denom()[1].free_symbols for n in list(side_l) + list(frac))
        if (side_l or frac) and inden(user):
            try:
                if len(str(user)) < 600:
                    user = safe_cancel(user)
            except Exception:
                pass
            if inden(user) and DIV_MODE.startswith("split") and self._singular(user, list(side_l) + list(frac)):
                self._decoupled(term, side_l, frac, side_r, comment)
                return
            if inden(user) and SIGNED_NONPROP and self._singular(user, list(side_l) + list(frac)):
                self._signed(term, side_l, frac, side_r, comment)
                return
            if inden(user):
                num_, den_ = user.as_numer_denom()
                syms = {sp.Symbol("c" + n) for n in list(side_l) + list(frac)} & den_.free_symbols
                if DIV_MODE == "abs" and self._singular(user, list(side_l) + list(frac)):
                    # smooth on/off: rate = f*[A]/(|[A]|+eps_A), eps_A = DIV_REL x the species' scale; no pole for
                    # [A] < 0 (it turns into a small restoring production), and a switch width the integrator can
                    # resolve (1e-30 is below double-precision resolution of any concentration -> a step function)
                    sing = {x for x in syms if den_.subs(x, 0) == 0}
                    user = num_ / den_.subs({x: (sp.Abs(x) + self._div_eps(x.name[1:])) if x in sing else x + DIV_EPS
                                             for x in syms})
                else:
                    user = num_ / den_.subs({x: x + DIV_EPS for x in syms})
                self.flag("info", f"{comment}: rate is not proportional to its reactants; divided form used with "
                                  f"1/(c+{num(DIV_EPS)}) so an empty species is not consumed")
        # move multiplicative modifier factors onto both sides
        moved = []
        if not user.is_Number:
            for f in sp.Mul.make_args(user):
                b, e = (f.base, f.exp) if f.is_Pow else (f, sp.Integer(1))
                if b.is_Symbol and b.name.startswith("c") and b.name[1:] in allowed and e.is_Integer and 0 < e <= 4:
                    nm = b.name[1:]
                    side_l[nm] = side_l.get(nm, 0) + int(e)
                    side_r[nm] = side_r.get(nm, 0) + int(e)
                    user = user / f
                    moved.append((nm, int(e), f))
        # Kintecus allows at most MAX_REACTANTS reactant entries per line (FATAL #39 otherwise): first put moved
        # modifiers back into the rate expression, then split the consumed reactants over several lines
        while sum(side_l.values()) + len(frac) > MAX_REACTANTS and moved:
            nm, e, f = moved.pop()
            side_l[nm] -= e; side_r[nm] -= e
            if side_l[nm] == 0: del side_l[nm]
            user = user * f
        R = "+".join((nm if abs(n - 1) < 1e-12 else f"{coef(n)}{nm}") for nm, n in side_r.items() if n > 1e-12) or SINK
        # reactant entries: (text, species, order); an integer coefficient is written as repeated names (A+A)
        ents = [(nm, nm, 1) for nm, n in side_l.items() for _ in range(n)] + \
               [(f"{coef(n)}{nm}", nm, n) for nm, n in frac.items()]
        reac = [e[0] for e in ents]
        if len(reac) <= MAX_REACTANTS:
            self._line(user, reac, R, comment)
            return
        chunks = [ents[i:i + MAX_REACTANTS] for i in range(0, len(ents), MAX_REACTANTS)]
        self.flag("info", f"{comment}: {len(reac)} reactants split over {len(chunks)} lines "
                          f"(Kintecus allows {MAX_REACTANTS} per line)")
        for j, ch in enumerate(chunks):
            rest = list(ents)
            for e in ch:
                rest.remove(e)
            u = user
            for _, nm, o in rest:
                u = u * (sp.Symbol("c" + nm) if o == 1 else sp.Symbol("c" + nm) ** sp.Float(o, 17))
            self._line(u, [e[0] for e in ch], R if j == 0 else SINK, f"{comment} part {j+1}/{len(chunks)}")

    def _div_eps(self, nm):
        """switch width for the divided form: DIV_REL x |initial value| (or x the median nonzero initial value)."""
        if not hasattr(self, "_eps_cache"):
            self._eps_cache = {}
            vals = [abs(float(v)) for v in self.init.values() if v and math.isfinite(float(v))]
            vals.sort()
            self._eps_med = vals[len(vals) // 2] if vals else 1.0
            self._k2sid = {n: sid for sid, n in self.kname.items()}
        if nm not in self._eps_cache:
            v = self.init.get(self._k2sid.get(nm, ""), 0.0) or 0.0
            try:
                v = abs(float(v))
            except (TypeError, ValueError):
                v = 0.0
            base = v if v > 0 and math.isfinite(v) else self._eps_med
            self._eps_cache[nm] = sp.Float(float(f'{max(1e-30, DIV_REL * base):.3g}'))
        return self._eps_cache[nm]

    @staticmethod
    def _singular(user, names):
        """True if the USER factor blows up at [A] = 0 for a reactant A (the rate is not proportional to [A]);
        a denominator like (A + Km) is not singular."""
        _, den_ = user.as_numer_denom()
        for nm in names:
            s_ = sp.Symbol("c" + nm)
            if s_ in den_.free_symbols:
                try:
                    if den_.subs(s_, 0) == 0:            # plain substitution: sympy folds c*(...) and sums of c-terms to 0
                        return True
                except Exception:
                    return True
        return False

    def _decoupled(self, term, side_l, frac, side_r, comment):
        """The rate's order in some reactant differs from its stoichiometry (e.g. rate k*[II_f]*[LIPID] with 99 LIPID
        consumed, or a zero-order drain). Kintecus ties a reactant's order to its coefficient, so such reactants are
        consumed on their own lines; the others stay on the main line with the products:
          main line:  B+...+S[USER;rate/[B]^nB...]==>P      (reactants whose order matches; 'source' if none)
          A, rate ~ [A]:          A+S[USER;nA*rate/cA]==>sink        (first order: no division singularity)
          A, rate not ~ [A]:      source+S[USER;-nA*rate]==>A       (zero order: signed, exactly as the SBML)"""
        def canc(u):
            try:
                return safe_cancel(u) if len(str(u)) < 600 else u
            except Exception:
                return u
        reac = [(nm, n, True) for nm, n in side_l.items()] + [(nm, n, False) for nm, n in frac.items()]
        keep, sep, u = [], [], term
        for nm, n, is_int in reac:
            if nm in side_r:                    # catalyst-like species on both sides: keep the old handling
                sep.append((nm, n)); continue
            c_ = sp.Symbol("c" + nm)
            cand = canc(u / (c_ ** (int(n) if is_int else sp.Float(n, 17))))
            if not self._singular(cand, [nm]):
                keep.append((nm, n, is_int)); u = cand
            else:
                sep.append((nm, n))
        nf = lambda n: sp.Integer(1) if abs(n - 1) < 1e-12 else sp.Float(n, 17)
        net_r = dict(side_r)
        for nm, n in sep:                        # a separated species that is also a product: net it here
            if nm in net_r:
                net_r[nm] -= n
        R = "+".join(nm if abs(n - 1) < 1e-12 else f"{coef(n)}{nm}" for nm, n in net_r.items() if n > 1e-12)
        sep = [(nm, n - side_r[nm] if nm in side_r else n) for nm, n in sep]
        sep = [(nm, n) for nm, n in sep if n > 1e-12]
        ents = [nm for nm, n, i in keep if i for _ in range(int(n))] + [f"{coef(n)}{nm}" for nm, n, i in keep if not i]
        if R or ents:
            if len(ents) <= MAX_REACTANTS:
                self._line(u, ents, R or SINK, comment)
            else:                                # too many entries: fall back to the products on a source line
                self._line(term, [], R or SINK, comment)
                sep += [(nm, n) for nm, n, i in keep]
        kinds = []
        for nm, n in sep:
            c_ = sp.Symbol("c" + nm)
            u1 = canc(term / c_)
            if not self._singular(u1, [nm]):
                self._line(nf(n) * u1, [nm], SINK, f"{comment} (consumes {nm})"); kinds.append(f"{nm}: first order")
            else:
                self._line(-nf(n) * term, [], nm, f"{comment} (consumes {nm})"); kinds.append(f"{nm}: zero order, signed")
        self.flag("info", f"{comment}: rate order differs from the stoichiometry; consumed on separate line(s) - "
                          + "; ".join(kinds))

    def _any_singular(self, terms, lhs, rhs):
        """number of terms that are not proportional to the species they consume (all of them: lin-log kinetics)"""
        n_sing = 0
        for tm in terms:
            c, _ = tm.as_coeff_Mul()
            side = rhs if c < 0 else lhs
            den = sp.Integer(1)
            for nm, st in side:
                den *= sp.Symbol("c" + nm) ** (int(round(float(st))) if abs(float(st) - round(float(st))) < 1e-12
                                                else sp.Float(float(st), 17))
            u = tm / den
            try:
                u = safe_cancel(u) if len(str(u)) < 600 else u
            except Exception:
                pass
            if self._singular(u, [nm for nm, _ in side]):
                n_sing += 1
        return n_sing

    def _whole_signed(self, rate, lhs, rhs, comment):
        net = {}
        for nm, st in lhs:
            net[nm] = net.get(nm, 0.0) - float(st)
        for nm, st in rhs:
            net[nm] = net.get(nm, 0.0) + float(st)
        prods = [(nm, n) for nm, n in net.items() if n > 1e-12]
        cons = [(nm, -n) for nm, n in net.items() if n < -1e-12]
        if prods:
            self._line(rate, [], "+".join(nm if abs(n - 1) < 1e-12 else f"{coef(n)}{nm}" for nm, n in prods), comment)
        for nm, n in cons:
            self._line(-rate * (sp.Integer(1) if abs(n - 1) < 1e-12 else sp.Float(n, 17)), [], nm,
                       f"{comment} (consumes {nm})")
        self.flag("info", f"{comment}: rate not proportional to its reactants; written once as signed lines "
                          f"(source+S[USER;...]) for " + ", ".join(nm for nm, _ in cons))

    def _signed(self, term, side_l, frac, side_r, comment):
        """A rate term that is not proportional to its reactants, written exactly as in the SBML: the products are
        made by 'source+S[USER;term]==>P', and each consumed species A by 'source+S[USER;-n*term]==>A' (Kintecus takes
        negative rates). No division by [A], so no near-discontinuity at [A] ~ 0, and A may go below zero exactly
        where the SBML does."""
        net = {}
        for nm, n in side_l.items():
            net[nm] = net.get(nm, 0) - n
        for nm, n in frac.items():
            net[nm] = net.get(nm, 0) - n
        for nm, n in side_r.items():
            net[nm] = net.get(nm, 0) + n
        prods = [(nm, n) for nm, n in net.items() if n > 1e-12]
        cons = [(nm, -n) for nm, n in net.items() if n < -1e-12]
        self.flag("info", f"{comment}: rate is not proportional to its reactants; written as signed zero-order lines "
                          f"(source+S[USER;...]) for " + ", ".join(nm for nm, _ in cons))
        if prods:
            R = "+".join(nm if abs(n - 1) < 1e-12 else f"{coef(n)}{nm}" for nm, n in prods)
            self._line(term, [], R, comment)
        for nm, n in cons:
            self._line(-term * (sp.Integer(1) if abs(n - 1) < 1e-12 else sp.Float(n, 17)), [], nm,
                       f"{comment} (consumes {nm})")

    def _line(self, user, reac, R, comment):
        L = "+".join(reac) or SOURCE
        if user.is_Number or (not user.free_symbols and user.is_number):
            # a constant rate, also when written with functions (e.g. 0.4*log(2)): Kintecus needs a number here -
            # a USER expression with no variables (S[USER;:(...)]) stops Kintecus with FATAL #999
            v = float(sp.N(user, 20)) if not user.is_Number else float(user)
            if not math.isfinite(v):
                raise Unsupported(f"rate constant is not finite ({user})")
            if v == 0 or (v < 0 and reac):
                return
            self._put(num(v), L, "", R, comment)     # v < 0 only on a signed source line
            return
        if user.has(DLY):                              # delay(): only the Lua script keeps the history
            if self.lua_rates_on:
                return self._lua_line(user, L, R, comment, "uses delay()")
            self.toomany.append(comment)                 # convert() rebuilds with Lua rates
            raise Unsupported("delay() needs a Lua rate (S[LUA;n])")
        vars_ = sorted({sym.name for sym in user.free_symbols})
        if len(vars_) > USER_MAX_VARS and self.lua_rates_on:
            return self._lua_line(user, L, R, comment, f"needs {len(vars_)} variables (> {USER_MAX_VARS})")
        if len(vars_) > USER_MAX_VARS:
            self.toomany.append(comment)
            raise Unsupported(f"rate term needs {len(vars_)} variables (> {USER_MAX_VARS})")
        body = kprint(user)
        if ulen(body) > USER_SAFE:
            # long expression: shortest form that fits; otherwise the shortest '^'-free form (long '^' expressions
            # are mis-evaluated silently; long '^'-free ones either evaluate correctly or stop with FATAL #999)
            # exact digits first ('^'-free forms are read correctly at any length, and the per-line evaluation check
            # catches the rest); rounded constants only when nothing exact fits - rounding can move a near-cancelling
            # denominator onto zero
            pref = [kprint(user, 17, True), kprint(user, 10, True), kprint(user, 10), kprint(user, 7, True),
                    kprint(user, 7)]
            for cand in pref:
                if ("^" not in cand or ulen(cand) <= USER_SAFE) and len(cand) <= USER_MAX_LEN:
                    body = cand
                    break
            else:
                body = min([body] + pref, key=len)
            if ulen(body) > USER_SAFE:
                self.long_lines.append((comment, ulen(body), vars_))
        if len(body) > USER_MAX_LEN and self.lua_rates_on:
            # only reached when no S[USER] form of this reaction fits (Lua is the last resort): one Lua rate for
            # the whole term, not split parts
            return self._lua_line(user, L, R, comment, f"is {len(body)} characters (> {USER_MAX_LEN})")
        if len(body) > USER_MAX_LEN:
            parts = split_rate(user)
            if SPLIT_LONG and len(parts) > 1:
                # rates add: the same reactants and products on several lines, each carrying part of the rate
                chunks, cur = [], []
                for t in parts:
                    trial = cur + [t]
                    if cur and len(kprint(sp.Add(*trial, evaluate=False))) > USER_MAX_LEN - 40:
                        chunks.append(sp.Add(*cur, evaluate=False)); cur = [t]
                    else:
                        cur = trial
                if cur:
                    chunks.append(sp.Add(*cur, evaluate=False))
                if len(chunks) > 1:
                    n0, nl0, nr0 = len(self.lines), len(self.long_lines), len(self.lua_rates)
                    try:
                        for k, ch in enumerate(chunks, 1):
                            self._line(ch, reac, R, f"{comment} (part {k}/{len(chunks)})")
                    except Unsupported:
                        del self.lines[n0:]; del self.long_lines[nl0:]; del self.lua_rates[nr0:]   # all or nothing
                        raise
                    self.flag("info", f"{comment}: rate is {len(body)} characters (> {USER_MAX_LEN}); written as "
                                      f"{len(chunks)} lines with the same reactants and products, each with part "
                                      f"of the rate (the parts add up to the rate)")
                    return
            if self.lua_rates_on:
                return self._lua_line(user, L, R, comment, f"is {len(body)} characters (> {USER_MAX_LEN})")
            self.overlong.append((comment, vars_))     # convert() retries with short names
            raise Unsupported(f"rate term is {len(body)} characters (> {USER_MAX_LEN})")
        line = f"{L}+S[USER;{','.join(vars_)}:({body})]==>{R}"
        if len(line) > LINE_MAX:
            if self.lua_rates_on:
                return self._lua_line(user, L, R, comment, f"line would be {len(line)} characters")
            self.overlong.append((comment, vars_))
            raise Unsupported(f"reaction line is {len(line)} characters")
        self._put("1", L, f"+S[USER;{','.join(vars_)}:({body})]", R, comment)

    def _put(self, k, L, mid, R, comment):
        """Append 'L<mid>==>R'. More than MAX_PRODUCTS product entries: the rest go on extra lines with the same rate
        and the reactants on both sides ('L<mid>==>L+P11+...'), so the reactants' net change is unchanged."""
        prods = R.split("+") if R else []
        if len(prods) <= MAX_PRODUCTS:
            self.lines.append((k, f"{L}{mid}==>{R}", comment))
            return
        reac = [] if L == SOURCE else L.split("+")
        room = MAX_PRODUCTS - len(reac)
        if room < 1:
            raise Unsupported(f"{len(prods)} products and {len(reac)} reactants (Kintecus: {MAX_PRODUCTS} products per line)")
        rest = prods[MAX_PRODUCTS:]
        chunks = ["+".join(prods[:MAX_PRODUCTS])] + ["+".join(reac + rest[i:i + room]) for i in range(0, len(rest), room)]
        for i, ch in enumerate(chunks, 1):
            line = f"{L}{mid}==>{ch}"
            if len(line) > LINE_MAX:
                raise Unsupported(f"reaction line is {len(line)} characters")
            self.lines.append((k, line, f"{comment} (products {i}/{len(chunks)})"))
        self.flag("info", f"{comment}: {len(prods)} products written on {len(chunks)} lines with the same rate "
                          f"(Kintecus: {MAX_PRODUCTS} products per line)")

    def _lua_line(self, user, L, R, comment, why):
        """'L+S[LUA;n]==>R': Kintecus takes the rate constant from the Lua script (step(K, 2, n)) and multiplies it by
        the reactant concentrations, as for S[USER]. The expression is printed into the script by build_lua."""
        LuaPrinter(self).doprint(user)           # fails here (Unsupported) if the rate cannot be written in Lua
                                                 # (a throwaway index map: build_lua numbers the species)
        self.lua_rates.append((user, comment))
        n = len(self.lua_rates)
        self._put("1", L, f"+S[LUA;{n}]", R, f"{comment} (rate constant from the Lua script, S[LUA;{n}])")
        self.flag("info", f"{comment}: USER rate {why}; written as S[LUA;{n}] (rate constant computed by the Lua "
                          f"script during the integration, Kintecus build 2026-12-08b or later)")

    def stoich(self, r):
        """Gross stoichiometry {sid: n} for reactants and products."""
        out = []
        for lst in (r.getListOfReactants(), r.getListOfProducts()):
            d = {}
            for sr in lst:
                sid = sr.getSpecies()
                if sr.isSetStoichiometryMath():
                    e = MathConv(self.resolver())(sr.getStoichiometryMath().getMath())
                    if not e.is_number:                     # exp(1) and the like are numbers too (2026-12-27)
                        raise Unsupported("non-constant stoichiometryMath")
                    st = float(e)
                else:
                    st = sr.getStoichiometry() if (sr.isSetStoichiometry() or self.m.getLevel() < 3) else 1.0
                    if sr.isSetId() and (sr.getId() in self.arule or sr.getId() in self.rrule):
                        raise Unsupported("variable stoichiometry")
                d[sid] = d.get(sid, 0.0) + st
            out.append(d)
        return out

    def is_dyn(self, sid):
        return sid in self.kspec and not self.spec[sid].getBoundaryCondition() and not self.spec[sid].getConstant()

    def convert_reaction(self, r):
        rid = r.getId()
        if not r.isSetKineticLaw() or not r.getKineticLaw().isSetMath():
            raise Unsupported("no kinetic law")
        kl = r.getKineticLaw()
        local = {}
        for p in list(kl.getListOfParameters()) + list(getattr(kl, "getListOfLocalParameters", lambda: [])()):
            local[p.getId()] = p.getValue()
        mc = MathConv(self.resolver(local), self.switch)
        v = mc(kl.getMath())            # substance / time
        if mc.used_step:
            self.flag("info", f"{rid}: piecewise/conditional rate encoded with abs()-based step functions")
        reac, prod = self.stoich(r)
        reac = {s: n for s, n in reac.items() if self.is_dyn(s)}
        prod = {s: n for s, n in prod.items() if self.is_dyn(s)}
        net = {s: prod.get(s, 0) - reac.get(s, 0) for s in set(reac) | set(prod)}
        if not any(abs(n) > 0 for n in net.values()):
            return
        vol = lambda s: self.vol(self.spec[s].getCompartment())
        groups = {}
        for s in sorted(set(reac) | set(prod)):          # sorted: the same deck on every run (no hash order)
            groups.setdefault(vol(s), []).append(s)
        terms = self.split_terms(v)
        for V, members in groups.items():
            if not any(abs(net[s]) > 0 for s in members):
                continue
            lhs = [(self.kname[s], reac[s]) for s in members if s in reac]
            rhs = [(self.kname[s], prod[s]) for s in members if s in prod]
            allowed = frozenset(self.kname[s] for s in self.reacting_ids if vol(s) == V)
            if DIV_MODE.startswith("split") and len(terms) > 1 and self._any_singular(terms, lhs, rhs) == len(terms):
                # e.g. lin-log kinetics J*(1 + e1*log(S/S0) + ...): no term is proportional to the species it
                # consumes; write the whole rate once, signed (1 + number of species lines, not one per term)
                self._whole_signed(v / sp.Float(V, 17), lhs, rhs,
                                   f"{rid}" + (f" (volume {num(V)})" if len(groups) > 1 else ""))
                continue
            for i, tm in enumerate(terms):
                self.emit(tm / sp.Float(V, 17), lhs, rhs,
                          f"{rid}" + (f" term {i+1}/{len(terms)}" if len(terms) > 1 else "") +
                          (f" (volume {num(V)})" if len(groups) > 1 else ""), allowed)

    def _native_time(self):
        """KIN_NATIVE_TIME (default on): USER functions read Kintecus's own TIME (2026-11-23e build on; earlier builds read 0 or the last output time) instead of the
        pseudo-species TIME_ (source==>TIME_ at k=1, so [TIME_] = t); no TIME_ line or species is written."""
        pat = re.compile(r"(?<![A-Za-z0-9_])cTIME_(?![A-Za-z0-9_])")
        n = sum(1 for _, rx, _ in self.lines if pat.search(rx))
        self.lines = [(k, pat.sub("TIME", rx), c) for k, rx, c in self.lines]
        if n and not getattr(self, "_native_flagged", False):
            self._native_flagged = True
            self.flag("info", f"time read as Kintecus TIME in {n} USER line(s) (no TIME_ pseudo-species)")

    def _retry_unmerged(self, fn, what):
        """Run one conversion; if it fails with merged opposite-sign terms (a merged rate can grow past the line
        length once divided by its reactants), undo its lines and flags and convert it again term by term.
        With S[LUA] rates on (convert() rebuild), Lua is the last resort: both S[USER] forms are tried first."""
        lua = self.lua_rates_on
        n_l, n_f, n_o, n_r = len(self.lines), len(self.flags), len(self.ofiles), len(self.lua_rates)
        self.lua_rates_on = False
        try:
            err = self._try_merged_unmerged(fn, what)
            if err is not None and lua:
                del self.lines[n_l:]; del self.flags[n_f:]; del self.ofiles[n_o:]; del self.lua_rates[n_r:]
                self.lua_rates_on = True
                err = self._try_merged_unmerged(fn, what)
        finally:
            self.lua_rates_on = lua
        if err is not None:
            self.flag("blocker", f"{what} not converted ({err})")

    def _try_merged_unmerged(self, fn, what):
        n_l, n_f, n_o, n_r = len(self.lines), len(self.flags), len(self.ofiles), len(self.lua_rates)
        try:
            fn()
            return None
        except Unsupported as ex:
            err = ex
            del self.lua_rates[n_r:]         # S[LUA;n] lines of a failed conversion are gone with its lines
        if MERGE_OPPOSITE and not getattr(self, "_nomerge", False):
            del self.lines[n_l:]; del self.flags[n_f:]; del self.ofiles[n_o:]; del self.lua_rates[n_r:]
            self._nomerge = True
            try:
                fn()
                self.flag("info", f"{what}: converted term by term (merged rate too long: {err})")
                return None
            except Unsupported as ex2:
                err = ex2
            finally:
                self._nomerge = False
        return err

    def convert_rate_rules(self):
        for var, rule in self.rrule.items():
            self._retry_unmerged(lambda: self._convert_rate_rule(var, rule), f"rate rule for '{var}'")

    def _convert_rate_rule(self, var, rule):
        if True:
            if True:
                if var in self.time_rule:        # y = f(t): dy/dt = f'(t)
                    base = self.resolver()          # other rules of time are written out, not taken as states: in
                    def full(n):            # b = a, a = time the derivative of b is 1 (Test Suite 01393)
                        if n in self.time_rule and n != var:
                            return MathConv(full, None)(self.rrule[n].getMath())
                        return base(n)
                    y = MathConv(full, None)(rule.getMath())
                    if not RELEASED and (y.has(sp.floor) or y.has(sp.ceiling) or _jumps(y, self.t_end)):
                        raise Unsupported(f"'{var}' jumps to a new value at some time")   # a jump has no derivative
                    f = sp.diff(y, sp.Symbol("cTIME_"))
                    if f.has(sp.Derivative) or f.has(sp.Subs):
                        raise Unsupported(f"no closed-form derivative of the rule for '{var}'")
                else:
                    f = MathConv(self.resolver(), self.switch)(rule.getMath())
                if var in self.spec:
                    s = self.spec[var]
                    if s.getHasOnlySubstanceUnits():
                        f = f / self.vol(s.getCompartment())
                    name = self.kname[var]
                elif var in self.pseudo:
                    name = self.kname[var]
                else:
                    raise Unsupported("rate rule target unknown")
                vol_ok = frozenset(self.kname[x] for x in self.reacting_ids)
                for i, tm in enumerate(self.split_terms(f)):
                    self.emit(tm, [], [(name, 1)], f"rate rule d{var}/dt term {i+1}", vol_ok)

    # profiles --------------------------------------------------------------------
    @staticmethod
    def grid(times):
        fr = [Fraction(t).limit_denominator(10 ** 6) for t in times if t > 0]
        if not fr:
            return None
        g = fr[0]
        for f in fr[1:]:
            g = Fraction(math.gcd(g.numerator * f.denominator, f.numerator * g.denominator),
                         g.denominator * f.denominator)
        return float(g)

    @staticmethod
    def pair_rows(pairs):
        """Constant File as Time/value pairs (Kintecus build 2026-11-03): header line with 'Time', pairs, END."""
        return [["Time(s)", "Concentrations"]] + [[num(t), num(v)] for t, v in pairs] + [["END", ""]]

    @staticmethod
    def is_pair_file(o):
        return bool(o["rows"]) and "TIME" in str(o["rows"][0][0]).upper()

    def use_pairs(self):
        """time/value pairs for the next profile: pair format chosen and fewer than PAIR_FILES_MAX pair files so far
        (Kintecus holds 50 pair files); later profiles fall back to the spacing format."""
        return PROFILE_FORMAT == "pairs" and sum(1 for o in self.ofiles if self.is_pair_file(o)) < PAIR_FILES_MAX

    def pair_profile(self, tgt, evs, reacting, incs, sets, name, fn, t_end, col7):
        """Time-event changes of one target as Time/value pairs: -ADD (doses on a reacting species) or -SET
        (absolute values; also every non-reacting species/parameter, whose initial value stays in SPECIES.DAT)."""
        evs = [e for e in evs if e[0] <= t_end]
        if reacting and incs:
            acc = {}
            for t, d in incs:
                if t <= t_end:
                    acc[t] = acc.get(t, 0.0) + d
            pairs, kind = [(t, d) for t, d in sorted(acc.items()) if d != 0], "-ADD"
        elif reacting:
            last = {}
            for t, v in sorted(sets):
                if t <= t_end:
                    last[t] = v
            pairs, kind = sorted(last.items()), "-SET"
        else:
            cur = self.init.get(tgt)
            last = {}
            for t, ast, _ in evs:
                e = MathConv(self.resolver())(ast)
                if not e.is_Number:
                    e = e.subs(sp.Symbol("c" + name), cur)
                    if not e.is_Number:
                        raise Unsupported("assigned value depends on dynamic state")
                cur = float(e)
                if tgt in self.spec and self.spec[tgt].getHasOnlySubstanceUnits():
                    cur /= self.vol(self.spec[tgt].getCompartment())
                last[t] = cur
            pairs, kind = sorted(last.items()), "-SET"
        if not pairs:
            self.flag("info", f"events leave '{tgt}' unchanged; no profile written")
            return True
        if len(pairs) > PAIR_MAX:
            return False                    # more than Kintecus holds: the caller writes the spacing format
        # a pair at t = 0 is applied at the start (time > 0 events); 11-03 build: a pair between 0 and the starting
        # integration time (1e-12, say) is never applied
        pairs = [(max(t, 0.0), v) for t, v in pairs]
        self.ofiles.append({"filename": fn, "rows": self.pair_rows(pairs)})
        col7[tgt] = fn + kind
        self.flag("info", f"time event(s) on '{tgt}' encoded as time/value pairs in {fn} ({kind[1:]})")
        return True

    def build_events(self, t_end):
        """Return {sbml_target: (filename_on_disk, col7_reference)} and write profile rows."""
        col7 = {}
        by_target = {}
        for ev in self.events:
            for tgt, ast in ev["assign"].items():
                by_target.setdefault(tgt, []).append((ev["t"], ast, ev["id"]))
        for tgt, evs in by_target.items():
            try:
                if tgt in self.comp:
                    raise Unsupported("assignment to a compartment")
                if tgt not in self.spec and tgt not in self.pseudo:
                    raise Unsupported("target is not a species or parameter")
                evs.sort(key=lambda x: x[0])
                times = [t for t, _, _ in evs if t <= t_end]
                if not times:
                    continue
                # rate-rule variables are Kintecus species integrated by their own lines: dosed like reacting ones
                reacting = (tgt in self.spec and tgt in self.reacting) or tgt in self.rrule
                name = self.kname[tgt]
                fn = f"EV_{name}"[:20].upper() + ".TXT"
                if reacting:
                    sym = sp.Symbol("c" + name)
                    incs, sets = [], []
                    for t, ast, _ in evs:
                        e = MathConv(self.resolver())(ast)
                        if tgt in self.spec and self.spec[tgt].getHasOnlySubstanceUnits():
                            e = e / self.vol(self.spec[tgt].getCompartment())
                        d = sp.simplify(e - sym)
                        if not d.is_Number and d.free_symbols == {sym}:
                            # X + dose written through volumes: (dose/V + X/V)*V leaves X*(1 - 1.0000000000000002)
                            dd = sp.expand(d)
                            k1 = dd.coeff(sym, 1)
                            if k1.is_Number and abs(float(k1)) < 1e-12 and not dd.coeff(sym, 0).free_symbols:
                                d = dd.coeff(sym, 0)
                        if d.is_Number:
                            incs.append((t, float(d)))
                        elif e.is_Number:
                            sets.append((t, float(e)))
                        else:
                            raise Unsupported("assigned value depends on other dynamic species")
                    if sets and incs:
                        raise Unsupported("mixes absolute and incremental assignments")
                    if incs and all(d == 0 for _, d in incs):
                        self.flag("info", f"events add 0 to '{tgt}'; no profile written")
                        continue
                if self.use_pairs() and self.pair_profile(tgt, evs, reacting, incs if reacting else [],
                                                          sets if reacting else [], name, fn, t_end, col7):
                    continue
                dt = self.grid(times + [t_end])
                if dt is not None and t_end / dt + 2 <= PROF_MAX:
                    n = int(round(t_end / dt)) + 1
                else:
                    # the profile runs once (negative spacing) and then holds its last value, so it only has to
                    # reach just past the last event: spacing from the event times alone (pinned and -ADD profiles;
                    # -ADD ends with a 0 entry, so the re-applied last entry adds nothing)
                    dt = self.grid(times)
                    if dt is None or max(times) / dt + 3 > PROF_MAX:
                        raise Unsupported(f"event times need more than {PROF_MAX:,} profile points")
                    n = int(round(max(times) / dt)) + 2
                if not reacting:
                    # pinned piecewise-constant profile: value k applies on ((k-1)dt, k dt]
                    cur = self.init.get(tgt)
                    vals, ei = [], 0
                    for k in range(1, n + 1):
                        lo = (k - 1) * dt
                        while ei < len(evs) and evs[ei][0] <= lo + 1e-12 * max(1, t_end):
                            e = MathConv(self.resolver())(evs[ei][1])
                            if not e.is_Number:
                                e = e.subs(sp.Symbol("c" + name), cur)
                                if not e.is_Number:
                                    raise Unsupported("assigned value depends on dynamic state")
                            cur = float(e)
                            if tgt in self.spec and self.spec[tgt].getHasOnlySubstanceUnits():
                                cur /= self.vol(self.spec[tgt].getCompartment())
                            ei += 1
                        vals.append(cur)
                    self.ofiles.append({"filename": fn, "rows": [[num(-dt)]] + [[num(v)] for v in vals]})
                    col7[tgt] = fn
                else:
                    # reacting species: -ADD for increments (X + c), -SET when every grid point is an event
                    if incs:
                        vals = [0.0] * n
                        for t, d in incs:
                            vals[int(round(t / dt))] += d
                        if vals[-1] != 0:
                            vals.append(0.0)       # Kintecus keeps re-applying the last -ADD entry after the profile ends
                        self.ofiles.append({"filename": fn, "rows": [[num(-dt)]] + [[num(v)] for v in vals]})
                        col7[tgt] = fn + "-ADD"
                    else:
                        sets.sort()
                        if len(sets) == 1 and sets[0][0] > 0:
                            g, vals = sets[0][0], [self.init.get(tgt, 0.0), sets[0][1]]
                        else:
                            g = self.grid([t for t, _ in sets])
                            ks = [int(round(t / g)) for t, _ in sets]
                            if g is None or ks != list(range(1, len(ks) + 1)):
                                raise Unsupported("absolute assignments at irregular times on a reacting species")
                            vals = [self.init.get(tgt, 0.0)] + [v for _, v in sets]
                        self.ofiles.append({"filename": fn, "rows": [[num(-g)]] + [[num(v)] for v in vals]})
                        col7[tgt] = fn + "-SET"
                        if len(vals) * g <= t_end:
                            self.flag("partial", f"'{tgt}': Kintecus V2027 re-applies the last -SET value every "
                                                 f"{num(g)} time units after the profile ends (from t={num(len(vals) * g)}); "
                                                 f"the SBML sets it once")
                self.flag("info", f"time event(s) on '{tgt}' encoded as Constant File {fn}")
            except Unsupported as ex:
                self.flag("blocker", f"event assignment to '{tgt}' not converted ({ex})")
        if len(self.ofiles) > 10:
            self.flag("partial", f"{len(self.ofiles)} profile files exceed the GUI's 10 O_ file limit")
        return col7


    # Lua events (KIN_LUA_EVENTS) ---------------------------------------------------
    def lua_num(self, v):
        v = float(v)
        if math.isnan(v):
            return "(0/0)"
        if math.isinf(v):
            return "math.huge" if v > 0 else "(-math.huge)"
        out = repr(v)
        return f"({out})" if v < 0 else out

    def lua_state(self, sid):
        """Lua expression for the SBML value of a Kintecus state: C[ix[k]] (minus its shift)."""
        k = self.lua_ix.setdefault(self.kname[sid], len(self.lua_ix) + 1)
        sh = self.offset.get(sid)
        return f"(C[ix[{k}]] - {self.lua_num(sh)})" if sh else f"C[ix[{k}]]"

    def lua_name(self, name, depth):
        if name in self.arule:
            if depth > 50:
                raise Unsupported("assignment rule recursion")
            return "(" + self.lua_expr(self.arule[name].getMath(), depth + 1) + ")"
        if name in self.spec:
            s = self.spec[name]
            if name in self.kname and (name in self.varying or name in self.lua_targets or name in self.rrule):
                e = self.lua_state(name)
            else:
                v0 = self.init.get(name)
                if v0 is None:
                    v0 = (s.getInitialConcentration() if s.isSetInitialConcentration() else
                          s.getInitialAmount() / self.vol(s.getCompartment()) if s.isSetInitialAmount() else 0.0)
                e = self.lua_num(v0)
            return f"({e} * {self.lua_num(self.vol(s.getCompartment()))})" if s.getHasOnlySubstanceUnits() else e
        if name in self.pseudo:
            return self.lua_state(name)
        if name in self.par:
            v = self.init.get(name, self.par[name].getValue())
            if v is None or not math.isfinite(float(v)):
                raise Unsupported(f"parameter '{name}' has no finite value")
            return self.lua_num(v)
        if name in self.comp:
            if name in self.lua_targets:
                raise Unsupported(f"event changes compartment '{name}'")
            return self.lua_num(self.vol(name))
        raise Unsupported(f"symbol '{name}' in an event")

    def lua_expr(self, n, depth=0):
        """libSBML AST -> Lua expression (numbers and booleans); C = K.conc, t = K.time."""
        T = n.getType()
        L = libsbml
        kids = [self.lua_expr(n.getChild(i), depth) for i in range(n.getNumChildren())]
        bin_ops = {L.AST_RELATIONAL_LT: "<", L.AST_RELATIONAL_GT: ">", L.AST_RELATIONAL_LEQ: "<=",
                   L.AST_RELATIONAL_GEQ: ">=", L.AST_RELATIONAL_EQ: "==", L.AST_RELATIONAL_NEQ: "~="}
        fun1 = {L.AST_FUNCTION_ABS: "math.abs", L.AST_FUNCTION_EXP: "math.exp", L.AST_FUNCTION_LN: "math.log",
                L.AST_FUNCTION_FLOOR: "math.floor", L.AST_FUNCTION_CEILING: "math.ceil", L.AST_FUNCTION_SIN: "math.sin",
                L.AST_FUNCTION_COS: "math.cos", L.AST_FUNCTION_TAN: "math.tan", L.AST_FUNCTION_ARCSIN: "math.asin",
                L.AST_FUNCTION_ARCCOS: "math.acos", L.AST_FUNCTION_ARCTAN: "math.atan"}
        if T in (L.AST_INTEGER,):
            return self.lua_num(n.getInteger())
        if T in (L.AST_REAL, L.AST_REAL_E):
            return self.lua_num(n.getReal())
        if T == L.AST_RATIONAL:
            return self.lua_num(n.getNumerator() / n.getDenominator())
        if T == L.AST_NAME_TIME:
            return "t"
        if T == L.AST_NAME_AVOGADRO:
            return self.lua_num(6.02214179e23)
        if T == L.AST_NAME:
            return self.lua_name(n.getName(), depth)
        if T == L.AST_CONSTANT_PI:
            return "math.pi"
        if T == L.AST_CONSTANT_E:
            return "math.exp(1)"
        if T == L.AST_CONSTANT_TRUE:
            return "true"
        if T == L.AST_CONSTANT_FALSE:
            return "false"
        if T == L.AST_PLUS:
            return "(" + " + ".join(kids) + ")" if kids else "0"
        if T == L.AST_MINUS:
            return f"(-{kids[0]})" if len(kids) == 1 else f"({kids[0]} - {kids[1]})"
        if T == L.AST_TIMES:
            return "(" + " * ".join(kids) + ")" if kids else "1"
        if T == L.AST_DIVIDE:
            return f"({kids[0]} / {kids[1]})"
        if T in (L.AST_POWER, L.AST_FUNCTION_POWER):
            return f"({kids[0]} ^ {kids[1]})"
        if T == L.AST_FUNCTION_ROOT:
            return f"({kids[1]} ^ (1 / {kids[0]}))" if len(kids) == 2 else f"math.sqrt({kids[0]})"
        if T == L.AST_FUNCTION_LOG:
            return f"(math.log({kids[1]}) / math.log({kids[0]}))" if len(kids) == 2 else f"math.log({kids[0]}, 10)"
        if T in fun1:
            return f"{fun1[T]}({kids[0]})"
        if T == L.AST_FUNCTION_SINH:
            return f"((math.exp({kids[0]}) - math.exp(-{kids[0]})) / 2)"
        if T == L.AST_FUNCTION_COSH:
            return f"((math.exp({kids[0]}) + math.exp(-{kids[0]})) / 2)"
        if T == L.AST_FUNCTION_TANH:
            return f"(1 - 2 / (math.exp(2 * {kids[0]}) + 1))"
        g = lambda name: getattr(L, name, -99)          # the other MathML functions (2026-12-27)
        x = kids[0] if kids else ""
        ch, sh = f"((math.exp({x}) + math.exp(-{x})) / 2)", f"((math.exp({x}) - math.exp(-{x})) / 2)"
        ash = lambda z: f"math.log({z} + math.sqrt({z}^2 + 1))"
        ach = lambda z: f"math.log({z} + math.sqrt({z}^2 - 1))"
        ath = lambda z: f"(math.log((1 + {z}) / (1 - {z})) / 2)"
        more = {g("AST_FUNCTION_SEC"): f"(1 / math.cos({x}))", g("AST_FUNCTION_CSC"): f"(1 / math.sin({x}))",
                g("AST_FUNCTION_COT"): f"(1 / math.tan({x}))", g("AST_FUNCTION_SECH"): f"(1 / {ch})",
                g("AST_FUNCTION_CSCH"): f"(1 / {sh})", g("AST_FUNCTION_COTH"): f"({ch} / {sh})",
                g("AST_FUNCTION_ARCSEC"): f"math.acos(1 / {x})", g("AST_FUNCTION_ARCCSC"): f"math.asin(1 / {x})",
                g("AST_FUNCTION_ARCCOT"): f"math.atan(1 / {x})", g("AST_FUNCTION_ARCSINH"): ash(x),
                g("AST_FUNCTION_ARCCOSH"): ach(x), g("AST_FUNCTION_ARCTANH"): ath(x),
                g("AST_FUNCTION_ARCSECH"): ach(f"(1 / {x})"), g("AST_FUNCTION_ARCCSCH"): ash(f"(1 / {x})"),
                g("AST_FUNCTION_ARCCOTH"): ath(f"(1 / {x})")}
        if T in more and x:
            return more[T]
        if T == g("AST_FUNCTION_QUOTIENT") and len(kids) == 2:
            return f"(({x} / {kids[1]}) >= 0 and math.floor({x} / {kids[1]}) or math.ceil({x} / {kids[1]}))"
        if T == g("AST_FUNCTION_REM") and len(kids) == 2:
            return f"math.fmod({x}, {kids[1]})"
        if T == g("AST_LOGICAL_IMPLIES") and len(kids) == 2:
            return f"((not {x}) or {kids[1]})"
        if T == g("AST_FUNCTION_FACTORIAL") and n.getChild(0).getType() == L.AST_INTEGER:
            return self.lua_num(math.factorial(n.getChild(0).getInteger()))
        if T == L.AST_RELATIONAL_EQ and n.getNumChildren() == 2 and any(
                n.getChild(i).getType() == L.AST_NAME_TIME for i in (0, 1)):
            # time == x holds only at a call that lands on x (libRoadRunner likewise fires it only when one of
            # its steps lands on x); the call times can carry a 1e-9 hair, so allow 1e-7 relative
            other = kids[1] if n.getChild(0).getType() == L.AST_NAME_TIME else kids[0]
            return f"(math.abs(t - {other}) <= 1e-7 * math.max(1, math.abs({other})))"
        if T in bin_ops:
            if len(kids) == 2:
                return f"({kids[0]} {bin_ops[T]} {kids[1]})"
            return "(" + " and ".join(f"({a} {bin_ops[T]} {b})" for a, b in zip(kids, kids[1:])) + ")"
        if T == L.AST_LOGICAL_AND:
            return "(" + " and ".join(kids) + ")" if kids else "true"
        if T == L.AST_LOGICAL_OR:
            return "(" + " or ".join(kids) + ")" if kids else "false"
        if T == L.AST_LOGICAL_NOT:
            return f"(not {kids[0]})"
        if T == L.AST_LOGICAL_XOR:
            if not kids:
                return "false"
            return "(" + " ~= ".join(f"(not not {k})" for k in kids) + ")"
        if T == L.AST_FUNCTION_PIECEWISE:
            return "pw(" + ", ".join(kids) + ")"
        if T == getattr(L, "AST_FUNCTION_MAX", -1):
            return "math.max(" + ", ".join(kids) + ")"
        if T == getattr(L, "AST_FUNCTION_MIN", -1):
            return "math.min(" + ", ".join(kids) + ")"
        raise Unsupported(f"'{libsbml.formulaToL3String(n)[:60]}' in an event")

    def build_lua(self):
        """Write EVENTS.LUA: every SBML event of the model, checked each time Kintecus calls the script
        (icall = 1, every <spacing> time units, set by the pack builder in the -LUA switch)."""
        self.lua_ix = {}
        evs = []
        for e in self.lua_events:
            eid = e.getId() or f"event{len(evs) + 1}"
            try:
                if not e.isSetTrigger() or e.getTrigger().getMath() is None:
                    raise Unsupported("event without trigger")
                trig = self.lua_expr(e.getTrigger().getMath())
                delay = self.lua_expr(e.getDelay().getMath()) if e.isSetDelay() and e.getDelay().getMath() else None
                vals, sets = [], []
                for a in e.getListOfEventAssignments():
                    v = a.getVariable()
                    if a.getMath() is None:
                        continue
                    if v in self.comp:
                        raise Unsupported(f"event changes compartment '{v}'")
                    if v in self.arule:
                        raise Unsupported(f"event target '{v}' has an assignment rule")
                    if v not in self.kname or not (v in self.spec or v in self.pseudo):
                        raise Unsupported(f"event target '{v}' is not a Kintecus state")
                    vals.append(self.lua_expr(a.getMath()))
                    k = self.lua_ix.setdefault(self.kname[v], len(self.lua_ix) + 1)
                    w = f"v[{len(vals)}]"
                    if v in self.spec and self.spec[v].getHasOnlySubstanceUnits():
                        w = f"{w} / {self.lua_num(self.vol(self.spec[v].getCompartment()))}"
                    if self.offset.get(v):
                        w = f"{w} + {self.lua_num(self.offset[v])}"
                    sets.append((k, w, v))
                trg = e.getTrigger()
                pri = self.lua_expr(e.getPriority().getMath()) if e.isSetPriority() and e.getPriority().isSetMath() \
                    else None
                evs.append(dict(id=eid, trig=trig, delay=delay, vals=vals, sets=sets, priority=pri,
                                from_false=trg.isSetInitialValue() and not trg.getInitialValue(),
                                at_trigger=e.getUseValuesFromTriggerTime() if e.isSetUseValuesFromTriggerTime() else True,
                                persistent=trg.getPersistent() if trg.isSetPersistent() else True))
            except Unsupported as ex:
                self.flag("blocker", f"event '{eid}' not converted to Lua ({ex})")
        if not evs:
            self.lua_events = []
            if not self.lua_rates:
                return
        # S[LUA;n] rate constants, printed with the same species numbering (event species first, so a script
        # without rates is unchanged)
        pr = LuaPrinter(self, self.lua_ix)
        rates = [(pr.doprint(u), c) for u, c in self.lua_rates]
        if not evs:
            return self.build_lua_rates(rates)
        names = sorted(self.lua_ix, key=self.lua_ix.get)
        # trigger values at t = 0 from the deck's initial values (Kintecus first calls the script at the first
        # Lua time, so init(K) cannot see t = 0)
        c0 = {r[0]: float(r[1]) for r in self.species_rows}
        C = [None] + [c0.get(n, 0.0) for n in names]

        def _pw(*a):
            for k in range(0, len(a) - 1, 2):
                if a[k + 1]:
                    return a[k]
            return a[-1] if len(a) % 2 == 1 else float("nan")
        prev0 = []
        for e in evs:
            py = re.sub(r"C\[ix\[(\d+)\]\]", r"C[\1]", e["trig"].replace("~=", "!=").replace("^", "**")
                        .replace("math.huge", "float('inf')"))
            py = re.sub(r"math\.log\(([^()]*), 10\)", r"math.log10(\1)", py)
            try:
                prev0.append(bool(eval(py, {"math": math, "pw": _pw}, {"t": 0.0, "C": C})))
            except Exception:
                prev0.append(None)
        L = ["--[[",
             f" {LUA_FILE} : the SBML events of {self.m.getId() or 'this model'} for Kintecus",
             " (written by sbml2kin_batch.py; run with -LUA:EVENTS.LUA:<spacing>, Kintecus Lua build 2026-11-29c or later)",
             " --",
             " Kintecus calls step(K, 1, 0) every <spacing> time units (the -LUA switch). Each call evaluates every",
             " event trigger from the current concentrations; an event fires when its trigger turns from false",
             " to true, so it fires at the first call after the SBML firing time (within one Lua spacing).",
             " Assigned values are taken at trigger time unless the SBML says otherwise; delayed events wait",
             " in a queue. Concentrations are K.conc[i]; shifted states (value + shift) are converted here.",
             " With -LUA:EVENTS.LUA:EV Kintecus instead asks step(K, 4, 0) after each step whether an event is due,",
             " narrows the step down to the firing time, and calls step(K, 1, 0) there; step(K, 5, 0) marks an",
             " accepted step with no event.",
             "]]",
             "local NAMES = { " + ", ".join(f'"{n}"' for n in names) + " }",
             "local ix = {}                 -- ix[k] = number of species NAMES[k] (set in init)",
             "local prev = nil              -- trigger values at the previous call",
             "local PREV0 = { " + ", ".join("nil" if v is None else str(v).lower() for v in prev0) +
             " }   -- trigger values at t = 0 (from the initial values)",
             "local queue = {}              -- delayed events: { t = firing time, e = event, v = values or nil }",
             "local function pw(...)        -- SBML piecewise(value1, cond1, value2, cond2, ..., otherwise)",
             "  local n, a = select('#', ...), { ... }",
             "  for k = 1, n - 1, 2 do if a[k + 1] then return a[k] end end",
             "  if n % 2 == 1 then return a[n] end",
             "  return 0 / 0",
             "end",
             "local EV = {}"]
        if rates:
            L[L.index("]]")] = "\n".join(self.lua_rate_doc() + ["]]"])
            L += self.lua_rate_defs(rates)
        for i, e in enumerate(evs, 1):
            L.append(f"-- event {i}: {e['id']}")
            L.append(f"EV[{i}] = {{ at_trigger = {str(e['at_trigger']).lower()}, persistent = {str(e['persistent']).lower()} }}")
            L.append(f"EV[{i}].trig = function(t, C) return {e['trig']} end")
            if e["delay"]:
                L.append(f"EV[{i}].delay = function(t, C) return {e['delay']} end")
            if e["priority"]:
                L.append(f"EV[{i}].priority = function(t, C) return {e['priority']} end")
            L.append(f"EV[{i}].vals = function(t, C) return {{ " + ", ".join(e["vals"]) + " } end")
            body = "; ".join(f"C[ix[{k}]] = {w}" for k, w, _ in e["sets"])
            L.append(f"EV[{i}].apply = function(C, v) {body} end")
        L += ["function init(K)                 -- once, with the initial values: species numbers, triggers at t = 0",
              "  for k, nm in ipairs(NAMES) do",
              "    ix[k] = K.idx[nm]",
              "    if not ix[k] then error('species ' .. nm .. ' is not in the model') end",
              "  end",
              "  prev = {}                          -- t = 0 events are already in the initial values",
              "  for i, e in ipairs(EV) do",
              "    if PREV0[i] ~= nil then prev[i] = PREV0[i] else prev[i] = e.trig(K.time, K.conc) end",
              "  end",
              "end",
              "function step(K, icall, irxn)",
              ("  if icall == 2 then return rate(K, irxn) end   -- S[LUA;n] rate constant (K is not changed)" if rates else
               "  if icall == 2 then error(string.format('no rate is defined in this script for S[LUA;%d]', irxn)) end"),
              "  if icall == 4 or icall == 5 then      -- -LUA:script:EV: Kintecus locates the events itself",
              "    local t, C = K.time + 1e-9 * math.max(1, math.abs(K.time)), K.conc",
              "    if prev == nil then init(K) end",
              "    if icall == 5 then                  -- accepted step, no event: remember the trigger values",
              *(["      rec(K)                            -- accepted state: kept for delay()"] if rates else []),
              "      for i, e in ipairs(EV) do",
              "        local now = e.trig(t, C)",
              "        if not now and not e.persistent then",
              "          for q = #queue, 1, -1 do if queue[q].e == i then table.remove(queue, q) end end",
              "        end",
              "        prev[i] = now",
              "      end",
              "      return 0",
              "    end",
              "    for i, e in ipairs(EV) do         -- icall = 4: is an event due at K.time? (K is not changed)",
              "      if e.trig(t, C) and not prev[i] then return 1 end",
              "    end",
              "    for _, q in ipairs(queue) do",
              "      if t >= q.t - 1e-12 * math.max(1, math.abs(q.t)) then return 1 end",
              "    end",
              "    return 0",
              "  end",
              "  if icall ~= 1 then return 0 end",
              "  -- a hair past K.time: a call exactly at t = 50 counts as past 50 for a trigger t > 50",
              "  local t, C = K.time + 1e-9 * math.max(1, math.abs(K.time)), K.conc",
              "  if prev == nil then init(K) return 0 end",
              "  if t <= 0 then return 0 end         -- a call at t = 0 changes nothing",
              "  local changed = 0",
              "  local k = 1                           -- delayed events now due",
              "  while k <= #queue do",
              "    local q = queue[k]",
              "    if t >= q.t - 1e-12 * math.max(1, math.abs(q.t)) then",
              "      local e = EV[q.e]",
              "      e.apply(C, q.v or e.vals(t, C)); changed = 1",
              "      table.remove(queue, k)",
              "    else",
              "      k = k + 1",
              "    end",
              "  end",
              "  for pass = 1, 20 do                   -- an assignment can trigger another event at the same time",
              "    local fire = {}",
              "    for i, e in ipairs(EV) do",
              "      local now = e.trig(t, C)",
              "      if now and not prev[i] then fire[#fire + 1] = i end",
              "      if not now and not e.persistent then  -- a non-persistent event is cancelled",
              "        for q = #queue, 1, -1 do if queue[q].e == i then table.remove(queue, q) end end",
              "      end",
              "      prev[i] = now",
              "    end",
              "    if #fire == 0 then break end",
              "    local todo = {}                     -- values of all events fired now, taken before any is applied",
              "    for _, i in ipairs(fire) do",
              "      local e = EV[i]",
              "      local d = e.delay and e.delay(t, C) or 0",
              "      if d > 0 then",
              "        queue[#queue + 1] = { t = t + d, e = i, v = e.at_trigger and e.vals(t, C) or nil }",
              "      else",
              "        todo[#todo + 1] = { i, e.vals(t, C) }",
              "      end",
              "    end",
              "    for _, x in ipairs(todo) do EV[x[1]].apply(C, x[2]); changed = 1 end",
              "  end",
              *(["  rec(K)                                -- state after any events: kept for delay()"] if rates else []),
              "  return changed",
              "end"]
        if any(e["priority"] for e in evs):
            # events with priorities (2026-12-27): due events run one at a time, highest priority first, and the
            # triggers are looked at again after each one (SBML L3); equal priorities are drawn at random
            a, b = L.index("  local k = 1                           -- delayed events now due"), \
                L.index("  return changed")
            tail = [x for x in L[a:b] if x.startswith("  rec(K)")]
            L[a:b] = [
                "  local due = {}                        -- events to run now: { e = event, v = values or nil }",
                "  for q = #queue, 1, -1 do",
                "    if t >= queue[q].t - 1e-12 * math.max(1, math.abs(queue[q].t)) then",
                "      table.insert(due, 1, queue[q]); table.remove(queue, q)",
                "    end",
                "  end",
                "  for pass = 1, 100000 do",
                "    for i, e in ipairs(EV) do",
                "      local now = e.trig(t, C)",
                "      if now and not prev[i] then",
                "        local d = e.delay and e.delay(t, C) or 0",
                "        local x = { t = t + d, e = i, v = e.at_trigger and e.vals(t, C) or nil }",
                "        if d > 0 then queue[#queue + 1] = x else due[#due + 1] = x end",
                "      end",
                "      if not now and not e.persistent then  -- a non-persistent event is cancelled",
                "        for q = #queue, 1, -1 do if queue[q].e == i then table.remove(queue, q) end end",
                "        for q = #due, 1, -1 do if due[q].e == i then table.remove(due, q) end end",
                "      end",
                "      prev[i] = now",
                "    end",
                "    if #due == 0 then break end",
                "    local best, top = {}, -math.huge",
                "    for q, x in ipairs(due) do",
                "      local f = EV[x.e].priority",
                "      local p = f and f(t, C) or -1e300",
                "      if p > top then best, top = { q }, p elseif p == top then best[#best + 1] = q end",
                "    end",
                "    seed = (seed * 16807) % 2147483647",
                "    local x = table.remove(due, best[1 + math.floor(seed / 2147483647 * #best)])",
                "    EV[x.e].apply(C, x.v or EV[x.e].vals(t, C)); changed = 1",
                "  end"] + tail
            L.insert(L.index("local EV = {}"), "local seed = 20261227          -- random order of events with the same priority")
        late = [i for i, e in enumerate(evs) if e["from_false"] and e["delay"] and prev0[i]]
        if late:        # initialValue="false" and true at t = 0: it fires at t = 0, so its delay runs from there
            k = L.index("function step(K, icall, irxn)") - 1
            L[k:k] = [x for i in late for x in (
                f"  if EV[{i + 1}].delay(0, K.conc) > 0 then      -- turned true at t = 0",
                f"    queue[#queue + 1] = {{ t = EV[{i + 1}].delay(0, K.conc), e = {i + 1}, "
                f"v = EV[{i + 1}].at_trigger and EV[{i + 1}].vals(0, K.conc) or nil }}",
                "  end")]
        L = "\n".join(L).split("\n")
        # Kintecus-Excel O_ sheets: no line may start with '-' (Excel reads a formula) and none may be blank
        L = [(" " + x if x[:1] in "-=+@" else x) if x.strip() else " --" for x in L]
        self.ofiles.append({"filename": LUA_FILE, "rows": [[x] for x in L]})
        self.lua_names = names
        self.flag("info", f"{len(evs)} event(s) written to the Lua script {LUA_FILE} (Kintecus switch "
                          f"-LUA:{LUA_FILE}:<spacing>, Kintecus Lua build 2026-11-29c or later)")
        if rates:
            self.flag("info", f"{len(rates)} S[LUA;n] rate constant(s) also in {LUA_FILE}")

    def lua_rate_doc(self):
        return [" --",
                " Rate constants: for each model line with S[LUA;n] Kintecus calls step(K, 2, n) at every derivative",
                " evaluation and multiplies the returned value by the line's reactant concentrations. These are the",
                " SBML rate laws too long for a Kintecus S[USER] expression (Kintecus build 2026-12-08b or later).",
                " K.conc then holds the integrator's trial values: they are read, never changed."]

    def lua_history(self):
        """Lua: species numbers (setix), the solution history (rec) and delayed values (D)."""
        return ["local ixok = false",
                "local function setix(K)       -- species numbers from the names (first call)",
                "  if ixok then return end",
                "  for k, nm in ipairs(NAMES) do",
                "    ix[k] = K.idx[nm]",
                "    if not ix[k] then error('species ' .. nm .. ' is not in the model') end",
                "  end",
                "  ixok = true",
                "end",
                "local HT, HC = {}, {}           -- solution history for delay(): times and copies of the concentrations",
                "local function rec(K)           -- store the accepted state (a later time replaces any stored at or after it)",
                "  setix(K)",
                "  local n = #HT",
                "  while n > 0 and HT[n] >= K.time do HT[n] = nil; HC[n] = nil; n = n - 1 end",
                "  local c = {}",
                "  for k = 1, #NAMES do c[ix[k]] = K.conc[ix[k]] end",
                "  HT[n + 1] = K.time; HC[n + 1] = c",
                "end",
                "local function D(fn, s, t, C)   -- delay: fn (an expression of time and concentrations) at time s",
                "  local n = #HT",
                "  if n == 0 then return fn(t, C) end",
                "  if s <= HT[1] then return fn(HT[1], HC[1]) end      -- before the start: the initial state",
                "  if s >= HT[n] then                                  -- after the last stored point: towards the trial point",
                "    if t <= HT[n] then return fn(HT[n], HC[n]) end",
                "    local w = (s - HT[n]) / (t - HT[n])",
                "    return (1 - w) * fn(HT[n], HC[n]) + w * fn(t, C)",
                "  end",
                "  local lo, hi = 1, n                                 -- HT[lo] <= s < HT[hi]",
                "  while hi - lo > 1 do",
                "    local mid = (lo + hi) // 2",
                "    if HT[mid] <= s then lo = mid else hi = mid end",
                "  end",
                "  local a = math.max(1, math.min(lo - 1, n - 3))      -- cubic through 4 stored points around s",
                "  local b = math.min(n, a + 3)",
                "  local v = 0.0",
                "  for i = a, b do",
                "    local w = 1.0",
                "    for j = a, b do if j ~= i then w = w * (s - HT[j]) / (HT[i] - HT[j]) end end",
                "    v = v + w * fn(HT[i], HC[i])",
                "  end",
                "  return v",
                "end"]

    def lua_rate_defs(self, rates):
        L = self.lua_history() + [
             "local exp, log, sqrt, abs, floor = math.exp, math.log, math.sqrt, math.abs, math.floor",
             "local sin, cos, tan, asin, acos, atn = math.sin, math.cos, math.tan, math.asin, math.acos, math.atan",
             "local function sinh(x) return (math.exp(x) - math.exp(-x)) / 2 end",
             "local function cosh(x) return (math.exp(x) + math.exp(-x)) / 2 end",
             "local function tanh(x) if x > 20 then return 1 end if x < -20 then return -1 end"
             " local a, b = math.exp(x), math.exp(-x) return (a - b) / (a + b) end",
             "local RATE = {}               -- RATE[n](t, C) = rate constant of the model line with S[LUA;n]"]
        for n, (ex, c) in enumerate(rates, 1):
            L.append(f"-- S[LUA;{n}]: {c}")
            L.append(f"RATE[{n}] = function(t, C) return")
            L += lua_wrap(ex)
            L.append("end")
        L += ["local function rate(K, n)     -- step(K, 2, n): the rate constant of S[LUA;n] at the trial values",
              "  setix(K)",
              "  if #HT == 0 then rec(K) end   -- the first call is at t = 0 with the initial values",
              "  local f = RATE[n]",
              "  if f == nil then error(string.format('no rate is defined in this script for S[LUA;%d]', n)) end",
              "  return f(K.time, K.conc)",
              "end"]
        return L

    def build_lua_rates(self, rates):
        """RATES.LUA: a script with only S[LUA;n] rate constants (no Lua events). Run with -LUA:RATES.LUA:EV."""
        names = sorted(self.lua_ix, key=self.lua_ix.get)
        self.lua_file = LUA_RATE_FILE
        L = ["--[[",
             f" {LUA_RATE_FILE} : rate constants of the S[LUA;n] lines of {self.m.getId() or 'this model'} for Kintecus",
             f" (written by sbml2kin_batch.py; run with -LUA:{LUA_RATE_FILE}:EV, Kintecus build 2026-12-08b or later)"]
        L += self.lua_rate_doc()
        L += [" The script has no events: step(K, 4, 0) answers 0 (no event due) and the other calls change nothing.",
              "]]",
              "local NAMES = { " + ", ".join(f'"{n}"' for n in names) + " }",
              "local ix = {}                 -- ix[k] = number of species NAMES[k] (set at the first call)"]
        L += self.lua_rate_defs(rates)
        L += ["function init(K)",
              "end",
              "function step(K, icall, irxn)",
              "  if icall == 2 then return rate(K, irxn) end",
              "  if icall == 1 or icall == 5 then rec(K) end   -- accepted state: kept for delay()",
              "  return 0",
              "end"]
        L = "\n".join(L).split("\n")
        L = [(" " + x if x[:1] in "-=+@" else x) if x.strip() else " --" for x in L]
        self.ofiles.append({"filename": LUA_RATE_FILE, "rows": [[x] for x in L]})
        self.lua_names = names
        self.flag("info", f"{len(rates)} S[LUA;n] rate constant(s) written to the Lua script {LUA_RATE_FILE} "
                          f"(Kintecus switch -LUA:{LUA_RATE_FILE}:EV, Kintecus build 2026-12-08b or later)")

    # driver ----------------------------------------------------------------------
    def build(self, t_end):
        self.t_end = float(t_end)
        self.classify()
        self.make_names()
        self.states()
        self.apply_offsets()
        self.reacting_ids = set()
        for r in self.m.getListOfReactions():
            try:
                reac, prod = self.stoich(r)
            except Unsupported:
                continue
            for sid in set(reac) | set(prod):
                if self.is_dyn(sid) and abs(prod.get(sid, 0) - reac.get(sid, 0)) > 0:
                    self.reacting_ids.add(sid)
        self.reacting_ids |= {v for v in self.rrule if v in self.spec}
        self.reacting_any = {sr.getSpecies() for r in self.m.getListOfReactions()
                             for sr in list(r.getListOfReactants()) + list(r.getListOfProducts())}
        self.varying = set(self.reacting_ids) | {t for t in self.changed_by_event if t in self.spec}
        for r in self.m.getListOfReactions():
            self._retry_unmerged(lambda: self.convert_reaction(r), f"reaction '{r.getId()}'")
        self.convert_rate_rules()
        if NATIVE_TIME:
            self._native_time()
        elif any("cTIME_" in rx for _, rx, _ in self.lines):
            self.lines.append(("1", f"{SOURCE}==>TIME_", "SBML time as a pseudo-species (d TIME_/dt = 1)"))
        self.reacting = set(self.reacting_ids)
        col7 = self.build_events(t_end)
        rows = []
        for sid in self.kspec:
            s = self.spec[sid]
            c0 = self.init.get(sid)
            if c0 is None:
                c0 = (s.getInitialConcentration() if s.isSetInitialConcentration() else
                      s.getInitialAmount() / self.vol(s.getCompartment()) if s.isSetInitialAmount() else 0.0)
            if c0 is None or not math.isfinite(float(c0)):
                self.flag("partial", f"species '{sid}' has no finite initial value; 0 used")
                c0 = 0.0
            pin = "No"
            if sid in col7:
                pin = col7[sid]
            elif sid not in self.rrule and (s.getBoundaryCondition() or s.getConstant() or sid not in self.reacting):
                pin = num(c0)
            if sid in self.lua_targets and pin != "No":
                pin = "No"          # a boundary species is never on either side of a line, so nothing consumes it
            if sid in self.offset:
                sh = self.offset[sid]
                rows.append((self.kname[sid], float(c0) + sh, "N", pin, f"{s.getName() or sid} + {num(sh)} (shifted state)",
                             f"__shifted__{sid}"))
                continue
            rows.append((self.kname[sid], c0, "Y", pin, s.getName() or sid, sid))
        for pid, name in self.pseudo.items():
            v0 = self.init.get(pid, self.par[pid].getValue())
            pin = col7.get(pid, "No" if pid in self.rrule or pid in self.lua_targets else num(v0))
            if pid in self.offset:
                sh = self.offset[pid]
                rows.append((name, float(v0) + sh, "N", pin, f"parameter {pid} + {num(sh)} (shifted state)",
                             f"__shifted__{pid}"))
                continue
            rows.append((name, v0, "Y" if pid in self.rrule else "N", pin, f"parameter {pid}", pid))
        if NATIVE_TIME:
            self._native_time()
        elif self.time_used and any("TIME_" in rx for _, rx, _ in self.lines):
            rows.append(("TIME_", 0.0, "N", "No", "time", "__time__"))
        for nm, side_ in ((SOURCE, 0), (SINK, 1)):
            pat = re.compile(r"(^|\+)" + nm + r"(\+|$)", re.I)
            if any(pat.search(rx.split("==>")[side_]) for _, rx, _ in self.lines):
                rows.append((nm, 1.0, "N", "1", f"constant 1.0: {'nothing consumed' if side_ == 0 else 'nothing produced'}",
                             f"__{nm}__"))
        for (t0, up), nm in self.switches.items():
            fn = f"{nm}.TXT"
            if t0 <= 0 or t0 >= t_end:
                v = (1.0 if up else 0.0) if t0 <= 0 else (0.0 if up else 1.0)
                rows.append((nm, v, "N", num(v), f"time switch at {num(t0)}", "__switch__"))
                continue
            if self.use_pairs():
                self.ofiles.append({"filename": fn, "rows": self.pair_rows([(t0, 1.0 if up else 0.0)])})
                rows.append((nm, 0.0 if up else 1.0, "N", fn + "-SET",
                             f"time switch at {num(t0)} ({'off->on' if up else 'on->off'})", "__switch__"))
                self.switch_times = getattr(self, "switch_times", []) + [t0]
                continue
            dt = self.grid([t0, t_end])
            n = int(round(t_end / dt)) + 1
            if n > PROF_MAX:
                # the profile runs once and holds its last value (negative spacing), so it only has to reach just
                # past t0: spacing from t0 alone, two points after the switch
                dt = self.grid([t0])
                n = int(round(t0 / dt)) + 2
            if n > PROF_MAX:
                self.flag("blocker", f"time switch at {num(t0)} needs more than {PROF_MAX:,} profile points")
                continue
            vals = [(1.0 if ((k - 1) * dt >= t0 - 1e-12 * max(1.0, t_end)) == up else 0.0) for k in range(1, n + 1)]
            self.ofiles.append({"filename": fn, "rows": [[num(-dt)]] + [[num(v)] for v in vals]})
            rows.append((nm, 0.0 if up else 1.0, "N", fn, f"time switch at {num(t0)} ({'off->on' if up else 'on->off'})",
                         "__switch__"))
            self.switch_times = getattr(self, "switch_times", []) + [t0]
        for (v0, sched), nm in self.tswitches.items():
            fn = f"{nm}.TXT"
            self.ofiles.append({"filename": fn, "rows": self.pair_rows(list(sched))})
            rows.append((nm, v0, "N", fn + "-SET", f"time condition: {len(sched)} change(s), first at {num(sched[0][0])}",
                         "__switch__"))
            self.switch_times = getattr(self, "switch_times", []) + [t_ for t_, _ in sched]
        if self.tswitches:
            self.flag("info", f"{len(self.tswitches)} condition(s) on time alone written as switch species with "
                              f"time/value pairs ({sum(len(s_) for (_, s_) in self.tswitches)} changes)")
        if len(self.ofiles) > 10:
            self.flag("partial", f"{len(self.ofiles)} profile files exceed the GUI's 10 O_ file limit")
        npair = sum(1 for o in self.ofiles if self.is_pair_file(o))
        if PROFILE_FORMAT == "pairs" and npair < len(self.ofiles):
            self.flag("info", f"{npair} profiles as time/value pairs (Kintecus limit {PAIR_FILES_MAX} files), "
                              f"{len(self.ofiles) - npair} in the spacing format")
        if not any(r[3] != "No" for r in rows) and any(
                sid in self.lua_targets and sid not in self.reacting for sid in list(self.kspec) + list(self.pseudo)):
            # Kintecus -INT:1/-INT:2 misread a species that is only in rate expressions when no species at all is
            # constant (KINTECUS_ISSUES.txt #54): one constant species avoids it
            rows.append((SOURCE, 1.0, "N", "1", "constant 1.0: nothing consumed", f"__{SOURCE}__"))
        if self.offset and not any(r[0] == SOURCE for r in rows):
            rows.append((SOURCE, 1.0, "N", "1", "constant 1.0: nothing consumed", f"__{SOURCE}__"))
        for sid, sh in self.offset.items():          # output-only species last (OUTC families sum top to bottom)
            lab = (self.spec[sid].getName() or sid) if sid in self.spec else f"parameter {sid}"
            rows.append((self.outname[sid], 0.0, "Y", "No", f"{lab} (= {self.kname[sid]} - {num(sh)})", sid,
                         f"OUTC[{self.kname[sid]};-{num(sh)}*{SOURCE}]"))   # factor first: '-source*2' (one-character
                                                                               # factor last) gives Kintecus soft error u82n
        self.species_rows = rows
        if self.lua_events or self.lua_rates:
            self.build_lua()
        if not self.lines:
            self.flag("blocker", "no reactions or rate rules could be converted")
        return self


# ----------------------------------------------------------------------------- deck / kintpack writers
MODEL_COLS = ['Rate Const (A)', 'T^m', 'Ea', 'Reaction Equation', 'Comments']
SPECIES_COLS = ['Species', 'Residence (CSTR,s)', 'Initial Conc.', 'Display (Y/N)', 'External Conc.',
                'SSA? (Y/N)', 'Const File/#/No', 'Comments', '']
PARM_COLS = ['Starting Time', 'Max Time', 'Ea Units', 'Conc Units', 'X0', '']
THERM_COLS = ['DB Filename', 'Input Format', 'MAP Fields', 'Special Switches', 'Reservation List', '']


def coef(v):
    """a stoichiometric coefficient in plain decimal (no exponent: '1e-5A' would read as a species name)."""
    out = num(v)
    if "e" in out:
        out = f"{float(v):.20f}".rstrip("0").rstrip(".")
    return out


def num_up(v, digits=10):
    """v printed with `digits` significant digits, never below v. Kintecus applies a Constant File change at the
    first output step at or after the profile time, so k x (sampling interval) must not fall a hair short of an
    event time (1/7 printed exactly gives 7 x 0.14285714285714285 < 1 and the change lands one step late)."""
    v = float(v)
    if v == int(v):
        return num(v)
    out = num(v, digits)
    if float(out) < v:
        step = 10.0 ** (math.floor(math.log10(abs(v))) - digits + 1)
        out = num(math.ceil(v / step) * step, digits)
    return out


def grids(conv, header, t_end, n_points, acc=1e-8):
    model = [["#", "", "", "Model Description SpreadSheet", ""]]
    for h in header:
        model.append(["#", "", "", h[:250], ""])
    model.append(["#", "T^m", "Ea", "Reaction", "Comments"])
    for k, rx, cm in conv.lines:
        if cm:                                   # comment on its own line above the reaction (keeps lines <= 897)
            model.append(["#", "", "", cm[:MODEL_LINE_MAX - 8], ""])
        model.append([k, "0", "0", rx, ""])
    model.append(["END", "", "", "", ""])
    species = [["#", "", "", "", "", "", "", "Species Description Spreadsheet", ""],
               ["# Species", "Residence", "Initial", "Display", "External", "Species Special", "Constant File?",
                "Comments", ""]]
    for row in conv.species_rows:
        nm, c0, disp, pin, label, sid = row[:6]
        ssd = row[6] if len(row) > 6 else "No"
        species.append([nm, "0", num(c0), disp, "0", ssd, pin, f"{label} [{sid}]"[:120], ""])
    species.append(["END"] + [""] * 8)
    samp = t_end / n_points
    # with Constant File profiles, write the interval a hair long (relative 1e-9): Kintecus accumulates it, and
    # 100 x 0.1 = 9.99999999999998 < 10 would apply a change at t=10 one output step late
    samp_w = num_up(samp * (1 + 1e-9)) if conv.ofiles else num_up(samp)
    secs = t_end
    parm = [["#", "Parameter Description SpreadSheet", "", "", "", ""],
            ["# Starting Integration Time", "Maximum Integration Time", "Ea UNITS (Kcal, KJ,J,CAL,K)",
             "Conc. Units(moles/L, moles/cc, molecules/cc)", "X0", ""],
            [num(min(1e-6, samp / 1000)), samp_w, "KCAL", "MOLES/LITER", "0", ""],
            ["#Temperature (K) or Filename", "Pressure (Constant ? (Yes/No) )", "Volume Profile (Filename/No)",
             "External Heat Source", "X0", ""],
            ["298", "NOPE", "NO", "No", "0", ""],
            ["#       DAYS", "Hours", "Minutes", "Seconds", "PicoSeconds", ""],
            ["0", "0", "0", num(secs), "0", ""],
            ["#hv(filename)", "Sampling Interval (s)", "Percent(%)", "Accuracy", "X0", ""],
            ["None1", samp_w, "0", num(acc), "0", ""],
            ["# CSTR/PFR inlet Flow Temperature", "X0", "X0", "X0", "X0", ""],
            ["0", "0", "0", "0", "0", ""],
            ["END", "", "", "", "", ""]]
    return model, species, parm


def write_deck(d, model, species, parm, ofiles):
    """Write files exactly as the Kintecus GUI/VBA does: tab-joined, CRLF; species/parm get a trailing tab."""
    def w(fn, rows, n, trail):
        out = []
        for r in rows:
            cells = (list(r) + [""] * n)[:n]
            if cells[0] == "":
                cells[0] = "# "
            out.append("\t".join(cells) + ("\t" if trail else ""))
        open(os.path.join(d, fn), "w", newline="", encoding="latin-1", errors="replace").write("\r\n".join(out) + "\r\n")
    w("MODEL.DAT", model, 5, False)
    w("SPECIES.DAT", species, 9, True)
    w("PARM.DAT", parm, 6, True)
    for of in ofiles:
        open(os.path.join(d, of["filename"]), "w", newline="", encoding="utf-8").write("\r\n".join("\t".join(r) for r in of["rows"]) + "\r\n")


def kintpack(model, species, parm, ofiles, switches, description, created):
    return {
        "version": 3,
        "created": created,
        "description": description,
        "settings": {"kpath": "", "switches": switches, "nation": False},
        "grids": {
            "model": {"cols": MODEL_COLS, "rows": model},
            "species": {"cols": SPECIES_COLS, "rows": species},
            "parm": {"cols": PARM_COLS, "rows": parm},
            "therm": {"cols": THERM_COLS, "rows": []},
            "fitdata": {"cols": [], "rows": []},
        },
        "ofiles": [{"filename": of["filename"], "key": "O_" + of["filename"], "cols": [f"Col{i + 1}" for i in range(max(len(r) for r in of["rows"]))], "rows": of["rows"]}
                   for of in ofiles],
    }


def lua_rebuild(conv, path, init, t_end, offsets, alias):
    """LUA_RATES: lines that fit no S[USER] (too long, too many variables) -> rebuild with the same names, writing
    those lines as S[LUA;n] with the rate constants in the Lua script."""
    if not LUA_RATES or not (conv.overlong or conv.toomany):
        return conv
    c3 = Converter(path, init, alias, offsets=offsets)
    c3.lua_rates_on = True
    return c3.build(t_end)


def convert(path, init, t_end, offsets=None):
    """Build the deck; if some USER expressions are too long for Kintecus, rebuild once with short aliases
    (Q1, Q2, ...) for the species/parameters named in those expressions and keep the better build."""
    conv = Converter(path, init, offsets=offsets).build(t_end)
    if TIME_RULES and any(t == "no reactions or rate rules could be converted" for _, t in conv.flags):
        c2 = Converter(path, init, offsets=offsets)
        c2.time_rules_on = True
        c2.build(t_end)
        if c2.lines:
            conv = c2
    if not conv.long_lines and not conv.overlong:
        return lua_rebuild(conv, path, init, t_end, offsets, None)
    inv = {("c" + n).upper(): sid for sid, n in conv.kname.items()}
    need = []
    for vars_ in [v for _, _, v in conv.long_lines] + [v for _, v in conv.overlong]:
        for v in vars_:
            sid = inv.get(v.upper())
            if sid and len(conv.kname[sid]) > 3 and sid not in need:
                need.append(sid)
    if not need:
        return lua_rebuild(conv, path, init, t_end, offsets, None)
    taken = {n.upper() for n in conv.kname.values()}
    alias, i = {}, 1
    for sid in need:
        while f"Q{i}" in taken or f"Q{i}" in RESERVED or any(b in f"CQ{i}" for b in BAD_SUB):
            i += 1
        alias[sid] = f"Q{i}"; taken.add(f"Q{i}"); i += 1
    conv2 = Converter(path, init, alias, offsets=offsets).build(t_end)
    # fewer refused lines first (each is a reaction not converted), then less USER text over USER_SAFE
    excess = lambda c: (len(c.overlong), sum(max(0, n - USER_SAFE) for _, n, _ in c.long_lines))
    best, best_alias = (conv2, alias) if excess(conv2) < excess(conv) else (conv, None)
    best = lua_rebuild(best, path, init, t_end, offsets, best_alias)
    if best_alias:
        best.flag("info", f"{len(alias)} species/parameters given short names (Q1...) so USER expressions fit "
                          f"Kintecus's expression length limit; original ids are in the SPECIES comments column")
    return best
