"""sheet_core.py  --  the v2.5 "model sheet": safe formulas, checking, normalising.
Pure Python (standard library only). No bioCRNpyler needed here.

THE MODEL SHEET is a plain Python dict (see EXAMPLE_SHEET at the bottom):
  meta         name, time_unit ("s"|"min"|"h"), conc_unit (e.g. "uM"), mode ("spec"|"demo")
  compartments {name: {"volume": 1.0, "count": 1}}   (all become SBML size 1.0; volume*count is used by transport)
  species      [{id, compartment, ic (number | formula over parameters), role ("state"|"clamped")}]
  parameters   {id: {value (number|None), units, source}}      (+ meta.mode "demo" may use "demo_values")
  reactions    [{id, kind, ...}]  kinds: massaction, general, hill, michaelis_menten, transport, sink
  variants     {name: {"options": [...], "selected": None}}    (reaction may carry "when": {"variant":..,"is":..})
  run          {"t_end": number, "points": int}

Public functions:
  parse_expression(text) -> Expr        safe formula reader (no eval). Expr.names, Expr.evaluate(env), Expr.to_text(rename)
  lint_sheet(sheet)      -> [Problem]   every problem found (level "error"/"warning"/"info")
  check_sheet(sheet)     -> warnings    raises SheetError listing ALL errors
  normalize(sheet)       -> dict        only "massaction" and "general" reactions; numbers resolved; see normalize()
"""
import ast, keyword, math, re
from collections import namedtuple

class SheetError(Exception):
    """Raised with a plain-English message for anything wrong in a sheet or formula."""

Problem = namedtuple("Problem", "level code message")

ALLOWED_FUNCS = {"exp": (math.exp, 1), "log": (math.log, 1), "tanh": (math.tanh, 1), "min": (min, None), "max": (max, None)}
TIME_UNITS = ("s", "min", "h")
CONC_UNITS = ("M", "mM", "uM", "nM", "pM")
MAX_FORMULA_LEN = 400
_PY_RESERVED = set(keyword.kwlist) | {"None", "True", "False"}
# names that SBML's formula reader treats as constants or functions: unsafe as PARAMETER ids
_SBML_RESERVED = {"pi", "exponentiale", "true", "false", "avogadro", "infinity", "inf", "nan", "notanumber", "time", "abs", "acos", "acosh",
    "acot", "acoth", "acsc", "acsch", "arccos", "arcsin", "arctan", "asec", "asech", "asin", "asinh", "atan", "atanh", "ceil", "ceiling",
    "cos", "cosh", "cot", "coth", "csc", "csch", "delay", "exp", "factorial", "floor", "ln", "log", "log10", "max", "min", "piecewise",
    "pow", "power", "quotient", "rem", "root", "sec", "sech", "sin", "sinh", "sqrt", "tan", "tanh"}
_ID = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")

# ------------------------------------------------------------------ safe formula reader
class Expr:
    def __init__(self, text, tree, names):
        self.text, self._tree, self.names = text, tree, frozenset(names)

    def evaluate(self, env):
        """Evaluate with env {name: number}. Raises SheetError for unknown names or impossible maths."""
        try:
            v = self._ev(self._tree, env)
        except (ZeroDivisionError, OverflowError, ValueError) as e:
            raise SheetError(f"formula '{self.text}' cannot be evaluated here ({type(e).__name__}: {e})")
        if isinstance(v, complex):
            raise SheetError(f"formula '{self.text}' gives a complex number (negative base with a fractional power?)")
        return v

    def _ev(self, n, env):
        if isinstance(n, ast.Constant): return n.value
        if isinstance(n, ast.Name):
            if n.id not in env: raise SheetError(f"formula '{self.text}' uses unknown name '{n.id}'")
            return env[n.id]
        if isinstance(n, ast.UnaryOp):
            v = self._ev(n.operand, env); return -v if isinstance(n.op, ast.USub) else v
        if isinstance(n, ast.BinOp):
            a, b = self._ev(n.left, env), self._ev(n.right, env)
            return {ast.Add: lambda: a + b, ast.Sub: lambda: a - b, ast.Mult: lambda: a * b,
                    ast.Div: lambda: a / b, ast.Pow: lambda: a ** b}[type(n.op)]()
        if isinstance(n, ast.Call):
            return ALLOWED_FUNCS[n.func.id][0](*[self._ev(a, env) for a in n.args])
        raise SheetError("internal: unexpected node")

    def to_text(self, rename=None, sbml=False):
        """Fully parenthesised text using ^ for powers (unambiguous for SBML). rename: {name: new_name}.
        sbml=True writes the forms every SBML reader understands: natural log as ln(), tanh(a) as 1-2/(exp(2*a)+1)
        (the same function; stable for large |a|; bioscrape cannot read tanh)."""
        rename = rename or {}
        def em(n):
            if isinstance(n, ast.Constant): return repr(n.value)
            if isinstance(n, ast.Name): return rename.get(n.id, n.id)
            if isinstance(n, ast.UnaryOp): return f"({'-' if isinstance(n.op, ast.USub) else '+'}{em(n.operand)})"
            if isinstance(n, ast.BinOp):
                op = {ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/", ast.Pow: "^"}[type(n.op)]
                return f"({em(n.left)}{op}{em(n.right)})"
            fn, args = n.func.id, [em(a) for a in n.args]
            if sbml and fn == "log": fn = "ln"
            if sbml and fn == "tanh": return f"(1-2/(exp(2*{args[0]})+1))"
            return f"{fn}({', '.join(args)})"
        return em(self._tree)

def parse_expression(text):
    if not isinstance(text, str) or not text.strip():
        raise SheetError("a formula is empty or not text")
    if len(text) > MAX_FORMULA_LEN:
        raise SheetError(f"formula is longer than {MAX_FORMULA_LEN} characters")
    try:
        tree = ast.parse(text.replace("^", "**").strip(), mode="eval").body
    except SyntaxError as e:
        raise SheetError(f"cannot read formula '{text}': {e.msg}")
    names = set()
    def chk(n):
        if isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)):
            chk(n.left); chk(n.right)
        elif isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            chk(n.operand)
        elif isinstance(n, ast.Constant) and type(n.value) in (int, float):
            pass
        elif isinstance(n, ast.Name):
            if n.id in ALLOWED_FUNCS: raise SheetError(f"'{n.id}' is a function name and cannot be used as a variable (formula '{text}')")
            if n.id.startswith("__"): raise SheetError(f"name '{n.id}' is not allowed (formula '{text}')")
            names.add(n.id)
        elif isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ALLOWED_FUNCS and not n.keywords:
            ar = ALLOWED_FUNCS[n.func.id][1]
            if (ar is not None and len(n.args) != ar) or not n.args:
                raise SheetError(f"function {n.func.id}() has the wrong number of arguments (formula '{text}')")
            for a in n.args: chk(a)
        else:
            raise SheetError(f"formula '{text}' uses something not allowed ({type(n).__name__}). "
                             f"Allowed: numbers, names, + - * / ^ ( ) and {', '.join(ALLOWED_FUNCS)}")
    chk(tree)
    return Expr(text, tree, names)

# ------------------------------------------------------------------ units (labels only)
def _norm_units(u):
    return str(u).replace(" ", "").replace("\u00b7", "*").replace("\u00b5", "u").replace("\u03bc", "u")

def _unit_table():
    tab = {}
    for c in CONC_UNITS:
        for t in TIME_UNITS:
            tab[_norm_units(f"{c}/{t}")] = (0, c, t)
            for m in (1, 2, 3, 4):
                p = m - 1
                cp = c if p == 1 else f"{c}^{p}"
                forms = [f"1/{t}", f"{t}^-1", f"/{t}"] if p == 0 else \
                        [f"1/({cp}*{t})", f"1/{cp}/{t}", f"/{cp}/{t}", f"{cp}^-1*{t}^-1", f"1/({t}*{cp})"]
                for f in forms: tab.setdefault(_norm_units(f), (m, c, t))
    return tab
_UNITS = _unit_table()

def _check_k_units(pid, units, order, conc, tunit, what):
    """Returns Problem or None. order = reaction order for a mass-action constant (0 for zero order)."""
    hit = _UNITS.get(_norm_units(units))
    if hit is None:
        return Problem("warning", "UNITS_UNREADABLE", f"parameter '{pid}' units '{units}' could not be checked against {what} "
                       f"(expected e.g. {expected_units(order, conc, tunit)})")
    m, c, t = hit
    if (m, t) != (order, tunit) or (c != conc and order != 1):
        return Problem("error", "UNITS_MISMATCH", f"parameter '{pid}' has units '{units}' but {what} needs "
                       f"'{expected_units(order, conc, tunit)}' (order {order}, time unit {tunit}, concentration unit {conc})")
    return None

def expected_units(order, conc, t):
    if order == 0: return f"{conc}/{t}"
    if order == 1: return f"1/{t}"
    cp = conc if order == 2 else f"{conc}^{order - 1}"
    return f"1/({cp}*{t})"

# ------------------------------------------------------------------ helpers
def _listify(x):
    return [] if x is None else (list(x) if isinstance(x, (list, tuple)) else [x])

def _params(sheet):
    return sheet.get("parameters", {}) or {}

def _param_values(sheet):
    """(values {id: float}, missing [ids], watermark bool). demo mode fills missing from demo_values."""
    meta = sheet.get("meta", {}); demo = meta.get("mode", "spec") == "demo"
    dv = sheet.get("demo_values", {}) or {}
    vals, missing, wm = {}, [], False
    for pid, p in _params(sheet).items():
        v = p.get("value")
        if v is None and demo and pid in dv:
            v, wm = dv[pid], True
        if v is None: missing.append(pid)
        else: vals[pid] = v
    return vals, missing, wm

def _full_name(s):  # bioCRNpyler species name
    return f"{s['id']}_{s['compartment']}"

def _num_or_param(x, pids):
    """A reaction field that may be a parameter id or a number -> (formula text, param id or None)."""
    if isinstance(x, bool): raise SheetError("a number or parameter name was expected, got True/False")
    if isinstance(x, (int, float)): return repr(x), None
    if isinstance(x, str) and x in pids: return x, x
    raise SheetError(f"'{x}' is neither a number nor a declared parameter")

# ------------------------------------------------------------------ lint
def lint_sheet(sheet):
    P = []
    add = lambda lv, code, msg: P.append(Problem(lv, code, msg))
    try:
        meta = sheet.get("meta", {}); tunit = meta.get("time_unit"); conc = meta.get("conc_unit", "uM")
        if tunit not in TIME_UNITS: add("error", "TIME_UNIT", f"meta.time_unit must be one of {TIME_UNITS}, got {tunit!r}")
        if meta.get("mode", "spec") not in ("spec", "demo"): add("error", "MODE", "meta.mode must be 'spec' or 'demo'")
        comps = sheet.get("compartments") or {}
        if not comps: add("error", "NO_COMPARTMENT", "at least one compartment is required")
        for cn, c in comps.items():
            if not _ID.match(str(cn)) or "_" in str(cn): add("error", "COMP_NAME", f"compartment name '{cn}' must be letters/digits only")
            if not (c.get("volume", 1.0) > 0 and c.get("count", 1) > 0): add("error", "COMP_SIZE", f"compartment '{cn}': volume and count must be > 0")
        sp = sheet.get("species") or []
        ids = [s.get("id") for s in sp]
        for s in sp:
            i = s.get("id")
            if not isinstance(i, str) or not _ID.match(i): add("error", "SPECIES_ID", f"species id {i!r} is not a valid name"); continue
            if i == "time": add("error", "SPECIES_TIME", "a species may not be called 'time' (collides with the SBML time symbol)")
            if i in _PY_RESERVED: add("error", "RESERVED_WORD", f"'{i}' is a reserved word and cannot be a species id; rename it (for example '{i}_x')")
            if i in ALLOWED_FUNCS: add("error", "SPECIES_FUNC", f"species id '{i}' is a function name")
            if s.get("compartment") not in comps: add("error", "SPECIES_COMP", f"species '{i}' is in unknown compartment {s.get('compartment')!r}")
            if s.get("role", "state") not in ("state", "clamped"): add("error", "ROLE", f"species '{i}': role must be 'state' or 'clamped'")
            if s.get("ic") is None: add("error", "IC_MISSING", f"species '{i}' has no initial value (ic)")
        dup = {i for i in ids if ids.count(i) > 1}
        for i in dup: add("error", "SPECIES_DUP", f"species id '{i}' appears more than once")
        for cn in comps:
            if cn not in {s.get("compartment") for s in sp}: add("warning", "COMP_EMPTY", f"compartment '{cn}' holds no species (it is left out of the model)")
        full = [_full_name(s) for s in sp if isinstance(s.get("id"), str)]
        for f in {f for f in full if full.count(f) > 1}: add("error", "SPECIES_COLLIDE", f"two species map to the same model name '{f}'")
        pars = _params(sheet)
        for pid in pars:
            if not _ID.match(pid): add("error", "PARAM_ID", f"parameter id {pid!r} is not a valid name")
            if pid in ids: add("error", "PARAM_CLASH", f"'{pid}' is used as both a species and a parameter")
            if pid in ALLOWED_FUNCS: add("error", "PARAM_FUNC", f"parameter id '{pid}' is a function name")
            if pid in _PY_RESERVED: add("error", "RESERVED_WORD", f"'{pid}' is a reserved word and cannot be a parameter id; rename it (for example 'lam' for lambda)")
            elif pid.lower() in _SBML_RESERVED or pid in _SBML_RESERVED:
                add("error", "RESERVED_SBML", f"parameter id '{pid}' is a constant or function name in SBML (it would be read as that constant and give silently wrong results); rename it")
        vals, missing, wm = _param_values(sheet)
        if missing:
            add("error", "VALUES_MISSING", "these parameters have no value: " + ", ".join(
                f"{m} [{pars[m].get('units', '?')}]" for m in missing) + ". Supply values or use meta.mode='demo' with demo_values (outputs are then watermarked)")
        for pid, v in vals.items():
            if not isinstance(v, (int, float)) or isinstance(v, bool) or not math.isfinite(v): add("error", "PARAM_VALUE", f"parameter '{pid}' value {v!r} is not a finite number")
        for vn, v in (sheet.get("variants") or {}).items():
            if v.get("selected") is None:
                add("error", "VARIANT_UNSET", f"variant '{vn}' is not chosen yet: pick one of {v.get('options')} and set 'selected'")
            elif v["selected"] not in v.get("options", []): add("error", "VARIANT_BAD", f"variant '{vn}': '{v['selected']}' is not one of {v.get('options')}")
        run = sheet.get("run") or {}
        if not (isinstance(run.get("t_end"), (int, float)) and run["t_end"] > 0): add("error", "RUN_TEND", "run.t_end must be a number > 0")
        if not (isinstance(run.get("points"), int) and run["points"] >= 2): add("error", "RUN_POINTS", "run.points must be an integer >= 2")
        spset = set(ids); pset = set(pars)
        # initial-condition formulas
        for s in sp:
            ic = s.get("ic")
            if isinstance(ic, str):
                try:
                    e = parse_expression(ic); bad = e.names - pset
                    if bad: add("error", "IC_NAMES", f"species '{s['id']}' ic uses unknown names {sorted(bad)} (only parameters allowed)")
                except SheetError as ex: add("error", "IC_FORMULA", str(ex))
            elif ic is not None and (isinstance(ic, bool) or not isinstance(ic, (int, float)) or ic < 0):
                add("error", "IC_VALUE", f"species '{s['id']}' ic must be a number >= 0 or a formula")
        # reactions
        seen_ids, keys = set(), {}
        for r in sheet.get("reactions") or []:
            rid = r.get("id", "?"); kind = r.get("kind")
            if rid in seen_ids: add("error", "REACTION_DUP_ID", f"reaction id '{rid}' appears more than once")
            seen_ids.add(rid)
            if kind not in ("massaction", "general", "hill", "michaelis_menten", "transport", "sink"):
                add("error", "KIND", f"reaction '{rid}': unknown kind {kind!r}"); continue
            w = r.get("when")
            if w and w.get("variant") not in (sheet.get("variants") or {}): add("error", "WHEN", f"reaction '{rid}': 'when' names an unknown variant")
            def need_species(lst, field):
                for x in lst:
                    if x not in spset: add("error", "UNKNOWN_SPECIES", f"reaction '{rid}': {field} species '{x}' is not declared")
            def need_param(x, field):
                if isinstance(x, (int, float)) and not isinstance(x, bool): return
                if x not in pset: add("error", "UNKNOWN_PARAM", f"reaction '{rid}': {field} '{x}' is not a number or declared parameter")
            def conc_check(pid, what):
                if isinstance(pid, str) and pid in pars and pars[pid].get("units"):
                    u = _norm_units(pars[pid]["units"])
                    if u != conc:
                        hint = (" (this looks like an association constant, 1/concentration; the formula needs the half-saturation concentration, K = 1/Ka)"
                                if u.startswith(("1/", "/")) and u.endswith(conc) else "")
                        P.append(Problem("error", "UNITS_MISMATCH", f"parameter '{pid}' is {what} and needs units '{conc}', got '{pars[pid]['units']}'{hint}"))
            def k_units(pid, order, what):
                if isinstance(pid, str) and pid in pars and tunit in TIME_UNITS and pars[pid].get("units"):
                    pr = _check_k_units(pid, pars[pid]["units"], order, conc, tunit, what)
                    if pr: P.append(pr)
                if isinstance(pid, str) and pid in vals and vals[pid] < 0: add("error", "K_NEGATIVE", f"reaction '{rid}': '{pid}' is negative")
            if kind == "massaction":
                ins, outs = _listify(r.get("inputs")), _listify(r.get("outputs")); need_species(ins, "input"); need_species(outs, "output")
                need_param(r.get("k"), "k"); k_units(r.get("k"), len(ins), f"a {len(ins)}-reactant mass-action step")
                if r.get("k_reverse") is not None:
                    need_param(r["k_reverse"], "k_reverse"); k_units(r["k_reverse"], len(outs), f"a {len(outs)}-product reverse step")
                if not ins and not outs: add("error", "EMPTY", f"reaction '{rid}' has no inputs and no outputs")
                keys.setdefault(("m", tuple(sorted(ins)), tuple(sorted(outs)), str(r.get("k"))), []).append(rid)
            elif kind == "general":
                ins, outs = _listify(r.get("inputs")), _listify(r.get("outputs")); need_species(ins, "input"); need_species(outs, "output")
                try:
                    e = parse_expression(r.get("rate")); bad = e.names - spset - pset
                    if bad: add("error", "RATE_NAMES", f"reaction '{rid}': rate uses unknown names {sorted(bad)}" +
                                (" (time-dependent rates are not supported in this version)" if "time" in bad else ""))
                except SheetError as ex: add("error", "RATE_FORMULA", f"reaction '{rid}': {ex}")
                if not ins and not outs: add("error", "EMPTY", f"reaction '{rid}' has no inputs and no outputs")
                keys.setdefault(("g", tuple(sorted(ins)), tuple(sorted(outs)), str(r.get("rate"))), []).append(rid)
            elif kind == "hill":
                reg = r.get("regulator"); need_species([reg], "regulator"); need_species(_listify(r.get("outputs")), "output")
                for f in ("vmax", "K", "n"): need_param(r.get(f), f)
                conc_check(r.get("K"), "a half-saturation constant (K)"); k_units(r.get("vmax"), 0, "a maximal production rate")
                if r.get("mode", "activate") not in ("activate", "repress"): add("error", "HILL_MODE", f"reaction '{rid}': mode must be 'activate' or 'repress'")
            elif kind == "michaelis_menten":
                need_species([r.get("substrate")], "substrate"); need_species(_listify(r.get("outputs")), "output"); need_param(r.get("Km"), "Km")
                conc_check(r.get("Km"), "a Michaelis constant (Km)")
                if r.get("vmax") is not None: need_param(r["vmax"], "vmax"); k_units(r["vmax"], 0, "a maximal rate")
                elif r.get("kcat") is not None and r.get("enzyme") is not None: need_param(r["kcat"], "kcat"); need_species([r["enzyme"]], "enzyme"); k_units(r["kcat"], 1, "a catalytic rate")
                else: add("error", "MM_FIELDS", f"reaction '{rid}': give 'vmax', or both 'kcat' and 'enzyme'")
            elif kind == "transport":
                src, dst = r.get("species"), r.get("to"); need_species([src, dst], "transport")
                need_param(r.get("k"), "k"); k_units(r.get("k"), 1, "a transport rate")
                if r.get("k_reverse") is not None: need_param(r["k_reverse"], "k_reverse"); k_units(r["k_reverse"], 1, "a transport rate")
                by = {s["id"]: s for s in sp if isinstance(s.get("id"), str)}
                if src in by and dst in by and by[src]["compartment"] == by[dst]["compartment"]:
                    add("warning", "TRANSPORT_SAME", f"transport '{rid}' moves {src} to {dst} inside one compartment (use a plain reaction)")
            elif kind == "sink":
                need_species(_listify(r.get("species")), "sink"); need_param(r.get("k"), "k"); k_units(r.get("k"), 1, "a sink rate")
        for k, rids in keys.items():
            if len(rids) > 1: add("error", "REACTION_DUPLICATE", f"reactions {rids} are identical; a duplicate silently doubles the rate")
    except Exception as ex:  # a malformed sheet must give a message, not a crash
        add("error", "SHEET_SHAPE", f"the sheet is malformed ({type(ex).__name__}: {ex})")
    return P

def check_sheet(sheet):
    P = lint_sheet(sheet); errs = [p for p in P if p.level == "error"]
    if errs:
        raise SheetError("The model sheet has problems:\n" + "\n".join(f"  [{p.code}] {p.message}" for p in errs))
    return [p for p in P if p.level != "error"]

# ------------------------------------------------------------------ normalise
def normalize(sheet):
    """Check the sheet, then return a flat dict that builder and reference solver both consume:
    {name, time_unit, conc_unit, mode, watermark, t_end, points,
     compartments {name: {volume,count,effective}},
     species [{id, compartment, full_name, ic(float), clamped(bool)}],
     params {id: float}, param_units {id: str}, param_sources {id: str},
     reactions [{id, origin, kind 'massaction'|'general', inputs [ids], outputs [ids],
                 k (float, massaction), k_name, expr (general; formula over species ids and parameter ids),
                 transport (None or {id, role 'out'|'in', frm, to, ratio})}],
     notes [str], warnings [str]}
    Rules: variants filter reactions; every reaction is irreversible (reversible ones split into _fwd/_rev);
    CLAMPED species never change: they are removed from inputs/outputs, and a mass-action step that has a
    clamped input becomes a 'general' step whose formula still contains the clamped concentration;
    steps with nothing left to change are dropped with a note. Transport is two reactions with a volume ratio."""
    warns = [p.message for p in check_sheet(sheet)]
    vals, _missing, wm = _param_values(sheet); pids = set(_params(sheet))
    comps = {n: {"volume": float(c.get("volume", 1.0)), "count": float(c.get("count", 1))} for n, c in sheet["compartments"].items()}
    for c in comps.values(): c["effective"] = c["volume"] * c["count"]
    species = []
    for s in sheet["species"]:
        ic = s["ic"]
        if isinstance(ic, str): ic = parse_expression(ic).evaluate(vals)
        species.append({"id": s["id"], "compartment": s["compartment"], "full_name": _full_name(s),
                        "ic": float(ic), "clamped": s.get("role", "state") == "clamped"})
    sp = {s["id"]: s for s in species}; clamped = {i for i, s in sp.items() if s["clamped"]}
    variants = sheet.get("variants") or {}
    out, notes = [], []

    def ftext(x):
        t, _ = _num_or_param(x, pids); return t
    def numval(x):
        return float(x) if isinstance(x, (int, float)) else float(vals[x])
    def add(rid, origin, kind, ins, outs, k=None, kname=None, expr=None, transport=None):
        out.append({"id": rid, "origin": origin, "kind": kind, "inputs": list(ins), "outputs": list(outs),
                    "k": k, "k_name": kname, "expr": expr, "transport": transport})

    for r in sheet.get("reactions") or []:
        w = r.get("when")
        if w and variants[w["variant"]]["selected"] != w["is"]:
            notes.append(f"reaction '{r['id']}' left out (variant {w['variant']} = {variants[w['variant']]['selected']})"); continue
        rid, kind = r["id"], r["kind"]
        if kind == "massaction":
            ins, outs = _listify(r.get("inputs")), _listify(r.get("outputs"))
            add(rid + ("_fwd" if r.get("k_reverse") is not None else ""), rid, "massaction", ins, outs, numval(r["k"]), r["k"] if isinstance(r["k"], str) else None)
            if r.get("k_reverse") is not None:
                add(rid + "_rev", rid, "massaction", outs, ins, numval(r["k_reverse"]), r["k_reverse"] if isinstance(r["k_reverse"], str) else None)
        elif kind == "general":
            add(rid, rid, "general", _listify(r.get("inputs")), _listify(r.get("outputs")), expr=parse_expression(r["rate"]).to_text())
        elif kind == "hill":
            reg, n, K, vmax = r["regulator"], ftext(r["n"]), ftext(r["K"]), ftext(r["vmax"])
            core = f"({reg}^{n})/(({K}^{n})+({reg}^{n}))"
            expr = f"{vmax}*{core}" if r.get("mode", "activate") == "activate" else f"{vmax}*(1-{core})"
            add(rid, rid, "general", _listify(r.get("inputs")), _listify(r.get("outputs")), expr=parse_expression(expr).to_text())
        elif kind == "michaelis_menten":
            S, Km = r["substrate"], ftext(r["Km"])
            vm = ftext(r["vmax"]) if r.get("vmax") is not None else f"{ftext(r['kcat'])}*{r['enzyme']}"
            add(rid, rid, "general", [S] + _listify(r.get("inputs")), _listify(r.get("outputs")), expr=parse_expression(f"({vm})*{S}/({Km}+{S})").to_text())
        elif kind == "sink":
            for s in _listify(r.get("species")):
                add(f"{rid}_{s}", rid, "massaction", [s], [], numval(r["k"]), r["k"] if isinstance(r["k"], str) else None)
        elif kind == "transport":
            def pair(src, dst, k, tag):
                ratio = comps[sp[src]["compartment"]]["effective"] / comps[sp[dst]["compartment"]]["effective"]
                t = {"id": f"{rid}{tag}", "frm": src, "to": dst, "ratio": ratio}
                add(f"{rid}{tag}_out", rid, "massaction", [src], [], numval(k), k if isinstance(k, str) else None, transport=dict(t, role="out"))
                add(f"{rid}{tag}_in", rid, "general", [], [dst], expr=parse_expression(f"{ftext(k)}*{src}*{ratio!r}").to_text(), transport=dict(t, role="in"))
            pair(r["species"], r["to"], r["k"], "" if r.get("k_reverse") is None else "_fwd")
            if r.get("k_reverse") is not None: pair(r["to"], r["species"], r["k_reverse"], "_rev")

    # clamped species: remove from stoichiometry, keep in rate
    final = []
    for x in out:
        if clamped & (set(x["inputs"]) | set(x["outputs"])):
            if x["kind"] == "massaction":
                names = "*".join(([x["k_name"]] if x["k_name"] else [repr(x["k"])]) + x["inputs"])
                x = dict(x, kind="general", expr=parse_expression(names).to_text(), k=None, k_name=None)
            x = dict(x, inputs=[i for i in x["inputs"] if i not in clamped], outputs=[o for o in x["outputs"] if o not in clamped])
            if not x["inputs"] and not x["outputs"]:
                notes.append(f"reaction '{x['id']}' dropped: it only changes clamped species"); continue
        final.append(x)
    if any(re.search(r"\b(min|max)\(", x["expr"] or "") for x in final):
        warns.append("formulas use min() or max(): these are not standard SBML functions. roadrunner and bioscrape read them; other SBML tools may not.")
    groups = {}
    for x in final:
        if x["kind"] == "massaction" and x["transport"] is None:
            groups.setdefault((tuple(sorted(x["inputs"])), tuple(sorted(x["outputs"]))), []).append(x["id"])
    for ids in groups.values():
        if len(ids) > 1:
            warns.append(f"reactions {ids} have the same reactants and products with separate rate constants, so their rates add up. "
                         f"Confirm these are meant to be parallel pathways and not one reaction entered twice.")
    used = {i for x in final for i in x["inputs"] + x["outputs"]}
    for s in species:
        if s["id"] not in used and not s["clamped"]:
            warns.append(f"species '{s['id']}' is changed by no reaction")
    return {"name": sheet.get("meta", {}).get("name", "model"), "time_unit": sheet["meta"]["time_unit"],
            "conc_unit": sheet["meta"].get("conc_unit", "uM"), "mode": sheet["meta"].get("mode", "spec"), "watermark": wm,
            "t_end": float(sheet["run"]["t_end"]), "points": int(sheet["run"]["points"]),
            "compartments": comps, "species": species, "params": {k: float(v) for k, v in vals.items()},
            "param_units": {k: v.get("units", "") for k, v in _params(sheet).items()},
            "param_sources": {k: v.get("source", "") for k, v in _params(sheet).items()},
            "reactions": final, "notes": notes, "warnings": warns}

# ------------------------------------------------------------------ example
EXAMPLE_SHEET = {
    "meta": {"name": "two_node_demo", "time_unit": "s", "conc_unit": "uM", "mode": "spec"},
    "compartments": {"medium": {"volume": 1.0, "count": 1}, "producer": {"volume": 1.0, "count": 1},
                     "sensor": {"volume": 0.1, "count": 1}},
    "species": [{"id": "Sub", "compartment": "medium", "ic": 10.0},
                {"id": "X", "compartment": "medium", "ic": 0.0},
                {"id": "Enz", "compartment": "producer", "ic": 0.5, "role": "clamped"},
                {"id": "Xs", "compartment": "sensor", "ic": 0.0},
                {"id": "R", "compartment": "sensor", "ic": 0.0}],
    "parameters": {"kcat": {"value": 0.2, "units": "1/(uM*s)", "source": "demo"},
                   "kt": {"value": 0.05, "units": "1/s", "source": "demo"},
                   "kdeg": {"value": 0.02, "units": "1/s", "source": "demo"},
                   "kmax": {"value": 0.3, "units": "uM/s", "source": "demo"},
                   "Kh": {"value": 1.0, "units": "uM", "source": "demo"},
                   "nH": {"value": 2, "units": "-", "source": "demo"},
                   "kdR": {"value": 0.01, "units": "1/s", "source": "demo"}},
    "reactions": [
        {"id": "make_X", "kind": "massaction", "inputs": ["Sub", "Enz"], "outputs": ["X", "Enz"], "k": "kcat"},
        {"id": "move_X", "kind": "transport", "species": "X", "to": "Xs", "k": "kt"},
        {"id": "Xs_sink", "kind": "sink", "species": ["Xs"], "k": "kdeg"},
        {"id": "make_R", "kind": "hill", "regulator": "Xs", "outputs": ["R"], "vmax": "kmax", "K": "Kh", "n": "nH"},
        {"id": "R_sink", "kind": "sink", "species": ["R"], "k": "kdR"}],
    "run": {"t_end": 400, "points": 81},
}
