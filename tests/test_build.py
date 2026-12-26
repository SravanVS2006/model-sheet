import copy, os, sys, tempfile, math, warnings
warnings.filterwarnings("ignore")
import numpy as np
import libsbml, roadrunner
from modelsheet.core import *
from modelsheet.build import build_model, write_sbml, simulate, sbml_species_id

TMP = tempfile.mkdtemp()
R = []
def t(name, fn):
    try: fn(); R.append((name, True, ""))
    except Exception as e: R.append((name, False, f"{type(e).__name__}: {str(e)[:200]}"))
def raises(fn, frag=None):
    try: fn()
    except SheetError as e:
        assert frag is None or frag in str(e), f"message lacks '{frag}': {e}"; return
    raise AssertionError("no SheetError raised")

_n = [0]
def make_sheet(species, reactions, params=None, comps=None, tunit="s", t_end=10.0, points=11, **extra):
    """species: [(id, comp, ic)] or [(id, comp, ic, role)]; params: {id: (value, units)}."""
    comps = comps or {"c": 1.0}
    s = {"meta": {"name": "t", "time_unit": tunit, "conc_unit": "uM", "mode": "spec"},
         "compartments": {k: {"volume": v, "count": 1} for k, v in comps.items()},
         "species": [dict(id=x[0], compartment=x[1], ic=x[2], **({"role": x[3]} if len(x) > 3 else {})) for x in species],
         "parameters": {k: {"value": v[0], "units": v[1], "source": "test"} for k, v in (params or {}).items()},
         "reactions": reactions, "run": {"t_end": t_end, "points": points}}
    s.update(extra); return s

def full(norm, path_name="m"):
    _n[0] += 1
    p = os.path.join(TMP, f"{path_name}{_n[0]}.xml")
    built = build_model(norm); write_sbml(built, p)
    return built, p

def load_rr(p, norm):
    rr = roadrunner.RoadRunner(p)
    rr.integrator.relative_tolerance = 1e-10; rr.integrator.absolute_tolerance = 1e-14
    return rr

def rates_at(sheet, state):
    """roadrunner reaction rates (in norm reaction order) at a fixed species state {id: value}."""
    norm = normalize(sheet); built, p = full(norm)
    rr = load_rr(p, norm); rr.reset()
    for sid, v in state.items():
        sp = next(s for s in norm["species"] if s["id"] == sid)
        rr[f"[{sbml_species_id(sp)}]"] = float(v)
    return norm, np.array(rr.getReactionRates())

E_ = EXAMPLE_SHEET
NORM = normalize(E_)

# ---------------------------------------------------------------- 1 example end to end
def t1():
    built, p = full(NORM, "ex")
    assert os.path.exists(p)
    times, data = simulate(NORM, p)
    assert len(times) == NORM["points"] and abs(times[0]) < 1e-12 and abs(times[-1] - NORM["t_end"]) < 1e-9
    assert set(data) == {s["id"] for s in NORM["species"]}, set(data)
    for k, v in data.items():
        assert len(v) == len(times) and np.all(np.isfinite(v)), k
        assert v.min() > -1e-9, (k, v.min())
    assert data["R"][-1] > 0
t("1 example end to end (finite, non-negative)", t1)

# ---------------------------------------------------------------- 2 SBML structure
def t2():
    built, p = full(NORM, "ex")
    doc = libsbml.readSBMLFromFile(p); m = doc.getModel()
    sizes = [m.getCompartment(i).getSize() for i in range(m.getNumCompartments())]
    assert len(sizes) == 3 and all(abs(s - 1.0) < 1e-12 for s in sizes), sizes
    assert m.getNumReactions() == len(NORM["reactions"]), (m.getNumReactions(), len(NORM["reactions"]))
    doc.checkConsistency()
    errs = [doc.getError(i).getMessage()[:80] for i in range(doc.getNumErrors()) if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR]
    assert not errs, errs
t("2 SBML: 3 compartments size 1.0, reaction count, no errors", t2)

# ---------------------------------------------------------------- 3 initial concentrations
def t3():
    built, p = full(NORM, "ex"); m = libsbml.readSBMLFromFile(p).getModel()
    for s in NORM["species"]:
        sp = m.getSpecies(sbml_species_id(s)); assert sp is not None, f"no SBML species {sbml_species_id(s)}"
        assert abs(sp.getInitialConcentration() - s["ic"]) < 1e-12, (s["id"], sp.getInitialConcentration(), s["ic"])
    assert any(s["clamped"] for s in NORM["species"])
t("3 SBML initial concentrations equal norm (incl. clamped)", t3)

# ---------------------------------------------------------------- 4 clamped constant
def t4():
    built, p = full(NORM, "ex"); times, data = simulate(NORM, p)
    assert np.all(data["Enz"] == 0.5), (data["Enz"].min(), data["Enz"].max())
t("4 clamped species exactly constant", t4)

# ---------------------------------------------------------------- 5 closed transport
def t5():
    sh = make_sheet([("X", "med", 3.0), ("Xs", "sen", 0.0)],
                    [{"id": "mv", "kind": "transport", "species": "X", "to": "Xs", "k": "kt"}],
                    {"kt": (0.05, "1/s")}, comps={"med": 1.0, "sen": 0.1}, t_end=100.0, points=11)
    norm = normalize(sh); built, p = full(norm); times, d = simulate(norm, p)
    assert abs(norm["reactions"][1]["transport"]["ratio"] - 10.0) < 1e-12
    cons = 10.0 * d["X"] + d["Xs"]
    assert np.max(np.abs(cons - 30.0)) < 1e-8, np.max(np.abs(cons - 30.0))
    assert np.max(np.abs(d["X"] - 3.0 * np.exp(-0.05 * times))) < 1e-7
t("5 closed transport conserves ratio*X+Xs and X decays exp(-kt)", t5)

# ---------------------------------------------------------------- 6 whitelisted functions via SBML
def func_case(expr, x=2.0, y=0.7):
    def f():
        sh = make_sheet([("x", "c", x), ("y", "c", y), ("P", "c", 0.0)],
                        [{"id": "g", "kind": "general", "inputs": [], "outputs": ["P"], "rate": expr}],
                        {"a": (1.3, "uM/s")})
        norm, rates = rates_at(sh, {"x": x, "y": y})
        want = parse_expression(expr).evaluate({"x": x, "y": y, "a": 1.3})
        assert len(rates) == 1 and abs(rates[0] - want) < 1e-10, f"roadrunner={rates} formula={want}"
    return f
for nm, ex in [("exp", "exp(x/2)"), ("log (natural)", "log(x+1)"), ("tanh", "tanh(x-1)"),
               ("min", "min(x, y)"), ("min 3 args", "min(x, y, 5)"), ("max", "max(x, y)"), ("max 3 args", "max(0.1, y, 0.5)"),
               ("fractional power", "x^1.5"), ("unary minus", "a*(-x)+10"), ("nested parentheses", "((x+(y*(2-(x/4))))/(1+(x^2)))*a"),
               ("power right-assoc", "2^3^2/1000*x"), ("minus before power", "-x^2+20")]:
    t("6 function/syntax through SBML: " + nm, func_case(ex))

# ---------------------------------------------------------------- 7 name edge cases
def t7():
    sh = make_sheet([("A", "c", 1.1), ("AB", "c", 2.3), ("A2", "c", 0.4), ("Out", "c", 0.0)],
                    [{"id": "g", "kind": "general", "inputs": [], "outputs": ["Out"], "rate": "k*A + k2*AB*A2 + A*k2 + AB/(k+A2)"}],
                    {"k": (0.3, "uM/s"), "k2": (7.0, "uM/s")})
    norm, rates = rates_at(sh, {"A": 1.1, "AB": 2.3, "A2": 0.4})
    want = 0.3 * 1.1 + 7.0 * 2.3 * 0.4 + 1.1 * 7.0 + 2.3 / (0.3 + 0.4)
    assert abs(rates[0] - want) < 1e-10, (rates[0], want)
t("7 names A/AB/A2 and params k/k2 in one formula", t7)

def t7b():  # same but through a hill reaction (names generated by sheet_core) and k used as massaction
    sh = make_sheet([("A", "c", 1.5), ("AB", "c", 0.5), ("Out", "c", 0.0)],
                    [{"id": "h", "kind": "hill", "regulator": "AB", "outputs": ["Out"], "vmax": "k", "K": "k2", "n": 2},
                     {"id": "m", "kind": "massaction", "inputs": ["A"], "outputs": ["AB"], "k": "kf"}],
                    {"k": (2.0, "uM/s"), "k2": (0.8, "uM"), "kf": (0.1, "1/s")})
    norm, rates = rates_at(sh, {"A": 1.5, "AB": 0.5})
    assert abs(rates[0] - 2.0 * 0.25 / (0.64 + 0.25)) < 1e-10, rates
    assert abs(rates[1] - 0.15) < 1e-12, rates
t("7b hill + mass action with similar names", t7b)

# ---------------------------------------------------------------- 8 mass action stoichiometry
def t8():
    sh = make_sheet([("A", "c", 1.3), ("B", "c", 0.0)],
                    [{"id": "dim", "kind": "massaction", "inputs": ["A", "A"], "outputs": ["B"], "k": "k2"}],
                    {"k2": (0.4, "1/(uM*s)")})
    norm, rates = rates_at(sh, {"A": 1.3})
    assert abs(rates[0] - 0.4 * 1.3 ** 2) < 1e-12, rates
    norm = normalize(sh); built, p = full(norm); times, d = simulate(norm, p)   # A consumed twice as fast as B made
    assert abs((d["A"] + 2 * d["B"]) - 1.3).max() < 1e-8, "A + 2B not conserved"
t("8a A + A -> B rate = k*A^2, A+2B conserved", t8)

def t8b():
    sh = make_sheet([("S", "c", 2.0), ("E", "c", 0.3), ("P", "c", 0.0)],
                    [{"id": "cat", "kind": "massaction", "inputs": ["S", "E"], "outputs": ["P", "E"], "k": "kc"}],
                    {"kc": (0.2, "1/(uM*s)")})
    norm, rates = rates_at(sh, {"S": 2.0, "E": 0.3})
    assert abs(rates[0] - 0.2 * 2.0 * 0.3) < 1e-12, rates
    norm = normalize(sh); built, p = full(norm); times, d = simulate(norm, p)
    assert np.all(np.abs(d["E"] - 0.3) < 1e-12), "catalyst changed"
t("8b catalyst S+E->P+E: rate k*S*E, E unchanged", t8b)

# ---------------------------------------------------------------- 9 zero order
def t9():
    sh = make_sheet([("P", "c", 0.0), ("Q", "c", 0.0)],
                    [{"id": "mk", "kind": "massaction", "inputs": [], "outputs": ["P"], "k": "kp"},
                     {"id": "mkg", "kind": "general", "inputs": [], "outputs": ["Q"], "rate": "kp*2"},
                     {"id": "sk", "kind": "sink", "species": ["P"], "k": "kd"}],
                    {"kp": (0.5, "uM/s"), "kd": (0.1, "1/s")}, t_end=200.0, points=5)
    norm = normalize(sh); built, p = full(norm); times, d = simulate(norm, p)
    want = 0.5 / 0.1 * (1 - np.exp(-0.1 * times))
    assert np.max(np.abs(d["P"] - want)) < 1e-7, np.max(np.abs(d["P"] - want))
    assert np.max(np.abs(d["Q"] - 1.0 * times)) < 1e-7
t("9 zero-order production (massaction + general) and sink", t9)

# ---------------------------------------------------------------- 10 duplicates
def t10():
    n = copy.deepcopy(NORM); dup = dict(n["reactions"][0]); dup["id"] = "dup_of_first"; n["reactions"].append(dup)
    raises(lambda: build_model(n), "ident")
    n2 = copy.deepcopy(NORM)   # a different k does not make it a duplicate of the same inputs/outputs? (rule: same kind, inputs, outputs, k or expr)
    d2 = dict(n2["reactions"][1]); d2["id"] = "dup2"; n2["reactions"].append(d2)
    raises(lambda: build_model(n2), "ident")
t("10 duplicate identical reactions -> SheetError", t10)

def t10b():  # inputs in a different order are still identical
    sh = make_sheet([("A", "c", 1.0), ("B", "c", 1.0), ("C", "c", 0.0)],
                    [{"id": "r1", "kind": "massaction", "inputs": ["A", "B"], "outputs": ["C"], "k": "k1"}],
                    {"k1": (0.1, "1/(uM*s)")})
    n = normalize(sh); d = copy.deepcopy(n["reactions"][0]); d["id"] = "r2"; d["inputs"] = ["B", "A"]; n["reactions"].append(d)
    raises(lambda: build_model(n), "ident")
t("10b duplicate with reordered inputs -> SheetError", t10b)

# ---------------------------------------------------------------- 11 variants and reversible
def t11():
    sh = make_sheet([("A", "c", 1.0), ("B", "c", 0.5), ("C", "c", 0.0)],
                    [{"id": "bind", "kind": "massaction", "inputs": ["A", "B"], "outputs": ["C"], "k": "kf", "k_reverse": "kr"}],
                    {"kf": (0.1, "1/(uM*s)"), "kr": (0.01, "1/s")}, t_end=200.0, points=21)
    norm = normalize(sh); assert [r["id"] for r in norm["reactions"]] == ["bind_fwd", "bind_rev"]
    built, p = full(norm); times, d = simulate(norm, p)
    assert abs(d["C"][-1] - 0.425834) < 1e-5, d["C"][-1]
    assert np.max(np.abs(d["A"] + d["C"] - 1.0)) < 1e-8
t("11a reversible binding A+B<->C at 200 s gives C=0.425834", t11)

def t11b():
    sh = make_sheet([("A", "c", 1.0), ("B", "c", 0.0)],
                    [{"id": "a_off", "kind": "sink", "species": ["A"], "k": "kd", "when": {"variant": "deg", "is": "on"}},
                     {"id": "a_to_b", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "kd", "when": {"variant": "deg", "is": "off"}}],
                    {"kd": (0.1, "1/s")}, variants={"deg": {"options": ["on", "off"], "selected": "off"}}, t_end=10.0, points=6)
    norm = normalize(sh); assert [r["id"] for r in norm["reactions"]] == ["a_to_b"]
    built, p = full(norm); m = libsbml.readSBMLFromFile(p).getModel(); assert m.getNumReactions() == 1
    times, d = simulate(norm, p); assert abs(d["B"][-1] - (1 - math.exp(-1.0))) < 1e-7
t("11b variant-selected sheet builds, only selected reactions in SBML", t11b)

# ---------------------------------------------------------------- 12 time unit h
def t12():
    sh = make_sheet([("X", "c", 2.0)], [{"id": "s", "kind": "sink", "species": ["X"], "k": "kd"}],
                    {"kd": (0.5, "1/h")}, tunit="h", t_end=5.0, points=6)
    norm = normalize(sh); assert norm["time_unit"] == "h"
    built, p = full(norm); times, d = simulate(norm, p)
    assert abs(times[-1] - 5.0) < 1e-9 and len(times) == 6
    assert abs(d["X"][-1] - 2.0 * math.exp(-2.5)) < 1e-7
t("12 time unit h: t_end unchanged, correct decay", t12)

# ---------------------------------------------------------------- extras
def t13():
    sp = {"id": "X", "compartment": "medium"}
    assert sbml_species_id(sp) == "X_medium"
    sh = make_sheet([("X", "c", 1.0)], [{"id": "s", "kind": "sink", "species": ["X"], "k": "kd"}], {"kd": (0.1, "1/s")})
    norm = normalize(sh); built = build_model(norm)
    assert set(built.species) == {"X"}
    assert built.norm is norm
t("13 sbml_species_id and Built attributes", t13)

def t14():  # simulate loads a fresh file (does not depend on in-memory state) and the SBML has no extra reactions with 0 sinks
    sh = make_sheet([("X", "c", 1.0), ("Y", "c", 0.0)],
                    [{"id": "conv", "kind": "massaction", "inputs": ["X"], "outputs": ["Y"], "k": "k1"}], {"k1": (0.1, "1/s")})
    norm = normalize(sh); built, p = full(norm); del built
    times, d = simulate(norm, p)
    assert abs(d["X"][-1] + d["Y"][-1] - 1.0) < 1e-9
    assert libsbml.readSBMLFromFile(p).getModel().getNumReactions() == 1
t("14 no hidden dilution/extra reactions; mass conserved", t14)

p_ = sum(1 for _, ok, _ in R if ok); f_ = [(n, m) for n, ok, m in R if not ok]
for n, m in f_: print("  FAIL", n, "::", m)
print(f"test_sheet_build: {p_} passed, {len(f_)} failed")
sys.exit(1 if f_ else 0)
