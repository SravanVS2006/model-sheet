"""Tests for 0.1.3: coefficients, macros, derived parameters, used-only missing values, observables, constraints,
solver settings, unit_check off, tiny-species tolerance."""
import copy, io, os, sys, tempfile, warnings, contextlib
warnings.filterwarnings("ignore")
import numpy as np, libsbml, roadrunner
from modelsheet import *
import modelsheet.runner as runmod
from modelsheet.checks import CheckResult, reference_rhs

TMP = tempfile.mkdtemp(); R = []
def t(name, fn):
    try:
        r = fn()
        if r is False: raise AssertionError("check returned False")
        R.append((name, True, ""))
    except Exception as e: R.append((name, False, f"{type(e).__name__}: {str(e)[:230]}"))
def mk(species, reactions, params, comps=None, t_end=30.0, points=16, name="t", **x):
    s = {"meta": {"name": name, "time_unit": "s", "conc_unit": "uM", "mode": "spec"},
         "compartments": {k: {"volume": v, "count": 1} for k, v in (comps or {"c": 1.0}).items()},
         "species": [dict(id=a, compartment=b, ic=c, **({"role": d[0]} if d else {})) for a, b, c, *d in species],
         "parameters": {k: {"value": v[0], "units": v[1], "source": "t"} for k, v in params.items()},
         "reactions": reactions, "run": {"t_end": t_end, "points": points}}
    s.update(x); return s
def codes(sh, level="error"): return {p.code for p in lint_sheet(sh) if p.level == level}
def raises(fn, frag):
    try: fn()
    except SheetError as e:
        assert frag in str(e), f"'{frag}' not in: {e}"; return
    raise AssertionError("no SheetError")
def check_all(sh, name="m"):
    n = normalize(sh); p = os.path.join(TMP, name + ".xml"); write_sbml(build_model(n), p)
    r = run_checks(n, p); bad = [(x.name, x.detail[:80]) for x in r if x.status == "FAIL"]
    assert not bad, bad
    return n, p, r
def quiet_run(sh):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): out = runmod.run(sh, outdir=TMP, download=False)
    return out, buf.getvalue()
SINK = lambda s, k="d": {"id": f"sk_{s}", "kind": "sink", "species": [s], "k": k}

# ------------------------------------------------ stoichiometry coefficients
CO = mk([("A", "c", 2.0), ("B", "c", 0.0)], [{"id": "dim", "kind": "massaction", "inputs": [{"species": "A", "coeff": 2}], "outputs": ["B"], "k": "k"}], {"k": (0.3, "1/(uM*s)")})
t("coeff dict equals repeated ids", lambda: normalize(CO)["reactions"][0]["inputs"] == ["A", "A"])
t("coeff dict: units order uses expanded count", lambda: not codes(CO))
t("coeff dict runs and checks pass", lambda: check_all(CO, "co"))
t("coeff 0 rejected", lambda: "STOICH" in codes(mk([("A", "c", 1.0)], [{"id": "x", "kind": "massaction", "inputs": [{"species": "A", "coeff": 0}], "outputs": [], "k": "k"}], {"k": (0.3, "1/s")})))
t("coeff 2.5 rejected", lambda: "STOICH" in codes(mk([("A", "c", 1.0)], [{"id": "x", "kind": "massaction", "inputs": [{"species": "A", "coeff": 2.5}], "outputs": [], "k": "k"}], {"k": (0.3, "1/s")})))
t("coeff in general reaction", lambda: normalize(mk([("A", "c", 1.0), ("B", "c", 0.0)], [{"id": "g", "kind": "general", "inputs": [{"species": "A", "coeff": 3}], "outputs": [{"species": "B", "coeff": 2}], "rate": "k*A"}], {"k": (0.3, "1/s")}))["reactions"][0]["outputs"] == ["B", "B"])
# ------------------------------------------------ macros
MAC = mk([("x", "c", 3.0), ("P", "c", 0.0)], [{"id": "g", "kind": "general", "inputs": [], "outputs": ["P"], "rate": "vmax*phi*act"}, SINK("P")],
         {"d": (0.1, "1/s"), "vmax": (2.0, "uM/s"), "K": (1.5, "uM"), "n0": (2, "-")},
         macros=[{"id": "act", "expr": "x^n0/(K^n0+x^n0)"}, {"id": "phi", "expr": "1-act/2"}])
t("macros chain (phi uses act)", lambda: check_all(MAC, "mac"))
t("macro result equals hand calculation", lambda: (lambda n: abs(reference_rhs(n, {"x": 3.0, "P": 0.0})["P"] - 2.0 * (1 - (9 / (2.25 + 9)) / 2) * (9 / (2.25 + 9))) < 1e-12)(normalize(MAC)) or 1 / 0)
t("macro used before it is defined is an error", lambda: "MACRO" in codes(mk([("x", "c", 1.0)], [SINK("x")], {"d": (0.1, "1/s")}, macros=[{"id": "a", "expr": "b+1"}, {"id": "b", "expr": "x"}])))
t("macro clashing with a species is an error", lambda: "MACRO" in codes(mk([("x", "c", 1.0)], [SINK("x")], {"d": (0.1, "1/s")}, macros=[{"id": "x", "expr": "1"}])))
t("macro with unknown name is an error", lambda: "MACRO" in codes(mk([("x", "c", 1.0)], [SINK("x")], {"d": (0.1, "1/s")}, macros=[{"id": "a", "expr": "zzz+1"}])))
LONG = mk([("x", "c", 1.0), ("P", "c", 0.0)], [{"id": "g", "kind": "general", "inputs": [], "outputs": ["P"], "rate": "m25"}, SINK("P")], {"d": (0.1, "1/s")},
          macros=[{"id": "m0", "expr": "x+1"}] + [{"id": f"m{i}", "expr": f"(m{i-1}*1.01+0.5*exp(-x/10))" } for i in range(1, 26)])
t("formula longer than 400 chars after expansion builds, simulates and passes all checks", lambda: (lambda n: len(n["reactions"][0]["expr"]) > 400 or 1 / 0)(check_all(LONG, "long")[0]))
BLOW = mk([("x", "c", 1.0)], [SINK("x")], {"d": (0.1, "1/s")}, macros=[{"id": "m0", "expr": "x+1"}] + [{"id": f"m{i}", "expr": f"m{i-1}+m{i-1}*m{i-1}"} for i in range(1, 16)])
t("macros that multiply their own length stop with an explanation", lambda: raises(lambda: normalize(BLOW), "multiplies the length"))
# ------------------------------------------------ derived parameters
DER = mk([("A", "c", 1.0), ("B", "c", 0.0)], [{"id": "r", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k_eff"}], {"k0": (0.2, "1/s"), "f": (0.5, "-")})
DER["parameters"]["k_eff"] = {"value": "k0*f", "units": "1/s", "source": "derived"}
t("derived parameter value", lambda: abs(normalize(DER)["params"]["k_eff"] - 0.1) < 1e-15)
t("derived parameter drives the model", lambda: check_all(DER, "der"))
t("derived formula recorded", lambda: normalize(DER)["param_formulas"] == {"k_eff": "k0*f"})
def der_chain():
    s = copy.deepcopy(DER); s["parameters"]["k_eff"]["value"] = "k1*2"; s["parameters"]["k1"] = {"value": "k0*f", "units": "1/s", "source": "d"}
    assert abs(normalize(s)["params"]["k_eff"] - 0.2) < 1e-15
t("derived chain resolves in any order", der_chain)
def der_cycle():
    s = copy.deepcopy(DER); s["parameters"]["k_eff"]["value"] = "k1"; s["parameters"]["k1"] = {"value": "k_eff", "units": "1/s", "source": "d"}
    assert "DERIVED_CYCLE" in codes(s)
t("derived loop detected", der_cycle)
t("derived with unknown name", lambda: "DERIVED_NAMES" in codes(dict(DER, parameters={**DER["parameters"], "k_eff": {"value": "zz*2", "units": "1/s", "source": "d"}})))
def der_missing_input():
    s = copy.deepcopy(DER); s["parameters"]["k0"]["value"] = None
    raises(lambda: normalize(s), "k_eff [1/s] (derived")
t("derived with a missing input is listed as missing", der_missing_input)
# ------------------------------------------------ missing values only matter when used
VAR = mk([("A", "c", 1.0), ("B", "c", 0.0)], [{"id": "f", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "kfast", "when": {"variant": "v", "is": "fast"}},
        {"id": "s", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "kslow", "when": {"variant": "v", "is": "slow"}}],
        {"kfast": (None, "1/s"), "kslow": (0.1, "1/s")}, variants={"v": {"options": ["fast", "slow"], "selected": "slow"}})
t("unused missing parameter does not block the run", lambda: (not codes(VAR)) and "PARAM_UNUSED_MISSING" in codes(VAR, "info"))
t("normalize works and drops the unused parameter", lambda: "kfast" not in normalize(VAR)["params"] and check_all(VAR, "var"))
def var_flip():
    s = copy.deepcopy(VAR); s["variants"]["v"]["selected"] = "fast"; assert "VALUES_MISSING" in codes(s)
t("same parameter blocks when its variant is selected", var_flip)
def var_unset():
    s = copy.deepcopy(VAR); s["variants"]["v"]["selected"] = None; c = codes(s); assert "VARIANT_UNSET" in c and "VALUES_MISSING" in c
t("variant unset: both the choice and the values are asked for", var_unset)
t("missing value used in an initial-value formula still blocks", lambda: "VALUES_MISSING" in codes(mk([("A", "c", "m0*2")], [SINK("A")], {"d": (0.1, "1/s"), "m0": (None, "uM")})))
# ------------------------------------------------ observables
OBS = mk([("A", "c", 1.0), ("B", "c", 0.0)], [{"id": "r", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k"}], {"k": (0.1, "1/s"), "g": (3.0, "-")},
         observables=[{"id": "ratio", "expr": "B/(A+B)", "units": "-"}, {"id": "scaled", "expr": "g*B"}])
def obs_series():
    n = normalize(OBS); p = os.path.join(TMP, "obs.xml"); write_sbml(build_model(n), p); tt, d = simulate(n, p)
    o = observable_series(n, tt, d); assert np.allclose(o["ratio"], d["B"] / (d["A"] + d["B"])) and np.allclose(o["scaled"], 3 * d["B"])
t("observables evaluated along the trajectory", obs_series)
t("observable with unknown name", lambda: "OBS_NAMES" in codes(dict(OBS, observables=[{"id": "o", "expr": "zz"}])))
t("observable id clashing with a species", lambda: "OBS_CLASH" in codes(dict(OBS, observables=[{"id": "A", "expr": "B"}])))
def obs_run():
    out, txt = quiet_run(dict(OBS, meta=dict(OBS["meta"], name="obsrun")))
    assert out["ok"] and os.path.exists(os.path.join(TMP, "obsrun_timeseries.csv"))
    head = open(os.path.join(TMP, "obsrun_timeseries.csv")).readline().strip(); assert head == "time (s),A,B,ratio,scaled", head
t("run(): observables in the time-series file and figure", obs_run)
# ------------------------------------------------ constraints
CON = lambda expr, **pv: mk([("A", "c", 1.0)], [SINK("A", "kd")], {"kd": (pv.get("kd", 0.1), "1/s"), "a": (pv.get("a", 0.5), "-"), "b": (pv.get("b", 2.0), "-")}, constraints=[{"expr": expr}])
t("constraint satisfied", lambda: not codes(CON("0 < a < 1")))
t("constraint violated names the values", lambda: raises(lambda: normalize(CON("0 < a < 1", a=1.5)), "a=1.5"))
t("constraint with two parameters", lambda: not codes(CON("b > a + 1")) and "CONSTRAINT_FAILED" in codes(CON("b > a + 5")))
t("prose is rejected cleanly (not a crash)", lambda: "CONSTRAINT_FORMULA" in codes(CON("K_total > X0, so that phi is fine")))
t("constraint on a species is rejected", lambda: "CONSTRAINT_NAMES" in codes(CON("A > 0")))
t("constraints are not allowed in rate formulas", lambda: raises(lambda: parse_expression("a < b"), "not allowed"))
# ------------------------------------------------ solver settings and units switch
t("solver defaults", lambda: normalize(CON("0<a<1"))["solver"] == {"rtol": 1e-10, "atol": 1e-20, "max_steps": 1000000})
def solver_custom():
    s = CON("0<a<1"); s["run"].update(rtol=1e-9, atol=1e-30, max_steps=2000000); n = normalize(s)
    assert n["solver"] == {"rtol": 1e-9, "atol": 1e-30, "max_steps": 2000000}; check_all(s, "sv")
t("solver settings pass through and the model still passes every check", solver_custom)
t("silly solver values rejected", lambda: "RUN_SOLVER" in codes(dict(CON("0<a<1"), run={"t_end": 10, "points": 5, "rtol": 0.5})))
MIXED = mk([("n", "c", 100.0), ("m", "c", 0.0)], [{"id": "r", "kind": "massaction", "inputs": ["n"], "outputs": ["m"], "k": "k"}], {"k": (0.1, "L/(g*h)")})
t("unreadable units give only a warning", lambda: not codes(MIXED))
def units_off():
    s = copy.deepcopy(MIXED); s["parameters"]["k"]["units"] = "1/(nM*s)"; assert "UNITS_MISMATCH" in codes(s)
    s["meta"]["unit_check"] = "off"; assert not codes(s)
t("meta.unit_check off silences recognised-but-different units", units_off)
t("bad unit_check value", lambda: "UNIT_CHECK" in codes(dict(MIXED, meta=dict(MIXED["meta"], unit_check="maybe"))))
# ------------------------------------------------ the tiny-species blind spot
TINY = mk([("P", "c", 0.0)], [{"id": "mk", "kind": "massaction", "inputs": [], "outputs": ["P"], "k": "kp"}, SINK("P")], {"kp": (1e-14, "uM/s"), "d": (0.1, "1/s")}, t_end=60.0, points=31)
def tiny_ok():
    n, p, r = check_all(TINY, "tiny"); tt, d = simulate(n, p); assert 0 < d["P"].max() < 1e-12, d["P"].max()
t("species near 1e-13 uM: model passes all checks", tiny_ok)
def tiny_mutation():
    n = normalize(TINY); p = os.path.join(TMP, "tiny_bad.xml"); write_sbml(build_model(n), p)
    doc = libsbml.readSBMLFromFile(p); m = doc.getModel()
    for i in range(m.getNumReactions()):
        rx = m.getReaction(i)
        if rx.getNumReactants() == 0: lp = rx.getKineticLaw().getLocalParameter(0); lp.setValue(lp.getValue() * 1.1)
    libsbml.writeSBMLToFile(doc, p); r = run_checks(n, p)
    st = {x.name: x.status for x in r}; assert st["trajectory_vs_reference"] == "FAIL", st
t("a 10% error on a species near 1e-13 uM is now caught", tiny_mutation)
# ------------------------------------------------ everything together, with bioscrape
try:
    import bioscrape
    from bioscrape.types import Model
    from bioscrape.simulator import py_simulate_model
    def bs_macro():
        n = normalize(MAC); p = os.path.join(TMP, "bsm.xml"); write_sbml(build_model(n), p)
        tt = np.linspace(0, n["t_end"], n["points"]); ref = reference_solve(n, tt)
        df = py_simulate_model(tt, Model=Model(sbml_filename=p))
        assert np.max(np.abs(np.array(df["P_c"]) - ref["P"])) <= 1e-6 * np.max(np.abs(ref["P"]))
    t("bioscrape reads a macro-expanded model and agrees", bs_macro)
except ImportError:
    print("(bioscrape not installed: skipped)")
p = sum(1 for _, ok, _ in R if ok); f = [(n, m) for n, ok, m in R if not ok]
for n, m in f: print("  FAIL", n, "::", m)
print(f"test_v013: {p} passed, {len(f)} failed"); sys.exit(1 if f else 0)
