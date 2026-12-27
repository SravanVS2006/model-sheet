"""Tests for the 0.1.2 behaviours: reserved names, units on Hill/MM constants, warnings, tanh in SBML, duplicate guard, run()."""
import copy, io, os, sys, tempfile, warnings, contextlib
warnings.filterwarnings("ignore")
import numpy as np, roadrunner
import modelsheet
from modelsheet import *
import modelsheet.runner as runmod
from modelsheet.checks import CheckResult

TMP = tempfile.mkdtemp(); R = []
def t(name, fn):
    try:
        r = fn()
        if r is False: raise AssertionError('check returned False')
        R.append((name, True, ""))
    except Exception as e: R.append((name, False, f"{type(e).__name__}: {str(e)[:220]}"))
def mk(species, reactions, params, comps=None, t_end=20.0, points=11, name="t", **x):
    s = {"meta": {"name": name, "time_unit": "s", "conc_unit": "uM", "mode": "spec"},
         "compartments": {k: {"volume": v, "count": 1} for k, v in (comps or {"c": 1.0}).items()},
         "species": [dict(id=a, compartment=b, ic=c, **({"role": d[0]} if d else {})) for a, b, c, *d in species],
         "parameters": {k: {"value": v[0], "units": v[1], "source": "t"} for k, v in params.items()},
         "reactions": reactions, "run": {"t_end": t_end, "points": points}}
    s.update(x); return s
def G(expr, params=None, name="t"):
    p = {"d": (0.1, "1/s")}; p.update(params or {})
    return mk([("x", "c", 3.0), ("P", "c", 0.0)], [{"id": "g", "kind": "general", "inputs": [], "outputs": ["P"], "rate": expr},
              {"id": "s", "kind": "sink", "species": ["P"], "k": "d"}], p, name=name)
def codes(sh, level="error"): return {p.code for p in lint_sheet(sh) if p.level == level}
def raises(fn, frag):
    try: fn()
    except SheetError as e:
        assert frag in str(e), f"'{frag}' not in: {e}"; return
    raise AssertionError("no SheetError")
def rr_rates(sh, state):
    n = normalize(sh); p = os.path.join(TMP, "r.xml"); write_sbml(build_model(n), p)
    rr = roadrunner.RoadRunner(p)
    for k, v in state.items(): rr[f"[{k}_c]"] = v
    return np.array(rr.getReactionRates())

# ---- reserved names
t("param named lambda stops", lambda: "RESERVED_WORD" in codes(G("lam*x", {"lambda": (1.0, "1/s")})))
t("species named in stops", lambda: "RESERVED_WORD" in codes(mk([("in", "c", 1.0)], [{"id": "s", "kind": "sink", "species": ["in"], "k": "d"}], {"d": (0.1, "1/s")})))
t("param pi stops", lambda: "RESERVED_SBML" in codes(G("pi*x", {"pi": (2.0, "1/s")})))
t("param avogadro stops", lambda: "RESERVED_SBML" in codes(G("x", {"avogadro": (2.0, "1/s")})))
t("param sqrt stops", lambda: "RESERVED_SBML" in codes(G("x", {"sqrt": (2.0, "1/s")})))
t("time hint", lambda: raises(lambda: normalize(G("x*time")), "not supported in this version"))
# ---- units on Hill / MM constants
H = lambda **kw: mk([("R", "c", 0.0), ("Y", "c", 2.0)], [{"id": "h", "kind": "hill", "regulator": "Y", "outputs": ["R"], "vmax": "v", "K": "K", "n": 2}],
                    {"v": (1.0, kw.get("vu", "uM/s")), "K": (1.0, kw.get("Ku", "uM"))})
t("hill good units clean", lambda: not codes(H()))
t("hill K as 1/uM flagged with hint", lambda: raises(lambda: check_sheet(H(Ku="1/uM")), "association constant"))
t("hill K in nM flagged", lambda: "UNITS_MISMATCH" in codes(H(Ku="nM")))
t("hill vmax wrong time unit flagged", lambda: "UNITS_MISMATCH" in codes(H(vu="uM/min")))
MM = lambda **kw: mk([("S", "c", 5.0), ("P", "c", 0.0), ("E", "c", 0.2)], [{"id": "m", "kind": "michaelis_menten", "substrate": "S", "outputs": ["P"], "kcat": "kc", "enzyme": "E", "Km": "Km"}],
                     {"kc": (1.5, kw.get("ku", "1/s")), "Km": (2.0, kw.get("Kmu", "uM"))})
t("MM good units clean", lambda: not codes(MM()))
t("MM kcat wrong units flagged", lambda: "UNITS_MISMATCH" in codes(MM(ku="uM/s")))
t("MM Km wrong units flagged", lambda: "UNITS_MISMATCH" in codes(MM(Kmu="1/uM")))
# ---- warnings
t("min/max note", lambda: any("min() or max()" in w for w in normalize(G("min(x,2)"))["warnings"]))
t("no min/max note otherwise", lambda: not any("min() or max()" in w for w in normalize(G("x*2"))["warnings"]))
PAR = mk([("A", "c", 1.0), ("B", "c", 0.0)], [{"id": "r1", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k1"},
         {"id": "r2", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k2"}], {"k1": (0.1, "1/s"), "k2": (0.1, "1/s")})
t("parallel pathways: warning, not error", lambda: any("parallel pathways" in w for w in normalize(PAR)["warnings"]))
t("parallel pathways build and simulate (equal values, different names)", lambda: (lambda n: (write_sbml(build_model(n), os.path.join(TMP, "p.xml")),
   simulate(n, os.path.join(TMP, "p.xml"))[1]["B"][-1] > 0.8)[1] or 1 / 0)(normalize(PAR)))
t("same parameter name twice is still an error", lambda: "REACTION_DUPLICATE" in codes(mk([("A", "c", 1.0), ("B", "c", 0.0)],
   [{"id": "r1", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k1"}, {"id": "r2", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k1"}], {"k1": (0.1, "1/s")})))
def builder_dup_same_name():
    n = normalize(PAR); n["reactions"][1]["k_name"] = "k1"
    raises(lambda: build_model(n), "identical")
t("builder still rejects identical reactions (same parameter name)", builder_dup_same_name)
TR = mk([("X", "m", 1.0), ("Y", "s", 0.0), ("Z", "u", 0.0)], [{"id": "a", "kind": "transport", "species": "X", "to": "Y", "k": "k1"}, {"id": "b", "kind": "transport", "species": "X", "to": "Z", "k": "k2"}],
        {"k1": (0.1, "1/s"), "k2": (0.1, "1/s")}, comps={"m": 1.0, "s": 1.0, "u": 1.0})
t("two transports out of one species: no parallel warning", lambda: not any("parallel" in w for w in normalize(TR)["warnings"]))
t("empty compartment warning", lambda: any("holds no species" in p.message for p in lint_sheet(mk([("A", "c", 1.0)], [{"id": "s", "kind": "sink", "species": ["A"], "k": "d"}], {"d": (0.1, "1/s")}, comps={"c": 1.0, "e": 1.0}))))
# ---- tanh and log in SBML
for x in (0.7, 3.0, -2.0, 400.0, -400.0):
    t(f"tanh via SBML at x={x}", lambda x=x: (lambda r: abs(r[0] - np.tanh(x)) < 1e-9 or 1 / 0)(rr_rates(G("tanh(x)"), {"x": x})))
t("tanh of an expression", lambda: abs(rr_rates(G("2*tanh(x-1)+tanh(0.5)"), {"x": 2.0})[0] - (2 * np.tanh(1.0) + np.tanh(0.5))) < 1e-9 or 1 / 0)
t("log is natural in SBML", lambda: abs(rr_rates(G("log(x)"), {"x": 3.0})[0] - np.log(3.0)) < 1e-9 or 1 / 0)
t("Expr.to_text(sbml=True) has no tanh/log", lambda: (lambda s: "tanh" not in s and "ln(" in s)(parse_expression("tanh(x)+log(y)").to_text(sbml=True)))
t("Expr.to_text default unchanged", lambda: "tanh(" in parse_expression("tanh(x)").to_text())
# ---- run()
def quiet_run(sheet, **kw):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): out = run(sheet, outdir=TMP, download=False, **kw)
    return out, buf.getvalue()
def run_name():
    out, txt = quiet_run(G("x*0.1", name="my model/1")); assert out["ok"]
    assert os.path.exists(os.path.join(TMP, "my_model_1.xml")) and os.path.exists(os.path.join(TMP, "my_model_1.png"))
t("run(): file name sanitised", run_name)
def run_warn_repeat():
    out, txt = quiet_run(G("min(x,2)", name="w1"))
    assert txt.count("min() or max()") == 2 and "READ BEFORE USING THESE RESULTS" in txt, txt.count("min() or max()")
t("run(): warnings printed at start and again at the end", run_warn_repeat)
def run_fail_banner():
    real = runmod.run_checks
    runmod.run_checks = lambda n, p: real(n, p) + [CheckResult("forced", "FAIL", "test")]
    try: out, txt = quiet_run(G("x*0.1", name="f1"))
    finally: runmod.run_checks = real
    assert not out["ok"] and "DO NOT USE THESE RESULTS" in txt
t("run(): failed check prints a banner and ok=False", run_fail_banner)
t("run(): ok=True on a clean model", lambda: quiet_run(G("x*0.1", name="ok1"))[0]["ok"] or 1 / 0)
def run_numpy_float():
    sh = G("x*0.1", name="np1"); sh["parameters"]["d"]["value"] = np.float64(0.1); sh["extra"] = {1, 2}
    out, _ = quiet_run(sh); assert out["ok"]
t("run(): numpy floats and odd objects in the sheet do not crash hashing", run_numpy_float)
def run_empty_comp():
    out, _ = quiet_run(mk([("A", "c", 1.0)], [{"id": "s", "kind": "sink", "species": ["A"], "k": "d"}], {"d": (0.1, "1/s")}, comps={"c": 1.0, "e": 1.0}, name="ec")); assert out["ok"]
t("run(): empty compartment does not crash the plot", run_empty_comp)
def run_stops():
    bad = G("x", name="bad"); bad["parameters"]["d"]["value"] = None
    try: quiet_run(bad)
    except SystemExit as e: assert "STOPPED" in str(e); return
    raise AssertionError("did not stop")
t("run(): missing value stops with a message", run_stops)
# ---- bioscrape (optional)
try:
    import bioscrape
    from bioscrape.types import Model
    from bioscrape.simulator import py_simulate_model
    def bs_case(expr):
        def f():
            n = normalize(G(expr)); p = os.path.join(TMP, "bs.xml"); write_sbml(build_model(n), p)
            tt = np.linspace(0, n["t_end"], n["points"]); ref = reference_solve(n, tt)
            df = py_simulate_model(tt, Model=Model(sbml_filename=p))
            assert np.max(np.abs(np.array(df["P_c"]) - ref["P"])) <= 1e-6 * max(1e-9, np.max(np.abs(ref["P"])))
        return f
    for ex in ("tanh(x)", "log(x+1)", "min(x,2)+max(x,0.5)", "exp(-x)", "x^1.5"): t("bioscrape reads and agrees: " + ex, bs_case(ex))
except ImportError:
    print("(bioscrape not installed: bioscrape tests skipped)")
p = sum(1 for _, ok, _ in R if ok); f = [(n, m) for n, ok, m in R if not ok]
for n, m in f: print("  FAIL", n, "::", m)
print(f"test_release: {p} passed, {len(f)} failed"); sys.exit(1 if f else 0)
