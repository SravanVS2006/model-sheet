"""Tests for 0.1.4 bug fixes found by an independent builder review."""
import copy, io, os, sys, tempfile, warnings, contextlib
warnings.filterwarnings("ignore")
import biocrnpyler as bcp
from modelsheet import *
import modelsheet.runner as runmod

TMP = tempfile.mkdtemp(); R = []
def t(name, fn):
    try:
        r = fn()
        if r is False: raise AssertionError("check returned False")
        R.append((name, True, ""))
    except Exception as e: R.append((name, False, f"{type(e).__name__}: {str(e)[:230]}"))
U = lambda v, u: {"value": v, "units": u, "source": "t"}
def mk(species, reactions, params, comps=None, **x):
    s = {"meta": {"name": "t", "time_unit": "s", "conc_unit": "uM", "mode": "spec"},
         "compartments": {k: {"volume": v, "count": 1} for k, v in (comps or {"c": 1.0}).items()},
         "species": [dict(id=a, compartment=b, ic=c, **({"role": d[0]} if d else {})) for a, b, c, *d in species],
         "parameters": {k: U(*v) for k, v in params.items()}, "reactions": reactions, "run": {"t_end": 5, "points": 6}}
    s.update(x); return s
def codes(sh, lv="error"): return {p.code for p in lint_sheet(sh) if p.level == lv}
def quiet_run(sh):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): out = runmod.run(sh, outdir=TMP, download=False)
    return out
def two(idA, comp, idB="Y"):
    return mk([(idA, comp, 1.0), (idB, comp, 0.0)], [{"id": "r", "kind": "massaction", "inputs": [idA], "outputs": [idB], "k": "k"}], {"k": (0.1, "1/s")}, comps={comp: 1.0})

# ---- naming: lint must agree with what bioCRNpyler really does (property test over many pairs)
PAIRS = [("X_cell", "cell"), ("X_cell2", "cell"), ("A_c", "c"), ("c_c", "c"), ("X_cm", "cm"), ("X_cmx", "cm"), ("X_in", "cell"), ("X_out", "medium"), ("cellX", "cell"),
         ("S_ext", "medium"), ("Xc", "c"), ("a_b_c", "b"), ("mRNA_1", "cell"), ("P", "cell"), ("X_medium", "med"), ("X_med", "medium")]
def naming_property():
    wrong = []
    for i, c in PAIRS:
        real = str(bcp.Species(i, compartment=bcp.Compartment(c))); ok_name = (real == f"{i}_{c}")
        stopped = "SPECIES_NAME" in codes(two(i, c))
        if ok_name == stopped: wrong.append((i, c, real, "stopped" if stopped else "allowed"))      # must be allowed exactly when the names agree
        if not stopped:
            out = quiet_run(dict(two(i, c), meta={"name": "nm", "time_unit": "s", "conc_unit": "uM", "mode": "spec"})); assert out["ok"], (i, c)
    assert not wrong, wrong
t("naming: lint stops exactly the ids that bioCRNpyler would rename, and every allowed pair really runs", naming_property)
t("the pair the old skill text suggested (X_cell in cell) is stopped with a helpful message", lambda: any("Rename it" in p.message for p in lint_sheet(two("X_cell", "cell")) if p.code == "SPECIES_NAME"))
t("compartment called default is stopped", lambda: "COMP_NAME" in codes(two("X", "default")))
t("compartment called Default (any case) is stopped", lambda: "COMP_NAME" in codes(two("X", "Default")))
def two_comp_run():
    sh = mk([("X_out", "medium", 4.0), ("X_in", "cell", 0.0)], [{"id": "mv", "kind": "transport", "species": "X_out", "to": "X_in", "k": "k", "k_reverse": "kr"}], {"k": (0.05, "1/s"), "kr": (0.02, "1/s")}, comps={"medium": 1.0, "cell": 0.1})
    sh["meta"]["name"] = "tc"; assert quiet_run(sh)["ok"]
t("the safe pair X_out / X_in in medium / cell runs end to end", two_comp_run)
# ---- when.is must be a real option
WH = lambda is_: mk([("A", "c", 1.0), ("B", "c", 0.0)], [{"id": "r", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k", "when": {"variant": "v", "is": is_}}], {"k": (0.1, "1/s")}, variants={"v": {"options": ["a", "b"], "selected": "a"}})
t("when.is typo is stopped", lambda: "WHEN_OPTION" in codes(WH("typo")))
t("when.is valid option is accepted", lambda: not codes(WH("b")) and not codes(WH("a")))
# ---- negatives
NEG = lambda **kw: mk([("A", "c", 1.0), ("B", "c", 0.0)], [kw.get("rx", {"id": "r", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": kw.get("k", "k")})], {"k": (kw.get("kv", 0.1), "1/s"), **kw.get("extra", {})})
t("literal negative k stopped", lambda: "K_NEGATIVE" in codes(NEG(k=-1)))
t("negative k parameter stopped", lambda: "K_NEGATIVE" in codes(NEG(kv=-0.1)))
t("negative k stopped even with unit_check off", lambda: "K_NEGATIVE" in codes(dict(NEG(k=-1), meta={"name": "t", "time_unit": "s", "conc_unit": "uM", "mode": "spec", "unit_check": "off"})))
HN = lambda K=1.0, n=2, v=1.0: mk([("R", "c", 0.0), ("Y", "c", 2.0)], [{"id": "h", "kind": "hill", "regulator": "Y", "outputs": ["R"], "vmax": "v", "K": "K", "n": n}], {"v": (v, "uM/s"), "K": (K, "uM")})
t("negative Hill K stopped", lambda: "K_NEGATIVE" in codes(HN(K=-1.0)))
t("negative Hill n stopped", lambda: "K_NEGATIVE" in codes(HN(n=-2)))
t("negative Hill vmax stopped", lambda: "K_NEGATIVE" in codes(HN(v=-1.0)))
t("zero and positive values are fine", lambda: not codes(HN(K=1.0, n=2, v=0.0)))
# ---- initial values
IC = lambda f: mk([("A", "c", f), ("B", "c", 0.0)], [{"id": "r", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k"}], {"k": (0.1, "1/s")})
t("negative ic formula stopped at lint", lambda: "IC_VALUE" in codes(IC("-k*4")))
t("ic formula dividing by zero stopped at lint", lambda: "IC_FORMULA" in codes(IC("1/0")))
t("good ic formula accepted", lambda: not codes(IC("k*4")))
# ---- derived
DV = lambda f, k0=0.5: dict(IC(1.0), parameters={"k0": U(k0, "1/s"), "k": {"value": f, "units": "1/s", "source": "derived"}})
t("derived formula that divides by zero says it cannot be computed (not 'missing')", lambda: (lambda c: "DERIVED_FORMULA" in c and "VALUES_MISSING" not in c)(codes(DV("k0/0"))))
t("derived with a truly missing input is still VALUES_MISSING", lambda: "VALUES_MISSING" in codes(DV("k0*2", k0=None)))
t("good derived accepted", lambda: not codes(DV("k0*2")))
# ---- formulas
def _raises(f):
    try: f()
    except SheetError: return True
    return False
t("min with one argument rejected at parse", lambda: _raises(lambda: parse_expression("min(2)")))
t("max with one argument rejected at parse", lambda: _raises(lambda: parse_expression("max(x)")))
t("min and max with two or three arguments still fine", lambda: parse_expression("min(x,2)+max(x,y,3)").evaluate({"x": 1, "y": 5}) == 1 + 5)
t("a comparison cannot be written as a rate formula (clean error)", lambda: _raises(lambda: parse_expression("0 < a < 1", allow_compare=True).to_text()))
# ---- demo
def demo_all_numeric():
    sh = IC(1.0); sh["meta"]["mode"] = "demo"; assert normalize(sh)["watermark"] is True
t("demo mode is watermarked even when every value was typed in", demo_all_numeric)
t("spec mode is not watermarked", lambda: normalize(IC(1.0))["watermark"] is False)

p_ = sum(1 for _, ok, _ in R if ok); f_ = [(n, m) for n, ok, m in R if not ok]
for n, m in f_: print("  FAIL", n, "::", m)
print(f"test_v014: {p_} passed, {len(f_)} failed"); sys.exit(1 if f_ else 0)
