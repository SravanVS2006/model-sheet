import copy, os, sys, tempfile, warnings, re
warnings.filterwarnings("ignore")
import numpy as np
import libsbml
import biocrnpyler as b
from modelsheet.core import EXAMPLE_SHEET, normalize, parse_expression
from modelsheet.checks import (CheckResult, reference_solve, reference_rhs, conserved_moieties,
                          spec_vs_model_table, run_checks, format_report)

TMP = tempfile.mkdtemp()

# ---------------------------------------------------------------- TEST-ONLY SBML builder (not part of sheet_checks.py)
def build_sbml(norm, path):
    comps = {n: b.Compartment(n, size=1.0) for n in norm["compartments"]}
    sp = {s["id"]: b.Species(s["id"], compartment=comps[s["compartment"]]) for s in norm["species"]}
    pars = {k: b.ParameterEntry(k, v) for k, v in norm["params"].items()}
    rxns = []
    for r in norm["reactions"]:
        ins = [sp[i] for i in r["inputs"]]; outs = [sp[o] for o in r["outputs"]]
        if r["kind"] == "massaction":
            prop = b.MassAction(k_forward=r["k"])
        else:
            e = parse_expression(r["expr"])
            used = [n for n in e.names if n in sp]; usedp = [n for n in e.names if n in pars]
            prop = b.GeneralPropensity(e.to_text(rename={n: str(sp[n]) for n in used}),
                                       [sp[n] for n in used], [pars[n] for n in usedp])
        rxns.append(b.Reaction(ins, outs, propensity_type=prop))
    ic = {sp[s["id"]]: s["ic"] for s in norm["species"]}
    crn = b.ChemicalReactionNetwork(species=list(sp.values()), reactions=rxns, initial_concentration_dict=ic)
    assert crn.write_sbml_file(path)
    return path

def mini(comps, species, params, reactions, t_end=100, points=11):
    return {"meta": {"name": "mini", "time_unit": "s", "conc_unit": "uM", "mode": "spec"},
            "compartments": {n: {"volume": v, "count": 1} for n, v in comps.items()},
            "species": species,
            "parameters": {k: {"value": v, "units": u, "source": "test"} for k, (v, u) in params.items()},
            "reactions": reactions, "run": {"t_end": t_end, "points": points}}

def sp(i, c, ic, role="state"):
    return {"id": i, "compartment": c, "ic": ic, "role": role}

def edit_sbml(src, fn, name):
    doc = libsbml.readSBMLFromFile(src); fn(doc.getModel())
    out = os.path.join(TMP, name); libsbml.writeSBMLToFile(doc, out); return out

def status(results, name):
    return {r.name: r.status for r in results}[name]

R = []
def t(name, fn):
    try: fn(); R.append((name, True, ""))
    except Exception as e: R.append((name, False, f"{type(e).__name__}: {str(e)[:200]}"))

NORM = normalize(EXAMPLE_SHEET)
EX_PATH = build_sbml(NORM, os.path.join(TMP, "example.xml"))
NAMES = ["ic_in_sbml", "compartments_size_1", "sbml_valid", "reaction_count", "trajectory_vs_reference",
         "rates_vs_reference", "non_negative_finite", "convergence", "clamped_constant", "conservation",
         "sbml_reload_same", "species_without_sink", "spec_vs_model"]

# ---------------------------------------------------------------- A. example passes
RES_A = run_checks(NORM, EX_PATH)
def a_names(): assert [r.name for r in RES_A] == NAMES, [r.name for r in RES_A]
def a_status():
    bad = [(r.name, r.status, r.detail) for r in RES_A
           if r.status not in ("PASS",) and r.name not in ("conservation", "species_without_sink")]
    assert not bad, bad
    assert status(RES_A, "conservation") in ("PASS", "INFO")
    assert status(RES_A, "species_without_sink") == "INFO"
def a_types(): assert all(isinstance(r, CheckResult) and r.status in ("PASS", "FAIL", "SKIP", "INFO") and r.detail for r in RES_A)
t("A names/order of 13 checks", a_names); t("A all pass on the example", a_status); t("A result type", a_types)
t("A sink INFO names Sub", lambda: "Sub" in {r.name: r.detail for r in RES_A}["species_without_sink"] or 1 / 0)

# ---------------------------------------------------------------- B. reference_solve closed forms
def decay():
    s = mini({"c": 1.0}, [sp("A", "c", 2.0), sp("B", "c", 0.0)], {"k": (0.07, "1/s")},
             [{"id": "r", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k"}], t_end=50, points=26)
    n = normalize(s); tt = np.linspace(0, 50, 26); y = reference_solve(n, tt)
    assert np.max(np.abs(y["A"] - 2 * np.exp(-0.07 * tt))) < 1e-8
    assert np.max(np.abs(y["B"] - 2 * (1 - np.exp(-0.07 * tt)))) < 1e-8
t("B A->B exp decay", decay)
CLOSED = mini({"medium": 1.0, "sensor": 0.1}, [sp("X", "medium", 3.0), sp("Xs", "sensor", 0.0)], {"kt": (0.05, "1/s")},
              [{"id": "mv", "kind": "transport", "species": "X", "to": "Xs", "k": "kt"}], t_end=100, points=11)
def transport():
    n = normalize(CLOSED); tt = np.linspace(0, 100, 11); y = reference_solve(n, tt)
    assert np.max(np.abs(y["X"] - 3 * np.exp(-0.05 * tt))) < 1e-8
    assert np.max(np.abs(y["Xs"] - 30 * (1 - np.exp(-0.05 * tt)))) < 1e-8
t("B two-compartment transport (1.0 and 0.1)", transport)

# ---------------------------------------------------------------- C. conserved moieties
def cons_closed():
    m = conserved_moieties(normalize(CLOSED)); assert len(m) == 1, m
    w = m[0]["weights"]; assert abs(w["X"] - 10) < 1e-9 and abs(w["Xs"] - 1) < 1e-9, w
    assert isinstance(m[0]["note"], str)
t("C closed transport -> {X:10, Xs:1}", cons_closed)
def cons_open():
    s = mini({"c": 1.0}, [sp("P", "c", 0.0)], {"k": (0.1, "uM/s"), "d": (0.1, "1/s")},
             [{"id": "mk", "kind": "general", "inputs": [], "outputs": ["P"], "rate": "k"},
              {"id": "dg", "kind": "sink", "species": ["P"], "k": "d"}])
    assert conserved_moieties(normalize(s)) == []
t("C open production system -> none", cons_open)
def cons_decay():
    s = mini({"c": 1.0}, [sp("A", "c", 2.0), sp("B", "c", 0.0)], {"k": (0.07, "1/s")},
             [{"id": "r", "kind": "massaction", "inputs": ["A"], "outputs": ["B"], "k": "k"}])
    m = conserved_moieties(normalize(s)); assert len(m) == 1 and m[0]["weights"] == {"A": 1.0, "B": 1.0}, m
t("C A->B gives A+B", cons_decay)
t("C example has no moiety", lambda: conserved_moieties(NORM) == [] or 1 / 0)

# ---------------------------------------------------------------- D. mutation tests
def run_mut(fn, name, norm=NORM, src=EX_PATH):
    return run_checks(norm, edit_sbml(src, fn, name))
def mut_rate():
    def f(m): kl = m.getReaction("r1").getKineticLaw(); p = kl.getLocalParameter(0); p.setValue(p.getValue() * 1.1)
    r = run_mut(f, "m_rate.xml")
    for n in ("trajectory_vs_reference", "rates_vs_reference", "spec_vs_model"): assert status(r, n) == "FAIL", (n, status(r, n))
t("D(i) rate constant +10% in SBML", mut_rate)
def mut_ic():
    def f(m): s = m.getSpecies("Sub_medium"); s.setInitialConcentration(s.getInitialConcentration() * 1.2)
    r = run_mut(f, "m_ic.xml")
    for n in ("ic_in_sbml", "trajectory_vs_reference"): assert status(r, n) == "FAIL", (n, status(r, n))
t("D(ii) one initial concentration changed", mut_ic)
def mut_comp():
    r = run_mut(lambda m: m.getCompartment("sensor").setSize(0.5), "m_comp.xml")
    assert status(r, "compartments_size_1") == "FAIL"
t("D(iii) compartment size 0.5", mut_comp)
def mut_del():
    r = run_mut(lambda m: m.removeReaction("r3"), "m_del.xml")
    for n in ("reaction_count", "spec_vs_model", "trajectory_vs_reference", "rates_vs_reference"): assert status(r, n) == "FAIL", (n, status(r, n))
t("D(iv) one reaction deleted", mut_del)
def mut_swap():
    s = mini({"c": 1.0}, [sp("A", "c", 2.0), sp("B", "c", 0.0), sp("C", "c", 0.0)], {"k": (0.07, "1/s")},
             [{"id": "r", "kind": "massaction", "inputs": ["A"], "outputs": ["B", "B", "C"], "k": "k"}], t_end=30, points=7)
    n = normalize(s); p = build_sbml(n, os.path.join(TMP, "swap.xml"))
    base = run_checks(n, p)
    assert all(x.status in ("PASS", "INFO", "SKIP") for x in base), [(x.name, x.status, x.detail) for x in base if x.status not in ("PASS", "INFO", "SKIP")]
    def f(m):
        prods = m.getReaction("r0").getListOfProducts()
        a, b_ = prods.get(0), prods.get(1); sa, sb = a.getSpecies(), b_.getSpecies(); a.setSpecies(sb); b_.setSpecies(sa)
    r = run_mut(f, "m_swap.xml", n, p)
    for nm in ("trajectory_vs_reference", "rates_vs_reference", "spec_vs_model"): assert status(r, nm) == "FAIL", (nm, status(r, nm), r)
t("D(v) two species swapped in one reaction's products", mut_swap)

# ---------------------------------------------------------------- E. repeated reactant and catalyst
def rep_reactant():
    s = mini({"c": 1.0}, [sp("A", "c", 1.0), sp("B", "c", 0.0)], {"k": (0.3, "1/(uM*s)")},
             [{"id": "dim", "kind": "massaction", "inputs": ["A", "A"], "outputs": ["B"], "k": "k"}])
    d = reference_rhs(normalize(s), {"A": 2.0, "B": 0.5})
    assert abs(d["A"] - (-2 * 0.3 * 4.0)) < 1e-12 and abs(d["B"] - 0.3 * 4.0) < 1e-12, d
t("E A+A->B rates", rep_reactant)
def catalyst():
    s = mini({"c": 1.0}, [sp("S", "c", 1.0), sp("P", "c", 0.0), sp("E", "c", 0.5)], {"k": (0.3, "1/(uM*s)")},
             [{"id": "cat", "kind": "massaction", "inputs": ["S", "E"], "outputs": ["P", "E"], "k": "k"}])
    d = reference_rhs(normalize(s), {"S": 2.0, "P": 0.0, "E": 0.5})
    assert abs(d["S"] + 0.3) < 1e-12 and abs(d["P"] - 0.3) < 1e-12 and abs(d["E"]) < 1e-15, d
t("E catalyst listed on both sides", catalyst)
def clamped_catalyst():
    d = reference_rhs(NORM, {"Sub": 4.0, "X": 0.0, "Enz": 0.5, "Xs": 0.0, "R": 0.0})
    assert abs(d["X"] - 0.2 * 4.0 * 0.5) < 1e-12 and d["Enz"] == 0.0 and abs(d["Sub"] + 0.4) < 1e-12, d
t("E clamped enzyme: rate uses it, it never changes", clamped_catalyst)
def general_catalyst():
    s = mini({"c": 1.0}, [sp("S", "c", 1.0), sp("P", "c", 0.0), sp("E", "c", 0.5)], {"k": (0.3, "uM/s")},
             [{"id": "g", "kind": "general", "inputs": ["S", "E"], "outputs": ["P", "E"], "rate": "k*S*E/(1+S)"}])
    d = reference_rhs(normalize(s), {"S": 2.0, "P": 0.0, "E": 0.5}); v = 0.3 * 2 * 0.5 / 3
    assert abs(d["S"] + v) < 1e-12 and abs(d["P"] - v) < 1e-12 and abs(d["E"]) < 1e-15, d
t("E general catalyst", general_catalyst)

# ---------------------------------------------------------------- F. report text
def report():
    txt = format_report(RES_A, NORM); lines = txt.splitlines()
    notice = "NOTICE: these checks show the model is internally consistent with the sheet. They do NOT validate the units, the parameter values, the mechanism or the biology."
    assert txt.count(notice) == 2 and lines[0] == notice and lines[-1] == notice, lines[:2]
    c = {k: sum(1 for r in RES_A if r.status == k) for k in ("PASS", "FAIL", "SKIP")}
    assert lines[-2] == f"INTERNAL-CONSISTENCY CHECKS: {c['PASS']} passed, {c['FAIL']} failed, {c['SKIP']} skipped", lines[-2]
    assert "ALL CHECKS PASSED" not in txt.upper() and "DEMO VALUES" not in txt
    assert all(r.name in txt for r in RES_A)
t("F summary line, notice twice, no banner", report)
def report_demo():
    txt = format_report(RES_A, dict(NORM, watermark=True)); assert txt.splitlines()[0] == "DEMO VALUES - NOT EVIDENCE"
    assert txt.count("NOTICE: these checks") == 2
t("F demo banner is the first line", report_demo)
def report_fail():
    r = list(RES_A[:2]) + [CheckResult("x", "FAIL", "bad"), CheckResult("y", "SKIP", "no")]
    assert "INTERNAL-CONSISTENCY CHECKS: 2 passed, 1 failed, 1 skipped" == format_report(r, NORM).splitlines()[-2]
t("F counts failed and skipped", report_fail)

# ---------------------------------------------------------------- G. robustness + table
def missing_file():
    r = run_checks(NORM, os.path.join(TMP, "nope.xml")); assert [x.name for x in r] == NAMES
    for n in ("ic_in_sbml", "sbml_valid", "trajectory_vs_reference", "spec_vs_model"):
        assert status(r, n) == "FAIL" and "ERROR" in {x.name: x.detail for x in r}[n], n
t("G missing SBML file: 13 results, SBML checks FAIL with ERROR", missing_file)
def table():
    rows, ok = spec_vs_model_table(NORM, EX_PATH)
    assert ok and len(rows) == len(NORM["reactions"]), (ok, len(rows))
    assert set(rows[0]) == {"reaction", "sbml_reaction", "net_change", "rate_sheet", "rate_model", "ok"}
    assert all(abs(r["rate_sheet"] - r["rate_model"]) <= 1e-8 * abs(r["rate_sheet"]) + 1e-12 for r in rows)
t("G spec_vs_model_table keys and match", table)
def table_bad():
    p = edit_sbml(EX_PATH, lambda m: m.removeReaction("r1"), "tb.xml"); rows, ok = spec_vs_model_table(NORM, p)
    assert not ok and any(r["sbml_reaction"] is None and not r["ok"] for r in rows)
t("G unmatched reaction reported", table_bad)

p = sum(1 for _, ok, _ in R if ok); f = [(n, m) for n, ok, m in R if not ok]
print(f"test_sheet_checks: {p} passed, {len(f)} failed"); [print("  FAIL", n, m) for n, m in f]; sys.exit(1 if f else 0)
