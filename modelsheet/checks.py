"""sheet_checks.py -- independent checks of a model built from a "model sheet".

Depends ONLY on `norm` (the dict returned by sheet_core.normalize) and on the path of an SBML file.
It never imports bioCRNpyler, so the checks stay independent of how the model was built.
Uses: sheet_core.parse_expression (formulas), numpy/scipy (reference solve), libroadrunner + libsbml (the model).

Public API
  CheckResult(name, status, detail)      status: "PASS" | "FAIL" | "SKIP" | "INFO"
  reference_solve(norm, times)           {species_id: array}   (scipy Radau, from norm only)
  reference_rhs(norm, state)             {species_id: d/dt}    (clamped species give 0)
  conserved_moieties(norm)               [{"weights": {species_id: w}, "note": str}]
  spec_vs_model_table(norm, sbml_path)   (rows, all_ok)
  run_checks(norm, sbml_path)            [CheckResult] x 13
  format_report(results, norm)           str
"""
import warnings
from collections import namedtuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import null_space

from .core import parse_expression

ABS_FLOOR = 1e-15   # absolute floor in trajectory comparisons: small enough that a species near 1e-13 is still checked

CheckResult = namedtuple("CheckResult", "name status detail")

NOTICE = ("NOTICE: these checks show the model is internally consistent with the sheet. "
          "They do NOT validate the units, the parameter values, the mechanism or the biology.")
RNG_SEED_RATES = 12345
RNG_SEED_TABLE = 7


# ------------------------------------------------------------------ reference model (from norm only)
def _compile(norm):
    """Parse every general rate once. -> list of (reaction, Expr or None)."""
    return [(r, parse_expression(r["expr"]) if r["kind"] == "general" else None) for r in norm["reactions"]]


def _flux(r, expr, env):
    if r["kind"] == "massaction":
        f = float(r["k"])
        for i in r["inputs"]:                       # a repeated reactant repeats in the product
            f *= env[i]
        return f
    return float(expr.evaluate(env))


def _rhs_dict(norm, compiled, state):
    env = dict(norm["params"]); env.update(state)
    d = {s["id"]: 0.0 for s in norm["species"]}
    for r, expr in compiled:
        f = _flux(r, expr, env)
        for i in r["inputs"]: d[i] -= f             # +1 per output listed, -1 per input listed
        for o in r["outputs"]: d[o] += f
    for s in norm["species"]:
        if s["clamped"]: d[s["id"]] = 0.0
    return d


def reference_rhs(norm, state):
    """state {species_id: conc} -> {species_id: d/dt}. Clamped species have 0."""
    return _rhs_dict(norm, _compile(norm), state)


def reference_solve(norm, times):
    """Independent solve from norm only (scipy Radau, rtol 1e-11, atol 1e-20 or tighter) -> {species_id: np.ndarray}."""
    times = np.asarray(times, float)
    ids = [s["id"] for s in norm["species"]]
    compiled = _compile(norm)

    def rhs(_t, y):
        d = _rhs_dict(norm, compiled, dict(zip(ids, y)))
        return [d[i] for i in ids]

    y0 = [s["ic"] for s in norm["species"]]
    sol = solve_ivp(rhs, (min(0.0, times[0]), max(times[-1], 1e-300)), y0, t_eval=times,
                    method="Radau", rtol=1e-11, atol=min(1e-20, (norm.get("solver") or {}).get("atol", 1e-20)))
    if not sol.success:
        raise RuntimeError(f"reference solve failed: {sol.message}")
    return {i: sol.y[k] for k, i in enumerate(ids)}


# ------------------------------------------------------------------ conservation
def _column(r):
    c = {}
    for i in r["inputs"]: c[i] = c.get(i, 0.0) - 1.0
    for o in r["outputs"]: c[o] = c.get(o, 0.0) + 1.0
    return c


def _rref_rows(M, tol=1e-9):
    M = np.array(M, float); rows, cols = M.shape; piv = 0
    for c in range(cols):
        if piv >= rows: break
        p = piv + int(np.argmax(np.abs(M[piv:, c])))
        if abs(M[p, c]) < tol: continue
        M[[piv, p]] = M[[p, piv]]; M[piv] /= M[piv, c]
        for r in range(rows):
            if r != piv: M[r] -= M[r, c] * M[piv]
        piv += 1
    return M[:piv]


def conserved_moieties(norm):
    """Independent conserved combinations (left null space of the effective stoichiometry).
    A transport pair (same transport id) is ONE column: frm -1, to +ratio. Clamped species do not take part."""
    free = [s["id"] for s in norm["species"] if not s["clamped"]]
    idx = {s: k for k, s in enumerate(free)}
    cols, groups = [], {}
    for r in norm["reactions"]:
        if r.get("transport"): groups.setdefault(r["transport"]["id"], []).append(r)
        else: cols.append(_column(r))
    for rs in groups.values():
        by = {r["transport"]["role"]: r for r in rs}
        if "out" in by and "in" in by:
            ratio = by["in"]["transport"]["ratio"]; c = _column(by["out"])
            for k, v in _column(by["in"]).items(): c[k] = c.get(k, 0.0) + ratio * v
            cols.append(c)
        else:
            c = {}
            for r in rs:
                for k, v in _column(r).items(): c[k] = c.get(k, 0.0) + v
            cols.append(c)
    if not free: return []
    N = np.zeros((len(free), len(cols)))
    for j, c in enumerate(cols):
        for s, v in c.items():
            if s in idx: N[idx[s], j] = v
    B = np.eye(len(free)) if not cols else null_space(N.T, rcond=1e-10).T
    if B.size == 0: return []
    out = []
    for row in _rref_rows(B):
        row = np.where(np.abs(row) < 1e-9, 0.0, row)
        nz = np.abs(row[row != 0.0])
        if nz.size == 0: continue
        row = row / nz.min()
        w = {free[k]: round(float(v), 10) for k, v in enumerate(row) if v != 0.0}
        out.append({"weights": w, "note": "sum of " + " + ".join(f"{v:g}*{s}" for s, v in w.items()) + " stays constant"})
    return out


# ------------------------------------------------------------------ SBML / roadrunner helpers
def _read_model(sbml_path):
    import libsbml
    doc = libsbml.readSBMLFromFile(str(sbml_path))
    if doc.getModel() is None:
        msg = doc.getError(0).getMessage().strip()[:120] if doc.getNumErrors() else "no model"
        raise RuntimeError(f"cannot read SBML file: {msg}")
    return libsbml, doc, doc.getModel()


def _new_rr(sbml_path, scale=1.0, solver=None):
    import roadrunner
    sv = solver or {"rtol": 1e-10, "atol": 1e-20, "max_steps": 1000000}
    rr = roadrunner.RoadRunner(str(sbml_path))
    rr.integrator.relative_tolerance = sv["rtol"] * scale
    rr.integrator.absolute_tolerance = sv["atol"] * scale
    try: rr.integrator.maximum_num_steps = int(sv["max_steps"])
    except Exception: pass
    return rr


def _run_rr(norm, sbml_path, scale=1.0):
    rr = _new_rr(sbml_path, scale, norm.get("solver"))
    sel = ["time"] + [f"[{s['full_name']}]" for s in norm["species"]]
    res = rr.simulate(0, norm["t_end"], norm["points"], selections=sel)
    return {"time": np.array(res[:, 0]), **{s["id"]: np.array(res[:, k + 1]) for k, s in enumerate(norm["species"])}}


def _set_state_and_rates(norm, rr, state, reactions=False):
    rr.reset()
    for s in norm["species"]:
        rr[f"[{s['full_name']}]"] = float(state[s["id"]])
    if reactions:
        return dict(zip(rr.model.getReactionIds(), [float(x) for x in rr.getReactionRates()]))
    ids = list(rr.model.getFloatingSpeciesIds()); got = dict(zip(ids, [float(x) for x in rr.getRatesOfChange()]))
    return {s["id"]: got[s["full_name"]] for s in norm["species"]}


def _random_states(norm, seed, n):
    rng = np.random.default_rng(seed)
    return [{s["id"]: float(v) for s, v in zip(norm["species"], rng.uniform(0.1, 5.0, len(norm["species"])))} for _ in range(n)]


def _net_text(net):
    return ", ".join(f"{s}{v:+g}" for s, v in sorted(net.items())) or "(no net change)"


# ------------------------------------------------------------------ spec vs model
def spec_vs_model_table(norm, sbml_path):
    """Match SBML reactions to norm reactions by net stoichiometry, compare rates at one random state.
    rows: dicts with keys reaction, sbml_reaction, net_change, rate_sheet, rate_model, ok."""
    _lib, _doc, model = _read_model(sbml_path)
    to_norm = {s["full_name"]: s["id"] for s in norm["species"]}
    sbml = []
    for k in range(model.getNumReactions()):
        rx = model.getReaction(k); net = {}
        for ref, sign in [(rx.getReactant(j), -1.0) for j in range(rx.getNumReactants())] + \
                         [(rx.getProduct(j), 1.0) for j in range(rx.getNumProducts())]:
            sid = to_norm.get(ref.getSpecies(), ref.getSpecies())
            net[sid] = net.get(sid, 0.0) + sign * (ref.getStoichiometry() if ref.isSetStoichiometry() else 1.0)
        sbml.append((rx.getId(), {s: round(v, 9) for s, v in net.items() if abs(v) > 1e-12}))
    state = _random_states(norm, RNG_SEED_TABLE, 1)[0]
    rr = _new_rr(sbml_path); rm = _set_state_and_rates(norm, rr, state, reactions=True)
    env = dict(norm["params"]); env.update(state)
    key = lambda net: frozenset(net.items())
    used, rows = set(), []
    for r, expr in _compile(norm):
        net = {k: round(v, 9) for k, v in _column(r).items() if abs(v) > 1e-12}
        rate_sheet = _flux(r, expr, env)
        cands = [(sid, sn) for sid, sn in sbml if sid not in used and key(sn) == key(net)]
        if not cands:
            rows.append({"reaction": r["id"], "sbml_reaction": None, "net_change": _net_text(net),
                         "rate_sheet": rate_sheet, "rate_model": None, "ok": False}); continue
        sid = min((c[0] for c in cands), key=lambda c: abs(rm[c] - rate_sheet)); used.add(sid)
        ok = abs(rm[sid] - rate_sheet) <= max(1e-8 * abs(rate_sheet), 1e-12)
        rows.append({"reaction": r["id"], "sbml_reaction": sid, "net_change": _net_text(net),
                     "rate_sheet": rate_sheet, "rate_model": rm[sid], "ok": bool(ok)})
    for sid, sn in sbml:
        if sid not in used:
            rows.append({"reaction": None, "sbml_reaction": sid, "net_change": _net_text(sn),
                         "rate_sheet": None, "rate_model": rm[sid], "ok": False})
    return rows, all(r["ok"] for r in rows)


# ------------------------------------------------------------------ the checks
class _Ctx:
    """Lazily computed, shared between checks. A failed computation re-raises for every check that needs it."""
    def __init__(self, norm, path):
        self.norm, self.path, self._c = norm, path, {}

    def get(self, key, fn):
        if key not in self._c:
            try: self._c[key] = (True, fn())
            except Exception as e: self._c[key] = (False, e)
        ok, v = self._c[key]
        if not ok: raise v
        return v

    sbml = property(lambda s: s.get("sbml", lambda: _read_model(s.path)))
    run = property(lambda s: s.get("run", lambda: _run_rr(s.norm, s.path)))
    ref = property(lambda s: s.get("ref", lambda: reference_solve(s.norm, s.run["time"])))


def _worst(norm, a, b, abs_tol, rel_tol):
    """Largest |a-b| / allowed over species. -> (ratio, species_id, diff, allowed)"""
    best = (-1.0, None, 0.0, 1.0)
    for s in norm["species"]:
        i = s["id"]; diff = float(np.max(np.abs(a[i] - b[i]))); allowed = abs_tol + rel_tol * float(np.max(np.abs(b[i])))
        if diff / allowed > best[0]: best = (diff / allowed, i, diff, allowed)
    return best


def _c_ic(ctx):
    _l, _d, m = ctx.sbml; bad = []
    for s in ctx.norm["species"]:
        sp = m.getSpecies(s["full_name"])
        if sp is None: bad.append(f"{s['full_name']} missing in SBML"); continue
        size = m.getCompartment(sp.getCompartment()).getSize() or 1.0
        v = sp.getInitialConcentration() if sp.isSetInitialConcentration() else sp.getInitialAmount() / size
        if abs(v - s["ic"]) > 1e-30 + 1e-9 * abs(s["ic"]): bad.append(f"{s['full_name']} sbml={v:g} sheet={s['ic']:g}")
    n = len(ctx.norm["species"])
    return ("FAIL", "; ".join(bad[:4])) if bad else ("PASS", f"all {n} initial concentrations equal the sheet (clamped included)")


def _c_comp(ctx):
    _l, _d, m = ctx.sbml; bad = []
    for k in range(m.getNumCompartments()):
        c = m.getCompartment(k)
        if not c.isSetSize() or abs(c.getSize() - 1.0) > 1e-12: bad.append(f"{c.getId()}={c.getSize() if c.isSetSize() else 'unset'}")
    n = m.getNumCompartments()
    return ("FAIL", "not size 1.0: " + ", ".join(bad)) if bad else ("PASS", f"{n} compartments, all size 1.0")


def _c_valid(ctx):
    lib, doc, _m = ctx.sbml; doc.checkConsistency()
    sev = [doc.getError(i).getSeverity() for i in range(doc.getNumErrors())]
    errs = sum(1 for v in sev if v >= lib.LIBSBML_SEV_ERROR)
    first = next((doc.getError(i).getMessage().strip()[:100] for i in range(doc.getNumErrors()) if doc.getError(i).getSeverity() >= lib.LIBSBML_SEV_ERROR), "")
    return ("FAIL", f"{errs} error-severity items, first: {first}") if errs else ("PASS", f"0 error-severity items ({len(sev)} warnings/info)")


def _c_count(ctx):
    _l, _d, m = ctx.sbml; a, b = m.getNumReactions(), len(ctx.norm["reactions"])
    return ("PASS" if a == b else "FAIL", f"SBML has {a} reactions, sheet has {b}")


def _c_traj(ctx):
    ratio, sid, diff, allowed = _worst(ctx.norm, ctx.run, ctx.ref, ABS_FLOOR, 1e-6)
    return ("PASS" if ratio <= 1 else "FAIL",
            f"worst species {sid}: max|diff|={diff:.2e}, allowed {allowed:.2e} ({len(ctx.run['time'])} times, {len(ctx.norm['species'])} species)")


def _c_rates(ctx):
    rr = _new_rr(ctx.path); compiled = _compile(ctx.norm); worst = (-1.0, None, 0.0, 0.0)
    for state in _random_states(ctx.norm, RNG_SEED_RATES, 3):
        got = _set_state_and_rates(ctx.norm, rr, state); want = _rhs_dict(ctx.norm, compiled, state)
        for i in want:
            allowed = max(1e-8 * abs(want[i]), 1e-12); diff = abs(got[i] - want[i])
            if diff / allowed > worst[0]: worst = (diff / allowed, i, diff, allowed)
    return ("PASS" if worst[0] <= 1 else "FAIL", f"3 random states: worst species {worst[1]}: |diff|={worst[2]:.2e}, allowed {worst[3]:.2e}")


def _c_finite(ctx):
    v = np.array([ctx.run[s["id"]] for s in ctx.norm["species"]])
    if not np.all(np.isfinite(v)): return "FAIL", "NaN or inf in the trajectory"
    bad = [s["id"] for s in ctx.norm["species"]
           if float(np.min(ctx.run[s["id"]])) < -(1e-9 * float(np.max(np.abs(ctx.run[s["id"]]))) + 1e-18)]
    return ("PASS" if not bad else "FAIL"), (f"all values finite; most negative value {v.min():.2e} (allowed per species: 1e-9 x its maximum)"
                                             if not bad else f"negative values beyond the allowance in: {', '.join(bad[:5])}")


def _c_conv(ctx):
    tight = _run_rr(ctx.norm, ctx.path, scale=0.1)
    ratio, sid, diff, allowed = _worst(ctx.norm, ctx.run, tight, ABS_FLOOR, 1e-4)
    return ("PASS" if ratio <= 1 else "FAIL"), f"tolerances 10x tighter: worst species {sid}: max|diff|={diff:.2e}, allowed {allowed:.2e}"


def _c_clamped(ctx):
    cl = [s for s in ctx.norm["species"] if s["clamped"]]
    if not cl: return "SKIP", "no clamped species in this sheet"
    d = [(float(np.max(np.abs(ctx.run[s["id"]] - s["ic"]))), s["id"]) for s in cl]; w = max(d)
    return ("PASS" if w[0] <= 1e-10 * max(abs(c["ic"]) for c in cl) + 1e-18 else "FAIL"), \
        f"{len(cl)} clamped species; largest change from the sheet value {w[0]:.2e} ({w[1]})"


def _c_cons(ctx):
    ms = conserved_moieties(ctx.norm)
    if not ms: return "INFO", "no conserved moieties (open system, or every species has a way out)"
    worst, txt = 0.0, ""
    for m in ms:
        S = sum(w * ctx.run[i] for i, w in m["weights"].items()); S0 = S[0]
        drift = float(np.max(np.abs(S - S0))); rel = drift / (abs(S0) + 1e-12 / 1e-8)
        if rel >= worst: worst, txt = rel, m["note"]
        if drift > 1e-8 * abs(S0) + 1e-12: return "FAIL", f"{m['note']} drifts by {drift:.2e} (S0={S0:.4g})"
    return "PASS", f"{len(ms)} conserved moiety(ies) constant; largest relative drift {worst:.1e} ({txt})"


def _c_reload(ctx):
    again = _run_rr(ctx.norm, ctx.path)
    ratio, sid, diff, allowed = _worst(ctx.norm, again, ctx.run, ABS_FLOOR, 1e-9)
    return ("PASS" if ratio <= 1 else "FAIL"), f"file-integrity check only (same file, same engine): max|diff|={diff:.2e}"


def _c_sinks(ctx):
    n = ctx.norm; sinks, via_transport = set(), {}
    for r in n["reactions"]:
        if len(r["inputs"]) == 1 and not r["outputs"]:
            sinks.add(r["inputs"][0]); via_transport.setdefault(r["inputs"][0], []).append(bool(r.get("transport")))
    none = [s["id"] for s in n["species"] if not s["clamped"] and s["id"] not in sinks]
    only_tr = [s for s, f in via_transport.items() if all(f)]
    txt = ("species with no 'X -> nothing' step: " + ", ".join(none)) if none else "every non-clamped species has an 'X -> nothing' step"
    if only_tr: txt += "; leave only by transport: " + ", ".join(only_tr)
    return "INFO", txt


def _c_spec(ctx):
    rows, ok = spec_vs_model_table(ctx.norm, ctx.path)
    bad = [r for r in rows if not r["ok"]]
    if ok: return "PASS", f"{len(rows)} of {len(ctx.norm['reactions'])} reactions matched by net change; rates agree at a random state"
    desc = [f"{r['reaction'] or '(extra SBML)'}/{r['sbml_reaction'] or 'no match'} [{r['net_change']}]" for r in bad[:3]]
    return "FAIL", f"{len(bad)} of {len(rows)} rows differ: " + "; ".join(desc)


_CHECKS = [("ic_in_sbml", _c_ic), ("compartments_size_1", _c_comp), ("sbml_valid", _c_valid), ("reaction_count", _c_count),
           ("trajectory_vs_reference", _c_traj), ("rates_vs_reference", _c_rates), ("non_negative_finite", _c_finite),
           ("convergence", _c_conv), ("clamped_constant", _c_clamped), ("conservation", _c_cons),
           ("sbml_reload_same", _c_reload), ("species_without_sink", _c_sinks), ("spec_vs_model", _c_spec)]


def run_checks(norm, sbml_path):
    """All 13 checks. A failing or crashing check never stops the others."""
    ctx = _Ctx(norm, sbml_path); out = []
    for name, fn in _CHECKS:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                status, detail = fn(ctx)
        except Exception as e:
            status, detail = "FAIL", f"ERROR {type(e).__name__}: {str(e)[:200]}"
        out.append(CheckResult(name, status, " ".join(str(detail).split())))
    return out


def format_report(results, norm):
    count = lambda k: sum(1 for r in results if r.status == k)
    lines = []
    if norm.get("watermark"): lines.append("DEMO VALUES - NOT EVIDENCE")
    lines += [NOTICE, f"Model: {norm.get('name', 'model')}  (time unit {norm.get('time_unit', '?')}, concentration unit {norm.get('conc_unit', '?')})"]
    lines += [f"[{r.status}] {r.name} :: {r.detail}" for r in results]
    lines += [f"INTERNAL-CONSISTENCY CHECKS: {count('PASS')} passed, {count('FAIL')} failed, {count('SKIP')} skipped", NOTICE]
    return "\n".join(lines)
