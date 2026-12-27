"""sheet_build.py -- turn a normalised model sheet (sheet_core.normalize output) into a bioCRNpyler model,
write SBML, and simulate it with libRoadRunner.

    norm  = normalize(sheet)
    built = build_model(norm)
    write_sbml(built, "model.xml")
    times, data = simulate(norm, "model.xml")      # data = {species_id: array}, conc_unit / time_unit of the sheet

Nothing is added beyond the reactions in norm["reactions"]: no dilution, no hidden steps.
"""
from collections import namedtuple

import numpy as np
import biocrnpyler as b

from .core import SheetError, parse_expression

Built = namedtuple("Built", "crn species norm")


def sbml_species_id(sp):
    """sp: one entry of norm['species'] -> the id bioCRNpyler/SBML gives it: <id>_<compartment>."""
    return f"{sp['id']}_{sp['compartment']}"


def _reaction_key(r):
    kind = r["kind"]
    rate = ("k", r.get("k_name") or float(r["k"])) if kind == "massaction" else ("e", r["expr"])   # same parameter NAME = same reaction
    return (kind, tuple(sorted(r["inputs"])), tuple(sorted(r["outputs"])), rate)


def _sbml_formula(expr_obj, rename):
    """Formula text for SBML. Species ids are renamed to full names (AST-based, so 'A' never hits 'AB').
    SBML level-3 text reads log() as base 10, but the sheet's log is natural: write ln() instead.
    bioscrape cannot read tanh: it is written as the equivalent exponential formula (see Expr.to_text)."""
    return expr_obj.to_text(rename, sbml=True)


def build_model(norm):
    comps = {n: b.Compartment(n, size=1.0) for n in norm["compartments"]}
    species, full = {}, {}
    for s in norm["species"]:
        if s["compartment"] not in comps:
            raise SheetError(f"species '{s['id']}' is in unknown compartment '{s['compartment']}'")
        species[s["id"]] = b.Species(s["id"], compartment=comps[s["compartment"]])
        full[s["id"]] = sbml_species_id(s)
    pars = {k: b.ParameterEntry(k, float(v)) for k, v in norm["params"].items()}
    clash = set(full.values()) & set(pars)
    if clash:
        raise SheetError(f"parameter name(s) {sorted(clash)} equal a model species name")

    seen, rxns = {}, []
    for r in norm["reactions"]:
        key = _reaction_key(r)
        if key in seen:
            raise SheetError(f"reactions '{seen[key]}' and '{r['id']}' are identical (same kind, inputs, outputs and rate); "
                             f"a duplicate silently doubles the rate")
        seen[key] = r["id"]
        for sid in list(r["inputs"]) + list(r["outputs"]):
            if sid not in species:
                raise SheetError(f"reaction '{r['id']}' uses unknown species '{sid}'")
        ins, outs = [species[i] for i in r["inputs"]], [species[o] for o in r["outputs"]]
        if r["kind"] == "massaction":
            prop = b.MassAction(k_forward=float(r["k"]))
        elif r["kind"] == "general":
            e = parse_expression(r["expr"])
            unknown = e.names - set(species) - set(pars)
            if unknown:
                raise SheetError(f"reaction '{r['id']}': formula uses unknown names {sorted(unknown)}")
            used_sp = [n for n in species if n in e.names]
            used_par = [k for k in pars if k in e.names]
            text = _sbml_formula(e, {n: full[n] for n in used_sp})
            prop = b.GeneralPropensity(text, [species[n] for n in used_sp], [pars[k] for k in used_par])
        else:
            raise SheetError(f"reaction '{r['id']}': kind '{r['kind']}' is not buildable (normalize first)")
        rxns.append(b.Reaction(ins, outs, propensity_type=prop))

    ic = {species[s["id"]]: float(s["ic"]) for s in norm["species"]}
    crn = b.ChemicalReactionNetwork(species=list(species.values()), reactions=rxns, initial_concentration_dict=ic)
    return Built(crn, species, norm)


def write_sbml(built, path):
    try:
        ok = built.crn.write_sbml_file(path)
    except Exception as e:
        raise SheetError(f"bioCRNpyler could not write SBML ({type(e).__name__}: {str(e)[:200]})")
    if not ok:
        raise SheetError("bioCRNpyler reported failure when writing the SBML file")
    return path


def simulate(norm, sbml_path, rtol=None, atol=None):
    """Fresh RoadRunner from the file. Returns (times, {species_id: array}); t in 0..t_end, norm['points'] points."""
    import roadrunner
    rr = roadrunner.RoadRunner(sbml_path)
    sv = norm.get("solver") or {"rtol": 1e-10, "atol": 1e-20, "max_steps": 1000000}
    rr.integrator.relative_tolerance = rtol if rtol is not None else sv["rtol"]
    rr.integrator.absolute_tolerance = atol if atol is not None else sv["atol"]
    try: rr.integrator.maximum_num_steps = int(sv["max_steps"])
    except Exception: pass
    sids = [s["id"] for s in norm["species"]]
    sel = ["time"] + [f"[{sbml_species_id(s)}]" for s in norm["species"]]
    res = rr.simulate(0, norm["t_end"], norm["points"], selections=sel)
    return np.array(res[:, 0]), {sid: np.array(res[:, i + 1]) for i, sid in enumerate(sids)}
