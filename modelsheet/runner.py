"""run.py -- one call that does the whole job: check sheet -> build -> SBML -> simulate -> independent checks -> files."""
import os, re, json, csv, hashlib, platform
from .core import normalize, SheetError, observable_series
from .build import build_model, write_sbml, simulate
from .checks import run_checks, format_report, spec_vs_model_table

def run(sheet, outdir=".", download=True, show_table=True):
    """Returns {"norm", "times", "data", "results", "files"}. Stops with a plain message if the sheet has problems."""
    import numpy as np, matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import roadrunner, libsbml, scipy, biocrnpyler
    from . import __version__
    try:
        norm = normalize(sheet)
    except SheetError as e:
        print(e); raise SystemExit("STOPPED: fix the model sheet and run again.")
    name = norm["name"]; stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name)).strip("._") or "model"
    os.makedirs(outdir, exist_ok=True); P = lambda s: os.path.join(outdir, stem + s)
    if norm["watermark"]: print("*** DEMO VALUES - NOT EVIDENCE ***")
    for w in norm["warnings"] + norm["notes"]: print("note:", w)
    print(f"model: {len(norm['species'])} species, {len(norm['reactions'])} reactions, {len(norm['compartments'])} compartments; "
          f"time in {norm['time_unit']}, concentration in {norm['conc_unit']}")
    write_sbml(build_model(norm), P(".xml"))
    times, data = simulate(norm, P(".xml"))
    obs = observable_series(norm, times, data)
    results = run_checks(norm, P(".xml")); report = format_report(results, norm); print("\n" + report)
    nfail = sum(1 for r in results if r.status == "FAIL")
    if show_table:
        rows, _ = spec_vs_model_table(norm, P(".xml")); print("\nSHEET vs MODEL (one line per reaction)")
        for r in rows: print(f"  {r['reaction']:<16} -> {str(r['sbml_reaction']):<5} rate sheet={r['rate_sheet']:.6g} model={r['rate_model']:.6g}  {'ok' if r['ok'] else 'MISMATCH'}")
    open(P("_checks.txt"), "w").write(report + "\n")
    comps = [c for c in norm["compartments"] if any(s["compartment"] == c for s in norm["species"])]; npan = len(comps) + (1 if obs else 0); fig, axs = plt.subplots(npan, 1, figsize=(6, 2.2 * npan), sharex=True); axs = np.atleast_1d(axs)
    for ax, c in zip(axs[:len(comps)], comps):
        for s in norm["species"]:
            if s["compartment"] == c: ax.plot(times, data[s["id"]], "--" if s["clamped"] else "-", label=s["id"] + (" (fixed)" if s["clamped"] else ""))
        ax.set_ylabel(f"[{norm['conc_unit']}]"); ax.set_title(c, loc="left", fontsize=9); ax.legend(fontsize=7, frameon=False)
        top = max(float(np.max(data[s["id"]])) for s in norm["species"] if s["compartment"] == c); ax.set_ylim(0, (top if top > 0 else 1.0) * 1.08)
    if obs:
        for oid, arr in obs.items(): axs[-1].plot(times, arr, label=oid)
        axs[-1].set_title("observables (computed from the species)", loc="left", fontsize=9); axs[-1].legend(fontsize=7, frameon=False)
        ymax = max(float(np.nanmax(np.abs(a))) if np.any(np.isfinite(a)) else 0.0 for a in obs.values()); axs[-1].set_ylim(min(0.0, min(float(np.nanmin(a)) for a in obs.values() if np.any(np.isfinite(a))) if any(np.any(np.isfinite(a)) for a in obs.values()) else 0.0), (ymax if ymax > 0 else 1.0) * 1.08)
    axs[-1].set_xlabel(f"Time ({norm['time_unit']})")
    if norm["watermark"]: fig.text(0.5, 0.5, "DEMO VALUES - NOT EVIDENCE", ha="center", va="center", alpha=0.15, fontsize=18, rotation=20)
    fig.tight_layout()
    for ext, kw in (("pdf", {}), ("svg", {}), ("png", {"dpi": 300})): fig.savefig(P("." + ext), **kw)
    with open(P("_parameters.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["parameter", "value", "units", "source", "demo_value", "formula"])
        for k, v in norm["params"].items():
            w.writerow([k, v, norm["param_units"].get(k, ""), norm["param_sources"].get(k, ""), sheet["parameters"][k].get("value") is None, norm["param_formulas"].get(k, "")])
    with open(P("_timeseries.csv"), "w", newline="") as f:
        w = csv.writer(f); sids = [x["id"] for x in norm["species"]]
        w.writerow([f"time ({norm['time_unit']})"] + sids + list(obs))
        for i in range(len(times)): w.writerow([repr(float(times[i]))] + [repr(float(data[k][i])) for k in sids] + [repr(float(obs[k][i])) for k in obs])
    prov = {"name": name, "modelsheet_version": __version__, "sheet_sha256": hashlib.sha256(json.dumps(sheet, sort_keys=True, default=str).encode()).hexdigest(),
            "file_stem": stem, "solver": norm["solver"], "checks_failed": nfail, "demo_values_used": norm["watermark"], "time_unit": norm["time_unit"], "conc_unit": norm["conc_unit"],
            "python": platform.python_version(), "biocrnpyler": biocrnpyler.__version__, "libroadrunner": roadrunner.__version__,
            "python-libsbml": libsbml.getLibSBMLDottedVersion(), "scipy": scipy.__version__, "numpy": np.__version__,
            "checks": [list(r) for r in results], "notes": norm["notes"], "warnings": norm["warnings"]}
    json.dump(prov, open(P("_provenance.json"), "w"), indent=1)
    files = [P(x) for x in (".xml", ".pdf", ".svg", ".png", "_timeseries.csv", "_parameters.csv", "_provenance.json", "_checks.txt")]
    print("\nfiles written:", ", ".join(os.path.basename(f) for f in files))
    if nfail: print(f"\n*** {nfail} CHECK(S) FAILED: DO NOT USE THESE RESULTS until this is resolved (see the [FAIL] lines above) ***")
    if norm["warnings"] + norm["notes"]:
        print("\nREAD BEFORE USING THESE RESULTS:"); [print(" -", w) for w in norm["warnings"] + norm["notes"]]
    if norm["watermark"]: print("*** DEMO VALUES - NOT EVIDENCE ***")
    if download:
        try:
            from google.colab import files as _f
            for f in files: _f.download(f)
        except ImportError:
            pass                                    # not in Colab
        except Exception as e:                      # in Colab but not in a notebook cell (e.g. run as a file): never crash here
            print(f"(automatic download skipped: {type(e).__name__}. The files are in folder '{os.path.abspath(outdir)}'; "
                  f"use the Files panel on the left, or paste the script into a notebook cell.)")
    return {"norm": norm, "times": times, "data": data, "results": results, "files": files, "ok": nfail == 0}
