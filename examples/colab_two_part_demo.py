# modelsheet demo for Colab: paste into ONE cell and run. All numbers are made-up demo values, not evidence.
import subprocess, sys
subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "git+https://github.com/SravanVS2006/model-sheet@v0.1.2"])
from modelsheet import run

SHEET = {
    "meta": {"name": "two_part_demo", "time_unit": "s", "conc_unit": "uM",
             "mode": "demo"},                      # "spec" = real values required; "demo" = demo_values allowed, outputs watermarked
    # every compartment is simulated with size 1.0; "volume" x "count" only sets transport ratios
    "compartments": {"medium":   {"volume": 1.0, "count": 1},
                     "producer": {"volume": 1.0, "count": 1},
                     "sensor":   {"volume": 0.1, "count": 1}},
    "species": [
        {"id": "Sub", "compartment": "medium",   "ic": 10.0},
        {"id": "X",   "compartment": "medium",   "ic": 0.0},
        {"id": "Enz", "compartment": "producer", "ic": 0.5, "role": "clamped"},   # clamped = held fixed
        {"id": "Xs",  "compartment": "sensor",   "ic": 0.0},
        {"id": "R",   "compartment": "sensor",   "ic": 0.0}],
    "parameters": {   # value None = missing; in "spec" mode the run stops and lists them, in "demo" mode demo_values fill in
        "kcat":  {"value": None, "units": "1/(uM*s)", "source": "demo"},
        "kt":    {"value": None, "units": "1/s",      "source": "demo"},
        "kdeg":  {"value": None, "units": "1/s",      "source": "demo"},
        "kmax":  {"value": None, "units": "uM/s",     "source": "demo"},
        "Kh":    {"value": None, "units": "uM",       "source": "demo"},
        "nH":    {"value": 2,    "units": "-",        "source": "demo"},
        "kdR_fast": {"value": None, "units": "1/s",   "source": "demo"},
        "kdR_slow": {"value": None, "units": "1/s",   "source": "demo"}},
    "demo_values": {"kcat": 0.2, "kt": 0.05, "kdeg": 0.02, "kmax": 0.3, "Kh": 1.0, "kdR_fast": 0.05, "kdR_slow": 0.01},
    "variants": {"reporter_decay": {"options": ["fast", "slow"], "selected": "slow"}},   # None = the run stops and asks you to choose
    "reactions": [
        {"id": "make_X", "kind": "massaction", "inputs": ["Sub", "Enz"], "outputs": ["X", "Enz"], "k": "kcat"},
        {"id": "move_X", "kind": "transport",  "species": "X", "to": "Xs", "k": "kt"},      # medium -> sensor, volumes handled for you
        {"id": "Xs_sink", "kind": "sink",      "species": ["Xs"], "k": "kdeg"},            # decay of Xs only (no hidden dilution)
        {"id": "make_R", "kind": "hill", "regulator": "Xs", "outputs": ["R"], "vmax": "kmax", "K": "Kh", "n": "nH"},
        {"id": "R_sink_fast", "kind": "sink", "species": ["R"], "k": "kdR_fast", "when": {"variant": "reporter_decay", "is": "fast"}},
        {"id": "R_sink_slow", "kind": "sink", "species": ["R"], "k": "kdR_slow", "when": {"variant": "reporter_decay", "is": "slow"}}],
    "run": {"t_end": 400, "points": 201},
}

results = run(SHEET)          # assigning the result keeps the notebook quiet
