# modelsheet

Write a biological model as a plain **model sheet** (a Python dict). `modelsheet` checks the sheet, builds a
[bioCRNpyler](https://github.com/BuildACell/bioCRNpyler) model, exports SBML, simulates it with libRoadRunner, and then
**re-solves the model independently with SciPy, using only the sheet**, so a mistake made while building the model shows up as a disagreement.

## Quick start (Google Colab, one cell)
```python
import subprocess, sys
subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "git+https://github.com/SravanVS2006/model-sheet@v0.1.2"])
from modelsheet import run
run(SHEET)          # SHEET: see examples/colab_two_part_demo.py
```
Outputs: SBML (`.xml`), figure (`.pdf`, `.svg`, `.png`), parameter table (`.csv`), provenance (`.json`), checks (`.txt`).

## What the sheet can say
Compartments (volume, cell count), species (with initial values, optionally *clamped*), parameters (value, units, source),
and reactions of kind `massaction`, `general` (formula), `hill`, `michaelis_menten`, `transport` (volume-aware), `sink` (per species).
Variants switch parts of the model on and off. Formulas allow numbers, names, `+ - * / ^ ( )`, `exp log tanh min max` (natural log). The SBML opens in roadrunner and bioscrape (checked); `min`/`max` are not standard SBML functions, so other tools may not read them.
Missing parameter values stop the run and are listed with their units. `mode: "demo"` fills them from `demo_values` and watermarks every output.

## What it does NOT claim
The checks show the model is **internally consistent with the sheet**. They do not validate units, parameter values, the mechanism or the biology.
Out of scope: stochastic ensembles, spatial models, delays, parameter fitting, DAEs.

## Versions
Validated on Python 3.12 and 3.13 with biocrnpyler 1.3.4, libroadrunner 2.12.0, python-libsbml 5.22.0. Dependencies are pinned in `pyproject.toml`.
Cite the exact release tag (e.g. `v0.1.0`) in a methods section.

## Tests
`python tests/test_core.py`, `python tests/test_build.py`, `python tests/test_checks.py` (run after `pip install .`).
