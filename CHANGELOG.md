# Changelog
## 0.1.2
- tanh is written to SBML as an equivalent exponential formula, so the SBML also opens in bioscrape (tested).
- Duplicate-reaction guard compares parameter names; separate constants on identical reactions give a warning (rates add up).
- Parameter or species ids that are Python or SBML reserved words (lambda, in, pi, avogadro, ...) stop with a clear message.
- Hill K / Michaelis Km must be concentrations (association constants are flagged); vmax and kcat units are checked.
- Warnings repeat at the end of a run; a failed check prints a loud banner; min()/max() note; empty compartments noted.
- Output file names are sanitised; plots start at zero; hashing no longer fails on non-JSON values.
## 0.1.1
Fix: a failed automatic download (script run as a file in Colab) no longer crashes the run after the files are written.

## 0.1.0
First release: sheet reader/checker, builder (bioCRNpyler to SBML), independent scipy checks, one-call run().
