# SPEC - DockCheck replay bundle

## Purpose
Every replay number in the Blaise xTech Phase I pitch can be re-run from public spectra and gives the same number
("run it again, get the same number"), not a claim on trust.

## Success conditions
- `python3 run_all.py` in a clean venv (requirements.txt) exits 0: inputs 8/8 sha256 match, results 6/6 identical
  to `expected/` (relative tolerance 1e-9).
- A changed input byte stops the run before any computation (exit 2).
- `python3 -m pytest -q test_run_all.py` passes (fast checks, no full replay).

## Given / When / Then
- Given the 8 bundled public inputs (Europe PMC PMC7618519, Zenodo 3614035; CC BY 4.0)
  When `run_all.py` copies the 6 scripts to a temp folder and runs them
  Then each result JSON equals the matching file in `expected/`.
- Given one input with a changed byte When `run_all.py` runs Then exit 2 and the file is named.

## Non-goals
No Blaise spectrum, no physical sample, no threat material, no model training. "Signal share" is not % w/w.
