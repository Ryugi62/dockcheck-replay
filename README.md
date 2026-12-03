# DockCheck replay (Blaise xTech Phase I pitch)

Every replay number in the one-page pitch (identity 1,200/1,200, swap alarm rates by signal share, glass glow,
cross-device 600/600, sorbitol / PEG 400 open-set, supplier-2 false alarm, scan-alignment floor) is read by the
pitch build from four result files. This bundle re-runs the four scripts from public spectra and checks that the
results are identical.

    python3 -m venv venv && . venv/bin/activate   # clean environment (verified 2026-12-04, empty HOME)
    pip install -r requirements.txt
    python3 run_all.py          # bundled inputs; exit 0 = 7/7 inputs + 4/4 results identical
    python3 run_all.py --fetch  # re-download the 7 inputs from the sources below first

| Script | Result | What it is |
|---|---|---|
| glycol_sep.py | glycol_sep_result.json | identity + EG/DEG swap alarm rates, PG and glycerin drums |
| glycol_openset.py | glycol_openset_result.json | cross-device transfer (FT-Raman 1064 nm vs 830 nm), sorbitol, PEG 400, 2nd-supplier PG |
| glass_bg.py | glass_bg_result.json | vial-glass glow at ~1,012 cm-1 as a fitted component |
| ww_bridge.py | ww_bridge_result.json | signal share vs measured % w/w anchor; drift vs noise floor; per-scan alignment |

What this is not: no Blaise spectrum and no physical sample was measured. "Signal share" mixes normalised
spectra; it is not % w/w. The seeds are fixed inside each script.

## Sources and licences (bundled under ./data, unmodified)
- Banerjee et al. 2025, Europe PMC PMC7618519 — Fig. 2 and Fig. 3 images (supplementaryFiles) and full-text XML
  (fullTextXML), https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7618519 . Licence: CC BY 4.0
  (https://creativecommons.org/licenses/by/4.0/). Fig. 2 is digitised by glycol_sep.py; Fig. 3 printed RMSEP
  values are typed into ww_bridge.py.
- Reference data to the low-wavenumber Raman spectral database of pharmaceutical excipients, Zenodo record 3614035,
  https://zenodo.org/records/3614035 (file FT-Raman_spc_file_format.zip, 4 .spc files used). Licence: CC BY 4.0.

sha256 of each input is in run_all.py (INPUTS); a changed byte stops the run before any computation (exit 2).
Re-downloaded from both sources on 2026-11-26: 7/7 identical.

Code: MIT (see LICENSE). Data: third-party, CC BY 4.0, attribution above.
