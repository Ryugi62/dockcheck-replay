# DockCheck replay (Blaise xTech Phase I pitch)

Every replay number in the one-page pitch (identity 1,200/1,200, swap alarm rates by signal share, glass glow,
cross-device 600/600, sorbitol / PEG 400 open-set, supplier-2 false alarm, scan-alignment floor, and the
shipment/receipt pair check with its supplier-history layer, and the UNSURE band that sends doubtful scans to
the lab) is read from seven result files. This bundle re-runs the seven scripts from public spectra and checks
that the results are identical.

    python3 -m venv venv && . venv/bin/activate   # clean environment (verified 2026-12-04, empty HOME)
    pip install -r requirements.txt
    python3 run_all.py          # bundled inputs; exit 0 = 8/8 inputs + 7/7 results identical
    python3 run_all.py --fetch  # re-download the 8 inputs from the sources below first

| Script | Result | What it is |
|---|---|---|
| glycol_sep.py | glycol_sep_result.json | identity + EG/DEG swap alarm rates, PG and glycerin drums |
| glycol_openset.py | glycol_openset_result.json | cross-device transfer (FT-Raman 1064 nm vs 830 nm), sorbitol, PEG 400, 2nd-supplier PG |
| glass_bg.py | glass_bg_result.json | vial-glass glow at ~1,012 cm-1 as a fitted component |
| ww_bridge.py | ww_bridge_result.json | signal share vs measured % w/w anchor; drift vs noise floor; per-scan alignment |
| openset_785.py | openset_785_result.json | same open-set test with 785 nm dispersive query spectra (LF-785.zip); band-only loader used by pair_check |
| pair_check.py | pair_check_result.json | same drum scanned at shipment and at receipt: pair false alarm, in-transit swaps (DEG, EG, sorbitol, PEG 400 at 5/10/25%), device gap before/after alignment, and supplier-side swaps vs a supplier history (3 lab-verified lot scans) |
| ambiguous_band.py | ambiguous_band_result.json | three answers on the supplier-history layer (QUARANTINE / UNSURE / pass): UNSURE = clean scans between the 95th and (95 - budget) percentile, budget 10% or 20% of drums sent to the lab; missed swaps caught by UNSURE vs random lab picks at the same budget |

Pair check, read honestly: a pair alone does **not** catch a swap made by the supplier before the first scan
(alarm 4.3-9.2%, at false-alarm level); the supplier-history layer does (10% share: 100% at SNR 30). Thresholds are
fitted on 1,000 clean pairs and measured on a separate 1,000 (seed 20261206, takes ~4 min). One pre-registered
condition failed and is kept as a failure, not re-tuned: at SNR 10 the pair-only alarm for a supplier-side swap
reached 0.092 (sorbitol 25%) against the registered bound 0.087 (same-device false alarm 0.057 + 0.03) - a
difference in the clean-pair distribution, not detection; the conclusion (a pair alone misses supplier-side swaps)
is unchanged. The 6 checks stored in `conditions` all pass.

UNSURE band, read honestly (seed 20261206, 1,000 scans per cell, thresholds fitted and measured on separate
clean samples): at SNR 30 and 5% swaps, QUARANTINE alone flags 50.6-70.6%; adding UNSURE sends 72.6-89.8% to the
lab while 8.8% of clean drums go too (budget 10%). At SNR 10 and 5% swaps UNSURE is barely above random (11-13% of
misses vs 10%): it does not help there. Verdict field: in 7 of 12 cells with >=10% misses, UNSURE catches at least
twice what random lab picks would, at both budgets.

What this is not: no Blaise spectrum and no physical sample was measured. "Signal share" mixes normalised
spectra; it is not % w/w. The seeds are fixed inside each script. Pair check limits: one spectrum per supplier
(no lot-to-lot variation, so its false alarm is optimistic), DEG/EG come from a different device (830 nm figure),
the device gap is simulated (not two real units), vial sampling is assumed (no drum-wall measurement).

## Sources and licences (bundled under ./data, unmodified)
- Banerjee et al. 2025, Europe PMC PMC7618519 — Fig. 2 and Fig. 3 images (supplementaryFiles) and full-text XML
  (fullTextXML), https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7618519 . Licence: CC BY 4.0
  (https://creativecommons.org/licenses/by/4.0/). Fig. 2 is digitised by glycol_sep.py; Fig. 3 printed RMSEP
  values are typed into ww_bridge.py.
- Reference data to the low-wavenumber Raman spectral database of pharmaceutical excipients, Zenodo record 3614035,
  https://zenodo.org/records/3614035 (file FT-Raman_spc_file_format.zip, 4 .spc files used; file LF-785.zip, bundled
  whole and unmodified, 4 .SPE members used). Licence: CC BY 4.0.

sha256 of each input is in run_all.py (INPUTS); a changed byte stops the run before any computation (exit 2).
Re-downloaded from both sources on 2026-11-26: 7/7 identical. LF-785.zip added 2026-12-06.

Code: MIT (see LICENSE). Data: third-party, CC BY 4.0, attribution above.
