# SPS orbit model 2: operational correctors + quad shifts → measured orbit

Same idea as `../orbit-model`, but the line first gets the operational orbit corrector strengths; the
quad shifts are then fitted on top of that so that the model orbit equals the measured one.

## Steps

Environment: `xcoll` conda env. Run from this directory.

```bash
python step1_correctors.py                                    # line with the correctors
python step2_match_orbit.py 20260819                          # quad shifts for the orbit of a date
python step3b_match_rolls.py configs/step2_20260819_q1.json   # quad roll sets for the measured |C-|
python step3a_install_rolls.py configs/step2_20260819_q1.json configs/step3b_20260819_q1_rolls.json qr1
```

| step | what | output |
|---|---|---|
| 1 | Reads `baseline_correctors/` (per corrector: time [ms], K), takes K at injection (`--t-inj`, 1015 ms). One knob per corrector, named after its logical name (`rdh.10207`), **added** to the existing expression of the real corrector `md{plane}.{number}` (e.g. `-kmdh10207 - orbit_corr_mdh.10207_x - rdh.10207`). Tune/chroma matched (6d) to `dates.DEFAULT`. | `lines/step1_correctors.json`, `Figures/step1_orbit.png` |
| 2 | Random quad shifts (`--quad-seed`, `--rms-quad` 100 µm), then the quad shifts and δ are fitted to the measured BPM orbit of the date (response matrix + Tikhonov, iterated with the closed orbit); tune/chroma of the date re-matched (4d at δ) every iteration. Shifts added on top of the existing ones (doglegs). | `configs/step2_<date>_q<seed>.json`, `lines/step2_<date>_q<seed>.json`, `Figures/step2_<date>_q<seed>_orbit_and_shifts.png` |
| 3b | Quad roll sets that bring \|C⁻\| to the measured value of the date (`dates.py`, or `--target/--error`). 60 random patterns, 3 kept from least to most extreme below 300 µrad rms; each scaled to its own target drawn inside the measured band (`--exact`: all at the measured value). | `configs/step3b_<date>_q<seed>_rolls.json`, `..._candidates.csv` |
| 3a | Installs one roll set (added to the existing rolls) on the line of a step 2 config. Any roll file on any date: the baseline rolls are installed unchanged on the other dates. | `lines/step3a_<date>_q<seed>_<roll>.json` |

Per-date tunes, chromaticity and measured \|C⁻\| are in `dates.py` (copied from `../orbit-model/dates.py`);
a date not listed gets `DEFAULT` (Q 20.13/20.18, ξ 0.505/0.35). Measured orbits:
`measured_orbits/date_mean_orbits.csv` (copied from `../orbit-model/measured_orbits/`).
`lines/` is not committed (~6 MB per line): rerun the steps.

`orbit_correctors.ipynb`: the first interactive version of step 1.

## Notes

- `rdhb.61805` has no `mdhb.61805` in the line: put on `mdha.61805` (zero at injection for the baseline).
- `mdha.51606` and `mdha.61805` have no knob expression in the line: they become `0 + knob`.
- Steps 1 (6d) and 2/3 (4d with fitted δ) match the optics differently.

## Results (quad seed 1, 11 Dec 2026)

| date | ξx/ξy | orbit residual rms x / y [mm] | δ | \|C⁻\| no rolls | qr1 | qr2 | qr3 |
|---|---|---|---|---|---|---|---|
| 20260819 (baseline) | 0.55/0.55 | 0.63 / 0.45 | 2.8e-4 | 6.63e-3 | 7.94e-3 | 8.28e-3 | 7.91e-3 |
| 20260526 | 0.45/0.40 | 0.75 / 0.38 | 2.7e-4 | 7.98e-3 | 9.28e-3 | 9.66e-3 | 9.23e-3 |
| 20260824 | 0.55/0.60 | 0.60 / 0.41 | −1.6e-5 | 4.45e-3 | 5.76e-3 | 6.09e-3 | 5.76e-3 |

Baseline roll sets (seeds 18, 22, 57): rms 53 / 184 / 263 µrad, max 144 / 590 / 715 µrad. All three add
to C⁻ within ~10° of the coupling already there from the shifts, so they give similar \|C⁻\| on the other dates.
