# SPS orbit model 2: operational correctors + quad shifts → measured orbit

Same idea as `../orbit-model`, but the line first gets the operational orbit corrector strengths of the MD (from LSA);
the quad shifts are then fitted on top of that so that the model orbit equals the measured one.

## Cases and inputs

Everything is per **case** (one machine state: an MD, or one correction of an MD), listed in `cases.json`:

| key | |
|---|---|
| `orbit` | mean closed orbit, CSV `plane, channel_name, s_m, mean_mm` |
| `correctors` | LSA output folder (`index.csv` + `sets/`) of `lsa_framework`, or a CSV `name, k_rad` |
| `table`, `names` | timestamp table of the shots and the `name` values that make the case (`null` = all rows) |
| `lsa_shot` | which of those shots gives the corrector set (`last`) |
| `orbit_window_ms` | optional `[t0, t1]` cycle time [ms] of the orbit average in step 0a |
| `qx, qy, xix, xiy` | tunes and normalised chromaticity (dq = ξ q) matched in the model |
| `cminus` | measured \|C⁻\| and error, or `null` (step 3b) |

The inputs are **not in this folder**: paths are relative to `bpms_data` = the bpms repository
(`phd/data/bpms/data`), which holds per MD the timestamp tables, the orbit means (`<date>/<case>/mean_orbit.csv`, +
`mean_orbit.json`: how they were averaged) and the corrector strengths (`<date>/<case>/lsa/`, fetched with
`lsa_framework/fetch_lsa_settings.py` on the technical network). A new case = an entry here, then steps 0a/0b
write its inputs there; or skip them and point `orbit` / `correctors` to files you made yourself.

The orbits of the cases below were not made by step 0a: they are the means of `analyse_orbits.py`
(sps-momentum-acceptance, 2025: window before the RF sweep) and `average_orbits.py` (`../orbit-model`, 2026), copied
into the bpms repository by `bpm_framework/scripts/import_mean_orbits.py`. Step 0a keeps them (summary only). On
19 Aug 2026 step 0a gives the same values (4 more BPMs: exclusion per case instead of the union over the 2026 dates).

`baseline` = the case whose measured \|C⁻\| fixes the quad rolls (step 3b), applied unchanged to every other case.

## Steps

Environment: `xcoll` conda env. Run from this directory.

```bash
python step0a_orbit.py 20260819_static_instability              # orbit: summary if there, else average (+ --fetch)
python step0b_correctors.py 20260819_static_instability         # correctors: summary if there, else how to fetch
python step1_correctors.py 20260819_static_instability          # line with the correctors of the case
python step2_match_orbit.py 20260819_static_instability         # quad shifts for its orbit
python step3b_match_rolls.py configs/20260819_static_instability/step2_q1.json        # roll sets (baseline)
python step3a_install_rolls.py configs/20251010_no_corr/step2_q1.json \
       configs/20260819_static_instability/step3b_q1_rolls.json qr1                   # baseline rolls on a case
```

| step | what | output |
|---|---|---|
| 0a | **Optional.** Mean orbit of the shots of the case (`table`, `names`) from the orbit parquets of the bpms repository (`bpm_framework`); `--fetch` fetches missing parquets first (NXCALS credentials). Per cycle mean over `orbit_window_ms` (default: first sample + 100 ms to the end, only for cycles without RF sweep/bump), then mean of the cycles; BPMs: `bad_bpms.json` + sigma-clipped in any cycle. If the orbit file exists (e.g. a mean made elsewhere and imported) it is kept: summary only, `--force` recomputes. | `<bpms>/data/<date>/<case>/mean_orbit.csv` + `.json`, `Figures/<case>/step0a_orbit.png` |
| 0b | **Optional.** Corrector settings from LSA for the shots of the case, with `lsa_framework/fetch_lsa_settings.py`: `--fetch` (only on the technical network: pjlsa). If the folder is there, summary only (set used, non-zero count, rms); if not, prints the command to run on the technical network. | `<bpms>/data/<date>/<case>/lsa/` |
| 1 | Correctors of the case (K at `t_inj_ms`, 1015 ms): one knob per corrector, named after its logical name (`rdh.10207`), **added** to the existing expression of the real corrector `md{plane}.{number}` (e.g. `-kmdh10207 - orbit_corr_mdh.10207_x - rdh.10207`). Tune/chroma of the case matched (6d). `--correctors FILE\|none` overrides `cases.json`. | `lines/<case>/step1.json`, `configs/<case>/step1.json` (correctors used, LSA set), `Figures/<case>/step1_orbit.png` |
| 2 | Random quad shifts (`--quad-seed`, `--rms-quad` 100 µm), then the quad shifts and δ are fitted to the measured orbit (response matrix + Tikhonov, iterated with the closed orbit); tune/chroma re-matched (4d at δ) every iteration. Shifts added on top of the existing ones (doglegs). `--orbit FILE` overrides `cases.json`. | `configs/<case>/step2_q<seed>.json`, `lines/<case>/step2_q<seed>.json`, `Figures/<case>/step2_q<seed>_orbit_and_shifts.png` |
| 3b | Quad roll sets that bring \|C⁻\| to the measured value of the case (`cminus`, or `--target/--error`). 60 random patterns, 3 kept from least to most extreme below 300 µrad rms; each scaled to its own target drawn inside the measured band (`--exact`: all at the measured value). | `configs/<case>/step3b_q<seed>_rolls.json`, `..._candidates.csv` |
| 3a | Installs one roll set (added to the existing rolls) on the line of a step 2 config; any roll file on any case. | `lines/<case>/step3a_q<seed>_<roll>.json` |

`lines/` is not committed (~6 MB per line): rerun the steps. `archive/`: the first interactive version of step 1
(`orbit_correctors.ipynb`) with the corrector export it used (`baseline_correctors/` = the LSA settings of 19 and 24
Aug 2026).

## Cases (Dec 2026)

- **2025 RF-sweep references** (`sps-momentum-acceptance/studies/reference_orbits_intensity_scans`): orbit = mean
  of the NEG and POS shots before the sweep. Optics not recorded in the shot files: nominal working point of the
  momentum-acceptance MDs assumed, 20.13 / 20.18, ξ 0.5 / 0.5. 5 and 29 Sep: the correctors changed during the day
  (3 and 4 sets); the set of the last shot is used.
- **2026**: optics as set in the MDs (from `../orbit-model/dates.py`); 19 Aug is the baseline (measured \|C⁻\|).
- **16 Jun 2025** (chroma scan): correctors and step 1 only; the orbit is not retrieved yet. It has an RF sweep
  (radial steering from 1515 ms), so not the step 0a default window: fetch on SWAN and run
  `sps-momentum-acceptance/studies/20250616_orbit_scan/analyse_orbit.py` (its README), then
  `import_mean_orbits.py` in the bpms repository picks it up.

Where the inputs of each case come from (orbit: `mean_orbit.json` next to the file; correctors:
`configs/<case>/step1.json`). Orbit paths relative to `phd/data/bpms/data`; the correctors are in the `lsa/` folder
next to the case's timestamp table. Window = cycle time of the per-cycle average (median over the cycles).

| case | orbit | averaged by, cycles, window | LSA corrector set | Q x/y, ξ x/y |
|---|---|---|---|---|
| 20250616_chroma_scan | – | not retrieved yet | `set00_20250616_095216` (last shot 16 Jun 13:24 UTC) | 20.13/20.18, 0.5/0.5 |
| 20250905_reference | `20250905/reference/mean_orbit.csv` | `analyse_orbits.py`, 26 cycles (NEG), 1419–2001 ms | `set02_20250905_192157` (last shot 20:10 UTC; 1 of 3 sets) | 20.13/20.18, 0.5/0.5 |
| 20250929_reference | `20250929/reference/mean_orbit.csv` | `analyse_orbits.py`, 36 cycles (NEG), 1419–1997 ms | `set03_20250929_142519` (last shot 21:31 UTC; 1 of 4 sets) | 20.13/20.18, 0.5/0.5 |
| 20251010_no_corr | `20251010/no_corr/mean_orbit.csv` | `analyse_orbits.py`, 6 cycles (3 NEG + 3 POS), 1419–1991 ms | `set00_20251010_092542` (last shot 09:59 UTC) | 20.13/20.18, 0.5/0.5 |
| 20251010_zero_corr | `20251010/zero_corr/mean_orbit.csv` | `analyse_orbits.py`, 6 cycles (3 + 3), 1419–1990 ms | `set00_20251010_093442` (last shot 09:53 UTC) | 20.13/20.18, 0.5/0.5 |
| 20251010_micado_corr | `20251010/micado_corr/mean_orbit.csv` | `analyse_orbits.py`, 6 cycles (3 + 3), 1419–1992 ms | `set00_20251010_101049` (last shot 10:13 UTC) | 20.13/20.18, 0.5/0.5 |
| 20251010_svd_corr | `20251010/svd_corr/mean_orbit.csv` | `analyse_orbits.py`, 6 cycles (3 + 3), 1419–1991 ms | `set00_20251010_105010` (last shot 10:50 UTC) | 20.13/20.18, 0.5/0.5 |
| 20251010_reference | `20251010/reference/mean_orbit.csv` | `analyse_orbits.py`, 12 cycles (POS, 1.6e11), 1419–1990 ms | `set00_20251010_113904` (last shot 11:52 UTC) | 20.13/20.18, 0.5/0.5 |
| 20251017_reference | `20251017/reference/mean_orbit.csv` | `analyse_orbits.py`, 3 cycles (POS), 1419–1987 ms | `set00_20251017_132903` (last shot 13:29 UTC) | 20.13/20.18, 0.5/0.5 |
| 20260526_dpp_0 | `20260526/dpp_0/mean_orbit.csv` | `average_orbits.py`, 6 cycles, first sample + 100 ms to last sample | `set00_20260526_212912` (last dpp_0 shot 27 May 01:31 UTC) | 20.13/20.21, 0.45/0.40 |
| 20260819_static_instability | `20260819/static_instability/mean_orbit.csv` | `average_orbits.py`, 8 cycles, first sample + 100 ms to last sample | `set00_20260819_182114` (last shot 18:27 UTC) | 20.13/20.18, 0.55/0.55 |
| 20260824_dpp_0 | `20260824/dpp_0/mean_orbit.csv` | `average_orbits.py`, 5 cycles, first sample + 100 ms to last sample | `set00_20260824_170958` (last dpp_0 shot 17:11 UTC) | 20.13/20.18, 0.55/0.60 |

`analyse_orbits.py`: `sps-momentum-acceptance/studies/reference_orbits_intensity_scans/orbit_retrieval/`;
`average_orbits.py`: `../orbit-model/measured_orbits/`. Each has its own common BPM set over its cases (bad BPMs +
sigma-clipped in any cycle): 93 H / 104 V BPMs (2025), 102 H / 111 V (2026), of which those in the line are used.

## Notes

- `rdhb.61805` has no `mdhb.61805` in the line: put on `mdha.61805`.
- `mdha.51606` and `mdha.61805` have no knob expression in the line: they become `0 + knob`.
- Steps 1 (6d) and 2/3 (4d with fitted δ) match the optics differently.
- Until Dec 2026 every date used one corrector export (`archive/baseline_correctors`, = 19/24 Aug); 26 May 2026 had
  very different correctors in reality (112 non-zero, up to 144 µrad different).

## Results (quad seed 1, 15 Dec 2026)

Step 2, then the three baseline roll sets (19 Aug, step 3b) installed with step 3a on every case:

| case | ξx/ξy | orbit residual rms x / y [mm] | δ | \|C⁻\| no rolls | qr1 | qr2 | qr3 |
|---|---|---|---|---|---|---|---|
| 20250905_reference | 0.5/0.5 | 0.61 / 0.41 | 3.0e-4 | 7.58e-3 | 8.89e-3 | 9.27e-3 | 8.84e-3 |
| 20250929_reference | 0.5/0.5 | 0.62 / 0.43 | 2.8e-4 | 7.86e-3 | 9.18e-3 | 9.55e-3 | 9.14e-3 |
| 20251010_no_corr | 0.5/0.5 | 0.65 / 0.42 | 2.8e-4 | 7.46e-3 | 8.78e-3 | 9.16e-3 | 8.74e-3 |
| 20251010_zero_corr | 0.5/0.5 | 0.63 / 0.42 | 2.9e-4 | 7.56e-3 | 8.88e-3 | 9.27e-3 | 8.78e-3 |
| 20251010_micado_corr | 0.5/0.5 | 0.64 / 0.42 | 2.9e-4 | 7.41e-3 | 8.72e-3 | 9.12e-3 | 8.65e-3 |
| 20251010_svd_corr | 0.5/0.5 | 0.65 / 0.43 | 2.8e-4 | 7.39e-3 | 8.71e-3 | 9.09e-3 | 8.67e-3 |
| 20251010_reference | 0.5/0.5 | 0.59 / 0.35 | 1.8e-4 | 6.04e-3 | 7.36e-3 | 7.73e-3 | 7.37e-3 |
| 20251017_reference | 0.5/0.5 | 0.61 / 0.41 | 2.5e-4 | 7.85e-3 | 9.16e-3 | 9.55e-3 | 9.12e-3 |
| 20260526_dpp_0 | 0.45/0.40 | 0.63 / 0.37 | 3.2e-4 | 7.49e-3 | 8.79e-3 | 9.18e-3 | 8.79e-3 |
| 20260819_static_instability (baseline) | 0.55/0.55 | 0.63 / 0.45 | 2.8e-4 | 6.63e-3 | 7.94e-3 | 8.28e-3 | 7.91e-3 |
| 20260824_dpp_0 | 0.55/0.60 | 0.60 / 0.41 | −1.6e-5 | 4.45e-3 | 5.76e-3 | 6.09e-3 | 5.76e-3 |

Baseline roll sets (seeds 18, 22, 57): rms 53 / 184 / 263 µrad, max 144 / 590 / 715 µrad; they add ~1.3e-3 to
\|C⁻\| on every case. 19 and 24 Aug are identical to the results before the restructuring (same correctors);
26 May changed (\|C⁻\| without rolls 7.98e-3 → 7.49e-3) with its own correctors instead of the 19 Aug ones.
