# SPS orbit model: measured closed orbits → model configurations for momentum acceptance

Goal: a set of Xsuite configurations of the SPS at injection (Q20) that reproduce the measured closed
orbit of a given day, with different magnet errors for the same global behaviour (same orbit, same
|C⁻|), to be tracked for momentum acceptance. Everything works on any date with a measured orbit;
one date (the **baseline**, 19 August 2026) also has a measured |C⁻|, and fixes the quad rolls.

## The idea

1. **Orbit, from shifts.** Random quad shifts, then the quad shifts are fitted so that the model orbit
   equals the measured one, together with the momentum offset δ. Optionally random sextupole shifts
   on top (they change the coupling through feed-down, the orbit only a little). Tune and chroma of
   that day are re-matched.
2. **Sextupole rolls.** Random, same rms for every set, same sets on every date. No measurement
   constrains them yet (turn-by-turn RDTs: work in progress).
3. **Quad rolls, from the baseline.** On the baseline date the model |C⁻| (from the orbit through the
   shifted magnets) is below the measured 8.0 ± 0.32 ×10⁻³. Quad rolls are added until it matches.
4. **Same rolls everywhere.** A roll is assumed to belong to the magnet: the other dates get the
   same quad and sextupole rolls, with their own orbit. Their |C⁻| then follows from their orbit —
   this is the test of the hypothesis (and a prediction, if |C⁻| is measured on another day).

Global numbers kept fixed across seeds: the orbit (fit), |C⁻| (baseline), the sextupole roll rms.
What changes from seed to seed: which magnet is shifted/rolled by how much (local errors).

## Files

| | |
|---|---|
| `dates.py` | per date: tunes, chromaticity, cycles used, measured \|C⁻\|; `BASELINE` |
| `model.py` | shared code: line, magnets, orbit matcher, configurations, coupling |
| `sps_inj_q20.json` | the line (made by `preparing_line.ipynb`, also used by other studies) |
| `measured_orbits/average_orbits.py` | measured mean orbit per date → `date_mean_orbits.csv` |
| `step1_match_orbit.py` | shift configurations per date: `q<Q>` (quads), `q<Q>_s<S>` (quads + sextupoles) |
| `step2_sext_rolls.py` | sextupole roll sets `sr<l>` |
| `step3_quad_rolls.py` | quad roll sets `qr<k>`, per shift configuration, fitted on the baseline (from the gentlest to the most extreme pattern below `--max-rms`, each to its own target in the measured band) |
| `step4_build_configs.py` | every shift configuration × {no roll, qr, sr, qr+sr} → `configs.json` |
| `step5_analyse.py` | orbit residual, orbit rms, tunes, chroma, \|C⁻\|, f1001 per configuration |
| `step6_plots.py` | overview plots |
| `output/` | results (below) |
| `prototyping/` | the first tries, kept runnable; see `prototyping/orbit_model_notes.md` |

## Running

Environment: the `xcoll` conda env (Xsuite 0.107.9). Run from this directory, in order:

```bash
python measured_orbits/average_orbits.py   # only when a date is added (needs bpm_framework data)
python step1_match_orbit.py                # ~5 min per date
python step2_sext_rolls.py
python step3_quad_rolls.py                 # baseline date only
python step4_build_configs.py
python step5_analyse.py                    # ~1 min per date (--cta: +10 min per date, check of |C-|)
python step6_plots.py
```

Options (all `--help`): `--rms-quad` (random quad shifts before the fit, default 100 µm),
`--quad-seeds`, `--sext-seeds`, `--rms-sext` (200 µm), `--no-delta`; sextupole rolls `--rms`
(300 µrad), `--seeds`; quad rolls `--n-candidates`, `--n-keep`, `--pick` (spread/largest/smallest),
`--max-rms` (300 µrad), `--exact`; step 4 `--all-pairs`; step 5 `--cta`. Default sextupole seeds are 3, 4, 5:
in the prototyping they gave the widest spread of |C⁻|.

**Adding a date:** fetch its orbit cycles (`bpm_framework`), add it to `dates.py`, then run all the
steps. The BPM exclusion list is common to all dates, so `average_orbits.py` may drop a BPM for the
other dates too, and steps 1, 4, 5 should be re-run for every date (steps 2, 3 do not depend on the
other dates, unless the baseline changes).

## Configurations

`output/<date>/configs.json`, one entry per configuration, named `<shift>__<rolls>`:
`q1__none`, `q1_s4__qr1`, `q1_s4__sr3`, `q1_s4__qr1_sr1`, ... (4 shift configurations q1, q1_s3, q1_s4,
q1_s5 × 10 roll combinations = 40 per date). Each is self-contained:

```python
import model as M
line = M.load_line()
cfg = M.read_json("output/20260824/configs.json")["q1_s4__qr1_sr1"]
M.apply_config(line, cfg)                  # shifts (m, totals incl. doglegs), rolls (rad), knobs
tw = line.twiss4d(delta0=cfg["delta"])     # delta = fitted momentum offset of that day
```
When switching configurations on the same line, pass `reset_rolls=M.main_quads(line) + M.powered_sexts(line)`
(a configuration without rolls does not list the rolled elements). Sliced magnets (74 of the 108
powered sextupoles) carry their shift and roll on the parent element.

## Outputs

```
output/
├── rolls/        sext_rolls.json, quad_rolls.json, quad_rolls_summary.csv
├── logs/         step logs
├── plots/        c_minus_3dates.png (layout of prototyping/.../c_minus_3dates.png: |C⁻| per date,
│                 and against the vertical orbit), c_minus_3dates_all_rolls.png (same, every roll
│                 combination), shifts_comparison.png, f1001_comparison.png, rolls.png
└── <date>/       shift_configs.json, orbit_fit.csv, orbit_summary.csv     (step 1)
                  configs.json                                             (step 4)
                  analysis.csv, f1001.npz, model_orbits.csv                (step 5)
                  plots/  orbit_and_shifts.png, orbit_residual.png, f1001.png
```
Residual = measured − model at the BPMs: how far off the model is (includes BPM offsets and noise,
so it never goes to zero).

## First results (2026-11-26; 100 µm, q1 + sextupole seeds 3, 4, 5, 3 qr spread, 3 sr at 300 µrad)

| | δ | Residual x / y [mm] | \|C⁻\| no roll | \|C⁻\| with quad rolls |
|---|---|---|---|---|
| 26 May | 2.8e-4 | 0.61 / 0.37 | 6.0–7.7e-3 | 9.1–9.8e-3 |
| 19 Aug (baseline) | 2.9e-4 | 0.58 / 0.42 | 4.4–6.3e-3 | 7.7–8.2e-3 (fitted, one target per set) |
| 24 Aug | ~0 | 0.62 / 0.37 | 2.2–4.1e-3 | 5.5–6.0e-3 |

- Fitting δ lowers the x residual from 0.76 to 0.61 mm (May) and from 0.75 to 0.58 mm (19 Aug).
- Sextupole seeds 3, 4, 5 give the spread of |C⁻| seen in the prototyping (~2e-3 between s3 and s4);
  the quad shifts barely depend on them (< 3 µm).
- Quad rolls 74–272 µrad rms; orbit change ≤ 0.05 mm rms, tunes ≤ 2e-4, chroma ≤ 0.01.
- Sextupole rolls at 300 µrad rms change neither the orbit nor |C⁻|.
- Each quad-roll set is scaled to its own target, drawn uniformly in the measured band (8.0 ± 0.32e-3),
  so that the roll sets vary as the measurement does (`step3_quad_rolls.py --exact`: all at 8.0e-3).
- Even the most extreme quad-roll patterns that reach 8e-3 below 300 µrad rms push the coupling in nearly
  the same direction as the existing one (9–16°), so all quad-roll sets give the same |C⁻| on the other
  dates (up to the spread of the targets), and they erase most of the spread from the sextupole seeds. Raising `--max-rms` gives more varied ones.
- Run time: step 1 ~5 min/date, step 3 ~12 min, steps 4–6 ~3 min (step 5 without `--cta`; the closest-
  tune-approach check adds ~30 min and agrees with xsuite's c_minus to ~2%).

## Assumptions and limits

- **Fixed rolls, refitted shifts.** Rolls are kept fixed across dates (they belong to the magnet), but
  the shifts are refitted per date. In reality the shifts also belong to the magnet and the orbit
  differences come from correctors or momentum; this is an approximation.
- **Quad rolls depend on the shift configuration.** They are chosen to add to the coupling already
  there (whose phase depends on the shift configuration), giving the smallest rolls that reach the
  measured |C⁻|. They are therefore fitted per shift configuration, and `q1_s4` of every date gets
  the rolls of `q1_s4` of the baseline.
- **Sextupole rolls are not included in the quad roll fit.** On the baseline, "quad + sext. rolls" is
  therefore not exactly at the measured |C⁻|.
- **No re-match after rolls.** Tunes, chroma and orbit are left as they come out (step 5 reports them).
- **Higher-order RDTs.** f2001, f0210, ... are not computed yet; MAD-NG needs a thick line without
  apertures (the current line has sliced sextupoles that MAD-NG does not shift or roll).

## Momentum-acceptance runs (HTCondor)

`sps-momentum-acceptance/studies/orbit_intensity_scans/`: the three `configs.json` are copied to
`data/orbit_configs/<date>.json` (re-copy them after re-running the steps), `example.jobs.yaml` lists the
120 configurations as `<date>/<config>` (× chromaticity × plane), and `scripts/script.py` loads one
before its own tune/chroma matching (shifts set as totals, rolls, knobs; stops if a name is missing from
the line). The script then re-matches tune and chroma (20.13/20.18, ξx = ξ + 0.005, ξy = ξ − 0.15), so
|C⁻| follows the chromaticity through the sextupole feed-down (e.g. 7.0e-3 at ξ = 0.5, 9.0e-3 at ξ = 1.0
for `20260819/q1_s4__qr2_sr2`); the matched optics (6d twiss) are saved with every result. The fitted δ
of the configurations is not used there (tracking around δ = 0 with an RF sweep).
