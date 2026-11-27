# SPS orbit model: what has been done (prototyping)

**This directory is the prototyping stage, kept as it was (2026-11-26) and still runnable. The
framework that replaces it is in `../` (see `../README.md`).** The line `sps_inj_q20.json` and
`preparing_line.ipynb` moved to `../`; `matching_model/match_orbit.py` reads the line from there.

Status: 2026-11-25. Goal: magnet-shift configurations that reproduce the measured MD orbits, to see
whether they change the momentum acceptance. Dates used: 2026-05-26 and 2026-08-24 (dp/p = 0 cycles),
plus 2026-08-19 for the orbit comparison (section 4).

## 1. Measured orbits (`dpp0_orbit_comparison/`)

- Data: ALPS BPMs via `/Users/lisepauwels/phd/data/bpms/bpm_framework`, 1 ms samples.
- `compare_orbits.py`: mean orbit per cycle (first 100 ms after the first sample dropped), then the mean of
  the cycles per date. One common BPM set: bad BPMs + 3-sigma-clipped channels removed
  (`excluded_bpms.json`). The bad-BPM list for both dates is a copy of the 2026-04-01 one.
- Output: `mean_orbits.csv`, `date_mean_orbits.csv` (the matching target), `mean_orbit_vs_s.png`,
  `mean_xy_vs_time.png`.
- Off-momentum: x drifts within a cycle like Dx * delta (about 1.3e-4 over the cycle, both dates; cause not
  known). The absolute delta is not established: for May a delta of 2.3e-4 and a constant BPM offset
  fit about equally well. Matching below uses delta = 0.

## 2. Orbit matching (`matching_model/`)

- Line: `sps_inj_q20.json` (from `preparing_line.ipynb`). Contains the injection/extraction dogleg
  quad shifts; random shifts are added on top. The 108 sextupoles are the only powered multipoles
  above quadrupole: no skew sextupoles or skew quads (`klqsa` = 0), no powered octupoles, no rolls, no
  multipole errors. 19 H and 23 V orbit correctors are non-zero (strengths not looked at).
- `match_orbit.py`: random shifts on the 216 main quads (x and y) and, depending on the mode, the 108
  powered sextupoles. The quad shifts are then corrected with the orbit response matrix (regularised
  least squares, `--reg`) until the model orbit matches the BPMs. Tune and chroma are re-matched at
  every step. Sliced magnets are shifted through their parent.
- Optics (Qx, Qy, xi_x, xi_y): May 20.13, 20.21, 0.45, 0.40; August 20.13, 20.18, 0.55, 0.60.
- 29 channels (LSS couplers) are not in the model; 94 H and 92 V BPMs are used.

| mode | quads | sextupoles |
|---|---|---|
| `quads` | random + corrected | not shifted |
| `quads_sexts` | same random draw as `quads` for that seed | random |
| `quads_sexts_newquads` | own random draw | random |

Runs in `results/`:

- `20260824`, `20260526`, `20260526_delta2.3e-4`: first runs, 100 um quads / 200 um sextupoles, seeds 1-3.
  Quad shifts of different seeds are too alike (about 100 um apart, for 170-190 um RMS in August).
- **`20260824_quad300`, `20260526_quad300`**: 300 um quads / 200 um sextupoles, seeds 1-5, 3 modes,
  delta = 0. Quad shifts differ by about 330 um RMS between seeds. These are the ones to use.

| `_quad300` | Residual x RMS [mm] | Residual y RMS [mm] | Largest quad shift [mm] |
|---|---|---|---|
| August | 0.66-0.78 | 0.40-0.49 | 1.1 |
| May | 0.74-0.86 | 0.36-0.44 | 1.3 |

- **`configs_20260824.json`, `configs_20260526.json`** (made by `make_config_json.py`): the 15 `_quad300`
  configurations per date. Total shifts in metres (doglegs included: set, do not add) and the tune/chroma knobs.

```python
configs = json.load(open("configs_20260824.json"))
c = configs["quads_sexts_seed1"]
for name, s in c["shifts"].items():
    line.element_dict[name].shift_x = s["shift_x"]
    line.element_dict[name].shift_y = s["shift_y"]
for k, v in c["knobs"].items():
    line.vars[k] = v
```

- `plot_compare_configs.py <label> [--smin --smax]`: orbits and individual element shifts of all configurations.

Caveats:

- The largest BPM peaks are undershot (at least partly `--reg`).
- With 216 quads for about 94 BPMs per plane the solution is not unique; BPMs left out of the fit are
  predicted badly (1.4-2.0 mm), possibly due to about 1 mm static BPM offsets (not proven).
- The same seed uses the same random start on both dates.
- The dx/dy panels of the individual `orbit_*.png` are measured - model, not element shifts.

## 3. Coupling (`matching_model/coupling/`)

- `compute_coupling.py`: f1001 from `line.twiss4d(coupling_edw_teng=True)`; |C-| from `tw.c_minus`, from
  4 * Delta * mean|f1001|, and from a simulated closest tune approach. They agree within about 2% for the
  30 configurations. `plot_coupling.py` makes the figures.

| C- amplitude [1e-3], closest tune approach | August | May |
|---|---|---|
| doglegs only | 0.1 | 0.1 |
| quads | 4.6-5.1 | 7.6-8.0 |
| quads_sexts | 3.1-5.6 | 6.3-8.5 |
| quads_sexts_newquads | 3.9-5.5 | 6.9-8.4 |

- Mechanism: quad shift -> dipole kick -> vertical orbit (and vertical sextupole shift) -> skew quad
  feed-down in the sextupoles. Quad shifts give no skew quad directly.
- Measured |C-| on 2026-08-19 (closest tune approach): about 0.008, slightly higher (Lise). Not matched for
  now: first compare the orbits (section 4). That measurement was taken during an instability.

## 4. Three-date orbit comparison (`orbit_comparison_3dates/`)

- 2026-08-19: 8 cycles (`SPS.USER.MD2`) before the closest-tune-approach scan, fetched with
  `bpm_framework/scripts/rdt/fetch_orbit_cycles.py` (cycle list in `config/md_20260819.py`) into
  `data/20260819/static_instability/`. All have beam and all 6 crates. Its `bad_bpms.json` is a copy of the
  2026-08-24 one.
- `compare_orbits_3dates.py`: same method as section 1, one common BPM set for the three dates (102 H / 111 V;
  BPH.43008.H and BPV.32508.V newly removed, so values differ slightly from section 1). Output:
  `mean_orbit_vs_s.png`, `mean_xy_vs_time.png`, `rms_xy_vs_time.png`, `mean_orbits.csv`, `date_mean_orbits.csv`,
  `excluded_bpms.json`, `stats.csv` (whole cycle, 1.12-1.6 s and 2.5-3.5 s).

| date-mean orbit, whole cycle | 26 May | 19 August | 24 August |
|---|---|---|---|
| cycles | 6 | 8 | 5 |
| mean x [mm] | 1.01 | 1.28 | 0.15 |
| std x over BPMs [mm] | 2.12 | 1.64 | 1.63 |
| mean y [mm] | 0.86 | 0.89 | 0.55 |
| std y over BPMs [mm] | 2.84 | 1.26 | 1.26 |

- y: 19 and 24 August have the same shape (correlation 0.85) and std; the mean y of 19 August is close to May.
- x: same std on 19 and 24 August, correlation 0.64, mean 1.1 mm higher on 19 August (momentum offset not
  tested for this date). Mean x rises by about 0.6-0.7 mm within the cycle on all three dates.
- Instability: several 19 August cycles jump in mean x before about 1.5 s; BCT losses of 7-11% start between
  about 1.6 and 2 s. The closed orbit does not get larger: the std stays flat and the early-to-late change is
  like the other dates. The 1 ms average (about 43 turns) mostly hides the oscillation itself.
- C-: the measured 0.008 was taken with a y std like 24 August, where the model gives 0.0031-0.0056, so it is
  not explained by a larger y std. **Hypothesis, not tested**: the mean y matters. Mean y is alike on May and
  19 August, the May model gives about 0.008, and the model ratio May / 24 August (about 1.6) equals the
  mean-y ratio. Only two dates, sextupole settings differ, and a common BPM offset would fake a mean y.
- Next: match the 19 August orbit and compute its C-. Needs the tunes and chromaticities set that day.

## 5. 19 August orbit model and three-date coupling (`matching_model/results/20260819/`, `coupling/`)

- 19 August matched with **100 µm** random quad shifts (quads, quads + sextupoles; 5 seeds; no new-quads
  mode), against `orbit_comparison_3dates/date_mean_orbits.csv`. Tunes from the BBQ (.131/.181); the
  chromaticity was then unknown and **0.55/0.60 (24 August) was used; the real one is 0.55/0.55**.
  Residual 0.75-0.78 mm (x), 0.42-0.44 mm (y). The model x orbit is ~0.5 mm below the measured one almost
  everywhere: a momentum offset, which quad shifts cannot give (fitted in the new framework).
- An aborted 300 µm run was deleted; `configs_20260819.json` comes from the 100 µm run, while the May and
  24 August JSONs still come from the 300 µm runs (`make_config_json.py`, `RESULTS`).
- |C⁻| (closest tune approach): 19 Aug 5.9-6.0e-3 (quads), 4.4-6.4e-3 (quads + sext.), measured 8.0e-3.
  `coupling/c_minus_3dates.png`: the hypothesis "|C⁻| grows with the vertical orbit" does not hold:
  19 August has a smaller vertical model orbit than 24 August (0.9 vs 1.0 mm rms) and more coupling.
- Seed-to-seed spread of the fitted quad shifts: with 100 µm random shifts ~90% of every configuration
  is common (common part ~210 µm rms, seed-to-seed difference ~110 µm); with 300 µm the difference
  (~330 µm) is larger than the common part (~190 µm). 100 µm fits the orbit slightly better (24 Aug:
  0.62 vs 0.66-0.78 mm in x), so 100 µm was kept, with one quad seed.

## 6. Quad rolls to reach the measured |C⁻| (`matching_model/quad_rolls/`)

- `find_quad_rolls.py`: on each 19 August quads + sext. configuration, Gaussian roll patterns of the
  216 main quads (`rot_s_rad`), scaled so that |C⁻| = 8.0e-3.
- First try, 3 random patterns per configuration: 6 of 15 never reached 8e-3 below 1 mrad rms, others
  needed 600-1000 µrad. A random pattern adds coupling with a random phase and often cancels part of the
  existing one.
- Second try: 30 patterns per configuration, ranked by |C⁻| at 150 µrad rms, best 3 kept and scaled. All
  15 reach the target: 60-160 µrad rms (seed 3, which starts lowest: 260-280 µrad). |C⁻| by closest tune
  approach 7.98-7.99e-3; tunes move by 1-3e-4, chroma < 0.02, orbit 0.01-0.04 mm rms. Roll patterns are
  essentially uncorrelated (mean correlation 0.02, max 0.23).
- |f1001| is nearly flat along the ring (0.03 → 0.04): close to the difference resonance its level is set
  by |C⁻|; configurations differ in the phase of f1001.
- Superseded by `../step3_quad_rolls.py` (same method; uses the correct 19 Aug chromaticity and δ).

## 7. In progress (moved to the new framework)

### Sextupole rolls and 2Qx - Qy (f2001 and f0210, which are complex conjugates)

- Aim: about 3 sextupole-roll configurations on top of the `quads_sexts` ones, with different f2001. Not made yet.
- MAD-NG: `line.madng_twiss(rdts=[...])`. xtrack 0.107.9 asks for `pymadng==0.9.3`; it is not installed in
  `xcoll` (tests used a scratch environment). What was needed on this line:
  - `RFMultipole` cannot be exported: the two `acfcah` (zero strength) replaced by markers.
  - Cavity voltage 0, otherwise the MAD-NG normal form fails.
  - Do not ask for f1001 in `rdts` (column already exists, error). About 65 s per RDT run.
- **Sliced elements: shifts and rolls of the parent are ignored by MAD-NG** (sextupole lsf.13605: no effect;
  unsliced lsf.10805: agrees with Xsuite to 0.1%, also with a roll). 74 of the 108 powered sextupoles are
  sliced, so **the RDTs of shifted/rolled configurations computed so far are not valid**.
- Seen in that test, to be redone: f2001 is non-zero in MAD-NG without any roll once the orbit is included
  (0.33, against 0.005 without), probably from coupling mixed with the normal sextupoles.
- Next: Lise makes a new thick line without apertures. On the present line only apertures sit between the
  slices of one parent, so no other element is in the way.
- Alternative without MAD-NG: `xt.rdt_first_order_perturbation` (first order; on this line it agrees
  with MAD-NG on f3000 to about 2%).

## Open points

- ~~Tunes and chromaticities set on 2026-08-19?~~ Q 20.13/20.18, chroma 0.55/0.55.
- Are the orbit correctors in the line supposed to be on? Was `klqsa` powered during the MDs?
- Is a trusted reference orbit or BPM offset list available?
