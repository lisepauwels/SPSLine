# sps-xsuite-model

Thin SPS Xsuite model repository built around CERN's `acc-models-sps`.

## Scope

This repository is intentionally small.

It is meant to contain:

- lightweight SPS/Xsuite wrapper scripts
- local model-generation entry points
- minimal documentation
- the `acc-models-sps` CERN GitLab dependency as a submodule

It is not meant to duplicate large parts of `acc-models-sps` or absorb unrelated study code from `sps_simulations`.

## Main Dependency

The core SPS model source is:

- `external/acc-models-sps`

This is a Git submodule pointing to the CERN GitLab repository:

- `ssh://git@gitlab.cern.ch:7999/acc-models/acc-models-sps.git`

That means this repository depends on CERN GitLab access for the submodule.

## Current Structure

```text
external/acc-models-sps/   # CERN GitLab submodule
000_generate_xsuite_env.py # local helper script
UpdateAccModels.sh         # convenience script for submodule updates
sps_with_aperture_inj_q20_beam_sagitta4.json  # Q20 injection line used by fit_errors/
fit_errors/                # non-linear chromaticity: error-model fits (see below)
orbit-model/               # measured MD orbits -> shift/roll configurations (own README)
new_aperture_model/        # aperture model work
```

## Non-linear chromaticity error models (`fit_errors/`)

The measured Q(δ) comes from `sps-measurements/nl_chroma_scan` (see the README there). The fit
attaches b3/b5 to the main dipoles (`mba`, `mbb`) and b4/b6 to the main quadrupoles (`qf`, `qd`),
then matches the polynomial coefficients Q0 … Q4 order by order.

| File | What it is |
|---|---|
| `fit_nonlinear_model.ipynb` | Generic fit notebook. Fill in the "Inputs" cell; can save the result into the model JSON. |
| `20260526_fitting.ipynb` | Fit to the 26 May 2026 MD. |
| `20260824_fitting.ipynb` | Fit to the 24 Aug 2026 MD (v2 analysis). |
| `nonlinear_error_models.json` | The models: `hannes` (shown as "Existing model"), `md_20260526`, `md_20260824`. Values are integrated `knl[n-1]` per magnet family. |
| `comparing_models2.ipynb` | Comparison: each fit vs its MD (with the existing model at the same settings), all models at Qx, Qy = 20.13, 20.18 and ξx, ξy = 0.505, 0.300, tune diagrams. |
| `comparing_models.ipynb`, `twiss_scan.ipynb` | Older comparisons (March data). |
| `archive/` | Superseded fit notebooks. |

Status (2026-12-08):
- Both MD fits reproduce their measurements over δ = −6 … +6.5 ‰.
- Both fits agree closely with each other. The existing model deviates beyond about ±2–3 ‰.
- The August Qy fit has no data between +4 and +6 ‰, so the model is not constrained there.

## Setup

Clone with submodules:

```bash
git clone --recurse-submodules <repo-url>
```

If already cloned:

```bash
git submodule update --init --recursive
```

## Notes

- Canonical model inputs should stay close to the model code.
- Large study outputs do not belong here.
- If this repo grows, it should grow by adding small, clearly-scoped model-generation utilities, not by copying whole trees from `sps_simulations`.
