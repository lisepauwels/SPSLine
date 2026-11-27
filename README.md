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
```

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
