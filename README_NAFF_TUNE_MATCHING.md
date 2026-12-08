# NAFF Tune Matching Notes

> **Legacy (March 2026 data).** `sps-measurements/results_chroma/` has since been renamed to
> `nl_chroma_scan/`, and that analysis now lives in `nl_chroma_scan/archive/`. The current
> non-linear chromaticity fits are in `fit_errors/` (see `README.md`, section "Non-linear
> chromaticity error models").

This note documents the small helper scripts added in this repository to compare measured NAFF tune fits against the xsuite SPS line and to extract polynomial approximations for matching work.

## Context

Measured data were processed in:

- `/Users/lisepauwels/phd/data/sps-measurements/results_chroma/analysis_chroma_harmonics/`

The main fitted NAFF map used here is:

- `/Users/lisepauwels/phd/data/sps-measurements/results_chroma/analysis_chroma_harmonics/tune_maps/npz/measured_tune_map_h0_fit_on_all_points.npz`

That file is a callable `TuneMap`:

- input: `delta`
- output: `(Qx, Qy)`

It was built from the fitted `h0` NAFF branch using all repetition points.

## Important Concept

The saved `TuneMap` is spline-based, not polynomial-based.

So:

- it is good for evaluation: `tm(delta) -> (Qx, Qy)`
- it is good for spline derivatives up to 3rd order
- it does **not** directly provide polynomial coefficients

The reason is that `TuneMap` internally uses a cubic spline.

Therefore:

- derivative orders `1, 2, 3` are meaningful spline derivatives
- derivative orders `4+` are not true derivatives of the stored cubic spline

If you need an explicit polynomial for matching:

- either fit a polynomial globally from the measured point cloud
- or build a local polynomial approximation around a chosen `delta0`

## Current Practical Conclusion

For the present `h0` branch, the comparison between:

- the stored cubic spline `TuneMap`
- a quartic spline built directly from the same point cloud
- a 4th-order polynomial fitted directly to the same point cloud

shows that the quartic spline and the 4th-order polynomial are effectively the same curve on the scan interval used here.

So for matching purposes, the simplest practical choice is:

- use the 4th-order polynomial fit directly

because it gives explicit coefficients and is easier to pass into matching code.

Relevant comparison plot:

- `/Users/lisepauwels/phd/data/sps-measurements/results_chroma/analysis_chroma_harmonics/quartic_spline/naff_h0_cubic_vs_quartic_vs_degree4_polynomial.png`

## Scripts In This Directory

### `compare_naff_h0_to_twiss_with_errors.py`

Purpose:

- load the saved NAFF `h0` `TuneMap`
- load the xsuite SPS line
- install errors
- match to target tune and chroma
- run a twiss scan
- plot NAFF vs twiss on top of each other

Current defaults:

- line: `sps_q20_inj.json`
- errors: `"all"`
- match targets:
  - `Qx = 20.13`
  - `Qy = 20.18`
  - `xi_x = 0.154`
  - `xi_y = 0.3`
- delta scan:
  - `[-3e-3, 3e-3]`

Typical use:

```bash
python compare_naff_h0_to_twiss_with_errors.py
```

### `fit_naff_h0_polynomial_from_points.py`

Purpose:

- load the NAFF `h0` point cloud from the processed CSV table
- fit a polynomial directly through the data points
- compare it to the spline `TuneMap`
- save coefficients and a plot

Why this exists:

- for matching work, explicit polynomial coefficients can be easier to use than a spline

Default behavior:

- harmonic branch: `h0`
- polynomial degree: `4`

Single-degree examples:

```bash
python fit_naff_h0_polynomial_from_points.py --degree 4
python fit_naff_h0_polynomial_from_points.py --degree 5
python fit_naff_h0_polynomial_from_points.py --degree 6
python fit_naff_h0_polynomial_from_points.py --degree 7
```

Combined plot for several degrees:

```bash
python fit_naff_h0_polynomial_from_points.py --degrees 4 5 6 7
```

Output meaning:

- coefficients are saved in **ascending powers of `delta`**

So if the JSON says:

```text
[a0, a1, a2, a3, a4]
```

then the model is:

```text
Q(delta) = a0 + a1*delta + a2*delta^2 + a3*delta^3 + a4*delta^4
```

How to load the coefficients:

```python
import json
from pathlib import Path

path = Path("naff_polynomial_fits/naff_h0_polynomial_fit_from_points_deg4.json")
data = json.loads(path.read_text())

qx_coeff = data["qx_coefficients"]
qy_coeff = data["qy_coefficients"]
```

The coefficients are in ascending powers of `delta`, so:

```python
def eval_poly(coeff, delta):
    return sum(c * delta**i for i, c in enumerate(coeff))
```

If using `numpy.poly1d`, reverse the coefficient order:

```python
import numpy as np

qx_poly = np.poly1d(qx_coeff[::-1])
qy_poly = np.poly1d(qy_coeff[::-1])
```

### `inspect_naff_spline_and_local_polynomials.py`

Purpose:

- inspect the spline representation directly
- evaluate spline derivatives at a chosen `delta0`
- compare local polynomial approximations of orders `4, 5, 6, 7` to the spline

This is the right tool if you want:

- local slope
- local curvature
- local high-order expansion near one working point

This is **not** the same as a global polynomial fit over the whole scan.

Typical use:

```bash
python inspect_naff_spline_and_local_polynomials.py
```

Choose another expansion point:

```bash
python inspect_naff_spline_and_local_polynomials.py --delta0 5e-4
```

Choose the polynomial orders to compare:

```bash
python inspect_naff_spline_and_local_polynomials.py --orders 4 5 6 7
```

### `build_naff_h0_quartic_spline.py`

Purpose:

- fit a quartic spline directly from the `h0` point cloud
- store derivatives up to 4th order
- compare quartic spline against the stored cubic `TuneMap`
- compare cubic spline, quartic spline, and degree-4 polynomial on one figure

Typical use:

```bash
python build_naff_h0_quartic_spline.py --output-dir /path/to/output
```

Important outputs:

- `naff_h0_quartic_spline_fit.npz`
- `naff_h0_quartic_spline_derivatives.json`
- `naff_h0_quartic_spline_samples_and_derivatives.npz`
- `naff_h0_quartic_spline_vs_cubic_tunemap.png`
- `naff_h0_cubic_vs_quartic_vs_degree4_polynomial.png`

### `load_naff_quartic_spline.py`

Purpose:

- load the saved quartic spline
- evaluate `Qx, Qy`
- evaluate derivatives of order `1..4`

Typical use:

```bash
python load_naff_quartic_spline.py --delta 0.0 --derivative-order 4
```

## Which Method To Use

### If you want a callable smooth measured tune map

Use the saved NAFF `TuneMap` directly:

- `measured_tune_map_h0_fit_on_all_points.npz`

### If you want explicit polynomial coefficients for matching over the full scan interval

Use:

- `fit_naff_h0_polynomial_from_points.py`

This gives a global polynomial fitted directly to the measured point cloud.

### If you want local derivatives or a local Taylor-like approximation around one `delta0`

Use:

- `inspect_naff_spline_and_local_polynomials.py`

This gives:

- spline derivatives up to 3rd order
- local polynomial approximations of higher order

## Important Caveat About Derivatives

The stored `TuneMap` is cubic.

So:

- `dQ/dδ`
- `d²Q/dδ²`
- `d³Q/dδ³`

come naturally from the spline.

But:

- `d⁴Q/dδ⁴`
- `d⁵Q/dδ⁵`
- etc.

are not true spline derivatives of the stored representation.

If you need 4th or higher order information, the current approach is:

- approximate the spline locally with a polynomial of degree `4, 5, 6, 7`

That is what `inspect_naff_spline_and_local_polynomials.py` does.

## Current Interpretation Issue

There is a known conceptual point:

- the measured `h0` branch does not seem to show local slopes near `3.1` and `6.0`
- instead it is noticeably flatter near `delta = 0`

This means:

- if your model expectation is `dQx/dδ ≈ 3.1` and `dQy/dδ ≈ 6.0`
- but the measured `h0` spline gives much smaller slopes

then the discrepancy is probably in the measured branch choice / interpretation, not only in the polynomial fit order.

So if matching fails, the first thing to check is:

- whether `h0` is really the physical branch you want

## Minimal Snippets

### Load the NAFF `h0` map

```python
import sys
from pathlib import Path

sys.path.insert(0, "/Users/lisepauwels/phd/code/sps-momentum-acceptance/helper_functions")
from tune_diagram import TuneMap

tm = TuneMap.load(
    "/Users/lisepauwels/phd/data/sps-measurements/results_chroma/"
    "analysis_chroma_harmonics/tune_maps/npz/"
    "measured_tune_map_h0_fit_on_all_points.npz"
)

qx, qy = tm(0.0)
```

### Get spline derivatives

```python
dqx = tm._cs_qx.derivative()(0.0)
dqy = tm._cs_qy.derivative()(0.0)
```

### Sample the map

```python
delta, qx, qy = tm.sample(200)
```

## Recommended Starting Point In A New Session

If you open a new session in this repository, read:

1. this file
2. `compare_naff_h0_to_twiss_with_errors.py`
3. `fit_naff_h0_polynomial_from_points.py`
4. `inspect_naff_spline_and_local_polynomials.py`

Then decide whether your immediate need is:

- direct NAFF vs twiss comparison
- global polynomial coefficients for matching
- local derivatives around one working point

## Sliding-Window Polynomial Fits

A newer analysis lives in:

- `/Users/lisepauwels/phd/data/sps-measurements/results_chroma/analysis_chroma_harmonics/sliding_window_tunes/`

That workflow does the following for each `dp/p`:

- picks the physically relevant kick window for each plane
- runs `nafflib.harmonics(...)` on many sliding sub-windows inside that kick window
- rejects clearly off window estimates with a robust MAD filter
- defines the tune for that `dp/p` as the median of the retained window estimates
- repeats this for harmonics `h0..h4` and for both `Qx` and `Qy`
- fits low-order polynomials in `delta`

The saved coefficient file is:

- `/Users/lisepauwels/phd/data/sps-measurements/results_chroma/analysis_chroma_harmonics/sliding_window_tunes/polynomial_fits/sliding_window_polynomial_fits.json`

The selected orders from that file are currently:

- `Qx`: `h0->deg3`, `h1->deg4`, `h2->deg3`, `h3->deg4`, `h4->deg4`
- `Qy`: `h0->deg3`, `h1->deg3`, `h2->deg3`, `h3->deg3`, `h4->deg3`

To load and evaluate these fits from this repository, use:

- `load_sliding_window_polynomial_fits.py`

Minimal example:

```python
from load_sliding_window_polynomial_fits import SlidingWindowPolynomialFits

fits = SlidingWindowPolynomialFits()
qx_h0 = fits.evaluate("Qx", 0, 0.0)
qy_h0 = fits.evaluate("Qy", 0, 0.0)
dqx_h0 = fits.derivative("Qx", 0, 1, 0.0)
dqy_h0 = fits.derivative("Qy", 0, 1, 0.0)
```

The coefficients in the JSON are stored in ascending powers of `delta`.
