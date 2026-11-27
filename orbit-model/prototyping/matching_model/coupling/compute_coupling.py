"""
Coupling of the matched configurations (../configs_<date>.json).

f1001(s): Edwards-Teng RDT from line.twiss4d(coupling_edw_teng=True).
|C-|, three ways:
  xsuite   : tw.c_minus
  f1001    : 4 * |frac(Qx) - frac(Qy)| * mean|f1001|
  closest tune approach: the main quads (kqf0, kqd0) bring the tunes together at fixed Qx+Qy; the two
             eigentunes cannot get closer than |C-|.  (Q1-Q2)^2 = a (d-d0)^2 + |C-|^2 is fitted.

Reference: the line with doglegs only (no added shifts), matched to the same tunes/chroma.

    python compute_coupling.py [dates]   ->  data/f1001_<date>.npz, data/c_minus_<date>.csv
                                         (default: all dates of match_orbit.MD)
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import match_orbit as M  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)
OUT = HERE / "data"
# measured orbit per date (19 Aug is only in the three-date file)
ORBITS = {"20260819": HERE.parents[1] / "orbit_comparison_3dates" / "date_mean_orbits.csv"}


def apply(line, c):
    for n, s in c["shifts"].items():
        line.element_dict[n].shift_x, line.element_dict[n].shift_y = s["shift_x"], s["shift_y"]
    for k, v in c["knobs"].items():
        line.vars[k] = v


def tune_difference_direction(line, step=1e-6):
    """(dkqf, dkqd) per unit of d(Qx-Qy), at fixed Qx+Qy; taken far from the coupling resonance."""
    k0 = [line.vv["kqf0"], line.vv["kqd0"]]
    t0 = line.twiss4d()
    J = []
    for i, k in enumerate(("kqf0", "kqd0")):
        line.vars[k] = k0[i] + step
        t = line.twiss4d()
        line.vars[k] = k0[i]
        J.append([(t.qx - t0.qx) / step, (t.qy - t0.qy) / step])
    return np.linalg.solve(np.array(J).T, [0.5, -0.5])


def closest_tune_approach(line, direction, split, n=9):
    """split = Qx - Qy (integer parts equal). Returns |C-|, scan (d, |Q1-Q2|)"""
    k0 = [line.vv["kqf0"], line.vv["kqd0"]]
    d = -split + np.linspace(-0.4, 0.4, n) * abs(split)
    dq = []
    for x in d:
        line.vars["kqf0"], line.vars["kqd0"] = k0[0] + direction[0] * x, k0[1] + direction[1] * x
        tw = line.twiss4d()
        dq.append(abs(tw.qx % 1 - tw.qy % 1))
    line.vars["kqf0"], line.vars["kqd0"] = k0
    dq = np.array(dq)
    a, b, c = np.polyfit(d, dq**2, 2)
    c2 = c - b**2 / (4 * a)
    fit_rms = np.sqrt(np.mean((np.sqrt(np.maximum(np.polyval([a, b, c], d), 0)) - dq) ** 2))
    return np.sqrt(max(c2, 0)), d, dq, fit_rms


def main():
    OUT.mkdir(exist_ok=True)
    dates = sys.argv[1:] or list(M.MD)
    for date in dates:
        optics = M.MD[date]
        configs = json.loads((HERE.parent / f"configs_{date}.json").read_text())
        line = M.load_line()
        m = M.Matcher(line, M.load_target(line, ORBITS.get(date, M.ORBIT), date), optics)  # doglegs only, optics matched
        quads = m.quads + m.sexts
        ref = dict(mode="reference", seed=0, knobs={k: float(line.vv[k]) for k in M.KNOBS},
                   shifts={n: dict(shift_x=x, shift_y=y) for n, (x, y) in zip(quads, M.get_shifts(line, quads))})
        direction = tune_difference_direction(line)
        rows, f, s, scans = [], {}, None, {}
        for name, c in {"reference": ref, **configs}.items():
            apply(line, c)
            tw = line.twiss4d(coupling_edw_teng=True)
            s, f[name] = tw.s, tw.f1001
            split = tw.qx % 1 - tw.qy % 1
            cta, d, dq, err = closest_tune_approach(line, direction, split)
            scans[name] = np.array([d, dq])
            rows.append(dict(config=name, mode=c["mode"], seed=c["seed"], qx=tw.qx, qy=tw.qy, cminus_xsuite=tw.c_minus,
                             cminus_f1001=4 * abs(split) * np.abs(tw.f1001).mean(), cminus_cta=cta, cta_fit_rms=err,
                             cta_min_scanned=dq.min(), f1001_mean=np.abs(tw.f1001).mean(),
                             f1001_min=np.abs(tw.f1001).min(), f1001_max=np.abs(tw.f1001).max(),
                             x_rms_mm=tw.x.std() * 1e3, y_rms_mm=tw.y.std() * 1e3))
            print(date, pd.Series(rows[-1]).drop(["mode", "seed"]).to_dict(), flush=True)
        pd.DataFrame(rows).to_csv(OUT / f"c_minus_{date}.csv", index=False)
        np.savez(OUT / f"f1001_{date}.npz", s=s, **f)
        np.savez(OUT / f"tune_approach_{date}.npz", **scans)


if __name__ == "__main__":
    main()
