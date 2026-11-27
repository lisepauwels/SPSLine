"""
Random roll (rot_s_rad) of the main quads, on top of the matched 19 Aug quads + sextupoles configurations,
scaled so that |C-| reaches the measured value (closest tune approach, 19 Aug: 8.0e-3 +- 0.32e-3).

Per configuration (quads_sexts_seed<N> of ../configs_20260819.json) and roll seed r:
  1. a Gaussian roll pattern theta_i (unit rms) is drawn, rng = default_rng([N, 100 + r]). A random pattern
     often cancels part of the existing coupling (random phase), so --n-candidates patterns are tried at
     --probe-rms and the --n-keep that increase |C-| most are kept (smallest rolls needed);
  2. the rolls lam * theta_i are applied and lam > 0 is solved so that tw.c_minus = target;
  3. checked: |C-| by closest tune approach, tunes, change of the closed orbit at the BPMs.
The configuration files are not changed: everything goes to this directory.

    python find_quad_rolls.py [--target 8e-3] [--n-candidates 30] [--n-keep 3] [--probe-rms 150e-6]

Output: configs_20260819_rolls.json  (same format as ../configs_<date>.json, plus "rolls": {quad: rot_s_rad})
        summary.csv, data/f1001_rolls.npz
"""
import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "coupling"))
import match_orbit as M  # noqa: E402
import compute_coupling as C  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)
DATE = "20260819"


def set_rolls(line, quads, rolls):
    for n, r in zip(quads, rolls):
        line.element_dict[n].rot_s_rad = r


def bpm_orbit(line, target):
    tw = line.twiss4d(only_orbit=True)
    ix = {n: i for i, n in enumerate(tw.name)}
    return np.concatenate([tw.x[[ix[n] for n in target["H"].element]], tw.y[[ix[n] for n in target["V"].element]]])


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--target", type=float, default=8e-3)
    a.add_argument("--n-candidates", type=int, default=30)
    a.add_argument("--n-keep", type=int, default=3)
    a.add_argument("--probe-rms", type=float, default=150e-6, help="roll rms [rad] at which candidates are ranked")
    a.add_argument("--mode", default="quads_sexts")
    args = a.parse_args()
    (HERE / "data").mkdir(exist_ok=True)

    configs = {k: v for k, v in json.loads((HERE.parent / f"configs_{DATE}.json").read_text()).items() if v["mode"] == args.mode}
    line = M.load_line()
    target = M.load_target(line, C.ORBITS[DATE], DATE)
    quads = M.main_quads(line)
    direction = C.tune_difference_direction(line)

    out, rows, f = {}, [], {}
    for name, c in configs.items():
        set_rolls(line, quads, np.zeros(len(quads)))
        C.apply(line, c)
        tw0 = line.twiss4d()
        orb0 = bpm_orbit(line, target)
        draw = lambda r: np.random.default_rng([c["seed"], 100 + r]).normal(size=len(quads))
        probe = {}
        for r in range(1, args.n_candidates + 1):
            set_rolls(line, quads, args.probe_rms * draw(r))
            probe[r] = line.twiss4d().c_minus
        kept = sorted(probe, key=probe.get, reverse=True)[:args.n_keep]
        print(name, "base", tw0.c_minus, "probe |C-| of kept seeds", {r: round(probe[r], 5) for r in kept}, flush=True)
        for r in kept:
            theta = draw(r)

            def cminus(lam):
                set_rolls(line, quads, lam * theta)
                return line.twiss4d().c_minus

            # |C-| along the scale; first crossing of the target
            lams = np.linspace(0, 1e-3, 21)
            cm = np.array([cminus(x) for x in lams])
            i = np.argmax(cm > args.target)
            if cm[i] <= args.target:
                print(f"{name} roll {r}: target not reached up to 1 mrad rms")
                continue
            lam = brentq(lambda x: cminus(x) - args.target, lams[i - 1], lams[i], xtol=1e-9)
            set_rolls(line, quads, lam * theta)
            tw = line.twiss4d(coupling_edw_teng=True)
            cta, *_ = C.closest_tune_approach(line, direction, tw.qx % 1 - tw.qy % 1)
            d_orb = (bpm_orbit(line, target) - orb0) * 1e3
            key = f"{name}_roll{r}"
            f[key] = tw.f1001
            rows.append(dict(config=key, base=name, seed=c["seed"], roll_seed=r, probe_rank=kept.index(r) + 1, roll_rms_urad=lam * theta.std() * 1e6,
                             roll_max_urad=lam * abs(theta).max() * 1e6, cminus_base=tw0.c_minus,
                             cminus_xsuite=tw.c_minus, cminus_cta=cta, qx=tw.qx, qy=tw.qy, dqx=tw.dqx, dqy=tw.dqy,
                             orbit_change_rms_mm=np.sqrt(np.mean(d_orb**2)), orbit_change_max_mm=abs(d_orb).max()))
            print(pd.Series(rows[-1]).to_dict(), flush=True)
            out[key] = dict(c, roll_seed=r, rolls={n: float(x) for n, x in zip(quads, lam * theta)})
            out[key]["mode"] = args.mode + "_rolls"
    set_rolls(line, quads, np.zeros(len(quads)))
    (HERE / f"configs_{DATE}_rolls.json").write_text(json.dumps(out, indent=1))
    pd.DataFrame(rows).to_csv(HERE / "summary.csv", index=False)
    np.savez(HERE / "data" / "f1001_rolls.npz", s=tw.s, **f)


if __name__ == "__main__":
    main()
