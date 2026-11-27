"""
Step 5: orbit and coupling of every configuration of output/<date>/configs.json.

Per configuration (twiss4d at the configuration's delta, coupling_edw_teng=True):
  orbit   : residual (measured - model) rms/max at the BPMs, model orbit rms at the BPMs and over the
            ring, change of the orbit at the BPMs caused by the rolls (vs the same shifts, no roll)
  optics  : qx, qy, dqx, dqy (the rolls are not re-matched)
  coupling: |C-| from xsuite (tw.c_minus), from 4 |dQ| <|f1001|>, and from a closest tune approach scan
            (--cta to add it, ~10 twiss per configuration; agrees with c_minus to ~2%); f1001(s) saved
Higher-order RDTs (f2001, f0210, ...): to come (MAD-NG, thick line without apertures).

    python step5_analyse.py [--dates ...] [--cta]

Output: output/<date>/analysis.csv, output/<date>/f1001.npz (s + one complex array per configuration),
        output/<date>/model_orbits.csv (model orbit at the BPMs per configuration)
"""
import argparse

import numpy as np
import pandas as pd

import model as M
from dates import DATES


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--dates", nargs="+", default=list(DATES))
    a.add_argument("--cta", action="store_true", help="also |C-| from a closest tune approach scan (slow)")
    args = a.parse_args()
    for date in args.dates:
        configs = M.read_json(M.OUTPUT / date / "configs.json")
        line = M.load_line()
        target = M.load_target(line, date)
        meas = {p: target[p].mean_mm.to_numpy() for p in "HV"}
        rolled = M.main_quads(line) + M.powered_sexts(line)
        rows, f1001, orbits, ref_orbit, direction, s = [], {}, [], {}, None, None
        for name, c in configs.items():
            M.apply_config(line, c, reset_rolls=rolled)
            tw = line.twiss4d(delta0=c["delta"], coupling_edw_teng=True)
            o = M.bpm_orbit(tw, target)
            if c["quad_roll"] is None and c["sext_roll"] is None:
                ref_orbit[c["shift_config"]] = o
            ref = ref_orbit.get(c["shift_config"], o)
            split = tw.qx % 1 - tw.qy % 1
            row = dict(date=date, config=name, shift_config=c["shift_config"], quad_roll=c["quad_roll"] or "",
                       sext_roll=c["sext_roll"] or "", delta=c["delta"], qx=tw.qx, qy=tw.qy, dqx=tw.dqx, dqy=tw.dqy)
            for p, x in (("H", "x"), ("V", "y")):
                res, d = meas[p] - o[p], o[p] - ref[p]
                row |= {f"res_rms_{x}_mm": np.sqrt(np.mean(res**2)), f"res_max_{x}_mm": abs(res).max(),
                        f"model_rms_{x}_bpm_mm": np.sqrt(np.mean(o[p] ** 2)), f"model_rms_{x}_ring_mm": np.sqrt(np.mean(tw[x] ** 2)) * 1e3,
                        f"model_max_{x}_ring_mm": abs(tw[x]).max() * 1e3, f"model_std_{x}_ring_mm": np.std(tw[x]) * 1e3, f"roll_orbit_change_rms_{x}_mm": np.sqrt(np.mean(d**2))}
                orbits.append(target[p][["plane", "channel_name", "s_m", "mean_mm"]].assign(config=name, model_mm=o[p]))
            row |= dict(cminus_xsuite=tw.c_minus, cminus_f1001=4 * abs(split) * np.abs(tw.f1001).mean(),
                        f1001_mean=np.abs(tw.f1001).mean())
            if args.cta:
                if direction is None:
                    direction = M.tune_difference_direction(line, c["delta"])
                row["cminus_cta"] = M.closest_tune_approach(line, direction, split, c["delta"])[0]
            rows.append(row)
            f1001[name], s = tw.f1001, tw.s
            print(date, {k: (round(v, 5) if isinstance(v, float) else v) for k, v in row.items()
                         if k in ("config", "res_rms_x_mm", "res_rms_y_mm", "cminus_xsuite", "cminus_cta", "qx", "qy")}, flush=True)
        pd.DataFrame(rows).to_csv(M.OUTPUT / date / "analysis.csv", index=False)
        pd.concat(orbits).to_csv(M.OUTPUT / date / "model_orbits.csv", index=False)
        np.savez(M.OUTPUT / date / "f1001.npz", s=s, **f1001)


if __name__ == "__main__":
    main()
