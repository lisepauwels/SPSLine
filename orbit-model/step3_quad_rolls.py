"""
Step 3: quad rolls (rot_s_rad of the main quads) that bring |C-| of the baseline date (dates.BASELINE)
to its measured value. The same rolls are then applied, unchanged, to the other dates (step 4): the
hypothesis is that a roll belongs to the magnet, and that the coupling differences between dates come
from the orbit (feed-down in the shifted sextupoles and quads).

Linear coupling is one complex number, C- = C0 + lam * c_r: C0 from the shifts (orbit), c_r from the
roll pattern r per unit rms. |C-|^2 is therefore a parabola in lam, fixed by three twiss (lam = 0, 1, 2
x --probe-rms). From it, per pattern: the roll rms needed to reach the measured |C-|, and the angle
between c_r and C0.
  - pattern along C0 (angle ~ 0): smallest rolls, but every such pattern adds the same thing, and gives
    the same |C-| on the other dates;
  - pattern across or against C0: larger rolls, and a different complex C- once the orbit changes, i.e.
    different predictions for the other dates and more local variation.
Per shift configuration of the baseline date, no sextupole roll:
  1. --n-candidates Gaussian patterns (rng [quad_seed, sext_seed or 0, 100 + r]), needed rms estimated;
  2. kept: --pick spread (default: from the least to the most extreme, i.e. the smallest rolls, the middle
     and the largest rolls below --max-rms), largest (the --n-keep most extreme), or smallest (along C0);
  3. each kept pattern scaled so that tw.c_minus = its own target, drawn uniformly inside the measured
     band (value +- error of dates.py; seed [quad_seed, sext_seed, 999, k]): the measurement itself
     varies within it, so the roll sets should too. --exact: all at the measured value.
Rolls belong to a shift configuration (they are chosen relative to its C0), so q1_s4 of every date gets
the rolls fitted on q1_s4 of the baseline.

    python step3_quad_rolls.py [--n-candidates 60] [--n-keep 3] [--pick spread] [--max-rms 300]

Output: output/rolls/quad_rolls.json  {shift_config: {qr<k>: {roll_seed, rms_urad, max_urad, angle_deg, rolls}}},
        output/rolls/quad_rolls_summary.csv, output/rolls/quad_roll_candidates.csv
"""
import argparse

import numpy as np
import pandas as pd
from scipy.optimize import brentq

import model as M
from dates import BASELINE, DATES


def needed_rms(c0, c1, c2, probe, target):
    """|C|^2 = a + b lam + c lam^2 through (0, c0), (probe, c1), (2 probe, c2). Returns lam [rad] reaching
    target (smallest positive root, nan if none), and the angle between C0 and the roll contribution."""
    a = c0**2
    c = (c2**2 - 2 * c1**2 + a) / (2 * probe**2)
    b = (c1**2 - a) / probe - c * probe
    angle = np.degrees(np.arccos(np.clip(b / (2 * np.sqrt(a * c)), -1, 1))) if c > 0 else np.nan
    roots = np.roots([c, b, a - target**2])
    roots = roots[np.isreal(roots) & (roots.real > 0)].real
    return (roots.min() if len(roots) else np.nan), angle


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--n-candidates", type=int, default=60)
    a.add_argument("--n-keep", type=int, default=3)
    a.add_argument("--pick", choices=["spread", "largest", "smallest"], default="spread")
    a.add_argument("--probe-rms", type=float, default=100, help="roll rms [urad] of the probe twiss")
    a.add_argument("--max-rms", type=float, default=300, help="largest roll rms accepted [urad]")
    a.add_argument("--exact", action="store_true", help="every roll set to the measured value exactly")
    args = a.parse_args()
    target, err = DATES[BASELINE]["cminus"]
    probe = args.probe_rms * 1e-6

    line = M.load_line()
    quads = M.main_quads(line)
    shift_configs = M.read_json(M.OUTPUT / BASELINE / "shift_configs.json")
    out, rows, cand_rows = {}, [], []
    for name, c in shift_configs.items():
        M.apply_config(line, c, reset_rolls=quads)
        delta = c["delta"]
        c0 = line.twiss4d(delta0=delta).c_minus

        def pattern(r):
            t = np.random.default_rng([c["quad_seed"], c["sext_seed"] or 0, 100 + r]).normal(size=len(quads))
            return t / np.sqrt(np.mean(t**2))  # unit rms: the scale is the rms in rad

        def cminus(theta):
            M.set_rolls(line, dict(zip(quads, theta)))
            return line.twiss4d(delta0=delta).c_minus

        cands = []
        for r in range(1, args.n_candidates + 1):
            th = pattern(r)
            lam, ang = needed_rms(c0, cminus(probe * th), cminus(2 * probe * th), probe, target)
            cands.append(dict(shift_config=name, roll_seed=r, needed_rms_urad=lam * 1e6, angle_deg=ang))
            cands[-1]["probe"] = (c0, cminus(probe * th), cminus(2 * probe * th))
        cand = pd.DataFrame(cands)
        cand_rows.append(cand)
        ok = cand[cand.needed_rms_urad <= args.max_rms].sort_values("needed_rms_urad")
        if args.pick == "largest":
            kept = ok.tail(args.n_keep)[::-1]
        elif args.pick == "smallest":
            kept = ok.head(args.n_keep)
        else:
            kept = ok.iloc[np.unique(np.linspace(0, len(ok) - 1, args.n_keep).round().astype(int))]
        print(f"{name}: |C-| without rolls {c0:.5f}; {len(ok)}/{len(cand)} candidates below {args.max_rms:g} urad "
              f"(needed rms {ok.needed_rms_urad.min():.0f}-{ok.needed_rms_urad.max():.0f}); kept "
              f"{kept.roll_seed.tolist()} ({kept.needed_rms_urad.round().tolist()} urad, angle {kept.angle_deg.round().tolist()} deg)",
              flush=True)
        out[name] = {}
        for k, (_, kr) in enumerate(kept.iterrows(), 1):
            th = pattern(int(kr.roll_seed))
            # own target inside the measured band (the measurement itself varies within it)
            tk = target if args.exact else np.random.default_rng(
                [c["quad_seed"], c["sext_seed"] or 0, 999, k]).uniform(target - err, target + err)
            est = needed_rms(*kr.probe, probe, tk)[0]
            lo, hi = 0.7 * est, 1.3 * est
            while cminus(lo * th) > tk and lo > 1e-7:
                lo *= 0.7
            while cminus(hi * th) < tk:
                hi *= 1.3
            lam = brentq(lambda x: cminus(x * th) - tk, lo, hi, xtol=1e-10)
            rolls = lam * th
            out[name][f"qr{k}"] = dict(roll_seed=int(kr.roll_seed), target=float(tk), rms_urad=lam * 1e6, max_urad=abs(rolls).max() * 1e6,
                                       angle_deg=float(kr.angle_deg), rolls={n: float(x) for n, x in zip(quads, rolls)})
            rows.append(dict(shift_config=name, quad_roll=f"qr{k}", roll_seed=int(kr.roll_seed), target=tk, rms_urad=lam * 1e6,
                             max_urad=abs(rolls).max() * 1e6, angle_deg=kr.angle_deg, cminus_without=c0,
                             cminus_with=cminus(rolls)))
            print("  ", {k: (round(v, 5) if isinstance(v, float) else v) for k, v in rows[-1].items()}, flush=True)
    M.set_rolls(line, dict.fromkeys(quads, 0.0))
    M.write_json(M.OUTPUT / "rolls" / "quad_rolls.json", out)
    pd.DataFrame(rows).to_csv(M.OUTPUT / "rolls" / "quad_rolls_summary.csv", index=False)
    pd.concat(cand_rows).drop(columns="probe").to_csv(M.OUTPUT / "rolls" / "quad_roll_candidates.csv", index=False)


if __name__ == "__main__":
    main()
