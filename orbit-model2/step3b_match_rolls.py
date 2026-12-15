"""
Step 3b: quad roll sets (rot_s_rad of the main quads) that bring |C-| of a step 2 configuration to a target
(default: the measured |C-| of the case in cases.json).

C- = C0 + lam * c_r: C0 from the shifts (orbit), c_r from a roll pattern r per unit rms. |C-|^2 is a
parabola in lam, fixed by three twiss (lam = 0, 1, 2 x --probe-rms). Per pattern this gives the roll rms
needed to reach the target and the angle between c_r and C0.
  1. --n-candidates Gaussian patterns (rng [quad_seed, 100 + r]), needed rms estimated;
  2. kept: --pick spread (least to most extreme below --max-rms), largest, or smallest;
  3. each kept pattern scaled so that tw.c_minus = its own target, drawn uniformly inside target +- error
     (seed [quad_seed, 999, k]); --exact: all at the target.
Rolls are added on top of the rolls already in the line.

    python step3b_match_rolls.py configs/20260819_static_instability/step2_q1.json [--target --error]

Output: configs/<case>/step3b_q<seed>_rolls.json  {qr<k>: {roll_seed, target, rms_urad, max_urad, angle_deg, rolls}}
        configs/<case>/step3b_q<seed>_candidates.csv
Install one with step3a_install_rolls.py.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

import common as C


def needed_rms(c0, c1, c2, probe, target):
    """|C|^2 = a + b lam + c lam^2 through (0, c0), (probe, c1), (2 probe, c2). Returns lam reaching target
    (smallest positive root, nan if none) and the angle between C0 and the roll contribution [deg]."""
    a = c0**2
    c = (c2**2 - 2 * c1**2 + a) / (2 * probe**2)
    b = (c1**2 - a) / probe - c * probe
    angle = np.degrees(np.arccos(np.clip(b / (2 * np.sqrt(a * c)), -1, 1))) if c > 0 else np.nan
    roots = np.roots([c, b, a - target**2])
    roots = roots[np.isreal(roots) & (roots.real > 0)].real
    return (roots.min() if len(roots) else np.nan), angle


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("config", help="step 2 configuration (configs/<case>/step2_q<seed>.json)")
    a.add_argument("--target", type=float, help="|C-| target (default: measured |C-| of the case in cases.json)")
    a.add_argument("--error", type=float, help="|C-| error: band for the individual targets (default: cases.json)")
    a.add_argument("--exact", action="store_true", help="every roll set exactly at --target")
    a.add_argument("--n-candidates", type=int, default=60)
    a.add_argument("--n-keep", type=int, default=3)
    a.add_argument("--pick", choices=["spread", "largest", "smallest"], default="spread")
    a.add_argument("--probe-rms", type=float, default=100, help="roll rms [urad] of the probe twiss")
    a.add_argument("--max-rms", type=float, default=300, help="largest roll rms accepted [urad]")
    args = a.parse_args()

    cfg = C.read_json(args.config)
    meas = C.case(cfg["case"])["cminus"]
    if args.target is None:
        if meas is None:
            raise SystemExit(f"no measured |C-| for {cfg['case']} in cases.json: give --target")
        args.target = meas[0]
    if args.error is None:
        args.error = meas[1] if meas else 0.0
    line = C.load_line(C.HERE / cfg["line"])
    delta, qseed = cfg["delta"], cfg["quad_seed"]
    quads = C.main_quads(line)
    base = np.array([line.element_dict[n].rot_s_rad for n in quads], dtype=float)
    probe = args.probe_rms * 1e-6

    def pattern(r):
        t = np.random.default_rng([qseed, 100 + r]).normal(size=len(quads))
        return t / np.sqrt(np.mean(t**2))  # unit rms: the scale is the rms in rad

    def cminus(theta):
        for n, b, t in zip(quads, base, theta):
            line.element_dict[n].rot_s_rad = b + t
        return line.twiss4d(delta0=delta).c_minus

    c0 = cminus(np.zeros(len(quads)))
    cands = []
    for r in range(1, args.n_candidates + 1):
        th = pattern(r)
        c1, c2 = cminus(probe * th), cminus(2 * probe * th)
        lam, ang = needed_rms(c0, c1, c2, probe, args.target)
        cands.append(dict(roll_seed=r, needed_rms_urad=lam * 1e6, angle_deg=ang, c1=c1, c2=c2))
    cand = pd.DataFrame(cands)
    ok = cand[cand.needed_rms_urad <= args.max_rms].sort_values("needed_rms_urad")
    if args.pick == "largest":
        kept = ok.tail(args.n_keep)[::-1]
    elif args.pick == "smallest":
        kept = ok.head(args.n_keep)
    else:
        kept = ok.iloc[np.unique(np.linspace(0, len(ok) - 1, args.n_keep).round().astype(int))]
    print(f"|C-| without rolls {c0:.5f}; {len(ok)}/{len(cand)} candidates below {args.max_rms:g} urad; kept "
          f"{kept.roll_seed.tolist()} ({kept.needed_rms_urad.round().tolist()} urad, angle {kept.angle_deg.round().tolist()} deg)",
          flush=True)

    out = {}
    for k, (_, kr) in enumerate(kept.iterrows(), 1):
        th = pattern(int(kr.roll_seed))
        tk = args.target if args.exact else np.random.default_rng([qseed, 999, k]).uniform(
            args.target - args.error, args.target + args.error)
        est = needed_rms(c0, kr.c1, kr.c2, probe, tk)[0]
        lo, hi = 0.7 * est, 1.3 * est
        while cminus(lo * th) > tk and lo > 1e-7:
            lo *= 0.7
        while cminus(hi * th) < tk:
            hi *= 1.3
        lam = brentq(lambda x: cminus(x * th) - tk, lo, hi, xtol=1e-10)
        rolls = lam * th
        out[f"qr{k}"] = dict(roll_seed=int(kr.roll_seed), target=float(tk), cminus_without=float(c0),
                             cminus_with=float(cminus(rolls)), rms_urad=lam * 1e6, max_urad=abs(rolls).max() * 1e6,
                             angle_deg=float(kr.angle_deg), rolls={n: float(x) for n, x in zip(quads, rolls)})
        print(f"  qr{k}: seed {int(kr.roll_seed)}, target {tk:.5f}, |C-| {out[f'qr{k}']['cminus_with']:.5f}, "
              f"rms {lam*1e6:.0f} urad, max {abs(rolls).max()*1e6:.0f} urad, angle {kr.angle_deg:.0f} deg", flush=True)

    stem = Path(args.config).stem.replace("step2_", "step3b_")
    out_dir = Path(args.config).parent
    C.write_json(out_dir / f"{stem}_rolls.json", dict(from_config=args.config, settings=vars(args), **out))
    cand.to_csv(out_dir / f"{stem}_candidates.csv", index=False)


if __name__ == "__main__":
    main()
