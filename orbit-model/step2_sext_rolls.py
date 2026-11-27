"""
Step 2: random sextupole rolls (rot_s_rad of the powered sextupoles), independent of the date.

Nothing measured fixes their size yet, so every set has the same rms (--rms, the "global" number) and
a different pattern (the seed, rng [seed, 3]). A rolled sextupole is a skew sextupole (f2001, f0210,
...) and, with the orbit through it, also a small skew quad: it changes |C-| slightly.

    python step2_sext_rolls.py [--rms 300] [--seeds 1 2 3]

Output: output/rolls/sext_rolls.json  {sr<seed>: {seed, rms_urad, rolls: {element: rot_s_rad}}}
"""
import argparse

import numpy as np

import model as M


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--rms", type=float, default=300, help="roll rms [urad]")
    a.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3])
    args = a.parse_args()
    sexts = M.powered_sexts(M.load_line())
    out = {}
    for s in args.seeds:
        theta = np.random.default_rng([s, 3]).normal(size=len(sexts))
        theta *= args.rms * 1e-6 / np.sqrt(np.mean(theta**2))  # exactly the requested rms
        out[f"sr{s}"] = dict(seed=s, rms_urad=args.rms, rolls={n: float(t) for n, t in zip(sexts, theta)})
        print(f"sr{s}: {len(sexts)} sextupoles, rms {args.rms:g} urad, max {abs(theta).max() * 1e6:.0f} urad")
    M.write_json(M.OUTPUT / "rolls" / "sext_rolls.json", out)


if __name__ == "__main__":
    main()
