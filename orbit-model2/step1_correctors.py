"""
Step 1: the line with the operational orbit correctors.

Reads the corrector functions (per corrector: time [ms], K columns), takes K at injection, makes one knob
per corrector named after its logical name (rdh.10207, ...) and adds it on top of the existing expression
of the real corrector md{plane}.{number}. Then tune and chromaticity are matched (6d) to the standard values (dates.DEFAULT unless given).

    python step1_correctors.py [--correctors baseline_correctors] [--t-inj 1015]

Output: lines/step1_correctors.json, Figures/step1_orbit.png
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import common as C
from dates import DEFAULT

RENAME = {"rdhb.61805": "mdha.61805"}  # no mdhb.61805 in the line


def read_correctors(folder, t_inj):
    """{logical name: K at t_inj}"""
    out = {}
    for plane in "hv":
        df = pd.read_csv(C.HERE / folder / f"baseline_{plane}_correctors.csv", header=None)
        for i in range(0, df.shape[1], 2):
            name = df.iloc[0, i].replace("logical.", "").replace("/K", "").lower()
            t = df.iloc[2:, i].astype(float).values
            k = df.iloc[2:, i + 1].astype(float).values
            out[name] = float(np.interp(t_inj, t, k))
    return out


def install_correctors(line, corr):
    env = line.env
    for name, k in corr.items():
        el = RENAME.get(name, name.replace("rd", "md", 1))
        env[name] = k
        if name.startswith("rdh"):
            line.ref[el].knl[0] += -env.ref[name]
        else:
            line.ref[el].ksl[0] += env.ref[name]


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--line", default="sps_inj_q20.json")
    a.add_argument("--correctors", default="baseline_correctors")
    a.add_argument("--t-inj", type=float, default=1015.0, help="injection time in the cycle [ms]")
    a.add_argument("--qx", type=float, default=DEFAULT["qx"])
    a.add_argument("--qy", type=float, default=DEFAULT["qy"])
    a.add_argument("--xix", type=float, default=DEFAULT["xix"])
    a.add_argument("--xiy", type=float, default=DEFAULT["xiy"])
    args = a.parse_args()

    line = C.load_line(C.HERE / args.line)
    corr = read_correctors(args.correctors, args.t_inj)
    install_correctors(line, corr)
    print(f"{len(corr)} correctors, {sum(v != 0 for v in corr.values())} non-zero at t = {args.t_inj:g} ms")

    line.env["qph_setvalue"], line.env["qpv_setvalue"] = args.xix, args.xiy
    C.match_optics(line, args.qx, args.qy, args.xix, args.xiy, method="6d")
    tw = line.twiss(method="6d")
    print(f"Q {tw.qx:.4f} {tw.qy:.4f}, dQ {tw.dqx:.3f} {tw.dqy:.3f}, "
          f"orbit rms x {tw.x.std()*1e3:.2f} mm, y {tw.y.std()*1e3:.2f} mm")

    C.LINES.mkdir(exist_ok=True)
    line.to_json(C.LINES / "step1_correctors.json")

    # figure: closed orbit from the correctors, kicks below
    plt.rcParams.update({"font.family": "serif", "font.size": 15})
    s_el = dict(zip(line.get_table().name, line.get_table().s))
    fig, axes = plt.subplots(4, 1, figsize=(20, 14), sharex=True, height_ratios=[3, 1, 3, 1])
    for j, (c, p) in enumerate((("x", "h"), ("y", "v"))):
        ax, axk = axes[2 * j], axes[2 * j + 1]
        ax.plot(tw.s, tw[c] * 1e3, color="tab:blue", lw=1.5)
        ax.set_ylabel(f"{c} [mm]")
        names = [n for n in corr if n.startswith(f"rd{p}")]
        s = [s_el[RENAME.get(n, n.replace("rd", "md", 1))] for n in names]
        k = np.array([corr[n] for n in names]) * 1e6
        axk.vlines(s, 0, k, color="tab:orange", lw=2)
        axk.plot(s, k, "o", color="tab:orange", ms=4)
        axk.set_ylabel(f"Kick {c}\n[$\\mu$rad]", fontsize=13)
        for x in (ax, axk):
            x.grid(alpha=0.3)
    axes[0].set_title(f"Closed orbit from the orbit correctors ({args.correctors}, t = {args.t_inj:g} ms), "
                      f"Q = {tw.qx:.2f} / {tw.qy:.2f}", fontsize=15)
    axes[-1].set_xlabel("s [m]")
    axes[-1].set_xlim(0, tw.s[-1])
    fig.tight_layout()
    C.FIGURES.mkdir(exist_ok=True)
    fig.savefig(C.FIGURES / "step1_orbit.png", dpi=120)


if __name__ == "__main__":
    main()
