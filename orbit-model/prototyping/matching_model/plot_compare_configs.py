"""
Compare all configurations of a results directory: orbits and individual element shifts.
Blues: quads only, oranges: quads + sextupoles, greens: quads + sextupoles with
their own quad draw, one shade per seed.
Quads-only cases are drawn larger/thicker underneath (same quad shifts as quads + sext. of that seed).
Squares: quadrupoles, triangles: sextupoles. Shifts are those added on top of the doglegs.

    python plot_compare_configs.py 20260824 [--smin 0 --smax 1152]
"""
import argparse
import json
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import match_orbit as M

a = argparse.ArgumentParser()
a.add_argument("label")
a.add_argument("--smin", type=float, nargs="+", default=[0], help="one or several zoom windows")
a.add_argument("--smax", type=float, nargs="+", default=[None])
args = a.parse_args()
out = M.HERE / "results" / args.label
files = sorted(out.glob("config_*.json"), key=lambda f: (f.name.count("sexts") + f.name.count("newquads"), int(re.search(r"seed(\d+)", f.name)[1])))
CMAP = {"quads": plt.cm.Blues, "quads_sexts": plt.cm.Oranges, "quads_sexts_newquads": plt.cm.Greens}
LABEL = {"quads": "Quads", "quads_sexts": "Quads + sext.", "quads_sexts_newquads": "New quads + sext."}

line = M.load_line()
quads, sexts = M.main_quads(line), M.powered_sexts(line)
tab = line.get_table()
s_of = dict(zip(tab.name, tab.s))


def position(n):  # sliced magnets: first slice of the parent
    if n in s_of:
        return s_of[n]
    hits = [s_of[k] for k in line.element_names
            if getattr(line.element_dict[k], "parent_name", None) == n or k == n + "_entry"]
    return min(hits)


sq, ss = np.array([position(n) for n in quads]), np.array([position(n) for n in sexts])
oq, os_ = np.argsort(sq), np.argsort(ss)
cases = []
for f in files:
    c = M.apply_config(line, f)
    tw = line.twiss4d(delta0=c["settings"]["delta"], only_orbit=True)
    idx = [x for x in files if json.loads(x.read_text())["mode"] == c["mode"]].index(f)
    n = sum(json.loads(x.read_text())["mode"] == c["mode"] for x in files)
    col = CMAP[c["mode"]](np.linspace(0.45, 0.95, n)[idx])
    cases.append(dict(c=c, tw=tw, col=col, bpm=pd.read_csv(out / f.name.replace("config", "orbit").replace("json", "csv"))))

for smin, smax in zip(args.smin, args.smax):
    fig, axes = plt.subplots(4, 1, figsize=(20, 20), sharex=True)
    for j, (p, c) in enumerate((("H", "x"), ("V", "y"))):
        ax, axs = axes[2 * j], axes[2 * j + 1]
        for k in cases:
            mode, sh, col = k["c"]["mode"], k["c"]["added_shifts_um"], k["col"]
            b = k["bpm"][k["bpm"].plane == p]
            ax.plot(k["tw"].s, k["tw"][c] * 1e3, color=col, lw=4 if mode == "quads" else 1.2,
                    label=f"{LABEL[mode]}, seed {k['c']['seed']}" if j == 0 else None)
            sets = [(quads, sq, oq, "s")] + ([(sexts, ss, os_, "^")] if mode != "quads" else [])
            for names, pos, o, mk in sets:
                v = np.array([sh[names[i]][j] for i in o])
                axs.plot(pos[o], v, "-", color=col, alpha=0.25, lw=1)
                axs.plot(pos[o], v, mk, color=col, ms=(5 if smax is None else 8) + (5 if mode == "quads" else 0), mew=0)
        tw0 = cases[0]["tw"]
        m = cases[0]["bpm"]
        m = m[m.plane == p]
        sb = dict(zip(tw0.name, tw0.s))
        ax.plot([sb[e] for e in m.element], m.mean_mm, "x", color="k", ms=8, mew=1.6, zorder=5)
        ax.set_ylabel(f"{c} [mm]")
        axs.set_ylabel(f"element d{c} [$\\mu$m]")
        for q in (ax, axs):
            q.grid(alpha=0.3)
    h, l = axes[0].get_legend_handles_labels()
    h += [Line2D([], [], color="k", marker=mk, ls="") for mk in "xs^"]
    l += ["Measured (BPM)", "Quadrupole", "Sextupole"]
    axes[0].legend(h, l, loc="lower center", bbox_to_anchor=(0.5, 1), ncol=5, frameon=False)
    axes[-1].set_xlabel("s [m]")
    if smax:
        axes[0].set_xlim(smin, smax)
    fig.tight_layout()
    name = out / ("compare_configs.png" if smax is None else f"compare_configs_{smin:.0f}_{smax:.0f}m.png")
    fig.savefig(name, dpi=130)
    print(name)

# per element numbers
D = lambda x, y, nn, j: np.array([x["c"]["added_shifts_um"][n][j] - y["c"]["added_shifts_um"][n][j] for n in nn])
for i in range(len(cases)):
    for k in range(i + 1, len(cases)):
        x, y = cases[i], cases[k]
        t = [f"{x['c']['mode']}{x['c']['seed']} vs {y['c']['mode']}{y['c']['seed']}:"]
        for j, c in enumerate("xy"):
            d = D(x, y, quads, j)
            r = np.corrcoef(*[[q["c"]["added_shifts_um"][n][j] for n in quads] for q in (x, y)])[0, 1]
            t.append(f"quad d{c} diff rms {d.std():.1f} um max {abs(d).max():.1f} corr {r:.2f};")
            if "quads" not in (x["c"]["mode"], y["c"]["mode"]):
                t.append(f"sext diff rms {D(x, y, sexts, j).std():.0f};")
        print(*t)
