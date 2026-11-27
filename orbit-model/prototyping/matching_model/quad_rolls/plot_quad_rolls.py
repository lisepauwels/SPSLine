"""Plots of the quad roll configurations (run find_quad_rolls.py first)."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.family": "serif", "font.size": 16})
HERE = Path(__file__).resolve().parent
TARGET, ERR = 8e-3, 0.32e-3
df = pd.read_csv(HERE / "summary.csv")
f = np.load(HERE / "data" / "f1001_rolls.npz")
base = np.load(HERE.parent / "coupling" / "data" / "f1001_20260819.npz")
seeds = sorted(df.seed.unique())
cmap = plt.cm.tab10

# |C-| before and after the rolls, per configuration
fig, (a1, a2) = plt.subplots(1, 2, figsize=(18, 7))
a1.axhspan((TARGET - ERR) * 1e3, (TARGET + ERR) * 1e3, color="0.85", label="Measured, 19 Aug")
for i, s in enumerate(seeds):
    d = df[df.seed == s]
    a1.plot(i, d.cminus_base.iloc[0] * 1e3, "s", color=cmap(i), ms=12, mec="k", mew=0.5)
    for j, (_, r) in enumerate(d.iterrows()):
        a1.plot(i + 0.15 * (j - 1) + 0.0, r.cminus_cta * 1e3, "o^D"[j % 3], color=cmap(i), ms=11, mec="k", mew=0.5)
        a2.plot(r.roll_rms_urad, r.cminus_cta * 1e3, "o^D"[j % 3], color=cmap(i), ms=11, mec="k", mew=0.5)
a1.set_xticks(range(len(seeds)), [f"seed {s}" for s in seeds])
a1.set_ylabel(r"$|C^-|$ [$10^{-3}$]")
a1.set_ylim(0, 10)
h = [plt.Line2D([], [], color="0.5", marker=m, ls="", ms=11, mec="k", mew=0.5, label=l)
     for m, l in (("s", "No roll"), ("o", "Roll 1"), ("^", "Roll 2"), ("D", "Roll 3"))]
a1.legend(handles=h + [plt.Rectangle((0, 0), 1, 1, color="0.85", label="Measured, 19 Aug")], loc="lower left", frameon=False, ncol=2)
a2.set_xlabel(r"rms quad roll [$\mu$rad]")
a2.set_ylim(7, 9)
for ax in (a1, a2):
    ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(HERE / "c_minus_rolls.png", dpi=130)
plt.close(fig)

# |f1001| along the ring, one panel per quads+sext configuration
fig, axes = plt.subplots(len(seeds), 1, figsize=(18, 3.2 * len(seeds)), sharex=True, sharey=True)
for ax, s in zip(axes, seeds):
    ax.plot(base["s"], np.abs(base[f"quads_sexts_seed{s}"]) * 1e2, color="k", lw=1.3, label="No roll")
    for j, (_, r) in enumerate(df[df.seed == s].iterrows()):
        ax.plot(f["s"], np.abs(f[r.config]) * 1e2, color=plt.cm.viridis(0.15 + 0.35 * j), lw=1.3, label=f"Roll {j + 1}")
    ax.text(0.01, 0.9, f"Quads + sext., seed {s}", transform=ax.transAxes, va="top")
    ax.set_ylabel(r"$|f_{1001}|$ [$10^{-2}$]")
    ax.grid(alpha=0.3)
axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=4, frameon=False)
axes[0].set_ylim(bottom=0)
axes[-1].set_xlabel("s [m]")
axes[-1].set_xlim(0, f["s"][-1])
fig.tight_layout()
fig.savefig(HERE / "f1001_vs_s_rolls.png", dpi=130)
plt.close(fig)

# roll per quad
cfg = json.loads((HERE / "configs_20260819_rolls.json").read_text())
fig, ax = plt.subplots(figsize=(18, 6))
for k, c in cfg.items():
    i = seeds.index(c["seed"])
    ax.plot(np.array(list(c["rolls"].values())) * 1e6, "o", color=cmap(i), ms=5, alpha=0.7)
ax.set_xlabel("Main quad index (ring order)")
ax.set_ylabel(r"Roll [$\mu$rad]")
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(HERE / "rolls_per_quad.png", dpi=130)
