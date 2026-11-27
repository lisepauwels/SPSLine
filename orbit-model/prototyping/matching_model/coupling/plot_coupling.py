"""f1001 along the ring and |C-| of the matched configurations (run compute_coupling.py first)."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.family": "serif", "font.size": 16})
HERE = Path(__file__).resolve().parent
CMAP = {"quads": plt.cm.Blues, "quads_sexts": plt.cm.Oranges, "quads_sexts_newquads": plt.cm.Greens}
LABEL = {"quads": "Quads", "quads_sexts": "Quads + sext.", "quads_sexts_newquads": "New quads + sext."}
DATES = ["20260824", "20260526"]
DATES3 = {"20260526": "26 May", "20260819": "19 Aug", "20260824": "24 Aug"}
CMINUS_MEASURED = 8e-3  # closest tune approach, 19 Aug (slightly above 0.008)


def color(mode, seed, n=5):
    return "k" if mode == "reference" else CMAP[mode](np.linspace(0.45, 0.95, n)[seed - 1])


for date in DATES + ["20260819"]:
    f, df = np.load(HERE / "data" / f"f1001_{date}.npz"), pd.read_csv(HERE / "data" / f"c_minus_{date}.csv")
    fig, axes = plt.subplots(3, 1, figsize=(18, 17), sharex=True)
    for _, r in df.iterrows():
        z = f[r.config]
        lab = "Doglegs only" if r["mode"] == "reference" else f"{LABEL[r['mode']]}, seed {r.seed}"
        for ax, v in zip(axes, (np.abs(z), z.real, z.imag)):
            ax.plot(f["s"], v * 1e2, color=color(r["mode"], r.seed), lw=1.3, label=lab if ax is axes[0] else None)
    for ax, l in zip(axes, (r"$|f_{1001}|$", r"Re $f_{1001}$", r"Im $f_{1001}$")):
        ax.set_ylabel(l + r" [$10^{-2}$]")
        ax.grid(alpha=0.3)
    axes[0].set_ylim(bottom=0)
    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=4, frameon=False)
    axes[-1].set_xlabel("s [m]")
    axes[-1].set_xlim(0, f["s"][-1])
    fig.tight_layout()
    fig.savefig(HERE / f"f1001_vs_s_{date}.png", dpi=130)
    plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(18, 8), sharey=True)
MK = {"cminus_cta": ("o", "Closest tune approach"), "cminus_xsuite": ("x", "xsuite c_minus"), "cminus_f1001": ("+", r"$4\Delta\,\langle|f_{1001}|\rangle$")}
for ax, date in zip(axes, DATES):
    df = pd.read_csv(HERE / "data" / f"c_minus_{date}.csv")
    for i, r in df.iterrows():
        for k, (mk, _) in MK.items():
            c = color(r["mode"], r.seed)
            ax.plot(i, r[k] * 1e3, mk, color=c if mk == "o" else "k", ms=13 if mk == "o" else 8, mew=1.3)
    ax.set_xticks(range(len(df)), ["ref"] + [str(s) for s in df.seed[1:]])
    for a, l in ((3, "Quads"), (8, "Quads + sext."), (13, "New quads\n+ sext.")):
        ax.text(a, -0.11, l, ha="center", va="top", transform=ax.get_xaxis_transform())
    ax.text(0.08, 0.98, date, transform=ax.transAxes, va="top")
    for x in (0.5, 5.5, 10.5):
        ax.axvline(x, color="k", lw=0.6, alpha=0.4)
    ax.grid(alpha=0.3, axis="y")
    ax.set_ylim(-0.2, 10.2)
axes[0].set_ylabel(r"$|C^-|$ [$10^{-3}$]")
for ax in axes:
    ax.xaxis.set_label_coords(0.5, -0.06)
h = [plt.Line2D([], [], color="k", marker=mk, ls="", ms=10, label=l, mfc="0.6" if mk == "o" else None) for mk, l in MK.values()]
fig.legend(handles=h, loc="upper center", ncol=3, frameon=False)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(HERE / "c_minus_comparison.png", dpi=130)
plt.close(fig)

# Three dates: |C-| (closest tune approach) per date and against the vertical model orbit
DCOL = {"20260526": "tab:purple", "20260819": "tab:red", "20260824": "tab:green"}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(18, 8), gridspec_kw=dict(width_ratios=(1.2, 1)))
for i, date in enumerate(DATES3):
    df = pd.read_csv(HERE / "data" / f"c_minus_{date}.csv")
    df = df[df["mode"] != "quads_sexts_newquads"]
    for _, r in df.iterrows():
        ref = r["mode"] == "reference"
        dx = {"reference": -0.3, "quads": -0.1, "quads_sexts": 0.12}[r["mode"]] + (0 if ref else 0.03 * (r.seed - 3))
        a1.plot(i + dx, r.cminus_cta * 1e3, "s" if ref else "o", color=color(r["mode"], r.seed), ms=12, mec="k", mew=0.5)
        if not ref:
            a2.plot(r.y_rms_mm, r.cminus_cta * 1e3, "o" if r["mode"] == "quads" else "^", color=DCOL[date], ms=11, mec="k", mew=0.5)
a1.plot(1.38, CMINUS_MEASURED * 1e3, "*", color="k", ms=20)
a1.set_xticks(range(3), DATES3.values())
a1.set_xlim(-0.6, 2.6)
a1.set_ylabel(r"$|C^-|$ [$10^{-3}$]")


def handle(c, m, l):
    return plt.Line2D([], [], color=c, marker=m, ls="", ms=11, mec="k", mew=0.5, label=l)


a1.legend(handles=[handle("k", "s", "Doglegs only"), handle(CMAP["quads"](0.7), "o", "Quads"),
                   handle(CMAP["quads_sexts"](0.7), "o", "Quads + sext."), handle("k", "*", "Measured (19 Aug)")],
          loc="upper right", frameon=False)
a2.set_xlabel("rms vertical model orbit [mm]")
a2.legend(handles=[handle(c, "o", DATES3[d]) for d, c in DCOL.items()]
          + [handle("0.6", "o", "Quads"), handle("0.6", "^", "Quads + sext.")], loc="upper left", frameon=False)
for ax in (a1, a2):
    ax.grid(alpha=0.3)
    ax.set_ylim(0, 10)
fig.tight_layout()
fig.savefig(HERE / "c_minus_3dates.png", dpi=130)
