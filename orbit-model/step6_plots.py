"""
Step 6: overview plots (run steps 1-5 first). Colours: one per shift configuration, the same in every
plot (q1 = quads only, blue; q1_s<S> = quads + sextupoles, oranges/reds).

output/plots/
    c_minus_3dates.png       left: |C-| per date (doglegs only, quads, quads + sext., without / with quad
                             rolls, measured); right: |C-| against the rms vertical model orbit
    c_minus_3dates_all_rolls.png  same, with every roll combination (none, quad, sext., quad + sext.)
    shifts_comparison.png    added shifts along the ring, all dates (quads per date, sextupoles per seed)
    f1001_comparison.png     |f1001| along the ring, one row per date (no roll and quad rolls)
    rolls.png                quad rolls (per shift configuration) and sextupole rolls along the ring
output/<date>/plots/
    orbit_and_shifts.png     model orbit (every element) vs measured, and the added shift of every magnet
    orbit_residual.png       measured vs model at the BPMs, and the residual
    f1001.png                |f1001|, Re, Im along the ring (no roll and quad rolls)
Sextupole rolls are left out of the f1001 plots: they change f1001 by < 1e-5 (see c_minus_comparison).

    python step6_plots.py [--dates ...]
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import model as M
from dates import BASELINE, DATES

plt.rcParams.update({"font.family": "serif", "font.size": 15})
ROLL_LS = {"": "-", "qr1": "--", "qr2": ":", "qr3": "-."}
DATE_COLORS = ["tab:purple", "tab:red", "tab:green", "tab:brown", "tab:pink", "tab:gray"]


def shift_colors(names):
    """q<Q>: blues, q<Q>_s<S>: oranges"""
    q = [n for n in names if "_s" not in n]
    s = [n for n in names if "_s" in n]
    out = {n: plt.cm.Blues(v) for n, v in zip(q, np.linspace(0.75, 0.95, max(len(q), 1)))}
    out |= {n: plt.cm.Oranges(v) for n, v in zip(s, np.linspace(0.45, 0.9, max(len(s), 1)))}
    return out


def roll_tag(r):
    return "+".join(x for x in (r.quad_roll, r.sext_roll) if x) or "no roll"


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--dates", nargs="+", default=list(DATES))
    args = a.parse_args()
    dates = args.dates
    dfs = {d: pd.read_csv(M.OUTPUT / d / "analysis.csv").fillna({"quad_roll": "", "sext_roll": ""}) for d in dates}
    snames = list(dict.fromkeys(pd.concat(dfs.values()).shift_config))
    col = shift_colors(snames)
    plots = M.OUTPUT / "plots"
    plots.mkdir(parents=True, exist_ok=True)
    line = M.load_line()
    quads, sexts = M.main_quads(line), M.powered_sexts(line)
    spos = M.element_positions(line, quads + sexts)
    sq, ss = np.array([spos[n] for n in quads]), np.array([spos[n] for n in sexts])
    oq, os_ = np.argsort(sq), np.argsort(ss)

    # ------------------------------------------------------------ |C-|: per date, and against the vertical orbit
    # Layout of prototyping/matching_model/coupling/c_minus_3dates.png. Left: one column of points per case
    # and date; colour = case (blues: quads only, oranges: quads + sext., one shade per sextupole seed),
    # circles without roll, diamonds with quad rolls. Right: the same |C-| against the spread of the
    # vertical model orbit over the ring; colour = date. Sextupole rolls are not shown: they change
    # |C-| by < 1e-5 (they are in analysis.csv).
    dcol = {d: DATE_COLORS[i % len(DATE_COLORS)] for i, d in enumerate(dates)}
    ref_cminus = {}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(20, 8.5), gridspec_kw=dict(width_ratios=(1.3, 1)))
    for i, d in enumerate(dates):
        ln = M.load_line()
        M.Matcher(ln, M.load_target(ln, d), {k: DATES[d][k] for k in ("qx", "qy", "xix", "xiy")})
        ref_cminus[d] = ln.twiss4d().c_minus
        a1.plot(i - 0.36, ref_cminus[d] * 1e3, "s", color="k", ms=12, mec="k", mew=0.5)
        df = dfs[d][dfs[d].sext_roll == ""]
        for _, r in df.iterrows():
            quad_only = "_s" not in r.shift_config
            rolled = r.quad_roll != ""
            k = int(r.quad_roll[2:]) if rolled else 0
            j = snames.index(r.shift_config) - (0 if quad_only else 1)
            x0 = {(True, False): -0.24, (False, False): -0.1, (True, True): 0.07, (False, True): 0.27}[(quad_only, rolled)]
            dx = 0.04 * (k - 2) if quad_only else 0.05 * (j - 1) + (0.015 * (k - 2) if rolled else 0)
            a1.plot(i + x0 + dx, r.cminus_xsuite * 1e3, "D" if rolled else "o", color=col[r.shift_config],
                    ms=10 if rolled else 12, mec="k", mew=0.5)
            a2.plot(r.model_std_y_ring_mm, r.cminus_xsuite * 1e3, "o" if quad_only else "^", color=dcol[d], ms=11,
                    mec="k", mew=0.6, mfc="white" if rolled else dcol[d])
        if DATES[d]["cminus"]:
            v, e = DATES[d]["cminus"]
            a1.errorbar(i + 0.43, v * 1e3, e * 1e3, fmt="*", color="k", ms=18, capsize=4)
    a1.set_xticks(range(len(dates)), [DATES[d]["label"] for d in dates])
    a1.set_xlim(-0.55, len(dates) - 0.45)
    a1.set_ylabel(r"$|C^-|$ [$10^{-3}$]")

    def handle(c, m, lab, mfc=None):
        return plt.Line2D([], [], color=c, marker=m, ls="", ms=11, mec="k", mew=0.5, mfc=mfc or c, label=lab)

    a1.legend(handles=[handle("k", "s", "Doglegs only"), handle(col[snames[0]], "o", "Quads"),
                       handle(col[snames[-1]], "o", "Quads + sext. (one shade per seed)"),
                       handle("0.6", "o", "No roll"), handle("0.6", "D", "With quad rolls (qr1-3)"),
                       handle("k", "*", f"Measured ({DATES[BASELINE]['label']})")], loc="upper right", frameon=False, fontsize=13)
    a2.set_xlabel("rms vertical model orbit [mm]")
    a2.legend(handles=[handle(c, "o", DATES[d]["label"]) for d, c in dcol.items()]
              + [handle("0.6", "o", "Quads"), handle("0.6", "^", "Quads + sext."),
                 handle("0.6", "o", "Filled: no roll"), handle("0.6", "o", "Open: quad rolls", mfc="white")],
              loc="upper left", frameon=False, fontsize=13)
    for ax in (a1, a2):
        ax.grid(alpha=0.3)
        ax.set_ylim(0, 10.5)
    fig.tight_layout()
    fig.savefig(plots / "c_minus_3dates.png", dpi=130)
    plt.close(fig)
    # ------------------------------------------------------------ same, with every roll combination
    # Left: per date four groups (no roll, quad rolls, sext. rolls, quad + sext. rolls), colours as above.
    # Right: colour = date, marker = roll combination, filled = quads + sext., open = quads only.
    RMK = {"none": ("o", "No roll"), "quad": ("D", "Quad rolls"), "sext": ("v", "Sext. rolls"), "both": ("P", "Quad + sext. rolls")}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(22, 8.5), gridspec_kw=dict(width_ratios=(1.5, 1)))
    for i, d in enumerate(dates):
        a1.plot(i - 0.42, ref_cminus[d] * 1e3, "s", color="k", ms=11, mec="k", mew=0.5)
        for _, r in dfs[d].iterrows():
            kind = {(False, False): "none", (True, False): "quad", (False, True): "sext", (True, True): "both"}[
                (r.quad_roll != "", r.sext_roll != "")]
            quad_only = "_s" not in r.shift_config
            k = int((r.quad_roll or r.sext_roll or "qr2")[2:])
            g = list(RMK).index(kind)
            x = i - 0.32 + 0.2 * g + (-0.06 if quad_only else 0.035 * (snames.index(r.shift_config) - 2)) + 0.009 * (k - 2)
            a1.plot(x, r.cminus_xsuite * 1e3, RMK[kind][0], color=col[r.shift_config], ms=9, mec="k", mew=0.4)
            a2.plot(r.model_std_y_ring_mm, r.cminus_xsuite * 1e3, RMK[kind][0], color=dcol[d], ms=10, mec="k",
                    mew=0.5, mfc="white" if quad_only else dcol[d], alpha=0.85)
        if DATES[d]["cminus"]:
            v, e = DATES[d]["cminus"]
            a1.errorbar(i + 0.46, v * 1e3, e * 1e3, fmt="*", color="k", ms=18, capsize=4)
        for g in range(1, 4):
            a1.axvline(i - 0.42 + 0.2 * g, color="k", lw=0.4, alpha=0.3)
    a1.set_xticks(range(len(dates)), [DATES[d]["label"] for d in dates])
    a1.set_xlim(-0.55, len(dates) - 0.4)
    a1.set_ylabel(r"$|C^-|$ [$10^{-3}$]")
    a1.legend(handles=[handle("k", "s", "Doglegs only"), handle(col[snames[0]], "o", "Quads"),
                       handle(col[snames[-1]], "o", "Quads + sext. (one shade per seed)")]
              + [handle("0.6", m, l) for m, l in RMK.values()] + [handle("k", "*", f"Measured ({DATES[BASELINE]['label']})")],
              loc="upper right", frameon=False, fontsize=12, ncol=2)
    a2.set_xlabel("rms vertical model orbit [mm]")
    a2.legend(handles=[handle(c, "o", DATES[d]["label"]) for d, c in dcol.items()]
              + [handle("0.6", m, l) for m, l in RMK.values()]
              + [handle("0.6", "o", "Filled: quads + sext."), handle("0.6", "o", "Open: quads only", mfc="white")],
              loc="upper left", frameon=False, fontsize=12, ncol=2)
    for ax in (a1, a2):
        ax.grid(alpha=0.3)
        ax.set_ylim(0, 11.5)
    fig.tight_layout()
    fig.savefig(plots / "c_minus_3dates_all_rolls.png", dpi=130)
    plt.close(fig)
    for old in ("c_minus_comparison.png", "orbit_rms_comparison.png"):
        (plots / old).unlink(missing_ok=True)

    # ------------------------------------------------------------ shifts, all dates
    scs = {d: M.read_json(M.OUTPUT / d / "shift_configs.json") for d in dates}
    fig, axes = plt.subplots(4, 1, figsize=(20, 17), sharex=True)
    for j, c in enumerate("xy"):
        axq, axs = axes[2 * j], axes[2 * j + 1]
        for i, d in enumerate(dates):
            add = scs[d][snames[0]]["added_shifts_um"]
            v = np.array([add[quads[k]][j] for k in oq])
            axq.plot(sq[oq], v, "-s", color=DATE_COLORS[i % len(DATE_COLORS)], ms=5, lw=0.6, alpha=0.8, label=DATES[d]["label"])
        for sname in snames[1:]:
            add = scs[dates[0]][sname]["added_shifts_um"]
            v = np.array([add[sexts[k]][j] for k in os_])
            axs.plot(ss[os_], v, "-^", color=col[sname], ms=6, lw=0.6, alpha=0.85, label=sname)
        axq.set_ylabel(f"Quad shift {c} [$\\mu$m]")
        axs.set_ylabel(f"Sext. shift {c} [$\\mu$m]")
        for ax in (axq, axs):
            ax.grid(alpha=0.3)
    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=len(dates), frameon=False,
                   title=f"Fitted quad shifts ({snames[0]}; the q1_s<S> ones differ by < 5 $\\mu$m)")
    axes[1].legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=len(snames), frameon=False,
                   title="Random sextupole shifts (the same on every date)")
    axes[-1].set_xlabel("s [m]")
    axes[-1].set_xlim(0, 6911.5)
    fig.tight_layout()
    fig.savefig(plots / "shifts_comparison.png", dpi=120)
    plt.close(fig)

    # ------------------------------------------------------------ f1001 all dates
    fig, axes = plt.subplots(len(dates), 1, figsize=(18, 4 * len(dates)), sharex=True, squeeze=False)
    for ax, d in zip(axes[:, 0], dates):
        f, df = np.load(M.OUTPUT / d / "f1001.npz"), dfs[d]
        for _, r in df[df.sext_roll == ""].iterrows():
            ax.plot(f["s"], np.abs(f[r.config]) * 1e2, ROLL_LS[r.quad_roll], color=col[r.shift_config], lw=1.4,
                    label=f"{r.shift_config}, {r.quad_roll or 'no roll'}" if d == dates[0] else None)
        ax.text(0.01, 0.95, DATES[d]["label"], transform=ax.transAxes, va="top")
        ax.set_ylabel(r"$|f_{1001}|$ [$10^{-2}$]")
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.3)
    fig.legend(loc="upper center", ncol=len(snames), frameon=False, fontsize=11)
    axes[-1, 0].set_xlabel("s [m]")
    axes[-1, 0].set_xlim(0, 6911.5)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(plots / "f1001_comparison.png", dpi=120)
    plt.close(fig)

    # ------------------------------------------------------------ rolls
    qr, sr = M.read_json(M.OUTPUT / "rolls" / "quad_rolls.json"), M.read_json(M.OUTPUT / "rolls" / "sext_rolls.json")
    fig, axes = plt.subplots(len(qr) + 1, 1, figsize=(18, 3.2 * (len(qr) + 1)), sharex=True)
    for ax, (sname, sets) in zip(axes, qr.items()):
        for k, (q, r) in enumerate(sets.items()):
            ax.plot([spos[n] for n in r["rolls"]], np.array(list(r["rolls"].values())) * 1e6, "s", ms=5,
                    color=plt.cm.viridis(0.1 + 0.4 * k),
                    label=f"{q}: {r['rms_urad']:.0f} $\\mu$rad rms, {r['angle_deg']:.0f}$^\\circ$ from $C_0$")
        ax.text(0.01, 0.95, f"Quad rolls, {sname}", transform=ax.transAxes, va="top")
        ax.legend(loc="upper right", ncol=len(sets), frameon=False, fontsize=11)
    for k, (l, r) in enumerate(sr.items()):
        axes[-1].plot([spos[n] for n in r["rolls"]], np.array(list(r["rolls"].values())) * 1e6, "^", ms=6,
                      color=plt.cm.plasma(0.1 + 0.35 * k), label=f"{l}: {r['rms_urad']:.0f} $\\mu$rad rms")
    axes[-1].text(0.01, 0.95, "Sextupole rolls (all shift configurations, all dates)", transform=axes[-1].transAxes, va="top")
    axes[-1].legend(loc="upper right", ncol=len(sr), frameon=False, fontsize=11)
    for ax in axes:
        ax.set_ylabel(r"Roll [$\mu$rad]")
        ax.grid(alpha=0.3)
    axes[-1].set_xlabel("s [m]")
    axes[-1].set_xlim(0, 6911.5)
    fig.tight_layout()
    fig.savefig(plots / "rolls.png", dpi=130)
    plt.close(fig)

    for d in dates:
        dp = M.OUTPUT / d / "plots"
        dp.mkdir(exist_ok=True)
        for old in ("shifts.png", "f1001_comparison.png", "orbit_comparison.png"):
            (dp / old).unlink(missing_ok=True)
        df, sc = dfs[d], scs[d]
        target = M.load_target(line, d)

        # -------------------------------------------------------- orbit + shifts (prototyping layout)
        fig, axes = plt.subplots(4, 1, figsize=(20, 20), sharex=True)
        for sname in snames:
            M.apply_config(line, sc[sname])
            tw = line.twiss4d(delta0=sc[sname]["delta"], only_orbit=True)
            quad_only = "_s" not in sname
            for j, (p, c) in enumerate((("H", "x"), ("V", "y"))):
                ax, axs = axes[2 * j], axes[2 * j + 1]
                ax.plot(tw.s, tw[c] * 1e3, color=col[sname], lw=4 if quad_only else 1.2, label=sname if j == 0 else None)
                add = sc[sname]["added_shifts_um"]
                sets = [(quads, sq, oq, "s")] + ([] if quad_only else [(sexts, ss, os_, "^")])
                for names, pos, o, mk in sets:
                    v = np.array([add[names[i]][j] for i in o])
                    axs.plot(pos[o], v, "-", color=col[sname], alpha=0.25, lw=1)
                    axs.plot(pos[o], v, mk, color=col[sname], ms=10 if quad_only else 5, mew=0)
        for j, (p, c) in enumerate((("H", "x"), ("V", "y"))):
            axes[2 * j].plot(target[p].s_m, target[p].mean_mm, "x", color="k", ms=8, mew=1.6, zorder=5,
                             label="Measured (BPM)" if j == 0 else None)
            axes[2 * j].set_ylabel(f"{c} [mm]")
            axes[2 * j + 1].set_ylabel(f"Added shift {c} [$\\mu$m]")
        for ax in axes:
            ax.grid(alpha=0.3)
        h, l = axes[0].get_legend_handles_labels()
        h += [plt.Line2D([], [], color="k", marker=mk, ls="") for mk in "s^"]
        l += ["Quadrupole", "Sextupole"]
        axes[0].legend(h, l, loc="lower center", bbox_to_anchor=(0.5, 1), ncol=len(h), frameon=False)
        axes[-1].set_xlabel("s [m]")
        axes[-1].set_xlim(0, 6911.5)
        fig.tight_layout()
        fig.savefig(dp / "orbit_and_shifts.png", dpi=120)
        plt.close(fig)

        # -------------------------------------------------------- residual at the BPMs
        fit = pd.read_csv(M.OUTPUT / d / "orbit_fit.csv")
        summ = pd.read_csv(M.OUTPUT / d / "orbit_summary.csv").set_index("shift_config")
        fig, axes = plt.subplots(4, 1, figsize=(18, 14), sharex=True, height_ratios=[3, 1, 3, 1])
        for i, (p, c) in enumerate((("H", "x"), ("V", "y"))):
            ax, axr = axes[2 * i], axes[2 * i + 1]
            for sname in snames:
                f = fit[(fit.shift_config == sname) & (fit.plane == p)]
                r = summ.loc[sname]
                ax.plot(f.s_m, f.model_mm, "o", color=col[sname], ms=4,
                        label=f"{sname}: residual rms {r.res_rms_x_mm:.2f} (x) / {r.res_rms_y_mm:.2f} (y) mm, " + r"$\delta$" + f" = {r.delta:.1e}")
                axr.plot(f.s_m, f.residual_mm, ".", color=col[sname])
            ax.plot(f.s_m, f.mean_mm, "x", color="k", ms=8, mew=1.5, label="Measured", zorder=5)
            ax.set_ylabel(f"{c} at the BPMs [mm]")
            axr.axhline(0, color="k", lw=0.6)
            axr.set_ylabel(f"Meas. $-$ model\n{c} [mm]", fontsize=12)
            for x in (ax, axr):
                x.grid(alpha=0.3)
        axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=12)
        axes[-1].set_xlabel("s [m]")
        axes[-1].set_xlim(0, 6911.5)
        fig.tight_layout()
        fig.savefig(dp / "orbit_residual.png", dpi=120)
        plt.close(fig)

        # -------------------------------------------------------- f1001 (prototyping layout)
        f = np.load(M.OUTPUT / d / "f1001.npz")
        fig, axes = plt.subplots(3, 1, figsize=(18, 15), sharex=True)
        for _, r in df[df.sext_roll == ""].iterrows():
            z = f[r.config]
            for ax, v in zip(axes, (np.abs(z), z.real, z.imag)):
                ax.plot(f["s"], v * 1e2, ROLL_LS[r.quad_roll], color=col[r.shift_config], lw=1.3,
                        label=f"{r.shift_config}, {r.quad_roll or 'no roll'}" if ax is axes[0] else None)
        for ax, lab in zip(axes, (r"$|f_{1001}|$", r"Re $f_{1001}$", r"Im $f_{1001}$")):
            ax.set_ylabel(lab + r" [$10^{-2}$]")
            ax.grid(alpha=0.3)
        axes[0].set_ylim(bottom=0)
        axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=len(snames), frameon=False, fontsize=11)
        axes[-1].set_xlabel("s [m]")
        axes[-1].set_xlim(0, f["s"][-1])
        fig.tight_layout()
        fig.savefig(dp / "f1001.png", dpi=120)
        plt.close(fig)
        print(d, "plots done", flush=True)


if __name__ == "__main__":
    main()
