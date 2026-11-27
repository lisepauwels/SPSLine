"""
Three-date version of ../dpp0_orbit_comparison/compare_orbits.py: dp/p = 0 cycles of 26 May and 24 August,
and the 19 August cycles before the closest-tune-approach scan (instability, losses after ~1.6 s).

Per cycle: mean orbit per BPM over every 1 ms sample, from SKIP_MS after the first sample (injection
transient) to the last one. Per date: mean (equal weight) of the cycle mean orbits.

BPMs: one common set for all cycles of all dates. Dropped = each date's bad_bpms.json + the union
of the channels 3-sigma clipped in any cycle (data_treatment.sigma_clipped_bpms) + channels without
a single finite sample in some cycle.

Outputs next to this script: mean_orbit_vs_s.png, mean_xy_vs_time.png, mean_orbits.csv,
date_mean_orbits.csv, excluded_bpms.json, rms_xy_vs_time.png, stats.csv
"""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, "/Users/lisepauwels/phd/data/bpms/bpm_framework")
from bpm_core import data_treatment, io_data, plotting  # noqa: E402  (also sets rcParams)

OUT = Path(__file__).resolve().parent
NAMES = {"20260526": "dpp_0", "20260819": "static_instability", "20260824": "dpp_0"}
DATES = {"20260526": ("26 May 2026", "Blues"), "20260819": ("19 August 2026", "Greens"), "20260824": ("24 August 2026", "Oranges")}
WINDOWS = {"all": None, "before losses": (1119, 1600), "after losses": (2500, 3500)}  # ms, for stats.csv
SKIP_MS = 100.0    # dropped after the first sample = the first point of the 100 ms-step plots
STEP_MS = 100.0    # time step of the mean-vs-time plot, as in orbit_stats
NSIGMA = 3.0
CYCLE_SHADES = (0.30, 0.55)  # colormap range of the cycles
MEAN_SHADE = 0.95            # colormap value of the date mean


def load():
    """{date: {local_ts: {plane: long frame}}}"""
    data = {}
    for date in DATES:
        t = pd.read_csv(io_data.DATA_ROOT / date / "timestamp_table.csv")
        t = t[(t["name"] == NAMES[date]) & (t["beam_present"] == True) & (t["crates_saved"] == True)]  # noqa: E712
        stamps = [io_data.local_timestamp_from_utc(ts) for ts in t["timestamp"]]
        data[date] = {ts: {p: io_data.load_bpms(date, "", NAMES[date], ts, p) for p in io_data.PLANES}
                      for ts in sorted(stamps)}
    return data


def common_exclusion(data):
    excluded = {}
    for date, cycles in data.items():
        bad = data_treatment.load_bad_bpms(date)
        for ch, why in bad.items():
            excluded.setdefault(ch, set()).add(why)
        for planes in cycles.values():
            for df in planes.values():
                for ch in data_treatment.sigma_clipped_bpms(df, NSIGMA, exclude=bad):
                    excluded.setdefault(ch, set()).add(f"{NSIGMA:g}sigma {date}")
                n = df.groupby("channel_name")["position_mm"].count()
                for ch in n.index[n == 0]:
                    excluded.setdefault(ch, set()).add(f"no data {date}")
    return {ch: ", ".join(sorted(w)) for ch, w in sorted(excluded.items())}


def window(df):
    t = df["sample_time_ms"]
    return t.min() + SKIP_MS - 0.5, t.max()


def main():
    data = load()
    excluded = common_exclusion(data)
    (OUT / "excluded_bpms.json").write_text(json.dumps(excluded, indent=2) + "\n")

    rows, time_rows = [], []
    for date, cycles in data.items():
        for ts, planes in cycles.items():
            for p, df in planes.items():
                m = data_treatment.mean_orbit([df], exclude=excluded, time_range_ms=window(df))
                rows.append(m.assign(date=date, cycle=ts, plane=p))
                st = plotting.orbit_stats(df, bad_bpms=excluded, time_range_ms=window(df), step_ms=STEP_MS)
                time_rows.append(st.assign(date=date, cycle=ts, plane=p, i=np.arange(len(st))))
    orbits = pd.concat(rows, ignore_index=True)
    times = pd.concat(time_rows, ignore_index=True)
    orbits.to_csv(OUT / "mean_orbits.csv", index=False)
    # std_cycles_mm = spread of the cycle means
    date_mean = (orbits.groupby(["date", "plane", "channel_name"])
                 .agg(s_m=("s_m", "first"), mean_mm=("mean_mm", "mean"),
                      std_cycles_mm=("mean_mm", "std"), n_cycles=("mean_mm", "size"))
                 .reset_index().sort_values(["date", "plane", "s_m"], ignore_index=True))
    date_mean.to_csv(OUT / "date_mean_orbits.csv", index=False)

    def shades(date, n):
        cmap = plt.get_cmap(DATES[date][1])
        return [cmap(v) for v in np.linspace(*CYCLE_SHADES, n)], cmap(MEAN_SHADE)

    def clean(ax, ylabel):
        ax.set_ylabel(ylabel)
        ax.grid(alpha=0.3)

    # orbit along the ring
    fig, axes = plt.subplots(2, 1, figsize=(20, 11), sharex=True)
    for ax, p, lab in zip(axes, "HV", ("x [mm]", "y [mm]")):
        for date, cycles in data.items():
            cols, dark = shades(date, len(cycles))
            for c, ts in zip(cols, cycles):
                o = orbits[(orbits.cycle == ts) & (orbits.plane == p)]
                ax.plot(o.s_m, o.mean_mm, color=c, lw=2.5, alpha=0.9)
            o = date_mean[(date_mean.date == date) & (date_mean.plane == p)]
            ax.plot(o.s_m, o.mean_mm, color=dark, lw=1.4, marker="o", ms=3,
                    label=f"{DATES[date][0]}, mean of {len(cycles)} cycles", zorder=5)
        clean(ax, lab)
    axes[0].set_xlim(0, 6911.5)
    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(OUT / "mean_orbit_vs_s.png", dpi=300, bbox_inches="tight")

    # mean and rms over the ring vs time
    for col, what, name in (("mean_mm", "Mean", "mean_xy_vs_time.png"), ("rms_mm", "RMS", "rms_xy_vs_time.png")):
        fig, axes = plt.subplots(2, 1, figsize=(16, 10), sharex=True)
        for ax, p, lab in zip(axes, "HV", (f"{what} x [mm]", f"{what} y [mm]")):
            for date, cycles in data.items():
                cols, dark = shades(date, len(cycles))
                sub = times[(times.date == date) & (times.plane == p)]
                for c, ts in zip(cols, cycles):
                    o = sub[sub.cycle == ts]
                    ax.plot(o.sample_time_ms / 1e3, o[col], color=c, lw=1.5)
                o = sub.groupby("i")[["sample_time_ms", col]].mean()
                ax.plot(o.sample_time_ms / 1e3, o[col], color=dark, lw=2.2, marker="o", ms=4,
                        label=f"{DATES[date][0]}, mean of {len(cycles)} cycles")
            clean(ax, lab)
        axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=13)
        axes[-1].set_xlabel("Time in cycle [s]")
        fig.tight_layout()
        fig.savefig(OUT / name, dpi=300, bbox_inches="tight")

    # numbers: ring mean / std over BPMs of the date-mean orbit, per time window
    stats, wo = [], {}
    for wname, w in WINDOWS.items():
        for date, cycles in data.items():
            for p in "HV":
                o = pd.concat([data_treatment.mean_orbit([c[p]], exclude=excluded, time_range_ms=w or window(c[p])) for c in cycles.values()])
                m = o.groupby("channel_name").mean_mm.mean()
                cyc = o.groupby("channel_name").mean_mm.std()
                wo[wname, date, p] = m
                stats.append(dict(window=wname, date=date, plane=p, n_cycles=len(cycles), n_bpm=m.notna().sum(), mean_mm=m.mean(),
                                  std_mm=m.std(ddof=0), rms_mm=np.sqrt((m**2).mean()), max_abs_mm=m.abs().max(), cycle_to_cycle_std_median_mm=cyc.median()))
    stats = pd.DataFrame(stats)
    stats.to_csv(OUT / "stats.csv", index=False)
    print(len(excluded), "excluded:", excluded)
    print(stats.round(3).to_string())
    for p in "HV":
        w = pd.DataFrame({d: wo["all", d, p] for d in DATES})
        print(p, "correlation\n", w.corr().round(2), "\nRMS difference [mm] (mean removed in brackets)")
        for a, b in (("20260819", "20260526"), ("20260819", "20260824"), ("20260824", "20260526")):
            d = w[a] - w[b]
            print("  ", a, "-", b, f"{np.sqrt((d**2).mean()):.3f} ({d.std(ddof=0):.3f}) max {d.abs().max():.2f} at {d.abs().idxmax()}")
        for d in DATES:
            print("   after - before losses", d, f"rms {np.sqrt(((wo['after losses', d, p] - wo['before losses', d, p])**2).mean()):.3f}")


if __name__ == "__main__":
    main()
