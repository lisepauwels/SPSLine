"""
Measured mean closed orbit per date, for every date of ../dates.py (cycles: DATES[date]["case"]).

Per cycle: mean orbit per BPM over every 1 ms sample, from SKIP_MS after the first sample (injection
transient) to the last one. Per date: mean (equal weight) of the cycle mean orbits.

BPMs: one common set for all cycles of all dates. Dropped = each date's bad_bpms.json + the union of
the channels 3-sigma clipped in any cycle (data_treatment.sigma_clipped_bpms) + channels without a
single finite sample in some cycle. Adding a date can therefore drop a few BPMs for all dates.

    python average_orbits.py

Outputs next to this script: date_mean_orbits.csv (used by the model), mean_orbits.csv (per cycle),
excluded_bpms.json, stats.csv, mean_orbit_vs_s.png, mean_xy_vs_time.png, rms_xy_vs_time.png
"""
import json
import sys
from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))
sys.path.insert(0, "/Users/lisepauwels/phd/data/bpms/bpm_framework")
from bpm_core import data_treatment, io_data, plotting  # noqa: E402  (also sets rcParams)
from dates import DATES  # noqa: E402

CMAPS = ["Blues", "Greens", "Oranges", "Purples", "Reds", "Greys"]
SKIP_MS = 100.0    # dropped after the first sample = the first point of the 100 ms-step plots
STEP_MS = 100.0    # time step of the mean-vs-time plots
NSIGMA = 3.0
CYCLE_SHADES = (0.30, 0.55)  # colormap range of the cycles
MEAN_SHADE = 0.95            # colormap value of the date mean


def load():
    """{date: {local_ts: {plane: long frame}}}"""
    data = {}
    for date, d in DATES.items():
        t = pd.read_csv(io_data.DATA_ROOT / date / "timestamp_table.csv")
        t = t[(t["name"] == d["case"]) & (t["beam_present"] == True) & (t["crates_saved"] == True)]  # noqa: E712
        stamps = [io_data.local_timestamp_from_utc(ts) for ts in t["timestamp"]]
        data[date] = {ts: {p: io_data.load_bpms(date, "", d["case"], ts, p) for p in io_data.PLANES}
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
        cmap = plt.get_cmap(CMAPS[list(DATES).index(date) % len(CMAPS)])
        return [cmap(v) for v in np.linspace(*CYCLE_SHADES, n)], cmap(MEAN_SHADE)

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
                    label=f"{DATES[date]['label']}, mean of {len(cycles)} cycles", zorder=5)
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    axes[0].set_xlim(0, 6911.5)
    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(OUT / "mean_orbit_vs_s.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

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
                        label=f"{DATES[date]['label']}, mean of {len(cycles)} cycles")
            ax.set_ylabel(lab)
            ax.grid(alpha=0.3)
        axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=13)
        axes[-1].set_xlabel("Time in cycle [s]")
        fig.tight_layout()
        fig.savefig(OUT / name, dpi=200, bbox_inches="tight")
        plt.close(fig)

    # ring statistics of the date-mean orbit
    stats = []
    for date in DATES:
        for p in "HV":
            m = date_mean[(date_mean.date == date) & (date_mean.plane == p)].set_index("channel_name")
            stats.append(dict(date=date, plane=p, n_cycles=len(data[date]), n_bpm=m.mean_mm.notna().sum(),
                              mean_mm=m.mean_mm.mean(), std_mm=m.mean_mm.std(ddof=0), rms_mm=np.sqrt((m.mean_mm**2).mean()),
                              max_abs_mm=m.mean_mm.abs().max(), cycle_to_cycle_std_median_mm=m.std_cycles_mm.median()))
    stats = pd.DataFrame(stats)
    stats.to_csv(OUT / "stats.csv", index=False)
    print(len(excluded), "BPM channels excluded")
    print(stats.round(3).to_string())
    for p in "HV":
        w = date_mean[date_mean.plane == p].pivot(index="channel_name", columns="date", values="mean_mm")
        print(p, "correlation between dates\n", w.corr().round(2))
        for a, b in combinations(DATES, 2):
            d = w[a] - w[b]
            print(f"   {a} - {b}: rms difference {np.sqrt((d**2).mean()):.3f} mm (mean removed {d.std(ddof=0):.3f})")


if __name__ == "__main__":
    main()
