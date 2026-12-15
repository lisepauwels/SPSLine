"""
Step 0a: mean measured closed orbit of a case, into the bpms repository (cases.json 'orbit' file).

Shots: the rows of the case's timestamp table (cases.json 'table', 'names'; beam_present and crates_saved True when
filled). Their orbit parquets are read with bpm_framework (bpms repository); --fetch first runs
bpm_framework/scripts/fetch_data.py for the missing ones (NXCALS: pysparkx credentials exported, see that script).

Per cycle: mean orbit per BPM over the window (cases.json 'orbit_window_ms' [t0, t1] in cycle time, or --window;
default: first sample + --skip-ms to the last sample: only right for cycles without an RF sweep / bump). Case: equal-
weight mean of the cycle means, std over the cycles. BPMs dropped: bad_bpms.json of the date + the channels sigma-
clipped (--nsigma) in any cycle + channels without a finite sample in some cycle.

Optional: if the orbit file is already there (e.g. a mean made with another method), it is kept and only summarised
(--force to recompute); step 2 reads that file, or --orbit FILE.

    python step0a_orbit.py 20260819_static_instability
    python step0a_orbit.py 20260819_static_instability --force --window 1115 4000
    python step0a_orbit.py <case> --fetch

Output: <bpms>/data/<date>/<case>/mean_orbit.csv (+ mean_orbit.json: shots, window, excluded BPMs),
        Figures/<case>/step0a_orbit.png
"""
import argparse
import json
import subprocess
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import common as C


def bpm_core():
    sys.path.insert(0, str(C.bpms_data().parent / "bpm_framework"))
    from bpm_core import data_treatment, io_data
    return data_treatment, io_data


def shots(cs):
    t = pd.read_csv(cs["table"])
    if cs.get("names"):
        t = t[t["name"].astype(str).isin(cs["names"])]
    for col in ("beam_present", "crates_saved"):
        if col in t and t[col].notna().all():
            t = t[t[col].astype(str) == "True"]
    if t.empty:
        raise SystemExit(f"{cs['name']}: no shot in {cs['table']} (names {cs.get('names')})")
    return t


def summary(cs, path):
    df = pd.read_csv(path)
    info = path.with_suffix(".json")
    src = json.loads(info.read_text()).get("script", "?") if info.exists() else "?"
    print(f"{cs['name']}: {path}  (made by {src})")
    for p in "HV":
        o = df[df.plane == p]
        print(f"   {p}: {len(o)} BPMs, rms {o.mean_mm.std():.2f} mm, cycles {int(o.n_cycles.max())}")


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("case", help="case of cases.json")
    a.add_argument("--fetch", action="store_true", help="fetch missing orbit parquets from NXCALS first")
    a.add_argument("--force", action="store_true", help="recompute even if the orbit file exists")
    a.add_argument("--window", nargs=2, type=float, help="cycle time window [ms] (default: cases.json or full cycle)")
    a.add_argument("--skip-ms", type=float, default=100.0, help="default window: dropped after the first sample")
    a.add_argument("--nsigma", type=float, default=3.0)
    args = a.parse_args()

    cs = C.case(args.case)
    out = cs.get("orbit")
    if out is None:
        raise SystemExit(f"{args.case}: no orbit path in cases.json")
    if out.exists() and not args.force:
        summary(cs, out)
        return

    dt, io = bpm_core()
    t = shots(cs)
    md_date, group = io.md_group_from_table(cs["table"])
    if args.fetch:
        script = C.bpms_data().parent / "bpm_framework" / "scripts" / "fetch_data.py"
        for name in t["name"].astype(str).unique():
            cmd = [sys.executable, str(script), "--table", str(cs["table"]), "--name", name]
            print(" ".join(cmd), flush=True)
            subprocess.run(cmd, check=True, cwd=script.parents[1])
        t = shots(cs)  # quality flags written by the fetch

    data, missing = {}, []
    for _, r in t.iterrows():
        ts = io.local_timestamp_from_utc(r["timestamp"])
        paths = {p: io.bpms_path(md_date, group, str(r["name"]), ts, p) for p in io.PLANES}
        if all(x.exists() for x in paths.values()):
            data[(str(r["name"]), ts)] = {p: pd.read_parquet(x) for p, x in paths.items()}
        else:
            missing.append(f"{r['name']} {ts}")
    if missing:
        raise SystemExit(f"{args.case}: {len(missing)} shots without orbit parquets ({', '.join(missing[:4])}...): "
                         f"--fetch (NXCALS) or fetch on SWAN and import")

    bad = dt.load_bad_bpms(md_date)
    excluded = {ch: why for ch, why in bad.items()}
    for planes in data.values():
        for df in planes.values():
            for ch in dt.sigma_clipped_bpms(df, args.nsigma, exclude=bad):
                excluded.setdefault(ch, f"{args.nsigma:g} sigma")
            n = df.groupby("channel_name")["position_mm"].count()
            for ch in n.index[n == 0]:
                excluded.setdefault(ch, "no data")

    win = args.window or cs.get("orbit_window_ms")
    rows = []
    for (name, ts), planes in data.items():
        for p, df in planes.items():
            w = tuple(win) if win else (df["sample_time_ms"].min() + args.skip_ms - 0.5, df["sample_time_ms"].max())
            m = dt.mean_orbit([df], exclude=excluded, time_range_ms=w)
            rows.append(m.assign(plane=p, cycle=ts, name=name))
    per_cycle = pd.concat(rows, ignore_index=True)
    mean = (per_cycle.groupby(["plane", "channel_name"])
            .agg(s_m=("s_m", "first"), mean_mm=("mean_mm", "mean"), std_cycles_mm=("mean_mm", "std"),
                 n_cycles=("mean_mm", "size"))
            .reset_index().sort_values(["plane", "s_m"], ignore_index=True))
    mean.to_csv(out, index=False)
    out.with_suffix(".json").write_text(json.dumps(dict(
        script="sps-xsuite-model/orbit-model2/step0a_orbit.py", case=args.case, table=str(cs["table"]),
        names=cs.get("names"), cycles=sorted(per_cycle.cycle.unique().tolist()),
        window_ms=list(win) if win else f"first sample + {args.skip_ms:g} ms .. last sample",
        method="per cycle: mean over the window; case: equal-weight mean of the cycles",
        excluded_bpms=excluded), indent=1))
    summary(cs, out)

    _, _, figs = C.outputs(args.case)
    figs.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "serif", "font.size": 15})
    fig, axes = plt.subplots(2, 1, figsize=(20, 10), sharex=True)
    for ax, p, lab in zip(axes, "HV", ("x [mm]", "y [mm]")):
        for (name, ts), g in per_cycle[per_cycle.plane == p].groupby(["name", "cycle"]):
            ax.plot(g.s_m, g.mean_mm, color="0.7", lw=1)
        o = mean[mean.plane == p]
        ax.plot(o.s_m, o.mean_mm, "o-", color="tab:blue", ms=3, lw=1.4, label=f"mean of {len(data)} cycles")
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    axes[0].legend(frameon=False)
    axes[0].set_title(f"{cs.get('label', args.case)}: measured closed orbit (cycles grey)")
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(figs / "step0a_orbit.png", dpi=120)


if __name__ == "__main__":
    main()
