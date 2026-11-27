"""
Match a measured SPS closed orbit with magnet misalignments, for several random seeds.

Modes: quads; quads_sexts (same random quad draw as quads with that seed); quads_sexts_newquads (its own draw).

Per configuration (mode, seed):
  1. Random shifts (x and y) on the quads, and for the quads_sexts modes also on the sextupoles.
  2. Quad shifts are corrected (minimum extra shift, regularised least squares on the orbit response
     matrix) so the model orbit equals the measured one at the BPMs; the sextupoles keep their random
     shifts. Iterated with the full nonlinear closed orbit; tune and chroma re-matched every time.
Shifts are added on top of the ones already in the line (injection/extraction doglegs). Sliced
magnets are shifted through their parent element.

The target is any CSV with channel_name, plane (H/V), mean_mm (+ optionally date, to select on).

    python match_orbit.py --date 20260824 --seeds 1 2 3 --modes quads quads_sexts
    python match_orbit.py --orbit my_orbit.csv --date none --qx 20.13 --qy 20.18 --xix 0.5 --xiy 0.5

Output: results/<label>/  config_<mode>_seed<N>.json (shifts + knobs), orbit_<mode>_seed<N>.{csv,png},
summary.csv.  Reload a configuration:  line = load_line(); apply_config(line, json_path)
"""
import argparse
import json
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xtrack as xt

warnings.filterwarnings("ignore", category=FutureWarning)
plt.rcParams.update({"font.family": "serif", "font.size": 15})

HERE = Path(__file__).resolve().parent
LINE = HERE.parents[1] / "sps_inj_q20.json"  # orbit-model/sps_inj_q20.json
ORBIT = HERE.parent / "dpp0_orbit_comparison" / "date_mean_orbits.csv"
# settings of the scans (timestamp tables); xi = normalised chroma, dq = xi * q
MD = {"20260526": dict(qx=20.13, qy=20.21, xix=0.45, xiy=0.40),
      "20260824": dict(qx=20.13, qy=20.18, xix=0.55, xiy=0.60),
      # 19 Aug: tunes from the BBQ (.131/.181); chroma not recorded, taken from 24 Aug
      "20260819": dict(qx=20.13, qy=20.18, xix=0.55, xiy=0.60)}
BPM_ALIASES = {"bph.41608": "bph.41607"}  # ALPS name -> lattice name
KNOBS = ["kqf0", "kqd0", "qph_setvalue", "qpv_setvalue"]


def load_line():
    return xt.load(str(LINE))


def find_magnets(line, kind):
    """Names carrying the shift: unsliced elements + parents of slices, in ring order."""
    out = {}
    for n in line.element_names:
        e = line.element_dict[n]
        cls = type(e).__name__
        if cls == kind:
            out[n] = None
        elif cls.startswith(("ThickSlice" + kind, "ThinSlice" + kind)):
            out[e.parent_name] = None
    return list(out)


def main_quads(line):
    return [n for n in find_magnets(line, "Quadrupole") if n.split(".")[0] in ("qf", "qd", "qfa", "qda")]


def powered_sexts(line):
    return [n for n in find_magnets(line, "Sextupole") if line.element_dict[n].k2 != 0]


def get_shifts(line, names):
    return np.array([[float(line.element_dict[n].shift_x), float(line.element_dict[n].shift_y)] for n in names])


def set_shifts(line, names, shifts):
    for n, (x, y) in zip(names, shifts):
        line.element_dict[n].shift_x, line.element_dict[n].shift_y = x, y


def apply_config(line, path):
    c = json.loads(Path(path).read_text())
    for n, (x, y) in c["total_shifts_m"].items():
        line.element_dict[n].shift_x, line.element_dict[n].shift_y = x, y
    for k, v in c["knobs"].items():
        line.vars[k] = v
    return c


def load_target(line, path, date):
    df = pd.read_csv(path, dtype={"date": str})
    if date != "none":
        df = df[df["date"] == date]
    if df.empty:
        raise SystemExit(f"no rows for date {date} in {path}")
    names = set(line.element_names)
    el = df["channel_name"].str.rsplit(".", n=1).str[0].str.lower().replace(BPM_ALIASES)
    df = df.assign(element=el)
    missing = df[~df["element"].isin(names)]
    if len(missing):
        print(f"{len(missing)} channels not in the model, unused: {', '.join(missing.channel_name)}")
    df = df[df["element"].isin(names)]
    # one target per plane: H uses x, V uses y
    return {p: df[df.plane == p].sort_values("s_m").reset_index(drop=True) for p in "HV"}


class Matcher:
    def __init__(self, line, target, optics, delta=0.0, reg=1.0):
        self.line, self.target, self.o, self.delta, self.reg = line, target, optics, delta, reg
        self.quads, self.sexts = main_quads(line), powered_sexts(line)
        self.base_q, self.base_s = get_shifts(line, self.quads), get_shifts(line, self.sexts)
        self.match_optics()
        self.base_knobs = {k: line.vv[k] for k in KNOBS}

    def match_optics(self):
        o = self.o
        opt = self.line.match(
            method="4d", delta0=self.delta, verbose=False,
            vary=[xt.VaryList(KNOBS[:2], step=1e-8), xt.VaryList(KNOBS[2:], step=1e-4)],
            targets=[xt.TargetSet(qx=o["qx"], qy=o["qy"], tol=1e-6),
                     xt.TargetSet(dqx=o["xix"] * o["qx"], dqy=o["xiy"] * o["qy"], tol=1e-2)])
        return opt

    def twiss(self, **kw):
        return self.line.twiss4d(delta0=self.delta, **kw)

    def read(self, tw):
        """Model orbit at the BPMs {plane: mm}"""
        idx = {n: i for i, n in enumerate(tw.name)}
        return {p: tw[c][[idx[e] for e in self.target[p].element]] * 1e3 for p, c in (("H", "x"), ("V", "y"))}

    def response(self, step=1e-5):
        """mm of orbit per um of quad shift, per plane: (n_bpm, n_quad)"""
        ref = self.read(self.twiss(only_orbit=True))
        cols = {"H": [], "V": []}
        for n, b in zip(self.quads, self.base_q):
            set_shifts(self.line, [n], [b + step])
            r = self.read(self.twiss(only_orbit=True))
            set_shifts(self.line, [n], [b])
            for p in cols:
                cols[p].append((r[p] - ref[p]) / (step * 1e6))
        self.R = {p: np.array(c).T for p, c in cols.items()}

    def solve(self, p, rhs):
        """Tikhonov least squares, shifts [um]; damping = reg % of the largest singular value.
        Larger reg: smaller shifts, larger orbit residual."""
        U, S, Vt = np.linalg.svd(self.R[p], full_matrices=False)
        lam = 0.01 * self.reg * S[0]
        return Vt.T @ (S / (S**2 + lam**2) * (U.T @ rhs))

    def cross_validate(self, p, rhs, n=10, seed=0):
        """RMS [mm] predicted at BPMs left out of the fit (linear model)"""
        order, err = np.random.default_rng(seed).permutation(len(rhs)), []
        R = self.R[p]
        full = self.R
        for part in np.array_split(order, n):
            tr = np.setdiff1d(np.arange(len(rhs)), part)
            self.R = {p: R[tr]}
            x = self.solve(p, rhs[tr])
            err.append((rhs[part] - R[part] @ x) ** 2)
        self.R = full
        return float(np.sqrt(np.concatenate(err).mean()))

    def run(self, mode, seed, rms_q, rms_s, n_iter=8, tol=0.005):
        """rms in um. Returns dict of results; line left in the matched state."""
        # quads_sexts: same quad draw as "quads" for that seed; quads_sexts_newquads: independent draw
        rng = np.random.default_rng([seed, 1] if mode == "quads_sexts_newquads" else seed)
        rq = rng.normal(0, rms_q, (len(self.quads), 2))
        rs = rng.normal(0, rms_s, (len(self.sexts), 2)) * (mode != "quads")
        for k, v in self.base_knobs.items():
            self.line.vars[k] = v
        set_shifts(self.line, self.sexts, self.base_s + rs * 1e-6)
        corr = np.zeros_like(rq)
        # First solution from the linear model around the base state, so that large random orbits
        # are corrected before a nonlinear closed orbit is searched for.
        set_shifts(self.line, self.quads, self.base_q)
        o = self.read(self.twiss(only_orbit=True))
        meas = {p: self.target[p].mean_mm.to_numpy() for p in "HV"}
        for j, p in enumerate("HV"):
            corr[:, j] = self.solve(p, meas[p] - o[p] - self.R[p] @ rq[:, j])
        last = np.inf
        for it in range(n_iter):
            set_shifts(self.line, self.quads, self.base_q + (rq + corr) * 1e-6)
            self.match_optics()
            o = self.read(self.twiss(only_orbit=True))
            res = {p: meas[p] - o[p] for p in "HV"}
            rms = np.array([np.sqrt((res[p] ** 2).mean()) for p in "HV"])
            print(f"   it {it}: residual rms H {rms[0]:.3f}  V {rms[1]:.3f} mm", flush=True)
            if last - rms.sum() < tol:
                break
            last = rms.sum()
            for j, p in enumerate("HV"):
                corr[:, j] = self.solve(p, res[p] + self.R[p] @ corr[:, j])
        return dict(shift_q=rq + corr, random_q=rq, shift_s=rs, model=o, res=res, tw=self.twiss())


def plot(m, r, path):
    fig, axes = plt.subplots(4, 1, figsize=(18, 14), sharex=True, height_ratios=[3, 1, 3, 1])
    for i, (p, c) in enumerate((("H", "x"), ("V", "y"))):
        t, ax, axr = m.target[p], axes[2 * i], axes[2 * i + 1]
        idx = {n: k for k, n in enumerate(r["tw"].name)}
        s = r["tw"].s[[idx[e] for e in t.element]]
        ax.plot(r["tw"].s, r["tw"][c] * 1e3, color="tab:blue", lw=1, label="Model, every element")
        ax.plot(s, r["model"][p], "o", color="tab:blue", ms=4, label="Model at BPMs")
        ax.plot(s, t.mean_mm, "x", color="tab:red", ms=7, label="Measured")
        ax.set_ylabel(f"{c} [mm]")
        axr.axhline(0, color="k", lw=0.6)
        axr.plot(s, r["res"][p], ".", color="k")
        axr.set_ylabel(f"$\\Delta${c} [mm]")
        for a in (ax, axr):
            a.grid(alpha=0.3)
    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False)
    axes[-1].set_xlabel("s [m]")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--orbit", type=Path, default=ORBIT)
    a.add_argument("--date", required=True, help="value of the date column, or none for a single-orbit CSV")
    for k in ("qx", "qy", "xix", "xiy"):
        a.add_argument(f"--{k}", type=float, help="default: MD setting for the date")
    a.add_argument("--modes", nargs="+", default=["quads", "quads_sexts"], choices=["quads", "quads_sexts", "quads_sexts_newquads"])
    a.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3])
    a.add_argument("--rms-quad", type=float, default=100, help="random quad shift rms [um] before matching")
    a.add_argument("--rms-sext", type=float, default=200, help="random sextupole shift rms [um]")
    a.add_argument("--reg", type=float, default=1.0, help="regularisation, %% of the largest singular value")
    a.add_argument("--delta", type=float, default=0.0, help="momentum offset of the closed orbit")
    a.add_argument("--label", help="results subdirectory, default: the date")
    args = a.parse_args()
    optics = {**MD.get(args.date, {}), **{k: getattr(args, k) for k in ("qx", "qy", "xix", "xiy") if getattr(args, k) is not None}}
    if len(optics) < 4:
        a.error("no MD settings for this date: give --qx --qy --xix --xiy")
    out = HERE / "results" / (args.label or args.date)
    out.mkdir(parents=True, exist_ok=True)

    line = load_line()
    m = Matcher(line, load_target(line, args.orbit, args.date), optics, args.delta, args.reg)
    print(f"{len(m.quads)} quads, {len(m.sexts)} powered sextupoles, BPMs: "
          f"{len(m.target['H'])} H {len(m.target['V'])} V; optics {optics}, delta {args.delta:g}")
    m.response()
    base = m.read(m.twiss(only_orbit=True))
    for p in "HV":
        rhs = m.target[p].mean_mm.to_numpy() - base[p]
        x = m.solve(p, rhs)
        print(f"{p}: measured rms {np.std(m.target[p].mean_mm):.2f} mm; minimum-shift linear fit: shift rms "
              f"{x.std():.0f} um, fit residual {np.sqrt(np.mean((rhs - m.R[p] @ x) ** 2)):.3f} mm, "
              f"held-out BPM error {m.cross_validate(p, rhs):.3f} mm")

    summary = []
    for mode in args.modes:
        for seed in args.seeds:
            print(f"{mode} seed {seed}")
            try:
                r = m.run(mode, seed, args.rms_quad, args.rms_sext)
            except Exception as e:  # e.g. no closed orbit for this seed: report it, go on
                print(f"   FAILED: {type(e).__name__}: {str(e)[:200]}")
                summary.append(dict(mode=mode, seed=seed, failed=True))
                continue
            tw, tag = r["tw"], f"{mode}_seed{seed}"
            row = dict(mode=mode, seed=seed, failed=False)
            for j, (p, c) in enumerate((("H", "x"), ("V", "y"))):
                row |= {f"res_rms_{c}_mm": np.sqrt((r["res"][p] ** 2).mean()), f"res_max_{c}_mm": abs(r["res"][p]).max(),
                        f"quad_rms_{c}_um": r["shift_q"][:, j].std(), f"quad_max_{c}_um": abs(r["shift_q"][:, j]).max(),
                        f"model_max_{c}_bpm_mm": abs(r["model"][p]).max(), f"model_max_{c}_all_mm": abs(tw[c]).max() * 1e3}
            row |= dict(qx=tw.qx, qy=tw.qy, dqx=tw.dqx, dqy=tw.dqy, c_minus=tw.c_minus)
            summary.append(row)
            names, tot = m.quads + m.sexts, np.vstack([m.base_q + r["shift_q"] * 1e-6, m.base_s + r["shift_s"] * 1e-6])
            (out / f"config_{tag}.json").write_text(json.dumps(dict(
                settings={k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()}, optics=optics, mode=mode, seed=seed,
                summary={k: float(v) if not isinstance(v, (str, bool, int)) else v for k, v in row.items()},
                knobs={k: float(line.vv[k]) for k in KNOBS},
                added_shifts_um={n: list(map(float, v)) for n, v in zip(names, np.vstack([r["shift_q"], r["shift_s"]]))},
                total_shifts_m={n: list(map(float, v)) for n, v in zip(names, tot)}), indent=1))
            pd.concat([m.target[p].assign(model_mm=r["model"][p], residual_mm=r["res"][p]) for p in "HV"]).to_csv(
                out / f"orbit_{tag}.csv", index=False)
            plot(m, r, out / f"orbit_{tag}.png")
    s = pd.DataFrame(summary)
    s.to_csv(out / "summary.csv", index=False)
    print(s.round(4).T.to_string())


if __name__ == "__main__":
    main()
