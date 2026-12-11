"""
Step 2: quad shifts that reproduce the measured orbit of a date, on top of the step 1 line (correctors).

Random quad shifts (seed, --rms-quad) first, then the quad shifts are corrected so that the model orbit at
the BPMs fits the measured one, together with the momentum offset delta (--no-delta to switch off).
Linear step: Tikhonov least squares on the orbit response matrix (damping --reg % of the largest singular
value), iterated with the full closed orbit; tune and chroma of the date (dates.py) re-matched (4d, at delta) every iteration.
Shifts are added on top of the ones already in the line (doglegs).

    python step2_match_orbit.py 20260819 [--quad-seed 1] [--rms-quad 100] [--qx --qy --xix --xiy]  (optics default: dates.py for that date)

Output: configs/step2_<date>_q<seed>.json, lines/step2_<date>_q<seed>.json,
        Figures/step2_<date>_q<seed>_orbit_and_shifts.png
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np

import common as C
from dates import settings

DSTEP = 1e-5  # unit of delta in the fit


def get_shifts(line, names):
    return np.array([[line.element_dict[n].shift_x, line.element_dict[n].shift_y] for n in names], dtype=float)


def set_shifts(line, names, shifts):
    for n, (x, y) in zip(names, shifts):
        line.element_dict[n].shift_x, line.element_dict[n].shift_y = x, y


def bpm_orbit(line, meas, delta):
    """model orbit at the BPMs {plane: mm}"""
    tw = line.twiss4d(delta0=delta, only_orbit=True)
    return {p: tw.rows[meas[p].element][c] * 1e3 for p, c in (("H", "x"), ("V", "y"))}


def response(line, quads, base, meas, fit_delta, step=1e-5):
    """mm of orbit per um of quad shift; last column of H: per DSTEP of delta"""
    ref = bpm_orbit(line, meas, 0.0)
    cols = {"H": [], "V": []}
    for n, b in zip(quads, base):
        set_shifts(line, [n], [b + step])
        r = bpm_orbit(line, meas, 0.0)
        set_shifts(line, [n], [b])
        for p in cols:
            cols[p].append((r[p] - ref[p]) / (step * 1e6))
    R = {p: np.array(c).T for p, c in cols.items()}
    if fit_delta:
        r = bpm_orbit(line, meas, DSTEP)
        R["H"] = np.column_stack([R["H"], r["H"] - ref["H"]])
    return R


def solve(R, rhs, nq, reg):
    """min |R x - rhs|^2 + lam^2 |x_quads|^2; delta (extra column) not damped"""
    lam = 0.01 * reg * np.linalg.svd(R[:, :nq], compute_uv=False)[0]
    W = np.zeros((nq, R.shape[1]))
    W[:, :nq] = lam * np.eye(nq)
    return np.linalg.lstsq(np.vstack([R, W]), np.concatenate([rhs, np.zeros(nq)]), rcond=None)[0]


def plot(line, quads, added_um, meas, delta, title, path):
    """orbit (every element) vs measured BPMs, and the added quad shifts (old orbit_and_shifts layout)"""
    plt.rcParams.update({"font.family": "serif", "font.size": 15})
    tw = line.twiss4d(delta0=delta, only_orbit=True)
    tt = line.get_table()
    pos = np.array([tt.s[(tt.name == n) | np.char.startswith(tt.name.astype(str), n + ".")].min() for n in quads])
    o = np.argsort(pos)
    fig, axes = plt.subplots(4, 1, figsize=(20, 20), sharex=True)
    for j, (p, c) in enumerate((("H", "x"), ("V", "y"))):
        ax, axs = axes[2 * j], axes[2 * j + 1]
        ax.plot(tw.s, tw[c] * 1e3, color="tab:blue", lw=3, label="Model" if j == 0 else None)
        ax.plot(meas[p].s_m, meas[p].mean_mm, "x", color="k", ms=8, mew=1.6, zorder=5,
                label="Measured (BPM)" if j == 0 else None)
        axs.plot(pos[o], added_um[o, j], "-", color="tab:blue", alpha=0.25, lw=1)
        axs.plot(pos[o], added_um[o, j], "s", color="tab:blue", ms=8, mew=0, label="Quadrupole" if j == 0 else None)
        ax.set_ylabel(f"{c} [mm]")
        axs.set_ylabel(f"Added shift {c} [$\\mu$m]")
    for ax in axes:
        ax.grid(alpha=0.3)
    h, l = axes[0].get_legend_handles_labels()
    h2, l2 = axes[1].get_legend_handles_labels()
    axes[0].legend(h + h2, l + l2, loc="lower center", bbox_to_anchor=(0.5, 1), ncol=3, frameon=False, title=title)
    axes[-1].set_xlabel("s [m]")
    axes[-1].set_xlim(0, tw.s[-1])
    fig.tight_layout()
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=120)
    plt.close(fig)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("date", help="date of the measured orbit (measured_orbits/date_mean_orbits.csv)")
    a.add_argument("--line", default="lines/step1_correctors.json")
    a.add_argument("--quad-seed", type=int, default=1)
    a.add_argument("--rms-quad", type=float, default=100, help="random quad shift rms [um] before the fit")
    a.add_argument("--reg", type=float, default=1.0, help="regularisation, %% of the largest singular value")
    a.add_argument("--no-delta", action="store_true", help="do not fit the momentum offset")
    a.add_argument("--n-iter", type=int, default=8)
    a.add_argument("--qx", type=float, help="default: dates.py")
    a.add_argument("--qy", type=float, help="default: dates.py")
    a.add_argument("--xix", type=float, help="default: dates.py")
    a.add_argument("--xiy", type=float, help="default: dates.py")
    args = a.parse_args()
    optics = {k: (getattr(args, k) if getattr(args, k) is not None else settings(args.date)[k]) for k in ('qx', 'qy', 'xix', 'xiy')}
    fit_delta = not args.no_delta
    name = f"step2_{args.date}_q{args.quad_seed}"

    line = C.load_line(C.HERE / args.line)
    meas = C.load_measured_orbit(line, args.date)
    quads = C.main_quads(line)
    nq = len(quads)
    base = get_shifts(line, quads)
    print(f"{args.date}: {nq} quads, {len(meas['H'])} H / {len(meas['V'])} V BPMs, optics {optics}", flush=True)

    C.match_optics(line, **optics)
    R = response(line, quads, base, meas, fit_delta)
    target = {p: meas[p].mean_mm.to_numpy() for p in "HV"}

    rq = np.random.default_rng(args.quad_seed).normal(0, args.rms_quad, (nq, 2))
    o = bpm_orbit(line, meas, 0.0)
    xh = solve(R["H"], target["H"] - o["H"] - R["H"][:, :nq] @ rq[:, 0], nq, args.reg)
    xv = solve(R["V"], target["V"] - o["V"] - R["V"] @ rq[:, 1], nq, args.reg)
    last = np.inf
    for it in range(args.n_iter):
        corr = np.column_stack([xh[:nq], xv])
        delta = float(xh[nq] * DSTEP) if fit_delta else 0.0
        set_shifts(line, quads, base + (rq + corr) * 1e-6)
        C.match_optics(line, **optics, delta0=delta)
        o = bpm_orbit(line, meas, delta)
        res = {p: target[p] - o[p] for p in "HV"}
        rms = np.array([np.sqrt((res[p] ** 2).mean()) for p in "HV"])
        print(f"   it {it}: residual rms H {rms[0]:.3f}  V {rms[1]:.3f} mm, delta {delta:.2e}", flush=True)
        if last - rms.sum() < 0.005:
            break
        last = rms.sum()
        xh = solve(R["H"], res["H"] + R["H"] @ xh, nq, args.reg)
        xv = solve(R["V"], res["V"] + R["V"] @ xv, nq, args.reg)

    added = rq + corr
    tw = line.twiss4d(delta0=delta)
    summary = dict(res_rms_x_mm=rms[0], res_rms_y_mm=rms[1],
                   res_max_x_mm=abs(res["H"]).max(), res_max_y_mm=abs(res["V"]).max(),
                   quad_rms_x_um=added[:, 0].std(), quad_rms_y_um=added[:, 1].std(),
                   qx=tw.qx, qy=tw.qy, dqx=tw.dqx, dqy=tw.dqy, c_minus=tw.c_minus)
    summary = {k: float(v) for k, v in summary.items()}
    print(summary)

    line_path = C.LINES / f"{name}.json"
    line.to_json(line_path)
    C.write_json(C.CONFIGS / f"{name}.json", dict(
        date=args.date, line=str(line_path.relative_to(C.HERE)), from_line=args.line, quad_seed=args.quad_seed,
        optics=optics, delta=delta,
        settings=dict(rms_quad_um=args.rms_quad, reg=args.reg, fit_delta=fit_delta),
        knobs={k: float(line.vv[k]) for k in C.KNOBS},
        shifts={n: list(map(float, v)) for n, v in zip(quads, base + added * 1e-6)},
        added_shifts_um={n: list(map(float, v)) for n, v in zip(quads, added)},
        summary=summary))
    plot(line, quads, added, meas, delta,
         f"{args.date}, quad seed {args.quad_seed}: residual rms {rms[0]:.2f} (x) / {rms[1]:.2f} (y) mm, "
         + r"$\delta$" + f" = {delta:.1e}", C.FIGURES / f"{name}_orbit_and_shifts.png")


if __name__ == "__main__":
    main()
