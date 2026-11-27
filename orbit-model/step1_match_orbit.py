"""
Step 1: reproduce the measured orbit of each date with magnet shifts.

Shift configurations (same names, and same random draws, on every date):
    q<Q>       random quad shifts (seed Q, rms --rms-quad), sextupoles not shifted
    q<Q>_s<S>  same random quad shifts + random sextupole shifts (seed S, rms --rms-sext; same pattern
               as prototyping seed S)
In both, the quad shifts are then corrected so that the model orbit fits the measured one (the
sextupoles keep their random shifts), together with the momentum offset delta (--no-delta to switch
off); tune and chroma of dates.py re-matched at every iteration. Shifts are added on top of the ones
already in the line (injection/extraction doglegs).

    python step1_match_orbit.py                                   # all dates, 1 quad seed, 3 sext seeds

Default sextupole seeds 3, 4, 5: in the prototyping (19 Aug, 100 um) they gave the widest spread of |C-|
(4.4, 6.4, 6.0e-3; seeds 1, 2: 5.9, 5.7e-3).
    python step1_match_orbit.py --dates 20260819 --rms-quad 300 --quad-seeds 1 2

Output: output/<date>/shift_configs.json, output/<date>/orbit_fit.csv (measured, model, residual per
BPM and configuration), output/<date>/orbit_summary.csv
"""
import argparse

import numpy as np
import pandas as pd

import model as M
from dates import DATES


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--dates", nargs="+", default=list(DATES))
    a.add_argument("--quad-seeds", nargs="+", type=int, default=[1])
    a.add_argument("--sext-seeds", nargs="+", type=int, default=[3, 4, 5])
    a.add_argument("--rms-quad", type=float, default=100, help="random quad shift rms [um] before the fit")
    a.add_argument("--rms-sext", type=float, default=200, help="random sextupole shift rms [um]")
    a.add_argument("--reg", type=float, default=1.0, help="regularisation, %% of the largest singular value")
    a.add_argument("--no-delta", action="store_true", help="do not fit the momentum offset")
    args = a.parse_args()

    for date in args.dates:
        optics = {k: DATES[date][k] for k in ("qx", "qy", "xix", "xiy")}
        out = M.OUTPUT / date
        line = M.load_line()
        m = M.Matcher(line, M.load_target(line, date), optics, args.reg, not args.no_delta)
        print(f"{date}: {len(m.quads)} quads, {len(m.sexts)} powered sextupoles, "
              f"{len(m.target['H'])} H / {len(m.target['V'])} V BPMs, optics {optics}")
        m.response()
        configs, rows, fits = {}, [], []
        for q in args.quad_seeds:
            for s in [None] + args.sext_seeds:
                name = f"q{q}" if s is None else f"q{q}_s{s}"
                print(name, flush=True)
                r = m.run(q, s, args.rms_quad, args.rms_sext)
                tw = m.twiss()
                names = m.quads + m.sexts
                total = np.vstack([m.base_q + r["shift_q"] * 1e-6, m.base_s + r["shift_s"] * 1e-6])
                added = np.vstack([r["shift_q"], r["shift_s"]])
                row = dict(date=date, shift_config=name, quad_seed=q, sext_seed=s, delta=r["delta"],
                           res_rms_x_mm=np.sqrt((r["res"]["H"] ** 2).mean()), res_rms_y_mm=np.sqrt((r["res"]["V"] ** 2).mean()),
                           res_max_x_mm=abs(r["res"]["H"]).max(), res_max_y_mm=abs(r["res"]["V"]).max(),
                           quad_rms_x_um=r["shift_q"][:, 0].std(), quad_rms_y_um=r["shift_q"][:, 1].std(),
                           quad_max_x_um=abs(r["shift_q"][:, 0]).max(), quad_max_y_um=abs(r["shift_q"][:, 1]).max(),
                           qx=tw.qx, qy=tw.qy, dqx=tw.dqx, dqy=tw.dqy, c_minus=tw.c_minus)
                rows.append(row)
                configs[name] = dict(
                    date=date, shift_config=name, quad_seed=q, sext_seed=s, optics=optics, delta=r["delta"],
                    settings=dict(rms_quad_um=args.rms_quad, rms_sext_um=args.rms_sext, reg=args.reg, fit_delta=not args.no_delta),
                    knobs={k: float(line.vv[k]) for k in M.KNOBS},
                    shifts={n: list(map(float, v)) for n, v in zip(names, total)},
                    added_shifts_um={n: list(map(float, v)) for n, v in zip(names, added)},
                    summary={k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in row.items()})
                for p in "HV":
                    fits.append(m.target[p][["plane", "channel_name", "element", "s_m", "mean_mm"]].assign(
                        shift_config=name, model_mm=r["model"][p], residual_mm=r["res"][p]))
        M.write_json(out / "shift_configs.json", configs)
        pd.concat(fits).to_csv(out / "orbit_fit.csv", index=False)
        s = pd.DataFrame(rows)
        s.to_csv(out / "orbit_summary.csv", index=False)
        print(s.round(4).T.to_string())


if __name__ == "__main__":
    main()
