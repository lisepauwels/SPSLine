"""
Step 1: the line with the operational orbit correctors of a case.

Correctors (cases.json 'correctors', or --correctors): the LSA settings of the case (lsa_framework output in the bpms
repository; the set of the last shot of the case) or a CSV name,k_rad. K at injection (--t-inj, cases.json t_inj_ms).
One knob per corrector, named after its logical name (rdh.10207), added on top of the existing expression of the
real corrector md{plane}.{number}. Then tune and chromaticity of the case are matched (6d).

    python step1_correctors.py 20251010_no_corr [--correctors FILE_OR_LSA_FOLDER|none] [--t-inj 1015]

Output: lines/<case>/step1.json, configs/<case>/step1.json (correctors used), Figures/<case>/step1_orbit.png
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np

import common as C


def install_correctors(line, corr):
    env = line.env
    for name, k in corr.items():
        env[name] = k
        if name.startswith("rdh"):
            line.ref[C.corrector_element(name)].knl[0] += -env.ref[name]
        else:
            line.ref[C.corrector_element(name)].ksl[0] += env.ref[name]


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("case", help="case of cases.json")
    a.add_argument("--line", default="sps_inj_q20.json")
    a.add_argument("--correctors", help="LSA output folder or CSV name,k_rad (default: cases.json); 'none': no correctors")
    a.add_argument("--t-inj", type=float, help="injection time in the cycle [ms] (default: cases.json)")
    args = a.parse_args()

    cs = C.case(args.case)
    t_inj = args.t_inj if args.t_inj is not None else cs["t_inj_ms"]
    optics = {k: cs[k] for k in ("qx", "qy", "xix", "xiy")}
    lines, configs, figs = C.outputs(args.case)

    line = C.load_line(C.HERE / args.line)
    src = args.correctors or cs.get("correctors")
    if src is None:
        raise SystemExit(f"{args.case}: no correctors in cases.json; give --correctors FILE or --correctors none")
    if src == "none":
        corr, origin = {}, dict(source="none")
    else:
        corr, origin = C.read_correctors(src, t_inj, cs.get("names") if not args.correctors else None,
                                         cs.get("lsa_shot", "last"))
    install_correctors(line, corr)
    print(f"{args.case}: {len(corr)} correctors, {sum(v != 0 for v in corr.values())} non-zero at t = {t_inj:g} ms "
          f"({origin.get('set', origin['source'])})")
    if origin.get("n_sets_among_shots", 1) > 1:
        print(f"   note: {origin['n_sets_among_shots']} different corrector sets among the shots of the case; "
              f"using the {cs.get('lsa_shot', 'last')} shot ({origin['shot_time_utc']})")

    line.env["qph_setvalue"], line.env["qpv_setvalue"] = optics["xix"], optics["xiy"]
    C.match_optics(line, **optics, method="6d")
    tw = line.twiss(method="6d")
    print(f"   Q {tw.qx:.4f} {tw.qy:.4f}, dQ {tw.dqx:.3f} {tw.dqy:.3f}, "
          f"orbit rms x {tw.x.std()*1e3:.2f} mm, y {tw.y.std()*1e3:.2f} mm")

    lines.mkdir(parents=True, exist_ok=True)
    line.to_json(lines / "step1.json")
    C.write_json(configs / "step1.json", dict(case=args.case, line=str((lines / "step1.json").relative_to(C.HERE)),
                                              from_line=args.line, optics=optics, correctors_origin=origin,
                                              correctors=corr))

    # figure: closed orbit from the correctors, kicks below
    plt.rcParams.update({"font.family": "serif", "font.size": 15})
    s_el = dict(zip(line.get_table().name, line.get_table().s))
    fig, axes = plt.subplots(4, 1, figsize=(20, 14), sharex=True, height_ratios=[3, 1, 3, 1])
    for j, (c, p) in enumerate((("x", "h"), ("y", "v"))):
        ax, axk = axes[2 * j], axes[2 * j + 1]
        ax.plot(tw.s, tw[c] * 1e3, color="tab:blue", lw=1.5)
        ax.set_ylabel(f"{c} [mm]")
        names = [n for n in corr if n.startswith(f"rd{p}")]
        s = [s_el[C.corrector_element(n)] for n in names]
        k = np.array([corr[n] for n in names]) * 1e6
        axk.vlines(s, 0, k, color="tab:orange", lw=2)
        axk.plot(s, k, "o", color="tab:orange", ms=4)
        axk.set_ylabel(f"Kick {c}\n[$\\mu$rad]", fontsize=13)
        for x in (ax, axk):
            x.grid(alpha=0.3)
    axes[0].set_title(f"{cs.get('label', args.case)}: closed orbit from the orbit correctors (t = {t_inj:g} ms), "
                      f"Q = {tw.qx:.2f} / {tw.qy:.2f}", fontsize=15)
    axes[-1].set_xlabel("s [m]")
    axes[-1].set_xlim(0, tw.s[-1])
    fig.tight_layout()
    figs.mkdir(parents=True, exist_ok=True)
    fig.savefig(figs / "step1_orbit.png", dpi=120)


if __name__ == "__main__":
    main()
