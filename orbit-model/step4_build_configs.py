"""
Step 4: all configurations per date = every shift configuration (step 1) x every roll combination:
    <shift>__none            no roll
    <shift>__qr<k>           quad rolls k of that shift configuration (step 3, fitted on the baseline date)
    <shift>__sr<l>           sextupole rolls l (step 2)
    <shift>__qr<k>_sr<k>     both, paired (k-th quad rolls with the k-th sextupole rolls); --all-pairs: every k, l
Knobs, delta and shifts are those of the shift configuration: nothing is re-matched after the rolls
(step 5 reports the tunes, chroma and orbit that result).

    python step4_build_configs.py [--dates ...] [--all-pairs]

Output: output/<date>/configs.json (self-contained, see model.py; load with model.apply_config)
"""
import argparse

import model as M
from dates import DATES


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--dates", nargs="+", default=list(DATES))
    a.add_argument("--all-pairs", action="store_true")
    args = a.parse_args()
    sext_rolls = M.read_json(M.OUTPUT / "rolls" / "sext_rolls.json")
    quad_rolls = M.read_json(M.OUTPUT / "rolls" / "quad_rolls.json")
    for date in args.dates:
        out = {}
        for sname, sc in M.read_json(M.OUTPUT / date / "shift_configs.json").items():
            if sname not in quad_rolls:
                print(f"{date} {sname}: no quad rolls fitted for this shift configuration on the baseline date")
            qrs = quad_rolls.get(sname, {})
            variants = [(None, None)] + [(k, None) for k in qrs] + [(None, l) for l in sext_rolls]
            if args.all_pairs:
                variants += [(k, l) for k in qrs for l in sext_rolls]
            else:
                variants += [(k, l) for k, l in zip(qrs, sext_rolls)]
            for k, l in variants:
                tag = "_".join(x for x in (k, l) if x) or "none"
                rolls = {**(qrs[k]["rolls"] if k else {}), **(sext_rolls[l]["rolls"] if l else {})}
                out[f"{sname}__{tag}"] = dict(
                    date=date, shift_config=sname, quad_seed=sc["quad_seed"], sext_seed=sc["sext_seed"],
                    quad_roll=k, quad_roll_seed=qrs[k]["roll_seed"] if k else None,
                    sext_roll=l, sext_roll_seed=sext_rolls[l]["seed"] if l else None,
                    optics=sc["optics"], delta=sc["delta"], knobs=sc["knobs"], shifts=sc["shifts"], rolls=rolls)
        M.write_json(M.OUTPUT / date / "configs.json", out)
        print(f"{date}: {len(out)} configurations")


if __name__ == "__main__":
    main()
