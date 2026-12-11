"""
Step 3a: install a quad roll set on the line of a step 2 configuration.

Rolls (rot_s_rad, rad) are added on top of the rolls already in the line.

    python step3a_install_rolls.py configs/step2_20260819_q1.json configs/step3b_20260819_q1_rolls.json qr1

Output: lines/step3a_<date>_q<seed>_<roll>.json
"""
import argparse
from pathlib import Path

import common as C


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("config", help="step 2 configuration (gives the line and delta)")
    a.add_argument("rolls", help="roll file (step 3b output)")
    a.add_argument("roll", help="name of the roll set in the file, e.g. qr1")
    args = a.parse_args()

    cfg = C.read_json(args.config)
    rolls = C.read_json(args.rolls)[args.roll]["rolls"]
    line = C.load_line(C.HERE / cfg["line"])
    print(f"|C-| before {line.twiss4d(delta0=cfg['delta']).c_minus:.5f}")
    for n, r in rolls.items():
        line.element_dict[n].rot_s_rad += r
    print(f"|C-| after  {line.twiss4d(delta0=cfg['delta']).c_minus:.5f}  ({len(rolls)} quads rolled, {args.roll})")

    path = C.LINES / f"{Path(args.config).stem.replace('step2_', 'step3a_')}_{args.roll}.json"
    line.to_json(path)
    print(f"saved {path.relative_to(C.HERE)}")


if __name__ == "__main__":
    main()
