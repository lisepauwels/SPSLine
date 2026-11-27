"""
Gather the configurations of results/<date>_quad300 in one file per date: configs_<date>.json

    {config_name: {mode, seed, optics, knobs: {name: value}, shifts: {element: {shift_x, shift_y}}}}

Shifts are in metres and are the totals (doglegs included): set them, do not add them. All
configurations have the same elements, so one can be applied straight after another.

Usage:
    configs = json.load(open("configs_20260824.json"))
    c = configs["quads_seed1"]
    for name, s in c["shifts"].items():
        line.element_dict[name].shift_x, line.element_dict[name].shift_y = s["shift_x"], s["shift_y"]
    for k, v in c["knobs"].items():
        line.vars[k] = v
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = {"20260819": "20260819"}  # 19 Aug: 100 um quad shifts
MODES = ["quads", "quads_sexts", "quads_sexts_newquads"]

for date in ("20260824", "20260526", "20260819"):  # 19 Aug: no newquads configs
    out = {}
    for mode in MODES:
        for f in sorted((HERE / "results" / RESULTS.get(date, f"{date}_quad300")).glob(f"config_{mode}_seed*.json")):
            c = json.loads(f.read_text())
            assert c["mode"] == mode
            out[f"{mode}_seed{c['seed']}"] = dict(
                mode=mode, seed=c["seed"], optics=c["optics"], knobs=c["knobs"],
                shifts={n: dict(shift_x=x, shift_y=y) for n, (x, y) in c["total_shifts_m"].items()})
    p = HERE / f"configs_{date}.json"
    p.write_text(json.dumps(out, indent=1))
    print(p, len(out), "configs,", {len(c["shifts"]) for c in out.values()}, "elements each")
