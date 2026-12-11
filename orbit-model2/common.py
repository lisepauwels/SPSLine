"""Small helpers shared by the step scripts."""
import json
import warnings
from pathlib import Path

import pandas as pd
import xtrack as xt

warnings.filterwarnings("ignore", category=FutureWarning)

HERE = Path(__file__).resolve().parent
LINES = HERE / "lines"
CONFIGS = HERE / "configs"
FIGURES = HERE / "Figures"
ORBIT = HERE / "measured_orbits" / "date_mean_orbits.csv"
KNOBS = ["kqf0", "kqd0", "qph_setvalue", "qpv_setvalue"]
BPM_ALIASES = {"bph.41608": "bph.41607"}  # ALPS name -> lattice name


def load_line(path):
    return xt.load(str(path))


def main_quads(line):
    """Main quads (qf, qd, qfa, qda); sliced ones by their parent name"""
    out = {}
    for n in line.element_names:
        e = line.element_dict[n]
        cls = type(e).__name__
        if cls == "Quadrupole":
            out[n] = None
        elif cls.startswith(("ThickSliceQuadrupole", "ThinSliceQuadrupole")):
            out[e.parent_name] = None
    return [n for n in out if n.split(".")[0] in ("qf", "qd", "qfa", "qda")]


def match_optics(line, qx, qy, xix, xiy, method="4d", delta0=0.0):
    kw = dict(delta0=delta0) if method == "4d" else {}
    return line.match(
        method=method, verbose=False, **kw,
        vary=[xt.VaryList(["kqf0", "kqd0"], step=1e-8), xt.VaryList(["qph_setvalue", "qpv_setvalue"], step=1e-4)],
        targets=[xt.TargetSet(qx=qx, qy=qy, tol=1e-6), xt.TargetSet(dqx=xix * qx, dqy=xiy * qy, tol=1e-2)])


def load_measured_orbit(line, date):
    """{'H': frame, 'V': frame} with element (lattice BPM name), s_m, mean_mm"""
    df = pd.read_csv(ORBIT, dtype={"date": str})
    df = df[df.date == date]
    if df.empty:
        raise SystemExit(f"no orbit for {date} in {ORBIT}")
    df = df.assign(element=df.channel_name.str.rsplit(".", n=1).str[0].str.lower().replace(BPM_ALIASES))
    df = df[df.element.isin(set(line.element_names))]
    return {p: df[df.plane == p].sort_values("s_m").reset_index(drop=True) for p in "HV"}


def read_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=1))
