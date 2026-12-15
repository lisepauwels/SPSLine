"""Small helpers shared by the step scripts."""
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import xtrack as xt

warnings.filterwarnings("ignore", category=FutureWarning)

HERE = Path(__file__).resolve().parent
LINES = HERE / "lines"
CONFIGS = HERE / "configs"
FIGURES = HERE / "Figures"
CASES_FILE = HERE / "cases.json"
RENAME = {"rdhb.61805": "mdha.61805"}  # logical corrector -> element, where not rd -> md (no mdhb.61805 in the line)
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


# ------------------------------------------------------------------ cases (cases.json)

def _cases():
    return json.loads(CASES_FILE.read_text())


def case(name):
    """Settings of a case from cases.json, with absolute 'orbit' / 'correctors' paths (None if not given)."""
    c = _cases()
    if name not in c["cases"]:
        raise SystemExit(f"unknown case {name}; cases.json has: {', '.join(c['cases'])}")
    out = dict(c["cases"][name], name=name, t_inj_ms=c["t_inj_ms"])
    root = bpms_data()
    for k in ("orbit", "correctors", "table"):
        if out.get(k):
            out[k] = root / out[k]
    return out


def bpms_data():
    """data/ folder of the bpms repository (cases.json bpms_data); its parent holds bpm_framework/, lsa_framework/"""
    return (HERE / _cases()["bpms_data"]).resolve()


def baseline_case():
    return _cases()["baseline"]


def outputs(name):
    """(lines, configs, figures) folders of a case"""
    return LINES / name, CONFIGS / name, FIGURES / name


# ------------------------------------------------------------------ inputs

def corrector_element(name):
    """logical corrector (rdh.10207) -> line element (mdh.10207)"""
    return RENAME.get(name, name.replace("rd", "md", 1))


def read_correctors(src, t_inj, names=None, shot="last"):
    """{logical name (rdh.10207): K [rad] at t_inj [ms]} and a description of where it comes from.

    src: an lsa_framework output folder (index.csv + sets/<set>/functions.csv; the set of the first/last shot among
    `names`), or a CSV with columns name, k_rad."""
    src = Path(src)
    if src.is_dir():
        idx = pd.read_csv(src / "index.csv")
        if names:
            base = idx.label.astype(str).str.replace(r"_id\d+$", "", regex=True)
            idx = idx[base.isin(names)]
        if idx.empty:
            raise SystemExit(f"no shot named {names} in {src / 'index.csv'}")
        row = idx.sort_values("time_utc").iloc[-1 if shot == "last" else 0]
        f = pd.read_csv(src / "sets" / row.set / "functions.csv")
        k = {}
        for p, g in f.groupby("parameter"):
            k[p.replace("logical.", "").replace("/K", "").lower()] = float(np.interp(t_inj, g.t_ms, g.value))
        n_sets = idx.set.nunique()
        return k, dict(source=str(src), set=row.set, shot=row.label, shot_time_utc=row.time_utc, cycle=row.cycle,
                       n_sets_among_shots=int(n_sets), t_inj_ms=t_inj)
    df = pd.read_csv(src)
    return dict(zip(df.name.str.lower(), df.k_rad.astype(float))), dict(source=str(src))


def load_measured_orbit(line, path):
    """{'H': frame, 'V': frame} with element (lattice BPM name), s_m, mean_mm"""
    path = Path(path)
    if not path.exists():
        raise SystemExit(f"no orbit file {path}")
    df = pd.read_csv(path)
    df = df.assign(element=df.channel_name.str.rsplit(".", n=1).str[0].str.lower().replace(BPM_ALIASES))
    df = df[df.element.isin(set(line.element_names))]
    return {p: df[df.plane == p].sort_values("s_m").reset_index(drop=True) for p in "HV"}


def read_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=1))
