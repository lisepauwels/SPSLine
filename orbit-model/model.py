"""
Shared code of the orbit model: line, magnets, measured orbit, orbit matcher, configurations, coupling.

Configuration (one entry of output/<date>/configs.json), self-contained:
    {date, shift_config, quad_seed, sext_seed, quad_roll, sext_roll, optics, delta, knobs,
     shifts: {element: [shift_x, shift_y]} (m, totals incl. the doglegs: set, do not add),
     rolls:  {element: rot_s_rad}}
    line = load_line(); apply_config(line, cfg); tw = line.twiss4d(delta0=cfg["delta"])
Sliced magnets carry their shift/roll on the parent element (xsuite propagates it to the slices).
"""
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import xtrack as xt

warnings.filterwarnings("ignore", category=FutureWarning)

HERE = Path(__file__).resolve().parent
LINE = HERE / "sps_inj_q20.json"
ORBIT = HERE / "measured_orbits" / "date_mean_orbits.csv"
OUTPUT = HERE / "output"
KNOBS = ["kqf0", "kqd0", "qph_setvalue", "qpv_setvalue"]
BPM_ALIASES = {"bph.41608": "bph.41607"}  # ALPS name -> lattice name
DSTEP = 1e-5  # unit of the momentum offset in the orbit fit


# ---------------------------------------------------------------- line and magnets
def load_line():
    return xt.load(str(LINE))


def find_magnets(line, kind):
    """Names carrying the shift/roll: unsliced elements + parents of slices, in ring order."""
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


def set_rolls(line, rolls):
    """rolls: {element: rot_s_rad}"""
    for n, r in rolls.items():
        line.element_dict[n].rot_s_rad = r


def element_positions(line, names):
    """s at the start of each magnet (first slice for sliced ones)"""
    tt = line.get_table()
    s = dict(zip(tt.name, tt.s))
    out = {}
    for n in names:
        if n in s:
            out[n] = s[n]
        else:
            out[n] = min(s[k] for k in s if k.startswith(n + ".") or k.startswith(n + "_"))
    return out


# ---------------------------------------------------------------- configurations
def apply_config(line, cfg, reset_rolls=None):
    """Set shifts, rolls and knobs of a configuration. reset_rolls: names whose roll is set to 0 first."""
    for n in reset_rolls or []:
        line.element_dict[n].rot_s_rad = 0
    for n, (x, y) in cfg["shifts"].items():
        line.element_dict[n].shift_x, line.element_dict[n].shift_y = x, y
    set_rolls(line, cfg.get("rolls", {}))
    for k, v in cfg["knobs"].items():
        line.vars[k] = v


def read_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=1))


# ---------------------------------------------------------------- measured orbit
def load_target(line, date, path=ORBIT):
    """{plane: frame with channel_name, element, s_m, mean_mm}; BPMs not in the line are dropped."""
    df = pd.read_csv(path, dtype={"date": str})
    df = df[df["date"] == date]
    if df.empty:
        raise SystemExit(f"no measured orbit for {date} in {path}: run measured_orbits/average_orbits.py")
    el = df["channel_name"].str.rsplit(".", n=1).str[0].str.lower().replace(BPM_ALIASES)
    df = df.assign(element=el)
    df = df[df["element"].isin(set(line.element_names))]
    return {p: df[df.plane == p].sort_values("s_m").reset_index(drop=True) for p in "HV"}


def bpm_orbit(tw, target):
    """Model orbit at the BPMs {plane: mm}"""
    idx = {n: i for i, n in enumerate(tw.name)}
    return {p: tw[c][[idx[e] for e in target[p].element]] * 1e3 for p, c in (("H", "x"), ("V", "y"))}


# ---------------------------------------------------------------- orbit matching
def sext_draw(seed, n_quads, n_sexts, rms):
    """Random sextupole shifts [um], drawn as in the prototyping (rng(seed): quad draw first, then the
    sextupoles), so that sextupole seed S is the same pattern as prototyping seed S."""
    rng = np.random.default_rng(seed)
    rng.normal(0, 1, (n_quads, 2))
    return rng.normal(0, rms, (n_sexts, 2))


class Matcher:
    """
    Fits the measured orbit with quad shifts (and the momentum offset delta, horizontal plane), on top
    of random quad (and sextupole) shifts; tune and chroma re-matched at every iteration.
    Linear step: Tikhonov least squares on the orbit response matrix (damping = reg % of the largest
    singular value), iterated with the full closed orbit.
    """

    def __init__(self, line, target, optics, reg=1.0, fit_delta=True):
        self.line, self.target, self.o, self.reg, self.fit_delta = line, target, optics, reg, fit_delta
        self.delta = 0.0
        self.quads, self.sexts = main_quads(line), powered_sexts(line)
        self.base_q, self.base_s = get_shifts(line, self.quads), get_shifts(line, self.sexts)
        self.match_optics()
        self.base_knobs = {k: line.vv[k] for k in KNOBS}
        self.meas = {p: target[p].mean_mm.to_numpy() for p in "HV"}

    def match_optics(self):
        o = self.o
        self.line.match(
            method="4d", delta0=self.delta, verbose=False,
            vary=[xt.VaryList(KNOBS[:2], step=1e-8), xt.VaryList(KNOBS[2:], step=1e-4)],
            targets=[xt.TargetSet(qx=o["qx"], qy=o["qy"], tol=1e-6),
                     xt.TargetSet(dqx=o["xix"] * o["qx"], dqy=o["xiy"] * o["qy"], tol=1e-2)])

    def twiss(self, **kw):
        return self.line.twiss4d(delta0=self.delta, **kw)

    def orbit(self):
        return bpm_orbit(self.twiss(only_orbit=True), self.target)

    def response(self, step=1e-5):
        """mm of orbit per um of quad shift (+ per DSTEP of delta, last column of H)"""
        ref = self.orbit()
        cols = {"H": [], "V": []}
        for n, b in zip(self.quads, self.base_q):
            set_shifts(self.line, [n], [b + step])
            r = self.orbit()
            set_shifts(self.line, [n], [b])
            for p in cols:
                cols[p].append((r[p] - ref[p]) / (step * 1e6))
        self.R = {p: np.array(c).T for p, c in cols.items()}
        if self.fit_delta:
            self.delta = DSTEP
            r = self.orbit()
            self.delta = 0.0
            self.R["H"] = np.column_stack([self.R["H"], r["H"] - ref["H"]])

    def solve(self, p, rhs):
        """min |R x - rhs|^2 + lam^2 |x_quads|^2, lam = reg % of the largest singular value of the quad
        columns; delta (last column of H) is not damped."""
        R = self.R[p]
        nq = len(self.quads)
        lam = 0.01 * self.reg * np.linalg.svd(R[:, :nq], compute_uv=False)[0]
        W = np.zeros((nq, R.shape[1]))
        W[:, :nq] = lam * np.eye(nq)
        return np.linalg.lstsq(np.vstack([R, W]), np.concatenate([rhs, np.zeros(nq)]), rcond=None)[0]

    def run(self, quad_seed, sext_seed, rms_q, rms_s, n_iter=8, tol=0.005):
        """Random quad shifts (rms_q um, seed quad_seed) and, if sext_seed, sextupole shifts (rms_s um,
        see sext_draw); then fit. Returns dict; the line is left in the matched state."""
        nq = len(self.quads)
        rq = np.random.default_rng(quad_seed).normal(0, rms_q, (nq, 2))
        rs = sext_draw(sext_seed, nq, len(self.sexts), rms_s) if sext_seed else np.zeros((len(self.sexts), 2))
        for k, v in self.base_knobs.items():
            self.line.vars[k] = v
        self.delta = 0.0
        set_shifts(self.line, self.sexts, self.base_s + rs * 1e-6)
        set_shifts(self.line, self.quads, self.base_q)
        o = self.orbit()
        nd = int(self.fit_delta)
        # unknowns: H = [quad x shifts (um), delta / DSTEP], V = quad y shifts (um)
        xh = self.solve("H", self.meas["H"] - o["H"] - self.R["H"][:, :nq] @ rq[:, 0])
        xv = self.solve("V", self.meas["V"] - o["V"] - self.R["V"] @ rq[:, 1])
        last = np.inf
        for it in range(n_iter):
            corr = np.column_stack([xh[:nq], xv])
            self.delta = float(xh[nq] * DSTEP) if nd else 0.0
            set_shifts(self.line, self.quads, self.base_q + (rq + corr) * 1e-6)
            self.match_optics()
            o = self.orbit()
            res = {p: self.meas[p] - o[p] for p in "HV"}
            rms = np.array([np.sqrt((res[p] ** 2).mean()) for p in "HV"])
            print(f"   it {it}: residual rms H {rms[0]:.3f}  V {rms[1]:.3f} mm, delta {self.delta:.2e}", flush=True)
            if last - rms.sum() < tol:
                break
            last = rms.sum()
            xh = self.solve("H", res["H"] + self.R["H"] @ xh)
            xv = self.solve("V", res["V"] + self.R["V"] @ xv)
        return dict(shift_q=rq + corr, random_q=rq, shift_s=rs, delta=self.delta, model=o, res=res)


# ---------------------------------------------------------------- coupling
def tune_difference_direction(line, delta=0.0, step=1e-6):
    """(dkqf, dkqd) per unit of d(Qx-Qy), at fixed Qx+Qy"""
    k0 = [line.vv["kqf0"], line.vv["kqd0"]]
    t0 = line.twiss4d(delta0=delta)
    J = []
    for i, k in enumerate(("kqf0", "kqd0")):
        line.vars[k] = k0[i] + step
        t = line.twiss4d(delta0=delta)
        line.vars[k] = k0[i]
        J.append([(t.qx - t0.qx) / step, (t.qy - t0.qy) / step])
    return np.linalg.solve(np.array(J).T, [0.5, -0.5])


def closest_tune_approach(line, direction, split, delta=0.0, n=9):
    """|C-| from a scan of Qx-Qy through the coupling resonance (main quads, Qx+Qy fixed):
    (Q1-Q2)^2 = a (d-d0)^2 + |C-|^2 fitted. split = Qx - Qy (fractional parts). Returns |C-|, d, |Q1-Q2|"""
    k0 = [line.vv["kqf0"], line.vv["kqd0"]]
    d = -split + np.linspace(-0.4, 0.4, n) * abs(split)
    dq = []
    for x in d:
        line.vars["kqf0"], line.vars["kqd0"] = k0[0] + direction[0] * x, k0[1] + direction[1] * x
        tw = line.twiss4d(delta0=delta)
        dq.append(abs(tw.qx % 1 - tw.qy % 1))
    line.vars["kqf0"], line.vars["kqd0"] = k0
    dq = np.array(dq)
    a, b, c = np.polyfit(d, dq**2, 2)
    return np.sqrt(max(c - b**2 / (4 * a), 0)), d, dq
