from __future__ import annotations

from pathlib import Path

import xtrack as xt


ROOT = Path(__file__).resolve().parent
SEQ = ROOT / "external" / "acc-models-sps" / "sps.seq"
STRENGTHS = ROOT / "external" / "acc-models-sps" / "strengths" / "lhc_q20.str"

env = xt.load([str(SEQ), str(STRENGTHS)])
print(f"Loaded environment from {SEQ.name} and {STRENGTHS.name}")
