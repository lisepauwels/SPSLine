"""
Per-date settings of the MD (copied from orbit-model/dates.py, 11 Dec 2026).

qx, qy   : tunes set that day;  xix, xiy : normalised chromaticity (dq = xi * q)
cminus   : measured |C-| and its error, None if not measured
A date not listed here gets DEFAULT.
"""
DEFAULT = dict(qx=20.13, qy=20.18, xix=0.505, xiy=0.35, cminus=None)

DATES = {
    "20260526": dict(qx=20.13, qy=20.21, xix=0.45, xiy=0.40, cminus=None),
    "20260819": dict(qx=20.13, qy=20.18, xix=0.55, xiy=0.55, cminus=(8.0e-3, 0.32e-3)),
    "20260824": dict(qx=20.13, qy=20.18, xix=0.55, xiy=0.60, cminus=None),
}


def settings(date):
    return DATES.get(date, DEFAULT)
