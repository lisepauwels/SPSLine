"""
Per-date settings of the orbit model. A new date = one entry here + its orbit in measured_orbits/.

qx, qy  : tunes set that day;  xix, xiy : normalised chromaticity (dq = xi * q)
cminus  : measured |C-| and its error (closest tune approach); only the baseline date needs it
label   : name in the plots
case    : name of the cycles in bpm_framework/data/<date>/timestamp_table.csv used for the orbit
"""
DATES = {
    "20260526": dict(label="26 May", case="dpp_0", qx=20.13, qy=20.21, xix=0.45, xiy=0.40, cminus=None),
    "20260819": dict(label="19 Aug", case="static_instability", qx=20.13, qy=20.18, xix=0.55, xiy=0.55, cminus=(8.0e-3, 0.32e-3)),
    "20260824": dict(label="24 Aug", case="dpp_0", qx=20.13, qy=20.18, xix=0.55, xiy=0.60, cminus=None),
}
# the date whose measured |C-| fixes the quad rolls, applied unchanged to every other date
BASELINE = "20260819"
