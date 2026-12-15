"""
Step 0b: corrector strengths of a case from LSA, into the bpms repository (cases.json 'correctors' folder).

Runs lsa_framework/fetch_lsa_settings.py (bpms repository) on the timestamp table of the case: the RDH/RDV
settings of the cycle as they were at each shot. Needs pjlsa, i.e. the CERN technical network
(see lsa_framework/README.md). Optional: if the folder is already there (fetched before, or copied back from the
technical network), nothing is fetched and the case is only summarised; step 1 reads that folder.

    python step0b_correctors.py 20251010_no_corr              # summary if fetched, else the command to run
    python step0b_correctors.py 20251010_no_corr --fetch      # fetch (technical network), unless already there
    python step0b_correctors.py 20251010_no_corr --fetch --force

Output: <bpms>/data/<date>/<case>/lsa/ (index.csv, summary.csv, sets/)
"""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

import common as C


def summary(cs, folder):
    k, origin = C.read_correctors(folder, cs["t_inj_ms"], cs.get("names"), cs.get("lsa_shot", "last"))
    h = [v for n, v in k.items() if n.startswith("rdh")]
    v = [v for n, v in k.items() if n.startswith("rdv")]
    print(f"{cs['name']}: {folder}")
    print(f"   set {origin['set']} ({cs.get('lsa_shot', 'last')} shot {origin['shot']}, {origin['shot_time_utc']}), "
          f"cycle {origin['cycle']}")
    print(f"   {len(k)} correctors at {cs['t_inj_ms']:g} ms: {sum(x != 0 for x in h)} H / {sum(x != 0 for x in v)} V "
          f"non-zero, rms H {pd.Series(h).std() * 1e6:.1f} / V {pd.Series(v).std() * 1e6:.1f} urad")
    if origin["n_sets_among_shots"] > 1:
        print(f"   note: {origin['n_sets_among_shots']} different sets among the shots of the case")


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("case", help="case of cases.json")
    a.add_argument("--fetch", action="store_true", help="fetch from LSA (technical network) if not there yet")
    a.add_argument("--force", action="store_true", help="with --fetch: fetch again even if the folder exists")
    a.add_argument("--server", default="sps", help="pjlsa server: sps (technical network) or gpn")
    args = a.parse_args()

    cs = C.case(args.case)
    folder, table = cs.get("correctors"), cs.get("table")
    if folder is None or folder.suffix == ".csv":
        raise SystemExit(f"{args.case}: correctors in cases.json is {folder}, not an LSA folder: nothing to fetch")
    script = C.bpms_data().parent / "lsa_framework" / "fetch_lsa_settings.py"
    cmd = [sys.executable, str(script), "--table", str(table), "--out", str(folder), "--server", args.server]

    if (folder / "index.csv").exists() and not args.force:
        summary(cs, folder)
        return
    if not args.fetch:
        raise SystemExit(f"{args.case}: no corrector settings in {folder}.\nFetch them on the technical network "
                         f"(lsa_framework/README.md):\n   python {script.name} --table {table} --out {folder}\n"
                         f"or here with --fetch if this machine has LSA access; or give step 1 --correctors FILE.")
    try:
        import pjlsa  # noqa: F401
    except ImportError:
        raise SystemExit("pjlsa not installed: run on the technical network, see lsa_framework/README.md")
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    summary(cs, folder)


if __name__ == "__main__":
    main()
