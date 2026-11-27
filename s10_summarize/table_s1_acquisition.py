#!/usr/bin/env python
"""Supplementary Table S1: rs-fMRI acquisition parameters by ADNI phase,
manufacturer and acquisition type, for all downloaded sessions.

    python s10_summarize/table_s1_acquisition.py --manifest session_manifest.csv --out-dir paper_out
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import PHASE_LABEL, load_manifest, pd, write_table  # noqa: E402


def rng(s, fmt="{:g}"):
    s = pd.Series(s).dropna()
    return "–" if s.empty else f"{fmt.format(s.min())}–{fmt.format(s.max())}"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args(argv)
    m = load_manifest(a.manifest)
    m["acq"] = m["tr_group"].fillna("unknown")
    rows = []
    for (ph, man, acq), g in m.groupby([m["phase"].fillna("unknown"), m["manufacturer"].fillna("unknown"), "acq"]):
        tr = g["TR"].dropna()
        fa = g["flip_angle"].dropna()
        rows.append({
            "ADNI phase": PHASE_LABEL.get(ph, ph), "Manufacturer": man, "Acquisition": acq,
            "Sessions": len(g), "N": g["sub"].nunique(),
            "TR, s: median (range)": "–" if tr.empty else f"{tr.median():.3g} ({rng(tr, '{:.3g}')})",
            "Flip angle (°)": "–" if fa.empty else "/".join(f"{v:g}" for v in sorted(fa.round().unique())),
            "Volumes (range)": rng(g.get("n_volumes_nifti"), "{:.0f}"),
            "Retained sessions": int((g["status"] == "retained").sum()),
        })
    t = pd.DataFrame(rows)
    write_table(t, a.out_dir, "table_s1_acquisition", index=False)
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()
