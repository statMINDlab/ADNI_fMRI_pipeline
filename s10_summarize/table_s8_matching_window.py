#!/usr/bin/env python
"""Supplementary Table S8: clinical–imaging matching with two windows, by
diagnosis at the imaging visit.

Inputs are the per-session matched tables that
s9_clinical_imaging_merge/adni_swimlane_clinical.py writes for each window
(columns sub, ses, dx, matched, clin_days_diff). Give them as WINDOW=PATH.

    python s10_summarize/table_s8_matching_window.py \\
        --matched 180=merged_sessions_180d.csv 90=merged_sessions_90d.csv --out-dir paper_out
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DX_ORDER, pd, read_any, write_table  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--matched", nargs="+", required=True, help="WINDOW=PATH, e.g. 180=merged_180.csv")
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args(argv)
    rows = []
    for spec in a.matched:
        win, path = spec.split("=", 1)
        d = read_any(path).drop_duplicates(["sub", "ses"])
        d["matched"] = d["matched"].astype(str).str.lower().eq("true")
        for g in ["Total"] + DX_ORDER:
            x = d if g == "Total" else d[d["dx"] == g]
            gap = x.loc[x["matched"], "clin_days_diff"].abs()
            rows.append({"Window": f"{win} days", "Group": g, "Sessions": len(x),
                         "Matched": int(x["matched"].sum()), "Unmatched": int((~x["matched"]).sum()),
                         "Median gap (d)": f"{gap.median():.0f}" if len(gap) else "–",
                         "95th pct (d)": f"{gap.quantile(.95):.0f}" if len(gap) else "–",
                         "Max (d)": f"{gap.max():.0f}" if len(gap) else "–",
                         "Same day": int((gap == 0).sum()), "< 1 week": int((gap < 7).sum())})
    t = pd.DataFrame(rows)
    write_table(t, a.out_dir, "table_s8_matching_window", index=False)
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()
