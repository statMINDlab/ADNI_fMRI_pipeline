#!/usr/bin/env python
"""Supplementary Table S10: causes of the sessions dropped at the fMRIPrep
stage, for one or more processing passes (e.g. the first pass and after the
recovery re-runs).

Each input is the per-session table that s7_fmriprep/classify_fmriprep_drops.py
writes with --out (columns sub, ses, class), labelled PASS=PATH. Optionally,
--causes maps subject IDs to a cause found by inspection (TSV: sub, cause),
which then replaces the parser's label for that subject (e.g. "FreeSurfer
recon-all failed (session excluded)").

    python s10_summarize/table_s10_fmriprep_drops.py \\
        --pass "First pass=drops_first.tsv" "After re-runs=drops_final.tsv" --out-dir paper_out
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import pd, read_any, write_table  # noqa: E402

PRETTY = {
    "Inputs: no BOLD found": "No BOLD images found (session without BOLD)",
    "Nipype node crash (other)": "Workflow (node) crash",
    "SDC: PhaseEncodingDirection missing": "Missing PhaseEncodingDirection (SyN-SDC)",
    "FreeSurfer: recon-all failed": "FreeSurfer recon-all failed",
    "Resources: out of memory": "Out of memory",
    "unclassified": "Unclassified",
}


def label(c: str) -> str:
    c = str(c)
    if c.startswith("1. subject run failed: "):
        c = c.split(": ", 1)[1]
        if c.startswith("no tool output"):
            return "No output (job ended without a log message)"
        return PRETTY.get(c, c)
    return {"2. subject succeeded, no preprocessed BOLD for this session": "Run succeeded, session not processed",
            "3. preprocessed BOLD but no confounds": "No confounds file",
            "4. no fMRIPrep log for subject": "No fMRIPrep log"}.get(c, c)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pass", dest="passes", nargs="+", required=True, help='LABEL=PATH')
    ap.add_argument("--causes", default=None, help="optional TSV sub<TAB>cause overriding the parser label")
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args(argv)
    override = {}
    if a.causes:
        c = read_any(a.causes)
        override = dict(zip(c["sub"], c["cause"], strict=True))
    cols = {}
    for spec in a.passes:
        lab, path = spec.split("=", 1)
        d = read_any(path)
        d["cause"] = d["class"].map(label)
        d["cause"] = d["sub"].map(override).fillna(d["cause"])
        g = d.groupby("cause").agg(ses=("ses", "size"), sub=("sub", "nunique"))
        cols[(lab, "Sessions")] = g["ses"]
        cols[(lab, "Participants")] = g["sub"]
        cols[(lab, "Sessions")]["Total"] = len(d)
        cols[(lab, "Participants")]["Total"] = d["sub"].nunique()
    t = pd.DataFrame(cols).fillna(0).astype(int)
    first = list(cols)[0]
    t = pd.concat([t.drop(index="Total").sort_values(first, ascending=False), t.loc[["Total"]]])
    t.index.name = "Cause"
    t.columns = [f"{p}: {k}" for p, k in t.columns]
    write_table(t, a.out_dir, "table_s10_fmriprep_drops")
    print(t.to_string())


if __name__ == "__main__":
    main()
