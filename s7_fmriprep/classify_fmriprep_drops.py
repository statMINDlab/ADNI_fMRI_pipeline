#!/usr/bin/env python3
"""
Classify the sessions dropped at the fMRIPrep stage of Table 4.

A session is "dropped at fMRIPrep" if it passed post-MRIQC QC but is absent from the
fMRIPrep-stage table (s8_final_qc/motion_summary.tsv, i.e. no usable confounds).
This is the same definition collect_sample_sizes.py uses, so the total matches Table 4.

Each dropped session is put in one class, using the subject's latest fMRIPrep log
(from parse_pipeline_logs.py, *_subjects.tsv) and what exists on disk:

  1. subject run failed            -> the failure category from the log
  2. subject run succeeded, but no preprocessed BOLD for this session
  3. preprocessed BOLD exists, but no confounds / motion summary
  4. no fMRIPrep log for the subject

Inputs:
  --postmriqc    TSV (sub, ses) of the post-MRIQC stage, from
                 python s8_final_qc/collect_sample_sizes.py --dump-stage postmriqc --dump-out postmriqc.tsv
  --fmriprep     s8_final_qc/motion_summary.tsv (needs sub/ses or participant_id/ses_id)
  --deriv        fMRIPrep derivatives directory (contains sub-*/ses-*/func/)
  --log-subjects fmriprep_logs_subjects.tsv from parse_pipeline_logs.py

Prints counts only (sessions and subjects per class); --out writes the per-session
table, which contains IDs and must stay local.
"""
import argparse
from pathlib import Path

import pandas as pd


def norm_sub(x: str) -> str:
    x = str(x).strip()
    return x if x.startswith("sub-") else "sub-" + x


def norm_ses(x: str) -> str:
    x = str(x).strip()
    return x if x.startswith("ses-") else "ses-" + x


def read_ids(path: str) -> pd.DataFrame:
    sep = "\t" if path.endswith((".tsv", ".txt")) else ","
    d = pd.read_csv(path, sep=sep, dtype=str)
    sub = next(c for c in ("sub", "participant_id", "subject") if c in d.columns)
    ses = next(c for c in ("ses", "ses_id", "session") if c in d.columns)
    return pd.DataFrame({"sub": d[sub].map(norm_sub), "ses": d[ses].map(norm_ses)}).drop_duplicates()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--postmriqc", required=True)
    ap.add_argument("--fmriprep", required=True)
    ap.add_argument("--deriv", required=True)
    ap.add_argument("--log-subjects", required=True)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    pm = read_ids(a.postmriqc)
    fp = read_ids(a.fmriprep)
    drop = pm.merge(fp, on=["sub", "ses"], how="left", indicator=True)
    drop = drop[drop._merge == "left_only"].drop(columns="_merge")

    logs = pd.read_csv(a.log_subjects, sep="\t", dtype=str)
    logs["sub"] = logs["subject"].map(norm_sub)
    logs = logs[["sub", "outcome", "failure_category"]]
    drop = drop.merge(logs, on="sub", how="left")

    deriv = Path(a.deriv)

    def classify(r):
        func = deriv / r["sub"] / r["ses"] / "func"
        has_bold = func.is_dir() and any(func.glob("*desc-preproc_bold*.nii*")) or (
            func.is_dir() and any(func.glob("*bold*.dtseries.nii")))
        has_conf = func.is_dir() and any(func.glob("*desc-confounds_timeseries.tsv"))
        if not isinstance(r["outcome"], str):
            return "4. no fMRIPrep log for subject"
        if r["outcome"] != "success":
            return "1. subject run failed: " + str(r["failure_category"])
        if not has_bold:
            return "2. subject succeeded, no preprocessed BOLD for this session"
        if not has_conf:
            return "3. preprocessed BOLD but no confounds"
        return "3b. outputs present but not in motion_summary (re-run s8 summary?)"

    drop["class"] = drop.apply(classify, axis=1)
    print(f"Post-MRIQC sessions: {len(pm)} ({pm['sub'].nunique()} subjects)")
    print(f"fMRIPrep-stage sessions among them: {len(pm) - len(drop)}")
    print(f"Dropped at fMRIPrep: {len(drop)} sessions ({drop['sub'].nunique()} subjects)\n")
    summ = drop.groupby("class").agg(sessions=("ses", "size"), subjects=("sub", "nunique"))
    print(summ.to_string())
    if a.out:
        drop.to_csv(a.out, sep="\t", index=False)
        print(f"\nPer-session table (contains IDs, keep local): {a.out}")


if __name__ == "__main__":
    main()
