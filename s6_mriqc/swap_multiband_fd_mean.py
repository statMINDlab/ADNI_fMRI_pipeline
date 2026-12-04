#!/usr/bin/env python
"""Replace MRIQC's mean FD for multiband runs with lagged, respiratory-filtered FD.

MRIQC computes framewise displacement frame to frame (lag 1) from unfiltered
realignment parameters. In multiband data (TR = 0.607 s) this FD is inflated by
apparent motion at the respiratory frequency and is not on the scale of FD at
TR = 3 s. Before the IQM outlier step (adni_outlier_pipeline.R), this script
replaces `fd_mean` for multiband sessions with the mean of the lagged, filtered
FD from s8_final_qc/summarize_motion_fmriscrub.R (column mean_fd_p). Single-band
values are left as MRIQC computed them. The original value is kept in
`fd_mean_mriqc`.

    python s6_mriqc/swap_multiband_fd_mean.py \
        --group-bold /path/to/group_bold_full.tsv \
        --motion s8_final_qc/motion_fmriscrub/motion_summary.tsv \
        --strata s6_mriqc/iqm_strata.csv \
        --out /path/to/group_bold_full_mbfd.tsv

Then run adni_outlier_pipeline.R with --bold-tsv pointing to the new table.
"""
import argparse
import sys

import pandas as pd


def ids(df):
    """sub-/ses- labels from participant_id/ses_id, sub/ses or bids_name."""
    if {"participant_id", "ses_id"} <= set(df.columns):
        s, e = df["participant_id"].astype(str), df["ses_id"].astype(str)
    elif {"sub", "ses"} <= set(df.columns):
        s, e = df["sub"].astype(str), df["ses"].astype(str)
    elif "bids_name" in df.columns:
        s = df["bids_name"].str.extract(r"(sub-[^_]+)")[0]
        e = df["bids_name"].str.extract(r"(ses-[^_]+)")[0]
    else:
        sys.exit("no ID columns (participant_id/ses_id, sub/ses or bids_name)")
    s = s.where(s.str.startswith("sub-"), "sub-" + s)
    e = e.where(e.str.startswith("ses-"), "ses-" + e)
    return s, e


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--group-bold", required=True)
    ap.add_argument("--motion", required=True, help="motion_summary.tsv from summarize_motion_fmriscrub.R")
    ap.add_argument("--strata", required=True, help="iqm_strata.csv (stratum_bold column)")
    ap.add_argument("--fd-col", default="fd_mean")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    gb = pd.read_csv(a.group_bold, sep="\t")
    if a.fd_col not in gb.columns:
        sys.exit(f"{a.fd_col} not in {a.group_bold}; columns with fd: {[c for c in gb.columns if 'fd' in c.lower()]}")
    gb["_sub"], gb["_ses"] = ids(gb)

    st = pd.read_csv(a.strata, sep="," if a.strata.endswith(".csv") else "\t")
    st["_sub"], st["_ses"] = ids(st)
    mb = set(zip(*[st.loc[st["stratum_bold"] == "multiband", c] for c in ("_sub", "_ses")], strict=True))

    mo = pd.read_csv(a.motion, sep="\t")
    mo["_sub"], mo["_ses"] = ids(mo)
    if "fd_lag" in mo.columns:
        mo = mo[mo["fd_resp_filtered"].astype(str).str.lower().isin(["true", "1"])]
    fd = mo.groupby(["_sub", "_ses"])["mean_fd_p"].mean()

    is_mb = [(s, e) in mb for s, e in zip(gb["_sub"], gb["_ses"], strict=True)]
    new = [fd.get((s, e)) for s, e in zip(gb["_sub"], gb["_ses"], strict=True)]
    gb["fd_mean_mriqc"] = gb[a.fd_col]
    n_mb = sum(is_mb)
    n_swap = 0
    for i, (m, v) in enumerate(zip(is_mb, new, strict=True)):
        if m and v is not None and pd.notna(v):
            gb.iat[i, gb.columns.get_loc(a.fd_col)] = v
            n_swap += 1
    gb = gb.drop(columns=["_sub", "_ses"])
    gb.to_csv(a.out, sep="\t", index=False)

    sw = pd.Series(is_mb)
    print(f"multiband rows: {n_mb} | fd_mean replaced: {n_swap} | left as MRIQC (no fMRIscrub FD): {n_mb - n_swap}")
    print(f"multiband mean of fd_mean: MRIQC {gb.loc[sw.values, 'fd_mean_mriqc'].mean():.3f} mm -> "
          f"lagged/filtered {gb.loc[sw.values, a.fd_col].mean():.3f} mm")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
