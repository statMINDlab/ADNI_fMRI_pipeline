#!/usr/bin/env python

import argparse
import glob
import json
import os
import pandas as pd
import numpy as np


def mriqc_exclude_column(iqm: pd.DataFrame) -> pd.Series:
    """Return a 0/1 exclude_mriqc Series from an MRIQC QC-flags table.

    Accepts the column ``exclude_mriqc`` directly, or derives it from the
    ``adni_outlier_pipeline.R`` outputs ``excluded_any`` (bool) / ``qc_status_any``
    ("excluded"/"included"), so the R QC table can be used without renaming.
    """
    if "exclude_mriqc" in iqm.columns:
        col = iqm["exclude_mriqc"]
    elif "excluded_any" in iqm.columns:
        col = iqm["excluded_any"]
    elif "qc_status_any" in iqm.columns:
        return (iqm["qc_status_any"].astype(str).str.strip().str.lower() == "excluded").astype(int)
    else:
        raise ValueError(
            "MRIQC outliers file must have one of: 'exclude_mriqc', 'excluded_any', "
            "'qc_status_any'.")

    def to01(v) -> int:
        return 1 if str(v).strip().lower() in ("1", "true", "yes", "excluded") else 0

    return col.map(to01).astype(int)


def compute_sitewise_euler_exclusion(euler_df):
    """
    Site-specific Euler-based exclusion.

    Expects columns:
      - 'sub'  : subject ID (e.g., 'sub-ADNI941S7074')
      - 'site' : site code (e.g., '941')
      - 'avg_en' : average Euler number (negative values)

    Returns:
      - euler_flags: pd.Series indexed by sub, True if subject should be excluded.
      - removed_subjects: list of subs to exclude.
    """
    tmp = (
        euler_df
        .groupby("sub", as_index=True)
        .agg({"avg_en": "mean", "site": "first"})
        .copy()
    )

    euler_nums = tmp["avg_en"].to_numpy(dtype=np.float32)
    site_series = tmp["site"].astype(str).copy()
    subjects = tmp.index.to_numpy()

    # Map site strings to integer codes (factorize is dtype-safe across pandas
    # versions; assigning ints into a string-dtype Series fails on newer pandas).
    codes, _ = pd.factorize(site_series)
    sites = codes.astype(np.int32)

    transformed = np.full_like(euler_nums, np.nan, dtype=np.float32)
    for site in np.unique(sites):
        mask = sites == site
        vals = euler_nums[mask]

        # only use negative Euler values
        neg_mask = vals < 0
        safe_vals = np.full_like(vals, np.nan, dtype=np.float32)
        safe_vals[neg_mask] = np.sqrt(-vals[neg_mask])

        med = np.nanmedian(safe_vals)
        transformed[mask] = safe_vals - med

    good_mask = np.logical_or(transformed <= 5, np.isnan(transformed))
    bad_mask = np.logical_not(good_mask)

    removed_subjects = list(subjects[bad_mask])

    euler_flags = pd.Series(False, index=subjects, name="exclude_euler")
    euler_flags.loc[removed_subjects] = True

    print(f"{len(removed_subjects)} subjects removed based on sitewise Euler.")
    return euler_flags, removed_subjects


def slice_timing_status(fmriprep_dir, sub, ses):
    """Return True/False from fMRIPrep's SliceTimingCorrected field, or None if unknown.

    Reads every *desc-preproc_bold.json of the session; the session counts as
    slice-time corrected only if all of them say SliceTimingCorrected: true.
    """
    js = glob.glob(os.path.join(fmriprep_dir, sub, ses, "func", "*desc-preproc_bold.json"))
    vals = []
    for j in js:
        try:
            with open(j) as f:
                v = json.load(f).get("SliceTimingCorrected")
        except (OSError, ValueError):
            continue
        if v is not None:
            vals.append(bool(v))
    return all(vals) if vals else None


def main():
    parser = argparse.ArgumentParser(
        description=("Combine motion (>= --min-minutes of data with FD_P <= --expected-fd-thresh) "
                     "+ sitewise Euler + MRIQC to derive final inclusion/exclusion.")
    )
    parser.add_argument(
        "--motion-summary",
        required=True,
        help="Path to motion_summary.tsv from summarize_motion_from_confounds.py",
    )
    parser.add_argument(
        "--euler-summary",
        required=True,
        help="Path to euler_summary.tsv from extract_euler_from_freesurfer_logs.py",
    )
    parser.add_argument(
        "--euler-outliers",
        default=None,
        help=("Session-level Euler outlier flags from euler_outliers.R (columns sub, ses, "
              "exclude_euler; SHASH lower-tail fit within manufacturer strata). If omitted, "
              "falls back to the legacy site-wise rule (deprecated)."),
    )
    parser.add_argument(
        "--iqm-outliers",
        default=None,
        help="Optional MRIQC outlier TSV with at least columns [sub, ses, exclude_mriqc].",
    )
    parser.add_argument(
        "--valid-sessions",
        default=None,
        help=(
            "Optional table with [sub, ses] listing the sessions that legitimately "
            "reached final QC (e.g. the sequential fMRIPrep survivors from "
            "collect_sample_sizes.py --dump-stage fmriprep). Motion-summary rows not "
            "in this list are dropped from BOTH output tables, since they were "
            "excluded at an earlier pipeline stage rather than at final QC."
        ),
    )
    parser.add_argument(
        "--min-minutes",
        type=float,
        default=5.0,
        help=("Exclude sessions with less than this many minutes of low-motion data "
              "after censoring frames with FD_P above the motion summary's fd_thresh "
              "(default: 5.0). Mean-FD outliers are already removed at the MRIQC step "
              "(bold_upper_fd_mean)."),
    )
    parser.add_argument(
        "--expected-fd-thresh",
        type=float,
        default=0.5,
        help=("FD_P censoring threshold (mm) the motion summary must have been built with "
              "(summarize_motion_from_confounds.py --fd-thresh). Default: 0.5."),
    )
    parser.add_argument(
        "--tr-table",
        default=None,
        help=("Optional table with sub/ses (or participant_id/ses_id) and TR in seconds, "
              "used when the motion summary has no 'tr' column (e.g. s6_mriqc/iqm_strata.csv)."),
    )
    parser.add_argument(
        "--fd-mean-thresh",
        type=float,
        default=None,
        help="Optional legacy rule: exclude runs with mean FD_P above this threshold (off by default).",
    )
    parser.add_argument(
        "--fd-prop-thresh",
        type=float,
        default=None,
        help="Optional legacy rule: exclude runs with > this proportion of censored frames (off by default).",
    )
    parser.add_argument(
        "--require-slice-timing",
        default=None,
        metavar="FMRIPREP_DIR",
        help=("Exclude sessions that fMRIPrep did not slice-time correct (SliceTimingCorrected "
              "false in the desc-preproc_bold.json sidecars under this fMRIPrep output folder)."),
    )
    parser.add_argument(
        "--slice-timing-pending",
        default=None,
        metavar="TSV",
        help=("sub/ses table of sessions queued for an fMRIPrep re-run with slice timing; "
              "with --require-slice-timing they are kept (not excluded) and listed as pending."),
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory to save included_sessions.tsv and excluded_sessions.tsv",
    )
    args = parser.parse_args()

    motion = pd.read_csv(args.motion_summary, sep="\t")
    euler = pd.read_csv(args.euler_summary, sep="\t")

    # ---- minutes of low-motion data after censoring ----
    if "fd_thresh" in motion.columns:
        used = motion["fd_thresh"].dropna().unique()
        if len(used) != 1 or not np.isclose(used[0], args.expected_fd_thresh):
            raise ValueError(
                f"motion summary was built with fd_thresh={list(used)}, expected "
                f"{args.expected_fd_thresh}. Re-run summarize_motion_from_confounds.py "
                f"--fd-thresh {args.expected_fd_thresh}.")
    else:
        print("[WARN] motion summary has no fd_thresh column; cannot verify it was built "
              f"with FD_P > {args.expected_fd_thresh}. Re-run summarize_motion_from_confounds.py.")
    if "tr" not in motion.columns or motion["tr"].isna().all():
        if args.tr_table is None:
            raise ValueError("motion summary has no TR; pass --tr-table (e.g. s6_mriqc/iqm_strata.csv).")
        sep = "\t" if os.path.splitext(args.tr_table)[1].lower() in (".tsv", ".tab") else ","
        trt = pd.read_csv(args.tr_table, sep=sep).rename(
            columns={"participant_id": "sub", "ses_id": "ses", "TR": "tr"})
        motion = motion.drop(columns=["tr"], errors="ignore").merge(
            trt[["sub", "ses", "tr"]].drop_duplicates(["sub", "ses"]), on=["sub", "ses"], how="left")
    if "minutes_low_motion" not in motion.columns or motion["minutes_low_motion"].isna().all():
        motion["n_low_motion_volumes"] = motion["n_volumes"] - motion["n_fd_p_over_thresh"]
        motion["minutes_low_motion"] = motion["n_low_motion_volumes"] * motion["tr"] / 60.0
    n_no_tr = motion["minutes_low_motion"].isna().sum()
    if n_no_tr:
        print(f"[WARN] {n_no_tr} session(s) without a TR: minimum-duration rule not applied to them.")

    # Restrict to the sequentially-valid universe (sessions that survived every
    # earlier stage) so final QC only ever includes/excludes sessions that
    # legitimately reached it. Leaked sessions are dropped, not marked excluded.
    if args.valid_sessions is not None:
        sep = "\t" if os.path.splitext(args.valid_sessions)[1].lower() in (".tsv", ".tab") else ","
        valid = pd.read_csv(args.valid_sessions, sep=sep)
        for col in ("sub", "ses"):
            if col not in valid.columns:
                raise ValueError(f"--valid-sessions file must have a '{col}' column.")
        valid_ids = valid[["sub", "ses"]].astype(str).drop_duplicates()
        before = len(motion)
        motion = motion.astype({"sub": str, "ses": str}).merge(
            valid_ids, on=["sub", "ses"], how="inner")
        print(f"Restricted to {len(motion)} of {before} motion rows via --valid-sessions "
              f"(dropped {before - len(motion)} sessions excluded at an earlier stage).")

    merged = motion.merge(
        euler[["sub", "ses", "site", "avg_en"]],
        on=["sub", "ses"],
        how="left",
    )
    if args.euler_outliers is not None:
        # Session-level flags (same SHASH method as the MRIQC IQMs)
        eo = pd.read_csv(args.euler_outliers, sep="\t")
        merged = merged.merge(eo[["sub", "ses", "euler_thresh", "exclude_euler"]],
                              on=["sub", "ses"], how="left")
        missing = merged["exclude_euler"].isna().sum()
        if missing:
            print(f"[WARN] {missing} session(s) have no Euler flag; treated as not excluded.")
        merged["exclude_euler"] = merged["exclude_euler"].fillna(0).astype(int)
        print(f"{int(merged['exclude_euler'].sum())} sessions flagged as Euler outliers "
              f"(from {args.euler_outliers}).")
    else:
        print("[WARN] --euler-outliers not given: using the legacy site-wise Euler rule "
              "(subject level). Run euler_outliers.R instead.")
        euler_flags, euler_removed = compute_sitewise_euler_exclusion(euler)
        merged["exclude_euler"] = merged["sub"].map(euler_flags).fillna(False).astype(int)

    # Optional MRIQC exclusions
    if args.iqm_outliers is not None and os.path.exists(args.iqm_outliers):
        iqm = pd.read_csv(args.iqm_outliers, sep="\t" if str(args.iqm_outliers).lower().endswith((".tsv", ".tab")) else ",")
        iqm["exclude_mriqc"] = mriqc_exclude_column(iqm)
        merged = merged.merge(
            iqm[["sub", "ses", "exclude_mriqc"]],
            on=["sub", "ses"],
            how="left",
        )
        merged["exclude_mriqc"] = merged["exclude_mriqc"].fillna(0).astype(int)
    else:
        merged["exclude_mriqc"] = 0

    # Optional: sessions without slice-timing correction
    if args.require_slice_timing is not None:
        st = [slice_timing_status(args.require_slice_timing, a, b)
              for a, b in zip(merged["sub"], merged["ses"], strict=True)]
        merged["slice_timing_corrected"] = pd.Series(st, index=merged.index, dtype=object)
        if args.slice_timing_pending is not None:
            pend = pd.read_csv(args.slice_timing_pending, sep="\t")[["sub", "ses"]].astype(str)
            key = set(zip(pend["sub"], pend["ses"], strict=True))
            is_p = [(a, b) in key for a, b in zip(merged["sub"].astype(str), merged["ses"].astype(str), strict=True)]
            merged["slice_timing_pending"] = is_p
            n_p = sum(p and v is False for p, v in zip(is_p, st, strict=True))
            merged["slice_timing_corrected"] = pd.Series(
                [None if p else v for p, v in zip(is_p, st, strict=True)], index=merged.index, dtype=object)
            print(f"{n_p} of them are pending an fMRIPrep re-run ({args.slice_timing_pending}) and are kept.")
        n_unknown = sum(v is None for v in st)
        print(f"{sum(v is False for v in st)} sessions without slice-timing correction "
              f"(from {args.require_slice_timing}).")
        if n_unknown:
            print(f"[WARN] {n_unknown} session(s) have no SliceTimingCorrected field; not excluded on this rule.")

    # Apply motion + Euler + MRIQC (+ slice-timing) exclusion rules
    reasons = []
    exclude_flags = []

    for _, row in merged.iterrows():
        row_reasons = []

        if pd.notna(row["minutes_low_motion"]) and row["minutes_low_motion"] < args.min_minutes:
            row_reasons.append(f"low_motion_minutes<{args.min_minutes:g}")

        if args.fd_mean_thresh is not None and row["mean_fd_p"] > args.fd_mean_thresh:
            row_reasons.append(f"mean_fd_p>{args.fd_mean_thresh}")

        if args.fd_prop_thresh is not None and row["prop_fd_p_over_thresh"] > args.fd_prop_thresh:
            row_reasons.append(f"prop_fd_p_over_thresh>{args.fd_prop_thresh}")

        if row["exclude_euler"] == 1:
            row_reasons.append("euler_outlier" if args.euler_outliers else "euler_site_outlier")

        if row["exclude_mriqc"] == 1:
            row_reasons.append("mriqc_outlier")

        if args.require_slice_timing is not None and row["slice_timing_corrected"] is False:
            row_reasons.append("no_slice_timing")

        if row_reasons:
            exclude_flags.append(1)
            reasons.append(";".join(row_reasons))
        else:
            exclude_flags.append(0)
            reasons.append("")

    merged["exclude"] = exclude_flags
    merged["exclude_reason"] = reasons

    os.makedirs(args.output_dir, exist_ok=True)

    included = merged[merged["exclude"] == 0].copy()
    excluded = merged[merged["exclude"] == 1].copy()

    included_path = os.path.join(args.output_dir, "included_sessions.tsv")
    excluded_path = os.path.join(args.output_dir, "excluded_sessions.tsv")

    included.to_csv(included_path, sep="\t", index=False)
    excluded.to_csv(excluded_path, sep="\t", index=False)

    print(f"Wrote {len(included)} included rows to {included_path}")
    print(f"Wrote {len(excluded)} excluded rows to {excluded_path}")


if __name__ == "__main__":
    main()
