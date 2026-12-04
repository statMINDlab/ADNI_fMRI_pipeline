#!/usr/bin/env python
"""Build the session-level manifest: one row per downloaded rs-fMRI session.

For every session in the Step-5 mastersheet the manifest records where it left
the pipeline (the same sequential stages as Table 4), why, and the values and
flags a user needs to model or exclude it:

  * identifiers and acquisition: sub, ses, Subject_ID, VISCODE, Image_ID, site,
    ADNI phase, scan date, manufacturer, scanner model, acquisition stratum,
    TR (as used by the pipeline) and the DICOM TR, flip angle, number of volumes;
  * provenance flags: ``tr_corrected`` (TR set from the DICOM header by
    s4_clinica/fix_tr_from_dicom.py), ``slice_timing_source`` (``dicom`` for
    Siemens/GE, ``nfq_table`` / ``imputed_standard`` / ``none`` for Philips),
    ``sdc`` (``syn`` or ``none``, from --no-syn-subjects);
  * QC values: MRIQC outlier flags, motion summary, minutes of low-motion
    data, Euler number and its outlier flag;
  * clinical context: diagnosis at the nearest DXSUM visit and the number of
    days between scan and that visit (optional --dxsum);
  * ``excluded_at`` (first stage the session is missing from), ``status``
    and ``exclusion_reason``.

Stages come from the sequential id-sets written by
s8_final_qc/collect_sample_sizes.py, so the manifest reproduces Table 4 by
construction. Write them once:

    for s in start clinica postclinica mriqc postmriqc fmriprep final; do
      python s8_final_qc/collect_sample_sizes.py --print-only --dump-stage $s --dump-out stages/$s.tsv
    done

Then:

    python s9_clinical_imaging_merge/build_session_manifest.py \\
        --stage-dir stages \\
        --mastersheet <anchor_plus_dicom_nifti_struct.csv> \\
        --strata s6_mriqc/iqm_strata.csv \\
        --iqms s6_mriqc/all_IQMs_with_QC_flags_clean.csv \\
        --motion s8_final_qc/motion_summary.tsv \\
        --euler-outliers s8_final_qc/euler_outliers.tsv \\
        --excluded s8_final_qc/excluded_sessions.tsv \\
        --bids-dir <BIDS root> --no-syn-subjects <subjects run without SyN-SDC> \\
        --dxsum <DXSUM.csv> --out session_manifest.csv

The output contains ADNI identifiers and clinical information: keep it with the
ADNI data, never in version control.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

STAGES = [  # (id-set file, label for sessions missing from it)
    ("start", None),
    ("clinica", "BIDS conversion (Clinica)"),
    ("postclinica", "Post-Clinica QC"),
    ("mriqc", "MRIQC (no IQMs)"),
    ("postmriqc", "Post-MRIQC QC"),
    ("fmriprep", "fMRIPrep"),
    ("final", "Final QC"),
]
DX_CODES = {1: "CN", 2: "MCI", 3: "AD"}


def read_any(path, **kw) -> pd.DataFrame:
    p = str(path)
    sep = "\t" if p.lower().endswith((".tsv", ".tab")) else ","
    return pd.read_csv(p, sep=sep, low_memory=False, encoding="utf-8-sig", **kw)


def ses_from_viscode(v):
    if v in ("bl", "sc"):
        return "ses-M000"
    m = re.match(r"m(\d+)$", str(v))
    return f"ses-M{int(m.group(1)):03d}" if m else np.nan


def phase_from_visit(visit):
    v = str(visit)
    if v.startswith(("ADNI3", "ADNI Screening")):
        return "ADNI3"
    if v.startswith("ADNI2"):
        return "ADNI2"
    if v.startswith(("ADNIGO", "ADNI1/GO")):
        return "ADNIGO"
    return np.nan


def load_mastersheet(path) -> pd.DataFrame:
    m = read_any(path)
    m = m[m["Subject_ID"] != "Subject_ID"].copy()  # stray repeated header rows
    m["sub"] = "sub-ADNI" + m["Subject_ID"].astype(str).str.replace("_", "", regex=False)
    m["ses"] = m["NIfTI_path"].astype(str).str.extract(r"/(ses-M\d+)/")[0]
    m["ses"] = m["ses"].fillna(m["VISCODE"].map(ses_from_viscode))
    out = pd.DataFrame({
        "sub": m["sub"], "ses": m["ses"], "Subject_ID": m["Subject_ID"],
        "VISCODE": m.get("VISCODE"), "Image_ID": m.get("Image_ID"),
        "site": m["Subject_ID"].astype(str).str[:3],
        "phase": m.get("Visit", pd.Series(index=m.index, dtype=object)).map(phase_from_visit),
        "scan_date": pd.to_datetime(m.get("Scan_Date"), errors="coerce"),
        "scanner_model": m.get("json_ManufacturersModelName"),
        "manufacturer": m.get("json_Manufacturer", pd.Series(index=m.index, dtype=object)).fillna(
            m.get("dicom_Manufacturer", pd.Series(index=m.index, dtype=object)).astype(str).str.split().str[0]
            .str.title().replace({"Ge": "GE", "Nan": np.nan})),
        "TR": pd.to_numeric(m.get("json_RepetitionTime"), errors="coerce"),
        "TR_dicom": pd.to_numeric(m.get("dicom_RepetitionTime"), errors="coerce") / 1000.0,
        "flip_angle": pd.to_numeric(m.get("json_FlipAngle"), errors="coerce"),
        "n_volumes_nifti": m.get("nifti_dim", pd.Series(index=m.index, dtype=object)).astype(str)
            .str.extract(r"^\[?\s*\d+\s*,\s*\d+\s*,\s*\d+\s*,\s*\d+\s*,\s*(\d+)")[0].astype(float),
        "bold_json": m["NIfTI_path"].astype(str).str.replace(r"\.nii(\.gz)?$", ".json", regex=True),
    })
    # the JSON TR is what the pipeline used; fall back to the DICOM TR for sessions without a JSON
    out["TR"] = out["TR"].fillna(out["TR_dicom"])
    return out.drop_duplicates(["sub", "ses"])


def stage_columns(df: pd.DataFrame, stage_dir: Path) -> pd.DataFrame:
    keys = list(zip(df["sub"], df["ses"], strict=True))
    excluded_at = pd.Series([None] * len(df), index=df.index, dtype=object)
    for name, label in STAGES:
        f = stage_dir / f"{name}.tsv"
        if not f.exists():
            raise FileNotFoundError(f"missing stage id-set {f} (see the docstring)")
        ids = set(map(tuple, read_any(f)[["sub", "ses"]].astype(str).values))
        if label is None:
            missing = [k not in ids for k in keys]
            if any(missing):
                print(f"[WARN] {sum(missing)} mastersheet session(s) are not in {f}; "
                      "labelled 'not in start set'.")
            excluded_at[pd.Series(missing, index=df.index) & excluded_at.isna()] = "not in start set"
            continue
        gone = pd.Series([k not in ids for k in keys], index=df.index)
        excluded_at[gone & excluded_at.isna()] = label
    df["excluded_at"] = excluded_at.fillna("retained")
    df["status"] = np.where(df["excluded_at"].eq("retained"), "retained", "excluded")
    return df


def sidecar_flags(df: pd.DataFrame, bids_dir: str | None) -> pd.DataFrame:
    """slice_timing_source and tr_corrected from the current BIDS sidecars."""
    st, trc = [], []
    for path, man in zip(df["bold_json"], df["manufacturer"], strict=True):
        p = Path(path)
        if bids_dir:
            m = re.search(r"(sub-[^/]+/ses-[^/]+/func/[^/]+\.json)$", str(path))
            if m:
                p = Path(bids_dir) / m.group(1)
        try:
            d = json.loads(p.read_text())
        except (OSError, ValueError):
            st.append(np.nan); trc.append(np.nan); continue
        src = str(d.get("SliceTimingSource", ""))
        if not d.get("SliceTiming"):
            st.append("none")
        elif src.startswith("imputed"):
            st.append("imputed_standard")
        elif man == "Philips":
            st.append("nfq_table")
        else:
            st.append("dicom")
        trc.append(bool(d.get("RepetitionTimeSource")))
    df["slice_timing_source"] = st
    df["tr_corrected"] = trc
    return df


def match_dx(df: pd.DataFrame, dxsum_path, max_days: int) -> pd.DataFrame:
    dx = read_any(dxsum_path)[["PTID", "EXAMDATE", "DIAGNOSIS"]].copy()
    dx["EXAMDATE"] = pd.to_datetime(dx["EXAMDATE"], errors="coerce")
    dx = dx.dropna(subset=["EXAMDATE", "DIAGNOSIS"])
    dx = dx[dx["DIAGNOSIS"].isin(DX_CODES)]
    groups = {k: g for k, g in dx.groupby("PTID")}
    grp, days, near = [], [], []
    for ptid, date in zip(df["Subject_ID"], df["scan_date"], strict=True):
        g = groups.get(ptid)
        if g is None or pd.isna(date):
            grp.append(np.nan); days.append(np.nan); near.append(np.nan); continue
        diff = (g["EXAMDATE"] - date).dt.days
        i = diff.abs().idxmin()
        d = int(diff.loc[i])
        days.append(d)
        near.append(DX_CODES[int(g.loc[i, "DIAGNOSIS"])])
        grp.append(near[-1] if abs(d) <= max_days else np.nan)
    df["diagnosis"] = grp            # nearest DXSUM visit within --dx-window days
    df["diagnosis_nearest"] = near   # nearest DXSUM visit, any distance
    df["dx_days_from_scan"] = days
    return df


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage-dir", required=True, type=Path)
    ap.add_argument("--mastersheet", required=True)
    ap.add_argument("--strata", required=True, help="s6_mriqc/iqm_strata.csv")
    ap.add_argument("--iqms", default=None, help="all_IQMs_with_QC_flags_clean.csv")
    ap.add_argument("--motion", default=None, help="motion_summary.tsv")
    ap.add_argument("--euler-outliers", default=None, help="euler_outliers.tsv")
    ap.add_argument("--excluded", default=None, help="final-QC excluded_sessions.tsv")
    ap.add_argument("--bids-dir", default=None,
                    help="BIDS root, to read SliceTiming/SliceTimingSource/RepetitionTimeSource")
    ap.add_argument("--no-syn-subjects", default=None,
                    help="text file, one BIDS subject per line, preprocessed without SyN-SDC")
    ap.add_argument("--dxsum", default=None)
    ap.add_argument("--dx-window", type=int, default=180)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    df = load_mastersheet(a.mastersheet)
    st = read_any(a.strata).rename(columns={"participant_id": "sub", "ses_id": "ses"})
    keep = [c for c in ("manufacturer", "acquisition", "stratum_bold", "stratum_t1") if c in st.columns]
    df = df.merge(st[["sub", "ses"] + keep].drop_duplicates(["sub", "ses"]), on=["sub", "ses"], how="left",
                  suffixes=("", "_strata"))
    if "manufacturer_strata" in df:
        df["manufacturer"] = df["manufacturer_strata"].fillna(df["manufacturer"])
        df = df.drop(columns=["manufacturer_strata"])
    df["tr_group"] = np.select([df["TR"].between(0.5, 1.0), df["TR"].between(2.9, 3.1)],
                               ["multiband", "single-band"], default="other TR")
    df.loc[df["TR"].isna(), "tr_group"] = np.nan
    df = stage_columns(df, a.stage_dir)
    df = sidecar_flags(df, a.bids_dir)

    if a.no_syn_subjects:
        nosyn = {ln.strip() for ln in Path(a.no_syn_subjects).read_text().splitlines() if ln.strip()}
        reached = df["excluded_at"].isin(["Final QC", "retained"])
        df["sdc"] = pd.Series(np.where(df["sub"].isin(nosyn), "none", "syn"), index=df.index).where(reached)

    reasons = pd.Series([""] * len(df), index=df.index, dtype=object)
    if a.iqms:
        iq = read_any(a.iqms)
        flags = [c for c in iq.columns if c.startswith("excluded_") and c != "excluded_any"]
        fdcol = next((c for c in ("bold_upper_fd_mean", "fd_mean", "bold_fd_mean", "fd_mean_bold") if c in iq.columns), None)
        keep = flags + ([fdcol] if fdcol else [])
        df = df.merge(iq[["sub", "ses"] + keep].drop_duplicates(["sub", "ses"]), on=["sub", "ses"], how="left")
        if fdcol:  # MRIQC mean FD (unfiltered, lag 1), for sessions with MRIQC output
            df = df.rename(columns={fdcol: "mriqc_fd_mean"})
        why = df[flags].fillna(False).astype(bool).apply(
            lambda r: ";".join(c.replace("excluded_", "mriqc_") for c in flags if r[c]), axis=1)
        reasons = reasons.mask(df["excluded_at"].eq("Post-MRIQC QC"), why)
    if a.motion:
        mo = read_any(a.motion)
        cols = [c for c in ("n_volumes", "mean_fd_p", "prop_fd_p_over_thresh", "mean_dvars") if c in mo.columns]
        df = df.merge(mo[["sub", "ses"] + cols].drop_duplicates(["sub", "ses"]), on=["sub", "ses"], how="left")
    if a.euler_outliers:
        eo = read_any(a.euler_outliers)
        df = df.merge(eo[["sub", "ses", "avg_en", "exclude_euler"]].drop_duplicates(["sub", "ses"]),
                      on=["sub", "ses"], how="left")
    if a.excluded:
        ex = read_any(a.excluded)
        extra = [c for c in ("minutes_low_motion", "exclude_reason") if c in ex.columns]
        df = df.merge(ex[["sub", "ses"] + extra].drop_duplicates(["sub", "ses"]), on=["sub", "ses"], how="left")
        if "exclude_reason" in df:
            reasons = reasons.mask(df["excluded_at"].eq("Final QC"), df["exclude_reason"].fillna(""))
            df = df.drop(columns=["exclude_reason"])
    df["exclusion_reason"] = reasons
    if a.dxsum:
        df = match_dx(df, a.dxsum, a.dx_window)

    df = df.drop(columns=["bold_json"])
    df.to_csv(a.out, index=False)

    # summary (counts only): compare with Table 4
    print(f"Sessions: {len(df)} | participants: {df['sub'].nunique()}")
    rem = df
    for _, label in STAGES[1:]:
        d = rem["excluded_at"].eq(label)
        rem = rem[~d]
        print(f"  {label:<28} dropped {int(d.sum()):>5}   remaining {rem['sub'].nunique():>5} / {len(rem):>5}")
    ret = df[df["status"].eq("retained")]
    print("Retained sessions by slice_timing_source:", ret["slice_timing_source"].value_counts(dropna=False).to_dict())
    if "sdc" in df:
        print("Retained sessions by sdc:", ret["sdc"].value_counts(dropna=False).to_dict())
    print("Retained sessions with tr_corrected:", int(ret["tr_corrected"].fillna(False).astype(bool).sum()))
    print("Saved (contains IDs; keep out of git):", a.out)


if __name__ == "__main__":
    main()
