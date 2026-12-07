#!/usr/bin/env python
"""Check that every included session's T1w and BOLD were converted from DICOM.

Clinica records, for each subject and visit, the ADNI image it chose to convert
(`conversion_info/v*/t1_paths.tsv` and `fmri_paths.tsv`). An image downloaded
from ADNI as a preprocessed NIfTI (e.g. "MT1; GradWarp; N3m" or "Scaled" T1s)
shows up there with `Is_Dicom`/`Original` = False and a `Path` that points at a
.nii file rather than a DICOM folder. This script:

1. reads those tables with the same rule as create_mastersheet (newest v*
   batch per Subject_ID + VISCODE),
2. keeps the sessions in the final inclusion table,
3. reports, per modality, how many were converted from DICOM originals, and
4. cross-checks the BIDS sidecars: a dcm2niix conversion leaves
   "ConversionSoftware": "dcm2niix" in the JSON; a copied NIfTI does not.

Only counts are printed. Session-level rows go to --out (keep it local: it has IDs).

    python s5_post_clinica_qc/check_source_format.py \
        --included s8_final_qc/included_sessions.tsv \
        --conversion-info $ADNI_BASE/rawdata/conversion_info \
        --bids-dir $ADNI_BASE/rawdata --out ~/source_format_check.tsv
"""
import argparse
import glob
import json
import os
import re

import pandas as pd

MODALITIES = {"T1w": "t1_paths.tsv", "BOLD": "fmri_paths.tsv"}


def to_ses(viscode):
    v = str(viscode).strip().lower()
    if v in ("bl", "sc", "scmri"):
        return "ses-M000"
    m = re.search(r"m(\d+)", v)
    return f"ses-M{int(m.group(1)):03d}" if m else f"ses-{v.upper()}"


def as_bool(x):
    if pd.isna(x):
        return pd.NA
    return str(x).strip().lower() in ("true", "1", "yes", "t")


def load_conversion(conv_dir, fname):
    dfs = []
    for vdir in sorted(os.listdir(conv_dir)):
        p = os.path.join(conv_dir, vdir, fname)
        if vdir.startswith("v") and os.path.isfile(p):
            d = pd.read_csv(p, sep="\t", dtype=str)
            d["source_version"] = vdir
            dfs.append(d)
    if not dfs:
        raise SystemExit(f"no {fname} under {conv_dir}/v*/")
    df = pd.concat(dfs, ignore_index=True)
    df = df[df["Subject_ID"].astype(str).str.strip() != "Subject_ID"]
    df = df[df["Path"].notna() & (df["Path"].str.strip() != "")]
    df["_v"] = df["source_version"].str.extract(r"v(\d+)", expand=False).astype(int)
    df = df.sort_values("_v", ascending=False).drop_duplicates(["Subject_ID", "VISCODE"]).drop(columns="_v")
    df["sub"] = "sub-ADNI" + df["Subject_ID"].str.replace("_", "", regex=False)
    df["ses"] = df["VISCODE"].map(to_ses)
    p = df["Path"].str.strip().str.lower()
    df["path_is_nifti"] = p.str.endswith((".nii", ".nii.gz", ".img", ".hdr"))
    for c in ("Is_Dicom", "Original"):
        df[c] = df[c].map(as_bool) if c in df.columns else pd.NA
    return df


def sidecar_software(bids_dir, sub, ses, modality):
    folder, pat = ("anat", "*_T1w.json") if modality == "T1w" else ("func", "*task-rest*_bold.json")
    js = sorted(glob.glob(os.path.join(bids_dir, sub, ses, folder, pat)))
    if not js:
        return "no_json"
    try:
        with open(js[0]) as f:
            sw = json.load(f).get("ConversionSoftware")
    except (OSError, ValueError):
        return "unreadable_json"
    return str(sw) if sw else "no_ConversionSoftware"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--included", required=True, help="final inclusion table with sub, ses columns")
    ap.add_argument("--conversion-info", required=True, help="Clinica conversion_info directory (contains v*/)")
    ap.add_argument("--bids-dir", required=True, help="Clinica BIDS root (rawdata)")
    ap.add_argument("--out", required=True, help="session-level TSV (has IDs; keep it local)")
    a = ap.parse_args()

    sep = "\t" if a.included.endswith((".tsv", ".tab")) else ","
    inc = pd.read_csv(a.included, sep=sep, dtype=str)
    inc = inc.rename(columns={"participant_id": "sub", "ses_id": "ses"})[["sub", "ses"]].drop_duplicates()
    print(f"Included sessions: {len(inc)} ({inc['sub'].nunique()} participants)\n")

    rows = []
    for mod, fname in MODALITIES.items():
        conv = load_conversion(a.conversion_info, fname)
        keep = ["sub", "ses", "Sequence", "Is_Dicom", "Original", "path_is_nifti", "source_version"]
        m = inc.merge(conv[[c for c in keep if c in conv.columns]], on=["sub", "ses"], how="left", indicator=True)
        m["modality"] = mod
        m["in_conversion_info"] = m.pop("_merge") == "both"
        m["sidecar_software"] = [sidecar_software(a.bids_dir, s, e, mod) for s, e in zip(m["sub"], m["ses"], strict=True)]
        dicom = m["in_conversion_info"] & ~m["path_is_nifti"].fillna(False).astype(bool) & (m["Is_Dicom"].fillna(True) != False)  # noqa: E712
        m["from_dicom"] = dicom
        rows.append(m)

        n = len(m)
        print(f"== {mod} ==")
        print(f"  found in conversion_info:        {int(m['in_conversion_info'].sum())} / {n}")
        print(f"  Path points to a NIfTI file:      {int(m['path_is_nifti'].fillna(False).astype(bool).sum())}")
        for c in ("Is_Dicom", "Original"):
            if m[c].notna().any():
                vc = m[c].astype("string").fillna("missing").value_counts().to_dict()
                print(f"  {c:<32} {vc}")
            else:
                print(f"  {c:<32} column not in {fname}")
        print(f"  BIDS JSON ConversionSoftware:     {m['sidecar_software'].value_counts().to_dict()}")
        bad = m[~m["from_dicom"]]
        print(f"  => converted from DICOM: {int(dicom.sum())} / {n}; not from DICOM or unknown: {len(bad)}")
        if len(bad) and "Sequence" in bad.columns:
            print("     Sequence of those:", bad["Sequence"].fillna("(not in conversion_info)").value_counts().head(10).to_dict())
        print()

    out = pd.concat(rows, ignore_index=True)
    out.to_csv(os.path.expanduser(a.out), sep="\t", index=False)
    print(f"Session-level table (has IDs, keep local): {a.out}")


if __name__ == "__main__":
    main()
