#!/usr/bin/env python3
r"""
Check that sessions repaired by fix_tr_from_dicom.py really were acquired with the
DICOM TR (about 3 s) and not with an effective TR of about 6 s.

The converted NIfTI/JSON of some ADNI 2 Philips BOLD series report a TR of about
6.02 s while the DICOM header reports 3.0 s. If the scanner had acquired the slices
in two packages, the DICOM could still say 3 s while each volume took 6 s. This
script measures the effective TR directly from the acquisition times stored in the
DICOM files (time between consecutive volumes) and compares the repaired sessions
with a random reference set of Philips sessions whose converted TR is about 3 s.
It also reports the number of slices, number of volumes and flip angle.

Inputs
  --mastersheet  the Step 5 mastersheet (columns Path = DICOM folder, NIfTI_path,
                 json_RepetitionTime, dicom_RepetitionTime, dicom_Manufacturer)
  --report       tr_fix_report.tsv written by fix_tr_from_dicom.py (column nifti)
Output
  --out          per-session TSV (contains IDs: keep it on the cluster)
  stdout         counts and summary statistics only (no IDs)

    python s4_clinica/check_tr_fix_dicom.py --mastersheet <mastersheet.csv> \
        --report tr_fix_report.tsv --out tr_fix_dicom_check.tsv --n-ref 10
"""
import argparse
import os
from datetime import datetime

import numpy as np
import pandas as pd
import pydicom

TAGS = ["AcquisitionTime", "AcquisitionDateTime", "ContentTime", "TemporalPositionIdentifier",
        "NumberOfTemporalPositions", "SliceLocation", "ImagePositionPatient", "InstanceNumber",
        "RepetitionTime", "FlipAngle", "NumberOfFrames", "PerFrameFunctionalGroupsSequence",
        "SharedFunctionalGroupsSequence", "AcquisitionDuration"]


def t2s(v):
    """DICOM TM or DT string -> seconds since midnight."""
    v = str(v).strip()
    if not v:
        return np.nan
    if len(v) > 14 and v[:8].isdigit():  # DT: YYYYMMDDHHMMSS.ffffff
        v = v[8:]
    v = v.split("+")[0].split("-")[0]
    hh, mm = int(v[0:2]), int(v[2:4])
    ss = float(v[4:]) if len(v) > 4 else 0.0
    return hh * 3600 + mm * 60 + ss


def frames_from_enhanced(ds):
    out = []
    for fr in ds.PerFrameFunctionalGroupsSequence:
        fc = fr.FrameContentSequence[0]
        out.append({"t": t2s(getattr(fc, "FrameAcquisitionDateTime", "")),
                    "vol": getattr(fc, "TemporalPositionIndex", np.nan),
                    "pos": getattr(fc, "InStackPositionNumber", np.nan)})
    return out


def measure(dicom_dir):
    files = [os.path.join(dicom_dir, f) for f in os.listdir(dicom_dir)
             if os.path.isfile(os.path.join(dicom_dir, f))]
    rows, tr_hdr, flip, ntp = [], np.nan, np.nan, np.nan
    for f in files:
        try:
            ds = pydicom.dcmread(f, stop_before_pixels=True)
        except Exception:
            continue
        tr_hdr = float(getattr(ds, "RepetitionTime", tr_hdr) or tr_hdr)
        flip = float(getattr(ds, "FlipAngle", flip) or flip)
        ntp = getattr(ds, "NumberOfTemporalPositions", ntp)
        if "PerFrameFunctionalGroupsSequence" in ds:  # enhanced multi-frame
            rows += frames_from_enhanced(ds)
            continue
        t = t2s(getattr(ds, "AcquisitionTime", "") or getattr(ds, "ContentTime", ""))
        pos = getattr(ds, "SliceLocation", None)
        if pos is None and "ImagePositionPatient" in ds:
            pos = float(ds.ImagePositionPatient[2])
        rows.append({"t": t, "vol": getattr(ds, "TemporalPositionIdentifier", np.nan), "pos": pos})
    if not rows:
        return {"n_files": len(files), "status": "no_readable_dicom"}
    d = pd.DataFrame(rows)
    d["pos"] = pd.to_numeric(d["pos"], errors="coerce").round(2)
    n_slices = int(d["pos"].nunique()) if d["pos"].notna().any() else np.nan
    if d["vol"].notna().all() and d["vol"].nunique() > 1:
        vt = d.groupby("vol")["t"].min().sort_index().values
    elif n_slices and n_slices == n_slices:
        ts = np.sort(d["t"].dropna().values)
        vt = ts[::n_slices]
    else:
        vt = np.array([])
    dif = np.diff(vt)
    dif = dif[(dif > 0) & (dif < 60)]
    # time between first and last slice within one volume (slice spread)
    spread = np.nan
    if d["vol"].notna().all() and d["vol"].nunique() > 1:
        spread = float(d.groupby("vol")["t"].agg(lambda x: x.max() - x.min()).median())
    return {"n_files": len(files), "n_frames": len(d), "n_slices": n_slices,
            "n_volumes": int(len(vt)) if len(vt) else np.nan,
            "NumberOfTemporalPositions": ntp, "dicom_TR_s": tr_hdr / 1000 if tr_hdr == tr_hdr else np.nan,
            "effective_TR_s": float(np.median(dif)) if len(dif) else np.nan,
            "within_volume_spread_s": spread, "scan_span_s": float(vt[-1] - vt[0]) if len(vt) > 1 else np.nan,
            "flip_angle": flip, "status": "ok" if len(dif) else "no_timing"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mastersheet", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-ref", type=int, default=10)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    ms = pd.read_csv(a.mastersheet, low_memory=False)
    ms = ms[ms["Subject_ID"].astype(str).str.strip() != "Subject_ID"]
    rep = pd.read_csv(a.report, sep="\t")
    fixed = ms[ms["NIfTI_path"].astype(str).isin(set(rep["nifti"].astype(str)))].copy()
    fixed["group"] = "repaired"
    jt = pd.to_numeric(ms["json_RepetitionTime"], errors="coerce")
    ref_pool = ms[ms["dicom_Manufacturer"].astype(str).str.contains("philips", case=False)
                  & jt.between(2.9, 3.1) & ms["NIfTI_path"].astype(str).str.contains("_bold")
                  & ~ms.index.isin(fixed.index)]
    ref = ref_pool.sample(min(a.n_ref, len(ref_pool)), random_state=a.seed).copy()
    ref["group"] = "reference"

    out = []
    for _, r in pd.concat([fixed, ref]).iterrows():
        res = measure(str(r["Path"])) if os.path.isdir(str(r["Path"])) else {"status": "no_dicom_dir"}
        res.update({"Subject_ID": r["Subject_ID"], "VISCODE": r.get("VISCODE"), "group": r["group"],
                    "converted_TR_s": r.get("json_RepetitionTime")})
        out.append(res)
        print(f"{r['group']:9s} done ({res.get('status')})", flush=True)
    o = pd.DataFrame(out)
    o.to_csv(a.out, sep="\t", index=False)
    print(f"\nrepaired sessions in report: {len(rep)}; matched in mastersheet: {len(fixed)}; reference: {len(ref)}")
    print(o.groupby("group")["status"].value_counts().to_string())
    cols = ["n_slices", "n_volumes", "dicom_TR_s", "effective_TR_s", "within_volume_spread_s",
            "scan_span_s", "flip_angle"]
    cols = [c for c in cols if c in o]
    print("\nmedian (min-max) by group:")
    for g, gg in o.groupby("group"):
        print(f"  {g}:")
        for c in cols:
            v = pd.to_numeric(gg[c], errors="coerce").dropna()
            if len(v):
                print(f"    {c:24s} {v.median():8.3f} ({v.min():.3f}-{v.max():.3f})  n={len(v)}")
    print(f"\nper-session table (contains IDs, keep on cluster): {a.out}")


if __name__ == "__main__":
    main()
