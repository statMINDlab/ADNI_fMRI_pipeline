#!/usr/bin/env python3
r"""
Repair BOLD repetition times that were mis-converted from DICOM.

For some ADNI 2 Philips series the converted NIfTI header (pixdim[4]) and JSON
sidecar (RepetitionTime) report about twice the TR stored in the DICOM header
(e.g. 6.02 s instead of 3.0 s). Such sessions are then wrongly excluded by the
Step 5 TR heuristic. This script finds them in the Step 5 mastersheet and sets the
JSON RepetitionTime and NIfTI pixdim[4] to the DICOM value.

A session is repaired only when
  * dicom_RepetitionTime (ms) / 1000 is inside an accepted TR range, and
  * json_RepetitionTime / (dicom TR in s) is within --ratio-tol of a whole number >= 2.

Default is a dry run. With --apply it writes <file>.trfix.bak backups (once) before
changing a file, adds "RepetitionTimeSource" to the sidecar, and (with
--update-mastersheet) rewrites the json_RepetitionTime / nifti_pixdim columns of the
mastersheet so Step 5 sees the corrected values. A TSV report (contains IDs: keep it
out of version control) lists every candidate.

Usage:
    python s4_clinica/fix_tr_from_dicom.py --mastersheet <mastersheet.csv> --report tr_fix_report.tsv
    python s4_clinica/fix_tr_from_dicom.py --mastersheet <mastersheet.csv> --report tr_fix_report.tsv \
        --apply --update-mastersheet
"""
import argparse
import ast
import json
import shutil
from pathlib import Path

import pandas as pd

ACCEPTED = [(0.5, 1.0), (2.9, 3.1)]


def in_accepted(tr):
    return any(lo <= tr <= hi for lo, hi in ACCEPTED)


def backup(path: Path):
    b = path.with_name(path.name + ".trfix.bak")
    if not b.exists():
        shutil.copy2(path, b)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mastersheet", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--ratio-tol", type=float, default=0.05)
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--update-mastersheet", action="store_true")
    a = ap.parse_args()

    ms = pd.read_csv(a.mastersheet, low_memory=False)
    ms = ms[ms["Subject_ID"].astype(str).str.strip() != "Subject_ID"]  # repeated header rows
    jt = pd.to_numeric(ms["json_RepetitionTime"], errors="coerce")
    dt = pd.to_numeric(ms["dicom_RepetitionTime"], errors="coerce") / 1000.0
    ratio = jt / dt
    cand = ms[dt.map(lambda v: v == v and in_accepted(v)) & ~jt.map(lambda v: v == v and in_accepted(v))
              & (ratio - ratio.round()).abs().le(a.ratio_tol) & ratio.round().ge(2)].copy()
    cand["dicom_tr_s"] = dt[cand.index]

    for col in ("json_RepetitionTime", "nifti_pixdim"):
        if col in ms.columns:
            ms[col] = ms[col].astype(object)
    rows = []
    import nibabel as nib
    for idx, r in cand.iterrows():
        nii = Path(str(r["NIfTI_path"]))
        js = Path(str(nii).replace(".nii.gz", ".json").replace(".nii", ".json"))
        new_tr = round(float(r["dicom_tr_s"]), 6)
        row = {"Subject_ID": r["Subject_ID"], "VISCODE": r["VISCODE"], "nifti": str(nii),
               "json_tr": r["json_RepetitionTime"], "dicom_tr_s": new_tr, "status": ""}
        if not nii.exists() or not js.exists():
            row["status"] = "missing_file"; rows.append(row); continue
        img = nib.load(str(nii))
        row["nifti_tr_before"] = float(img.header["pixdim"][4])
        if not a.apply:
            row["status"] = "would_fix"; rows.append(row); continue
        backup(js); backup(nii)
        meta = json.loads(js.read_text())
        meta["RepetitionTime"] = new_tr
        meta["RepetitionTimeSource"] = (f"DICOM RepetitionTime ({new_tr} s); converted value "
                                        f"{r['json_RepetitionTime']} s corrected by fix_tr_from_dicom.py")
        js.write_text(json.dumps(meta, indent=2))
        hdr = img.header.copy()
        zooms = list(hdr.get_zooms())
        zooms[3] = new_tr
        hdr.set_zooms(zooms)
        hdr.set_xyzt_units(xyz=hdr.get_xyzt_units()[0] or "mm", t="sec")
        out = nib.Nifti1Image(img.dataobj, img.affine, hdr)
        tmp = nii.with_name(nii.name + ".tmp.nii.gz")
        nib.save(out, str(tmp))
        tmp.replace(nii)
        row["status"] = "fixed"
        if a.update_mastersheet:
            ms.at[idx, "json_RepetitionTime"] = new_tr
            if "nifti_pixdim" in ms.columns and isinstance(r.get("nifti_pixdim"), str):
                try:
                    pd_ = list(ast.literal_eval(r["nifti_pixdim"]))
                    pd_[4] = new_tr
                    ms.at[idx, "nifti_pixdim"] = str(pd_)
                except Exception:
                    pass
        rows.append(row)

    rep = pd.DataFrame(rows)
    rep.to_csv(a.report, sep="\t", index=False)
    print(f"candidates: {len(cand)}")
    if len(rep):
        print(rep.status.value_counts().to_string())
        print("TR ratio (json / dicom):", sorted(set((cand['json_RepetitionTime'].astype(float) / cand['dicom_tr_s']).round(2))))
    if a.apply and a.update_mastersheet:
        b = Path(a.mastersheet + ".trfix.bak")
        if not b.exists():
            shutil.copy2(a.mastersheet, b)
        ms.to_csv(a.mastersheet, index=False)
        print(f"mastersheet updated (backup: {b})")
    print(f"report (contains IDs, keep local): {a.report}")


if __name__ == "__main__":
    main()
