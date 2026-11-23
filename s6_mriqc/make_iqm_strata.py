"""Build the per-session acquisition strata used by adni_outlier_pipeline.R.

MRIQC IQMs differ systematically between acquisition protocols (e.g. tSNR,
EFC and FWHM differ between multiband and single-band BOLD; T1w EFC is bimodal
on GE), so outlier thresholds are fit within strata rather than on the pooled
data:

    stratum_bold : multiband | SB-GE | SB-Philips | SB-Siemens
    stratum_t1   : GE | Philips | Siemens

All multiband rs-fMRI in ADNI was acquired on Siemens scanners (ADNI 3
advanced protocol), so the multiband stratum is not split by manufacturer.

Input is the Step 5 mastersheet (create_mastersheet output). The manufacturer
comes from the BIDS JSON (falls back to the DICOM header, then the scanner
model name); TR comes from the JSON (falls back to the DICOM header).

    python s6_mriqc/make_iqm_strata.py \
        --mastersheet s5_post_clinica_qc/create_mastersheet/data/statadni/anchor_plus_dicom_nifti_struct.csv \
        --out s6_mriqc/iqm_strata.csv
"""
import argparse
import re

import numpy as np
import pandas as pd

MULTIBAND_MAX_TR = 1.5  # seconds; ADNI multiband TRs are 0.607 and 0.788 s


def session_label(nifti_path, viscode):
    m = re.search(r"/(ses-M\d+)/", str(nifti_path))
    if m:
        return m.group(1)
    v = str(viscode).strip().lower()
    if v in ("bl", "sc", "m0", "m00"):
        return "ses-M000"
    m = re.match(r"m(\d+)$", v)
    return f"ses-M{int(m.group(1)):03d}" if m else np.nan


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--mastersheet", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    m = pd.read_csv(a.mastersheet, low_memory=False)
    m = m[m["Subject_ID"] != "Subject_ID"].copy()  # stray repeated header rows

    m["participant_id"] = "sub-ADNI" + m["Subject_ID"].str.replace("_", "", regex=False)
    m["ses_id"] = [session_label(n, v) for n, v in zip(m["NIfTI_path"], m["VISCODE"], strict=False)]

    manu = m["json_Manufacturer"].copy()
    dicom = m["dicom_Manufacturer"].astype(str).str.upper()
    manu = manu.fillna(pd.Series(np.select(
        [dicom.str.contains("SIEMENS"), dicom.str.contains("GE "), dicom.str.contains("PHILIPS")],
        ["Siemens", "GE", "Philips"], default=None), index=m.index))
    model = m["json_ManufacturersModelName"].astype(str).str.lower()
    manu = manu.fillna(pd.Series(np.select(
        [model.str.contains("prisma|skyra|vida|trio|verio|biograph"),
         model.str.contains("discovery|signa|genesis"),
         model.str.contains("achieva|ingenia|intera")],
        ["Siemens", "GE", "Philips"], default=None), index=m.index))
    manu = manu.replace({"GE MEDICAL SYSTEMS": "GE", "SIEMENS": "Siemens", "Philips Medical Systems": "Philips"})

    tr = pd.to_numeric(m["json_RepetitionTime"], errors="coerce")
    tr = tr.fillna(pd.to_numeric(m["dicom_RepetitionTime"], errors="coerce") / 1000.0)

    out = pd.DataFrame({
        "participant_id": m["participant_id"],
        "ses_id": m["ses_id"],
        "manufacturer": manu,
        "TR": tr,
    })
    out["acquisition"] = np.where(out["TR"] < MULTIBAND_MAX_TR, "multiband", "single-band")
    out["stratum_bold"] = np.where(out["acquisition"] == "multiband", "multiband",
                                   "SB-" + out["manufacturer"].astype(str))
    out["stratum_t1"] = out["manufacturer"]
    out = out.dropna(subset=["ses_id"]).drop_duplicates(["participant_id", "ses_id"])

    out.to_csv(a.out, index=False)
    print(f"Wrote {len(out)} sessions to {a.out}")
    print(out["stratum_bold"].value_counts(dropna=False).to_string())
    print(out["stratum_t1"].value_counts(dropna=False).to_string())
    if out["manufacturer"].isna().any():
        print(f"WARNING: {out['manufacturer'].isna().sum()} session(s) with unknown manufacturer")


if __name__ == "__main__":
    main()
