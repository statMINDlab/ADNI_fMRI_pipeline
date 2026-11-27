#!/usr/bin/env python
"""Supplementary Tables S2 (T1w) and S3 (BOLD): IQM outlier thresholds by
acquisition stratum, "cutoff on the original scale (sessions flagged)", plus
the Euler-number cutoffs (S2).

Inputs are the R outlier step's iqm_thresholds.tsv (columns modality, metric,
tail, stratum, n_fit, thresh_val, n_flagged) and, optionally,
euler_outliers.tsv (sub, ses, avg_en, stratum, n_fit, euler_thresh,
exclude_euler).

    python s10_summarize/table_s2_s3_thresholds.py --thresholds s6_mriqc/iqm_thresholds.tsv \\
        --euler s8_final_qc/euler_outliers.tsv --out-dir paper_out
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import fmt_num, pd, read_any, write_table  # noqa: E402

LABEL = {  # metric -> label used in the manuscript
    "cjv_T1w": "CJV", "efc_T1w": "EFC", "fwhm_avg_T1w": "FWHM", "cnr_T1w": "CNR",
    "snr_total_T1w": "SNR", "tpm_overlap_csf_T1w": "TPM overlap CSF",
    "tpm_overlap_gm_T1w": "TPM overlap GM", "tpm_overlap_wm_T1w": "TPM overlap WM",
    "aor": "AOR", "aqi": "AQI", "dvars_std": "DVARS (standardized)", "efc": "EFC",
    "fd_mean": "Mean FD", "fwhm_avg": "FWHM", "snr": "SNR", "tsnr": "tSNR",
}


def one(t: pd.DataFrame) -> pd.DataFrame:
    t = t.copy()
    t["row"] = t["metric"].map(lambda s: LABEL.get(s, s)) + " (" + t["tail"] + ")"
    t["cell"] = t["thresh_val"].map(fmt_num) + " (" + t["n_flagged"].astype(int).astype(str) + ")"
    n = t.groupby("stratum")["n_fit"].max()
    w = t.pivot(index="row", columns="stratum", values="cell")
    w = w[[c for c in sorted(w.columns)]]
    w.columns = [f"{c} (n = {int(n[c]):,})" for c in w.columns]
    w.index.name = "IQM (excluded tail)"
    order = list(dict.fromkeys(t["row"]))
    return w.loc[order]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--thresholds", required=True)
    ap.add_argument("--euler", default=None)
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args(argv)
    th = read_any(a.thresholds)
    s2 = one(th[th["modality"] == "T1w"])
    if a.euler:
        eo = read_any(a.euler)
        e = eo.groupby("stratum").agg(thr=("euler_thresh", "first"), n=("exclude_euler", "sum"))
        row = {c: f"{fmt_num(e.loc[c.split(' (')[0], 'thr'])} ({int(e.loc[c.split(' (')[0], 'n'])})"
               for c in s2.columns if c.split(" (")[0] in e.index}
        s2.loc["Euler number (lower)"] = pd.Series(row)
    write_table(s2, a.out_dir, "table_s2_t1w_thresholds")
    s3 = one(th[th["modality"] == "BOLD"])
    write_table(s3, a.out_dir, "table_s3_bold_thresholds")
    print(s2.to_string(), "\n\n", s3.to_string())


if __name__ == "__main__":
    main()
