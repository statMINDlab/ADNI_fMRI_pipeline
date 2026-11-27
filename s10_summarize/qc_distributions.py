#!/usr/bin/env python
"""Supplementary Figures 8–13: IQM distributions for retained vs excluded
sessions, by site, acquisition stratum / manufacturer and diagnosis, plus a
retention-by-group overview.

Only sessions that reached MRIQC have IQMs. In the stratum figures each panel
shows its stratum's own cutoff (iqm_thresholds.tsv); the other figures show no
cutoff, because cutoffs differ by stratum.

    python s10_summarize/qc_distributions.py --manifest session_manifest.csv \\
        --iqms s6_mriqc/all_IQMs_with_QC_flags_clean.csv \\
        --thresholds s6_mriqc/iqm_thresholds.tsv --out-dir paper_out
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "s6_mriqc"))
from common import DX_ORDER, load_manifest, read_any  # noqa: E402
from iqm_ridgeplots import plot_iqm_ridges, plot_retention  # noqa: E402

T1 = {"t1_upper_efc_T1w": "EFC", "t1_upper_cjv_T1w": "CJV", "t1_upper_fwhm_avg_T1w": "FWHM",
      "t1_lower_cnr_T1w": "CNR", "t1_lower_snr_total_T1w": "SNR", "t1_lower_tpm_overlap_csf_T1w": "TPM CSF",
      "t1_lower_tpm_overlap_gm_T1w": "TPM GM", "t1_lower_tpm_overlap_wm_T1w": "TPM WM"}
BOLD = {"bold_upper_efc": "EFC", "bold_upper_fwhm_avg": "FWHM", "bold_upper_aor": "AOR",
        "bold_upper_aqi": "AQI", "bold_upper_dvars_std": "DVARS", "bold_upper_fd_mean": "Mean FD",
        "bold_lower_snr": "SNR", "bold_lower_tsnr": "tSNR"}
HUE = dict(hue="status", hue_order=["retained", "excluded"],
           hue_colors={"retained": (.08, .45, .8), "excluded": (.8, .34, .44)})
SMALL = dict(row_height=0.75, overlap=1.2, site_fontsize=10)
LARGE = dict(row_height=0.2, overlap=1.6, site_fontsize=7)
# (file name, modality, grouping column, label, order, size); numbers = Supplementary Figure
FIGS = [
    ("supp_figure08_bold_by_site", "BOLD", "site", "Site", None, LARGE),
    ("supp_figure09_t1w_by_site", "T1w", "site", "Site", None, LARGE),
    ("supp_figure10_bold_by_stratum", "BOLD", "stratum_bold", "Acquisition stratum",
     ["SB-GE", "SB-Philips", "SB-Siemens", "multiband"], SMALL),
    ("supp_figure11_t1w_by_manufacturer", "T1w", "stratum_t1", "Manufacturer", ["GE", "Philips", "Siemens"], SMALL),
    ("supp_figure12_bold_by_diagnosis", "BOLD", "diagnosis", "Diagnosis", DX_ORDER, SMALL),
    ("supp_figure13_t1w_by_diagnosis", "T1w", "diagnosis", "Diagnosis", DX_ORDER, SMALL),
]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--iqms", required=True)
    ap.add_argument("--thresholds", required=True)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--dpi", type=int, default=300)
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    m = load_manifest(a.manifest)
    iq = read_any(a.iqms)
    vals = [c for c in list(T1) + list(BOLD) if c in iq.columns]
    df = m.drop(columns=[c for c in vals if c in m.columns]).merge(iq[["sub", "ses"] + vals], on=["sub", "ses"],
                                                                  how="left")
    thr = {}
    for col, g in read_any(a.thresholds).groupby("column"):
        thr[col] = dict(zip(g["stratum"], g["thresh_val"], strict=True))

    plot_retention(df, ["diagnosis", "phase", "manufacturer", "tr_group", "site"],
                   labels=["Diagnosis", "ADNI phase", "Manufacturer", "TR", "Site"],
                   orders={"diagnosis": DX_ORDER, "phase": ["ADNIGO", "ADNI2", "ADNI3"],
                           "manufacturer": ["GE", "Philips", "Siemens"],
                           "tr_group": ["single-band", "multiband", "other TR"]},
                   title="Sessions retained, by group", outfile=a.out_dir / "retention_by_group.png", dpi=a.dpi)
    for name, mod, col, lab, order, size in FIGS:
        spec = T1 if mod == "T1w" else BOLD
        cols = [c for c in spec if c in df.columns]
        sub = df.dropna(subset=cols, how="all")
        th = {c: thr.get(c) for c in cols} if col.startswith("stratum_") else {}
        fig, _ = plot_iqm_ridges(sub, cols, thresholds=th, labels=[spec[c] for c in cols], by=col, order=order,
                                 ylabel=lab, title=f"{mod} IQMs by {lab.lower()}: retained vs excluded sessions",
                                 xlim_quantiles=(0.005, 0.995), dpi=a.dpi, outfile=a.out_dir / f"{name}.png",
                                 **size, **HUE)
        plt.close(fig)
        print(f"  wrote {name}.png")


if __name__ == "__main__":
    main()
