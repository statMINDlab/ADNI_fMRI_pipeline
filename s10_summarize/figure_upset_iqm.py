#!/usr/bin/env python
"""UpSet plot of the MRIQC / Euler exclusion criteria: how many sessions each
criterion flags and how the flags overlap (response to R3, "unique sessions
affected by each criterion").

Each IQM flag is recomputed from the IQM value and its stratum-specific cutoff
(iqm_thresholds.tsv) for the sessions in the IQM table (sessions with both T1w
and BOLD IQMs). The counts in Supplementary Tables S2/S3 come from the R step,
which fits each modality on all of its scans, so a few T1w counts can be
slightly higher there. Euler flags come from euler_outliers.tsv.

    python s10_summarize/figure_upset_iqm.py --iqms s6_mriqc/all_IQMs_with_QC_flags_clean.csv \\
        --thresholds s6_mriqc/iqm_thresholds.tsv --strata s6_mriqc/iqm_strata.csv \\
        --euler s8_final_qc/euler_outliers.tsv --out-dir paper_out
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import pd, read_any, write_table  # noqa: E402
from table_s2_s3_thresholds import LABEL  # noqa: E402


def flags(iqms, thresholds, strata, euler=None) -> pd.DataFrame:
    iq = read_any(iqms)
    st = read_any(strata).rename(columns={"participant_id": "sub", "ses_id": "ses"})
    iq = iq.merge(st[["sub", "ses", "stratum_bold", "stratum_t1"]], on=["sub", "ses"], how="left")
    th = read_any(thresholds)
    out = iq[["sub", "ses"]].copy()
    for (col, mod, metric, tail), g in th.groupby(["column", "modality", "metric", "tail"]):
        if col not in iq:
            continue
        cut = iq["stratum_t1" if mod == "T1w" else "stratum_bold"].map(dict(zip(g["stratum"], g["thresh_val"], strict=True)))
        v = iq[col]
        out[f"{mod} {LABEL.get(metric, metric)}"] = (v > cut) if tail == "upper" else (v < cut)
    if euler:
        eo = read_any(euler)[["sub", "ses", "exclude_euler"]]
        out = out.merge(eo, on=["sub", "ses"], how="left")
        out["Euler number"] = out.pop("exclude_euler").fillna(0).astype(bool)
    return out.set_index(["sub", "ses"]).fillna(False).astype(bool)


def upset(f: pd.DataFrame, outfile: Path, max_sets=25, dpi=300):
    f = f.loc[:, f.sum() > 0]
    f = f[f.any(axis=1)]
    combos = f.apply(lambda r: tuple(c for c in f.columns if r[c]), axis=1).value_counts().head(max_sets)
    sets = list(f.sum().sort_values(ascending=True).index)
    single_c, multi_c = (.80, .34, .44), "0.25"
    ncol = len(combos)
    fig = plt.figure(figsize=(max(6, 0.38 * ncol + 4.2), 0.32 * len(sets) + 3.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[max(3, 0.38 * ncol), 1.3], height_ratios=[2, 0.32 * len(sets)],
                          wspace=0.08, hspace=0.05)
    ax_dot = fig.add_subplot(gs[1, 0])
    ax_bar = fig.add_subplot(gs[0, 0], sharex=ax_dot)
    ax_set = fig.add_subplot(gs[1, 1], sharey=ax_dot)
    x = list(range(ncol))
    colors = [single_c if len(c) == 1 else multi_c for c in combos.index]
    ax_bar.bar(x, combos.values, color=colors)
    for xi, v in zip(x, combos.values, strict=True):
        ax_bar.text(xi, v, str(v), ha="center", va="bottom", fontsize=7)
    ax_bar.tick_params(axis="x", bottom=False, labelbottom=False)
    ax_bar.set_ylabel("Sessions")
    for side in ("top", "right"):
        ax_bar.spines[side].set_visible(False)
    n_single = int((f.sum(axis=1) == 1).sum())
    n_multi = int((f.sum(axis=1) > 1).sum())
    ax_bar.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=single_c), plt.Rectangle((0, 0), 1, 1, color=multi_c)],
                  labels=[f"Single criterion ({n_single} sessions)", f"Two or more criteria ({n_multi} sessions)"],
                  frameon=False, fontsize=8, loc="upper right")
    for xi, combo in zip(x, combos.index, strict=True):
        ys = [sets.index(c) for c in combo]
        ax_dot.scatter([xi] * len(sets), range(len(sets)), color="0.85", s=28)
        ax_dot.scatter([xi] * len(ys), ys, color="0.15", s=28)
        if len(ys) > 1:
            ax_dot.plot([xi, xi], [min(ys), max(ys)], color="0.15", lw=1.5)
    ax_dot.set_yticks(range(len(sets)))
    ax_dot.set_yticklabels(sets, fontsize=8)
    ax_dot.tick_params(axis="y", length=0)
    ax_dot.set_xticks([])
    ax_dot.set_xlabel("QC criteria combination")
    ax_dot.set_xlim(-0.7, ncol - 0.3)
    ax_dot.set_ylim(-0.6, len(sets) - 0.4)
    for s in ax_dot.spines.values():
        s.set_visible(False)
    tot = f[sets].sum()
    ax_set.barh(range(len(sets)), tot.values, color="0.55")
    for yi, v in enumerate(tot.values):
        ax_set.text(v, yi, f" {int(v)}", va="center", ha="left", fontsize=7)
    ax_set.set_xlim(0, 1.18 * max(tot.max(), 1))
    ax_set.tick_params(axis="y", left=False, labelleft=False)
    ax_set.set_xlabel("Sessions flagged")
    for side in ("top", "right"):
        ax_set.spines[side].set_visible(False)
    fig.savefig(outfile, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--iqms", required=True)
    ap.add_argument("--thresholds", required=True)
    ap.add_argument("--strata", required=True)
    ap.add_argument("--euler", default=None)
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args(argv)
    f = flags(a.iqms, a.thresholds, a.strata, a.euler)
    any_flag = f.any(axis=1)
    summary = pd.DataFrame({
        "Sessions flagged": f.sum(),
        "Flagged only by this criterion": f[f.sum(axis=1) == 1].sum(),
    }).sort_values("Sessions flagged", ascending=False)
    summary.loc["Any criterion"] = [int(any_flag.sum()), int((f.sum(axis=1) == 1).sum())]
    write_table(summary, a.out_dir, "upset_iqm_criteria_counts")
    a.out_dir.mkdir(parents=True, exist_ok=True)
    upset(f, a.out_dir / "supp_figure_upset_iqm.png")
    print(summary.to_string())
    print("  wrote supp_figure_upset_iqm.png")


if __name__ == "__main__":
    main()
