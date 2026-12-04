#!/usr/bin/env python
"""Table 4 broken down by group, the attrition figure and the per-site heatmap.

Outputs (in --out-dir):
  table4_overall.csv/.md                 Table 4 (subjects/sessions remaining and dropped)
  table_s4_by_manufacturer.csv/.md       Supplementary Table S4
  table_s5_by_phase.csv/.md              Supplementary Table S5
  table_s6_by_diagnosis.csv/.md          Supplementary Table S6
  table4_by_tr.csv/.md, table4_by_site.csv/.md (Supplementary File 3)
  figure6_attrition_by_group.png         Figure 6 (counts and %; omits Unknown and other TR)
  supp_figure14_attrition_by_site.png    Supplementary Figure 14

Cells read "subjects/sessions (−sessions dropped at this stage)".

    python s10_summarize/stage_breakdown.py --manifest session_manifest.csv --out-dir paper_out
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DX_ORDER, PHASE_LABEL, SHORT, STAGES, load_manifest, np, pd, write_table  # noqa: E402

GROUPS = [  # manifest column, label, category order, output name
    ("manufacturer", "Manufacturer", ["GE", "Philips", "Siemens"], "table_s4_by_manufacturer"),
    ("phase", "ADNI phase", ["ADNIGO", "ADNI2", "ADNI3"], "table_s5_by_phase"),
    ("diagnosis", "Diagnosis", DX_ORDER, "table_s6_by_diagnosis"),
    ("tr_group", "TR", ["single-band", "multiband", "other TR"], "table4_by_tr"),
    ("site", "Site", None, "table4_by_site"),
]


def long_table(m: pd.DataFrame, col: str | None, order) -> pd.DataFrame:
    g = m.copy()
    if col is None:
        g["_grp"] = "Total"
        cats = ["Total"]
    else:
        g["_grp"] = g[col].fillna("Unknown").astype(str)
        cats = [c for c in (order or sorted(g["_grp"].unique())) if (g["_grp"] == c).any()]
        if (g["_grp"] == "Unknown").any() and "Unknown" not in cats:
            cats.append("Unknown")
    recs = []
    for i, lab in enumerate(STAGES):
        for c in cats:
            gc = g[g["_grp"] == c]
            s, prev = gc[gc.last_stage_idx >= i], gc[gc.last_stage_idx >= i - 1]
            recs.append(dict(stage_idx=i, stage=lab, group=c, subjects=s["sub"].nunique(),
                             sessions=len(s), dropped_subjects=prev["sub"].nunique() - s["sub"].nunique() if i else 0,
                             dropped_sessions=len(prev) - len(s) if i else 0,
                             pct_of_start=100 * len(s) / len(gc) if len(gc) else np.nan))
    return pd.DataFrame(recs)


def wide(long: pd.DataFrame, label_map=None) -> pd.DataFrame:
    long = long.copy()
    long["cell"] = (long.subjects.astype(str) + "/" + long.sessions.astype(str)
                    + np.where(long.stage_idx > 0, " (−" + long.dropped_sessions.astype(str) + ")", ""))
    cats = list(dict.fromkeys(long.group))
    w = long.pivot(index="stage_idx", columns="group", values="cell")[cats]
    w.index = [STAGES[i] for i in w.index]
    w.index.name = "Stage"
    if label_map:
        w = w.rename(columns=label_map)
    return w


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--dpi", type=int, default=300)
    a = ap.parse_args(argv)
    m = load_manifest(a.manifest)

    # Table 4 (overall), in the manuscript's layout
    lt = long_table(m, None, None)
    t4 = pd.DataFrame({
        "Remaining (sub/ses)": (lt.subjects.astype(str) + "/" + lt.sessions.astype(str)).values,
        "Dropped (sub/ses)": np.where(lt.stage_idx > 0, lt.dropped_subjects.astype(str) + "/"
                                      + lt.dropped_sessions.astype(str), "–"),
    }, index=pd.Index(STAGES, name="Stage"))
    write_table(t4, a.out_dir, "table4_overall")
    print(t4.to_string())

    longs = {}
    for col, lab, order, name in GROUPS:
        lt = long_table(m, col, order)
        longs[lab] = lt
        write_table(wide(lt, PHASE_LABEL if col == "phase" else None), a.out_dir, name)

    # Figure 6: sessions remaining (top row: counts, bottom row: % of initial sessions),
    # one column per grouping (not site). Sessions with unknown group membership and the
    # "other TR" group are left out of the figure (they stay in the tables).
    small = [g for g in GROUPS if g[0] != "site"]
    omit = {"Unknown", "other TR"}
    palette = [(.08, .45, .8), (.8, .34, .44), (.35, .6, .3), (.55, .45, .7)]
    x = np.arange(len(STAGES))
    fig, axes = plt.subplots(2, len(small), figsize=(3.7 * len(small), 7.6), sharex=True)
    for row, metric in enumerate(("sessions", "pct_of_start")):
        for ax, (col, lab, order, _) in zip(axes[row], small, strict=True):
            d, ends = longs[lab], []
            groups = [c for c in dict.fromkeys(d.group) if c not in omit]
            for j, c in enumerate(groups):
                dd = d[d.group == c].sort_values("stage_idx")
                colr = palette[j % len(palette)]
                ax.plot(x, dd[metric], marker="o", ms=3.5, lw=1.8, color=colr)
                name = PHASE_LABEL.get(c, c)
                txt = f"{name} ({dd.sessions.iloc[-1]})" if metric == "sessions" else \
                    f"{name} ({100 * dd.sessions.iloc[-1] / dd.sessions.iloc[0]:.0f}%)"
                ends.append([dd[metric].iloc[-1], txt, colr])
            top = 103 if metric == "pct_of_start" else 1.06 * max(
                d[(d.stage_idx == 0) & d.group.isin(groups)].sessions.max(), 1)
            ends.sort(key=lambda e: e[0])
            ys = [e[0] for e in ends]
            for k in range(1, len(ys)):
                ys[k] = max(ys[k], ys[k - 1] + 0.085 * top)
            for (yv, txt, colr), yl in zip(ends, ys, strict=True):
                ax.annotate(txt, xy=(x[-1], yv), xytext=(x[-1] + 0.25, yl), va="center", fontsize=10.5,
                            color=colr, annotation_clip=False)
            if row == 0:
                ax.set_title(lab, fontsize=14, fontweight="bold", loc="left")
            ax.set_xticks(x)
            ax.set_xticklabels(SHORT, rotation=45, ha="right", fontsize=10.5)
            ax.tick_params(axis="y", labelsize=10.5)
            ax.tick_params(axis="x", labelbottom=row == 1)
            ax.set_ylim(0, top)
            ax.grid(axis="y", color="0.9", lw=0.6)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
    axes[0, 0].set_ylabel("Sessions remaining", fontsize=12)
    axes[1, 0].set_ylabel("% of initial sessions remaining", fontsize=12)
    for ax in axes[1, 1:]:
        ax.sharey(axes[1, 0])
        ax.tick_params(axis="y", labelleft=False)
    fig.tight_layout(w_pad=1.0, h_pad=1.2)
    fig.subplots_adjust(wspace=0.78)
    fig.savefig(a.out_dir / "figure6_attrition_by_group.png", dpi=a.dpi, bbox_inches="tight")
    plt.close(fig)

    # Supplementary Figure 14: site x stage heatmap
    d = longs["Site"]
    mat = d.pivot(index="group", columns="stage_idx", values="pct_of_start")
    mat = mat.loc[sorted(mat.index, key=str)]
    n0 = d[d.stage_idx == 0].set_index("group").sessions
    n1 = d[d.stage_idx == len(STAGES) - 1].set_index("group").sessions
    man = m.groupby("site")["manufacturer"].agg(lambda s: "/".join(sorted(s.dropna().unique(), key=str)))
    fig, ax = plt.subplots(figsize=(7.5, 0.19 * len(mat) + 1.6))
    im = ax.imshow(mat.values, aspect="auto", cmap="RdYlBu", vmin=0, vmax=100)
    ax.set_xticks(range(len(STAGES)))
    ax.set_xticklabels(SHORT, rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(mat)))
    ax.set_yticklabels([f"{s}  ({man.get(s, '')})" for s in mat.index], fontsize=7)
    for yi, s in enumerate(mat.index):
        ax.text(len(STAGES) - 0.4, yi, f"{n1.get(s, 0)}/{n0.get(s, 0)}", va="center", fontsize=7, color="0.3")
    ax.set_xlim(-0.5, len(STAGES) + 0.9)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02, shrink=0.4)
    cb.set_label("% of initial sessions remaining")
    for side in ax.spines.values():
        side.set_visible(False)
    fig.savefig(a.out_dir / "supp_figure14_attrition_by_site.png", dpi=a.dpi, bbox_inches="tight")
    plt.close(fig)
    print("  wrote figure6_attrition_by_group.png, supp_figure14_attrition_by_site.png")


if __name__ == "__main__":
    main()
