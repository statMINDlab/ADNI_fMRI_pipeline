"""
Multi-panel ridgeline figure of MRIQC IQMs by site, with outlier thresholds.

One column per IQM, one ridge per site, shared site labels on the left,
a dashed threshold line in each panel. Replaces joypy so all panels can live
in one matplotlib figure.

Usage (in your notebook):

    from iqm_ridgeplots import plot_iqm_ridges

    plot_iqm_ridges(
        df_iqms,
        iqms=t1_iqms,                     # column names in df_iqms
        thresholds=t1_iqms_thresh,        # list (same order) or dict {col: thr}
        labels=['EFC', 'CJV', 'FWHM', 'CNR', 'SNR', 'TPM CSF', 'TPM GM', 'TPM WM'],
        title='T1w IQMs by site',
        outfile='T1w_IQMs_by_site.png',
    )
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from scipy.stats import gaussian_kde


def _gradient(n, start=(.08, .45, .8), stop=(.8, .34, .44)):
    """n colours linearly interpolated from start to stop (top site -> bottom site)."""
    start, stop = np.array(start), np.array(stop)
    return [tuple(start + (stop - start) * t) for t in np.linspace(0, 1, n)]


def plot_iqm_ridges(
    df,
    iqms,
    thresholds=None,
    labels=None,
    by='site',
    order=None,           # explicit top-to-bottom order of groups, e.g. ['HC', 'MCI', 'AD']
    ylabel=None,          # y-axis label; defaults to the `by` column name
    hue=None,             # e.g. 'status' -> overlay retained vs excluded per group
    hue_order=None,       # e.g. ['retained', 'excluded']
    hue_colors=None,      # dict {level: colour}
    show_n=True,          # print n per group at the right margin (with hue: n per level)
    scale_by_n=True,      # with hue: ridge height proportional to n (not equal area)
    title=None,
    outfile=None,
    overlap=1.8,          # ridge height in units of row spacing (>1 = ridges overlap)
    row_height=0.17,      # inches per site; increase if labels feel cramped
    panel_width=1.6,      # inches per IQM column
    site_fontsize=7,
    title_fontsize=13,
    tick_fontsize=9,
    xlim_quantiles=None,  # e.g. (0.005, 0.995) to stop long tails squashing a panel
    start_color=(.08, .45, .8),
    stop_color=(.8, .34, .44),
    alpha=0.7,
    n_grid=300,
    dpi=300,
):
    if labels is None:
        labels = list(iqms)
    if thresholds is None:
        thresholds = {}
    elif not isinstance(thresholds, dict):
        thresholds = dict(zip(iqms, thresholds, strict=False))

    present = list(df[by].dropna().unique())
    if order is not None:
        sites = [g for g in order if g in present]
        missing = [g for g in present if g not in order]
        if missing:
            print(f"Note: {by} values not in `order` were left out: {missing}")
    else:
        sites = sorted(present, key=lambda s: str(s))
    n_sites = len(sites)
    colors = _gradient(n_sites, start_color, stop_color)
    baselines = np.arange(n_sites)[::-1].astype(float)   # first site at the top

    if hue is not None:
        hue_levels = hue_order or sorted(df[hue].dropna().unique(), key=str)
        default = [(.08, .45, .8), (.8, .34, .44), (.35, .6, .3), (.5, .5, .5)]
        hue_colors = hue_colors or {lv: default[i % 4] for i, lv in enumerate(hue_levels)}

    fig_w = panel_width * len(iqms) + 0.8 + ((0.9 if hue is not None else 0.6) if show_n else 0)
    fig_h = row_height * n_sites + 1.4
    fig, axes = plt.subplots(1, len(iqms), figsize=(fig_w, fig_h), sharey=True)
    top_in = 0.85 if title else 0.4   # inches reserved above the panels
    right_in = (1.0 if hue is not None else 0.7) if show_n else 0.1
    fig.subplots_adjust(left=0.75 / fig_w, right=1 - right_in / fig_w,
                        bottom=0.45 / fig_h, top=1 - top_in / fig_h, wspace=0.15)
    axes = np.atleast_1d(axes)

    for ax, col, lab in zip(axes, iqms, labels, strict=False):
        vals = df[col].dropna().to_numpy(dtype=float)
        if vals.size == 0:
            ax.set_title(lab, fontsize=title_fontsize, fontweight='bold')
            continue

        if xlim_quantiles:
            lo, hi = np.quantile(vals, xlim_quantiles)
        else:
            lo, hi = vals.min(), vals.max()
        thr = thresholds.get(col)
        thr_vals = [v for v in (thr.values() if isinstance(thr, dict) else [thr])
                    if v is not None and np.isfinite(v)]
        if thr_vals:
            lo, hi = min(lo, min(thr_vals)), max(hi, max(thr_vals))
        pad = 0.04 * (hi - lo if hi > lo else 1.0)
        lo, hi = lo - pad, hi + pad
        grid = np.linspace(lo, hi, n_grid)

        # draw top group first so lower ridges sit in front (joypy style)
        for k, (site, base, c) in enumerate(zip(sites, baselines, colors, strict=False)):
            sub = df.loc[df[by] == site]
            ax.axhline(base, color=c if hue is None else '0.6', lw=0.5, alpha=0.6, zorder=k)
            layers = ([(None, sub, c, alpha, 'white')] if hue is None else
                      [(lvl, sub.loc[sub[hue] == lvl], hue_colors[lvl],
                        alpha if li == 0 else alpha * 0.55, hue_colors[lvl])
                       for li, lvl in enumerate(hue_levels)])
            n_max = max([part[col].notna().sum() for _, part, *_ in layers] + [1])
            for lvl, part, col_, a_, edge in layers:
                x = part[col].dropna().to_numpy(dtype=float)
                if x.size < 2 or np.ptp(x) == 0:
                    if x.size:  # too few points for a density: mark the values
                        ax.plot(x, np.full_like(x, base), '|', color=col_, ms=5, zorder=k)
                    continue
                dens = gaussian_kde(x)(grid)
                if not np.isfinite(dens.max()) or dens.max() <= 0:
                    continue   # all values outside the plotted x-range
                h = overlap * dens / dens.max()        # each layer scaled to its own peak
                if hue is not None and scale_by_n:
                    h = h * x.size / n_max             # ...then by its share of the group's n
                y = base + h
                ax.fill_between(grid, base, y, color=col_, alpha=a_, lw=0, zorder=k)
                ax.plot(grid, y, color=edge, lw=0.6 if hue is None else 0.9, zorder=k)

        if isinstance(thr, dict):   # one cutoff per group: short dashed segment on that ridge
            for site, base in zip(sites, baselines, strict=False):
                v = thr.get(site)
                if v is not None and np.isfinite(v):
                    ax.plot([v, v], [base, base + overlap], color='black', ls='--', lw=1,
                            zorder=n_sites + 1)
        elif thr is not None:
            ax.axvline(thr, color='black', ls='--', lw=1, zorder=n_sites + 1)

        ax.set_xlim(lo, hi)
        ax.set_title(lab, fontsize=title_fontsize, fontweight='bold', pad=4)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=3, prune=None))
        ax.tick_params(axis='x', labelsize=tick_fontsize, length=3)
        for side in ('top', 'right', 'left'):
            ax.spines[side].set_visible(False)
        ax.spines['bottom'].set_linewidth(0.6)

    # site labels only on the first panel
    axes[0].set_yticks(baselines)
    axes[0].set_yticklabels([str(s) for s in sites], fontsize=site_fontsize)
    axes[0].tick_params(axis='y', length=0, pad=2)
    for ax in axes[1:]:
        ax.tick_params(axis='y', length=0)
    axes[0].set_ylim(-0.5, n_sites - 1 + overlap + 0.3)
    axes[0].set_ylabel(ylabel if ylabel is not None else by.replace('_', ' ').title(),
                       fontsize=title_fontsize - 2)

    if hue is not None:
        from matplotlib.patches import Patch
        from matplotlib.transforms import blended_transform_factory
        handles = [Patch(facecolor=hue_colors[lv], alpha=alpha, label=str(lv)) for lv in hue_levels]
        fig.legend(handles=handles, loc='upper right', ncol=len(hue_levels), frameon=False,
                   fontsize=title_fontsize - 2, bbox_to_anchor=(1 - 0.1 / fig_w, 1 - 0.1 / fig_h))
        if show_n:
            tr = blended_transform_factory(axes[-1].transAxes, axes[-1].transData)
            for site, base in zip(sites, baselines, strict=False):
                sub = df.loc[df[by] == site, hue]
                txt = ' | '.join(str((sub == lv).sum()) for lv in hue_levels)
                axes[-1].text(1.04, base + 0.15, f"n = {txt}", transform=tr, ha='left',
                              va='bottom', fontsize=site_fontsize, color='0.3', clip_on=False)

    if hue is None and show_n:
        # n behind each ridge (ridges are scaled to their own peak, so the
        # curve height says nothing about how many sessions it represents)
        from matplotlib.transforms import blended_transform_factory
        tr = blended_transform_factory(axes[-1].transAxes, axes[-1].transData)
        for site, base in zip(sites, baselines, strict=False):
            n = int((df[by] == site).sum())
            axes[-1].text(1.04, base + 0.15, f"n = {n}", transform=tr, ha='left',
                          va='bottom', fontsize=site_fontsize, color='0.3', clip_on=False)

    if title:
        fig.suptitle(title, x=0.1 / fig_w, y=1 - 0.12 / fig_h, ha='left', va='top',
                     fontsize=title_fontsize + 3, fontweight='bold')
    if outfile:
        fig.savefig(outfile, dpi=dpi, bbox_inches='tight')
    return fig, axes


def plot_retention(
    df,
    by_cols,
    status='status',
    retained='retained',
    labels=None,
    orders=None,          # dict {col: [order]} for any column that needs a custom order
    title=None,
    outfile=None,
    row_height=0.22,
    width=6.5,
    fontsize=9,
    color=(.08, .45, .8),
    dpi=300,
):
    """Horizontal bars: % of sessions retained in each category of each grouping
    variable, with n retained / n total. One stacked panel per grouping variable;
    the dashed line is the overall retention rate."""
    labels = labels or [c.replace('_', ' ').title() for c in by_cols]
    orders = orders or {}
    overall = (df[status] == retained).mean() * 100

    counts = []
    for col in by_cols:
        cats = orders.get(col) or sorted(df[col].dropna().unique(), key=str)
        counts.append((col, [c for c in cats if (df[col] == c).any()]))
    heights = [max(len(c), 1) + 1.2 for _, c in counts]

    fig_h = row_height * sum(heights) + 0.8
    fig, axes = plt.subplots(len(by_cols), 1, figsize=(width, fig_h),
                             gridspec_kw={'height_ratios': heights}, sharex=True)
    axes = np.atleast_1d(axes)
    fig.subplots_adjust(left=1.0 / width, right=1 - 1.3 / width,
                        top=1 - (0.6 if title else 0.25) / fig_h, bottom=0.45 / fig_h,
                        hspace=0.35)

    for ax, (col, cats), lab in zip(axes, counts, labels, strict=False):
        n_tot = np.array([(df[col] == c).sum() for c in cats])
        n_ret = np.array([((df[col] == c) & (df[status] == retained)).sum() for c in cats])
        pct = 100 * n_ret / np.maximum(n_tot, 1)
        y = np.arange(len(cats))[::-1]
        ax.barh(y, 100, color='0.9', height=0.75)
        ax.barh(y, pct, color=color, height=0.75)
        ax.axvline(overall, color='black', ls='--', lw=0.8)
        ax.set_yticks(y)
        ax.set_yticklabels([str(c) for c in cats], fontsize=fontsize)
        ax.tick_params(axis='y', length=0)
        for yi, r, t, p in zip(y, n_ret, n_tot, pct, strict=False):
            ax.text(101, yi, f"{p:.0f}%  ({r}/{t})", va='center', fontsize=fontsize - 1,
                    color='0.25', clip_on=False)
        ax.set_title(lab, loc='left', fontsize=fontsize + 2, fontweight='bold', pad=3)
        for side in ('top', 'right', 'left'):
            ax.spines[side].set_visible(False)
        ax.set_xlim(0, 100)
    axes[-1].set_xlabel('% of sessions retained', fontsize=fontsize + 1)
    if title:
        fig.suptitle(title, x=0.1 / width, y=1 - 0.1 / fig_h, ha='left', va='top',
                     fontsize=fontsize + 5, fontweight='bold')
    if outfile:
        fig.savefig(outfile, dpi=dpi, bbox_inches='tight')
    return fig, axes

