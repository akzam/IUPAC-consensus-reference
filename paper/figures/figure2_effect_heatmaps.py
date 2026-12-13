#!/usr/bin/env python3
"""Figure 2. Effect of IUPAC encoding by region and caller.

Change in recall and precision (novoAlign/IUPAC minus novoAlign/GRCh38; gnomAD r3 pan-human
AF >= 10% reference; all calls) for SNVs and INDELs, median of HG001, HG002 and HG005.
A dagger marks cells where the change did not have the same sign in all three samples.

Source data: data/happy_outputs (hap.py extended.csv.gz). The plotted values are also
written to figure2_values.csv.

    python paper/figures/figure2_effect_heatmaps.py
"""
from pathlib import Path

import numpy as np

from common import (CALLERS, CONTROL, MAIN, REGIONS, common_args, load_happy, median_change,
                    save, setup_style)


def main():
    args = common_args(__doc__).parse_args()
    plt = setup_style()
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("bwr_soft", ["#2f6db5", "#ffffff", "#c8342f"])

    df = load_happy(subsets=[r for r, _ in REGIONS])
    res = median_change(df, MAIN, CONTROL, "ALL")
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    res.to_csv(Path(args.outdir) / "figure2_values.csv", index=False)

    vmax = 3.6
    fig, axes = plt.subplots(2, 2, figsize=(10, 8.2))
    panels = [("SNP", "dRecall", "A. SNV: Recall change (pp)"), ("SNP", "dPrecision", "B. SNV: Precision change (pp)"),
              ("INDEL", "dRecall", "C. INDEL: Recall change (pp)"), ("INDEL", "dPrecision", "D. INDEL: Precision change (pp)")]
    for ax, (vt, metric, title) in zip(axes.ravel(), panels):
        mat = np.full((len(REGIONS), len(CALLERS)), np.nan)
        flag = np.zeros_like(mat, dtype=bool)
        for i, (reg, _) in enumerate(REGIONS):
            for j, (cl, _) in enumerate(CALLERS):
                r = res[(res.type == vt) & (res.subset == reg) & (res.caller == cl)]
                if len(r):
                    mat[i, j] = r[metric].iloc[0]
                    flag[i, j] = not r[metric + "_consistent"].iloc[0]
        im = ax.imshow(mat, cmap=cmap, vmin=-vmax, vmax=vmax, aspect="auto")
        ax.set_xticks(range(len(CALLERS)))
        ax.set_xticklabels([c for _, c in CALLERS])
        ax.set_yticks(range(len(REGIONS)))
        ax.set_yticklabels([l for _, l in REGIONS] if metric == "dRecall" else [""] * len(REGIONS))
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_title(title, loc="left")
        for i in range(len(REGIONS)):
            for j in range(len(CALLERS)):
                v = mat[i, j]
                ax.text(j, i, "%+.2f%s" % (v, "†" if flag[i, j] else ""), ha="center", va="center",
                        color="white" if abs(v) > 2.6 else "black", fontsize=10)
    cax = fig.add_axes([0.93, 0.3, 0.015, 0.4])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Change, novoAlign/IUPAC minus novoAlign/GRCh38 (pp)")
    fig.text(0.02, 0.0, "Median of HG001, HG002, HG005; gnomAD r3 AF≥10%; all calls (ALL). "
             "† sign not consistent across the three samples.", fontsize=9)
    fig.subplots_adjust(left=0.14, right=0.9, wspace=0.03, hspace=0.18)
    for p in save(fig, args.outdir, "figure2_effect_heatmaps", args.formats):
        print("wrote", p)


if __name__ == "__main__":
    main()
