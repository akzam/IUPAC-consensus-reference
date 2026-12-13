#!/usr/bin/env python3
"""Figure 4 (HG002) and Supplementary Figs S2 (HG001) and S3 (HG005): precision-recall curves.

Precision-recall curves by QUAL threshold for novoAlign/IUPAC (gnomAD r3 AF >= 10%),
novoAlign/GRCh38 and BWA-MEM/GRCh38. Rows: callers. Columns: low-mappability SNVs and INDELs,
segmental-duplication SNVs and INDELs. Circles mark all calls (QUAL >= 1) and squares mark PASS
(QUAL >= 30). Axis ranges differ between panels.

Source data: data/roc/roc_curves_selected.csv.gz (see data/roc/README.md).

    python paper/figures/figure4_precision_recall.py                 # all three samples
    python paper/figures/figure4_precision_recall.py --samples HG002
"""
from pathlib import Path

import numpy as np
import pandas as pd

from common import (BWA, CALLERS, CONTROL, LM, MAIN, ROC_DIR, SD, common_args, save, setup_style)

LINES = [(MAIN, "novoAlign / IUPAC (gnomAD AF≥10%)", "#2a6fdb"),
         (CONTROL, "novoAlign / GRCh38", "#e07b00"),
         (BWA, "BWA-MEM / GRCh38", "#7a7a7a")]
PANELS = [(LM, "SNP", "Low mappability, SNVs"), (LM, "INDEL", "Low mappability, indels"),
          (SD, "SNP", "Segmental duplications, SNVs"), (SD, "INDEL", "Segmental duplications, indels")]
NAMES = {"HG002": "figure4_precision_recall_HG002", "HG001": "figureS2_precision_recall_HG001",
         "HG005": "figureS3_precision_recall_HG005"}


def draw(curves, sample, plt, outdir, formats):
    from matplotlib.lines import Line2D
    d = curves[(curves["sample"] == sample) & (curves.truth_set == "GIAB-v4.2.1")]
    fig, ax = plt.subplots(3, 4, figsize=(15, 10.5))
    for i, (cl, cn) in enumerate(CALLERS):
        for j, (sub, ty, title) in enumerate(PANELS):
            a = ax[i, j]
            pts = []
            for pl, _, col in LINES:
                g = d[(d.pipeline == pl) & (d.caller == cl) & (d.type == ty) & (d.subset == sub)]
                curve = g[(g.flt == "ALL") & (g.qual != "*")].copy()
                curve["q"] = curve.qual.astype(float)
                curve = curve.sort_values("q")
                curve = curve[curve.recall > 0.3]
                a.plot(curve.recall * 100, curve.precision * 100, color=col, lw=1.6)
                o = g[(g.flt == "ALL") & (g.qual == "*")].iloc[0]
                p = g[(g.flt == "PASS") & (g.qual == "*")].iloc[0]
                a.plot(o.recall * 100, o.precision * 100, "o", color=col, ms=7, mec="white", mew=1.2, zorder=5)
                a.plot(p.recall * 100, p.precision * 100, "s", color=col, ms=6, mec="white", mew=1.2, zorder=5)
                pts += [(o.recall, o.precision), (p.recall, p.precision)]
            r = np.array(pts) * 100
            a.set_xlim(r[:, 0].min() - 6, r[:, 0].max() + 2)
            a.set_ylim(max(r[:, 1].min() - 6, 0), min(r[:, 1].max() + 3, 100.5))
            a.grid(alpha=0.25, lw=0.5)
            a.tick_params(labelsize=9)
            if i == 0:
                a.set_title(title, fontsize=11)
            if j == 0:
                a.set_ylabel("%s\nPrecision (%%)" % cn, fontsize=10)
            if i == 2:
                a.set_xlabel("Recall (%)", fontsize=10)
    handles = [Line2D([], [], color=c, lw=1.6, label=l) for _, l, c in LINES]
    handles += [Line2D([], [], marker="o", ls="", color="k", ms=7, label="All calls (QUAL ≥ 1)"),
                Line2D([], [], marker="s", ls="", color="k", ms=6, label="PASS (QUAL ≥ 30)")]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=10, bbox_to_anchor=(0.5, -0.005))
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    for p in save(fig, outdir, NAMES[sample], formats):
        print("wrote", p)
    plt.close(fig)


def main():
    ap = common_args(__doc__)
    ap.add_argument("--curves", default=str(ROC_DIR / "roc_curves_selected.csv.gz"))
    ap.add_argument("--samples", nargs="+", default=["HG002", "HG001", "HG005"], choices=sorted(NAMES))
    args = ap.parse_args()
    plt = setup_style()
    curves = pd.read_csv(args.curves, dtype={"qual": str})
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    for s in args.samples:
        draw(curves, s, plt, args.outdir, args.formats)


if __name__ == "__main__":
    main()
