#!/usr/bin/env python3
"""Figure 3. Recall and precision of each pipeline at two operating points.

Median recall and precision of HG001, HG002 and HG005 for SNVs (A, B) and INDELs (C, D) in
low-mappability regions (A, C) and segmental duplications (B, D). Marker shape shows the
pipeline and colour the caller. Filled markers: all calls (QUAL >= 1, ALL); open markers:
calls with QUAL >= 30 (PASS). Lines join the two operating points of one pipeline.

Source data: data/happy_outputs. Plotted values are written to figure3_values.csv.

    python paper/figures/figure3_operating_points.py
"""
from pathlib import Path

from common import (BWA, CALLERS, CALLER_COLOURS, CONTROL, LM, MAIN, SD, common_args, load_happy,
                    save, setup_style)

PIPELINES = [(BWA, "s", "BWA-MEM / GRCh38"), (CONTROL, "^", "novoAlign / GRCh38"),
             (MAIN, "o", "novoAlign / IUPAC")]
PANELS = [("A. SNV, low mappability", "SNP", LM), ("B. SNV, segmental duplications", "SNP", SD),
          ("C. INDEL, low mappability", "INDEL", LM), ("D. INDEL, segmental duplications", "INDEL", SD)]


def main():
    args = common_args(__doc__).parse_args()
    plt = setup_style()
    from matplotlib.lines import Line2D

    df = load_happy(subsets=[LM, SD])
    df = df[df.pipeline.isin([p for p, _, _ in PIPELINES])]
    med = df.groupby(["pipeline", "caller", "type", "subset", "flt"])[["recall", "precision"]].median().reset_index()
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    med.to_csv(Path(args.outdir) / "figure3_values.csv", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(9, 8.2))
    for ax, (title, vt, reg) in zip(axes.ravel(), PANELS):
        for cl, _ in CALLERS:
            col = CALLER_COLOURS[cl]
            for pl, mk, _ in PIPELINES:
                m = med[(med.pipeline == pl) & (med.caller == cl) & (med.type == vt) & (med.subset == reg)]
                a = m[m.flt == "ALL"].iloc[0]
                p = m[m.flt == "PASS"].iloc[0]
                ax.plot([a.recall, p.recall], [a.precision, p.precision], color=col, alpha=0.55, lw=1.5, zorder=1)
                ax.plot(a.recall, a.precision, mk, color=col, ms=7, zorder=3)
                ax.plot(p.recall, p.precision, mk, mfc="white", mec=col, mew=1.8, ms=9, zorder=3)
        ax.set_xlabel("Recall (%)")
        ax.set_ylabel("Precision (%)")
        ax.set_title(title, loc="left")
        ax.grid(color="#e5e5e5", lw=0.8)
    handles = [Line2D([], [], marker="o", ls="", color=CALLER_COLOURS[c], label=n) for c, n in CALLERS]
    handles += [Line2D([], [], marker=mk, ls="", color="#555555", label=n) for _, mk, n in PIPELINES]
    handles += [Line2D([], [], marker="o", ls="", color="#555555", label="All calls (ALL)"),
                Line2D([], [], marker="o", ls="", mfc="white", mec="#555555", mew=1.8, label="Caller PASS")]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.07))
    fig.subplots_adjust(hspace=0.3, wspace=0.28)
    for p in save(fig, args.outdir, "figure3_operating_points", args.formats):
        print("wrote", p)


if __name__ == "__main__":
    main()
