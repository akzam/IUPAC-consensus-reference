#!/usr/bin/env python3
"""Supplementary Fig. S1. Effect of IUPAC encoding across reference configurations.

Change in recall against change in precision (novoAlign/IUPAC minus novoAlign/GRCh38, all
calls, median of three samples) in low-mappability regions for each of the 12 configurations,
by variant type (A-C SNVs, D-F INDELs) and caller. Colour shows the SNP source and marker
shape the allele-frequency threshold.

Source data: data/happy_outputs. Plotted values are written to figureS1_values.csv.

    python paper/figures/figureS1_reference_configs.py
"""
from pathlib import Path

import pandas as pd

from common import (CALLERS, CONTROL, LM, common_args, load_happy, median_change, save, setup_style)

COLOURS = {"gnomAD pan-human": "#2a6fdb", "gnomAD population-specific": "#f07030", "1000 Genomes": "#00b48a"}


def classify(pipeline):
    """(group, AF threshold) of an IUPAC pipeline name such as novoalign-IUPAC-gnomADr3-AFR-AF30."""
    _, _, source, pop, af = pipeline.split("-")
    if source == "1KG":
        return "1000 Genomes", af
    return ("gnomAD pan-human" if pop == "ALL" else "gnomAD population-specific"), af


def main():
    args = common_args(__doc__).parse_args()
    plt = setup_style()
    from matplotlib.lines import Line2D

    df = load_happy(subsets=[LM])
    tests = sorted(p for p in df.pipeline.unique() if "-IUPAC-" in p)
    rows = []
    for t in tests:
        r = median_change(df, t, CONTROL, "ALL")
        r["pipeline"] = t
        rows.append(r)
    res = pd.concat(rows, ignore_index=True)
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    res.to_csv(Path(args.outdir) / "figureS1_values.csv", index=False)

    fig, axes = plt.subplots(2, 3, figsize=(10.5, 7.2))
    letters = "ABCDEF"
    for k, ax in enumerate(axes.ravel()):
        vt = "SNP" if k < 3 else "INDEL"
        cl, cn = CALLERS[k % 3]
        ax.axhline(0, color="#999999", lw=1)
        ax.axvline(0, color="#999999", lw=1)
        for r in res[(res.type == vt) & (res.caller == cl)].itertuples():
            grp, af = classify(r.pipeline)
            ax.plot(r.dRecall, r.dPrecision, "o" if af == "AF10" else "D", color=COLOURS[grp],
                    mec="white", mew=1, ms=8)
        ax.set_title("%s. %s, %s" % (letters[k], "SNV" if vt == "SNP" else "INDEL", cn), loc="left")
        ax.set_xlabel("Recall change (pp)")
        ax.set_ylabel("Precision change (pp)")
        ax.grid(color="#eeeeee")
    handles = [Line2D([], [], marker="o", ls="", color=c, label=g) for g, c in COLOURS.items()]
    handles += [Line2D([], [], marker="o", ls="", color="#555555", label="AF≥10%"),
                Line2D([], [], marker="D", ls="", color="#555555", label="AF≥30%")]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.subplots_adjust(hspace=0.35, wspace=0.32)
    for p in save(fig, args.outdir, "figureS1_reference_configs", args.formats):
        print("wrote", p)


if __name__ == "__main__":
    main()
