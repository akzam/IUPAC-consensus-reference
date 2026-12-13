"""Shared helpers for the manuscript figure scripts.

All figures are computed from files in this repository:
  * data/happy_outputs/   hap.py extended.csv.gz outputs (Figs 2, 3, S1)
  * data/roc/             QUAL precision-recall curves (Figs 4, S2, S3)
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
HAPPY_DIR = ROOT / "data" / "happy_outputs"
ROC_DIR = ROOT / "data" / "roc"
DEFAULT_OUT = ROOT / "paper" / "figures" / "output"

SAMPLES = ["HG001", "HG002", "HG005"]
CALLERS = [("bcftools", "BCFtools"), ("freebayes", "FreeBayes"), ("gatk", "GATK")]
CALLER_COLOURS = {"bcftools": "#2a6fdb", "freebayes": "#f07030", "gatk": "#00b48a"}

# Pipeline names follow data/happy_outputs/README.md
MAIN = "novoalign-IUPAC-gnomADr3-ALL-AF10"   # main configuration (gnomAD r3 pan-human AF >= 10%)
CONTROL = "novoalign-GRCh38"                # control: novoAlign on unmodified GRCh38.p13
BWA = "bwamem-GRCh38"                       # standard practice

# (hap.py Subset value, label used in figures)
REGIONS = [
    ("AllAutosomes", "All autosomes"),
    ("alldifficultregions", "Difficult regions"),
    ("lowmappabilityall", "Low mappability"),
    ("segdups", "Segmental dup."),
    ("AllHomopolymers_ge7bp_imperfectge11bp_slop5", "Homopolymers"),
    ("AllTandemRepeats", "Tandem repeats"),
]
LM, SD = "lowmappabilityall", "segdups"


def pipeline_name(row):
    """Pipeline name from an index.csv row."""
    if row.reference == "GRCh38":
        return "%s-GRCh38" % row.aligner
    return "%s-IUPAC-%s-%s-AF%d" % (row.aligner, row.snp_source, row.population,
                                    int(row.af_threshold_pct))


def load_happy(truth_set="GIAB-v4.2.1", subsets=None, data_dir=HAPPY_DIR):
    """Overall rows (Subtype '*', Genotype '*') of every hap.py output for one truth set.

    Returns one row per sample, pipeline, caller, type, subset and filter, with
    recall and precision in percent (hap.py METRIC.Recall / METRIC.Precision * 100).
    """
    data_dir = Path(data_dir)
    index = pd.read_csv(data_dir / "index.csv")
    index = index[index["truth_set"] == truth_set]
    cols = ["Type", "Subtype", "Subset", "Filter", "Genotype", "METRIC.Recall", "METRIC.Precision"]
    frames = []
    for r in index.itertuples():
        d = pd.read_csv(data_dir / r.file, usecols=cols)
        d = d[(d["Subtype"] == "*") & (d["Genotype"] == "*")]
        if subsets is not None:
            d = d[d["Subset"].isin(subsets)]
        frames.append(pd.DataFrame({
            "sample": r.sample, "pipeline": pipeline_name(r), "caller": r.caller,
            "type": d["Type"].values, "subset": d["Subset"].values, "flt": d["Filter"].values,
            "recall": d["METRIC.Recall"].values * 100.0,
            "precision": d["METRIC.Precision"].values * 100.0}))
    return pd.concat(frames, ignore_index=True)


def paired(df, test, base, flt="ALL"):
    """Per-sample change (test minus base) in recall and precision, in percentage points."""
    keys = ["sample", "caller", "type", "subset"]
    a = df[(df.pipeline == test) & (df.flt == flt)][keys + ["recall", "precision"]]
    b = df[(df.pipeline == base) & (df.flt == flt)][keys + ["recall", "precision"]]
    m = a.merge(b, on=keys, suffixes=("_test", "_base"))
    m["dRecall"] = m.recall_test - m.recall_base
    m["dPrecision"] = m.precision_test - m.precision_base
    return m


def median_change(df, test, base, flt="ALL"):
    """Median across samples of the per-sample change, plus 'same sign in all samples'."""
    m = paired(df, test, base, flt)
    g = m.groupby(["caller", "type", "subset"])
    out = g[["dRecall", "dPrecision"]].median()
    for c in ("dRecall", "dPrecision"):
        out[c + "_consistent"] = g[c].apply(lambda s: bool((s > 0).all() or (s < 0).all()))
    out["n_samples"] = g.size()
    return out.reset_index()


def setup_style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#555555", "axes.labelcolor": "#333333",
                         "xtick.color": "#333333", "ytick.color": "#333333",
                         "pdf.fonttype": 42, "savefig.dpi": 300})
    return plt


def save(fig, outdir, name, formats=("png", "pdf")):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in formats:
        p = outdir / ("%s.%s" % (name, ext))
        fig.savefig(p, bbox_inches="tight")
        paths.append(p)
    return paths


def common_args(description):
    import argparse
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("--outdir", default=str(DEFAULT_OUT), help="output directory")
    ap.add_argument("--formats", nargs="+", default=["png", "pdf"])
    return ap
