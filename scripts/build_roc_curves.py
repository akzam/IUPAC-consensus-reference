#!/usr/bin/env python3
"""Step 2 of the precision-recall workflow: compact curve table with standardised names.

Reads the long tables written by extract_roc_subsets.py and writes the table used by the
figure and matched-precision scripts (data/roc/roc_curves_selected.csv.gz):

    sample, truth_set, pipeline, caller, type, subset, flt, qual, recall, precision

  * `pipeline` uses the names of data/happy_outputs (novoalign-GRCh38, bwamem-GRCh38,
    novoalign-IUPAC-gnomADr3-ALL-AF10, ...).
  * `qual` is the QUAL threshold, or '*' for the operating point of the whole call set
    (flt ALL: QUAL >= 1; flt PASS: QUAL >= 30).
  * Curve rows (qual != '*') are kept for the ALL filter only; '*' rows for ALL and PASS.
  * recall and precision are proportions (0-1), as in hap.py.

Defaults reproduce the shipped file: pipelines novoAlign/IUPAC (gnomAD r3 AF >= 10%),
novoAlign/GRCh38 and BWA-MEM/GRCh38; low-mappability regions and segmental duplications.
Use --pipelines all --subsets '*' lowmappabilityall segdups alllowmapandsegdupregions MHC to
build the larger table behind Supplementary Table S7 (about 15 MB per sample).

Usage:
    python scripts/build_roc_curves.py roc_subsets_HG001.csv.gz roc_subsets_HG002.csv.gz \
        roc_subsets_HG005.csv.gz -o data/roc/roc_curves_selected.csv.gz
"""
import argparse
import csv
import gzip
import re

TRUTH_SET = {"HG001": "GIAB-v4.2.1", "HG002": "GIAB-v4.2.1", "HG005": "GIAB-v4.2.1",
             "HG002_CMRG": "CMRG-v1.00", "HG002_MHC": "MHC"}
DEFAULT_PIPELINES = ["novoalign-IUPAC-gnomADr3-ALL-AF10", "novoalign-GRCh38", "bwamem-GRCh38"]
DEFAULT_SUBSETS = ["lowmappabilityall", "segdups"]


def pipeline_name(config):
    """Map an original run label (GRCh38fs_nv4, bwakit, gnomADr3_AFRAF10pc, ...) to a pipeline name."""
    if config == "GRCh38fs_nv4":
        return "novoalign-GRCh38"
    if config == "bwakit":
        return "bwamem-GRCh38"
    m = re.match(r"^(1KG|gnomADr3)_(AFR|ASJ|EAS|NFE)?AF(10|30)pc$", config)
    if m:
        return "novoalign-IUPAC-%s-%s-AF%s" % (m.group(1), m.group(2) or "ALL", m.group(3))
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+", help="long tables from extract_roc_subsets.py")
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--pipelines", nargs="+", default=DEFAULT_PIPELINES, help="pipeline names, or 'all'")
    ap.add_argument("--subsets", nargs="+", default=DEFAULT_SUBSETS)
    a = ap.parse_args()
    keep_p = None if a.pipelines == ["all"] else set(a.pipelines)
    keep_s = set(a.subsets)
    n = 0
    with gzip.open(a.output, "wt", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(["sample", "truth_set", "pipeline", "caller", "type", "subset", "flt", "qual", "recall", "precision"])
        for path in a.inputs:
            with gzip.open(path, "rt", newline="") as fi:
                for row in csv.DictReader(fi):
                    if row["Subset"] not in keep_s:
                        continue
                    pl = pipeline_name(row["config"])
                    if pl is None or (keep_p is not None and pl not in keep_p):
                        continue
                    flt, qual = row["Filter"], row["QQ"]
                    if qual != "*" and flt != "ALL":
                        continue
                    if row["METRIC.Precision"] == "":
                        continue
                    w.writerow([row["sample"], TRUTH_SET[row["folder"]], pl, row["caller"], row["Type"],
                                row["Subset"], flt, qual, "%.6f" % float(row["METRIC.Recall"]),
                                "%.6f" % float(row["METRIC.Precision"])])
                    n += 1
            print("%s done (%d rows so far)" % (path, n))


if __name__ == "__main__":
    main()
