#!/usr/bin/env python3
"""Step 1 of the precision-recall workflow: cut hap.py *.roc.all.csv.gz files down to the
stratifications used in the paper and write one gzipped long table.

hap.py is run with `--roc QUAL` (see README, step 7), which writes
`<prefix>.roc.all.csv.gz` next to the `extended.csv`: recall and precision at every QUAL
threshold, for every stratification, variant type and filter.

Keeps rows with Subtype '*' and Genotype '*' and Subset in KEEP. Run it once per group of
runs (one directory per sample or truth set). The directory name becomes the `folder` column.

Expected file names: <sample>_<config>_<caller>_LF_happy_rtg[_suffix].roc.all.csv.gz, with
config one of GRCh38fs_nv4 (novoAlign/GRCh38), bwakit (BWA-MEM/GRCh38), 1KG_AF10pc,
gnomADr3_AF10pc, gnomADr3_AFRAF30pc, ... (see PIPELINES in build_roc_curves.py).

Usage:
    python scripts/extract_roc_subsets.py <dir with hap.py roc.all files> roc_subsets_HG002.csv.gz
"""
import csv
import gzip
import os
import re
import sys

KEEP = {"*", "lowmappabilityall", "segdups", "alllowmapandsegdupregions",
        "notinalldifficultregions", "AllAutosomes", "MHC"}
PAT = re.compile(r"^(?P<sample>HG00\d)_(?P<config>.+)_(?P<caller>bcftools|freebayes|gatk)"
                 r"_LF_happy_rtg(?:_[A-Za-z0-9]+)?\.roc\.all\.csv\.gz$")


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    root, out = sys.argv[1], sys.argv[2]
    files = []
    for d, _, fs in os.walk(root):
        for f in fs:
            m = PAT.match(f)
            if m:
                files.append((os.path.join(d, f), os.path.basename(d), m))
    files.sort()
    print("%d roc.all files found" % len(files), file=sys.stderr)
    writer, n_out = None, 0
    with gzip.open(out, "wt", newline="") as fo:
        for i, (path, folder, m) in enumerate(files, 1):
            with gzip.open(path, "rt", newline="") as fi:
                r = csv.DictReader(fi)
                if writer is None:
                    writer = csv.DictWriter(fo, fieldnames=["folder", "sample", "config", "caller"] + r.fieldnames)
                    writer.writeheader()
                kept = 0
                for row in r:
                    if row.get("Subset") not in KEEP:
                        continue
                    if row.get("Subtype", "*") != "*" or row.get("Genotype", "*") != "*":
                        continue
                    row.update(folder=folder, sample=m["sample"], config=m["config"], caller=m["caller"])
                    writer.writerow(row)
                    kept += 1
                n_out += kept
            print("[%d/%d] %s/%s: %d rows" % (i, len(files), folder, os.path.basename(path), kept), file=sys.stderr)
    print("Done: %d rows -> %s" % (n_out, out), file=sys.stderr)


if __name__ == "__main__":
    main()
