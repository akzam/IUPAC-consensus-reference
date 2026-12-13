# Precision-recall (QUAL) data

Inputs for Fig. 4, Supplementary Figs S2 and S3 and Supplementary Table S7 of the manuscript.

| File | Content |
|---|---|
| `roc_curves_selected.csv.gz` | Precision-recall curves by QUAL threshold, from hap.py `--roc QUAL`. 3 samples x 3 pipelines (novoAlign/IUPAC gnomAD r3 pan-human AF >=10%, novoAlign/GRCh38, BWA-MEM/GRCh38) x 3 callers x SNV/INDEL x low-mappability regions and segmental duplications. Input of `paper/figures/figure4_precision_recall.py`. |
| `matched_precision_all.csv` | Matched-precision recall change and maximum-F1 change for every sample, caller, variant type, region and test pipeline in Supplementary Table S7 (also the HG002 CMRG and MHC truth sets). |
| `matched_precision_summary.csv` | Median, minimum and maximum across HG001, HG002 and HG005 (Supplementary Table S7A). |

## Columns of `roc_curves_selected.csv.gz`

`sample`, `truth_set`, `pipeline` (names as in `data/happy_outputs/README.md`), `caller`, `type` (SNP, INDEL), `subset` (hap.py stratification), `flt` (ALL or PASS), `qual`, `recall`, `precision` (proportions, 0-1).

`qual` is the QUAL threshold of a curve point. `qual = *` is the operating point of the whole call set: `flt = ALL` is QUAL >=1, `flt = PASS` is QUAL >=30. These points are identical to the `extended.csv` rows in `data/happy_outputs`. Curve points are kept for `flt = ALL` only.

## Definitions

See `scripts/matched_precision.py` and Section 9 of the Supplementary Methods. For a test curve and the novoAlign/GRCh38 all-calls point (R0, P0): matched-precision recall change = highest recall on the test curve with precision >= P0, minus R0; maximum-F1 change = maximum F1 on the test curve minus that on the GRCh38 curve. Values are in percent or percentage points.

## Regenerating

The full hap.py ROC outputs (about 17 GB zipped) are not in the repository. The extracted tables produced by step 1 (about 0.7 GB for all five truth sets, original run names) are archived at <https://doi.org/10.5281/zenodo.25141197>.

```bash
# 1. cut the hap.py roc.all.csv.gz files down to the stratifications used (one run per sample or truth set)
python scripts/extract_roc_subsets.py <dir with HG001 roc.all files> roc_subsets_HG001.csv.gz
python scripts/extract_roc_subsets.py <dir with HG002 roc.all files> roc_subsets_HG002.csv.gz
python scripts/extract_roc_subsets.py <dir with HG005 roc.all files> roc_subsets_HG005.csv.gz

# 2. compact curve table with standardised names (this file)
python scripts/build_roc_curves.py roc_subsets_HG001.csv.gz roc_subsets_HG002.csv.gz roc_subsets_HG005.csv.gz \
    -o data/roc/roc_curves_selected.csv.gz

# 3. matched precision and maximum F1
python scripts/matched_precision.py data/roc/roc_curves_selected.csv.gz -o matched.csv --summary summary.csv
```

`matched_precision_all.csv` also covers the whole benchmark region, the MHC stratification, the AF >=30% and 1000 Genomes references and the HG002 CMRG and MHC truth sets. Rebuild those rows with `build_roc_curves.py --pipelines all --subsets '*' lowmappabilityall segdups alllowmapandsegdupregions MHC` (and the `HG002_CMRG` and `HG002_MHC` runs). The rows for low-mappability regions and segmental duplications in `matched_precision_all.csv` are checked against `roc_curves_selected.csv.gz` by `tests/test_figures.py`.
