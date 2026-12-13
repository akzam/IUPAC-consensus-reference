# Paper figures and tables

Scripts that rebuild the manuscript figures from the hap.py outputs in `data/happy_outputs/` and the precision-recall curves in `data/roc/`.

> Saidin A, Ricos MG, Dibbens LM. IUPAC encoding of common SNPs in GRCh38 increases short-read variant recall in low-mappability regions, with caller-dependent precision: a stratified benchmark with novoAlign. Manuscript in preparation (2026).

## Reproduce everything

```bash
pip install -r requirements-figures.txt
make figures        # writes paper/figures/output/
make test           # checks the numbers against the manuscript
```

Each script also runs alone, takes `--outdir` and `--formats`, and writes a `*_values.csv` with the plotted numbers beside each figure.

## Figures

| Manuscript | Script | Input | Output |
|---|---|---|---|
| Fig. 2 (IUPAC effect by region, caller and variant type) | `figures/figure2_effect_heatmaps.py` | `data/happy_outputs` | `figure2_effect_heatmaps.*`, `figure2_values.csv` |
| Fig. 3 (operating points: IUPAC, novoAlign/GRCh38, BWA-MEM) | `figures/figure3_operating_points.py` | `data/happy_outputs` | `figure3_operating_points.*`, `figure3_values.csv` |
| Fig. 4 (precision-recall curves, HG002), Supp. Figs S2 (HG001) and S3 (HG005) | `figures/figure4_precision_recall.py` | `data/roc/roc_curves_selected.csv.gz` | `figure4_precision_recall_HG002.*`, `figureS2_...HG001.*`, `figureS3_...HG005.*` |
| Supp. Fig. S1 (12 reference configurations, low mappability) | `figures/figureS1_reference_configs.py` | `data/happy_outputs` | `figureS1_reference_configs.*`, `figureS1_values.csv` |

`figures/common.py` holds the shared loaders (overall hap.py rows only, `Subtype` = `*`, `Genotype` = `*`), the pipeline names and the median and same-sign summaries. Values are the median of HG001, HG002 and HG005; a dagger marks a change whose sign differs between samples.

## Tables

| Supplementary table | How to rebuild |
|---|---|
| S1 to S6 (IUPAC effect, aligner effect, combined effect, CMRG and MHC, per sample, SNP counts) | Median and range tables from `data/happy_outputs`; `scripts/calculate_fp_burden.py` reports the same quantities (see `docs/usage_manual.md`). The workbook assembly itself is not scripted here. |
| S7 (matched-precision recall, matched-recall precision, maximum F1) | `scripts/matched_precision.py`; precomputed in `data/roc/matched_precision_all.csv` and `matched_precision_summary.csv` |

## Notes

* hap.py `Subset` = `*` is the whole benchmark region, not the `AllAutosomes` stratification, which is a separate row. The figures label them "All autosomes" only for `AllAutosomes`.
* The matched-precision recomputation from `data/roc/roc_curves_selected.csv.gz` covers the low-mappability and segmental-duplication strata for the main IUPAC reference and BWA-MEM. Other rows of `matched_precision_all.csv` need the full ROC outputs; see `data/roc/README.md`.
* `figures/output/` is generated and not tracked by git.
