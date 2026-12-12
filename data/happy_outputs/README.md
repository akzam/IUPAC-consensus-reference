# hap.py outputs

hap.py (v0.3.15, vcfeval engine) `extended.csv` outputs for every sample, pipeline and caller in the study. These are the inputs to all summary tables in the manuscript. The reporting script reads them directly:

```bash
python scripts/calculate_fp_burden.py --manifest <manifest.csv> --output-prefix out/run --filters ALL PASS
```

`calculate_fp_burden.py` reads `.csv.gz` files without decompressing them first.

## Layout

```
data/happy_outputs/
├── GIAB-v4.2.1/HG001/   HG002/   HG005/     126 files (3 samples x 14 pipelines x 3 callers)
├── CMRG-v1.00/HG002/                        42 files (HG002 only)
├── MHC/HG002/                               42 files (HG002 only)
├── stratifications/GRCh38-all-stratifications_CMRG.tsv   stratification list passed to hap.py
└── index.csv                                one row per file
```

## File names

```
{sample}_{truth set}_{pipeline}_{caller}.extended.csv.gz
```

Fields are separated by underscores; words within a field by hyphens.

| Field | Values |
|---|---|
| sample | `HG001`, `HG002`, `HG005` |
| truth set | `GIAB-v4.2.1`, `CMRG-v1.00`, `MHC` |
| pipeline | `bwamem-GRCh38` (BWA-MEM to GRCh38.p13); `novoalign-GRCh38` (novoAlign to GRCh38.p13, the control); `novoalign-IUPAC-{source}-{population}-AF{threshold}` (novoAlign to an IUPAC reference) |
| source | `gnomADr3` (gnomAD r3.0) or `1KG` (1000 Genomes, release 27022019) |
| population | `ALL` (pan-human), or gnomAD `AFR`, `ASJ`, `EAS`, `NFE` |
| threshold | alternate-allele frequency, `AF10` (≥10%) or `AF30` (≥30%) |
| caller | `bcftools`, `freebayes`, `gatk` |

Example: `HG002_GIAB-v4.2.1_novoalign-IUPAC-gnomADr3-ALL-AF10_freebayes.extended.csv.gz` is HG002, benchmarked against GIAB v4.2.1, aligned with novoAlign to the gnomAD pan-human AF ≥10% IUPAC reference, called with FreeBayes.

The 14 pipelines are BWA-MEM/GRCh38, novoAlign/GRCh38 and 12 IUPAC references (gnomAD pan-human and four populations at two thresholds, and 1000 Genomes at two thresholds).

## index.csv

| Column | Meaning |
|---|---|
| `file` | path relative to this folder |
| `original_name` | file name as produced by the analysis pipeline |
| `sample`, `truth_set`, `aligner`, `reference`, `snp_source`, `population`, `af_threshold_pct`, `caller` | parsed from the name |
| `rows` | data rows in the file |
| `sha256_uncompressed` | SHA-256 of the original `extended.csv` |
| `sha256_gz` | SHA-256 of the `.csv.gz` file here |

Check the files with:

```bash
python - <<'EOF'
import csv, hashlib
for r in csv.DictReader(open("index.csv")):
    assert hashlib.sha256(open(r["file"], "rb").read()).hexdigest() == r["sha256_gz"], r["file"]
print("all checksums match")
EOF
```

## Rows to use

Each file holds, for every stratification and for the ALL and PASS filters, one overall row per variant type (`Subtype` = `*`) and, for INDELs, nine subtype rows (I1_5, I6_15, I16_PLUS, D1_5, D6_15, D16_PLUS, C1_5, C6_15, C16_PLUS) that add up to the overall row. Use the overall rows for totals. ALL contains every call with QUAL ≥1; PASS contains calls with QUAL ≥30.

## Not included

- dbSNP b151 configurations, which were dropped from the revised analysis (see `docs/consensus_generation.md`, section 1.3).
- Precision–recall (ROC) outputs (`*.roc.*.csv.gz`); to be added.
- VCFs and BAMs.
