# IUPAC-encoded SNPs in a linear GRCh38 reference

[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Workflow and reporting scripts for:

> Saidin A, Ricos MG, Dibbens LM. IUPAC-encoded common SNPs in the GRCh38 reference and short-read variant calling in difficult genomic regions: a stratified benchmark with novoAlign. Manuscript in preparation (2026). An earlier version is on bioRxiv (https://doi.org/10.64898/2026.08.12.744558).

Common SNP alleles are written into GRCh38.p13 as IUPAC ambiguity codes, which keeps the reference's contigs, lengths and coordinates. Reads are aligned with novoAlign, which scores a read base as a match if it matches any base an IUPAC code allows. The main comparison is novoAlign/IUPAC against novoAlign/GRCh38, which differ only in the reference; BWA-MEM/GRCh38 is included as standard practice.

The results are descriptive: three GIAB samples (HG001, HG002, HG005), three callers, two call filters and 12 reference configurations.

---

## Contents

| I want to... | Go to... |
|--------------|----------|
| Build an IUPAC reference | [`docs/consensus_generation.md`](docs/consensus_generation.md) |
| Run the reporting script | [`docs/usage_manual.md`](docs/usage_manual.md) |
| See the formulas | [`docs/supplemental_methods.md`](docs/supplemental_methods.md) |
| Read the technical specification | [`docs/technical_manual.md`](docs/technical_manual.md) |
| Reproduce the figures | [`paper/README.md`](paper/README.md) (`make figures`) |
| Precision-recall (QUAL) data | [`data/roc/README.md`](data/roc/README.md) |

```
IUPAC-consensus-reference/
├── docs/                    # Methods, usage and technical documentation
├── scripts/
│   ├── calculate_fp_burden.py   # Reporting script (reads hap.py outputs)
│   ├── extract_roc_subsets.py   # hap.py ROC files -> long table (step 1)
│   ├── build_roc_curves.py      # standardised compact curve table (step 2)
│   └── matched_precision.py     # matched-precision recall and maximum F1
├── examples/
│   ├── happy_outputs/       # Real hap.py rows: 3 samples x 3 callers x 3 pipelines
│   └── manifests/           # Manifests for the examples
├── data/
│   ├── happy_outputs/       # hap.py extended.csv for every sample, pipeline and caller
│   └── roc/                 # QUAL precision-recall curves and matched-precision tables
├── paper/figures/           # Scripts for the manuscript figures (make figures)
├── tests/                   # pytest suite, including an end-to-end check on the examples
└── .github/                 # Issue templates and CI
```

The full hap.py outputs for every sample, pipeline and caller are archived with release v6.1.0 at <https://doi.org/10.5281/zenodo.25141084>. The extracted QUAL precision-recall tables for all reference configurations are archived at <https://doi.org/10.5281/zenodo.25141197>.

---

## Software versions

All commands were run with the following software versions (use of Conda or Docker is recommended to replicate the environment):

| Tool | Version |
|------|---------|
| bcftools | 1.9 |
| novoUtil (Novocraft) | 4.04.02 |
| novoAlign | 4.04.02 |
| BWA‑MEM | 0.7.18 |
| samtools | 1.17 |
| FreeBayes | 1.3.1 |
| GATK | 4.0 |
| hap.py | 0.3.15 |

## Command line steps

Below are the exact commands used to construct IUPAC consensus references, align reads, call variants, and benchmark performance. All commands assume the required software is installed and environment variables are set.

```bash
# 1. Extract SNVs from gnomAD v3
bcftools view --exclude-types indels -Oz -o gnomADr3_snp.vcf.gz gnomADr3.vcf.gz

# 2. Filter by allele frequency (e.g., AF ≥10%)
bcftools filter -i "INFO/AF[0] >= 0.10" -Oz -o gnomADr3_SNP_AF10pc.vcf.gz gnomADr3_snp.vcf.gz

# 3. Build IUPAC consensus reference
novoutil iupac gnomADr3_SNP_AF10pc.vcf.gz GRCh38.p13.fa > GRCh38_gnomAD_AF10.fa
novoindex GRCh38_gnomAD_AF10.ndx GRCh38_gnomAD_AF10.fa

# 4. Align reads (PCR‑free, no duplicate marking)
novoalign -a --tune NOVASEQ -r Random -o BAM -c 32 \
  -d GRCh38_gnomAD_AF10.ndx \
  -f sample_R1.fastq.gz sample_R2.fastq.gz \
  > sample_novoalign_AF10.bam

novosort --pcrFree --md --kt -i -o sample_novoalign_AF10.sort.bam sample_novoalign_AF10.bam
samtools index sample_novoalign_AF10.sort.bam

# 5. Baseline alignment with BWA‑MEM
bwa mem -t 32 GRCh38.p13.fa sample_R1.fastq.gz sample_R2.fastq.gz | \
  samtools view -bS - > sample_bwa.bam
samtools sort -@ 32 sample_bwa.bam -o sample_bwa.sort.bam
samtools index sample_bwa.sort.bam

# 6. Variant calling (BCFtools, FreeBayes, GATK) – example for baseline
#    All three callers: keep calls with QUAL >= 1 (the ALL operating point),
#    then set FILTER to PASS for calls with QUAL >= 30 and LowQual otherwise
#    (the PASS operating point). Calls below QUAL 30 stay in the VCF, so hap.py
#    reports both operating points from one file.
bcftools mpileup -Ou -f GRCh38.p13.fa sample_bwa.sort.bam | \
  bcftools call -f GQ -mv -Ou | \
  bcftools filter -e 'QUAL<1' -Ou | \
  bcftools filter -s LowQual -e 'QUAL<30' -Oz -o sample_bcftools.vcf.gz

freebayes -f GRCh38.p13.fa -F 0.01 -C 5 sample_bwa.sort.bam | \
  bcftools filter -e 'QUAL<1' -Ou | \
  bcftools filter -s LowQual -e 'QUAL<30' -Oz -o sample_freebayes.vcf.gz

gatk HaplotypeCaller -R GRCh38.p13.fa -I sample_bwa.sort.bam -O sample_gatk.raw.vcf.gz
bcftools filter -e 'QUAL<1' -Ou sample_gatk.raw.vcf.gz | \
  bcftools filter -s LowQual -e 'QUAL<30' -Oz -o sample_gatk.vcf.gz

for V in sample_bcftools.vcf.gz sample_freebayes.vcf.gz sample_gatk.vcf.gz; do bcftools index -t $V; done

# (Repeat variant calling for each consensus BAM)

# 7. Benchmarking with hap.py (run once per query VCF in the working directory)
#    happy : hap.py 0.3.15 Singularity image
#    TVCF  : GIAB v4.2.1 truth VCF for the sample (or the CMRG / MHC truth VCF)
#    CONF  : matching confident-region BED
#    REF   : GRCh38.p13 FASTA;  SDF : RTG SDF template of the same reference
#    STRAT : GIAB v3.6 stratification TSV;  RTG : path to rtg (vcfeval engine)
for VCF in *.vcf.gz
do
	ID=`echo $VCF | sed 's/\.vcf.gz//g'`
	mkdir $ID
	mkdir $ID/tmp
	singularity run $happy /opt/hap.py/bin/hap.py $TVCF $VCF \
		--threads 32 \
		-f $CONF \
		-r $REF \
		-X -V \
		-o $ID/$ID"_happy_strat" \
		--roc QUAL \
		--scratch-prefix $ID/tmp \
		--force-interactive \
		--stratification $STRAT \
		--engine-vcfeval-path $RTG \
		--engine vcfeval \
		--engine-vcfeval-template $SDF \
		> $ID"_happy.log" 2>&1
done
# Outputs per VCF: *.extended.csv (overall and subtype rows per stratification,
# ALL and PASS) and *.roc.*.csv.gz (precision-recall by QUAL threshold).
```

---

## Reproducing the figures

```bash
pip install -r requirements-figures.txt
make figures    # Fig. 2, 3, 4 and Supp. Figs S1-S3 into paper/figures/output/
make test       # compares the results with the numbers in the manuscript
```

See [`paper/README.md`](paper/README.md) for the figure-to-script map and [`data/roc/README.md`](data/roc/README.md) for the precision-recall workflow.

---

## Reporting script

`scripts/calculate_fp_burden.py` reads pairs of hap.py `extended.csv` files (baseline and test pipeline) and reports, per stratification and filter:

- recall and precision change in percentage points, from hap.py's `METRIC.Recall` (truth side) and `METRIC.Precision` (query side);
- additional true positives (change in `TRUTH.TP`), additional false negatives (change in `TRUTH.FN`) and additional false positives (change in `QUERY.FP`);
- net benefit (additional TP minus additional FP) and counts per Mbp of confident region.

Only the overall hap.py row of each variant type (`Subtype` = `*`) is used. Each sample contributes one value to each median. Counts are never summed across callers, conditions, filters or subtypes, and summing across regions needs an explicit flag because GIAB stratifications overlap. See [`docs/CHANGELOG.md`](docs/CHANGELOG.md) for the corrections made in v6.0.0.

### Installation

```bash
git clone https://github.com/akzam/IUPAC-consensus-reference.git
cd IUPAC-consensus-reference
pip install pandas numpy pytest
pytest tests/ -v
```

### Example

```bash
python scripts/calculate_fp_burden.py \
    --manifest examples/manifests/iupac_vs_novoalign_GRCh38.csv \
    --output-prefix example_output/run \
    --filters ALL PASS
```

The example uses real hap.py rows (all autosomes, low mappability and segmental duplications) for the gnomAD r3 AF ≥10% reference. `tests/test_burden.py` checks the resulting values for HG002 against values computed independently from the same files.

See [`docs/usage_manual.md`](docs/usage_manual.md) for all options.

---

## Licence

MIT; see [LICENSE](LICENSE).

## Contact

Open a [GitHub issue](https://github.com/akzam/IUPAC-consensus-reference/issues), or contact Leanne M. Dibbens (leanne.dibbens@adelaide.edu.au).
