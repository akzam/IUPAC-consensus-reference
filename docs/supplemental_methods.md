# Supplemental Methods

Formulas used by `scripts/calculate_fp_burden.py` (v6.0.0)

---

## 0. Rows and counting conventions

hap.py `extended.csv` files report, for each variant type, an overall row (`Subtype` = `*`) and, for INDELs, nine size and type subtype rows (I1_5, I6_15, I16_PLUS, D1_5, D6_15, D16_PLUS, C1_5, C6_15, C16_PLUS) that together make up the overall row. Only the overall row is used. Versions up to 5.3.7 summed the subtype rows with the overall row, which doubled INDEL counts and multiplied INDEL region sizes by ten.

hap.py reports truth-side and query-side counts separately. Haplotype-equivalent calls can contain different numbers of truth and query records, so the two TP counts are not interchangeable. Recall uses truth-side counts and precision uses query-side counts:

```
Recall    = TRUTH.TP / (TRUTH.TP + TRUTH.FN)      (equals hap.py METRIC.Recall)
Precision = QUERY.TP / (QUERY.TP + QUERY.FP)      (equals hap.py METRIC.Precision)
```

---

## 1. Percentage-Point Derivation

All percentage-point (pp) changes reported in the main text and tables are derived directly from hap.py `METRIC.Recall` and `METRIC.Precision` values, which are output as proportions on a 0–1 scale:

```
Recall_gain_pp     = (METRIC.Recall_consensus  - METRIC.Recall_baseline)    * 100
Precision_gain_pp  = (METRIC.Precision_consensus - METRIC.Precision_baseline) * 100
```

Raw 0–1 values are preserved in the output (`Recall_base_raw`, `Recall_cons_raw`, `Precision_base_raw`, `Precision_cons_raw`) so that every pp value can be independently recalculated. A machine-precision drift check verifies that `gain_pp` equals `(cons_raw - base_raw) * 100` (tolerance > 1e-10); any non-zero drift triggers a validation warning.

---

## 2. Absolute Burden Metrics

For each test pipeline relative to its baseline (in the paper, novoAlign/IUPAC against novoAlign/GRCh38), the script computes:

```
Additional_TP       = TRUTH.TP_test - TRUTH.TP_baseline     (truth side)
Additional_FN       = TRUTH.FN_test - TRUTH.FN_baseline     (truth side)
Additional_FP       = QUERY.FP_test - QUERY.FP_baseline     (query side)
Net_benefit         = Additional_TP - Additional_FP
Additional_TP_query = QUERY.TP_test - QUERY.TP_baseline     (reported for reference only)
```

**Interpretation.** Net benefit is a benchmark count: more true variants detected than false calls introduced when positive, the reverse when negative. It is not an estimate of clinical findings or diagnoses.

**TRUTH.TOTAL differences.** `TRUTH.TOTAL` can differ slightly between pipelines because of haplotype-aware matching (in the study data by at most 6 records, 0.03%). The script logs any difference; large differences point to different truth sets or regions.

---

## 3. TP:FP Ratio (Heuristic, for Reference Only)

The script computes two ratio variants:

**Raw ratio:**
```
TP_FP_ratio_raw = Additional_TP / Additional_FP
```

This is undefined (NaN) when both numerator and denominator are zero, positive infinity when FP = 0 and TP > 0, and negative infinity when FP = 0 and TP < 0.

**Laplace-adjusted ratio.**
To avoid division-by-zero and infinite values while preserving rank order, a conditional pseudocount adjustment is applied:

- If `Additional_TP = 0` AND `Additional_FP = 0`: **NaN** (no meaningful ratio).
- If `Additional_FP >= 0`: `(Additional_TP + 1) / (Additional_FP + 1)`
- If `Additional_FP < 0` (i.e., fewer false positives in consensus): `Additional_TP / Additional_FP` (raw ratio, preserving negative sign)

**Caveats.** Laplace (+1) smoothing biases the ratio toward 1.0, especially for small counts (bias can exceed 30% when per-Mbp counts < 2). The adjusted ratio is therefore a heuristic summary, not a formal statistical estimator. Primary interpretation should rely on the raw `Additional_TP` and `Additional_FP` counts. A formatted display string maps edge cases for readability (e.g., "inf (pure gain)", "0 (cost only)").

---

## 4. Region-Size Normalization

To enable comparison across stratifications of different genomic extents, counts are normalized by the baseline confident region size:

```
Additional_TP_per_Mbp = Additional_TP / (Subset.IS_CONF.Size_baseline / 1,000,000)
Additional_FP_per_Mbp = Additional_FP / (Subset.IS_CONF.Size_baseline / 1,000,000)
```

The baseline region size is used for both metrics to ensure the delta is referenced to a common denominator. If the consensus `Subset.IS_CONF.Size` differs from the baseline by >5% (relative), the script emits a warning, because per-Mbp normalisation assumes comparable confident regions.

**Per-100-truth variants.**
As an alternative normalisation, the script also reports:

```
Additional_TP_per_100_truth = (Additional_TP / TRUTH.TOTAL_baseline) * 100   (Additional_TP is truth side)
Additional_FP_per_100_truth = (Additional_FP / TRUTH.TOTAL_baseline) * 100
```

---

## 5. F1-Score Computation

F1 is computed as the harmonic mean of recall and precision:

```
F1 = (2 * Recall * Precision) / (Recall + Precision)
```

with protection against division by zero (F1 = NaN when Recall + Precision = 0). The percentage-point change is:

```
F1_gain_pp = (F1_consensus - F1_baseline) * 100
```

---

## 6. Aggregation Rules

The script supports three aggregation modes, all of which exclude `Sample` from the grouping keys because samples are the unit of replication.

### 6.1. Per-sample computation
For each sample, metrics are computed from the pairwise merge of baseline and test hap.py outputs, one row per Type x Subset x Filter x Genotype (Subtype is always `*`). No averaging occurs within a sample.

### 6.2. Cross-sample median and range
Across the three GIAB samples (HG001, HG002, HG005), the script reports:

- **Median:** the median of per-sample values for each metric.
- **Range:** `[minimum to maximum]` of per-sample values.
- **Count:** number of samples contributing to the group.

Grouping columns default to `Caller`, `Condition`, `Type`, `Subtype`, `Subset`, `Filter`, `Genotype`. The script stops with an error if any group holds more than one row per sample, so every median is taken across samples. Each condition (reference configuration) is summarised on its own; values are never summed across conditions.

### 6.3. Overall metrics (summed counts, not averaged)
The default overall level (`caller-condition-region`) sums SNV and INDEL counts within each sample, caller, condition, region and filter, then recomputes recall, precision and F1 from the summed counts:

```
Recall_overall    = sum(TRUTH.TP) / sum(TRUTH.TP + TRUTH.FN)
Precision_overall = sum(QUERY.TP) / sum(QUERY.TP + QUERY.FP)
```

Counts are never summed across callers or conditions (alternative pipelines applied to the same reads), across Filter (the ALL row contains the PASS calls), or across Genotype or Subtype. GIAB stratifications overlap (each is a subset of the autosomes), so levels that sum across regions are refused unless the user selects non-overlapping regions with `--regions` and passes `--allow-region-sum`.

### 6.4. Median-of-medians (sensitivity analysis)
As a robustness check, the script can compute the median across stratification rows *within* each sample and filter, then report the median [min to max] of those per-sample medians. ALL and PASS rows are never pooled. This gives equal weight to each sample regardless of how many stratification rows it contains, and can be compared with the direct median (Section 6.2) to assess aggregation-method sensitivity.

### 6.5. Duplicate handling
Each `sample` + `caller` + `condition` combination must appear once in the manifest; duplicates stop the run with a manifest error.

---

## 7. Validation Checks

Each analysis run performs the following checks. Failures are logged; fatal errors halt execution.

1. **File access.** Baseline and consensus files must exist, be readable, and non-empty.
2. **Column completeness.** hap.py outputs must contain: `Type`, `Subtype`, `Subset`, `Filter`, `Genotype`, `METRIC.Recall`, `METRIC.Precision`, `QUERY.FP`, `QUERY.TP`, `TRUTH.TOTAL`, `TRUTH.TP`, `TRUTH.FN`, `Subset.IS_CONF.Size`, and at least one overall row (`Subtype` = `*`).
3. **Merge-key integrity.** No missing values in stratification keys (`Type`, `Subtype`, `Subset`, `Filter`, `Genotype`), ensuring unambiguous baseline–consensus pairing.
4. **Numeric type correctness.** All quantitative columns must be numeric (not string or object dtypes).
5. **Value sanity.** No negative `QUERY.FP`, `QUERY.TP`, `TRUTH.TP` or `TRUTH.FN` counts. Recall and precision values outside [0, 1] trigger warnings (they are not fatal, because hap.py may emit boundary values in edge cases).
6. **Drift check.** `Recall_gain_pp` and `Precision_gain_pp` are cross-checked against `(cons_raw - base_raw) * 100`. Tolerance: 1e-10.
7. **Truth totals.** The script logs any difference in `TRUTH.TOTAL` between baseline and test.
9. **One value per sample.** Aggregation stops if a group holds more than one row per sample.
10. **Exit status.** A batch in which any comparison failed exits with code 5.
8. **Region-size drift.** If `Subset.IS_CONF.Size` differs by >5% between baseline and consensus, a warning is emitted because per-Mbp normalisation assumes comparable denominators.

---

## 8. Reproducibility Audit Trail

Every batch run generates a metadata file (`{prefix}_reproducibility.txt`) documenting:

- **Software version:** `calculate_fp_burden.py` v6.0.0.
- **Input provenance:** Manifest file path, list of baseline and consensus hap.py files, and per-file checksums (if available).
- **Formula versions:** Exact formulas used for pp derivation, burden metrics, Laplace smoothing, F1 computation, and normalisation.
- **Validation results:** Which checks were performed and whether they passed or produced warnings.
- **Coverage matrix:** A table of `Sample` x `Caller` x `Condition` coverage indicating which comparisons were successfully processed, which failed, and which were averaged from duplicates.
- **Aggregation parameters:** Grouping columns, overall levels, and median-of-medians levels requested.
