# Changelog

All notable changes to `calculate_fp_burden.py` are documented in this file.

## [Unreleased]

## [6.1.0] – 2026-12-13

### Added
- Figure scripts for the revised manuscript (`paper/figures/`), run with `make figures`; they replace the scripts written for the earlier version.
- `scripts/extract_roc_subsets.py`, `scripts/build_roc_curves.py` and `scripts/matched_precision.py`, and `data/roc/` with the QUAL precision-recall curves and matched-precision tables.
- `tests/test_figures.py`, which checks the figure values and the matched-precision results against the manuscript.

### Removed
- The figure scripts written for the earlier manuscript version (`figure2_decomposition.py`, `figure3_heatmap.py`, `figureS1_per_sample_heatmap.py`, `figureS2_full_decomposition.py`).

## [6.0.0] – 2026-12-12

Corrections in response to peer review. Outputs from v5.3.7 that report INDEL counts, recall from summed counts, or "overall" sums should be regenerated.

### Fixed
- **INDEL subtype rows were double-counted.** hap.py extended outputs contain nine INDEL subtype rows that partition the overall row. They were summed with it, doubling INDEL counts and multiplying INDEL region sizes by ten. Only the overall row (`Subtype` = `*`) is now loaded, and `Subtype` is a default grouping key.
- **Truth-side and query-side counts were mixed.** `Additional_TP` and `Additional_FN` now use `TRUTH.TP` and `TRUTH.FN`; recall recomputed from summed counts uses `TRUTH.TP / (TRUTH.TP + TRUTH.FN)`. `Additional_FP` and precision stay query-side. `Additional_TP_query` is kept for reference. `TRUTH.TP` and `TRUTH.FN` are now required input columns.
- **Overall levels summed alternative pipelines and overlapping regions.** Levels that sum over callers or conditions are refused. Levels that sum over regions need `--allow-region-sum`. Filter, Genotype and Subtype are never summed. Default level is now `caller-condition-region`.
- **Medians could be taken over several rows from one sample.** Aggregation now stops if a group holds more than one row per sample.
- **Selecting `--filters ALL PASS` discarded every comparison** (a warning referenced undefined variables). Removed; ALL and PASS are reported as separate operating points.
- **Median-of-medians pooled ALL and PASS rows.** Filter is now kept as a key.
- **Single-comparison mode ignored `--dry-run`.** Fixed; batch dry-run now loads and validates every file instead of only the manifest.
- **A batch with failed comparisons exited 0.** It now exits 5.
- **Duplicate manifest rows were silently median-averaged.** They now stop the run.

### Changed
- Ranges are written as `median [min to max]`, so negative ranges stay readable.
- Example data replaced with real hap.py rows (3 samples x 3 callers x 3 pipelines) and long-format manifests.
- Tests rewritten: 43 tests, including numerical checks where truth and query TP differ, subtype handling, ALL/PASS separation, exit codes, and an end-to-end check against independently computed values.
- Documentation updated to the new formulas; citations no longer claim publication.

## [5.3.7] – 2026-05-23

### Added
- Explicit percentage-point derivation with raw 0-1 value preservation.
- `_check` columns for PP calculation verification (`Recall_gain_pp_check`, `Precision_gain_pp_check`).
- Drift detection warning (tolerance > 1e-10).
- `Net_benefit` metric (signed TP - FP) for clinical interpretation.
- `TP_FP_ratio_raw` and `TP_FP_ratio_adj` columns with conditional Laplace smoothing.
- Edge-case formatting for ratios ("inf (pure gain)", "0 (cost only)", etc.).
- Overall aggregation by configurable levels (`--overall-levels`).
- Median-of-medians sensitivity analysis (`--mom-levels`).
- Duplicate handling: median-averaging of technical replicates in manifest.
- Comprehensive error hierarchy (`BurdenCalculatorError` subclasses).
- Reproducibility audit document auto-generation (`_reproducibility.txt`).
- Dry-run mode (`--dry-run`).
- Adaptive precision formatting for median [min-max] strings.

### Changed
- `TP_FP_ratio` now uses Laplace-adjusted values by default.
- All output tables include `Net_Benefit` column.
- Per-Mbp normalisation uses baseline `Subset.IS_CONF.Size` consistently.
- Aggregation now recomputes recall/precision from summed counts for overall metrics.

### Fixed
- `inf`/`nan` values in aggregated statistics.
- Handling of zero FP counts in ratio computation.
- Missing-column validation now checks all merge keys.

## [5.1] – 2026-05-23

### Added
- `Net_benefit` metric (signed TP - FP).
- `TP_FP_ratio_raw` and `TP_FP_ratio_adj` columns.
- Edge-case formatting for ratios.

### Changed
- `TP_FP_ratio` defaults to adjusted ratio.

### Fixed
- `inf`/`nan` in aggregated statistics.

## [5.0] – 2026-05-23

### Added
- Explicit PP derivation with raw 0-1 preservation.
- Drift detection and `_check` columns.
- Reproducibility audit auto-generation.
- Comprehensive error hierarchy.
- Dry-run mode.

## [4.0]

### Added
- Comprehensive error handling and logging.
- Manifest validation.
- Progress tracking and exit codes.

## [3.0]

### Added
- TP burden and TP:FP ratio.
- Per-Mbp and per-100-truth normalization.

## [2.0]

### Added
- Batch processing and aggregation.
- Markdown/LaTeX output.

## [1.0]

### Added
- Initial single-file implementation.
