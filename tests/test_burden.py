#!/usr/bin/env python3
"""pytest suite for calculate_fp_burden.py v6.0.0

Run from the repository root:  pytest tests/ -v
"""

import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPT = os.path.join(ROOT, "scripts", "calculate_fp_burden.py")
FIX = os.path.join(ROOT, "tests", "fixtures")
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from calculate_fp_burden import (  # noqa: E402
    AggregationError, DataValidationError, FileAccessError, ManifestError,
    aggregate_summary, check_overall_level, compute_burden,
    compute_overall_by_caller_region, format_median_range, load_happy,
    load_manifest, to_csv_table, validate_file_exists,
)

BASE = os.path.join(FIX, "minimal_baseline.csv")
CONS = os.path.join(FIX, "minimal_consensus.csv")
HEADER = ("Type,Subtype,Subset,Filter,Genotype,METRIC.Recall,METRIC.Precision,"
          "QUERY.FP,QUERY.TP,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,Subset.IS_CONF.Size\n")


def burden(sample="HG001"):
    result, _ = compute_burden(load_happy(BASE), load_happy(CONS), sample, "bcftools", "test")
    return result


def run_cli(*args, cwd=ROOT):
    return subprocess.run([sys.executable, SCRIPT, *args], cwd=cwd,
                          capture_output=True, text=True)


# ------------------------------------------------------------------------------
# Input validation and loading
# ------------------------------------------------------------------------------

class TestFileValidation:

    def test_missing_file(self):
        with pytest.raises(FileAccessError):
            validate_file_exists("/nonexistent/file.csv", "test")

    def test_valid_file(self, tmp_path):
        f = tmp_path / "test.csv"
        f.write_text("a,b\n1,2\n")
        assert validate_file_exists(str(f), "test") == f

    def test_empty_file(self, tmp_path):
        f = tmp_path / "empty.csv"
        f.write_text("")
        with pytest.raises(FileAccessError):
            validate_file_exists(str(f), "test")


class TestHappyLoading:

    def test_keeps_overall_rows_only(self):
        df = load_happy(BASE)
        assert set(df["Subtype"]) == {"*"}
        assert len(df) == 2

    def test_can_keep_subtype_rows(self):
        df = load_happy(BASE, overall_rows_only=False)
        assert len(df) == 4

    def test_missing_truth_columns_rejected(self, tmp_path):
        f = tmp_path / "old_format.csv"
        f.write_text("Type,Subtype,Subset,Filter,Genotype,METRIC.Recall,METRIC.Precision,"
                     "QUERY.FP,QUERY.TP,TRUTH.TOTAL,Subset.IS_CONF.Size\n"
                     "SNV,*,AllAutosomes,ALL,*,0.985,0.995,2000,395000,400000,2500000000\n")
        with pytest.raises(DataValidationError):
            load_happy(str(f))

    def test_negative_fp_rejected(self, tmp_path):
        f = tmp_path / "bad_fp.csv"
        f.write_text(HEADER + "SNV,*,AllAutosomes,ALL,*,0.985,0.995,-1,395000,400000,394000,6000,2500000000\n")
        with pytest.raises(DataValidationError):
            load_happy(str(f))

    def test_no_overall_rows_rejected(self, tmp_path):
        f = tmp_path / "subtypes_only.csv"
        f.write_text(HEADER + "INDEL,I1_5,AllAutosomes,ALL,*,0.7,0.875,4000,28000,40000,28000,12000,2500000000\n")
        with pytest.raises(DataValidationError):
            load_happy(str(f))


class TestManifestLoading:

    def test_load_valid_manifest(self, tmp_path):
        f = tmp_path / "manifest.csv"
        f.write_text("sample,caller,condition,baseline_path,consensus_path\n"
                     f"HG001,bcftools,test,{BASE},{CONS}\n")
        df = load_manifest(str(f))
        assert len(df) == 1 and df["sample"].iloc[0] == "HG001"

    def test_missing_column(self, tmp_path):
        f = tmp_path / "bad_manifest.csv"
        f.write_text("sample,caller\nHG001,bcftools\n")
        with pytest.raises(ManifestError):
            load_manifest(str(f))

    def test_duplicate_rows_rejected(self, tmp_path):
        f = tmp_path / "dup.csv"
        f.write_text("sample,caller,condition,baseline_path,consensus_path\n"
                     f"HG001,bcftools,test,{BASE},{CONS}\n"
                     f"HG001,bcftools,test,{BASE},{CONS}\n")
        with pytest.raises(ManifestError):
            load_manifest(str(f))


# ------------------------------------------------------------------------------
# Counting conventions (Reviewer 1, major comment 2)
# ------------------------------------------------------------------------------

class TestCountingConventions:

    def test_additional_tp_uses_truth_side(self):
        snv = burden().query("Type == 'SNV'").iloc[0]
        # TRUTH.TP 395200 - 394000 = 1200; QUERY.TP difference would be 1500
        assert snv["Additional_TP"] == 1200
        assert snv["Additional_TP_query"] == 1500

    def test_additional_fn_uses_truth_side(self):
        snv = burden().query("Type == 'SNV'").iloc[0]
        assert snv["Additional_FN"] == 4800 - 6000

    def test_additional_fp_uses_query_side(self):
        snv = burden().query("Type == 'SNV'").iloc[0]
        assert snv["Additional_FP"] == 400
        assert snv["Net_benefit"] == 1200 - 400

    def test_recall_and_precision_gains_from_happy_metrics(self):
        snv = burden().query("Type == 'SNV'").iloc[0]
        assert snv["Recall_gain_pp"] == pytest.approx(0.3, abs=1e-9)
        assert snv["Precision_gain_pp"] == pytest.approx((0.993981 - 0.994962) * 100, abs=1e-9)

    def test_per_mbp_uses_confident_size(self):
        snv = burden().query("Type == 'SNV'").iloc[0]
        assert snv["Additional_TP_per_Mbp"] == pytest.approx(1200 / 2500)

    def test_indel_subtypes_not_double_counted(self):
        indel = burden().query("Type == 'INDEL'")
        assert len(indel) == 1
        # Overall row only: 55200 - 54400 = 800 (summing subtypes would give 1600)
        assert indel["Additional_TP"].iloc[0] == 800

    def test_overall_recall_recomputed_from_truth_counts(self):
        raw = pd.concat([burden("HG001"), burden("HG002")], ignore_index=True)
        ov = compute_overall_by_caller_region(raw, levels=["caller-condition-region"])
        row = ov.query("Filter == 'ALL'").iloc[0]
        # SNV + INDEL truth-side recall: (394000 + 54400) / 480000
        assert row["Recall_base_raw_median"] == pytest.approx(448400 / 480000)
        assert row["Additional_TP_median"] == 1200 + 800


# ------------------------------------------------------------------------------
# Aggregation rules (Reviewer 1, major comments 1 and 3)
# ------------------------------------------------------------------------------

class TestAggregation:

    def test_median_across_samples(self):
        raw = pd.concat([burden("HG001"), burden("HG002"), burden("HG005")], ignore_index=True)
        summary = aggregate_summary(raw)
        snv = summary.query("Type == 'SNV'").iloc[0]
        assert snv["Additional_TP_median"] == 1200
        assert snv["Additional_TP_count"] == 3

    def test_more_than_one_row_per_sample_rejected(self):
        raw = pd.concat([burden("HG001"), burden("HG001")], ignore_index=True)
        with pytest.raises(AggregationError):
            aggregate_summary(raw)

    def test_empty_group_error(self):
        with pytest.raises(AggregationError):
            aggregate_summary(pd.DataFrame({"A": [], "Metric": []}), group_cols=["A"])

    @pytest.mark.parametrize("level", ["caller-region", "condition-type-region", "caller", "type"])
    def test_levels_summing_pipelines_refused(self, level):
        with pytest.raises(AggregationError):
            check_overall_level(level)

    def test_level_summing_regions_needs_flag(self):
        with pytest.raises(AggregationError):
            check_overall_level("caller-condition")
        check_overall_level("caller-condition", allow_region_sum=True)

    def test_overall_keeps_all_and_pass_separate(self, tmp_path):
        base = tmp_path / "b.csv"
        cons = tmp_path / "c.csv"
        row = "SNV,*,AllAutosomes,{f},*,0.985,0.994962,2000,395000,400000,394000,6000,2500000000\n"
        base.write_text(HEADER + row.format(f="ALL") + row.format(f="PASS"))
        cons.write_text(HEADER + row.format(f="ALL").replace("394000,6000", "395000,5000")
                        + row.format(f="PASS").replace("394000,6000", "394500,5500"))
        raw, _ = compute_burden(load_happy(str(base)), load_happy(str(cons)), "HG001", "gatk", "x")
        ov = compute_overall_by_caller_region(raw, levels=["caller-condition-region"])
        got = dict(zip(ov["Filter"], ov["Additional_TP_median"]))
        assert got == {"ALL": 1000, "PASS": 500}


# ------------------------------------------------------------------------------
# Command line (Reviewer 1, minor comment 4)
# ------------------------------------------------------------------------------

class TestCommandLine:

    def test_all_and_pass_together_do_not_drop_comparisons(self, tmp_path):
        m = tmp_path / "m.csv"
        m.write_text("sample,caller,condition,baseline_path,consensus_path\n"
                     f"HG001,bcftools,test,{BASE},{CONS}\n")
        r = run_cli("--manifest", str(m), "--output-prefix", str(tmp_path / "out"),
                    "--filters", "ALL", "PASS", "--no-sensitivity")
        assert r.returncode == 0, r.stderr
        assert "1/1 comparison(s) successful" in r.stderr

    def test_partial_failure_exit_code(self, tmp_path):
        bad = tmp_path / "bad.csv"
        bad.write_text(HEADER + "INDEL,I1_5,AllAutosomes,ALL,*,0.7,0.875,4000,28000,40000,28000,12000,2500000000\n")
        m = tmp_path / "m.csv"
        m.write_text("sample,caller,condition,baseline_path,consensus_path\n"
                     f"HG001,bcftools,test,{BASE},{CONS}\n"
                     f"HG002,bcftools,test,{BASE},{bad}\n")
        r = run_cli("--manifest", str(m), "--output-prefix", str(tmp_path / "out"), "--no-sensitivity")
        assert r.returncode == 5, r.stderr

    def test_single_mode_dry_run_writes_nothing(self, tmp_path):
        out = tmp_path / "single.csv"
        r = run_cli("--baseline", BASE, "--consensus", CONS, "--output", str(out), "--dry-run")
        assert r.returncode == 0, r.stderr
        assert not out.exists()

    def test_batch_dry_run_validates_files(self):
        r = run_cli("--manifest", "examples/manifests/samples_manifest.tsv", "--dry-run")
        assert r.returncode == 0, r.stderr
        assert "18 hap.py file(s) validated" in r.stderr

    def test_overall_level_refused_on_command_line(self, tmp_path):
        r = run_cli("--manifest", "examples/manifests/samples_manifest.tsv",
                    "--output-prefix", str(tmp_path / "out"), "--overall-levels", "caller-condition")
        assert r.returncode == 2


# ------------------------------------------------------------------------------
# End-to-end check on real hap.py outputs (examples/happy_outputs)
# Expected values were computed independently from the same hap.py files.
# ------------------------------------------------------------------------------

EXPECTED_HG002_LOWMAP = {
    # (caller, type): (Additional_TP, Additional_FP, Additional_FN, Recall_gain_pp, Precision_gain_pp)
    ("bcftools", "SNP"): (6382, 3343, -6388, 3.3157, -1.2496),
    ("bcftools", "INDEL"): (232, -4, -229, 2.2067, 0.5827),
    ("freebayes", "SNP"): (6752, 2400, -6752, 3.5049, -0.6806),
    ("freebayes", "INDEL"): (190, 133, -191, 1.8322, -0.9855),
    ("gatk", "SNP"): (4348, -1434, -4348, 2.2570, 0.9128),
    ("gatk", "INDEL"): (126, -98, -125, 1.2015, 0.9331),
}


@pytest.fixture(scope="module")
def outputs(tmp_path_factory):
    out = tmp_path_factory.mktemp("e2e") / "run"
    r = run_cli("--manifest", "examples/manifests/iupac_vs_novoalign_GRCh38.csv",
                "--output-prefix", str(out), "--filters", "ALL", "PASS")
    assert r.returncode == 0, r.stderr
    raw = pd.read_csv(f"{out}_raw_per_sample.csv", encoding="utf-8-sig")
    summary = pd.read_csv(f"{out}_summary_median_range.csv", encoding="utf-8-sig")
    return raw, summary


class TestEndToEnd:

    @pytest.mark.parametrize("key", sorted(EXPECTED_HG002_LOWMAP))
    def test_hg002_low_mappability_values(self, outputs, key):
        raw, _ = outputs
        caller, vtype = key
        row = raw.query("Sample == 'HG002' and Caller == @caller and Type == @vtype "
                        "and Subset == 'lowmappabilityall' and Filter == 'ALL'")
        assert len(row) == 1
        row = row.iloc[0]
        tp, fp, fn, dr, dp = EXPECTED_HG002_LOWMAP[key]
        assert row["Additional_TP"] == tp
        assert row["Additional_FP"] == fp
        assert row["Additional_FN"] == fn
        assert row["Recall_gain_pp"] == pytest.approx(dr, abs=1e-3)
        assert row["Precision_gain_pp"] == pytest.approx(dp, abs=1e-3)

    def test_one_value_per_sample_in_summary(self, outputs):
        _, summary = outputs
        assert (summary["Additional_TP_count"] == 3).all()

    def test_region_sizes_not_multiplied(self, outputs):
        raw, _ = outputs
        sizes = raw.query("Subset == 'AllAutosomes'")["Subset.IS_CONF.Size_base"].unique()
        # Confident autosomal size per sample is about 2.5 Gbp, never ~25 Gbp
        assert (sizes < 3.1e9).all()


# ------------------------------------------------------------------------------
# Formatting
# ------------------------------------------------------------------------------

class TestFormatting:

    def test_format_median_range(self):
        assert format_median_range(4.75, 2.27, 7.11) == "4.75 [2.27 to 7.11]"
        assert format_median_range(100, 90, 110) == "100 [90 to 110]"
        assert format_median_range(0.5, 0.3, 0.7) == "0.500 [0.300 to 0.700]"
        assert format_median_range(-0.15, -0.2, -0.11) == "-0.150 [-0.200 to -0.110]"

    def test_format_single_sample(self):
        assert format_median_range(3.14, 3.14, 3.14) == "3.14"

    def test_csv_table_runs(self):
        raw = pd.concat([burden("HG001"), burden("HG002")], ignore_index=True)
        table = to_csv_table(aggregate_summary(raw))
        assert len(table) == 2
