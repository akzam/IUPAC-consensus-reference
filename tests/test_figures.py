"""Checks that the figure and matched-precision scripts reproduce the values in the manuscript.

Skipped when the hap.py outputs in data/ are not present.
"""
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "paper" / "figures"))
sys.path.insert(0, str(ROOT / "scripts"))

HAPPY = ROOT / "data" / "happy_outputs" / "index.csv"
ROC = ROOT / "data" / "roc" / "roc_curves_selected.csv.gz"
pytestmark = pytest.mark.skipif(not HAPPY.exists(), reason="data/happy_outputs not present")

pd = pytest.importorskip("pandas")
pytest.importorskip("matplotlib")

import common  # noqa: E402
from common import CONTROL, LM, MAIN, SD, BWA  # noqa: E402


@pytest.fixture(scope="module")
def happy():
    return common.load_happy(subsets=["AllAutosomes", LM, SD])


def _get(res, caller, vtype, subset, col):
    r = res[(res.caller == caller) & (res.type == vtype) & (res.subset == subset)]
    assert len(r) == 1
    return r[col].iloc[0]


def test_figure2_values_match_table1(happy):
    """Table 1 / Fig. 2: IUPAC effect, gnomAD r3 AF>=10%, all calls, median of three samples."""
    res = common.median_change(happy, MAIN, CONTROL, "ALL")
    expected = {  # (caller, type, subset): (recall change, precision change)
        ("bcftools", "SNP", LM): (3.35, -1.25), ("freebayes", "SNP", LM): (3.50, -0.68),
        ("gatk", "SNP", LM): (2.37, 0.91), ("bcftools", "SNP", SD): (1.61, -2.20),
        ("bcftools", "INDEL", LM): (2.30, 0.71), ("freebayes", "INDEL", LM): (1.84, -0.99),
        ("bcftools", "SNP", "AllAutosomes"): (0.27, -0.15),
    }
    for (cl, vt, sub), (dr, dp) in expected.items():
        assert round(_get(res, cl, vt, sub, "dRecall"), 2) == pytest.approx(dr, abs=0.005)
        assert round(_get(res, cl, vt, sub, "dPrecision"), 2) == pytest.approx(dp, abs=0.005)
    # same-sign flags: GATK INDEL precision in LM is not consistent across samples
    assert _get(res, "gatk", "INDEL", LM, "dPrecision_consistent") is False or not _get(res, "gatk", "INDEL", LM, "dPrecision_consistent")
    assert _get(res, "bcftools", "SNP", LM, "dRecall_consistent")


def test_figure3_operating_points(happy):
    """Fig. 3: IUPAC at PASS against novoAlign/GRCh38 with all calls, SNVs in low mappability."""
    d = happy[(happy.type == "SNP") & (happy.subset == LM)]
    med = d.groupby(["pipeline", "caller", "flt"])[["recall", "precision"]].median()
    iupac_pass = med.loc[(MAIN, "bcftools", "PASS")]
    ctrl_all = med.loc[(CONTROL, "bcftools", "ALL")]
    assert round(iupac_pass.recall, 1) == 89.9 and round(iupac_pass.precision, 1) == 91.4
    assert round(ctrl_all.recall, 1) == 87.7 and round(ctrl_all.precision, 1) == 90.6
    for cl in ("bcftools", "freebayes", "gatk"):  # IUPAC at PASS dominates GRCh38 at ALL
        a, b = med.loc[(MAIN, cl, "PASS")], med.loc[(CONTROL, cl, "ALL")]
        assert a.recall > b.recall and a.precision > b.precision


def test_figure_s1_has_twelve_configurations(happy):
    d = common.load_happy(subsets=[LM])
    assert len([p for p in d.pipeline.unique() if "-IUPAC-" in p]) == 12


@pytest.mark.skipif(not ROC.exists(), reason="data/roc not present")
def test_matched_precision_reproduces_shipped_table():
    import matched_precision
    curves = pd.read_csv(ROC, dtype={"qual": str})
    new = matched_precision.compute(curves)
    old = pd.read_csv(ROOT / "data" / "roc" / "matched_precision_all.csv")
    keys = ["sample", "truth_set", "caller", "type", "subset", "pipeline"]
    m = new.merge(old, on=keys, suffixes=("_new", "_old"))
    assert len(m) == len(new) == 72
    for c in ["dR_matchedP", "dP_matchedR", "dmaxF1", "dR_default"]:
        both = m[c + "_new"].notna() & m[c + "_old"].notna()
        assert (m[c + "_new"].isna() == m[c + "_old"].isna()).all()
        assert (m.loc[both, c + "_new"] - m.loc[both, c + "_old"]).abs().max() < 2e-3
    # headline numbers: low-mappability SNV recall at matched precision (median over samples)
    s = matched_precision.summarise(new)
    s = s[(s.pipeline == MAIN) & (s.subset == LM) & (s.type == "SNP")].set_index("caller")
    assert s.loc["bcftools", "dR_matchedP_median"] == pytest.approx(2.53, abs=0.005)
    assert s.loc["freebayes", "dR_matchedP_median"] == pytest.approx(3.10, abs=0.005)
    assert s.loc["gatk", "dR_matchedP_median"] == pytest.approx(2.37, abs=0.005)


@pytest.mark.skipif(not ROC.exists(), reason="data/roc not present")
def test_roc_operating_points_equal_extended_outputs(happy):
    c = pd.read_csv(ROC, dtype={"qual": str})
    c = c[(c.qual == "*") & (c.subset.isin([LM, SD]))].copy()
    c["recall"] *= 100
    c["precision"] *= 100
    m = c.merge(happy, on=["sample", "pipeline", "caller", "type", "subset", "flt"], suffixes=("_roc", "_ext"))
    assert len(m) == len(c) > 0
    assert (m.recall_roc - m.recall_ext).abs().max() < 1e-3
    assert (m.precision_roc - m.precision_ext).abs().max() < 1e-3


def test_figure_scripts_run(tmp_path):
    scripts = ["figure2_effect_heatmaps.py", "figure3_operating_points.py", "figureS1_reference_configs.py"]
    if ROC.exists():
        scripts.append("figure4_precision_recall.py")
    for s in scripts:
        r = subprocess.run([sys.executable, str(ROOT / "paper" / "figures" / s), "--outdir", str(tmp_path),
                            "--formats", "png"], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
    assert len(list(tmp_path.glob("*.png"))) >= 3
