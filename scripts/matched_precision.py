#!/usr/bin/env python3
"""Matched-precision recall and maximum-F1 change along QUAL precision-recall curves.

For each sample, caller, variant type and region, the baseline is novoAlign/GRCh38 with all
calls (R0, P0 at QUAL >= 1). For each test pipeline (novoAlign/IUPAC, BWA-MEM/GRCh38):

    matched-precision recall = max{R on test curve : P >= P0}      -> dR_matchedP = that - R0
    matched-recall precision = max{P on test curve : R >= R0}      -> dP_matchedR = that - P0
    max F1                   = max over thresholds of 2RP/(R+P)    -> dmaxF1 = test - baseline

Thresholds without a precision are dropped. The matched changes are empty (NaN) if the test
curve never reaches P0 or R0. All values are in percent; changes are in percentage points.

Input is the table from build_roc_curves.py. Output columns: sample, truth_set, caller, type,
subset, pipeline, R_base, P_base, R_test, P_test, R_test_at_Pbase, P_test_at_Rbase,
R_base_at_Ptest, maxF1_base, maxF1_test, dR_matchedP, dP_matchedR, dR_default, dP_default, dmaxF1.

Usage:
    python scripts/matched_precision.py data/roc/roc_curves_selected.csv.gz -o matched.csv
    python scripts/matched_precision.py ... --summary summary.csv   # median [min, max] over HG001/2/5
"""
import argparse

import numpy as np
import pandas as pd

BASE = "novoalign-GRCh38"
KEYS = ["sample", "truth_set", "caller", "type", "subset"]


def _curve(g):
    g = g[g["qual"] != "*"].dropna(subset=["precision"])
    return g["recall"].to_numpy(float), g["precision"].to_numpy(float)


def _r_at_p(R, P, p):
    m = P >= p - 1e-12
    return R[m].max() if m.any() else np.nan


def _p_at_r(R, P, r):
    m = R >= r - 1e-12
    return P[m].max() if m.any() else np.nan


def _maxf1(R, P):
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.nanmax(2 * R * P / (R + P))


def compute(curves):
    d = curves[curves["flt"] == "ALL"]
    rows = []
    for key, g in d.groupby(KEYS, observed=True):
        by_p = {p: x for p, x in g.groupby("pipeline", observed=True)}
        if BASE not in by_p:
            continue
        b = by_p[BASE]
        b0 = b[b["qual"] == "*"].iloc[0]
        R0, P0 = b0["recall"], b0["precision"]
        Rb, Pb = _curve(b)
        for pl, x in by_p.items():
            if pl == BASE:
                continue
            x0 = x[x["qual"] == "*"].iloc[0]
            R, P = _curve(x)
            rows.append(dict(zip(KEYS, key), pipeline=pl, R_base=R0, P_base=P0,
                             R_test=x0["recall"], P_test=x0["precision"],
                             R_test_at_Pbase=_r_at_p(R, P, P0), P_test_at_Rbase=_p_at_r(R, P, R0),
                             R_base_at_Ptest=_r_at_p(Rb, Pb, x0["precision"]),
                             maxF1_base=_maxf1(Rb, Pb), maxF1_test=_maxf1(R, P)))
    t = pd.DataFrame(rows)
    for c in ["R_base", "P_base", "R_test", "P_test", "R_test_at_Pbase", "P_test_at_Rbase",
              "R_base_at_Ptest", "maxF1_base", "maxF1_test"]:
        t[c] = t[c] * 100
    t["dR_matchedP"] = t.R_test_at_Pbase - t.R_base
    t["dP_matchedR"] = t.P_test_at_Rbase - t.P_base
    t["dR_default"] = t.R_test - t.R_base
    t["dP_default"] = t.P_test - t.P_base
    t["dmaxF1"] = t.maxF1_test - t.maxF1_base
    return t


def summarise(t):
    g = t[t["sample"].isin(["HG001", "HG002", "HG005"]) & (t["truth_set"] == "GIAB-v4.2.1")]
    cols = ["dR_matchedP", "dmaxF1", "dR_default", "dP_default"]
    s = g.groupby(["type", "caller", "subset", "pipeline"])[cols].agg(["median", "min", "max"]).round(2)
    s.columns = ["%s_%s" % c for c in s.columns]
    return s.reset_index()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("curves")
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--summary", help="also write median/min/max across HG001, HG002 and HG005")
    a = ap.parse_args()
    curves = pd.read_csv(a.curves, dtype={"qual": str})
    t = compute(curves)
    t.round(6).to_csv(a.output, index=False)
    print("wrote %s (%d rows)" % (a.output, len(t)))
    if a.summary:
        summarise(t).to_csv(a.summary, index=False)
        print("wrote", a.summary)


if __name__ == "__main__":
    main()
