#!/usr/bin/env python
"""Supplementary Table S7: logistic regression of session exclusion (any stage)
on diagnosis at the imaging visit, acquisition, age and sex, with standard
errors clustered by participant.

Model 2 adds head motion: MRIQC mean FD, log-transformed and z-scored within
acquisition (FD depends on the TR, so its raw scale differs between single-band
and multiband). It is fit on the sessions with MRIQC output (manifest column
mriqc_fd_mean), i.e. without sessions lost before MRIQC.

Sessions without a diagnosis (manifest column --dx-column), acquisition, age or
sex are left out; the caption reports the number of sessions and participants
used.

    python s10_summarize/table_s7_exclusion_regression.py --manifest session_manifest.csv \\
        --ptdemog PTDEMOG.csv --out-dir paper_out
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import statsmodels.formula.api as smf

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load_manifest, np, pd, write_table  # noqa: E402
from table5_demographics import _rid, demographics  # noqa: E402

TERMS = {
    "Intercept": "Intercept (CN, Siemens single-band, male, mean age)",
    "C(dx, Treatment('CN'))[T.AD]": "Diagnosis: AD (vs. CN)",
    "C(dx, Treatment('CN'))[T.MCI]": "Diagnosis: MCI (vs. CN)",
    "C(acq, Treatment('Siemens single-band'))[T.GE]": "Acquisition: GE (vs. Siemens single-band)",
    "C(acq, Treatment('Siemens single-band'))[T.Philips]": "Acquisition: Philips (vs. Siemens single-band)",
    "C(acq, Treatment('Siemens single-band'))[T.Siemens multiband]":
        "Acquisition: Siemens multiband (vs. Siemens single-band)",
    "age10": "Age (per 10 years)",
    "female": "Female (vs. male)",
    "fdz": "Mean FD (per SD of log mean FD within acquisition)",
}


def acquisition(row) -> str | float:
    if row["tr_group"] == "multiband":
        return "Siemens multiband"
    if row["manufacturer"] == "Siemens":
        return "Siemens single-band"
    return row["manufacturer"] if row["manufacturer"] in ("GE", "Philips") else np.nan


def fmt_p(p):
    return "< 0.001" if p < 0.001 else f"{p:.3f}"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--ptdemog", required=True)
    ap.add_argument("--dx-column", default="diagnosis_nearest")
    ap.add_argument("--age-center", type=float, default=None,
                    help="centre age at this value in years (default: the sample mean)")
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args(argv)

    m = load_manifest(a.manifest)
    m["RID"] = _rid(m["Subject_ID"])
    m = m.merge(demographics(a.ptdemog), on="RID", how="left")
    dob = pd.to_datetime(dict(year=m["dob_year"], month=m["dob_month"].fillna(7), day=15), errors="coerce")
    d = pd.DataFrame({
        "excluded": (m["status"] == "excluded").astype(int),
        "dx": m[a.dx_column],
        "acq": m.apply(acquisition, axis=1),
        "age10": (m["scan_date"] - dob).dt.days / 3652.5,
        "female": (m["sex"] == 2).astype(float).where(m["sex"].isin([1, 2])),
        "sub": m["sub"],
        "fd": pd.to_numeric(m["mriqc_fd_mean"], errors="coerce") if "mriqc_fd_mean" in m else np.nan,
    })
    d1 = d.drop(columns="fd").dropna()
    centre = d1["age10"].mean() * 10 if a.age_center is None else a.age_center
    rhs = "C(dx, Treatment('CN')) + C(acq, Treatment('Siemens single-band')) + age10 + female"

    def fit(data, formula):
        data = data.copy()
        data["age10"] = data["age10"] - centre / 10
        f = smf.logit(formula, data=data).fit(disp=False, cov_type="cluster",
                                             cov_kwds={"groups": pd.factorize(data["sub"])[0]})
        ci = np.exp(f.conf_int())
        out = pd.DataFrame({
            "Odds ratio": np.exp(f.params).map(lambda v: f"{v:.2f}"),
            "95% CI": [f"{lo:.2f}–{hi:.2f}" for lo, hi in ci.values],
            "p": f.pvalues.map(fmt_p),
        })
        out.index = [TERMS.get(i, i) for i in out.index]
        return out

    t = fit(d1, "excluded ~ " + rhs)
    print(f"Model 1: {len(d1):,} sessions, {d1['sub'].nunique():,} participants "
          f"(left out for missing covariates: {len(m) - len(d1)})")
    d2 = d[d["fd"] > 0].dropna()
    if len(d2):
        lf = np.log(d2["fd"])
        d2 = d2.assign(fdz=(lf - lf.groupby(d2["acq"]).transform("mean")) / lf.groupby(d2["acq"]).transform("std"))
        t2 = fit(d2, "excluded ~ " + rhs + " + fdz")
        print(f"Model 2 (with mean FD): {len(d2):,} sessions, {d2['sub'].nunique():,} participants, "
              f"{int(d2['excluded'].sum())} excluded")
        t = pd.concat({"Model 1": t, "Model 2 (+ mean FD)": t2}, axis=1)
        t.columns = [f"{a_} – {b_}" for a_, b_ in t.columns]
        t = t.fillna("")
    t.index.name = "Term"
    write_table(t, a.out_dir, "table_s7_exclusion_regression")
    print(t.to_string())

if __name__ == "__main__":
    main()
