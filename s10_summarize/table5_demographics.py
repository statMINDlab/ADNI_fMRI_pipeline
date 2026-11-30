#!/usr/bin/env python
"""Table 5: characteristics of the final sample, by diagnostic group.

Participants are grouped by the diagnosis at their last included session
(--group-session; manifest column --dx-column, default the nearest DXSUM visit
at any distance); age, education and MMSE are taken at the first included
session. Sex, ethnicity and race come from PTDEMOG (first non-missing value
per participant). MMSE is the MMSE of the clinical visit matched to the first
session in Step 9 (--matched-clinical, the swimlane's merged CSV) or, without
it, the MMSE visit nearest the scan within --mmse-window days.

    python s10_summarize/table5_demographics.py --manifest session_manifest.csv \\
        --ptdemog PTDEMOG.csv --mmse MMSE.csv --out-dir paper_out
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DX_ORDER, load_manifest, mean_sd, n_pct, np, pd, read_any, write_table  # noqa: E402

RACE = {5: "White", 4: "Black/African American", 2: "Asian", 6: "More than one race"}


def first_valid(s: pd.Series):
    s = pd.to_numeric(s, errors="coerce")
    s = s[s > 0]
    return s.iloc[0] if len(s) else np.nan


def _rid(x: pd.Series) -> pd.Series:
    """ADNI RID (int) from a PTID / Subject_ID such as 002_S_0295."""
    return pd.to_numeric(x.astype(str).str.extract(r"(\d+)\s*$")[0], errors="coerce")


def _date_col(d: pd.DataFrame) -> str:
    for c in ("VISDATE", "EXAMDATE", "USERDATE"):
        if c in d.columns:
            return c
    raise KeyError("no visit-date column (VISDATE/EXAMDATE/USERDATE)")


def demographics(path) -> pd.DataFrame:
    """One row per participant, keyed by RID (works for exports with or without PTID)."""
    d = read_any(path)
    d["RID"] = _rid(d["PTID"]) if "PTID" in d.columns else pd.to_numeric(d["RID"], errors="coerce")
    d["race1"] = pd.to_numeric(d["PTRACCAT"].astype(str).str.split("|").str[0], errors="coerce")
    if "PTDOB" in d.columns:
        d["dobm"] = pd.to_numeric(d["PTDOB"].astype(str).str.split("/").str[0], errors="coerce")
    else:
        d["dobm"] = pd.to_numeric(d.get("PTDOBMM"), errors="coerce")
    g = d.sort_values(_date_col(d)).groupby("RID")
    out = pd.DataFrame({
        "sex": g["PTGENDER"].agg(first_valid),
        "educ": g["PTEDUCAT"].agg(first_valid),
        "ethnicity": g["PTETHCAT"].agg(first_valid),
        "race": g["race1"].agg(first_valid),
        "dob_year": g["PTDOBYY"].agg(first_valid),
        "dob_month": g["dobm"].agg(first_valid),
    })
    return out.reset_index()


def nearest_mmse(sessions: pd.DataFrame, path, window: int) -> pd.Series:
    raw = read_any(path)
    if "PTID" not in raw.columns:
        raise KeyError("MMSE table has no PTID; use --matched-clinical (Step 9 output) instead")
    dc = _date_col(raw)
    mm = raw[["PTID", dc, "MMSCORE"]].rename(columns={dc: "VISDATE"}).copy()
    mm["VISDATE"] = pd.to_datetime(mm["VISDATE"], errors="coerce")
    mm["MMSCORE"] = pd.to_numeric(mm["MMSCORE"], errors="coerce")
    mm = mm[(mm["MMSCORE"] >= 0) & (mm["MMSCORE"] <= 30)].dropna()
    by = {k: g for k, g in mm.groupby("PTID")}
    vals = []
    for sid, date in zip(sessions["Subject_ID"], sessions["scan_date"], strict=True):
        g = by.get(sid)
        if g is None or pd.isna(date):
            vals.append(np.nan)
            continue
        dd = (g["VISDATE"] - date).dt.days.abs()
        vals.append(g.loc[dd.idxmin(), "MMSCORE"] if dd.min() <= window else np.nan)
    return pd.Series(vals, index=sessions.index)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--ptdemog", required=True)
    ap.add_argument("--mmse", default=None, help="MMSE.csv (used when --matched-clinical is not given)")
    ap.add_argument("--group-session", choices=["first", "last"], default="last")
    ap.add_argument("--dx-column", default="diagnosis_nearest")
    ap.add_argument("--matched-clinical", default=None,
                    help="Step-9 merged sessions CSV (columns sub, ses, MMSCORE)")
    ap.add_argument("--mmse-window", type=int, default=180)
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args(argv)

    m = load_manifest(a.manifest)
    r = m[m["status"] == "retained"].sort_values(["sub", "scan_date"])
    first = r.groupby("sub").head(1).copy()
    grp_rows = r.groupby("sub").head(1) if a.group_session == "first" else r.groupby("sub").tail(1)
    first["group"] = first["sub"].map(dict(zip(grp_rows["sub"], grp_rows[a.dx_column], strict=True)))
    first["RID"] = _rid(first["Subject_ID"])
    first = first.merge(demographics(a.ptdemog), on="RID", how="left")
    dob = pd.to_datetime(dict(year=first["dob_year"], month=first["dob_month"].fillna(7), day=15), errors="coerce")
    first["age"] = (first["scan_date"] - dob).dt.days / 365.25
    if a.matched_clinical:
        mc = read_any(a.matched_clinical)[["sub", "ses", "MMSCORE"]].drop_duplicates(["sub", "ses"])
        first = first.merge(mc.rename(columns={"MMSCORE": "mmse"}), on=["sub", "ses"], how="left")
    else:
        first["mmse"] = nearest_mmse(first, a.mmse, a.mmse_window)
    nses = r.groupby("sub").size()
    first["n_ses"] = first["sub"].map(nses)

    cols = {}
    for g in DX_ORDER + ["Total"]:
        f = first if g == "Total" else first[first["group"] == g]
        col = {
            "Participants, n": str(len(f)),
            "Sessions, n": str(int(f["n_ses"].sum())),
            "Sessions per participant, mean (range)":
                f"{f['n_ses'].mean():.1f} ({int(f['n_ses'].min())}–{int(f['n_ses'].max())})" if len(f) else "–",
            "Age at first included session, mean (SD)": mean_sd(f["age"]),
            "Female, n (%)": n_pct(f["sex"] == 2),
            "Education, years, mean (SD)": mean_sd(f["educ"]),
            "MMSE at first session, mean (SD)": mean_sd(f["mmse"]),
            "Hispanic/Latino, n (%)": n_pct(f["ethnicity"] == 1),
        }
        for code, lab in RACE.items():
            col[f"Race: {lab}, n (%)"] = n_pct(f["race"] == code)
        col["Race: other/unknown, n (%)"] = n_pct(~f["race"].isin(list(RACE)))
        cols[g] = col
    t = pd.DataFrame(cols)
    t.index.name = ""
    unknown = first["group"].isna().sum()
    if unknown:
        print(f"[WARN] {unknown} participant(s) without a diagnosis are only in the Total column.")
    print(f"MMSE missing for {first['mmse'].isna().sum()} participant(s) (window {a.mmse_window} d).")
    write_table(t, a.out_dir, "table5_demographics")
    print(t.to_string())


if __name__ == "__main__":
    main()
