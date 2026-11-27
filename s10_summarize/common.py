"""Shared helpers for the scripts that build the manuscript's tables and figures.

Every script reads the session-level manifest written by
s9_clinical_imaging_merge/build_session_manifest.py (one row per downloaded
session, with the stage at which it left the pipeline), so all tables use the
same sample definition as Table 4.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

# Stage order and labels exactly as in Table 4 / build_session_manifest.py
STAGES = [
    "Unzip & organize DICOMs",
    "BIDS-convert via Clinica",
    "Post-Clinica QC",
    "MRIQC",
    "Post-MRIQC QC",
    "fMRIPrep",
    "Final QC",
]
SHORT = ["Start", "Clinica", "Post-Clinica", "MRIQC", "Post-MRIQC", "fMRIPrep", "Final QC"]
# value of manifest `excluded_at` for sessions dropped at each stage (index 1..6)
DROPPED_AT = {
    "BIDS conversion (Clinica)": 1,
    "Post-Clinica QC": 2,
    "MRIQC (no IQMs)": 3,
    "Post-MRIQC QC": 4,
    "fMRIPrep": 5,
    "Final QC": 6,
}
DX_ORDER = ["CN", "MCI", "AD"]
PHASE_LABEL = {"ADNIGO": "ADNI GO", "ADNI2": "ADNI 2", "ADNI3": "ADNI 3"}


def read_any(path, **kw) -> pd.DataFrame:
    p = str(path)
    sep = "\t" if p.lower().endswith((".tsv", ".tab")) else ","
    return pd.read_csv(p, sep=sep, low_memory=False, encoding="utf-8-sig", **kw)


def load_manifest(path) -> pd.DataFrame:
    """Read the manifest and add `last_stage_idx` (0 = start ... 6 = retained)."""
    m = read_any(path, dtype={"site": str})
    m = m[m["excluded_at"] != "not in start set"].copy()
    m["last_stage_idx"] = m["excluded_at"].map(lambda s: 6 if s == "retained" else DROPPED_AT[s] - 1)
    m["site"] = m["site"].astype(str).str.zfill(3)
    m["scan_date"] = pd.to_datetime(m["scan_date"], errors="coerce")
    return m


def mean_sd(x, digits=1) -> str:
    x = pd.Series(x).dropna()
    return f"{x.mean():.{digits}f} ({x.std():.{digits}f})" if len(x) else "–"


def n_pct(mask, digits=1) -> str:
    mask = pd.Series(mask).dropna().astype(bool)
    return f"{int(mask.sum())} ({100 * mask.mean():.{digits}f})" if len(mask) else "–"


def write_table(df: pd.DataFrame, out_dir, name: str, index=True) -> None:
    """Write a table as CSV and Markdown (the Markdown is what goes into the manuscript)."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / f"{name}.csv", index=index)
    (out / f"{name}.md").write_text(df.to_markdown(index=index) + "\n")
    print(f"  wrote {out / name}.csv / .md")


def fmt_num(v, digits=3):
    if pd.isna(v):
        return "–"
    v = float(v)
    return f"{v:.{digits}g}" if abs(v) < 1000 else f"{v:,.0f}"


__all__ = ["STAGES", "SHORT", "DROPPED_AT", "DX_ORDER", "PHASE_LABEL", "read_any", "load_manifest",
           "mean_sd", "n_pct", "write_table", "fmt_num", "np", "pd"]
