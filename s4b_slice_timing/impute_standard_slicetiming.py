#!/usr/bin/env python3
r"""
Assign the standard ADNI Philips slice timing to scans Step 4b could not match.

insert_philips_slicetiming.py reconstructs SliceTiming from the LONI NFQ tables.
Scans with no (or an ambiguous) NFQ row are left without SliceTiming, and fMRIPrep
then skips slice-timing correction for them. In ADNI the Philips rs-fMRI protocol is
fixed, so this script:

1. builds a template from the scans Step 4b *did* write with the standard
   acquisition order (status "written"; flagged scans are left out), grouped
   by number of slices and TR (rounded to 0.1 s), and checks that the scans in each
   group share one timing vector (max deviation <= --max-dev-s, default 0.03 s; at least
   --min-n scans, default 10);
2. for every "unmatched"/"ambiguous" scan in the report whose NIfTI slice count and
   JSON TR match a consistent template group, writes that template as SliceTiming,
   plus "SliceTimingSource" describing the imputation.

Scans whose slice count/TR match no consistent group are left untouched and listed.
Default is a dry run; --apply writes (with a <json>.stimpute.bak backup, once).
The output report contains IDs: keep it out of version control.

Usage:
    python s4b_slice_timing/impute_standard_slicetiming.py \
        --report s4b_slice_timing/slice_timing_report.tsv --out s4b_slice_timing/slice_timing_imputed.tsv [--apply]
"""
import argparse
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd


def nifti_shape(json_path: Path):
    import nibabel as nib
    for ext in (".nii.gz", ".nii"):
        p = Path(str(json_path)[: -len(".json")] + ext)
        if p.exists():
            return nib.load(str(p)).shape
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--report", required=True, help="slice_timing_report.tsv from insert_philips_slicetiming.py")
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-dev-s", type=float, default=0.03,
                    help="max deviation (s) of any scan from the group median (default 0.03)")
    ap.add_argument("--include-flagged", action="store_true",
                    help="also build templates from scans Step 4b flagged as non-standard order")
    ap.add_argument("--min-n", type=int, default=10,
                    help="minimum scans in a group for it to be used as a template (default 10)")
    ap.add_argument("--apply", action="store_true")
    a = ap.parse_args()

    rep = pd.read_csv(a.report, sep="\t", dtype=str)
    # Templates come only from scans with the standard acquisition order. Scans Step 4b
    # flagged (non-standard order, e.g. a different interleave step) have correct
    # timing of their own but would make the group median meaningless.
    src = ["written", "written_flagged"] if a.include_flagged else ["written"]
    written = rep[rep.status.isin(src)]
    groups = {}
    for jp in written.json_path:
        p = Path(jp)
        if not p.exists():
            continue
        m = json.loads(p.read_text())
        st, tr = m.get("SliceTiming"), m.get("RepetitionTime")
        if not st or tr is None:
            continue
        groups.setdefault((len(st), round(float(tr), 1)), []).append(np.array(st, float))

    templates = {}
    print("Template groups from scans with reconstructed timing:")
    for key, arrs in sorted(groups.items()):
        A = np.vstack(arrs)
        med = np.median(A, axis=0)
        dev = float(np.abs(A - med).max())
        ok = dev <= a.max_dev_s and len(arrs) >= a.min_n
        print(f"  {key[0]} slices, TR {key[1]} s: n = {len(arrs)}, max deviation {dev:.4f} s -> {'used' if ok else ('NOT used (too few scans)' if len(arrs) < a.min_n else 'NOT used (inconsistent)')}")
        if ok:
            templates[key] = [round(float(v), 6) for v in med]

    todo = rep[rep.status.isin(["unmatched", "ambiguous"])]
    out = []
    for _, r in todo.iterrows():
        p = Path(r.json_path)
        row = {"participant": r.participant, "session": r.session, "json_path": r.json_path,
               "report_status": r.status, "status": ""}
        if not p.exists():
            row["status"] = "missing_json"; out.append(row); continue
        m = json.loads(p.read_text())
        if m.get("SliceTiming"):
            row["status"] = "already_has_slicetiming"; out.append(row); continue
        shp = nifti_shape(p)
        tr = m.get("RepetitionTime")
        if shp is None or tr is None:
            row["status"] = "no_nifti_or_tr"; out.append(row); continue
        key = (int(shp[2]), round(float(tr), 1))
        row["n_slices"], row["tr_s"] = key
        if key not in templates:
            row["status"] = "no_matching_template"; out.append(row); continue
        if a.apply:
            b = p.with_name(p.name + ".stimpute.bak")
            if not b.exists():
                shutil.copy2(p, b)
            m["SliceTiming"] = templates[key]
            m["SliceTimingSource"] = (f"imputed: standard ADNI Philips acquisition order (median of "
                                      f"{len(groups[key])} scans with {key[0]} slices, TR {key[1]} s, "
                                      f"reconstructed from the LONI NFQ tables); impute_standard_slicetiming.py")
            p.write_text(json.dumps(m, indent=2))
            row["status"] = "imputed"
        else:
            row["status"] = "would_impute"
        out.append(row)

    o = pd.DataFrame(out)
    o.to_csv(a.out, sep="\t", index=False)
    print(f"\nScans without slice timing in the report: {len(todo)}")
    if len(o):
        print(o.status.value_counts().to_string())
    print(f"Per-scan output (contains IDs, keep local): {a.out}")


if __name__ == "__main__":
    main()
