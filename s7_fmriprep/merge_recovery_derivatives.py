#!/usr/bin/env python
"""Move subjects re-run into a separate (recovery) fMRIPrep folder into the main
derivatives folder, keeping a backup of everything they replace.

A subject is moved only if
  * its recovery run finished (a <subject>.done marker in --recovery-done), and
  * every session it processed has a confounds file and a preprocessed BOLD.

For each such subject the script moves, from the main folder into a dated backup
folder (--backup, default <main>/../derivatives_replaced_<YYYYmmdd_HHMMSS>):
  <main>/sub-X/, <main>/sub-X.html, <main>/sourcedata/freesurfer/sub-X/
and then moves the recovery versions of the same three paths into <main>.
Nothing is deleted. Dry run by default; --apply does the moves. A TSV log of
every subject and action is written (contains IDs; keep it with the data).

    python s7_fmriprep/merge_recovery_derivatives.py \\
        --recovery /N/.../fmriprep_recovery/derivatives \\
        --recovery-done /N/.../fmriprep_recovery/results/scripts/done \\
        --main /N/.../fmriprep/results/derivatives \\
        --log merge_recovery_log.tsv            # dry run
    ... --apply                                 # do it
"""

from __future__ import annotations

import argparse
import shutil
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd


def sessions_ok(sub_dir: Path) -> tuple[bool, list[str], list[str]]:
    """(all processed sessions complete?, complete sessions, incomplete sessions)."""
    good, bad = [], []
    for ses in sorted(p for p in sub_dir.glob("ses-*") if (p / "func").is_dir()):
        f = ses / "func"
        if any(f.glob("*desc-confounds_timeseries.tsv")) and any(f.glob("*desc-preproc_bold.nii*")):
            good.append(ses.name)
        else:
            bad.append(ses.name)
    return (bool(good) and not bad), good, bad


def paths(root: Path, sub: str) -> list[Path]:
    return [root / sub, root / f"{sub}.html", root / "sourcedata" / "freesurfer" / sub]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--recovery", required=True, type=Path, help="recovery derivatives folder")
    ap.add_argument("--recovery-done", required=True, type=Path, help="folder with <subject>.done markers")
    ap.add_argument("--main", required=True, type=Path, help="main derivatives folder")
    ap.add_argument("--backup", type=Path, default=None)
    ap.add_argument("--subjects", type=Path, default=None, help="optional list: only these subjects")
    ap.add_argument("--log", required=True, type=Path)
    ap.add_argument("--apply", action="store_true")
    a = ap.parse_args(argv)

    for p in (a.recovery, a.recovery_done, a.main):
        if not p.is_dir():
            sys.exit(f"not a folder: {p}")
    if a.recovery.resolve() == a.main.resolve():
        sys.exit("--recovery and --main are the same folder")
    backup = a.backup or a.main.parent / f"derivatives_replaced_{datetime.now():%Y%m%d_%H%M%S}"
    only = None
    if a.subjects:
        only = {ln.strip() for ln in a.subjects.read_text().splitlines() if ln.strip()}

    rows = []
    for sub_dir in sorted(p for p in a.recovery.glob("sub-*") if p.is_dir()):
        sub = sub_dir.name
        if only is not None and sub not in only:
            continue
        done = (a.recovery_done / f"{sub}.done").exists()
        ok, good, bad = sessions_ok(sub_dir)
        if not done:
            action = "skip: no .done marker (run failed or still running)"
        elif not ok:
            action = "skip: incomplete sessions " + ",".join(bad) if bad else "skip: no processed sessions"
        else:
            action = "replace" if (a.main / sub).exists() else "add"
        rows.append(dict(sub=sub, action=action, sessions=",".join(good), incomplete=",".join(bad),
                         replaced_existing=(a.main / sub).exists()))
        if a.apply and action in ("replace", "add"):
            for src, dst, bak in zip(paths(a.recovery, sub), paths(a.main, sub), paths(backup, sub), strict=True):
                if dst.exists():
                    bak.parent.mkdir(parents=True, exist_ok=True)
                    shutil.move(str(dst), str(bak))
                if src.exists():
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    shutil.move(str(src), str(dst))

    log = pd.DataFrame(rows)
    log.to_csv(a.log, sep="\t", index=False)
    kind = log["action"].str.split(":").str[0] if len(log) else pd.Series(dtype=str)
    print(("APPLIED" if a.apply else "DRY RUN (nothing moved; add --apply)") + f": {len(log)} recovery subjects")
    print(kind.value_counts().to_string() if len(log) else "  none")
    if len(log):
        print("skips by reason:\n" + log.loc[kind == "skip", "action"].str.split(" ").str[:4].str.join(" ")
              .value_counts().to_string() if (kind == "skip").any() else "no skips")
    print(f"backup folder{' (used)' if a.apply else ''}: {backup}")
    print(f"log (contains IDs, keep with the data): {a.log}")


if __name__ == "__main__":
    main()
