#!/usr/bin/env python3
"""
Parse per-subject Clinica, MRIQC or fMRIPrep SLURM logs: run time, outcome and failure type.

Expects the layout written by run_fmriprep_bids_filter_array_all.sh:

    <logs_dir>/sub-<ID>/log_<ARRAYJOBID>_<TASKID>.out          (MRIQC, fMRIPrep)
    <logs_dir>/cl-<BATCH>_<RID>-<JOBID>.out-<node>              (Clinica; use --glob "cl-*")

For Clinica logs it also counts, per batch (e.g. ADNI3_F), how many visits had an
image listed in the ADNI tables but no matching file in the download
("No T1 image path found ...", same for fMRI and FLAIR).

The tool is detected from the log banner. For every log file it records the first
and last timestamp (fMRIPrep: "251120-10:31:22,123 nipype.workflow INFO:";
MRIQC: "2025-10-22 15:24:03 | IMPORTANT | mriqc ..."; MRIQC's own
"completed (elapsed time 00h 36min 51s)" is used when present),
the run time between them, whether the wrapper reported success or failure,
the exit code, and the first known failure pattern found in the log.

Outputs (written next to --out-prefix):
    <prefix>_runs.tsv      one row per log file (attempt)        [contains IDs: keep local]
    <prefix>_subjects.tsv  latest attempt per subject            [contains IDs: keep local]
    <prefix>_summary.txt   counts and run-time summaries only    [safe to share]

Optionally pass --sacct with a pipe-delimited `sacct -P` export (columns
JobID, Elapsed, MaxRSS, AllocCPUS, ...) to add SLURM elapsed time and peak memory
per attempt, matched on <ARRAYJOBID>_<TASKID>.

Usage:
    python parse_pipeline_logs.py results/scripts/logs --out-prefix fmriprep_logs \
        [--sacct sacct_adni.txt]
"""
import argparse
import re
import statistics
from datetime import datetime
from pathlib import Path

import pandas as pd

TS_RE = re.compile(r"^(\d{6}-\d{2}:\d{2}:\d{2})[,.]\d+\s")            # fMRIPrep / nipype
TS2_RE = re.compile(r"^(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}) \|")          # MRIQC
TS3_RE = re.compile(r"(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}),\d+:(?:INFO|WARNING|ERROR|DEBUG|CRITICAL):")  # Clinica (searched, not anchored)
ANSI_RE = re.compile(r"\x1b\[[0-9;?]*[A-Za-z]")
CL_PROC_RE = re.compile(r"\[(T1|fMRI|FLAIR)\] Processing subject (\S+) in session (\S+)")
CL_NOPATH_RE = re.compile(r"\[(T1|fMRI|FLAIR)\] No path specified for (\S+) in session (\S+)")
CL_SUBJ_RE = re.compile(r"(?:subject|for) (\d{3}_S_\d{4})")
CL_ERRLINE_RE = re.compile(r":(?:ERROR|CRITICAL):(.*)")
CLINICA_NAME_RE = re.compile(r"cl-(.+?)_(\d{3}_S_\d{4})-(\d+)")
CLINICA_MISSING_RE = re.compile(r"No (T1|fMRI|FLAIR|DWI|PET\S*) image path found for subject", re.I)
CLINICA_ERR_RE = re.compile(r":ERROR:|:CRITICAL:|Traceback \(most recent call last\)")
MRIQC_ELAPSED_RE = re.compile(r"MRIQC completed \(elapsed time (\d+)h (\d+)min (\d+)s\)")
NAME_RE = re.compile(r"(log|rerun_nosyn|rerun_syn|rerun)_(\d+)_(\d+)")
OK_RE = re.compile(r"(fMRIPrep|MRIQC) (completed|finished) successfully|^Success: sub-", re.I | re.M)
FAIL_RE = re.compile(r"(?:fMRIPrep|MRIQC) failed for \S+ with exit code (\d+)|^Failed: sub-\S+ \(exit (\d+)\)", re.I | re.M)
VERSION_RE = re.compile(r"Running (fMRIPrep|MRIQC) (?:version )?v?(\S+)|(fMRIPrep) v?(\d+\.\d+\.\d+\S*)", re.I)

# (regex, category). First match wins, so specific causes come before generic crashes.
PATTERNS = [
    (r"No BOLD found on disk for \S+\. Skipping", "Re-run skipped: no BOLD on disk"),
    (r"TIME LIMIT|DUE TO TIME LIMIT", "Resources: walltime exceeded"),
    # "OOM" must be a separate upper-case word: case-insensitive it also matched
    # "zoom"/"get_zooms" in tracebacks and inflated this category.
    (r"MemoryError|Cannot allocate memory|out of memory|oom-kill|OUT_OF_MEMORY|(?-i:\bOOM\b)", "Resources: out of memory"),
    (r"a valid license file is required for FreeSurfer|license\.txt'", "FreeSurfer: license"),
    (r"recon-all .*exited with ERRORS|recon-all.*(failed|error)|ERROR: .*recon-all", "FreeSurfer: recon-all failed"),
    (r"Fieldmap-less.*PhaseEncodingDirection|PhaseEncodingDirection.*(not found|absent|missing)", "SDC: PhaseEncodingDirection missing"),
    (r"SliceTiming.*(missing|invalid)|slice ?timing .* (ignored|invalid)", "BIDS: slice timing missing/invalid"),
    (r"No functional( scans)? were found|No BOLD files found|yielded no BOLD|No BOLD images found", "Inputs: no BOLD found"),
    (r"No T1w images found|No (anatomical|T1w) (images|data) (were )?found", "Inputs: no T1w found"),
    (r"BIDS root file structure is invalid|BIDS validation .* failed|BIDSValidationError", "BIDS: invalid dataset"),
    (r"JSONDecodeError|Expecting property name enclosed in double quotes", "BIDS filter JSON invalid"),
    (r"TemplateFlow.*(Error|not found|Could not fetch)", "TemplateFlow cache/bind"),
    (r"Permission denied|Read-only file system", "I/O: permissions"),
    (r"Disk quota exceeded|No space left on device", "I/O: disk quota / space"),
    (r"antsRegistration.*(failed|error)|ANTs\) Exception", "ANTs: registration failed"),
    (r"segmentation fault|core dumped", "Crash: segmentation fault"),
    (r"Node .* failed|Crash file written to|Traceback \(most recent call last\):", "Nipype node crash (other)"),
]
PATTERNS = [(re.compile(p, re.I), c) for p, c in PATTERNS]


def parse_log(path: Path) -> dict:
    text = ANSI_RE.sub("", path.read_text(errors="replace")).replace("\r", "\n")
    err = path.with_suffix(".err")          # stderr, if it was written separately
    if err.exists():
        text += "\n" + err.read_text(errors="replace")
    first = last = None
    for line in text.splitlines():
        m = TS_RE.match(line)
        t = datetime.strptime(m.group(1), "%y%m%d-%H:%M:%S") if m else None
        if t is None:
            m2 = TS2_RE.match(line) or TS3_RE.search(line)
            t = datetime.strptime(m2.group(1), "%Y-%m-%d %H:%M:%S") if m2 else None
        if t is not None:
            first = first or t
            last = t
    m = NAME_RE.search(path.name)
    kind, job, task = (m.group(1), m.group(2), m.group(3)) if m else ("", "", "")
    subject, batch = path.parent.name, ""
    is_clinica = "Calculating paths of" in text or path.name.startswith("cl-")
    missing = {}
    if is_clinica:
        mc = CLINICA_NAME_RE.search(path.name)
        if mc:
            batch, subject, job, task = mc.group(1), mc.group(2), mc.group(3), "0"
        else:
            ms = CL_SUBJ_RE.search(text)
            subject = ms.group(1) if ms else path.name
            batch = path.parent.name
            mj = re.search(r"-(\d+)\.out", path.name)
            job, task = (mj.group(1), "0") if mj else ("", "")
        proc = {(m_.group(1), m_.group(3)) for m_ in CL_PROC_RE.finditer(text)}
        nopath = {(m_.group(1), m_.group(3)) for m_ in CL_NOPATH_RE.finditer(text)}
        f_ses = {ses for mod, ses in proc if mod == "fMRI"}
        t_ses = {ses for mod, ses in proc if mod == "T1"}
        t_nop = {ses for mod, ses in nopath if mod == "T1"}
        missing["fmri_sessions"] = len(f_ses)
        missing["fmri_without_t1"] = len(f_ses - t_ses)
        missing["fmri_without_t1_listed_not_downloaded"] = len((f_ses - t_ses) & t_nop)
        for mm in CLINICA_MISSING_RE.finditer(text):
            k = mm.group(1).upper() if mm.group(1).lower() != "fmri" else "fMRI"
            missing[k] = missing.get(k, 0) + 1
    fail = FAIL_RE.search(text)
    if is_clinica:
        if CLINICA_ERR_RE.search(text):
            outcome = "failed"
            el = CL_ERRLINE_RE.search(text)
            missing["error"] = re.sub(r"\d{3}_S_\d{4}|\d+|/\S+", "#", el.group(1).strip())[:90] if el else "traceback"
        elif "Creating scans files" in text:
            outcome = "success"
        elif first is None:
            outcome = "no tool output"
        else:
            outcome = "incomplete (killed or still running)"
    elif OK_RE.search(text):
        outcome = "success"
    elif fail:
        outcome = "failed"
    elif re.search(r"No BOLD found on disk for \S+\. Skipping", text):
        outcome = "skipped (re-run: no BOLD on disk)"
    elif first is None:
        outcome = "no tool output"
    else:
        outcome = "incomplete (killed or still running)"
    category = ""
    if outcome == "no tool output":
        category = "no tool output (check the .err file / sacct state)"
    elif outcome != "success":
        for rx, cat in PATTERNS:
            if rx.search(text):
                category = cat
                break
        category = category or "unclassified"
        if is_clinica and missing.get("error"):
            category = "Clinica: " + missing["error"]
    # (the TIME LIMIT / OOM messages from SLURM usually go to stderr, read above)
    ver = VERSION_RE.search(text)
    tool, version = "", ""
    if ver:
        tool = (ver.group(1) or ver.group(3) or "").replace("fmriprep", "fMRIPrep")
        version = ver.group(2) or ver.group(4) or ""
    if is_clinica:
        dv = re.search(r"dcm2niix with version (\S+?),", text)
        tool, version = "Clinica", ("dcm2niix " + dv.group(1)) if dv else ""
    runtime_h = (last - first).total_seconds() / 3600 if first and last else None
    me = MRIQC_ELAPSED_RE.search(text)
    if me:  # MRIQC reports its own wall-clock time
        runtime_h = int(me.group(1)) + int(me.group(2)) / 60 + int(me.group(3)) / 3600
    return {
        "subject": subject,
        "run_type": {"log": "main", "rerun_nosyn": "re-run without SyN-SDC", "rerun_syn": "re-run with SyN-SDC", "rerun": "re-run (rerun_*)"}.get(kind, kind),
        "batch": batch,
        "fmri_sessions": missing.get("fmri_sessions", 0),
        "fmri_without_t1": missing.get("fmri_without_t1", 0),
        "fmri_without_t1_listed_not_downloaded": missing.get("fmri_without_t1_listed_not_downloaded", 0),
        "log": str(path),
        "slurm_id": f"{job}_{task}" if job else "",
        "array_job": int(job) if job else -1,
        "task": int(task) if task else -1,
        "tool": tool,
        "version": version,
        "start": first,
        "end": last,
        "runtime_h": runtime_h,
        "outcome": outcome,
        "exit_code": int(fail.group(1) or fail.group(2)) if fail else None,
        "failure_category": category,
    }


def mem_to_gb(s):
    if not isinstance(s, str) or not s:
        return None
    m = re.match(r"([\d.]+)([KMGT]?)", s)
    if not m:
        return None
    v, u = float(m.group(1)), m.group(2)
    return v * {"": 1 / 1024**3, "K": 1 / 1024**2, "M": 1 / 1024, "G": 1, "T": 1024}[u]


def elapsed_to_h(s):
    if not isinstance(s, str) or not s:
        return None
    days = 0
    if "-" in s:
        d, s = s.split("-", 1)
        days = int(d)
    parts = [float(x) for x in s.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0)
    h, mi, se = parts
    return days * 24 + h + mi / 60 + se / 3600


def load_sacct(path: str) -> pd.DataFrame:
    s = pd.read_csv(path, sep="|", dtype=str)
    s = s[s["JobID"].notna() & (s["JobID"] != "JobID")]
    s["base"] = s["JobID"].str.split(".").str[0]
    s["mem_gb"] = s["MaxRSS"].map(mem_to_gb)
    s["elapsed_h"] = s["Elapsed"].map(elapsed_to_h)
    agg = s.groupby("base").agg(
        sacct_elapsed_h=("elapsed_h", "max"),
        sacct_maxrss_gb=("mem_gb", "max"),
        sacct_cpus=("AllocCPUS", "first"),
        sacct_state=("State", "first"),
    ).reset_index().rename(columns={"base": "slurm_id"})
    return agg


def describe(x) -> str:
    x = [v for v in x if v is not None and v == v]
    if not x:
        return "n/a"
    q = statistics.quantiles(x, n=4) if len(x) > 1 else [x[0]] * 3
    return (f"median {statistics.median(x):.1f} (IQR {q[0]:.1f}-{q[2]:.1f}; "
            f"range {min(x):.1f}-{max(x):.1f}; n = {len(x)})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logs_dir")
    ap.add_argument("--out-prefix", default="fmriprep_logs")
    ap.add_argument("--sacct", default=None)
    ap.add_argument("--glob", default="sub-*/*.out",
                    help="default picks up log_*, rerun_nosyn_* and rerun_syn_* files")
    a = ap.parse_args()

    files = sorted(Path(a.logs_dir).glob(a.glob))
    if not files:
        raise SystemExit(f"No logs matching {a.glob} under {a.logs_dir}")
    runs = pd.DataFrame([parse_log(f) for f in files])
    if a.sacct:
        runs = runs.merge(load_sacct(a.sacct), on="slurm_id", how="left")

    # latest attempt per subject = highest array job id, then highest task id, then latest start
    # Clinica runs once per batch (phase x sex), so a subject can legitimately appear in
    # several batches: count attempts per batch/subject, not per subject.
    runs["unit"] = runs["batch"].astype(str) + "/" + runs["subject"].astype(str)
    runs = runs.sort_values(["unit", "array_job", "task", "start"], na_position="first")
    latest = runs.groupby("unit").tail(1).copy()
    latest["n_attempts"] = latest["unit"].map(runs.groupby("unit").size())

    runs.to_csv(f"{a.out_prefix}_runs.tsv", sep="\t", index=False)
    latest.to_csv(f"{a.out_prefix}_subjects.tsv", sep="\t", index=False)

    ok = latest[latest.outcome == "success"]
    lines = [
        f"Log files parsed: {len(runs)} (subjects: {latest.subject.nunique()}; batch/subject units: {len(latest)})",
        "Script version: 5 (includes rerun_*, rerun_syn_*, rerun_nosyn_* logs)",
        "Tool / version seen (log files): " + (", ".join(f"{t} {v} (n={n})" for (t, v), n in runs.groupby(["tool", "version"]).size().items()) or "n/a"),
        "",
        "Outcome of the latest attempt per subject:",
        latest.outcome.value_counts().to_string(),
        "",
        "Failure category (latest attempt, non-successful subjects):",
        latest[latest.outcome != "success"].failure_category.value_counts().to_string() or "none",
        "",
        "Log files by run type:",
        runs.run_type.value_counts().to_string(),
        "",
        "Run type of the latest attempt (successful subjects):",
        latest[latest.outcome == "success"].run_type.value_counts().to_string(),
        "",
        "Attempts per subject:",
        latest.n_attempts.value_counts().sort_index().to_string(),
        "",
        "Run time of successful runs, hours (MRIQC: its reported elapsed time; fMRIPrep: first to last timestamp):",
        "  " + describe(ok.runtime_h.tolist()),
        "  in minutes: " + describe([v * 60 for v in ok.runtime_h.tolist() if v == v and v is not None]),
    ]
    if runs.batch.astype(bool).any():
        g = runs.groupby("batch")[["fmri_sessions", "fmri_without_t1", "fmri_without_t1_listed_not_downloaded"]].sum()
        g.insert(0, "logs", runs.groupby("batch").size())
        g.columns = ["logs", "fMRI sessions converted", "of which no T1 converted", "  ...T1 listed by ADNI but no file"]
        lines += ["", "Clinica, by batch (sessions; all log files, including re-runs):", g.to_string()]
        lo = latest.groupby("batch").outcome.value_counts().unstack(fill_value=0)
        lines += ["", "Clinica outcome of the latest attempt, by batch:", lo.to_string()]
    if a.sacct:
        lines += [
            "SLURM elapsed time of successful runs, hours:",
            "  " + describe(ok.sacct_elapsed_h.tolist()),
            "Peak memory (MaxRSS) of successful runs, GB:",
            "  " + describe(ok.sacct_maxrss_gb.tolist()),
            "CPUs allocated: " + ", ".join(sorted(ok.sacct_cpus.dropna().astype(str).unique())),
        ]
    lines += ["", "Note: runtimes are per subject (one call covers all of that subject's sessions)."]
    Path(f"{a.out_prefix}_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
