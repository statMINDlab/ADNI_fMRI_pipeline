# Step 7.) fMRIPrep

This step runs [fMRIPrep](https://fmriprep.org/en/stable/index.html) on all rs-fMRI series that passed the MRIQC and earlier QC stages.

As with MRIQC, all paths and most Slurm settings are configured via `config/config_adni.yaml` and read at runtime using `utils.config_tools`.

## 7.1) Participant-level fMRIPrep (array jobs)

The main driver script is `s7_fmriprep/run_fmriprep_bids_filter_array_all.sh` (or a local variant). At a high level, it:

1. Resolves the BIDS input directory, fMRIPrep derivatives directory, work directory, TemplateFlow cache directory, and container image path from `config/config_adni.yaml` (for example, `fmriprep.bids_dir`, `fmriprep.output_dir`, `fmriprep.work_dir`, `paths.templateflow_cache`, `containers.fmriprep_image`).
2. Ensures the required directories exist and writes a minimal `dataset_description.json` into the BIDS root if needed.
3. Uses the fMRIPrep Apptainer/Singularity image specified in the config.
4. Reads the subject/session heuristic CSV produced in Step 5 (for example, `paths.fmriprep_heuristics_csv`) and constructs a list of subjects to run.
5. Splits the subject list into chunks and writes one Slurm job-array script per chunk. Each array task:
   - creates a dedicated work directory and FreeSurfer subject directory,
   - runs fMRIPrep with the configured arguments (output spaces including fs-LR 91k, MNI, fsnative, fsaverage5; syn-based SDC; etc.),
   - cleans up the work directory and marks the subject as done on success.

You can generate the job arrays by running the driver script directly:

```bash
bash s7_fmriprep/run_fmriprep_bids_filter_array_all.sh --config config/config_adni.yaml
```

Inspect and adjust the generated `fmriprep_array_*.slurm` scripts as needed for your cluster (account, partition, wall time, memory, CPUs), then submit the ones you want to run with `sbatch`.

To check configuration and array layout without loading Apptainer or writing job scripts, use the driver in dry-run mode:

```bash
bash s7_fmriprep/run_fmriprep_bids_filter_array_all.sh --config config/config_adni.yaml --dry-run
```

This prints, for each CSV chunk, which `fmriprep_array_*.slurm` script would be created and how many array entries it would contain.

### Re-running specific subjects (e.g. after SliceTiming injection)

By default the driver reads subjects from `paths.fmriprep_heuristics_csv`. To
re-run just a handful of subjects — such as the Philips scans repaired in Step 4b
— give it a subject list on the command line instead, with no config edits:

```bash
# inline list:
bash s7_fmriprep/run_fmriprep_bids_filter_array_all.sh \
  --config config/config_adni.yaml \
  --subjects "002_S_0413 130_S_1234" \
  --ignore-done

# or a file, one subject per line (ADNI ids or BIDS labels both work):
bash s7_fmriprep/run_fmriprep_bids_filter_array_all.sh \
  --config config/config_adni.yaml \
  --subject-list injected_subjects.txt \
  --ignore-done
```

- `--ignore-done` is important for re-runs: without it, subjects that already
  have a `.done` marker from a previous run are skipped.
- `--subjects-csv FILE` uses a different heuristics CSV than the config one.
- Add `--dry-run` first to see exactly which subjects would be queued.

To build the subject list straight from the Step-4b report (only the scans that
actually got SliceTiming written):

```bash
awk -F'\t' 'NR>1 && $5 ~ /^written/ {print $1}' \
  s4b_slice_timing/slice_timing_report.tsv | sort -u > injected_subjects.txt
```

### Re-running specific subject *sessions*

`--subjects`/`--subject-list` run **whole subjects** (all sessions). To re-run
only specific sessions — for example just the Philips sessions in
`philips_sessions.csv` that got SliceTiming — use `--sessions-csv`:

```bash
bash s7_fmriprep/run_fmriprep_bids_filter_array_all.sh \
  --config config/config_adni.yaml \
  --sessions-csv philips_sessions.csv \
  --ignore-done
```

The CSV needs a subject column (`SUBJECT_ID`/`PTID`/`RID`) and a visit column
(`VISCODE`/`VISCODE2`); the ADNI Philips-sessions export works directly. For each
subject, the driver runs `make_bids_filters.py` to write a fMRIPrep
`--bids-filter-file` (into `<results>/scripts/filters/<subid>_filter.json`) that
restricts BOLD **and** anatomy to the listed sessions, so fMRIPrep processes only
those sessions instead of the whole subject (`bl` → `ses-M000`, `m72` →
`ses-M072`). (Independently of this filter, every job also passes
`--session-label` with the sessions that can be processed; see 7.3.)

Because anatomy is filtered to the same sessions, each listed session must have
its own T1w (true for the ADNI acquisitions, where T1w is collected each visit).
`make_bids_filters.py` can also be run on its own to inspect the filters it would
generate.

## 7.2) What each job checks before running fMRIPrep

The pipeline runs fMRIPrep with `--subject-anatomical-reference sessionwise`. In
this mode fMRIPrep 25.x builds one workflow per session, and **one session that
cannot be processed stops all of the participant's sessions**. Each job script
therefore looks at the participant's session folders when the task starts and
passes fMRIPrep only the sessions that have:

1. a BOLD image (`func/*_bold.nii*`; an empty `func/` folder counts as none),
2. a T1w image (`anat/*_T1w.nii*`), and
3. a 4D BOLD (NIfTI `dim[0] == 4`; failed conversions can stack every slice into
   one 3D volume),

and are not listed in `--exclude-sessions`. These sessions go to fMRIPrep as
`--session-label`. Every skipped session, and the reason, is written to the job
log (`Skipping ses-…: …`, then `Sessions with 4D BOLD and T1w: …`). If no session
qualifies, the task exits with code 3 without starting fMRIPrep. Sessions skipped
for reasons 1–3 are excluded at Step 5 anyway, so the processed set matches the
inclusion rules.

Without these checks, the failures show up as `No BOLD images found` (1),
`No "t1w" images found` (2), or a `TypeError: sequence item 2: expected str
instance, NoneType found` in `init_bold_fit_wf` (3).

## 7.3) Options for re-runs

| Option | Use |
|---|---|
| `--subject-list FILE` / `--subjects "…"` | Run only these subjects (whole subjects; ADNI ids or BIDS labels). |
| `--ignore-done` | Re-run subjects that already have a `.done` marker. |
| `--exclude-sessions TSV` | Leave out `sub-…<TAB>ses-…` pairs, e.g. a session whose T1w fails FreeSurfer's Talairach step (`mpr2mni305 failed`, `talairach_afd … FAILED`). The TSV is copied into the run folder. |
| `--no-syn` | Drop `--force syn-sdc` (no fieldmap-less distortion correction) for BOLD sidecars without `PhaseEncodingDirection` or readout timing. All other flags are unchanged. |
| `--mem GB` | Memory per job (default 32); also sets fMRIPrep's `--mem-mb` to 4 GB less. |
| `--account NAME` | SLURM account written into the job script (default `$SLURM_ACCOUNT`). |
| `--dry-run` | Show what would be written; no job scripts are created. |

Each launcher run writes its subject list and job script to its own folder,
`<results>/scripts/runs/<date_time>_<pid>/`, and prints the path; nothing is
submitted until you run `sbatch` on it. Running the launcher again never touches
the files that an already-queued array reads.

**Before re-running into an existing derivatives folder:** each task deletes the
subject's previous derivatives and FreeSurfer folder before it starts. To keep
the current results while testing a fix, point `fmriprep.output_dir` and
`paths.fmriprep_results_root` at a separate folder (a small copy of the config is
enough) and move recovered subjects over after checking them.

A typical recovery round:

```bash
# subjects whose latest attempt failed, from the parsed logs
python s7_fmriprep/parse_pipeline_logs.py <results>/scripts/logs --out-prefix logs
# build a list (IDs: keep outside git), then
bash s7_fmriprep/run_fmriprep_bids_filter_array_all.sh --config config/recovery.yaml \
     --subject-list rerun.txt --ignore-done [--exclude-sessions talairach.tsv] [--no-syn] [--mem 64]
sbatch <path printed by the launcher>
```

Do not put the same subject in two arrays that may run at the same time: both
write to the same subject folder.

## 7.4) Error analysis and reruns

Large-scale fMRIPrep runs often fail for a subset of subjects due to missing data, resource limits, or configuration issues. This repository includes utilities to help with that loop:

- `s7_fmriprep/fmriprep_error_report.py` scans Slurm logs and crash files, classifies common failure modes, and writes a CSV summary.
- `s7_fmriprep/rerun_fmriprep_bold_create_job_array.sh` reads that CSV and the BIDS/fMRIPrep trees to build a clean list of subjects that:
  - had BOLD-related failures,
  - do have BOLD data on disk,
  - do not already have preprocessed BOLD outputs.

You can then generate a rerun job array targeting only those subjects.

### Counting failures and run times

- `s7_fmriprep/parse_pipeline_logs.py` parses the per-subject SLURM logs of Clinica,
  MRIQC or fMRIPrep (`sub-*/log_*.out`, `rerun_*.out`, `rerun_syn_*.out`,
  `rerun_nosyn_*.out`; Clinica `cl-*.out*` with `--glob "**/cl-*.out*"`). It reports
  the outcome and failure type of each subject's latest attempt, the number of
  attempts, which re-run type succeeded, and wall-clock run times; for Clinica it
  also counts sessions whose fMRI was converted without a T1w. The `*_summary.txt`
  output has counts only; `*_runs.tsv` and `*_subjects.tsv` contain subject IDs and
  must stay out of version control (they are covered by `.gitignore`).

      python s7_fmriprep/parse_pipeline_logs.py <fmriprep_results>/scripts/logs --out-prefix fmriprep_logs

- `s7_fmriprep/classify_fmriprep_drops.py` takes the sessions that passed post-MRIQC QC
  but are missing from the fMRIPrep stage (the definition used for Table 4) and assigns
  each to a cause using the parsed logs and the derivatives on disk:

      python s8_final_qc/collect_sample_sizes.py --print-only --dump-stage postmriqc --dump-out postmriqc.tsv
      python s7_fmriprep/classify_fmriprep_drops.py --postmriqc postmriqc.tsv \
          --fmriprep s8_final_qc/motion_summary.tsv --deriv <fmriprep derivatives> \
          --log-subjects fmriprep_logs_subjects.tsv

The log parser's failure categories match on the log text. Its out-of-memory
category requires a separate upper-case `OOM` (or `MemoryError`, `oom-kill`,
`OUT_OF_MEMORY`); fMRIPrep logs contain words such as `RegridToZooms` that an
unanchored, case-insensitive `oom` would match.

Note: `fmriprep_error_report.py` (used by the re-run helper above) scans crash files as
well as logs; for per-subject outcome and failure counts that include re-runs, use
`parse_pipeline_logs.py`.

Now, continue on to Step 8 (`s8_final_qc/README.md`).
