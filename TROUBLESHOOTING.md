# Troubleshooting

Common problems, organized by pipeline step, and where the repo already has
tooling or notes to help. See each step's `README.md` for full detail.

## General

- **A script can't find its inputs / writes to the wrong place.** Almost every
  path is read from `config/config_adni.yaml` via `utils.config_tools`. Check the
  resolved value with, e.g., `python -m utils.config_tools paths.clinica_bids_dir`.
  Most scripts also accept `--config /path/to/other.yaml`, and many take explicit
  `--*` path overrides.
- **`ModuleNotFoundError` / wrong Python.** Activate the `env_adni` environment
  (`env/env_adni.yml`) for the utilities, QC/analysis scripts, and tests. Step 4
  (Clinica) uses the separate `env/env_clinica.yml`.

## Step 2–3 — Download & organize

- **Downloaded files don't match the collection.** Use
  `s3_organize/dicom_dowload_qc.ipynb` to reconcile the unzipped DICOM tree
  against the LONI image-collection CSV and isolate the T1w / T2w / rs-fMRI
  series.
- **Subject directory names look wrong.** `create_dicom_dir_csv.sh` only
  inventories directories matching the ADNI `NNN_S_NNNN` convention and warns
  about (skips) the rest.

## Step 4 — Clinica (DICOM→BIDS)

- **Clinica fails to convert some DICOMs.** Known, recurring Clinica DICOM
  conversion errors are catalogued in `s4_clinica/known_clinica_DICOM_errors.csv`.
- **TR about twice the DICOM value (e.g. 6.02 s instead of 3.0 s).** Seen in 26
  Philips ADNI 2 sessions; the TR heuristic then drops them. Run
  `s4_clinica/fix_tr_from_dicom.py --mastersheet …` (dry run), then add
  `--apply --update-mastersheet`. It only changes sessions whose converted TR is
  an integer multiple of the DICOM TR and keeps `.trfix.bak` backups.
- **`… is not a gzip file` from fMRIPrep or nibabel.** The file is an
  uncompressed NIfTI with a `.nii.gz` name (48 T1w images in one re-conversion).
  Find them by checking the first two bytes (`1f 8b` for gzip):
  `find <bids> -name '*.nii.gz' | while read f; do [ "$(head -c2 "$f" | od -An -tx1 | tr -d ' ')" = 1f8b ] || echo "$f"; done`,
  then re-compress (`gzip -c` of the original, check with `gzip -t`).
- **BOLD that is not 4D** (e.g. shape 64×64×8549). A failed conversion; Step 5
  excludes it, and the fMRIPrep job skips that session.
- **Paths hardcoded to another cluster.** The per-subject/merge helpers resolve
  paths from the config; edit the YAML rather than the scripts.

## Step 4b — Philips SliceTiming

- **fMRIPrep skipped slice-time correction on Philips scans.** Their BOLD
  sidecars have no `SliceTiming` because dcm2niix cannot recover it from Philips
  DICOMs. Run `s4b_slice_timing/insert_philips_slicetiming.py`; the report TSV
  lists per-scan status (`written`, `unmatched`, `validation_failed`, …).
- **Scans left `unmatched` (no NFQ row).** Run
  `s4b_slice_timing/impute_standard_slicetiming.py --report <report>` (dry run).
  It builds templates from scans with recorded standard-order timing and only
  assigns one where every scan in the group agrees (`--max-dev-s`, default 30 ms)
  and the group has at least `--min-n` scans. Check the printed groups, then add
  `--apply`. The sidecar gets a `SliceTimingSource` field.

## Step 5 — Post-Clinica QC

- **Sessions missing T1w or NIfTI/JSON.** The heuristics write
  `missing_t1w.tsv` / `missing_data.tsv` (config `qc.heuristics_missing_*`)
  identifying exactly which sessions were dropped and why.

## Step 6 — MRIQC

- **Outlier detection errors about missing R packages.** `adni_outlier_pipeline.R`
  needs `tidyverse`, `rrobot`, `ggrain`, `shadowtext`, `patchwork`.
- **`shellcheck` noise in CI.** The lint job runs at `--severity=warning`; the
  existing scripts have benign info/style notes that are not failures.

## Step 7 — fMRIPrep

- **Many subjects failed in a large run.** `s7_fmriprep/fmriprep_error_report.py`
  classifies failures (CLI misuse, FreeSurfer license, OOM/timeout, missing BOLD,
  template/BIDS issues) from Slurm logs + crashfiles into a CSV, and
  `rerun_fmriprep_bold_create_job_array.sh` builds a clean rerun list of subjects
  that have BOLD on disk but no preprocessed output.
- **`No BOLD images found` / `No "t1w" images found` / `TypeError … NoneType`
  in `init_bold_fit_wf`, although the subject has good sessions.** In sessionwise
  mode one session without BOLD, without T1w, or with a non-4D BOLD stops the
  whole subject. Current job scripts skip such sessions (README 7.2); job scripts
  generated before that change do not, so regenerate them.
- **FreeSurfer `mpr2mni305 failed` / `talairach_afd … FAILED`** in one session.
  The T1w of that session fails the Talairach registration; re-run the subject
  with that session in `--exclude-sessions`.
- **`Fieldmap-less (SyN) estimation was requested, but PhaseEncodingDirection …
  absent` or `Missing readout timing`.** Re-run with `--no-syn`.
- **`container creation failed … squashfuse_ll failed to mount`, or a log that
  stops right after the subject ID.** A node/container problem, not the data;
  re-run the subject.
- **`IndexError` in `nireports/assembler`.** Only the HTML report failed; check
  that confounds and preprocessed BOLD exist for every session before re-running.
- **`invert_sulc` / `ExpatError: no element found`.** A truncated intermediate
  file (storage hiccup); re-run.
- **A new launcher run broke a queued array.** Older versions wrote every run's
  subject list to the same file; current versions use one folder per run.
- **Re-running only some subjects/sessions.** Use `--subject-list` / `--subjects`
  (whole subjects) or `--sessions-csv` (specific sessions) on
  `run_fmriprep_bids_filter_array_all.sh`, with `--ignore-done` to redo completed
  subjects.

## Step 8 — Final QC

- **Sample-size cascade goes up between stages / final counts don't match.** If
  the pipeline was not run strictly in order, sessions can leak into a later
  stage. `collect_sample_sizes.py` chain-intersects the stages so the cascade is
  monotonic, and `finalize_inclusion.py --valid-sessions` keeps the final tables
  sequentially consistent.

Found a problem not covered here? Please open a GitHub issue.
