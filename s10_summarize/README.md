# Step 10: Summary tables and figures

Scripts that rebuild every table and data figure of the manuscript from the
pipeline outputs. They contain no data: all inputs are pipeline outputs or
ADNI tables that stay with your ADNI download, and the outputs (which contain
counts only, except where noted) are written to a folder you choose.

Almost every script reads the **session-level manifest**
(`s9_clinical_imaging_merge/build_session_manifest.py`). It holds one row per
downloaded session, with the stage at which that session left the pipeline,
built from the same stage id-sets as Table 4. So every breakdown adds up to
Table 4.

`make_all.sh` runs everything in order; set the input paths at its top.

## Which script makes what

| Manuscript item | Script | Inputs |
|---|---|---|
| Table 2 (sessions excluded per scanner-parameter criterion) | `s5_post_clinica_qc/create_report/run_session_heuristics.py` (printed counts) | mastersheet |
| Table 4 (sample size per stage) | `s8_final_qc/collect_sample_sizes.py` + `make_sample_size_table.py`; also `s10_summarize/stage_breakdown.py` (`table4_overall`) | stage id-sets / manifest |
| Table 5 (final-sample characteristics) | `s10_summarize/table5_demographics.py` | manifest, PTDEMOG, MMSE or Step-9 matched table |
| Figures 3, 4 (IQM distributions with cutoffs) | `s6_mriqc/adni_outlier_pipeline.R` | MRIQC group tables, strata |
| Figure 5 (imaging–clinical timelines) | `s9_clinical_imaging_merge/adni_swimlane_clinical.py --combined-image` | Step-9 input, ADNI clinical tables |
| Figure 6 (attrition by group) | `s10_summarize/stage_breakdown.py` | manifest |
| Supp. Table S1 (acquisition parameters) | `s10_summarize/table_s1_acquisition.py` | manifest |
| Supp. Tables S2, S3 (IQM and Euler cutoffs) | `s10_summarize/table_s2_s3_thresholds.py` | `iqm_thresholds.tsv`, `euler_outliers.tsv` |
| Supp. Tables S4–S6 (Table 4 by manufacturer, phase, diagnosis) | `s10_summarize/stage_breakdown.py` | manifest |
| Supp. Table S7 (exclusion regression) | `s10_summarize/table_s7_exclusion_regression.py` | manifest, PTDEMOG |
| Supp. Table S8 (clinical matching windows) | `s10_summarize/table_s8_matching_window.py` | Step-9 matched tables for each window (`--save-merged`) |
| Supp. Table S9 (run times) | `s7_fmriprep/parse_pipeline_logs.py` (Clinica, MRIQC, fMRIPrep logs) | job logs |
| Supp. Table S10 (fMRIPrep-stage drops) | `s7_fmriprep/classify_fmriprep_drops.py --out` per pass, then `s10_summarize/table_s10_fmriprep_drops.py` | post-MRIQC sessions, parsed logs, derivatives |
| Supp. Figures 1–7 (example outliers) | `s6_mriqc/adni_outlier_pipeline.R` (`supplemental_outlier_examples.csv` lists the sessions); images from the MRIQC reports | |
| Supp. Figures 8–13 (IQMs, retained vs excluded) | `s10_summarize/qc_distributions.py` | manifest, IQM table, `iqm_thresholds.tsv` |
| Supp. Figure 14 + Supp. File 3 (attrition by site) | `s10_summarize/stage_breakdown.py` (`table4_by_site`) | manifest |
| UpSet plot of exclusion criteria (response to R3) | `s10_summarize/figure_upset_iqm.py` | IQM table, `iqm_thresholds.tsv`, strata, `euler_outliers.tsv` |

Figure 1 (ADNI rs-fMRI publications) comes from the literature search in
Supplementary File 1, and Figure 2 is a drawing; neither is generated here.

## Notes

- **Table 5 grouping:** participants are grouped by the diagnosis at their
  *last* included session (the DXSUM visit nearest that scan, at any distance;
  manifest column `diagnosis_nearest`). Age, education and MMSE are taken at
  the *first* included session. `--group-session first` and `--dx-column
  diagnosis` give the alternatives.
- **Table S7:** diagnosis is `diagnosis_nearest` by default; age is centred at
  the sample mean, so the intercept is the odds of exclusion for a male CN
  participant of mean age with a Siemens single-band scan.
- **Outputs** are written as `.csv` and `.md` (the Markdown is pasted into the
  manuscript). The tables contain counts only. The manifest and the per-session
  tables used as inputs contain ADNI identifiers: keep them with the ADNI data.

Requirements: pandas, numpy, matplotlib, scipy, statsmodels, tabulate (for the
Markdown output).
